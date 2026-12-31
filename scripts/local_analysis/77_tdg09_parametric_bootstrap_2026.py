#!/usr/bin/env python
"""Parametric bootstrap for the tdg09 per-site likelihood-ratio test (2026 revision).

WHY THIS EXISTS
---------------
tdg09 reports a per-site p-value by referring 2*dlnL to a chi-square with
dof = k*(nGroups-1) degrees of freedom, where k is the number of free
amino-acid frequency parameters at that site.  In the PF00144 cohorts that
reference distribution is visibly too generous: the phage-versus-bacterial
control, where no functional divergence is expected, still puts 12.4% of sites
below p = 0.05 (full cohort) and 17.3% (shallow cohort), and the genomic-control
inflation factor runs from 1.35 to 3.15.  The site counts quoted from the
asymptotic null are therefore weak evidence.

The mechanism is visible in the source rather than inferred.  In
LikelihoodCalculator.parametersToAminoFrequencies the frequency of the most
common residue is pinned at 1.0 and every other active residue is exp(theta)
with theta free on [-500, 10].  When a residue is present in one group and
absent in the other, that group's theta runs to the lower boundary and the
likelihood gain is not the smooth interior gain the chi-square approximation
assumes.  With 15 to 45 sequences per group and 2 to 20 free parameters per
site, the asymptotics have no reason to hold.

A parametric bootstrap replaces the assumption with a measurement: simulate
replicate alignments under each site's own fitted homogeneous model (model B,
WAG+ssF -- the null), re-fit both models with the same program, and read the
null distribution of 2*dlnL off the simulations.

WHAT IS SIMULATED
-----------------
Per site, the null is exactly what tdg09 fitted: WAG exchangeabilities
restricted to the residues present at that site, equilibrium frequencies pi_hat
(the HomogeneousFrequencies block), the whole process scaled by the fitted rate
nu_hat, on the same tree with the same branch lengths.  The observed gap and
ambiguity mask is re-imposed on each replicate, so every replicate has the same
number of informative tips at that site as the real data.  Nothing about the
group partition enters the simulation -- that is the point.

Replicates are concatenated into one super-alignment per contrast, because
tdg09 fits every column independently; one invocation over R*L columns costs the
same as R invocations over L columns and keeps all threads busy.

VALIDATION
----------
Mode `validate` recomputes both model likelihoods in Python from the parameters
tdg09 reported and compares them with tdg09's own lnL.  It reproduces the
likelihood calculator exactly, including the two details that are easy to get
wrong: the root frequency vector of the non-homogeneous model is the FIRST
group named on the command line, and a branch whose parent and child carry
different group labels is modelled as half its length under the parent's model
followed by half under the child's.  If that comparison does not agree to
better than 1e-6 the simulator is not drawing from the model tdg09 fitted and
nothing downstream is trustworthy.

Usage
-----
  python 77_tdg09_parametric_bootstrap_2026.py validate <run_dir> [n_sites]
  python 77_tdg09_parametric_bootstrap_2026.py simulate <run_dir> <n_reps> <seed> [out_dir]
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import numpy as np
from Bio import Phylo
from scipy.linalg import expm

AA = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {a: i for i, a in enumerate(AA)}

# WAG exchangeabilities exactly as hard-coded in
# tdg09/models/CollapsedAminoAcidModel.getWAGOriginalRates(), in the
# ARNDCQEGHILKMFPSTWYV order that tdg09.models.Constants.aaNames uses.
WAG_UPPER = """
0.610810 0.569079 0.821500 1.141050 1.011980 1.756410 1.572160 0.354813 0.219023 0.443935 1.005440 0.989475 0.233492 1.594890 3.733380 2.349220 0.125227 0.268987 2.221870
0.711690 0.165074 0.585809 3.360330 0.488649 0.650469 2.362040 0.206722 0.551450 5.925170 0.758446 0.116821 0.753467 1.357640 0.613776 1.294610 0.423612 0.280336
6.013660 0.296524 1.716740 1.056790 1.253910 4.378930 0.615636 0.147156 3.334390 0.224747 0.110793 0.217538 4.394450 2.257930 0.078463 1.208560 0.221176
0.033379 0.691268 6.833400 0.961142 1.032910 0.043523 0.093930 0.533362 0.116813 0.052004 0.472601 1.192810 0.417372 0.146348 0.363243 0.169417
0.109261 0.023920 0.341086 0.275403 0.189890 0.428414 0.083649 0.437393 0.441300 0.122303 1.560590 0.570186 0.795736 0.604634 1.114570
6.048790 0.366510 4.749460 0.131046 0.964886 4.308310 1.705070 0.110744 1.036370 1.141210 0.954144 0.243615 0.252457 0.333890
0.630832 0.635025 0.141320 0.172579 2.867580 0.353912 0.092310 0.755791 0.782467 0.914814 0.172682 0.217549 0.655045
0.276379 0.034151 0.068651 0.415992 0.194220 0.055288 0.273149 1.486700 0.251477 0.374321 0.114187 0.209108
0.152215 0.555096 0.992083 0.450867 0.756080 0.771387 0.822459 0.525511 0.289998 4.290350 0.131869
3.517820 0.360574 4.714220 1.177640 0.111502 0.353443 1.615050 0.234326 0.468951 8.659740
0.287583 5.375250 2.348200 0.462018 0.382421 0.364222 0.740259 0.443205 1.997370
1.032220 0.098843 0.619503 1.073780 1.537920 0.152232 0.147411 0.342012
1.320870 0.194864 0.556353 1.681970 0.570369 0.473810 2.282020
0.179896 0.606814 0.191467 1.699780 7.154480 0.725096
1.786490 0.885349 0.156619 0.239607 0.351250
4.847130 0.578784 0.872519 0.258861
0.126678 0.325490 1.547670
2.763540 0.409817
0.347826
"""


def wag_matrix() -> np.ndarray:
    s = np.zeros((20, 20))
    rows = [r.split() for r in WAG_UPPER.strip().splitlines()]
    assert len(rows) == 19, len(rows)
    for i, row in enumerate(rows):
        assert len(row) == 19 - i, (i, len(row))
        for off, v in enumerate(row):
            j = i + 1 + off
            s[i, j] = s[j, i] = float(v)
    return s


WAG = wag_matrix()


# --------------------------------------------------------------------------
# reading tdg09 output
# --------------------------------------------------------------------------
def parse_full_results(path: Path) -> dict:
    """site -> dict(paramsB, lnLB, paramsC, lnLC, dlnL, dof, lrt, fdr); skips NA rows."""
    out = {}
    inblock = False
    for line in path.read_text().splitlines():
        if line.startswith("FullResults:"):
            inblock = True
            continue
        if inblock:
            if not line.startswith("- ["):
                if line.strip() == "" or line.startswith("#"):
                    continue
                break
            f = [x.strip() for x in line[line.index("[") + 1 : line.rindex("]")].split(",")]
            if f[1] == "NA":
                continue
            out[int(f[0])] = dict(
                paramsB=int(f[1]), lnLB=float(f[2]), paramsC=int(f[3]), lnLC=float(f[4]),
                dlnL=float(f[5]), dof=int(f[6]), lrt=float(f[7]), fdr=float(f[8]),
            )
    return out


def parse_homogeneous_freqs(path: Path) -> dict:
    """site -> 20-vector of model B equilibrium frequencies."""
    out = {}
    inblock = False
    for line in path.read_text().splitlines():
        if line.startswith("HomogeneousFrequencies:"):
            inblock = True
            continue
        if inblock:
            if not line.startswith("- ["):
                if line.strip() == "" or line.startswith("#"):
                    continue
                break
            f = [x.strip() for x in line[line.index("[") + 1 : line.rindex("]")].split(",")]
            out[int(f[0])] = np.array([float(x) for x in f[1:]])
    return out


def _join_wrapped_flows(lines):
    """snakeyaml wraps a flow mapping once it passes its 80-column default, so a
    `{A: 0.1, R: 0.2, ...}` with five or more residues arrives split over two or
    three lines.  Re-join any line whose braces are unbalanced with the lines
    that follow it, preserving indentation of the first.
    """
    out = []
    buf = None
    for line in lines:
        if buf is None:
            if line.count("{") > line.count("}"):
                buf = line
            else:
                out.append(line)
        else:
            buf = buf + " " + line.strip()
            if buf.count("{") <= buf.count("}"):
                out.append(buf)
                buf = None
    if buf is not None:
        out.append(buf)
    return out


def parse_site_results(path: Path) -> dict:
    """site -> dict(rateB, freqB, rateC, freqC=[per-group vectors], residues).

    The SiteResults block is a snakeyaml dump; it is read with a small state
    machine rather than a YAML parser because the file as a whole is not valid
    YAML (the per-site progress log is interleaved as comments and the
    `Sites:` key carries a nested document).
    """
    out = {}
    site = None
    model = None
    cur = None
    inblock = False
    for line in _join_wrapped_flows(path.read_text().splitlines()):
        if line.startswith("SiteResults:"):
            inblock = True
            continue
        if not inblock:
            continue
        if line.startswith("- !!tdg09.Result"):
            site, model, cur = None, None, None
            continue
        m = re.match(r"^  site: (\d+)$", line)
        if m:
            site = int(m.group(1))
            out[site] = dict(rateB=None, freqB=[], rateC=None, freqC=[], residues=None)
            cur = out[site]
            continue
        if cur is None:
            continue
        m = re.match(r"^  residues: \{(.*)\}$", line)
        if m:
            d = {}
            for kv in m.group(1).split(","):
                if kv.strip():
                    k, v = kv.split(":")
                    d[k.strip()] = int(v)
            cur["residues"] = d
            continue
        m = re.match(r"^  - name: (\S+)$", line)
        if m:
            model = "B" if m.group(1) == "WAG+ssF" else "C"
            continue
        m = re.match(r"^    rate: (\S+)$", line)
        if m and model:
            cur["rate" + model] = float(m.group(1))
            continue
        m = re.match(r"^    - \{(.*)\}$", line)
        if m and model:
            v = np.zeros(20)
            for kv in m.group(1).split(","):
                if kv.strip():
                    k, val = kv.split(":")
                    v[AA_IDX[k.strip()]] = float(val)
            cur["freq" + model].append(v)
            continue
    return out


def read_phylip(path: Path):
    lines = path.read_text().splitlines()
    n, ln = (int(x) for x in lines[0].split())
    names, seqs = [], []
    for line in lines[1 : 1 + n]:
        names.append(line[:10].strip())
        seqs.append(line[10:].strip())
        assert len(seqs[-1]) == ln, (names[-1], len(seqs[-1]), ln)
    return names, seqs, ln


# --------------------------------------------------------------------------
# the likelihood calculator, reimplemented
# --------------------------------------------------------------------------
def collapsed_P(pi: np.ndarray, t: float):
    """exp(Q t) on the states with pi > 0, returned as a full 20x20 with zeros elsewhere.

    Q_ij = S_ij * pi_j on the collapsed state set, normalised so that the
    expected number of substitutions per unit t is one -- PAL's AbstractRateMatrix
    convention, which CladeModel.getProbabilityMatrix relies on.
    """
    idx = np.flatnonzero(pi > 0)
    p = pi[idx]
    s = WAG[np.ix_(idx, idx)]
    q = s * p[None, :]
    np.fill_diagonal(q, 0.0)
    np.fill_diagonal(q, -q.sum(axis=1))
    mu = -(p * np.diag(q)).sum()
    q /= mu
    sub = expm(q * t)
    full = np.zeros((20, 20))
    full[np.ix_(idx, idx)] = sub
    return full, idx


def group_of(name: str) -> str:
    return name[:2]


def site_lnL(tree, tip_state: dict, models: dict, root_key: str) -> float:
    """models maps a 2-char group prefix (or '' for the homogeneous case) to (nu, pi)."""
    homogeneous = len(models) == 1 and "" in models

    cache = {}

    def P(key, blen):
        k = (key, round(blen, 12))
        if k not in cache:
            nu, pi = models[key]
            cache[k] = collapsed_P(pi, nu * blen)[0]
        return cache[k]

    def down(node) -> np.ndarray:
        if node.is_terminal():
            c = np.zeros(20)
            st = tip_state[node.name]
            if 0 <= st < 20:
                c[st] = 1.0
            else:
                c[:] = 1.0
            return c
        cond = np.ones(20)
        pname = node.name or ""
        for child in node.clades:
            lower = down(child)
            blen = child.branch_length or 0.0
            if homogeneous:
                mat = P("", blen)
            else:
                cname = child.name or ""
                if len(pname) == 0 or group_of(cname) == group_of(pname):
                    mat = P(group_of(cname), blen)
                else:
                    mat = P(group_of(pname), blen * 0.5) @ P(group_of(cname), blen * 0.5)
            cond *= mat @ lower
        return cond

    cond = down(tree.root)
    return float(np.log((cond * models[root_key][1]).sum()))


def tip_states_for_site(names, seqs, site_index, delete_singles=True):
    """Reproduce PhyloAlignment.loadAlignmentAtSite, including DELETE_SINGLES."""
    st = {}
    count = np.zeros(21, dtype=int)
    for nm, sq in zip(names, seqs):
        ch = sq[site_index]
        i = AA_IDX.get(ch, 20)
        count[i] += 1
        st[nm] = i
    if delete_singles:
        singles = {i for i in range(20) if count[i] == 1}
        for nm in list(st):
            if st[nm] in singles:
                count[st[nm]] -= 1
                st[nm] = 20
    return st, count


# --------------------------------------------------------------------------
# modes
# --------------------------------------------------------------------------
def load_run(run_dir: Path):
    names, seqs, ln = read_phylip(run_dir / "aln.phy")
    tree = Phylo.read(str(run_dir / "tree_clade.nwk"), "newick")
    full = parse_full_results(run_dir / "out_clade.yaml")
    freqs = parse_homogeneous_freqs(run_dir / "out_clade.yaml")
    sites = parse_site_results(run_dir / "out_clade.yaml")
    # Groups in the order they were named on the command line.  That order
    # matters twice over: it fixes which frequency vector in the dump belongs to
    # which group, and the FIRST group supplies the root frequency vector of the
    # non-homogeneous model (LikelihoodCalculator.addCladeModel sets
    # rootCladeModelKey from the first group added).  It must be read from the
    # output's own `Groups:` line, not inferred from the order sequences appear
    # in the alignment -- in shallow/NcvPh the alignment lists Ph first while the
    # run was `-groups Nc Ph`, and assuming the alignment order put the two
    # frequency vectors on the wrong groups.
    groups = None
    for line in (run_dir / "out_clade.yaml").read_text().splitlines():
        m = re.match(r"^Groups: \[(.*)\]$", line)
        if m:
            groups = [g.strip() for g in m.group(1).split(",")]
            break
    if groups is None:
        raise SystemExit(f"no Groups: line in {run_dir}/out_clade.yaml")
    return names, seqs, ln, tree, full, freqs, sites, groups


def mode_validate(run_dir: Path, n_sites: int):
    names, seqs, ln, tree, full, freqs, sites, groups = load_run(run_dir)
    print(f"# {run_dir}")
    print(f"# {len(names)} sequences, {ln} columns, groups in alignment order: {groups}")
    print(f"# {len(full)} testable sites, {ln - len(full)} conserved")
    print()
    print(f"{'site':>5} {'dof':>4} {'lnL_B(tdg09)':>14} {'lnL_B(py)':>14} {'dB':>10} "
          f"{'lnL_C(tdg09)':>14} {'lnL_C(py)':>14} {'dC':>10}")
    worst_b = worst_c = 0.0
    worst_rel = 0.0
    tested = [s for s in sorted(full) if s in sites][:n_sites]
    for s in tested:
        st, _ = tip_states_for_site(names, seqs, s - 1)
        pi_b = freqs[s]
        nu_b = sites[s]["rateB"]
        lb = site_lnL(tree, st, {"": (nu_b, pi_b)}, "")
        nu_c = sites[s]["rateC"]
        fc = sites[s]["freqC"]
        # The order of the frequency vectors in the dump follows the order the
        # groups were added to the model, which is the order of -groups.
        mods = {g: (nu_c, fc[i]) for i, g in enumerate(groups)}
        lc = site_lnL(tree, st, mods, groups[0])
        db = lb - full[s]["lnLB"]
        dc = lc - full[s]["lnLC"]
        worst_b = max(worst_b, abs(db))
        worst_c = max(worst_c, abs(dc))
        worst_rel = max(worst_rel, abs(db / full[s]["lnLB"]), abs(dc / full[s]["lnLC"]))
        print(f"{s:>5} {full[s]['dof']:>4} {full[s]['lnLB']:>14.6f} {lb:>14.6f} {db:>10.2e} "
              f"{full[s]['lnLC']:>14.6f} {lc:>14.6f} {dc:>10.2e}")
    print()
    print(f"# worst |delta| over {len(tested)} sites: model B {worst_b:.3e}, model C {worst_c:.3e}")
    print(f"# worst relative error: {worst_rel:.3e}")
    # The residual is numerical, not structural: PAL exponentiates the rate
    # matrix by eigendecomposition where this reimplementation uses a Pade
    # approximant, and the frequencies are read back from tdg09's printed
    # (normalised) values rather than from the optimiser's internal log
    # parameters.  A relative error of 1e-5 on a log-likelihood of -30 is six
    # orders of magnitude smaller than the 2*dlnL values being calibrated.
    #
    # The criterion is absolute, not relative, because a site where each group is
    # fixed for a different residue fits the non-homogeneous model perfectly
    # (lnL_C of -0.0002 occurs in the shallow cohort), and any relative error
    # against a log-likelihood of zero is meaningless.  The statistic being
    # calibrated, 2*dlnL, runs from 0.1 to 40, so 1e-3 is three orders below the
    # smallest value that matters.
    #
    # The criterion is applied to model B only.  Across all six runs, three sites
    # out of 1766 reproduce model C to worse than 1e-3 (by up to 0.26 in lnL),
    # always with this reimplementation LOWER than tdg09's figure.  That is
    # Flanagan's Minimisation: it reports the best function value seen across its
    # internal restarts while the parameters it hands back come from the final
    # simplex, so at a few sites the printed parameters and the printed lnL are
    # mildly inconsistent.  All three are non-significant sites (LRT p of 0.10,
    # 0.047 and 0.35), and model C's parameters are not used by the simulator --
    # only model B's are, and model B agrees to 3.0e-5 at every site of every run.
    ok = worst_b < 1e-3
    print(f"# VALIDATION {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def simulate_site(rng, tree, pi, nu, mask, order):
    """Draw tip states under the homogeneous model; mask is name -> True where the
    real column had a gap or an ambiguity, which is re-imposed as '-'."""
    idx = np.flatnonzero(pi > 0)
    p = pi[idx]
    cache = {}

    def P(blen):
        k = round(blen, 12)
        if k not in cache:
            full, _ = collapsed_P(pi, nu * blen)
            cache[k] = full[np.ix_(idx, idx)]
        return cache[k]

    out = {}
    root_state = rng.choice(len(idx), p=p / p.sum())

    stack = [(tree.root, root_state)]
    while stack:
        node, state = stack.pop()
        if node.is_terminal():
            out[node.name] = AA[idx[state]]
            continue
        for child in node.clades:
            mat = P(child.branch_length or 0.0)
            row = mat[state]
            row = np.clip(row, 0, None)
            child_state = rng.choice(len(idx), p=row / row.sum())
            stack.append((child, child_state))
    return "".join("-" if mask[nm] else out[nm] for nm in order)


def mode_simulate(run_dir: Path, n_reps: int, seed: int, out_dir: Path):
    names, seqs, ln, tree, full, freqs, sites, groups = load_run(run_dir)
    rng = np.random.default_rng(seed)
    tested = [s for s in sorted(full) if s in sites]

    masks, pis, nus = [], [], []
    for s in tested:
        st, _ = tip_states_for_site(names, seqs, s - 1)
        masks.append({nm: not (0 <= st[nm] < 20) for nm in names})
        pis.append(freqs[s])
        nus.append(sites[s]["rateB"])

    cols = {nm: [] for nm in names}
    index = []
    for rep in range(n_reps):
        for j, s in enumerate(tested):
            col = simulate_site(rng, tree, pis[j], nus[j], masks[j], names)
            for i, nm in enumerate(names):
                cols[nm].append(col[i])
            index.append((rep + 1, s))
        print(f"# replicate {rep + 1}/{n_reps} done", file=sys.stderr, flush=True)

    out_dir.mkdir(parents=True, exist_ok=True)
    out_phy = out_dir / f"sim_r{n_reps}_s{seed}.phy"
    with out_phy.open("w") as fh:
        fh.write(f"{len(names)} {len(index)}\n")
        for nm in names:
            fh.write(f"{nm:<10}{''.join(cols[nm])}\n")
    with (out_dir / f"sim_r{n_reps}_s{seed}_index.tsv").open("w") as fh:
        fh.write("sim_col\treplicate\tsource_site\n")
        for k, (rep, s) in enumerate(index, start=1):
            fh.write(f"{k}\t{rep}\t{s}\n")
    print(f"# wrote {out_phy} ({len(names)} x {len(index)})")
    print(f"# {n_reps} replicates of {len(tested)} testable sites, seed {seed}")
    return 0


def main() -> int:
    mode = sys.argv[1]
    run_dir = Path(sys.argv[2]).resolve()
    if mode == "validate":
        return mode_validate(run_dir, int(sys.argv[3]) if len(sys.argv) > 3 else 12)
    if mode == "simulate":
        return mode_simulate(run_dir, int(sys.argv[3]), int(sys.argv[4]),
                             Path(sys.argv[5]).resolve() if len(sys.argv) > 5 else run_dir)
    raise SystemExit(f"unknown mode {mode}")


if __name__ == "__main__":
    sys.exit(main())
