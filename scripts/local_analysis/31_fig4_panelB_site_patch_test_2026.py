#!/usr/bin/env python3
"""Fig. 4B: where do the architecture-shift sites of Fig. 3F sit on the SBL fold?

For each Contrast-FEL comparison (Architecture_ContrastFEL_Sites_2026.tsv), the significant sites of one shift
direction (lower_in_test / higher_in_test, q < Q_SIG) are placed on a reference crystal structure through the
family HMM (hmm_col = HMM match state; the reference sequence is hmmaligned to the same Pfam model). Three questions:

  1. clustering   do the sites form a 3D patch? statistic = number of site pairs with CA-CA <= CONTACT_A that are
                  >= MIN_SEQ_SEP HMM columns apart (sequence neighbours are close in space by construction)
  2. junction     are they near the ends of the SBL domain, where every fusion partner is attached? statistic =
                  median CA distance to the nearer domain terminus (first / last mapped match state); the N- and
                  C-terminal anchors are also reported separately
  3. pocket       median CA distance to the catalytic Ser (two-sided; this was the original Fig. 3F check)

Nulls (N_PERM draws each), using only the sites tested in that comparison and mapped on the reference:
  stratified      the same number of sites drawn within 3 x 3 strata of relative solvent accessibility (tertiles)
                  and per-site substitution rate (alpha + mean beta, tertiles); Contrast-FEL has more power at
                  variable, exposed sites, so this keeps the null as detectable as the observed set
  circular shift  the significance labels rotated along the HMM order by a random offset, which keeps runs of
                  adjacent significant sites together (guards against one loop looking like a patch)

Primary tests (BH over 8): PF00144_VirionFusion_bact and PF13354_Fused x {lower, higher} x {clustering, junction}
under the stratified null on the primary reference (PF00144: 1cef, R61 DD-peptidase with the family's HxG motif 3;
PF13354: 1bue, as in the Fig. 3 pipeline). Everything else (circular-shift null, within-viral comparisons, PF00905,
other references, p < 0.05 threshold) is reported as secondary.

The sites of the largest 3D component (CA <= CONTACT_A) of each primary set are listed for reference only: with
50+ sites the component percolates through the domain. The predictions carried to the full-length AlphaFold 3
models (panel D) are written by hand in Fig4B_Frozen_Predictions_2026.md. Run once as is and once with
--common-anchors (domain termini at the same HMM columns in every reference; outputs with a _CommonAnchors suffix).

Outputs (results/reanalysis_2026/07_structure_fig4/panelB_site_patches/):
  Fig4B_Site_Patch_Tests_2026.tsv          one row per comparison x direction x reference x threshold x null
  Fig4B_Site_Coordinates_2026.tsv          every tested site on every reference (RSA, distances, significance)
  Fig4B_Predicted_Interface_Patches_2026.tsv  sites in the largest 3D component, primary sets (descriptive)
  Fig4B_Test_Tip_Layouts_2026.tsv          partner side (N / C / both) of the Test tips of each comparison
  Fig4B_Site_Patch_Summary_2026.txt
"""

from __future__ import annotations

import datetime as dt
import re
import subprocess
import sys
from pathlib import Path

if sys.platform.startswith("win"):
    try:
        import pandas  # noqa: F401
    except ImportError:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        import sbl_config as _cfg

        sys.exit(subprocess.run(_cfg.linux_cmd(_cfg.WSL_PY, _cfg.to_wsl_path(Path(__file__).resolve()),
                                               *sys.argv[1:])).returncode)

import shutil
import tempfile

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.SASA import ShrakeRupley

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
SITES = RES / "05_selection_pressure" / "architecture_sets" / "Architecture_ContrastFEL_Sites_2026.tsv"
SETS_DIR = RES / "05_selection_pressure" / "architecture_sets"
CLASSES = RES / "06_structure_and_ecology" / "Viral_SBL_Architecture_Classes_2026.tsv"
PDB_DIR = BASE / "data" / "structures" / "ProteinStructure"
HMM_DIR = BASE / "data" / "hmm_models"
OUT = RES / "07_structure_fig4" / "panelB_site_patches"

Q_SIG = 0.1
P_SENS = 0.05
CONTACT_A = 10.0
MIN_SEQ_SEP = 3
N_PERM = 10000
SEED = 20261130
SER_COL = {"PF00144": 54, "PF13354": 42, "PF00905": 44}
REFS = {  # first = primary
    "PF00144": ["1cef_STREPTOMYCES_PF00144", "1bls_P99", "1ei5_OCHROBACTRUM_PF00144"],
    "PF13354": ["1bue_ENTEROBACTER_PF13354", "1blp_STAPHYLOCOCCUS_PF13354", "1axb_ESCHERICHIA_PF13354"],
    "PF00905": ["1k25_pneumoniae_PF00905"],
}
PRIMARY_SETS = ["PF00144_VirionFusion_bact", "PF13354_Fused"]
SETS = ["PF00144_VirionFusion_bact", "PF00144_VirionFusion", "PF13354_Fused", "PF13354_Fused_viral",
        "PF00905_CompletePBP"]
DIRECTIONS = ["lower_in_test", "higher_in_test"]
MAX_ASA = {"A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0, "Q": 225.0, "E": 223.0, "G": 104.0,
           "H": 224.0, "I": 197.0, "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0, "S": 155.0,
           "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0}
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}
DOM_RX = re.compile(r"(PF\d+):([^()+]+)\((\d+)-(\d+)\)")


# ---------------------------------------------------------------- reference structures
def chain_residues(pdb: Path) -> tuple[str, pd.DataFrame]:
    """Longest protein chain: one row per residue with CA coordinates and relative solvent accessibility."""
    model = PDBParser(QUIET=True).get_structure(pdb.stem, str(pdb))[0]
    chain = max(model, key=lambda ch: sum(1 for r in ch if is_aa(r, standard=True) and "CA" in r))
    ShrakeRupley().compute(chain, level="R")
    rows = []
    for r in chain:
        aa = AA3.get(r.get_resname().strip().upper())
        if aa is None or "CA" not in r:
            continue
        rows.append({"resnum": f"{r.id[1]}{r.id[2].strip()}", "aa": aa,
                     "rsa": min(1.0, float(r.sasa) / MAX_ASA[aa]), "xyz": r["CA"].get_coord().astype(float)})
    df = pd.DataFrame(rows)
    return chain.id, df


def _hmm_columns_pyhmmer(seq: str, fam: str) -> list[int | None]:
    """Same mapping as hmmalign (default options, all consensus columns) through pyhmmer, for machines without HMMER."""
    import pyhmmer

    with pyhmmer.plan7.HMMFile(str(HMM_DIR / f"{fam}_official.hmm")) as fh:
        hmm = fh.read()
    dseq = pyhmmer.easel.TextSequence(name=b"q", sequence=seq).digitize(hmm.alphabet)
    msa = pyhmmer.hmmer.hmmalign(hmm, [dseq], trim=False, all_consensus_cols=True)
    row, rf = msa.alignment[0], msa.reference
    rf = rf.decode() if isinstance(rf, bytes) else rf
    cols, col = [], 0
    for ch, r in zip(row, rf):
        is_match = r not in ".-~"
        if is_match:
            col += 1
        if ch.isalpha():
            cols.append(col if is_match else None)
    if len(cols) != len(seq):
        raise RuntimeError(f"pyhmmer hmmalign residue count mismatch for {fam}")
    return cols


def hmm_columns(seq: str, fam: str) -> list[int | None]:
    """hmmalign the reference sequence to the family HMM; match-state index (1-based) per residue, None = insert.

    Uses the hmmalign binary when it is on PATH, otherwise pyhmmer (same algorithm and defaults)."""
    # hmmalign on PATH, or next to the running interpreter (a conda env used without `conda activate`)
    hmmalign = shutil.which("hmmalign") or shutil.which("hmmalign", path=str(Path(sys.executable).parent))
    if hmmalign is None:
        return _hmm_columns_pyhmmer(seq, fam)
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "q.fa"
        fa.write_text(f">q\n{seq}\n")
        out = subprocess.run([hmmalign, "--outformat", "A2M", str(HMM_DIR / f"{fam}_official.hmm"), str(fa)],
                             capture_output=True, text=True, check=True).stdout
    a2m = "".join(l.strip() for l in out.splitlines() if not l.startswith(">"))
    cols, col = [], 0
    for ch in a2m:
        if ch == "-":
            col += 1
        elif ch.isupper():
            col += 1
            cols.append(col)
        elif ch.islower():
            cols.append(None)
    if len(cols) != len(seq):
        raise RuntimeError(f"hmmalign residue count mismatch for {fam}")
    return cols


def mapped_residues(ref: str, fam: str) -> tuple[str, pd.DataFrame]:
    chain, res = chain_residues(PDB_DIR / f"{ref}.pdb")
    res["hmm_col"] = hmm_columns("".join(res["aa"]), fam)
    m = res.dropna(subset=["hmm_col"]).copy()
    m["hmm_col"] = m["hmm_col"].astype(int)
    return chain, m.drop_duplicates("hmm_col").reset_index(drop=True)


def reference_table(ref: str, fam: str, anchors: tuple[int, int] | None = None) -> tuple[pd.DataFrame, dict]:
    """anchors = (N, C) HMM columns for the domain termini; None = first / last mapped match state of this reference."""
    chain, m = mapped_residues(ref, fam)
    n_res = len(chain_residues(PDB_DIR / f"{ref}.pdb")[1])
    ser = m[m["hmm_col"] == SER_COL[fam]]
    if ser.empty or ser["aa"].iloc[0] not in "STC":
        raise RuntimeError(f"{ref}: catalytic Ser not at HMM column {SER_COL[fam]}")
    if anchors is None:
        nterm, cterm = m.iloc[0], m.iloc[-1]
    else:
        nterm = m[m["hmm_col"] >= anchors[0]].iloc[0]
        cterm = m[m["hmm_col"] <= anchors[1]].iloc[-1]
    xyz = np.stack(m["xyz"].values)
    m["dist_ser"] = np.linalg.norm(xyz - ser["xyz"].iloc[0], axis=1)
    m["dist_nterm"] = np.linalg.norm(xyz - nterm["xyz"], axis=1)
    m["dist_cterm"] = np.linalg.norm(xyz - cterm["xyz"], axis=1)
    m["dist_terminus"] = np.minimum(m["dist_nterm"], m["dist_cterm"])
    info = {"reference": ref, "chain": chain, "n_res": n_res, "n_mapped": len(m),
            "ser": f"{ser['aa'].iloc[0]}{ser['resnum'].iloc[0]}",
            "nterm": f"{nterm['aa']}{nterm['resnum']} (col {nterm['hmm_col']})",
            "cterm": f"{cterm['aa']}{cterm['resnum']} (col {cterm['hmm_col']})",
            "n_c_distance": float(np.linalg.norm(nterm["xyz"] - cterm["xyz"]))}
    return m, info


# ---------------------------------------------------------------- statistics
def contacts(idx: np.ndarray, D: np.ndarray, sep: np.ndarray) -> int:
    sub = D[np.ix_(idx, idx)] <= CONTACT_A
    ok = sep[np.ix_(idx, idx)] >= MIN_SEQ_SEP
    return int(np.triu(sub & ok, 1).sum())


def stats(idx: np.ndarray, D: np.ndarray, sep: np.ndarray, dterm: np.ndarray, dser: np.ndarray) -> tuple:
    return contacts(idx, D, sep), float(np.median(dterm[idx])), float(np.median(dser[idx]))


def strata(df: pd.DataFrame) -> np.ndarray:
    rate = df["alpha"] + (df["beta_test"] + df["beta_reference"]) / 2
    r1 = pd.qcut(df["rsa"].rank(method="first"), 3, labels=False)
    r2 = pd.qcut(rate.rank(method="first"), 3, labels=False)
    return (r1 * 3 + r2).to_numpy()


def permutation_test(df: pd.DataFrame, sig: np.ndarray, rng: np.random.Generator) -> list[dict]:
    """df: tested sites mapped on the reference, ordered by hmm_col; sig: boolean mask."""
    xyz = np.stack(df["xyz"].values)
    D = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    cols = df["hmm_col"].to_numpy()
    sep = np.abs(cols[:, None] - cols[None, :])
    dterm, dser = df["dist_terminus"].to_numpy(), df["dist_ser"].to_numpy()
    obs_idx = np.flatnonzero(sig)
    obs = stats(obs_idx, D, sep, dterm, dser)
    st = strata(df)
    groups = {s: np.flatnonzero(st == s) for s in np.unique(st)}
    need = {s: int(sig[g].sum()) for s, g in groups.items()}
    n = len(df)
    out = []
    for null in ("stratified", "circular_shift"):
        sims = np.empty((N_PERM, 3))
        for i in range(N_PERM):
            if null == "stratified":
                idx = np.concatenate([rng.choice(g, need[s], replace=False) for s, g in groups.items() if need[s]])
            else:
                idx = np.flatnonzero(np.roll(sig, int(rng.integers(1, n))))
            sims[i] = stats(idx, D, sep, dterm, dser)
        p_clu = (1 + np.sum(sims[:, 0] >= obs[0])) / (N_PERM + 1)
        p_jun = (1 + np.sum(sims[:, 1] <= obs[1])) / (N_PERM + 1)
        lo = (1 + np.sum(sims[:, 2] <= obs[2])) / (N_PERM + 1)
        hi = (1 + np.sum(sims[:, 2] >= obs[2])) / (N_PERM + 1)
        out.append({"null": null, "n_tested_mapped": n, "n_sig": len(obs_idx),
                    "contacts_obs": obs[0], "contacts_null_mean": round(float(sims[:, 0].mean()), 2),
                    "contacts_ratio": round(obs[0] / max(sims[:, 0].mean(), 1e-9), 2), "p_cluster": p_clu,
                    "median_dist_terminus_obs": round(obs[1], 2),
                    "median_dist_terminus_null": round(float(np.median(sims[:, 1])), 2), "p_junction": p_jun,
                    "median_dist_ser_obs": round(obs[2], 2),
                    "median_dist_ser_null": round(float(np.median(sims[:, 2])), 2),
                    "p_ser_two_sided": min(1.0, 2 * min(lo, hi))})
    return out


def largest_component(idx: np.ndarray, D: np.ndarray) -> np.ndarray:
    adj = D[np.ix_(idx, idx)] <= CONTACT_A
    seen, best = set(), []
    for s in range(len(idx)):
        if s in seen:
            continue
        comp, stack = [], [s]
        seen.add(s)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in np.flatnonzero(adj[u]):
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        if len(comp) > len(best):
            best = comp
    return idx[sorted(best)]


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


# ---------------------------------------------------------------- test-tip layouts
def tip_layouts() -> pd.DataFrame:
    cls = pd.read_csv(CLASSES, sep="\t").drop_duplicates("uid").set_index("uid")
    rows = []
    for s in SETS:
        fam = s.split("_")[0]
        b = pd.read_csv(SETS_DIR / s / "branch_labels.tsv", sep="\t")
        b = b[b["is_tip"].astype(str).str.upper().eq("TRUE") & b["group"].eq("Test")]
        idm = pd.read_csv(SETS_DIR / s / "id_map.tsv", sep="\t").set_index("orig_uid")
        for uid in b["child_name"]:
            state = idm["state"].get(uid, "")
            arch = cls["domain_architecture"].get(uid, "")
            doms = [(a, int(st), int(en)) for a, _, st, en in DOM_RX.findall(arch if isinstance(arch, str) else "")]
            sbl = [d for d in doms if d[0] == fam]
            if not sbl:
                side = "no_partner_or_unknown"
            else:
                n_side = any(d[0] != fam and d[2] <= sbl[0][1] for d in doms)
                c_side = any(d[0] != fam and d[1] >= sbl[0][2] for d in doms)
                side = {(True, True): "both", (True, False): "N", (False, True): "C"}.get((n_side, c_side),
                                                                                       "no_partner")
            rows.append({"set_id": s, "uid": uid, "state": state, "partner_side": side, "domain_architecture": arch})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- main
def main() -> None:
    common = "--common-anchors" in sys.argv[1:]
    sfx = "_CommonAnchors" if common else ""
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    sites = pd.read_csv(SITES, sep="\t")
    refs, infos = {}, []
    for fam, lst in REFS.items():
        anchors = None
        if common:  # innermost termini mapped in every reference of the family
            maps = [mapped_residues(r, fam)[1]["hmm_col"] for r in lst]
            anchors = (max(int(c.min()) for c in maps), min(int(c.max()) for c in maps))
        for ref in lst:
            refs[(fam, ref)], info = reference_table(ref, fam, anchors)
            infos.append({"family": fam, **info})

    tests, coords, patches = [], [], []
    for s in SETS:
        fam = s.split("_")[0]
        ss = sites[(sites["set_id"] == s) & sites["q"].notna()]
        for ri, ref in enumerate(REFS[fam]):
            rt = refs[(fam, ref)]
            df = ss.merge(rt[["hmm_col", "resnum", "aa", "rsa", "xyz", "dist_ser", "dist_nterm", "dist_cterm",
                              "dist_terminus"]], on="hmm_col", how="inner").sort_values("hmm_col")
            df = df.reset_index(drop=True)
            c = df.drop(columns="xyz").assign(reference=ref)
            coords.append(c)
            for thr_name, sigcol, thr in (("q<0.1", "q", Q_SIG), ("p<0.05", "p", P_SENS)):
                for d in DIRECTIONS:
                    sig = ((df[sigcol] < thr) & (df["shift"] == d)).to_numpy()
                    if sig.sum() < 3:
                        tests.append({"set_id": s, "direction": d, "reference": ref, "threshold": thr_name,
                                      "n_sig": int(sig.sum()), "note": "fewer than 3 sites"})
                        continue
                    for row in permutation_test(df, sig, rng):
                        primary = (s in PRIMARY_SETS and ri == 0 and thr_name == "q<0.1"
                                   and row["null"] == "stratified")
                        tests.append({"set_id": s, "direction": d, "reference": ref, "threshold": thr_name,
                                      "primary": primary, **row})
                    if s in PRIMARY_SETS and ri == 0 and thr_name == "q<0.1":
                        xyz = np.stack(df["xyz"].values)
                        D = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
                        comp = largest_component(np.flatnonzero(sig), D)
                        for k in comp:
                            r = df.iloc[k]
                            patches.append({"set_id": s, "direction": d, "reference": ref, "hmm_col": r["hmm_col"],
                                            "ref_residue": f"{r['aa']}{r['resnum']}", "rsa": round(r["rsa"], 3),
                                            "dist_ser": round(r["dist_ser"], 1),
                                            "dist_nterm": round(r["dist_nterm"], 1),
                                            "dist_cterm": round(r["dist_cterm"], 1), "q": r["q"],
                                            "omega_test": r["omega_test"], "omega_reference": r["omega_reference"],
                                            "component_size": len(comp), "n_sig_direction": int(sig.sum())})

    T = pd.DataFrame(tests)
    prim = T["primary"].eq(True)
    pvals = np.concatenate([T.loc[prim, "p_cluster"].to_numpy(), T.loc[prim, "p_junction"].to_numpy()])
    qv = bh(pvals)
    k = int(prim.sum())
    T.loc[prim, "q_cluster_BH8"] = qv[:k]
    T.loc[prim, "q_junction_BH8"] = qv[k:]
    T.to_csv(OUT / f"Fig4B_Site_Patch_Tests{sfx}_2026.tsv", sep="\t", index=False)
    pd.concat(coords).to_csv(OUT / f"Fig4B_Site_Coordinates{sfx}_2026.tsv", sep="\t", index=False)
    P = pd.DataFrame(patches)
    P.to_csv(OUT / f"Fig4B_Predicted_Interface_Patches{sfx}_2026.tsv", sep="\t", index=False)
    L = tip_layouts()
    L.to_csv(OUT / "Fig4B_Test_Tip_Layouts_2026.tsv", sep="\t", index=False)

    git = subprocess.run(["git", "-C", str(BASE), "log", "-1", "--format=%h %cs", "--", str(SITES)],
                         capture_output=True, text=True).stdout.strip()
    lines = [f"Fig. 4B site patch tests{' (common terminus anchors across references)' if common else ''} ({dt.date.today()}; Contrast-FEL table from commit {git or 'uncommitted'})",
             f"Significant: q < {Q_SIG} (sensitivity p < {P_SENS}); contacts: CA-CA <= {CONTACT_A} A and >= "
             f"{MIN_SEQ_SEP} HMM columns apart; {N_PERM} permutations per null; seed {SEED}", "",
             "References (catalytic Ser, SBL-domain termini, N-C terminus distance):"]
    for i in infos:
        lines.append(f"  {i['family']} {i['reference']}: chain {i['chain']}, {i['n_mapped']}/{i['n_res']} residues "
                     f"mapped; Ser {i['ser']}; N {i['nterm']}; C {i['cterm']}; N-C {i['n_c_distance']:.1f} A")
    lines += ["", "Primary tests (stratified null, q < 0.1, primary reference; BH over 8):"]
    cols = ["set_id", "direction", "n_sig", "contacts_obs", "contacts_null_mean", "p_cluster", "q_cluster_BH8",
            "median_dist_terminus_obs", "median_dist_terminus_null", "p_junction", "q_junction_BH8",
            "median_dist_ser_obs", "median_dist_ser_null", "p_ser_two_sided"]
    lines.append(T.loc[prim, cols].to_string(index=False))
    lines += ["", "Circular-shift null, same sets:"]
    cs = T[(T["set_id"].isin(PRIMARY_SETS)) & (T["null"] == "circular_shift") & (T["threshold"] == "q<0.1")
           & T["reference"].isin([v[0] for v in REFS.values()])]
    lines.append(cs[cols[:6] + cols[7:10]].to_string(index=False))
    lines += ["", "Secondary sets (stratified null, q < 0.1, primary reference):"]
    sec = T[(~T["set_id"].isin(PRIMARY_SETS)) & (T["null"] == "stratified") & (T["threshold"] == "q<0.1")
            & T["reference"].isin([v[0] for v in REFS.values()])]
    lines.append(sec[[c for c in cols if not c.startswith("q_")]].to_string(index=False))
    few = T[T["note"].notna()] if "note" in T else pd.DataFrame()
    if len(few):
        lines += ["", "Skipped (fewer than 3 significant sites):"]
        lines.append(few[["set_id", "direction", "reference", "threshold", "n_sig"]].drop_duplicates().to_string(index=False))
    lines += ["", "Reference robustness (stratified null, q < 0.1):"]
    rr = T[(T["null"] == "stratified") & (T["threshold"] == "q<0.1") & T["set_id"].isin(PRIMARY_SETS)]
    lines.append(rr[["set_id", "direction", "reference", "n_sig", "p_cluster", "p_junction", "p_ser_two_sided"]]
                 .to_string(index=False))
    lines += ["", "p < 0.05 threshold (stratified null, primary reference):"]
    ps = T[(T["null"] == "stratified") & (T["threshold"] == "p<0.05")
           & T["reference"].isin([v[0] for v in REFS.values()])]
    lines.append(ps[["set_id", "direction", "n_sig", "p_cluster", "p_junction", "p_ser_two_sided"]].to_string(index=False))
    lines += ["", "Partner side of the Test tips (viral tips with a fusion partner):"]
    lines.append(L.groupby(["set_id", "partner_side"]).size().unstack(fill_value=0).to_string())
    lines += ["", "Frozen interface prediction (largest 3D component of each primary set):"]
    if len(P):
        g = P.groupby(["set_id", "direction"]).agg(n_sig=("n_sig_direction", "first"), component=("component_size", "first"),
                                                   residues=("ref_residue", lambda x: ",".join(x)))
        lines.append(g.to_string())
    (OUT / f"Fig4B_Site_Patch_Summary{sfx}_2026.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
