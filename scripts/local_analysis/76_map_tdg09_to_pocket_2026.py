#!/usr/bin/env python3
"""Join tdg09's per-site tests to the PF00144 structural partition, and test the pocket.

Reads the output of `java -cp tdg09.jar tdg09.Analyse` for each cohort and contrast and
puts the per-site results on exactly the partition Contrast-FEL and Gu's type-I were read
on: reference distance to the catalytic serine, pocket within 10 A, motif roles taken from
Carrier_ContrastFEL_Sites_2026.tsv and never recomputed.

Three things come out of each run, and they answer different questions.

  The LRT, per site: whether one set of amino-acid frequencies for the whole tree fits as
  well as one per group.  Thresholded at the q cutoffs this revision already uses for
  Contrast-FEL, 0.2 as the main cutoff and 0.05 as the strict one, so the row can sit
  beside the others.

  The class shift, cutoff-free, and the part that actually covers the dimension Gu's
  type-II could not reach.  tdg09 fits a frequency vector per group at every site, so the
  physicochemical composition of each group's preference can be read off directly and
  compared, with no need for the zero-substitution site class the type-II estimator
  wanted.  Classes are Gu's own four, read out of DIVERGE's type_two.cpp: KRH, DE,
  STNQCGP, AILMFWVY.  The statistic is the total-variation distance between the two
  groups' class compositions, in [0, 1].

  It is a descriptive quantity, not a test, and it is biased upward where there is little
  information - a site where one group is mostly gaps lets its frequencies drift - so the
  per-site residue counts travel with it and the tests are run again on well-occupied
  sites only.

  The coverage: how many sites tdg09 declined to test at all, because every residue
  beyond the commonest one was a singleton or missing, and how many of those are pocket
  sites.

One correction is applied to tdg09's own output rather than taken from it.  Its FDR column
is p * n / rank with no step-up enforcement - the source calls it the "naive method" - so
it is not monotone in p and is not a q-value.  Everything here is thresholded on a proper
Benjamini-Hochberg q computed from the same p-values, with tdg09's column carried
alongside so the difference is visible rather than hidden.  The p-values themselves are
checked against chi2.sf(2 * delta lnL, dof), which is what PAL's getSignificance computes.

Power is computed rather than asserted, because the prior here is negative and a negative
of unknown power says nothing: the exact minimum number of significant pocket sites that
would have made the enrichment test significant, and the smallest shift in class distance
the cutoff-free test could have found at 80% power.

Run after the six tdg09 runs have written their output:
  .pixi/envs/default/bin/python scripts/local_analysis/76_map_tdg09_to_pocket_2026.py
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
PANELS = ROOT / "results/reanalysis_2026/09_revision_panels_2026"
TD = PANELS / "functional_divergence/tdg09"
SETS = PANELS / "ncldv_pf00144/sets"
STRUCT = PANELS / "Carrier_ContrastFEL_Sites_2026.tsv"
OUT = PANELS / "functional_divergence"
POCKET_DEFS = OUT / "PerSite_PocketDefinitions_2026.tsv"

COL_MAP = {
    "full": SETS / "PF00144_NCLDV_tiponly/col_map.tsv",
    "shallow": SETS / "PF00144_NCLDV_shallow/col_map.tsv",
}

POCKET_A = 10.0

# The revision's primary pocket rule is the side-chain one: a column is in the pocket
# when any of its heavy atoms lies within 10 A of the catalytic serine's OG.  The
# C-alpha rule this panel used before put two of the ten catalytic motif columns
# outside the pocket, one of them Tyr150, the general base of class C beta-lactamases,
# whose side chain is 2.92 A from the Ser64 OG.  POCKET_DEF=ca10 reproduces that older
# partition, which script 78 carries as one of eleven declared sensitivity definitions.
# The distance used for the gradient follows the same rule: partitioning on one
# distance while reporting a gradient in another is the inconsistency being removed.
POCKET_DEF = os.environ.get("POCKET_DEF", "primary")
if POCKET_DEF not in ("primary", "ca10"):
    raise SystemExit(f"POCKET_DEF must be 'primary' or 'ca10', not {POCKET_DEF!r}")
POCKET_FLAG = {"primary": "pocket_primary", "ca10": "pocket_ca10"}[POCKET_DEF]
POCKET_DIST = {"primary": "d_heavy_og", "ca10": "d_ca_ca"}[POCKET_DEF]


def load_pocket_defs() -> "pd.DataFrame":
    """Both pocket rules for PF00144, from the one table that computes them (script 79),
    which refuses to write unless the C-alpha distances it recomputes from the reference
    crystal reproduce the ones the rest of the pipeline was built on."""
    d = pd.read_csv(POCKET_DEFS, sep="\t")
    d = d[d.family == "PF00144"]
    return d[["hmm_col", "d_ca_ca", "d_heavy_og", "pocket_primary", "pocket_ca10"]]
Q_MAIN, Q_STRICT = 0.2, 0.05
AA = list("ARNDCQEGHILKMFPSTWYV")
# Gu's four physicochemical classes, as DIVERGE's src/type2/type_two.cpp defines them.
GU_CLASS = {aa: g for g, m in enumerate(["KRH", "DE", "STNQCGP", "AILMFWVY"]) for aa in m}
CLASS_MATRIX = np.zeros((4, 20))
for _j, _aa in enumerate(AA):
    CLASS_MATRIX[GU_CLASS[_aa], _j] = 1.0

CFEL_RUN = {"NcvBa": "NCLDVvsBact", "NcvPh": "NCLDVvsPhage", "PhvBa": "PhageVsBact"}
GROUPS = {"NcvBa": ("Nc", "Ba"), "NcvPh": ("Nc", "Ph"), "PhvBa": ("Ph", "Ba")}
POOL = {"Nc": "NCLDV", "Ph": "Phage", "Ba": "Bacterial"}
COHORTS = ["full", "shallow"]


# ---------------------------------------------------------------- parsing

def parse_tdg09(path: Path) -> dict:
    """Pull FullResults, ConservedPositions and the per-group frequency blocks out of
    tdg09's stdout.  Written against the printf statements in Analyse.fullResults rather
    than by loading the YAML, because the file also carries a per-site progress log that
    is not valid YAML on its own."""
    text = path.read_text()
    rows, freqs, block = [], {}, None

    for line in text.splitlines():
        if line.startswith("FullResults:"):
            block = "full"
            continue
        if line.startswith("HomogeneousFrequencies:"):
            block = "freq:_homogeneous"
            continue
        m = re.match(r"^NonHomogeneousFrequencies_(\w+):", line)
        if m:
            block = f"freq:{m.group(1)}"
            continue
        if line.startswith(("# Misc.", "ConservedPositions:", "HomogeneousRates:", "SiteResults:")):
            block = None
            continue
        if not line.startswith("- [") or block is None:
            continue

        vals = [v.strip() for v in line[line.index("[") + 1 : line.rindex("]")].split(",")]
        if block == "full":
            site = int(vals[0])
            if vals[1] == "NA":
                rows.append(dict(site=site, testable=False))
            else:
                rows.append(dict(
                    site=site, testable=True,
                    params_ssf=int(vals[1]), lnL_ssf=float(vals[2]),
                    params_lssf=int(vals[3]), lnL_lssf=float(vals[4]),
                    delta_lnL=float(vals[5]), dof=int(vals[6]),
                    p=float(vals[7]), fdr_tdg09=float(vals[8]),
                ))
        else:
            key = block.split(":", 1)[1]
            freqs.setdefault(key, {})[int(vals[0])] = np.array([float(v) for v in vals[1:]])

    conserved = []
    m = re.search(r"ConservedPositions:\s*\n\s*Count:\s*(\d+)\s*\n\s*Sites:\s*(.*?)\n\n", text, re.S)
    if m:
        conserved = [int(x) for x in re.findall(r"(\d+)", m.group(2))]
    return dict(sites=pd.DataFrame(rows), freqs=freqs, conserved=conserved)


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg, with the step-up enforcement tdg09's own column omits."""
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    running = 1.0
    for rank, idx in zip(range(n, 0, -1), order[::-1]):
        running = min(running, p[idx] * n / rank)
        q[idx] = running
    return q


# ---------------------------------------------------------------- structure

def load_structure() -> pd.DataFrame:
    """Structural annotation keyed on the HMM column, from the published Contrast-FEL
    table.  The set_id filter matters: the file carries both the tip-only and the clade
    set, so hmm_col is not unique without it and the join silently doubles every row.
    PF00144_NCLDV_tiponly is the set that carries all three contrasts.  The annotation
    itself - distance to the catalytic serine, motif role - is a property of the column,
    not of the set, so the shallow cohort reads the same values."""
    st = pd.read_csv(STRUCT, sep="\t")
    st = st[(st.family == "PF00144") & (st.set_id == "PF00144_NCLDV_tiponly")]
    st = st[["hmm_col", "run_id", "q", "beta_test", "beta_reference", "motif_role",
             "in_catalytic_motif_core", "ref_dist_ser_A", "ref_rsa"]].copy()
    # The published differing-site criterion, reproduced from
    # 65_summarize_carrier_strata_hyphy_2026.R: q below the main cutoff AND the test
    # branches faster.  q alone is not the criterion and gives a different count.
    st["cfel_differing"] = (st["q"] < Q_MAIN) & (st["beta_test"] > st["beta_reference"])
    return st


def residue_counts(cohort: str, contrast: str) -> pd.DataFrame:
    """Non-missing residues per site per group, from the alignment tdg09 was given.
    Singletons are not removed here; tdg09 removes them internally, so these counts are
    an upper bound on what it actually used."""
    seqs, name = {}, None
    for line in (TD / cohort / contrast / "aln.faa").read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = []
        elif line:
            seqs[name].append(line)
    seqs = {k: "".join(v) for k, v in seqs.items()}
    a, b = GROUPS[contrast]
    sa = [v for k, v in seqs.items() if k.startswith(a + "_")]
    sb = [v for k, v in seqs.items() if k.startswith(b + "_")]
    n_col = len(next(iter(seqs.values())))
    return pd.DataFrame([
        dict(site=i + 1,
             n_res_a=sum(1 for v in sa if v[i] in AA),
             n_res_b=sum(1 for v in sb if v[i] in AA))
        for i in range(n_col)
    ])


# ---------------------------------------------------------------- power

def min_pocket_hits_for_enrichment(n_pocket: int, n_scaffold: int, k: int, alpha=0.05):
    """Smallest number of the k significant sites that would have to be pocket sites for
    the one-sided Fisher test to reach alpha.  None when no value can."""
    n_total = n_pocket + n_scaffold
    for x in range(0, min(k, n_pocket) + 1):
        if stats.hypergeom.sf(x - 1, n_total, n_pocket, k) < alpha:
            return x
    return None


def min_detectable_shift(scaffold: np.ndarray, n_pocket: int, reps=2000, alpha=0.05,
                         power=0.8, seed=20261230):
    """Smallest shift, in scaffold standard deviations, that the two-sided Mann-Whitney
    would call at `power` with these group sizes, found by simulating pocket values as
    resampled scaffold values plus a constant."""
    if len(scaffold) < 8 or n_pocket < 3:
        return None
    rng = np.random.default_rng(seed)
    sd = float(np.std(scaffold, ddof=1))
    if sd <= 0:
        return None
    for delta in np.arange(0.1, 3.01, 0.1):
        s = rng.choice(scaffold, size=(reps, len(scaffold)), replace=True)
        q = rng.choice(scaffold, size=(reps, n_pocket), replace=True) + delta * sd
        hits = sum(stats.mannwhitneyu(q[i], s[i], alternative="two-sided").pvalue < alpha
                   for i in range(reps))
        if hits / reps >= power:
            return round(float(delta), 2)
    return None


# ---------------------------------------------------------------- main

def main() -> int:
    st = load_structure()
    site_rows, test_rows, run_rows = [], [], []

    for cohort in COHORTS:
        cm = pd.read_csv(COL_MAP[cohort], sep="\t")
        for contrast, (ga, gb) in GROUPS.items():
            path = TD / cohort / contrast / "out_clade.yaml"
            if not path.exists():
                print(f"[skip] {cohort}/{contrast}: not written yet")
                continue
            parsed = parse_tdg09(path)
            df = parsed["sites"].copy()
            if df.empty or "testable" not in df:
                print(f"[skip] {cohort}/{contrast}: no FullResults block")
                continue

            df["cohort"], df["contrast"] = cohort, contrast
            df["group_a"], df["group_b"] = POOL[ga], POOL[gb]
            ok = df.testable.fillna(False).to_numpy()

            # Check the reported p against the statistic it should come from.  PAL's
            # getSignificance doubles the log-likelihood difference internally; this is
            # where that is confirmed rather than assumed.
            d = df.loc[ok, "delta_lnL"].to_numpy()
            dof = df.loc[ok, "dof"].to_numpy()
            p_rep = df.loc[ok, "p"].to_numpy()
            p_recomp = stats.chi2.sf(2 * np.abs(d), dof)
            df.loc[ok, "p_recomputed"] = p_recomp
            df.loc[ok, "q_bh"] = bh(p_rep)
            p_max = float(np.nanmax(np.abs(p_recomp - p_rep)))
            q_gap = float(np.nanmax(np.abs(df.loc[ok, "q_bh"].to_numpy()
                                           - df.loc[ok, "fdr_tdg09"].to_numpy())))

            # Class-shift distance between the two groups' fitted frequency vectors.
            fa, fb = parsed["freqs"].get(ga, {}), parsed["freqs"].get(gb, {})
            tv_class, tv_aa = {}, {}
            for s in fa:
                if s not in fb:
                    continue
                va, vb = fa[s], fb[s]
                if va.sum() <= 0 or vb.sum() <= 0:
                    continue
                va, vb = va / va.sum(), vb / vb.sum()
                ca, cb = CLASS_MATRIX @ va, CLASS_MATRIX @ vb
                tv_class[s] = 0.5 * float(np.abs(ca - cb).sum())
                tv_aa[s] = 0.5 * float(np.abs(va - vb).sum())
            df["class_shift"] = df.site.map(tv_class)
            df["aa_shift"] = df.site.map(tv_aa)

            cfel = st[st.run_id == CFEL_RUN[contrast]][
                ["hmm_col", "q", "cfel_differing", "motif_role", "in_catalytic_motif_core",
                 "ref_dist_ser_A", "ref_rsa"]].rename(columns={"q": "cfel_q"})
            df = df.merge(cm, left_on="site", right_on="hyphy_site_1based", how="left")
            df = df.merge(cfel, on="hmm_col", how="left")
            df = df.merge(residue_counts(cohort, contrast), on="site", how="left")

            df = df.merge(load_pocket_defs(), on="hmm_col", how="left", validate="many_to_one")
            df["in_pocket"] = df[POCKET_FLAG].fillna(False).astype(bool)
            df["dist_ser_A"] = df[POCKET_DIST]
            df["sig_main"] = df.testable.fillna(False) & (df.q_bh < Q_MAIN)
            df["sig_strict"] = df.testable.fillna(False) & (df.q_bh < Q_STRICT)
            df["well_occupied"] = ((df.n_res_a >= 0.6 * df.n_res_a.max())
                                   & (df.n_res_b >= 0.6 * df.n_res_b.max()))
            site_rows.append(df)

            has_d = df.dist_ser_A.notna()
            scored = df[df.testable.fillna(False) & has_d]
            pocket = scored[scored.in_pocket]
            scaffold = scored[~scored.in_pocket]

            run_rows.append(dict(
                cohort=cohort, contrast=contrast, group_a=POOL[ga], group_b=POOL[gb],
                n_sites=len(df), n_testable=int(ok.sum()), n_conserved=int((~ok).sum()),
                n_conserved_pocket=int(df[(~df.testable.fillna(False)) & has_d & df.in_pocket].shape[0]),
                n_with_distance=int(has_d.sum()), n_scored=len(scored),
                n_pocket_scored=len(pocket), n_scaffold_scored=len(scaffold),
                n_sig_main=int(df.sig_main.sum()), n_sig_strict=int(df.sig_strict.sum()),
                n_sig_main_pocket=int((df.sig_main & df.in_pocket).sum()),
                n_sig_strict_pocket=int((df.sig_strict & df.in_pocket).sum()),
                min_p=float(df.loc[ok, "p"].min()), min_q=float(df.loc[ok, "q_bh"].min()),
                min_q_pocket=float(pocket.q_bh.min()) if len(pocket) else float("nan"),
                median_class_shift_pocket=float(pocket.class_shift.median()) if len(pocket) else float("nan"),
                median_class_shift_scaffold=float(scaffold.class_shift.median()) if len(scaffold) else float("nan"),
                dof_median=float(df.loc[ok, "dof"].median()),
                max_p_discrepancy=p_max, max_q_gap_vs_tdg09_naive=q_gap,
            ))

            def add(statistic, test, **kw):
                test_rows.append(dict(cohort=cohort, contrast=contrast,
                                      group_a=POOL[ga], group_b=POOL[gb],
                                      statistic=statistic, test=test, **kw))

            # ---- enrichment, with its exact detection floor ----
            for key, flag in (("main", "sig_main"), ("strict", "sig_strict")):
                k = int(df[flag].sum())
                hit = int((df[flag] & df.in_pocket).sum())
                odds, pv = stats.fisher_exact(
                    [[hit, len(pocket) - hit], [k - hit, len(scaffold) - (k - hit)]],
                    alternative="greater")
                add("LRT", f"fisher_pocket_q{key}", n_significant=k, n_pocket_hit=hit,
                    expected_pocket=(k * len(pocket) / len(scored)) if len(scored) else float("nan"),
                    odds_ratio=float(odds), p_value=float(pv),
                    min_pocket_hits_for_p05=min_pocket_hits_for_enrichment(
                        len(pocket), len(scaffold), k))

            # ---- cutoff-free, on three statistics ----
            for statistic, col in (("class_shift", "class_shift"),
                                   ("aa_shift", "aa_shift"),
                                   ("neg_log10_p", None)):
                if col is None:
                    sub = scored.copy()
                    sub["_v"] = -np.log10(np.clip(sub.p.to_numpy(), 1e-300, None))
                else:
                    sub = scored[scored[col].notna()].copy()
                    sub["_v"] = sub[col]
                vp = sub.loc[sub.in_pocket, "_v"].to_numpy()
                vs = sub.loc[~sub.in_pocket, "_v"].to_numpy()
                if len(vp) < 2 or len(vs) < 2:
                    continue
                add(statistic, "mannwhitney_pocket_vs_scaffold",
                    n_pocket=len(vp), n_scaffold=len(vs),
                    median_pocket=float(np.median(vp)), median_scaffold=float(np.median(vs)),
                    max_pocket=float(np.max(vp)), max_scaffold=float(np.max(vs)),
                    p_value=float(stats.mannwhitneyu(vp, vs, alternative="two-sided").pvalue),
                    min_detectable_shift_sd=min_detectable_shift(vs, len(vp)))
                sp = stats.spearmanr(sub["_v"].to_numpy(), sub.dist_ser_A.to_numpy())
                add(statistic, "spearman_vs_distance_to_serine",
                    n=len(sub), rho=float(sp.statistic), p_value=float(sp.pvalue))

                wo = sub[sub.well_occupied]
                wp = wo.loc[wo.in_pocket, "_v"].to_numpy()
                ws = wo.loc[~wo.in_pocket, "_v"].to_numpy()
                if len(wp) >= 2 and len(ws) >= 8:
                    add(statistic, "mannwhitney_pocket_vs_scaffold_well_occupied",
                        n_pocket=len(wp), n_scaffold=len(ws),
                        median_pocket=float(np.median(wp)), median_scaffold=float(np.median(ws)),
                        max_pocket=float(np.max(wp)), max_scaffold=float(np.max(ws)),
                        p_value=float(stats.mannwhitneyu(wp, ws, alternative="two-sided").pvalue),
                        min_detectable_shift_sd=min_detectable_shift(ws, len(wp)))

            core = scored[scored.in_catalytic_motif_core == True]  # noqa: E712
            if len(core):
                add("LRT", "catalytic_core_summary", n_pocket=len(core),
                    min_q=float(core.q_bh.min()), min_p=float(core.p.min()),
                    median_class_shift=float(core.class_shift.median()),
                    max_class_shift=float(core.class_shift.max()),
                    n_significant=int((core.q_bh < Q_MAIN).sum()))

            n_cfel = int((df.cfel_differing == True).sum())  # noqa: E712
            k = int(df.sig_main.sum())
            if k and n_cfel:
                both = int((df.sig_main & (df.cfel_differing == True)).sum())  # noqa: E712
                add("LRT", "hypergeom_concordance_with_contrastfel",
                    n_significant=k, n_contrastfel=n_cfel, n_both=both,
                    expected_both=k * n_cfel / len(scored),
                    p_value=float(stats.hypergeom.sf(both - 1, len(scored), n_cfel, k)))

            print(f"[{cohort}/{contrast}] testable {int(ok.sum())}/{len(df)}  "
                  f"q<{Q_MAIN}: {int(df.sig_main.sum())} "
                  f"({int((df.sig_main & df.in_pocket).sum())} pocket)  "
                  f"min q {df.loc[ok, 'q_bh'].min():.3g}  p-check {p_max:.1e}")

    if not site_rows:
        print("nothing to map: run tdg09 first")
        return 1

    sites = pd.concat(site_rows, ignore_index=True)

    # Cross-contrast calibration.  Within a contrast, "is the pocket different from the
    # scaffold" is the question; across contrasts it is "is the giant-virus pocket
    # different from the phage pocket", with phage standing in as a carrier that is also
    # polyphyletic, also viral, and known from Contrast-FEL to be doing nothing special.
    # If the giant viruses had moved the pocket's chemistry, this is where it would show.
    for cohort in COHORTS:
        sub = sites[(sites.cohort == cohort) & sites.testable.fillna(False)
                    & sites.class_shift.notna()]
        ref = sub[sub.contrast == "PhvBa"]
        if ref.empty:
            continue
        for contrast in ("NcvBa", "NcvPh"):
            tgt = sub[sub.contrast == contrast]
            if tgt.empty:
                continue
            for region, mask in (("pocket", True), ("scaffold", False)):
                a = tgt.loc[tgt.in_pocket == mask, "class_shift"].to_numpy()
                b = ref.loc[ref.in_pocket == mask, "class_shift"].to_numpy()
                if len(a) < 2 or len(b) < 2:
                    continue
                test_rows.append(dict(
                    cohort=cohort, contrast=contrast, group_a="", group_b="",
                    statistic="class_shift",
                    test=f"mannwhitney_{region}_vs_phage_control",
                    n_pocket=len(a), n_scaffold=len(b),
                    median_pocket=float(np.median(a)), median_scaffold=float(np.median(b)),
                    max_pocket=float(np.max(a)), max_scaffold=float(np.max(b)),
                    p_value=float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue),
                ))

    # Calibration, and the readout that does not depend on it.
    #
    # The chi-square null is anti-conservative on data this sparse: the phage-versus-
    # bacterial control, which Contrast-FEL says is doing nothing special, still puts 12
    # per cent of sites under p = 0.05 and has an inflation factor near 1.35.  So the
    # count of significant sites cannot be read at face value, and the comparisons that
    # carry the result are the ones where pocket and scaffold share whatever the
    # calibration error is.
    #
    # The strongest of those subtracts the control site by site.  Pocket sites are more
    # conserved than scaffold sites in any carrier, so some gradient with distance is
    # generic; differencing against the phage control removes it, and what is left is
    # what the giant viruses add.
    for cohort in COHORTS:
        sub = sites[(sites.cohort == cohort) & sites.testable.fillna(False)
                    & sites.dist_ser_A.notna()].copy()
        sub["lp"] = -np.log10(np.clip(sub.p.to_numpy(), 1e-300, None))
        # inflation, per run
        for contrast, g in sub.groupby("contrast"):
            num = den = 0.0
            for dofv, st in g.groupby("dof"):
                if dofv < 1 or len(st) < 5:
                    continue
                num += float(np.median(2 * st.delta_lnL)) * len(st)
                den += float(stats.chi2.median(dofv)) * len(st)
            test_rows.append(dict(
                cohort=cohort, contrast=contrast, group_a="", group_b="",
                statistic="calibration", test="inflation_factor",
                n=len(g), rho=float(num / den) if den else float("nan"),
                median_pocket=float((g.p < 0.05).mean()), median_scaffold=0.05))

        w = sub.pivot_table(index=["hmm_col", "dist_ser_A", "in_pocket"],
                            columns="contrast", values="lp").dropna().reset_index()
        if {"NcvBa", "PhvBa"} <= set(w.columns):
            w["excess"] = w["NcvBa"] - w["PhvBa"]
            pk = w[w.in_pocket].excess.to_numpy()
            sc = w[~w.in_pocket].excess.to_numpy()
            sp = stats.spearmanr(w.excess.to_numpy(), w.dist_ser_A.to_numpy())
            test_rows.append(dict(
                cohort=cohort, contrast="NcvBa_minus_PhvBa", group_a="", group_b="",
                statistic="excess_neg_log10_p", test="spearman_vs_distance_to_serine",
                n=len(w), rho=float(sp.statistic), p_value=float(sp.pvalue)))
            test_rows.append(dict(
                cohort=cohort, contrast="NcvBa_minus_PhvBa", group_a="", group_b="",
                statistic="excess_neg_log10_p", test="mannwhitney_pocket_vs_scaffold",
                n_pocket=len(pk), n_scaffold=len(sc),
                median_pocket=float(np.median(pk)), median_scaffold=float(np.median(sc)),
                p_value=float(stats.mannwhitneyu(pk, sc, alternative="two-sided").pvalue)))
            for name, v in (("pocket", pk), ("scaffold", sc)):
                test_rows.append(dict(
                    cohort=cohort, contrast="NcvBa_minus_PhvBa", group_a="", group_b="",
                    statistic="excess_neg_log10_p", test=f"wilcoxon_{name}_excess_vs_zero",
                    n=len(v), median_pocket=float(np.median(v)),
                    p_value=float(stats.wilcoxon(v).pvalue) if len(v) > 5 else float("nan")))

    # Power-normalised effect size and a test stratified on it, for the primary readout:
    # dof counts the residue types a site has, so it is the power proxy, and the pocket
    # must be shown to be quieter than the scaffold at equal power, not merely quieter.
    for (cohort, contrast), g in sites[sites.testable.fillna(False)
                                       & sites.dist_ser_A.notna()].groupby(["cohort", "contrast"]):
        g = g.copy()
        g["lp"] = -np.log10(np.clip(g.p.to_numpy(), 1e-300, None))
        g["ratio"] = g.delta_lnL / g.dof
        pk, sc = g[g.in_pocket == True], g[g.in_pocket == False]  # noqa: E712
        if len(pk) < 3 or len(sc) < 10:
            continue
        test_rows.append(dict(
            cohort=cohort, contrast=contrast, group_a="", group_b="",
            statistic="dof", test="mannwhitney_pocket_vs_scaffold",
            n_pocket=len(pk), n_scaffold=len(sc),
            median_pocket=float(pk.dof.median()), median_scaffold=float(sc.dof.median()),
            p_value=float(stats.mannwhitneyu(pk.dof, sc.dof, alternative="two-sided").pvalue)))
        test_rows.append(dict(
            cohort=cohort, contrast=contrast, group_a="", group_b="",
            statistic="delta_lnL_per_dof", test="mannwhitney_pocket_vs_scaffold",
            n_pocket=len(pk), n_scaffold=len(sc),
            median_pocket=float(pk.ratio.median()), median_scaffold=float(sc.ratio.median()),
            p_value=float(stats.mannwhitneyu(pk.ratio, sc.ratio, alternative="two-sided").pvalue)))
        tot_u = tot_mu = tot_var = 0.0
        for dofv, st in g.groupby("dof"):
            a, b = st[st.in_pocket == True], st[st.in_pocket == False]  # noqa: E712
            n1, n2 = len(a), len(b)
            if n1 == 0 or n2 == 0:
                continue
            tot_u += float(stats.mannwhitneyu(a.lp, b.lp).statistic)
            tot_mu += n1 * n2 / 2
            tot_var += n1 * n2 * (n1 + n2 + 1) / 12
        if tot_var > 0:
            z = (tot_u - tot_mu) / np.sqrt(tot_var)
            test_rows.append(dict(
                cohort=cohort, contrast=contrast, group_a="", group_b="",
                statistic="neg_log10_p", test="stratified_rank_test_pocket_vs_scaffold_by_dof",
                n=len(g), rho=float(z), p_value=float(2 * stats.norm.sf(abs(z)))))

    OUT.mkdir(parents=True, exist_ok=True)
    sites.to_csv(OUT / "Tdg09_AminoAcidShift_Sites_2026.tsv", sep="\t", index=False)
    pd.DataFrame(run_rows).to_csv(OUT / "Tdg09_AminoAcidShift_Summary_2026.tsv", sep="\t", index=False)
    pd.DataFrame(test_rows).to_csv(OUT / "Tdg09_AminoAcidShift_PocketTests_2026.tsv", sep="\t", index=False)

    pk = sites[(sites.in_pocket == True) & sites.testable.fillna(False)]  # noqa: E712
    if len(pk):
        (pk.groupby(["cohort", "contrast", "hmm_col", "motif_role", "dist_ser_A"],
                    dropna=False)
           .agg(min_q=("q_bh", "min"), min_p=("p", "min"),
                class_shift=("class_shift", "max"), aa_shift=("aa_shift", "max"),
                n_res_a=("n_res_a", "max"), n_res_b=("n_res_b", "max"))
           .reset_index()
           .to_csv(OUT / "Tdg09_PocketSiteScores_2026.tsv", sep="\t", index=False))

    print("\nwritten to", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
