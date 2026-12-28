#!/usr/bin/env python
# =============================================================================
# Does assembly quality explain the carrier-stratum selection results?
#
# Figure panel F shows that, across all viral SBL loci, integrated ones sit on
# longer and better-assembled contigs than free-particle ones. That is a real
# difference and it is a candidate explanation for the PF00905 result, because
# a poorly assembled contig can carry frameshifts and wrong gene boundaries
# that look like nonsynonymous substitutions, inflating dN and so omega. If the
# free pool were the worse-assembled one, its higher omega would follow from
# assembly rather than from biology.
#
# A confound has to do two things to create a spurious result: act on the
# outcome, and differ between the groups being compared. This script tests both
# separately, on the branch pools that actually carry each test rather than on
# all loci.
#
#   Part A  balance    do the two pools differ in contig length, ORF count or
#                      CheckV quality?  Mann-Whitney and Fisher.
#   Part B  mechanism  does contig length predict a tip's terminal branch
#                      length under the same MG94 fit RELAX used?  Spearman,
#                      overall and within each pool.
#   Part C  adjustment does adjusting for log10 contig length move the
#                      integrated-vs-free effect on branch length?  OLS, with
#                      the adjusted and unadjusted coefficients side by side.
#
# Part C is the one that answers the question. A confounder that leaves the
# estimate where it was is not confounding this particular comparison, however
# strongly it acts in general.
#
# Terminal branch length is a proxy for the mechanism, not omega itself: RELAX
# reports omega per branch set, not per branch, so a per-branch omega cannot be
# recovered from its output. The proxy is the right one for assembly error,
# which adds substitutions and so lengthens the branch, but it is a proxy and
# the write-up says so. The pools also contain internal branches, which have no
# contig of their own; Parts B and C cover the terminal branches only.
#
# Reads only files already written by scripts 59 and 60. Writes nothing that an
# earlier script owns.
#
# Usage:  .pixi/envs/default/bin/python scripts/local_analysis/66_test_assembly_confound_carrier_2026.py
# =============================================================================
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr
from scipy.stats import t as tdist

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
PANELS = os.path.join(ROOT, "results", "reanalysis_2026", "09_revision_panels_2026")
SETS = os.path.join(PANELS, "carrier_strata", "sets")
STRATA = os.path.join(PANELS, "carrier_strata", "Viral_Carrier_Strata_2026.tsv")
OUTDIR = os.path.join(PANELS, "carrier_strata")

# the fit RELAX itself reports branch lengths under, so the proxy is measured on
# the same model the test was run with
MODEL = "MG94xREV with separate rates for branch sets"

SETS_TO_TEST = [
    ("PF00905_CompletePBP_Carrier", "relax_IntVsFree.json", "Multidomain PBP"),
    ("PF13354_Hydrolytic_Carrier", "relax_IntVsFree.json", "Predicted beta-lactamase"),
    ("PF00144_VirionFusion_Carrier", "relax_IntVsFree.json", "Tail-protein fusion"),
]
GOOD_QUALITY = ("High-quality", "Complete")


def load_set(set_id: str, relax_json: str) -> pd.DataFrame:
    """One row per tip: its pool, its terminal branch length, its contig stats."""
    d = os.path.join(SETS, set_id)
    with open(os.path.join(d, relax_json)) as fh:
        blen = json.load(fh)["branch attributes"]["0"]

    tips = pd.read_csv(os.path.join(d, "branch_labels.tsv"), sep="\t", dtype=str)
    tips = tips[tips["is_tip"].astype(str).str.upper() == "TRUE"].copy()
    tips["branch_length"] = tips["hyphy_name"].map(
        lambda n: blen.get(n, {}).get(MODEL, np.nan)
    )

    ids = pd.read_csv(os.path.join(d, "id_map.tsv"), sep="\t", dtype=str)
    strata = pd.read_csv(STRATA, sep="\t", dtype=str)[
        ["uid", "contig_length_bp", "total_orfs_on_contig", "checkv_viral_genes", "checkv_quality"]
    ]

    m = tips.merge(ids, left_on="hyphy_name", right_on="hyphy_id", how="left").merge(
        strata, left_on="orig_uid", right_on="uid", how="left"
    )
    for c in ("contig_length_bp", "total_orfs_on_contig", "checkv_viral_genes"):
        m[c] = pd.to_numeric(m[c], errors="coerce")
    m["set_id"] = set_id
    return m


def ols(y: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """Coefficients, standard errors and residual dof; plain least squares."""
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    dof = len(y) - X.shape[1]
    resid_var = ((y - X @ beta) ** 2).sum() / dof
    se = np.sqrt(np.diag(resid_var * np.linalg.inv(X.T @ X)))
    return beta, se, dof


def pval(coef: float, se: float, dof: int) -> float:
    return float(2 * (1 - tdist.cdf(abs(coef / se), dof)))


def main() -> int:
    balance, mechanism, adjustment = [], [], []

    for set_id, relax_json, display in SETS_TO_TEST:
        m = load_set(set_id, relax_json)
        intg = m[m["group"] == "Integrated"]
        free = m[m["group"] == "Free"]

        # --- Part A: are the pools balanced on assembly? ---------------------
        for col, label in (
            ("contig_length_bp", "contig length (bp)"),
            ("total_orfs_on_contig", "ORFs on contig"),
            ("checkv_viral_genes", "CheckV viral genes"),
        ):
            a, b = intg[col].dropna(), free[col].dropna()
            p = mannwhitneyu(a, b, alternative="two-sided")[1] if len(a) and len(b) else np.nan
            balance.append(
                dict(set_id=set_id, display=display, metric=label, test="Mann-Whitney",
                     n_integrated=len(a), n_free=len(b),
                     median_integrated=a.median() if len(a) else np.nan,
                     median_free=b.median() if len(b) else np.nan,
                     statistic=np.nan, p=p)
            )
        i_good = int(intg["checkv_quality"].isin(GOOD_QUALITY).sum())
        f_good = int(free["checkv_quality"].isin(GOOD_QUALITY).sum())
        orr, pf = fisher_exact([[i_good, len(intg) - i_good], [f_good, len(free) - f_good]])
        balance.append(
            dict(set_id=set_id, display=display, metric="CheckV High/Complete share",
                 test="Fisher exact", n_integrated=len(intg), n_free=len(free),
                 median_integrated=i_good / len(intg) if len(intg) else np.nan,
                 median_free=f_good / len(free) if len(free) else np.nan,
                 statistic=orr, p=pf)
        )

        # --- Part B: does assembly act on the outcome at all? ----------------
        viral = m[(m["domain"] == "Viral") & m["branch_length"].notna()
                  & m["contig_length_bp"].notna()].copy()
        for pool, sub in [("all viral tips", viral)] + [
            (g, viral[viral["group"] == g]) for g in ("Integrated", "Free", "MixedCarrier")
        ]:
            if len(sub) < 4:
                continue
            rho, p = spearmanr(sub["contig_length_bp"], sub["branch_length"])
            mechanism.append(
                dict(set_id=set_id, display=display, pool=pool, n=len(sub),
                     spearman_rho=rho, p=p)
            )

        # --- Part C: does adjusting for it move the estimate? ----------------
        sub = viral[viral["group"].isin(["Integrated", "Free"])].copy()
        if len(sub) >= 6:
            sub["log10_contig"] = np.log10(sub["contig_length_bp"])
            y = sub["branch_length"].to_numpy(dtype=float)
            is_int = (sub["group"] == "Integrated").to_numpy(dtype=float)
            loglen = sub["log10_contig"].to_numpy(dtype=float)

            b0, se0, d0 = ols(y, np.column_stack([np.ones(len(y)), is_int]))
            b1, se1, d1 = ols(y, np.column_stack([np.ones(len(y)), is_int, loglen]))
            # The usual confounding diagnostic is the percent change in the
            # estimate, but that explodes when the unadjusted coefficient sits
            # near zero, as it does for PF13354. Report the shift in standard
            # errors too, which stays meaningful there: a confounder worth
            # worrying about moves the estimate by a noticeable fraction of its
            # own uncertainty.
            shift_pct = (b1[1] - b0[1]) / abs(b0[1]) * 100 if abs(b0[1]) > 1e-9 else np.nan
            shift_se = (b1[1] - b0[1]) / se0[1] if se0[1] else np.nan
            adjustment.append(
                dict(set_id=set_id, display=display, n=len(sub),
                     coef_unadjusted=b0[1], se_unadjusted=se0[1], p_unadjusted=pval(b0[1], se0[1], d0),
                     coef_adjusted=b1[1], se_adjusted=se1[1], p_adjusted=pval(b1[1], se1[1], d1),
                     coef_log10_contig=b1[2], p_log10_contig=pval(b1[2], se1[2], d1),
                     pct_change_in_estimate=shift_pct, change_in_standard_errors=shift_se)
            )

    os.makedirs(OUTDIR, exist_ok=True)
    out = {
        "Carrier_AssemblyConfound_Balance_2026.tsv": pd.DataFrame(balance),
        "Carrier_AssemblyConfound_Mechanism_2026.tsv": pd.DataFrame(mechanism),
        "Carrier_AssemblyConfound_Adjustment_2026.tsv": pd.DataFrame(adjustment),
    }
    for name, df in out.items():
        path = os.path.join(OUTDIR, name)
        df.to_csv(path, sep="\t", index=False, float_format="%.6g")
        print(f"written: {os.path.relpath(path, ROOT)}  ({len(df)} rows)")

    print("\n--- balance: do the pools differ on assembly? ---")
    for r in balance:
        print(f"  {r['set_id']:30s} {r['metric']:28s} int {r['median_integrated']:>9.3g}"
              f"  free {r['median_free']:>9.3g}   p = {r['p']:.3f}")
    print("\n--- mechanism: does contig length predict terminal branch length? ---")
    for r in mechanism:
        if r["pool"] == "all viral tips":
            print(f"  {r['set_id']:30s} n={r['n']:3d}  rho = {r['spearman_rho']:+.3f}  p = {r['p']:.3f}")
    print("\n--- adjustment: does it move the integrated-vs-free estimate? ---")
    for r in adjustment:
        print(f"  {r['set_id']:30s} unadjusted {r['coef_unadjusted']:+.4f} (p {r['p_unadjusted']:.3f})"
              f"   adjusted {r['coef_adjusted']:+.4f} (p {r['p_adjusted']:.3f})"
              f"   shift {r['change_in_standard_errors']:+.3f} SE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
