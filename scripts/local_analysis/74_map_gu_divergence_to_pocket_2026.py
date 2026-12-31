#!/usr/bin/env python3
"""Map the Gu type-I / type-II posteriors onto the pocket/scaffold partition.

Script 73 produces per-site posteriors.  This script asks the question the posteriors
were produced for: do the sites carrying a functional-divergence signature sit around
the catalytic pocket, or out on the distal scaffold?

The partition is the same one Contrast-FEL was scored on, so the two tests are
directly comparable: 307 of the 316 alignment columns map to a residue in the
reference structure, 21 of those lie within 10 A of the catalytic serine.  Both the
distance column and the motif annotation are read from the Contrast-FEL site table
rather than recomputed, so there is one definition of "pocket" in this revision and
not two.

Three readouts per run, in order of how much they assume:

  1. Cutoff-free.  Mann-Whitney on the posterior itself, pocket sites against scaffold
     sites, plus Spearman of posterior against distance to the nucleophile.  No
     threshold, all the information.
  2. Thresholded, for comparability with the Contrast-FEL table.  Fisher on
     pocket-vs-scaffold at the two posterior tiers used in the Gu literature, 0.67
     (the 2:1 odds point) and 0.90, with the median distance of the high-posterior
     sites against the rest.  Both cutoffs are fixed here, before the counts are seen,
     and are not moved afterwards.
  3. Catalytic core.  Whether any site in the SxxK / YxN / KTG motif columns carries a
     signature at all.

Run with the project interpreter:
    .pixi/envs/default/bin/python scripts/local_analysis/74_map_gu_divergence_to_pocket_2026.py
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "results/reanalysis_2026/09_revision_panels_2026"
FD = PANEL / "functional_divergence"
CFEL = PANEL / "Carrier_ContrastFEL_Sites_2026.tsv"
POCKET_DEFS = FD / "PerSite_PocketDefinitions_2026.tsv"
SETS = PANEL / "ncldv_pf00144/sets"
# The full and shallow sets have different column counts (316 against 318), so the
# join to the structure runs through the HMM column, which is set-independent, not
# through the alignment column, which is not.
SET_COL_MAP = {
    "full": SETS / "PF00144_NCLDV_tiponly/col_map.tsv",
    "shallow": SETS / "PF00144_NCLDV_shallow/col_map.tsv",
}

POCKET_A = 10.0

# Which pocket rule this run uses.  The revision's primary definition is the
# side-chain rule -- a column is in the pocket when ANY of its heavy atoms lies
# within 10 A of the catalytic serine's OG -- because catalysis is side-chain
# chemistry and the C-alpha rule put Tyr150, the general base of class C
# beta-lactamases, outside the pocket while its side chain sits 2.92 A from the
# Ser64 OG.  POCKET_DEF=ca10 reproduces the old C-alpha partition, which is kept
# as one of the eleven declared sensitivity definitions in script 78.
POCKET_DEF = os.environ.get("POCKET_DEF", "primary")
if POCKET_DEF not in ("primary", "ca10"):
    raise SystemExit(f"POCKET_DEF must be 'primary' or 'ca10', not {POCKET_DEF!r}")
POCKET_FLAG = {"primary": "pocket_primary", "ca10": "pocket_ca10"}[POCKET_DEF]
POCKET_DIST = {"primary": "d_heavy_og", "ca10": "d_ca_ca"}[POCKET_DEF]
TIERS = [0.67, 0.90]  # posterior tiers, fixed before the counts were seen
CFEL_RUN = {
    ("NCLDV", "Bacterial"): "NCLDVvsBact",
    ("NCLDV", "Phage"): "NCLDVvsPhage",
    ("Phage", "Bacterial"): "PhageVsBact",
}


def load_structure() -> pd.DataFrame:
    """One row per HMM column and contrast: the structural annotation and the
    Contrast-FEL verdict, read from the table Contrast-FEL was reported from."""
    rows = []
    with open(CFEL) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["set_id"] != "PF00144_NCLDV_tiponly":
                continue
            d = r["ref_dist_ser_A"]
            q = r["q"]
            ot, orf = r["omega_test"], r["omega_reference"]
            # The published Contrast-FEL criterion for a differing site, from script 65:
            # q < 0.2 and dN shifted *up* in the test pool.  Reproducing it here rather
            # than thresholding q alone keeps the two tables talking about the same
            # eight sites (q < 0.2 alone would be 126).
            up = (
                q not in ("", "NA")
                and float(q) < 0.2
                and ot not in ("", "NA")
                and orf not in ("", "NA")
                and float(ot) > float(orf)
            )
            rows.append(
                dict(
                    run_id=r["run_id"],
                    hmm_col=int(r["hmm_col"]),
                    cfel_differing=bool(up),
                    ref_dist_ser_A=float(d) if d not in ("", "NA") else np.nan,
                    motif_role=r["motif_role"],
                    in_catalytic_motif_core=r["in_catalytic_motif_core"] == "TRUE",
                    site_class=r["site_class"],
                    cfel_q=float(q) if q not in ("", "NA") else np.nan,
                )
            )
    return pd.DataFrame(rows)


def load_pocket_defs() -> pd.DataFrame:
    """Both pocket rules for PF00144, from the one table that computes them.

    Not recomputed here: script 79 derives both distances from the reference crystal
    through the column-to-residue mapping script 07 committed to, and refuses to write
    unless the C-alpha distances it recomputes reproduce the stored ones exactly."""
    d = pd.read_csv(POCKET_DEFS, sep="\t")
    d = d[d.family == "PF00144"]
    return d[["hmm_col", "d_ca_ca", "d_heavy_og", "pocket_primary", "pocket_ca10"]]


def load_col_maps() -> pd.DataFrame:
    """alignment column -> HMM column, per set."""
    rows = []
    for label, path in SET_COL_MAP.items():
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                rows.append(
                    dict(
                        set_label=label,
                        aln_column=int(r["hyphy_site_1based"]),
                        hmm_col=int(r["hmm_col"]),
                    )
                )
    return pd.DataFrame(rows)


def lrt_p(lrt: float) -> float:
    """theta = 0 sits on the boundary of the parameter space, so the LRT's null
    distribution is the 50:50 mixture of a point mass at zero and chi-square with one
    degree of freedom, not chi-square with one degree of freedom."""
    from scipy.stats import chi2

    if not np.isfinite(lrt) or lrt <= 0:
        return 1.0
    return 0.5 * float(chi2.sf(lrt, 1))


def main() -> int:
    sites = pd.read_csv(FD / "Gu_FunctionalDivergence_DIVERGE_Sites_2026.tsv", sep="\t")
    struct = load_structure()
    colmap = load_col_maps()

    sites["run_id"] = [
        CFEL_RUN[(a, b)] for a, b in zip(sites.cluster_a, sites.cluster_b)
    ]
    sites = sites.merge(colmap, on=["set_label", "aln_column"], how="left", validate="many_to_one")
    merged = sites.merge(struct, on=["run_id", "hmm_col"], how="left", validate="many_to_one")
    merged = merged.merge(load_pocket_defs(), on="hmm_col", how="left", validate="many_to_one")
    merged["in_pocket"] = merged[POCKET_FLAG].fillna(False).astype(bool)
    merged["dist_ser_A"] = merged[POCKET_DIST]
    merged.to_csv(FD / "Gu_FunctionalDivergence_SiteStructure_2026.tsv", sep="\t", index=False)

    # theta, its standard error and the boundary-corrected LRT, per run.
    #
    # Both estimators can leave the parameter space on this cohort, and when they do
    # the per-site posteriors leave it with them - the type-I site scores in one
    # degenerate cell reach 277, which is not a probability.  So each cell is flagged
    # estimable or not, and the flag is carried onto the site-level tests.  Nothing
    # from a non-estimable cell is read as a measurement.
    #
    # type-II fails for a reason that is visible in its own output: the estimator is
    # theta = 1 - F00_N/W, where F00_N is the observed fraction of sites unchanged
    # inside *both* clusters with identical ancestral residues and W is what a
    # homogeneous gamma-rate process predicts for that fraction.  On a tree carrying
    # 7.7 to 38.0 substitutions per site summed over the two clusters, W is 4e-4 to
    # 2e-2 and F00_N is zero or a handful of sites, so the ratio is either 0/W = 0
    # (theta exactly 1) or larger than W (theta negative).
    summ = pd.read_csv(FD / "Gu_FunctionalDivergence_DIVERGE_Summary_2026.tsv", sep="\t")
    summ["typeI_LRT_p_boundary"] = [lrt_p(x) for x in summ.get("typeI_LRT_Theta", [])]
    summ["typeI_z_thetaML"] = summ.typeI_ThetaML / summ.typeI_SE_Theta
    summ["typeII_z_theta"] = summ["typeII_Theta-II"] / summ["typeII_Theta_SE"]
    summ["typeI_estimable"] = (
        summ.typeI_ThetaML.between(0, 1, inclusive="neither")
        & summ.typeI_SE_Theta.gt(0)
        & np.isfinite(summ.typeI_SE_Theta)
    )
    summ["typeII_estimable"] = (
        summ["typeII_Theta-II"].between(0, 1, inclusive="neither")
        & (summ["typeII_F00,N"] > 0)
    )
    summ.to_csv(FD / "Gu_FunctionalDivergence_DIVERGE_Summary_2026.tsv", sep="\t", index=False)

    estimable = {}
    for _, r in summ.iterrows():
        for stat, flag in (("type_I", "typeI_estimable"), ("type_II", "typeII_estimable")):
            estimable[(r.set_label, r.occupancy_threshold, r.cluster_a, r.cluster_b, stat)] = bool(
                r[flag]
            )

    out = []
    for (setlab, thr, a, b, stat), g in merged.groupby(
        ["set_label", "occupancy_threshold", "cluster_a", "cluster_b", "statistic"],
        sort=True,
    ):
        row = dict(
            set_label=setlab,
            occupancy_threshold=thr,
            cluster_a=a,
            cluster_b=b,
            statistic=stat,
            estimable=estimable.get((setlab, thr, a, b, stat), False),
            n_scored=int(len(g)),
            n_posterior_defined=int(g.posterior.notna().sum()),
        )
        gg = g[g.posterior.notna() & g.dist_ser_A.notna()]
        row["n_with_distance"] = int(len(gg))
        pocket = gg[gg.in_pocket]
        scaff = gg[~gg.in_pocket]
        row["n_pocket_scored"] = int(len(pocket))
        row["n_scaffold_scored"] = int(len(scaff))

        if len(gg) == 0 or g.posterior.notna().sum() == 0:
            row["note"] = "no defined posteriors (estimator degenerate)"
            out.append(row)
            continue

        # 1. cutoff-free
        if len(pocket) and len(scaff):
            row["median_posterior_pocket"] = float(pocket.posterior.median())
            row["median_posterior_scaffold"] = float(scaff.posterior.median())
            u, p = mannwhitneyu(pocket.posterior, scaff.posterior, alternative="two-sided")
            row["mw_posterior_pocket_vs_scaffold_p"] = float(p)
        rho, prho = spearmanr(gg.posterior, gg.dist_ser_A)
        row["spearman_posterior_vs_distance_rho"] = float(rho)
        row["spearman_posterior_vs_distance_p"] = float(prho)

        # 2. thresholded, mirroring the Contrast-FEL table
        for tier in TIERS:
            key = f"q{int(tier * 100)}"
            hi = gg[gg.posterior >= tier]
            row[f"n_sites_{key}"] = int(len(hi))
            row[f"n_pocket_{key}"] = int(hi.in_pocket.sum())
            row[f"n_scaffold_{key}"] = int((~hi.in_pocket).sum())
            # How many pocket hits a random placement of the same number of sites
            # would give.  Where this is well under one, a count of zero in the
            # pocket is not evidence of avoidance and is not reported as such; the
            # cutoff-free tests above are the ones carrying information.
            row[f"expected_pocket_{key}"] = (
                float(len(hi) * len(pocket) / len(gg)) if len(gg) else np.nan
            )
            if len(pocket) and len(scaff):
                table = [
                    [int(hi.in_pocket.sum()), int(len(pocket) - hi.in_pocket.sum())],
                    [int((~hi.in_pocket).sum()), int(len(scaff) - (~hi.in_pocket).sum())],
                ]
                orr, pf = fisher_exact(table)
                row[f"fisher_OR_{key}"] = float(orr)
                row[f"fisher_p_{key}"] = float(pf)
            if len(hi) and len(gg) - len(hi) > 0:
                rest = gg[gg.posterior < tier]
                row[f"median_dist_hi_{key}"] = float(hi.dist_ser_A.median())
                row[f"median_dist_rest_{key}"] = float(rest.dist_ser_A.median())
                u, p = mannwhitneyu(
                    hi.dist_ser_A, rest.dist_ser_A, alternative="two-sided"
                )
                row[f"mw_dist_hi_vs_rest_p_{key}"] = float(p)

        # 3. catalytic core
        core = gg[gg.in_catalytic_motif_core]
        row["n_catalytic_core_scored"] = int(len(core))
        row["max_posterior_catalytic_core"] = (
            float(core.posterior.max()) if len(core) else np.nan
        )
        row["n_catalytic_core_q67"] = int((core.posterior >= 0.67).sum()) if len(core) else 0

        out.append(row)

    res = pd.DataFrame(out)
    res.to_csv(FD / "Gu_FunctionalDivergence_PocketTests_2026.tsv", sep="\t", index=False)

    # Site-level view of the pocket itself.  A count of zero pocket sites above a
    # threshold is weak evidence when only a handful of sites clear it anywhere; what
    # the pocket residues actually scored is stronger, so it is tabulated: for every
    # pocket residue ever scored, the highest posterior it reached in any estimable
    # run, beside its distance to the nucleophile and its motif role.
    ok = merged.copy()
    ok["estimable"] = [
        estimable.get((r.set_label, r.occupancy_threshold, r.cluster_a, r.cluster_b, r.statistic), False)
        for r in ok.itertuples()
    ]
    pocket_sites = (
        ok[ok.estimable & (ok.in_pocket == True) & ok.posterior.notna()]  # noqa: E712
        .groupby(["statistic", "cluster_a", "cluster_b", "hmm_col"])
        .agg(
            n_runs=("posterior", "size"),
            max_posterior=("posterior", "max"),
            median_posterior=("posterior", "median"),
            dist_ser_A=("dist_ser_A", "first"),
            motif_role=("motif_role", "first"),
            in_catalytic_motif_core=("in_catalytic_motif_core", "first"),
        )
        .reset_index()
        .sort_values(["statistic", "cluster_a", "cluster_b", "max_posterior"], ascending=[True, True, True, False])
    )
    pocket_sites.to_csv(
        FD / "Gu_FunctionalDivergence_PocketSiteScores_2026.tsv", sep="\t", index=False
    )

    # Concordance with Contrast-FEL.  The two statistics should not agree site for
    # site - one is a dN/dS difference and the other a rate-correlation break, which is
    # the whole reason for running both - so the overlap is reported rather than
    # assumed either way, with a hypergeometric test on the shared sites.
    from scipy.stats import hypergeom

    conc = []
    for (stat, a, b), g in ok[ok.estimable & ok.posterior.notna() & ok.cfel_differing.notna()].groupby(
        ["statistic", "cluster_a", "cluster_b"]
    ):
        universe = set(g.hmm_col)
        gu_hi = set(g.loc[g.posterior >= TIERS[0], "hmm_col"])
        cfel_hi = set(g.loc[g.cfel_differing == True, "hmm_col"])  # noqa: E712
        both = gu_hi & cfel_hi
        N, K, n, k = len(universe), len(cfel_hi), len(gu_hi), len(both)
        conc.append(
            dict(
                statistic=stat,
                cluster_a=a,
                cluster_b=b,
                n_sites_union_of_runs=N,
                n_gu_sites=n,
                n_contrastfel_sites=K,
                n_shared=k,
                expected_shared=(n * K / N) if N else np.nan,
                hypergeom_p=float(hypergeom.sf(k - 1, N, K, n)) if N and n and K else np.nan,
                shared_hmm_cols=";".join(str(x) for x in sorted(both)),
                gu_hmm_cols=";".join(str(x) for x in sorted(gu_hi)),
            )
        )
    pd.DataFrame(conc).to_csv(
        FD / "Gu_FunctionalDivergence_ContrastFEL_Concordance_2026.tsv", sep="\t", index=False
    )

    cols = [
        "set_label", "occupancy_threshold", "cluster_a", "cluster_b", "statistic",
        "n_with_distance", "n_pocket_scored", "median_posterior_pocket",
        "median_posterior_scaffold", "mw_posterior_pocket_vs_scaffold_p",
        "spearman_posterior_vs_distance_rho", "spearman_posterior_vs_distance_p",
        "n_sites_q67", "n_pocket_q67", "expected_pocket_q67", "fisher_p_q67",
        "median_dist_hi_q67", "median_dist_rest_q67", "mw_dist_hi_vs_rest_p_q67",
        "max_posterior_catalytic_core",
    ]
    with pd.option_context("display.width", 260, "display.max_columns", 50):
        print("ESTIMABLE CELLS ONLY (the rest are degenerate fits, see the summary table):")
        print(res[res.estimable][[c for c in cols if c in res.columns]].to_string(index=False))
        print()
        print("NON-ESTIMABLE CELLS, listed so nothing is silently dropped:")
        print(
            res[~res.estimable][
                ["set_label", "occupancy_threshold", "cluster_a", "cluster_b", "statistic",
                 "n_with_distance", "n_posterior_defined"]
            ].to_string(index=False)
        )
    print("\nwrote", FD / "Gu_FunctionalDivergence_PocketTests_2026.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
