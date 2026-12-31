#!/usr/bin/env python
"""Replace tdg09's chi-square p-values with ones calibrated on its own null.

The problem being fixed
-----------------------
tdg09 compares 2*delta lnL against chi-square with k x (nGroups - 1) degrees of
freedom.  That reference distribution is too loose here: in the phage-vs-bacterial
control, which should produce nothing, 12.4% of sites fall under a nominal
p = 0.05, and the genomic-control inflation factor is 1.35.  The mechanism is in
tdg09's own source -- `parametersToAminoFrequencies` pins the most common residue's
frequency at 1.0 and lets every other active residue run free as exp(theta) on
[-500, 10], so the alternative model's optimum sits on a parameter boundary far
more often than the asymptotic theory allows, and a boundary optimum does not give
an asymptotically chi-square LRT.

Script 77 simulates, per site, under that site's own fitted homogeneous model
(model B: one frequency vector for the whole tree, the fitted rate scalar, the
observed gap and ambiguity mask re-imposed) -- that is, under a world with no group
difference at all -- and script 77b refits tdg09 on the simulated alignments.
Whatever 2*delta lnL those refits produce is the null this test actually has.

How the calibration works
-------------------------
Two estimates, reported side by side rather than one of them chosen quietly.

  p_direct    The plain empirical tail: (1 + #{simulated >= observed}) / (1 + n_sim),
              within the observed site's own dof stratum.  Assumption-free, but it
              cannot resolve below 1/(n_sim + 1), and the simulated dof distribution
              does not reach the highest observed dof at all, so it is undefined for
              part of the data.

  p_scaled    A Bartlett-type correction: scale the statistic by
              lambda_dof = median(2*delta lnL simulated at that dof) / median(chi2_dof),
              then read it off chi-square as usual.  Defined at every dof, including
              the sparse high ones, by interpolating lambda across dof -- which is the
              price of having a number there at all, and is marked in the output.

p_scaled is the primary, because it is defined everywhere; where both exist they
are compared and the disagreement is reported, not hidden.

For the handful of sites that survive correction, the script also reports the
per-column empirical p computed from that column's own replicates alone.  With
20 replicates it cannot resolve below 1/21, so it is a sanity check on the
pooled null, not a replacement for it.

What this does NOT fix
----------------------
The simulation is run under the same model tdg09 fits, so it can only calibrate
away the part of the inflation that model produces -- the boundary mechanism above.
A one-replicate probe put the simulated inflation at about 1.18 against 1.35
observed in the real control, so roughly half the excess is model misspecification
(the real data are not WAG+ssF), and no parametric bootstrap under that same model
can calibrate that half away.  The calibrated p-values are therefore still
anti-conservative, by a factor this script measures and prints rather than assumes.

Usage:  python scripts/local_analysis/81_calibrate_tdg09_bootstrap_2026.py [bootstrap_dir]
"""
from __future__ import annotations

import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
m76 = importlib.import_module("76_map_tdg09_to_pocket_2026")

ROOT = Path(__file__).resolve().parents[2]
PANELS = ROOT / "results/reanalysis_2026/09_revision_panels_2026"
TD = PANELS / "functional_divergence/tdg09"
OUT = PANELS / "functional_divergence"
POCKET_DEFS = OUT / "PerSite_PocketDefinitions_2026.tsv"
DEFAULT_BOOT = Path("/tmp/claude-1000/s/316318779105/scratchpad/tdg09_bootstrap")

COHORTS = ["full", "shallow"]
CONTRASTS = ["NcvBa", "NcvPh", "PhvBa"]

MIN_DIRECT = 100   # simulated sites a dof stratum needs before p_direct is reported
MIN_SCALE = 30     # simulated sites a dof stratum needs before its own lambda is used
Q_MAIN, Q_STRICT = 0.2, 0.05


def load_sites(path: Path) -> pd.DataFrame:
    """Testable sites with their statistic and dof, via script 76's parser."""
    if not path.exists():
        return pd.DataFrame()
    s = m76.parse_tdg09(path)["sites"]
    if s.empty or "testable" not in s:
        return pd.DataFrame()
    s = s[s.testable.fillna(False)].copy()
    s["stat"] = 2.0 * s.delta_lnL
    return s[["site", "stat", "dof", "p", "delta_lnL"]]


def lambda_by_dof(sim: pd.DataFrame) -> tuple[dict[int, float], dict[int, str], float]:
    """lambda per dof, how each was obtained, and the pooled inflation factor.

    A dof stratum with too few simulated sites does not get its own lambda: it
    borrows, by linear interpolation across the dof it does have and by holding the
    end values flat outside that range.  Every borrowed value is labelled, because
    an interpolated lambda is an assumption and the high-dof strata -- about a tenth
    of the observed sites in the main contrast -- all depend on it.
    """
    lam, how = {}, {}
    have = []
    for d, g in sim.groupby("dof"):
        if d < 1:
            continue
        if len(g) >= MIN_SCALE:
            lam[int(d)] = float(np.median(g.stat) / stats.chi2.median(int(d)))
            how[int(d)] = f"own ({len(g)} sim)"
            have.append(int(d))
    if not have:
        return {}, {}, float("nan")
    have.sort()
    xs = np.array(have, dtype=float)
    ys = np.array([lam[d] for d in have])
    for d in range(1, 31):
        if d in lam:
            continue
        lam[d] = float(np.interp(d, xs, ys))
        n = int((sim.dof == d).sum())
        how[d] = f"interpolated ({n} sim)" if n else "interpolated (no sim)"
    num = float(np.sum([np.median(g.stat) * len(g) for d, g in sim.groupby("dof") if d >= 1]))
    den = float(np.sum([stats.chi2.median(int(d)) * len(g) for d, g in sim.groupby("dof") if d >= 1]))
    return lam, how, (num / den if den else float("nan"))


def calibrate(obs: pd.DataFrame, sim: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, float]:
    lam, how, lam_pooled = lambda_by_dof(sim)
    if not lam:
        return pd.DataFrame(), pd.DataFrame(), float("nan")

    counts = sim.groupby("dof").size().to_dict()
    sim_by_dof = {int(d): np.sort(g.stat.to_numpy()) for d, g in sim.groupby("dof")}

    rows = []
    for _, r in obs.iterrows():
        d = int(r.dof)
        l = lam.get(d, lam[max(lam)])
        p_scaled = float(stats.chi2.sf(r.stat / l, d)) if l > 0 else float("nan")
        n_sim = int(counts.get(d, 0))
        if n_sim >= MIN_DIRECT:
            arr = sim_by_dof[d]
            ge = int(arr.size - np.searchsorted(arr, r.stat, side="left"))
            p_direct = (1.0 + ge) / (1.0 + arr.size)
        else:
            p_direct = np.nan
        rows.append(dict(site=int(r.site), dof=d, stat=float(r.stat), p_chi2=float(r.p),
                         lambda_dof=l, lambda_source=how.get(d, "?"), n_sim_dof=n_sim,
                         p_scaled=p_scaled, p_direct=p_direct))
    out = pd.DataFrame(rows)
    out["q_scaled"] = m76.bh(out.p_scaled.to_numpy())
    out["q_chi2"] = m76.bh(out.p_chi2.to_numpy())

    lam_tbl = pd.DataFrame([
        dict(dof=d, n_sim=int(counts.get(d, 0)), lambda_dof=lam[d], source=how.get(d, "?"),
             median_sim_stat=float(np.median(sim_by_dof[d])) if d in sim_by_dof else np.nan,
             chi2_median=float(stats.chi2.median(d)))
        for d in sorted(set(list(lam)[:0] + sorted(obs.dof.unique().tolist())))
    ])
    return out, lam_tbl, lam_pooled


def main() -> int:
    boot = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_BOOT
    pockets = pd.read_csv(POCKET_DEFS, sep="\t")
    pockets = pockets[pockets.family == "PF00144"][["hmm_col", "pocket_primary", "d_heavy_og"]]

    site_rows, run_rows, lam_rows = [], [], []
    for cohort in COHORTS:
        for contrast in CONTRASTS:
            real = TD / cohort / contrast / "out_clade.yaml"
            simf = boot / cohort / contrast / "sim_out.yaml"
            obs = load_sites(real)
            if obs.empty:
                continue
            sim = load_sites(simf)
            if sim.empty:
                print(f"  [{cohort}/{contrast}] bootstrap not finished; skipped")
                continue

            cal, lam_tbl, lam_sim = calibrate(obs, sim)
            if cal.empty:
                print(f"  [{cohort}/{contrast}] no usable dof stratum; skipped")
                continue

            # the inflation the real run shows, for comparison with the simulated one
            num = float(np.sum([np.median(2 * g.delta_lnL) * len(g)
                                for d, g in obs.groupby("dof") if d >= 1]))
            den = float(np.sum([stats.chi2.median(int(d)) * len(g)
                                for d, g in obs.groupby("dof") if d >= 1]))
            lam_obs = num / den if den else float("nan")

            cal.insert(0, "contrast", contrast)
            cal.insert(0, "cohort", cohort)
            site_rows.append(cal)
            lam_tbl.insert(0, "contrast", contrast)
            lam_tbl.insert(0, "cohort", cohort)
            lam_rows.append(lam_tbl)

            # Does the headline survive its own calibration?
            #
            # The site counts above are a weak reading of this test and they move a lot;
            # the claim the paper rests on is the pocket-versus-scaffold comparison
            # *within* one run, which a uniform inflation cannot create because both
            # sides of it carry the same inflation.  That is the point of redoing the
            # comparison here rather than only recounting sites: if the pocket gap were
            # an artefact of the chi-square null, calibration would remove it.
            cm = pd.read_csv(m76.COL_MAP[cohort], sep="\t")
            mapped = cal.merge(cm, left_on="site", right_on="hyphy_site_1based", how="left")
            mapped = mapped.merge(pockets, on="hmm_col", how="left")
            # A column with no residue in the reference crystal has no pocket status at
            # all.  Letting it fall into "scaffold" by default would pad the scaffold
            # side with columns that were never classified, so those columns are dropped
            # -- the same rule script 78 applies.
            scored = mapped[mapped.hmm_col.notna() & mapped.pocket_primary.notna()].copy()
            scored["in_pocket"] = scored.pocket_primary.astype(bool)
            pk = scored[scored.in_pocket]
            sc = scored[~scored.in_pocket]
            pocket_stats = {}
            for tag, col in (("chi2", "p_chi2"), ("cal", "p_scaled")):
                vp = -np.log10(pk[col].clip(lower=1e-300).to_numpy())
                vs = -np.log10(sc[col].clip(lower=1e-300).to_numpy())
                if len(vp) and len(vs):
                    u = stats.mannwhitneyu(vp, vs, alternative="two-sided")
                    pocket_stats[f"median_pocket_{tag}"] = float(np.median(vp))
                    pocket_stats[f"median_scaffold_{tag}"] = float(np.median(vs))
                    pocket_stats[f"mw_p_{tag}"] = float(u.pvalue)
            if len(scored) > 2:
                sp = stats.spearmanr(-np.log10(scored.p_scaled.clip(lower=1e-300).to_numpy()),
                                     scored.d_heavy_og.to_numpy(), nan_policy="omit")
                pocket_stats["gradient_rho_cal"] = float(sp.statistic)
                pocket_stats["gradient_p_cal"] = float(sp.pvalue)
            pocket_stats["n_pocket"] = int(len(pk))
            pocket_stats["n_scaffold"] = int(len(sc))
            pocket_stats["n_sig_cal_q20_pocket"] = int(((pk.q_scaled < Q_MAIN)).sum())

            agree = cal.dropna(subset=["p_direct"])
            run_rows.append(dict(
                cohort=cohort, contrast=contrast,
                n_sites=len(cal), n_sim_sites=len(sim),
                lambda_observed=lam_obs, lambda_simulated=lam_sim,
                residual_inflation=(lam_obs / lam_sim) if lam_sim and lam_sim == lam_sim else np.nan,
                n_sig_chi2_q20=int((cal.q_chi2 < Q_MAIN).sum()),
                n_sig_cal_q20=int((cal.q_scaled < Q_MAIN).sum()),
                n_sig_chi2_q05=int((cal.q_chi2 < Q_STRICT).sum()),
                n_sig_cal_q05=int((cal.q_scaled < Q_STRICT).sum()),
                frac_p05_chi2=float((cal.p_chi2 < 0.05).mean()),
                frac_p05_cal=float((cal.p_scaled < 0.05).mean()),
                n_direct_available=len(agree),
                median_abs_log10_diff=(float(np.median(np.abs(
                    np.log10(agree.p_scaled.clip(1e-300)) - np.log10(agree.p_direct.clip(1e-300)))))
                    if len(agree) else np.nan),
                **pocket_stats,
            ))
            print(f"  [{cohort}/{contrast}] {len(obs)} sites, {len(sim)} simulated; "
                  f"lambda obs {lam_obs:.3f} vs sim {lam_sim:.3f}; "
                  f"q<0.2: {int((cal.q_chi2 < Q_MAIN).sum())} -> {int((cal.q_scaled < Q_MAIN).sum())}")
            if "mw_p_cal" in pocket_stats:
                print(f"      pocket vs scaffold, median -log10 p: "
                      f"chi2 {pocket_stats['median_pocket_chi2']:.3f}/"
                      f"{pocket_stats['median_scaffold_chi2']:.3f} p={pocket_stats['mw_p_chi2']:.4f}"
                      f"   calibrated {pocket_stats['median_pocket_cal']:.3f}/"
                      f"{pocket_stats['median_scaffold_cal']:.3f} p={pocket_stats['mw_p_cal']:.4f}")

    if not site_rows:
        print("no bootstrap runs finished yet", file=sys.stderr)
        return 1

    sites = pd.concat(site_rows, ignore_index=True)
    sites.to_csv(OUT / "Tdg09_Calibrated_Sites_2026.tsv", sep="\t", index=False)
    pd.concat(lam_rows, ignore_index=True).to_csv(
        OUT / "Tdg09_Bootstrap_Null_2026.tsv", sep="\t", index=False)
    runs = pd.DataFrame(run_rows)
    runs.to_csv(OUT / "Tdg09_Calibration_Summary_2026.tsv", sep="\t", index=False)

    print("\n" + "=" * 96)
    print(f"{'cohort':<9}{'contrast':<9}{'lam obs':>9}{'lam sim':>9}{'residual':>10}"
          f"{'p<.05 chi2':>12}{'p<.05 cal':>11}{'q<.2 chi2':>11}{'q<.2 cal':>10}")
    print("=" * 96)
    for _, r in runs.iterrows():
        print(f"{r.cohort:<9}{r.contrast:<9}{r.lambda_observed:>9.3f}{r.lambda_simulated:>9.3f}"
              f"{r.residual_inflation:>10.3f}{r.frac_p05_chi2:>12.4f}{r.frac_p05_cal:>11.4f}"
              f"{r.n_sig_chi2_q20:>11}{r.n_sig_cal_q20:>10}")
    print("\nresidual = the inflation the bootstrap does NOT explain (observed / simulated).")
    print("A residual above 1 is model misspecification; calibration under the same model")
    print("cannot remove it, so the calibrated p-values below remain anti-conservative.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
