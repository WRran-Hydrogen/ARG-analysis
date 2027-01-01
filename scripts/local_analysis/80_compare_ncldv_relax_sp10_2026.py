#!/usr/bin/env python
"""Ten-start audit of the NCLDV RELAX runs: does K survive a harder optimiser search?

Why this exists
---------------
RELAX's K is estimated by numerical optimisation, and the model is known to be
sensitive to where that optimisation starts; this is why HyPhy offers
--starting-points and why Methods 4.6 re-audited the architecture sets of Figure 3
with ten starts (Slurm job 5511446).

The NCLDV sets never got that audit.  `RELAX_EXTRA` is empty at every invocation of
64_run_ncldv_hyphy_2026.sh, so every K reported for the giant-virus panel -- the
K = 1.374 that the headline rests on included -- comes from a single fit.  HyPhy's
own `unreliable_K` flag is False on all of them, but that flag tests whether the
likelihood surface is flat at the optimum found, not whether a different start
finds a better optimum somewhere else.

This script reads the single-start fit and the ten-start fit side by side and
reports both, with the better-likelihood fit named.  It changes nothing: the
single-start JSONs are left as they are, and the ten-start fits are written
beside them as relax_sp10_<run_id>.json by scripts/hpc/09_revision.

What counts as agreement
------------------------
The ten-start fit should find a likelihood at least as high as the single-start
fit; a *lower* one means the extra starts all landed worse, which happens and is
not an error.  What matters for the paper is whether the two fits tell the same
story: same sign of K - 1, and the same verdict at the p-value cutoff.  A run
where they disagree has to be reported as it is, not quietly replaced with the
one that reads better, so `selected_source` names the higher-likelihood fit and
`verdict_changed` says whether the conclusion moved.

How many searches there are
---------------------------
Three, not two.  The ten-start audit was submitted to Slurm (array 5541228) and
also run here when that queue was five days deep; the queue then cleared and both
finished, so every run has a single-start fit, a local ten-start fit, and a
cluster ten-start fit.  HyPhy perturbs its starting values randomly, so the two
ten-start searches are genuinely independent -- they land on different optima,
and neither dominates the other.  That is the point of keeping all three.

Why there is a separate best-optimum p-value
--------------------------------------------
A likelihood-ratio test compares the best fit of each model, and "best" means the
highest likelihood anyone found -- it does not mean "whatever one run reported".
Each run is a search of the same two surfaces, so for each model we keep the
highest optimum any search found and recompute LRT = 2(lnL_alt - lnL_null) on 1 df.
This matters because the searches do not win or lose together: one can find a
better alternative and a worse null than another, and then its own reported
p-value is built from a mismatched pair.  Both failure directions occur here, so
no single run's p-value is quotable on its own.  `p_best` is the value to quote,
and `best_source` records which search supplied each half of it.

Usage:  python scripts/local_analysis/80_compare_ncldv_relax_sp10_2026.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[2]
SETS = ROOT / "results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/sets"
OUT = ROOT / "results/reanalysis_2026/09_revision_panels_2026"

RUNS = [
    ("PF00144_NCLDV_tiponly", "NCLDVvsBact", "tip-only", "NCLDV vs Bacterial"),
    ("PF00144_NCLDV_tiponly", "NCLDVvsPhage", "tip-only", "NCLDV vs Phage"),
    ("PF00144_NCLDV_tiponly", "PhageVsBact", "tip-only", "Phage vs Bacterial (control)"),
    ("PF00144_NCLDV", "NCLDVvsBact", "maximal-clade", "NCLDV vs Bacterial"),
    ("PF00144_NCLDV", "NCLDVvsPhage", "maximal-clade", "NCLDV vs Phage"),
    ("PF00144_NCLDV_shallow", "NCLDVvsPhage", "shallow", "NCLDV vs Phage"),
]
P_CUT = 0.05


def read_relax(path: Path) -> dict | None:
    if not path.exists() or path.stat().st_size == 0:
        return None
    with open(path) as fh:
        j = json.load(fh)
    tr = j.get("test results", {})
    alt = j.get("fits", {}).get("RELAX alternative", {})
    null = j.get("fits", {}).get("RELAX null", {})
    rd = alt.get("Rate Distributions", {})

    def omega_classes(side: str) -> list[tuple[float, float]]:
        """(omega, weight) per class, in the order RELAX reports them."""
        d = rd.get(side, {})
        out = []
        for k in sorted(d, key=lambda x: str(x)):
            c = d[k]
            if isinstance(c, dict) and "omega" in c:
                out.append((float(c["omega"]), float(c.get("proportion", float("nan")))))
        return out

    test_w = omega_classes("Test")
    ref_w = omega_classes("Reference")
    return {
        "K": float(tr.get("relaxation or intensification parameter", float("nan"))),
        "LRT": float(tr.get("LRT", float("nan"))),
        "p": float(tr.get("p-value", float("nan"))),
        "logL_alt": float(alt.get("Log Likelihood", float("nan"))),
        "logL_null": float(null.get("Log Likelihood", float("nan"))),
        "w3_test": test_w[-1][0] if test_w else float("nan"),
        "w3_ref": ref_w[-1][0] if ref_w else float("nan"),
        "n_omega_test": len(test_w),
    }


SOURCES = [("1start", "relax_{run}.json"),
           ("sp10", "relax_sp10_{run}.json"),
           ("sp10hpc", "relax_sp10hpc_{run}.json")]


def main() -> int:
    rows, missing = [], []
    for set_id, run_id, block, label in RUNS:
        d = SETS / set_id
        got = {tag: read_relax(d / pat.format(run=run_id)) for tag, pat in SOURCES}
        got = {k: v for k, v in got.items() if v is not None}
        one = got.get("1start")
        ten = got.get("sp10")
        if one is None:
            print(f"  missing single-start fit for {set_id} {run_id}", file=sys.stderr)
            continue
        if ten is None:
            missing.append(f"{set_id}/{run_id}")
            rows.append(dict(block=block, set_id=set_id, run_id=run_id, contrast=label,
                             K_1start=one["K"], p_1start=one["p"], LRT_1start=one["LRT"],
                             logL_1start=one["logL_alt"], w3_test_1start=one["w3_test"],
                             K_sp10=None, p_sp10=None, LRT_sp10=None, logL_sp10=None,
                             w3_test_sp10=None, delta_logL=None, delta_K=None,
                             selected_source="relax.json (sp10 not finished)",
                             same_direction=None, verdict_changed=None))
            continue
        d_logL = ten["logL_alt"] - one["logL_alt"]
        better = "relax_sp10.json" if d_logL > 0 else "relax.json"
        same_dir = (one["K"] > 1) == (ten["K"] > 1)
        changed = (one["p"] < P_CUT) != (ten["p"] < P_CUT)
        # Per-model maximum across the two searches -- see "Why there is a third
        # p-value" above.  Each half is taken independently, so p_best can be
        # weaker than BOTH reported p-values when one run got a good alternative
        # on a bad null.
        alt_tag = max(got, key=lambda t: got[t]["logL_alt"])
        null_tag = max(got, key=lambda t: got[t]["logL_null"])
        best_alt = got[alt_tag]["logL_alt"]
        best_null = got[null_tag]["logL_null"]
        lrt_best = max(2.0 * (best_alt - best_null), 0.0)
        p_best = float(chi2.sf(lrt_best, 1))
        K_best = got[alt_tag]["K"]
        best_source = f"alt={alt_tag}, null={null_tag}"
        rows.append(dict(
            block=block, set_id=set_id, run_id=run_id, contrast=label,
            K_1start=one["K"], p_1start=one["p"], LRT_1start=one["LRT"],
            logL_1start=one["logL_alt"], w3_test_1start=one["w3_test"],
            K_sp10=ten["K"], p_sp10=ten["p"], LRT_sp10=ten["LRT"],
            logL_sp10=ten["logL_alt"], w3_test_sp10=ten["w3_test"],
            K_sp10hpc=got["sp10hpc"]["K"] if "sp10hpc" in got else None,
            p_sp10hpc=got["sp10hpc"]["p"] if "sp10hpc" in got else None,
            logL_sp10hpc=got["sp10hpc"]["logL_alt"] if "sp10hpc" in got else None,
            logL_null_sp10hpc=got["sp10hpc"]["logL_null"] if "sp10hpc" in got else None,
            n_searches=len(got),
            logL_null_1start=one["logL_null"], logL_null_sp10=ten["logL_null"],
            delta_logL=d_logL, delta_logL_null=ten["logL_null"] - one["logL_null"],
            delta_K=ten["K"] - one["K"],
            K_best=K_best, LRT_best=lrt_best, p_best=p_best, best_source=best_source,
            selected_source=better, same_direction=same_dir, verdict_changed=changed))

    if not rows:
        print("nothing to compare", file=sys.stderr)
        return 1
    df = pd.DataFrame(rows)
    path = OUT / "NCLDV_RELAX_SP10_Comparison_2026.tsv"
    df.to_csv(path, sep="\t", index=False)
    print(f"wrote {path}\n")

    hdr = f"{'block':<14}{'contrast':<30}{'K 1start':>10}{'K sp10':>9}{'dK':>8}{'p 1start':>11}{'p sp10':>11}{'dlogL':>9}"
    print(hdr)
    print("-" * len(hdr))
    for _, r in df.iterrows():
        if r.K_sp10 is None or pd.isna(r.K_sp10):
            print(f"{r.block:<14}{r.contrast:<30}{r.K_1start:>10.3f}{'pending':>9}{'':>8}"
                  f"{r.p_1start:>11.2e}{'':>11}{'':>9}")
            continue
        print(f"{r.block:<14}{r.contrast:<30}{r.K_1start:>10.3f}{r.K_sp10:>9.3f}"
              f"{r.delta_K:>+8.3f}{r.p_1start:>11.2e}{r.p_sp10:>11.2e}{r.delta_logL:>+9.3f}")

    done = df[df.K_sp10.notna()]
    if len(done):
        print()
        flipped = done[done.verdict_changed.astype(bool)]
        turned = done[~done.same_direction.astype(bool)]
        print(f"runs audited: {len(done)}/{len(df)}")
        print(f"  conclusion changed at p < {P_CUT}: {len(flipped)}"
              + ("" if not len(flipped) else "  -> " + ", ".join(
                  f"{r.set_id}/{r.run_id}" for _, r in flipped.iterrows())))
        print(f"  K changed side of 1: {len(turned)}"
              + ("" if not len(turned) else "  -> " + ", ".join(
                  f"{r.set_id}/{r.run_id}" for _, r in turned.iterrows())))
        worse = done[done.delta_logL < 0]
        print(f"  ten starts found a WORSE optimum than one start: {len(worse)}"
              " (expected sometimes; not an error)")
        print(f"  largest |K| move: {done.delta_K.abs().max():.4f}")

        print("\nBest optimum found per model (the value to quote):")
        h2 = (f"{'block':<14}{'contrast':<30}{'p 1start':>11}{'p sp10':>11}{'p hpc':>11}"
              f"{'p best':>11}{'K best':>9}  built from")
        print(h2)
        print("-" * len(h2))
        for _, r in done.iterrows():
            phpc = "n/a" if r.p_sp10hpc is None or pd.isna(r.p_sp10hpc) else f"{r.p_sp10hpc:.2e}"
            print(f"{r.block:<14}{r.contrast:<30}{r.p_1start:>11.2e}{r.p_sp10:>11.2e}{phpc:>11}"
                  f"{r.p_best:>11.2e}{r.K_best:>9.3f}  {r.best_source}")
        moved = done[(done.p_best > 10 * done.p_1start) | (done.p_1start > 10 * done.p_best)]
        print(f"  p moved by more than 10x against the published value: {len(moved)}"
              + ("" if not len(moved) else "  -> " + ", ".join(
                  f"{r.set_id}/{r.run_id} ({r.p_1start:.2e} -> {r.p_best:.2e})"
                  for _, r in moved.iterrows())))
        still = done[done.p_best < P_CUT]
        print(f"  still significant at p < {P_CUT} on the best optimum: {len(still)}/{len(done)}")
    if missing:
        print(f"\nnot yet finished: {', '.join(missing)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
