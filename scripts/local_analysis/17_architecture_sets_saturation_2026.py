#!/usr/bin/env python3
"""dS saturation diagnostics for the architecture-labelled selection sets.

Reuses compute_saturation_and_phi() from scripts/hpc/05_selection/01_build_codon_and_saturation.py (pairwise
Nei-Gojobori pS / dS, Xia's I_SS vs I_SS.c at third codon positions, Bruen's PHI) so the numbers are comparable with
dS_Saturation_And_Xia_Test_2026.tsv.

Input : results/reanalysis_2026/05_selection_pressure/architecture_sets/architecture_selection_tasks{,_shallow}.tsv and each
        set's codon.fna (scripts/local_analysis/16_build_architecture_selection_sets_2026.R)
Output: results/reanalysis_2026/05_selection_pressure/architecture_sets/Architecture_Sets_Saturation_2026.tsv
Run   : python scripts/local_analysis/17_architecture_sets_saturation_2026.py   (numpy, pandas, scipy, ete4)
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SETS = ROOT / "results/reanalysis_2026/05_selection_pressure/architecture_sets"
BUILDER = ROOT / "scripts/hpc/05_selection/01_build_codon_and_saturation.py"


def load_builder():
    spec = importlib.util.spec_from_file_location("build_codon", BUILDER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    b = load_builder()
    tasks = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(SETS.glob("architecture_selection_tasks*.tsv"))])
    rows = []
    for t in tasks.itertuples():
        recs = b.read_fasta(SETS / t.set_id / "codon.fna")
        row = b.compute_saturation_and_phi(t.set_id, t.family, "architecture_set", recs)
        rows.append(row)
        print(t.set_id, {k: row[k] for k in ("median_dS", "pos3_Iss", "pos3_Iss_c_sym", "pos3_unsaturated_sym", "PHI_p")})
    pd.DataFrame(rows).to_csv(SETS / "Architecture_Sets_Saturation_2026.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
