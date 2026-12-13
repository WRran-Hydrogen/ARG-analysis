#!/usr/bin/env python3
"""Fig 4B: residue composition at selected HMM columns, split by ASR tip state inside a Contrast-FEL set.

Fig4B_Subsite_Composition_2026.tsv gives the subsite columns (PF13354 cols 185, 203) only for the pooled
Contrast-FEL groups (all 14 fused viral tips vs 30 matched bacterial tips). This script splits the same
set by tip state (id_map.tsv), so that virion-fusion and envelope / lytic tips are shown apart and every
row of the PF13354 panel comes from one set of sequences.

Input : results/reanalysis_2026/05_selection_pressure/architecture_sets/<set>/{codon.fna,id_map.tsv,col_map.tsv}
Output: results/reanalysis_2026/07_structure_fig4/panelABC_metrics/Fig4B_Subsite_By_TipState_2026.tsv
"""
from __future__ import annotations

import os
import sys
from collections import Counter
from pathlib import Path

if sys.platform.startswith("win"):
    try:
        import pandas  # noqa: F401
        from Bio.Seq import Seq  # noqa: F401
    except ImportError:  # default Windows Python lacks pandas / Biopython: re-run inside WSL (python from config/local.env)
        import subprocess

        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        import sbl_config as _cfg

        sys.exit(subprocess.run(_cfg.linux_cmd(_cfg.WSL_PY, _cfg.to_wsl_path(Path(__file__).resolve()),
                                               *sys.argv[1:])).returncode)

import pandas as pd
from Bio.Seq import Seq

REPO = Path(__file__).resolve().parents[2]
SETS_DIR = REPO / "results" / "reanalysis_2026" / "05_selection_pressure" / "architecture_sets"
OUT = REPO / "results" / "reanalysis_2026" / "07_structure_fig4" / "panelABC_metrics" / "Fig4B_Subsite_By_TipState_2026.tsv"

TARGETS = {
    "PF13354_Fused": [185, 203, 204, 205, 206],
    "PF00144_VirionFusion_bact": [285, 286, 287],
}
# same classes as 32_fig4_panelABC_metrics_2026.py
AA_TO_CHEM_CLASS = {
    "S": "Hydroxyl", "T": "Hydroxyl",
    "H": "Basic", "K": "Basic", "R": "Basic",
    "D": "Acidic", "E": "Acidic",
    "N": "Amide", "Q": "Amide",
    "I": "Hydrophobic", "V": "Hydrophobic", "L": "Hydrophobic",
    "F": "Hydrophobic", "W": "Hydrophobic", "A": "Hydrophobic", "M": "Hydrophobic",
    "G": "Glycine",
    "P": "Proline",
}


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


rows = []
for set_id, cols in TARGETS.items():
    d = SETS_DIR / set_id
    seqs = read_fasta(d / "codon.fna")
    ids = pd.read_csv(d / "id_map.tsv", sep="\t")
    cmap = pd.read_csv(d / "col_map.tsv", sep="\t")
    site_of = dict(zip(cmap["hmm_col"], cmap["hyphy_site_1based"]))
    missing = set(ids["hyphy_id"]) - set(seqs)
    if missing:
        raise SystemExit(f"{set_id}: {len(missing)} ids missing from codon.fna")
    for (domain, state), grp in ids.groupby(["domain", "state"]):
        for col in cols:
            site = int(site_of[col])
            aas = []
            for sid in grp["hyphy_id"]:
                codon = seqs[sid][3 * (site - 1): 3 * site].upper()
                if len(codon) == 3 and set(codon) <= set("ACGT"):
                    aa = str(Seq(codon).translate())
                    if aa != "*":
                        aas.append(aa)
            cnt = Counter(aas)
            comp = ";".join(f"{a}:{n}" for a, n in sorted(cnt.items(), key=lambda x: (-x[1], x[0])))
            by_chem = Counter()
            for a, n in cnt.items():
                by_chem[AA_TO_CHEM_CLASS.get(a, "Other")] += n
            for chem, n in by_chem.items():
                rows.append({
                    "family": set_id.split("_")[0], "set_id": set_id, "domain": domain, "state": state,
                    "n_tips": len(grp), "hmm_col": col, "hyphy_site": site, "n_residues": len(aas),
                    "composition": comp, "chem_class": chem, "count": n,
                    "proportion": round(n / len(aas), 4) if aas else float("nan"),
                })

out = pd.DataFrame(rows).sort_values(["set_id", "hmm_col", "domain", "state", "chem_class"])
out.to_csv(OUT, sep="\t", index=False)
print(out.drop_duplicates(["set_id", "domain", "state", "hmm_col"])[
    ["set_id", "domain", "state", "n_tips", "hmm_col", "n_residues", "composition"]].to_string(index=False))
