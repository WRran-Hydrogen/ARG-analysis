#!/usr/bin/env python3
"""Tip states for the ancestral-state reconstruction of SBL protein architecture (input of scripts/hpc/06_asr/asr_architecture.R).

Every tip of the three main-family primary trees (viral nr85 representatives and bacterial references) gets one
architecture state, from its domain architecture and enzymatic class with the rules of
classify_sbl_architecture_2026.classify(), collapsed to six states (Virion_fusion and Surface_lysis_fusion form the
"envelope-interacting fusion" class of the figures; they are kept apart here because virion-structure fusions occur
only in viral tips):
  Hydrolytic             verified hydrolytic SBL
  Virion_fusion          fused to a tail spike / tail fibre carbohydrate-binding module or a tape measure protein
  Surface_lysis_fusion   fused to a cell-surface-binding or lysis / peptidoglycan-hydrolysis module
  Complete_PBP           fused to cell-wall-synthesis modules (transglycosylase, PASTA, PBP domains)
  SBL_only          no co-domain detected
  Other             signalling / sensor modules and other fusions
Viral SBL_only tips whose gene ends within EDGE_BP of a contig end may have lost a fusion partner to the contig
break; they are flagged (edge_truncated) and coded as SBL_only-or-fused in the sensitivity run.

Output: results/reanalysis_2026/06_structure_and_ecology/asr_architecture/<family>_tip_states.tsv
"""

from __future__ import annotations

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

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from classify_sbl_architecture_2026 import MODULE_MAP, classify  # noqa: E402

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
CUR = RES / "01_curation_and_context"
TREES = RES / "03_primary_trees"
OUT = RES / "06_structure_and_ecology" / "asr_architecture"
FAMILIES = ["PF00144", "PF00905", "PF13354"]
EDGE_BP = 1000
COLLAPSE = {"Verified hydrolytic SBL": "Hydrolytic", "Virion structure": "Virion_fusion",
            "Lysis / peptidoglycan hydrolysis": "Surface_lysis_fusion", "Cell-surface binding": "Surface_lysis_fusion",
            "Cell-wall synthesis (PBP)": "Complete_PBP", "SBL domain only": "SBL_only",
            "Signalling / sensor": "Other", "Other fusion": "Other"}


def main() -> None:
    modules = dict(pd.read_csv(MODULE_MAP, sep="\t")[["acc", "module"]].itertuples(index=False))
    vir = pd.read_csv(CUR / "Final_Viral_SBL_Catalog.tsv", sep="\t", low_memory=False).drop_duplicates("uid").set_index("uid")
    bac = pd.read_csv(CUR / "Final_Bacterial_TripleSource_Catalog.tsv", sep="\t", low_memory=False).drop_duplicates("uid").set_index("uid")
    nb = pd.read_csv(CUR / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv", sep="\t", low_memory=False,
                     usecols=["uid", "contig_length_bp", "sbl_start_bp", "sbl_end_bp"]).drop_duplicates("uid").set_index("uid")
    OUT.mkdir(parents=True, exist_ok=True)
    for fam in FAMILIES:
        tips = re.findall(r"[(,]([^(),:]+):", (TREES / f"{fam}.primary.rooted.treefile").read_text())
        rows = []
        for t in tips:
            viral = t in vir.index
            rec = vir.loc[t] if viral else bac.loc[t]
            cls, codom = classify(fam, str(rec.get("domain_architecture") or ""), str(rec.get("enzymatic_validation_class") or ""), modules)
            state = COLLAPSE[cls]
            edge = False
            if viral and state == "SBL_only" and t in nb.index:
                r = nb.loc[t]
                try:
                    dist = min(float(r["sbl_start_bp"]), float(r["contig_length_bp"]) - float(r["sbl_end_bp"]))
                    edge = dist < EDGE_BP
                except (TypeError, ValueError):
                    edge = False
            rows.append({"tip": t, "domain": "Viral" if viral else "Bacterial", "state": state,
                         "architecture_class": cls, "co_domains": codom, "edge_truncated": edge})
        df = pd.DataFrame(rows)
        df.to_csv(OUT / f"{fam}_tip_states.tsv", sep="\t", index=False)
        print(fam, len(df), "tips")
        print(pd.crosstab(df["state"], df["domain"]).to_string())
        print("  viral SBL_only near a contig end:", int(df["edge_truncated"].sum()))


if __name__ == "__main__":
    main()
