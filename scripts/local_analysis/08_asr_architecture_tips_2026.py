#!/usr/bin/env python3
"""Tip states for the ancestral-state reconstruction of SBL protein architecture (input of scripts/hpc/06_asr/01_asr_architecture.R).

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
Partial ORFs: a viral gene that ends within PARTIAL_BP of a contig end has no start (N-terminal end) or stop codon
(C-terminal end) inside the contig, so its protein is incomplete (partial_orf = N / C / NC). The QC of the curated
catalog checks only the coverage of the SBL domain, so such genes pass it. A partial SBL_only tip may have lost its
fusion partner to the contig break and its architecture is unknown: it is flagged asr_exclude and treated as missing
data by scripts/hpc/06_asr/01_asr_architecture.R (equal tip likelihood for every state, no state change counted on its
terminal branch) and left out of the architecture-labelled HyPhy sets. Partial tips with a detected fusion partner keep
their state. edge_truncated (gene ends within EDGE_BP of a contig end) is kept for reference only.
Viral-evidence QC (2026-12-02): a viral tip that fails viral_qc_pass in the catalog
(scripts/hpc/02_genomic_context/05_viral_evidence_qc.py) is flagged qc_exclude and also asr_exclude, so it is missing
data in the same way (its architecture is not used, no change on its terminal branch is counted, the node numbering of
the tree is kept). It keeps domain Viral, so it neither splits nor creates an all-viral clade on its own.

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
import importlib as _il; _m = _il.import_module("03_classify_sbl_architecture_2026"); MODULE_MAP, classify = _m.MODULE_MAP, _m.classify  # noqa: E402

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
CUR = RES / "01_curation_and_context"
TREES = RES / "03_primary_trees"
OUT = RES / "06_structure_and_ecology" / "asr_architecture"
FAMILIES = ["PF00144", "PF00905", "PF13354"]
EDGE_BP = 1000
PARTIAL_BP = 3
COLLAPSE = {"Verified hydrolytic SBL": "Hydrolytic", "Virion structure": "Virion_fusion",
            "Lysis / peptidoglycan hydrolysis": "Surface_lysis_fusion", "Cell-surface binding": "Surface_lysis_fusion",
            "Cell-wall synthesis (PBP)": "Complete_PBP", "SBL domain only": "SBL_only",
            "Signalling / sensor": "Other", "Other fusion": "Other"}


def main() -> None:
    modules = dict(pd.read_csv(MODULE_MAP, sep="\t")[["acc", "module"]].itertuples(index=False))
    vir = pd.read_csv(CUR / "Final_Viral_SBL_Catalog.tsv", sep="\t", low_memory=False).drop_duplicates("uid").set_index("uid")
    bac = pd.read_csv(CUR / "Final_Bacterial_TripleSource_Catalog.tsv", sep="\t", low_memory=False).drop_duplicates("uid").set_index("uid")
    nb = pd.read_csv(CUR / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv", sep="\t", low_memory=False,
                     usecols=["uid", "contig_length_bp", "sbl_start_bp", "sbl_end_bp", "sbl_strand"]).drop_duplicates("uid").set_index("uid")
    OUT.mkdir(parents=True, exist_ok=True)
    for fam in FAMILIES:
        tips = re.findall(r"[(,]([^(),:]+):", (TREES / f"{fam}.primary.rooted.treefile").read_text())
        rows = []
        for t in tips:
            viral = t in vir.index
            rec = vir.loc[t] if viral else bac.loc[t]
            cls, codom = classify(fam, str(rec.get("domain_architecture") or ""), str(rec.get("enzymatic_validation_class") or ""), modules)
            state = COLLAPSE[cls]
            edge, partial = False, ""
            if viral and t in nb.index:
                r = nb.loc[t]
                try:
                    d5 = float(r["sbl_start_bp"]) - 1
                    d3 = float(r["contig_length_bp"]) - float(r["sbl_end_bp"])
                    plus = str(r["sbl_strand"]).strip() in ("1", "1.0", "+")
                    dn, dc = (d5, d3) if plus else (d3, d5)
                    partial = ("N" if dn <= PARTIAL_BP else "") + ("C" if dc <= PARTIAL_BP else "")
                    edge = state == "SBL_only" and min(d5, d3) < EDGE_BP
                except (TypeError, ValueError):
                    pass
            qc = viral and str(rec.get("viral_qc_pass", "True")) == "False"
            part = viral and state == "SBL_only" and partial != ""
            rows.append({"tip": t, "domain": "Viral" if viral else "Bacterial", "state": state,
                         "architecture_class": cls, "co_domains": codom, "edge_truncated": edge,
                         "partial_orf": partial, "qc_exclude": qc, "asr_exclude": part or qc,
                         "asr_exclude_reason": ";".join([x for x, f in (("partial_orf", part), ("viral_qc", qc)) if f])})
        df = pd.DataFrame(rows)
        df.to_csv(OUT / f"{fam}_tip_states.tsv", sep="\t", index=False)
        print(fam, len(df), "tips")
        print(pd.crosstab(df["state"], df["domain"]).to_string())
        print("  viral SBL_only near a contig end:", int(df["edge_truncated"].sum()),
              "| partial ORFs (all states):", int((df["partial_orf"] != "").sum()),
              "| excluded from ASR:", int(df["asr_exclude"].sum()), "(viral QC:", int(df["qc_exclude"].sum()), ")")


if __name__ == "__main__":
    main()
