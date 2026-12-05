#!/usr/bin/env python3
"""Habitat and virus type of the viral tips of the ancestral-state trees (Fig. 2 rings).

For every viral tip of asr_architecture/<family>_tip_states.tsv (PF00144, PF00905, PF13354):
  habitat     IMG/VR v4.1 ecosystem path collapsed with habitat_enrichment_2026.habitat_category(); MOSAiC vMAGs
              take the GOLD biosample ecosystem of their metagenome
  virus_type  geNomad class and IMG/VR topology:
                Caudoviricetes, free genome     (tailed phage; topology linear, DTR or ITR)
                Caudoviricetes, provirus        (integrated in a bacterial contig)
                Megaviricetes                   (nucleocytoviruses, including giant-virus MAGs)
                Other / unassigned              (other classes, no class, or no IMG/VR record)
  host_phylum IMG/VR host prediction (GTDB names updated), "Unknown" when absent

Output: results/reanalysis_2026/06_structure_and_ecology/asr_architecture/Viral_Tip_Annotation_2026.tsv
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

if sys.platform.startswith("win"):
    try:
        import openpyxl  # noqa: F401
        import pandas  # noqa: F401
    except ImportError:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        import sbl_config as _cfg

        sys.exit(subprocess.run(_cfg.linux_cmd(_cfg.WSL_PY, _cfg.to_wsl_path(Path(__file__).resolve()),
                                               *sys.argv[1:])).returncode)

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; he = _il.import_module("05_habitat_enrichment_2026")  # noqa: E402

ASR = he.OUT_DIR / "asr_architecture"
FAMILIES = ["PF00144", "PF00905", "PF13354"]


def virus_type(vclass: str, topology: str) -> str:
    if vclass == "Caudoviricetes":
        return "Caudoviricetes, provirus" if topology == "Provirus" else "Caudoviricetes, free genome"
    if vclass == "Megaviricetes":
        return "Megaviricetes"
    return "Other / unassigned"


def main() -> None:
    info = pd.read_excel(he.INFO_XLSX, sheet_name="ALL_information", dtype=str).drop_duplicates("UVIG").set_index("UVIG")
    gold = pd.read_csv(he.GOLD_CACHE, sep="\t", dtype=str).drop_duplicates("taxon_oid").set_index("taxon_oid")
    nb = pd.read_csv(he.NEIGHBORHOODS, sep="\t", usecols=["uid", "genomad_taxonomy"], dtype=str)
    nb["uvig"] = nb["uid"].str.split("|").str[0]
    gtax = nb.drop_duplicates("uvig").set_index("uvig")["genomad_taxonomy"]
    rows = []
    for fam in FAMILIES:
        t = pd.read_csv(ASR / f"{fam}_tip_states.tsv", sep="\t")
        v = t[t["domain"] == "Viral"].copy()
        v["uvig"] = v["tip"].astype(str).str.split("|").str[0]
        rec = info.reindex(v["uvig"])
        has = rec.index.isin(info.index)
        hab = [he.habitat_category(x) if ok else "Unclassified" for x, ok in zip(rec["Ecosystem classification"], has)]
        vcl = [he.rank(x, "c") or "Unassigned" for x in rec["Taxonomic classification"]]
        topo = rec["Topology"].fillna("").tolist()
        host = [he.host_phylum(x) for x in rec["Host taxonomy prediction"]]
        for i, u in enumerate(v["uvig"]):
            if not has[i] and u.upper().startswith("MOSAIC"):  # MOSAiC vMAG: GOLD habitat, geNomad class
                oid = u.split("_")[1] if "_" in u else ""
                hab[i] = he.habitat_category(gold["gold_ecosystem_path"].get(oid, ""))
                lin = str(gtax.get(u, "")).split(";")
                vcl[i] = lin[4] if len(lin) > 4 and lin[4] else ("Caudoviricetes" if str(gtax.get(u, "")).lower()
                                                                  .endswith("caudoviricetes") else "Unassigned")
        vcl = he.apply_lineage_overrides(pd.DataFrame({"uvig": v["uvig"].values, "viral_class": vcl}),
                                         phylum_col=None)["viral_class"].tolist()
        rows.append(pd.DataFrame({"family": fam, "tip": v["tip"].values, "state": v["state"].values,
                                  "habitat": hab, "viral_class": vcl, "topology": topo,
                                  "virus_type": [virus_type(c, tp) for c, tp in zip(vcl, topo)],
                                  "host_phylum": host}))
    out = pd.concat(rows, ignore_index=True)
    out.to_csv(ASR / "Viral_Tip_Annotation_2026.tsv", sep="\t", index=False)
    for fam, d in out.groupby("family", sort=False):
        print(fam, len(d), d["virus_type"].value_counts().to_dict())
        print("   ", d["habitat"].value_counts().to_dict())


if __name__ == "__main__":
    main()
