#!/usr/bin/env python3
"""Carrier strata of the viral SBL loci: integrated (prophage / endogenised) vs free particle.

Every statement Figs. 1-3 make about selection on the viral SBL domain pools two kinds of
observation that a metagenome reports differently: a UViG excised from a longer host contig
(an integrated prophage region) and a UViG that is the whole contig (a free virus genome).
This script attaches that label to every curated viral SBL locus, on two levels, and records
how far independent evidence channels agree.

Levels
  observation level  one label per locus, from the IMG/VR v4.1 `Topology` field of
                     data/metadata/information.xlsx:
                       Provirus                         -> Integrated
                       Linear / Concatemer              -> Free (whole-contig virus)
                       Direct / Inverted terminal repeat-> Free, terminal repeats (complete packaged genome)
                       GVMAG                            -> giant-virus MAG, no topology statement
                     Loci whose UViG carries Nucleocytoviricota taxonomy are set to `NCLDV`
                     whatever their topology: a nucleocytovirus contig is not a prophage, so the
                     prokaryotic integrated/free dichotomy does not apply to it (Section 4.7).
                     MOSAiC vMAGs have no contig context and stay `Unscored`.
  lineage level      one label per `mmseqs85` cluster, because the trees and every HyPhy set hold
                     one representative per cluster. A cluster is `Integrated_lineage` when
                     >= 70 % of its scored sequences are Provirus, `Free_lineage` when <= 30 %,
                     and `Mixed_lineage` in between -- the expected state of a temperate phage,
                     which a metagenome assembles both ways.

Independent corroboration (none of it used to build the labels, all of it reported):
  provirus_interval_used / host_gene_check_basis / genomad_topology  our own geNomad 1.7 + CheckV
      1.0.3 provirus calls from Phase 2 (Section 3)
  n_recomb_lysogeny_in_region / flanked_recomb_lysogeny_any          integrase / recombinase /
      lysogeny genes among the five ORFs on each side (annotation text; MGE background only)

Inputs : data/metadata/information.xlsx (sheet ALL_information)
         results/reanalysis_2026/01_curation_and_context/Final_Viral_SBL_Catalog.tsv
         results/reanalysis_2026/01_curation_and_context/Phase2_Viral_Genomic_Neighborhoods_Full.tsv
         results/reanalysis_2026/06_structure_and_ecology/Viral_SBL_Architecture_Classes_2026.tsv
         results/reanalysis_2026/06_structure_and_ecology/UViG_Viral_Lineage_Map_2026.tsv
Outputs: results/reanalysis_2026/09_revision_panels_2026/carrier_strata/
           Viral_Carrier_Strata_2026.tsv          one row per curated viral locus
           Viral_Carrier_Lineages_2026.tsv        one row per mmseqs85 cluster
           Carrier_Strata_By_Architecture_2026.tsv
           Carrier_Strata_Agreement_2026.tsv      IMG/VR call vs our own provirus call
           Carrier_Strata_Summary_2026.txt
Run    : .pixi/envs/default/bin/python scripts/local_analysis/58_build_viral_carrier_strata_2026.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

BASE = Path(__file__).resolve().parents[2]
CUR = BASE / "results/reanalysis_2026/01_curation_and_context"
ECO = BASE / "results/reanalysis_2026/06_structure_and_ecology"
OUT = BASE / "results/reanalysis_2026/09_revision_panels_2026/carrier_strata"

INT_CONSENSUS = 0.70  # cluster is an integrated lineage at >= this share of Provirus observations

FREE_TR = ("Direct terminal repeat", "Inverted terminal repeat")
FREE_WHOLE = ("Linear", "Concatemer")


def observation_stratum(topology: str) -> str:
    if topology == "Provirus":
        return "Integrated"
    if topology in FREE_TR:
        return "Free_terminal_repeat"
    if topology in FREE_WHOLE:
        return "Free_whole_contig"
    if topology == "GVMAG":
        return "GVMAG"
    return "Unscored"


def lineage_stratum(frac_int: float) -> str:
    if frac_int >= INT_CONSENSUS:
        return "Integrated_lineage"
    if frac_int <= 1.0 - INT_CONSENSUS:
        return "Free_lineage"
    return "Mixed_lineage"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    info = (pd.read_excel(BASE / "data/metadata/information.xlsx", sheet_name="ALL_information", dtype=str)
            .drop_duplicates("UVIG").set_index("UVIG"))
    coord_col = next(c for c in info.columns if c.startswith("Coordinates"))

    cat = pd.read_csv(CUR / "Final_Viral_SBL_Catalog.tsv", sep="\t", low_memory=False)
    arch = pd.read_csv(ECO / "Viral_SBL_Architecture_Classes_2026.tsv", sep="\t", low_memory=False)
    umap = pd.read_csv(ECO / "UViG_Viral_Lineage_Map_2026.tsv", sep="\t")
    p2 = pd.read_csv(CUR / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv", sep="\t", low_memory=False,
                     usecols=["uid", "provirus_interval_used", "host_gene_check_basis", "genomad_topology",
                              "n_recomb_lysogeny_in_region", "flanked_recomb_lysogeny_any",
                              "contig_length_bp", "min_dist_to_viral_boundary_bp",
                              "total_orfs_on_contig", "checkv_viral_genes", "checkv_host_genes",
                              "checkv_quality", "genomad_virus_score", "n_genomad_hallmark_in_region"])

    keep = ["uid", "source", "family", "architecture_class", "main_text", "enzymatic_validation_class"]
    d = arch[keep].copy()
    d["main_text"] = d["main_text"].astype(str).str.lower().eq("true")
    d = d.merge(cat[["uid", "mmseqs85_cluster_id", "viral_nr85_rep_uid", "in_viral_nr85_rep",
                     "viral_cluster_size", "viral_origin_tier", "viral_qc_pass", "motif1_SXXK_hmm",
                     "motif2_class", "motif3_KTG_hmm"]], on="uid", how="left")
    d = d.merge(p2, on="uid", how="left")
    d["uvig"] = d["uid"].str.split("|").str[0]

    lin = umap.drop_duplicates("uvig").set_index("uvig")
    d["viral_phylum"] = lin["viral_phylum"].reindex(d["uvig"]).fillna("NoRecord").values
    d["viral_class"] = lin["viral_class"].reindex(d["uvig"]).fillna("NoRecord").values
    d["imgvr_topology"] = info["Topology"].reindex(d["uvig"]).fillna("").values
    d["imgvr_coordinates_whole"] = (info[coord_col].reindex(d["uvig"]).fillna("")
                                    .str.lower().eq("whole").values)
    d["imgvr_host_prediction"] = info["Host taxonomy prediction"].reindex(d["uvig"]).fillna("").values
    d["imgvr_ecosystem"] = info["Ecosystem classification"].reindex(d["uvig"]).fillna("").values

    d["carrier_observation"] = [observation_stratum(t) for t in d["imgvr_topology"]]
    # a nucleocytovirus contig is not a prophage: topology carries no integrated/free statement there
    d.loc[d["viral_phylum"] == "Nucleocytoviricota", "carrier_observation"] = "NCLDV"
    d["carrier_free_or_integrated"] = d["carrier_observation"].map(
        {"Integrated": "Integrated", "Free_whole_contig": "Free", "Free_terminal_repeat": "Free"}).fillna("")

    # ---- lineage level over the main-text cohort ------------------------------------------------
    mt = d[d["main_text"]].copy()
    scored = mt[mt["carrier_free_or_integrated"] != ""]
    g = scored.groupby("mmseqs85_cluster_id")["carrier_free_or_integrated"]
    clus = pd.DataFrame({
        "n_scored": g.size(),
        "n_integrated": g.apply(lambda s: int((s == "Integrated").sum())),
    })
    clus["frac_integrated"] = clus["n_integrated"] / clus["n_scored"]
    clus["carrier_lineage"] = [lineage_stratum(f) for f in clus["frac_integrated"]]
    sz = mt.groupby("mmseqs85_cluster_id").size().rename("n_main_text")
    fam = mt.drop_duplicates("mmseqs85_cluster_id").set_index("mmseqs85_cluster_id")["family"]
    clus = clus.join(sz).join(fam.rename("family"))
    clus.index.name = "mmseqs85_cluster_id"

    cl_map = clus["carrier_lineage"].to_dict()
    d["carrier_lineage"] = [cl_map.get(c, "Unscored_lineage") for c in d["mmseqs85_cluster_id"]]
    d.loc[d["viral_phylum"] == "Nucleocytoviricota", "carrier_lineage"] = "NCLDV"
    d["cluster_frac_integrated"] = clus["frac_integrated"].reindex(d["mmseqs85_cluster_id"]).values
    mt = d[d["main_text"]].copy()  # refresh with the lineage columns

    # ---- corroboration --------------------------------------------------------------------------
    own = (d["provirus_interval_used"].astype(str).str.lower().eq("true")
           | d["genomad_topology"].eq("Provirus")
           | d["host_gene_check_basis"].isin(["genomad_provirus_skip", "checkv_viral_region"]))
    d["own_provirus_call"] = own
    d["lysogeny_gene_in_region"] = pd.to_numeric(d["n_recomb_lysogeny_in_region"], errors="coerce").fillna(0) > 0
    mt = d[d["main_text"]].copy()  # refresh with the corroboration columns

    # Orthogonal channels, none of which built the label. Binary ones get a two-sided Fisher test,
    # continuous ones a two-sided Mann-Whitney, Integrated against Free, on the main-text cohort.
    s = mt[mt["carrier_free_or_integrated"] != ""].copy()
    s["checkv_host_gene_present"] = pd.to_numeric(s["checkv_host_genes"], errors="coerce").fillna(0) > 0
    s["genomad_hallmark_present"] = pd.to_numeric(s["n_genomad_hallmark_in_region"], errors="coerce").fillna(0) > 0
    s["checkv_high_or_complete"] = s["checkv_quality"].isin(["High-quality", "Complete"])
    is_int = s["carrier_free_or_integrated"].eq("Integrated")
    agree = []
    for col, label in (("own_provirus_call", "own geNomad/CheckV provirus interval"),
                       ("lysogeny_gene_in_region", "integrase/recombinase/lysogeny gene within 5 ORFs"),
                       ("genomad_hallmark_present", "geNomad virus hallmark in region"),
                       ("checkv_host_gene_present", "CheckV host gene on the contig"),
                       ("checkv_high_or_complete", "CheckV High-quality or Complete")):
        a = int(s.loc[is_int, col].sum()); b = int(is_int.sum()) - a
        c = int(s.loc[~is_int, col].sum()); e = int((~is_int).sum()) - c
        orr, p = fisher_exact([[a, b], [c, e]])
        agree.append({"channel": label, "kind": "binary", "n_integrated": int(is_int.sum()),
                      "n_free": int((~is_int).sum()), "integrated_value": f"{a} ({100*a/max(is_int.sum(),1):.1f}%)",
                      "free_value": f"{c} ({100*c/max((~is_int).sum(),1):.1f}%)",
                      "effect": f"OR = {orr:.2f}", "p_value": p})
    for col, label in (("contig_length_bp", "contig length (bp)"),
                       ("total_orfs_on_contig", "ORFs on the contig"),
                       ("checkv_viral_genes", "CheckV viral genes on the contig"),
                       ("min_dist_to_viral_boundary_bp", "distance to the viral-region boundary (bp)")):
        x = pd.to_numeric(s.loc[is_int, col], errors="coerce").dropna()
        y = pd.to_numeric(s.loc[~is_int, col], errors="coerce").dropna()
        _, p = mannwhitneyu(x, y) if len(x) > 5 and len(y) > 5 else (None, float("nan"))
        agree.append({"channel": label, "kind": "continuous", "n_integrated": len(x), "n_free": len(y),
                      "integrated_value": f"median {x.median():.0f}", "free_value": f"median {y.median():.0f}",
                      "effect": f"ratio of medians {x.median()/max(y.median(),1e-9):.2f}", "p_value": p})
    agree = pd.DataFrame(agree)

    by_arch = pd.crosstab(mt["architecture_class"], mt["carrier_observation"]).reset_index()
    by_arch_lineage = pd.crosstab(mt["architecture_class"], mt["carrier_lineage"]).reset_index()
    by_arch = by_arch.merge(by_arch_lineage, on="architecture_class", suffixes=("_seq", "_lineage"))

    cols = ["uid", "uvig", "source", "family", "architecture_class", "main_text", "enzymatic_validation_class",
            "viral_phylum", "viral_class", "imgvr_topology", "imgvr_coordinates_whole",
            "carrier_observation", "carrier_free_or_integrated", "mmseqs85_cluster_id",
            "viral_nr85_rep_uid", "in_viral_nr85_rep", "viral_cluster_size", "cluster_frac_integrated",
            "carrier_lineage", "own_provirus_call", "provirus_interval_used", "genomad_topology",
            "host_gene_check_basis", "lysogeny_gene_in_region", "n_recomb_lysogeny_in_region",
            "flanked_recomb_lysogeny_any", "contig_length_bp", "total_orfs_on_contig",
            "checkv_viral_genes", "checkv_host_genes", "checkv_quality", "genomad_virus_score",
            "n_genomad_hallmark_in_region", "min_dist_to_viral_boundary_bp",
            "viral_origin_tier", "viral_qc_pass", "motif1_SXXK_hmm", "motif2_class", "motif3_KTG_hmm",
            "imgvr_host_prediction", "imgvr_ecosystem"]
    d[cols].to_csv(OUT / "Viral_Carrier_Strata_2026.tsv", sep="\t", index=False)
    clus.reset_index().to_csv(OUT / "Viral_Carrier_Lineages_2026.tsv", sep="\t", index=False)
    by_arch.to_csv(OUT / "Carrier_Strata_By_Architecture_2026.tsv", sep="\t", index=False)
    agree.to_csv(OUT / "Carrier_Strata_Agreement_2026.tsv", sep="\t", index=False)

    lines = []
    w = lines.append
    w(f"Viral carrier strata, main-text cohort (n = {len(mt)}) and all curated loci (n = {len(d)})")
    w(f"Integrated-lineage consensus threshold: {INT_CONSENSUS:.2f}")
    w("")
    w("Observation level (main text):")
    for k, v in mt["carrier_observation"].value_counts().items():
        w(f"  {k:24s} {v:6d}  {100*v/len(mt):5.1f}%")
    w("")
    w("Lineage level, mmseqs85 clusters of the main-text cohort:")
    for k, v in clus["carrier_lineage"].value_counts().items():
        n_seq = int(clus.loc[clus["carrier_lineage"] == k, "n_main_text"].sum())
        w(f"  {k:24s} {v:5d} clusters  {n_seq:6d} sequences")
    w(f"  NCLDV (no prophage statement)  "
      f"{mt.loc[mt['viral_phylum']=='Nucleocytoviricota','mmseqs85_cluster_id'].nunique():5d} clusters  "
      f"{int((mt['viral_phylum']=='Nucleocytoviricota').sum()):6d} sequences")
    unscored = int((mt["carrier_observation"] == "Unscored").sum())
    w(f"  unscored (no IMG/VR record, MOSAiC)      {unscored:6d} sequences "
      f"({100*unscored/len(mt):.2f}% of the main-text cohort)")
    w("")
    w("Orthogonal channels, Integrated against Free on the main-text cohort. None of these built the")
    w("label. Our own geNomad / CheckV provirus interval is uninformative by construction: IMG/VR has")
    w("already trimmed the provirus to its viral boundary, so a second provirus call on the trimmed")
    w("UViG mostly fires where host flanks were left behind.")
    w(agree.to_string(index=False))
    w("")
    w("Carrier stratum by architecture class (main text, observation level):")
    w(pd.crosstab(mt["architecture_class"], mt["carrier_observation"]).to_string())
    w("")
    w("Carrier stratum by architecture class (main text, lineage level):")
    w(pd.crosstab(mt["architecture_class"], mt["carrier_lineage"]).to_string())
    txt = "\n".join(lines)
    (OUT / "Carrier_Strata_Summary_2026.txt").write_text(txt + "\n", encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    sys.exit(main())
