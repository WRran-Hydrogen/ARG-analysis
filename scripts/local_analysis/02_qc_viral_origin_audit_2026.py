#!/usr/bin/env python3
"""Read-only QC audit of viral origin and viral lineage for every curated viral SBL (cov65 + FIMO 1e-5).

Nothing is dropped or reassigned here: the script writes one row per sequence with every flag and the two
proposed rules, plus a summary, to results/reanalysis_2026/01_curation_and_context/QC_audit_2026-12-02/.

Inputs: Final_Viral_SBL_Catalog.tsv, Phase2_Viral_Genomic_Neighborhoods_Full.tsv (CheckV / geNomad / gene-origin
evidence of the viral region holding the SBL), Phase1_Viral_Decontamination_Audit.tsv (Scheme B host-flank
trimming), IMG/VR v4.1 information.xlsx, UViG_Viral_Lineage_Map_2026.tsv (phylum used by the figures, after
data/metadata/Viral_Lineage_Overrides.tsv), Viral_SBL_Architecture_Classes_2026.tsv, ASR tip states, the
architecture selection sets and the primary HGT event catalog.

Proposed rules
  QC_exclude (host-majority, no viral gene): IMG/VR locus whose contig has no CheckV viral gene and no geNomad
      hallmark, and whose viral region has no viral-evidence ORF or more host-evidence than viral-evidence ORFs
      (gene-origin evidence as in Methods section 3); or whose ORF overlaps a CheckV host region.
  QC_phylum_unassign: viral phylum set to Unassigned when IMG/VR and our geNomad disagree at kingdom or phylum
      level; or IMG/VR assigned it by vOTU consensus / from <= 1 geNomad marker while our geNomad gives no
      lineage and no hallmark; or the locus sits on a GVMAG contig with no CheckV viral gene.

Usage: python scripts/local_analysis/02_qc_viral_origin_audit_2026.py   (needs pandas, openpyxl)
"""
from __future__ import annotations

import glob
import os
import re
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "scripts" / "local_analysis"))
try:
    import scipy.stats  # noqa: F401
except ImportError:  # habitat_enrichment imports fisher_exact at module level; not used here
    st = types.ModuleType("scipy.stats"); st.fisher_exact = lambda *a, **k: (float("nan"),) * 2
    sys.modules["scipy"] = types.ModuleType("scipy"); sys.modules["scipy.stats"] = st
import importlib as _il; H = _il.import_module("05_habitat_enrichment_2026")  # noqa: E402

R = BASE / "results" / "reanalysis_2026"
C = R / "01_curation_and_context"
ECO = R / "06_structure_and_ecology"
OUT = C / "QC_audit_2026-12-02"
MAIN = ["PF00144", "PF00905", "PF13354"]


def rk(lineage: object, r: str) -> str:
    m = re.search(rf"(?:^|;){r}__([^;]+)", str(lineage))
    return m.group(1).strip() if m else ""


def gn(t: object, i: int) -> str:
    p = str(t).split(";")
    if p[0] == "Viruses":
        return p[i] if len(p) > i and p[i] else ""
    if i in (3, 4) and str(t).lower().endswith("caudoviricetes"):
        return "Uroviricota" if i == 3 else "Caudoviricetes"
    return ""


def fig1_row(a: str, p: str) -> str:
    return {"Verified hydrolytic SBL": "Hydrolytic", "Virion structure": "Virion fusion",
            "Cell-surface binding": "Envelope-binding / lytic", "Lysis / peptidoglycan hydrolysis": "Envelope-binding / lytic",
            "Cell-wall synthesis (PBP)": "Complete PBP"}.get(a, f"SBL-only {p}" if a == "SBL domain only" else "Other fusion / sensor")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    cat = pd.read_csv(H.VIRAL_CAT, sep="\t", low_memory=False)
    d = cat[(cat.pass_cov65 == True) & (cat.pass_fimo_1e5 == True)].drop_duplicates("uid").copy()  # noqa: E712
    d["uvig"] = d.uid.astype(str).str.split("|").str[0]
    info = pd.read_excel(H.INFO_XLSX, sheet_name="ALL_information", dtype=str).drop_duplicates("UVIG").set_index("UVIG")
    rec = info.reindex(d.uvig)
    g = lambda c: rec[c].fillna("").values  # noqa: E731
    d["imgvr_conf"] = g("Confidence")
    d["imgvr_topology"] = g("Topology")
    d["imgvr_tax"] = g("Taxonomic classification")
    d["imgvr_tax_method"] = g("Taxonomic classification method")
    d["imgvr_n_genomad_markers"] = pd.to_numeric(
        [s.split(";")[3] if s.count(";") == 3 else np.nan for s in g("Gene content (total genes;cds;tRNA;geNomad marker)")], errors="coerce")
    d["imgvr_kingdom"] = d.imgvr_tax.map(lambda x: rk(x, "k"))
    d["imgvr_phylum"] = d.imgvr_tax.map(lambda x: rk(x, "p") or "Unassigned")
    d["imgvr_class"] = d.imgvr_tax.map(lambda x: rk(x, "c") or "Unassigned")
    lm = pd.read_csv(ECO / "UViG_Viral_Lineage_Map_2026.tsv", sep="\t").set_index("uvig")
    d["used_phylum"] = d.uvig.map(lm.viral_phylum).fillna("Unassigned")

    nb = pd.read_csv(C / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv", sep="\t", low_memory=False).drop_duplicates("uid")
    d = d.merge(nb[["uid", "provirus_interval_used", "host_gene_check_basis", "host_gene_check_viral_genes",
                    "host_gene_check_host_genes", "host_gene_check_pass", "focal_checkv_category", "genomad_virus_score",
                    "genomad_n_hallmarks", "genomad_taxonomy", "checkv_quality", "checkv_viral_genes", "checkv_host_genes",
                    "n_viral_evidence_in_region", "n_host_evidence_in_region", "contig_length_bp",
                    "min_dist_to_viral_boundary_bp"]], on="uid", how="left")
    dc = pd.read_csv(C / "upstream_audits" / "Phase1_Viral_Decontamination_Audit.tsv", sep="\t", low_memory=False)
    dc = dc.drop_duplicates("sbl_protein_id").rename(columns={"sbl_protein_id": "uid"})
    d = d.merge(dc[["uid", "orf_start", "schemeB_status", "checkv_provirus", "checkv_viral_overlap_bp",
                    "checkv_host_overlap_bp", "genomad_pv_overlap_bp"]], on="uid", how="left")
    arch = pd.read_csv(ECO / "Viral_SBL_Architecture_Classes_2026.tsv", sep="\t")
    d = d.merge(arch[["uid", "architecture_class"]], on="uid", how="left")
    d["genomad_kingdom"] = d.genomad_taxonomy.map(lambda t: gn(t, 2))
    d["genomad_phylum"] = d.genomad_taxonomy.map(lambda t: gn(t, 3) or "Unassigned")
    d["genomad_class"] = d.genomad_taxonomy.map(lambda t: gn(t, 4) or "Unassigned")
    d["fig1_row"] = [fig1_row(a, p) for a, p in zip(d.architecture_class, d.used_phylum)]

    iv = d.source == "IMG_VR"
    # a) taxonomy
    d["tax_conflict_kingdom"] = iv & (d.imgvr_kingdom != "") & (d.genomad_kingdom != "") & (d.imgvr_kingdom != d.genomad_kingdom)
    d["tax_conflict_phylum"] = iv & (d.imgvr_phylum != "Unassigned") & (d.genomad_phylum != "Unassigned") & (d.imgvr_phylum != d.genomad_phylum)
    d["tax_conflict_class"] = iv & (d.imgvr_class != "Unassigned") & (d.genomad_class != "Unassigned") & (d.imgvr_class != d.genomad_class)
    d["tax_no_own_lineage"] = iv & (d.imgvr_kingdom != "") & (d.genomad_kingdom == "")
    d["tax_weak_imgvr_method"] = iv & (d.imgvr_phylum != "Unassigned") & (
        (d.imgvr_tax_method == "vOTU consensus") | ((d.imgvr_tax_method == "geNomad") & (d.imgvr_n_genomad_markers <= 1)))
    d["zero_hallmarks"] = d.genomad_n_hallmarks.fillna(0) == 0
    d["gvmag_bin"] = d.uvig.str.contains("GVMAG")
    # b) host contamination
    d["no_orf_coords"] = iv & d.orf_start.isna()
    d["host_region_overlap_kept"] = d.checkv_host_overlap_bp.fillna(0) > 0
    d["outside_viral_region"] = d.min_dist_to_viral_boundary_bp < 0
    d["checkv_viral0"] = d.checkv_viral_genes.fillna(0) == 0
    d["host_gt_viral_genes"] = d.host_gene_check_host_genes.fillna(0) > d.host_gene_check_viral_genes.fillna(0)
    d["host_check_fail_focal_corrected"] = d.host_gene_check_pass.astype(str) == "False"
    d["no_viral_evidence_orf"] = d.n_viral_evidence_in_region.fillna(0) == 0
    d["putative_tier3_no_viral_orf"] = (d.imgvr_conf == "Putative") & (d.viral_origin_tier == "Tier3_Fragment_or_Borderline") & d.no_viral_evidence_orf
    # proposed rules
    v0h0 = d.checkv_viral0 & d.zero_hallmarks
    d["QC_exclude"] = iv & (d.host_region_overlap_kept | (v0h0 & (d.no_viral_evidence_orf |
                                                                 (d.n_host_evidence_in_region > d.n_viral_evidence_in_region))))
    d["QC_exclude_alt_checkv_host3"] = iv & (d.host_region_overlap_kept | (v0h0 & (d.no_viral_evidence_orf | (d.checkv_host_genes >= 3))))
    d["QC_phylum_unassign"] = iv & ~d.QC_exclude & (d.used_phylum != "Unassigned") & (
        d.tax_conflict_kingdom | d.tax_conflict_phylum
        | (d.tax_no_own_lineage & d.zero_hallmarks & d.tax_weak_imgvr_method)
        | (d.gvmag_bin & d.checkv_viral0))

    # downstream membership
    tips = {}
    for f in MAIN + ["PF00768"]:
        p = ECO / "asr_architecture" / f"{f}_tip_states.tsv"
        if p.exists():
            t = pd.read_csv(p, sep="\t")
            tips.update(dict(zip(t.tip[t.domain == "Viral"], t.state[t.domain == "Viral"])))
    d["asr_tip_state"] = d.uid.map(tips)
    sets = {}
    for f in glob.glob(str(R / "05_selection_pressure" / "architecture_sets" / "*" / "id_map.tsv")):
        for u in pd.read_csv(f, sep="\t", dtype=str).orig_uid:
            sets.setdefault(u, []).append(os.path.basename(os.path.dirname(f)))
    d["selection_sets"] = d.uid.map(lambda u: ";".join(sets.get(u, [])))
    hg = pd.read_csv(R / "04_hgt_inference" / "Primary_HGT_Events_Catalog_2026.tsv", sep="\t", low_memory=False)
    ev = {}
    for _, r in hg.iterrows():
        for u in str(r.all_recipient_tips).split(";"):
            ev.setdefault(u, []).append(f"{r.event_id}:{r.event_class}" if "event_id" in hg else str(r.event_class))
    d["hgt_recipient_events"] = d.uid.map(lambda u: ";".join(ev.get(u, [])))

    cols = ["uid", "uvig", "source", "winning_acc", "architecture_class", "fig1_row", "enzymatic_validation_class",
            "card_gene_family", "card_pident", "viral_origin_tier", "imgvr_conf", "imgvr_topology", "used_phylum",
            "imgvr_phylum", "imgvr_class", "imgvr_tax_method", "imgvr_n_genomad_markers", "genomad_taxonomy",
            "genomad_n_hallmarks", "genomad_virus_score", "checkv_quality", "checkv_viral_genes", "checkv_host_genes",
            "host_gene_check_basis", "host_gene_check_viral_genes", "host_gene_check_host_genes", "focal_checkv_category",
            "n_viral_evidence_in_region", "n_host_evidence_in_region", "contig_length_bp", "schemeB_status",
            "checkv_provirus", "checkv_viral_overlap_bp", "checkv_host_overlap_bp", "genomad_pv_overlap_bp",
            "min_dist_to_viral_boundary_bp", "tax_conflict_kingdom", "tax_conflict_phylum", "tax_conflict_class",
            "tax_no_own_lineage", "tax_weak_imgvr_method", "zero_hallmarks", "gvmag_bin", "no_orf_coords",
            "host_region_overlap_kept", "outside_viral_region", "checkv_viral0", "host_gt_viral_genes",
            "host_check_fail_focal_corrected", "no_viral_evidence_orf", "putative_tier3_no_viral_orf", "QC_exclude",
            "QC_exclude_alt_checkv_host3", "QC_phylum_unassign", "asr_tip_state", "selection_sets", "hgt_recipient_events"]
    d[cols].to_csv(OUT / "QC_Viral_Origin_Audit_PerSequence.tsv", sep="\t", index=False)

    flags = [c for c in cols[cols.index("tax_conflict_kingdom"):cols.index("QC_phylum_unassign") + 1]]
    hc = d.imgvr_conf == "High-confidence"
    by = lambda k: pd.concat([d.groupby(k).size().rename("n"), d.groupby(k)[flags].sum()], axis=1)  # noqa: E731
    with open(OUT / "QC_Viral_Origin_Audit_Summary.txt", "w", encoding="utf-8") as fh:
        w = lambda s="": fh.write(str(s) + "\n")  # noqa: E731
        w(f"Curated viral SBLs: {len(d)} ({d.source.value_counts().to_dict()}); main families: {d.winning_acc.isin(MAIN).sum()}")
        w(f"Scheme B status of curated: {d.schemeB_status.value_counts(dropna=False).to_dict()}")
        w("\nFlag totals (all / HC UViG sequences / main families):")
        for f in flags:
            w(f"  {f:34s} {int(d[f].sum()):5d}  {int((d[f] & hc).sum()):4d}  {int((d[f] & d.winning_acc.isin(MAIN)).sum()):5d}")
        for k in ["viral_origin_tier", "imgvr_conf", "winning_acc", "used_phylum", "architecture_class", "fig1_row"]:
            w(f"\nBy {k}:"); w(by(k).to_string())
        w("\nIMG/VR kingdom x our geNomad kingdom:"); w(pd.crosstab(d.imgvr_kingdom, d.genomad_kingdom).to_string())
        w("\nQC_exclude members in ASR tips (state):"); w(d[d.QC_exclude].asr_tip_state.value_counts().to_string())
        w(f"QC_exclude in selection sets: {d[d.QC_exclude & (d.selection_sets != '')][['uid', 'selection_sets']].to_string()}")
        w(f"QC_exclude as HGT recipients: {int((d.QC_exclude & (d.hgt_recipient_events != '')).sum())}")
        w("\nQC_phylum_unassign list:")
        w(d[d.QC_phylum_unassign][["uid", "used_phylum", "imgvr_tax_method", "genomad_taxonomy", "genomad_n_hallmarks",
                                   "checkv_viral_genes", "checkv_host_genes", "imgvr_conf", "viral_origin_tier"]].to_string())
    print(f"written {OUT}")


if __name__ == "__main__":
    main()
