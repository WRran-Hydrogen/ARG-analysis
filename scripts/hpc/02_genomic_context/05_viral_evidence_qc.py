#!/usr/bin/env python3
"""Viral-evidence QC of the curated viral catalogs: adds `viral_qc_pass` and `viral_qc_reason` (2026-12-02).

A curated viral SBL fails the QC when
  host_region   its ORF overlaps a CheckV host region (Scheme B kept ORFs whose viral overlap exceeded the host
                overlap; this removes the remainder), or
  no_viral_gene the contig carries no CheckV viral gene and no geNomad hallmark, and the viral region holding the
                SBL has no viral-evidence ORF or more host-evidence than viral-evidence ORFs (gene-origin evidence
                of 01_build_neighborhoods.py: CheckV viral, virus-first geNomad marker, eggNOG Viruses seed or
                geNomad hallmark vs CheckV microbial or chromosome-first geNomad marker), or
  manual        it is listed in data/metadata/Viral_QC_Manual_Exclusions.tsv (uid, reason, evidence, date), e.g.
                GVMAG genes on a bin contig for which no nucleotide sequence or contig-level viral evidence exists.
MOSAiC proteome-verified vMAG genes are not in the Phase 2 table and pass.

Every downstream analysis uses the curated set  pass_cov65 & pass_fimo_1e5 & viral_qc_pass.  Rows are never deleted,
the nr85 representatives and the trees are unchanged; failing tree tips are treated as missing data in the
ancestral-state reconstruction (08_asr_architecture_tips_2026.py, column qc_exclude).

Catalog updated in place (a copy of the original is kept with --backup-suffix): Final_Viral_SBL_Catalog.tsv.
Run 01_reclassify_enzymatic_function_2026.py afterwards: it keeps these columns and rebuilds
Viral_Enzymatic_Function_Verification_2026.tsv from the QC-passing curated rows.
Usage (local copy of the results):
  python scripts/hpc/02_genomic_context/05_viral_evidence_qc.py --base results/reanalysis_2026/01_curation_and_context
"""
import argparse
import csv
import shutil
from collections import Counter
from pathlib import Path

csv.field_size_limit(2**31 - 1)
REPO = Path(__file__).resolve().parents[3]
MANUAL = REPO / "data" / "metadata" / "Viral_QC_Manual_Exclusions.tsv"


def num(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def read(path):
    with open(path, encoding="utf-8") as f:
        rd = csv.DictReader(f, delimiter="\t")
        return rd.fieldnames, list(rd)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--base", required=True, help="folder holding the catalogs and the Phase 2 table")
    ap.add_argument("--decontam", default=None, help="Phase1_Viral_Decontamination_Audit.tsv (default <base>/upstream_audits/)")
    ap.add_argument("--manual", default=str(MANUAL))
    ap.add_argument("--backup-suffix", default=".before_viral_qc")
    a = ap.parse_args()
    base = Path(a.base)
    _, p2 = read(base / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv")
    _, dc = read(Path(a.decontam) if a.decontam else base / "upstream_audits" / "Phase1_Viral_Decontamination_Audit.tsv")
    host_ov = {r["sbl_protein_id"]: num(r.get("checkv_host_overlap_bp")) for r in dc}
    manual = {}
    if Path(a.manual).is_file():
        _, mrows = read(a.manual)
        manual = {r["uid"]: r["reason"] for r in mrows}

    verdict = {}
    for r in p2:
        u = r["uid"]
        reasons = []
        if str(r.get("contig_context_available")) != "True":  # MOSAiC proteome-verified vMAGs: no contig context
            verdict[u] = ["manual:" + manual[u]] if u in manual else []
            continue
        if host_ov.get(u, 0) > 0:
            reasons.append("host_region")
        v0 = num(r.get("checkv_viral_genes")) == 0
        h0 = num(r.get("genomad_n_hallmarks")) == 0
        nv, nh = num(r.get("n_viral_evidence_in_region")), num(r.get("n_host_evidence_in_region"))
        if v0 and h0 and (nv == 0 or nh > nv):
            reasons.append("no_viral_gene")
        if u in manual:
            reasons.append("manual:" + manual[u])
        verdict[u] = reasons
    missing_manual = set(manual) - set(verdict)

    lines = [f"Viral-evidence QC ({base}); manual exclusions: {len(manual)}"
             + (f" (not in Phase 2: {sorted(missing_manual)})" if missing_manual else "")]
    for name in ("Final_Viral_SBL_Catalog.tsv",):
        path = base / name
        fields, rows = read(path)
        backup = path.with_name(path.name + a.backup_suffix)
        if not backup.exists():
            shutil.copy2(path, backup)
        for c in ("viral_qc_pass", "viral_qc_reason"):
            if c not in fields:
                fields.append(c)
        cnt, cur_cnt = Counter(), Counter()
        for r in rows:
            rs = verdict.get(r["uid"], [])
            if r["uid"] in manual and r["uid"] not in verdict:
                rs = ["manual:" + manual[r["uid"]]]
            r["viral_qc_pass"] = "False" if rs else "True"
            r["viral_qc_reason"] = ";".join(rs)
            key = "pass" if not rs else "+".join(x.split(":")[0] for x in rs)
            cnt[key] += 1
            if str(r.get("pass_cov65")) == "True" and str(r.get("pass_fimo_1e5")) == "True":
                cur_cnt[key] += 1
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        lines += [f"{name}: {len(rows):,} rows {dict(cnt)}; cov65 & FIMO 1e-5 rows {dict(cur_cnt)}; backup {backup.name}"]
    rep = "\n".join(lines) + "\n"
    (base / "Viral_Evidence_QC_Report.txt").write_text(rep, encoding="utf-8")
    print(rep)


if __name__ == "__main__":
    main()
