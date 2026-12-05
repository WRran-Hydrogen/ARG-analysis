"""Summarise 06_gvmag_contig_check.sh: one row per GVMAG contig (CheckV, geNomad, NCLDV-assigned markers, NCLDV core Pfams).
Usage: python 07_gvmag_contig_summary.py <folder>  -> <folder>/GVMAG_PerContig_Verification.tsv
"""
import os, re
import pandas as pd
import sys
B = sys.argv[1]  # local copy of $SBL_HPC_BASE/qc_gvmag_2026-12-02
G = f"{B}/genomad_all"
NCLDV_PF = {"PF04451": "MCP", "PF16903": "MCP_N", "PF00136": "PolB", "PF03104": "PolB_exo", "PF04665": "A32",
            "PF04947": "VLTF3", "PF03288": "D5", "PF19223": "D5_N", "PF06892": "D5_hel"}
lens = pd.read_csv(f"{B}/gvmag_contigs_len.tsv", sep="\t", header=None, names=["uvig", "length"]).set_index("uvig").length
pf = {}
if os.path.exists(f"{B}/pfam/pfam.domtbl"):
    for line in open(f"{B}/pfam/pfam.domtbl"):
        if line.startswith("#"): continue
        x = line.split(); acc = x[4].split(".")[0]
        if acc in NCLDV_PF: pf.setdefault(x[0].rsplit("_", 1)[0], set()).add(NCLDV_PF[acc])
vs = pd.read_csv(f"{G}/gvmag_contigs_summary/gvmag_contigs_virus_summary.tsv", sep="\t").set_index("seq_name")
ag = pd.read_csv(f"{G}/gvmag_contigs_aggregated_classification/gvmag_contigs_aggregated_classification.tsv", sep="\t").set_index("seq_name")
gn = pd.read_csv(f"{G}/gvmag_contigs_annotate/gvmag_contigs_genes.tsv", sep="\t")
gn["contig"] = gn.gene.str.rsplit("_", n=1).str[0]
tx = gn.taxname.fillna("")
gn["ncldv_marker"] = tx.str.contains("Nucleocytoviricota|Megaviricetes|Pokkesviricetes|Imitervirales|Algavirales|Pimascovirales|Mimiviridae|Phycodnaviridae")
gn["caudo_marker"] = tx.str.contains("Uroviricota|Caudoviricetes")
rows = []
for u, L in lens.items():
    r = {"uvig": u, "length": int(L)}
    q = f"{B}/checkv/gvmag_contigs.part_{u}/quality_summary.tsv"
    if os.path.exists(q):
        c = pd.read_csv(q, sep="\t").iloc[0]
        r.update(checkv_genes=c.gene_count, checkv_viral_genes=c.viral_genes, checkv_host_genes=c.host_genes,
                 checkv_provirus=c.provirus, checkv_contamination=c.contamination)
    r["genomad_virus"] = u in vs.index
    if u in vs.index:
        v = vs.loc[u]; r.update(genomad_virus_score=v.virus_score, genomad_hallmarks=v.n_hallmarks, genomad_taxonomy=v.taxonomy)
    if u in ag.index:
        a = ag.loc[u]; r.update(agg_chrom=a.chromosome_score, agg_plasmid=a.plasmid_score, agg_virus=a.virus_score)
    g = gn[gn.contig == u]
    r.update(n_genes=len(g), n_markers=int(g.marker.notna().sum()), n_hallmark=int(g.virus_hallmark.fillna(0).astype(int).sum()),
             n_ncldv_markers=int(g.ncldv_marker.sum()), n_caudo_markers=int(g.caudo_marker.sum()),
             n_ncldv_hallmarks=int((g.ncldv_marker & (g.virus_hallmark.fillna(0).astype(int) == 1)).sum()),
             hallmarks="; ".join(g[g.virus_hallmark.fillna(0).astype(int) == 1].annotation_description.fillna("?").astype(str).str.slice(0, 35).tolist()[:6]),
             ncldv_core_pfams=",".join(sorted(pf.get(u, set()))))
    rows.append(r)
df = pd.DataFrame(rows)
df.to_csv(f"{B}/GVMAG_PerContig_Verification.tsv", sep="\t", index=False)
pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 60)
print(df.drop(columns=["hallmarks"]).to_string())
