#!/usr/bin/env python3
"""PF00905: check the viral single-domain lineage that lacks the SxxK nucleophile motif.

Claim being checked (brought by the user, 2026-12-01): a monophyletic, gut-Bacteroidota phage lineage of
single-domain PF00905 transpeptidase folds has lost SxxK (HMM cols 44-47) and KTG (cols 238-240), sits next
to an integrase and a Lipocalin_4 module, and carries a lipoprotein signal peptide (pseudo-PBP lipoprotein).

Sequences: the curated viral PF00905 set of the main text (Final_Viral_SBL_Catalog.tsv, focal_PF00905,
pass_cov65 & pass_fimo_1e5: 1,242). Hydrolytic SBLs (enzymatic_validation_class Verified_Hydrolytic_SBL /
Candidate_Divergent_SBL, the OXA-like Class D) and BlaR1 sensor receptors are set aside: they are neither
complete PBPs nor single-domain transpeptidase folds. Groups of the rest:
  complete_PBP  architecture with PBP_dimer / Transgly / PASTA / MrdA / PCB_OB / PBP_1A_C / PBP_middle (any motif state)
  TP_only_SxxK  no such partner, SxxK present at the HMM columns
  TP_only_noSxxK no such partner, SxxK absent at the HMM columns  (the lineage in question)

Checks, each per group:
  habitat        IMG/VR v4.1 ecosystem (habitat_enrichment_2026.habitat_category), all sequences
  host phylum    IMG/VR host prediction
  neighbours     PF00589 integrase, PF13648 Lipocalin_4, PF01098 FTSW_RODA_SPOVE within 5 ORFs either side
  (no lipoprotein test: the PROSITE PS00013 pattern is too permissive to call a lipobox, and SignalP 6 is not
   installed here)
  motifs         residues at HMM cols 44-47 and 238-240 for the ASR tree tips (family codon alignment)
  monophyly      do the TP_only_noSxxK tree tips form one clade in PF00905_asr_tree.nwk?

Outputs (results/reanalysis_2026/07_structure_fig4/pf00905_pseudo_pbp/):
  PF00905_Viral_Lineage_Groups_2026.tsv   one row per viral PF00905 sequence with group and annotations
  PF00905_Pseudo_PBP_Summary_2026.txt     per-group numbers for every check
"""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

if sys.platform.startswith("win"):
    try:
        import pandas  # noqa: F401
        import Bio  # noqa: F401
    except ImportError:  # default Windows Python lacks pandas / Biopython: re-run inside WSL
        import subprocess

        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        import sbl_config as _cfg

        sys.exit(subprocess.run(_cfg.linux_cmd(_cfg.WSL_PY, _cfg.to_wsl_path(Path(__file__).resolve()),
                                               *sys.argv[1:])).returncode)

import pandas as pd
from Bio import Phylo
from Bio.Seq import Seq
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; he = _il.import_module("05_habitat_enrichment_2026")  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "reanalysis_2026"
CAT = RES / "01_curation_and_context" / "Final_Viral_SBL_Catalog.tsv"
NB = RES / "01_curation_and_context" / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv"
ASR = RES / "06_structure_and_ecology" / "asr_architecture"
CODON = RES / "05_selection_pressure" / "codon_alignments" / "PF00905.full.hmm_codon.fna"
FAA = REPO / "data" / "curated_2026" / "PF00905_viral_nr85_clean.faa"
OUT = RES / "07_structure_fig4" / "pf00905_pseudo_pbp"
OUT.mkdir(parents=True, exist_ok=True)

PARTNER_RE = "PBP_dimer|Transgly|PASTA|MrdA|PCB_OB|PBP_1A_C|PBP_middle"
NEIGHBOURS = {"integrase_PF00589": "PF00589", "Lipocalin_4_PF13648": "PF13648", "SEDS_PF01098": "PF01098"}
GROUPS = ["complete_PBP", "TP_only_SxxK", "TP_only_noSxxK"]


def is_true(s: pd.Series) -> pd.Series:
    return s.astype(str).str.upper().eq("TRUE")


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


# ---- groups ------------------------------------------------------------------------
cat = pd.read_csv(CAT, sep="\t", low_memory=False)
v = cat[(cat["pfam_category"] == "focal_PF00905") & is_true(cat["pass_cov65"]) & is_true(cat["pass_fimo_1e5"])
        & (cat["viral_qc_pass"].astype(str) != "False")].copy()  # viral-evidence QC
SET_ASIDE = v["enzymatic_validation_class"].isin(["Verified_Hydrolytic_SBL", "Candidate_Divergent_SBL", "BlaR1_Sensor_Receptor"])
set_aside = v.loc[SET_ASIDE, "enzymatic_validation_class"].value_counts().to_dict()
set_aside_uids = set(v.loc[SET_ASIDE, "uid"])
v = v[~SET_ASIDE].copy()
v["sxxk_hmm"] = is_true(v["motif1_SXXK_hmm"])
v["ktg_hmm"] = is_true(v["motif3_KTG_hmm"])
v["sxxk_regex"] = is_true(v["has_SXXK_in_dom"])
partner = v["domain_architecture"].astype(str).str.contains(PARTNER_RE)
v["group"] = "TP_only_noSxxK"
v.loc[partner, "group"] = "complete_PBP"
v.loc[~partner & v["sxxk_hmm"], "group"] = "TP_only_SxxK"
v["uvig"] = v["uid"].str.split("|").str[0]

# ---- habitat and host ----------------------------------------------------------------
info = pd.read_excel(he.INFO_XLSX, sheet_name="ALL_information", dtype=str).drop_duplicates("UVIG").set_index("UVIG")
rec = info.reindex(v["uvig"])
known = rec.index.isin(info.index)
v["habitat"] = [he.habitat_category(x) if ok else "Unclassified" for x, ok in zip(rec["Ecosystem classification"], known)]
v["host_phylum"] = [he.host_phylum(x) for x in rec["Host taxonomy prediction"]]

# ---- genomic neighbours --------------------------------------------------------------
nb = pd.read_csv(NB, sep="\t", usecols=["uid", "upstream_5_orfs", "downstream_5_orfs", "focal_checkv_category"],
                 dtype=str)
v = v.merge(nb, on="uid", how="left")
flank = v["upstream_5_orfs"].fillna("") + ";" + v["downstream_5_orfs"].fillna("")
for col, acc in NEIGHBOURS.items():
    v[col] = flank.str.contains(acc)
# NONE / NA / UNMAPPED mean no neighbour record; an ORF list starts with "<index>("
v["has_context"] = (v["upstream_5_orfs"].fillna("") + v["downstream_5_orfs"].fillna("")).str.contains(r"\d+\(")

v["is_nr85_rep"] = v["uid"].isin(read_fasta(FAA))

v.drop(columns=["upstream_5_orfs", "downstream_5_orfs"]).to_csv(
    OUT / "PF00905_Viral_Lineage_Groups_2026.tsv", sep="\t", index=False)

# ---- motif residues and monophyly on the ASR tree ------------------------------------
codon = read_fasta(CODON)
tips = pd.read_csv(ASR / "PF00905_tip_states.tsv", sep="\t")
tips = tips[tips["domain"] == "Viral"].merge(v[["uid", "group"]], left_on="tip", right_on="uid", how="left")
tips.loc[tips["tip"].isin(set_aside_uids), "group"] = "set_aside_hydrolytic_or_BlaR1"


def motif(tip: str, cols: list[int]) -> str:
    s = codon.get(tip, "")
    out = []
    for c in cols:
        cod = s[3 * (c - 1): 3 * c].upper()
        out.append(str(Seq(cod).translate()) if len(cod) == 3 and set(cod) <= set("ACGT") else "-")
    return "".join(out)


tips["motif1"] = [motif(t, [44, 45, 46, 47]) for t in tips["tip"]]
tips["motif3"] = [motif(t, [238, 239, 240]) for t in tips["tip"]]

tree = Phylo.read(ASR / "PF00905_asr_tree.nwk", "newick")
leaf = {t.name: t for t in tree.get_terminals()}
pseudo_tips = [t for t in tips.loc[tips["group"] == "TP_only_noSxxK", "tip"] if t in leaf]
mrca = tree.common_ancestor([leaf[t] for t in pseudo_tips])
inside = [t.name for t in mrca.get_terminals()]
tip_dom = dict(zip(*[pd.read_csv(ASR / "PF00905_tip_states.tsv", sep="\t")[c] for c in ("tip", "domain")]))
tip_grp = dict(zip(tips["tip"], tips["group"]))
inside_comp = Counter(tip_grp.get(t, tip_dom.get(t, "?")) if tip_dom.get(t) == "Viral" else "Bacterial" for t in inside)

# ---- summary -------------------------------------------------------------------------
L = [f"Curated viral PF00905 sequences by group (Final_Viral_SBL_Catalog.tsv, focal_PF00905, pass_cov65 & pass_fimo_1e5; "
     f"set aside: {set_aside})", ""]
for g in GROUPS:
    d = v[v["group"] == g]
    L.append(f"== {g}: {len(d)} sequences, {d['mmseqs85_cluster_id'].nunique()} nr85 clusters")
    top = d["mmseqs85_cluster_id"].value_counts().head(3)
    L.append(f"   largest clusters: {top.to_dict()}")
    L.append(f"   SxxK by regex in domain: {int(d['sxxk_regex'].sum())}; KTG at HMM cols: {int(d['ktg_hmm'].sum())}")
    L.append(f"   length median {d['seq_len'].median():.0f} aa (IQR {d['seq_len'].quantile(.25):.0f}-{d['seq_len'].quantile(.75):.0f}); "
             f"HMM coverage median {d['hmm_cov'].median():.2f}; domain score median {d['dom_score'].median():.0f}")
    hab = d["habitat"].value_counts()
    L.append(f"   habitat: {hab.head(4).to_dict()} (Digestive {hab.get('Digestive', 0)}/{len(d)})")
    hp = d["host_phylum"].value_counts()
    L.append(f"   host phylum: {hp.head(3).to_dict()}")
    L.append(f"   viral origin tier: {d['viral_origin_tier'].value_counts().to_dict()}")
    ctx = d[d["has_context"]]
    L.append(f"   with genomic context: {len(ctx)}; " + "; ".join(
        f"{c} within 5 ORFs {int(ctx[c].sum())}" for c in NEIGHBOURS))
    L.append(f"   nr85 representatives: {int(d['is_nr85_rep'].sum())}")
    L.append("")

# The 352 TP_only_noSxxK sequences are 29 mmseqs85 representatives, so a per-sequence Fisher test
# counts one lineage up to a hundred times over: its p value measures cluster size, not enrichment
# across independent viruses. The representative level is therefore reported first, and it is the
# one to quote. The per-sequence test is kept below it because it still describes how the genomes
# of those particular lineages are organised, which is what Fig. 4B shows, but it is not evidence
# that the neighbour is associated with the architecture.
LEVELS = [("nr85 representatives", v["is_nr85_rep"]),
          ("all sequences", pd.Series(True, index=v.index))]
for level, sel in LEVELS:
    a = v[sel & v["has_context"]]
    x = a["group"] == "TP_only_noSxxK"
    L.append(f"Fisher tests, TP_only_noSxxK vs the two other groups pooled "
             f"({level} with genomic context, n = {len(a)}, of which {int(x.sum())} TP_only_noSxxK):")
    for col in ["integrase_PF00589", "Lipocalin_4_PF13648"]:
        t = [[int((x & a[col]).sum()), int((x & ~a[col]).sum())],
             [int((~x & a[col]).sum()), int((~x & ~a[col]).sum())]]
        L.append(f"   {col}: {t}, OR = {fisher_exact(t)[0]:.2f}, p = {fisher_exact(t)[1]:.2g}")
    # habitat needs no neighbourhood record, so it is tested on the whole level, not on `a`
    b = v[sel]
    y = b["group"] == "TP_only_noSxxK"; hab = b["habitat"] == "Digestive"
    t = [[int((y & hab).sum()), int((y & ~hab).sum())], [int((~y & hab).sum()), int((~y & ~hab).sum())]]
    L.append(f"   Digestive habitat ({level}, n = {len(b)}): {t}, "
             f"OR = {fisher_exact(t)[0]:.2f}, p = {fisher_exact(t)[1]:.2g}")
    L.append("")

# How many distinct clusters carry the neighbour at all. A count that cluster size cannot inflate,
# and the one to read beside the representative-level test when that test has too few points.
L.append("Clusters (mmseqs85) carrying each neighbour within 5 ORFs, of the clusters with context:")
# A cluster can hold sequences of more than one group, so these per-group counts must not be summed
# to get a pooled denominator; the pooled row below is computed from distinct ids, not by addition.
for g in GROUPS + ["pooled: the two groups other than TP_only_noSxxK"]:
    d = v[v["has_context"] & (v["group"] != "TP_only_noSxxK" if g.startswith("pooled")
                              else v["group"] == g)]
    L.append(f"   {g}: {d['mmseqs85_cluster_id'].nunique()} clusters; " + "; ".join(
        f"{c} in {d.loc[d[c], 'mmseqs85_cluster_id'].nunique()}" for c in NEIGHBOURS))
L.append("")

L.append("ASR tree tips (viral), motif residues at HMM cols 44-47 / 238-240 (tips without a row in the family codon "
         "alignment are counted apart: their residues are unknown, not deleted):")
for g in GROUPS + ["set_aside_hydrolytic_or_BlaR1", None]:
    d = tips[tips["group"] == g] if g else tips[tips["group"].isna()]
    if len(d):
        has_row = d["tip"].isin(codon)
        d = d[has_row]
        L.append(f"   {g or 'not curated'} ({len(d)} tips with a codon row, {int((~has_row).sum())} without): "
                 f"motif1 {Counter(d['motif1']).most_common(5)}; motif3 {Counter(d['motif3']).most_common(5)}")
L.append("")
L.append(f"Monophyly: {len(pseudo_tips)} TP_only_noSxxK tips; their MRCA holds {len(inside)} tips: {dict(inside_comp)}")
L.append(f"   MRCA support label: {mrca.confidence if mrca.confidence is not None else mrca.name}")
sub = []
for cl in mrca.clades:
    names = [t.name for t in cl.get_terminals()]
    sub.append(f"{len(names)} tips ({sum(tip_grp.get(n) == 'TP_only_noSxxK' for n in names)} noSxxK)")
L.append(f"   MRCA children: {sub}")


# ---- the clade itself: smallest clades in which >= 80 % of tips are TP_only_noSxxK ---------
P = set(pseudo_tips)
pure = []


def walk(c):
    names = [t.name for t in c.get_terminals()]
    k = sum(n in P for n in names)
    if k >= 2 and k / len(names) >= 0.8:
        pure.append((c, names, k))
        return
    for ch in c.clades:
        walk(ch)


walk(tree.root)
pure.sort(key=lambda x: -x[2])
L.append("")
L.append("Clades with >= 80 % TP_only_noSxxK tips (maximal):")
for c, names, k in pure:
    others = [n for n in names if n not in P]
    L.append(f"   node {c.name}: {len(names)} tips, {k} noSxxK; other members: "
             + ", ".join(f"{tip_grp.get(n) or 'Bacterial'} {motif(n, [44, 45, 46, 47])}/{motif(n, [238, 239, 240])}"
                         for n in others))
L.append(f"   tips covered: {sum(k for _, _, k in pure)} of {len(P)}")
core_node, core_tips, _ = pure[0]
core_set = set(core_tips)
L.append(f"   largest clade {core_node.name}: compare Ancient_HGT_Clades.tsv P-PF00905-VC001 "
         f"(30 tips, 28 viral, UFBoot 100, B->V, host Bacteroidota)")
core_seq = v[v["viral_nr85_rep_uid"].isin(core_set)]
L.append(f"   sequences represented by its viral tips: {len(core_seq)}; Digestive {int((core_seq['habitat'] == 'Digestive').sum())}; "
         f"Bacteroidota host {int((core_seq['host_phylum'] == 'Bacteroidota').sum())}")

# ---- Fig 4B input: motif composition by lineage, same tips and alignment as the motif table ----
ts_all = pd.read_csv(ASR / "PF00905_tip_states.tsv", sep="\t")
ts_all = ts_all[~ts_all["asr_exclude"].astype(str).isin(["True", "TRUE"]) & ts_all["tip"].isin(codon)]
lineage = []
for _, r in ts_all.iterrows():
    if r["domain"] == "Viral" and r["tip"] in core_set:
        lineage.append("Viral_VC001_lineage")
    elif r["domain"] == "Viral" and r["state"] == "SBL_only":
        lineage.append("Viral_SBL_only_other")
    else:
        lineage.append(f"{r['domain']}_{r['state']}")
ts_all["lineage"] = lineage
rows = []
for lin, d in ts_all.groupby("lineage"):
    if len(d) < 5:
        continue
    for col in (44, 45, 46, 47, 102, 103, 104, 238, 239, 240):
        # gaps kept as "-": in the VC001 lineage the motif-1 loop is often deleted, which is part of the result
        aas = [x for x in (motif(t, [col]) for t in d["tip"]) if x != "*"]
        cnt = Counter(aas)
        rows.append({"family": "PF00905", "lineage": lin, "n_tips": len(d), "hmm_col": col, "n_residues": len(aas),
                     "composition": ";".join(f"{a}:{n}" for a, n in cnt.most_common())})
pd.DataFrame(rows).to_csv(OUT / "PF00905_Motif_Residues_By_Lineage_2026.tsv", sep="\t", index=False)
L.append("")
L.append("Motif residues by lineage (partial-ORF tips excluded): PF00905_Motif_Residues_By_Lineage_2026.tsv")
for lin, d in ts_all.groupby("lineage"):
    if len(d) >= 5:
        L.append(f"   {lin} ({len(d)} tips): cols 44-47 {Counter(motif(t, [44, 45, 46, 47]) for t in d['tip']).most_common(3)}; "
                 f"238-240 {Counter(motif(t, [238, 239, 240]) for t in d['tip']).most_common(3)}")

txt = "\n".join(L) + "\n"
(OUT / "PF00905_Pseudo_PBP_Summary_2026.txt").write_text(txt, encoding="utf-8")
print(txt)
