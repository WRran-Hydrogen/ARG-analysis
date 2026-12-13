#!/usr/bin/env python3
"""Verify PF00144 / PF00905 clade claims (read-only checks). Run from the repository root with WSL Python (ete4, pandas).

Node numbering: "Node N" = 0-based preorder index over ALL nodes (tips included) of
03_primary_trees/PF00144.primary.rooted.treefile, as read by ete4 in file order. Identified because preorder index 1956
is the MRCA of the 15 SARG tips + IMGVR_UViG_3300034161_000011 (66 tips, support 99.9/100). The same index
gives the same node in the ASR tree (06_structure_and_ecology/asr_architecture/PF00144_asr_tree.nwk), whose labels are nNNNN.
"""
import pandas as pd
from ete4 import Tree

R = "results/reanalysis_2026"
OUT = f"{R}/06_structure_and_ecology/localisation_2026/tree_checks"
SE = f"{R}/06_structure_and_ecology"
CLADES = [1956, 1935, 451, 11, 2207, 417]
lines = []


def p(*a):
    s = " ".join(str(x) for x in a)
    lines.append(s)
    print(s)


def load_tree(prim, asr):
    t = Tree(open(prim).read(), parser=1)
    a = Tree(open(asr).read(), parser=1)
    pre, apre = list(t.traverse("preorder")), list(a.traverse("preorder"))
    for n, m in zip(pre, apre):  # same topology and order: check tip sets on internal nodes
        if not n.is_leaf:
            n.add_prop("asr", m.name)
    assert [x.name for x in t.leaves()] == [x.name for x in a.leaves()]
    return t, pre


def annotate(tips, fam):
    st = pd.read_csv(f"{SE}/asr_architecture/{fam}_tip_states.tsv", sep="\t").set_index("tip")
    an = pd.read_csv(f"{R}/03_primary_trees/Tree_Tip_Annotations_Merged.tsv", sep="\t", low_memory=False).drop_duplicates("uid").set_index("uid")
    arch = pd.read_csv(f"{SE}/Viral_SBL_Architecture_Classes_2026.tsv", sep="\t").drop_duplicates("uid").set_index("uid")
    lin = pd.read_csv(f"{SE}/UViG_Viral_Lineage_Map_2026.tsv", sep="\t").drop_duplicates("uvig").set_index("uvig")
    d = pd.DataFrame(index=pd.Index(tips, name="tip"))
    d = d.join(st[["domain", "state", "architecture_class", "qc_exclude", "asr_exclude"]])
    d = d.join(an[["functional_tier", "enzymatic_validation_class"] if "enzymatic_validation_class" in an else ["functional_tier"]])
    d = d.join(arch[["enzymatic_validation_class"]].rename(columns={"enzymatic_validation_class": "viral_enz_class"}))
    qa = pd.read_csv(f"{R}/01_curation_and_context/QC_audit_2026-12-02/QC_Viral_Origin_Audit_PerSequence.tsv", sep="\t",
                     usecols=["uid", "used_phylum"], low_memory=False).drop_duplicates("uid").set_index("uid")
    # tips removed by the viral-evidence QC are absent from the lineage map; fall back to the QC audit's phylum
    def phy(t):
        x = lin.viral_phylum.get(t.split("|")[0])
        return x if pd.notna(x) else qa.used_phylum.get(t, "")
    d["viral_phylum"] = [phy(t) if dom == "Viral" else "" for t, dom in zip(d.index, d.domain)]
    d["viral_phylum"] = d.viral_phylum.fillna("").astype(str).replace("nan", "")
    d["group"] = [("NCLDV" if "Nucleocyto" in str(ph) else "phage") if dom == "Viral" else "bacterial" for dom, ph in zip(d.domain, d.viral_phylum)]
    d["SARG"] = d.index.str.startswith("SARG")
    return d


def comp(d):
    return d.groupby(["group", "state"]).size().to_dict()


def pf00144():
    p("############ PF00144 ############")
    t, pre = load_tree(f"{R}/03_primary_trees/PF00144.primary.rooted.treefile", f"{SE}/asr_architecture/PF00144_asr_tree.nwk")
    tips = [x.name for x in t.leaves()]
    d = annotate(tips, "PF00144")
    node = {i: pre[i] for i in CLADES}
    leaves = {i: set(node[i].leaf_names()) for i in CLADES}
    p("Named nodes (0-based preorder index, all nodes):")
    for i in CLADES:
        n = node[i]
        p(f"  Node {i}: ASR label {n.props.get('asr')}, {len(leaves[i])} tips, support (SH-aLRT/UFBoot) {n.name}; composition {comp(d.loc[list(leaves[i])])}")
    p("  nesting:", {i: [j for j in CLADES if j != i and leaves[i] < leaves[j]] for i in CLADES})

    # 1) Node 1956
    s = d.loc[list(leaves[1956])]
    p("\n1) Node 1956")
    p("  bacterial by state:", s[s.group == "bacterial"].state.value_counts().to_dict(),
      "| SARG in clade:", int(s.SARG.sum()), "of", int(d.SARG.sum()), "in tree")
    p("  bacterial functional_tier:", s[s.group == "bacterial"].functional_tier.value_counts().to_dict())
    v = s[s.domain == "Viral"]
    for tip, r in v.iterrows():
        p(f"  viral tip: {tip} | {r.group} {r.viral_phylum} | state {r.state} | arch {r.architecture_class} | enz {r.viral_enz_class}")
    p("  NCLDV tips in 1956:", int((s.group == "NCLDV").sum()))

    # 2) Node 1935
    p("\n2) Node 1935")
    n = node[1935]
    path, x = [], node[1956]
    while x is not n:
        sis = [c for c in x.up.children if c is not x]
        path.append((x, sis))
        x = x.up
    for x, sis in path:
        for sb in sis:
            sl = list(sb.leaf_names())
            p(f"  sister of {x.props.get('asr')} ({len(list(x.leaf_names()))} tips): {sb.props.get('asr') or sl[0]} {len(sl)} tips, support {sb.name if not sb.is_leaf else 'tip'}; {comp(d.loc[sl])}")
    rest = leaves[1935] - leaves[1956]
    p(f"  Node 1935 minus Node 1956: {len(rest)} tips; {comp(d.loc[list(rest)])}")
    nc = d.loc[list(leaves[1935])].query("group == 'NCLDV'").index.tolist()
    p(f"  NCLDV tips in 1935: {len(nc)}; inside 1956: {len(set(nc) & leaves[1956])}")
    # smallest clade holding the 6 NCLDV tips
    if nc:
        m = t.common_ancestor(nc) if len(nc) > 1 else t[nc[0]]
        ml = list(m.leaf_names())
        p(f"  MRCA of the 1935 NCLDV tips: {m.props.get('asr')}, {len(ml)} tips, support {m.name}; {comp(d.loc[ml])}")

    # 3) viral tips
    p("\n3) Viral tips in tree:", int((d.domain == "Viral").sum()), "| NCLDV:", int((d.group == "NCLDV").sum()),
      "| inside 1956:", int((d.loc[list(leaves[1956])].domain == "Viral").sum()))
    qc = d.qc_exclude.astype(str).eq("True")
    p("   viral tips flagged qc_exclude (viral-evidence QC failures, kept in tree as missing data in ASR):", int((qc & (d.domain == "Viral")).sum()),
      "| NCLDV after QC:", int(((d.group == "NCLDV") & ~qc).sum()), "| NCLDV-assigned but QC-excluded:", int(((d.group == "NCLDV") & qc).sum()))
    for j in CLADES:
        s = d.loc[list(leaves[j])]
        p(f"   Node{j}: viral {int((s.domain == 'Viral').sum())} (QC-excluded {int(((s.domain == 'Viral') & s.qc_exclude.astype(str).eq('True')).sum())}); "
          f"NCLDV {int((s.group == 'NCLDV').sum())} (of which QC-excluded {int(((s.group == 'NCLDV') & s.qc_exclude.astype(str).eq('True')).sum())})")

    # 4) NCLDV tips by smallest named clade
    p("\n4) NCLDV tips: smallest named clade among {451, 11, 2207, 417}")
    named = [451, 11, 2207, 417]
    rows = []
    for tip in d[d.group == "NCLDV"].index:
        inside = [j for j in named if tip in leaves[j]]
        best = min(inside, key=lambda j: len(leaves[j])) if inside else "none"
        rows.append((tip, best, ";".join(f"Node{j}" for j in inside)))
    ncl = pd.DataFrame(rows, columns=["tip", "smallest_named_clade", "named_clades_containing"])
    p("  ", ncl.smallest_named_clade.astype(str).value_counts().to_dict(), "of", len(ncl))
    ncl.to_csv(f"{OUT}/PF00144_NCLDV_tip_clades.tsv", sep="\t", index=False)

    # reference sequences (MMseqs2 vs tree tip domains)
    m8 = pd.read_csv(f"{OUT}/refs_vs_PF00144_tips.m8", sep="\t",
                     names="query,target,pident,alnlen,evalue,bits,qcov,tcov".split(","))
    p("  Reference crystal sequences vs tree tips (MMseqs2): none is itself a tip; best hit per reference and its clades:")
    for q, g in m8.groupby("query"):
        b = g.sort_values("bits", ascending=False).iloc[0]
        p(f"   {q}: best tip {b.target} pident {b.pident:.1f} qcov {b.qcov:.2f}; in "
          + ", ".join(f"Node{j}" for j in CLADES if b.target in leaves[j]))
    p("  Best pident to each reference among the tips of each clade:")
    for j in CLADES:
        g = m8[m8.target.isin(leaves[j])]
        p(f"   Node{j}: " + ", ".join(f"{q.split('_')[0]} {g[g['query'] == q].pident.max():.1f}" if (g['query'] == q).any() else f"{q.split('_')[0]} -" for q in sorted(m8['query'].unique())))
    an = pd.read_csv(f"{R}/01_curation_and_context/Final_Bacterial_TripleSource_Catalog.tsv", sep="\t",
                     usecols=["uid", "genus", "species"], low_memory=False).drop_duplicates("uid").set_index("uid")
    for j in [451, 11, 2207, 417]:
        sp = an.reindex(list(leaves[j])).species.dropna()
        p(f"   Node{j} bacterial species mentioning Burkholderia/Streptomyces: "
          f"{int(sp.str.contains('Burkholderia gladioli').sum())} B. gladioli, {int(sp.str.contains('Streptomyces').sum())} Streptomyces (of {len(sp)} with species)")

    # 5) localisation and structure per clade
    p("\n5) Localisation consensus and structural best class per clade (viral tips joined by uid)")
    cons = pd.read_csv(f"{SE}/localisation_2026/consensus/Localisation_Consensus_2026.tsv", sep="\t").drop_duplicates("uid").set_index("uid")
    est = pd.read_csv(f"{SE}/esterase_similarity_2026/per_sequence.tsv", sep="\t").drop_duplicates("uid").set_index("uid")
    sets = {f"Node{j}": leaves[j] for j in CLADES}
    sets["Node1935_minus_1956"] = leaves[1935] - leaves[1956]
    rows = []
    for name, L in sets.items():
        vv = [x for x in L if d.loc[x, "domain"] == "Viral"]
        c = cons.reindex(vv).consensus_localisation.dropna()
        e = est.reindex(vv).best6_class.dropna()
        p(f"  {name}: viral tips {len(vv)} (NCLDV {int((d.loc[vv].group == 'NCLDV').sum())}); with localisation {len(c)}: {c.value_counts().to_dict()}; "
          f"with structure {len(e)}: {e.value_counts().to_dict()}")
        rows.append(dict(clade=name, n_tips=len(L), n_viral=len(vv), n_loc=len(c), n_struct=len(e),
                         **{f"loc_{k}": v for k, v in c.value_counts().items()}, **{f"struct_{k}": v for k, v in e.value_counts().items()}))
    pd.DataFrame(rows).fillna(0).to_csv(f"{OUT}/PF00144_clade_localisation_structure.tsv", sep="\t", index=False)
    d.to_csv(f"{OUT}/PF00144_tip_annotation_used.tsv", sep="\t")


def pf00905():
    p("\n############ PF00905 ############")
    t, pre = load_tree(f"{R}/03_primary_trees/PF00905.primary.rooted.treefile", f"{SE}/asr_architecture/PF00905_asr_tree.nwk")
    tips = [x.name for x in t.leaves()]
    d = annotate(tips, "PF00905")
    lg = pd.read_csv(f"{R}/07_structure_fig4/pf00905_pseudo_pbp/PF00905_Viral_Lineage_Groups_2026.tsv", sep="\t", low_memory=False)
    grp = dict(zip(lg.uid, lg.group))
    d["lineage"] = [grp.get(x, "Bacterial" if dom == "Bacterial" else "viral_other") for x, dom in zip(d.index, d.domain)]
    cons = pd.read_csv(f"{SE}/localisation_2026/consensus/Localisation_Consensus_2026.tsv", sep="\t").drop_duplicates("uid").set_index("uid")
    ns = d[d.lineage == "TP_only_noSxxK"].index.tolist()
    p("TP_only_noSxxK tips:", len(ns))
    core = next(n for n in t.traverse("preorder") if n.props.get("asr") == "n2165")
    x = core
    p("Walking up from the main pseudo-PBP clade (ASR n2165):")
    for step in range(6):
        L = list(x.leaf_names())
        lin = d.loc[L].lineage.value_counts().to_dict()
        sis = [c for c in x.up.children if c is not x] if x.up else []
        p(f"  {x.props.get('asr')}: {len(L)} tips, support {x.name}; {lin}")
        for sb in sis:
            sl = list(sb.leaf_names())
            sd = d.loc[sl]
            c = cons.reindex(sl).consensus_localisation.dropna().value_counts().to_dict()
            p(f"     sister {sb.props.get('asr') or sl[0]}: {len(sl)} tips, support {sb.name if not sb.is_leaf else 'tip'}; {sd.lineage.value_counts().to_dict()}; "
              f"phyla(viral) {sd[sd.domain == 'Viral'].viral_phylum.value_counts().to_dict()}; localisation of tips in consensus table {c}")
        if x.up is None:
            break
        x = x.up
    # nearest complete PBPs by patristic distance from the core clade root
    comp_tips = d[d.lineage.isin(["complete_PBP", "Bacterial"])].index
    dist = sorted(((t.get_distance(core, t[n]), n) for n in comp_tips if n not in set(core.leaf_names())))[:10]
    p("10 nearest non-pseudo tips (patristic distance from the pseudo-PBP clade root):")
    for dd, n in dist:
        c = cons.consensus_localisation.get(n, "")
        p(f"   {dd:.3f} {n} {d.loc[n, 'lineage']} {d.loc[n, 'architecture_class']} loc={c}")
    # cleavage positions
    ps = cons[cons.sets.str.contains("pseudoPBP") & (cons.consensus_localisation == "Lipoprotein")]
    p(f"\nPseudo-PBP lipoproteins (consensus, n={len(ps)}): median PEFT-SP cleavage after residue {ps.peft_cs_after.median():.0f} "
      f"(IQR {ps.peft_cs_after.quantile(.25):.0f}-{ps.peft_cs_after.quantile(.75):.0f}); "
      f"median SignalP6 {ps[ps.signalp6_cs_after > 0].signalp6_cs_after.median():.0f} (n={int((ps.signalp6_cs_after > 0).sum())}); "
      f"lipobox Cys = residue {ps.peft_cs_after.median() + 1:.0f}")
    vc = cons[cons.sets.str.contains("nr85") & (cons.architecture_class == "Cell-wall synthesis (PBP)") & (cons.family == "PF00905")]
    p(f"Viral complete PBPs (PF00905, nr85, consensus table, n={len(vc)}): {vc.consensus_localisation.value_counts().to_dict()}")


if __name__ == "__main__":
    pf00144()
    pf00905()
    open(f"{OUT}/tree_checks_report.txt", "w").write("\n".join(lines) + "\n")
