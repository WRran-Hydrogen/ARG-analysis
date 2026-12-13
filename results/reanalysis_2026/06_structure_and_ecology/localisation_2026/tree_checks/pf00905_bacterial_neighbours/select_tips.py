#!/usr/bin/env python3
"""Select PF00905 tips around the pseudo-PBP lineage and write full-length sequences for PEFT-SP / DeepTMHMM.
Run from repo root (WSL Python, ete4). Groups:
  neighbour_ancestors : bacterial tips in the sisters met walking up from n2165 to the 43-tip node n2160
  neighbour_nearest20 : 20 nearest bacterial tips (patristic distance from the n2165 crown), not already above
  random_complete_PBP : 20 random bacterial 'Cell-wall synthesis (PBP)' tips outside n2160 (seed 2026)
  viral_sister_n2186  : the 6-tip viral sister clade
  pseudoPBP_n2165     : the pseudo-PBP clade itself (reference; viral)
"""
import random
import pandas as pd
from ete4 import Tree

R = "results/reanalysis_2026"
OUT = f"{R}/06_structure_and_ecology/localisation_2026/tree_checks/pf00905_bacterial_neighbours"
t = Tree(open(f"{R}/06_structure_and_ecology/asr_architecture/PF00905_asr_tree.nwk").read(), parser=1)
st = pd.read_csv(f"{R}/06_structure_and_ecology/asr_architecture/PF00905_tip_states.tsv", sep="\t").set_index("tip")
node = {n.name: n for n in t.traverse() if not n.is_leaf}
core, top = node["n2165"], node["n2160"]
core_l = set(core.leaf_names())

rows = []
x = core
while x is not top:
    for sb in x.up.children:
        if sb is not x:
            for tip in sb.leaf_names():
                if st.loc[tip, "domain"] == "Bacterial":
                    rows.append((tip, "neighbour_ancestors", sb.name or "tip"))
    x = x.up
have = {r[0] for r in rows}
bac = [n for n in t.leaves() if st.loc[n.name, "domain"] == "Bacterial" and n.name not in have]
near = sorted(bac, key=lambda n: t.get_distance(core, n))[:20]
rows += [(n.name, "neighbour_nearest20", f"d={t.get_distance(core, n):.3f}") for n in near]
top_l = set(top.leaf_names())
pool = sorted(n for n in st.index if st.loc[n, "domain"] == "Bacterial" and st.loc[n, "architecture_class"] == "Cell-wall synthesis (PBP)"
              and n not in top_l and n not in {r[0] for r in rows})
random.seed(2026)
rows += [(n, "random_complete_PBP", "") for n in random.sample(pool, 20)]
rows += [(n, "viral_sister_n2186", "n2186") for n in node["n2186"].leaf_names()]
rows += [(n, "pseudoPBP_n2165", "n2165") for n in core.leaf_names()]
d = pd.DataFrame(rows, columns=["tip", "group", "where"])
d["patristic_to_n2165"] = [t.get_distance(core, t[n]) for n in d.tip]

def fasta(p):
    s, k = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]; s[k] = []
        elif k:
            s[k].append(line)
    return {k: "".join(v).rstrip("*") for k, v in s.items()}
seqs = fasta("data/curated_2026/PF00905_bacterial_tree_clean.faa")
src = {k: "PF00905_bacterial_tree_clean.faa" for k in seqs}
for f in ("PF00905_viral_clean.faa", "PF00905_viral_nr85_clean.faa"):
    for k, v in fasta(f"data/curated_2026/{f}").items():
        if k not in seqs:
            seqs[k] = v; src[k] = f
cat = pd.read_csv(f"{R}/01_curation_and_context/Final_Bacterial_TripleSource_Catalog.tsv", sep="\t",
                  usecols=["uid", "phylum", "family", "genus", "species", "seq_len", "dom_start", "partial_orf"] if False else
                  ["uid", "phylum", "family", "genus", "species", "seq_len", "dom_start", "cds_verified"], low_memory=False).drop_duplicates("uid").set_index("uid")
d["seq_source"] = d.tip.map(src)
d["length"] = d.tip.map(lambda k: len(seqs.get(k, "")))
d["starts_with_M"] = d.tip.map(lambda k: seqs.get(k, "X")[:1] == "M")
d = d.join(cat, on="tip")
d["architecture_class"] = d.tip.map(st.architecture_class)
d["seq_id"] = [f"nb{i + 1:03d}" for i in range(len(d))]
d.to_csv(f"{OUT}/selected_tips.tsv", sep="\t", index=False)
with open(f"{OUT}/neighbours_input.faa", "w") as fh:
    for sid, tip in zip(d.seq_id, d.tip):
        if seqs.get(tip):
            fh.write(f">{sid}\n{seqs[tip]}\n")
print(d.groupby("group").agg(n=("tip", "size"), with_seq=("length", lambda x: (x > 0).sum()), startM=("starts_with_M", "sum")))
print(d[d.group.str.startswith("neighbour")][["seq_id", "group", "where", "genus", "phylum", "length", "starts_with_M"]].to_string(index=False))
