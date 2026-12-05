#!/usr/bin/env python3
"""Summarise DeepTMHMM (job 5243924) topology calls by localisation set. Run from repo root."""
import re
import pandas as pd

D = "results/reanalysis_2026/06_structure_and_ecology/localisation_2026"
rows = []
with open(f"{D}/deeptmhmm/predicted_topologies.3line") as fh:
    lines = [l.rstrip("\n") for l in fh]
for i in range(0, len(lines), 3):
    sid, cls = [x.strip() for x in lines[i][1:].split("|")]
    seq, top = lines[i + 1], lines[i + 2]
    tms = [(m.start() + 1, m.end()) for m in re.finditer(r"M+", top)]
    sp = re.match(r"S+", top)
    rows.append(dict(seq_id=sid, dtm_class=cls, length=len(seq), n_tm=len(tms),
                     first_tm_start=tms[0][0] if tms else -1, first_tm_end=tms[0][1] if tms else -1,
                     sp_end=sp.end() if sp else -1, topology=top))
t = pd.DataFrame(rows)
man = pd.read_csv(f"{D}/localisation_input_manifest.tsv", sep="\t")
cat = pd.read_csv("results/reanalysis_2026/01_curation_and_context/Final_Viral_SBL_Catalog.tsv", sep="\t",
                  usecols=["uid", "mmseqs85_cluster_id"]).drop_duplicates("uid")
t = man.merge(t, on="seq_id").merge(cat, on="uid", how="left")
t["single_Nterm_TM"] = (t.n_tm == 1) & (t.first_tm_start <= 60) & (t.sp_end == -1)
t.drop(columns="topology").to_csv(f"{D}/deeptmhmm/DeepTMHMM_per_sequence.tsv", sep="\t", index=False)

C = ["SP", "SP+TM", "TM", "GLOB"]
out = []
def add(name, d):
    vc = d.dtm_class.value_counts()
    out.append(dict(set=name, n=len(d), **{c: int(vc.get(c, 0)) for c in C}))
add("ALL", t)
for s in ["pseudoPBP", "hydrolytic_ctrl", "NCLDV_SBLonly"]:
    add(s, t[t.sets.str.split(",").apply(lambda x: s in x)])
nr = t[t.sets.str.split(",").apply(lambda x: "nr85" in x)]
add("nr85 (all)", nr)
for a, d in nr.groupby("architecture_class"):
    add(f"nr85: {a}", d)
s = pd.DataFrame(out)
s.to_csv(f"{D}/deeptmhmm/DeepTMHMM_summary_by_set.tsv", sep="\t", index=False)
print(s.to_string(index=False))

c16 = t[t.mmseqs85_cluster_id == "PF13354_v85_00016"]
print(f"\nPF13354_v85_00016 in input: {len(c16)}; sets: {c16.sets.value_counts().to_dict()}")
print("class:", c16.dtm_class.value_counts().to_dict(), "| n_tm:", c16.n_tm.value_counts().to_dict(),
      "| single N-terminal TM (1 TM, starts <=60, no SP):", int(c16.single_Nterm_TM.sum()))
print("first TM start range:", c16.first_tm_start.min(), "-", c16.first_tm_start.max(),
      "end:", c16.first_tm_end.min(), "-", c16.first_tm_end.max())
print(c16[~c16.single_Nterm_TM][["seq_id", "dtm_class", "n_tm", "first_tm_start", "sp_end"]].to_string(index=False))
nc = t[t.sets.str.contains("NCLDV_SBLonly")]
print("\nNCLDV_SBLonly TM proteins: n_tm", nc[nc.dtm_class.str.contains("TM")].n_tm.value_counts().to_dict(),
      "first TM start median", nc[nc.dtm_class == "TM"].first_tm_start.median())
# agreement with PEFT-SP
p = pd.read_csv(f"{D}/peft_sp/peft_sp_predictions.tsv", sep="\t")[["seq_id", "sp_type_std"]]
m = t.merge(p, on="seq_id")
m["dtm_sp"] = m.dtm_class.str.startswith("SP")
m["peft_sp"] = m.sp_type_std != "NO_SP"
print("\nDeepTMHMM SP vs PEFT-SP:\n", pd.crosstab(m.dtm_class, m.sp_type_std).to_string())
