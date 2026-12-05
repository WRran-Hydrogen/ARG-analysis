#!/usr/bin/env python3
"""Consensus localisation for the PF00905 neighbour set (PEFT-SP + DeepTMHMM; no SignalP 6 run here, so the
Lipoprotein rule uses 'SignalP6 not run'). Same rules as consensus/build_localisation_consensus.py.
Run from repo root (WSL Python)."""
import importlib.util
import pandas as pd

L = "results/reanalysis_2026/06_structure_and_ecology/localisation_2026"
D = f"{L}/tree_checks/pf00905_bacterial_neighbours"
spec = importlib.util.spec_from_file_location("cons", f"{L}/consensus/build_localisation_consensus.py")
cons = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cons)

sel = pd.read_csv(f"{D}/selected_tips.tsv", sep="\t")
seqs = cons.read_fasta(f"{D}/neighbours_input.faa")
pe = pd.read_csv(f"{D}/peft_sp/peft_sp_predictions.tsv", sep="\t").rename(
    columns={"sp_type": "peft_class", "sp_type_std": "peft_class_std", "cleavage_after_residue": "peft_cs_after"})
cons.L = D  # read_deeptmhmm reads {L}/deeptmhmm/predicted_topologies.3line
dt = cons.read_deeptmhmm()
t = sel.merge(pe, on="seq_id", how="left").merge(dt, on="seq_id", how="left")
t["signalp6_class_std"] = None
t["peft_plus1_residue"] = [seqs[s][c] if 0 < c < len(seqs[s]) else "" for s, c in zip(t.seq_id, t.peft_cs_after)]
t["lipobox_m4_p2"] = [seqs[s][c - 4:c + 2] if c >= 4 else "" for s, c in zip(t.seq_id, t.peft_cs_after)]
t["nterm_40"] = t.seq_id.map(lambda s: seqs[s][:40])
t[["consensus_localisation", "consensus_note"]] = t.apply(lambda r: pd.Series(cons.consensus(r)), axis=1)

# existing pipeline calls for the viral tips (same tools; SignalP 6 included there) as a reproducibility check
full = pd.read_csv(f"{L}/consensus/Localisation_Consensus_2026.tsv", sep="\t").drop_duplicates("uid").set_index("uid")
t["main_table_consensus"] = t.tip.map(full.consensus_localisation)
t.drop(columns=["nterm_40"]).to_csv(f"{D}/Neighbours_Localisation_2026.tsv", sep="\t", index=False)

CL = ["Lipoprotein", "Secreted_SPI", "Signal_anchor", "Membrane_TM", "Cytoplasmic_globular", "Unresolved"]
t["grp"] = t.group.replace({"neighbour_ancestors": "Bacteroidota neighbours (ancestor sisters)",
                            "neighbour_nearest20": "Bacteroidota neighbours (20 nearest)"})
x = pd.crosstab(t.grp, t.consensus_localisation).reindex(columns=CL, fill_value=0)
x.insert(0, "n", x.sum(axis=1))
out = ["Consensus localisation by group\n" + x.to_string(),
       "\nDeepTMHMM class by group\n" + pd.crosstab(t.grp, t.deeptmhmm_class).to_string(),
       "\nPEFT-SP class by group\n" + pd.crosstab(t.grp, t.peft_class_std).to_string()]
nb = t[t.group.str.startswith("neighbour")]
out.append("\nBacteroidota neighbours, per protein")
out.append(nb[["seq_id", "group", "where", "genus", "length", "starts_with_M", "consensus_localisation", "peft_class_std",
               "peft_cs_after", "deeptmhmm_class", "deeptmhmm_tm_positions"]].to_string(index=False))
lp = t[t.consensus_localisation == "Lipoprotein"]
out.append("\nLipoprotein cleavage (PEFT-SP, after residue) by group: " +
           "; ".join(f"{g}: median {d.peft_cs_after.median():.0f} (n={len(d)}, range {d.peft_cs_after.min()}-{d.peft_cs_after.max()})" for g, d in lp.groupby("grp")))
tm = t[t.deeptmhmm_class == "TM"]
out.append("First TM start for DeepTMHMM TM calls by group: " +
           "; ".join(f"{g}: median {d.deeptmhmm_first_tm_start.median():.0f} (n={len(d)})" for g, d in tm.groupby("grp")))
v = t[t.main_table_consensus.notna()]
out.append(f"\nViral tips re-run vs main table consensus: same call {int((v.main_table_consensus == v.consensus_localisation).sum())}/{len(v)}")
txt = "\n".join(out)
open(f"{D}/Neighbours_Localisation_Summary.txt", "w").write(txt + "\n")
print(txt)
