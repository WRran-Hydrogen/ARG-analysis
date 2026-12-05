#!/usr/bin/env python3
"""Consolidated localisation table (SignalP 6 web, PEFT-SP, DeepTMHMM) + structure / motif annotations.

Run from the repository root (WSL Python with pandas). Writes into this folder:
  Localisation_Consensus_2026.tsv, Localisation_Consensus_Summary_2026.txt, summary TSVs,
  and plot inputs (plotdata_*.tsv) used by draw_localisation_drafts.R.

Consensus rules (first match wins; anything else = Unresolved, with the reason in consensus_note):
  Lipoprotein          PEFT Sec/SPII, SignalP6 LIPO or not run, residue +1 = C
  Secreted_SPI         PEFT Sec/SPI or Tat/SPI, DeepTMHMM SP or SP+TM
  Signal_anchor        PEFT NO_SP and (DeepTMHMM SP, or DeepTMHMM TM with the first TM starting at residue <= 40)
  Membrane_TM          PEFT NO_SP and DeepTMHMM TM with the first TM starting after residue 40
  Cytoplasmic_globular PEFT NO_SP and DeepTMHMM GLOB
"""
import os
import re
import numpy as np
import pandas as pd

L = "results/reanalysis_2026/06_structure_and_ecology/localisation_2026"
OUT = f"{L}/consensus"
EST = "results/reanalysis_2026/06_structure_and_ecology/esterase_similarity_2026/per_sequence.tsv"
VER = "results/reanalysis_2026/01_curation_and_context/Viral_Enzymatic_Function_Verification_2026.tsv"
SP6_MAP = {"OTHER": "OTHER", "SP": "Sec/SPI", "LIPO": "Sec/SPII", "TAT": "Tat/SPI", "TATLIPO": "Tat/SPII", "PILIN": "Sec/SPIII"}


def read_fasta(p):
    seqs, k = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]
            seqs[k] = []
        elif k:
            seqs[k].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def read_signalp6():
    rows = []
    for sub in ("A", "B"):
        p = f"{L}/signalp6_web/{sub}_raw/prediction_results.txt"
        hdr = None
        for line in open(p):
            line = line.rstrip("\n")
            if line.startswith("# ID"):
                hdr = line[2:].split("\t")
                continue
            if line.startswith("#") or not line.strip():
                continue
            f = line.split("\t")
            d = dict(zip(hdr, f))
            pred = d["Prediction"]
            probs = {h: float(v) for h, v in zip(hdr[2:], f[2:]) if h != "CS Position" and v not in ("", None)}
            cs = re.search(r"CS pos: (\d+)-", d.get("CS Position", "") or "")
            rows.append(dict(seq_id=d["ID"], signalp6_subset=sub, signalp6_class=pred,
                             signalp6_class_std=SP6_MAP.get(pred, pred),
                             signalp6_P_pred=max(probs.values()) if probs else np.nan,
                             signalp6_P_OTHER=probs.get("OTHER", np.nan),
                             signalp6_cs_after=int(cs.group(1)) if cs else -1))
    return pd.DataFrame(rows)


def read_deeptmhmm():
    lines = [l.rstrip("\n") for l in open(f"{L}/deeptmhmm/predicted_topologies.3line")]
    rows = []
    for i in range(0, len(lines), 3):
        sid, cls = [x.strip() for x in lines[i][1:].split("|")]
        top = lines[i + 2]
        tms = [(m.start() + 1, m.end()) for m in re.finditer(r"M+", top)]
        sp = re.match(r"S+", top)
        rows.append(dict(seq_id=sid, deeptmhmm_class=cls, deeptmhmm_n_tm=len(tms),
                         deeptmhmm_tm_positions=";".join(f"{a}-{b}" for a, b in tms),
                         deeptmhmm_first_tm_start=tms[0][0] if tms else np.nan,
                         deeptmhmm_sp_end=sp.end() if sp else np.nan))
    return pd.DataFrame(rows)


def consensus(r):
    pe, dt, s6 = r.peft_class_std, r.deeptmhmm_class, r.signalp6_class_std
    s6_run = isinstance(s6, str)
    ftm = r.deeptmhmm_first_tm_start
    notes = []
    if pe == "Sec/SPII":
        if (not s6_run or s6 == "Sec/SPII") and r.peft_plus1_residue == "C":
            return "Lipoprotein", ""
        if s6_run and s6 != "Sec/SPII":
            notes.append(f"PEFT Sec/SPII vs SignalP6 {s6}")
        if r.peft_plus1_residue != "C":
            notes.append(f"+1 residue {r.peft_plus1_residue}")
        return "Unresolved", "; ".join(notes)
    if pe in ("Sec/SPI", "Tat/SPI", "Tat/SPII"):
        if dt in ("SP", "SP+TM"):
            return "Secreted_SPI", ""
        return "Unresolved", f"PEFT {pe} vs DeepTMHMM {dt}"
    if pe == "NO_SP":
        if dt == "GLOB":
            return "Cytoplasmic_globular", ""
        if dt == "SP":
            return "Signal_anchor", "DeepTMHMM SP, PEFT NO_SP"
        if dt == "TM":
            return ("Signal_anchor", "N-terminal TM <=40") if ftm <= 40 else ("Membrane_TM", "")
        return "Unresolved", f"PEFT NO_SP vs DeepTMHMM {dt}"
    return "Unresolved", f"PEFT {pe}"


def main():
    man = pd.read_csv(f"{L}/localisation_input_manifest.tsv", sep="\t")
    seqs = read_fasta(f"{L}/localisation_input.faa")
    pe = pd.read_csv(f"{L}/peft_sp/peft_sp_predictions.tsv", sep="\t")
    pe = pe.rename(columns={"sp_type": "peft_class", "sp_type_std": "peft_class_std",
                            "cleavage_after_residue": "peft_cs_after"})
    pe = pe.rename(columns={c: "peft_" + c for c in pe.columns if c.startswith("p_")})
    s6 = read_signalp6()
    dt = read_deeptmhmm()
    nt = pd.read_csv(f"{L}/signalp6_web/SignalP6_Nterm_completeness.tsv", sep="\t",
                     usecols=["seq_id", "starts_with_M", "gene_at_contig_5p_edge", "nterm_category"])
    nt["nterm_truncation_flag"] = (nt.gene_at_contig_5p_edge == 1) | (nt.starts_with_M == 0)
    est = pd.read_csv(EST, sep="\t")
    ecols = ["best_class", "best_qTM", "best6_class"] + [c for c in est.columns if c.startswith("maxqTM_")]
    est = est[["uid"] + ecols].rename(columns={c: "struct_" + c for c in ecols})
    ver = pd.read_csv(VER, sep="\t", usecols=["uid", "motif2_class", "motif3_KTG_hmm"]).drop_duplicates("uid")

    t = man.merge(s6, on="seq_id", how="left").merge(pe, on="seq_id", how="left").merge(dt, on="seq_id", how="left")
    t["seq_len"] = t.seq_id.map(lambda s: len(seqs[s]))
    t["peft_plus1_residue"] = [seqs[s][c] if c > 0 and c < len(seqs[s]) else "" for s, c in zip(t.seq_id, t.peft_cs_after)]
    t[["consensus_localisation", "consensus_note"]] = t.apply(lambda r: pd.Series(consensus(r)), axis=1)
    t["agree_peft_signalp6"] = np.where(t.signalp6_class_std.isna(), "",
                                        np.where(t.peft_class_std.str.replace("NO_SP", "OTHER") == t.signalp6_class_std, "yes", "no"))
    pe_sp = t.peft_class_std != "NO_SP"
    dt_sp = t.deeptmhmm_class.isin(["SP", "SP+TM"])
    t["agree_peft_deeptmhmm_sp"] = np.where(pe_sp == dt_sp, "yes", "no")
    t["any_disagreement"] = (t.agree_peft_signalp6 == "no") | (t.agree_peft_deeptmhmm_sp == "no") | (t.consensus_localisation == "Unresolved")
    t = t.merge(nt.drop(columns=["starts_with_M"]), on="seq_id", how="left")
    t = t.merge(est, on="uid", how="left").merge(ver, on="uid", how="left")
    t["host_group"] = np.where(t.viral_phylum.astype(str).str.contains("Nucleocyto"), "NCLDV", "phage")
    first = ["seq_id", "uid", "family", "architecture_class", "viral_phylum", "host_group", "sets", "organism_mode", "seq_len",
             "consensus_localisation", "consensus_note", "any_disagreement", "agree_peft_signalp6", "agree_peft_deeptmhmm_sp"]
    t = t[first + [c for c in t.columns if c not in first]]
    t.to_csv(f"{OUT}/Localisation_Consensus_2026.tsv", sep="\t", index=False)

    insets = lambda s: t.sets.str.split(",").apply(lambda x: s in x)
    CL = ["Lipoprotein", "Secreted_SPI", "Signal_anchor", "Membrane_TM", "Cytoplasmic_globular", "Unresolved"]
    def tab(d, by):
        x = pd.crosstab(d[by], d.consensus_localisation).reindex(columns=CL, fill_value=0)
        x.insert(0, "n", x.sum(axis=1))
        return x
    txt = []
    def emit(title, x):
        txt.append(f"== {title}\n{x.to_string()}\n")
    emit("ALL", tab(t.assign(all="all"), "all"))
    a = tab(t[insets("nr85")], "architecture_class"); emit("(a) nr85 by architecture_class", a)
    a.to_csv(f"{OUT}/Summary_nr85_by_architecture.tsv", sep="\t")
    p144 = t[(t.family == "PF00144") & (t.architecture_class == "SBL domain only")]
    b = tab(p144, "host_group"); emit("(b) PF00144 SBL domain only: NCLDV vs phage", b)
    b.to_csv(f"{OUT}/Summary_PF00144_SBLonly_by_host.tsv", sep="\t")
    for s in ("pseudoPBP", "hydrolytic_ctrl", "NCLDV_SBLonly"):
        x = tab(t[insets(s)].assign(set=s), "set"); emit(f"set {s}", x)
    emit("disagreement notes (Unresolved)", t[t.consensus_localisation == "Unresolved"].consensus_note.value_counts().to_frame())
    p144s = p144[p144.struct_best6_class.notna()].copy()
    p144s["motif2"] = p144s.motif2_class.astype(str).str.replace("_PBP", "").str.replace("_ClassC", "").str.replace("_ClassA", "").str.replace("_ClassD", "")
    ct = pd.crosstab([p144s.consensus_localisation, p144s.struct_best6_class], p144s.motif2, margins=True)
    emit(f"PF00144 SBL-only with structure (n={len(p144s)}): consensus x best6 structural class x motif2", ct)
    ct.to_csv(f"{OUT}/Crosstab_PF00144_SBLonly_localisation_structure_motif2.tsv", sep="\t")
    ct2 = pd.crosstab([p144s.host_group, p144s.struct_best6_class], p144s.consensus_localisation)
    emit("PF00144 SBL-only with structure: host x best6 class x consensus", ct2)
    nt_s = t[t.nterm_truncation_flag.notna()]
    emit("N-terminal truncation flag (sequences in the completeness table)", pd.crosstab(nt_s.consensus_localisation, nt_s.nterm_truncation_flag))
    open(f"{OUT}/Localisation_Consensus_Summary_2026.txt", "w").write("\n".join(txt))
    print("\n".join(txt))

    # plot inputs
    grp = []
    for name, mask in [("Verified hydrolytic", insets("hydrolytic_ctrl")),
                       ("Complete PBP", insets("nr85") & (t.architecture_class == "Cell-wall synthesis (PBP)")),
                       ("Pseudo-PBP", insets("pseudoPBP")),
                       ("PF00144 SBL-only phage", (t.family == "PF00144") & (t.architecture_class == "SBL domain only") & (t.host_group == "phage")),
                       ("PF00144 SBL-only NCLDV", (t.family == "PF00144") & (t.architecture_class == "SBL domain only") & (t.host_group == "NCLDV")),
                       ("PF13354 SBL-only", (t.family == "PF13354") & (t.architecture_class == "SBL domain only"))]:
        grp.append(t[mask][["seq_id", "consensus_localisation"]].assign(group=name))
    pd.concat(grp).to_csv(f"{OUT}/plotdata_A_groups.tsv", sep="\t", index=False)
    p144s[["seq_id", "host_group", "motif2", "consensus_localisation", "struct_maxqTM_Esterase_VIII", "struct_maxqTM_AmpC"]].to_csv(
        f"{OUT}/plotdata_B_qtm.tsv", sep="\t", index=False)
    co = t[t.signalp6_class_std.notna()][["seq_id", "signalp6_class_std", "peft_class_std", "deeptmhmm_class"]]
    co.to_csv(f"{OUT}/plotdata_C_corun.tsv", sep="\t", index=False)
    lb = t[insets("pseudoPBP") & (t.peft_class_std == "Sec/SPII") & (t.peft_cs_after >= 4)]
    win = [seqs[s][c - 4:c + 2] for s, c in zip(lb.seq_id, lb.peft_cs_after)]
    pd.DataFrame({"seq_id": lb.seq_id, "window_m4_p2": win}).query("window_m4_p2.str.len() == 6").to_csv(
        f"{OUT}/plotdata_D_lipobox.tsv", sep="\t", index=False)
    print(f"co-run n = {len(co)}; lipobox windows n = {len(win)}")


if __name__ == "__main__":
    main()
