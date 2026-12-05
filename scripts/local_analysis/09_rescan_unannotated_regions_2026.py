#!/usr/bin/env python3
"""Re-scan the unannotated parts of 'SBL domain only' proteins for hidden fusion partners (ASR sensitivity input).

Architecture states of the ASR (08_asr_architecture_tips_2026.py) come from Pfam hits at gathering thresholds, so a
fusion partner that is divergent, or missing from Pfam, leaves a protein in SBL_only. In the PF00144 all-viral clade
that carries the virion-fusion gains, several 'SBL_only' tips are 700-1,000 aa long or carry the Gly-rich linker
(PF21722) that occurs only between a spike CBM and the SBL domain, which inflates the number of independent gains.

Method
  Database   every annotated non-SBL Pfam domain segment of the viral proteins (all curated viral SBLs of the three
             main families) and of the bacterial tree proteins, labelled with its module (data/metadata/
             SBL_CoDomain_Module_Map.tsv; accessions not in the map count as 'Other fusion', the linker as 'Linker').
  Queries    every stretch of >= MIN_SEG aa that no Pfam domain covers, in every SBL_only tip of the three ASR trees
             (viral and bacterial).
  Search     phmmer (HMMER 3), E-value <= E_MAX per domain, hits to the query's own protein ignored; a hit counts
             when the aligned part covers >= MIN_COV of the target segment.
  Recoding   a tip takes the state of its best rescued module (priority as in classify_sbl_architecture_2026:
             virion structure > lysis > cell-wall synthesis > signalling > cell-surface binding > other);
             SBL_only tips without a rescued module are flagged 'uncertain' when they carry the linker only or an
             unannotated stretch of >= LONG_SEG aa (or were already contig-edge truncated).

Inputs : results/reanalysis_2026/06_structure_and_ecology/asr_architecture/<family>_tip_states.tsv;
         results/reanalysis_2026/01_curation_and_context/Final_{Viral_SBL,Bacterial_TripleSource}_Catalog.tsv;
         data/curated_2026/<family>_viral_clean.faa, <family>_bacterial_tree_clean.faa
Outputs: results/reanalysis_2026/06_structure_and_ecology/asr_architecture/
           Unannotated_Region_Rescan_2026.tsv       one row per queried stretch (best hit, module, E-value, coverage)
           <family>_tip_states_rescan.tsv           tip states with rescued tips recoded and an 'uncertain' flag
Run    : python scripts/local_analysis/09_rescan_unannotated_regions_2026.py   (WSL / Linux: pandas, phmmer on PATH)
"""

from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
CUR = RES / "01_curation_and_context"
ASR = RES / "06_structure_and_ecology" / "asr_architecture"
SEQ = BASE / "data" / "curated_2026"
MODULE_MAP = BASE / "data" / "metadata" / "SBL_CoDomain_Module_Map.tsv"
FAMILIES = ["PF00144", "PF00905", "PF13354"]
SBL_ACCS = {"PF00144", "PF00905", "PF13354", "PF00768"}
MIN_SEG, LONG_SEG = 80, 150
E_MAX, MIN_COV = 1e-3, 0.4
PRIORITY = ["Virion structure", "Lysis / peptidoglycan hydrolysis", "Cell-wall synthesis (PBP)", "Signalling / sensor",
            "Cell-surface binding", "Other fusion"]
STATE = {"Virion structure": "Virion_fusion", "Lysis / peptidoglycan hydrolysis": "Surface_lysis_fusion",
         "Cell-surface binding": "Surface_lysis_fusion", "Cell-wall synthesis (PBP)": "Complete_PBP",
         "Signalling / sensor": "Other", "Other fusion": "Other"}
DOM_RE = re.compile(r"(PF\d{5}):[^()+]*\((\d+)-(\d+)\)")


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def domains(arch: str) -> list[tuple[str, int, int]]:
    return [(a, int(s), int(e)) for a, s, e in DOM_RE.findall(arch or "")]


def gaps(length: int, doms: list[tuple[str, int, int]], min_len: int) -> list[tuple[int, int]]:
    covered = sorted((s, e) for _, s, e in doms)
    out, pos = [], 1
    for s, e in covered:
        if s - pos >= min_len:
            out.append((pos, s - 1))
        pos = max(pos, e + 1)
    if length - pos + 1 >= min_len:
        out.append((pos, length))
    return out


def main() -> int:
    modules = dict(pd.read_csv(MODULE_MAP, sep="\t")[["acc", "module"]].itertuples(index=False))
    cat = pd.concat([
        pd.read_csv(CUR / "Final_Viral_SBL_Catalog.tsv", sep="\t", low_memory=False,
                    usecols=["uid", "domain_architecture"]),
        pd.read_csv(CUR / "Final_Bacterial_TripleSource_Catalog.tsv", sep="\t", low_memory=False,
                    usecols=["uid", "domain_architecture"]),
    ]).drop_duplicates("uid").set_index("uid")["domain_architecture"].fillna("")
    seqs: dict[str, str] = {}
    for fam in FAMILIES:
        seqs.update(read_fasta(SEQ / f"{fam}_viral_clean.faa"))
        seqs.update(read_fasta(SEQ / f"{fam}_bacterial_tree_clean.faa"))

    # database of annotated partner segments
    db, db_mod = [], {}
    for uid, s in seqs.items():
        for k, (acc, a, b) in enumerate(domains(cat.get(uid, ""))):
            if acc in SBL_ACCS or b - a + 1 < 30:
                continue
            sid = f"DB{len(db_mod):06d}"
            db.append(f">{sid}\n{s[a - 1:b]}")
            db_mod[sid] = (acc, modules.get(acc, "Other fusion"), uid)
    # queries: unannotated stretches of SBL_only tips
    tips = pd.concat([pd.read_csv(ASR / f"{fam}_tip_states.tsv", sep="\t").assign(family=fam) for fam in FAMILIES])
    q, q_info = [], {}
    for r in tips[tips["state"] == "SBL_only"].itertuples():
        s = seqs[r.tip]
        for a, b in gaps(len(s), domains(cat.get(r.tip, "")), MIN_SEG):
            qid = f"Q{len(q_info):06d}"
            q.append(f">{qid}\n{s[a - 1:b]}")
            q_info[qid] = (r.family, r.tip, r.domain, a, b)
    print(f"database: {len(db_mod)} partner segments; queries: {len(q_info)} unannotated stretches "
          f"in {len({v[1] for v in q_info.values()})} SBL_only tips")

    with tempfile.TemporaryDirectory() as td:
        qf, df, out = Path(td) / "q.faa", Path(td) / "db.faa", Path(td) / "hits.domtbl"
        qf.write_text("\n".join(q) + "\n")
        df.write_text("\n".join(db) + "\n")
        subprocess.run(["phmmer", "--cpu", "16", "--noali", "-E", str(E_MAX), "--domE", str(E_MAX),
                        "--domtblout", str(out), str(qf), str(df)], check=True, stdout=subprocess.DEVNULL)
        rows = []
        for line in out.read_text().splitlines():
            if line.startswith("#"):
                continue
            f = line.split()
            tname, tlen, qname = f[0], int(f[2]), f[3]
            i_e, score, ali_from, ali_to = float(f[12]), float(f[13]), int(f[17]), int(f[18])
            acc, mod, t_uid = db_mod[tname]
            if t_uid == q_info[qname][1]:
                continue
            cov = (ali_to - ali_from + 1) / tlen
            rows.append((qname, acc, mod, t_uid, i_e, score, round(cov, 3)))
    hits = pd.DataFrame(rows, columns=["qid", "hit_acc", "hit_module", "hit_uid", "i_evalue", "score", "target_cov"])
    good = hits[(hits["i_evalue"] <= E_MAX) & (hits["target_cov"] >= MIN_COV)]
    best = good.sort_values(["qid", "i_evalue", "score"], ascending=[True, True, False]).drop_duplicates("qid")

    seg = pd.DataFrame([(k, *v) for k, v in q_info.items()], columns=["qid", "family", "tip", "domain", "start", "end"])
    seg["length"] = seg["end"] - seg["start"] + 1
    seg = seg.merge(best, on="qid", how="left")
    seg.drop(columns="qid").to_csv(ASR / "Unannotated_Region_Rescan_2026.tsv", sep="\t", index=False)

    rank = {m: i for i, m in enumerate(PRIORITY)}
    for fam in FAMILIES:
        tp = pd.read_csv(ASR / f"{fam}_tip_states.tsv", sep="\t")
        tp["state_primary"] = tp["state"]
        tp["rescan"] = "none"
        sf = seg[seg["family"] == fam]
        for tip, g in sf.groupby("tip"):
            mods = [m for m in g["hit_module"].dropna() if m != "Linker"]
            i = tp.index[tp["tip"] == tip][0]
            codom = str(tp.at[i, "co_domains"]) if pd.notna(tp.at[i, "co_domains"]) else ""
            if mods:
                m = min(mods, key=lambda x: rank.get(x, len(PRIORITY)))
                tp.at[i, "state"] = STATE.get(m, "Other")
                tp.at[i, "rescan"] = "rescued:" + m
            elif "PF21722" in codom or (g["hit_module"] == "Linker").any():
                tp.at[i, "rescan"] = "linker_only"
            elif (g["length"] >= LONG_SEG).any():
                tp.at[i, "rescan"] = "unannotated_long"
        tp.loc[(tp["state"] == "SBL_only") & tp["co_domains"].fillna("").str.contains("PF21722")
               & (tp["rescan"] == "none"), "rescan"] = "linker_only"
        tp["uncertain"] = (tp["state"] == "SBL_only") & (
            tp["rescan"].isin(["linker_only", "unannotated_long"]) | tp["edge_truncated"].astype(str).eq("True"))
        tp.to_csv(ASR / f"{fam}_tip_states_rescan.tsv", sep="\t", index=False)
        print(f"\n{fam}: rescan outcome of SBL_only tips")
        print(pd.crosstab(tp.loc[tp["state_primary"] == "SBL_only", "rescan"],
                          tp.loc[tp["state_primary"] == "SBL_only", "domain"]).to_string())
        print(f"  state changes: {pd.crosstab(tp['state_primary'], tp['state']).to_dict()}")
        print(f"  uncertain SBL_only tips: {int(tp['uncertain'].sum())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
