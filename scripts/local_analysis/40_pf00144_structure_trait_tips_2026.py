#!/usr/bin/env python3
"""
Tip traits of the PF00144 primary tree for the structure-trait ASR (script 41) and the 3Di tree comparison (script 44).

One row per tip of PF00144.primary.rooted.treefile (1,916 tips) plus one row per functional anchor (35) of the v2
anchor alignment. Traits:
  motif2_state  HMM columns 144-146 (Motif2_SDN_YAN_SXN of PerSite_Domain_Selection_Metrics_2026.tsv), read from the
                v2 anchor-tree protein alignment (hmmalign match states; holds every tree tip, also those without a
                nucleotide record):
                  YxN       Tyr at 144 and Asn at 146 (class C YAN / DD-peptidase YSN form)
                  Yx_nonN   Tyr at 144, a residue other than Asn at 146 (family VIII esterase form: EstB YSL, EstU1 YGH)
                  no_Tyr    residues at all three columns, no Tyr at 144
                  NA        any of the three columns is a gap (missing data in the ASR)
                No +-2 column shift is applied (script 14 accepts one for the catalogue classes).
  motif3_state  HMM columns 285-287 (Motif3_KTG): KxG, HxG, WxG by the residue at 285 with Gly at 287; other for any
                other residue triplet; NA when a column is a gap.
  struct_*      Foldseek best6_class and max-qTM values of esterase_similarity_2026/per_sequence.tsv (viral
                "SBL domain only" tips with an ESMFold model only; bacterial tips have none).
  localisation  consensus_localisation of localisation_2026/consensus/Localisation_Consensus_2026.tsv (viral tips).
  anchor_*      assignment and support flag of v2_anchors/analysis/v2_tip_assignments.tsv.

Inputs : 03_primary_trees/v2_anchors/alignments/PF00144.v2.hmm_out.fa, 06_structure_and_ecology/asr_architecture/
         PF00144_tip_states.tsv, esterase_similarity_2026/per_sequence.tsv, localisation_2026/consensus/
         Localisation_Consensus_2026.tsv, 03_primary_trees/v2_anchors/analysis/v2_tip_assignments.tsv
Outputs: 06_structure_and_ecology/structure_trait_asr_2026/PF00144_structure_trait_tips.tsv,
         PF00144_anchor_motifs.tsv, PF00144_motif_by_structure_class.tsv
Run    : python scripts/local_analysis/40_pf00144_structure_trait_tips_2026.py
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results" / "reanalysis_2026"
ECO = R / "06_structure_and_ecology"
OUT = ECO / "structure_trait_asr_2026"
ALN = R / "03_primary_trees" / "v2_anchors" / "alignments" / "PF00144.v2.hmm_out.fa"
HMM_LEN = 329
M1, M2, M3 = (54, 57), (144, 146), (285, 287)


def cols(seq: str, span: tuple[int, int]) -> str:
    return seq[span[0] - 1:span[1]]


def motif2_state(t: str) -> str | None:
    if "-" in t:
        return None
    if t[0] != "Y":
        return "no_Tyr"
    return "YxN" if t[2] == "N" else "Yx_nonN"


def motif3_state(t: str) -> str | None:
    if "-" in t:
        return None
    if t[2] == "G" and t[0] in "KHW":
        return f"{t[0]}xG"
    return "other"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    aln = {r.id: str(r.seq).upper() for r in SeqIO.parse(ALN, "fasta")}
    assert {len(s) for s in aln.values()} == {HMM_LEN}, "alignment is not the PF00144 match-state grid"
    mot = pd.DataFrame([(k, cols(s, M1), cols(s, M2), cols(s, M3)) for k, s in aln.items()],
                       columns=["tip", "motif1_SxxK", "motif2_triplet", "motif3_triplet"])
    mot["motif2_state"] = mot.motif2_triplet.map(motif2_state)
    mot["motif3_state"] = mot.motif3_triplet.map(motif3_state)

    tips = pd.read_csv(ECO / "asr_architecture" / "PF00144_tip_states.tsv", sep="\t")
    tips = tips[["tip", "domain", "state", "architecture_class", "partial_orf", "qc_exclude"]].rename(
        columns={"state": "architecture_state"})
    d = tips.merge(mot, on="tip", how="left", validate="one_to_one")
    assert d.motif2_triplet.notna().all(), "tree tips missing from the v2 alignment"

    ps = pd.read_csv(ECO / "esterase_similarity_2026" / "per_sequence.tsv", sep="\t")
    ps = ps[ps.family == "PF00144"]
    keep = ["uid", "viral_phylum", "best6_class", "best_ref_class", "best_ref_qTM"] + [c for c in ps if c.startswith("maxqTM_")]
    d = d.merge(ps[keep].rename(columns={"uid": "tip", "best6_class": "struct_best6_class",
                                         "best_ref_class": "struct_best_ref_class",
                                         "best_ref_qTM": "struct_best_ref_qTM"}), on="tip", how="left")
    loc = pd.read_csv(ECO / "localisation_2026" / "consensus" / "Localisation_Consensus_2026.tsv", sep="\t")
    loc = loc[loc.family == "PF00144"].drop_duplicates("uid")
    d = d.merge(loc[["uid", "consensus_localisation", "host_group"]].rename(
        columns={"uid": "tip", "consensus_localisation": "localisation"}), on="tip", how="left")
    va = pd.read_csv(R / "03_primary_trees" / "v2_anchors" / "analysis" / "v2_tip_assignments.tsv", sep="\t")
    va = va[va.family == "PF00144"]
    d = d.merge(va[["tip", "assignment", "node_UFBoot", "supported"]].rename(
        columns={"assignment": "anchor_assignment", "node_UFBoot": "anchor_node_UFBoot",
                 "supported": "anchor_supported"}), on="tip", how="left")
    d.to_csv(OUT / "PF00144_structure_trait_tips.tsv", sep="\t", index=False)

    anc = mot[mot.tip.str.startswith("ANCHOR|")].copy()
    anc.insert(1, "anchor_group", anc.tip.str.split("|").str[2])
    anc.sort_values(["anchor_group", "tip"]).to_csv(OUT / "PF00144_anchor_motifs.tsv", sep="\t", index=False)

    s = d[d.struct_best6_class.notna()]
    rows = []
    for trait in ("motif2_state", "motif3_state"):
        ct = pd.crosstab(s[trait].fillna("NA"), s.struct_best6_class)
        ct.insert(0, "trait", trait)
        rows.append(ct.reset_index().rename(columns={trait: "state"}))
    pd.concat(rows).to_csv(OUT / "PF00144_motif_by_structure_class.tsv", sep="\t", index=False)

    print(f"tips {len(d)} (viral {(d.domain == 'Viral').sum()}), anchors {len(anc)}")
    for trait in ("motif2_state", "motif3_state"):
        print(pd.crosstab(d[trait].fillna("NA"), d.domain).to_string())
    print(f"with structure class {d.struct_best6_class.notna().sum()}, with localisation {d.localisation.notna().sum()}")


if __name__ == "__main__":
    main()
