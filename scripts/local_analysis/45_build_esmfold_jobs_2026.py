#!/usr/bin/env python3
"""Build the ESMFold input set for the viral SBL structure refold (2026-12-06).

Why a refold rather than a top-up. The models in data/structures/ProteinStructure/ were produced
by an earlier stage and are attached to a curated gene only by exact uid match, so which proteins
have one is an accident of that stage, not a designed subset: only 420 of the 1,410 main-text
"SBL domain only" rows are covered. They also use an older domain slice than the current curation
(e.g. IMGVR_UViG_GVMAG-S-3300000558-93_000001|3300000558|Draft_10126137_35 is modelled over
residues 8-337, 330 aa, while <family>_viral_dom.faa now carries 351 aa for that protein). Mixing
two slice conventions and two model provenances in one Foldseek comparison is not defensible, so
every sequence in both target sets is refolded here with one model and one slice convention.

Scope. The requested sets were "SBL domain only" (1,410) and the pseudo-PBPs, but the pseudo-PBP
group is entirely contained in the first (overlap 352/352), so it adds no sequence. Rather than
fold 1,410 and come back for the rest, this covers every main_text curated viral SBL of the three
families (3,208), because the co-option argument is a comparison *between* architecture classes
and the present coverage cannot support one: 759 of 3,208 have a model, ranging from 420/1,410 for
SBL domain only down to 2/167 for Cell-surface binding. Folding order puts the two requested sets
first, so they are complete before the rest starts.

Labels carried per sequence:
  architecture_class  from Viral_SBL_Architecture_Classes_2026.tsv
  pseudo_PBP          TP_only_noSxxK in PF00905_Viral_Lineage_Groups_2026.tsv (the post-QC group;
                      the localisation module froze a pre-QC list of 403 for the same group)

Sequences are the current domain slices, data/curated_2026/<family>_viral_dom.faa, taken verbatim.

Writes to results/reanalysis_2026/08_structures_2026/esmfold_input/:
  esmfold_input.faa       two-line FASTA, ids str00001.. ordered by priority group then by length
                          descending (longest first, so a shard that runs out of GPU memory does
                          so on its first sequences rather than after hours of work)
  esmfold_manifest.tsv    str_id, uid, family, architecture_class, pseudo_PBP, priority,
                          viral_phylum, dom_len, mmseqs85 cluster and nr85-representative flag
                          (near-duplicates: weight or subset by cluster before any between-group
                          test, these sets are not nr85-deduplicated)
  missing_sequences.tsv   target uids with no row in the family domain FASTA, if any
"""
import os
import sys
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SE = os.path.join(ROOT, "results/reanalysis_2026/06_structure_and_ecology")
PP = os.path.join(ROOT, "results/reanalysis_2026/07_structure_fig4/pf00905_pseudo_pbp")
CUR = os.path.join(ROOT, "data/curated_2026")
CAT = os.path.join(ROOT, "results/reanalysis_2026/01_curation_and_context/Final_Viral_SBL_Catalog.tsv")
OUT = os.path.join(ROOT, "results/reanalysis_2026/08_structures_2026/esmfold_input")
FAMS = ["PF00144", "PF00905", "PF13354"]


def read_fasta(path):
    """uid -> sequence, headers are bare uids in <family>_viral_dom.faa."""
    seqs, uid, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if line.startswith(">"):
                if uid is not None:
                    seqs[uid] = "".join(buf)
                uid, buf = line[1:].strip(), []
            elif uid is not None:
                buf.append(line.strip())
    if uid is not None:
        seqs[uid] = "".join(buf)
    return seqs


def main():
    arch = pd.read_csv(os.path.join(SE, "Viral_SBL_Architecture_Classes_2026.tsv"), sep="\t")
    arch["main_text"] = arch["main_text"].astype(str) == "True"
    tgt = arch[arch.main_text & arch.family.isin(FAMS)][["uid", "family", "architecture_class"]].copy()

    grp = pd.read_csv(os.path.join(PP, "PF00905_Viral_Lineage_Groups_2026.tsv"), sep="\t")
    pseudo = set(grp.loc[grp.group == "TP_only_noSxxK", "uid"])
    tgt["pseudo_PBP"] = tgt.uid.isin(pseudo)
    sbl_only = set(tgt.loc[tgt.architecture_class == "SBL domain only", "uid"])
    print(f"main-text curated {len(tgt)} uids; SBL domain only {len(sbl_only)}, "
          f"pseudo_PBP {len(pseudo)}, pseudo_PBP inside SBL domain only {len(pseudo & sbl_only)}")

    # 1 = the two requested sets (pseudo-PBP is a subset of SBL domain only), 2 = everything else.
    tgt["priority"] = (~tgt.uid.isin(sbl_only)).astype(int) + 1

    seqs = {}
    for fam in FAMS:
        seqs.update({u: (fam, s) for u, s in read_fasta(os.path.join(CUR, f"{fam}_viral_dom.faa")).items()})

    rows, missing = [], []
    for r in tgt.itertuples(index=False):
        hit = seqs.get(r.uid)
        if hit is None:
            missing.append({"uid": r.uid, "family": r.family, "architecture_class": r.architecture_class,
                            "reason": "no row in domain FASTA"})
            continue
        fam_fasta, seq = hit
        if fam_fasta != r.family:
            missing.append({"uid": r.uid, "family": r.family, "architecture_class": r.architecture_class,
                            "reason": f"family mismatch, sequence came from {fam_fasta}"})
            continue
        rows.append({"uid": r.uid, "family": r.family, "architecture_class": r.architecture_class,
                     "pseudo_PBP": r.pseudo_PBP, "priority": r.priority, "seq": seq, "dom_len": len(seq)})
    df = pd.DataFrame(rows)
    if df.empty:
        sys.exit("no sequences resolved")

    lin = pd.read_csv(os.path.join(SE, "UViG_Viral_Lineage_Map_2026.tsv"), sep="\t")
    phy = dict(zip(lin.uvig, lin.viral_phylum.astype(str)))
    df["viral_phylum"] = df.uid.str.split("|").str[0].map(phy).fillna("NA")

    cat = pd.read_csv(CAT, sep="\t", usecols=["uid", "mmseqs85_cluster_id", "viral_nr85_rep_uid",
                                              "in_viral_nr85_rep", "viral_cluster_size"])
    df = df.merge(cat, on="uid", how="left")

    # Requested sets first; within a group longest first, so an out-of-memory shard fails on its
    # first sequences rather than after hours of work.
    df = df.sort_values(["priority", "dom_len", "uid"], ascending=[True, False, True]).reset_index(drop=True)
    df.insert(0, "str_id", [f"str{i:05d}" for i in range(1, len(df) + 1)])

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "esmfold_input.faa"), "w") as fh:
        for r in df.itertuples(index=False):
            fh.write(f">{r.str_id}\n{r.seq}\n")
    df.drop(columns=["seq"]).to_csv(os.path.join(OUT, "esmfold_manifest.tsv"), sep="\t", index=False)
    pd.DataFrame(missing, columns=["uid", "family", "architecture_class", "reason"]).to_csv(
        os.path.join(OUT, "missing_sequences.tsv"), sep="\t", index=False)

    print(f"\nwrote {len(df)} sequences to {OUT}")
    print(f"missing: {len(missing)}")
    print(f"\npriority 1 (requested: SBL domain only, incl. {int(df.pseudo_PBP.sum())} pseudo-PBP): "
          f"{(df.priority == 1).sum()}  -> str00001..str{(df.priority == 1).sum():05d}")
    print(f"priority 2 (other architecture classes): {(df.priority == 2).sum()}")
    print("\nby architecture class:\n" + df.architecture_class.value_counts().to_string())
    print("\nby family:\n" + df.family.value_counts().to_string())
    print("\nby phylum:\n" + df.viral_phylum.value_counts().to_string())
    print(f"\ndomain length: min {df.dom_len.min()}, median {int(df.dom_len.median())}, "
          f"max {df.dom_len.max()}, total residues {df.dom_len.sum():,}")
    print(f"distinct mmseqs85 clusters: {df.mmseqs85_cluster_id.nunique()} "
          f"(nr85 representatives: {(df.in_viral_nr85_rep.astype(str) == 'True').sum()})")


if __name__ == "__main__":
    main()
