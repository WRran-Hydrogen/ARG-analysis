#!/usr/bin/env python3
"""The focused version of the donor tree: can the pseudo-PBP loss be placed before the transfer?

Script 48 writes a 1,161-tip donor alignment that is run on the cluster. This builds the subset that
answers the one question on a tree small enough to run on a workstation, and runs IQ-TREE on it:

  every bacterial nr85 representative that has itself lost the SXXK nucleophile (105), the ancient
  HGT clade that holds the viral pseudo-PBPs (P-PF00905-VC001: 28 viral + 2 bacterial tips, UFBoot
  100, direction B->V under all four rootings), its five bacterial sister tips, the remaining viral
  loss lineages, the nearest bacterial relatives of all of those, and the primary tree's outgroup.

If a viral loss lineage is sister to a bacterial loss-carrier, the nucleophile was already gone when
the gene was transferred. If instead the loss-carriers fall outside the clade, or inside it, the loss
happened on the viral side after the transfer.

Model and support settings follow the PF00905 primary tree (Q.pfam+R10, UFBoot 1000 + --bnni,
SH-aLRT 1000). The sister-PRE outgroup is not monophyletic in these trees, so the tree is rooted the
way every other tree in the paper is: the same exact MAD implementation, reused from
scripts/hpc/04_hgt_inference/01_hgt_inference.root_mad (see 14_mad_root_v2_anchor_trees.py).

Usage: 50_build_pf00905_focused_donor_tree_2026.py [threads]
Writes results/reanalysis_2026/06_structure_and_ecology/pseudo_pbp_origin_2026/focused/.
"""
import os
import subprocess
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = os.path.join(ROOT, "results", "reanalysis_2026")
OUT = os.path.join(R, "06_structure_and_ecology", "pseudo_pbp_origin_2026")
FOC = os.path.join(OUT, "focused")
ALN = os.path.join(OUT, "alignments", "donor_tree.hmm_out.fa")
HGT = os.path.join(R, "04_hgt_inference", "ancient_hgt", "Ancient_HGT_Clades.tsv")
OUTGRP = os.path.join(R, "03_primary_trees", "PF00905_outgroup.txt")
IQTREE = os.path.join(ROOT, ".pixi", "envs", "default", "bin", "iqtree")
CLADE = "P-PF00905-VC001"      # the ancient B->V clade that holds the viral pseudo-PBPs
KEEP_NEIGH = 3                 # bacterial relatives kept per focal sequence
MODEL = "Q.pfam+R10"
SEED = 20261207


def read_fasta(path):
    recs, sid, buf = {}, None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if sid is not None:
                recs[sid] = "".join(buf)
            sid, buf = line[1:].split()[0], []
        else:
            buf.append(line)
    if sid is not None:
        recs[sid] = "".join(buf)
    return recs


def main():
    threads = sys.argv[1] if len(sys.argv) > 1 else str(os.cpu_count() or 4)
    os.makedirs(FOC, exist_ok=True)
    aln = read_fasta(ALN)
    mem = pd.read_csv(os.path.join(OUT, "donor_tree_membership.tsv"), sep="\t")
    ns = pd.read_csv(os.path.join(OUT, "PF00905_Nucleophile_States_2026.tsv"), sep="\t").set_index("id")
    nb = pd.read_csv(os.path.join(OUT, "donor_tree_neighbours.m8"), sep="\t",
                     names="qseqid sseqid pident length evalue bitscore qcovhsp scovhsp".split())

    hgt = pd.read_csv(HGT, sep="\t", low_memory=False)
    row = hgt[hgt.clade_id == CLADE]
    if row.empty:
        sys.exit(f"{CLADE} not in {HGT}")
    row = row.iloc[0]
    clade_tips = str(row.clade_tips).split(";")
    sister_tips = str(row.neighbour_tips).split(";")

    keep, why = set(), {}

    def mark(i, tag):
        if i in aln:
            keep.add(i)
            why.setdefault(i, set()).add(tag)

    for i in mem[mem.reasons.str.contains("bacterial_nucleophile_loss")].id:
        mark(i, "bacterial_nucleophile_loss")
    for i in mem[mem.reasons.str.contains("viral_nucleophile_loss")].id:
        mark(i, "viral_nucleophile_loss")
    for i in clade_tips:
        mark(i, f"in_{CLADE}")
    for i in sister_tips:
        mark(i, f"sister_of_{CLADE}")
    for i in [l.strip() for l in open(OUTGRP) if l.strip()]:
        mark(i, "outgroup")
    focal = set(keep)
    top = (nb[nb.qseqid.isin(focal)].sort_values("bitscore", ascending=False)
             .groupby("qseqid").head(KEEP_NEIGH))
    for i in top.sseqid:
        mark(i, "bacterial_neighbour")

    sub = os.path.join(FOC, "focused.hmm_out.fa")
    with open(sub, "w") as fh:
        for i in sorted(keep):
            fh.write(f">{i}\n{aln[i]}\n")
    prov = pd.DataFrame([dict(tip=i, reasons=",".join(sorted(why[i])),
                              nucleophile_state=ns.nucleophile_state.get(i),
                              motif1=ns.motif1.get(i), pool=ns.pool.get(i))
                         for i in sorted(keep)])
    prov.to_csv(os.path.join(FOC, "focused_membership.tsv"), sep="\t", index=False)
    print(f"focused tree: {len(keep)} tips")
    print("  pools:", prov.pool.value_counts().to_dict())
    print("  nucleophile state:", prov.nucleophile_state.value_counts(dropna=False).to_dict())
    print("  of the bacterial loss-carriers kept:",
          int(prov.reasons.str.contains("bacterial_nucleophile_loss").sum()))

    prefix = os.path.join(FOC, "PF00905.focused")
    if not os.path.exists(prefix + ".treefile"):
        cmd = [IQTREE, "-s", sub, "-m", MODEL, "-B", "1000", "--bnni", "-alrt", "1000",
               "-T", threads, "--seed", str(SEED), "--prefix", prefix]
        print("\n$", " ".join(cmd[:10]), "...", flush=True)
        subprocess.run(cmd, check=True)
    mad_root(prefix + ".treefile", prefix + ".mad_rooted.treefile")


def mad_root(src, dst):
    """MAD-root with the paper's own implementation (scripts/hpc/04_hgt_inference/01_hgt_inference)."""
    import importlib.util
    from pathlib import Path
    mod_path = os.path.join(ROOT, "scripts", "hpc", "04_hgt_inference", "01_hgt_inference.py")
    sys.path.insert(0, os.path.dirname(mod_path))
    spec = importlib.util.spec_from_file_location("hgt_inference", mod_path)
    hgt = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(hgt)
    rooted, meta = hgt.root_mad(open(src).read().strip())
    hgt.write_rooted_treefile(rooted, Path(dst))  # the helper takes a Path, not a str
    print(f"MAD-rooted -> {dst}  {meta}")


if __name__ == "__main__":
    main()
