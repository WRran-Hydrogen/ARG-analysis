#!/bin/bash
# Search crystal reference sequences (SEQRES chain A) against PF00144 tree tip domains (MMseqs2, WSL). Run from repo root.
set -e
W=$HOME/treecheck; mkdir -p $W
OUT=results/reanalysis_2026/06_structure_and_ecology/localisation_2026/tree_checks
/home/hydrogen/miniconda3/bin/python $OUT/pdb_seqres.py > $OUT/reference_seqres.faa
$HOME/miniconda3/envs/MMseqs/bin/mmseqs easy-search $OUT/reference_seqres.faa data/curated_2026/PF00144_combined_tree_dom.faa \
  $OUT/refs_vs_PF00144_tips.m8 $W/tmp -s 7.5 --max-seqs 2000 -e 1e-3 \
  --format-output query,target,pident,alnlen,evalue,bits,qcov,tcov > $W/mmseqs.log 2>&1
