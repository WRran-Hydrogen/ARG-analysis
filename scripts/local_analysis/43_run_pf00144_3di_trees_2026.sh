#!/usr/bin/env bash
# ==============================================================================
# PF00144 structure-set trees on one taxon set and one column grid (alignments of script 42):
#   aa      amino acids only                (ModelFinder over LG, WAG, Q.pfam)
#   tdi     3Di letters only                (substitution matrix estimated from this alignment, see below)
#   aa_tdi  both, as two partitions with linked branch lengths scaled per partition (-p)
# Every tree: IQ-TREE 3, -B 1000 --bnni -alrt 1000, seed 20261121.
#
# 3Di matrix. IQ-TREE 3.1.4 has no built-in 3Di model, so a general time-reversible 20-state matrix is estimated
# from the 3Di alignment itself (QMaker procedure): a fast Poisson+G4 3Di tree, then GTR20+FO+G4 on that fixed
# topology; the matrix is written to Q.3DI.PF00144 (PAML format) and used as a fixed model with ModelFinder choosing
# the rate heterogeneity. The topology used for the estimate comes from the 3Di data only. The file name is upper
# case because ModelFinder upper-cases the names given to --mset before it looks for a model file.
#
# Usage : bash scripts/local_analysis/43_run_pf00144_3di_trees_2026.sh [threads]
# Output: results/reanalysis_2026/03_primary_trees/struct_3di_PF00144/trees/{aa,tdi,aa_tdi}.*
# ==============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
D="$ROOT/results/reanalysis_2026/03_primary_trees/struct_3di_PF00144"
T="${1:-4}"
IQ="${SBL_IQTREE:-iqtree3}"
SEED=20261121
mkdir -p "$D/trees"
cd "$D/trees"
cp -f ../PF00144.struct.aa.fa aa.fa
cp -f ../PF00144.struct.3di.fa tdi.fa
best_model() { sed -n 's/^Best-fit model according to BIC: //p' "$1"; }

[ -s aa.treefile ] || "$IQ" -s aa.fa -st AA -m MFP --mset LG,WAG,Q.pfam -B 1000 --bnni -alrt 1000 -seed $SEED -T "$T" --prefix aa -quiet

if [ ! -s Q.3DI.PF00144 ]; then
  "$IQ" -s tdi.fa -st AA -m Poisson+G4 --fast -seed $SEED -T "$T" --prefix tdi_guide -quiet
  "$IQ" -s tdi.fa -st AA -te tdi_guide.treefile -m GTR20+FO+G4 -seed $SEED -T "$T" --prefix tdi_gtr20 -quiet
  grep -A 21 "can be used as input for IQ-TREE" tdi_gtr20.iqtree | tail -n 20 > Q.3DI.PF00144
  [ "$(wc -l < Q.3DI.PF00144)" -eq 20 ] || { echo "3Di matrix not found in tdi_gtr20.iqtree" >&2; exit 1; }
fi

[ -s tdi.treefile ] || "$IQ" -s tdi.fa -st AA -m MFP --mset Q.3DI.PF00144 -B 1000 --bnni -alrt 1000 -seed $SEED -T "$T" --prefix tdi -quiet

AA_MODEL="$(best_model aa.iqtree)"; TDI_MODEL="$(best_model tdi.iqtree)"
cat > aa_tdi.partitions.nex <<EOF
#nexus
begin sets;
  charset aa = aa.fa: *;
  charset tdi = tdi.fa: *;
  charpartition both = ${AA_MODEL}: aa, ${TDI_MODEL}: tdi;
end;
EOF
[ -s aa_tdi.treefile ] || "$IQ" -p aa_tdi.partitions.nex -B 1000 --bnni -alrt 1000 -seed $SEED -T "$T" --prefix aa_tdi -quiet
echo "aa model: $AA_MODEL; 3Di model: $TDI_MODEL"
