#!/usr/bin/env bash
# Re-fit tdg09 on the simulated null replicates (see 77_tdg09_parametric_bootstrap_2026.py).
#
# Each simulated super-alignment holds R replicates of the testable columns laid
# end to end.  tdg09 fits every column independently, so one invocation over
# R*L columns is equivalent to R invocations over L columns and keeps all eight
# threads busy; sim_rR_sS_index.tsv maps each simulated column back to its
# replicate and source site.
#
# The refit must use the same tree, the same group labelling and the same
# program as the real analysis -- the point of the exercise is to calibrate
# THIS estimator, optimiser quirks and all, not an idealised version of it.
set -u
JAR=/tmp/claude-1000/s/316318779105/scratchpad/tdg09/tdg09/dist/tdg09.jar
SCR=/tmp/claude-1000/s/316318779105/scratchpad/tdg09_bootstrap
TD=/home/hydrogen/Koofr/SBL_research/results/reanalysis_2026/09_revision_panels_2026/functional_divergence/tdg09

# Order: the primary contrast and its control first, then the shallow cohort
# (cheap, and the cohort whose site counts were written up as an artefact),
# then the third full contrast.
for spec in "full/NcvBa Nc Ba" "full/PhvBa Ph Ba" \
            "shallow/NcvBa Nc Ba" "shallow/NcvPh Nc Ph" "shallow/PhvBa Ph Ba" \
            "full/NcvPh Nc Ph"; do
  set -- $spec
  run=$1; g1=$2; g2=$3
  d=$SCR/$run
  phy=$(ls $d/sim_r*.phy 2>/dev/null | head -1)
  [ -z "$phy" ] && { echo "SKIP $run (no simulation)"; continue; }
  cp -f $TD/$run/tree_clade.nwk $d/
  echo "=== $run : $g1 vs $g2 : $(basename $phy) : $(date -Is)"
  ( cd $d && java -cp $JAR tdg09.Analyse -alignment $(basename $phy) \
      -tree tree_clade.nwk -groups $g1 $g2 -threads 8 > sim_out.yaml 2> sim_err.txt ) \
    && echo "    done $(date -Is)  columns=$(grep -c '^- \[' $d/sim_out.yaml)" \
    || echo "    FAILED $run"
done
echo ALL_BOOTSTRAP_RUNS_FINISHED
