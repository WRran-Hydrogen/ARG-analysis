#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --job-name=gvmag_qc
#SBATCH --output=gvmag_qc_%j.out
# GVMAG contig-level check (2026-12-02, viral-evidence QC): every GVMAG record of the context FASTA (IMG/VR v4.1 gives
# one nucleotide contig per GVMAG) through CheckV one contig at a time, geNomad on all of them (contigs are classified
# independently), and Pfam-A (--cut_ga) on the CheckV prodigal-gv proteins for NCLDV core genes.
# Summarise locally with 07_gvmag_contig_summary.py; verdicts in QC_audit_2026-12-02/GVMAG_SBL_Verdicts.tsv.
# Run as Slurm jobs 5241917 (CheckV, Pfam) and 5241949 (geNomad).
set -uo pipefail
B=/gpfs/scratch/hcb24wcu/sbl_reanalysis/qc_gvmag_2026-12-02
J=/gpfs/scratch/hcb24wcu/.claude-science/jobs/51cc034a-db28-4839-aa5e-33d23596d245   # SBL_HPC_PRODIGAL_DIR
DB=/gpfs/scratch/hcb24wcu/sbl_db
SK=/gpfs/home/hcb24wcu/micromamba/envs/sbl/bin/seqkit
mkdir -p $B && cd $B
$SK grep -r -p GVMAG $J/sbl_contigs.fna > gvmag_contigs.fna
$SK fx2tab -n -l gvmag_contigs.fna > gvmag_contigs_len.tsv
$SK split -i -O split gvmag_contigs.fna
export PATH=/gpfs/home/hcb24wcu/micromamba/envs/checkV/bin:$PATH
for f in split/*.fna; do
  n=$(basename $f .fna)
  checkv end_to_end $f checkv/$n -d $DB/checkv-db-v1.5 -t 16 > checkv_$n.log 2>&1 || echo "checkv failed $n"
done
mkdir -p pfam
cat checkv/*/tmp/proteins.faa > pfam/all_proteins.faa
/gpfs/home/hcb24wcu/.pixi/bin/hmmsearch --cut_ga --cpu 16 --domtblout pfam/pfam.domtbl $DB/Pfam-A.hmm pfam/all_proteins.faa >/dev/null
export PATH=/gpfs/home/hcb24wcu/micromamba/envs/genomad/bin:$PATH
genomad end-to-end --cleanup --threads 16 gvmag_contigs.fna genomad_all $DB/genomad_db > genomad_all.log 2>&1 || echo "genomad failed"
