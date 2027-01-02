# Where these four files come from

Reduced from the pipeline's own upstream outputs on hali, 2027-01-02, and kept here so that
`scripts/local_analysis/84_ncldv_genomic_neighbourhood_2026.py` runs from the repository alone.
The sources are the same files that built
`results/reanalysis_2026/01_curation_and_context/Phase2_Viral_Genomic_Neighborhoods_Full.tsv`.

| file | source on hali | reduction |
|---|---|---|
| `contig_orf_pfam.tsv.gz` | `.claude-science/jobs/de0940b0-30bb-4600-b9b4-8d08be21b013/orfs_pfam.domtbl` (whole-genome Pfam-A `--cut_ga` over every ORF of every SBL-carrying contig) | one row per domain hit: contig, ORF index, Pfam accession without version, ali from/to, i-Evalue, target length; kept for the 1,810 cohort contigs only |
| `contig_orf_len.tsv.gz` | `.claude-science/jobs/51cc034a-.../all_orfs.faa` via the symlink in the same job folder (Prodigal meta ORFs) | contig, ORF index, amino-acid length, for every ORF on those contigs, annotated or not |
| `contig_orf_inventory.tsv.gz` | the same FASTA | contig, number of ORFs, lowest and highest ORF index |
| `pfam_names.tsv` | `sbl_db/Pfam-A.clans.tsv` | accession, clan, name, description, for the 2,956 accessions that occur on these contigs |

The ORF names in the sources are `<uvig>_<n>`; `contig` is the `<uvig>` part and `orf_idx` the `<n>`.
`aa_len` excludes the stop codon that the FASTA sequence does not carry, so the catalogue's `seq_len`
equals `aa_len` for the same protein, while the domtbl's own `tlen` is `aa_len`. Note that the
trailing integer of a locus uid is the *source's* gene number and frequently is not `<n>`: see item 8
of `docs/REVISION_2026_RESULT_TABLE_ERRATA.md`.

The commands, run in `/gpfs/scratch/hcb24wcu/nbhd_bg_2027`:

```
J=/gpfs/scratch/hcb24wcu/.claude-science/jobs/de0940b0-30bb-4600-b9b4-8d08be21b013
awk '!/^#/ && NF>20 {split($5,a,"."); print $1"\t"$3"\t"a[1]"\t"$18"\t"$19"\t"$13}' $J/orfs_pfam.domtbl > orf_pfam_coords.tsv
awk '/^>/{if(n)print n"\t"L; split($1,a,">"); n=a[2]; L=0; next} {L+=length($0)} END{if(n)print n"\t"L}' $J/all_orfs.faa > orf_len.tsv
cp /gpfs/scratch/hcb24wcu/sbl_db/Pfam-A.clans.tsv .
```

then filtered to the cohort contigs locally.
