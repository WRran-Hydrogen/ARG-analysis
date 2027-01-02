# Where these two files come from

Pulled from the pipeline's own upstream outputs on hali, 2027-01-02, for
`scripts/local_analysis/85_ncldv_habitat_host_and_decay_2026.py`. They extend
`../../neighbourhood_2026/inputs/` with the two things that reduction left out and
the decay analysis needs: the gene caller's completeness flag, and HMM-side
coordinates for the PF00144 hits.

| file | source on hali | reduction |
|---|---|---|
| `orf_coords.tsv.gz` | `.claude-science/jobs/51cc034a-.../all_orfs.faa` via the symlink in job `de0940b0-...` (Prodigal meta ORFs, 340,422 of them) | ORF name, contig start, contig end, strand, Prodigal `partial` flag, `start_type`, parsed out of the FASTA description line |
| `pf00144_hits_hmmcoords.tsv.gz` | `.claude-science/jobs/de0940b0-.../orfs_pfam.domtbl` | the 2,702 PF00144 domain hits only, with **both** coordinate systems: `hmm from/to` (domtbl columns 16, 17) and `ali from/to` in the protein (columns 18, 19). The stored `contig_orf_pfam.tsv.gz` keeps only the protein side, which cannot answer whether two hits cover complementary parts of the model |

The `partial` flag is the authoritative contig-edge control: `00` is a complete gene,
`10` a gene whose 5' end runs off the contig, `01` its 3' end, `11` both. The analysis
uses it, rather than a coordinate heuristic, to decide whether a short copy is short
because the gene is short or because the assembly stopped.

Commands, run in `/gpfs/scratch/hcb24wcu/nbhd_bg_2027`:

```
J=/gpfs/scratch/hcb24wcu/.claude-science/jobs/de0940b0-30bb-4600-b9b4-8d08be21b013
awk -F" # " '/^>/{split($1,a,">"); n=a[2]; p=""; st="";
  split($5,f,";"); for(i in f){split(f[i],kv,"="); if(kv[1]=="partial")p=kv[2]; if(kv[1]=="start_type")st=kv[2]}
  print n"\t"$2"\t"$3"\t"$4"\t"p"\t"st}' $J/all_orfs.faa > orf_coords.tsv
awk '!/^#/ && NF>20 && $5 ~ /^PF00144/ {print $1"\t"$3"\t"$13"\t"$16"\t"$17"\t"$18"\t"$19}' \
  $J/orfs_pfam.domtbl > pf00144_hits_hmmcoords.tsv
```

`orf_coords.tsv.gz` has no header; columns are orf_name, start, end, strand, partial, start_type.
`pf00144_hits_hmmcoords.tsv.gz` has no header; columns are orf_name, tlen, i_evalue,
hmm_from, hmm_to, ali_from, ali_to.

## The cultured-strain scan

`Cultured_NCLDV_CL0013_Scan_2026.tsv` was produced by fetching seven RefSeq giant-virus
genomes from NCBI E-utilities as translated CDS (`rettype=fasta_cds_aa`) into a scratch
directory, then running `hmmsearch` from this repository against
`data/hmm_models/CL0013_official.hmm`, twice: once at `--cut_ga` and once at
`-E 1e-3 --domE 1e-3`. The downloaded FASTA files are not kept in the repository; the
accessions in the table reproduce them exactly. HMMER 3.4.
