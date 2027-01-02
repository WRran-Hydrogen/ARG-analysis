# Errata: eight things to check before quoting the 2026 result tables

Written 2026-12-31, while tracing candidate figure panels back to their sources.

**Nothing here has been acted on.** No script, table or figure was changed, and
`docs/METHODS_AND_PIPELINE.md` was left exactly as it stands. Two of these items
look like they demand a code fix and do not; one of them would make things worse if
"fixed" the obvious way. Read item 2 before touching anything.

Every claim below was checked against the primary file and then given to independent
reviewers whose brief was to refute it. Three of the five statements I started with
turned out to be wrong or overstated, and the corrected forms are what appear here.

| # | Finding | Does a number change? |
|---|---|---|
| 1 | `card_cov` is a percentage; `E98` filters it as a fraction | **Yes** — two rows of one table |
| 2 | The same mis-scaling is live in `47_functional_hypothesis_table_2026.py` | **No** — wording only |
| 3 | The `nr85rep_only` rows of `E02_ViralPhylum_Enrichment.tsv` are not prevalence | **Yes** — six columns, if quoted as prevalence |
| 4 | `carrier_median_orfs_on_contig` is broadcast across families | **Yes** — 10 of 15 rows describe another cohort |
| 5 | What the repository does not contain | n/a |
| 6 | The NCLDV RELAX K and p values are single-start fits | **Yes** — all five fitted rows; no verdict changes |
| 7 | `signalp6_*` is empty for the phage arm of the PF00144 single-domain set | **Yes**, if a signal-peptide rate is read per host group from those columns |

---

## 1. `card_cov` is a percentage, and `E98` gates it as a fraction

`card_cov` is written at `scripts/hpc/01_curation/09_build_curated_datasets.py:598`
from DIAMOND's `qcovhsp`/`scovhsp` (line 574), which are percentages, and the project
gates it as one in both places it is applied — `09_build_curated_datasets.py:728`
(`>= 70.0`) and `scripts/local_analysis/01_reclassify_enzymatic_function_2026.py:306`
(`cov >= 70.0`). In `E00_Master_Viral_SBL_3208_2026.tsv` it has 1,502 non-zero values,
every one above 1, maximum 100.0, and none in the interval (0, 1].

`exploratory_2026/scripts/E98_naive_arg_screen_precision.py:31-33` defines its gate
ladder with **fractional** coverage thresholds (`0.5`, `0.6`, `0.8`, `0.9`) and applies
them at line 36 as `m.ccov >= c`. Against a 0–100 column all of them are effectively
zero, so the coverage filter in that file is inert **at every gate**, not only at the
two whose numbers move. Re-running the ladder from the master table reproduces E98's
shipped values exactly under fractional cutoffs, and E08's exactly under percent
cutoffs; a pident-only run reproduces the fractional run at all seven thresholds.

`exploratory_2026/tables/E08_Naive_Gate_By_Class_And_Threshold.tsv` computes the same
ladder on the same cohort correctly — its script says at line 182 that *"card_cov is on
a 0-100"* scale and uses `50.0` / `60.0` at lines 192-193. The two files agree at the
any-named-hit gate (1,502 loci, 252 clusters), at `pid40_cov80` (159) and at
`pid95_cov90` (119). They disagree at exactly two rows:

| gate | E98 (do not use) | E08 (authoritative) |
|---|---|---|
| `pid25_cov50` | 1,152 loci, 197 clusters, precision 0.1328 | 1,010 loci, 154 clusters, precision 15.15% |
| `pid30_cov60` | 265 loci, 60 clusters, precision 0.5774 | 174 loci, 37 clusters, precision 87.93% |

The second row is the one that matters: it makes a gate that is right about **88%** of
what it calls look right about **58%**. The rows above `pid40_cov80` are unaffected
because every named CARD hit at `pident >= 40` already has coverage `>= 88.9`, so the
dead band is empty there. `G4_pid60_cov80` and `G5_pid80_cov80` have no counterpart in
E08 and were **not** cross-checked.

Three things to carry if you quote E08 instead:

- **E08 is not a drop-in replacement.** It has no `pid60_cov80` or `pid80_cov80` rows,
  and none of E98's `pct_full_triad`, `pct_lactamase_fold`, `n_tier1_viral` or
  `median_cov` columns. Those columns are *also* wrong in E98's G1 and G2 rows, and
  there is no correct value for them anywhere: they would have to be recomputed, not
  copied across.
- **The precision is partly circular, and only E98 says so.** The
  `Verified_Hydrolytic_SBL` label is itself assigned by a CARD identity/coverage gate
  (`01_reclassify_enzymatic_function_2026.py:306`, used at line 325), so the ladder
  varies the very gate that defines its numerator. All 153 verified loci have
  `card_pident >= 40` and `card_cov >= 70` (minima 44.0 and 92.1), which is why E08
  prints `verified_among_hits = 153` at four successive gates — a constant numerator
  over a shrinking denominator. E98's docstring states this at lines 8-14; E08's
  docstring and table do not. Do not quote 96% or 88% without it.
- **Already half-known, with one wrong sentence.**
  `exploratory_2026/notes/E00_REPORT_DRAFT.md:858-861` had already spotted the scale
  problem. The same note then explains the 1,010-vs-1,152 gap as E08 *"additionally
  requiring a named family hit"*. That is wrong: both scripts require a named family
  and both return 1,502 at the base gate. The entire gap is the coverage scale.

## 2. The same mis-scaling is live in a production script — and changes nothing

`scripts/local_analysis/47_functional_hypothesis_table_2026.py:53` sets
`CARD_COV = 0.80` and line 165 tests `row.card_cov >= CARD_COV`, so the coverage half
of that condition is inoperative there too. Line 199 also formats `card_cov` with
`:.2f`, as a fraction would be.

**It has no numerical consequence.** The minimum `card_cov` among all `pident >= 40`
hits is 88.9, both in the 3,208-locus cohort and across all 4,018 rows of
`Viral_Enzymatic_Function_Verification_2026.tsv`, so nothing sits in the dead band:
`strong_card` selects the same 159 rows under `0.80` as under `80.0`, with zero rows
differing. The `resistance_evidence` counts on `docs/METHODS_AND_PIPELINE.md` section
4.9 item 7 — `Verified_hydrolytic` 153, `Plausible_unverified` 1, `CARD_hit_only` 5,
`No_support` 3,049 — match the shipped
`Viral_SBL_Functional_Hypotheses_2026.tsv` exactly and are identical under either
scale.

So what is wrong at that line of METHODS is the *wording* of the threshold
(`>= 0.80 coverage` for a percent column), not any number. **Do not re-run the script
and do not restate those counts.** If the constant is ever corrected to `80.0`, note
that `docs/METHODS_AND_PIPELINE.md:272` already states the *other* CARD gate correctly
as `>= 70%` coverage. Those are two genuinely different gates in two different scripts
(`01_reclassify_enzymatic_function_2026.py:306` at 70, `47_functional_hypothesis_table_2026.py:53`
at 80), so after any fix the document will read 70 in one place and 80 in another, and
that is correct. Do not reconcile them.

## 3. The `nr85rep_only` rows of the phylum table are not prevalence

In `exploratory_2026/tables/E02_ViralPhylum_Enrichment.tsv`, the rows with
`family == "any_main_nr85rep_only"` divide a **dereplicated numerator** by an
**unrestricted denominator**. `exploratory_2026/scripts/E02_breadth_statistics.py:808`
filters the numerator frame to `in_viral_nr85_rep == true`; line 819 takes the
denominator from the IMG/VR high-confidence census
(`data/metadata/IMGVR_v4.1_HighConfidence_Phylum_Ecosystem_Counts.tsv`, 5,576,197
UViGs), which carries no representative flag and cannot be restricted; line 842
divides one by the other and names the result `carriage_rate_per_1e5_uvig`.

**The odds ratio is not the safe alternative.** The restriction reaches the `a` and `c`
cells (lines 830, 833) but not `b` and `d`, which lines 832 and 836 take from the
unrestricted census. Because the census totals dwarf the carrier counts, the odds ratio
is rescaled by the ratio of representative-retention rates between the focal phylum and
the rest — and the rescaling is exact in the shipped numbers. Uroviricota retains
196/1,383 = 0.14172 of its high-confidence carriers against 25/56 = 0.44643 for all
other phyla, a ratio of **0.31745**; its marginal odds ratio moves from 2.9238 to 0.928,
a ratio of **0.31740**. The habitat-stratified MH odds ratio tracks it (2.6621 → 0.8878),
and for Hofneiviricota the restriction reverses the direction of the stratified effect
(0.5984 → 3.3359).

Six columns in those rows carry the mismatch, not three:
`carriage_rate_per_1e5_uvig`, `carriage_ci95_low_per_1e5` and
`carriage_ci95_high_per_1e5` (Clopper-Pearson on the mixed pair, line 826),
`odds_ratio`, `mh_or_habitat_stratified`, and `log2_enrichment` — the last via
`obs_share_of_sbl_carriers` (0.88688 = 196/221, restricted) against
`exp_share_from_imgvr_abundance` (0.89416, unrestricted), which flips `log2_enrichment`
from +0.1041 to −0.0118 from the same cause.

Three scope notes:

- **This is not new, and the repository already says it.**
  `exploratory_2026/notes/VERIFY_E02_breadth.md:190-195` calls the nr85 numerator
  *"the wrong instrument"*, *"a 1-of-N random thinning with a global cap of 650"* that
  *"measures cluster-representative density … and is read throughout as prevalence"*,
  and concludes *"the issue is not power, it is that the estimand is different and
  bounded"* — adding that *"Every 'reversal' … rests on it"*. §3.1 of the same note
  develops it for the habitat axis. What is new here is only that it applies to the
  phylum axis for the same reason.
- **Two mechanisms, both live.** The attainable-ceiling effect of §3.1 — a group holding
  C distinct clusters cannot exceed C representative-carrying units, computed for
  habitats in `VERIFY_E02_nr85_Numerator_Ceiling.tsv` — applies to the phylum axis too,
  and it very nearly binds. In the high-confidence cohort the analysis actually uses,
  Uroviricota holds 227 distinct mmseqs85 clusters and reaches 196 representative-
  carrying UViGs, so the observed value sits at 86% of its arithmetic ceiling. (Counted
  over the unrestricted 3,208-locus table the figures are 542 clusters and 2,930 carrier
  UViGs, which is a different cohort and should not be compared against the 196.) The
  differential-thinning rescaling shown above is a second, separate mechanism. Both
  reduce the nr85 rows to something other than prevalence, and capping would address
  only the first.
- **The published habitat tables are not affected.**
  `scripts/local_analysis/05_habitat_enrichment_2026.py` is a separate implementation of
  the same contrast against the same census and applies no nr85 restriction anywhere;
  its units are `UViG` and `metagenome`. `Habitat_Enrichment_By_Viral_Phylum_2026.tsv`
  and `Habitat_Enrichment_By_Architecture_State_2026.tsv` are clean, and so is the
  Fig. 1 heat map that reads the latter. Any caveat or edit arising from this item must
  name `E02_ViralPhylum_Enrichment.tsv` specifically.

## 4. `carrier_median_orfs_on_contig` describes the wrong cohort on 10 of 15 rows

`exploratory_2026/scripts/E02_breadth_statistics.py:870-873` computes the ORF and
contig-length medians **once**, pooled over all carriers of all families, and then
attaches them by phylum alone:

```python
sz = (hc.drop_duplicates("uvig").groupby("viral_phylum")[["total_orfs_on_contig",
                                                          "contig_length_bp"]].median())
out["carrier_median_orfs_on_contig"] = out["viral_phylum"].map(sz["total_orfs_on_contig"])
```

There is no `family` key in that map, so every family label in the long-format table
receives the pooled `any_main` value. In the shipped table all five family labels read
93.0 for Uroviricota, 38.0 for Nucleocytoviricota and 12.0 for Hofneiviricota.
Consequences:

- **Two rows with no carriers at all carry a number.** `PF00905 / Nucleocytoviricota`
  and `PF13354 / Nucleocytoviricota` both have `sbl_uvig_hc = 0` and both report
  `carrier_median_orfs_on_contig = 38.0`.
- **The `nr85rep_only` rows report the unthinned cohort.** They read 93.0 / 38.0 / 12.0;
  over the actual representative cohort the medians are 67.0 / 37.0 / 14.0, so
  Uroviricota is overstated by about 39%.
- **Per-family rows are wrong in both directions.** Recomputed over each row's own
  carriers (high-confidence cohort, reconstructed as `load()` does and reproducing the
  shipped 1,439 / 1,383 / 45 / 11 counts):

  | row | shipped | its own cohort's median |
  |---|---|---|
  | `PF00905 / Uroviricota` (n = 126) | 93.0 | 152.5 |
  | `PF13354 / Uroviricota` (n = 182) | 93.0 | 57.5 |
  | `PF00144 / Uroviricota` (n = 1,077) | 93.0 | 98.0 |
  | `PF00144 / Hofneiviricota` (n = 2) | 12.0 | 26.0 |
  | `PF13354 / Hofneiviricota` (n = 2) | 12.0 | 15.5 |

Of the 15 rows that carry a value for the three carrier phyla, only the three
`any_main` rows describe their own cohort by construction, and two more coincide with it
by accident — all 45 Nucleocytoviricota carriers are PF00144, and the PF00905
Hofneiviricota median happens to equal the pooled one. The remaining ten are wrong:
eight report another cohort's median and two stand for a cohort of size zero. This
matters because that
column is the natural machine-readable backing for the genome-size caveat in item 5:
normalising a row's odds ratio by that row's ORF median would use the wrong denominator
everywhere except `any_main`.

## 5. What the repository does not contain

**(a) No comparator outside the SBL clan.** No file compares viral carriage of this
fold against any Pfam family outside clan CL0013, or against any other enzyme fold.
Note that the obvious broader phrasing is wrong: PF00768 *is* another Pfam family and
its per-UViG carriage *is* tested against the IMG/VR background
(`Habitat_Enrichment_By_Viral_Phylum_2026.tsv`, `05_habitat_enrichment_2026.py:87`).
The cross-family comparisons that exist are all within the clan (PF00144, PF00905,
PF13354 and the sister family PF00768), and the cross-group comparisons are between
viral phyla. An outside-fold comparison would need a census-wide search that has not
been run: the stored census metadata carries UViG and ecosystem counts with no Pfam
annotations, and the only full Pfam-A `--cut_ga` scan was run on SBL-bearing contigs
alone.

**(b) No gene counts for the census background.** The often-repeated form of this —
*"no machine-readable table holds a per-genome gene count"* — is false and should not be
used. Gene counts for the **carrier** cohort exist in several tracked tables, including
`total_orfs_on_contig` in the master table, `total_genes` in the archived neighbourhood
table, `n_genes` in `GVMAG_PerContig_Verification.tsv`, and the `Gene content` column of
`data/metadata/information.xlsx`. What is missing is ORF or gene totals for the
**IMG/VR census denominator**, which is what a per-gene normalised carriage rate would
need. `VERIFY_E02_breadth.py:774` states this correctly as a per-phylum background
claim; do not generalise it.

**(c) The gene-count caveat has two versions that point in opposite directions.** The
table-backed one is `carrier_median_orfs_on_contig` (Nucleocytoviricota 38.0 against
Uroviricota 93.0 — NCLDV genomes look *smaller*), which counts ORFs on the SBL-bearing
contig only, and which item 4 shows is unusable off the `any_main` rows. The one the
report intends is IMG/VR per-UViG gene content (NCLDV median 158 / mean 212 against
Uroviricota median 94 / mean 97.5, so NCLDV genomes are *larger*, and the MH odds ratio
of 7.53 would fall to roughly 3.5). That second version is prose only —
`VERIFY_E02_breadth.md`, `VERIFY_E02_console_log.txt`, `E00_REPORT_DRAFT.md` and the
HTML report. If the 3.5 is ever quoted, note that it follows from the *mean* ratio 2.18,
not from 158/94, which would give 4.48. `exploratory_2026/notes/E02_console_log.txt:116`
states the direction the wrong way round.

---

## 6. The NCLDV RELAX rows are single-start fits, and the optimiser does not settle

*Added 2027-01-01, after the ten-start audit finished.*

Every K and p in the giant-virus RELAX table came from one optimiser run, because
`RELAX_EXTRA` was empty throughout
[`64_run_ncldv_hyphy_2026.sh`](../scripts/local_analysis/64_run_ncldv_hyphy_2026.sh).
Each contrast has since been searched three times — the original start, a ten-start run
on the cluster (Slurm array `5541228`) and an independent ten-start run locally — and the
three searches disagree, because a RELAX run's alternative and null halves converge
independently. A single run can therefore report a p-value built from a well-fitted
alternative against a poorly-fitted null, or the reverse.

| block / contrast | p as published | p, best optimum | K as published | K, best |
|---|---|---|---|---|
| tip-only / NCLDV vs Bacterial | 1.4e-05 | 6.0e-06 | 1.374 | 1.305 |
| tip-only / NCLDV vs Phage | 1.7e-04 | 1.3e-04 | 1.389 | 1.494 |
| tip-only / Phage vs Bacterial *(control)* | 0.356 | 0.356 | 0.874 | 0.874 |
| maximal clade / NCLDV vs Bacterial | 8.4e-07 | 1.2e-06 | 1.353 | 1.394 |
| maximal clade / NCLDV vs Phage | 0.024 | 0.016 | 1.328 | 1.431 |

**No verdict changes** — K stays above 1 in all four NCLDV contrasts, the control stays
below 1 and far from significance, nothing crosses p = 0.05, and no p-value moves tenfold.
But the numbers themselves are not reproducible from a single run, and two of the K values
move in the second decimal. Quote the composite column, which takes each model's best
optimum across the three searches and recomputes LRT = 2(lnL_alt − lnL_null) on 1 df
([`80_compare_ncldv_relax_sp10_2026.py`](../scripts/local_analysis/80_compare_ncldv_relax_sp10_2026.py)).

The reason to treat this as an erratum rather than a footnote: in one of the three
searches the **negative control** came back at p = 0.056. Nothing downstream depends on
that run, and the composite puts the control back at 0.356 where it belongs — but a
single-start pipeline that happened to draw that start would have reported a control on
the edge of significance, and there was no check in place that would have caught it.
Full detail in
[`REVISION_2026_METHODS_WALKTHROUGH.md`](REVISION_2026_METHODS_WALKTHROUGH.md) §4.1.

---

## 7. The SignalP 6 columns cover only one side of the host comparison

*Added 2027-01-01, while checking what the export-signal result can carry.*

`Export_Signal_Per_Sequence_2026.tsv` holds three predictors side by side. Two of them,
PEFT-SP and DeepTMHMM, ran on every sequence. The third, the SignalP 6 web run, did not:
on the PF00144 single-domain set it covers **219 of 219 NCLDV rows and 0 of 276 phage
rows**. Reading a signal-peptide rate per host group off the `signalp6_*` columns
therefore returns NCLDV 7.3% against phage 0.0%, Fisher p = 1.6e-06 — which is the
absence of a prediction, not the absence of a signal peptide, and it happens to point
the **opposite way** from the real result.

Use `deeptmhmm_class`, `peft_class_std` or the `consensus_localisation` call, all of
which cover both arms:

| predictor | organism setting | NCLDV (n=219) | phage (n=276) | OR | Fisher p |
|---|---|---|---|---|---|
| consensus `export_signal` | — | 19.6% | 43.8% | 0.313 | 1.1e-08 |
| DeepTMHMM 1.0, SP called | none | 16.0% | 43.5% | 0.247 | 3.6e-11 |
| PEFT-SP (LoRA/ESM2-3B), any SP | none | 5.5% | 37.0% | 0.099 | 3.2e-18 |
| DeepTMHMM, any TM helix | none | 3.7% | 2.9% | 1.27 | 0.80 |

Two things worth carrying with those numbers. The `organism_mode` field marks the NCLDV
sequences `eukarya` and the phage sequences `other`, which looks like a model mismatch
driving the gap — it is not, because `RUN_NOTES.md` records that PEFT-SP takes no
kingdom input and DeepTMHMM has no organism setting, so the field only ever affected the
SignalP 6 submission. And the gap is specific to the cleavable signal: transmembrane
helices are equally rare in both arms (p = 0.80).

N-terminal truncation does not explain the NCLDV side either. Only 3 of 219 sit at a
contig 5-prime edge, and 115 of 219 (52.5%) are `no_hydrophobic_segment_long_Nterm` —
a long N-terminal extension with no hydrophobic stretch anywhere in it, so there was
room for a signal peptide and there is none. The truncation check was run on the NCLDV
arm only, but that asymmetry is conservative for this comparison: truncated phage
sequences would lose signals and shrink the gap, not create it.

---

## 8. A uid's trailing number is not the ORF's number on the contig

*Added 2027-01-02, from the genomic-neighbourhood analysis. Unlike items 1–7 this one did
lead to a code change, but only inside the new script that hit it; no existing script,
table or figure was touched.*

A viral SBL uid ends in the source's own gene number — `IMGVR_UViG_3300003393_000875|3300003393|JGI25909J50240_1000092_13`
ends in `_13`. The whole-genome Prodigal annotation that the pipeline ran numbers the ORFs
of the same contig `<uvig>_1 … <uvig>_n`. The obvious move, when you need to know which ORF
a locus is, is to take the trailing integer. **It names a different gene for 490 of the 1,786
loci of the NCLDV-vs-phage cohort** — 91 of 202 giant-virus loci and about 355 of the phage
ones, almost always off by one.

Nothing published is wrong because of this. `Phase2_Viral_Genomic_Neighborhoods_Full.tsv`
was built by mapping each locus to its ORF by coordinate, and its `upstream_5_orfs` /
`downstream_5_orfs` columns are right. The hazard is entirely for new analysis that
re-derives the focal ORF from the uid.

### Why it produces a confident wrong answer rather than noise

A window centred one ORF early still covers nine of the ten neighbours, so nothing looks
broken — but it now contains the SBL gene itself. The SBL's own Pfam family therefore turns
up "beside" the SBL, at offset +1, over and over. The first run of
`84_ncldv_genomic_neighbourhood_2026.py` reported exactly that, and it read as a finding:
PF00144 beside 39 of 88 giant-virus representatives, 9.8× the within-contig expectation,
q = 0.03 against both permutation nulls, 39 distinct mmseqs85 clusters behind it. A tandem
β-lactamase-fold pair in giant-virus genomes is a publishable sentence. It was the gene
looking at itself.

### The check that does not catch it

Re-deriving the published neighbourhood columns from the same annotation and comparing, Pfam
set by Pfam set: 15,012 identical, 1,187 nested (the published columns merge Pfam with
eggNOG and geNomad, this reduction is Pfam only), **zero disagreeing**. That looks like
complete agreement and it is — on the wrong question. The comparison reads each ORF index
*off the published column* and asks what Pfams that ORF carries, so it validates the
annotation map and is structurally blind to a wrong focal index.

### What catches it

Two things, both cheap:

- **The offset histogram of whatever you think you have found.** 31 of 41 partner genes at
  offset +1, and in nearly every one of those the focal ORF carrying no β-lactamase domain
  while the +1 ORF carried a near-full-length one at `1e-40`. A real tandem pair is not
  that one-sided.
- **Protein length.** The catalogue's `seq_len` is the Prodigal length less the stop codon,
  so `tlen(focal) == seq_len + 1` is an exact test of which ORF the locus is. Read off the
  uid it matched for 0 of 202 giant-virus loci. Read off the published window
  (`max(upstream) + 1`, equivalently `min(downstream) - 1`, which never disagree) it matches
  for 99.0% of giant-virus and 97.9% of phage loci.

`84_ncldv_genomic_neighbourhood_2026.py` now derives the index that way, confirms every one
by length, drops the 28 that fail and stops if the confirmation rate falls below 95%. With
the corrected numbering the signal collapses to 7 clusters at 4.3× (q = 0.13 within-contig,
0.011 pooled) — a minority observation, not a context — and a second check falls into place
for free: the count of loci whose own ORF carries only non-SBL Pfam domains goes from 43
giant-virus and 192 phage to **0 and 0**.

### Where else this could bite

Any future analysis that needs the focal ORF's index or its neighbours: take it from the
published window, not from the uid, and confirm it by length. The same caution applies to
the 42 giant-virus "SBL domain only" loci that the first run flagged as carrying a second
Pfam domain — FBPase, MutS, `GT_PLOD` — which would have contradicted the architecture class
for a fifth of the giant-virus arm. Every one of them was the neighbouring gene.

---

## Not wrong, so that nobody re-checks them

- `card_cov` is `max(qcovhsp, scovhsp)` over the **SBL domain slice**, not the whole
  protein (`09_build_curated_datasets.py:568, 591`), so it does not say how much of the
  CARD reference gene matched. This looks as though it should make the `>= 70` gate
  near-vacuous and it does not: among the 1,505 CARD hits in the verification table the
  median `card_cov` is 58.0 and the gate removes 1,062 of them. It is non-binding only
  once `pident >= 40` is already imposed. A methods-semantics point, not an error.
- The `resistance_evidence` counts of METHODS section 4.9 item 7 (item 2 above).
- `Habitat_Enrichment_By_Viral_Phylum_2026.tsv` and
  `Habitat_Enrichment_By_Architecture_State_2026.tsv` (item 3, third scope note).
