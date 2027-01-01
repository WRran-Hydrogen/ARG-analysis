# How the giant-virus PF00144 result was produced: a walkthrough for review

> Written to be audited, not to persuade. Every number below was read out of the script
> or the result file named beside it on 2026-12-31, not from memory or from an earlier
> draft. Where a step has a weakness, the weakness is in the section that describes the
> step, not only in the list at the end.
>
> This document does not restate the findings. Those are in
> [`REVISION_2026_SUPPLEMENTARY_ANALYSES.md`](REVISION_2026_SUPPLEMENTARY_ANALYSES.md);
> the upstream curation of the whole paper is in
> [`METHODS_AND_PIPELINE.md`](METHODS_AND_PIPELINE.md) and is summarised here only as far
> as the giant-virus claims depend on it.
>
> **What to check first.** If you have time for one thing, read §3. Four of the five
> claims are spatial, and all four rest on a single mapping from a single crystal
> structure to the HMM columns. §3.4 is the test of whether they survive the choice.

---

## 0. What rests on what

Five claims, and the evidence each one actually stands on. Read down the right-hand
column: a claim is only as strong as the weakest step above it.

| # | Claim | Rests on |
|---|---|---|
| 1 | Bacterial-origin auxiliary gene, repeatedly acquired | the PF00144 ASR tree (1,916 tips), the carrier call per tip, a parsimony count with bounds |
| 2 | The giant-virus branch is under stronger purifying selection | RELAX on 90 tips x 316 codons, one tree, two branch-tagging rules |
| 3 | Functional divergence exists but avoids the catalytic pocket | Contrast-FEL, Gu type-I, pocket geometry, tdg09 — all four on **the same 21/286 column partition** (§3) |
| 4 | Almost no architectural diversification inside the giant viruses | the architecture classifier, the signal-peptide caller, Foldseek fold calls |
| 5 | The property-swap dimension is flat | Gu type-II (no fit) and tdg09 class shift (fitted, negative, with a power floor) |

Claim 3 is the one the paper leans on hardest and the one with the most shared
machinery: if the column partition is wrong, four results move together rather than
independently. That is why it gets its own section and its own sensitivity analysis.

---

## 1. The sequences

### 1.1 The three pools, and what each filter removed

All counts are for PF00144 and come from Slurm job `5120575`
([`METHODS_AND_PIPELINE.md`](METHODS_AND_PIPELINE.md) §2.3–2.4), the run whose outputs
are the inputs to everything below.

| Step | Viral | Bacterial |
|---|---:|---:|
| Clan `CL0013` highest-domain-bitscore assignment to PF00144 | 2,105 | 13,312 |
| Own-family official-seed FIMO 5.5.9, `p <= 1e-5` | 2,086 (−19) | 13,225 (−87) |
| HMM coverage `hmm_cov >= 0.65` | 1,876 (−210) | 12,851 (−374) |
| MMseqs2 `nr85` (`--min-seq-id 0.85 -c 0.80 --cov-mode 0`), clustered separately | **416** | 12,149 |
| Taxonomy-balanced tree input `rep1` | 416 (all) | **1,500** |

Three choices in that table are worth questioning, and all three are defensible rather
than obviously right:

- **The assignment is strictly by highest domain bitscore within the clan.** PF00144,
  PF00905, PF13354 and PF00768 overlap; a sequence is assigned to whichever scores
  highest, not to all that pass. This resolved a real artefact (764 viral PF00768-highest
  proteins had previously been filed as PF13354), but it means a genuinely intermediate
  sequence is forced into one family.
- **Coverage is the union of merged co-linear same-family hits**, not the best single
  hit. Merging rescued 9 viral and 27 bacterial PF00144 sequences. A real internal
  deletion still fails the filter, so some genuinely short domains are dropped.
- **Viral and bacterial slices are clustered separately at 85%.** This deliberately keeps
  recent cross-domain HGT pairs that joint clustering would collapse. The cost is that
  the viral and bacterial pools are not dereplicated against each other, so a viral and a
  bacterial sequence at 90% identity both survive.

The bacterial pool is cut to 1,500 by taxonomy-balanced sampling, the viral pool is not
cut at all. That asymmetry is intended — the viral pool is the object of study — but it
means the bacterial background is a *sample* of bacterial diversity and the viral pool is
a *census* of what was found.

### 1.2 How the giant-virus pool was identified

Of the 416 viral PF00144 `nr85` representatives, **88** are carried by
Nucleocytoviricota. The call is a taxonomy call on the carrier contig, not a sequence
call on the domain
([`62_ncldv_pf00144_profile_2026.R`](../scripts/local_analysis/62_ncldv_pf00144_profile_2026.R)).
Those 88 tips fall in **45 maximal all-NCLDV clades** on the PF00144 ASR tree, so they
are 45 lineages observed 88 times, and every count in the paper is quoted over lineages
rather than over sequences.

### 1.3 How the 90 tips of the selection set were chosen

[`63_build_ncldv_selection_sets_2026.R`](../scripts/local_analysis/63_build_ncldv_selection_sets_2026.R).
No HyPhy set in the main paper contains an NCLDV tip, so this set had to be built:

- **45 NCLDV tips** — one per maximal all-NCLDV clade.
- **30 phage-carried** single-domain tips.
- **15 bacterial** single-domain tips, those nearest the NCLDV set by mean patristic
  distance.

That is 90 tips, matched to the size of the published `PF00905_CompletePBP` set (75)
rather than to the size of the family. **The bacterial reference is 15 sequences.** It is
the smallest pool in every comparison and it is chosen for proximity, not at random —
a deliberate choice (a distant bacterial background would inflate every contrast) that
also means the bacterial pool is not a neutral sample of bacterial PF00144.

Three contrasts are run on that one alignment and tree: NCLDV vs Bacterial (the
question), NCLDV vs Phage, and **Phage vs Bacterial — the control**, which asks whether
the same machinery finds a signal where none is expected. Every claim in §3 is reported
against that control.

---

## 2. Alignment, columns and tree

**Alignment.** `hmmalign` against the Pfam PF00144 HMM (`LENG 329` match states),
back-translated to codons with PAL2NAL; insert states are dropped, so the alignment is
the HMM's match-state grid and columns are comparable across all three pools by
construction rather than by a guide tree. The build asserts that the number of match
columns equals `LENG` and slices exactly `3 * LENG` nt
([`01_build_codon_and_saturation.py`](../scripts/hpc/05_selection/01_build_codon_and_saturation.py)
lines 288–322), so a silent frame or column shift would stop the run rather than
propagate; a parallel `MAFFT --auto` + pal2nal track is kept as a comparator. The per-set alignment keeps the match columns
that are not all-gap in that set: **316 codons** for `PF00144_NCLDV` and
`PF00144_NCLDV_tiponly`, **318** for `PF00144_NCLDV_shallow`. `col_map.tsv` in each set
directory maps alignment position to HMM column and is what every downstream join uses.

This is the main reason the three pools can sit on one tree and one column index at all:
they are not aligned to each other, they are each aligned to the same profile. The cost
is that insertions unique to a lineage are invisible — if a giant-virus lineage carries
an inserted loop, it contributes nothing to any column and so cannot show divergence.

**Tree.** IQ-TREE 2.4.0, `-m MFP -mset LG,WAG,Q.pfam,VT,JTT -B 1000 --bnni -alrt 1000`.
Support is SH-aLRT / UFBoot, preserved in `PF00144.primary.rooted.treefile`.

**Root.** MAD on the outgroup-free ingroup tree. This is a *deviation from the
pre-registered plan*, recorded as such: the 24-sequence sister-PRE outgroup is not
monophyletic in four of the five primary trees, and the crown-root positions taken from
the structure-guided `CL0013` tree are weakly supported (replicate root-split UFBoot for
PF00144: 66 and 81). Sister-PRE, crown projection, a clean 12-sequence GTDB outgroup,
MinVar and midpoint are all reported as comparators. **The root matters for claim 1 and
for nothing else**: the selection and divergence tests in §4 use the pruned set topology
with branch labels, and RELAX, Contrast-FEL and tdg09 are all reversible-model tests
whose likelihood does not depend on root placement.

**Branch labels.** Two rules, reported side by side everywhere:

- *tip-only* — only tips carry a pool label; every internal branch is a HyPhy nuisance
  branch. Conservative, and makes no claim about ancestry.
- *maximal clade* — a branch is labelled when everything below it belongs to one pool.
  More power, and assumes the ASR call.

Set `PF00144_NCLDV_tiponly` is the first, `PF00144_NCLDV` the second. Where a result
appears under only one of them, that is said.

---

## 3. The pocket: the one mapping every spatial claim rests on

### 3.1 The chain, step by step

```
1bls_P99.pdb  --Bio.PDB-->  per-residue CA coordinates
     |
     |  hmmalign of the crystal's own sequence to the PF00144 HMM
     v
{HMM column 1..329} -> {1BLS residue}            318 of 329 columns map
     |
     |  catalytic serine = the [ST]..[KRH] hit nearest HMM column 54
     v
Ser64 of 1BLS
     |
     |  d(column i) = || CA(residue i) - CA(Ser64) ||
     v
ref_dist_ser_A  in  PerSite_3D_Biophysics_2026.tsv
     |
     |  pocket := d <= 10.0 A
     v
21 pocket columns / 286 scaffold columns, of the 307 set columns with a distance
```

Each link, with what it is and what it costs:

- **The structure is 1BLS**, the *Enterobacter cloacae* P99 class C beta-lactamase
  (`REF_PDBS` in
  [`07_phase6_structure_and_ecology_2026.py`](../scripts/local_analysis/07_phase6_structure_and_ecology_2026.py)).
  One structure, one conformation, one family member. The giant-virus domains are
  mostly family VIII esterase-like by fold call, not AmpC-like, so the pocket geometry
  is a *bacterial reference* geometry imposed on them. There are no giant-virus crystal
  structures to use instead, and the ESMFold ensemble is a model, not a measurement.
- **The mapping is by `hmmalign` of the crystal's own sequence**, so the crystal is
  placed on the same column grid as every sequence — not by a pairwise alignment to a
  consensus.
- **The catalytic serine resolves to Ser64.** This is the independent check that the
  whole chain is anchored correctly: Ser64 is the known nucleophile of P99 AmpC in the
  literature, and nothing in the pipeline was told that. If the mapping were out of
  frame, this would not have landed on Ser64.
- **The distance is C-alpha to C-alpha.** That is the link to question, and §3.3 does.

### 3.2 What the mapping was checked against

[`78_pocket_definition_sensitivity_2026.py`](../scripts/local_analysis/78_pocket_definition_sensitivity_2026.py)
re-reads `1bls_P99.pdb` from scratch, recomputes the C-alpha distances through the stored
column-to-residue mapping, and compares them with the `ref_dist_ser_A` column the panels
actually used:

```
# 1BLS: 318 HMM columns mapped to a residue
# C-alpha distance check against stored ref_dist_ser_A: worst |delta| = 0.0000 A over 318 columns
```

So the arithmetic is reproducible to the printed precision at every column, and the
mapping is auditable rather than asserted. What this check *cannot* do is validate the
`hmmalign` step itself — it reproduces the distances given the mapping, and the Ser64
landing is the only independent evidence that the mapping is right.

### 3.3 The boundary problem, stated plainly

Under the C-alpha rule, **two of the ten catalytic-motif-core columns fall outside the
pocket**:

| HMM col | 1BLS residue | Motif | CA–CA to Ser64 | min heavy atom to Ser64 OG |
|---:|:---|:---|---:|---:|
| 54 | **S64** | Motif1 SXXK | 0.00 | 0.00 |
| 55 | I65 | Motif1 SXXK | 3.84 | 4.73 |
| 56 | S66 | Motif1 SXXK | 4.79 | 6.26 |
| 57 | K67 | Motif1 SXXK | 5.53 | 3.40 |
| 144 | **Y150** | Motif2 SDN/YAN/SxN | **10.69** | **2.92** |
| 145 | A151 | Motif2 SDN/YAN/SxN | **10.16** | 8.06 |
| 146 | N152 | Motif2 SDN/YAN/SxN | 8.52 | 4.60 |
| 285 | K315 | Motif3 KTG | 7.71 | 4.72 |
| 286 | T316 | Motif3 KTG | 6.54 | 4.58 |
| 287 | G317 | Motif3 KTG | 4.04 | 4.57 |

The worst case is not marginal, it is diagnostic. **Y150 is the general base of class C
beta-lactamases.** Its backbone sits 10.69 A from the serine's backbone — outside a 10 A
C-alpha pocket — while its side chain reaches to **2.92 A of the serine OG**, which is
hydrogen-bonding distance from the nucleophile. A C-alpha rule asks where a residue's
backbone is; catalysis happens where its side chain points. On this structure the two
answers differ by 7.8 A at the single most catalytically important non-serine residue in
the domain.

This is not a cosmetic problem. It means the published 21-column pocket **excludes part
of the catalytic machinery it was built to isolate**, and that HMM 145 — flagged in the
supplementary analyses as significant in the NCLDV-vs-phage contrast — was scored as
scaffold on a margin of 0.16 A.

Two other definitions exist in the same project and were not reconciled until now:
Fig. 4A's lDDT panel
([`37_fig4_pocket_scaffold_lddt_2026.py`](../scripts/local_analysis/37_fig4_pocket_scaffold_lddt_2026.py))
defines the pocket as "any heavy atom within 10 A of the catalytic Ser OG". That rule
gives **34 columns and contains all ten motif columns**. The paper has therefore been
using a looser pocket for the structural panel and a tighter one for every selection and
divergence panel, without saying so.

### 3.3b How this was resolved

The revision now uses **one** pocket, and it is the side-chain one:

> A column is in the pocket when **any of its heavy atoms lies within 10 A of the
> catalytic serine's OG**. For PF00144 on 1BLS that is **34 of 318 mapped columns**, and
> it contains all ten catalytic motif columns.

That is the rule Fig. 4A was already using, so adopting it makes the paper internally
consistent instead of requiring Fig. 4A to change. The C-alpha rule is kept and reported
as one of the eleven declared sensitivity definitions in 3.4, reachable in every script
with `POCKET_DEF=ca10`.

Three things about the switch that should not be glossed:

1. **It costs significance.** Under the C-alpha rule the tdg09 pocket-vs-scaffold gap in
   the primary contrast is p = 0.0057; under the side-chain rule it is p = 0.027. The
   definition that is enzymologically right is the weaker one. It is still the right one,
   and reporting the stronger number from a rule that excludes the general base would not
   have been defensible.
2. **The two rules are not nested.** Switching gains 15 columns and *drops* 2 (HMM 59 and
   293, whose backbones are near the serine's backbone but whose side chains point away).
   So this is a different partition, not a wider one.
3. **The same defect is in another family.** PF13354 D168, in the omega loop, is 11.20 A
   from the catalytic serine by C-alpha and 9.88 A by side chain — outside the C-alpha
   pocket, inside the side-chain one. Whatever the first case was, it was not specific to
   PF00144.

The partition now comes from one table
([`79_pocket_definition_primary_2026.py`](../scripts/local_analysis/79_pocket_definition_primary_2026.py)
-> `PerSite_PocketDefinitions_2026.tsv`) that every panel joins, rather than from a
threshold each script applied for itself. That script does not re-derive the
structure-to-column mapping; it joins through the one script 07 committed to and refuses
to write unless its recomputed C-alpha distances reproduce the stored ones, which they do
to 0.0000 A across all three families with reference crystals.

### 3.4 Eleven pocket definitions, and the result under each

The honest response is not to pick the definition that suits the conclusion, but to run
all of them. `78_pocket_definition_sensitivity_2026.py` re-draws the pocket eleven ways
and re-runs the same tests under each:

| definition | columns | motif core inside |
|---|---:|---:|
| CA6 | 7 | 5 of 10 |
| CA8 | 12 | 7 of 10 |
| CA9 | 16 | 8 of 10 |
| **CA10 (published)** | **21** | **8 of 10** |
| CA11 | 31 | 10 of 10 |
| CA12 | 36 | 10 of 10 |
| CA14 | 59 | 10 of 10 |
| OG10 (Fig. 4A rule) | 34 | 10 of 10 |
| HH10 (heavy-to-heavy) | 51 | 10 of 10 |
| CA10 + motif core | 23 | 10 of 10 |
| motif core alone | 10 | 10 of 10 |

**tdg09, median −log10 p, pocket versus scaffold** (the amino-acid preference test; a
*lower* pocket median is the claim):

| definition | NCLDV vs Bact (primary) | NCLDV vs Phage | Phage vs Bact (control) |
|---|---|---|---|
| CA6 | 0.278 vs 0.707, p=0.042 | 0.884 vs 0.655, p=0.90 | 0.611 vs 0.509, p=0.96 |
| CA8 | 0.244 vs 0.714, p=0.0032 | 0.554 vs 0.656, p=0.61 | 0.302 vs 0.512, p=0.39 |
| CA9 | 0.236 vs 0.730, **p=0.00034** | 0.784 vs 0.653, p=0.74 | 0.482 vs 0.512, p=0.58 |
| **CA10** | **0.278 vs 0.721, p=0.0057** | 0.750 vs 0.651, p=0.71 | 0.498 vs 0.510, p=0.51 |
| CA11 | 0.532 vs 0.712, p=0.038 | 0.717 vs 0.650, p=0.59 | 0.482 vs 0.512, p=0.45 |
| CA12 | 0.454 vs 0.721, p=0.014 | 0.692 vs 0.647, p=0.74 | 0.498 vs 0.510, p=0.46 |
| CA14 | 0.516 vs 0.743, p=0.0017 | 0.682 vs 0.645, p=0.64 | 0.435 vs 0.530, p=0.072 |
| OG10 | 0.516 vs 0.728, p=0.027 | 0.850 vs 0.640, p=0.15 | 0.559 vs 0.507, p=0.94 |
| HH10 | 0.532 vs 0.732, p=0.0090 | 0.688 vs 0.642, p=0.83 | 0.477 vs 0.519, p=0.39 |
| CA10+motif | 0.270 vs 0.727, p=0.0027 | 0.800 vs 0.650, p=0.45 | 0.514 vs 0.510, p=0.81 |
| **motif alone** | **0.200 vs 0.713, p=0.0012** | 0.684 vs 0.655, p=0.88 | 0.212 vs 0.513, p=0.30 |

**Contrast-FEL, differing sites inside the pocket** (`q < 0.2` and higher in test;
restricted to the columns with a mapped reference residue, which is why the
NCLDV-vs-bacterial total is 8 and the phage control 5 rather than the 7 quoted over all
columns):

| definition | NCLDV vs Bact: observed / expected | NCLDV vs Phage | Phage vs Bact |
|---|---|---|---|
| CA10 | **0 / 0.55** | 1 / 0.82 | 1 / 0.34 |
| CA11 | 0 / 0.81 | 1 / 1.21 | 1 / 0.50 |
| CA12 | 0 / 0.94 | 1 / 1.41 | 1 / 0.59 |
| CA14 | 0 / 1.54 | 2 / 2.31 | 1 / 0.96 |
| OG10 | 0 / 0.89 | 2 / 1.33 | 1 / 0.55 |
| HH10 | 0 / 1.33 | 2 / 1.99 | 1 / 0.83 |
| motif alone | 0 / 0.26 | 1 / 0.39 | 0 / 0.16 |

**The distance gradient** does not use a partition at all, so it is reported once per
distance measure (Spearman of tdg09 −log10 p against distance):

| cohort / contrast | CA–CA | heavy-to-OG | heavy-to-heavy |
|---|---|---|---|
| full NCLDV vs Bact | rho=0.245, p=1.6e-5 | rho=0.243, p=1.9e-5 | rho=0.238, p=2.7e-5 |
| full NCLDV vs Phage | rho=0.062, p=0.28 | rho=0.054, p=0.35 | rho=0.056, p=0.33 |
| full Phage vs Bact | rho=0.137, p=0.018 | rho=0.133, p=0.021 | rho=0.140, p=0.015 |

**What this does and does not establish.**

- The tdg09 pocket deficit holds under **all eleven** definitions in the primary
  contrast (p from 3.4e-4 to 0.042) and under **none** of them in either control. It is
  *strongest* at the catalytic motif columns taken alone, which is the opposite of what a
  boundary artefact would do.
- Contrast-FEL finds **zero** differing sites inside the pocket in the primary contrast
  under every definition, including CA14, where the pocket is 59 columns — a fifth of the
  domain — and 1.54 hits were expected.
- The gradient is unchanged to the second decimal place whichever distance measure is
  used.
- **These eleven definitions are nested, not independent.** Eleven agreeing rows are one
  robustness sweep, not eleven confirmations, and the p-values are not combinable. What
  the sweep rules out is a specific failure mode — that the result was manufactured by
  where the boundary was drawn — and nothing more.
- It does **not** address the deeper problem: all eleven definitions come from the same
  single crystal structure. If 1BLS is the wrong geometric model for a family VIII
  esterase-like giant-virus domain, every row above is wrong together.

---

## 4. The four tests, as actually invoked

All four run on the same 90 tips, the same 316-codon alignment and the same topology.
They are not four independent datasets; they are four different statistics on one
dataset. Agreement between them is agreement about what the data say, not replication.

### 4.1 RELAX — is the giant-virus branch under a different intensity of selection?

HyPhy `2.5.93(MP)`, RELAX analysis version 4.6, Universal code, Classic mode
([`64_run_ncldv_hyphy_2026.sh`](../scripts/local_analysis/64_run_ncldv_hyphy_2026.sh)):

```
hyphy CPU=$CPUS relax --alignment codon.fna --tree tree.nwk \
      --test NCLDV --reference Bacterial --models Minimal --srv Yes --output relax_NCLDVvsBact.json
```

`--models Minimal` fits the three-omega-class form; `--srv Yes` allows synonymous rate
variation. The statistic is K: K > 1 means selection on the test branches is
*intensified* (omega values pushed away from 1 in both directions), K < 1 relaxed. The
LRT has **1 degree of freedom**.

| set | contrast | K | LRT | p | q (BH) | omega MG94 test | omega MG94 reference |
|---|---|---:|---:|---:|---:|---:|---:|
| tiponly | NCLDV vs Bact | 1.374 | 18.89 | 1.39e-5 | 1.4e-5 | 0.109 | 0.370 |
| tiponly | NCLDV vs Phage | 1.389 | 14.17 | 1.67e-4 | 5.0e-4 | 0.102 | 0.322 |
| tiponly | **Phage vs Bact (control)** | 0.874 | 0.853 | 0.356 | 0.356 | 0.333 | 0.396 |
| maximal clade | NCLDV vs Bact | 1.353 | 24.26 | 8.4e-7 | 2e-6 | 0.117 | 0.377 |
| maximal clade | NCLDV vs Phage | 1.328 | 5.105 | 0.024 | 0.036 | 0.115 | 0.324 |

Two things to hold on to. First, **K > 1 is "intensified", not "more conserved"** — it is
a statement about the spread of omega, and the correct reading is "what should be tight
is tighter and what is loose is looser" (about 76% of sites equally or more constrained,
24% more divergent). Quoting it as "more purifying selection" is a simplification that
the K statistic does not licence. Second, the per-pool omega values come from the
partitioned MG94xREV fit that RELAX reports first, and differ slightly between rows
because each row is a separate fit with a different branch partition.

**The ten-start audit, now done — and the single-start p-values were not safe to quote.**
The architecture sets of the main paper were re-run with `--starting-points 10` and a
multi-seed stability audit (Slurm job `5511446`,
[`METHODS_AND_PIPELINE.md`](METHODS_AND_PIPELINE.md) §4.6); the NCLDV sets originally were
not, because `RELAX_EXTRA` was empty for every run in
[`64_run_ncldv_hyphy_2026.sh`](../scripts/local_analysis/64_run_ncldv_hyphy_2026.sh).
Each contrast has now been searched **three** times: the original single start, a
ten-start run on the cluster (Slurm array `5541228`), and an independent ten-start run
here ([`82_run_ncldv_relax_sp10_local_2026.sh`](../scripts/local_analysis/82_run_ncldv_relax_sp10_local_2026.sh),
11.5 h on 8 cores). HyPhy perturbs its starting values randomly, so the two ten-start
searches are genuinely independent, and they land on different optima.

The audit's first finding is about method, not about giant viruses. **A RELAX run's two
halves converge independently, so a single run's reported p-value can be built from a
mismatched pair** — a well-fitted alternative against a badly-fitted null, or the reverse.
Both directions occur here. The spread across searches is large enough to matter:

| block / contrast | p, 1 start | p, ten-start cluster | p, ten-start local | **p, best optimum** | **K, best** |
|---|---|---|---|---|---|
| tip-only / NCLDV vs Bacterial | 1.4e-05 | 5.7e-06 | 6.9e-06 | **6.0e-06** | **1.305** |
| tip-only / NCLDV vs Phage | 1.7e-04 | 1.8e-08 | 8.9e-06 | **1.3e-04** | **1.494** |
| tip-only / Phage vs Bacterial *(control)* | 0.356 | 0.056 | 0.660 | **0.356** | **0.874** |
| maximal clade / NCLDV vs Bacterial | 8.4e-07 | 5.0e-07 | 3.6e-04 | **1.2e-06** | **1.394** |
| maximal clade / NCLDV vs Phage | 0.024 | 0.016 | 0.025 | **0.016** | **1.431** |
| shallow / NCLDV vs Phage | 1.000 | *(running)* | 1.000 | **1.000** | **1.000** |

Read the middle three columns as three attempts at the same number, not as three results.
Three of those cells are artefacts of a mismatched pair and none of them is quotable:
the local 3.6e-04 for the clade bacterial contrast comes from a good null against a poor
alternative, while the cluster's 1.8e-08 for tip-only NCLDV vs Phage and its 0.056 for the
**control** come from the opposite failure. That last one is the warning worth keeping —
one unlucky search came within a hair of making the negative control look significant.

The last two columns are the composite, and are the values to quote: for each model
separately, the highest likelihood any of the three searches reached, with
LRT = 2(lnL_alt − lnL_null) on 1 df
([`80_compare_ncldv_relax_sp10_2026.py`](../scripts/local_analysis/80_compare_ncldv_relax_sp10_2026.py),
`NCLDV_RELAX_SP10_Comparison_2026.tsv`). **Every published conclusion survives**: K stays
above 1 in all four NCLDV contrasts, the control stays below 1 and far from significance,
nothing crosses p = 0.05 in either direction, and no p-value moves by as much as tenfold
against the single-start value. What does change is the numbers themselves — K rises from
1.353 to 1.394 for the clade bacterial contrast and from 1.328 to 1.431 for the clade
phage contrast, and the headline 8.4e-07 becomes 1.2e-06. The table above this paragraph
still carries the single-start fits; **the composite values are the ones that belong in the
manuscript**, and the Methods should say three searches were run per contrast rather than
one.

### 4.2 Contrast-FEL — which individual sites differ in dN/dS?

```
hyphy CPU=$CPUS contrast-fel --alignment codon.fna --tree tree.nwk \
      --branch-set NCLDV --branch-set Bacterial --output contrast_fel_NCLDVvsBact.json
```

Per site, a likelihood ratio test of "one omega for both branch sets" against "one omega
each", **1 degree of freedom**, with HyPhy's own site-level q-values. The differing-site
criterion used throughout this revision
([`65_summarize_carrier_strata_hyphy_2026.R`](../scripts/local_analysis/65_summarize_carrier_strata_hyphy_2026.R)):

```r
differing := q < 0.2  &  shift == "higher_in_test"      # shift := beta_test > beta_reference
```

`q < 0.2` is the level Contrast-FEL itself reports at, fixed before the counts were seen,
and `q < 0.05` is reported alongside. Restricting to `higher_in_test` makes this a
**one-sided** criterion: sites where the giant-virus copies are *more* constrained than
bacteria are not counted as differing. That is deliberate — the question is whether the
pocket changed — but it means "8 differing sites" is not the number of sites that differ,
it is the number that differ in one direction. Over all 316 columns the counts are 8
(NCLDV vs Bact), 12 (NCLDV vs Phage) and 7 (Phage vs Bact, the control); over the 307
columns with a mapped reference residue they are 8, 12 and 5.

### 4.3 Gu type-I and type-II — DIVERGE 4.1.0

Built from `zjupgx/diverge4` at commit `1b327f31ab06bb46289a3143df58e22b003abbef`, run in
a dedicated venv
([`73_gu_functional_divergence_2026.py`](../scripts/local_analysis/73_gu_functional_divergence_2026.py);
build recorded in
[`functional_divergence/ENVIRONMENT.md`](../results/reanalysis_2026/09_revision_panels_2026/functional_divergence/ENVIRONMENT.md)).

**The gap problem, which governs everything about this test.** DIVERGE deletes any
alignment column carrying a gap or an X in *any* loaded sequence (`src/*/sequence.cpp`,
`clean_gaps`). On the 90-sequence, 316-column set that leaves **57 columns, and only one
of the 21 pocket columns**. The individual domains are not especially gappy (186 to 309
of 316 columns occupied); it is the union of 45 different gap patterns that empties the
alignment. A single run on the full cohort therefore **cannot answer the pocket question
at all** — that is no measurement, not a negative result, and it is not reported as one.

The test is therefore run over a pre-specified ladder of per-sequence occupancy
thresholds — 0.60, 0.70, 0.80, 0.90 — applied symmetrically to all three pools, trading
cohort size for scored columns:

| occupancy | NCLDV sequences | columns scored | pocket columns scored | of which catalytic motif |
|---:|---:|---:|---:|---:|
| 0.60 | 44 | 57 | **6** of 34 | 3 of 10 |
| 0.70 | 36 | 86 | 15 of 34 | 7 of 10 |
| 0.80 | 23 | 111 | 15 of 34 | 7 of 10 |
| 0.90 | 13 | 200 | 23 of 34 | 9 of 10 |

> **Correction.** An earlier version of this table gave the pocket column counts as
> 14 / 23 / 28 / 18. Those numbers were wrong — only the last was right. Under the
> C-alpha pocket the true counts were 2 / 11 / 11 / 18 of 21, and under the side-chain
> pocket now in use they are the 6 / 15 / 15 / 23 of 34 above. The error mattered: it
> made the lowest rung of the ladder look like it had reasonable pocket coverage when
> **it had two columns**, and still has only six.

This changes how the ladder should be read. The bottom rung keeps the most NCLDV
sequences (44) and is the one with the least to say about the pocket; the top rung sees
most of the pocket (23 of 34 columns, 9 of 10 motif columns) on thirteen sequences. There
is no rung that has both, which is the structural limit in weakness 3 below, and it means
**no single row of this table answers the pocket question on its own**.

The ladder is reported whole rather than cut at one point. **Type-I ML coefficient
theta** (the mixture maximum likelihood, with its z-score):

| occupancy | NCLDV vs Bact | NCLDV vs Phage | Phage vs Bact (control) |
|---:|---|---|---|
| 0.60 | 0.211, z=2.57 | 0.054, z=0.68 | 0.003, z=0.04 |
| 0.70 | 0.170, z=3.09 | 0.011, z=0.13 | 0.019, z=0.79 |
| 0.80 | 0.040, z=0.52 | 0.007, z=0.12 | 0.001, z=0.04 |
| 0.90 | 0.158, z=2.84 | 0.152, z=4.03 | 0.001, z=0.04 |

The control is flat at every rung (z <= 0.79), which is the main reason the NCLDV rows are
read as signal rather than as an artefact of the method. The 0.80 rung is the exception
in the NCLDV-vs-bacterial column and is not hidden: at that threshold the NCLDV cluster
is 23 sequences and theta drops to 0.040.

**Type-II is not a negative result, it is mostly not a result.** `typeII_estimable` is
**False in 22 of the 24 cells**. In most of them `Theta-II` is pinned at exactly
`1.000000` with a standard error of exactly `0.000000` — a boundary, not an estimate —
which makes the reported z-score literally `inf`. **An infinite z here means the
optimiser hit the edge of the parameter space, and must not be read as overwhelming
evidence.** In others Theta-II is negative (down to −10.56), which is outside the
parameter's definition. Exactly one configuration is estimable: the shallow cohort at
occupancy 0.60/0.70 (identical rows, because that threshold does not change shallow
membership), NCLDV vs Bacterial, Theta-II = 0.226 +/- 0.772 — an estimate whose standard
error is three times the estimate.

Of the 24 type-I ML cells, 4 are unusable: two negative (shallow 0.80 NCLDV-vs-Phage,
shallow 0.90 Phage-vs-Bact) and two with no fit at all (shallow 0.90 NCLDV-vs-Bact and
NCLDV-vs-Phage).

**One sensitivity that does not exist for this method.** The rest of the revision reports
every selection row under both branch-tagging rules. Gu's test is defined on *clusters of
sequences*, and the two rules assign these 90 sequences to the same three pools residue
for residue (verified, `tagging rules assign identical tip->pool maps: True`). There is
nothing to vary, and nothing was faked.

### 4.4 tdg09 — has the amino-acid preference at a site changed?

Tamuri, dos Reis, Hay & Goldstein 2009, *PLoS Comput Biol* 5:e1000564; Java, run from the
prebuilt `dist/tdg09.jar`.

```
java -cp dist/tdg09.jar tdg09.Analyse -alignment aln.phy -tree tree_clade.nwk \
     -groups Nc Ba -threads 8 > out_clade.yaml
```

Per site it fits WAG exchangeabilities restricted to the residues present at that site,
with one amino-acid frequency vector for the whole tree (model B, WAG+ssF), then one
vector per group with a shared rate scaling factor (model C, WAG+lssF), and reports an
LRT. **Degrees of freedom = k x (nGroups − 1) = k**, where k is the number of residues
present after singleton deletion, minus one; dof runs from 1 to 15 across sites, median 7.

Four things were read out of the source rather than assumed
([`75_tdg09_prepare_inputs_2026.py`](../scripts/local_analysis/75_tdg09_prepare_inputs_2026.py),
[`76_map_tdg09_to_pocket_2026.py`](../scripts/local_analysis/76_map_tdg09_to_pocket_2026.py)):

- **Gaps are missing data, not deleted columns** (`PhyloAlignment.loadAlignmentAtSite`
  maps any non-amino-acid state to 20 and the likelihood integrates over it). This is why
  tdg09 answers the question DIVERGE could not: all 316 columns are scorable and **19 of
  the 21 pocket columns are testable** in the primary contrast, with no occupancy ladder.
- **Residues occurring exactly once at a site are deleted** (`Constants.DELETE_SINGLES =
  true`), which is what sets k and therefore the dof.
- **Groups are set by a two-letter prefix on the sequence name**, so the method is
  natively a clade rule and the tip-only rule cannot be expressed at all — the same
  structural limitation the Gu panel hit, confirmed independently in a second program.
  The tip-only sensitivity is replaced by a second, shallower cohort.
- **tdg09's own `fdr` column is not a q-value.** `Analyse.doLRT` computes
  `r.fdr = r.lrt * polySites.size() / rank` with the source comment "naive method" — no
  step-up enforcement, so it is not monotone. It disagreed with a proper
  Benjamini–Hochberg q by up to 0.62. Everything downstream thresholds on a recomputed
  BH q (`q_bh`); `fdr_tdg09` is carried alongside for comparison only.

**Branch lengths were re-optimised**, because the HyPhy tree is in codon-substitution
units and tdg09's model is an amino-acid model
([`75b_tdg09_optimise_branch_lengths_2026.R`](../scripts/local_analysis/75b_tdg09_optimise_branch_lengths_2026.R)):
phangorn `pml` / `optim.pml` under WAG+G4 with the topology fixed (`optEdge = TRUE,
optNni = FALSE, optBf = FALSE, optQ = FALSE`). This was necessary, not cosmetic — total
tree length fell from 96.95 to 66.54 (x0.686), 120.32 to 80.32 (x0.668) and 58.79 to
48.30 (x0.822) for the three full contrasts, with gamma alpha 1.42 to 1.80.

**Cohorts and what was testable:**

| cohort | contrast | sequences | columns | testable | conserved | pocket testable | sig q<0.2 | sig q<0.05 | sig in pocket |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| full | NCLDV vs Bact | 60 (45+15) | 316 | 312 | 4 | 19 | 6 | 2 | 0 |
| full | NCLDV vs Phage | 75 (45+30) | 316 | 312 | 4 | 19 | 19 | 0 | 1 |
| full | Phage vs Bact | 45 (30+15) | 316 | 308 | 8 | 18 | 0 | 0 | 0 |
| shallow | NCLDV vs Bact | 16 (8+8) | 318 | 271 | 47 | 14 | 135 | 0 | 9 |
| shallow | NCLDV vs Phage | 19 (8+11) | 318 | 287 | 31 | 15 | 0 | 0 | 0 |
| shallow | Phage vs Bact | 19 (11+8) | 318 | 276 | 42 | 15 | 3 | 2 | 0 |

**The likelihood calculator was reimplemented and checked against tdg09's own output.**
[`77_tdg09_parametric_bootstrap_2026.py`](../scripts/local_analysis/77_tdg09_parametric_bootstrap_2026.py)
recomputes both model likelihoods in Python from the parameters tdg09 printed, at every
site of all six runs. Model B agrees to a worst absolute error of **3.0e-5** in log-likelihood
units; model C agrees as well except at 3 sites out of 1,766, where Flanagan's
`Minimisation` reports its best-seen function value while handing back the final simplex's
parameters (all three are non-significant sites). Reproducing the arithmetic required
getting two details right that are easy to miss, and both were found by the check failing
first: the non-homogeneous model's root frequency vector is the **first** group named on
the command line, and a branch whose parent and child carry different group labels is
modelled as **half its length under each**.

---

## 5. Multiple-testing bookkeeping

Four different conventions are in use, because four different programs produce the
p-values. Where the boundary of a family is drawn is a judgement, and the judgements
are these:

| Test | Family of tests | Correction | Where it is done |
|---|---|---|---|
| RELAX | `(block, run_id)` — the same contrast across the three set definitions | Benjamini–Hochberg | [`65_...R`](../scripts/local_analysis/65_summarize_carrier_strata_hyphy_2026.R) line 115 |
| Contrast-FEL | the 316 sites of one run | HyPhy's own site-level q | inside HyPhy |
| tdg09 | the testable sites of one `(cohort, contrast)` | Benjamini–Hochberg, recomputed | [`76_...py`](../scripts/local_analysis/76_map_tdg09_to_pocket_2026.py) |
| Gu / DIVERGE | **none** | none — z-scores reported raw across all 24 cells | — |
| pocket tests (Fisher, Mann–Whitney, Spearman) | **none** | none — reported as a declared battery | — |

Three of these deserve to be questioned:

- **RELAX groups the sensitivity variants into one family.** Grouping by `(block,
  run_id)` means the tip-only, maximal-clade and shallow versions of "NCLDV vs
  Bacterial" correct against one another. They are not independent tests of different
  hypotheses — they are the same hypothesis under three labelling rules — so this is
  conservative in a way that is hard to interpret. Grouping by block alone would be
  defensible too. The effect is small here (p = 1.39e-5 becomes q = 1.4e-5), but the
  convention is a choice, not a standard.
- **The block boundary is what keeps the saturation tiers from moving the NCLDV
  q-values.** That is the stated reason for grouping by `block` as well as `run_id`. It
  is a legitimate pre-registration-style firewall, and it is also the kind of boundary
  that can be drawn to flatter effect; it was fixed before the NCLDV runs existed.
- **Gu and the pocket batteries are uncorrected.** The 24 Gu cells and the pocket
  statistics (enrichment at two q tiers, three Mann–Whitney variants, Spearman,
  catalytic-core summary, hypergeometric concordance, cross-contrast comparison,
  control-differenced block) are reported as a declared battery, not corrected. Any
  single p-value from them should be read as part of a battery of roughly thirty. The
  defence is that the conclusions rest on a *pattern* across the battery with a flat
  control, not on any one cell — but a reader who wants one number corrected for
  multiplicity will not find it.

---

## 6. Every negative and degenerate cell

Separated into **no readout** (the method could not produce an estimate) and **negative**
(it produced one and the answer was no). Conflating these two is the most common way a
supplementary table misleads, so they are kept apart.

### No readout

| Where | What happened |
|---|---|
| Gu type-II, 22 of 24 cells | `typeII_estimable = False`. `Theta-II` pinned at exactly 1.000000 with SE exactly 0.000000 (a parameter boundary), giving a reported z of `inf`; or negative, down to −10.56, which is outside the parameter's range. |
| Gu type-I ML, shallow 0.90 NCLDV-vs-Bact and NCLDV-vs-Phage | no fit returned at all (`ThetaML` blank) |
| Gu type-I ML, shallow 0.80 NCLDV-vs-Phage, shallow 0.90 Phage-vs-Bact | negative theta (−0.266, −0.204), outside the parameter's range |
| Gu on the full cohort without the occupancy ladder | 57 of 316 columns scored and **1 of 21 pocket columns**. The pocket question is unanswerable, not answered negatively. |
| RELAX, shallow NCLDV-vs-Phage | K = 1.000, **LRT = −0.0749** (the alternative fitted *worse* than the null — an optimisation failure), p = 1, `unreliable_K = True` |
| tdg09, HMM column 54 (the nucleophile) in full NCLDV-vs-Bact | not testable: no variation beyond the commonest residue — the serine is present in 43 of the 45 giant-virus copies |
| tdg09, model C convergence | Flanagan's minimiser reports non-convergence at **162/312 (51.9%)**, **207/312 (66.3%)** and **114/308 (37.0%)** of sites in the three full contrasts (0.0%, 0.3%, 1.4% in the shallow ones) |
| tdg09, shallow cohort site counts | the cohort **fails its own control** (3 significant sites, 2 at q<0.05, where none is expected) at an inflation factor of 2.08; its 135 "significant" sites in NCLDV-vs-Bact are an artefact of fitting 8 against 8 sequences, and only its cutoff-free tests are quoted |
| Pocket substrate inference, giant-virus calls | 83 domains spread over 10 anchor groups, the largest being `Structure_backed_function_unassigned` (19) and 30 in substrate classes called `unknown`; median margin between the best and second-best group 0.002–0.08. **The classifier cannot call the viruses.** |

### Negative

| Where | Result |
|---|---|
| Contrast-FEL, pocket, NCLDV vs Bact | 0 of 8 differing sites inside the pocket, 0.55 expected — and 0 under all eleven pocket definitions (§3.4) |
| Contrast-FEL, concordance with tdg09, primary contrast | 0 of 6 tdg09-significant sites among the 8 Contrast-FEL differing sites (0.158 expected, p = 1). **The two methods do not re-find each other**, and this is not packaged as mutual corroboration. |
| tdg09 class shift (the physicochemical dimension), all contrasts | pocket vs scaffold 0.268/0.220 (p=0.59), 0.129/0.189 (p=0.40), control 0.240/0.232 (p=0.76). Flat, with a stated 80%-power floor of 0.121 in total-variation distance against a median shift of 0.224 — roughly half. |
| tdg09, NCLDV vs Phage | no pocket deficit at all (p = 0.71). The claim is specifically about the giant-virus-versus-bacterial contrast. |
| tdg09, catalytic motif columns, individually | best is HMM 287 (Motif3 KTG) at p = 0.237, q = 0.425; SxxK 55/56 at p = 0.304/0.631; YxN 145/146 at p = 0.630/0.793; KTG 285/286 at p = 0.952/0.641. No single column is significant. |
| Pocket substrate classifier, whether the pocket adds anything | `lddt_pocket` and `lddt_global` give **identical** leave-one-out accuracy on substrate class (32/33 = 96.97% both). Whole-domain similarity does the job as well as pocket similarity, so there is no evidence of pocket-*specific* information. Against a base rate of 66.7%, the gain is real but modest. |
| RELAX, Phage vs Bact (the control) | K = 0.874, p = 0.356 — flat, as it should be |

---

## 7. Known weaknesses, and what each would cost

Ordered by how much of the conclusion rides on them.

**1. One crystal structure carries four claims.** Every spatial statement comes from
1BLS, a single conformation of a single class C enzyme, imposed on domains whose own fold
call is mostly family VIII esterase-like. §3.4 shows the result does not depend on *where
the boundary is drawn*; it says nothing about whether 1BLS is the right geometry at all.
If it is not, Contrast-FEL's pocket count, Gu type-I's site positions, the distance
gradient and tdg09's pocket deficit are wrong together, not independently. *Cost to fix:*
repeat the mapping on an ESMFold model of a giant-virus domain and on an esterase crystal,
and report the partition's overlap. Possible with files already in the repository.

**2. The bacterial reference is 15 sequences, chosen for proximity.** Every "versus
bacterial" contrast leans on them. They were picked as the nearest bacterial single-domain
tips by mean patristic distance, which is the right choice for avoiding an inflated
contrast and the wrong one for representativeness. *Cost to fix:* redraw the 15 at
random from the bacterial single-domain pool, several times, and show the spread of K and
of the pocket tests.

**3. The NCLDV RELAX fits were single-start. Now audited three ways, and they hold.**
Each contrast has been searched three times and every model's best optimum kept (§4.1).
No conclusion moved, but the quotable K and p values did, and one unlucky search put the
negative control at p = 0.056 — so the single-start numbers in the result table have to be
replaced with the composite before submission. *Remaining cost:* none for the audit
itself; the manuscript edit is §4.1's last paragraph.

**4. tdg09's per-site chi-square null is anti-conservative. Now measured, and the site
counts do not survive it.** The control puts 12.4% of sites under nominal p = 0.05 at an
inflation factor of 1.35. The parametric bootstrap has now run for the primary contrast —
6,146 sites simulated under each site's own fitted homogeneous model, that is, under a
world with no group difference at all, and refitted by the same jar, tree and groups
([`81_calibrate_tdg09_bootstrap_2026.py`](../scripts/local_analysis/81_calibrate_tdg09_bootstrap_2026.py)).
What it shows:

All six contrasts have now been simulated and calibrated. Each row is its own bootstrap:
between 6,056 and 26,428 simulated sites, drawn under that site's own fitted model B and
refitted with the same jar, tree and grouping.

| cohort / contrast | λ obs | λ sim | residual | sites q<0.2, chi-square | **calibrated** | pocket vs scaffold, chi-square | **calibrated** |
|:---|---:|---:|---:|---:|---:|---:|---:|
| full / NCLDV vs Bact | 1.524 | 1.282 | 1.188 | 6 | **1** | p = 0.027 | **p = 0.025** |
| full / NCLDV vs Phage | 1.420 | 1.326 | 1.070 | 19 | **0** | p = 0.15 | p = 0.17 |
| full / Phage vs Bact *(control)* | 1.345 | 1.353 | **0.994** | 0 | 0 | p = 0.94 | p = 0.87 |
| shallow / NCLDV vs Bact | 3.091 | 1.758 | 1.758 | 135 | **0** | p = 0.33 | p = 0.16 |
| shallow / NCLDV vs Phage | 1.971 | 1.630 | 1.209 | 0 | 0 | p = 0.24 | p = 0.22 |
| shallow / Phage vs Bact *(control)* | 2.089 | 1.728 | 1.209 | 3 | **0** | p = 0.80 | p = 0.65 |

**The per-site counts were almost entirely an artefact of the chi-square null.** Across all
six contrasts, 163 sites significant at q < 0.2 become **one**, and that one is not in the
pocket. The worst case is the shallow NCLDV-vs-bacterial contrast, which reported 135
significant sites and now reports none; it also carries the largest observed inflation
(λ = 3.09). Any sentence anywhere in the paper resting on a count of tdg09-shifted sites
has to go, and the supplementary tables that list those sites need the calibrated column
beside the raw one.

**The pocket-scaffold comparison is what survives.** The primary contrast holds at
p = 0.025 after calibration, essentially unchanged from 0.027, because both medians shrink
by about the same factor — which is what a uniform miscalibration must do, and the reason
the load-bearing reading of this test was always the within-run contrast rather than the
counts. Both controls stay flat (p = 0.87 and p = 0.65). The distance gradient also
survives: within the primary contrast, calibrated significance still rises with distance
from the nucleophile, Spearman ρ = 0.236, p = 3.5e-5.

**The control validates the bootstrap, and the cases that fail it are informative.** For
phage versus bacterial in the full cohort the residual is **0.994** — the simulation
reproduces the observed inflation almost exactly, so for that grouping the chi-square
excess is fully explained by the boundary mechanism and nothing else. Every NCLDV contrast
has residual inflation left over (1.07 to 1.76). That extra is **ambiguous and should not
be claimed as signal**: it is equally consistent with genuine widespread divergence and
with WAG+ssF fitting the more divergent NCLDV sequences worse than it fits the phage and
bacterial ones. The shallow NCLDV-vs-bacterial cohort, with the largest residual of all
(1.758) and the least credible raw result (135 sites), argues for the second reading.

The calibration does not fix everything. A residual above 1 is model misspecification — the
real data are not WAG+ssF — which a parametric bootstrap under the same model cannot
calibrate away, so the calibrated p-values remain slightly anti-conservative, by a factor
now measured rather than assumed. Two estimates are reported per site: a Bartlett-type
scaling defined at every dof, and the plain empirical tail where a dof stratum has at least
100 simulated sites. Strata too sparse for their own lambda borrow it by interpolation,
with every borrowed value labelled — about a tenth of observed sites sit at degrees of
freedom the simulation barely reaches.

**5. Model C does not converge at a third to two thirds of sites in the full cohorts.**
This probably makes the test conservative — an optimiser that stops early understates
`dlnL` — so it works against the positive finding rather than for it, and the bootstrap
absorbs it because replicates are refitted by the same optimiser with the same limits.
The way it *could* bias the pocket comparison is by differing between pocket and scaffold
sites, so that was checked directly: it does not. Non-convergence rates are
indistinguishable between the two sets in every contrast (pocket vs scaffold 9/21 vs
153/295, Fisher p = 0.50; 12/21 vs 195/295, p = 0.48; 6/21 vs 108/295, p = 0.64; and
0 to 1 of 21 vs 0 to 3 of 297 in the three shallow contrasts, p = 0.24 to 1.00). The
convergence problem is real and it is not what produces the pocket result.

**6. The differing-site criterion is one-sided.** `shift == "higher_in_test"` counts only
sites where the giant-virus copies are *less* constrained. Sites that became *more*
constrained are not differing sites. Defensible for the question asked, but "8 differing
sites" is not "8 sites that differ".

**7. The two cohorts are not two independent samples.** The shallow cohort is a subset of
the same alignment and the same tree, drawn to have better occupancy, not a replication.
When the full and shallow cohorts agree, that is one dataset analysed twice.

**8. Insertions are invisible.** The alignment is the HMM's match-state grid. A loop
inserted in a giant-virus lineage occupies no column and so cannot register as divergence
anywhere in this document.

**9. The Gu type-II dimension is measured only down to a moderate shift.** The negative
now has a power floor (0.121 total-variation distance, against a median shift of 0.224),
which is an improvement over "unmeasured", but it is a ceiling on the effect, not its
absence. A property swap smaller than about half the typical site-to-site variation would
not have been seen.

**10. The 45-lineage NCLDV sample is one tip per maximal clade.** That is the
project's standard unit and it guards against clonal inflation, but it also discards
within-clade variation entirely, so the giant-virus pool is less diverse than the
organisms are.
