# Revision 2026: three supplementary analyses

Three analyses added during the 2026 revision, each answering a question the reviewers or the
authors raised about the main text. None of them changes an existing result file; everything new
is written under `results/reanalysis_2026/09_revision_panels_2026/`.

Scripts, in the order they run:

| # | script | what it makes |
|---|--------|---------------|
| 58 | `local_analysis/58_build_viral_carrier_strata_2026.py` | integrated-vs-free label for every viral SBL locus and lineage |
| 59 | `local_analysis/59_build_carrier_strata_selection_sets_2026.R` | the three published architecture sets, re-tagged by carrier |
| 60 | `local_analysis/60_run_carrier_strata_hyphy_2026.sh` | RELAX and Contrast-FEL on those sets |
| 61 | `local_analysis/61_export_signal_panel_2026.py` | export-signal numbers and the orthogonal context check |
| 62 | `local_analysis/62_ncldv_pf00144_profile_2026.R` | the giant-virus PF00144 cohort and its contrast with phage |
| 63 | `local_analysis/63_build_ncldv_selection_sets_2026.R` | the giant-virus selection sets |
| 64 | `local_analysis/64_run_ncldv_hyphy_2026.sh` | RELAX and Contrast-FEL on those sets |
| 65 | `local_analysis/65_summarize_carrier_strata_hyphy_2026.R` | one summary table for 60 and 64 |
| 66 | `local_analysis/66_test_assembly_confound_carrier_2026.py` | whether assembly quality explains the carrier-stratum results |
| 84 | `local_analysis/84_ncldv_genomic_neighbourhood_2026.py` | what the giant-virus copies sit next to, against the carrier's own genomes |
| 85 | `local_analysis/85_ncldv_habitat_host_and_decay_2026.py` | where the carriers were sampled, what their families infect, and whether any copy was abandoned |
| 86 | `local_analysis/86_wall_enzyme_context_2026.py` | whether the carrier genome holds the rest of a cell-wall-breaching toolkit |
| 11 | `visualization/11_plot_figS_export_signal_2026.R` | `FigS_Export_Signal` |
| 12 | `visualization/12_plot_figS_ncldv_pf00144_2026.R` | `FigS_NCLDV_PF00144` and `FigS_NCLDV_Selection` |
| 13 | `visualization/13_plot_figS_carrier_strata_2026.R` | `FigS_Carrier_Strata` |

---

## 1. Prophage-borne against free-particle lineages

### How the label is made

IMG/VR v4.1 records a `Topology` for every UViG (`data/metadata/information.xlsx`, sheet
`ALL_information`). `Provirus` means the UViG was called inside a host contig and trimmed to its
boundary; `Linear`, `Direct terminal repeat` and `Inverted terminal repeat` mean the UViG is the
whole contig. The `Coordinates` column is `whole` exactly when the topology is not `Provirus`, so
the two fields carry one decision, not two. A `GVMAG` topology is a giant-virus MAG, which is
neither a prophage nor a free phage particle; those loci are held out as their own stratum (below).

At the level of loci, the 3,208 main-text viral SBL sequences are 1,965 free whole contigs (61.3%),
964 integrated (30.0%), 203 giant virus (6.3%), 67 free terminal repeat (2.1%) and 9 unscored.

**The label used for every test is a lineage label, not a locus label.** Each mmseqs85 cluster is
called `Integrated_lineage` when at least 70% of its scored observations sit on a provirus contig,
`Free_lineage` at 70% the other way, and `Mixed_lineage` in between. Over the 655 lineages of the
main-text cohort that gives 420 free, 107 integrated, 40 mixed and 94 giant virus.

### Why the lineage label and not the locus label

Two things force it.

*Clonality.* At the level of sequences the tail-protein fusion class is 290 free against 379
integrated. At the level of nr85 representatives it is 56 free against 8 integrated. The
prophage-borne tail fusions collapse into a few very large clusters, so any test run on sequences
would be counting one lineage hundreds of times.

*Temperate phages are assembled both ways.* 70 of the 646 scored clusters hold both integrated and
free observations, and those 70 clusters hold 1,470 sequences, 46% of the cohort. That is what a
temperate phage looks like in an assembly-derived catalogue: the same lineage is recovered as a
prophage in one sample and as a free genome in another. Calling such a lineage by one observation
would be arbitrary; the 70% consensus is what the `Mixed_lineage` class exists for.

### The label does not rest on the topology field alone

Four channels that never read `Topology`, integrated against free, at the level of loci
(`Carrier_Strata_Agreement_2026.tsv`):

| channel | integrated | free | effect | p |
|---|---|---|---|---|
| integrase, recombinase or lysogeny gene within 5 ORFs | 71.7% | 50.0% | OR = 2.53 | 1.0e-29 |
| geNomad virus hallmark in the region | 74.7% | 52.5% | OR = 2.67 | 6.5e-32 |
| CheckV High-quality or Complete | 53.7% | 27.4% | OR = 3.08 | — |
| CheckV host gene on the contig | 74.7% | 72.5% | OR = 1.14 | — |
| own geNomad / CheckV provirus call | 12.9% | 7.3% | OR = 1.88 | 1.6e-06 |

The last row is uninformative by construction and is reported only so that it is not mistaken for a
failure: IMG/VR has already trimmed each provirus to its boundary, so re-running a provirus caller
on the trimmed UViG mostly finds nothing.

### The confound to declare

Integrated loci sit on systematically longer and better-assembled contigs: median contig length
60,137 bp against 29,421, 101 ORFs against 35, 21 CheckV viral genes against 3, and 53.7% against
27.4% CheckV High-quality or Complete. Any difference between the strata could therefore be a
difference in assembly depth rather than in biology. This is panel F of `FigS_Carrier_Strata`.

### Selection inside each stratum

Each of the three published architecture sets was rebuilt with the same tips, the same alignment and
the same topology, and re-tagged so that the viral branches of the published Test clade carry
`{Integrated}`, `{Free}` or `{MixedCarrier}` according to the lineage label of every tip below them.
The branch partitions reproduce the published ones exactly: PF13354_Hydrolytic 11 + 6 + 5 = 22 Test
branches against 66 reference (published 22 / 66); PF00905_CompletePBP 10 + 39 + 44 = 93 against 55
(published 93 / 55); PF00144_VirionFusion 5 + 31 + 2 = 38 against 90 (published 38 / 90).

**What the shallow tier controls for, and what it does not.** A shallow tier was built alongside
each full set by taking the least divergent subclade that still holds both strata — the clade with
the smallest median pairwise distance containing at least four, three or two branches of each. The
total tree length drops and third positions sit further from saturation. It is a **saturation**
control. It is not a de-replication control, and it should not be read as one: every set here was
built from nr85 representatives to begin with, so there is nothing clonal left to remove (see the
next paragraph).

The three sets come out very differently, and only one of the shallow tiers is worth the name.

| set | full | shallow | what the pruning actually removed |
|---|---|---|---|
| PF13354 | 24 bact / 11 int / 6 free / 4 mixed | 19 / 10 / 4 / 2 | a genuine, even pruning — a real saturation control |
| PF00905 | 28 bact / 9 int / 29 free / 9 mixed | **2** / 9 / 29 / 9 | **nothing viral at all**; 26 of 28 outgroup tips |
| PF00144 | 1 bact / 4 int / 18 free / 42 SBL-only | 0 / 4 / 18 / 41 | 2 of 65 tips — nothing |

The PF00905 row is why a second rule was needed. Two replacement tiers were built for that set with
the pruning inverted — outgroup kept whole, viral tips cut — and they do control saturation; they
are reported with the PF00905 result below. The rule in `59_build_carrier_strata_selection_sets_2026.R`
is left as published, and the new tiers are separate sets written by script 67, so nothing above is
overwritten.

Only the PF13354 tier is informative. The PF00905 tier has **identical viral content to its full
set** — the same 9 integrated, 29 free and 9 mixed branches — and differs only in having its
bacterial outgroup cut from 28 tips to 2. That is not a shallower version of the contrast; it is the
same contrast on a tree with its anchor removed, which is why its fit collapses (below). The
PF00144 tier comes out at 63 of 65 tips, because that clade is already tight and holds only five
Integrated branches in the first place, so pruning has nothing to remove without destroying the
stratum it is meant to test. The set was built but excluded from the run queue; for the tail-fusion
architecture the full set is the only set.

**Clonal redundancy is removed by construction, not by the shallow tier.** Every tree here is built
from one nr85 representative per mmseqs85 cluster. That was checked rather than assumed: joining
every tip of all six carrier sets back to its cluster id, **no cluster contributes more than one
tip to any pool of any set** (PF00144 64 viral tips / 64 clusters, PF00905 47 / 47, PF13354 21 / 21,
and the same in each shallow tier). So the sequence-level clonality that motivated the lineage-level
label in the first place — 70 clusters holding both carrier states across 1,470 sequences — affects
how a *cluster* was labelled, and cannot inflate a branch pool with near-identical relatives. A
resample drawing one branch per cluster would return the set unchanged.

**Gene-wide dN/dS of each branch pool.** RELAX fits a partitioned `MG94xREV with separate rates for
branch sets` before its own models, so one run gives a jointly estimated omega for every pool on one
topology. From the Integrated-vs-Free run of each set:

| set | Integrated | Free | the rest of the tree | published pooled viral value |
|---|---|---|---|---|
| PF13354 Predicted β-lactamase | 0.133 (11 br.) | 0.085 (6 br.) | 0.132 | 0.133 |
| PF13354 Predicted β-lactamase, shallow | 0.139 (10 br.) | 0.092 (4 br.) | 0.160 | — |
| PF00905 Multidomain PBP | 0.085 (10 br.) | 0.160 (39 br.) | 0.288 | 0.147 |
| PF00905 Multidomain PBP, shallow † | 0.100 (10 br.) | 0.021 (39 br.) | 0.034 | — |
| PF00144 Tail-protein fusion | 0.021 (5 br.) | 0.112 (31 br.) | 0.143 | 0.112 |
| PF00144 giant virus vs phage, terminal branches | 0.102 (45 NCLDV) | 0.322 (30 phage) | 0.423 | — |
| PF00144 giant virus vs phage, shallow set † | 0.312 (NCLDV) | 0.158 (phage) | 0.224 | — |

† These two fits are the ones HyPhy flagged (see the K table below); their omegas come from the same
run and are reported for completeness, not as estimates to read.

**The ω < 1 signal holds in both strata, in every set, by a wide margin.** It is not carried by the
prophage-borne lineages alone. Nor does either stratum sit consistently above the other: the
hydrolytic set has the free lineages under the stronger constraint, the PBP and tail-fusion sets
have the integrated lineages under the stronger constraint. There is therefore no systematic
carrier effect on gene-wide selection; the constraint is a property of what the protein does, not of
how its carrier replicates.

Two cautions on the magnitudes. The PF00144 integrated pool is only 5 branches, so its 0.021 is a
point estimate with very little information behind it. And the sets have long total tree lengths
(28.3, 41.1 and 52.3 substitutions per site), so third positions will be partly saturated; as
everywhere else in this paper, directions are read and magnitudes are not.

**Selection intensity: RELAX K.** K compares the two pools' rate distributions directly. K < 1 means
selection on the Test pool is relaxed relative to the Reference pool, K > 1 that it is intensified;
the p value is the likelihood-ratio test of K = 1, and q is Benjamini–Hochberg across the carrier
block.

*A note on the q column.* The correction is taken over the fits that share a block and a contrast,
so a q value moves when a further fit of the same contrast lands — always upward, because adding a
test to a family can only raise the others' q. The shallow and sensitivity tiers are inside their
families rather than outside them, which is the conservative choice: a robustness re-run of a
question is arguably not a second question, and excluding such runs would lower every q here
rather than raise it. The numbers in these tables are read from
`Carrier_RELAX_Summary_2026.tsv`, which is regenerated from the fits by script 65 and is what to
trust if a table here has drifted.

| set | contrast | K | LRT | p | q | branches (Test / Ref) |
|---|---|---|---|---|---|---|
| PF13354 Predicted β-lactamase | integrated vs free | 0.782 | 3.07 | 0.080 | 0.133 | 11 / 6 |
| PF13354 Predicted β-lactamase, shallow | integrated vs free | 0.915 | 0.29 | 0.590 | 0.737 | 10 / 4 |
| PF13354 Predicted β-lactamase | integrated vs bacterial | 0.954 | 0.34 | 0.560 | 0.560 | 11 / 26 |
| PF13354 Predicted β-lactamase, shallow | integrated vs bacterial | 0.955 | 0.36 | 0.548 | 0.560 | 10 / 21 |
| PF13354 Predicted β-lactamase, shallow | free vs bacterial | 1.004 † | 0.00 | 0.956 | 0.956 | 4 / 21 |
| PF00905 Multidomain PBP | integrated vs free | **1.306** | 12.61 | **3.8e-4** | **1.9e-3** | 10 / 39 |
| PF00905 Multidomain PBP, shallow ‡ | integrated vs free | 1.000 † | −0.10 | 1.000 | 1.000 | 10 / 39 |
| PF00905 Multidomain PBP, broad saturation tier § | integrated vs free | **1.614** | 18.38 | **1.8e-5** | **3.6e-5** | 7 / 12 |
| PF00905 Multidomain PBP, tight saturation tier § | integrated vs free | **1.461** | 7.54 | **6.0e-3** | **6.0e-3** | 5 / 5 |
| PF00144 Tail-protein fusion | integrated vs free | 0.856 | 3.20 | 0.074 | 0.133 | 5 / 31 |

† HyPhy reported its flat-likelihood warning for these fits, so the K is not interpretable; they are
kept in the table only so the rows are not silently missing. In the flagged fits K sits at exactly 1
and the likelihood-ratio statistic is zero or slightly negative, which means the alternative model
never improved on the null — a failed optimisation rather than a result.

‡ Re-fitted from three optimiser starting points per the re-audit convention of Methods §4.6, with
model settings unchanged. The re-fit reproduces the single-start outcome exactly (K = 1.000000 in
both; LRT −0.103 against −0.125), and HyPhy restarted the alternative/null pair six times inside
the run on its own convergence check. This tier carries the same viral branches as its full set and
differs only in having the bacterial outgroup cut from 28 tips to 2, which leaves the partitioned
fit without an anchoring branch class; the collapse is a property of that pruning and says nothing
about the full-set result. See the discussion under the PF00905 result.

§ The two tiers that replace it, built the other way round: full bacterial outgroup kept, viral tips
pruned to the least divergent subclade holding both strata, at two thresholds. Both fit cleanly, and
both give a K above the full set's. They are nested subsets of the same alignment, so they are a
sensitivity check on the full-set K and not an independent test of it. Their q values form their own
Benjamini–Hochberg family, which is why adding them did not move any q above. See "Saturation,
tested on tiers built the other way round".

Read together with the omega table, this says three things.

*The hydrolytic set has no stratum difference.* The full set gives K = 0.782, nominally relaxed on
the integrated branches, but the test does not reach significance (p = 0.080) and the signal
disappears once saturation is reduced: the shallow tier, on the same contrast, gives K = 0.915,
p = 0.59. A difference that is not robust to pruning the deepest branches is not a difference we
will claim. Integrated against bacterial gives the same answer in both tiers (K ≈ 0.95, p ≈ 0.55),
which is the useful negative control: the prophage-borne copies are under the same intensity of
selection as the bacterial domains they came from.

*The multidomain PBP set has a real one, and it runs the other way from the obvious prediction.*
K = 1.306, p = 3.8e-4, q = 1.9e-3: selection on the integrated branches is **intensified**, not
relaxed, relative to the free-particle branches, and their gene-wide omega is half as large (0.085
against 0.160). An endogenised multidomain PBP is therefore under *more* purifying constraint than
one on a free particle, not less. That is the opposite of a decaying passenger gene, and it is
consistent with the PF00905 result already in the paper, where the viral PBPs look like genes being
used rather than genes being lost. The caveat to state with it is panel F: integrated loci sit on
longer, better-assembled contigs, so part of this contrast could be a difference in assembly
quality rather than in biology. Both of the checks that caveat invites have now been run and both
leave the result standing: the pools do not differ in assembly quality and adjusting for contig
length moves the contrast by 0.005 of a standard error, and two saturation tiers that prune the
viral contrast rather than the outgroup give K = 1.614 and K = 1.461, both above the full set's
1.306 and both significant.

**The shallow tier of this set cannot check it, and the reason is a property of that tier rather
than of the result.** Its fit collapses onto the null: K pinned at exactly 1.000000 with a
*negative* likelihood-ratio statistic and HyPhy's flat-likelihood warning. Following the re-audit
convention of Methods §4.6 it was re-fitted from three optimiser starting points, model settings
untouched. The re-fit returns the same thing — K = 1.000000, LRT = −0.103 against −0.125 for the
single-start run, p = 1 in both — and HyPhy's own log shows it detecting the convergence problem
and restarting the alternative/null pair six times within the run. The two pools end with
*identical* inferred rate-class distributions, and one class sits at ω ≈ 500 on 2.8% of sites,
which is a boundary artefact rather than a rate.

That failure is explained by the composition table above. The PF00905 shallow tier holds the same
9 integrated, 29 free and 9 mixed viral branches as the full set and differs only in having its
bacterial outgroup cut from 28 tips to 2. RELAX fits the branches outside the two tagged pools as a
third, anchoring class; with that class reduced to two tips the partitioned fit has nothing to pin
the overall rate against, and it degenerates. Nothing about the integrated-versus-free contrast was
made harder — it is numerically the same contrast — so **the collapse is uninformative about the
full-set result in either direction**, and no better starting point would have rescued it.

It also means the shallow tier was never the clonality check. Clonality is already handled by
construction: one nr85 representative per cluster, verified above, with no cluster contributing two
branches to any pool.

**Saturation, tested on tiers built the other way round.** The gap the degenerate tier left was
filled by building two new tiers that prune the *contrast* instead of the anchor: all 28 bacterial
tips kept, and the viral tips cut to the least divergent subclade that still holds both strata.
Two thresholds were used so the answer does not rest on one arbitrary cut.

| tier | tips (viral + bact) | tagged branches (int / free / mixed) | viral median distance | vs full set | K | LRT | p | q |
|---|---|---|---|---|---|---|---|---|
| full set | 75 (47 + 28) | 10 / 39 / 44 | 2.019 | — | **1.306** | 12.61 | 3.8e-4 | 1.9e-3 |
| broad tier (≥ 6 int, ≥ 10 free) | 52 (24 + 28) | 7 / 12 / 28 | 1.743 | −13.7% | **1.614** | 18.38 | 1.8e-5 | 3.6e-5 |
| tight tier (≥ 4 of each) | 37 (9 + 28) | 5 / 5 / 7 | 1.278 | −36.7% | **1.461** | 7.54 | 6.0e-3 | 6.0e-3 |

Both tiers fit without degenerating, and the reason is the thing the old tier threw away. RELAX
pools every branch outside Test and Reference into a third, anchoring class; in the tight tier that
class still holds 62 of the 72 branches (51 bacterial, 7 mixed-carrier, 4 spanning both), against
the two tips the shallow tier left it. Neither tier is flagged on the boundary, both keep the three
ω classes distinct in both pools, and the Minimal-model identity ω_test = ω_reference^K reproduces
every fitted class to three digits. The tight tier hit one negative LRT at the null-model stage and
HyPhy refit it from a new starting point, which is its documented behaviour and the reason the
reported K is 1.461 rather than the 1.90 of the first alternative-model fit; the refit converged
cleanly and the degenerate shallow tier's six consecutive refits are not what happened here. The
broad tier logged no convergence warning at all.

**The direction is what matters, and it goes the wrong way for the artefact.** If saturation were
manufacturing the full-set K, cutting divergence should walk K toward 1. It does the opposite: both
tiers land *above* 1.306 and both stay significant, the tighter of the two on five branches a side.
Three qualifications. These are nested subsets of the same alignment, so they are a sensitivity
check and not a replication. The tight tier's K is poorly determined on 5 + 5 branches, so its
value should be read as "still above 1", not as a point estimate. And the tiers are not monotone in
divergence (1.614 at −13.7%, 1.461 at −36.7%), which is itself a reminder that the magnitudes here
are not interpretable — only the sign is. What the tiers establish is the negative: **reducing
saturation does not remove the PF00905 carrier difference**, which is the claim the full-set result
needed and did not have.

**The assembly confound, tested directly.** Panel F shows that across all viral SBL loci the
integrated ones sit on longer, better-assembled contigs. That is a real difference and a real
candidate explanation, because a poorly assembled contig can carry frameshifts and wrong gene
boundaries that read as nonsynonymous substitutions, inflating dN and so ω. If the free pool were
the worse-assembled one, its higher ω would follow from assembly rather than from biology.

To create a spurious result a confound has to do two things: act on the outcome, and differ between
the groups. Script 66 tests those separately, on the branch pools that carry the test rather than on
all loci.

*It does not differ between the pools.* On the 9 integrated and 29 free tips of this set, contig
length is 92.8 kb against 56.2 kb at the median with Mann–Whitney p = 0.89, ORF count 102 against 71
with p = 0.97, and CheckV High/Complete 1 of 9 (11%) against 7 of 29 (24%) with Fisher p = 0.65.
Panel F's difference does not transfer to these 38 nr85 representatives. On the one metric with a
nominal gap — CheckV quality — the **free** pool is the better-assembled one, which is the wrong
direction to explain a higher free ω.

*It does act on the outcome, so the test is not vacuous.* Within this set, contig length predicts a
tip's terminal branch length under the same MG94 fit RELAX used: Spearman ρ = −0.422, p = 0.003,
with the same sign inside each pool separately (−0.58 integrated, −0.34 free). Sequences on shorter
contigs do carry longer terminal branches, exactly as the assembly-error mechanism predicts. The
other two sets show no such relationship (PF13354 ρ = −0.18, p = 0.43; PF00144 ρ = +0.03, p = 0.80),
so this is the one set where the mechanism is demonstrably live — which is also the set whose result
needs defending.

*And adjusting for it does not move the estimate.* Regressing terminal branch length on pool
membership gives an integrated-versus-free coefficient of +0.0858 (p = 0.28); adding log₁₀ contig
length as a covariate gives +0.0854 (p = 0.26). The estimate shifts by **0.005 of its own standard
error**. Contig length is a strong predictor in that model (p = 0.028) and still leaves the pool
contrast exactly where it was. A confounder that acts on the outcome but leaves the comparison
unmoved is not confounding this comparison. The pools' terminal branch lengths do not differ to
begin with (0.435 against 0.469, Mann–Whitney p = 0.45).

Three limits on that, stated rather than buried. Terminal branch length is a proxy for the
mechanism, not ω itself — RELAX reports ω per branch set, so a per-branch ω cannot be recovered
from its output, and the proxy is chosen because assembly error adds substitutions and so lengthens
branches. The pools contain internal branches with no contig of their own, so the mechanism and
adjustment tests cover terminal branches only (9 of the 10 integrated branches, 29 of the 39 free).
And with 9 integrated tips the balance tests have little power, so "no significant difference" is
not "no difference" — the adjustment result, which does not depend on the balance tests passing, is
the one carrying the argument.

So of the reasons to hold this claim loosely, the assembly confound is answered and what remains is
narrower: it is a single test, and its direction runs opposite to Bobay, Touchon and Rocha (2014
PNAS), who found prophage genes under *higher* dN/dS — a reviewer who knows that paper will come
straight here, and should be met with the test above rather than with a hedge. The Contrast-FEL
result below is the only check that does not depend on the same optimisation, and it is a
near-empty negative, so it constrains the interpretation without corroborating the K.

*The tail-fusion set points the same way as the PBP set but does not reach significance.* K = 0.856,
p = 0.074, with the integrated pool's omega at 0.021 against 0.112 for the free pool. The direction
is "integrated more constrained", as in PF00905, but the integrated pool is only five branches, so
neither the K nor the omega carries much information. No shallow tier exists for this set, for the
reason given above.

**Where the sites that change sit: Contrast-FEL.** The same two branch pools were handed to
Contrast-FEL, which tests site by site whether dN differs between them, and every site was then
placed by its distance to the catalytic serine in the set's own structure, exactly as in the
published architecture analysis (< 10 Å = pocket, ≥ 10 Å = scaffold).

For PF13354 the answer is a clean negative: of 249 scored sites, 27 of them within 10 Å of the
serine, **not one site reaches q < 0.2 in either zone**. There is no site anywhere in the domain
whose dN differs between prophage-borne and free-particle lineages. Taken with the K result above,
the two strata of the hydrolytic set are not under measurably different selection at any scale we
can resolve — not gene-wide, not at the active site, not on the scaffold.

The shallow-tier version of that run — a genuine saturation control for this set, pruning 24 to 19
bacterial, 11 to 10 integrated and 6 to 4 free branches — scores the same 249 sites and also
returns **zero** differing sites. The negative therefore holds on the less saturated tree as well,
which is the one place in these analyses where the shallow tier does what it was built to do.

For PF00905 — the one set where RELAX did find a stratum difference — the answer is nearly as empty,
and it is informative that it is. Of 243 scored sites, 26 of them within 10 Å of the serine, exactly
**one** site reaches q < 0.2, and that site is 19.8 Å from the nucleophile, out on the scaffold. Not
one pocket site differs between the strata (0 of 26 near against 1 of 217 far, Fisher p = 1). So
whatever makes the endogenised PBP branches more constrained gene-wide, it is not a difference in
how the catalytic pocket is maintained: both strata hold the active site equally still, and the
intensification shows up as a diffuse property of the whole coding sequence rather than as a handful
of sites one could point at. A reviewer asking whether prophage-borne copies are being repurposed at
the active site gets a clear no.

The tail-fusion set is the only one of the three with more than a token number of differing sites,
and it places them the same way. Of 310 scored sites, 21 within 10 Å of the serine, **five** reach
q < 0.2 — and all five are on the scaffold, none in the pocket. None survives q < 0.05. Their median
distance from the nucleophile is 14.7 Å against 19.5 Å for the sites that do not differ, which leans
toward the pocket without reaching significance (Mann–Whitney p = 0.115), so the most that can be
said is that the differing sites are not uniformly scattered.

| set | sites scored | pocket (< 10 Å) | q < 0.2, pocket | q < 0.2, scaffold | Fisher p |
|---|---|---|---|---|---|
| PF13354 Predicted β-lactamase | 249 | 27 | 0 | 0 | 1 |
| PF00905 Multidomain PBP | 243 | 26 | 0 | 1 (19.8 Å) | 1 |
| PF00905, broad saturation tier § | 243 | 26 | 0 | 4 (median 12.8 Å) | 1 |
| PF00905, tight saturation tier § | 243 | 26 | 0 | 0 | 1 |
| PF00144 Tail-protein fusion | 310 | 21 | 0 | 5 (median 14.7 Å) | 1 |

The two saturation tiers were put through the same test, and they return the same answer: **no
pocket site differs in either**, on the same 243 scored sites and the same 26 pocket sites. The
broad tier finds four differing scaffold sites where the full set found one, which is the direction
a less saturated alignment should go — fewer superimposed substitutions means more sites where a
real difference is still visible — and the tight tier, down to five branches a side, finds none at
all, which is what that little data buys. One number in the broad tier leans the other way and is
worth stating: its four differing sites sit a median 12.8 Å from the nucleophile against 18.8 Å for
the rest, nominally closer (Mann–Whitney p = 0.044, uncorrected, on four sites). None of the four is
inside the pocket, and this is one test among the many in this table, so it is a thing to note
rather than a finding. The tiers' rows are nested subsets of the PF00905 set, so they are not added
to the pocket-site total below.

**Across the three sets together: 74 pocket sites scored, and not one of them differs between the
prophage-borne and the free-particle branches.** All six differing sites in the three full sets sit
on the scaffold, as do all four the broad saturation tier adds. This is the cleanest statement the
carrier analysis produces, and it is worth more
than its three individual rows: whatever else separates the two strata, neither of them is
remodelling the catalytic site relative to the other. The active site is held equally still on both
kinds of carrier, which is what one would expect of a domain whose constraint comes from what it
does rather than from how its host replicates — and it is the same conclusion the ω table reaches
from the other direction.

The one caution is power. Six significant sites out of 802 is a thin basis for a Fisher test, and
with 74 pocket sites the analysis could not have detected a small pocket-specific effect even if one
existed. The claim this supports is "no detectable pocket difference", not "no pocket difference".

### The answer to the question that was asked

The question was whether the ω < 1 of Fig. 3C holds inside both strata or is carried by the
integrated lineages alone. It holds inside both, in all three architecture sets, and not marginally:
the largest stratum-level ω anywhere in the table is 0.160, an order of magnitude below neutrality.
Nothing in the published selection result depends on how the carrier replicates.

The second question — whether the two strata differ from each other — has a more interesting answer
than "no". They do not differ in the hydrolytic set, by any test we ran. They differ clearly in the
multidomain PBP set, where the integrated branches are under *stronger* purifying selection than the
free-particle branches (K = 1.306, q = 1.9e-3; ω 0.085 against 0.160), with the tail-fusion set
leaning the same way without reaching significance. So wherever a carrier effect exists at all, it
makes the endogenised copies *more* constrained, not less. That is the opposite of what a reviewer
asking this question is usually testing for — the worry that the signal comes from prophage genes
coasting under the host's selection — and it should be stated in those terms.

That second claim has since been pushed against the three things that could have manufactured it,
and it survived all three. Clonality is removed by construction and was verified tip by tip.
Assembly quality, the confound panel F declares, does not differ between the pools and moves the
contrast by 0.005 of a standard error when adjusted for. Saturation, tested on two tiers that prune
the viral contrast rather than the outgroup, gives K = 1.614 and K = 1.461 — both above the full
set's 1.306, so cutting divergence strengthens the signal instead of dissolving it. What remains is
not a confound but a sample size: ten integrated branches, one test, in a direction the prophage
literature does not predict. That is the honest limit on how hard the claim can be pushed, and it
is narrower than the panel-F caveat on its own suggested.

Wherever that difference comes from, it is not the active site. Across all three sets, none of the
74 scored pocket sites differs between the strata, and all six differing sites lie on the scaffold.
Both saturation tiers repeat that negative on the set where it matters most: zero pocket sites in
each, on the same 26 the full PF00905 set scores. Neither kind of carrier is reshaping the catalytic
machinery relative to the other.

---

## 2. Export signals, and whether the usage classes are circular

### The numbers

Over nr85 representatives, with the broad export definition (lipoprotein, secreted SPI, signal
anchor or membrane TM) and the narrow one (a cleaved signal peptide):

| usage class | n | any export signal | cleaved SP | BH q vs the pooled rest |
|---|---|---|---|---|
| Predicted β-lactamase | 26 | 96.2% | 76.9% | 1.4e-05 |
| Tail-protein fusion | 31 | 25.8% | **0%** | 9.1e-04 |
| SLH/lysin-domain fusion | 7 | 57.1% | 42.9% | n.s. |
| Multidomain PBP | 153 | 92.8% | 6.5% | 4.3e-28 |
| Single-domain SBL | 413 | 42.9% | 30.0% | 1.2e-20 |
| Other / sensor | 20 | 55.0% | 40.0% | n.s. |

The multidomain PBPs are the instructive row: almost all of them carry a signal, but hardly any of
it is cleaved (85 signal anchors and 47 transmembrane helices against 10 cleaved peptides). That is
the real topology of a penicillin-binding protein, and it is why the broad and the narrow definition
have to be reported side by side rather than one of them alone.

### The 655 lineages

Usage class: single-domain SBL 417 (63.7%), multidomain PBP 154 (23.5%), tail-protein fusion 31
(4.7%), predicted β-lactamase 26 (4.0%), other/sensor 20 (3.1%), SLH/lysin fusion 7 (1.1%).

Fold call: PBP transpeptidase 204 (31.1%), family VIII esterase 180 (27.5%), DD-peptidase R61 145
(22.1%), class A β-lactamase 62 (9.5%), class C β-lactamase 49 (7.5%), D-aminopeptidase 6, low
confidence 9.

Resistance evidence: 625 of 655 (95.4%) have no support of any kind.

**On "17.7% take a β-lactamase fold".** Four rules give four numbers and they must not be mixed:
111/655 = 16.9% by the cluster representative's own fold call (the rule to quote, because every
other lineage-level statement in the paper is made on representatives); 116/655 = 17.7% if a cluster
counts when *any* of its members takes the fold; 105/655 by a majority of members; 369/3,208 = 11.5%
at the level of sequences.

### The circularity check

Both the usage class and the export call read the same protein sequence, so a correlation between
them proves nothing on its own. The neighbouring ORFs are an independent channel: they are other
genes, annotated by the regexes of `04_validate_architecture_classes_2026.py`.

*The class-level check.* Tail-protein fusions sit next to virion-structure genes in 80.6% of cases
against 16.1% for the pooled rest (OR 21.7, q = 6.1e-13); multidomain PBPs in 1.3% against 24.8%
(OR 0.04, q = 6.1e-13); predicted β-lactamases in 50.0% against 17.9% (OR 4.58, q = 1.8e-3);
single-domain SBLs in 18.8% against 20.0%, which is the background (p = 0.76).

*The decisive check.* Inside the single-domain class the co-domain channel is silent — there is no
fusion partner to read — so any remaining signal has to come from the two independent channels. Of
the single-domain loci with an export signal, 9.7% have virion-structure neighbours; of those
without, 25.6% do (OR 0.31, Fisher p = 3.6e-5). A Cochran–Mantel–Haenszel test stratified by usage
class gives OR 0.349, p = 3.6e-5, with the lysis channel agreeing (OR 0.542, p = 0.031) and the
replication/recombination channel flat, as it should be.

The direction is the one the hypothesis predicts: a protein with an export signal is on its way out
of the cell and is not a particle component, so it does not sit beside particle genes.

**Conclusion.** The functional differentiation between the usage classes is supported by a channel
that does not read the protein at all. It is not an artefact of a single annotation pass.

---

## 3. The PF00144 domains carried by giant viruses

### The cohort

202 of the 1,822 main-text PF00144 loci (11.1%) sit on Nucleocytoviricota contigs: 94 mmseqs85
lineages, 199 UViGs, 88 nr85 representatives, all 202 passing the viral-evidence QC. 197 of the 202
are Megaviricetes, 2 Pokkesviricetes, 3 unassigned. Across all SBL families the giant-virus cohort
is 203 loci in 95 lineages — the one extra is a PF00905 locus.

Habitat is overwhelmingly freshwater: 129 of 202 are lake metagenomes, 170 aquatic in total, 24
terrestrial. IMG/VR assigns **no host prediction to any of the 202**, which is expected: its host
calls are built for prokaryote-infecting viruses.

### How they sit on the tree

The 88 giant-virus tips of the PF00144 primary tree fall in **45 maximal all-NCLDV clades, 30 of
them single tips**. They are not monophyletic.

Two checks keep that from being an artefact.

*Unresolved backbone.* Collapsing every branch with SH-aLRT < 80 or UFBoot < 95 — the support
thresholds Section 4.1 uses — leaves 55 maximal clades, not fewer. The scatter is not an artefact of
over-resolution.

*Random scatter.* Shuffling the NCLDV labels among the 387 viral tips, 1,000 replicates, gives a
null of 83 maximal clades (2.5–97.5 percentile 79–87). The observed 45 is far below it
(p = 0.001). The giant-virus tips are therefore **clustered relative to chance while still falling
in many separate lineages** — not one capture and not continual independent pickup. How many
acquisitions that actually implies is the next subsection, because 45 is not the answer to it.

### How many acquisitions, with bounds

"45 maximal clades" is routinely read as "45 independent acquisitions", and it is not that. Forty-five
is what you get when every carrier change on the tree is counted as a transfer *into* the giant-virus
pool and none is allowed out of it. Allow transfers out — a copy passing from a giant virus to a
phage — and the same topology is compatible with far fewer acquisitions, bought by postulating more
events of the other kind. The honest output is a pair of bounds plus the price of each, and script 71
computes both exactly rather than estimating them.

The character is the carrier of each gene copy mapped on the gene tree: a change along an edge is a
transfer between carrier classes, and an acquisition is an edge whose parent is not a giant virus and
whose child is. One dynamic program returns, for a given cost of an out-transfer, the minimum total
cost and — among the reconstructions achieving it — the smallest and largest number of acquisition
edges. Fitch parsimony alone cannot do this; it gives the cost, not the range of acquisition counts
that share it. The program reproduces 45 exactly when out-transfers are forbidden, which is the
check that it is counting the same thing script 62 counted.

The out-transfer and total-event columns are both taken at the fewest-acquisitions end of each row,
so that the three columns describe one reconstruction rather than a mixture:

| cost of an out-transfer, relative to an in-transfer | acquisitions | out-transfers | total events |
|---|---|---|---|
| 0.01–0.05 | 1 | 154 | 155 |
| 0.1 | 3 | 131 | 134 |
| 0.15 | 10 | 72 | 82 |
| 0.2 | 12 | 60 | 72 |
| 0.3–0.5 | 19–23 | 28 | 47 |
| **1.0 (equal cost)** | **28–36** | **12** | **40** |
| 2.0 | 36–42 | 4 | 40 |
| 3.0 | 42–45 | 1 | 43 |
| ≥ 5.0 (out-transfer effectively forbidden) | 45 | 0 | 45 |

**The answer does not need the cost ratio at all.** Count events and nothing else, and the
fewest-events reconstruction of this tree uses **28 to 36 acquisitions** and, correspondingly, 12
down to 4 transfers out — 40 events in total either way. Every story with fewer acquisitions needs
*more* total events, monotonically:
19 acquisitions costs 47 events, 12 costs 72, and a single ancient capture followed by divergence
costs **155 events against 40** — one acquisition and 154 separate escapes from giant viruses into
phage. So "a few acquisitions and then diversification" is not a cheaper explanation of this
topology; it is a far more expensive one, and it is excluded on event count without any appeal to
what a transfer in either direction ought to cost.

If one does want the cost ratio, it runs against the single-capture story too. An in-transfer is a
giant virus of a bacterivorous protist picking up a bacterial gene, which is the best-documented
route of gene flow in this group. An out-transfer is the gene leaving a eukaryote-infecting virus for
a bacteriophage, which first requires it to get into a bacterium. The single-capture story needs
out-transfers to be 20 to 100 times *easier* than in-transfers, which is backwards.

Four robustness passes bracket the interval rather than narrowing it, and the one that matters most
pushes the count up, not down:

| pass | tips | total changes | acquisitions |
|---|---|---|---|
| ASR tree, carrier call strict | 1,916 | 40 | 28–36 |
| 29 unassigned viral tips treated as ambiguous | 1,916 | 35 | 27–31 |
| viral-only subtree, bacterial tips dropped | 416 | 39 | 23–34 |
| support-collapsed tree (SH-aLRT ≥ 80 and UFBoot ≥ 95) | 1,916 | 49 | **31–44** |
| root left free *(sensitivity)* | 1,916 | 40 | 28–36 |

Restricting to branches the primary tree supports gives **31 to 44**, the highest of the four — the
same direction as the 55 collapsed maximal clades reported above, and for the same reason: trusting
less of the backbone makes the giant-virus groups look more separate, not less. The root was fixed
to the non-giant-virus state because a tree of 1,500 bacterial and 416 viral tips has a bacterial
root; leaving it free changes nothing (last row), which disposes of that as an objection.

**So: between 23 and 45 acquisitions across every pass, 28 to 36 on the fewest-events reconstruction
of the full tree, and 31 to 44 if only supported branches are trusted.** Two limits belong with that.
Parsimony on a saturated alignment undercounts changes, and these trees are saturated at third
positions throughout, so the true count sits at or above the parsimony figure — which is the end of
the interval nearer 45, not nearer 1. And a bound on a tree is a bound on that tree: no
reconciliation against a host phylogeny was attempted, so these are counts of events on the gene
tree and carry no dates.

### Against the phage-carried PF00144 pool

nr85 representatives, 88 against 299, two-sided Fisher, BH over nine tests:

| criterion | giant virus | phage | OR | q |
|---|---|---|---|---|
| single SBL domain, no co-domain | 97.7% | 86.6% | 6.62 | 6.2e-03 |
| fused to any co-domain | 2.3% | 13.0% | 0.155 | 6.2e-03 |
| fused to a virion-structure domain | **0%** | 7.4% | 0 | — |
| cleaved signal peptide | 4.5% | 35.8% | 0.086 | **3.8e-09** |
| any export / membrane signal | 25.0% | 42.8% | 0.45 | 6.2e-03 |
| cytoplasmic globular | 75.0% | 56.5% | — | — |
| SXXK nucleophile motif | 92.0% | 95.3% | 0.57 | 0.36 (n.s.) |
| second catalytic motif | 50.0% | 61.2% | 0.64 | 0.12 (n.s.) |
| catalytically competent | 48.9% | 58.9% | — | 0.17 (n.s.) |
| class A or C β-lactamase fold | 12.5% | 12.7% | — | n.s. |

Fold calls over all 202 loci: family VIII esterase 122, DD-peptidase R61 41, class C β-lactamase 26,
low-confidence model 13, **class A β-lactamase 0**. Mean pLDDT 85.4. Resistance evidence: 202 of 202
have none.

### Loss of the nucleophile, and fusion

The task of ordering "nucleophile loss" against "fusion" inside this branch has no answer, because
**fusion essentially does not happen here**: 2 of 88 representatives carry any co-domain and none
carries a virion-structure one. Nucleophile loss does happen, at a rate indistinguishable from the
phage pool (7 of 88 representatives, 8.0%, against 4.7%, n.s.), and it is **sporadic rather than
clade-specific**: the 7 representatives sit in 5 separate maximal clades, and 6 of the 7 take the
family VIII esterase fold.

### Divergence from the bacterial domains

Median patristic distance from a viral tip to the nearest bacterial tip of the same tree: 3.291 for
giant virus, 2.622 for phage (Mann–Whitney p = 7.6e-07). The root-to-tip path is the control for
rate and is indistinguishable (3.678 against 3.693, p = 0.82). The giant-virus copies are therefore
genuinely further from any sampled bacterial relative, not simply faster-evolving. These trees carry
no clock and the family root is unresolved (Section 4.2), so this is a statement about accumulated
change, not a date.

### What it means

Nucleocytoviricota infect eukaryotes. Eukaryotes have no peptidoglycan. **The giant-virus copies
therefore cannot be doing cell-wall chemistry** — which removes the single most important
alternative explanation that applies on the phage side, where SBL domains are fused to tail proteins
and to SLH and lysin domains that act on the bacterial envelope.

With that excluded, every remaining line of evidence points the same way: the domain is carried as a
**bare, cytoplasmic, catalytically intact, esterase-folded single domain**. It is not fused to
anything, it is not exported, it keeps its nucleophile as often as the phage copies do, and its most
common fold is a carboxylesterase rather than a transpeptidase. The strongest check is the subset
that looks most like a real β-lactamase: the 11 representatives with a class C lactamase fold are
all single-domain, all catalytically intact, 9 of 11 with no export signal and **0 of 11 with a
cleaved signal peptide**. Even the most lactamase-like giant-virus copies are cytoplasmic, so none
of them can be a periplasmic β-lactamase.

The reading is that the same fold has been co-opted along two different routes. Phages use it as a
**structural and envelope-acting part**: fused into the tail, exported, next to virion genes.
Giant viruses use it as a **cytoplasmic metabolic enzyme** — the giant-virus equivalent of an
auxiliary metabolic gene — carried alone and kept catalytic.

This is one of the few places in the dataset where the direction of functional re-use can be
discriminated rather than guessed, and it deserves a paragraph of its own.

### The selection test of that claim

*`FigS_NCLDV_Selection`, panel B. The cohort and criterion panels are on the first plate,
`FigS_NCLDV_PF00144`. The two were split on a content seam — what the cohort is, against how it is
evolving — once the combined plate reached 246 mm, which is at the top of the range this paper's
supplementary figures already use. Nothing forces the split; it is one line in script 12 to undo.*

Everything above is composition: who is fused to what, who carries a signal peptide, who keeps the
nucleophile. It says the giant-virus copies *look* intact. Whether they are being *maintained*
intact is a different question, and it is the one a reviewer will ask, because a gene can keep its
motifs for a long time after selection has stopped watching them. RELAX answers it directly.

The contrast is the giant-virus terminal branches against the phage terminal branches of the same
single-domain PF00144 class, on one tree, with the bacterial domains left as a third pool. Only
terminal branches are tagged. That matters: the giant-virus copies do not form a clade — they sit in
45 separate maximal groups, 30 of them single tips — so there is no internal branch that can
honestly be called giant-virus, and tagging one would assign ancestral branches to a carrier that
may not have held the gene. The clade-rule version of the same test is kept as a sensitivity only.

| contrast | K | LRT | p | q | ω Test | ω Reference | branches |
|---|---|---|---|---|---|---|---|
| **giant virus vs phage, terminal branches** | **1.389** | 14.17 | **1.7e-4** | **5.0e-4** | **0.102** | 0.322 | 45 / 30 |
| **giant virus vs bacterial, terminal branches** | **1.374** | 18.89 | **1.4e-5** | **1.4e-5** | **0.109** | 0.370 | 45 / 15 |
| phage vs bacterial, terminal branches *(control)* | 0.874 | 0.85 | 0.356 | 0.356 | 0.333 | 0.396 | 30 / 15 |
| giant virus vs phage, clade rule *(sensitivity)* | 1.328 | 5.11 | 0.024 | 0.036 | 0.115 | 0.324 | 90 tips |
| giant virus vs bacterial, clade rule *(sensitivity)* | **1.353** | 24.26 | **8.4e-7** | **1.7e-6** | **0.117** | 0.377 | 90 tips |
| giant virus vs phage, shallow set † | 1.000 | −0.07 | 1.000 | 1.000 | 0.312 | 0.158 | 13 / 14 |

† flat likelihood, K not interpretable — 27 tips is too little data for this fit.

**The tagging rule is not what produces the result.** The clade-rule version of the set — the one
that tags the 45 maximal all-giant-virus clades including their internal branches, 90 tips in all —
was run as a declared sensitivity and agrees: K = 1.328 against 1.389, ω 0.115 against 0.102, the
same direction, p = 0.024. It is the weaker test of the two, which is what the tagging argument
predicts: assigning an internal branch to a carrier that may not have held the gene mixes
phage-borne history into the giant-virus pool and dilutes the contrast. So the primary set is the
tip-only one on the reasoning given above, and the clade-rule run is the check that the choice of
rule is not doing the work. HyPhy restarted the fit three times on its own convergence check in
that run, which is why it is reported as a sensitivity and not as a second independent result.

The vs-bacterial contrast was run under both rules too, and there the agreement is closer and the
fit cleaner: K = 1.353 under the clade rule against 1.374 under the tip-only rule, a difference of
1.5%, with ω 0.117 against 0.109 and the same intensified verdict. That fit needed no restart at
all — HyPhy's convergence check fired zero times, against three in the clade-rule vs-phage run — and
its likelihood ratio is the largest in the table (LRT 24.26, p = 8.4e-7). It is worth saying why the
two sensitivity runs behave so differently, because it is not noise: the vs-phage contrast puts the
giant-virus branches against the group whose history the clade rule mixes into them, so a wrongly
assigned internal branch moves sequence from one side of that comparison to the other and the
contrast degrades twice over. The vs-bacterial contrast puts them against a third group that the
tagging change does not touch, so the same mis-assignment only adds noise to one side. That the
vs-bacterial answer barely moves under a rule change that visibly hurts the vs-phage one is
therefore the expected pattern if the tagging argument is right, and it is the stronger of the two
checks.

The second and third rows are what make the first hard to explain away. Against the **bacterial**
domains of the same tree the answer is the same and slightly stronger: K = 1.374, p = 1.4e-5, with
ω 0.109 against 0.370. The third row is the control that completes the triangle: **the phage copies
are not distinguishable from the bacterial background at all** (K = 0.874, p = 0.36, ω 0.333 against
0.396).

All three pools are terminal branches of one tree, so the three tests are mutually comparable, and
together they put the three cohorts in a definite order: ω ≈ 0.10 for giant virus, ≈ 0.33 for phage,
≈ 0.40 for bacterial, with the giant-virus gap significant against both of the others and the
phage–bacterial gap not significant at all. The giant-virus copies are the single outlier. Whatever
holds them still is not a property of viruses in general — the phage copies sit on the same tree at
the bacterial rate — and it is not inherited from the bacterial source, which is looser still.

Put plainly: phage carry this domain at roughly the rate their bacterial donors do; giant viruses
hold it about three times tighter. That difference is the answer to the question the section was
built around.

**K = 1.389: selection on the giant-virus copies is intensified, not relaxed, relative to the phage
copies of the same domain class**, and their gene-wide ω is three times lower (0.102 against 0.322).
This is the strongest single statement in the section. The giant-virus PF00144 domains are not
decaying passengers that happen to retain a serine; they are under measurably tighter purifying
constraint than the phage copies, which are themselves under purifying selection. A gene being
carried along would give K < 1 and an ω drifting up toward the phage value or past it. It gives the
opposite, with a likelihood-ratio test that is not marginal.

Read with the composition result, the two lines of evidence reinforce each other rather than repeat
each other. Composition says the domain is carried bare, cytoplasmic and catalytically intact.
Selection says that state is being actively held. Together they say the giant viruses are not
merely *carrying* a β-lactamase-fold domain, they are *using* one — and since their hosts have no
peptidoglycan, using it for something other than cell-wall chemistry.

The ceiling on the claim is that the two pools are terminal branches of different length
distributions on a deeply saturated tree (178 branches, 132.2 substitutions per site in total, which
is the longest tree in any of these analyses), so the ω magnitudes are not quantitative. The
direction and the LRT are what carry the argument.

**Where those differences sit: Contrast-FEL on all three pairs.** The same three terminal-branch
contrasts, now site by site. Each run scores 307 sites, 21 of them within 10 Å of the catalytic
serine.

| contrast | sites differing at q < 0.2 | in pocket | on scaffold | Fisher OR | p | median distance, differing vs rest | MW p |
|---|---|---|---|---|---|---|---|
| giant virus vs phage | 12 | 1 of 21 | 11 of 286 | 1.25 | 0.58 | 18.2 Å vs 19.4 Å | 0.66 |
| giant virus vs bacterial | 8 | **0 of 21** | 8 of 286 | 0 | 1 | **22.2 Å vs 19.2 Å** | **0.037** |
| phage vs bacterial *(control)* | 5 | 1 of 21 | 4 of 286 | 3.5 | 0.30 | 21.8 Å vs 19.3 Å | 0.40 |
| giant virus vs phage, clade rule *(sensitivity)* | 12 | 2 of 21 | 10 of 286 | 2.89 | 0.19 | 20.1 Å vs 19.3 Å | 0.92 |
| giant virus vs bacterial, clade rule *(sensitivity)* | 11 | **0 of 21** | 11 of 286 | 0 | 1 | **21.6 Å vs 19.2 Å** | **0.048** |

Two things to read off it.

*The number of differing sites tracks the RELAX result.* Twelve sites separate giant virus from
phage, eight separate giant virus from bacterial, five separate phage from bacterial. The
phage–bacterial pair is the least differentiated at the site level just as it was indistinguishable
gene-wide, which is the internal consistency one wants from two tests of different kinds on the same
partition.

*The catalytic pocket is the part that does not differ.* Against the bacterial domains, **none** of
the eight differing sites falls within 10 Å of the serine, and the differing sites sit a median
22.2 Å out against 19.2 Å for the rest — significantly further (Mann–Whitney p = 0.037). Where the
giant-virus copies have diverged from their bacterial relatives, they have diverged *away from* the
active site. The giant-virus and phage copies differ from each other more evenly, with one pocket
site among twelve, which is the same rate as the scaffold (4.8% against 3.9%) and no spatial trend
(p = 0.66).

The clade-rule sensitivity run is the least clean row in the table and should be read as it stands.
It finds the same twelve differing sites' worth of signal but places two of them in the pocket
rather than one, which is 9.5% of pocket sites against 3.5% of scaffold sites — an odds ratio of
2.89 that does not come near significance (p = 0.19) on a 2-versus-10 split, and that sits beside a
median-distance test showing no trend whatever (p = 0.92). So the sensitivity run does not reproduce
the pocket-avoidance as tidily as the primary one, and the honest summary is that the giant
virus-versus-phage comparison is uninformative about the pocket under either tagging rule — one or
two sites out of twenty-one is not a measurement. The claim that rests on pocket avoidance is the
giant virus-versus-*bacterial* row, where the count is zero of twenty-one and the distance test
points the same way. That row was initially run under the tip-only rule only, which left the one
surviving pocket claim as the one with no tagging-rule check behind it. It has one now, and it
passes on both halves. RELAX agrees closely (K = 1.353 against 1.374; see the selection table
above), and Contrast-FEL reproduces the pocket result rather than merely pointing the same way:
**zero of 21 pocket sites differ** under the clade rule, exactly as under the tip-only rule, with
the differing sites a median 21.6 Å from the nucleophile against 19.2 Å for the rest
(Mann–Whitney p = 0.048, against 22.2 Å / 19.2 Å and p = 0.037). The clade rule finds eleven
differing sites where the tip-only rule found eight, and all eleven are on the scaffold; at the
strict threshold it finds three against one, again none in the pocket.

So the two tagging rules disagree where the signal was never there — the vs-phage pocket comparison,
one site against two, neither significant — and agree where it was. That is the pattern a real
spatial constraint produces and a tagging artefact does not: an artefact of how branches were
assigned would have to move the vs-bacterial count off zero under a rule change that reassigns 45
internal branches, and it does not move it at all.

Honesty about that p = 0.037: it is one Mann–Whitney among the three primary tests in the table, and
across the three it would not survive a Benjamini–Hochberg correction (adjusted p ≈ 0.11). The
clade-rule p = 0.048 does not change that and should not be counted as a fourth test — it is the
same hypothesis measured a second way on the same alignment, so it belongs in the sensitivity column
and not in the correction family. For anyone who would pool all five Mann–Whitneys in the table
anyway, both land at adjusted p ≈ 0.12, which is the same verdict: suggestive, not established on
its own. We do not lean on it alone. It matters because it points the same way as evidence
collected independently — the retained
catalytic serine, the retained SxxK/SDN/KTG motifs, the bare cytoplasmic architecture — and because
the direction is the informative one. A domain being repurposed as a non-catalytic scaffold would
show the opposite: divergence concentrated at the pocket, where the constraint had been lifted.

So the two cohorts do differ site by site, unlike the carrier strata where nothing differed at all,
and that is what one should expect of copies doing different jobs in different cells. But the
differences avoid the catalytic site rather than centring on it. The reading is "the same enzyme in
a different context", not "the same scaffold with a repurposed active site" — which is what the
composition result already pointed to, now with the site-level test agreeing rather than merely
failing to disagree.

### What the host already had

Everything above compares the giant-virus copies with other viral and bacterial copies. It does not
say what the host cell was doing before the virus arrived, and that is the question that decides how
the co-option should be described. If the host genome encodes no β-lactamase-fold protein, the virus
is supplying a capability the cell did not have. If the host encodes a dozen, the virus is adding to
a pool that already exists, and the claim has to become a narrower one about which kind it is adding.

Two different things have to be established to tell those apart, and presence alone establishes
neither. The first is whether the fold is there at all. The second is where the viral copy came
from — because a host that already has the fold does not make the viral copy redundant if the viral
copy came from somewhere else and is built differently. Script 69 does both.

**The fold is there, and in most of the relevant hosts.** Searching 16 reference proteomes
(300,571 proteins) with the official PF00144 model at Pfam's own gathering threshold:

| host lineage | organism | proteins | BUSCO complete | PF00144 hits |
|---|---|---|---|---|
| Amoebozoa | *Acanthamoeba castellanii* — the canonical Mimiviridae host | 14,936 | 77.6% | **11** |
| Amoebozoa | *Dictyostelium discoideum* | 12,726 | 93.7% | 7 |
| Discoba | *Naegleria gruberi* | 15,631 | 79.6% | 7 |
| Haptista | *Emiliania huxleyi* | 35,617 | 56.1% | **25** |
| Stramenopiles | *Aureococcus anophagefferens* | 23,888 | — | 12 |
| Stramenopiles | *Cafeteria roenbergensis* — the CroV host | 8,532 | — | 5 |
| Stramenopiles | *Phaeodactylum tricornutum* | 10,737 | — | 1 |
| Alveolata | *Paramecium tetraurelia* / *Tetrahymena thermophila* | 39,349 / 26,878 | 98.8% / 98.2% | 3 / 3 |
| Chloroplastida | *Chlamydomonas reinhardtii* | 18,840 | 98.9% | 3 |
| Chloroplastida | *Ostreococcus tauri* | 7,811 | — | 2 |
| Chloroplastida | *Chlorella variabilis* — the chlorovirus host | 9,751 | 92.9% | **0** |
| Chloroplastida | *Micromonas pusilla* | 10,250 | 97.0% | **0** |
| Chloroplastida | *Arabidopsis thaliana* *(control)* | 39,144 | 100.0% | 2 |
| Fungi | *Saccharomyces cerevisiae* *(control)* | 6,067 | 99.6% | **0** |
| Metazoa | *Homo sapiens* *(positive control)* | 20,414 | 99.5% | 2 (LACTB, LACTBL1) |

The positive control matters more than it looks: human has exactly two PF00144 proteins, LACTB and
LACTBL1, and the search recovers both. A search that cannot find LACTB in a complete proteome could
not support an absence call anywhere, so the zeros above are reportable only because that control
passes. Completeness then decides how much each cell is worth, and it cuts the helpful way here: all
three zeros sit in proteomes that are 92.9% complete or better, so they are real absences rather than
gaps, while *Emiliania*'s 25 hits come out of a 56.1%-complete assembly and are therefore a floor,
not a count. *Acanthamoeba*'s 11, at 77.6%, are a floor too.

Read across lineages, the family is well represented in the amoebae (7 to 11 copies), the haptophyte
(25), the pelagophyte (12) and the CroV host (5), and thin or missing in the Chloroplastida, where
three of five genomes carry two or three copies and two carry none, as does baker's yeast. That
gradient matters because 197 of our 202 giant-virus carriers are Megaviricetes and 170 of 202 come
from aquatic environmental samples, which puts their likely hosts among the amoebae and the marine
protists rather than among the chlorophytes.

A census of all of UniProt says what those host copies are doing, which the proteome counts cannot:
19,540 eukaryotic PF00144 entries against 118,308 across all taxa, and among the 27 curated
(Swiss-Prot) eukaryotic entries the recognisable groups are LACTB in animals, a set of fungal
secondary-metabolite acyltransferases and esterases — lovastatin and monacolin tailoring enzymes,
polyglycine hydrolases — and four β-lactamase-like proteins in *Dictyostelium*. **None of the 27 is
a β-lactamase and none acts on a cell wall.** That is the expected answer for organisms with no
peptidoglycan, and it means the host's own copies and the virus's are plausibly doing the same
*kind* of thing: hydrolase or acyltransferase chemistry on small molecules, not envelope chemistry.

**But the viral copies are not the host's gene.** Every one of the 45 giant-virus domains in the
selection set scores closer to a bacterial PF00144 domain than to any of the 83 host hits — 45 of 45,
with a median bitscore advantage of 68.8 and no exceptions. The 30 phage domains do the same, 30 of
30, but far more emphatically: a median advantage of 235.0, and 53.2% identity to their best
bacterial hit against 26.9% to their best eukaryotic one. The giant-virus copies sit at 32.1% against
26.4%. So both pools are bacterial in origin, and the giant-virus pool is the one that has travelled
much further from any sampled bacterium — which is the same thing the patristic-distance result
above says, measured a different way, and it is what one expects of an older acquisition held under
constraint for a long time. The alternative reading, that the donor lineage simply is not sampled,
cannot be excluded and should be stated.

So the answer to "supplement or addition" is **both, at different levels, and the distinction is the
interesting part**. At the level of the fold the virus adds nothing new: its host already runs
β-lactamase-fold chemistry, often on a dozen genes. At the level of the gene it adds something the
host does not have — a bacterial-derived copy, not a eukaryotic one — and it carries it in a
different form. The host copies are embedded in larger proteins, carrying a mean of 390 amino
acids outside the matched domain (83 in the ciliates to 714 in the Chloroplastida), and 37 of the 83
carry an annotated signal peptide (45%). The giant-virus copies are 97.7% bare single domain and
21% export-signalled. The same chemistry arrives in the host cell twice over, from two directions,
built two ways.

**The tree agrees, and it also clears the contamination worry.** A pairwise score is one sequence
against one sequence, so it can be right about similarity and wrong about history. One joint tree of
all 145 domains — 45 giant virus, 30 phage, 15 bacterial, 55 host, over the 329 HMM match columns,
LG+F+R4, logL −79,780 — puts 43 of the 45 giant-virus tips with no eukaryote in their sister group
at all: 29 sister to another giant-virus tip, 6 to a phage tip, 6 to a mixture of the two, and 2
hanging off the root unplaced. Only two sit beside eukaryotes, and both do so at the edge of what
this alignment can resolve: `SEQ0031` next to an *Emiliania huxleyi* protein at **25.7% identity**
(SH-aLRT 89.0), and `SEQ0032` in a clade with that pair plus an *Aureococcus* protein and two
*Arabidopsis* ABC1-family proteins, at 25.7% identity to the nearest of them. Both are still closer
to a bacterium by score than to any of those eukaryotes (29.1% and 28.6%). So there is **no
well-supported case of exchange in either direction**: the reciprocal count is four eukaryotic tips
with an all-viral sister group, of which three are supported at SH-aLRT 56.1, 0.0 and 0.0, and the
fourth is the other half of the `SEQ0031` pair.

The contamination check is the cleaner result. *Acanthamoeba* is a bacterivore whose assembly is
77.6% complete, so its eleven hits could in principle be bacterial contigs. They are not: the host
sequences form eight maximal all-eukaryote clades covering 44 of 55 tips, and the clades are
coherent *across supergroups* rather than within single assemblies. The largest (16 tips, SH-aLRT
93.7) holds 8 *Acanthamoeba*, 3 *Dictyostelium*, 2 *Naegleria*, 2 *Cafeteria* and human LACTB
together — Amoebozoa, Discoba, Stramenopiles and Metazoa in one group — and a second (4 tips,
SH-aLRT 100) spans *Acanthamoeba*, *Dictyostelium*, *Paramecium* and *Tetrahymena*. A clade of
assembly contaminants does not contain a curated human Swiss-Prot protein. These are ancient
eukaryotic genes.

One caveat on the support column: IQ-TREE reports that the bootstrap analysis of this alignment did
not converge after 1,001 iterations, which is the expected behaviour for a family whose deep
relationships are unresolved and is consistent with Section 4.2. The UFBoot numbers above are
therefore the more optimistic of the two measures, and SH-aLRT is the one to read.

Four limits belong with this. The tree is one tree: no alternative-topology test was run against it,
and the two eukaryote-adjacent viral tips sit in a subclade supported at SH-aLRT 74 to 84, so they
are reported as unresolved rather than as evidence either way. The signal-peptide comparison is the
softest of the numbers here:
the host side is UniProt annotation, mostly computational (ECO:0000255), and the viral side is our
own prediction under a different tool, so the two columns are indicative and not interchangeable.
The host set is 16 proteomes chosen from what Megaviricetes are known or inferred to infect, not a
census of eukaryotes, and no host prediction exists for any of our 202 carriers — IMG/VR returns
none for them — so the host assignment is by viral taxonomy and ecosystem, not by evidence per locus.
And an absence is a statement about the search as much as about the genome; the BUSCO column is in
the table so that each zero can be weighed rather than counted.

### What the pocket can and cannot say about substrate

The question left over from all of the above is substrate. The selection and architecture work says
what these enzymes are *not* doing — every differing site avoids the pocket, under both tagging
rules — without saying what they *are* doing, and the structural route to that is pocket-residue
comparison against enzymes of known substrate. Script 36 built the material for it: 38 reference
structures in 11 anchor groups, a 30-column consensus pocket (≤ 10 Å from the catalytic serine OG in
at least half the references), every reference pair scored, and a best-group call for each of 387
viral domains. What it never did was ask whether the pocket call can be trusted, and that has to come
first: a classifier that cannot recover the substrate of a characterised enzyme cannot assign one to
an uncharacterised virus. Script 72 validates before it infers.

**The validation passes.** Leave-one-out nearest-neighbour over the 38 references, scored on which
bond the serine attacks rather than on the 11-way family label, recovers the right class for **32 of
33** — base rate 66.7%, p = 2.7e-5. Twenty-two of 22 amide-bond enzymes and 10 of 11 ester-bond
enzymes are placed correctly. So pocket comparison is not useless in principle, and the eleven-way
question is simply the wrong one to ask of it: anchor-group accuracy is 68.4%.

| similarity | level | scored | correct | accuracy | base rate | p |
|---|---|---|---|---|---|---|
| pocket lDDT | anchor group | 38 | 26 | 68.4% | 15.8% | 5.4e-13 |
| **pocket lDDT** | **substrate class** | **33** | **32** | **97.0%** | **66.7%** | **2.7e-5** |
| pocket identity | anchor group | 38 | 26 | 68.4% | 15.8% | 5.4e-13 |
| pocket identity | substrate class | 33 | 30 | 90.9% | 66.7% | 1.3e-3 |
| global lDDT | anchor group | 38 | 28 | **73.7%** | 15.8% | 3.3e-15 |
| global lDDT | substrate class | 33 | 31 | 93.9% | 66.7% | 2.3e-4 |
| global identity | anchor group | 38 | 26 | 68.4% | 15.8% | 5.4e-13 |
| **global identity** | **substrate class** | **33** | **32** | **97.0%** | **66.7%** | **2.7e-5** |

**And the validation is what sinks the analysis, for the first of three reasons.** Global identity
scores 97.0% as well — exactly the same 32 of 33 — and at the anchor-group level whole-structure lDDT
(73.7%) *beats* the pocket (68.4%). The pocket carries no substrate information that the rest of the
fold does not already carry. Whatever is being classified here is family relatedness, and calling it
pocket-residue substrate inference overstates what the comparison is doing: it is a nearest-relative
assignment with extra steps.

**Second, and this is the measurement that settles it, the accuracy does not transfer.** Two
classifiers that are each 97% accurate on the references — pocket lDDT and global identity — agree on
the substrate class of only **56 of 83** giant-virus domains (67%), and on the anchor group of only 34
(41%). Where two variants of a validated method part company on two thirds of the group calls, the
validation does not carry over, and this holds whatever one believes about similarity ranges.

The reason is the margin rather than a gap in absolute similarity. On the measure actually used, the
giant-virus domains are not far outside the reference range: their best-group pocket lDDT has a median
of 0.729 (IQR 0.684–0.778) against 0.832 for each reference's nearest same-group partner, and 17 of
the 59 genuine same-group reference pairs fall *below* the giant-virus median. What separates them is
that a reference sits decisively with its own group while a giant-virus domain does not: the median
margin to the runner-up group is **0.019**, so most of these calls are near-ties between families
whose substrates differ. A near-tie classified at 97% accuracy is still a near-tie.

**Third, the single largest destination is a group whose own substrate is unknown.** Of the 83, 19
are called to the structure-backed-function-unassigned set and 11 to eukaryotic LACTB, whose
substrate nobody has established — 30 of 83 pointing at an answer that does not exist yet.

Stacking the three gates leaves very little. Of 83 confident domains, 53 are called to a group of
known substrate; 46 of those have the pocket and global calls agreeing on the class; and **21** of
those clear a margin of 0.02. Those 21 split **17 amide to 4 ester**, and raising the margin bar is
what removes three quarters of the cohort rather than any shortfall in similarity.

**So the verdict is that this route does not support a substrate claim for the giant-virus copies,
and the leaning of the 21 that survive is reported as a direction rather than a result.** It points
the same way as everything else in this section — amide-bond chemistry rather than ester — but 21 of
83, at a similarity where the method is not validated, is not evidence, and the architecture and
selection results already say more about these proteins than a 25% subset of weak structural calls
can add.

One chemical limit stands independently of all the statistics, and would survive a better classifier.
Family VIII esterases share the catalytic apparatus of class C β-lactamases — a Ser-Lys-Tyr triad with
the nucleophile in an S-x-x-K motif, rather than the G-x-S-x-G of most bacterial esterases — and the
family splits on β-lactamase activity *internally*. PsEstA from *Paenibacillus* hydrolyses esters and
β-lactams both, including nitrocefin, cefotaxime and 7-aminocephalosporanic acid; metagenome-derived
members hydrolyse third- and fourth-generation cephalosporins; EstC acts on nitrocefin alone; and
EstB from *Burkholderia gladioli* — the type member this document's own anchor group is named
after — has **no** β-lactamase activity at all, which a 2022 structure attributes to a motif in the
R2 region beside the active site. Family VIII is accordingly classified into three types by β-lactam
activity, and which type a member belongs to is not read off the fold.

That is the limit, stated precisely: within a single esterase family sharing the fold and the
catalytic motif, some members cleave β-lactams and some cannot, and the difference sits in local
active-site detail below the resolution of anything compared here. A confident ester call on this fold
would therefore not exclude amide activity, and a confident amide call would not exclude ester
activity. Substrate here is a question for an assay, not for a comparison of coordinates — which is
why this was the weakest of the three analyses before it was run, and why running it properly was
still worth doing: the negative is now measured rather than assumed.

### Functional divergence, in the sense Gu's test means it

Contrast-FEL asked whether the giant-virus copies differ from their bacterial relatives *in dN/dS*,
site by site, and answered no in the pocket: none of the eight differing sites falls within 10 Å of
the nucleophile. A reviewer can reasonably reply that dN/dS is one dimension and that the signature
of a changed substrate need not appear in it — a site can hold its dN/dS and still have its
physicochemistry systematically swapped between two lineages. Gu's framework tests exactly that
second dimension, so it was run on the same alignment, the same tree and the same structural
partition.

What the framework tests is a *rearrangement of constraint* between two clusters, not function
itself, and it splits in two. **Type-I** (Gu 1999, MBE 16:1664) looks for sites constrained in one
cluster and free in the other: under its null state F0 a site's rate in the two clusters is one and
the same gamma draw, so per-site substitution counts are maximally correlated, while under F1 the
two rates are drawn independently; θ_I is the probability of F1. **Type-II** (Gu 2006, MBE 23:1937)
ignores rate and looks for sites conserved in *both* clusters but conserved on residues of different
physicochemical class, over the four classes KRH / DE / STNQCGP / AILMFWVY. Enzymologically, the
signature that would mean "changed substrate" is type-II sites **clustered around the pocket with
the catalytic residues untouched**; constraint rearrangement spread evenly over the distal scaffold
means fold stability, an interface or a protein interaction instead. So the result that matters is
not θ but where the high-posterior sites sit.

Run with DIVERGE 4.1, the authors' own Python reimplementation, built from source
(`scripts/local_analysis/73_gu_functional_divergence_2026.py`, mapped onto the structure by script
74).

**Why there is an occupancy ladder rather than one run.** DIVERGE deletes any alignment column
carrying a gap or an X in *any* loaded sequence. On the 90-sequence, 316-column giant-virus set that
leaves 57 columns — and **one** of the twenty-one pocket sites. Individually the giant-virus domains
are not especially gappy (186 to 309 of 316 columns occupied); it is the union of forty-five
different gap patterns that empties the alignment. A single run on the full cohort therefore cannot
address the pocket at all, and reporting its silence as a negative would be reporting an absence of
measurement as a result. The test was instead run over a pre-specified ladder of per-sequence
occupancy thresholds, applied symmetrically to all three pools, which trades cohort size for scored
sites:

| occupancy ≥ | giant-virus domains kept | sites with a reference distance | pocket sites scored |
|---|---|---|---|
| 60% | 44 of 45 | 57 | 2 of 21 |
| 70% | 36 of 45 | 86 | 11 of 21 |
| 80% | 23 of 45 | 111 | 11 of 21 |
| 90% | 13 of 45 | 195 | 18 of 21 |
| shallow set, 60–70% | 8 of 8 | 158 | 12 of 21 |
| shallow set, 80% | 7 of 8 | 207 | 17 of 21 |

No cell has both the whole cohort and the whole pocket. That is the ceiling on this analysis and it
is structural, not a choice.

**Type-I is estimable, and it finds divergence.** Giant virus against bacterial, θ_I by maximum
likelihood, with the LRT's p computed against the 50:50 mixture of a point mass and χ²₁ that a
parameter sitting on the boundary of its space requires:

| set | occupancy | virus / bacterial | sites | θ_I | SE | LRT | p |
|---|---|---|---|---|---|---|---|
| full | 60% | 44 / 15 | 57 | 0.211 | 0.082 | 6.63 | 0.0050 |
| full | 70% | 36 / 15 | 86 | **0.170** | 0.055 | 9.57 | **0.00099** |
| full | 80% | 23 / 15 | 111 | 0.040 | 0.077 | 0.27 | 0.30 |
| full | 90% | 13 / 15 | 195 | **0.158** | 0.055 | 8.07 | **0.0023** |
| shallow | 60–70% | 8 / 8 | 158 | 0.162 | 0.082 | 3.85 | 0.025 |
| shallow | 80% | 7 / 8 | 207 | 0.240 | 0.088 | 7.50 | 0.0031 |

The **phage-against-bacterial control** is flat in every one of those cells: θ_I between 0.0010 and
0.0186, LRT 0.00 to 0.63, p ≥ 0.21, and not one site above the posterior threshold anywhere. That
control matters more than usual here, because the giant-virus tips are polyphyletic and their
cluster tree has to be the subtree they induce, which absorbs internal path length shared with the
other pool. The phage tips are scattered the same way and get the same construction, so if the
construction manufactured divergence the control would show it. It does not. The
giant-virus-against-phage comparison sits between the two: null in three of the four full-set cells
(θ_I = 0.054, 0.011, 0.007, all p ≥ 0.25) and significant only at 90% occupancy, where θ_I = 0.152 ±
0.038 with an LRT of 16.25 (p = 2.8 × 10⁻⁵).

So roughly a sixth of the scored sites carry a type-I signature against the bacterial domains, and
nothing comparable arises between phage and bacterial copies. **Where those sites sit is the
question, and the answer is the one Contrast-FEL gave.**

*The count, which proves little on its own.* Across the six estimable giant-virus-against-bacterial
cells, ten distinct sites reach a posterior of 0.67, the 2:1 odds point this literature uses, and
**none of the ten is within 10 Å of the serine**. All ten are annotated Background; not one falls in
an SxxK, YxN or KTG column. But that count is not offered as proof: with ten high-posterior sites
spread over 57 to 207 scored, random placement would put 0.11 to 0.51 of them in the pocket, so zero
is not a surprising number, and the Fisher test on it returns p = 1 everywhere, as it must.

*The tests that do carry information* are the cutoff-free ones, which use every scored site including
every scored pocket site. The posterior does not differ between pocket and scaffold in any cell —
Mann–Whitney p = 0.81, 0.91, 0.96, 0.79, 0.96 and 0.92 across the six — and it has no trend with
distance from the nucleophile, Spearman |ρ| ≤ 0.063 with p ≥ 0.40 throughout.

*What the pocket residues actually scored* is the strongest form of the result, because it does not
depend on a threshold or on a count. In every cell the best-scoring pocket residue lands at less than
half the best-scoring scaffold residue:

| set, occupancy | pocket residues scored | best pocket posterior | best scaffold posterior |
|---|---|---|---|
| full, 60% | 2 | 0.348 | 0.891 |
| full, 70% | 11 | 0.263 | 0.907 |
| full, 80% | 11 | 0.051 | 0.369 |
| full, 90% | 18 | 0.401 | 0.836 |
| shallow, 60–70% | 12 | 0.336 | 0.756 |
| shallow, 80% | 17 | 0.331 | 0.730 |

Over all eighteen pocket residues ever scored, the highest posterior any of them reaches in any
estimable run is **0.401**. The nucleophile itself tops out at 0.274, the motif-2 asparagine at
0.209, the motif-3 column at 0.331. The pocket is not merely below a threshold; its residues score
about half what the scaffold's best sites score, in every cell of the ladder.

**Type-II cannot be estimated on this cohort, and that is reported as a failure rather than as a
negative.** Twenty-two of the twenty-four cells are degenerate, and the two that are not are the
same cell counted twice, since 60% and 70% occupancy keep the same sequences. The reason is legible
in the estimator's own output. θ_II = 1 − F00,N / W, where F00,N is the observed fraction of sites
unchanged inside *both* clusters with identical ancestral residues and W is what a homogeneous
gamma-rate process predicts for that fraction. On this tree the two clusters carry between 7.7 and
48.7 substitutions per site between them, so W comes out at 3 × 10⁻⁴ to 1.7 × 10⁻², and F00,N is
either exactly zero or a handful of sites. The ratio is then 0/W, giving θ_II = 1.000 with a standard
error of 0 in ten cells, or larger than W, giving θ_II between −0.78 and −10.56 in twelve. Those are
not small or large effects; they are an estimator with no denominator. Type-I degenerates in four of
the twenty-four cells, all of them in the shallow ladder: in two θ_I goes negative and the per-site
scores leave the unit interval with it, reaching 277 in one, and in the other two — the shallow set
at 90% occupancy, down to five giant-virus sequences — Gu99 returns no fit at all. Every degenerate cell is flagged in
`Gu_FunctionalDivergence_DIVERGE_Summary_2026.tsv` and none is read as a measurement.

The one estimable type-II cell is the shallow set at 60–70% occupancy, giant virus against bacterial:
**θ_II = 0.226 ± 0.772** (z = 0.29). The standard error is more than three times the estimate, so
that cell detects nothing and had no power to. Within it, four sites pass 0.67 and none is in the
pocket, the pocket's median posterior is 0.000 against 0.087 on the scaffold (Mann–Whitney p =
0.054), and the posterior rises weakly with distance from the serine (Spearman ρ = +0.148, p =
0.063). All three point the same way as everything else in this section, and not one of them is
significant.

Two things survive type-II's failure. First, **Gr**, the fraction of between-cluster ancestral
differences that cross physicochemical class, is computed before θ and is well behaved: in the
deepest-coverage runs it is 0.491 for giant virus against bacterial, 0.476 against phage and 0.525
for the phage-against-bacterial control. The three are indistinguishable, so the raw class turnover
carries nothing specific to the giant viruses either. Second, the one pocket residue with any
type-II score at all is the nucleophile column, at 0.600 — and that score is a *conservative* change,
not a radical one. The column is serine in 43 of 45 giant-virus copies, 30 of 30 phage and 15 of 15
bacterial; the single glycine among the shallow set's eight giant-virus sequences is what moves the
inferred cluster ancestor, and S→G falls inside Gu's own class 3. The strongest type-II signal
anywhere near the active site is one sequence substituting a residue of the same class.

**The two tagging rules collapse to one answer here, and the collapse is structural.** Every
selection row in this revision is reported twice, under the tip-only rule and the maximal-clade
rule. That sensitivity does not exist for this method and has not been manufactured. Gu's test is
defined on clusters of sequences; the two rules assign these 90 sequences to the same three pools,
tip for tip — checked against both `branch_labels.tsv` files by the script, which warns if that ever
stops being true — and they differ only in whether 22 giant-virus internal branches carry a tag,
which is a HyPhy input and not a DIVERGE one. The shallow set stands in as the sensitivity instead,
for the specific reason that it was the only place type-II had any chance of being estimable.

**The two statistics are not re-finding each other.** Of the ten type-I sites, two — HMM columns 90
and 193 — are also among the Contrast-FEL differing sites, against 0.26 expected by chance
(hypergeometric p = 0.023). So the methods agree above chance on the scaffold while flagging mostly
different sites, which is what two tests of different quantities should do, and it means the
agreement in the pocket is not an artefact of the same sites being found twice.

**What this adds, and what it does not.** It adds a second, non-dN/dS statistic that detects real
divergence between the giant-virus and bacterial copies, puts none of it in the catalytic pocket and
none of it in a catalytic motif column, with a control that stays flat and a pocket maximum at half
the scaffold's. Against the objection that dN/dS might be the wrong instrument, type-I has now been
pointed at the same partition and has answered in the same direction.

It does not close the type-II dimension. On the deep cohort that estimator cannot be fitted, and in
the one shallow cell where it can be, it has no power. The honest statement is that the property-swap
signature remains *unmeasured* rather than shown absent. Three further caveats belong with it. The
occupancy ladder is not monotone: the 80% cell on the full set gives θ_I = 0.040 with an LRT of 0.27
while its neighbours on either side give 0.170 and 0.158, so the magnitude of θ_I is not stable and
only its direction and its control should be leaned on. The induced-subtree construction for
polyphyletic pools biases θ_I downward, since shared internal path length inflates both clusters'
counts in a correlated way; that is conservative for a positive finding, and the control shows it
does not create one. And the cell carrying almost the whole pocket is also the cell down to thirteen
giant-virus domains, so pocket coverage and cohort size are never both high at once.

---

### The property shift itself, with a test that survives the divergence

Gu's type-II could not be fitted on this cohort, and that left the one dimension the reviewer's
objection actually points at — whether the giant-virus copies prefer chemically different residues,
which dN/dS cannot see — measured by nothing. tdg09 asks the same question from the other side. It
fits site-specific amino-acid frequencies under WAG with one vector for the whole tree, then with one
vector per group and a shared rate scaling factor, and tests between them per site
(Tamuri, dos Reis, Hay & Goldstein 2009, *PLoS Comput Biol* 5:e1000564). It needs no class of sites
unchanged inside both groups, which is exactly the class 7.7 to 48.7 substitutions per site had
emptied.

Two properties of the implementation were read off the source before anything was run, because both
decide what the result can claim. **Gaps are missing data, not deleted columns**:
`PhyloAlignment.loadAlignmentAtSite` maps any state outside the twenty amino acids to state 20, and
the likelihood integrates over it. So all 316 columns are scorable and the occupancy ladder DIVERGE
forced is not needed — 19 of the 21 pocket sites are testable in the primary contrast, the other two
having no variation beyond their commonest residue, and 18 in the control. **And group membership is a property of the
sequence, not of the branch**: `Analyse.validate` checks each named group against the taxon names and
drops any group no tip carries, after which internal nodes labelled with it match nothing and the run
dies. A background class for internal branches, which is what the tip-only rule needs, has nowhere to
live. That is the same structural fact the Gu panel ran into, found independently in a second
program, and it is worth saying plainly: **this family of methods cannot express the tip-only rule at
all.** The shallow cohort stands in as the sensitivity, as it did there.

Two further things were fixed rather than inherited. tdg09's own FDR column is `p * n / rank` with no
step-up enforcement — the source comment calls it the "naive method" — so it is not monotone in p and
is not a q-value; everything below is thresholded on a proper Benjamini–Hochberg q computed from the
same p-values. And its internal node labeller is a single sweep, which cannot finish on a pool this
interleaved: where mixed nodes are nested, a child whose parent is also mixed is still unlabelled
when the sweep reaches it, and the program crashes. Script 75 applies the published rule and
completes it, which on the full giant-virus-versus-bacterial tree takes seven group-shift nodes.

#### The calibration, before any count is quoted

The χ² null is anti-conservative on per-site data this sparse, and it has to be measured rather than
hoped about, because it governs how much the significant-site counts are worth.

| cohort | contrast | inflation λ | sites with p < 0.05 | significant at q < 0.2 |
|---|---|---|---|---|
| full | giant virus vs bacterial | 1.53 | 15.2% | 6 |
| full | giant virus vs phage | 1.42 | 18.8% | 19 |
| full | **phage vs bacterial (control)** | 1.35 | 12.4% | **0** |
| shallow | giant virus vs bacterial | 3.15 | 34.4% | 135 |
| shallow | giant virus vs phage | 2.03 | 17.2% | 0 |
| shallow | **phage vs bacterial (control)** | 2.08 | 17.3% | 3 |

λ is median(2ΔlnL) over median(χ²) at matched degrees of freedom; 1.00 would mean the calibration
holds. λ and the p < 0.05 fraction are over the structurally annotated sites, the 299 to 303 columns
the pocket tests use; the significant-site count is over all testable sites, 308 to 312. It does not, anywhere. **The shallow cohort is not interpretable for counts and is not quoted
for them**: at 8 against 8 sequences the per-group frequency vectors are over-parameterised, λ
reaches 3.15, and its own control — a comparison Contrast-FEL says is doing nothing — returns three
significant sites, two of them at q < 0.05. Its cutoff-free tests are reported, and they agree with
the full cohort; its 135 "significant" sites are an artefact of the calibration and are reported as
one.

The full cohort is inflated too, more mildly. So the counts below are given, but the result does not
rest on them. It rests on comparisons in which the pocket and the scaffold share whatever the
calibration error is.

#### The counts, and what they could have shown

Six sites reach q < 0.2 in the primary contrast. **All six are Background, all six lie 18.3 to 28.0 Å
from the catalytic serine, and none is in the pocket**: HMM columns 160, 129, 39, 85, 91 and 269.
Random placement would have put 0.38 of them inside, so Fisher returns p = 1 and the count proves
nothing on its own — but the detection floor is not vacuous here. With six significant sites, **two
of them in the pocket would have been enough for p < 0.05**, and the observed number is zero. The
control returns no significant site anywhere, at any threshold, with a minimum q of 0.358.

#### The result that does not depend on the calibration

The pocket is not merely free of the top hits. **Across all 303 scored sites, pocket sites carry
significantly less evidence of a changed amino-acid preference than scaffold sites, in the primary
contrast only.**

| run | −log10 p, pocket | scaffold | Mann–Whitney p |
|---|---|---|---|
| giant virus vs bacterial | 0.278 | 0.721 | **0.0057** |
| giant virus vs phage | 0.750 | 0.651 | 0.71 |
| phage vs bacterial (control) | 0.498 | 0.510 | 0.51 |

The obvious objection is that pocket sites are conserved and therefore underpowered, so they would
look quiet whatever happened. That was checked three ways and it is not the explanation.

- **Power is equal.** The degrees of freedom — which count the residue types a site actually has, and
  so are the power proxy — have the same median in pocket and scaffold, 7 and 7, Mann–Whitney
  p = 0.77.
- **The effect survives power-normalisation.** ΔlnL per degree of freedom is 0.437 in the pocket
  against 0.710 on the scaffold, p = 0.0028. In the control the same quantity is 0.573 against 0.594,
  p = 0.33.
- **It survives stratification on power.** A rank test combined across degrees-of-freedom strata
  gives z = −2.87, p = 0.0041, the negative sign meaning the pocket is quieter.
- **Restricting to well-occupied sites strengthens it**, to p = 0.0023.

And it is a gradient, not only a binary split: −log10 p rises with distance from the catalytic
serine, Spearman ρ = +0.245, p = 1.6 × 10⁻⁵.

#### Subtracting the control, which removes the last generic explanation

Some gradient with distance is generic — buried pocket residues are more conserved than surface
scaffold residues in any carrier — and the control carries a weaker version of it, ρ = +0.137,
p = 0.018. The way to remove it is to subtract the control site by site: for each of the 299 sites
scored in both, the giant viruses' excess is (−log10 p against bacteria) minus (−log10 p for phage
against the same bacteria). This cancels both the generic conservation gradient and whatever the
calibration error is, since both terms carry them.

- The excess **grows with distance** from the serine: Spearman ρ = +0.159, p = 0.0059.
- **On the scaffold the excess is real**: median +0.148, Wilcoxon p = 9.8 × 10⁻⁷.
- **In the pocket there is no excess at all**: median −0.182, Wilcoxon p = 0.37 against zero.
- Pocket against scaffold on the excess: p = 0.032.

Relative to what a phage carrier does to the very same columns, the giant viruses add divergence on
the scaffold and add none in the pocket.

#### The physicochemical dimension, which is the type-II question, is flat

tdg09 fits a frequency vector per group at every site, so the physicochemical composition of each
group's preference can be read off directly and compared without any test — which is the type-II
quantity, obtained without the site class the type-II estimator needed. Classes are Gu's own four,
taken from DIVERGE's `type_two.cpp` (KRH, DE, STNQCGP, AILMFWVY); the statistic is the
total-variation distance between the two groups' class compositions.

It shows nothing, anywhere.

| run | class shift, pocket | scaffold | Mann–Whitney p |
|---|---|---|---|
| giant virus vs bacterial | 0.268 | 0.220 | 0.59 |
| giant virus vs phage | 0.129 | 0.189 | 0.40 |
| phage vs bacterial (control) | 0.240 | 0.232 | 0.76 |

Restricting to well-occupied sites changes nothing (p = 0.73, 0.38, 0.68). Against the phage control
across contrasts, the giant-virus pocket is indistinguishable (p = 0.84) and so is its scaffold
(p = 0.95). Spearman against distance to the serine gives ρ = +0.103, p = 0.073 — and the control's
is *larger*, ρ = +0.131, p = 0.024, so even that trend is not giant-virus-specific.

**This negative comes with its power stated.** The cutoff-free test would have found a shift of 0.7
standard deviations at 80% power with these group sizes, which on this statistic is 0.121 of
total-variation distance — about half the median class shift itself. So a moderate property shift
confined to the pocket would have been seen. A small one would not. That is the honest ceiling, and
it is a ceiling on a measured quantity rather than, as before, on an unmeasurable one.

#### The catalytic motif columns, one at a time

Ten columns carry motif roles; seven are testable. In the primary contrast **not one approaches
significance** — the best is the third KTG column at p = 0.237, q = 0.425, and the SxxK columns sit
at p = 0.30 and 0.63, the YxN columns at p = 0.63 and 0.79, the remaining KTG columns at p = 0.64 and
0.95. The nucleophile column itself is not testable: it has no variation beyond its commonest
residue, which is the serine in 43 of 45 giant-virus copies. Class shifts in the core are small, with
a median of 0.064.

#### Three things that complicate this and are not hidden

**A motif-2 column is significant, but against phage, not bacteria.** HMM column 145, the YxN motif
column, sits at 10.164 Å — 0.16 Å outside the 10 Å pocket cut, so it is scored as scaffold. It
reaches q = 0.119 in the giant-virus-versus-phage contrast and p = 0.008 in the phage-versus-bacterial
control, while in the primary contrast it is p = 0.63. A reviewer will find that column; it does not
touch the primary claim, and the pocket cut not being a physical boundary is why it is stated rather
than left to be found.

**The two methods do not re-find each other here.** None of the six sites overlaps the eight
Contrast-FEL differing sites, against 0.16 expected, so there is no concordance beyond chance in the
primary contrast — unlike Gu's type-I, which overlapped at p = 0.023. In the giant-virus-versus-phage
contrast there is concordance, 3 of 19 against 0.75 expected, p = 0.032. Two tests of different
quantities agreeing on *where the change is not* while naming different sites is the expected
pattern, but it should not be dressed up as mutual confirmation.

**The giant-virus-versus-phage contrast shows no pocket deficit** (p = 0.71). The deficit appears
only against the bacterial relatives. That is consistent with the rest of Section 3 — the phage pool
is itself a viral carrier doing nothing special to the pocket — but it means the statement is about
the giant-virus-versus-bacterial comparison specifically, and it is written that way.

#### What this adds

The Gu panel could say the pocket showed no detectable change. This one says something stronger and
in the dimension the objection was actually about: **with power matched and the phage control
subtracted, the giant viruses' divergence from their bacterial relatives rises with distance from the
catalytic serine and reaches zero at the pocket** — while the physicochemical character of what each
group prefers is unchanged everywhere, pocket included, down to a shift of about half the median.
The one dimension recorded in this document as unmeasured is now measured, and it is flat.


### Where they sit in the genome, and what sits next to them

The question behind this subsection is the plainest one that can be asked about a captured gene:
what is it next to, and is it next to the same kind of thing every time? The published neighbourhood
panel (`Architecture_Class_Genomic_Context_2026.tsv`) never asked it of the giant-virus arm. It
compared the architecture classes with one another, through three phage-shaped categories, and the
giant-virus copies are nearly all one class. `84_ncldv_genomic_neighbourhood_2026.py` asks it
directly, of the 200 giant-virus and 1,586 phage PF00144 loci whose focal ORF could be confirmed.

#### Two ways to get this wrong, and the controls for each

**Annotation depth.** A giant-virus locus carries a median of 3 annotated neighbours within five ORFs
on each side; a phage locus carries 6, and 63.0% of the giant-virus neighbour ORFs have no Pfam hit
at all against 45.9% of the phage ones. Counting "loci with a category gene nearby" therefore scores
the giant viruses lower on every category at once, because there is less annotation to hit. Every
rate below is given twice, per locus and per *annotated neighbour*, which puts the depth in the
denominator.

**Gene repertoire.** PF04451 (`Capsid_NCLDV`) sits beside 14 giant-virus loci and 0 phage loci. That
is not a fact about the SBL — phage do not encode that gene anywhere. A giant-virus-versus-phage
contrast on a lineage-specific Pfam is confounded by the entire repertoire, so it is reported here
and is not the test. The test is against the carrier's own genome: **does Pfam X sit within five ORFs
of the SBL more often than it sits within five ORFs of an ordinary gene on the same contigs?** Two
permutation nulls, 2,000 replicates each:

| null | how the decoy is drawn | controls | cost |
|---|---|---|---|
| `BG_contig` | an ORF on the **same contig**, at least six ORFs away so the windows cannot overlap | contig and window size | needs a contig with ≥ 13 ORFs, so it drops 27% of the giant-virus loci |
| `BG_pooled` | any ORF on any contig of that host group, outside every focal window | repertoire | not position within a genome |

#### Near-identical copies are not observations

PF04451 again: those 14 loci are **4 mmseqs85 clusters**. Counted as 14 against a null built for 14
independent draws it clears the threshold comfortably (ratio 3.2, q = 0.006); counted as the 4
independent copies it is, it lands exactly on the background (ratio 0.93, q = 1.0). The whole
apparent signal was one gene family copied. Three units are therefore reported, and the two that
count independent copies are the ones quoted:

- `nr85_rep` — the nr85 representatives only (88 giant-virus, 278 phage), already one per cluster
- `cluster` — every locus, but a cluster counts once however many copies it holds: all the data, independent counting
- `all_loci` — every locus counted separately; kept as a sensitivity, and anticonservative in exact proportion to how few clusters a Pfam's loci come from

A Pfam enters the test only if it is beside ≥ 3 loci from ≥ 3 distinct clusters. The cluster floor is
the part that matters: PF13456 (`RVT_3`) sits beside 15 giant-virus loci that are **one** cluster, and
without the floor it would take a third of the BH budget and report q = 0.004.

#### The positive control

The phage arm is the control, because the answer there is known. It comes back, at the cluster unit,
against both nulls:

| Pfam | name | clusters | obs | exp | ratio | q `BG_contig` | q `BG_pooled` |
|---|---|---|---|---|---|---|---|
| PF38217 | `Phage_spike_CBM` | 40 | 35 | 3.32 | **10.5×** | 0.0037 | 0.0041 |
| PF38215 | `Phage_tail_CBM` | 32 | 30 | 6.25 | **4.8×** | 0.0037 | 0.0041 |
| PF38239 | `Phage_tail_sandwich_2` | 26 | 26 | 4.68 | **5.6×** | 0.0037 | 0.0041 |
| PF14594 | `Sipho_Gp37` | 34 | 33 | 10.27 | 3.2× | 0.0037 | 0.065 |
| PF23926 | `LtfC` | 10 | 9 | 1.63 | **5.5×** | 0.0037 | 0.0097 |
| PF17289 | `Terminase_6C` | 10 | 10 | 3.11 | 3.2× | 0.0037 | 0.0041 |
| PF01471 | `PG_binding_1` | 6 | 6 | 2.52 | 2.4× | 0.0037 | 0.0097 |
| PF00589 | `Phage_integrase` | 14 | 6 | 16.85 | **0.36×** | 0.0037 | 0.0041 |
| — | `replication_recombination` | 40 | 24 | 44.59 | **0.54×** | 0.0037 | 0.0041 |

Twenty-one Pfams enriched and sixteen depleted, and the split between them is not "structure against
the rest". What is enriched is the **tail and receptor-binding** apparatus — spike and tail
carbohydrate-binding modules, tail sandwich, `Sipho_Gp37`, `LtfC`, `Gp80`, `Phage_tail_C`, collagen
repeats — together with terminase and, on the lysis side, `PG_binding_1` and `Phage_holin_9`. What is
depleted is the replication and lysogeny module (integrase 0.36×, `Recombinase` 0.56×,
`Zn_ribbon_recom` 0.30×, `Helicase_C` 0.28×, `N6_N4_Mtase` 0.27×, `Radical_SAM` 0.23×) **and the head**
— `Phage_capsid` 0.19× and `Tail_completion_gp17` 0.31×. So the phage-borne PF00144 genes sit
specifically among the fibres that touch the host surface, not merely "in the structural region", and
away from both the capsid and the replication machinery. That is sharper than the published panel's
"virion structure" statement and points the same way. A method that recovers it is worth trusting on
the other arm.

One thing the control also shows: the broad `virion_structure` *category* is **not** significant at
the cluster unit (79 observed against 71.65 expected, ratio 1.1, q = 0.28), because on a phage contig
roughly three quarters of random windows already contain something the category matches (71.65
expected of 93). The category is saturated and has no power; the individual Pfams have plenty, and
they disagree with each other inside the category. Read the accessions, not the category.

#### The giant-virus answer

Nothing. Of 44 features tested at the cluster unit, exactly one clears q < 0.05 against both nulls —
PF01592 (`NifU_N`), on 3 clusters with 2 observed against 0.05 expected. At that count it is a lead,
not a result. Six further features reach q < 0.05 against `BG_pooled` alone, three of them depletions;
`BG_pooled` does not control for position within a genome, so a hit on that null alone is the weaker
of the two and is not counted here. Everything the eye is drawn to sits on the background:

| feature | clusters | obs | exp (`BG_contig`) | ratio | q | ratio (`BG_pooled`) | q |
|---|---|---|---|---|---|---|---|
| `virion_structure` | 4 | 3 | 3.63 | 0.83× | 1.0 | 0.65× | 0.87 |
| `replication_recombination` | 8 | 8 | 9.96 | 0.80× | 1.0 | 0.48× | 0.066 |
| `lysis` | **0** | — | — | — | — | — | — |
| PF04451 `Capsid_NCLDV` | 4 | 3 | 3.24 | 0.93× | 1.0 | 0.95× | 1.0 |
| PF16903 `Capsid_N` | 4 | 3 | 3.14 | 0.96× | 1.0 | 0.96× | 1.0 |
| PF12796 `Ank_2` | 15 | 13 | 8.78 | 1.48× | 0.46 | 0.77× | 0.78 |
| PF00144 `Beta-lactamase` | 7 | 5 | 1.17 | 4.27× | 0.13 | 22.9× | 0.011 |

**The negative has a floor.** A 1.93-fold enrichment of virion-structure genes, or a 1.61-fold
enrichment of replication / recombination genes, would have been detected against `BG_contig` at a
nominal two-sided 0.05; the observed ratios are 0.83 and 0.80. This is not "we looked and the sample
was too small" — it is flat where a moderate effect would have shown.

And the absolute rates do not close under the annotation-depth control either. Virion-structure genes
are beside 4.5% of the giant-virus representatives and 1.36% of their annotated neighbours, against
31.7% and 20.18% for phage. A **lysis gene appears within five ORFs of not one** of the 94
giant-virus clusters, against 46 of the 287 phage clusters.

#### What the copies are beside, since that was the question

Descriptively, and with no claim that any of it is enriched: 63.0% of the neighbouring ORFs have no
Pfam hit at all. Of the rest, the commonest families by independent cluster count are ankyrin repeats
(`Ank_2` 15 clusters, `Ank_4` 12, `Ank` 10, `Ank_3` and `Ank_5` 6 each), then DEAD-box helicases (8),
type III restriction subunits (7), another β-lactamase-fold gene (7), DDE transposases (6) and
`DUF8286` (6). Ankyrin repeats are the commonest giant-virus accessory family in general, which is
exactly why the background test puts them at 1.48× and 0.77× — finding them nearby carries no
information.

The one row worth a second look is PF00144 itself: a **second** β-lactamase-fold gene within five
ORFs of the first, in 7 independent clusters, 4.3× the within-contig expectation (q = 0.13) and 23×
the pooled one (q = 0.011). The earlier version of this analysis reported that at 39 of 88
representatives and 9.8× — see the focal-index trap below, which is where that number came from. What
survives the corrected numbering is a minority observation in 7 clusters, which is a tandem pair worth
describing and not a genomic context.

#### Which ORF is the focal gene

This is the trap that nearly produced a headline. A uid ends in the source's own gene number
(`.../Ga0063356_100011352_4`); the Prodigal ORFs of the whole-genome annotation are numbered
`<uvig>_<n>`. The two agree for about half the giant-virus loci and differ, almost always by one, for
the rest — **490 of the 1,786 loci**. A window centred one ORF early contains the SBL gene itself, so
the SBL's own family turns up "next to" the SBL at offset +1 again and again, and the analysis reports
a tandem duplication of the gene it is actually looking at. The first run of this script did exactly
that: PF00144 beside 39 of 88 representatives, 9.8× chance, q = 0.03, with 31 of 41 partners at offset
+1 and the focal ORF carrying no β-lactamase domain in almost all of them.

What did not catch it: re-deriving the published `upstream_5_orfs` / `downstream_5_orfs` columns from
the same annotation and finding 15,012 neighbour Pfam sets identical and **zero** disagreeing. That
check reads the ORF index *off the published column*, so it validates the annotation and is blind to a
wrong focal index. It is still printed, and it is still labelled as what it is.

What caught it: the offset histogram of the partner genes, and then the protein length. The focal ORF
is now read off the published window — the pipeline mapped each locus to its ORF by coordinate, so
`max(upstream) + 1` and `min(downstream) − 1` both name it and never disagree — and each one is
confirmed against the catalogue's own `seq_len`, which is the Prodigal length less the stop codon.
That holds for 99.0% of the giant-virus loci and 97.9% of the phage loci; the 28 that fail are
dropped and the script stops if the rate falls below 95%. A second, independent confirmation comes
free: with the corrected numbering, the number of loci whose own ORF carries only non-SBL Pfam domains
falls from 43 giant-virus and 192 phage to **0 and 0**.

### Where they were sampled, what they are likely to infect, and whether any copy was abandoned

Three questions arrived together and share a section because they share every join. Where did these
contigs come from; what do the families they belong to infect; and — the one asked in plain words —
have these copies been thrown away? Scripts
[`85_ncldv_habitat_host_and_decay_2026.py`](../scripts/local_analysis/85_ncldv_habitat_host_and_decay_2026.py)
and [`86_wall_enzyme_context_2026.py`](../scripts/local_analysis/86_wall_enzyme_context_2026.py) do the
work; outputs are in `results/reanalysis_2026/09_revision_panels_2026/habitat_host_decay_2026/`.

#### Where the copies came from, and the denominator that does not exist

Every locus uid carries its IMG/VR sample id between pipes, and `Sample_Geography_2026.tsv` holds the
GOLD ecosystem path, the free-text habitat, the climate zone and the coordinates for all 102,253
IMG/VR samples. All 202 giant-virus loci join, to 165 distinct samples, with every one of those fields
filled. Counted on mmseqs85 clusters, so that one sampling campaign cannot vote twice:

| ecosystem (GOLD level 3) | NCLDV clusters | phage clusters | OR | q |
|---|---|---|---|---|
| Freshwater | 58/94 (61.7%) | 70/284 (24.6%) | 4.88 | 5.0 × 10⁻⁹ |
| Unclassified | 0/94 | 51/284 (18.0%) | 0.02 | 4.8 × 10⁻⁶ |
| Digestive system | 0/94 | 24/284 (8.5%) | 0.06 | 0.014 |
| Microbial / Bacteria | 0/94 | 22/284 (7.7%) | 0.06 | 0.018 |

The giant-virus arm is entirely environmental: not one cluster from a human gut, a respiratory sample
or a microbial enrichment, against a phage arm that contains 348 human-respiratory and 205 gut loci.
The named places are freshwater-lake time series — Wisconsin (38 loci), Lake Tanganyika (12), Lake
Michigan (11), Stordalen Mire (10), Lake Croche, Lake Vanda in the McMurdo Dry Valleys, Lago de Yojoa.

The arithmetic is sound and the reading is not, and the reason must be written down. Freshwater is
5.6% of all IMG/VR samples and 18.1% of the samples that yielded any viral PF00144, so 61.7% is high
against both of those denominators. Neither is the right one. The right denominator is *samples from
which a giant-virus genome was assembled at all*, and that list is not in our data. The published
answer runs the wrong way for us: in a twenty-year Lake Mendota time series, Imitervirales are 89.6%
of the reconstructed giant-virus genomes, and an Arctic lake survey puts them at 92.7%. Freshwater is
where giant-virus MAGs come from. So the habitat signal is, at minimum partly and possibly entirely,
the habitat signal of giant-virus metagenome assembly rather than of carrying this domain. It is
reported, and it is not used as evidence.

#### What the carriers are, and what those families infect

geNomad's marker-gene taxonomy resolves 139 of the 202 loci to family:

| family | order | loci | clusters | dominant habitat |
|---|---|---|---|---|
| Mimiviridae | Imitervirales | 94 | 47 | freshwater 66, soil 15, marine 8 |
| Phycodnaviridae | Algavirales | 45 | 23 | freshwater 41 |
| *unresolved to family* | — | 56 | 36 | freshwater 34, marine 10, soil 7 |
| Marseilleviridae | Pimascovirales | 2 | 2 | soil, saline |
| Poxviridae | Chitovirales | 2 | 2 | freshwater |
| Iridoviridae | Pimascovirales | 2 | 2 | marine, fermentation |
| Asfarviridae | Asfuvirales | 1 | 1 | marine |

The two families that carry almost everything are algal and protist viruses.
`Host_Range_Reference_2026.tsv` sets out the published host range of each, one row per family with a
citation and an explicit note on what the evidence is — culture isolate, or co-occurrence network. The
short version: Mimiviridae infect amoebae, heterotrophic flagellates and haptophyte algae, none of
which has a rigid wall on the infected stage; Phycodnaviridae infect eukaryotic algae, and its
chloroviruses infect *Chlorella*, which does have a rigid wall with chitin-like and chitosan
polysaccharides. No host of any of these families has peptidoglycan.

That is an inference about a family, not a measurement on a contig, and three things bound it: 63 of
202 loci are not assigned to family at all; a family's published host range comes from its cultured
members, which are a biased sample of it; and the freshwater Imitervirales host links in the
literature are themselves drawn from 18S co-occurrence, not from culture.

#### The host field is empty, and that is not a gap we can close

IMG/VR predicts a host for 753 of 1,576 phage loci and for **0 of 202 giant-virus loci** — 0 of 203 in
the full carrier set, against 1,541 of 3,815 non-NCLDV carriers. The predictors are CRISPR spacer
matches, tRNA matches and k-mer models trained on prokaryotic hosts; a eukaryote-infecting contig
cannot score on any of them. No amount of re-running fixes that. Host assignment for these copies
would need 18S co-occurrence across the source samples, which we do not have, or an isolate, which
nobody has.

#### Nothing stratifies

Ninety cluster-level Fisher tests of fold class, catalytic state, catalytic competence, predicted
localisation and export signal against habitat and against family: **none at q < 0.05**. The nearest
miss is a trend worth naming and not claiming — freshwater clusters are less often catalytically
competent, 36 of 58 against 11 of 36 elsewhere, OR 3.6, p = 0.0055, q = 0.12. If habitat shaped what
these copies are, this is where it would show, and at this sample size it does not.

#### Abandoned? Four footprints, and what each one can actually see

| footprint | NCLDV (nr85 reps) | phage (nr85 reps) | OR | q |
|---|---|---|---|---|
| model coverage < 0.80 | 28/88 (31.8%) | 38/279 (13.6%) | 2.96 | **0.0011** |
| motif 2 absent | 44/88 (50.0%) | 107/279 (38.4%) | 1.61 | 0.156 |
| motif 1 absent | 7/88 (8.0%) | 13/279 (4.7%) | 1.82 | 0.47 |
| nucleophile lost | 1/88 (1.1%) | 6/279 (2.2%) | 0.72 | 1.0 |
| interrupted-gene candidate | 0/88 | 1/279 | — | 1.0 |

Two of the five cannot see what they are asked to see, and saying so matters more than the numbers.
**Premature stops: zero, and the zero is worthless.** Prodigal never calls an ORF through a stop
codon, so a gene interrupted by one is not annotated as a pseudogene — it is annotated as two shorter
ORFs. The absence of internal stops is a property of the gene caller. **Truncation is bounded from
below by our own curation**, which gated the catalogue at `hmm_cov ≥ 0.65`; any copy shorter than that
was removed before this analysis could look at it, so the deepest class of truncation is invisible by
construction.

What replaces the stop-codon test is the footprint an interrupted gene actually leaves: a second
PF00144 hit on an ORF one or two positions away, covering a stretch of the model that the focal ORF's
hit does not. HMM coordinates were pulled from the upstream domtbl specifically for this, since the
stored reduction keeps only protein coordinates. Across 202 giant-virus and 1,574 phage loci there is
**one** such candidate, and it is a phage. The seven clusters where a second PF00144 sits near a
giant-virus copy — the residue of the neighbourhood analysis — are all redundant in HMM coverage, that
is, tandem copies of the same domain, not halves of a broken one.

What is left is real and is the one significant line in the table: within the range curation allowed,
the giant-virus copies are systematically shorter against the model, 31.8% of representatives below
0.80 coverage against 13.6% of phage representatives. That shortness is the gene's own. Of the 55
coverage-short giant-virus loci, **51 are complete internal genes** by Prodigal's own `partial=00`
flag with contig on both sides; 3 sit at a contig edge and 1 is flagged partial. So they are short
because they are short, not because the assembly ran out.

Whether "shorter against a bacterial-built HMM" means eroded or merely diverged is a different
question, and it is the one the next two sections answer.

#### Erosion is no more clustered on the tree than protein length is

The obvious follow-up is whether whole acquisition lineages are decaying together. Of the eight
acquisition clades with at least three graded tips, six are uniform — every tip eroded, or every tip
intact — against a null mean of 1.44 under label shuffling, p = 0.0001.

That p-value is retired here rather than reported. The clades are monophyletic groups of a sequence
tree, so any sequence-derived label clusters on them by construction, and "does the motif string
match" is as sequence-derived as a label gets. Calibrated against control features of the same kind —
protein length above its median, CDS GC content above its median, neither with any catalytic meaning
— the statistic does not move: 6 of 8 clades uniform for decay grade, 6 of 8 for protein length, 5 of
8 for GC content. Clade-level uniformity of this feature is what the tree gives you for free. There is
no evidence here that particular acquisition events are decaying as lineages.

#### Selection strength, eroded against intact — fitting

The discriminator between *eroded* and *merely diverged* is selection, not sequence. A copy that has
been abandoned should show relaxed selection on its own terminal branch; a copy that is divergent but
still doing something should not. The 45 giant-virus tips of the `PF00144_NCLDV` codon alignment split
26 eroded / 19 intact on the grades above, and a RELAX fit with *Eroded* as test and *Intact* as
reference is running on that partition — internal nodes deliberately left unlabelled, so the
comparison is between terminal branches and not between reconstructed ancestors.

The initial MG94 estimates are already in: ω = 0.3791 on the eroded tips against ω = 0.3799 on the
intact ones. If the full fit holds that, K ≈ 1 and the answer is that the eroded-looking copies are
under the same purifying constraint as the intact ones, which would make "eroded" a statement about a
bacterial-built HMM's expectations rather than about the gene. The fit takes four to five hours on
this alignment, on the evidence of the earlier runs on the same set (14,000–19,000 s), and this
paragraph is replaced with K, the likelihood ratio and p when it lands.

#### The rest of a wall-breaching toolkit is not beside them, and the contig is 3% of a genome

If these copies helped a virus get into a cell, the rest of the apparatus should be on the same
genome. Chloroviruses are the precedent and they are in our dominant-family set: PBCV-1 encodes two
chitinases, a chitosanase, a β-1,3-glucanase and an alginate-lyase-like enzyme, and entry itself is
done by the virion-packaged protein A561L, whose C-terminal domain degrades the walls of all four
chlorovirus hosts. Script 86 fixes a Pfam panel before counting — host-wall polysaccharide enzymes,
the peptidoglycan set, and carbohydrate esterases — and counts clusters at two scales.

| panel | scale | NCLDV clusters | phage clusters | q |
|---|---|---|---|---|
| peptidoglycan | whole contig | 0/94 | 71/283 (25.1%) | 5.7 × 10⁻⁹ |
| peptidoglycan | ±5 ORFs | 0/94 | 21/283 (7.4%) | 0.044 |
| host-wall polysaccharide | whole contig | 5/94 (5.3%) | 33/283 (11.7%) | 0.49 |
| host-wall polysaccharide | ±5 ORFs | 0/94 | 12/283 (4.2%) | 0.35 |
| carbohydrate esterase | whole contig | 2/94 | 5/283 | 1.0 |

The peptidoglycan row does double duty: it is the positive control showing the panel and the
annotation work, and it is the direct statement that the bacterial-wall substrate is absent from these
genomes — which it must be, since no host of any of these families has peptidoglycan. A chitinase or
chitin deacetylase sits anywhere on the carrier contig for 1 of 94 giant-virus clusters.

One bound has to go with this, and it is large. The median giant-virus carrier contig is 17,578 bp
with 18 ORFs; a Mimiviridae genome runs 0.4–1.5 Mb. The contig is about 3% of a 600 kb genome, so an
absence at contig scale is weak evidence of absence in the genome. Only the ±5-ORF result is firm, and
what it says is narrow: no wall-acting enzyme is a near neighbour. The entry hypothesis is not
refuted by this table; it is left without the genomic company it predicts, on top of already having
no export signal to get the protein out of the cell.

#### No cultured giant virus with a published proteome carries this domain

The compartment question — is the protein in the virion, in the replication factory, somewhere else —
has one clean route: intersect with a published proteome. Seven cultured giant-virus genomes chosen
for having virion or factory proteomics were scanned with the project's own clan `CL0013` HMM:
*Acanthamoeba polyphaga* mimivirus (NC_014649.1, 979 proteins), PBCV-1 (NC_000852.5, 802), African
swine fever virus Georgia 2007/1 (NC_044959.2, 195), Melbournevirus (NC_025412.1, 403),
Marseillevirus (NC_013756.1, 428), *Emiliania huxleyi* virus 86 (NC_007346.1, 472) and *Pandoravirus
salinus* (NC_022098.1, 1,430).

**Zero hits, in all seven, across 4,709 proteins**, at `--cut_ga`; and still zero when the gate is
dropped and the threshold relaxed to E < 10⁻³, so it is not a threshold artefact. There is nothing of
ours in any of those proteomes to intersect with. The compartment question cannot be answered from
published data, and writing that plainly is the answer.

Two specifics fall out of the same check. The one "hydrolase" among the factory-only proteins of the
mimivirus factory proteome, L293, is annotated in RefSeq as a putative ubiquitin carboxyl-terminal
hydrolase, and its sequence carries the papain-like Cys box (`GNSCYFGTS`) and His box (`GHYTCLVFD`) of
the USP/UCH family — a cysteine protease, not an SxxK serine enzyme. And the Tupanvirus protein
reported in the literature as a β-lactamase is a metallo-hydrolase with an HxHxDH zinc motif and RNase
activity: a different clan that shares only a name. Neither puts a fold of ours in a factory.

#### The replication factory, and what this evidence can and cannot say about it

The factory is a reasonable place to look and the data speaks to it only obliquely. In its favour: the
copies are predicted cytoplasmic — 80.4% cytoplasmic-globular, 19.6% with an export signal, 4.5% with
a cleavable signal peptide against 35.8% in the phage arm — and the giant-virus replication
compartment is cytoplasmic, so the compartments at least agree.

Three things keep that from being evidence. Cytoplasm is where a protein goes by default when nothing
targets it elsewhere, so the prediction does not single out the factory over the rest of the cytosol.
No targeting signal addressing a giant-virus factory is known, so there is no sequence feature to test.
And the premise of a membrane-bounded compartment is contested for exactly the family that carries
most of our copies. Rigou et al., *Nucleocytoviricota viral factories are transient organelles made by
phase separation* (bioRxiv 2024.09.01.610734, preprint, now at v2), report that 10% 1,6-hexanediol
dissolves the factories of mimivirus, noumeavirus, pithovirus, pacmanvirus and mollivirus, and that
for mimivirus "clear limiting shells are absent when imaged by electron microscopy" even though the
factory secludes DNA and on the order of 300 proteins. On that account the giant-virus factory is a
biomolecular condensate, not a membrane-bounded organelle — and inside a condensate there is no
periplasm-like lumen, which is the setting a transpeptidase-like acyl-serine enzyme would want. The
preprint applies the same treatment to vaccinia, so this is not a claim that poxviruses are the
exception. It is a preprint and is cited as one.

What would test it, and what we do not have: per-gene early/late timing, which exists cleanly for
African swine fever virus and partially for mimivirus — neither of which carries the domain; and
factory or virion proteomics, which exists for the seven strains above — none of which carries the
domain. The hypothesis stays open and untested, which is a different thing from supported.

#### The evidence ceiling on this route, stated once

Fields that do not exist for these loci and cannot be filled by re-running anything: host prediction
(0 of 202, and the predictors are structurally prokaryote-facing); family assignment for 63 of 202;
any isolate, culture or 18S co-occurrence of our own; per-gene expression timing; any proteomic
observation of the protein; and the sampling denominator that would turn the freshwater enrichment
into a statement about carriage rather than about assembly. Fields that exist and were used: the GOLD
ecosystem path, habitat, climate zone and coordinates for all 202; geNomad family for 139; Prodigal's
partial flag and gene coordinates for every ORF on every carrier contig; and whole-genome Pfam for the
same.

## What the three say together

Each analysis was commissioned to close a hole, and two of them closed it with a negative. Worth
reading them as one argument before deciding what else to run.

**The published selection result survives both audits.** ω < 1 holds inside the prophage-borne and
the free-particle stratum of every architecture set, with the largest stratum-level ω anywhere at
0.160. It is not an artefact of pooling two kinds of carrier. And the usage classes that the
selection result is built on are not an annotation artefact either: the export-signal split between
them reproduces under a genomic-context criterion that shares no input with the annotation pass. Two
different ways of attacking the main-text claim both fail to dent it, which is the useful outcome
even though neither produces a new finding.

**Where a carrier effect does exist, it runs against intuition.** The one significant stratum
difference, in the multidomain PBPs, has the *endogenised* branches under stronger purifying
selection than the free-particle ones, not weaker — and Contrast-FEL says that difference is not
located in the catalytic pocket. The same direction appears, without significance, in the
tail-fusion set. So the reviewer's implicit worry, that prophage copies are coasting, is not what
the data show; if anything they are held tighter. This is also the claim that has been attacked
hardest from our own side, and the attacks have moved it from soft to merely small: clonality is
removed by construction, assembly quality does not differ between the pools, and two saturation
tiers that prune the contrast instead of the outgroup both push K further above 1 rather than back
toward it.

**The giant-virus result is the only one that adds something new rather than defending something
old.** It is also the only place in the dataset where two independent kinds of evidence — what the
protein is built like, and how selection is treating it — point at the same functional conclusion,
and where the host's biology rules out the obvious alternative explanation. That makes it the
natural centre of a new paragraph, and the thing most worth spending further analysis on.

**Pocket avoidance is now the most-tested statement in the revision, and the most consistently
supported.** Four methods have been pointed at it on the same partition, and they are not variations
on one test. Contrast-FEL asks whether dN/dS differs site by site, and puts zero of twenty-one pocket
sites among the differing ones under both tagging rules. Gu's type-I asks whether the constraint on a
site has been rearranged between the two lineages, which is a rate-correlation question and not a
dN/dS one, and finds divergence — a sixth of scored sites — with none of it in the pocket and the
pocket residues scoring half what the scaffold's best score. tdg09 asks whether the amino acid a site
prefers has changed, which is neither a rate nor a dN/dS question, and gives the one positive form of
the claim: with power matched and the phage control subtracted site by site, the giant viruses' excess
divergence from their bacterial relatives *rises with distance from the catalytic serine* and falls to
zero in the pocket. Pocket geometry asks whether the active sites themselves can be told apart, and
finds that the giant-virus pockets cannot be assigned to a substrate class at all, because they are
near-ties between families that cleave different bonds.

The first three agree that the pocket is the part that has *not* changed, and they are no longer all
saying it as an absence: three independent statistics find real divergence in these domains, and all
three put it on the scaffold. The fourth says this is not enough to say what the pocket *does*. Both
halves of that are now measured rather than argued, and both belong in the main text. The sentence
the main text can now carry is stronger than "no change was detected in the pocket": the change that
is there has a spatial organisation, and the catalytic machinery is the part it avoids.

### What is still soft

- **The PF00905 carrier difference is still the softest claim here, but less soft than it looked.**
  It rests on one test, and its direction is opposite to Bobay, Touchon and Rocha (2014 PNAS). Three
  things that were on this list have come off it after being checked rather than assumed. Clonality:
  every pool holds one branch per nr85 cluster by construction, verified tip by tip. Assembly: the
  pools do not differ in contig length, ORF count or CheckV quality, and adjusting for contig length
  moves the pool contrast by 0.005 of a standard error, even though contig length does predict
  branch length in this set. Saturation: two tiers that prune the viral contrast instead of the
  outgroup both fit cleanly and both give a K *above* the full set's, so cutting divergence does not
  walk the signal toward 1. What is left is the thing none of those checks can fix — it is one test,
  on 10 integrated branches against 39 free ones, in a direction the literature does not predict.
- The PF00144 integrated stratum is five branches. Its ω of 0.021 should not be quoted as a number.
- **The giant virus-versus-phage comparison says nothing usable about the catalytic pocket.** The
  primary run puts one differing site of twenty-one there, the clade-rule sensitivity run puts two,
  and neither is significant. Pocket avoidance is a claim about the giant virus-versus-*bacterial*
  contrast only, and should be written that way wherever it appears in the main text. That contrast
  is now checked under both tagging rules and gives zero pocket sites under each, so what is still
  soft about it is the distance test's p — 0.037 and 0.048, neither surviving correction on its own —
  and not the branch assignment.
- Every tree here is saturated at third positions. Directions are interpretable, magnitudes are not,
  and that applies to the giant-virus ω of 0.102 as much as to the rest.
- **No substrate is assigned to the giant-virus copies, and none can be from this data.** Pocket
  comparison was run and validated rather than waved away (script 72): it is 97% accurate on
  characterised enzymes, and it still does not transfer: the pocket adds nothing over the whole fold,
  and two classifiers that are each 97% accurate agree on the substrate class of only 67% of the
  giant-virus domains, because the median margin between the best and second-best family is 0.019.
  The 21 domains that clear every gate lean 17 amide to 4 ester, which is consistent
  with the rest of this section but is a direction, not a result, and is written that way.
- **The property-swap dimension is now measured and flat, but only down to a moderate shift.** Gu's
  type-II estimator still cannot be fitted on this cohort — it is built on the class of sites
  unchanged inside both clusters, and with 7.7 to 48.7 substitutions per site between them that class
  is empty, so θ_II comes out at exactly 1 or negative in 22 of 24 cells. That gap has been closed
  from the other side: tdg09 fits a frequency vector per group at every site, so the physicochemical
  composition of each group's preference can be compared directly, and it is indistinguishable
  between pocket and scaffold in every run, indistinguishable from the phage control, and has a
  weaker trend with distance to the serine than the control does. What remains soft is the floor
  rather than the direction. The test would have caught a shift of 0.7 standard deviations, which on
  this statistic is 0.121 of total-variation distance — roughly half the median shift itself. A
  moderate property change confined to the pocket would have been seen; a small one would not.
- **tdg09's per-site χ² null is anti-conservative here, so its site counts are weak evidence.** The
  phage-versus-bacterial control, which Contrast-FEL says is doing nothing, still places 12.4% of
  sites under p = 0.05 and carries an inflation factor of 1.35; the full giant-virus contrasts run at
  1.42 to 1.53. The shallow cohort is worse — 3.15, with three significant sites in its own control —
  and its counts are reported as an artefact rather than a result. Everything the pocket conclusion
  rests on is therefore a comparison in which pocket and scaffold share the same calibration error,
  or a difference against the control that cancels it. The counts are quoted for completeness only,
  and the main text should not lean on "six differing sites" as though the six were calibrated.
- "Catalytically competent" is a motif call, not an activity measurement, in every section.

### What would follow naturally

Listed so the choice of what to run next is a choice, not a default. None of these is started.

1. **An assay, for substrate.** Pocket comparison has now been tried and measured (script 72, Section
   3): it classifies characterised enzymes by scissile bond at 97%, but the pocket adds nothing over
   the whole fold, two 97%-accurate variants agree on only 67% of the giant-virus calls because most
   are near-ties, and 21 of 83 survive the gates. Nothing further from coordinates will fix that — on this
   fold, alike-looking active sites act on different bonds. Turning "not cell-wall chemistry" into a
   positive statement needs a purified protein and a panel of substrates, which is a wet-lab
   proposal, not a bioinformatic one.
2. **Dates for the acquisitions.** How many there were is now bounded (28–36 on the fewest-events
   reconstruction, 31–44 on supported branches only, script 71), but nothing here is a date. A
   reconciliation against a host phylogeny, or a relaxed clock on the giant-virus backbone, would say
   whether the acquisitions are spread through the radiation or concentrated in part of it — which is
   the question the count cannot answer and the one that would distinguish a standing capability from
   a recurring one.
3. **An independent PF00905 carrier contrast.** Saturation and assembly have both been answered
   where they could be, and the remaining softness is not a confound but a sample: one test on 10
   integrated branches. What would settle it is a second, non-nested set — the same contrast built
   from loci held out of the published set, or from a newer IMG/VR release — rather than another
   re-cut of the alignment already in hand.
4. **A second property-shift model, to see whether tdg09's answer is the model's or the data's.**
   tdg09 has now been run (Section 3) and has closed the gap Gu's type-II left, finding the pocket
   quieter than the scaffold once power is matched and the control subtracted, and finding no
   physicochemical shift anywhere. Two things would still be worth having. Its per-site χ² null is
   inflated on data this sparse, which a parametric bootstrap under the fitted homogeneous model
   would calibrate directly instead of leaving to the control to absorb. And its model is one
   particular way of writing "the preferred residue changed" — frequencies free per group, rate
   shared — so an independent formulation is the real check:
   - **FunDi** (Gaston, Susko and Roger 2011, *Bioinformatics* 27:2655, doi:10.1093/bioinformatics/btr470)
     handles type-I and type-II in one mixture model and was benchmarked against this exact class of
     predictor.

   This is the one remaining way to put a number on the dimension dN/dS cannot see, and unlike item 1
   it does not need a bench.

Nine items have left this list, each after being checked rather than reasoned about. **Site-specific
functional divergence has been tested in Gu's sense** (scripts 73 and 74), which was the one way left
of asking the pocket question without dN/dS. Type-I finds real divergence between the giant-virus and
bacterial copies, θ_I = 0.16 to 0.21 with p down to 0.001, against a phage-versus-bacterial control
that is flat in every cell — and places none of it in the pocket: not one of the ten high-posterior
sites lies within 10 Å of the serine, the posterior shows no pocket/scaffold difference and no
distance trend, and the best-scoring pocket residue sits at under half the best-scoring scaffold
residue in every cell of the ladder. Type-II, the dimension that would speak most directly to a
changed substrate, could not be fitted at all, and the item above says so rather than counting it as
a negative. **Substrate
inference from the pocket has been tried and has failed in a way worth recording** (script 72): the
method validates at 97% on enzymes of known substrate, and still does not transfer, because the
pocket turns out to carry no substrate signal beyond the whole fold and the viral domains sit far
outside the range where the validation was measured. That is a stronger negative than declining to
run it would have been, and it moves the question from the analysis list to the bench. **The number of
acquisitions has been bounded** (script 71), and the bounding corrected a phrase this document itself
used: "45 maximal clades" is not "45 acquisitions", it is the count you get only when transfers out
of the giant-virus pool are forbidden. On event count alone the answer is 28 to 36, and the
single-capture reading is not the parsimonious one but the most expensive one in the table, at 155
events against 40. **The host side
has been searched** (script 69) and it did not divide the way the item assumed: the host genomes do
encode the fold, often a dozen copies of it, and yet every one of the 45 viral domains is closer to a
bacterium than to any of them. So the choice was not between an auxiliary metabolic gene and a novel
capability — it is an auxiliary metabolic gene *of bacterial provenance*, delivered into a cell that
already ran the same chemistry on its own eukaryotic genes, and built differently from them. The
Contrast-FEL companion to the giant-virus RELAX has run; its answer is in Section 3, and it
sharpened the conclusion rather than changing it. A cluster-aware resample for PF00905 was
**withdrawn as unnecessary**: every pool already holds one branch per nr85 cluster, so it would
return the set unchanged. A contig-length-matched resample was **superseded by a direct test**
(script 66), which is strictly better: matching discards data to create balance that turns out to
exist already, whereas the regression uses every branch and reports how far the estimate actually
moves. And the non-degenerate saturation check **has been run** (scripts 67 and 68): both tiers fit,
both put K above the full set's, and the item above has been rewritten into what is actually left,
which is a second sample rather than a second cut of this one.
