# The pocket definition change: what to write, and what to re-make

**For Yao.** This is a draft to take from, not a change to the manuscript — nothing in the
paper's text has been edited. It records the decision, gives a Methods paragraph and the
Results sentences that move, and lists every file and figure the switch touches, marked by
who owns it.

Status: **2026-12-31**, written against the panels re-run on this date. Every panel listed
below has now been re-run under both rules; there are no pending cells. The RELAX ten-start
audit is still on the cluster and is a separate matter from the pocket.

---

## 1. The decision, in one line

> A column is in the catalytic pocket when **any of its heavy atoms lies within 10 Å of
> the catalytic serine's OG** in the reference crystal. For PF00144 on 1BLS that is **34
> of 318 mapped columns**, and it contains **all ten** catalytic motif columns.

The C-alpha rule the selection panels used before — C-alpha within 10 Å of the serine's
C-alpha, 21 columns — is kept as a **declared sensitivity analysis**, one of eleven, and is
reproducible in every script with `POCKET_DEF=ca10`.

## 2. Why the change was necessary

The project was carrying two pockets and had not noticed. Figure 4A's lDDT panel
(`37_fig4_pocket_scaffold_lddt_2026.py`) always used the side-chain rule; every selection
and divergence panel used the C-alpha rule. Both were described as "the 10 Å pocket".

The C-alpha rule is wrong on its own terms, and the way it is wrong is diagnostic rather
than marginal:

| Family | HMM col | Residue | What it is | CA–CA | heavy → Ser OG |
|:---|---:|:---|:---|---:|---:|
| PF00144 | 144 | **Tyr150** | **general base of class C β-lactamases** | 10.69 Å | **2.92 Å** |
| PF00144 | 145 | Ala151 | motif 2 | 10.16 Å | 8.06 Å |
| PF13354 | 140 | Asp168 | omega loop (E166 loop) | 11.20 Å | 9.88 Å |

Tyr150's backbone is outside a 10 Å C-alpha pocket while its side chain sits at
hydrogen-bonding distance from the nucleophile. A C-alpha rule asks where a residue's
backbone is; catalysis happens where its side chain points. **The published 21-column
pocket excluded part of the catalytic machinery it was built to isolate**, and HMM 145 was
scored as scaffold on a margin of 0.16 Å. The same defect appears independently in
PF13354, so it is not a PF00144 quirk.

Three things that should be said plainly rather than smoothed over:

1. **The switch costs significance.** The tdg09 pocket-vs-scaffold gap in the primary
   contrast is p = 0.0057 under the C-alpha rule and **p = 0.027** under the side-chain
   rule. The enzymologically correct definition is the weaker one. Reporting the stronger
   number from a rule that excludes the general base would not have been defensible.
2. **The two partitions are not nested.** Switching gains 15 columns and *drops* 2 (HMM 59
   and 293: backbone near the serine, side chain pointing away). This is a different
   partition, not a wider one.
3. **Nothing about the result depends on where the boundary sits.** The pocket was re-drawn
   eleven ways (CA 6/8/9/10/11/12/14 Å, side-chain to OG, heavy-to-heavy, CA10 ∪ motif,
   motif alone) and the primary contrast holds under all eleven, p from 3.4e-4 to 0.042,
   while both controls stay flat under all eleven. It is strongest when the pocket is cut
   down to the ten catalytic motif columns alone (0.200 vs 0.713, p = 0.0012), which is the
   opposite of what a boundary artefact does. **That sweep is now a supplementary figure in
   its own right**, not a footnote.

## 3. Methods paragraph (draft to take from)

> **Definition of the catalytic pocket.** Alignment columns were partitioned into pocket
> and scaffold on the reference crystal of each family (PF00144, 1BLS *Enterobacter
> cloacae* P99; PF00905, 1K25; PF13354, 1BUE), through the HMM-column-to-residue mapping
> built once and used throughout. A column was assigned to the pocket when any heavy atom
> of its reference residue lay within 10 Å of the Oγ of the catalytic serine, identified
> independently as the HMM-anchored SXXK serine (PF00144 Ser64, the known nucleophile of
> P99 AmpC). This gives 34 of 318 mapped columns for PF00144, 30 of 256 for PF00905 and 40
> of 249 for PF13354, in each case containing every catalytic motif column. A side-chain
> criterion was used rather than a Cα criterion because catalysis is side-chain chemistry:
> under a 10 Å Cα rule, Tyr150 — the general base of class C β-lactamases, whose hydroxyl
> lies 2.92 Å from the Ser64 Oγ — falls outside the pocket, as does Asp168 of the PF13354
> omega loop. Because any such threshold is arbitrary, the partition was re-drawn under
> eleven definitions spanning Cα cut-offs of 6–14 Å, two side-chain criteria, and the
> catalytic motif columns alone, and every pocket-versus-scaffold test was repeated under
> each (Supplementary Fig. S*n*); the Cα 10 Å partition used in earlier drafts is one of
> these. Distances were recomputed from the deposited coordinates and reproduced the
> archived values to 0.0000 Å across all mapped columns of all three families.

## 4. Results sentences that move

| Panel | Old (Cα, 21 columns) | New (side chain, 34 columns) |
|:---|:---|:---|
| tdg09, pocket vs scaffold median −log10 *p*, NCLDV vs bacterial | 0.278 / 0.721, **p = 0.0057** | 0.516 / 0.728, **p = 0.027** |
| the same, after bootstrap calibration | — | 0.323 / 0.466, **p = 0.025** |
| tdg09, the same, NCLDV vs phage | 0.750 / 0.651, p = 0.71 | 0.850 / 0.640, p = 0.15 |
| tdg09, the same, **phage vs bacterial (control)** | 0.498 / 0.510, p = 0.51 | 0.559 / 0.507, **p = 0.94** |
| tdg09 pocket columns scored, primary contrast | 19 of 21 | **31 of 34** |
| tdg09 significant sites inside the pocket, primary contrast | 0 of 6 | **0 of 6** |
| tdg09 significant sites inside the pocket, NCLDV vs phage | 1 of 19 | 3 of 19 |
| Contrast-FEL differing sites inside the pocket, primary contrast | 0 of 8, Fisher p = 1.00 | **0 of 8, Fisher p = 0.61** |
| Gu type-I, pocket columns scored per occupancy rung | 2 / 11 / 11 / 18 of 21 | **6 / 15 / 15 / 23 of 34** |

Three things to read out of that table.

**The primary result weakens but holds**, and the controls go the right way: the
phage-vs-bacterial control becomes *flatter* under the new rule (p 0.51 → 0.94), which is
what should happen if the pocket signal is real and the control has none.

**The central negative gets stronger, not weaker.** Zero differing Contrast-FEL sites and
zero significant tdg09 sites inside the pocket now means zero out of a 34-column pocket
rather than a 21-column one — a wider target, the same empty result. That is why the
Contrast-FEL Fisher p moves from 1.00 to 0.61: finding none is more surprising when more
was expected.

**The NCLDV-vs-phage contrast gains pocket hits** (1 → 3 for tdg09, 1 → 2 for
Contrast-FEL). Those are columns the Cα rule had excluded, HMM 145 among them — the one
that was scored as scaffold on a margin of 0.16 Å. This is the switch working as intended,
and it means the giant-virus-versus-phage comparison now has *more* pocket signal than
before, which should be said rather than left for a reader to notice.

A second change, independent of the pocket but landing in the same sentences: tdg09's
per-site *p*-values are now calibrated against a parametric bootstrap of its own null
rather than read off chi-square. **Significant sites at q < 0.2 in the primary contrast go
from 6 to 1**, and the survivor sits at q = 0.192. Any sentence that counts shifted sites
has to go. The pocket-vs-scaffold comparison is unaffected, because a uniform
miscalibration cannot create a difference *between* two groups of sites in the same run —
which is why that comparison, not the counts, was always the load-bearing reading.

## 5. What has to be re-made

**Done — switched and re-run:**

| File | What it feeds |
|:---|:---|
| `79_pocket_definition_primary_2026.py` | new: the single partition table every panel joins |
| `74_map_gu_divergence_to_pocket_2026.py` | Gu type-I/II pocket tests |
| `76_map_tdg09_to_pocket_2026.py` | tdg09 pocket tests, site table |
| `65_summarize_carrier_strata_hyphy_2026.R` | carrier-stratified Contrast-FEL pocket test |
| `81_calibrate_tdg09_bootstrap_2026.py` | new: calibrated tdg09 *p*-values |

**Already consistent — no change needed.** These were using the side-chain rule all along,
which is why the inconsistency was invisible:

`37_fig4_pocket_scaffold_lddt_2026.py` (Fig. 4A), `53_pocket_lddt_anchor_groups_2026.py`,
`05_plot_fig4_structure_cooption_2026.R`.

**Yours to change — I have not touched them, because you have uncommitted edits in all
three:**

| File | Line | What it feeds |
|:---|---:|:---|
| `19_summarize_architecture_hyphy_2026.R` | 263 | `Architecture_ContrastFEL_Pocket_2026.tsv` → **Fig. 3 panel D** |
| `03_plot_fig3_selection_architecture_2026.R` | 577, 695 | Fig. 3D axis label and panel header still say "< 10 Å" |
| `09_plot_figS_relax_omega_sensitivity_2026.R` | 314 | pocket colour rule in the RELAX omega supplementary |

In each case the change is the same shape as the one made in script 65: join
`functional_divergence/PerSite_PocketDefinitions_2026.tsv` on `(family, hmm_col)` and read
`pocket_primary`, instead of thresholding `ref_dist_ser_A`. The label text needs to become
"catalytic pocket (any heavy atom ≤ 10 Å of Ser Oγ)" or similar.

**Unclear owner — new, untracked, not touched:**

`57_test_pseudopbp_neutrality_and_aa_spatial_2026.py` line 302, `"near": float(dist) < 10.0`,
which drives the dS-free amino-acid spatial inversion test. If that test is going in the
paper it needs the same switch; if it is exploratory, leave it.

**Carry the distance but apply no threshold — nothing to do:** scripts 21, 36, 55, 56.
