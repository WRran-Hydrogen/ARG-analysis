# Fig. 4B → 4D: predictions fixed before the AlphaFold 3 models exist

Written 2026-11-30, before any AF3 Server job of `af3_server_inputs/` was downloaded. Inputs: Contrast-FEL sites
of commit 60c319f (`Architecture_ContrastFEL_Sites_2026.tsv`, unchanged since), single-domain tests in
`Fig4B_Site_Patch_Summary_2026.txt` and `Fig4B_Site_Patch_Summary_CommonAnchors_2026.txt`.

## What the single-domain tests showed (none of the 8 primary tests survives BH; min q = 0.13)

- No robust 3D patch. PF00144 vs bacteria lower_in_test: stratified p = 0.044 on 1cef, but 0.17 / 0.23 on
  1bls / 1ei5, and 0.37 under the circular-shift null, so the apparent clustering comes from runs of adjacent sites.
  higher_in_test: p = 0.022 / 0.0002 / 0.60 across the three references, 0.094 circular shift: unstable.
  The "largest component" in `Fig4B_Predicted_Interface_Patches_2026.tsv` holds 39 of 52 lower_in_test sites,
  i.e. it percolates through the domain and is not a patch; it is kept as a site list only.
- Weak, consistent trend: lower_in_test sites lie closer to the SBL-domain termini than matched sites
  (common anchors: PF00144 median 23.4 vs 26.0 Å, p = 0.066 / 0.12 / 0.048; PF13354 18.6 vs 24.6 Å,
  p = 0.051 / 0.068 / 0.14). higher_in_test sites do not (p 0.53-0.94).
- PF13354 fused higher_in_test sites lie near the catalytic Ser (median 12.2 vs 16.6 Å, p = 0.021 / 0.057 / 0.010)
  and include the catalytic residues themselves: S70 (SxxK), S130 (SDN), D233 (next to KTG), N214. They are
  invariant on the bacterial reference branches (omega 1e-7 to 1e-9) and variable on the fused branches
  (omega 0.05-0.28). This matches the K-I-G motif 3 of all PF13354 virion-fusion tips.

Caveat for every PF00144 statement: the 52 lower_in_test sites come from the comparison with bacterial relatives,
so they mix the viral-vs-bacterial contrast with the fusion contrast. The within-viral comparison has only 8 sites.

## Predictions to test on the full-length AF3 models (panel D)

Interface = SBL-domain residues with any heavy atom within 5 Å of a partner-domain heavy atom in the top-ranked
model, counted only where the inter-domain PAE for that residue pair is < 10 Å. Sites are matched by HMM column
(hmmalign of each model's SBL domain to the family HMM), and the null is the same RSA x rate stratified draw.

1. P1 (main): PF00144 virion-fusion models. lower_in_test sites (q < 0.1, vs bacteria) are enriched among interface
   residues. Supports the "new interface constraint" reading of Fig. 3 if the one-sided p < 0.05.
2. P2: higher_in_test sites of the same comparison are not enriched at the interface (their 11-site component
   Q74, L75, L254-G281 on 1cef is far from both termini, median 28 Å).
3. P3: PF13354 TMP-window models. The partner (endolysin / M23 / lysozyme) does not cover the active-site cleft,
   and residues 70, 130, 214, 233 (Ambler numbering via HMM columns 42, 103, 185, 203) are not at the interface.
   This separates "catalytic decay" (expected) from "occlusion by the partner" (alternative).
4. Layout check: 17 of 22 PF00144 virion-fusion Test tips carry the partner C-terminal of the SBL domain,
   4 N-terminal, 1 both. P1 is tested on all models and on the C-terminal-layout models alone.

A failure of P1 is reported as such: the selection shifts would then not be explained by the fusion interface.

## Addendum after the test (2026-11-30; the predictions above are unchanged)

Outcome on the 39 AF3 models (`../panelD_interfaces/Fig4D_Prediction_Report_2026.txt`): P1 fails (p = 0.28; C-terminal
layout 0.33), P2 holds, P3 holds (no confident SBL-partner contact in any PF13354 TMP-window model).

Correction to the "catalytic decay" reading above. S70 (HMM col 42) and S130 (col 103) are Ser in all 44 sequences of
PF13354_Fused. Their higher_in_test call comes from serine codon-box switching (AGY <-> TCN): reference tips mostly
AGY (col 42: 25/30; col 103: 28/30), Test tips mostly TCN (11/14 and 9/14). Under the MG94 single-nucleotide model an
AGY <-> TCN change passes through a non-synonymous intermediate (Thr or Cys), so it registers as beta > 0 at an
amino-acid-invariant site. The same artefact affects PF00144_VirionFusion_bact col 54 (catalytic Ser, higher_in_test,
q = 0.005) and PF00905_CompletePBP col 44 (lower_in_test). No other significant site in any set is amino-acid
invariant. Real amino-acid changes among the PF13354 higher_in_test sites: col 185 (N214 in 1blp/1bue; Q in 25/30
reference tips -> T/S/N in Test) and col 203 (D233 in the crystals; E in 25/30 reference tips -> G in 9/14 Test).
With cols 42 and 103 removed, the PF13354 higher_in_test sites are no longer nearer the Ser (two-sided p = 0.31 /
0.31 / 0.23 on 1bue / 1blp / 1axb, was 0.023 / 0.062 / 0.011). Other panel B results are unchanged by the removal.

AF3 catalytic geometry (model_0, SBL domain mapped by HMM column): PF13354 virion-fusion models keep crystal-like
Ser OG-Lys NZ (median 3.34 A), Ser OG-S130 OG (3.08 A), Ser pLDDT 91.9; PF00144 virion-fusion likewise (2.91 A,
Ser OG-Tyr OH 2.98 A, pLDDT 95.2). Predicted geometry follows the fold and templates, so it shows the machinery is
compatible with the sequence, not that the enzyme is active.

## Addendum 2 (2026-12-01; everything above is unchanged)

Superseding run: `../panelD_af3_interface/` (`35_fig4_panelD_af3_interface_test_2026.py`; same frozen interface definition, identical interface residues). Wording for reporting: P1 is **not supported** (no evidence of enrichment, rather than evidence against it): all PF00144 virion-fusion models, observed / null interface hits 1.28, 95% CI 0.23-2.31 (two-level bootstrap of models and sites), permutation p = 0.29; C-terminal layout 1.24 (0.08-2.39), p = 0.32. P2 holds (0.17, 0.00-0.99, p = 0.84).
