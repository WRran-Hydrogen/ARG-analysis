# Fig. 4D oligomer test: predictions fixed before the AlphaFold 3 trimer models exist

Written 2026-11-30, before any job of `../af3_server_inputs/AF3_Server_Trimer_jobs.json` was submitted. Jobs are
built by `scripts/local_analysis/30_build_af3_trimer_jobs_2026.py`, which writes the manifest
`AF3_Server_Trimer_Job_Manifest_2026.tsv` next to them. Everything below is fixed now. The analysis script, written
after the download, implements these definitions and may not change a threshold, a site set or a reading.

## Why this test

The monomer test (`../panelB_site_patches/Fig4B_Frozen_Predictions_2026.md`, addendum) found that lower_in_test sites
are not enriched at the SBL-partner interface (P1 fails, p = 0.28). The partner domains of the PF00144 virion-fusion
proteins are phage tail / spike CBMs. Tail fibres and spikes are commonly trimeric, so monomer models cannot show
interfaces between protomers, and a trimer could also bury an active-site cleft that a monomer leaves open. The
question here is narrow: does AF3 assemble these proteins as trimers, which domains make the contacts, and does the
cleft stay open. The test is not expected to rescue P1: 39 of the 52 lower_in_test sites form a connected network
through the domain core, so they cannot all sit at an oligomer interface.

## Jobs (AF3 Server, protein chain count = 3, server-drawn seed, 5 models each)

| job | role | chain | tokens | monomer model (Fig4D_Model_Summary_2026.tsv) |
|---|---|---|---|---|
| F4T_PF00144_VF_01_..._x3 | test | full length, 626 aa; SBL 83-410, Phage_tail_CBM 435-624 | 1,878 | pTM 0.71, inter-domain PAE median 18 A, 1 confident contact |
| F4T_PF00144_VF_06_..._x3 | test | full length, 657 aa; SBL 83-422, Phage_tail_CBM 463-656 | 1,971 | pTM 0.82, PAE 8 A, back-side docking (30 confident contacts) |
| F4T_PF00144_VF_09_..._x3 | test | full length, 940 aa; SBL 80-406, Phage_tail_CBM 449-639, Gly_rich_2 714-933 | 2,820 | pTM 0.59, back-side docking (24 confident contacts) |
| F4T_PF00144_VF_15_..._x3 | test | full length, 1,222 aa; Phage_spike_CBM 415-601, Gly_rich_2 617-782, SBL 832-1163 | 3,666 | pTM 0.39, PAE 30 A, no contact |
| F4T_CTRL_R61_1cef_x3 | negative control | R61 DD-peptidase, 1cef chain A 1-347 (monomeric enzyme, HxG lineage of PF00144) | 1,041 | not run |
| F4T_CTRL_VF_06_SBLonly_x3 | control | VF_06 residues 73-432 (SBL envelope +/- 10) | 1,080 | not run |

## Definitions

- Model: model_0 (top ranked) for contacts and geometry. Confidence scores come from `summary_confidences_0..4`.
- Trimer supported: model_0 ipTM >= 0.6, AND at least 3 of the 5 models have ipTM >= 0.6, AND each of the three
  chain pairs has at least one confident inter-chain contact. A confident contact is a heavy-atom pair <= 5 A
  between two chains with pair PAE < 10 A; pair PAE is the mean of PAE[i,j] and PAE[j,i], as in panel D.
- Control calibration: if the R61 control reaches ipTM >= 0.6 (model_0), AF3 is assembling a trimer that does not
  exist. A test protein then counts as supported only if its model_0 ipTM is at least 0.2 above the R61 value.
- SBL region: Pfam envelope of the SBL domain extended by 10 residues on each side (the envelope-flank residues
  belong to the SBL fold; see the panel D addendum). Everything else in the chain is partner / linker.
- Interface residue: a residue with at least one confident inter-chain contact.
- Catalytic Ser: HMM column 54 of PF00144, found by hmmalign of each protomer's SBL region to the family HMM, as in
  panel D. Cleft occluded: a heavy atom of another chain within 10 A of the Ser OG, with pair PAE < 10 A between
  that residue and the Ser.
- Site set for T4: PF00144_VirionFusion_bact lower_in_test, q < 0.1, mapped on 1cef (52 sites; the codon-box flag
  removes none of them). The 8 within-viral lower_in_test sites (PF00144_VirionFusion: HMM cols 13, 59, 72, 165,
  179, 291, 292, 308) are listed descriptively.

## Predictions

- T1 (assembly): at least 3 of the 4 test proteins form a supported trimer.
- T2 (what holds it together): in every supported trimer, at least 70% of interface residues lie outside the SBL
  region, i.e. the CBM / linker / Gly_rich_2 parts make the trimer.
- T3 (cleft): in every supported trimer, no protomer has an occluded cleft.
- T4 (selection, secondary): lower_in_test sites are not enriched among SBL interface columns. Tested with the
  panel D statistic (mean interface frequency of the sites against 10,000 RSA x rate stratified draws on 1cef,
  seed 20261130, one-sided) only if the supported trimers together have at least 10 distinct SBL interface columns.
  Otherwise it is reported descriptively.
- C1: the R61 control is not a supported trimer (model_0 ipTM < 0.6).
- C2: the VF_06 SBL-only control is not a supported trimer.

## Reading, fixed in advance

| outcome | reading |
|---|---|
| T1, T2, T3 hold; C1, C2 hold | AF3 supports a CBM-driven trimer with the SBL domains outside the interface and their clefts open. Fig 4D may show it as a model-based assembly, not as an observed structure. |
| T1 holds, T2 fails | the SBL domain takes part in the trimer interface. Check T3; if a cleft is occluded, P3 ("the partner does not cover the cleft") must be qualified for oligomers. |
| T1 fails | AF3 gives no support for a trimer; Fig 4D stays with the monomer models and states that the oligomer state is untested. |
| C1 fails and no test protein exceeds the control by 0.2 | AF3 does not separate real from forced trimers here; no oligomer claim is made. |
| C2 fails | the SBL domain alone assembles in AF3; report it, and treat T2 with caution. |
| T4 enriched | reported as a secondary result only; it does not reverse P1, which was tested on the monomer models. |

Known limitations, stated now: AF3 ipTM falls when a chain has long disordered parts (VF_09 and VF_15 carry about
170-220 residues of Gly_rich_2), which works against T1 for those two. Five models from one server seed per job are a
small sample. The four test proteins are related virion-fusion proteins, not four independent observations.

## Addendum after the test (2026-12-01; everything above is unchanged)

Downloaded 2026-12-01 (`af3_server_results/folds_2026_12_01_00_49.zip`); analysis
`scripts/local_analysis/38_fig4_panelD_trimer_test_2026.py`, report `Fig4D_Trimer_Report_2026.txt`.

- C1 holds (R61 model_0 ipTM 0.14) and C2 holds (VF_06 SBL-only 0.20), so the 0.6 threshold applies unchanged.
- T1 fails: no test protein forms a supported trimer. Model_0 ipTM: VF_01 0.19, VF_06 0.25, VF_09 0.21, VF_15 0.43.
  VF_01, VF_06 and VF_09 have no confident inter-chain contact at all. T2 and T3 do not apply; T4 has no SBL
  interface column. No catalytic Ser has a confidently placed atom of another chain within 10 A.
- Reading, as fixed above: AF3 gives no support for a trimer, so Fig 4D stays with the monomer models and states that
  the oligomer state is untested.
- Descriptive only (not a prediction, and below the frozen threshold): VF_15 has 889 confident inter-chain contact
  pairs in all three chain pairs (chain-pair PAE minimum 3.6-4.0 A). All 558 interface residues lie outside the SBL
  region: residues 54-415 (no Pfam annotation) and the Phage_spike_CBM (415-566), median pair PAE 6 A. The SBL domains
  are not placed relative to anything (median PAE 31 A to the other chains and to their own N-terminal part). This
  matches the limitation stated above (unplaced parts lower ipTM), but under the frozen rule it is not a supported
  trimer, and it is reported only as an N-terminal assembly with the SBL domains unplaced.
