# Localisation predictions: run notes (2026-12-02)

Input: `localisation_input.faa` (1,512 proteins, ids sbl00001..sbl01512) and
`localisation_input_manifest.tsv` (organism_mode: eukarya = 224 NCLDV, other = 1,288).
HPC working dir: `/gpfs/scratch/hcb24wcu/sbl_reanalysis/localisation_2026/` on hali.
Slurm scripts are in `slurm/` (copies of the ones submitted).

## DeepTMHMM

- Tool: DeepTMHMM 1.0, local academic package (not the biolib web client).
  Code and models: `/gpfs/home/hcb24wcu/Mock_lab/yao/xueqiong_tm/DeepTMHMM` (run from that dir; not modified).
  Env: micromamba `DEEPTMHMM` (Python 3.8.0, torch 1.5.0+cu92, fair-esm 0.4.0, numpy 1.23.4).
- Run on CPU (`compute`, 8 cores, 32 GB); the env's torch 1.5/CUDA 9.2 build is not usable on the current GPUs.
- Job 5243086 (16 cores, 2 days) was cancelled while pending (estimated start 5 Dec) and resubmitted as
  **job 5243924** (8 cores, 8 h): started 2026-12-02 21:59 on compute034.
- Outputs (`deeptmhmm/`): TMRs.gff3, predicted_topologies.3line, deeptmhmm_results.md, and the log with the
  progress bars stripped (`deeptmhmm_5243924.log`). This package wrote nothing to `probabilities/` (empty
  directory), so there are no per-residue probabilities. The ESM embeddings directory on hali (5.2 GB) was not copied back.
- STATUS: completed. See "DeepTMHMM result" below.

## PEFT-SP (signal peptides; stands in for SignalP 6)

- Repo: https://github.com/shuaizengMU/PEFT-SP, commit fedc350b8e0e3e4a6b45f62f5b67cdd920a25e42 (2024-10-22),
  cloned to `peft_sp/repo` on hali (unmodified).
- Env: `peft_sp/env` (micromamba prefix env; python 3.8.16, torch 2.0.1 (CUDA 11.7 wheel), transformers 4.29.0,
  peft 0.4.0, tokenizers 0.13.3, pytorch-lightning 2.0.9.post0, numpy 1.24.3, pandas 1.5.3, scipy 1.9.3).
  Lean env with only what prediction needs, not the full PEFT_SP_env.yaml.
- Model: **LoRA on ESM2-3B** (esm2_t36_3B_UR50D), released checkpoint `model/ESM2-3B/test_0_valid_1/model.pt`
  (the one used by the repo's run_prediction.sh). Settings: `--num_end_lora_layers 35 --num_lora_r 8 --num_lora_alpha 8
  --constrain_crf --average_per_kingdom --sp_region_labels --prompt_method NoPrompt --prompt_len 0`.
  - The checkpoint comes from the authors' SharePoint `model.zip` (51.7 GB, all CV folds and backbones). hali cannot
    reach SharePoint (TLS reset), so only this one member was pulled from the PC by HTTP range requests and streamed to
    hali. Inflated size 11,379,802,861 B; CRC32 84794ab7 matches the zip entry.
  - ESM2-3B base weights: fair-esm `esm2_t36_3B_UR50D.pt` + contact regression, in `peft_sp/torch_hub/checkpoints`.
- How predict.py behaves:
  - It reads the first 70 aa only (`--max_length 70` default).
  - It takes no kingdom/organism input (kingdom_ids=None), so organism_mode does not affect PEFT-SP.
  - The input must be a two-line FASTA. The headers are ignored, and the output rows follow input order; ids are
    re-attached by `slurm/peft_sp_postprocess.py`.
- Two problems in the released `scripts/predict.py`, worked around in the wrapper `slurm/peft_sp_run.py`
  (repo files untouched):
  1. **Cleavage-site decoding used the wrong label tokens.** predict.py uses sp_tokens [3,7,11,15,19]
     (EXTENDED_VOCAB). With `--sp_region_labels` the CRF emits SP_REGION_VOCAB states, for which the repo's own
     train.py uses [5,11,19,26,31] (SP_C, LIPO_CS, TAT_C, TATLIPO_CS, PILIN_P). With the repo tokens, Sec/SPI sites
     came out at residue 2–5 and every Sec/SPII site at 70. The wrapper decodes with the region tokens and also saves
     the raw per-residue state paths (`prediction_raw_pos_preds.npy`) and the repo-token sites (`*_cs_repo_tokens.npy`).
  2. **The model is never put in eval mode**, so dropout stays on and classes changed between runs (job 5243923
     and job 5243970 differed by a few sequences). The wrapper calls `.eval()` on every module when it is moved to
     the device.
- Final run: **job 5244007** (gpu partition, `--qos=gpu`, 1× Quadro RTX 6000, gpu node). Prediction runtime 167 s
  (≈3 min including model load).
  - Replicate job 5244008 gave identical per-residue paths, classes and cleavage sites. Only 11 rows differ, and only
    in the third decimal of a probability (0.999 vs 1.0, GPU float rounding).
  - Earlier runs, kept on hali only for the record: 5243915 (rejected: default QOS not allowed on gpu),
    5243923 (repo CS tokens, dropout on; local copy in `peft_sp/run1_repo_cs_tokens/`, do not use),
    5243970 (fixed CS, dropout on).
- Output: `peft_sp/peft_sp_predictions.tsv`, with columns seq_id, sp_type (repo name), sp_type_std (Sec/SPI,
  Sec/SPII, Tat/SPI, Tat/SPII, Sec/SPIII, NO_SP), cleavage_after_residue (1-based; -1 = none) and one probability per
  class. Raw files: `prediction_raw.csv`, `*_pos_preds.npy`, `peft_sp_5244007.log`, `replicate_5244008/`.
- Result (1,512): NO_SP 718, Sec/SPI 397, Sec/SPII 394, Tat/SPI 3.
  pseudoPBP (403): Sec/SPII 353, NO_SP 32, Sec/SPI 18. hydrolytic_ctrl (154): Sec/SPI 80, NO_SP 60, Sec/SPII 12,
  Tat/SPI 2. NCLDV (224): NO_SP 210, Sec/SPI 13, Sec/SPII 1. Sec/SPII +1 residue: C in 390/394.

## SignalP 6.0

- Not installed on hali (no signalp6 anywhere in the home dir, envs or modules), so the planned `signalp6/` local run
  was not done.
- Instead, with Yao's approval (2026-12-02 21:06), two subsets were submitted to the public DTU SignalP 6.0 web server
  (fast mode, short output, first 70 aa). Results are in `signalp6_web/`; job ids in `signalp6_web/jobs.tsv`.
  - A: 224 NCLDV, organism Eukarya, job 6B108864000C190F5207C066. Result: SP 18, OTHER 206.
  - B: 556 (other & pseudoPBP/hydrolytic_ctrl), organism Other, job 6B1088D4000C1993A3AD3593. Result: LIPO 361,
    SP 99, TAT 2, OTHER 94.
  - The server allows one queued job per site, so B was submitted after A finished.
- Summaries: `signalp6_web/SignalP6_summary_by_set.tsv` and `signalp6_web/SignalP6_Nterm_completeness.tsv`.
- Agreement with PEFT-SP on the 780 web-run sequences: same class for 768/780 (98.5%).
  - Disagreements: SignalP Sec/SPI → PEFT Sec/SPII 5; Sec/SPI → NO_SP 4; NO_SP → Sec/SPI 3.
  - Cleavage site identical in 468 of 471 same-class SP calls (the other 3 are off by 3 residues).

## DeepTMHMM result

- Job 5243924 COMPLETED 2026-12-03 00:22 (elapsed 2 h 23 min, predict.py runtime 8,585 s, MaxRSS 6.4 GB).
  All 1,512 sequences predicted.
- Summary script: `deeptmhmm_summarise.py`, run from the repo root with WSL Python.
  - It writes `deeptmhmm/DeepTMHMM_per_sequence.tsv`: class, TM count, first TM span, SP end and mmseqs85 cluster.
  - It writes `deeptmhmm/DeepTMHMM_summary_by_set.tsv`.
- Overall: SP 905, SP+TM 12, TM 170, GLOB 425 (207 TM helices, 0 TM beta).

| set | n | SP | SP+TM | TM | GLOB |
|---|---|---|---|---|---|
| pseudoPBP | 403 | 374 | 0 | 4 | 25 |
| hydrolytic_ctrl | 154 | 149 | 0 | 0 | 5 |
| NCLDV_SBLonly | 222 | 35 | 2 | 8 | 177 |
| nr85, all | 889 | 409 | 12 | 165 | 303 |
| nr85: SBL domain only | 626 | 338 | 11 | 22 | 255 |
| nr85: Cell-wall synthesis (PBP) | 162 | 20 | 0 | 132 | 10 |
| nr85: Verified hydrolytic SBL | 26 | 25 | 0 | 0 | 1 |
| nr85: Other fusion | 31 | 21 | 1 | 1 | 8 |
| nr85: Virion structure | 31 | 1 | 0 | 7 | 23 |
| nr85: Cell-surface binding | 5 | 4 | 0 | 0 | 1 |
| nr85: Lysis / PG hydrolysis | 4 | 0 | 0 | 1 | 3 |
| nr85: Signalling / sensor | 4 | 0 | 0 | 2 | 2 |

- **Signal-anchor controls (PF13354_v85_00016, 42 sequences, all in hydrolytic_ctrl): not called TM.**
  - DeepTMHMM calls all 42 SP (cleaved), with the signal region ending at residue 26 or 27, and finds no TM helix.
  - PEFT-SP calls all 42 NO_SP. The SignalP 6 web run calls them OTHER (checked in 3, P(OTHER) about 0.93).
  - The N-terminus is a hydrophobic stretch at about 9–27 with no cleavage motif. This is the uncleaved signal-anchor
    pattern, and DeepTMHMM absorbs it into its SP class.
  - So DeepTMHMM "SP" counts include signal anchors. They need the PEFT-SP / SignalP call alongside to tell them apart.
- **NCLDV_SBLonly:** mostly GLOB (177/222).
  - All 10 TM or SP+TM proteins have exactly one TM.
  - Only 2 of them (sbl01034, sbl01043) have it at the N-terminus (residues 8–28). The others are internal or
    C-terminal (e.g. 274–283 in three 568-aa proteins, 414–436 in the two SP+TM proteins).
- **Agreement with PEFT-SP (all 1,512):**
  - DeepTMHMM GLOB: 424/425 are PEFT NO_SP.
  - DeepTMHMM SP: 384 Sec/SPI, 391 Sec/SPII, 3 Tat/SPI and 127 NO_SP. The NO_SP group includes the 42 signal anchors.
  - DeepTMHMM TM: 166/170 are PEFT NO_SP.
  - pseudoPBP: of DeepTMHMM's 374 SP calls, PEFT gives Sec/SPII 353, Sec/SPI 18 and NO_SP 3. DeepTMHMM has no lipoprotein class.
