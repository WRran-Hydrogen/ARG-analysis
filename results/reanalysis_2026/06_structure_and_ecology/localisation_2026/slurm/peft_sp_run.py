"""Run PEFT-SP scripts/predict.py unmodified, redirecting its hard-coded torch.hub dir,
then attach sequence ids (predict.py writes rows in input order without ids)."""
import os, sys, runpy
import torch

P = "/gpfs/scratch/hcb24wcu/sbl_reanalysis/localisation_2026/peft_sp"
HUB = os.path.join(P, "torch_hub")
torch.hub.set_dir(HUB)
torch.hub.set_dir = lambda *_a, **_k: None   # predict.py calls set_dir('/home/zengs/...')

fasta_2line, out_csv = sys.argv[1], sys.argv[2]
extra = sys.argv[3:]
scripts = os.path.join(P, "repo", "scripts")
sys.path.insert(0, scripts)
# predict.py decodes cleavage sites with sp_tokens [3,7,11,15,19] (EXTENDED_VOCAB), but with
# --sp_region_labels the CRF emits SP_REGION_VOCAB states, for which the repo's own train.py uses
# [5,11,19,26,31] (SP_C, LIPO_CS, TAT_C, TATLIPO_CS, PILIN_P). Patch the decoder to use those, and
# save the raw per-residue state paths next to the output.
import numpy as np
import signalp6.utils as _u
_orig = _u.tagged_seq_to_cs_multiclass
REGION_SP_TOKENS = [5, 11, 19, 26, 31]
def _patched(tagged, sp_tokens=None):
    np.save(out_csv.replace(".csv", "_pos_preds.npy"), tagged)
    np.save(out_csv.replace(".csv", "_cs_repo_tokens.npy"), _orig(tagged, sp_tokens=sp_tokens))
    return _orig(tagged, sp_tokens=REGION_SP_TOKENS)
_u.tagged_seq_to_cs_multiclass = _patched
# predict.py never calls model.eval(), so dropout (LM output dropout, LoRA dropout 0.1) stays active and
# predictions vary between runs. Put every module in eval mode when it is moved to the device.
_orig_to = torch.nn.Module.to
def _to_eval(self, *a, **k):
    r = _orig_to(self, *a, **k)
    r.eval()
    return r
torch.nn.Module.to = _to_eval
sys.argv = [os.path.join(scripts, "predict.py"), "--data", fasta_2line, "--output_file", out_csv] + extra
runpy.run_path(sys.argv[0], run_name="__main__")
