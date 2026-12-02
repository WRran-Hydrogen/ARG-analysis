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
sys.argv = [os.path.join(scripts, "predict.py"), "--data", fasta_2line, "--output_file", out_csv] + extra
runpy.run_path(sys.argv[0], run_name="__main__")
