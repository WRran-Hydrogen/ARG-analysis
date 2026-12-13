#!/usr/bin/env python3
"""Fold one shard of esmfold_input.faa with ESMFold (HF transformers EsmForProteinFolding).

One model per sequence, written as <str_id>.pdb with per-residue pLDDT in the B-factor column,
plus a per-shard TSV of mean/median pLDDT, pTM and runtime. Resumable: a sequence whose .pdb is
already non-empty is skipped, so a requeued array task picks up where it stopped.

Note on the B-factor scale: this writes pLDDT on the 0-100 scale. The superseded models in
data/structures/ProteinStructure/ carry it on the 0-1 scale, so never mix the two.

Usage: esmfold_worker.py <input.faa> <model_dir> <out_dir> <shard_index> <n_shards>
Sequences are assigned to shards round-robin, so every shard gets a mix of lengths and the
priority-1 sequences (which come first in the file) finish across all shards at about the time.
"""
import os
import sys
import time

import numpy as np
import torch
from transformers import AutoTokenizer, EsmForProteinFolding
from transformers.models.esm.openfold_utils.feats import atom14_to_atom37
from transformers.models.esm.openfold_utils.protein import Protein as OFProtein
from transformers.models.esm.openfold_utils.protein import to_pdb

CHUNK_SIZE = 64  # trunk attention chunking; keeps a 574-residue domain inside a 24 GB card


def read_fasta(path):
    out, sid, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if sid is not None:
                    out.append((sid, "".join(buf)))
                sid, buf = line[1:].split()[0], []
            elif sid is not None:
                buf.append(line)
    if sid is not None:
        out.append((sid, "".join(buf)))
    return out


def to_pdb_string(outputs, i=0):
    pos = atom14_to_atom37(outputs["positions"][-1], outputs)[i].cpu().numpy()
    np_out = {k: v[i].cpu().numpy() for k, v in outputs.items() if torch.is_tensor(v) and v.ndim >= 1}
    prot = OFProtein(
        aatype=np_out["aatype"],
        atom_positions=pos,
        atom_mask=np_out["atom37_atom_exists"],
        residue_index=np_out["residue_index"] + 1,
        b_factors=np_out["plddt"] * 100.0,  # HF returns 0-1; PDB B-factors carry pLDDT as 0-100
        chain_index=np_out["chain_index"] if "chain_index" in np_out else None,
    )
    return to_pdb(prot)


def main():
    faa, model_dir, out_dir, shard, n_shards = sys.argv[1:6]
    shard, n_shards = int(shard), int(n_shards)
    os.makedirs(out_dir, exist_ok=True)

    records = [r for k, r in enumerate(read_fasta(faa)) if k % n_shards == shard]
    todo = [(s, q) for s, q in records
            if not (os.path.exists(os.path.join(out_dir, s + ".pdb"))
                    and os.path.getsize(os.path.join(out_dir, s + ".pdb")) > 0)]
    print(f"shard {shard}/{n_shards}: {len(records)} assigned, {len(todo)} to fold", flush=True)
    if not todo:
        return

    if not torch.cuda.is_available():
        sys.exit("no CUDA device visible")
    print(f"device: {torch.cuda.get_device_name(0)}", flush=True)

    tok = AutoTokenizer.from_pretrained(model_dir)
    model = EsmForProteinFolding.from_pretrained(model_dir, low_cpu_mem_usage=True)
    model = model.cuda().eval()
    model.esm = model.esm.half()          # the frozen 3B language model in fp16
    torch.backends.cuda.matmul.allow_tf32 = True
    model.trunk.set_chunk_size(CHUNK_SIZE)

    stats_path = os.path.join(out_dir, f"plddt_shard{shard:02d}.tsv")
    new_file = not os.path.exists(stats_path)
    with open(stats_path, "a") as stats:
        if new_file:
            stats.write("str_id\tlength\tmean_plddt\tmedian_plddt\tmin_plddt\tfrac_plddt_ge70\tptm\tseconds\n")
        for n, (sid, seq) in enumerate(todo, 1):
            t0 = time.time()
            try:
                enc = tok([seq], return_tensors="pt", add_special_tokens=False)
                enc = {k: v.cuda() for k, v in enc.items()}
                with torch.no_grad():
                    out = model(**enc)
                pdb = to_pdb_string(out)
                # plddt is (batch, length, 37) on a 0-1 scale here; CA is atom 1. Rescaled to the
                # conventional 0-100 so the stats and the B-factor column agree.
                ca = out["plddt"][0, :, 1].cpu().numpy().astype(float) * 100.0
                ptm = float(out["ptm"].item()) if "ptm" in out else float("nan")
            except torch.cuda.OutOfMemoryError:
                torch.cuda.empty_cache()
                print(f"  OOM {sid} ({len(seq)} aa) -- left for a larger card", flush=True)
                stats.write(f"{sid}\t{len(seq)}\tNA\tNA\tNA\tNA\tNA\tOOM\n")
                stats.flush()
                continue
            with open(os.path.join(out_dir, sid + ".pdb"), "w") as fh:
                fh.write(pdb)
            dt = time.time() - t0
            stats.write(f"{sid}\t{len(seq)}\t{np.mean(ca):.2f}\t{np.median(ca):.2f}\t{np.min(ca):.2f}"
                        f"\t{np.mean(ca >= 70):.4f}\t{ptm:.4f}\t{dt:.1f}\n")
            stats.flush()
            if n % 10 == 0 or n == len(todo):
                print(f"  {n}/{len(todo)}  {sid}  {len(seq)} aa  "
                      f"pLDDT {np.mean(ca):.1f}  {dt:.1f}s", flush=True)
            del out
    print(f"shard {shard}: done", flush=True)


if __name__ == "__main__":
    main()
