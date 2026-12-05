#!/usr/bin/env python3
"""Motif residues and catalytic-site constraint for architecture classes that the codon alignment cannot cover.

scripts/local_analysis/20_architecture_class_site_conservation_2026.R works from the family codon alignments. Reference
sequences without a nucleotide record are absent from those (33 of the 37 bacterial hydrolytic PF00905 tips, the
class D / OXA references), so that class and its viral counterpart are missing from
Architecture_Class_Motif_Residues_2026.tsv and Architecture_Class_Site_Constraint_2026.tsv. This script computes the
same two tables from the protein alignment of the v2 trees (results/reanalysis_2026/03_primary_trees/v2_anchors/alignments/<family>.v2.hmm_out.fa: same
HMM match columns as the codon alignment, checked here on the shared sequences) for every family x domain x state
group of the hydrolytic class that the main tables lack (any n >= 1 for the residues; n >= 8 for the constraint,
rarefied to 8 sequences, 500 draws, as in the R script). Tips flagged asr_exclude are left out.

Output: results/reanalysis_2026/05_selection_pressure/architecture_sets/Architecture_Class_Motif_Residues_Extra_2026.tsv
        results/reanalysis_2026/05_selection_pressure/architecture_sets/Architecture_Class_Site_Constraint_Extra_2026.tsv
Usage:  python scripts/local_analysis/22_architecture_class_motif_residues_extra_2026.py [--check]
        --check also recomputes the constraint of groups present in the main table and prints both values
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; _m = _il.import_module("21_persite_omega_by_carrier_2026"); CODON_TABLE, read_fasta = _m.CODON_TABLE, _m.read_fasta  # noqa: E402

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
SEL = RES / "05_selection_pressure"
ARCH = SEL / "architecture_sets"
ASR = RES / "06_structure_and_ecology" / "asr_architecture"
ALN = BASE / "results" / "reanalysis_2026" / "03_primary_trees" / "v2_anchors" / "alignments"
FAMILIES = ["PF00144", "PF00905", "PF13354"]
STATES = ["Hydrolytic"]
N_RARE, N_DRAW, MIN_OCC = 8, 500, 0.5
AA = set("ACDEFGHIKLMNPQRSTVWY")


def entropy(col: np.ndarray) -> float:
    v = [c for c in col if c in AA]
    if not v:
        return float("nan")
    n = len(v)
    return -sum(k / n * math.log2(k / n) for k in Counter(v).values())


def constraint(mat: np.ndarray, motif_idx: list[int], rng) -> dict:
    occ = np.array([np.mean([c in AA for c in mat[:, j]]) for j in range(mat.shape[1])])
    bg_idx = [j for j in range(mat.shape[1]) if j not in set(motif_idx) and occ[j] >= MIN_OCC]
    hm, hb = [], []
    for _ in range(N_DRAW):
        sub = mat[rng.choice(mat.shape[0], N_RARE, replace=False)]
        hm.append(np.nanmean([entropy(sub[:, j]) for j in motif_idx]))
        hb.append(np.nanmean([entropy(sub[:, j]) for j in bg_idx]))
    hm, hb = np.array(hm), np.array(hb)
    r = hm / hb
    q = lambda x: [round(float(v), 4) for v in (x.mean(), np.quantile(x, 0.025), np.quantile(x, 0.975))]
    (a, al, ah), (b, bl, bh), (c, cl, ch) = q(hm), q(hb), q(r)
    return {"n_rarefied": N_RARE, "n_motif_cols": len(motif_idx), "n_background_cols": len(bg_idx), "H_motif": a,
            "H_motif_lo": al, "H_motif_hi": ah, "H_background": b, "H_background_lo": bl, "H_background_hi": bh,
            "constraint": c, "constraint_lo": cl, "constraint_hi": ch}


def main() -> None:
    check = "--check" in sys.argv
    rng = np.random.default_rng(20261205)
    resid = pd.read_csv(ARCH / "Architecture_Class_Motif_Residues_2026.tsv", sep="\t")
    cons = pd.read_csv(ARCH / "Architecture_Class_Site_Constraint_2026.tsv", sep="\t")
    have_r = set(zip(resid.family, resid.domain, resid.state))
    have_c = set(zip(cons.family, cons.domain, cons.state))
    motif_cols = resid.drop_duplicates(["family", "hmm_col"])[["family", "motif_block", "hmm_col"]]
    r_rows, c_rows = [], []
    for fam in FAMILIES:
        prot = dict(read_fasta(ALN / f"{fam}.v2.hmm_out.fa"))
        cod = dict(read_fasta(SEL / "codon_alignments" / f"{fam}.full.hmm_codon.fna"))
        shared = [u for u in cod if u in prot]
        tr = lambda s: "".join(CODON_TABLE.get(s[i:i + 3].upper(), "-") for i in range(0, len(s), 3))
        bad = sum(tr(cod[u]).replace("*", "-") != prot[u].upper().replace("X", "-").replace("*", "-") for u in shared)
        print(f"{fam}: {len(shared)} sequences in both alignments, {bad} with a different translation")
        if bad > 0.01 * len(shared):
            raise SystemExit(f"{fam}: protein and codon alignments do not share their columns")
        tips = pd.read_csv(ASR / f"{fam}_tip_states.tsv", sep="\t")
        tips = tips[tips["asr_exclude"].astype(str).str.lower() != "true"]
        mc = motif_cols[motif_cols.family == fam].sort_values("hmm_col")
        for (dom, st), g in tips.groupby(["domain", "state"]):
            ids = [u for u in g["tip"] if u in prot]
            if not ids:
                continue
            mat = np.array([list(prot[u].upper()) for u in ids])
            if st in STATES and (fam, dom, st) not in have_r:
                for _, m in mc.iterrows():
                    cnt = Counter(c for c in mat[:, m.hmm_col - 1] if c in AA)
                    n = sum(cnt.values())
                    top, k = cnt.most_common(1)[0]
                    r_rows.append({"family": fam, "domain": dom, "state": st, "n_tips": len(ids),
                                   "motif_block": m.motif_block, "hmm_col": m.hmm_col, "n_residues": n,
                                   "top_residue": top, "top_freq": round(k / n, 3),
                                   "composition": ";".join(f"{a}:{v}" for a, v in cnt.most_common())})
            new_c = st in STATES and (fam, dom, st) not in have_c
            if len(ids) >= N_RARE and (new_c or (check and (fam, dom, st) in have_c and len(ids) < 400)):
                res = constraint(mat, [c - 1 for c in mc.hmm_col], rng)
                if new_c:
                    c_rows.append({"family": fam, "domain": dom, "state": st, "n_tips": len(ids), **res})
                else:
                    old = cons[(cons.family == fam) & (cons.domain == dom) & (cons.state == st)].iloc[0]
                    print(f"  check {fam} {dom} {st}: n {len(ids)} vs {old.n_tips}; constraint {res['constraint']} "
                          f"vs {old.constraint}")
    pd.DataFrame(r_rows).to_csv(ARCH / "Architecture_Class_Motif_Residues_Extra_2026.tsv", sep="\t", index=False)
    pd.DataFrame(c_rows).to_csv(ARCH / "Architecture_Class_Site_Constraint_Extra_2026.tsv", sep="\t", index=False)
    print(pd.DataFrame(r_rows).groupby(["family", "domain", "state", "n_tips"])["top_residue"].agg("".join))
    print(pd.DataFrame(c_rows).to_string(index=False))


if __name__ == "__main__":
    main()
