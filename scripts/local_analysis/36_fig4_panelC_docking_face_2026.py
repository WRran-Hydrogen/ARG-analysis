#!/usr/bin/env python3
"""Fig 4C: where the C-terminal Phage_tail_CBM docks on the PF00144 SBL domain.

Uses only results that already exist:
  - confident SBL-partner interface residues of the AF3 top models (frozen rule:
    heavy atoms <= 5 A and pair PAE < 10 A), panelD_interfaces/Fig4D_Interface_Residues_2026.tsv;
  - the residue -> HMM column map of every model, panelD_af3_interface/Fig4D_AF3_Interface_Residues_2026.tsv;
  - Ser OG - partner minimum distance, panelABC_metrics/Fig4A_Catalytic_Geometry_2026.tsv;
  - Contrast-FEL sites of PF00144_VirionFusion_bact (q < 0.1, serine codon-box switches dropped, as in Fig 3F).

Models: the 14 PF00144 virion-fusion models with the SBL -> C-terminal Phage_tail_CBM layout
(VF_01-VF_14). The docking face is defined from the models themselves: SBL columns that are at
a confident interface in at least 2 of the 14 models. The face is a description of the AF3
models, not a frozen test; the enrichment numbers below are descriptive.

Outputs (results/reanalysis_2026/07_structure_fig4/panelC_docking_face/):
  Fig4C_Docking_Face_Columns_2026.tsv   one row per SBL HMM column
  Fig4C_Docking_Face_Models_2026.tsv    one row per C-layout model
  Fig4C_Docking_Face_Summary_2026.txt   face definition, counts and Fisher tests
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

if sys.platform.startswith("win"):
    try:
        import pandas  # noqa: F401
    except ImportError:  # default Windows Python has no pandas: re-run inside WSL (python from config/local.env)
        import subprocess

        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        import sbl_config as _cfg

        sys.exit(subprocess.run(_cfg.linux_cmd(_cfg.WSL_PY, _cfg.to_wsl_path(Path(__file__).resolve()),
                                               *sys.argv[1:])).returncode)

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

REPO = Path(__file__).resolve().parents[2]
S4 = REPO / "results" / "reanalysis_2026" / "07_structure_fig4"
CF_PATH = REPO / "results" / "reanalysis_2026" / "05_selection_pressure" / "architecture_sets" / "Architecture_ContrastFEL_Sites_2026.tsv"
OUT = S4 / "panelC_docking_face"
OUT.mkdir(parents=True, exist_ok=True)

SET_ID = "PF00144_VirionFusion_bact"
Q_MAX = 0.1
FACE_MIN_MODELS = 2
CLAYOUT = [f"VF_{i:02d}" for i in range(1, 15)]


def short_id(job: str) -> str:
    parts = job.split("_")
    return f"{parts[2]}_{parts[3]}"


# ---- interface residues (frozen definition) ------------------------------------
# Read from the first run of the frozen interface test (panelD_interfaces/), because only that table keeps the
# partner domain and the pair PAE of each contact. On mapped SBL residues it is identical to the superseding run
# (panelD_af3_interface/, checked 2026-12-01: same residues and HMM columns in all 39 models), so the face is
# the same whichever table is used.
iface = pd.read_csv(S4 / "panelD_interfaces" / "Fig4D_Interface_Residues_2026.tsv", sep="\t")
iface = iface[iface["family"] == "PF00144"].copy()
iface["model"] = iface["job_name"].map(short_id)
iface = iface[iface["model"].isin(CLAYOUT) & iface["hmm_col"].notna()]
iface["hmm_col"] = iface["hmm_col"].astype(int)
iface = iface[iface["partner_domain"] == "Phage_tail_CBM"]

# ---- residue -> column maps for all 14 models ------------------------------------
cmap = pd.read_csv(S4 / "panelD_af3_interface" / "Fig4D_AF3_Interface_Residues_2026.tsv", sep="\t")
cmap = cmap[cmap["family"] == "PF00144"].copy()
cmap["model"] = cmap["job_name"].map(short_id)
cmap = cmap[cmap["model"].isin(CLAYOUT) & cmap["hmm_col"].notna()]
cmap["hmm_col"] = cmap["hmm_col"].astype(int)

geo = pd.read_csv(S4 / "panelABC_metrics" / "Fig4A_Catalytic_Geometry_2026.tsv", sep="\t")
geo = geo[geo["structure_id"].str.startswith("F4_PF00144_VF_")].copy()
geo["model"] = geo["structure_id"].map(short_id)
msum = pd.read_csv(S4 / "panelD_interfaces" / "Fig4D_Model_Summary_2026.tsv", sep="\t")
msum["model"] = msum["job_name"].map(short_id)

# ---- Contrast-FEL sites -----------------------------------------------------------
cf = pd.read_csv(CF_PATH, sep="\t")
cf = cf[cf["set_id"] == SET_ID].copy()
cf["hmm_col"] = cf["hmm_col"].astype(int)
cf["ser_codon_box_switch"] = cf["ser_codon_box_switch"].astype(str).str.lower() == "true"
sig = cf[(cf["q"] < Q_MAX) & ~cf["ser_codon_box_switch"]]

# ---- per-column table -------------------------------------------------------------
n_models_col = iface.groupby("hmm_col")["model"].nunique()
cols = pd.DataFrame({"hmm_col": sorted(cf["hmm_col"].unique())})
cols["n_models_interface"] = cols["hmm_col"].map(n_models_col).fillna(0).astype(int)
cols["face"] = cols["n_models_interface"] >= FACE_MIN_MODELS
cols = cols.merge(cf[["hmm_col", "motif_role", "ref_dist_ser_A", "ser_codon_box_switch"]], on="hmm_col", how="left")
cols = cols.merge(sig[["hmm_col", "shift", "q"]], on="hmm_col", how="left")
cols["shift"] = cols["shift"].fillna("")
cols.to_csv(OUT / "Fig4C_Docking_Face_Columns_2026.tsv", sep="\t", index=False)
face_cols = cols.loc[cols["face"], "hmm_col"].tolist()

# ---- per-model table --------------------------------------------------------------
rows = []
for m in CLAYOUT:
    sub = iface[iface["model"] == m]
    mc = set(sub["hmm_col"])
    g = geo[geo["model"] == m].iloc[0]
    s = msum[msum["model"] == m].iloc[0]
    rows.append({
        "model": m,
        "job_name": s["job_name"],
        "partners": s["partners"],
        "inter_domain_pae_median": s["inter_domain_pae_median"],
        "n_interface_cols": len(mc),
        "n_face_cols": len(mc & set(face_cols)),
        "n_offface_cols": len(mc - set(face_cols)),
        "min_pair_pae": sub["min_pae_pair"].min() if len(sub) else np.nan,
        "interface_cols": ";".join(str(c) for c in sorted(mc)),
        "interface_resnums": ";".join(str(int(r)) for r in sorted(sub["window_res"].unique())),
        "ser_res": g["ser_res"],
        "ser_partner_min_dist_A": g["min_dist_ser_partner_A"],
        "triad_pass_plddt80": bool(g["pass_triad_plddt80"]),
    })
models = pd.DataFrame(rows)
models["face_docked"] = models["n_face_cols"] >= 4
models.to_csv(OUT / "Fig4C_Docking_Face_Models_2026.tsv", sep="\t", index=False)

# ---- descriptive enrichment on the face -------------------------------------------
lines = [
    f"Set: {SET_ID}; Contrast-FEL q < {Q_MAX}, serine codon-box switches dropped.",
    f"Models: {len(CLAYOUT)} PF00144 VF models with SBL -> C-terminal Phage_tail_CBM (VF_01-VF_14).",
    f"Face = SBL columns at a confident CBM interface (<= 5 A, pair PAE < 10 A) in >= {FACE_MIN_MODELS} models.",
    f"Face columns ({len(face_cols)}): {','.join(map(str, face_cols))}",
    "",
]
any_contact = models[models["n_interface_cols"] > 0]
on_face = any_contact[any_contact["n_face_cols"] > 0]
lines.append(f"Models with >= 1 confident CBM contact: {len(any_contact)}/{len(models)}; of these touching the face: {len(on_face)}")
lines.append(f"Models with >= 4 face columns (face_docked): {int(models['face_docked'].sum())} "
             f"({','.join(models.loc[models['face_docked'], 'model'])})")
lines.append(f"Ser OG - partner min distance, all 14: {models['ser_partner_min_dist_A'].min():.1f}-{models['ser_partner_min_dist_A'].max():.1f} A")
fd = models[models["face_docked"]]
lines.append(f"Ser OG - partner min distance, face_docked: {fd['ser_partner_min_dist_A'].min():.1f}-{fd['ser_partner_min_dist_A'].max():.1f} A; "
             f"min pair PAE {fd['min_pair_pae'].min():.1f}-{fd['min_pair_pae'].max():.1f} A")
cat_cols = cols[cols["motif_role"] != "Background"]
lines.append(f"Catalytic-motif columns on the face: {int(cat_cols['face'].sum())}/{len(cat_cols)}")
face_dist = cols.loc[cols["face"], "ref_dist_ser_A"]
lines.append(f"Face columns, CA distance to Ser in 1cef: median {face_dist.median():.1f} A (range {face_dist.min():.1f}-{face_dist.max():.1f})")
lines.append("")
for direction in ("lower_in_test", "higher_in_test"):
    is_sig = cols["shift"] == direction
    a = int((cols["face"] & is_sig).sum()); b = int((cols["face"] & ~is_sig).sum())
    c = int((~cols["face"] & is_sig).sum()); d = int((~cols["face"] & ~is_sig).sum())
    _, p_two = fisher_exact([[a, b], [c, d]])
    _, p_enr = fisher_exact([[a, b], [c, d]], alternative="greater")
    lines.append(f"{direction}: face {a}/{a + b} ({a / (a + b):.0%}) vs elsewhere {c}/{c + d} ({c / (c + d):.0%}); "
                 f"Fisher enrichment p = {p_enr:.3f}, two-sided p = {p_two:.3f}; face sites: "
                 f"{','.join(map(str, cols.loc[cols['face'] & is_sig, 'hmm_col']))}")
# Site counts here cover every tested HMM column; the panel C 3D patch test (Fig4C_Site_Coordinates_Clean) counts
# only the sites with a residue in the primary reference 1cef, so its n_sig is smaller.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; pb = _il.import_module("31_fig4_panelB_site_patch_test_2026")  # noqa: E402

on_1cef = set(pb.mapped_residues(pb.REFS["PF00144"][0], "PF00144")[1]["hmm_col"])
lines.append("")
lines.append("Site counts vs the panel C 3D patch test (1cef):")
for direction in ("lower_in_test", "higher_in_test"):
    s_all = set(cols.loc[cols["shift"] == direction, "hmm_col"])
    miss = sorted(s_all - on_1cef)
    lines.append(f"  {direction}: {len(s_all)} sites over all {len(cols)} tested columns; {len(s_all & on_1cef)} have a "
                 f"1cef residue; without one: {','.join(map(str, miss)) or 'none'}")
gap = [c for c in range(min(on_1cef), max(on_1cef) + 1) if c not in on_1cef]
lines.append(f"  1cef residues map to HMM columns {min(on_1cef)}-{max(on_1cef)} (PF00144 HMM: 1-{int(cols['hmm_col'].max())} tested); "
             f"columns inside that range with no 1cef residue (deleted in 1cef): {','.join(map(str, gap)) or 'none'}")
txt = "\n".join(lines) + "\n"
(OUT / "Fig4C_Docking_Face_Summary_2026.txt").write_text(txt, encoding="utf-8")
print(txt)
print(models[["model", "n_interface_cols", "n_face_cols", "min_pair_pae", "inter_domain_pae_median", "ser_partner_min_dist_A"]].to_string(index=False))
