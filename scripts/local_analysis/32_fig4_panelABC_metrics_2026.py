#!/usr/bin/env python3
"""Fig. 4A-C metrics: catalytic geometry, subsite composition, and clean 3D site-patch tests.

Outputs under results/reanalysis_2026/07_structure_fig4/panelABC_metrics/:
  1) Fig4A_Catalytic_Geometry_2026.tsv
     All 39 AF3 model_0.cif files plus 6 bacterial crystal references (3 PF00144, 3 PF13354):
     pLDDT quality metrics, catalytic triad and oxyanion-hole heavy-atom & CA-CA distances,
     Motif 1-3 sequences, and minimum Ser OG distance to annotated non-SBL partner domains.
     The oxyanion hole is formed by the backbone N of the catalytic Ser and of the residue right after the motif-3
     Gly (KTG+1: Ambler A237 in class A, T301 in R61 1cef, A318 in AmpC). That residue is taken as the next residue
     in the chain after the motif-3 Gly (in PF00144 it falls outside the Pfam match states), and the hole is reported
     as the Ser N - (KTG+1) N distance (oxyanion_hole_n_n) plus the Ser OG - (KTG+1) N distance.
  2) Fig4B_Subsite_Composition_2026.tsv
     Tidy residue composition and 8-class chemical proportions for PF00144 Motif 3
     (cols 285, 286, 287) and PF13354 subsite + Motif 3 (cols 138, 185, 203, 204, 205, 206)
     from Architecture_Class_Motif_Residues_2026.tsv and Architecture_ContrastFEL_Sites_2026.tsv.
  3) Fig4C_Site_Patch_Tests_Clean_2026.tsv, Fig4C_Site_Coordinates_Clean_2026.tsv,
     and Fig4C_Summary_2026.txt
     10,000-permutation stratified and circular_shift tests (seed=20261130) after filtering
     Architecture_ContrastFEL_Sites_2026.tsv to ser_codon_box_switch == False, including
     95% null quantiles (q025, q500, q975) alongside observed, null_mean, and p/q values.
"""

from __future__ import annotations

import datetime as dt
import json
import re
import subprocess
import sys
from pathlib import Path

if sys.platform.startswith("win"):
    try:
        import pandas  # noqa: F401
        from Bio.PDB import MMCIFParser  # noqa: F401
    except ImportError:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        import sbl_config as _cfg

        sys.exit(subprocess.run(_cfg.linux_cmd(_cfg.WSL_PY, _cfg.to_wsl_path(Path(__file__).resolve()),
                                               *sys.argv[1:])).returncode)

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; pb = _il.import_module("31_fig4_panelB_site_patch_test_2026")  # noqa: E402

BASE = pb.BASE
RES = pb.RES
F4 = RES / "07_structure_fig4"
MANIFEST = F4 / "af3_server_inputs" / "AF3_Server_Job_Manifest_2026.tsv"
MODELS_DIR = F4 / "af3_server_results" / "extracted"
MOTIF_RESIDUES_TSV = pb.SETS_DIR / "Architecture_Class_Motif_Residues_2026.tsv"
OUT = F4 / "panelABC_metrics"

CRYSTAL_REFS: list[tuple[str, str]] = [
    ("PF00144", "1cef_STREPTOMYCES_PF00144"),
    ("PF00144", "1ei5_OCHROBACTRUM_PF00144"),
    ("PF00144", "1bls_P99"),
    ("PF13354", "1bue_ENTEROBACTER_PF13354"),
    ("PF13354", "1blp_STAPHYLOCOCCUS_PF13354"),
    ("PF13354", "1axb_ESCHERICHIA_PF13354"),
]

FAMILY_MOTIF_COLS = {
    "PF00144": {
        "triad": (54, 57, 144),
        "motif1": (54, 55, 56, 57),
        "motif2": (144, 145, 146),
        "motif3": (285, 286, 287),
    },
    "PF13354": {
        "triad": (42, 45, 103),
        "motif1": (42, 43, 44, 45),
        "motif2": (103, 104, 105),
        "motif3": (204, 205, 206),
    },
}

DOM_RX = re.compile(r"([^;()]+)\((\d+)-(\d+)\)")

CHEM_CLASS_ORDER = [
    "Hydroxyl",
    "Basic",
    "Acidic",
    "Amide",
    "Hydrophobic",
    "Glycine",
    "Proline",
    "Other",
]

AA_TO_CHEM_CLASS = {
    "S": "Hydroxyl", "T": "Hydroxyl",
    "H": "Basic", "K": "Basic", "R": "Basic",
    "D": "Acidic", "E": "Acidic",
    "N": "Amide", "Q": "Amide",
    "I": "Hydrophobic", "V": "Hydrophobic", "L": "Hydrophobic",
    "F": "Hydrophobic", "W": "Hydrophobic", "A": "Hydrophobic", "M": "Hydrophobic",
    "G": "Glycine",
    "P": "Proline",
}

SITE_ANNOTATIONS = {
    ("PF00144", 285): ("Motif3_pos1_H298", "Motif3_KTG"),
    ("PF00144", 286): ("Motif3_pos2_T299", "Motif3_KTG"),
    ("PF00144", 287): ("Motif3_pos3_G300", "Motif3_KTG"),
    ("PF13354", 138): ("OmegaLoop_E166", "OmegaLoop_E166"),
    ("PF13354", 185): ("Subsite_N214", "Subsite_N214"),
    ("PF13354", 203): ("Subsite_D233", "Subsite_D233"),
    ("PF13354", 204): ("Motif3_pos1_K234", "Motif3_KTG"),
    ("PF13354", 205): ("Motif3_pos2_Ambler235", "Motif3_KTG"),
    ("PF13354", 206): ("Motif3_pos3_G236", "Motif3_KTG"),
}

CONTRASTFEL_GROUPS = {
    "PF00144_VirionFusion_bact": (("Viral", "Virion_fusion (Test)"), ("Bacterial", "Matched clade (Reference)")),
    "PF00144_VirionFusion": (("Viral", "Virion_fusion (Test)"), ("Viral", "Non-fusion (Reference)")),
    "PF13354_Fused": (("Viral", "Fused (Test)"), ("Bacterial", "Matched clade (Reference)")),
    "PF13354_Fused_viral": (("Viral", "Fused (Test)"), ("Viral", "SBL_only (Reference)")),
    "PF13354_Hydrolytic": (("Viral", "Hydrolytic (Test)"), ("Bacterial", "Hydrolytic (Reference)")),
}


# ------------------------------------------------------------------ helpers
def _atom_dist(a: np.ndarray | None, b: np.ndarray | None) -> float:
    if a is None or b is None:
        return float("nan")
    return round(float(np.linalg.norm(a - b)), 3)


def _residue_atoms(r) -> dict[str, np.ndarray]:
    return {a.get_name(): a.get_coord().astype(float) for a in r if a.element != "H"}


def _first_present(atoms: dict[str, np.ndarray], names: tuple[str, ...]) -> np.ndarray | None:
    for nm in names:
        if nm in atoms:
            return atoms[nm]
    return None


def _following(res_list: list[dict], i: int) -> dict | None:
    """Residue right after res_list[i] in the chain (None at the chain end or across a numbering gap)."""
    if i + 1 >= len(res_list):
        return None
    a, b = res_list[i], res_list[i + 1]
    na, nb = int(re.match(r"-?\d+", a["resnum"]).group()), int(re.match(r"-?\d+", b["resnum"]).group())
    return b if nb - na in (0, 1) else None  # 0: insertion code on the next residue


def _compute_catalytic_metrics(
    col_map: dict[int, dict],
    fam: str,
    oxy2: dict | None,
) -> dict:
    """oxy2: residue right after the motif-3 Gly (second oxyanion-hole backbone N)."""
    spec = FAMILY_MOTIF_COLS[fam]
    ser_c, lys_c, m2_c = spec["triad"]
    m3_1_c, m3_2_c, m3_3_c = spec["motif3"]

    def _tag(col: int) -> str:
        r = col_map.get(col)
        return f"{r['aa']}{r['resnum']}" if r else ""

    def _seq(cols: tuple[int, ...]) -> str:
        return "".join(col_map[c]["aa"] if c in col_map else "-" for c in cols)

    def _ca(col: int) -> np.ndarray | None:
        r = col_map.get(col)
        return r["atoms"].get("CA") if r else None

    ser = col_map.get(ser_c)
    lys = col_map.get(lys_c)
    m2 = col_map.get(m2_c)

    ser_og = ser["atoms"].get("OG") if ser else None
    ser_n = ser["atoms"].get("N") if ser else None
    lys_nz = lys["atoms"].get("NZ") if lys else None
    m2_polar = _first_present(m2["atoms"], ("OH", "OG")) if m2 else None
    oxy2_n = oxy2["atoms"].get("N") if oxy2 else None
    oxy2_ca = oxy2["atoms"].get("CA") if oxy2 else None

    return {
        "ser_res": _tag(ser_c),
        "lys1_res": _tag(lys_c),
        "motif2_res": _tag(m2_c),
        "motif3_1_res": _tag(m3_1_c),
        "motif3_2_res": _tag(m3_2_c),
        "motif3_3_res": _tag(m3_3_c),
        "oxyanion2_res": f"{oxy2['aa']}{oxy2['resnum']}" if oxy2 else "",
        "motif1_seq": _seq(spec["motif1"]),
        "motif2_seq": _seq(spec["motif2"]),
        "motif3_seq": _seq(spec["motif3"]),
        "ser_og_lys1_nz": _atom_dist(ser_og, lys_nz),
        "ser_og_motif2_polar": _atom_dist(ser_og, m2_polar),
        "oxyanion_hole_n_n": _atom_dist(ser_n, oxy2_n),
        "ser_og_oxyanion2_n": _atom_dist(ser_og, oxy2_n),
        "ca_ser_lys1": _atom_dist(_ca(ser_c), _ca(lys_c)),
        "ca_ser_motif2": _atom_dist(_ca(ser_c), _ca(m2_c)),
        "ca_lys1_motif2": _atom_dist(_ca(lys_c), _ca(m2_c)),
        "ca_ser_motif3_1": _atom_dist(_ca(ser_c), _ca(m3_1_c)),
        "ca_ser_motif3_2": _atom_dist(_ca(ser_c), _ca(m3_2_c)),
        "ca_ser_motif3_3": _atom_dist(_ca(ser_c), _ca(m3_3_c)),
        "ca_ser_oxyanion2": _atom_dist(_ca(ser_c), oxy2_ca),
        "ca_motif2_oxyanion2": _atom_dist(_ca(m2_c), oxy2_ca),
        "ca_lys1_oxyanion2": _atom_dist(_ca(lys_c), oxy2_ca),
    }


# ------------------------------------------------------------------ Panel A
def build_panel_a() -> pd.DataFrame:
    man = pd.read_csv(MANIFEST, sep="\t")
    rows: list[dict] = []

    for fam, cname in CRYSTAL_REFS:
        pdb = pb.PDB_DIR / f"{cname}.pdb"
        model = PDBParser(QUIET=True).get_structure(cname, str(pdb))[0]
        chain = max(model, key=lambda ch: sum(1 for r in ch if is_aa(r, standard=True) and "CA" in r))
        res_list = []
        for r in chain:
            aa = pb.AA3.get(r.get_resname().strip().upper())
            if aa is None or "CA" not in r:
                continue
            res_list.append({
                "resnum": f"{r.id[1]}{r.id[2].strip()}",
                "aa": aa,
                "atoms": _residue_atoms(r),
            })
        cols = pb.hmm_columns("".join(r["aa"] for r in res_list), fam)
        col_map: dict[int, dict] = {}
        col_idx: dict[int, int] = {}
        for i, (r, c) in enumerate(zip(res_list, cols)):
            if c is not None and c not in col_map:
                col_map[c] = r
                col_idx[c] = i
        g_c = FAMILY_MOTIF_COLS[fam]["motif3"][2]
        oxy2 = _following(res_list, col_idx[g_c]) if g_c in col_idx else None
        geom = _compute_catalytic_metrics(col_map, fam, oxy2)
        rows.append({
            "structure_id": cname,
            "source_type": "crystal",
            "family": fam,
            "class": "crystal",
            "architecture_class": "Crystal reference",
            "asr_tip_state": "Crystal",
            "layout": "crystal",
            "partners": "",
            "chain": chain.id,
            "sbl_n_res": len(res_list),
            "sbl_hmm_cols_mapped": len(col_map),
            "sbl_mean_plddt": np.nan,
            "catalytic_ser_plddt": np.nan,
            "triad_mean_plddt": np.nan,
            "motif3_mean_plddt": np.nan,
            "pass_plddt80": True,
            "pass_triad_plddt80": True,
            "ptm": np.nan,
            "ranking_score": np.nan,
            **geom,
            "min_dist_ser_partner_A": np.nan,
            "ser_closest_partner_domain": "",
            "ser_closest_partner_res": "",
            "ser_partner_pair_pae_at_min_dist": np.nan,
        })

    for _, m in man.iterrows():
        job = m["job_name"]
        fam = m["family"]
        d = MODELS_DIR / job.lower()
        cif = d / f"fold_{job.lower()}_model_0.cif"
        chain = next(iter(MMCIFParser(QUIET=True).get_structure(job, str(cif))[0]))
        all_res = []
        for r in chain:
            heavy = [a for a in r if a.element != "H"]
            all_res.append({
                "pos": int(r.id[1]),
                "resnum": str(r.id[1]),
                "aa": pb.AA3.get(r.get_resname().strip().upper(), "X"),
                "atoms": {a.get_name(): a.get_coord().astype(float) for a in heavy},
                "xyz": np.stack([a.get_coord() for a in heavy]).astype(float),
                "plddt": float(np.mean([a.get_bfactor() for a in heavy])),
            })
        if len(all_res) != int(m["window_len"]):
            raise RuntimeError(f"{job}: {len(all_res)} residues vs window_len {m['window_len']}")

        fd = json.loads((d / f"fold_{job.lower()}_full_data_0.json").read_text())
        pae = np.asarray(fd["pae"], float)
        if fd["token_res_ids"] != [r["pos"] for r in all_res]:
            raise RuntimeError(f"{job}: PAE token_res_ids mismatch")
        summ = json.loads((d / f"fold_{job.lower()}_summary_confidences_0.json").read_text())

        s0, s1 = int(m["sbl_start_in_window"]), int(m["sbl_end_in_window"])
        doms = [(n, int(a), int(b)) for n, a, b in DOM_RX.findall(str(m["domains_in_window"]))]
        partners = [(n, a, b) for n, a, b in doms if not (a == s0 and b == s1)]
        n_side = any(b < s0 for _, a, b in partners)
        c_side = any(a > s1 for _, a, b in partners)
        layout = {(True, True): "both", (True, False): "N", (False, True): "C"}.get((n_side, c_side), "none")

        sbl_indices = [idx for idx, r in enumerate(all_res) if s0 <= r["pos"] <= s1]
        sbl_res = [all_res[idx] for idx in sbl_indices]
        cols = pb.hmm_columns("".join(r["aa"] for r in sbl_res), fam)
        col_map = {}
        col_to_global_idx = {}
        for idx, r, c in zip(sbl_indices, sbl_res, cols):
            if c is not None and c not in col_map:
                col_map[c] = r
                col_to_global_idx[c] = idx

        spec = FAMILY_MOTIF_COLS[fam]
        ser_c = spec["triad"][0]
        sbl_mean = round(float(np.mean([r["plddt"] for r in sbl_res])), 2)
        ser_plddt = round(float(col_map[ser_c]["plddt"]), 2) if ser_c in col_map else np.nan
        triad_vals = [col_map[c]["plddt"] for c in spec["triad"] if c in col_map]
        triad_mean = round(float(np.mean(triad_vals)), 2) if len(triad_vals) == len(spec["triad"]) else np.nan
        m3_vals = [col_map[c]["plddt"] for c in spec["motif3"] if c in col_map]
        m3_mean = round(float(np.mean(m3_vals)), 2) if len(m3_vals) == len(spec["motif3"]) else np.nan

        pass_plddt80 = bool(
            np.isfinite(sbl_mean) and np.isfinite(triad_mean)
            and sbl_mean >= 80.0 and triad_mean >= 80.0
        )
        pass_triad80 = bool(np.isfinite(triad_mean) and triad_mean >= 80.0)

        g_c = spec["motif3"][2]
        oxy2 = _following(all_res, col_to_global_idx[g_c]) if g_c in col_to_global_idx else None
        geom = _compute_catalytic_metrics(col_map, fam, oxy2)

        part_of: dict[int, str] = {}
        for n, a, b in partners:
            for idx, r in enumerate(all_res):
                if a <= r["pos"] <= b:
                    part_of[idx] = n
        part_indices = sorted(part_of)

        min_dist_partner = np.nan
        closest_dom = ""
        closest_res = ""
        pair_pae_min = np.nan
        ser_idx = col_to_global_idx.get(ser_c)
        ser_og = col_map[ser_c]["atoms"].get("OG") if ser_c in col_map else None
        if ser_og is not None and ser_idx is not None and part_indices:
            best_d = float("inf")
            best_j = -1
            for j in part_indices:
                d_j = float(np.linalg.norm(all_res[j]["xyz"] - ser_og[None, :], axis=1).min())
                if d_j < best_d:
                    best_d = d_j
                    best_j = j
            min_dist_partner = round(best_d, 3)
            closest_dom = part_of[best_j]
            closest_res = f"{all_res[best_j]['aa']}{all_res[best_j]['pos']}"
            pair_pae_min = round(float((pae[ser_idx, best_j] + pae[best_j, ser_idx]) / 2.0), 2)

        rows.append({
            "structure_id": job,
            "source_type": "af3",
            "family": fam,
            "class": m["class"],
            "architecture_class": m["architecture_class"],
            "asr_tip_state": m["asr_tip_state"],
            "layout": layout,
            "partners": ";".join(n for n, _, _ in partners),
            "chain": chain.id,
            "sbl_n_res": len(sbl_res),
            "sbl_hmm_cols_mapped": len(col_map),
            "sbl_mean_plddt": sbl_mean,
            "catalytic_ser_plddt": ser_plddt,
            "triad_mean_plddt": triad_mean,
            "motif3_mean_plddt": m3_mean,
            "pass_plddt80": pass_plddt80,
            "pass_triad_plddt80": pass_triad80,
            "ptm": summ["ptm"],
            "ranking_score": summ["ranking_score"],
            **geom,
            "min_dist_ser_partner_A": min_dist_partner,
            "ser_closest_partner_domain": closest_dom,
            "ser_closest_partner_res": closest_res,
            "ser_partner_pair_pae_at_min_dist": pair_pae_min,
        })

    df = pd.DataFrame(rows)

    # A distance is left empty when the residue at the triad column lacks the atom (sequence, not mapping): e.g.
    # LY_36 has SAIQ at motif 1, so the Lys1 column is Gln and there is no NZ for Ser OG - Lys NZ.
    def _note(r: pd.Series) -> str:
        notes = []
        if r["lys1_res"] and not str(r["lys1_res"]).startswith("K"):
            notes.append(f"Lys1 column is {r['lys1_res']} (motif 1 {r['motif1_seq']}): no NZ, Ser OG-Lys NZ undefined")
        if r["ser_res"] and not str(r["ser_res"]).startswith("S"):
            notes.append(f"catalytic Ser column is {r['ser_res']}")
        if r["motif2_res"] and str(r["motif2_res"])[0] not in "SY":
            notes.append(f"motif 2 column is {r['motif2_res']}: no OG/OH")
        return "; ".join(notes)

    df["geometry_note"] = df.apply(_note, axis=1)
    df.to_csv(OUT / "Fig4A_Catalytic_Geometry_2026.tsv", sep="\t", index=False)
    return df


# ------------------------------------------------------------------ Panel B
def _parse_comp(comp_str: str) -> tuple[dict[str, int], int, str, float]:
    counts: dict[str, int] = {}
    if not isinstance(comp_str, str) or not comp_str.strip():
        return counts, 0, "", float("nan")
    for part in comp_str.strip().split(";"):
        aa, cnt = part.split(":")
        counts[aa.strip()] = int(cnt.strip())
    total = sum(counts.values())
    ordered = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    top_res = ordered[0][0] if ordered else ""
    top_freq = round(ordered[0][1] / total, 4) if total else float("nan")
    return counts, total, top_res, top_freq


def _expand_chem_rows(base: dict, comp_str: str) -> list[dict]:
    counts, total, top_res, top_freq = _parse_comp(comp_str)
    by_class: dict[str, list[tuple[str, int]]] = {c: [] for c in CHEM_CLASS_ORDER}
    for aa, cnt in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])):
        c = AA_TO_CHEM_CLASS.get(aa, "Other")
        by_class[c].append((aa, cnt))

    out = []
    for chem in CHEM_CLASS_ORDER:
        items = by_class[chem]
        c_sum = sum(cnt for _, cnt in items)
        prop = round(c_sum / total, 6) if total else float("nan")
        res_txt = ";".join(f"{aa}:{cnt}" for aa, cnt in items)
        out.append({
            **base,
            "n_total": total,
            "top_residue": top_res,
            "top_freq": top_freq,
            "composition": comp_str,
            "chem_class": chem,
            "count": c_sum,
            "proportion": prop,
            "class_residues": res_txt,
        })
    return out


def build_panel_b() -> pd.DataFrame:
    mr = pd.read_csv(MOTIF_RESIDUES_TSV, sep="\t")
    cf = pd.read_csv(pb.SITES, sep="\t")
    rows: list[dict] = []

    target_cols = {
        "PF00144": [285, 286, 287],
        "PF13354": [138, 185, 203, 204, 205, 206],
    }

    for fam, cols in target_cols.items():
        sub = mr[(mr["family"] == fam) & (mr["hmm_col"].isin(cols))].copy()
        for _, r in sub.sort_values(["domain", "state", "hmm_col"]).iterrows():
            col = int(r["hmm_col"])
            site_label, motif_block = SITE_ANNOTATIONS[(fam, col)]
            base = {
                "source": "Architecture_Class_Motif_Residues",
                "family": fam,
                "domain": r["domain"],
                "state": r["state"],
                "set_id": "",
                "group_role": "State",
                "hmm_col": col,
                "site_label": site_label,
                "motif_block": motif_block,
                "q": np.nan,
                "shift": "",
            }
            rows.extend(_expand_chem_rows(base, str(r["composition"])))

    for set_id, ((t_dom, t_state), (r_dom, r_state)) in CONTRASTFEL_GROUPS.items():
        fam = set_id.split("_")[0]
        cols = target_cols[fam]
        sub = cf[(cf["set_id"] == set_id) & (cf["hmm_col"].isin(cols))].copy()
        for _, r in sub.sort_values("hmm_col").iterrows():
            col = int(r["hmm_col"])
            site_label, motif_block = SITE_ANNOTATIONS[(fam, col)]
            for role, dom, st, comp_col in (
                ("Test", t_dom, t_state, "aa_test"),
                ("Reference", r_dom, r_state, "aa_reference"),
            ):
                base = {
                    "source": "Architecture_ContrastFEL_Sites",
                    "family": fam,
                    "domain": dom,
                    "state": st,
                    "set_id": set_id,
                    "group_role": role,
                    "hmm_col": col,
                    "site_label": site_label,
                    "motif_block": motif_block,
                    "q": r["q"],
                    "shift": r["shift"],
                }
                rows.extend(_expand_chem_rows(base, str(r[comp_col])))

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "Fig4B_Subsite_Composition_2026.tsv", sep="\t", index=False)
    return df


# ------------------------------------------------------------------ Panel C
def _permutation_test_with_quantiles(df: pd.DataFrame, sig: np.ndarray, rng: np.random.Generator) -> list[dict]:
    """Run pb's 10,000-permutation stratified and circular_shift tests and include q025/q500/q975."""
    xyz = np.stack(df["xyz"].values)
    D = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    cols = df["hmm_col"].to_numpy()
    sep = np.abs(cols[:, None] - cols[None, :])
    dterm, dser = df["dist_terminus"].to_numpy(), df["dist_ser"].to_numpy()
    obs_idx = np.flatnonzero(sig)
    obs = pb.stats(obs_idx, D, sep, dterm, dser)
    st = pb.strata(df)
    groups = {s: np.flatnonzero(st == s) for s in np.unique(st)}
    need = {s: int(sig[g].sum()) for s, g in groups.items()}
    n = len(df)
    out = []
    for null in ("stratified", "circular_shift"):
        sims = np.empty((pb.N_PERM, 3))
        for i in range(pb.N_PERM):
            if null == "stratified":
                idx = np.concatenate([rng.choice(g, need[s], replace=False) for s, g in groups.items() if need[s]])
            else:
                idx = np.flatnonzero(np.roll(sig, int(rng.integers(1, n))))
            sims[i] = pb.stats(idx, D, sep, dterm, dser)

        p_clu = float((1 + np.sum(sims[:, 0] >= obs[0])) / (pb.N_PERM + 1))
        p_jun = float((1 + np.sum(sims[:, 1] <= obs[1])) / (pb.N_PERM + 1))
        lo = float((1 + np.sum(sims[:, 2] <= obs[2])) / (pb.N_PERM + 1))
        hi = float((1 + np.sum(sims[:, 2] >= obs[2])) / (pb.N_PERM + 1))

        cq = np.quantile(sims[:, 0], [0.025, 0.5, 0.975])
        jq = np.quantile(sims[:, 1], [0.025, 0.5, 0.975])
        sq = np.quantile(sims[:, 2], [0.025, 0.5, 0.975])

        out.append({
            "null": null,
            "n_tested_mapped": n,
            "n_sig": len(obs_idx),
            "contacts_obs": obs[0],
            "contacts_null_mean": round(float(sims[:, 0].mean()), 2),
            "contacts_null_q025": round(float(cq[0]), 2),
            "contacts_null_q500": round(float(cq[1]), 2),
            "contacts_null_q975": round(float(cq[2]), 2),
            "contacts_ratio": round(obs[0] / max(float(sims[:, 0].mean()), 1e-9), 2),
            "p_cluster": p_clu,
            "median_dist_terminus_obs": round(obs[1], 2),
            "median_dist_terminus_null": round(float(jq[1]), 2),
            "median_dist_terminus_null_mean": round(float(sims[:, 1].mean()), 2),
            "median_dist_terminus_null_q025": round(float(jq[0]), 2),
            "median_dist_terminus_null_q500": round(float(jq[1]), 2),
            "median_dist_terminus_null_q975": round(float(jq[2]), 2),
            "p_junction": p_jun,
            "median_dist_ser_obs": round(obs[2], 2),
            "median_dist_ser_null": round(float(sq[1]), 2),
            "median_dist_ser_null_mean": round(float(sims[:, 2].mean()), 2),
            "median_dist_ser_null_q025": round(float(sq[0]), 2),
            "median_dist_ser_null_q500": round(float(sq[1]), 2),
            "median_dist_ser_null_q975": round(float(sq[2]), 2),
            "p_ser_two_sided": min(1.0, 2.0 * min(lo, hi)),
        })
    return out


def build_panel_c() -> tuple[pd.DataFrame, pd.DataFrame, str]:
    rng = np.random.default_rng(pb.SEED)
    sites_all = pd.read_csv(pb.SITES, sep="\t")
    is_switch = sites_all["ser_codon_box_switch"].astype(str).str.strip().str.upper().eq("TRUE")
    dropped = sites_all[is_switch & sites_all["set_id"].isin(pb.SETS)].copy()
    sites = sites_all[~is_switch].copy()

    refs: dict[tuple[str, str], pd.DataFrame] = {}
    infos: list[dict] = []
    for fam, lst in pb.REFS.items():
        for ref in lst:
            refs[(fam, ref)], info = pb.reference_table(ref, fam, anchors=None)
            infos.append({"family": fam, **info})

    tests: list[dict] = []
    coords: list[pd.DataFrame] = []
    for s in pb.SETS:
        fam = s.split("_")[0]
        ss = sites[(sites["set_id"] == s) & sites["q"].notna()]
        for ri, ref in enumerate(pb.REFS[fam]):
            rt = refs[(fam, ref)]
            df = ss.merge(
                rt[["hmm_col", "resnum", "aa", "rsa", "xyz", "dist_ser", "dist_nterm", "dist_cterm", "dist_terminus"]],
                on="hmm_col",
                how="inner",
            ).sort_values("hmm_col").reset_index(drop=True)
            coords.append(df.drop(columns="xyz").assign(reference=ref))
            for thr_name, sigcol, thr in (("q<0.1", "q", pb.Q_SIG), ("p<0.05", "p", pb.P_SENS)):
                for d in pb.DIRECTIONS:
                    sig = ((df[sigcol] < thr) & (df["shift"] == d)).to_numpy()
                    if sig.sum() < 3:
                        tests.append({
                            "set_id": s,
                            "direction": d,
                            "reference": ref,
                            "threshold": thr_name,
                            "n_sig": int(sig.sum()),
                            "note": "fewer than 3 sites",
                        })
                        continue
                    for row in _permutation_test_with_quantiles(df, sig, rng):
                        primary = (s in pb.PRIMARY_SETS and ri == 0 and thr_name == "q<0.1"
                                   and row["null"] == "stratified")
                        tests.append({
                            "set_id": s,
                            "direction": d,
                            "reference": ref,
                            "threshold": thr_name,
                            "primary": primary,
                            **row,
                        })

    T = pd.DataFrame(tests)
    prim = T["primary"].eq(True)
    pvals = np.concatenate([T.loc[prim, "p_cluster"].to_numpy(), T.loc[prim, "p_junction"].to_numpy()])
    qv = pb.bh(pvals)
    k = int(prim.sum())
    T.loc[prim, "q_cluster_BH8"] = qv[:k]
    T.loc[prim, "q_junction_BH8"] = qv[k:]

    T.to_csv(OUT / "Fig4C_Site_Patch_Tests_Clean_2026.tsv", sep="\t", index=False)
    C = pd.concat(coords, ignore_index=True)
    C.to_csv(OUT / "Fig4C_Site_Coordinates_Clean_2026.tsv", sep="\t", index=False)

    git = subprocess.run(["git", "-C", str(BASE), "log", "-1", "--format=%h %cs", "--", str(pb.SITES)],
                         capture_output=True, text=True).stdout.strip()
    lines = [
        f"Fig. 4C clean site patch tests (ser_codon_box_switch == False; {dt.date.today()}; "
        f"Contrast-FEL commit {git or 'uncommitted'})",
        f"Significant: q < {pb.Q_SIG} (sensitivity p < {pb.P_SENS}); contacts: CA-CA <= {pb.CONTACT_A} A and "
        f">= {pb.MIN_SEQ_SEP} HMM columns apart; {pb.N_PERM} permutations per null; seed {pb.SEED}",
        "",
        "Dropped ser_codon_box_switch == True rows across evaluated sets:",
        dropped[["set_id", "family", "hmm_col", "shift", "q", "ser_box_test", "ser_box_reference"]].to_string(index=False),
        "",
        "References (catalytic Ser, SBL-domain termini, N-C terminus distance):",
    ]
    for i in infos:
        lines.append(
            f"  {i['family']} {i['reference']}: chain {i['chain']}, {i['n_mapped']}/{i['n_res']} residues "
            f"mapped; Ser {i['ser']}; N {i['nterm']}; C {i['cterm']}; N-C {i['n_c_distance']:.1f} A"
        )
    cols_prim = [
        "set_id", "direction", "n_sig",
        "contacts_obs", "contacts_null_mean", "contacts_null_q025", "contacts_null_q975", "p_cluster", "q_cluster_BH8",
        "median_dist_terminus_obs", "median_dist_terminus_null_q500", "median_dist_terminus_null_q025",
        "median_dist_terminus_null_q975", "p_junction", "q_junction_BH8",
        "median_dist_ser_obs", "median_dist_ser_null_q500", "median_dist_ser_null_q025",
        "median_dist_ser_null_q975", "p_ser_two_sided",
    ]
    lines += ["", "Primary tests (stratified null, q < 0.1, primary reference; BH over 8):"]
    lines.append(T.loc[prim, cols_prim].to_string(index=False))

    cs = T[(T["set_id"].isin(pb.PRIMARY_SETS)) & (T["null"] == "circular_shift") & (T["threshold"] == "q<0.1")
           & T["reference"].isin([v[0] for v in pb.REFS.values()])]
    lines += ["", "Circular-shift null, primary sets (q < 0.1, primary reference):"]
    lines.append(cs[["set_id", "direction", "n_sig", "contacts_obs", "contacts_null_mean", "p_cluster",
                     "median_dist_terminus_obs", "median_dist_terminus_null_q500", "p_junction",
                     "median_dist_ser_obs", "median_dist_ser_null_q500", "p_ser_two_sided"]].to_string(index=False))

    sec = T[(~T["set_id"].isin(pb.PRIMARY_SETS)) & (T["null"] == "stratified") & (T["threshold"] == "q<0.1")
            & T["reference"].isin([v[0] for v in pb.REFS.values()])]
    lines += ["", "Secondary sets (stratified null, q < 0.1, primary reference):"]
    lines.append(sec[["set_id", "direction", "n_sig", "contacts_obs", "contacts_null_mean", "p_cluster",
                      "median_dist_terminus_obs", "median_dist_terminus_null_q500", "p_junction",
                      "median_dist_ser_obs", "median_dist_ser_null_q500", "p_ser_two_sided"]].to_string(index=False))

    few = T[T["note"].notna()] if "note" in T else pd.DataFrame()
    if len(few):
        lines += ["", "Skipped (fewer than 3 significant sites):"]
        lines.append(few[["set_id", "direction", "reference", "threshold", "n_sig"]].drop_duplicates().to_string(index=False))

    rr = T[(T["null"] == "stratified") & (T["threshold"] == "q<0.1") & T["set_id"].isin(pb.PRIMARY_SETS)]
    lines += ["", "Reference robustness (stratified null, q < 0.1):"]
    lines.append(rr[["set_id", "direction", "reference", "n_sig", "p_cluster", "p_junction", "p_ser_two_sided"]]
                 .to_string(index=False))

    summary_txt = "\n".join(lines) + "\n"
    (OUT / "Fig4C_Summary_2026.txt").write_text(summary_txt)
    return T, C, summary_txt


# ------------------------------------------------------------------ main
def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df_a = build_panel_a()
    df_b = build_panel_b()
    df_c_tests, df_c_coords, summary_txt = build_panel_c()

    print(f"Panel A rows: {len(df_a)} (AF3={(df_a['source_type'] == 'af3').sum()}, "
          f"crystal={(df_a['source_type'] == 'crystal').sum()})")
    print(f"Panel B rows: {len(df_b)}")
    print(f"Panel C test rows: {len(df_c_tests)}; coord rows: {len(df_c_coords)}")
    print()
    print(summary_txt)


if __name__ == "__main__":
    main()
