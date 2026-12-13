#!/usr/bin/env python3
"""Fig. 4A support: lDDT of the active-site pocket and of the rest of the SBL fold in the AF3 models.

Each AF3 model's SBL domain (model_0, the top-ranked model; the SBL segment of the job manifest) is scored against the
bacterial crystal references of its family (pb.REFS: PF00144 1cef [primary], 1bls, 1ei5; PF13354 1bue [primary], 1blp,
1axb). Residues of model and reference are paired by Pfam HMM match column (hmmalign, the same mapping as panels A-C);
residues in insert states have no partner and are left out on both sides.

lDDT (Mariani et al. 2013), written here in numpy because OpenStructure is not installed:
  pairs      every pair of atoms from different residues of the reference that are <= 15 A apart (inclusion radius);
  preserved  |d_model - d_ref| < t for t in 0.5, 1, 2, 4 A; the score is the mean over the four thresholds of the
             fraction of preserved pairs; a pair whose model atom is missing (no residue at that HMM column, or the
             atom absent) counts as not preserved.
  atom sets  CA (one atom per residue) and backbone (N, CA, C, O). Side chains are not scored: model and crystal are
             homologues with different sequences, so side-chain atoms do not correspond.
  residue sets (from the reference)
             pocket    residues with any heavy atom <= 10 A from the catalytic Ser OG of the reference (Ser at HMM
                       column 54 in PF00144, 42 in PF13354);
             scaffold  every other mapped reference residue;
             global    all mapped reference residues.
             A set's score pools the pairs of all its atoms (each atom's pairs reach any residue of the domain).
Crystal-vs-crystal rows (each non-primary reference scored against the primary one) give the lDDT expected between
bacterial homologues of the same family, as a scale for the AF3 values.

Outputs (results/reanalysis_2026/07_structure_fig4/panelA_lddt/):
  Fig4A_Pocket_Scaffold_LDDT_2026.tsv       one row per model (or crystal) x reference x atom set
  Fig4A_LDDT_Per_Residue_2026.tsv           per-residue CA-lDDT against the primary reference
  Fig4A_LDDT_Summary_2026.txt
"""

from __future__ import annotations

import datetime as dt
import subprocess
import sys
from pathlib import Path

if sys.platform.startswith("win"):
    try:
        import pandas  # noqa: F401
        from Bio.PDB import MMCIFParser  # noqa: F401
    except ImportError:  # default Windows Python lacks pandas / Biopython: re-run inside WSL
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

F4 = pb.RES / "07_structure_fig4"
MANIFEST = F4 / "af3_server_inputs" / "AF3_Server_Job_Manifest_2026.tsv"
MODELS_DIR = F4 / "af3_server_results" / "extracted"
GEOM = F4 / "panelABC_metrics" / "Fig4A_Catalytic_Geometry_2026.tsv"
OUT = F4 / "panelA_lddt"

R0 = 15.0
THRESHOLDS = (0.5, 1.0, 2.0, 4.0)
POCKET_A = 10.0
SER_COL = {"PF00144": 54, "PF13354": 42}
ATOM_SETS = {"CA": ("CA",), "backbone": ("N", "CA", "C", "O")}


# ---------------------------------------------------------------- structures as {hmm_col: residue}
def _residues(chain) -> list[dict]:
    out = []
    for r in chain:
        aa = pb.AA3.get(r.get_resname().strip().upper())
        if aa is None or "CA" not in r:
            continue
        out.append({"resnum": f"{r.id[1]}{r.id[2].strip()}", "pos": r.id[1], "aa": aa,
                    "atoms": {a.get_name(): a.get_coord().astype(float) for a in r if a.element != "H"},
                    "plddt": float(r["CA"].get_bfactor())})
    return out


def by_column(res: list[dict], fam: str) -> dict[int, dict]:
    cols = pb.hmm_columns("".join(r["aa"] for r in res), fam)
    out: dict[int, dict] = {}
    for r, c in zip(res, cols):
        if c is not None and c not in out:
            out[c] = r
    return out


def crystal(ref: str, fam: str) -> dict[int, dict]:
    model = PDBParser(QUIET=True).get_structure(ref, str(pb.PDB_DIR / f"{ref}.pdb"))[0]
    chain = max(model, key=lambda ch: sum(1 for r in ch if is_aa(r, standard=True) and "CA" in r))
    return by_column(_residues(chain), fam)


def af3_sbl(m: pd.Series) -> dict[int, dict]:
    job = m["job_name"].lower()
    cif = MODELS_DIR / job / f"fold_{job}_model_0.cif"
    chain = next(iter(MMCIFParser(QUIET=True).get_structure(job, str(cif))[0]))
    s0, s1 = int(m["sbl_start_in_window"]), int(m["sbl_end_in_window"])
    return by_column([r for r in _residues(chain) if s0 <= r["pos"] <= s1], m["family"])


# ---------------------------------------------------------------- lDDT
def pocket_columns(ref: dict[int, dict], fam: str) -> set[int]:
    og = ref[SER_COL[fam]]["atoms"]["OG"]
    return {c for c, r in ref.items()
            if min(np.linalg.norm(x - og) for x in r["atoms"].values()) <= POCKET_A}


def lddt(ref: dict[int, dict], mod: dict[int, dict], names: tuple[str, ...],
         sets: dict[str, set[int]]) -> tuple[dict[str, float], dict[str, int], dict[int, float]]:
    """Pooled lDDT per residue set, number of reference pairs per set, and per-residue lDDT."""
    keys, rxyz, mxyz = [], [], []
    for c in sorted(ref):
        for nm in names:
            if nm in ref[c]["atoms"]:
                keys.append(c)
                rxyz.append(ref[c]["atoms"][nm])
                ma = mod.get(c, {}).get("atoms", {}).get(nm)
                mxyz.append(ma if ma is not None else np.full(3, np.nan))
    keys = np.array(keys)
    rxyz, mxyz = np.array(rxyz), np.array(mxyz)
    dr = np.linalg.norm(rxyz[:, None] - rxyz[None], axis=-1)
    dm = np.linalg.norm(mxyz[:, None] - mxyz[None], axis=-1)
    incl = (dr <= R0) & (keys[:, None] != keys[None])
    diff = np.abs(dm - dr)  # nan where a model atom is missing -> comparisons are False (not preserved)
    pres = np.mean([np.where(incl, diff < t, False) for t in THRESHOLDS], axis=0)  # per pair, 0..1
    n_pairs = incl.sum(1)
    s_pairs = pres.sum(1)
    scores, counts = {}, {}
    for name, cols in sets.items():
        sel = np.isin(keys, list(cols))
        counts[name] = int(n_pairs[sel].sum())
        scores[name] = float(s_pairs[sel].sum() / n_pairs[sel].sum()) if n_pairs[sel].sum() else np.nan
    per_res = {}
    for c in np.unique(keys):
        sel = keys == c
        per_res[int(c)] = float(s_pairs[sel].sum() / n_pairs[sel].sum()) if n_pairs[sel].sum() else np.nan
    return scores, counts, per_res


# ---------------------------------------------------------------- main
def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    man = pd.read_csv(MANIFEST, sep="\t")
    geom = pd.read_csv(GEOM, sep="\t").set_index("structure_id")
    refs = {(fam, ref): crystal(ref, fam) for fam, lst in pb.REFS.items() if fam in SER_COL for ref in lst}

    rows, per_rows = [], []

    def score(sid: str, kind: str, fam: str, mod: dict[int, dict], extra: dict) -> None:
        for ri, ref_name in enumerate(pb.REFS[fam]):
            ref = refs[(fam, ref_name)]
            if kind == "crystal" and (ri != 0 or ref_name == sid):
                continue  # crystal controls: each non-primary crystal against the primary one only
            pocket = pocket_columns(ref, fam)
            sets = {"pocket": pocket, "scaffold": set(ref) - pocket, "global": set(ref)}
            for aset, names in ATOM_SETS.items():
                sc, n, per = lddt(ref, mod, names, sets)
                rows.append({"structure_id": sid, "source_type": kind, "family": fam, "reference": ref_name,
                             "primary_reference": ri == 0, "atom_set": aset, **extra,
                             "n_ref_residues": len(ref), "n_pocket_residues": len(pocket),
                             "n_aligned_residues": len(set(ref) & set(mod)),
                             "n_aligned_pocket": len(pocket & set(mod)),
                             "lddt_pocket": round(sc["pocket"], 4), "lddt_scaffold": round(sc["scaffold"], 4),
                             "lddt_global": round(sc["global"], 4),
                             "pocket_minus_scaffold": round(sc["pocket"] - sc["scaffold"], 4),
                             "n_pairs_pocket": n["pocket"], "n_pairs_scaffold": n["scaffold"]})
                if ri == 0 and aset == "CA":
                    for c, v in per.items():
                        per_rows.append({"structure_id": sid, "source_type": kind, "family": fam,
                                         "reference": ref_name, "hmm_col": c, "ref_res": f"{ref[c]['aa']}{ref[c]['resnum']}",
                                         "model_res": f"{mod[c]['aa']}{mod[c]['resnum']}" if c in mod else "",
                                         "model_plddt": mod[c]["plddt"] if c in mod and kind == "af3" else np.nan,
                                         "pocket": c in pocket, "ca_lddt": round(v, 4)})

    for (fam, ref_name), ref in refs.items():
        score(ref_name, "crystal", fam, ref, {"class": "crystal", "asr_tip_state": "Crystal",
                                              "pass_triad_plddt80": True, "sbl_mean_plddt": np.nan})
    for _, m in man.iterrows():
        g = geom.loc[m["job_name"]]
        score(m["job_name"], "af3", m["family"], af3_sbl(m),
              {"class": m["class"], "asr_tip_state": m["asr_tip_state"],
               "pass_triad_plddt80": bool(g["pass_triad_plddt80"]), "sbl_mean_plddt": g["sbl_mean_plddt"]})
        print(m["job_name"], flush=True)

    T = pd.DataFrame(rows)
    P = pd.DataFrame(per_rows)
    T.to_csv(OUT / "Fig4A_Pocket_Scaffold_LDDT_2026.tsv", sep="\t", index=False)
    P.to_csv(OUT / "Fig4A_LDDT_Per_Residue_2026.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- summary
    from scipy.stats import wilcoxon

    lines = [f"Fig. 4A pocket / scaffold lDDT of the AF3 SBL domains against bacterial crystals ({dt.date.today()})",
             f"lDDT: inclusion radius {R0} A, thresholds {THRESHOLDS} A; residues paired by Pfam HMM column; "
             f"pocket = reference residues with a heavy atom <= {POCKET_A} A from the catalytic Ser OG", ""]
    prim = T[T["primary_reference"]]
    for aset in ATOM_SETS:
        lines.append(f"Primary reference, {aset} lDDT (median [range]):")
        for (fam, kind, sel), d in prim[prim["atom_set"] == aset].groupby(
                ["family", "source_type", prim["pass_triad_plddt80"].map({True: "triad pLDDT>=80", False: "triad pLDDT<80"})]):
            f = lambda c: f"{d[c].median():.3f} [{d[c].min():.3f}-{d[c].max():.3f}]"
            lines.append(f"  {fam} {kind:7s} {sel:16s} n={len(d):2d}  pocket {f('lddt_pocket')}  "
                         f"scaffold {f('lddt_scaffold')}  global {f('lddt_global')}")
        for fam in SER_COL:
            d = prim[(prim["atom_set"] == aset) & (prim["family"] == fam) & (prim["source_type"] == "af3")
                     & prim["pass_triad_plddt80"]]
            if len(d) >= 5:
                w = wilcoxon(d["lddt_pocket"], d["lddt_scaffold"])
                lines.append(f"  {fam} AF3 (triad pLDDT>=80, n={len(d)}): pocket > scaffold in "
                             f"{int((d['pocket_minus_scaffold'] > 0).sum())}/{len(d)}; median difference "
                             f"{d['pocket_minus_scaffold'].median():+.3f}; Wilcoxon signed-rank p = {w.pvalue:.2g}")
        lines.append("")
    lines.append("Reference robustness (CA, AF3 triad pLDDT>=80; median pocket / scaffold per reference):")
    d = T[(T["atom_set"] == "CA") & (T["source_type"] == "af3") & T["pass_triad_plddt80"]]
    for (fam, ref), x in d.groupby(["family", "reference"]):
        lines.append(f"  {fam} {ref:30s} n={len(x):2d}  pocket {x['lddt_pocket'].median():.3f}  "
                     f"scaffold {x['lddt_scaffold'].median():.3f}")
    lines += ["", "Pocket size on each reference: " + "; ".join(
        f"{r} {int(x['n_pocket_residues'].iloc[0])}/{int(x['n_ref_residues'].iloc[0])}"
        for r, x in T.groupby("reference"))]
    (OUT / "Fig4A_LDDT_Summary_2026.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
