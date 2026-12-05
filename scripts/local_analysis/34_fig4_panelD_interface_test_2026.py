#!/usr/bin/env python3
"""Fig. 4D: test the predictions of Fig4B_Frozen_Predictions_2026.md on the full-length AlphaFold 3 models.

SUPERSEDED (2026-12-01) by 35_fig4_panelD_af3_interface_test_2026.py (outputs in panelD_af3_interface/), which Fig. 4,
FigS_Structure_Tests and the docking-face analysis now read. Kept with its outputs (panelD_interfaces/) as the first
run of the frozen test; its interface residues agree with the new run on every mapped SBL residue. The loose-partner
sensitivity tests (S4-S7) exist only here.

Inputs: the top-ranked model (model_0) and its PAE (full_data_0) of every AlphaFold Server job listed in
AF3_Server_Job_Manifest_2026.tsv, extracted to 07_structure_fig4/af3_server_results/extracted/<job>/.

Definitions (as frozen before the models were downloaded):
  partner     residues inside the annotated non-SBL Pfam domains of the submitted window (domains_in_window)
  interface   SBL-domain residues with any heavy atom within CONTACT_A of a partner heavy atom, counted only where
              the inter-domain PAE of that residue pair is < PAE_MAX. The PAE matrix is not symmetric; the pair value
              used is the mean of PAE[i, j] and PAE[j, i] (choice made here, before the test was run).
  sites       Contrast-FEL sites of the comparison (q < 0.1, one direction), matched by HMM column: the SBL domain
              of each model is hmmaligned to the family HMM, as in panel B.
  statistic   per HMM column, the fraction of models in which that column is an interface residue (over the models
              in which it is mapped); the statistic is the mean fraction over the significant sites.
  null        the same stratified draw as panel B: tested sites of the comparison mapped on the primary reference,
              3 x 3 strata of reference RSA tertile x substitution-rate tertile, N_PERM draws, one-sided (enrichment).

Tests
  P1  PF00144_VirionFusion_bact lower_in_test, PF00144 virion-fusion models (all; C-terminal-layout models alone)
  P2  PF00144_VirionFusion_bact higher_in_test, same models (prediction: not enriched)
  P3  PF13354 virion-fusion TMP-window models: catalytic residues at HMM columns 42 / 103 / 185 / 203 are not at the
      interface, and no confident partner residue lies within CONTACT_A of them
Secondary (not frozen; reported as such): within-viral PF00144 comparison, PF13354_Fused on the PF13354 TMP-window
models, and a looser partner definition (every non-SBL residue with pLDDT >= 70, linkers included). Because residues
just outside a Pfam envelope still belong to the SBL fold, the loose definition is repeated without the residues
within 10 and 20 positions of the envelope (S6, S7): enrichment that disappears there is intra-domain packing.

Outputs (results/reanalysis_2026/07_structure_fig4/panelD_interfaces/):
  Fig4D_Model_Summary_2026.tsv        one row per model: confidence, layout, interface size, inter-domain PAE
  Fig4D_Interface_Residues_2026.tsv   interface residues of every model (HMM column, partner domain, PAE)
  Fig4D_Column_Interface_Frequency_2026.tsv   per HMM column interface frequency by model group
  Fig4D_Prediction_Tests_2026.tsv     P1 / P2 and secondary enrichment tests
  Fig4D_P3_Catalytic_Residues_2026.tsv
  Fig4D_Prediction_Report_2026.txt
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
    except ImportError:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        import sbl_config as _cfg

        sys.exit(subprocess.run(_cfg.linux_cmd(_cfg.WSL_PY, _cfg.to_wsl_path(Path(__file__).resolve()),
                                               *sys.argv[1:])).returncode)

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; pb = _il.import_module("31_fig4_panelB_site_patch_test_2026")  # noqa: E402

BASE = pb.BASE
F4 = pb.RES / "07_structure_fig4"
MANIFEST = F4 / "af3_server_inputs" / "AF3_Server_Job_Manifest_2026.tsv"
MODELS = F4 / "af3_server_results" / "extracted"
OUT = F4 / "panelD_interfaces"

CONTACT_A = 5.0
PAE_MAX = 10.0
PLDDT_LOOSE = 70.0
FLANK_EXCL = (10, 20)  # loose partner minus the residues within k positions of the SBL Pfam envelope
N_PERM = 10000
SEED = 20261130
P3_COLS = {42: "S70 (SxxK)", 103: "S130 (SDN)", 185: "N214", 203: "D233"}
DOM_RX = re.compile(r"([^;()]+)\((\d+)-(\d+)\)")
FAM_DOMAIN = {"PF00144": "Beta-lactamase", "PF13354": "Beta-lactamase2"}


# ---------------------------------------------------------------- one model
def load_model(job: str) -> tuple[pd.DataFrame, np.ndarray, dict]:
    d = MODELS / job.lower()
    st = MMCIFParser(QUIET=True).get_structure(job, str(d / f"fold_{job.lower()}_model_0.cif"))[0]
    chain = next(iter(st))
    rows = []
    for r in chain:
        heavy = [a for a in r if a.element != "H"]
        rows.append({"res": r.id[1], "aa": pb.AA3.get(r.get_resname(), "X"),
                     "xyz": np.stack([a.get_coord() for a in heavy]).astype(float),
                     "plddt": float(np.mean([a.get_bfactor() for a in heavy]))})
    fd = json.loads((d / f"fold_{job.lower()}_full_data_0.json").read_text())
    pae = np.asarray(fd["pae"], float)
    if fd["token_res_ids"] != [r["res"] for r in rows]:
        raise RuntimeError(f"{job}: PAE tokens do not match residues")
    summ = json.loads((d / f"fold_{job.lower()}_summary_confidences_0.json").read_text())
    return pd.DataFrame(rows), pae, summ


def min_dist(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def residue_contacts(res: pd.DataFrame, sbl_idx: np.ndarray, part_idx: np.ndarray, pae: np.ndarray) -> pd.DataFrame:
    """All SBL x partner residue pairs with heavy-atom distance <= CONTACT_A (pre-filtered on CA-free centroids)."""
    cen = np.stack([x.mean(0) for x in res["xyz"]])
    rad = np.array([np.sqrt(((x - x.mean(0)) ** 2).sum(1)).max() for x in res["xyz"]])
    out = []
    for i in sbl_idx:
        near = part_idx[np.linalg.norm(cen[part_idx] - cen[i], axis=1) <= rad[part_idx] + rad[i] + CONTACT_A]
        for j in near:
            d = min_dist(res["xyz"].iat[i], res["xyz"].iat[j])
            if d <= CONTACT_A:
                out.append({"i": i, "j": j, "dist": d, "pae_pair": (pae[i, j] + pae[j, i]) / 2})
    return pd.DataFrame(out, columns=["i", "j", "dist", "pae_pair"])


def analyse_model(m: pd.Series) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    res, pae, summ = load_model(m["job_name"])
    if len(res) != int(m["window_len"]):
        raise RuntimeError(f"{m['job_name']}: {len(res)} residues vs window {m['window_len']}")
    s0, s1 = int(m["sbl_start_in_window"]), int(m["sbl_end_in_window"])
    doms = [(n, int(a), int(b)) for n, a, b in DOM_RX.findall(m["domains_in_window"])]
    partners = [(n, a, b) for n, a, b in doms if not (a == s0 and b == s1)]
    pos = res["res"].to_numpy()
    sbl_idx = np.flatnonzero((pos >= s0) & (pos <= s1))
    part_of = {}
    for n, a, b in partners:
        for k in np.flatnonzero((pos >= a) & (pos <= b)):
            part_of[k] = n
    part_idx = np.array(sorted(part_of), int)
    loose_idx = np.flatnonzero(((pos < s0) | (pos > s1)) & (res["plddt"].to_numpy() >= PLDDT_LOOSE))
    n_side = any(b < s0 for _, a, b in partners)
    c_side = any(a > s1 for _, a, b in partners)
    layout = {(True, True): "both", (True, False): "N", (False, True): "C"}.get((n_side, c_side), "none")

    cols = pb.hmm_columns("".join(res["aa"].iloc[sbl_idx]), m["family"])
    col_of = {int(sbl_idx[k]): c for k, c in enumerate(cols) if c is not None}

    C = residue_contacts(res, sbl_idx, part_idx, pae) if len(part_idx) else pd.DataFrame(columns=["i", "j", "dist", "pae_pair"])
    CL = residue_contacts(res, sbl_idx, loose_idx, pae) if len(loose_idx) else pd.DataFrame(columns=["i", "j", "dist", "pae_pair"])
    conf = C[C["pae_pair"] < PAE_MAX]
    loose = CL[CL["pae_pair"] < PAE_MAX]
    # residues just outside the Pfam envelope still belong to the SBL fold: distance (in residues) from the envelope
    ppos = pos[loose["j"].to_numpy().astype(int)] if len(loose) else np.array([], int)
    lsep = np.where(ppos < s0, s0 - ppos, ppos - s1)
    loose_far = {k: set(loose["i"].to_numpy()[lsep > k]) for k in FLANK_EXCL}

    inter = []
    for i, g in conf.groupby("i"):
        best = g.loc[g["pae_pair"].idxmin()]
        inter.append({"job_name": m["job_name"], "family": m["family"], "class": m["class"], "layout": layout,
                      "window_res": int(pos[i]), "aa": res["aa"].iat[i], "hmm_col": col_of.get(int(i)),
                      "plddt": round(res["plddt"].iat[i], 1), "partner_domain": part_of[int(best["j"])],
                      "partner_res": int(pos[int(best["j"])]), "min_dist": round(g["dist"].min(), 2),
                      "min_pae_pair": round(best["pae_pair"], 2), "n_partner_contacts": len(g)})
    I = pd.DataFrame(inter)

    # P3 material: catalytic residues vs the partner
    cat = []
    inv = {c: i for i, c in col_of.items()}
    for c, lab in P3_COLS.items():
        i = inv.get(c)
        row = {"job_name": m["job_name"], "family": m["family"], "class": m["class"], "hmm_col": c, "label": lab}
        if i is None or not len(part_idx):
            cat.append({**row, "mapped": i is not None})
            continue
        dmin = min(min_dist(res["xyz"].iat[i], res["xyz"].iat[j]) for j in part_idx)
        confident = [min_dist(res["xyz"].iat[i], res["xyz"].iat[j]) for j in part_idx
                     if (pae[i, j] + pae[j, i]) / 2 < PAE_MAX]
        cat.append({**row, "mapped": True, "model_res": f"{res['aa'].iat[i]}{pos[i]}",
                    "min_dist_partner_any": round(dmin, 2),
                    "min_dist_partner_confident": round(min(confident), 2) if confident else np.nan,
                    "interface": bool(i in set(conf["i"]))})
    P3 = pd.DataFrame(cat)

    inter_pae = pae[np.ix_(sbl_idx, part_idx)] if len(part_idx) else np.array([[np.nan]])
    summary = {"job_name": m["job_name"], "uid": m["uid"], "family": m["family"], "class": m["class"],
               "window_len": int(m["window_len"]), "layout": layout,
               "partners": ";".join(n for n, _, _ in partners), "ptm": summ["ptm"],
               "ranking_score": summ["ranking_score"], "fraction_disordered": summ["fraction_disordered"],
               "has_clash": summ["has_clash"], "sbl_mean_plddt": round(res["plddt"].iloc[sbl_idx].mean(), 1),
               "partner_mean_plddt": round(res["plddt"].iloc[part_idx].mean(), 1) if len(part_idx) else np.nan,
               "sbl_hmm_cols_mapped": len(col_of),
               "inter_domain_pae_median": round(float(np.nanmedian((inter_pae + (pae[np.ix_(part_idx, sbl_idx)].T if len(part_idx) else inter_pae)) / 2)), 2),
               "contact_pairs_any_pae": len(C), "contact_pairs_confident": len(conf),
               "interface_residues": int(conf["i"].nunique()),
               "interface_residues_any_pae": int(C["i"].nunique()) if len(C) else 0,
               "interface_residues_loose_partner": int(loose["i"].nunique()) if len(loose) else 0,
               "interface_residues_loose_beyond10": len(loose_far[10]),
               "_cols": col_of, "_iface": set(conf["i"]), "_iface_loose": set(loose["i"]),
               **{f"_iface_loose{k}": v for k, v in loose_far.items()}}
    return summary, I, P3


# ---------------------------------------------------------------- enrichment test
def column_frequency(models: list[dict], key: str) -> pd.Series:
    num, den = {}, {}
    for s in models:
        for i, c in s["_cols"].items():
            den[c] = den.get(c, 0) + 1
            num[c] = num.get(c, 0) + (i in s[key])
    return pd.Series({c: num[c] / den[c] for c in den}, name="freq").sort_index()


def enrichment(sites: pd.DataFrame, set_id: str, direction: str, fam: str, freq: pd.Series,
               rng: np.random.Generator) -> dict:
    ref = pb.REFS[fam][0]
    rt, _ = pb.reference_table(ref, fam)
    ss = sites[(sites["set_id"] == set_id) & sites["q"].notna()]
    df = ss.merge(rt[["hmm_col", "rsa"]], on="hmm_col", how="inner")
    df = df[df["hmm_col"].isin(freq.index)].sort_values("hmm_col").reset_index(drop=True)
    sig = ((df["q"] < pb.Q_SIG) & (df["shift"] == direction)).to_numpy()
    f = freq.reindex(df["hmm_col"]).to_numpy()
    obs = float(f[sig].mean()) if sig.any() else np.nan
    st = pb.strata(df)
    groups = {s: np.flatnonzero(st == s) for s in np.unique(st)}
    need = {s: int(sig[g].sum()) for s, g in groups.items()}
    sims = np.array([f[np.concatenate([rng.choice(g, need[s], replace=False) for s, g in groups.items() if need[s]])].mean()
                     for _ in range(N_PERM)])
    sig_cols = df.loc[sig, "hmm_col"].to_numpy()
    return {"set_id": set_id, "direction": direction, "n_tested_mapped": len(df), "n_sig": int(sig.sum()),
            "n_sig_ever_interface": int((f[sig] > 0).sum()),
            "mean_freq_sig": round(obs, 4), "mean_freq_null": round(float(sims.mean()), 4),
            "mean_freq_all_tested": round(float(f.mean()), 4),
            "ratio": round(obs / sims.mean(), 2) if sims.mean() > 0 else np.nan,
            "p_enriched": (1 + np.sum(sims >= obs)) / (N_PERM + 1),
            "p_depleted": (1 + np.sum(sims <= obs)) / (N_PERM + 1),
            "sig_cols_interface": ",".join(str(c) for c, x in zip(sig_cols, f[sig]) if x > 0)}


# ---------------------------------------------------------------- main
def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    man = pd.read_csv(MANIFEST, sep="\t")
    sites = pd.read_csv(pb.SITES, sep="\t")

    summ, ifaces, p3 = [], [], []
    for _, m in man.iterrows():
        s, I, P3 = analyse_model(m)
        summ.append(s)
        ifaces.append(I)
        p3.append(P3)
        print(f"{m['job_name']}: layout {s['layout']}, interface {s['interface_residues']} "
              f"(any PAE {s['interface_residues_any_pae']}), inter-domain PAE median {s['inter_domain_pae_median']}")
    S = pd.DataFrame([{k: v for k, v in s.items() if not k.startswith("_")} for s in summ])
    I = pd.concat(ifaces, ignore_index=True)
    P3 = pd.concat(p3, ignore_index=True)

    def grp(fam, cls, layout=None):
        return [s for s in summ if s["family"] == fam and s["class"] == cls and (layout is None or s["layout"] == layout)]

    groups = {"PF00144_VF_all": grp("PF00144", "VF"), "PF00144_VF_Clayout": grp("PF00144", "VF", "C"),
              "PF13354_VF_TMPwindow": grp("PF13354", "VF")}
    freqs = {g: column_frequency(v, "_iface") for g, v in groups.items()}
    keys = {"frozen": "_iface", "loose": "_iface_loose", **{f"loose_beyond{k}": f"_iface_loose{k}" for k in FLANK_EXCL}}
    allf = {pdef: {g: column_frequency(v, key) for g, v in groups.items()} for pdef, key in keys.items()}
    freqs = allf["frozen"]
    F = pd.concat({f"{g}_{pdef}": f for pdef, d in allf.items() for g, f in d.items()}, axis=1)
    F.index.name = "hmm_col"

    plan = [  # (label, frozen, set_id, direction, family, model group, partner definition)
        ("P1", True, "PF00144_VirionFusion_bact", "lower_in_test", "PF00144", "PF00144_VF_all", "frozen"),
        ("P1_Clayout", True, "PF00144_VirionFusion_bact", "lower_in_test", "PF00144", "PF00144_VF_Clayout", "frozen"),
        ("P2", True, "PF00144_VirionFusion_bact", "higher_in_test", "PF00144", "PF00144_VF_all", "frozen"),
        ("P2_Clayout", True, "PF00144_VirionFusion_bact", "higher_in_test", "PF00144", "PF00144_VF_Clayout", "frozen"),
        ("S1_withinviral", False, "PF00144_VirionFusion", "lower_in_test", "PF00144", "PF00144_VF_all", "frozen"),
        ("S2_PF13354_lower", False, "PF13354_Fused", "lower_in_test", "PF13354", "PF13354_VF_TMPwindow", "frozen"),
        ("S3_PF13354_higher", False, "PF13354_Fused", "higher_in_test", "PF13354", "PF13354_VF_TMPwindow", "frozen"),
        ("S4_P1_loosePartner", False, "PF00144_VirionFusion_bact", "lower_in_test", "PF00144", "PF00144_VF_all", "loose"),
        ("S5_P2_loosePartner", False, "PF00144_VirionFusion_bact", "higher_in_test", "PF00144", "PF00144_VF_all", "loose"),
        ("S6_P1_loose_beyond10", False, "PF00144_VirionFusion_bact", "lower_in_test", "PF00144", "PF00144_VF_all",
         "loose_beyond10"),
        ("S7_P1_loose_beyond20", False, "PF00144_VirionFusion_bact", "lower_in_test", "PF00144", "PF00144_VF_all",
         "loose_beyond20"),
    ]
    tests = []
    for lab, frozen, sid, d, fam, g, pdef in plan:
        r = enrichment(sites, sid, d, fam, allf[pdef][g], rng)
        tests.append({"test": lab, "frozen": frozen, "model_group": g, "n_models": len(groups[g]),
                      "partner_definition": pdef,
                      "models_with_interface": sum(1 for s in groups[g] if s[keys[pdef]]), **r})
    T = pd.DataFrame(tests)

    S.to_csv(OUT / "Fig4D_Model_Summary_2026.tsv", sep="\t", index=False)
    I.to_csv(OUT / "Fig4D_Interface_Residues_2026.tsv", sep="\t", index=False)
    F.reset_index().to_csv(OUT / "Fig4D_Column_Interface_Frequency_2026.tsv", sep="\t", index=False)
    T.to_csv(OUT / "Fig4D_Prediction_Tests_2026.tsv", sep="\t", index=False)
    P3.to_csv(OUT / "Fig4D_P3_Catalytic_Residues_2026.tsv", sep="\t", index=False)

    p3v = P3[(P3["family"] == "PF13354") & (P3["class"] == "VF")]
    lines = [f"Fig. 4D: frozen predictions tested on the AlphaFold 3 models ({dt.date.today()})",
             f"Interface: heavy atoms <= {CONTACT_A} A to an annotated partner Pfam domain, pair PAE "
             f"(mean of both directions) < {PAE_MAX} A; top-ranked model per job; {N_PERM} stratified draws; seed {SEED}",
             f"Predictions: {F4 / 'panelB_site_patches' / 'Fig4B_Frozen_Predictions_2026.md'}", "",
             "Models:"]
    lines.append(S[["job_name", "layout", "partners", "ptm", "sbl_mean_plddt", "partner_mean_plddt",
                    "inter_domain_pae_median", "interface_residues", "interface_residues_any_pae",
                    "interface_residues_loose_partner", "interface_residues_loose_beyond10"]].to_string(index=False))
    t = T.set_index("test")
    hold = lambda lab, want: "holds" if (t.at[lab, "p_enriched"] < 0.05) == want else "fails"  # noqa: E731
    lines += ["", "Verdicts on the frozen predictions (one-sided enrichment, alpha 0.05):",
              f"  P1  {hold('P1', True)} (p = {t.at['P1', 'p_enriched']:.3f}; C-terminal layout p = "
              f"{t.at['P1_Clayout', 'p_enriched']:.3f})",
              f"  P2  {hold('P2', False)} (p = {t.at['P2', 'p_enriched']:.3f}; C-terminal layout p = "
              f"{t.at['P2_Clayout', 'p_enriched']:.3f})",
              f"  P3  {'holds' if not p3v['interface'].eq(True).any() and p3v['min_dist_partner_confident'].isna().all() else 'fails'}"
              f" (catalytic residues at the interface in {int(p3v['interface'].eq(True).sum())} of {len(p3v)} "
              f"residue x model cases; nearest partner heavy atom {p3v['min_dist_partner_any'].min():.1f}-"
              f"{p3v['min_dist_partner_any'].max():.1f} A, never with pair PAE < {PAE_MAX} A)"]
    lines += ["", "Enrichment tests (frozen = written before the models existed):"]
    lines.append(T[["test", "frozen", "n_models", "models_with_interface", "n_tested_mapped", "n_sig",
                    "n_sig_ever_interface", "mean_freq_sig", "mean_freq_null", "ratio", "p_enriched",
                    "p_depleted"]].to_string(index=False))
    lines += ["", "P3: PF13354 virion-fusion TMP-window models, catalytic residues vs the partner domain:"]
    lines.append(p3v[[c for c in ["job_name", "label", "model_res", "min_dist_partner_any",
                                  "min_dist_partner_confident", "interface"] if c in p3v]].to_string(index=False))
    (OUT / "Fig4D_Prediction_Report_2026.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
