#!/usr/bin/env python3
"""Fig. 4D: test the frozen predictions P1-P3 (panelB_site_patches/Fig4B_Frozen_Predictions_2026.md) on the
full-length AlphaFold 3 models of the fused viral SBLs.

Models: AlphaFold Server bundles in 07_structure_fig4/af3_server_results/ (read in place from the zips). For each
job the model with the highest ranking_score is the top model; the other four are used only for a consensus check.

Interface (as frozen): SBL-domain residues with any heavy atom within CONTACT_A of a heavy atom of a partner domain
(any non-SBL Pfam domain in the job window, from the job manifest), counted only where the pair PAE (mean of the
two directions of the AF3 PAE matrix) is < PAE_MAX. SBL residues are matched to Contrast-FEL sites by HMM column
(hmmalign of the model's SBL-domain segment to the family HMM, the same mapping as panel B).

P1 / P2 (PF00144 virion-fusion models; sites of PF00144_VirionFusion_bact, q < 0.1):
  statistic  number of (model, site) pairs where the site is an interface residue, summed over models
  null       the same number of sites drawn from the tested sites within the 3 x 3 strata of panel B (RSA tertile
             on the primary reference 1cef x rate tertile, rate = alpha + mean beta); N_PERM draws, one-sided
             (enrichment) p. P1 = lower_in_test (prediction: enriched), P2 = higher_in_test (prediction: not).
  subsets    all models; C-layout models (every partner domain C-terminal of the SBL domain), as frozen.
  secondary  VF_01-14 (tail CBM right after the SBL domain); strata from the AF3 models' own RSA (isolated SBL
             domain, median over models); interface in >= 3 of 5 models; no PAE filter; p < 0.05 site set;
             circular-shift null.
P3 (PF13354 TMP-window virion-fusion models, VF_22-30): the catalytic residues (HMM columns 42, 103, 185, 203 =
  Ambler S70, S130, N214, D233 on 1bue) are not interface residues, and no confident partner atom (pair PAE <
  PAE_MAX) lies within CLEFT_A of the catalytic Ser side chain. Reported per model; the envelope-binding / lytic
  models of both families are listed in the same table as descriptive rows.

This test supersedes 34_fig4_panelD_interface_test_2026.py (panelD_interfaces/, 2026-11-30): same frozen interface
definition, and the interface residues agree exactly on every mapped SBL residue of all 39 models; the older table
also lists unmapped (insert) residues. Fig. 4 and FigS_Structure_Tests read this directory.

Outputs (results/reanalysis_2026/07_structure_fig4/panelD_af3_interface/):
  Fig4D_AF3_Model_Summary_2026.tsv       one row per job: top model, confidences, interface size, SBL mapping check,
                                         median SBL x partner pair PAE (inter_domain_pae_median)
  Fig4D_AF3_Interface_Residues_2026.tsv  every mapped SBL residue of every top model (interface flags, RSA, pLDDT)
  Fig4D_P1_P2_Interface_Tests_2026.tsv   one row per direction x subset x variant x null; ratio = observed / null mean
                                         hits, ratio_ci95_lo/hi = 95% CI, two-level bootstrap of models and sites
                                         (stratified nulls only)
  Fig4D_P3_Active_Site_2026.tsv          one row per PF13354 / PF00144 job: catalytic residues vs the partner
  Fig4D_Interface_Test_Summary_2026.txt
"""

from __future__ import annotations

import datetime as dt
import io
import json
import re
import subprocess
import sys
import zipfile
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
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.SASA import ShrakeRupley

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; pb = _il.import_module("31_fig4_panelB_site_patch_test_2026")  # noqa: E402

BASE = pb.BASE
RES = pb.RES
AF3 = RES / "07_structure_fig4" / "af3_server_results"
MANIFEST = RES / "07_structure_fig4" / "af3_server_inputs" / "AF3_Server_Job_Manifest_2026.tsv"
OUT = RES / "07_structure_fig4" / "panelD_af3_interface"

CONTACT_A = 5.0
PAE_MAX = 10.0
CLEFT_A = 10.0
CONSENSUS = 3
N_PERM = 20000
N_BOOT = 5000  # two-level (models x sites) bootstrap for the ratio CI (separate generator, seed SEED + 1)
SEED = 20261201
P12_SET = "PF00144_VirionFusion_bact"
SEC_SET = {"PF13354": "PF13354_Fused"}
CAT_COLS = {"PF13354": {42: "S70", 103: "S130", 185: "N214", 203: "D233"},
            "PF00144": {54: "S(SxxK)"}}
DOM_RX = re.compile(r"([^;()]+)\((\d+)-(\d+)\)")


# ---------------------------------------------------------------- reading the AF3 bundles
def job_index() -> dict[str, tuple[Path, str]]:
    """job (lower case) -> (zip, member prefix)."""
    idx = {}
    for z in sorted(AF3.glob("*.zip")):
        for n in zipfile.ZipFile(z).namelist():
            m = re.match(r"(?:(.*)/)?fold_(f4_[a-z0-9_]+?)_job_request\.json$", n)
            if m:
                job = m.group(2)
                if job in idx:
                    raise SystemExit(f"{job} found in two bundles: {idx[job][0].name}, {z.name}")
                idx[job] = (z, (m.group(1) + "/" if m.group(1) else "") + f"fold_{job}_")
    return idx


def load_models(zpath: Path, prefix: str, seq: str) -> list[dict]:
    z = zipfile.ZipFile(zpath)
    req = json.loads(z.read(prefix + "job_request.json"))
    req = req[0] if isinstance(req, list) else req
    if req["sequences"][0]["proteinChain"]["sequence"] != seq:
        raise SystemExit(f"{prefix}: sequence differs from the job manifest input")
    models = []
    for k in range(5):
        summ = json.loads(z.read(prefix + f"summary_confidences_{k}.json"))
        full = json.loads(z.read(prefix + f"full_data_{k}.json"))
        st = MMCIFParser(QUIET=True).get_structure(f"m{k}", io.StringIO(z.read(prefix + f"model_{k}.cif").decode()))
        models.append({"k": k, "ranking_score": summ["ranking_score"], "ptm": summ["ptm"],
                       "pae": np.asarray(full["pae"], float), "res_ids": full["token_res_ids"],
                       "chain": next(iter(st[0])), "seed": (req.get("modelSeeds") or [""])[0]})
    return models


# ---------------------------------------------------------------- one model
def interface(model: dict, sbl: tuple[int, int], partners: list[tuple[int, int]], use_pae: bool = True) -> set[int]:
    chain = model["chain"]
    tok = {r: i for i, r in enumerate(model["res_ids"])}
    pae = model["pae"]
    in_p = lambda n: any(s <= n <= e for s, e in partners)
    patoms = [a for r in chain if in_p(r.id[1]) for a in r if a.element != "H"]
    if not patoms:
        return set()
    ns = NeighborSearch(patoms)
    hits = set()
    for r in chain:
        n = r.id[1]
        if not sbl[0] <= n <= sbl[1]:
            continue
        for a in r:
            if a.element == "H":
                continue
            for b in ns.search(a.coord, CONTACT_A):
                m = b.get_parent().id[1]
                if not use_pae or (pae[tok[n], tok[m]] + pae[tok[m], tok[n]]) / 2 < PAE_MAX:
                    hits.add(n)
                    break
            if n in hits:
                break
    return hits


def isolated_rsa(chain, sbl: tuple[int, int]) -> dict[int, float]:
    c = chain.copy()
    for r in list(c):
        if not sbl[0] <= r.id[1] <= sbl[1]:
            c.detach_child(r.id)
    ShrakeRupley().compute(c, level="R")
    return {r.id[1]: min(1.0, float(r.sasa) / pb.MAX_ASA[pb.AA3[r.get_resname()]]) for r in c}


def active_site(model: dict, sbl, partners, ser_resnum: int | None) -> tuple[float, float]:
    """Min distance from the catalytic Ser side-chain atoms to any partner heavy atom: all, and confident only."""
    if ser_resnum is None:
        return np.nan, np.nan
    chain = model["chain"]
    tok = {r: i for i, r in enumerate(model["res_ids"])}
    pae = model["pae"]
    ser = chain[ser_resnum]
    sc = [a for a in ser if a.get_id() not in ("N", "C", "O", "CA")] or [ser["CA"]]
    best_all, best_conf = np.inf, np.inf
    for r in chain:
        m = r.id[1]
        if not any(s <= m <= e for s, e in partners):
            continue
        conf = (pae[tok[ser_resnum], tok[m]] + pae[tok[m], tok[ser_resnum]]) / 2 < PAE_MAX
        for b in r:
            if b.element == "H":
                continue
            d = min(float(np.linalg.norm(a.coord - b.coord)) for a in sc)
            best_all = min(best_all, d)
            if conf:
                best_conf = min(best_conf, d)
    return best_all, best_conf


# ---------------------------------------------------------------- permutation test
def ratio_ci(H: np.ndarray, sig: np.ndarray, groups: dict, need: dict, boot_rng) -> tuple[float, float]:
    """95% percentile CI of observed / expected hits by a two-level bootstrap (N_BOOT draws): models resampled with
    replacement, and the tested sites resampled with replacement within each stratum (keeping their significance
    labels), so that both the model set and the site set vary. The expectation under the stratified null is exact
    (each significant site of stratum s contributes the stratum's mean interface count), so no permutations are
    nested inside the bootstrap. A model-only bootstrap would ignore which sites happen to be significant, the
    main source of uncertainty here, and give an interval far narrower than the permutation test implies."""
    n_mod = H.shape[0]
    w = boot_rng.multinomial(n_mod, np.full(n_mod, 1 / n_mod), size=N_BOOT)
    cs_all = w @ H.astype(float)  # N_BOOT x sites
    r = np.empty(N_BOOT)
    for b in range(N_BOOT):
        cs = cs_all[b]
        obs = exp = 0.0
        for s, g in groups.items():
            gb = boot_rng.choice(g, len(g), replace=True)
            sb = sig[gb]
            obs += cs[gb][sb].sum()
            exp += sb.sum() * cs[gb].mean()
        r[b] = obs / exp if exp > 0 else np.nan
    lo, hi = np.nanpercentile(r, [2.5, 97.5])
    return round(float(lo), 2), round(float(hi), 2)


def perm_test(H: np.ndarray, sig: np.ndarray, st: np.ndarray, rng, null: str, boot_rng=None) -> dict:
    """H: models x sites boolean interface matrix (sites ordered by hmm_col); sig: site mask; st: strata.

    boot_rng (stratified null only): separate generator for the bootstrap CI of the ratio, so the permutation
    stream, and hence every p value, is the same with or without the CI."""
    obs = int(H[:, sig].sum())
    colsum = H.sum(axis=0)
    sims = np.empty(N_PERM)
    ci = (np.nan, np.nan)
    if null == "stratified":
        groups = {s: np.flatnonzero(st == s) for s in np.unique(st)}
        need = {s: int(sig[g].sum()) for s, g in groups.items()}
        for i in range(N_PERM):
            idx = np.concatenate([rng.choice(g, need[s], replace=False) for s, g in groups.items() if need[s]])
            sims[i] = colsum[idx].sum()
        if boot_rng is not None:
            ci = ratio_ci(H, sig, groups, need, boot_rng)
    else:
        n = len(sig)
        for i in range(N_PERM):
            sims[i] = colsum[np.roll(sig, int(rng.integers(1, n)))].sum()
    return {"hits_obs": obs, "hits_null_mean": round(float(sims.mean()), 2),
            "ratio": round(obs / sims.mean(), 2) if sims.mean() > 0 else np.nan,
            "p_enrich": (1 + np.sum(sims >= obs)) / (N_PERM + 1),
            "ratio_ci95_lo": ci[0], "ratio_ci95_hi": ci[1]}


def strata_from(rsa: pd.Series, df: pd.DataFrame) -> np.ndarray:
    rate = df["alpha"] + (df["beta_test"] + df["beta_reference"]) / 2
    r1 = pd.qcut(rsa.rank(method="first"), 3, labels=False)
    r2 = pd.qcut(rate.rank(method="first"), 3, labels=False)
    return (r1 * 3 + r2).to_numpy()


# ---------------------------------------------------------------- main
def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    boot_rng = np.random.default_rng(SEED + 1)
    man = pd.read_csv(MANIFEST, sep="\t")
    idx = job_index()
    missing = [j for j in man["job_name"].str.lower() if j not in idx]
    if missing:
        raise SystemExit(f"jobs without a downloaded model: {missing}")
    inputs = {}
    for f in sorted((MANIFEST.parent).glob("AF3_Server_Day*_jobs.json")):
        inputs.update({j["name"].lower(): j["sequences"][0]["proteinChain"]["sequence"] for j in json.load(open(f))})

    summ, resrows, p3rows, imats = [], [], [], {}
    for _, r in man.iterrows():
        job = r.job_name.lower()
        doms = [(n.strip(), int(s), int(e)) for n, s, e in DOM_RX.findall(r.domains_in_window)]
        sbl = (int(r.sbl_start_in_window), int(r.sbl_end_in_window))
        partners = [(s, e) for n, s, e in doms if (s, e) != sbl]
        layout = ("C" if all(s > sbl[1] for s, e in partners) else
                  "N" if all(e < sbl[0] for s, e in partners) else "both")
        models = load_models(*idx[job], inputs[job])
        top = max(models, key=lambda m: m["ranking_score"])
        chain = top["chain"]
        seq = "".join(pb.AA3[x.get_resname()] for x in chain)
        cols = pb.hmm_columns(seq[sbl[0] - 1:sbl[1]], r.family)
        colmap = {sbl[0] + i: c for i, c in enumerate(cols) if c is not None}
        plddt = {x.id[1]: float(x["CA"].get_bfactor()) for x in chain}
        rsa = isolated_rsa(chain, sbl)
        ifc_top = interface(top, sbl, partners)
        ifc_geo = interface(top, sbl, partners, use_pae=False)
        ifc_all = [interface(m, sbl, partners) for m in models]
        freq = {n: sum(n in s for s in ifc_all) for n in colmap}
        cat = CAT_COLS[r.family]
        cat_res = {c: n for n, c in colmap.items() if c in cat}
        ser_col = min(cat)
        ser_aa = seq[cat_res[ser_col] - 1] if ser_col in cat_res else "-"
        sbl_pl = np.mean([plddt[n] for n in range(sbl[0], sbl[1] + 1)])
        # median pair PAE (mean of both directions) over all SBL x partner residue pairs of the top model
        tok = {n: i for i, n in enumerate(top["res_ids"])}
        s_idx = [tok[n] for n in range(sbl[0], sbl[1] + 1) if n in tok]
        p_idx = [tok[n] for n in tok if any(s <= n <= e for s, e in partners)]
        inter_pae = (np.nan if not p_idx else
                     float(np.median((top["pae"][np.ix_(s_idx, p_idx)] + top["pae"][np.ix_(p_idx, s_idx)].T) / 2)))
        summ.append({"job_name": r.job_name, "family": r.family, "class": r["class"], "layout": layout,
                     "top_model": top["k"], "seed": top["seed"],
                     "ranking_score": round(top["ranking_score"], 3), "ptm": round(top["ptm"], 3),
                     "sbl_plddt": round(sbl_pl, 1), "low_confidence_sbl": sbl_pl < 70,
                     "n_mapped_cols": len(colmap), "catalytic_ser": f"{ser_aa}{cat_res.get(ser_col, '')}",
                     "n_interface_top": len(ifc_top), "n_interface_geometry_only": len(ifc_geo),
                     "n_interface_consensus": sum(v >= CONSENSUS for v in freq.values()),
                     "inter_domain_pae_median": round(inter_pae, 2),
                     "partners": ";".join(f"{n}({s}-{e})" for n, s, e in doms if (s, e) != sbl)})
        for n, c in colmap.items():
            resrows.append({"job_name": r.job_name, "family": r.family, "resnum": n, "aa": seq[n - 1],
                            "hmm_col": c, "plddt": round(plddt[n], 1), "rsa_isolated": round(rsa.get(n, np.nan), 3),
                            "interface_top": n in ifc_top, "interface_geometry_only": n in ifc_geo,
                            "interface_n_models": freq[n]})
        ser_n = cat_res.get(ser_col)
        d_all, d_conf = active_site(top, sbl, partners, ser_n)
        p3rows.append({"job_name": r.job_name, "family": r.family, "layout": layout,
                       "sbl_plddt": round(sbl_pl, 1), "low_confidence_sbl": sbl_pl < 70,
                       **{f"{lab}_col{c}": (f"{seq[cat_res[c] - 1]}{cat_res[c]}" if c in cat_res else "unmapped")
                          for c, lab in cat.items()},
                       "catalytic_at_interface": ",".join(f"{cat[c]}" for c in cat_res if cat_res[c] in ifc_top),
                       "catalytic_at_interface_any_model": ",".join(f"{cat[c]}" for c in cat_res if freq[cat_res[c]]),
                       "ser_to_partner_min_A": round(d_all, 1),
                       "ser_to_confident_partner_min_A": round(d_conf, 1) if np.isfinite(d_conf) else np.nan,
                       "cleft_covered": bool(np.isfinite(d_conf) and d_conf <= CLEFT_A),
                       "n_interface_top": len(ifc_top)})
        print(f"{r.job_name}: top model {top['k']}, SBL pLDDT {sbl_pl:.0f}, Ser {ser_aa}, interface "
              f"{len(ifc_top)} (geometry {len(ifc_geo)}), Ser-partner {d_all:.1f} A", flush=True)

    S = pd.DataFrame(summ)
    R = pd.DataFrame(resrows)
    P3 = pd.DataFrame(p3rows)

    # ------------------------------------------------ P1 / P2 (+ secondary PF13354)
    sites = pd.read_csv(pb.SITES, sep="\t")
    tests = []
    plan = [("PF00144", P12_SET, {"all": lambda d: d["class"].eq("VF"),
                                   "C_layout": lambda d: d["class"].eq("VF") & d["layout"].eq("C"),
                                   "VF_01-14": lambda d: d["job_name"].str.extract(r"_VF_(\d+)_")[0]
                                   .astype(float).between(1, 14)}),
            ("PF13354", SEC_SET["PF13354"], {"TMP_window_VF": lambda d: d["class"].eq("VF")})]
    for fam, set_id, subsets in plan:
        ss = sites[(sites["set_id"] == set_id) & sites["q"].notna()]
        refrsa = pb.reference_table(pb.REFS[fam][0], fam)[0][["hmm_col", "rsa"]]
        df = ss.merge(refrsa, on="hmm_col", how="inner").sort_values("hmm_col").reset_index(drop=True)
        fr = R[R["family"] == fam]
        med_rsa = fr.groupby("hmm_col")["rsa_isolated"].median()
        st_ref = strata_from(df["rsa"], df)
        st_af3 = strata_from(df["hmm_col"].map(med_rsa).fillna(df["rsa"]), df)
        for sub_name, fsel in subsets.items():
            jobs = S.loc[(S["family"] == fam) & fsel(S), "job_name"].tolist()
            for variant, col, test_fn in (("primary", "interface_top", None),
                                          ("consensus_3of5", "interface_n_models", lambda v: v >= CONSENSUS),
                                          ("geometry_only", "interface_geometry_only", None)):
                H = np.zeros((len(jobs), len(df)), bool)
                for i, j in enumerate(jobs):
                    x = fr[fr["job_name"] == j].set_index("hmm_col")[col]
                    v = df["hmm_col"].map(x)
                    H[i] = (v.map(test_fn) if test_fn else v).fillna(False).astype(bool).to_numpy()
                for thr_name, sigcol, thr in (("q<0.1", "q", pb.Q_SIG), ("p<0.05", "p", pb.P_SENS)):
                    for d in pb.DIRECTIONS:
                        sig = ((df[sigcol] < thr) & (df["shift"] == d)).to_numpy()
                        nulls = [("stratified_ref_rsa", st_ref)]
                        if variant == "primary" and thr_name == "q<0.1":
                            nulls += [("stratified_af3_rsa", st_af3), ("circular_shift", None)]
                        for null_name, st in nulls:
                            if sig.sum() < 3:
                                continue
                            res = perm_test(H, sig, st, rng, "circular" if st is None else "stratified", boot_rng)
                            primary = (fam == "PF00144" and sub_name in ("all", "C_layout") and variant == "primary"
                                       and thr_name == "q<0.1" and null_name == "stratified_ref_rsa")
                            tests.append({"family": fam, "set_id": set_id, "test": {"lower_in_test": "P1",
                                          "higher_in_test": "P2"}[d] if fam == "PF00144" else "secondary",
                                          "direction": d, "subset": sub_name, "n_models": len(jobs),
                                          "n_models_with_interface": int((H.sum(axis=1) > 0).sum()),
                                          "variant": variant, "threshold": thr_name, "null": null_name,
                                          "primary": primary, "n_tested_sites": len(df), "n_sig": int(sig.sum()),
                                          "interface_site_pairs_all": int(H.sum()), **res})
    T = pd.DataFrame(tests)

    S.to_csv(OUT / "Fig4D_AF3_Model_Summary_2026.tsv", sep="\t", index=False)
    R.to_csv(OUT / "Fig4D_AF3_Interface_Residues_2026.tsv", sep="\t", index=False)
    T.to_csv(OUT / "Fig4D_P1_P2_Interface_Tests_2026.tsv", sep="\t", index=False)
    P3.to_csv(OUT / "Fig4D_P3_Active_Site_2026.tsv", sep="\t", index=False)

    tc = ["test", "subset", "n_models", "n_models_with_interface", "n_sig", "hits_obs", "hits_null_mean",
          "ratio", "ratio_ci95_lo", "ratio_ci95_hi", "p_enrich"]
    lines = [f"Fig. 4D interface tests of the frozen predictions ({dt.date.today()})",
             f"Interface: SBL heavy atom <= {CONTACT_A} A from a partner-domain heavy atom with pair PAE < {PAE_MAX} A "
             f"(top-ranked model); {N_PERM} permutations; seed {SEED}", "",
             "Models:", S.drop(columns=["seed", "partners"]).to_string(index=False), "",
             "P1 / P2, primary (PF00144_VirionFusion_bact, q < 0.1, stratified null on 1cef RSA x rate):",
             T[T["primary"]][tc].to_string(index=False), "",
             "P1 / P2, secondary variants (PF00144):",
             T[(T["family"] == "PF00144") & ~T["primary"]][tc[:2] + ["variant", "threshold", "null"] + tc[2:]]
             .to_string(index=False), "",
             "Secondary, PF13354_Fused sites on the PF13354 TMP-window models:",
             T[T["family"] == "PF13354"][["direction", "variant", "threshold", "null"] + tc[2:]].to_string(index=False),
             "", "P3 and active-site placement (all PF13354 and PF00144 jobs):",
             P3.to_string(index=False)]
    (OUT / "Fig4D_Interface_Test_Summary_2026.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
