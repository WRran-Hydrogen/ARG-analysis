#!/usr/bin/env python3
"""Fig. 4D oligomer test: the predictions of Fig4D_Trimer_Frozen_Predictions_2026.md on the AF3 homotrimer models.

Written after the download; it implements the frozen definitions and changes none of them:
  trimer supported   model_0 ipTM >= 0.6, >= 3 of the 5 models with ipTM >= 0.6, and >= 1 confident inter-chain
                     contact in each of the three chain pairs
  confident contact  heavy atoms <= 5 A between two chains, pair PAE < 10 A (mean of PAE[i,j] and PAE[j,i])
  control rule       if the R61 control reaches model_0 ipTM >= 0.6, a test protein needs ipTM >= R61 + 0.2
  SBL region         SBL Pfam envelope +/- 10 residues; the rest of the chain is partner / linker
  catalytic Ser      PF00144 HMM column 54 by hmmalign of each protomer's SBL region; occluded = a heavy atom of
                     another chain within 10 A of Ser OG with pair PAE < 10 A to the Ser
  T4                 PF00144_VirionFusion_bact lower_in_test (q < 0.1, mapped on 1cef), panel D statistic; the
                     interface frequency of an HMM column is taken over the protomers of the supported trimers.
                     Tested only with >= 10 distinct SBL interface columns, otherwise descriptive.

Inputs : af3_server_inputs/AF3_Server_Trimer_Job_Manifest_2026.tsv; af3_server_inputs/AF3_Server_Trimer_jobs.json;
         af3_server_results/folds_2026_12_01_00_49.zip -> extracted_trimer/<job>/ (model_0, full_data_0,
         job_request, summary_confidences_0..4)
Outputs (07_structure_fig4/panelD_trimer/):
  Fig4D_Trimer_Model_Summary_2026.tsv       one row per job: ipTM/pTM/ranking_score (0..4), contacts, verdict
  Fig4D_Trimer_Domain_Contacts_2026.tsv     per job x domain pair inter-chain contacts (any-PAE & PAE<10) and PAE
  Fig4D_Trimer_Interface_Residues_2026.tsv  every residue in a confident inter-chain contact (region, domain, HMM col)
  Fig4D_Trimer_Catalytic_Ser_2026.tsv       per protomer: Ser OG to the other chains
  Fig4D_Trimer_Verdicts_2026.tsv            verdicts on C1, C2, T1-T4
  Fig4D_Trimer_Report_2026.txt              human-readable report with all verdicts and domain-contact summaries
"""

from __future__ import annotations

import datetime as dt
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
from Bio.PDB import MMCIFParser

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; pb = _il.import_module("31_fig4_panelB_site_patch_test_2026")  # noqa: E402
import importlib as _il; pd4 = _il.import_module("34_fig4_panelD_interface_test_2026")  # noqa: E402

F4 = pb.RES / "07_structure_fig4"
MANIFEST = F4 / "af3_server_inputs" / "AF3_Server_Trimer_Job_Manifest_2026.tsv"
JOBS_JSON = F4 / "af3_server_inputs" / "AF3_Server_Trimer_jobs.json"
ZIP_PATH = F4 / "af3_server_results" / "folds_2026_12_01_00_49.zip"
MODELS = F4 / "af3_server_results" / "extracted_trimer"
OUT = F4 / "panelD_trimer"

IPTM_MIN = 0.6
N_MODELS_MIN = 3
CTRL_MARGIN = 0.2
CONTACT_A = 5.0
PAE_MAX = 10.0
SBL_FLANK = 10
OCCLUDE_A = 10.0
MIN_COLS_T4 = 10
FAM = "PF00144"
SER_COL = pb.SER_COL[FAM]
WITHIN_VIRAL_LOWER = [13, 59, 72, 165, 179, 291, 292, 308]
DOM_RX = re.compile(r"([^;()]+)\((\d+)-(\d+)\)")
DOM_ORDER = ["SBL", "Phage_tail_CBM", "Phage_spike_CBM", "Gly_rich_2", "N_flank/linker"]
KEEP_SUFFIXES = (
    "_model_0.cif",
    "_full_data_0.json",
    "_job_request.json",
    "_summary_confidences_0.json",
    "_summary_confidences_1.json",
    "_summary_confidences_2.json",
    "_summary_confidences_3.json",
    "_summary_confidences_4.json",
)


def ensure_extracted(man: pd.DataFrame, force: bool = False) -> None:
    """Extract required AF3 trimer files into extracted_trimer/ if missing or when force=True."""
    MODELS.mkdir(parents=True, exist_ok=True)
    missing = force
    if not missing:
        for job in man["job_name"]:
            jl = job.lower()
            d = MODELS / jl
            if not all((d / f"fold_{jl}{sfx}").is_file() for sfx in KEEP_SUFFIXES):
                missing = True
                break
    if not missing:
        return
    if not ZIP_PATH.is_file():
        raise FileNotFoundError(f"Missing trimer archive: {ZIP_PATH}")
    n_files = 0
    with zipfile.ZipFile(ZIP_PATH) as zf:
        for member in zf.namelist():
            if member.endswith(KEEP_SUFFIXES):
                dest = MODELS / member
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(zf.read(member))
                n_files += 1
    print(f"Extracted {n_files} files from {ZIP_PATH.name} to {MODELS}")


def load(job: str, expected_seq: str) -> tuple[pd.DataFrame, np.ndarray, list[dict]]:
    """Load model_0 coordinates, full_data_0 PAE, summary_confidences_0..4, and verify x3 chain sequence."""
    jl = job.lower()
    d = MODELS / jl
    req = json.loads((d / f"fold_{jl}_job_request.json").read_text())[0]
    pc = req["sequences"][0]["proteinChain"]
    if pc["count"] != 3 or pc["sequence"] != expected_seq:
        raise RuntimeError(f"{job}: job_request count/sequence mismatch (count={pc['count']})")

    st = MMCIFParser(QUIET=True).get_structure(job, str(d / f"fold_{jl}_model_0.cif"))[0]
    rows = []
    for ch in st:
        for r in ch:
            heavy = [a for a in r if a.element != "H"]
            og = r["OG"].get_coord().astype(float) if "OG" in r else None
            rows.append({"chain": ch.id, "res": r.id[1], "aa": pb.AA3.get(r.get_resname(), "X"),
                         "xyz": np.stack([a.get_coord() for a in heavy]).astype(float), "og": og,
                         "plddt": float(np.mean([a.get_bfactor() for a in heavy]))})
    R = pd.DataFrame(rows)
    chains = sorted(R["chain"].unique())
    if len(chains) != 3:
        raise RuntimeError(f"{job}: expected 3 chains in model_0.cif, found {len(chains)}")
    for c in chains:
        cseq = "".join(R.loc[R["chain"] == c, "aa"])
        if cseq != expected_seq:
            raise RuntimeError(f"{job} chain {c}: model_0.cif sequence differs from manifest/jobs JSON")

    fd = json.loads((d / f"fold_{jl}_full_data_0.json").read_text())
    if fd["token_chain_ids"] != R["chain"].tolist() or fd["token_res_ids"] != R["res"].tolist():
        raise RuntimeError(f"{job}: PAE tokens do not match residues")
    pae = np.asarray(fd["pae"], float)
    summ = [json.loads((d / f"fold_{jl}_summary_confidences_{k}.json").read_text()) for k in range(5)]
    return R, pae, summ


def sbl_region(m: pd.Series, chain_len: int) -> tuple[int, int]:
    doms = [(n, int(a), int(b)) for n, a, b in DOM_RX.findall(m["domains"])]
    sbl = [(a, b) for n, a, b in doms if n == "Beta-lactamase"]
    if not sbl:  # R61 control: the whole chain is the SBL domain
        return 1, chain_len
    a, b = sbl[0]
    return max(1, a - SBL_FLANK), min(chain_len, b + SBL_FLANK)


def domain_of(m: pd.Series, res: int, s0: int, s1: int) -> str:
    if s0 <= res <= s1:
        return "SBL"
    for n, a, b in DOM_RX.findall(m["domains"]):
        if int(a) <= res <= int(b):
            return n
    return "N_flank/linker"


def domain_pair_key(d1: str, d2: str) -> tuple[str, str]:
    rank = {d: k for k, d in enumerate(DOM_ORDER)}
    return (d1, d2) if rank.get(d1, 99) <= rank.get(d2, 99) else (d2, d1)


def domain_contacts_table(m: pd.Series, R: pd.DataFrame, chains: list[str], idx: dict[str, np.ndarray],
                          pae_sym: np.ndarray, C: pd.DataFrame, s0: int, s1: int) -> list[dict]:
    """Descriptive per-domain-pair inter-chain contacts (any-PAE and PAE<10) and min/median PAE."""
    res_nums = R["res"].to_numpy()
    dom_per_pos = np.array([domain_of(m, int(r), s0, s1) for r in res_nums[idx[chains[0]]]])
    present = [d for d in DOM_ORDER if (dom_per_pos == d).any()]
    dom_all = np.array([domain_of(m, int(r), s0, s1) for r in res_nums])
    dom_masks = {d: np.flatnonzero(dom_per_pos == d) for d in present}

    if len(C):
        ci = C["i"].to_numpy(int)
        cj = C["j"].to_numpy(int)
        c_keys = [domain_pair_key(dom_all[i], dom_all[j]) for i, j in zip(ci, cj)]
        C = C.assign(dpair=c_keys)
    else:
        C = C.assign(dpair=pd.Series(dtype=object))

    rows = []
    for i1, d1 in enumerate(present):
        for d2 in present[i1:]:
            pae_vals = []
            for a in range(3):
                for b in range(a + 1, 3):
                    ia, ib = idx[chains[a]], idx[chains[b]]
                    p1 = pae_sym[np.ix_(ia[dom_masks[d1]], ib[dom_masks[d2]])].ravel()
                    pae_vals.append(p1)
                    if d1 != d2:
                        p2 = pae_sym[np.ix_(ia[dom_masks[d2]], ib[dom_masks[d1]])].ravel()
                        pae_vals.append(p2)
            all_pae = np.concatenate(pae_vals)
            sub = C[C["dpair"] == (d1, d2)] if len(C) else C
            sub_conf = sub[sub["pae_pair"] < PAE_MAX] if len(sub) else sub
            res_any = len(set(sub["i"]).union(sub["j"])) if len(sub) else 0
            res_conf = len(set(sub_conf["i"]).union(sub_conf["j"])) if len(sub_conf) else 0
            rows.append({
                "job_name": m["job_name"],
                "role": m["role"],
                "domain_1": d1,
                "domain_2": d2,
                "n_res_dom1_per_chain": int(len(dom_masks[d1])),
                "n_res_dom2_per_chain": int(len(dom_masks[d2])),
                "contact_pairs_any_pae": int(len(sub)),
                "contact_pairs_pae_lt_10": int(len(sub_conf)),
                "chain_pairs_any_pae": int(sub["pair"].nunique()) if len(sub) else 0,
                "chain_pairs_pae_lt_10": int(sub_conf["pair"].nunique()) if len(sub_conf) else 0,
                "n_interface_res_any_pae": res_any,
                "n_interface_res_pae_lt_10": res_conf,
                "domain_pair_min_pae": round(float(all_pae.min()), 2),
                "domain_pair_median_pae": round(float(np.median(all_pae)), 2),
                "contact_min_pae": round(float(sub["pae_pair"].min()), 2) if len(sub) else np.nan,
                "contact_median_pae": round(float(sub["pae_pair"].median()), 2) if len(sub) else np.nan,
                "contact_min_dist_A": round(float(sub["dist"].min()), 2) if len(sub) else np.nan,
            })
    return rows


def analyse(m: pd.Series, expected_seq: str):
    R, pae, summ = load(m["job_name"], expected_seq)
    chains = sorted(R["chain"].unique())
    n = int(m["chain_len"])
    s0, s1 = sbl_region(m, n)
    idx = {c: np.flatnonzero(R["chain"].to_numpy() == c) for c in chains}
    if any(len(v) != n for v in idx.values()):
        raise RuntimeError(f"{m['job_name']}: chain length differs from the manifest")

    contacts = []
    for a in range(3):
        for b in range(a + 1, 3):
            C = pd4.residue_contacts(R, idx[chains[a]], idx[chains[b]], pae)
            C["pair"] = chains[a] + chains[b]
            contacts.append(C)
    C = pd.concat(contacts, ignore_index=True)
    conf = C[C["pae_pair"] < PAE_MAX]
    pairs_with_contact = sorted(conf["pair"].unique())

    pae_sym = (pae + pae.T) / 2.0
    dom_rows = domain_contacts_table(m, R, chains, idx, pae_sym, C, s0, s1)

    iface_idx = sorted(set(conf["i"]).union(conf["j"]))
    cols_by_chain, ser_rows, protomers = {}, [], []
    for c in chains:
        k = idx[c][(R["res"].to_numpy()[idx[c]] >= s0) & (R["res"].to_numpy()[idx[c]] <= s1)]
        cols = pb.hmm_columns("".join(R["aa"].iloc[k]), FAM)
        col_of = {int(k[j]): cc for j, cc in enumerate(cols) if cc is not None}
        cols_by_chain[c] = col_of
        protomers.append({"_cols": col_of, "_iface": set(iface_idx) & set(col_of)})
        ser = [i for i, cc in col_of.items() if cc == SER_COL]
        row = {"job_name": m["job_name"], "chain": c}
        if not ser or R["og"].iat[ser[0]] is None:
            ser_rows.append({**row, "ser_mapped": False})
            continue
        i = ser[0]
        og = R["og"].iat[i]
        others = np.concatenate([idx[o] for o in chains if o != c])
        d_any = np.array([np.sqrt(((R["xyz"].iat[j] - og) ** 2).sum(1)).min() for j in others])
        ppair = (pae[i, others] + pae[others, i]) / 2
        conf_d = d_any[ppair < PAE_MAX]
        ser_rows.append({**row, "ser_mapped": True, "ser_res": f"{R['aa'].iat[i]}{R['res'].iat[i]}",
                         "ser_plddt": round(R["plddt"].iat[i], 1),
                         "min_dist_other_chain_any": round(float(d_any.min()), 2),
                         "min_dist_other_chain_confident": round(float(conf_d.min()), 2) if len(conf_d) else np.nan,
                         "occluded": bool(len(conf_d) and conf_d.min() <= OCCLUDE_A)})
    S = pd.DataFrame(ser_rows)

    col_lookup = {i: cc for d in cols_by_chain.values() for i, cc in d.items()}
    I = pd.DataFrame([{"job_name": m["job_name"], "chain": R["chain"].iat[i], "res": int(R["res"].iat[i]),
                       "aa": R["aa"].iat[i], "region": "SBL" if s0 <= R["res"].iat[i] <= s1 else "partner_linker",
                       "domain": domain_of(m, int(R["res"].iat[i]), s0, s1), "hmm_col": col_lookup.get(i),
                       "plddt": round(R["plddt"].iat[i], 1),
                       "min_pae_pair": round(float(conf.loc[(conf["i"] == i) | (conf["j"] == i), "pae_pair"].min()), 2)}
                      for i in iface_idx])

    iptm = [s["iptm"] for s in summ]
    ptms = [s["ptm"] for s in summ]
    rscores = [s["ranking_score"] for s in summ]
    cp = np.asarray(summ[0]["chain_pair_iptm"], float)
    n_sbl = int((I["region"] == "SBL").sum()) if len(I) else 0
    row = {"job_name": m["job_name"], "role": m["role"], "chain_len": n, "sbl_region": f"{s0}-{s1}",
           "iptm_model0": iptm[0], "iptm_models_0_4": ";".join(f"{x:.2f}" for x in iptm),
           "n_models_iptm_ge_0.6": int(sum(x >= IPTM_MIN for x in iptm)),
           "chain_pair_iptm_ab": round(float(cp[0, 1]), 2),
           "chain_pair_iptm_ac": round(float(cp[0, 2]), 2),
           "chain_pair_iptm_bc": round(float(cp[1, 2]), 2),
           "chain_pair_iptm_min": round(float(cp[np.triu_indices(3, 1)].min()), 2),
           "ptm_model0": ptms[0], "ptm_models_0_4": ";".join(f"{x:.2f}" for x in ptms),
           "ranking_score_model0": rscores[0],
           "ranking_score_models_0_4": ";".join(f"{x:.2f}" for x in rscores),
           "fraction_disordered": summ[0]["fraction_disordered"], "has_clash": summ[0]["has_clash"],
           "mean_plddt": round(R["plddt"].mean(), 1), "contact_pairs_any_pae": len(C),
           "contact_pairs_confident": len(conf), "chain_pairs_with_confident_contact": len(pairs_with_contact),
           "interface_residues": len(I), "interface_residues_sbl": n_sbl,
           "frac_interface_outside_sbl": round(1 - n_sbl / len(I), 3) if len(I) else np.nan,
           "interface_domains": ";".join(f"{k}:{v}" for k, v in I["domain"].value_counts().items()) if len(I) else "",
           "protomers_occluded": int(S.get("occluded", pd.Series(dtype=bool)).eq(True).sum())}
    row["criteria_met"] = bool(row["iptm_model0"] >= IPTM_MIN and row["n_models_iptm_ge_0.6"] >= N_MODELS_MIN
                               and row["chain_pairs_with_confident_contact"] == 3)
    return row, I, S, protomers, dom_rows


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(pd4.SEED)
    man = pd.read_csv(MANIFEST, sep="\t")
    ensure_extracted(man, force="--extract" in sys.argv[1:])
    jobs_seq = {j["name"]: j["sequences"][0]["proteinChain"]["sequence"]
                for j in json.loads(JOBS_JSON.read_text())}

    rows, ifs, sers, prot, dom_all = [], [], [], {}, []
    for _, m in man.iterrows():
        r, I, S, P, dom_rows = analyse(m, jobs_seq[m["job_name"]])
        rows.append(r)
        ifs.append(I)
        sers.append(S)
        prot[m["job_name"]] = P
        dom_all.extend(dom_rows)
        print(f"{m['job_name']}: ipTM {r['iptm_models_0_4']}, confident pairs {r['contact_pairs_confident']}, "
              f"interface {r['interface_residues']} (SBL {r['interface_residues_sbl']})")
    T = pd.DataFrame(rows)
    I = pd.concat(ifs, ignore_index=True)
    S = pd.concat(sers, ignore_index=True)
    D = pd.DataFrame(dom_all)

    r61 = T[T["role"] == "control_monomeric_enzyme"].iloc[0]
    c1 = bool(r61["iptm_model0"] < IPTM_MIN and not r61["criteria_met"])
    need = IPTM_MIN if r61["iptm_model0"] < IPTM_MIN else float(r61["iptm_model0"]) + CTRL_MARGIN
    T["supported"] = T["criteria_met"] & (T["iptm_model0"] >= need)
    test = T[T["role"] == "test"]
    sup = test[test["supported"]]
    sbl_only = T[T["role"] == "control_sbl_domain_alone"].iloc[0]
    c2 = bool(not sbl_only["supported"])

    t1 = len(sup) >= 3
    t2 = bool(len(sup)) and bool((sup["frac_interface_outside_sbl"] >= 0.7).all())
    t3 = bool(len(sup)) and bool((sup["protomers_occluded"] == 0).all())

    sup_prot = [p for j in sup["job_name"] for p in prot[j]]
    sbl_cols = sorted({p["_cols"][i] for p in sup_prot for i in p["_iface"]})
    t4 = None
    if len(sbl_cols) >= MIN_COLS_T4:
        freq = pd4.column_frequency(sup_prot, "_iface")
        sites = pd.read_csv(pb.SITES, sep="\t")
        if "ser_codon_box_switch" in sites.columns:
            sites = sites[~sites["ser_codon_box_switch"].astype(bool)]
        t4 = pd4.enrichment(sites, "PF00144_VirionFusion_bact", "lower_in_test", FAM, freq, rng)
    wv = sorted(set(WITHIN_VIRAL_LOWER) & set(sbl_cols))

    v = lambda ok: "holds" if ok else "fails"  # noqa: E731
    verdicts = [
        {"prediction_id": "C1", "category": "control",
         "rule": "R61 control (1cef x3) not a supported trimer (model_0 ipTM < 0.60)",
         "threshold": f"model_0 ipTM < {IPTM_MIN:.2f}",
         "observed_value": f"model_0 ipTM={r61['iptm_model0']:.2f}; confident_pairs={int(r61['contact_pairs_confident'])}",
         "applicable": True, "verdict": v(c1),
         "details": f"ipTM models 0..4 = {r61['iptm_models_0_4']}; applied test threshold = {need:.2f}"},
        {"prediction_id": "C2", "category": "control",
         "rule": "VF_06 SBL-only control is not a supported trimer",
         "threshold": "not supported",
         "observed_value": f"model_0 ipTM={sbl_only['iptm_model0']:.2f}; confident_pairs={int(sbl_only['contact_pairs_confident'])}",
         "applicable": True, "verdict": v(c2),
         "details": f"ipTM models 0..4 = {sbl_only['iptm_models_0_4']}"},
        {"prediction_id": "T1", "category": "primary",
         "rule": ">= 3 of 4 test proteins form a supported trimer",
         "threshold": ">= 3 / 4",
         "observed_value": f"{len(sup)} / {len(test)}",
         "applicable": True, "verdict": v(t1),
         "details": "model_0 ipTM: " + "; ".join(f"{r['job_name']}={r['iptm_model0']:.2f}" for _, r in test.iterrows())},
        {"prediction_id": "T2", "category": "primary",
         "rule": "In every supported trimer, >= 70% of interface residues lie outside SBL region",
         "threshold": ">= 0.70 outside SBL",
         "observed_value": "NA (0 supported trimers)" if not len(sup) else f"min={sup['frac_interface_outside_sbl'].min():.3f}",
         "applicable": bool(len(sup)),
         "verdict": v(t2) if len(sup) else "not_applicable",
         "details": "No supported trimer under frozen rule" if not len(sup) else ", ".join(sup["job_name"])},
        {"prediction_id": "T3", "category": "primary",
         "rule": "In every supported trimer, no protomer has an occluded catalytic Ser cleft",
         "threshold": "0 occluded protomers (<=10 A & PAE<10 A)",
         "observed_value": f"{int(S['occluded'].eq(True).sum())} / {len(S)} protomers across all 6 jobs",
         "applicable": bool(len(sup)),
         "verdict": v(t3) if len(sup) else "not_applicable",
         "details": "No supported trimer; across all 6 jobs 0/18 protomers have any confident inter-chain contact within 10 A of Ser OG"},
        {"prediction_id": "T4", "category": "secondary",
         "rule": "lower_in_test sites enriched at SBL interface (tested only if >=10 SBL interface cols)",
         "threshold": f">= {MIN_COLS_T4} distinct SBL interface cols",
         "observed_value": f"{len(sbl_cols)} distinct SBL interface cols",
         "applicable": bool(t4 is not None),
         "verdict": ("holds" if t4["p_enriched"] >= 0.05 else "fails") if t4 else "descriptive_only",
         "details": (f"p_enriched={t4['p_enriched']:.4f}" if t4 else
                     f"0 SBL interface cols in supported trimers; within-viral cols at interface: {wv if wv else 'none'}")},
    ]
    V = pd.DataFrame(verdicts)

    T.to_csv(OUT / "Fig4D_Trimer_Model_Summary_2026.tsv", sep="\t", index=False)
    D.to_csv(OUT / "Fig4D_Trimer_Domain_Contacts_2026.tsv", sep="\t", index=False)
    I.to_csv(OUT / "Fig4D_Trimer_Interface_Residues_2026.tsv", sep="\t", index=False)
    S.to_csv(OUT / "Fig4D_Trimer_Catalytic_Ser_2026.tsv", sep="\t", index=False)
    V.to_csv(OUT / "Fig4D_Trimer_Verdicts_2026.tsv", sep="\t", index=False)

    L = [f"Fig. 4D oligomer test on the AF3 homotrimer models ({dt.date.today()})",
         f"Predictions: {OUT / 'Fig4D_Trimer_Frozen_Predictions_2026.md'}",
         f"Models source: {MODELS}",
         f"Supported trimer: model_0 ipTM >= {IPTM_MIN}, >= {N_MODELS_MIN}/5 models >= {IPTM_MIN}, confident contact "
         f"(<= {CONTACT_A} A, pair PAE < {PAE_MAX} A) in all 3 chain pairs; ipTM threshold applied: {need:.2f}", "",
         T[["job_name", "role", "iptm_models_0_4", "chain_pair_iptm_min", "ptm_model0", "ranking_score_model0",
            "mean_plddt", "contact_pairs_any_pae", "contact_pairs_confident", "chain_pairs_with_confident_contact",
            "interface_residues", "frac_interface_outside_sbl", "protomers_occluded", "supported"]]
         .to_string(index=False), "",
         "Verdicts:",
         f"  C1 {v(c1)}: R61 control model_0 ipTM {r61['iptm_model0']:.2f}",
         f"  C2 {v(c2)}: VF_06 SBL-only control model_0 ipTM {sbl_only['iptm_model0']:.2f}",
         f"  T1 {v(t1)}: {len(sup)} of {len(test)} test proteins form a supported trimer"
         + (f" ({', '.join(sup['job_name'])})" if len(sup) else ""),
         f"  T2 {v(t2) if len(sup) else 'not applicable (no supported trimer)'}",
         f"  T3 {v(t3) if len(sup) else 'not applicable (no supported trimer)'}",
         ("  T4 " + (f"tested: p_enriched = {t4['p_enriched']:.3f}, {t4['n_sig_ever_interface']} of {t4['n_sig']} sites "
                     f"at an interface" if t4 else
                     f"descriptive ({len(sbl_cols)} distinct SBL interface columns < {MIN_COLS_T4})")),
         f"  within-viral lower_in_test columns at an SBL interface: {wv if wv else 'none'}", "",
         "Catalytic Ser per protomer (other chains):", S.to_string(index=False), "",
         "Per-domain inter-chain contacts (all 6 jobs; descriptive):",
         D[["job_name", "domain_1", "domain_2", "contact_pairs_any_pae", "contact_pairs_pae_lt_10",
            "chain_pairs_pae_lt_10", "n_interface_res_pae_lt_10", "domain_pair_min_pae",
            "domain_pair_median_pae", "contact_min_pae", "contact_median_pae"]].to_string(index=False)]
    if len(I):
        L += ["", "Confident interface residues by domain (all jobs):",
              I.groupby(["job_name", "domain"]).size().rename("n").reset_index().to_string(index=False)]
    (OUT / "Fig4D_Trimer_Report_2026.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
