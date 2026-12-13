#!/usr/bin/env python3
"""Ancient HGT, step 6: within-clade selection (HyPhy FEL) on the deep viral clades of the backbone trees.

Retention under functional constraint inside viral lineages does not depend on the direction of the
original transfer. The Stage 4A subclades (05_selection, up to 4 per family, 8-55 sequences) cover only
some deep viral clades, so FEL is run on every deep viral clade of the backbone trees (reference root)
with >= 8 viral sequences that have a verified codon sequence:
  - viral members only; more than 55 are subsampled at random to 55 (seed 20261125);
  - codons from the Stage 4A hmmalign-anchored codon alignment (05_selection_pressure/codon_alignments/{fam}/{fam}.full.hmm_codon.fna);
  - tree: the Stage 4A rooted primary tree pruned to the selected tips (05_selection/01 helpers).

  python 12_deep_clade_fel.py               build the datasets and fel_deep_tasks.tsv (for 13_run_deep_fel.sh)
  python 12_deep_clade_fel.py --summarize   collect fel.json -> Deep_Clade_FEL_Summary.tsv

Purifying sites: beta < alpha with p <= 0.05; positive sites: beta > alpha with p <= 0.05.
Outputs: ancient_hgt/fel_deep/{clade_id}/ (codon.fna, tree.nwk, id_map.tsv, col_map.tsv, fel.json),
ancient_hgt/fel_deep_tasks.tsv, ancient_hgt/Deep_Clade_FEL_Summary.tsv.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # scripts/hpc/hpc_config.py
import hpc_config as hpc  # noqa: E402

csv.field_size_limit(2**31 - 1)


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sel = _load(HERE.parent / "05_selection" / "01_build_codon_and_saturation.py", "p5_sel")

HGT_DIR = hpc.path_setting("SBL_HPC_HGT_DIR", hpc.BASE / "04_hgt_inference")
ANC_DIR = hpc.path_setting("SBL_HPC_ANCIENT_DIR", HGT_DIR / "ancient_hgt")
FEL_DIR = ANC_DIR / "fel_deep"
TASKS = ANC_DIR / "fel_deep_tasks.tsv"
SUMMARY = ANC_DIR / "Deep_Clade_FEL_Summary.tsv"
MIN_SEQS = 8
MAX_SEQS = 55
SEED = 20261125
ALPHA = 0.05


def read_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict]) -> None:
    keys = list(dict.fromkeys(k for r in rows for k in r))   # rows may carry different fields (skipped sets)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


def deep_clades() -> list[dict]:
    return [r for r in read_tsv(ANC_DIR / "Ancient_HGT_Clades.tsv")
            if r["tree_set"] == "backbone" and r["clade_domain"] == "Viral" and r["is_deep"] == "True"]


def build() -> int:
    v_meta = {r["uid"]: r for r in read_tsv(sel.CURATED_DIR / "Final_Viral_SBL_Catalog.tsv")}
    sel.HYPHY_DIR = FEL_DIR                      # write_hyphy_dataset() writes into HYPHY_DIR/<set_id>
    FEL_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    trees, codons, tasks, meta = {}, {}, [], []
    for c in deep_clades():
        fam = c["family"]
        if fam not in codons:
            codons[fam] = dict(sel.read_fasta(sel.CODON_DIR / fam / f"{fam}.full.hmm_codon.fna"))
            trees[fam] = sel.load_rooted_ingroup_tree(fam)
        tree_tips = {lf.name for lf in trees[fam].leaves()}
        viral = sorted(u for u in c["clade_tips"].split(";") if u in v_meta)
        usable = [u for u in viral if u in codons[fam] and u in tree_tips]
        row = {"clade_id": c["clade_id"], "family": fam, "direction": c["direction"],
               "root_invariant_direction": c["root_invariant_direction"], "n_viral_in_clade": len(viral),
               "n_with_codons": len(usable)}
        if len(usable) < MIN_SEQS:
            row["status"] = f"skipped_lt_{MIN_SEQS}"
            meta.append(row)
            print(f"{c['clade_id']}: {len(usable)} usable viral sequences, skipped", flush=True)
            continue
        if len(usable) > MAX_SEQS:
            usable = sorted(rng.choice(usable, MAX_SEQS, replace=False).tolist())
        res = sel.write_hyphy_dataset(c["clade_id"], fam, "deep_clade", "hmm", usable, codons[fam], trees[fam], v_meta)
        tasks.append(res["task_row"])
        row.update({"status": "built", "n_tested": res["task_row"]["n_seqs"], "n_codons": res["task_row"]["n_codons"],
                    "median_dS": res["sat_row"]["median_dS"], "pos3_Iss": res["sat_row"]["pos3_Iss"],
                    "pos3_Iss_c_sym": res["sat_row"]["pos3_Iss_c_sym"],
                    "pos3_unsaturated_sym": res["sat_row"]["pos3_unsaturated_sym"]})
        meta.append(row)
        print(f"{c['clade_id']}: n={row['n_tested']} codons={row['n_codons']} median_dS={row['median_dS']}", flush=True)
    if not tasks:
        print("no deep viral clade with enough sequences")
        return 0
    write_tsv(TASKS, tasks)
    write_tsv(FEL_DIR / "deep_clade_sets.tsv", meta)
    print(f"Wrote {TASKS} ({len(tasks)} datasets)")
    return 0


def summarize() -> int:
    rows = []
    for m in read_tsv(FEL_DIR / "deep_clade_sets.tsv"):
        r = dict(m)
        fel = FEL_DIR / m["clade_id"] / "fel.json"
        if m["status"] == "built" and fel.is_file() and fel.stat().st_size > 0:
            sites = json.loads(fel.read_text(encoding="utf-8"))["MLE"]["content"]["0"]
            # columns: alpha, beta, alpha=beta, LRT, p-value, total branch length
            tested = [s for s in sites if s[5] > 0]
            pur = sum(1 for s in tested if s[1] < s[0] and s[4] <= ALPHA)
            pos = sum(1 for s in tested if s[1] > s[0] and s[4] <= ALPHA)
            ratios = [s[1] / s[0] for s in tested if s[0] > 0]
            r.update({"status": "done", "n_sites": len(sites), "n_sites_informative": len(tested),
                      "purifying_sites": pur, "purifying_pct": round(100.0 * pur / max(len(tested), 1), 1),
                      "positive_sites": pos, "median_site_dN_dS": round(float(np.median(ratios)), 3) if ratios else ""})
        elif m["status"] == "built":
            r["status"] = "fel_missing"
        rows.append(r)
    write_tsv(SUMMARY, rows)
    for r in rows:
        print("\t".join(str(r.get(k, "")) for k in ("clade_id", "direction", "root_invariant_direction", "n_tested",
                                                     "purifying_sites", "n_sites_informative", "purifying_pct",
                                                     "positive_sites", "median_site_dN_dS", "status")))
    print(f"Wrote {SUMMARY}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--summarize", action="store_true")
    args = ap.parse_args()
    return summarize() if args.summarize else build()


if __name__ == "__main__":
    sys.exit(main())
