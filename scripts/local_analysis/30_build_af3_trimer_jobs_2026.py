#!/usr/bin/env python3
"""AlphaFold Server (AF3) homotrimer jobs for the Fig. 4D oligomer test.

The predictions and decision rules are fixed in
results/reanalysis_2026/07_structure_fig4/panelD_trimer/Fig4D_Trimer_Frozen_Predictions_2026.md before any
trimer model exists.

Jobs (each protein chain with count = 3; modelSeeds empty, so the server draws a seed and records it in the
job_request JSON of the download):
  test     F4_PF00144_VF_01 / VF_06 / VF_09 / VF_15, full length, same sequences as the monomer jobs
           (C-terminal Phage_tail_CBM without and with back-side docking in the monomer model, C-terminal
           Phage_tail_CBM + Gly_rich_2, N-terminal Phage_spike_CBM + Gly_rich_2)
  control  R61 DD-peptidase (Streptomyces R61, chain A of 1cef, residues 1-347): a monomeric enzyme of the HxG
           lineage of PF00144, to measure how readily AF3 assembles a trimer that does not exist
  control  the SBL domain of VF_06 alone (Pfam envelope 83-422 extended by 10 residues: 73-432), to ask whether
           the SBL domain trimerises without its partner domains

Outputs (results/reanalysis_2026/07_structure_fig4/af3_server_inputs/):
  AF3_Server_Trimer_jobs.json            upload with "Upload JSON" on alphafoldserver.com
  AF3_Server_Trimer_Job_Manifest_2026.tsv one row per job: source, residue range, tokens, role
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
OUT = BASE / "results" / "reanalysis_2026" / "07_structure_fig4" / "af3_server_inputs"
PDB = BASE / "data" / "structures" / "ProteinStructure" / "1cef_STREPTOMYCES_PF00144.pdb"

TEST = ["F4_PF00144_VF_01_2706795407_000001", "F4_PF00144_VF_06_2974703886_000001",
        "F4_PF00144_VF_09_2974527575_000001", "F4_PF00144_VF_15_3300017540_000031"]
SBL_ONLY = ("F4_PF00144_VF_06_2974703886_000001", 73, 432)
COPIES = 3
TOKEN_LIMIT = 5000
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
       "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def pdb_chain_sequence(path: Path, chain: str) -> str:
    seq, last = [], None
    for line in path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == chain:
            num = int(line[22:26])
            if last is not None and num != last + 1:
                raise SystemExit(f"{path.name} chain {chain}: gap between residues {last} and {num}")
            seq.append(AA3[line[17:20]])
            last = num
    return "".join(seq)


def main() -> None:
    monomer = {}
    for day in (1, 2):
        for job in json.loads((OUT / f"AF3_Server_Day{day}_jobs.json").read_text()):
            monomer[job["name"]] = job["sequences"][0]["proteinChain"]["sequence"]
    man = {r["job_name"]: r for r in csv.DictReader(open(OUT / "AF3_Server_Job_Manifest_2026.tsv"), delimiter="\t")}

    rows = []
    for name in TEST:
        seq = monomer[name]
        rows.append({"job_name": name.replace("F4_", "F4T_", 1) + "_x3", "role": "test", "source": name,
                     "res_from": 1, "res_to": len(seq), "domains": man[name]["domains_in_window"], "sequence": seq})
    r61 = pdb_chain_sequence(PDB, "A")
    rows.append({"job_name": "F4T_CTRL_R61_1cef_x3", "role": "control_monomeric_enzyme",
                 "source": "1cef chain A (Streptomyces R61 DD-peptidase)", "res_from": 1, "res_to": len(r61),
                 "domains": f"Beta-lactamase(whole chain, motif 3 HTG)", "sequence": r61})
    name, a, b = SBL_ONLY
    rows.append({"job_name": "F4T_CTRL_VF_06_SBLonly_x3", "role": "control_sbl_domain_alone", "source": name,
                 "res_from": a, "res_to": b, "domains": f"Beta-lactamase({83 - a + 1}-{422 - a + 1})",
                 "sequence": monomer[name][a - 1:b]})

    for r in rows:
        r["chain_len"] = len(r["sequence"])
        r["tokens"] = COPIES * r["chain_len"]
        if r["tokens"] > TOKEN_LIMIT:
            raise SystemExit(f"{r['job_name']}: {r['tokens']} tokens > {TOKEN_LIMIT}")

    jobs = [{"name": r["job_name"], "modelSeeds": [],
             "sequences": [{"proteinChain": {"sequence": r["sequence"], "count": COPIES}}],
             "dialect": "alphafoldserver", "version": 1} for r in rows]
    (OUT / "AF3_Server_Trimer_jobs.json").write_text(json.dumps(jobs, indent=1) + "\n")
    cols = ["job_name", "role", "source", "res_from", "res_to", "chain_len", "tokens", "domains"]
    with open(OUT / "AF3_Server_Trimer_Job_Manifest_2026.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['job_name']:36s} {r['role']:26s} {r['chain_len']:5d} aa x{COPIES} = {r['tokens']:5d} tokens")


if __name__ == "__main__":
    main()
