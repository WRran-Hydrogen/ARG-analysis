#!/usr/bin/env python3
"""AlphaFold Server (AF3) job files for the full-length fused viral SBLs of Fig. 4 (panel D).

Set: nr85 representatives of the co-option fusion classes in PF00144 and PF13354
(Virion fusion, plus Envelope-binding / lytic fusion = Cell-surface binding and Lysis / peptidoglycan hydrolysis).

Windows:
  - proteins without a TMP domain are submitted full length (all are <= MAX_FULL residues);
  - the PF13354 tape-measure proteins (TMP_3 + SBL + lysin, 1,978-5,399 aa) are windowed at any length. Their
    N-terminal TMP region is a coiled coil that forms a hexameric tube in the tail and is meaningless as a monomer,
    so the window covers the block of non-TMP Pfam domains downstream of TMP_3 with FLANK residues on each side
    (never reaching into TMP_3).
  - partial_orf in the manifest flags genes cut by a contig end (N = no start codon). A gene whose SBL domain
    starts at residue 1 of an N-cut ORF has lost part of the domain and is left out (one PF00144 virion-fusion
    protein); an N-cut TMP protein whose window lies at its C-terminus is kept.

Jobs are split into two files of at most 30 (AlphaFold Server daily quota). Day 1 holds the virion-fusion class
first (PF00144, then PF13354). modelSeeds is left empty, so the server draws a seed; it is recorded in the
job_request JSON of each downloaded result.

Outputs (results/reanalysis_2026/07_structure_fig4/af3_server_inputs/):
  AF3_Server_Day1_jobs.json, AF3_Server_Day2_jobs.json   upload with "Upload JSON" on alphafoldserver.com
  AF3_Server_Job_Manifest_2026.tsv                       one row per job: window, SBL position in the window, partners
"""

from __future__ import annotations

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

import pandas as pd

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
CUR = BASE / "data" / "curated_2026"
ASR = RES / "06_structure_and_ecology" / "asr_architecture"
OUT = RES / "07_structure_fig4" / "af3_server_inputs"

FAMILIES = ["PF00144", "PF13354"]
CLASSES = {"Virion structure": "VF", "Cell-surface binding": "EB", "Lysis / peptidoglycan hydrolysis": "LY"}
CLASS_ORDER = ["VF", "EB", "LY"]
MAX_FULL = 2000
FLANK = 100
QUOTA = 30
STD_AA = set("ACDEFGHIKLMNPQRSTVWY")
DOM_RX = re.compile(r"(PF\d+):([^()+]+)\((\d+)-(\d+)\)")


def read_fasta(path: Path) -> dict[str, str]:
    seqs, uid = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            uid = line[1:].split()[0]
            seqs[uid] = []
        elif uid:
            seqs[uid].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def parse_domains(arch: str) -> list[tuple[str, str, int, int]]:
    return [(a, n, int(s), int(e)) for a, n, s, e in DOM_RX.findall(arch or "")]


def window(seq_len: int, doms: list[tuple[str, str, int, int]]) -> tuple[int, int, str]:
    tmp_end = max((e for a, n, s, e in doms if n.startswith("TMP")), default=0)
    if tmp_end == 0:
        if seq_len > MAX_FULL:
            raise ValueError(f"protein of {seq_len} aa without a TMP domain: no window rule")
        return 1, seq_len, "full_length"
    block = [(s, e) for a, n, s, e in doms if not n.startswith("TMP") and s > tmp_end]
    if not block:
        raise ValueError("long protein without a TMP-downstream domain block")
    start = max(tmp_end + 1, min(s for s, _ in block) - FLANK)
    end = min(seq_len, max(e for _, e in block) + FLANK)
    return start, end, "TMP_downstream_block"


def main() -> None:
    cls = pd.read_csv(RES / "06_structure_and_ecology" / "Viral_SBL_Architecture_Classes_2026.tsv",
                      sep="\t").drop_duplicates("uid")
    cat = pd.read_csv(RES / "01_curation_and_context" / "Final_Viral_SBL_Catalog.tsv", sep="\t",
                      low_memory=False).drop_duplicates("uid")
    tips = pd.concat([pd.read_csv(ASR / f"{f}_tip_states.tsv", sep="\t") for f in FAMILIES])
    df = cls.merge(cat[["uid", "in_viral_nr85_rep", "seq_len", "viral_cluster_size"]],
                   on="uid", how="left")
    df = df[df["family"].isin(FAMILIES) & df["architecture_class"].isin(CLASSES)
            & df["in_viral_nr85_rep"].astype(str).str.lower().isin(["true", "1"])].copy()
    df = df.merge(tips[["tip", "state", "partial_orf"]].rename(columns={"tip": "uid", "state": "asr_tip_state"}),
                  on="uid", how="left")
    df["cls"] = df["architecture_class"].map(CLASSES)

    seqs = {}
    for f in FAMILIES:
        seqs.update(read_fasta(CUR / f"{f}_viral_nr85_clean.faa"))

    rows = []
    for _, r in df.iterrows():
        seq = seqs.get(r["uid"])
        if seq is None:
            raise SystemExit(f"no sequence for {r['uid']}")
        seq = seq.rstrip("*")
        if len(seq) != int(r["seq_len"]):
            raise SystemExit(f"length mismatch for {r['uid']}: {len(seq)} vs {r['seq_len']}")
        bad = sorted(set(seq) - STD_AA)
        if bad:
            raise SystemExit(f"non-standard residues {bad} in {r['uid']}")
        doms = parse_domains(r["domain_architecture"])
        ws, we, wtype = window(len(seq), doms)
        sbl = [(s, e) for a, n, s, e in doms if a == r["family"]]
        in_win = [(a, n, s, e) for a, n, s, e in doms if s >= ws and e <= we]
        rows.append({
            "uid": r["uid"], "family": r["family"], "class": r["cls"], "architecture_class": r["architecture_class"],
            "seq_len": len(seq), "window_type": wtype, "window_start": ws, "window_end": we,
            "window_len": we - ws + 1,
            "sbl_start_in_window": sbl[0][0] - ws + 1 if sbl else None,
            "sbl_end_in_window": sbl[0][1] - ws + 1 if sbl else None,
            "domains_in_window": ";".join(f"{n}({s - ws + 1}-{e - ws + 1})" for a, n, s, e in in_win),
            "domain_architecture": r["domain_architecture"], "asr_tip_state": r["asr_tip_state"],
            "partial_orf": r["partial_orf"] if isinstance(r["partial_orf"], str) else "",
            "nr85_cluster_size": r["viral_cluster_size"], "viral_origin_tier": r["viral_origin_tier"],
            "sequence": seq[ws - 1:we],
        })
    man = pd.DataFrame(rows)
    # an N-terminally cut gene whose SBL domain starts at the first residue has lost part of the domain
    cut = man["partial_orf"].str.contains("N") & (man["sbl_start_in_window"] + man["window_start"] - 1 <= 5)
    for u in man.loc[cut, "uid"]:
        print(f"excluded (SBL domain cut by the contig end): {u}")
    man = man[~cut].copy()
    man["fam_rank"] = man["family"].map({f: i for i, f in enumerate(FAMILIES)})
    man["cls_rank"] = man["class"].map({c: i for i, c in enumerate(CLASS_ORDER)})
    man = man.sort_values(["cls_rank", "fam_rank", "window_len", "uid"]).reset_index(drop=True)
    man["day"] = [1 + i // QUOTA for i in range(len(man))]
    man["job_name"] = [f"F4_{r.family}_{r['class']}_{i + 1:02d}_{r.uid.split('|')[0].replace('IMGVR_UViG_', '')}"
                       for i, (_, r) in enumerate(man.iterrows())]

    OUT.mkdir(parents=True, exist_ok=True)
    for day, sub in man.groupby("day"):
        jobs = [{"name": r.job_name, "modelSeeds": [],
                 "sequences": [{"proteinChain": {"sequence": r.sequence, "count": 1}}],
                 "dialect": "alphafoldserver", "version": 1} for r in sub.itertuples()]
        (OUT / f"AF3_Server_Day{day}_jobs.json").write_text(json.dumps(jobs, indent=1) + "\n")
    cols = ["day", "job_name", "uid", "family", "class", "architecture_class", "seq_len", "window_type",
            "window_start", "window_end", "window_len", "sbl_start_in_window", "sbl_end_in_window",
            "domains_in_window", "domain_architecture", "asr_tip_state", "partial_orf", "nr85_cluster_size",
            "viral_origin_tier"]
    man[cols].to_csv(OUT / "AF3_Server_Job_Manifest_2026.tsv", sep="\t", index=False)

    print(f"{len(man)} jobs; residues per day:", man.groupby("day")["window_len"].sum().to_dict())
    print(man[["day", "job_name", "seq_len", "window_type", "window_len", "partial_orf"]].to_string(index=False))


if __name__ == "__main__":
    main()
