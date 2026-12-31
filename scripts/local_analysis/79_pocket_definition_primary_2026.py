#!/usr/bin/env python
"""One authoritative pocket partition for the whole 2026 revision.

Why this exists
---------------
The revision has been carrying two different pockets without saying so.

  * The selection and divergence panels (scripts 65, 74, 76, and the architecture
    summaries) call a column "pocket" when its C-alpha is within 10 A of the
    catalytic serine's C-alpha in the reference crystal.  For PF00144 that is 21
    of the 318 mapped columns.

  * Figure 4A's lDDT panel (script 37, `pocket_columns`) calls a column "pocket"
    when ANY of its heavy atoms is within 10 A of the catalytic serine's OG.  For
    PF00144 that is 34 columns.

Both were defended as "the 10 A pocket".  They are not the same set, and the
difference is not cosmetic: under the C-alpha rule two of the ten catalytic motif
core columns fall OUTSIDE the pocket, and one of them is HMM 144 = Tyr150, the
general base of class C beta-lactamases, whose side chain reaches to 2.92 A of the
Ser64 OG while its backbone sits 10.69 A from the serine's backbone.  A pocket
that excludes the general base is not a pocket.

So the revision adopts the side-chain rule as its primary definition, which is
also the one Figure 4A already used:

    pocket := min over heavy atoms of residue i of || atom - Ser.OG || <= 10 A

The C-alpha rule is kept, as `pocket_ca10`, and reported as one of the eleven
declared sensitivity definitions in script 78.  Note the two are NOT nested:
switching to the side-chain rule adds 15 columns and drops 2 (PF00144 HMM 59 and
293, whose backbones are close to the serine's backbone but whose side chains
point away from the active site).

What this script does
---------------------
It does not re-derive the structure-to-column mapping.  That mapping was built
once by script 07 and is stored, per (family, hmm_col), as `ref_resname_resseq`
in PerSite_3D_Biophysics_2026.tsv.  This script reads the reference PDBs, joins
through that stored mapping, and recomputes both distances on exactly the
residues the pipeline already committed to.

It then checks itself: the recomputed C-alpha distance must reproduce the stored
`ref_dist_ser_A` for every mapped column.  If it does not, the join is wrong and
the script refuses to write anything.  The catalytic serine is not supplied by
hand either -- it is the one residue per family whose stored distance to itself is
exactly zero, which is the Motif1_SXXK serine (PF00144 S64, PF00905 S2337,
PF13354 S70).

Output: PerSite_PocketDefinitions_2026.tsv, one row per mapped (family, hmm_col),
carrying both distances and both flags.  Downstream scripts join on
(family, hmm_col) and read `pocket_primary`.

Usage:  python scripts/local_analysis/79_pocket_definition_primary_2026.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path(__file__).resolve().parents[2]
PERSITE = ROOT / "results/reanalysis_2026/06_structure_and_ecology/PerSite_3D_Biophysics_2026.tsv"
PDB_DIR = ROOT / "data/structures/ref_pdbs"
OUT = ROOT / "results/reanalysis_2026/09_revision_panels_2026/functional_divergence"

REF_PDBS = {
    "PF00144": "1bls_P99.pdb",
    "PF00905": "1k25_pneumoniae_PF00905.pdb",
    "PF13354": "1bue_ENTEROBACTER_PF13354.pdb",
}

POCKET_A = 10.0
TOL_A = 0.01  # the recomputed CA-CA distance must match the stored one this closely

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def chain_residues(chain) -> dict[str, dict]:
    """{resname_resseq -> {aa, ca, heavy}} for one chain, heavy atoms only."""
    out: dict[str, dict] = {}
    for r in chain:
        if not is_aa(r, standard=True) or "CA" not in r:
            continue
        aa = AA3.get(r.get_resname().strip().upper())
        if aa is None:
            continue
        key = f"{aa}{r.id[1]}{r.id[2].strip()}"
        if key in out:  # first occurrence wins, as the mapping was built
            continue
        heavy = np.array([a.get_coord() for a in r if a.element != "H"], dtype=float)
        out[key] = {"aa": aa, "ca": np.asarray(r["CA"].get_coord(), dtype=float),
                    "heavy": heavy,
                    "og": np.asarray(r["OG"].get_coord(), dtype=float) if "OG" in r else None}
    return out


def pick_chain(pdb_path: Path, wanted: set[str]) -> tuple[dict[str, dict], str]:
    """The chain that covers the most of the residue keys the stored mapping names.

    Chain choice is not taken on faith: it is settled by how many of the committed
    residues the chain actually contains, and the caller then re-checks every
    distance against the stored table.
    """
    model = PDBParser(QUIET=True).get_structure(pdb_path.stem, str(pdb_path))[0]
    best, best_id, best_n = None, None, -1
    for ch in model:
        res = chain_residues(ch)
        n = len(wanted & set(res))
        if n > best_n:
            best, best_id, best_n = res, ch.id, n
    return best or {}, f"{best_id} ({best_n}/{len(wanted)} residues)"


def main() -> int:
    if not PERSITE.exists():
        print(f"missing {PERSITE}", file=sys.stderr)
        return 1
    ps = pd.read_csv(PERSITE, sep="\t")

    rows, failed = [], []
    for fam, fname in REF_PDBS.items():
        pdb = PDB_DIR / fname
        if not pdb.exists():
            print(f"  [{fam}] no reference PDB at {pdb}; skipped")
            continue
        sub = ps[(ps.family == fam) & ps.ref_resname_resseq.notna()].copy()
        if sub.empty:
            print(f"  [{fam}] no mapped columns; skipped")
            continue

        res, how = pick_chain(pdb, set(sub.ref_resname_resseq))
        print(f"  [{fam}] {fname}: chain {how}")

        # The catalytic serine identifies itself: its stored distance to itself is 0.
        zero = sub[sub.ref_dist_ser_A == 0.0]
        if len(zero) != 1:
            print(f"  [{fam}] expected exactly one zero-distance column, found {len(zero)}; skipped",
                  file=sys.stderr)
            failed.append(fam)
            continue
        ser_key = str(zero.iloc[0].ref_resname_resseq)
        ser = res.get(ser_key)
        if ser is None or ser["og"] is None:
            print(f"  [{fam}] catalytic residue {ser_key} missing, or has no OG atom; skipped",
                  file=sys.stderr)
            failed.append(fam)
            continue
        print(f"  [{fam}] catalytic serine {ser_key} at HMM column {int(zero.iloc[0].hmm_col)}")

        worst, n = 0.0, 0
        fam_rows = []
        for _, r in sub.iterrows():
            rec = res.get(str(r.ref_resname_resseq))
            if rec is None:
                continue
            d_ca = float(np.linalg.norm(rec["ca"] - ser["ca"]))
            d_og = float(np.min(np.linalg.norm(rec["heavy"] - ser["og"], axis=1)))
            worst = max(worst, abs(d_ca - float(r.ref_dist_ser_A)))
            n += 1
            fam_rows.append({
                "family": fam, "hmm_col": int(r.hmm_col),
                "ref_pdb_id": r.ref_pdb_id, "ref_resname_resseq": r.ref_resname_resseq,
                "motif_role": r.motif_role,
                "in_catalytic_motif_core": bool(r.in_catalytic_motif_core),
                "d_ca_ca": round(d_ca, 4), "d_heavy_og": round(d_og, 4),
                "pocket_primary": bool(d_og <= POCKET_A),
                "pocket_ca10": bool(d_ca <= POCKET_A),
            })
        print(f"  [{fam}] C-alpha distance check against stored ref_dist_ser_A: "
              f"worst |delta| = {worst:.4f} A over {n} columns")
        if worst > TOL_A:
            print(f"  [{fam}] FAILED the self-check; the join is wrong, nothing written",
                  file=sys.stderr)
            failed.append(fam)
            continue
        rows.extend(fam_rows)

    if failed:
        print(f"\nfamilies that failed: {failed}; refusing to write", file=sys.stderr)
        return 1

    out = pd.DataFrame(rows).sort_values(["family", "hmm_col"])
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "PerSite_PocketDefinitions_2026.tsv"
    out.to_csv(path, sep="\t", index=False)

    print(f"\nwrote {path}  ({len(out)} rows)\n")
    print(f"{'family':<10}{'mapped':>8}{'primary':>9}{'ca10':>7}{'both':>7}"
          f"{'motif/primary':>15}{'motif/ca10':>12}")
    for fam, g in out.groupby("family"):
        m = g[g.in_catalytic_motif_core]
        print(f"{fam:<10}{len(g):>8}{int(g.pocket_primary.sum()):>9}{int(g.pocket_ca10.sum()):>7}"
              f"{int((g.pocket_primary & g.pocket_ca10).sum()):>7}"
              f"{str(int(m.pocket_primary.sum())) + '/' + str(len(m)):>15}"
              f"{str(int(m.pocket_ca10.sum())) + '/' + str(len(m)):>12}")
    print("\ncolumns the switch gains / drops, per family:")
    for fam, g in out.groupby("family"):
        gain = sorted(g.loc[g.pocket_primary & ~g.pocket_ca10, "hmm_col"])
        drop = sorted(g.loc[~g.pocket_primary & g.pocket_ca10, "hmm_col"])
        print(f"  {fam}: +{len(gain)} {gain}")
        print(f"  {' ' * len(fam)}  -{len(drop)} {drop}")
    print("\ncatalytic motif columns outside the C-alpha pocket (the reason for the switch):")
    bad = out[out.in_catalytic_motif_core & ~out.pocket_ca10]
    for _, r in bad.iterrows():
        print(f"  {r.family} HMM {int(r.hmm_col):>3}  {r.ref_resname_resseq:<8} {r.motif_role:<14}"
              f"  CA-CA {r.d_ca_ca:6.2f} A   heavy->OG {r.d_heavy_og:5.2f} A")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
