#!/usr/bin/env python3
"""Per-site codon omega of the SBL domain, separately for viral and bacterial sequences (input of Fig. 3A).

The family-level codon alignments (HMM match columns; results/reanalysis_2026/05_selection_pressure/codon_alignments/
<family>.full.hmm_codon.fna, built by scripts/hpc/05_selection/01_build_codon_and_saturation.py) hold the viral and
the bacterial sequences of a family together. This script
  1. drops the viral sequences that fail the viral-evidence QC (qc_exclude in <family>_tip_states.tsv) and the
     sequences of config/manual_exclude_uids.tsv,
  2. recomputes, per HMM column, the pooled pairwise Nei-Gojobori omega (same estimator as
     nei_gojobori_column_omega() of the HPC script: sum of pairwise nonsynonymous / synonymous differences over the
     sum of pairwise sites, no multiple-hit correction, columns with < 10 sense codons or dS < 1e-4 give NA) and the
     amino-acid Shannon entropy for three sequence sets: All (QC-clean), Viral and Bacterial,
  3. labels each motif column as catalytic residue or variable "x" position (SxxK: positions 1 and 4; second motif
     S/Y-x-N: 1 and 3; KTG: 1-3, in PF00144 1 and 3 because the family-wide third motif is K/H-x-G; PF13354 omega loop
     E-x-x-L-N: Glu166 and Asn170).
The pooled pairwise estimator is a mean over sequence pairs, so it does not grow with the number of sequences; the
viral and bacterial sets still differ in depth and composition, so the two curves are compared for shape (constraint
at the catalytic residues against the rest of the domain), not for absolute level.

Output: results/reanalysis_2026/05_selection_pressure/PerSite_Omega_By_Carrier_2026.tsv
        results/reanalysis_2026/05_selection_pressure/Catalytic_Residue_Purifying_By_Carrier_2026.tsv
Usage:  python scripts/local_analysis/21_persite_omega_by_carrier_2026.py
"""
from __future__ import annotations

import itertools
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
SEL = RES / "05_selection_pressure"
ASR = RES / "06_structure_and_ecology" / "asr_architecture"
FAMILIES = ["PF00144", "PF00905", "PF13354"]
MIN_SEQS = 10
# positions (1-based, within the motif block) of the residues that take part in catalysis
CATALYTIC_POS = {"Motif1_SXXK": {1, 4}, "Motif2_SDN_YAN_SXN": {1, 3}, "Motif3_KTG": {1, 2, 3}, "OmegaLoop_E166": {1, 5}}
CATALYTIC_POS_FAM = {("PF00144", "Motif3_KTG"): {1, 3}}  # family-wide K/H-x-G

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: AAS[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES)
               for k, c in enumerate(BASES)}
SENSE = sorted(c for c, a in CODON_TABLE.items() if a != "*")
IDX = {c: i for i, c in enumerate(SENSE)}


def ng_tables():
    n = len(SENSE)
    site_n, site_s = np.zeros(n), np.zeros(n)
    for i, c in enumerate(SENSE):
        for pos in range(3):
            for b in BASES:
                if b == c[pos]:
                    continue
                aa2 = CODON_TABLE[c[:pos] + b + c[pos + 1:]]
                if aa2 == "*":
                    continue
                if aa2 == CODON_TABLE[c]:
                    site_s[i] += 1 / 3
                else:
                    site_n[i] += 1 / 3
    diff_n, diff_s = np.zeros((n, n)), np.zeros((n, n))
    for i, c1 in enumerate(SENSE):
        for j in range(i + 1, n):
            c2 = SENSE[j]
            diffs = [p for p in range(3) if c1[p] != c2[p]]
            tot_s = tot_n = 0.0
            valid = 0
            for order in itertools.permutations(diffs):
                cur, s, nn, ok = c1, 0.0, 0.0, True
                for p in order:
                    nxt = cur[:p] + c2[p] + cur[p + 1:]
                    if CODON_TABLE[nxt] == "*":
                        ok = False
                        break
                    if CODON_TABLE[nxt] == CODON_TABLE[cur]:
                        s += 1
                    else:
                        nn += 1
                    cur = nxt
                if ok:
                    valid += 1
                    tot_s += s
                    tot_n += nn
            sd, nd = (tot_s / valid, tot_n / valid) if valid else (0.0, float(len(diffs)))
            diff_s[i, j] = diff_s[j, i] = sd
            diff_n[i, j] = diff_n[j, i] = nd
    return site_n, site_s, diff_n, diff_s


SITE_N, SITE_S, DIFF_N, DIFF_S = ng_tables()


def column_omega(codons: list[str]) -> float:
    valid = [c for c in codons if c in IDX]
    if len(valid) < MIN_SEQS:
        return float("nan")
    items = [(IDX[c], w) for c, w in Counter(valid).items()]
    nd = sd = en = es = 0.0
    for a in range(len(items)):
        i1, w1 = items[a]
        en += w1 * (w1 - 1) * SITE_N[i1]
        es += w1 * (w1 - 1) * SITE_S[i1]
        for b in range(a + 1, len(items)):
            i2, w2 = items[b]
            w = 2.0 * w1 * w2
            en += w * 0.5 * (SITE_N[i1] + SITE_N[i2])
            es += w * 0.5 * (SITE_S[i1] + SITE_S[i2])
            nd += w * DIFF_N[i1, i2]
            sd += w * DIFF_S[i1, i2]
    dn, ds = nd / max(en, 1e-6), sd / max(es, 1e-6)
    return float("nan") if ds < 1e-4 else float(min(dn / ds, 10.0))


def entropy(chars: list[str]) -> float:
    valid = [c for c in chars if c not in "-*X"]
    if not valid:
        return float("nan")
    n = len(valid)
    return -sum(v / n * math.log2(v / n) for v in Counter(valid).values())


def read_fasta(path: Path) -> list[tuple[str, str]]:
    recs, name, buf = [], None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def main() -> None:
    manual = set()
    mx = BASE / "config" / "manual_exclude_uids.tsv"
    if mx.exists():
        manual = set(pd.read_csv(mx, sep="\t")["uid"])
    bio = pd.read_csv(RES / "06_structure_and_ecology" / "PerSite_3D_Biophysics_2026.tsv", sep="\t")
    rows, tests = [], []
    for fam in FAMILIES:
        recs = read_fasta(SEL / "codon_alignments" / f"{fam}.full.hmm_codon.fna")
        tips = pd.read_csv(ASR / f"{fam}_tip_states.tsv", sep="\t").set_index("tip")
        missing = [u for u, _ in recs if u not in tips.index]
        if missing:
            raise SystemExit(f"{fam}: {len(missing)} alignment sequences without a tip state, e.g. {missing[0]}")
        qc_fail = {u for u, _ in recs if str(tips.at[u, "qc_exclude"]).lower() == "true"} | {u for u, _ in recs if u in manual}
        keep = [(u, s) for u, s in recs if u not in qc_fail]
        sets = {"All": keep,
                "Viral": [(u, s) for u, s in keep if tips.at[u, "domain"] == "Viral"],
                "Bacterial": [(u, s) for u, s in keep if tips.at[u, "domain"] == "Bacterial"]}
        print(f"{fam}: {len(recs)} sequences, {len(qc_fail)} removed (viral QC / manual); "
              + ", ".join(f"{k} {len(v)}" for k, v in sets.items()))
        b = bio[bio["family"] == fam].set_index("hmm_col")
        # position of each motif column within its block
        role = {}
        for block, g in b[b["in_catalytic_motif_core"]].groupby("motif_role"):
            for k, col in enumerate(sorted(g.index), start=1):
                role[col] = (block, k, "Catalytic residue" if k in CATALYTIC_POS_FAM.get((fam, block), CATALYTIC_POS[block]) else "Motif x position")
        n_cod = len(recs[0][1]) // 3
        for carrier, rs in sets.items():
            mat = [[s[3 * j:3 * j + 3].upper() for j in range(n_cod)] for _, s in rs]
            for j in range(n_cod):
                col = [r[j] for r in mat]
                blk = role.get(j + 1, ("Background", 0, "Other"))
                rows.append({"family": fam, "hmm_col": j + 1, "carrier": carrier, "n_seqs": len(rs),
                             "occupancy": round(sum(c in IDX for c in col) / max(len(col), 1), 4),
                             "H_aa": round(entropy([CODON_TABLE.get(c, "-") for c in col]), 4),
                             "codon_omega_ng": round(column_omega(col), 5),
                             "motif_block": blk[0], "motif_pos": blk[1], "site_role": blk[2],
                             "ref_dist_ser_A": b["ref_dist_ser_A"].get(j + 1, np.nan)})
    df = pd.DataFrame(rows)
    df.to_csv(SEL / "PerSite_Omega_By_Carrier_2026.tsv", sep="\t", index=False, na_rep="NA")
    # catalytic residues against the columns outside the motifs (occupancy >= 0.5), per family and pooled
    d = df[df["occupancy"] >= 0.5]
    for carrier in ("All", "Viral", "Bacterial"):
        for fam in FAMILIES + ["Pooled"]:
            g = d[(d["carrier"] == carrier) & ((d["family"] == fam) | (fam == "Pooled"))]
            cat = g.loc[g["site_role"] == "Catalytic residue", "codon_omega_ng"].dropna()
            xp = g.loc[g["site_role"] == "Motif x position", "codon_omega_ng"].dropna()
            oth = g.loc[g["site_role"] == "Other", "codon_omega_ng"].dropna()
            tests.append({"carrier": carrier, "family": fam, "n_seqs": int(g["n_seqs"].iloc[0]) if fam != "Pooled" else int(g.drop_duplicates("family")["n_seqs"].sum()),
                          "n_catalytic": len(cat), "n_x": len(xp), "n_other": len(oth),
                          "median_omega_catalytic": round(cat.median(), 4), "median_omega_x": round(xp.median(), 4),
                          "median_omega_other": round(oth.median(), 4),
                          "MW_p_catalytic_lt_other": mannwhitneyu(cat, oth, alternative="less").pvalue,
                          "MW_p_x_lt_other": mannwhitneyu(xp, oth, alternative="less").pvalue})
    t = pd.DataFrame(tests)
    t.to_csv(SEL / "Catalytic_Residue_Purifying_By_Carrier_2026.tsv", sep="\t", index=False)
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()
