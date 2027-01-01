#!/usr/bin/env python
"""What the three catalytic motifs actually look like in the giant-virus PF00144 copies.

Why this exists
---------------
Every selection result so far is a statement about columns: which columns differ, how
far they sit from the serine, whether the pocket as a block differs from the scaffold.
None of it says what residue is actually sitting in the catalytic motifs of the
giant-virus sequences.  This script reads them off the alignment, position by position,
beside the phage and bacterial tips of the same alignment, and beside the full
13,312-sequence bacterial PF00144 catalogue.

Three things it is careful about
--------------------------------
1.  **Coverage before composition.**  A column can read as "motif absent" because the
    residue changed or because the sequence never reached that column.  Those are
    different claims and the per-position table reports gaps separately.

2.  **Entropy rises with sample size.**  There are 45 NCLDV tips, 30 phage and 15
    bacterial, so raw entropies are not comparable.  Every diversity comparison is
    rarefied to n = 15, the bacterial size, over 2,000 draws.

3.  **"Motif 3 = KTG" does not hold in this family.**  The curated catalogue reports
    motif3_KTG = False for all 202 NCLDV carriers, which reads like a loss.  It is not:
    bacterial PF00144 is 2.9% KTG, against 96.0% in PF00905 and 92.1% in PF00768
    (01_reclassify_enzymatic_function_2026.py applies a literal K[TS]G regex, and
    04_validate_architecture_classes_2026.py:208 already excludes PF00144 from the KTG
    comparison for this reason).  The conserved element here is the terminal glycine,
    so the table reports the observed [HW]xG triplets rather than a KTG yes/no.

Outputs, to results/reanalysis_2026/09_revision_panels_2026/motif_profile/:
  NCLDV_Motif_Residues_By_Position_2026.tsv   per column x group: coverage, composition,
                                              raw and rarefied entropy
  NCLDV_Motif_Cohort_Comparison_2026.tsv      motif presence, 202 NCLDV vs 13,312 bacterial
  NCLDV_Motif_Testability_2026.tsv            why three motif columns carry no per-site
                                              test, with the tests that do exist

Usage:  python scripts/local_analysis/83_ncldv_catalytic_motif_profile_2026.py
"""
from __future__ import annotations

import csv
import math
import random
from collections import Counter, defaultdict
from pathlib import Path

from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "results/reanalysis_2026/09_revision_panels_2026"
SET = PANEL / "ncldv_pf00144/sets/PF00144_NCLDV_tiponly"
OUT = PANEL / "motif_profile"
BACT = ROOT / "results/reanalysis_2026/01_curation_and_context/Final_Bacterial_TripleSource_Catalog.tsv"
COHORT = PANEL / "ncldv_pf00144/NCLDV_PF00144_Cohort_2026.tsv"
CALIB = PANEL / "functional_divergence/Tdg09_Calibrated_Sites_2026.tsv"
CFEL = PANEL / "Carrier_ContrastFEL_Sites_2026.tsv"

RAREFY_TO = 15          # the bacterial tip count
DRAWS = 2000
SEED = 20270101

MOTIFS = [
    ("Motif1_SxxK", [54, 55, 56, 57], ["S64", "I65", "S66", "K67"], {54, 57}),
    ("Motif2_YxN_SxN", [144, 145, 146], ["Y150", "A151", "N152"], {144, 146}),
    ("Motif3_HxG", [285, 286, 287], ["K315", "T316", "G317"], {287}),
]
GROUPS = ["NCLDV", "Phage", "Bacterial"]
CONTRASTS = {"NcvBa": ("NCLDV", "Bacterial"), "NcvPh": ("NCLDV", "Phage"),
             "PhvBa": ("Phage", "Bacterial")}

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {b1 + b2 + b3: _AAS[i * 16 + j * 4 + k]
         for i, b1 in enumerate(_BASES) for j, b2 in enumerate(_BASES) for k, b3 in enumerate(_BASES)}


def translate(codon: str) -> str:
    c = codon.upper().replace("U", "T")
    if c in ("---", "..."):
        return "-"
    if any(x not in "ACGT" for x in c):
        return "X"
    return CODON.get(c, "X")


def read_fasta(path: Path) -> dict[str, str]:
    d, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    d[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        d[name] = "".join(buf)
    return d


def tsv(path: Path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def entropy(seq) -> float:
    c = Counter(seq)
    n = len(seq)
    if n == 0:
        return float("nan")
    return -sum((v / n) * math.log2(v / n) for v in c.values())


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)

    aln = read_fasta(SET / "codon.fna")
    grp = {r["hyphy_name"]: r["group"] for r in tsv(SET / "branch_labels.tsv")}
    hmm2site = {int(r["hmm_col"]): int(r["hyphy_site_1based"]) for r in tsv(SET / "col_map.tsv")}

    def residues(hmm: int, group: str) -> list[str]:
        s = hmm2site[hmm]
        return [translate(sq[(s - 1) * 3:(s - 1) * 3 + 3])
                for nm, sq in aln.items() if grp.get(nm) == group]

    sizes = Counter(grp.values())

    # ---- 1. per-position composition ------------------------------------------------
    rows = []
    for motif, cols, refs, catalytic in MOTIFS:
        for hmm, ref in zip(cols, refs):
            bact = [a for a in residues(hmm, "Bacterial") if a != "-"]
            h_bact = entropy(bact)
            for g in GROUPS:
                allr = residues(hmm, g)
                obs = [a for a in allr if a != "-"]
                cnt = Counter(obs)
                if len(obs) >= RAREFY_TO:
                    draws = [entropy(rng.sample(obs, RAREFY_TO)) for _ in range(DRAWS)]
                    draws.sort()
                    rar, lo, hi = sum(draws) / len(draws), draws[int(.025 * DRAWS)], draws[int(.975 * DRAWS) - 1]
                    exceed = sum(1 for x in draws if x > h_bact) / len(draws)
                else:
                    rar = lo = hi = exceed = float("nan")
                rows.append(dict(
                    motif=motif, hmm_col=hmm, reference_residue=ref,
                    is_catalytic_position=hmm in catalytic, group=g,
                    n_tips=len(allr), n_covered=len(obs), n_gap=len(allr) - len(obs),
                    modal_residue=cnt.most_common(1)[0][0] if obs else "",
                    modal_pct=round(100 * cnt.most_common(1)[0][1] / len(obs), 1) if obs else "",
                    composition="; ".join(f"{a}:{c}" for a, c in cnt.most_common()),
                    entropy_raw=round(entropy(obs), 4) if obs else "",
                    entropy_rarefied_n15=round(rar, 4) if rar == rar else "",
                    rarefied_ci_lo=round(lo, 4) if lo == lo else "",
                    rarefied_ci_hi=round(hi, 4) if hi == hi else "",
                    frac_draws_above_bacterial=round(exceed, 4) if exceed == exceed else "",
                ))
    write(OUT / "NCLDV_Motif_Residues_By_Position_2026.tsv", rows)

    # ---- 2. cohort-level motif presence --------------------------------------------
    ncl = tsv(COHORT)
    bac_all = tsv(BACT)
    bac = [r for r in bac_all if r.get("winning_acc") == "PF00144"]
    feats = [("motif1_SxxK_intact", lambda r: str(r.get("motif1_SXXK_hmm")).lower() == "true"),
             ("motif2_present_any_class", lambda r: str(r.get("motif2_class", "NONE")) != "NONE"),
             ("motif3_literal_KTG", lambda r: str(r.get("motif3_KTG_hmm")).lower() == "true")]
    crows = []
    for lab, fn in feats:
        nn, bn = sum(map(fn, ncl)), sum(map(fn, bac))
        orr, p = fisher_exact([[nn, len(ncl) - nn], [bn, len(bac) - bn]])
        crows.append(dict(comparison=lab, ncldv_yes=nn, ncldv_n=len(ncl),
                          ncldv_pct=round(100 * nn / len(ncl), 1),
                          bacterial_yes=bn, bacterial_n=len(bac),
                          bacterial_pct=round(100 * bn / len(bac), 1),
                          odds_ratio=round(orr, 4), fisher_p=f"{p:.4g}", note=""))
    nS = sum(1 for r in ncl if r["motif2_class"] == "SXN_PBP")
    nY = sum(1 for r in ncl if r["motif2_class"] == "YAN_ClassC")
    bS = sum(1 for r in bac if r["motif2_class"] == "SXN_PBP")
    bY = sum(1 for r in bac if r["motif2_class"] == "YAN_ClassC")
    orr, p = fisher_exact([[nS, nY], [bS, bY]])
    crows.append(dict(comparison="motif2_class_SXN_PBP_vs_YAN_ClassC", ncldv_yes=nS, ncldv_n=nS + nY,
                      ncldv_pct=round(100 * nS / (nS + nY), 1), bacterial_yes=bS, bacterial_n=bS + bY,
                      bacterial_pct=round(100 * bS / (bS + bY), 1), odds_ratio=round(orr, 4),
                      fisher_p=f"{p:.4g}",
                      note="among carriers that retain motif 2, which class it is"))
    for fam in ["PF00144", "PF00905", "PF13354", "PF00768"]:
        sub = [r for r in bac_all if r.get("winning_acc") == fam]
        k = sum(1 for r in sub if str(r.get("motif3_KTG_hmm")).lower() == "true")
        crows.append(dict(comparison=f"bacterial_KTG_baseline_{fam}", ncldv_yes="", ncldv_n="",
                          ncldv_pct="", bacterial_yes=k, bacterial_n=len(sub),
                          bacterial_pct=round(100 * k / len(sub), 1), odds_ratio="", fisher_p="",
                          note="PF00144 is the family where the KTG model does not apply"))
    write(OUT / "NCLDV_Motif_Cohort_Comparison_2026.tsv", crows)

    # ---- 3. testability, and the tests that do exist --------------------------------
    calib = {(r["cohort"], r["contrast"], int(r["site"]) + 1): r for r in tsv(CALIB)}
    cfel = {(r["run_id"], int(r["hmm_col"])): r
            for r in tsv(CFEL) if r["set_id"] == "PF00144_NCLDV_tiponly"}
    runid = {"NcvBa": "NCLDVvsBact", "NcvPh": "NCLDVvsPhage", "PhvBa": "PhageVsBact"}
    trows = []
    for motif, cols, refs, catalytic in MOTIFS:
        for hmm, ref in zip(cols, refs):
            for con, (ga, gb) in CONTRASTS.items():
                obs = [a for a in residues(hmm, ga) + residues(hmm, gb) if a != "-"]
                cnt = Counter(obs)
                modal = cnt.most_common(1)[0][0]
                nonmodal = {k: v for k, v in cnt.items() if k != modal}
                c = calib.get(("full", con, hmm))
                f = cfel.get((runid[con], hmm))
                trows.append(dict(
                    motif=motif, hmm_col=hmm, reference_residue=ref,
                    is_catalytic_position=hmm in catalytic, contrast=con,
                    modal_residue=modal,
                    non_modal_residues="; ".join(f"{k}:{v}" for k, v in sorted(nonmodal.items())) or "(none)",
                    has_non_singleton_variation=any(v >= 2 for v in nonmodal.values()),
                    tdg09_tested=c is not None,
                    tdg09_p_chi2=c["p_chi2"] if c else "",
                    tdg09_p_calibrated=round(float(c["p_scaled"]), 5) if c else "",
                    tdg09_q_calibrated=round(float(c["q_scaled"]), 5) if c else "",
                    cfel_p=f["p"] if f else "", cfel_q=f["q"] if f else "",
                    cfel_omega_test=f["omega_test"] if f else "",
                    cfel_omega_reference=f["omega_reference"] if f else "",
                    cfel_direction=("test lower" if f and float(f["omega_test"]) < float(f["omega_reference"])
                                    else "test higher" if f else ""),
                ))
    write(OUT / "NCLDV_Motif_Testability_2026.tsv", trows)

    agree = all(r["has_non_singleton_variation"] == r["tdg09_tested"] for r in trows)
    print(f"tip counts: {dict(sizes)}")
    print(f"wrote 3 tables to {OUT}")
    print("check: tdg09 tests a motif column exactly when the contrast carries non-singleton "
          f"variation there -> {'holds for all ' + str(len(trows)) + ' cells' if agree else 'DOES NOT HOLD'}")
    return 0


def write(path: Path, rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
