#!/usr/bin/env python3
"""
Motif 2 (SxN / YxN) state of the viral SBL proteins by fate (Path A / B1 / B2) and by Unresolved subgroup.

Motif 2 is read at the three catalytic-core HMM columns of PerSite_Domain_Selection_Metrics_2026.tsv
(motif_role Motif2_SDN_YAN_SXN: PF00144 144-146, PF00905 102-104, PF13354 103-105) from the HMM-column codon
alignments of the ASR trees (<family>.full.hmm_codon.fna, translated; one codon per Pfam match state). These are the
same coordinates as the SxxK / KTG calls of the curated catalogue (hmmalign match states).

Canonical motif 2 by family: SxN for PF13354 (class A SDN) and PF00905 (PBP SxN); YxN for PF00144 (class C YAN /
DD-peptidase YSN). The hydrolytic PF00905 proteins are class D (OXA) enzymes, whose motif 2 is SxV: SxV is their
canonical form. Reference structures aligned to the PF00144 HMM (hmmalign A2M, hali) read at the same columns:
AmpC 1KE4 YAN, R61 DD-peptidase 3PTE YSN, family VIII esterases EstB 1CI8 YSL and EstU1 4IVK YGH (Tyr kept, Asn lost;
motif 3 WGG instead of KTG / HTG). In PF00144 a non-canonical Tyr-x-non-Asn motif 2 is therefore the esterase-like
form, and the motif 3 triplet (core columns 285-287) is reported with it. States:
  SxN / YxN        Ser-x-Asn or Tyr-x-Asn at the core columns; when the core columns do not match, a match within
                   +-2 columns (the catalogue's motif window) is accepted and flagged shifted
  non_canonical    residues present at the core but neither SxN nor YxN (the triplet is recorded, e.g. HxG)
  missing          all three core columns are gaps although the alignment has residues on both sides of the motif
  partial          all three core columns are gaps and the protein is a partial ORF (tip state partial_orf C / N)
                   or its aligned domain ends before / starts after the motif (core columns not covered). A partial
                   ORF whose motif 2 is covered gets its residue state (flag partial_orf).
  not_aligned      no row in the codon alignment (not a tip of the ASR tree); only the catalogue call is reported
A state is canonical when it is the family's canonical form (SxN in PF13354 / PF00905, YxN in PF00144).

Groups: Path A (Hydrolytic SBL), B1 (Virion fusion; Envelope-binding / lytic fusion), B2 (Complete PBP) and the three
Unresolved (SBL domain only) subgroups: PF00144 domain-only, PF00905 pseudo-PBP / domain-only, PF13354 single-domain.
Units: viral nr85 representatives (the unit of the SxxK / KTG cells of Fig. 2D) and all viral sequences.

Inputs : 06_structure_and_ecology/Viral_SBL_Architecture_Classes_2026.tsv, 01_curation_and_context/
         Final_Viral_SBL_Catalog.tsv, 06_structure_and_ecology/asr_architecture/<family>_tip_states.tsv,
         05_selection_pressure/codon_alignments/<family>.full.hmm_codon.fna, 05_selection_pressure/
         PerSite_Domain_Selection_Metrics_2026.tsv
Outputs: results/reanalysis_2026/06_structure_and_ecology/Architecture_Class_Motif2_States_2026.tsv (group x family x
         unit; counts and percentages per state), Architecture_Class_Motif2_Triplets_2026.tsv (group x family x unit x
         triplet; non-canonical and canonical triplets), Architecture_Class_Motif2_PerProtein_2026.tsv,
         Architecture_Class_Motif2_Motif3_PF00144_2026.tsv (PF00144: motif 2 form x motif 3 form; nr85 reps and the
         remaining sequences as non_rep)
Run    : python scripts/local_analysis/14_architecture_motif2_states_2026.py
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results" / "reanalysis_2026"
ECO = R / "06_structure_and_ecology"
SEL = R / "05_selection_pressure"
CUR = R / "01_curation_and_context"
FAMILIES = ["PF00144", "PF00905", "PF13354"]
CANON = {"PF00144": "YxN", "PF00905": "SxN", "PF13354": "SxN"}
SHIFT = 2

CLASS5 = {"Verified hydrolytic SBL": "Hydrolytic SBL", "Virion structure": "Virion fusion",
          "Lysis / peptidoglycan hydrolysis": "Envelope-binding / lytic fusion",
          "Cell-surface binding": "Envelope-binding / lytic fusion", "Cell-wall synthesis (PBP)": "Complete PBP",
          "SBL domain only": "SBL domain only"}
PATH = {"Hydrolytic SBL": "A", "Virion fusion": "B1", "Envelope-binding / lytic fusion": "B1",
        "Complete PBP": "B2", "SBL domain only": "Unresolved"}
SUBGROUP = {"PF00144": "PF00144 domain-only", "PF00905": "PF00905 pseudo-PBP / domain-only",
            "PF13354": "PF13354 single-domain"}
STATES = ["SxN", "YxN", "SxV", "non_canonical", "missing", "partial", "not_aligned"]
CLASS_D = ("PF00905", "Hydrolytic SBL")

BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES)
         for k, c in enumerate(BASES)}


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].strip(), []
            elif line:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def translate(nt: str) -> str:
    return "".join(CODON.get(nt[i:i + 3], "-" if nt[i:i + 3] == "---" else "X") for i in range(0, len(nt), 3))


def truth(s: pd.Series) -> pd.Series:
    return s.astype(str).str.lower().isin(["true", "1"])


def motif2_state(aa: str, core: list[int], partial_orf: bool, class_d: bool) -> tuple[str, str, bool]:
    """(state, core triplet, shifted) for one translated HMM-column row; core holds 1-based HMM columns."""
    lo, hi = core[0] - 1, core[-1]
    trip = aa[lo:hi]
    res = [i for i, c in enumerate(aa) if c not in "-X"]
    if trip.strip("-X") == "":
        if partial_orf or not res or res[0] >= lo or res[-1] < hi:
            return "partial", trip, False
        return "missing", trip, False
    if re.fullmatch(r"S.N", trip):
        return "SxN", trip, False
    if re.fullmatch(r"Y.N", trip):
        return "YxN", trip, False
    if class_d and re.fullmatch(r"S.V", trip):
        return "SxV", trip, False
    win = aa[max(0, lo - SHIFT):hi + SHIFT].replace("-", "")
    for st, rx in (("SxN", r"S.N"), ("YxN", r"Y.N")):
        if re.search(rx, win):
            return st, trip, True
    return "non_canonical", trip, False


def main() -> None:
    cls = pd.read_csv(ECO / "Viral_SBL_Architecture_Classes_2026.tsv", sep="\t").drop_duplicates("uid")
    cls = cls[cls["family"].isin(FAMILIES)]
    cat = pd.read_csv(CUR / "Final_Viral_SBL_Catalog.tsv", sep="\t", low_memory=False).drop_duplicates("uid")
    v = cls.merge(cat[["uid", "in_viral_nr85_rep", "motif1_SXXK_hmm", "motif2_class", "motif3_KTG_hmm"]], on="uid", how="left")
    v["class5"] = v["architecture_class"].map(CLASS5)
    v = v[v["class5"].notna()].copy()
    v["path"] = v["class5"].map(PATH)
    v["group"] = [SUBGROUP[f] if p == "Unresolved" else p for f, p in zip(v["family"], v["path"])]
    v["rep"] = truth(v["in_viral_nr85_rep"])

    ps = pd.read_csv(SEL / "PerSite_Domain_Selection_Metrics_2026.tsv", sep="\t")
    core = {f: sorted(ps.loc[(ps["family"] == f) & (ps["motif_role"] == "Motif2_SDN_YAN_SXN")
                             & truth(ps["in_catalytic_motif_core"]), "hmm_col"].astype(int)) for f in FAMILIES}
    core3 = {f: sorted(ps.loc[(ps["family"] == f) & (ps["motif_role"] == "Motif3_KTG")
                              & truth(ps["in_catalytic_motif_core"]), "hmm_col"].astype(int)) for f in FAMILIES}
    assert all(len(c) == 3 and c[2] - c[0] == 2 for c in list(core.values()) + list(core3.values())), (core, core3)

    rows = []
    for f in FAMILIES:
        aln = read_fasta(SEL / "codon_alignments" / f"{f}.full.hmm_codon.fna")
        tips = pd.read_csv(ECO / "asr_architecture" / f"{f}_tip_states.tsv", sep="\t")
        porf = dict(zip(tips["tip"], tips["partial_orf"].fillna("").astype(str).isin(["C", "N"])))
        for r in v[v["family"] == f].itertuples(index=False):
            cd = (f, r.class5) == CLASS_D
            if r.uid in aln:
                aa = translate(aln[r.uid])
                st, trip, sh = motif2_state(aa, core[f], porf.get(r.uid, False), cd)
                m3 = aa[core3[f][0] - 1:core3[f][-1]]
            else:
                st, trip, sh, m3 = "not_aligned", "", False, ""
            rows.append({"uid": r.uid, "family": f, "class5": r.class5, "path": r.path, "group": r.group,
                         "nr85_rep": bool(r.rep), "motif2_state": st, "core_triplet": trip, "shifted": sh,
                         "canonical": st == ("SxV" if cd else CANON[f]), "partial_orf": porf.get(r.uid, False),
                         "motif3_core_triplet": m3, "catalogue_motif2_class": r.motif2_class,
                         "catalogue_motif1_SxxK": str(r.motif1_SXXK_hmm).lower() in ("true", "1"),
                         "catalogue_motif3_KTG": str(r.motif3_KTG_hmm).lower() in ("true", "1")})
    pp = pd.DataFrame(rows)
    pp.to_csv(ECO / "Architecture_Class_Motif2_PerProtein_2026.tsv", sep="\t", index=False)

    out, trips = [], []
    gorder = ["A", "B1", "B2"] + list(SUBGROUP.values())
    for unit, sub in (("nr85_rep", pp[pp["nr85_rep"]]), ("all_viral", pp)):
        for g in gorder:
            for fam in FAMILIES + ["All"]:
                s = sub[(sub["group"] == g) & ((sub["family"] == fam) if fam != "All" else True)]
                if s.empty:
                    continue
                for c5 in ([None] if g not in ("B1",) else [None] + sorted(s["class5"].unique())):
                    t = s if c5 is None else s[s["class5"] == c5]
                    n = len(t)
                    inf = t[~t["motif2_state"].isin(["partial", "not_aligned"])]
                    r = {"unit": unit, "group": g, "class5": c5 or "|".join(sorted(t["class5"].unique())),
                         "family": fam, "canonical_form": CANON.get(fam, "family-specific"), "n": n}
                    for st in STATES:
                        r[f"n_{st}"] = int((t["motif2_state"] == st).sum())
                    r["n_shifted"] = int(t["shifted"].sum())
                    r["n_partial_orf"] = int(t["partial_orf"].sum())
                    r["n_canonical"] = int(t["canonical"].sum())
                    r["n_informative"] = len(inf)
                    r["pct_canonical_of_informative"] = round(100 * inf["canonical"].mean(), 1) if len(inf) else None
                    r["pct_canonical_of_all"] = round(100 * t["canonical"].mean(), 1) if n else None
                    out.append(r)
                if fam != "All":
                    tc = s[s["motif2_state"].isin(["SxN", "YxN", "non_canonical"])].copy()
                    tc["core_triplet_pattern"] = tc["core_triplet"].str[0] + "x" + tc["core_triplet"].str[2]
                    for (st, pat), k in tc.groupby(["motif2_state", "core_triplet_pattern"]).size().items():
                        trips.append({"unit": unit, "group": g, "family": fam, "motif2_state": st,
                                      "core_triplet_pattern": pat, "n": int(k)})
    # PF00144: motif 2 form vs motif 3 core triplet, by its first residue: KxG (class C KTG), HxG (DD-peptidase HTG),
    # WxG (family VIII esterase WGG)
    q = pp[(pp["family"] == "PF00144") & pp["motif2_state"].isin(["YxN", "SxN", "non_canonical"])].copy()
    q["motif2_form"] = q["motif2_state"].where(q["motif2_state"] != "non_canonical",
                                               "Yx[non-N]").where(~((q["motif2_state"] == "non_canonical")
                                                                    & ~q["core_triplet"].str.startswith("Y")),
                                                                  "other")
    q["motif3_form"] = q["motif3_core_triplet"].map(
        lambda m: "gap" if m.strip("-") == "" else f"{m[0]}xG" if re.fullmatch(r"[KHW].G", m) else "other")
    xt = (q.groupby(["nr85_rep", "group", "motif2_form", "motif3_form"]).size().rename("n").reset_index())
    xt["unit"] = xt.pop("nr85_rep").map({True: "nr85_rep", False: "non_rep"})
    xt.to_csv(ECO / "Architecture_Class_Motif2_Motif3_PF00144_2026.tsv", sep="\t", index=False)
    print(xt[xt["unit"] == "nr85_rep"].to_string(index=False))
    res = pd.DataFrame(out)
    res.to_csv(ECO / "Architecture_Class_Motif2_States_2026.tsv", sep="\t", index=False)
    pd.DataFrame(trips).sort_values(["unit", "group", "family", "n"], ascending=[True, True, True, False]).to_csv(
        ECO / "Architecture_Class_Motif2_Triplets_2026.tsv", sep="\t", index=False)
    show = res[(res["unit"] == "nr85_rep")]
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_rows", 200):
        print(show.drop(columns=["unit"]).to_string(index=False))


if __name__ == "__main__":
    main()
