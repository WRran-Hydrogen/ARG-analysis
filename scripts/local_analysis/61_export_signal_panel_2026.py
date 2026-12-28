#!/usr/bin/env python3
"""Export signals of the viral SBL proteins as a main-text panel, with an orthogonal context check.

Section 4.7 item 2 predicted the subcellular fate of 1,512 viral SBL proteins (DeepTMHMM 1.0 +
PEFT-SP, cross-checked on 780 of them against the SignalP 6.0 web server) but drew only draft
figures. This script turns that consensus into panel data, and adds the check the module itself
asks for.

Three blocks:

A  Export signal by usage class. `export_signal` is the broad call -- any N-terminal targeting
   signal: Lipoprotein, Secreted_SPI, Signal_anchor or Membrane_TM. `cleaved_sp` is the narrow
   call: Lipoprotein or Secreted_SPI, i.e. a cleaved signal peptide. Unresolved rows are kept in
   the denominator and reported. Every class is tested against the pooled other classes
   (two-sided Fisher, BH over the classes of one unit), at the nr85-representative level first,
   because the 3,208 main-text sequences fall in only 655 mmseqs85 clusters.

B  What the 655 lineages are. One row per mmseqs85 cluster of the main-text cohort, with the
   cluster's architecture class and ESMFold/Foldseek fold call (Section 4.8), so that the
   "how many of these are actually beta-lactamases" question is answered on lineages rather than
   on clonally inflated sequence counts.

C  The circularity check. The architecture class comes from Pfam co-domains of the protein and the
   export signal from predictors reading the same protein, so neither is independent of the
   sequence. The neighbour genes on the contig are: they are annotations of *other* ORFs. Using
   the neighbour-gene categories of 04_validate_architecture_classes_2026.py unchanged, block C
   asks (i) whether context alone separates the classes in the same direction, and (ii) whether
   the export-signal call still covaries with context *inside* the `SBL domain only` class, where
   the co-domain channel is silent by definition -- the test that decides whether the functional
   split is real or an artefact of one annotation pass.

Inputs : results/reanalysis_2026/06_structure_and_ecology/localisation_2026/consensus/Localisation_Consensus_2026.tsv
         results/reanalysis_2026/06_structure_and_ecology/functional_hypothesis_2026/Viral_SBL_Functional_Hypotheses_2026.tsv
         results/reanalysis_2026/01_curation_and_context/{Final_Viral_SBL_Catalog.tsv,Phase2_Viral_Genomic_Neighborhoods_Full.tsv}
         results/reanalysis_2026/09_revision_panels_2026/carrier_strata/Viral_Carrier_Strata_2026.tsv
Outputs: results/reanalysis_2026/09_revision_panels_2026/export_signal/
           Export_Signal_By_Class_2026.tsv
           Export_Signal_Per_Sequence_2026.tsv
           Export_Signal_Cluster_Decomposition_2026.tsv
           Export_Signal_Context_Orthogonal_2026.tsv
           Export_Signal_Summary_2026.txt
Run    : .pixi/envs/default/bin/python scripts/local_analysis/61_export_signal_panel_2026.py
"""
from __future__ import annotations

import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, fisher_exact

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "scripts/local_analysis"))
val = importlib.import_module("04_validate_architecture_classes_2026")  # CONTEXT regexes + ORF parser

CUR = BASE / "results/reanalysis_2026/01_curation_and_context"
ECO = BASE / "results/reanalysis_2026/06_structure_and_ecology"
REV = BASE / "results/reanalysis_2026/09_revision_panels_2026"
OUT = REV / "export_signal"

EXPORT = ("Lipoprotein", "Secreted_SPI", "Signal_anchor", "Membrane_TM")
CLEAVED = ("Lipoprotein", "Secreted_SPI")
LOC_ORDER = ["Lipoprotein", "Secreted_SPI", "Signal_anchor", "Membrane_TM",
             "Cytoplasmic_globular", "Unresolved"]

# main-text five classes, in the display order and with the display names of Section 4.6 item 2
CLASS5 = {
    "Verified hydrolytic SBL": "Predicted beta-lactamase",
    "Virion structure": "Tail-protein fusion",
    "Cell-surface binding": "SLH/lysin-domain fusion",
    "Lysis / peptidoglycan hydrolysis": "SLH/lysin-domain fusion",
    "Cell-wall synthesis (PBP)": "Multidomain PBP",
    "SBL domain only": "Single-domain SBL",
}
DISPLAY_ORDER = ["Predicted beta-lactamase", "Tail-protein fusion", "SLH/lysin-domain fusion",
                 "Multidomain PBP", "Single-domain SBL", "Other / sensor (supplement)"]


def bh(p: pd.Series) -> pd.Series:
    p = pd.Series(p, dtype=float)
    ok = p.notna()
    q = pd.Series(np.nan, index=p.index)
    if ok.sum():
        v = p[ok].sort_values()
        n = len(v)
        adj = (v.values * n / np.arange(1, n + 1))
        adj = np.minimum.accumulate(adj[::-1])[::-1]
        q.loc[v.index] = np.minimum(adj, 1.0)
    return q


def fisher_vs_rest(a: int, n_a: int, b: int, n_b: int) -> tuple[float, float]:
    if n_a == 0 or n_b == 0:
        return float("nan"), float("nan")
    orr, p = fisher_exact([[a, n_a - a], [b, n_b - b]])
    return orr, p


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    loc = pd.read_csv(ECO / "localisation_2026/consensus/Localisation_Consensus_2026.tsv",
                      sep="\t", low_memory=False)
    fh = pd.read_csv(ECO / "functional_hypothesis_2026/Viral_SBL_Functional_Hypotheses_2026.tsv",
                     sep="\t", low_memory=False)
    strata = pd.read_csv(REV / "carrier_strata/Viral_Carrier_Strata_2026.tsv", sep="\t", low_memory=False)
    p2 = pd.read_csv(CUR / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv", sep="\t", low_memory=False,
                     usecols=["uid", "upstream_5_orfs", "downstream_5_orfs"])

    # ---- A: per-sequence table -------------------------------------------------------------
    d = loc.copy()
    d["class_display"] = d["architecture_class"].map(CLASS5).fillna("Other / sensor (supplement)")
    d["export_signal"] = d["consensus_localisation"].isin(EXPORT)
    d["cleaved_sp"] = d["consensus_localisation"].isin(CLEAVED)
    d["resolved"] = d["consensus_localisation"].ne("Unresolved")

    keep = ["uid", "main_text", "in_viral_nr85_rep", "mmseqs85_cluster_id", "viral_cluster_size",
            "viral_qc_pass", "carrier_observation", "carrier_lineage", "viral_phylum"]
    d = d.merge(strata[keep], on="uid", how="left", suffixes=("", "_strata"))
    d = d.merge(fh[["uid", "fold_call", "fold_call_clear", "catalytic_state", "catalytic_competent",
                    "functional_hypothesis", "resistance_evidence"]], on="uid", how="left")
    d = d.merge(p2, on="uid", how="left")

    ctx = {}
    for name, rx in val.CONTEXT.items():
        ctx[f"ctx_{name}"] = [any(rx.search(a) for a in val.neighbours(r)) if isinstance(r.get("upstream_5_orfs"), str)
                              or isinstance(r.get("downstream_5_orfs"), str) else np.nan
                              for _, r in d.iterrows()]
    for k, v in ctx.items():
        d[k] = v
    d["has_context"] = d[["upstream_5_orfs", "downstream_5_orfs"]].notna().any(axis=1)
    d["n_annotated_neighbours"] = [len(val.neighbours(r)) for _, r in d.iterrows()]

    d["is_rep"] = d["in_viral_nr85_rep"].astype(str).str.lower().isin(["true", "1"])
    d["qc_pass"] = d["viral_qc_pass"].astype(str).str.lower().isin(["true", "1"])
    d["main_text"] = d["main_text"].astype(str).str.lower().eq("true")

    d.to_csv(OUT / "Export_Signal_Per_Sequence_2026.tsv", sep="\t", index=False)

    rows = []
    for unit, sub in (("nr85_rep", d[d["is_rep"] & d["main_text"]]),
                      ("all_localisation_cohort", d[d["main_text"]])):
        for cls in DISPLAY_ORDER:
            s = sub[sub["class_display"] == cls]
            rest = sub[sub["class_display"] != cls]
            if not len(s):
                continue
            r = {"unit": unit, "class_display": cls, "n": len(s),
                 "n_qc_pass": int(s["qc_pass"].sum())}
            for lc in LOC_ORDER:
                r[f"n_{lc}"] = int((s["consensus_localisation"] == lc).sum())
            r["n_export_signal"] = int(s["export_signal"].sum())
            r["pct_export_signal"] = round(100 * s["export_signal"].mean(), 1)
            r["n_cleaved_sp"] = int(s["cleaved_sp"].sum())
            r["pct_cleaved_sp"] = round(100 * s["cleaved_sp"].mean(), 1)
            r["pct_export_signal_rest"] = round(100 * rest["export_signal"].mean(), 1) if len(rest) else np.nan
            orr, p = fisher_vs_rest(int(s["export_signal"].sum()), len(s),
                                    int(rest["export_signal"].sum()), len(rest))
            r["OR_export_vs_rest"] = round(orr, 3) if orr == orr else ""
            r["fisher_p_export_vs_rest"] = p
            orr2, p2v = fisher_vs_rest(int(s["cleaved_sp"].sum()), len(s),
                                       int(rest["cleaved_sp"].sum()), len(rest))
            r["OR_cleaved_vs_rest"] = round(orr2, 3) if orr2 == orr2 else ""
            r["fisher_p_cleaved_vs_rest"] = p2v
            rows.append(r)
    by_class = pd.DataFrame(rows)
    for unit in by_class["unit"].unique():
        m = by_class["unit"] == unit
        by_class.loc[m, "q_BH_export"] = bh(by_class.loc[m, "fisher_p_export_vs_rest"]).values
        by_class.loc[m, "q_BH_cleaved"] = bh(by_class.loc[m, "fisher_p_cleaved_vs_rest"]).values
    by_class.to_csv(OUT / "Export_Signal_By_Class_2026.tsv", sep="\t", index=False)

    # ---- B: the 655 lineages --------------------------------------------------------------
    mt = fh.copy()
    mt["is_rep"] = mt["in_viral_nr85_rep"].astype(str).str.lower().isin(["true", "1"])
    mt["class_display"] = mt["architecture_class"].map(CLASS5).fillna("Other / sensor (supplement)")
    loc_small = d[["uid", "consensus_localisation", "export_signal", "cleaved_sp"]]
    mt = mt.merge(loc_small, on="uid", how="left", suffixes=("", "_loc"))

    def cluster_call(g: pd.DataFrame, col: str):
        rep = g[g["is_rep"]]
        if len(rep) and rep[col].notna().any():
            return rep[col].dropna().iloc[0]
        return g[col].mode().iloc[0] if g[col].notna().any() else np.nan

    recs = []
    for cid, g in mt.groupby("mmseqs85_cluster_id"):
        recs.append({
            "mmseqs85_cluster_id": cid, "family": g["family"].iloc[0], "n_sequences": len(g),
            "has_representative": bool(g["is_rep"].any()),
            "architecture_class": cluster_call(g, "architecture_class"),
            "class_display": cluster_call(g, "class_display"),
            "fold_call": cluster_call(g, "fold_call"),
            "catalytic_state": cluster_call(g, "catalytic_state"),
            "functional_hypothesis": cluster_call(g, "functional_hypothesis"),
            "resistance_evidence": cluster_call(g, "resistance_evidence"),
            "consensus_localisation": cluster_call(g, "consensus_localisation"),
            "viral_phylum": g["viral_phylum"].mode().iloc[0] if g["viral_phylum"].notna().any() else "",
        })
    clus = pd.DataFrame(recs)
    clus["lactamase_fold"] = clus["fold_call"].isin(["Class_A_lactamase_fold", "Class_C_lactamase_fold"])
    clus["export_signal"] = clus["consensus_localisation"].isin(EXPORT)
    clus.to_csv(OUT / "Export_Signal_Cluster_Decomposition_2026.tsv", sep="\t", index=False)

    # ---- C: orthogonal genomic-context check ------------------------------------------------
    orth = []
    ctx_cols = [f"ctx_{k}" for k in val.CONTEXT]
    for unit, sub in (("nr85_rep", d[d["is_rep"] & d["main_text"] & d["has_context"]]),
                      ("all_localisation_cohort", d[d["main_text"] & d["has_context"]])):
        for cls in DISPLAY_ORDER:
            s = sub[sub["class_display"] == cls]
            rest = sub[sub["class_display"] != cls]
            if not len(s):
                continue
            for c in ctx_cols:
                a, b = int(s[c].sum()), int(rest[c].sum())
                orr, p = fisher_vs_rest(a, len(s), b, len(rest))
                orth.append({"block": "C1_context_separates_classes", "unit": unit, "class_display": cls,
                             "channel": c.replace("ctx_", ""), "n": len(s), "n_with": a,
                             "pct": round(100 * a / len(s), 1),
                             "pct_rest": round(100 * b / max(len(rest), 1), 1),
                             "OR": round(orr, 3) if orr == orr else "", "p_value": p})
    # C2: does the sequence-derived export call covary with context, within and across classes?
    for unit, sub in (("nr85_rep", d[d["is_rep"] & d["main_text"] & d["has_context"]]),
                      ("all_localisation_cohort", d[d["main_text"] & d["has_context"]])):
        for scope, s in [("all_classes", sub)] + [(cls, sub[sub["class_display"] == cls]) for cls in DISPLAY_ORDER]:
            if len(s) < 10:
                continue
            for c in ctx_cols:
                e = s["export_signal"]
                a = int((e & s[c]).sum()); b = int((e & ~s[c].astype(bool)).sum())
                cc = int((~e & s[c]).sum()); dd = int((~e & ~s[c].astype(bool)).sum())
                if min(a + b, cc + dd) == 0:
                    continue
                orr, p = fisher_exact([[a, b], [cc, dd]])
                orth.append({"block": "C2_export_vs_context", "unit": unit, "class_display": scope,
                             "channel": c.replace("ctx_", ""), "n": len(s),
                             "n_export_signal": a + b, "n_no_export_signal": cc + dd,
                             "pct_context_given_export": round(100 * a / max(a + b, 1), 1),
                             "pct_context_given_no_export": round(100 * cc / max(cc + dd, 1), 1),
                             "OR": round(orr, 3) if orr == orr else "", "p_value": p})
    # C3: the same 2x2, stratified by usage class (Cochran-Mantel-Haenszel), so that the association
    # cannot be produced by the class composition alone.
    for unit, sub in (("nr85_rep", d[d["is_rep"] & d["main_text"] & d["has_context"]]),
                      ("all_localisation_cohort", d[d["main_text"] & d["has_context"]])):
        for c in ctx_cols:
            num = den = 0.0
            tabs = []
            for cls in DISPLAY_ORDER:
                s2 = sub[sub["class_display"] == cls]
                if len(s2) < 5:
                    continue
                e = s2["export_signal"].astype(bool); g = s2[c].astype(bool)
                a = int((e & g).sum()); b = int((e & ~g).sum())
                cc = int((~e & g).sum()); dd = int((~e & ~g).sum())
                n = a + b + cc + dd
                if n == 0:
                    continue
                tabs.append((a, b, cc, dd, n))
                num += a * dd / n
                den += b * cc / n
            if den > 0 and tabs:
                A = sum(t[0] for t in tabs); B = sum(t[1] for t in tabs)
                C = sum(t[2] for t in tabs); D = sum(t[3] for t in tabs)
                # CMH chi-square with continuity correction
                num_s = sum(t[0] for t in tabs) - sum((t[0] + t[1]) * (t[0] + t[2]) / t[4] for t in tabs)
                var_s = sum(((t[0] + t[1]) * (t[2] + t[3]) * (t[0] + t[2]) * (t[1] + t[3]))
                            / (t[4] ** 2 * (t[4] - 1)) for t in tabs if t[4] > 1)
                chi2v = (abs(num_s) - 0.5) ** 2 / var_s if var_s > 0 else float("nan")
                pv = float(chi2.sf(chi2v, 1)) if chi2v == chi2v else float("nan")
                orth.append({"block": "C3_export_vs_context_CMH", "unit": unit,
                             "class_display": f"stratified over {len(tabs)} classes",
                             "channel": c.replace("ctx_", ""), "n": int(sum(t[4] for t in tabs)),
                             "n_export_signal": A + B, "n_no_export_signal": C + D,
                             "pct_context_given_export": round(100 * A / max(A + B, 1), 1),
                             "pct_context_given_no_export": round(100 * C / max(C + D, 1), 1),
                             "OR": round(num / den, 3), "p_value": pv})
    orth = pd.DataFrame(orth)
    for blk in orth["block"].unique():
        for unit in orth["unit"].unique():
            m = (orth["block"] == blk) & (orth["unit"] == unit)
            orth.loc[m, "q_BH"] = bh(orth.loc[m, "p_value"]).values
    orth.to_csv(OUT / "Export_Signal_Context_Orthogonal_2026.tsv", sep="\t", index=False)

    # ---- summary ---------------------------------------------------------------------------
    L = []
    w = L.append
    w("Export signals of the viral SBL proteins")
    w(f"localisation cohort: {len(loc)} proteins; main-text rows here: {int(d['main_text'].sum())}; "
      f"nr85 representatives: {int((d['is_rep'] & d['main_text']).sum())}")
    w("")
    w("A. Export signal by usage class (nr85 representatives; export = Lipoprotein, Secreted_SPI,")
    w("   Signal_anchor or Membrane_TM; cleaved = Lipoprotein or Secreted_SPI)")
    show = ["class_display", "n", "n_Lipoprotein", "n_Secreted_SPI", "n_Signal_anchor", "n_Membrane_TM",
            "n_Cytoplasmic_globular", "n_Unresolved", "pct_export_signal", "pct_cleaved_sp",
            "OR_export_vs_rest", "fisher_p_export_vs_rest", "q_BH_export"]
    w(by_class[by_class["unit"] == "nr85_rep"][show].to_string(index=False))
    w("")
    w(f"B. The {len(clus)} mmseqs85 lineages of the main-text cohort")
    w(f"   lineages with a nr85 representative row: {int(clus['has_representative'].sum())}")
    w("   usage class:")
    for k, v in clus["class_display"].value_counts().items():
        w(f"     {k:32s} {v:4d}  {100*v/len(clus):5.1f}%   ({int(clus.loc[clus['class_display']==k,'n_sequences'].sum())} sequences)")
    w("   fold call (ESMFold + Foldseek, Section 4.8):")
    for k, v in clus["fold_call"].value_counts(dropna=False).items():
        w(f"     {str(k):32s} {v:4d}  {100*v/len(clus):5.1f}%")
    nl = int(clus["lactamase_fold"].sum())
    fh2 = fh.assign(lact=fh["fold_call"].isin(["Class_A_lactamase_fold", "Class_C_lactamase_fold"]))
    g2 = fh2.groupby("mmseqs85_cluster_id")["lact"]
    w(f"   class A or class C lactamase fold, by cluster call rule:")
    w(f"     representative row (the rule to quote): {nl} / {len(clus)} = {100*nl/len(clus):.1f}%")
    w(f"     any sequence in the cluster:            {int(g2.any().sum())} / {g2.ngroups} = {100*g2.any().mean():.1f}%")
    w(f"     majority of the cluster:                {int((g2.mean() > 0.5).sum())} / {g2.ngroups}")
    w(f"     sequence level:                         {int(fh2['lact'].sum())} / {len(fh2)} = {100*fh2['lact'].mean():.1f}%")
    w("   direct resistance evidence:")
    for k, v in clus["resistance_evidence"].value_counts(dropna=False).items():
        w(f"     {str(k):32s} {v:4d}  {100*v/len(clus):5.1f}%")
    w("")
    w("C. Orthogonal check on the neighbour genes (annotations of other ORFs on the contig)")
    w("C1, does context alone separate the classes (nr85 representatives):")
    c1 = orth[(orth["block"] == "C1_context_separates_classes") & (orth["unit"] == "nr85_rep")]
    w(c1[["class_display", "channel", "n", "n_with", "pct", "pct_rest", "OR", "p_value", "q_BH"]].to_string(index=False))
    w("")
    w("C2, does the export-signal call covary with context (export signal present vs absent):")
    c2 = orth[(orth["block"].isin(["C2_export_vs_context", "C3_export_vs_context_CMH"]))
              & (orth["unit"] == "nr85_rep")]
    w(c2[["block", "class_display", "channel", "n", "n_export_signal", "n_no_export_signal",
          "pct_context_given_export", "pct_context_given_no_export", "OR", "p_value", "q_BH"]].to_string(index=False))
    txt = "\n".join(L)
    (OUT / "Export_Signal_Summary_2026.txt").write_text(txt + "\n", encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    sys.exit(main())
