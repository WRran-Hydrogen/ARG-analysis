#!/usr/bin/env python3
"""Independent checks of the viral SBL architecture classes: catalytic-motif retention and genomic context.

The architecture classes (03_classify_sbl_architecture_2026.py) are grouped into five main-text classes on three
parallel paths, as supported by the ancestral-state reconstruction (scripts/hpc/06_asr):
  Path A   Hitchhiking          Hydrolytic SBL (near-identical to bacterial resistance enzymes, no gain inside
                                viral clades)
  Path B1  Virion co-option     Virion fusion (gained inside all-viral clades, virus-only); Envelope-binding /
                                lytic fusion (B1, mixed origin: fused in bacteria and in viral clades)
  Path B2  PBP capture          Complete PBP (captured intact, modules lost inside viral clades)
  -        Unresolved           SBL domain only (standalone SBL-like proteins, trimmed PBPs, genes cut by contig ends)
  -        Supplement           Signalling / sensor and other fusions (no coherent phylogenetic origin)
Neighbour-gene tests compare each class with the other viral SBL classes pooled (and with the SBL-domain-only
genes of the same family), never with bacteria.

Check 1, catalytic motifs: share of proteins with the SxxK (motif 1), SxN/YxN/SDN/YGN (motif 2) and KTG (motif 3)
  motifs, and all three, per class and family; viral classes are compared with the bacterial homologues of the
  same family (Fisher exact test). Unit: nr85 representatives (sensitivity: all sequences).
Check 2, genomic context: share of viral SBL genes with a virion-structure, a lysis or a replication /
  recombination gene among the five ORFs on each side; each class is compared with the SBL-domain-only genes of
  the same family and with all other genes (Fisher exact test, BH correction per check).

Outputs (results/reanalysis_2026/06_structure_and_ecology/):
  Architecture_Class_Motif_Retention_2026.tsv
  Architecture_Class_Genomic_Context_2026.tsv
  Architecture_Class_Validation_Summary_2026.txt
  Architecture_Class_Evidence_Matrix_2026.tsv  (one row per main-text class with the ancestral-state
      reconstruction counts from asr_architecture/; input of Fig. 1C)
"""

from __future__ import annotations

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
from scipy.stats import fisher_exact
import numpy as np


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, dtype=float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib as _il; _m = _il.import_module("03_classify_sbl_architecture_2026"); MODULE_MAP, classify = _m.MODULE_MAP, _m.classify  # noqa: E402

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
CUR = RES / "01_curation_and_context"
OUT = RES / "06_structure_and_ecology"
FAMILIES = ["PF00144", "PF00905", "PF13354"]

CLASS5 = {"Verified hydrolytic SBL": "Hydrolytic SBL", "Virion structure": "Virion fusion",
          "Lysis / peptidoglycan hydrolysis": "Envelope-binding / lytic fusion",
          "Cell-surface binding": "Envelope-binding / lytic fusion", "Cell-wall synthesis (PBP)": "Complete PBP",
          "SBL domain only": "SBL domain only", "Signalling / sensor": "Other fusion (supplement)",
          "Other fusion": "Other fusion (supplement)"}
PATH = {"Hydrolytic SBL": "A_Hitchhiking", "Virion fusion": "B1_Virion_cooption",
        "Envelope-binding / lytic fusion": "B1_Virion_cooption_mixed_origin", "Complete PBP": "B2_PBP_capture",
        "SBL domain only": "Unresolved", "Other fusion (supplement)": "Supplement"}
ORDER = list(PATH)

# neighbour-gene categories, matched on Pfam / eggNOG names of the five ORFs on each side
CONTEXT = {
    # (?<![a-z])tape: Tape_meas_*, not Pentapeptide repeats; (?<!secre_)tail: not Por_Secre_tail (T9SS sorting
    # domain). Pfam names of tail sheath / tube, head-tail joining, collar / connector and the terminase small subunit
    # are listed explicitly (their eggNOG wording often already contains "tail").
    "virion_structure": re.compile(r"(?<!secre_)tail|sipho|capsid|portal|baseplate|\btmp|(?<![a-z])tape|phage_tac|spike"
                                   r"|fib(er|re)|\bhead|neck|terminase|ltfc|gp37"
                                   r"|sheath|phage_tube|phage_ttp|caudo_tap|hk97|phage_t4_gp19|gp18_dom|caudo_bapla"
                                   r"|phage_coat|phage_cap_|phage_p2_gpu|phage_connect|\bcollar|phage_nu1", re.I),
    # (?<![a-z])holin: Phage_holin_*, Holin_*, GTA_holin, not Choline_bind (choline-binding repeats);
    # endolysin|\blysin: not Hemolysin / Haemolysin (HemolysinCabind) or Reprolysin (a metalloprotease);
    # phage_lysis is the Rz spanin; M23 endopeptidases and transglycosylases are counted like SLT and the amidases
    "lysis": re.compile(r"(?<![a-z])holin|lysozyme|endolysin|\blysin|amidase|glucosaminidase|peptidase_m15|muramid|\bchap\b|nlpc_p60"
                        r"|spanin|glyco_hydro_25|\bslt\b|lysm|phage_lysis|peptidase_m23|transglycosylas", re.I),
    "replication_recombination": re.compile(r"integrase|resolvase|recombinase|\brve\b|dnab|reca|helicase|primase"
                                            r"|polymerase|excisionase", re.I),
}


def motif_flags(df: pd.DataFrame) -> pd.DataFrame:
    def truth(s):
        return s.astype(str).str.lower().isin(["true", "1"])

    out = pd.DataFrame(index=df.index)
    out["motif1_SxxK"] = truth(df["motif1_SXXK_hmm"])
    out["motif2"] = df["motif2_class"].fillna("NONE").astype(str).ne("NONE")
    out["motif3_KTG"] = truth(df["motif3_KTG_hmm"])
    out["all_three"] = out[["motif1_SxxK", "motif2", "motif3_KTG"]].all(axis=1)
    out["motif2_type"] = df["motif2_class"].fillna("NONE").astype(str)
    return out


# ORF lists look like "8(hypothetical); 9(PF00149:Metallophos); 11(PF19580;TIGR03395;COG5239:...)": split only
# before "<index>(", because one ORF's annotation can itself contain ';'. NONE / NA / UNMAPPED mean no record.
ORF_SPLIT = re.compile(r";\s*(?=\d+\()")
ORF_ITEM = re.compile(r"\s*\d+\((.*)\)\s*$")


def neighbour_orfs(row) -> list[str]:
    """Annotations of all neighbour ORFs on record (hypothetical ones included)."""
    anns = []
    for col in ("upstream_5_orfs", "downstream_5_orfs"):
        val = row.get(col)
        if not isinstance(val, str):
            continue
        for item in ORF_SPLIT.split(val):
            m = ORF_ITEM.match(item)
            if m:
                anns.append(m.group(1).strip())
    return anns


def neighbours(row) -> list[str]:
    """Annotated neighbour ORFs (hypothetical ones dropped), for the category tests."""
    return [a for a in neighbour_orfs(row) if a and a not in ("hypothetical", "NONE", "NA")]


def fisher(a, n1, b, n2):
    if n1 == 0 or n2 == 0:
        return float("nan"), float("nan")
    odds, p = fisher_exact([[a, n1 - a], [b, n2 - b]])
    return odds, p


def motif_table(vir: pd.DataFrame, bac: pd.DataFrame) -> pd.DataFrame:
    rows = []
    cols = ["motif1_SxxK", "motif2", "motif3_KTG", "all_three"]
    for unit, v, b in (("nr85_rep", vir[vir["rep"]], bac[bac["rep"]]), ("all_sequences", vir, bac)):
        for fam in FAMILIES:
            bf = b[b["family"] == fam]
            for dom, d in (("Viral", v[v["family"] == fam]), ("Bacterial", bf)):
                for cls in ORDER:
                    sub = d[d["class5"] == cls]
                    if not len(sub):
                        continue
                    r = {"unit": unit, "family": fam, "domain": dom, "class5": cls, "path": PATH[cls], "n": len(sub)}
                    for c in cols:
                        r[f"pct_{c}"] = round(100 * sub[c].mean(), 1)
                    r["top_motif2_type"] = sub["motif2_type"].value_counts().idxmax()
                    if dom == "Viral":
                        odds, p = fisher(int(sub["all_three"].sum()), len(sub), int(bf["all_three"].sum()), len(bf))
                        r["bacterial_family_pct_all_three"] = round(100 * bf["all_three"].mean(), 1)
                        r["OR_all_three_vs_bacterial_family"] = round(odds, 3) if odds == odds else ""
                        r["fisher_p_vs_bacterial_family"] = p
                    rows.append(r)
    df = pd.DataFrame(rows)
    m = df["fisher_p_vs_bacterial_family"].notna()
    df.loc[m, "BH_q"] = bh(df.loc[m, "fisher_p_vs_bacterial_family"])
    return df


def context_table(vir: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for unit, v in (("nr85_rep", vir[vir["rep"] & vir["has_context"]]), ("all_sequences", vir[vir["has_context"]])):
        for fam in FAMILIES + ["All_main"]:
            d = v if fam == "All_main" else v[v["family"] == fam]
            ref = d[d["class5"] == "SBL domain only"]
            for cls in ORDER:
                sub = d[d["class5"] == cls]
                if not len(sub):
                    continue
                rest = d[d["class5"] != cls]
                for cat in CONTEXT:
                    a = int(sub[cat].sum())
                    r = {"unit": unit, "family": fam, "class5": cls, "path": PATH[cls], "context": cat,
                         "n_with_context": len(sub), "n_with_neighbour": a, "pct": round(100 * a / len(sub), 1)}
                    odds, p = fisher(a, len(sub), int(rest[cat].sum()), len(rest))
                    r.update({"pct_rest": round(100 * rest[cat].mean(), 1) if len(rest) else "",
                              "OR_vs_rest": round(odds, 3) if odds == odds else "", "fisher_p_vs_rest": p})
                    if cls != "SBL domain only":
                        odds, p = fisher(a, len(sub), int(ref[cat].sum()), len(ref))
                        r.update({"pct_SBL_domain_only": round(100 * ref[cat].mean(), 1) if len(ref) else "",
                                  "OR_vs_SBL_domain_only": round(odds, 3) if odds == odds else "",
                                  "fisher_p_vs_SBL_domain_only": p})
                    rows.append(r)
    df = pd.DataFrame(rows)
    for pcol, qcol in (("fisher_p_vs_rest", "BH_q_vs_rest"), ("fisher_p_vs_SBL_domain_only", "BH_q_vs_SBL_domain_only")):
        m = df[pcol].notna()
        df.loc[m, qcol] = bh(df.loc[m, pcol])
    return df


ASR_DIR = OUT / "asr_architecture"
ASR_STATE = {"Hydrolytic SBL": "Hydrolytic", "Virion fusion": "Virion_fusion",
             "Envelope-binding / lytic fusion": "Surface_lysis_fusion", "Complete PBP": "Complete_PBP",
             "SBL domain only": "SBL_only"}
KTG_FAMILIES = ["PF00905", "PF13354"]  # the KTG motif model does not fit the family VIII esterases of PF00144


def evidence_table(vir: pd.DataFrame, bac: pd.DataFrame, ct: pd.DataFrame) -> pd.DataFrame:
    """One row per main-text class: ASR, viral specificity, active site and genomic context (figure input)."""
    tr = pd.concat([pd.read_csv(ASR_DIR / f"{f}_transitions.tsv", sep="\t").assign(family=f) for f in FAMILIES])
    tr = tr[tr["run"] == "primary"]
    tips = pd.concat([pd.read_csv(ASR_DIR / f"{f}_tip_states.tsv", sep="\t") for f in FAMILIES])
    if "asr_exclude" in tips.columns:  # partial-ORF SBL_only tips are missing data in the ASR
        tips = tips[~tips["asr_exclude"].astype(str).isin(["True", "TRUE", "1"])]
    v85, b85 = vir[vir["rep"]], bac[bac["rep"]]
    ctx = ct[(ct["unit"] == "nr85_rep") & (ct["family"] == "All_main")].set_index(["class5", "context"])
    rows = []
    for cls, st in ASR_STATE.items():
        g, lo = tr[tr["to"] == st], tr[tr["from"] == st]
        vs, bs = v85[v85["class5"] == cls], b85[b85["class5"] == cls]
        vk = vs[vs["family"].isin(KTG_FAMILIES)]
        bk = b85[b85["family"].isin(KTG_FAMILIES)]
        r = {"class5": cls, "path": PATH[cls], "n_viral_sequences": int((vir["class5"] == cls).sum()),
             "n_viral_nr85": len(vs),
             "asr_gains": round(g["mean"].sum(), 1), "asr_gains_within_viral_clades": round(g["mean_within_viral_clades"].sum(), 1),
             "asr_share_gains_within_viral_clades": round(g["mean_within_viral_clades"].sum() / max(1e-9, g["mean"].sum()), 2),
             "asr_losses": round(lo["mean"].sum(), 1),
             "asr_losses_within_viral_clades": round(lo["mean_within_viral_clades"].sum(), 1),
             "tips_viral": int(((tips["state"] == st) & (tips["domain"] == "Viral")).sum()),
             "tips_bacterial": int(((tips["state"] == st) & (tips["domain"] == "Bacterial")).sum()),
             "pct_SxxK_viral": round(100 * vs["motif1_SxxK"].mean(), 1),
             "pct_SxxK_bacterial_same_class": round(100 * bs["motif1_SxxK"].mean(), 1) if len(bs) else "",
             "n_KTG_informative_viral": len(vk),
             "pct_KTG_viral": round(100 * vk["motif3_KTG"].mean(), 1) if len(vk) else "",
             "pct_KTG_bacterial_same_families": round(100 * bk["motif3_KTG"].mean(), 1)}
        for c in ("virion_structure", "lysis"):
            x = ctx.loc[(cls, c)]
            r.update({f"pct_{c}_neighbour": x["pct"], f"pct_{c}_neighbour_rest": x["pct_rest"],
                      f"OR_{c}_neighbour": x["OR_vs_rest"], f"BH_q_{c}_neighbour": x["BH_q_vs_rest"]})
        rows.append(r)
    return pd.DataFrame(rows)


def main() -> None:
    modules = dict(pd.read_csv(MODULE_MAP, sep="\t")[["acc", "module"]].itertuples(index=False))

    cls = pd.read_csv(OUT / "Viral_SBL_Architecture_Classes_2026.tsv", sep="\t")
    cls = cls[cls["family"].isin(FAMILIES)].drop_duplicates("uid")
    cat = pd.read_csv(CUR / "Final_Viral_SBL_Catalog.tsv", sep="\t", low_memory=False).drop_duplicates("uid")
    nb = pd.read_csv(CUR / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv", sep="\t", low_memory=False,
                     usecols=["uid", "upstream_5_orfs", "downstream_5_orfs"]).drop_duplicates("uid")
    vir = cls.merge(cat[["uid", "in_viral_nr85_rep", "motif1_SXXK_hmm", "motif2_class", "motif3_KTG_hmm"]],
                    on="uid", how="left").merge(nb, on="uid", how="left")
    vir["class5"] = vir["architecture_class"].map(CLASS5)
    vir["rep"] = vir["in_viral_nr85_rep"].astype(str).str.lower().isin(["true", "1"])
    vir = pd.concat([vir, motif_flags(vir)], axis=1)
    names = vir.apply(neighbours, axis=1)
    # a locus whose neighbours are all hypothetical still has context (it has no category gene): counting only loci
    # with an annotated neighbour would drop it from the denominator and inflate the percentages
    vir["has_context"] = vir.apply(neighbour_orfs, axis=1).str.len() > 0
    for c, rx in CONTEXT.items():
        vir[c] = names.apply(lambda ns, rx=rx: any(rx.search(n) for n in ns))

    bac = pd.read_csv(CUR / "Final_Bacterial_TripleSource_Catalog.tsv", sep="\t", low_memory=False).drop_duplicates("uid")
    bac = bac[bac["winning_acc"].isin(FAMILIES)].copy()
    bac["family"] = bac["winning_acc"]
    bac["class5"] = [CLASS5[classify(f, str(a) if isinstance(a, str) else "", str(e) if isinstance(e, str) else "", modules)[0]]
                     for f, a, e in zip(bac["family"], bac.get("domain_architecture", ""), bac["enzymatic_validation_class"])]
    bac["rep"] = bac["in_nr85_rep"].astype(str).str.lower().isin(["true", "1"])
    bac = pd.concat([bac, motif_flags(bac)], axis=1)

    mt = motif_table(vir, bac)
    ct = context_table(vir)
    mt.to_csv(OUT / "Architecture_Class_Motif_Retention_2026.tsv", sep="\t", index=False)
    ct.to_csv(OUT / "Architecture_Class_Genomic_Context_2026.tsv", sep="\t", index=False)
    ev = evidence_table(vir, bac, ct)
    ev.to_csv(OUT / "Architecture_Class_Evidence_Matrix_2026.tsv", sep="\t", index=False)
    print(ev.T.to_string())

    lines = ["Architecture class validation: catalytic motifs and genomic context (viral SBLs, three main families)",
             "", "Class sizes (all sequences / nr85 representatives):"]
    for c in ORDER:
        s = vir[vir["class5"] == c]
        lines.append(f"  {c:34s} {PATH[c]:32s} {len(s):5d} / {int(s['rep'].sum()):5d}")
    lines += ["", "Check 1: all three catalytic motifs retained (nr85; viral vs bacterial same family):"]
    m = mt[(mt["unit"] == "nr85_rep") & (mt["domain"] == "Viral")]
    for _, r in m.iterrows():
        lines.append(f"  {r['family']} {r['class5']:34s} n={r['n']:4d}  SxxK {r['pct_motif1_SxxK']:5.1f}%  motif2 "
                     f"{r['pct_motif2']:5.1f}%  KTG {r['pct_motif3_KTG']:5.1f}%  all {r['pct_all_three']:5.1f}%  "
                     f"(bacterial {r['bacterial_family_pct_all_three']:5.1f}%, q={r['BH_q']:.2g})")
    lines += ["", "Check 2: neighbour genes within five ORFs (nr85, all three families pooled; vs all other classes):"]
    c2 = ct[(ct["unit"] == "nr85_rep") & (ct["family"] == "All_main")]
    for _, r in c2.iterrows():
        lines.append(f"  {r['class5']:34s} {r['context']:26s} {r['pct']:5.1f}% of {r['n_with_context']:4d} "
                     f"(rest {r['pct_rest']}%, OR {r['OR_vs_rest']}, q={r['BH_q_vs_rest']:.2g})")
    lines += ["", "Check 2 within family (nr85; class vs SBL domain only of the same family):"]
    c3 = ct[(ct["unit"] == "nr85_rep") & (ct["family"] != "All_main") & ct["fisher_p_vs_SBL_domain_only"].notna()]
    for _, r in c3.iterrows():
        lines.append(f"  {r['family']} {r['class5']:34s} {r['context']:26s} {r['pct']:5.1f}% vs "
                     f"{r['pct_SBL_domain_only']}% (n={r['n_with_context']}, q={r['BH_q_vs_SBL_domain_only']:.2g})")
    (OUT / "Architecture_Class_Validation_Summary_2026.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
