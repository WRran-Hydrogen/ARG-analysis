#!/usr/bin/env python3
"""Esterase-likeness of the viral SBL domains, on the uniform 2026-12 ESMFold models.

Supersedes results/reanalysis_2026/06_structure_and_ecology/esterase_similarity_2026/
esterase_similarity_foldseek.py, which ran on whichever models an earlier stage happened to leave
in data/structures/ProteinStructure/ (420 of the 1,410 "SBL domain only" sequences, an older
domain slice, no model-confidence filter). Queries here are the 3,208 models of array job
5298285, one per main_text curated viral SBL of PF00144 / PF00905 / PF13354, all folded with
facebook/esmfold_v1 on the current <family>_viral_dom.faa slices.

What is new besides coverage:
  * pLDDT travels with every query, so each statement can be repeated on confident models only
    (mean pLDDT >= 70; 3,186 of 3,208 qualify).
  * Every architecture class is a query, not just "SBL domain only", so the classes can be
    compared with each other instead of only against the reference panel.
  * The viral "Verified hydrolytic SBL" targets are the same 153 uniform models (the old run had
    19). A query is never allowed to hit itself, and hydrolytic queries are scored against the
    reference panel only, since scoring them against their own class would be circular.
  * Group statistics are reported twice: over all sequences and over nr85 representatives only.
    The 3,208 sequences collapse to 655 mmseqs85 clusters, so the all-sequence counts are not
    655 independent observations and the representative-only numbers are the ones to quote.

Foldseek runs on hali (release 10-941cd33 in the sbl micromamba env, the version Section 1.1
records); it is not installed on the workstation. Stage 'prepare' writes the labels and the local
reference staging directory, the search runs on the cluster, 'summarise' reads aln.m8 back.

Usage: python 46_esterase_similarity_esmfold_2026.py prepare <staging_dir>
       (rsync <staging_dir>/R to the cluster, run foldseek easy-search there, bring aln.m8 back)
       python 46_esterase_similarity_esmfold_2026.py summarise
Run from the repository root.
"""
import os
import shutil
import sys

import pandas as pd
from scipy.stats import wilcoxon

ROOT = os.getcwd()
SE = os.path.join(ROOT, "results/reanalysis_2026/06_structure_and_ecology")
OLD = os.path.join(SE, "esterase_similarity_2026")
OUT = os.path.join(SE, "esterase_similarity_esmfold2026")
MANIFEST = os.path.join(ROOT, "results/reanalysis_2026/08_structures_2026/esmfold_input/esmfold_manifest.tsv")
PLDDT = os.path.join(ROOT, "results/reanalysis_2026/08_structures_2026/esmfold_plddt.tsv")
PS = os.path.join(ROOT, "data/structures/ProteinStructure")
REF = os.path.join(ROOT, "data/structures/ref_pdbs")
EST = os.path.join(REF, "esterase_refs")
CLASSES6 = ["Esterase_VIII", "R61", "DAP", "AmpC", "ClassA", "PBP"]
EXTRA = ["ClassD", "ViralHydrolytic"]
ALLC = CLASSES6 + EXTRA
PLDDT_MIN = 70.0
HYDRO = "Verified hydrolytic SBL"

EST_LABELS = {
    "1CI8": ("Esterase_VIII", "EstB family VIII esterase"),
    "1CI9": ("Esterase_VIII", "EstB family VIII esterase"),
    "4IVK": ("Esterase_VIII", "EstU1 family VIII esterase"),
    "3PTE": ("R61", "R61 DD-peptidase"),
    "1KE4": ("AmpC", "AmpC"),
    "1BTL": ("ClassA", "TEM-1 class A"),
}
REFTOP_LABELS = {"1bls": ("AmpC", "P99 AmpC"), "1bue": ("ClassA", "NMC-A class A"),
                 "1k25": ("PBP", "PBP2x")}


def bacterial_label(stem, fam, tier):
    """Unchanged from the superseded script, so the reference panel stays comparable."""
    s = stem.lower()
    if s.startswith("1cef"):
        return "R61", "R61 DD-peptidase (1cef)"
    if s.startswith("1ei5"):
        return "DAP", "D-aminopeptidase (1ei5)"
    hyd = tier == "Putative_Hydrolytic_BetaLactamase"
    if fam == "PF00144":
        return ("AmpC", "AmpC-like") if hyd else ("PBP", "PF00144 PBP-tier")
    if fam == "PF13354":
        return "ClassA", "class A" + ("" if hyd else " (PBP-tier)")
    if fam == "PF00905":
        return ("ClassD", "class D-like (PF00905 hydrolytic)") if hyd else ("PBP", "PBP transpeptidase")
    return "Other", fam


def chain_a(src, dst):
    with open(src) as fh, open(dst, "w") as out:
        for line in fh:
            if line.startswith("ATOM") and line[21] == "A":
                out.write(line)
            elif line.startswith("ENDMDL"):
                break
        out.write("END\n")


def query_table():
    mf = pd.read_csv(MANIFEST, sep="\t")
    pl = pd.read_csv(PLDDT, sep="\t")
    q = mf.merge(pl[["str_id", "mean_plddt", "median_plddt", "frac_plddt_ge70", "ptm"]],
                 on="str_id", how="left")
    q["confident"] = q.mean_plddt >= PLDDT_MIN
    # The grouping the superseded summary used, so the two runs can be read side by side.
    host = q.viral_phylum.str.contains("Nucleocyto").map({True: "NCLDV", False: "phage"})
    q["group"] = q.family.where(q.family != "PF00144", "PF00144-" + host)
    return q


def prepare(work):
    q = query_table()
    os.makedirs(OUT, exist_ok=True)
    q.to_csv(os.path.join(OUT, "query_map.tsv"), sep="\t", index=False)

    refs, rdir = [], os.path.join(work, "R")
    shutil.rmtree(rdir, ignore_errors=True)
    os.makedirs(rdir)

    cat = pd.read_csv(os.path.join(SE, "PDB_3D_Structural_Catalog_2026.tsv"), sep="\t")
    for r in cat[cat.domain_group == "Bacterial"].itertuples(index=False):
        f = next((x for x in (r.pdb_stem + ".pdb", r.pdb_stem + ".cif")
                  if os.path.exists(os.path.join(PS, x))), None)
        if f is None:
            print("missing bacterial structure", r.pdb_stem)
            continue
        cls, desc = bacterial_label(r.pdb_stem, r.sbl_family, r.functional_tier)
        tgt = "bac__" + r.pdb_stem
        shutil.copy(os.path.join(PS, f), os.path.join(rdir, tgt + os.path.splitext(f)[1]))
        refs.append((tgt, cls, desc, r.sbl_family, "a_bacterial_catalog"))

    # Viral hydrolytic targets: the new uniform models, staged on the cluster next to the queries.
    for r in q[q.architecture_class == HYDRO].itertuples(index=False):
        refs.append(("vh__" + r.str_id, "ViralHydrolytic",
                     f"viral verified hydrolytic {r.family}", r.family, "b_viral_hydrolytic"))

    for f in sorted(os.listdir(REF)):
        if f.endswith(".pdb"):
            cls, desc = REFTOP_LABELS.get(f[:4].lower(), ("Other", f))
            shutil.copy(os.path.join(REF, f), os.path.join(rdir, "ref__" + f))
            refs.append(("ref__" + f[:-4], cls, desc, "", "c_ref_pdbs"))
    for f in sorted(os.listdir(EST)):
        if f.endswith(".pdb"):
            cls, desc = EST_LABELS[f[:4].upper()]
            tgt = "est__" + f[:4] + "_A"
            chain_a(os.path.join(EST, f), os.path.join(rdir, tgt + ".pdb"))
            refs.append((tgt, cls, desc, "", "d_esterase_refs"))

    rf = pd.DataFrame(refs, columns=["target", "class", "description", "family", "ref_set"])
    rf.to_csv(os.path.join(OUT, "reference_labels.tsv"), sep="\t", index=False)
    print(f"queries: {len(q)} ({q.confident.sum()} with mean pLDDT >= {PLDDT_MIN:.0f})")
    print(f"targets: {len(rf)} ({(rf.ref_set == 'b_viral_hydrolytic').sum()} viral hydrolytic staged on the cluster)")
    print(rf.groupby(["ref_set", "class"]).size().to_string())
    print(f"\nlocal reference files in {rdir}")


def per_query(aln, by="query"):
    mx = (aln.pivot_table(index=by, columns="class", values="qtmscore", aggfunc="max")
             .reindex(columns=ALLC).add_prefix("maxqTM_"))
    b_all = aln.sort_values("qtmscore", ascending=False).drop_duplicates(by).set_index(by)
    nov = aln[aln["class"] != "ViralHydrolytic"]
    b_ref = nov.sort_values("qtmscore", ascending=False).drop_duplicates(by).set_index(by)
    out = pd.DataFrame({
        "best_target": b_all.target, "best_class": b_all["class"], "best_qTM": b_all.qtmscore,
        "best_ref_target": b_ref.target, "best_ref_class": b_ref["class"], "best_ref_qTM": b_ref.qtmscore,
    }).join(mx)
    c6 = mx[["maxqTM_" + c for c in CLASSES6]].fillna(0)
    out["best6_class"] = c6.idxmax(axis=1).str.replace("maxqTM_", "")
    return out


def group_block(d, label, p):
    p(f"== {label}: n = {len(d)}; no hit at all: {int(d.best_class.isna().sum())}")
    for c in ["best_class", "best_ref_class", "best6_class"]:
        p(f"  {c}: " + ", ".join(f"{k}={v}" for k, v in d[c].value_counts().items()))
    med = {c: d["maxqTM_" + c].fillna(0).median() for c in ALLC}
    nh = {c: int(d["maxqTM_" + c].notna().sum()) for c in ALLC}
    p("  median max-qTM (n with a hit): " + ", ".join(f"{c}={med[c]:.3f} ({nh[c]})" for c in ALLC))
    e, a = d["maxqTM_Esterase_VIII"].fillna(0), d["maxqTM_AmpC"].fillna(0)
    diff = e - a
    try:
        w = wilcoxon(e, a)
        ws = f"W={w.statistic:.1f}, p={w.pvalue:.3g}"
    except ValueError as ex:
        ws = f"n/a ({ex})"
    p(f"  Esterase_VIII vs AmpC max-qTM: median diff {diff.median():+.3f}, "
      f"Est>AmpC {int((diff > 0).sum())}/{len(d)}, paired Wilcoxon {ws}")


def summarise():
    cols = "query,target,fident,alnlen,evalue,bits,alntmscore,qtmscore,ttmscore,lddt,prob".split(",")
    # Tracked gzipped: the raw table is 109 MB, 23 MB compressed (pandas reads either).
    raw = next(f for f in (os.path.join(OUT, "aln.m8.gz"), os.path.join(OUT, "aln.m8"))
               if os.path.exists(f))
    aln = pd.read_csv(raw, sep="\t", names=cols)
    q = pd.read_csv(os.path.join(OUT, "query_map.tsv"), sep="\t")
    refs = pd.read_csv(os.path.join(OUT, "reference_labels.tsv"), sep="\t")

    aln["query"] = aln["query"].str.replace(r"\.pdb$", "", regex=True)
    aln["target"] = aln["target"].str.replace(r"\.(pdb|cif)$", "", regex=True)
    n_raw = len(aln)
    # A hydrolytic query is staged as vh__<its own str_id>: never let it match itself, and do not
    # score hydrolytic queries against their own class at all.
    aln = aln[aln.target != "vh__" + aln["query"]]
    hyd = set(q.loc[q.architecture_class == HYDRO, "str_id"])
    aln = aln[~(aln["query"].isin(hyd) & aln.target.str.startswith("vh__"))]
    aln = aln.merge(refs[["target", "class", "description"]], on="target", how="left")
    print(f"alignments: {n_raw} raw, {len(aln)} after removing self and circular hydrolytic hits")

    res = q.set_index("str_id").join(per_query(aln), how="left")
    res.index.name = "str_id"
    res.reset_index().to_csv(os.path.join(OUT, "per_sequence.tsv"), sep="\t", index=False)

    L = []
    p = L.append
    p("Esterase-likeness of the viral SBL domains (Foldseek 10-941cd33, exhaustive, e<=10)")
    p("Queries: the uniform 2026-12 ESMFold models (array job 5298285), one per main_text curated")
    p("viral SBL of PF00144 / PF00905 / PF13354. Supersedes esterase_similarity_2026/, which had")
    p("models for 420 of the 1,410 SBL-domain-only sequences on an older domain slice.")
    p(f"queries: {len(res)}; targets: {len(refs)} "
      + ", ".join(f"{k}={v}" for k, v in refs["class"].value_counts().items()))
    p("unit = sequence. Missing class hit (no alignment at e<=10) -> qTM 0 for the median/Wilcoxon.")
    p("best_class = best over all targets incl. viral hydrolytic models; best_ref_class excludes them;")
    p("best6_class = argmax over Esterase_VIII, R61, DAP, AmpC, ClassA, PBP.")
    p(f"Confident = mean pLDDT >= {PLDDT_MIN:.0f} ({int(res.confident.sum())}/{len(res)}).")
    p("nr85 = one sequence per mmseqs85 cluster; quote these, the all-sequence counts are not independent.\n")

    p("#### The SBL-domain-only groups (the question of the module)\n")
    for g in ["PF00144-NCLDV", "PF00144-phage", "PF00905", "PF13354"]:
        d0 = res[(res.architecture_class == "SBL domain only") & (res.group == g)]
        if d0.empty:
            continue
        for tag, d in (("all", d0), ("confident", d0[d0.confident]),
                       ("nr85 reps, confident", d0[d0.confident & (d0.in_viral_nr85_rep.astype(str) == "True")])):
            if len(d) == 0:
                continue
            group_block(d, f"{g} [{tag}]", p)
        p("")

    p("#### Every architecture class, confident models, nr85 representatives only\n")
    sub = res[res.confident & (res.in_viral_nr85_rep.astype(str) == "True")]
    for cls in res.architecture_class.value_counts().index:
        d = sub[sub.architecture_class == cls]
        if len(d) < 3:
            continue
        group_block(d, cls, p)
        p("")

    p("#### Mean pLDDT by architecture class")
    p(res.groupby("architecture_class").mean_plddt.agg(["size", "mean", "median", "min"]).round(2).to_string())

    txt = "\n".join(L)
    open(os.path.join(OUT, "summary.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("prepare", "summarise"):
        sys.exit(__doc__)
    if sys.argv[1] == "prepare":
        prepare(sys.argv[2])
    else:
        summarise()
