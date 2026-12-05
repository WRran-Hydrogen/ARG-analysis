#!/usr/bin/env python3
"""Esterase-likeness of viral "SBL domain only" SBL domains (Foldseek, structure vs structure).

Queries : ESMFold domain models (data/structures/ProteinStructure/) for main_text rows of
          Viral_SBL_Architecture_Classes_2026.tsv with architecture_class == "SBL domain only"
          and family in {PF00144, PF00905, PF13354}.
Targets : (a) Bacterial rows of PDB_3D_Structural_Catalog_2026.tsv, labelled by family/tier
          (b) viral "Verified hydrolytic SBL" models (main_text rows, same file mapping)
          (c) data/structures/ref_pdbs/*.pdb
          (d) data/structures/ref_pdbs/esterase_refs/*.pdb, chain A only
Search  : foldseek easy-search --exhaustive-search 1 -e 10 (release 10-941cd33)

Usage   : python esterase_similarity_foldseek.py prepare <workdir>
          (run foldseek easy-search <workdir>/Q <workdir>/R aln.m8 tmp ...)
          python esterase_similarity_foldseek.py summarise <workdir>
Run from the repository root.
"""
import os
import re
import sys
import shutil

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = os.getcwd()
SE = os.path.join(ROOT, "results/reanalysis_2026/06_structure_and_ecology")
OUT = os.path.join(SE, "esterase_similarity_2026")
PS = os.path.join(ROOT, "data/structures/ProteinStructure")
REF = os.path.join(ROOT, "data/structures/ref_pdbs")
EST = os.path.join(REF, "esterase_refs")
FAMS = {"PF00144", "PF00905", "PF13354"}
CLASSES6 = ["Esterase_VIII", "R61", "DAP", "AmpC", "ClassA", "PBP"]
EXTRA = ["ClassD", "ViralHydrolytic"]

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


def key(uid):
    return re.sub(r"[^A-Za-z0-9|]", "_", uid).replace("|", "__") + "_"


def struct_files():
    out = []
    for f in os.listdir(PS):
        stem, ext = os.path.splitext(f)
        if ext.lower() in (".pdb", ".cif"):
            out.append((re.sub(r"[^A-Za-z0-9]", "_", stem), f))
    return out


def map_uids(uids, files):
    rows = []
    for u in uids:
        k = key(u)
        for norm, f in files:
            if norm.startswith(k):
                rows.append((u, f))
    return rows


def chain_a(src, dst):
    with open(src) as fh, open(dst, "w") as out:
        for line in fh:
            if line.startswith("ATOM") and line[21] == "A":
                out.write(line)
            elif line.startswith("ENDMDL"):
                break
        out.write("END\n")


def bacterial_label(stem, fam, tier):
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


def prepare(work):
    arch = pd.read_csv(os.path.join(SE, "Viral_SBL_Architecture_Classes_2026.tsv"), sep="\t")
    arch["main_text"] = arch["main_text"].astype(str) == "True"
    arch = arch[arch.main_text & arch.family.isin(FAMS)]
    lin = pd.read_csv(os.path.join(SE, "UViG_Viral_Lineage_Map_2026.tsv"), sep="\t")
    phy = dict(zip(lin.uvig, lin.viral_phylum.astype(str)))
    files = struct_files()

    q = arch[arch.architecture_class == "SBL domain only"].copy()
    qmap = pd.DataFrame(map_uids(q.uid, files), columns=["uid", "file"])
    qmap = qmap.merge(q[["uid", "family"]], on="uid")
    qmap["viral_phylum"] = qmap.uid.str.split("|").str[0].map(phy).fillna("NA")
    qmap["host_group"] = np.where(qmap.viral_phylum.str.contains("Nucleocyto"), "NCLDV", "phage")
    qmap["group"] = np.where(qmap.family == "PF00144", qmap.family + "-" + qmap.host_group, qmap.family)
    qmap["query"] = [os.path.splitext(f)[0] for f in qmap.file]
    print(f"queries: {q.uid.nunique()} sequences, {qmap.uid.nunique()} mapped, {len(qmap)} files")

    refs = []
    cat = pd.read_csv(os.path.join(SE, "PDB_3D_Structural_Catalog_2026.tsv"), sep="\t")
    for _, r in cat[cat.domain_group == "Bacterial"].iterrows():
        f = next((x for x in (r.pdb_stem + ".pdb", r.pdb_stem + ".cif") if os.path.exists(os.path.join(PS, x))), None)
        if f is None:
            print("missing bacterial structure", r.pdb_stem)
            continue
        cls, desc = bacterial_label(r.pdb_stem, r.sbl_family, r.functional_tier)
        refs.append(("bac__" + r.pdb_stem, os.path.join(PS, f), os.path.splitext(f)[1], cls, desc, r.sbl_family, "a_bacterial_catalog"))
    vh = arch[arch.architecture_class == "Verified hydrolytic SBL"]
    for u, f in map_uids(vh.uid, files):
        fam = vh.loc[vh.uid == u, "family"].iloc[0]
        refs.append(("vh__" + os.path.splitext(f)[0], os.path.join(PS, f), os.path.splitext(f)[1], "ViralHydrolytic", f"viral verified hydrolytic {fam}", fam, "b_viral_hydrolytic"))
    for f in sorted(os.listdir(REF)):
        if f.endswith(".pdb"):
            cls, desc = REFTOP_LABELS.get(f[:4].lower(), ("Other", f))
            refs.append(("ref__" + f[:-4], os.path.join(REF, f), ".pdb", cls, desc, "", "c_ref_pdbs"))
    for f in sorted(os.listdir(EST)):
        if f.endswith(".pdb"):
            cls, desc = EST_LABELS[f[:4].upper()]
            refs.append(("est__" + f[:4] + "_A", os.path.join(EST, f), "chainA", cls, desc, "", "d_esterase_refs"))
    refs = pd.DataFrame(refs, columns=["target", "src", "ext", "class", "description", "family", "ref_set"])

    qd, rd = os.path.join(work, "Q"), os.path.join(work, "R")
    for d in (qd, rd):
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
    for f in qmap.file:
        shutil.copy(os.path.join(PS, f), os.path.join(qd, f))
    for _, r in refs.iterrows():
        if r.ext == "chainA":
            chain_a(r.src, os.path.join(rd, r.target + ".pdb"))
        else:
            shutil.copy(r.src, os.path.join(rd, r.target + r.ext))
    os.makedirs(OUT, exist_ok=True)
    qmap.to_csv(os.path.join(OUT, "query_map.tsv"), sep="\t", index=False)
    refs.drop(columns=["src", "ext"]).to_csv(os.path.join(OUT, "reference_labels.tsv"), sep="\t", index=False)
    print(refs.groupby(["ref_set", "class"]).size().to_string())


def summarise(work):
    cols = "query,target,fident,alnlen,evalue,bits,alntmscore,qtmscore,ttmscore,lddt,prob".split(",")
    aln = pd.read_csv(os.path.join(OUT, "aln.m8"), sep="\t", names=cols)
    qmap = pd.read_csv(os.path.join(OUT, "query_map.tsv"), sep="\t")
    refs = pd.read_csv(os.path.join(OUT, "reference_labels.tsv"), sep="\t")
    aln = aln.merge(refs[["target", "class", "description"]], on="target", how="left")
    aln = aln.merge(qmap[["query", "uid"]], on="query")
    allc = CLASSES6 + EXTRA

    def per(df, by):
        mx = df.pivot_table(index=by, columns="class", values="qtmscore", aggfunc="max").reindex(columns=allc)
        mx = mx.add_prefix("maxqTM_")
        b_all = df.sort_values("qtmscore", ascending=False).drop_duplicates(by).set_index(by)
        nov = df[df["class"] != "ViralHydrolytic"]
        b_ref = nov.sort_values("qtmscore", ascending=False).drop_duplicates(by).set_index(by)
        out = pd.DataFrame({
            "best_target": b_all.target, "best_class": b_all["class"], "best_qTM": b_all.qtmscore,
            "best_ref_target": b_ref.target, "best_ref_class": b_ref["class"], "best_ref_qTM": b_ref.qtmscore,
        }).join(mx)
        c6 = mx[["maxqTM_" + c for c in CLASSES6]].fillna(0)
        out["best6_class"] = c6.idxmax(axis=1).str.replace("maxqTM_", "")
        return out

    perq = per(aln, "query")
    perq = qmap.set_index("query")[["uid", "family", "viral_phylum", "group"]].join(perq, how="left")
    perq.reset_index().to_csv(os.path.join(OUT, "per_query_domain.tsv"), sep="\t", index=False)
    peru = per(aln, "uid")
    meta = qmap.drop_duplicates("uid").set_index("uid")[["family", "viral_phylum", "group"]]
    peru = meta.join(peru, how="left")
    peru["n_domain_files"] = qmap.groupby("uid").size()

    # optional cross-tab: motif-3 KTG flag and motif-2 class from the HMM-based function screen
    ver = pd.read_csv(os.path.join(ROOT, "results/reanalysis_2026/01_curation_and_context/Viral_Enzymatic_Function_Verification_2026.tsv"),
                      sep="\t", usecols=["uid", "motif2_class", "motif3_KTG_hmm"]).drop_duplicates("uid").set_index("uid")
    peru = peru.join(ver)
    peru.reset_index().to_csv(os.path.join(OUT, "per_sequence.tsv"), sep="\t", index=False)

    L = []
    p = L.append
    p("Esterase-likeness of viral 'SBL domain only' SBL domains (Foldseek 10-941cd33, exhaustive, e<=10)")
    p(f"queries: {perq.shape[0]} domain files / {peru.shape[0]} sequences; targets: {refs.shape[0]}")
    p("targets by class: " + ", ".join(f"{k}={v}" for k, v in refs["class"].value_counts().items()))
    p("unit = sequence (max over its domain files). Missing class hit (no alignment at e<=10) -> qTM 0 for the median/Wilcoxon.")
    p("best_class = best hit over all targets incl. viral verified-hydrolytic models; best_ref_class excludes them;")
    p("best6_class = argmax over the six classes Esterase_VIII, R61, DAP, AmpC, ClassA, PBP.\n")
    for g in ["PF00144-NCLDV", "PF00144-phage", "PF00905", "PF13354"]:
        d = peru[peru.group == g]
        if d.empty:
            continue
        p(f"== {g}: n = {len(d)} sequences ({d.n_domain_files.sum()} domain files); no hit at all: {d.best_class.isna().sum()}")
        for c in ["best_class", "best_ref_class", "best6_class"]:
            p(f"  {c}: " + ", ".join(f"{k}={v}" for k, v in d[c].value_counts().items()))
        med = {c: d["maxqTM_" + c].fillna(0).median() for c in allc}
        nh = {c: d["maxqTM_" + c].notna().sum() for c in allc}
        p("  median max-qTM (n with a hit): " + ", ".join(f"{c}={med[c]:.3f} ({nh[c]})" for c in allc))
        e, a = d["maxqTM_Esterase_VIII"].fillna(0), d["maxqTM_AmpC"].fillna(0)
        diff = e - a
        try:
            w = wilcoxon(e, a)
            ws = f"W={w.statistic:.1f}, p={w.pvalue:.3g}"
        except ValueError as ex:
            ws = f"n/a ({ex})"
        p(f"  Esterase_VIII vs AmpC max-qTM: median diff {diff.median():+.3f}, Est>AmpC {int((diff > 0).sum())}/{len(d)}, paired Wilcoxon {ws}")
        if g.startswith("PF00144"):
            ct = pd.crosstab(d.best6_class, d.motif3_KTG_hmm.astype(str), margins=True)
            p("  best6_class x motif3_KTG_hmm (HMM flag from Viral_Enzymatic_Function_Verification_2026):")
            p("    " + ct.to_string().replace("\n", "\n    "))
            ct2 = pd.crosstab(d.best6_class, d.motif2_class.astype(str))
            p("  best6_class x motif2_class:")
            p("    " + ct2.to_string().replace("\n", "\n    "))
        p("")
    txt = "\n".join(L)
    open(os.path.join(OUT, "summary.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    {"prepare": prepare, "summarise": summarise}[sys.argv[1]](sys.argv[2])
