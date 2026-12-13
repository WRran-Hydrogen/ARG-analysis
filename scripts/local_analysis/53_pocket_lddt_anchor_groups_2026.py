#!/usr/bin/env python3
"""
Does the geometry of the active-site pocket separate the PF00144 functional anchor groups better than the whole fold?

Script 52 found that global fold similarity (Foldseek qTM) puts a reference's nearest neighbour in its own anchor
group for 20 of 32 anchors, and in a reference with the same motif-2 type more often than in the same group. This
script tests the explanation that the groups differ in the pocket rather than in the fold: the same references are
compared over the pocket only, over the rest of the domain, and over the whole domain, with sequence identity over
the same columns as the baseline.

Structures: the 38 references of struct_3di_PF00144/reference_structures.tsv (32 AlphaFold DB anchor models in 11
  anchor groups, 6 crystals put in their anchor group as in script 52) and the uniform ESMFold models
  (data/structures/esmfold_2026/, script 45) of the PF00144 viral tips of the primary tree that pass the
  viral-evidence QC. Residues are paired by Pfam HMM match column (hmm_columns of script 31: hmmalign of the whole
  chain against the official PF00144 HMM, residues outside the domain fall in insert states and are dropped), so no
  domain cut is needed.
Pocket: per reference, the HMM columns of residues with any heavy atom <= 10 A from the catalytic Ser OG (HMM column
  54, as in script 37); the consensus pocket is the set of columns in the pocket of >= 50 % of the references. The
  scaffold is every other column. One column set for all structures, so every pair is scored on the same columns.
Similarity: lDDT as in script 37 (inclusion radius 15 A, thresholds 0.5 / 1 / 2 / 4 A, backbone atoms N CA C O; a
  set's score pools the pairs of its atoms, which reach any residue of the domain), made symmetric as the mean of the
  two directions. Sequence identity: over the columns of the set filled in both structures.
Tests on the references, for each similarity (global / pocket / scaffold lDDT, global / pocket identity):
  1 leave-one-out nearest neighbour in the same anchor group (anchors only, sequence identity needs both residues);
  2 within-group minus between-group mean similarity, with a permutation null (group labels shuffled among the
    references, 9,999 permutations; one-sided p for a larger difference);
  3 the same two statistics with the motif-2 type (Y-x-N / Y-x-non-N / other, HMM columns 144-146) as the grouping.
Viral domains: best anchor group by pocket and by global lDDT (maximum over the group's members), the margin to the
  next group, and the agreement of the two calls with each other and with the v2 anchor-tree assignment.
Outputs (results/reanalysis_2026/06_structure_and_ecology/anchor_group_structure_2026/):
  pocket_columns.tsv, reference_pair_similarity.tsv, pocket_discrimination.tsv, reference_nn_pocket.tsv,
  viral_pocket_best_group.tsv, pocket_summary.txt
Run   : python scripts/local_analysis/53_pocket_lddt_anchor_groups_2026.py
"""
from __future__ import annotations

import importlib
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBParser

sys.path.insert(0, str(Path(__file__).resolve().parent))
pb = importlib.import_module("31_fig4_panelB_site_patch_test_2026")
l37 = importlib.import_module("37_fig4_pocket_scaffold_lddt_2026")

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results" / "reanalysis_2026"
OUT = R / "06_structure_and_ecology" / "anchor_group_structure_2026"
REFS = R / "03_primary_trees" / "struct_3di_PF00144" / "reference_structures.tsv"
TIPS = R / "06_structure_and_ecology" / "structure_trait_asr_2026" / "PF00144_structure_trait_tips.tsv"
QMAP = R / "06_structure_and_ecology" / "esterase_similarity_esmfold2026" / "query_map.tsv"
V2_ASSIGN = R / "03_primary_trees" / "v2_anchors" / "analysis" / "v2_tip_assignments.tsv"
ESM = ROOT / "data" / "structures" / "esmfold_2026"
FAM, SER_COL, M2 = "PF00144", 54, (144, 146)
BACKBONE = ("N", "CA", "C", "O")
NPERM, SEED = 9999, 20261207
CRYSTAL_GROUP = {"AmpC": "Class_C_lactamase_AmpC", "R61": "DD_peptidase_LMM_PBP_R61_like",
                 "DAP": "D_aminopeptidase_D_stereospecific_amidase", "Esterase_VIII": "Family_VIII_esterase_EstB_like"}


def load(path: Path, chain: str) -> dict[int, dict]:
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    model = parser.get_structure("s", str(path))[0]
    ch = model[chain] if chain else next(iter(model))
    return l37.by_column(l37._residues(ch), FAM)


def motif2_type(s: dict[int, dict]) -> str:
    t = [s.get(c, {}).get("aa", "-") for c in range(M2[0], M2[1] + 1)]
    if "-" in t:
        return "NA"
    if t[0] != "Y":
        return "other"
    return "YxN" if t[2] == "N" else "Yx_nonN"


def sym_lddt(a: dict, b: dict, sets: dict[str, set[int]]) -> dict[str, float]:
    s1, _, _ = l37.lddt({c: a[c] for c in a}, b, BACKBONE, sets)
    s2, _, _ = l37.lddt({c: b[c] for c in b}, a, BACKBONE, sets)
    return {k: (s1[k] + s2[k]) / 2 for k in sets}


def identity(a: dict, b: dict, cols: set[int]) -> float:
    both = [c for c in cols if c in a and c in b]
    return sum(a[c]["aa"] == b[c]["aa"] for c in both) / len(both) if both else np.nan


def discrimination(S: pd.DataFrame, labels: pd.Series, rng: np.random.Generator, anchors: list[str]) -> dict:
    names = list(S.index)
    M = S.loc[names, names].to_numpy(dtype=float)
    lab = labels.loc[names].to_numpy()
    iu = np.triu_indices(len(names), 1)
    vals = M[iu]
    ok = ~np.isnan(vals)

    def stat(l):
        same = (l[iu[0]] == l[iu[1]])[ok]
        return vals[ok][same].mean() - vals[ok][~same].mean()
    obs = stat(lab)
    null = np.array([stat(rng.permutation(lab)) for _ in range(NPERM)])
    # leave-one-out nearest neighbour among all references, scored for the anchors
    Mn = M.copy(); np.fill_diagonal(Mn, -np.inf); Mn = np.where(np.isnan(Mn), -np.inf, Mn)
    nn = Mn.argmax(1)
    idx = [names.index(a) for a in anchors]
    correct = sum(lab[i] == lab[nn[i]] for i in idx)
    return dict(within_minus_between=round(obs, 4), null_mean=round(null.mean(), 4),
                p_perm=(np.sum(null >= obs) + 1) / (NPERM + 1), nn_correct=int(correct), nn_n=len(idx))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    refs = pd.read_csv(REFS, sep="\t", keep_default_na=False, dtype=str)
    refs["group"] = [l.split("|")[2] if l.startswith("ANCHOR|") else CRYSTAL_GROUP[c] for l, c in zip(refs.label, refs.ref_class)]
    S = {lab: load(ROOT / f, ch) for lab, f, ch in zip(refs.label, refs.file, refs.chain)}
    grp = pd.Series(dict(zip(refs.label, refs.group)))
    m2 = pd.Series({k: motif2_type(v) for k, v in S.items()})
    anchors = [l for l in refs.label if l.startswith("ANCHOR|")]

    # consensus pocket
    pockets = {k: l37.pocket_columns(v, FAM) for k, v in S.items() if SER_COL in v and "OG" in v[SER_COL]["atoms"]}
    cnt = pd.Series([c for p in pockets.values() for c in p]).value_counts()
    pocket = set(cnt[cnt >= 0.5 * len(pockets)].index.astype(int))
    allcols = set().union(*[set(v) for v in S.values()])
    scaffold = allcols - pocket
    pd.DataFrame({"hmm_col": sorted(cnt.index), "n_refs_in_pocket": [cnt[c] for c in sorted(cnt.index)],
                  "consensus_pocket": [c in pocket for c in sorted(cnt.index)]}).to_csv(OUT / "pocket_columns.tsv", sep="\t", index=False)
    sets = {"global": allcols, "pocket": pocket, "scaffold": scaffold}

    # pairwise similarity among references
    labs = list(S)
    rows = []
    for a, b in combinations(labs, 2):
        l = sym_lddt(S[a], S[b], sets)
        rows.append(dict(a=a, b=b, same_group=grp[a] == grp[b], same_motif2=m2[a] == m2[b],
                         lddt_global=l["global"], lddt_pocket=l["pocket"], lddt_scaffold=l["scaffold"],
                         ident_global=identity(S[a], S[b], allcols), ident_pocket=identity(S[a], S[b], pocket)))
    P = pd.DataFrame(rows)
    P.to_csv(OUT / "reference_pair_similarity.tsv", sep="\t", index=False)

    def matrix(col):
        M = pd.DataFrame(np.nan, index=labs, columns=labs)
        for r in P.itertuples():
            M.loc[r.a, r.b] = M.loc[r.b, r.a] = getattr(r, col)
        return M
    disc = []
    nn_rows = []
    for col in ("lddt_global", "lddt_pocket", "lddt_scaffold", "ident_global", "ident_pocket"):
        M = matrix(col)
        for gname, g in (("anchor_group", grp), ("motif2_type", m2)):
            d = discrimination(M, g, rng, anchors)
            disc.append(dict(similarity=col, grouping=gname, **d))
        Mn = M.copy()
        for k in labs:
            Mn.loc[k, k] = np.nan
        for k in anchors:
            nb = Mn.loc[k].idxmax()
            nn_rows.append(dict(similarity=col, reference=k, group=grp[k], motif2=m2[k], nn=nb, nn_group=grp[nb],
                                nn_motif2=m2[nb], value=round(Mn.loc[k, nb], 4)))
    D = pd.DataFrame(disc)
    D.to_csv(OUT / "pocket_discrimination.tsv", sep="\t", index=False)
    NN = pd.DataFrame(nn_rows)
    NN.to_csv(OUT / "reference_nn_pocket.tsv", sep="\t", index=False)
    byg = NN.assign(ok=NN.group == NN.nn_group).pivot_table(index="group", columns="similarity", values="ok", aggfunc="sum")

    # viral domains
    tips = pd.read_csv(TIPS, sep="\t")
    vt = tips[(tips.domain == "Viral") & ~tips.qc_exclude.astype(str).isin(["True", "TRUE"])]
    qm = pd.read_csv(QMAP, sep="\t")
    qm = qm[qm.uid.isin(vt.tip) & (qm.family == FAM)]
    vrows = []
    for r in qm.itertuples():
        v = load(ESM / f"{r.str_id}.pdb", "")
        sc = {lab: sym_lddt(v, S[lab], sets) for lab in labs}
        out = dict(uid=r.uid, str_id=r.str_id, viral_phylum=r.viral_phylum, confident=r.confident, motif2=motif2_type(v))
        for key in ("pocket", "global"):
            gmax = pd.Series({lab: sc[lab][key] for lab in labs}).groupby(grp).max().sort_values(ascending=False)
            out.update({f"{key}_best_group": gmax.index[0], f"{key}_best": round(gmax.iloc[0], 4),
                        f"{key}_second_group": gmax.index[1], f"{key}_margin": round(gmax.iloc[0] - gmax.iloc[1], 4)})
        vrows.append(out)
    V = pd.DataFrame(vrows)
    va = pd.read_csv(V2_ASSIGN, sep="\t"); va = va[va.family == FAM][["tip", "assignment", "supported"]]
    V = V.merge(va.rename(columns={"tip": "uid", "assignment": "v2_assignment", "supported": "v2_supported"}), on="uid", how="left")
    V["ncldv"] = V.viral_phylum.eq("Nucleocytoviricota")
    V.to_csv(OUT / "viral_pocket_best_group.tsv", sep="\t", index=False)

    L = []
    p = L.append
    p("Pocket against whole-fold similarity for the PF00144 anchor groups (backbone lDDT, residues paired by HMM column)")
    p(f"References {len(labs)} ({len(anchors)} anchors) in {grp.nunique()} groups; motif-2 types: "
      + ", ".join(f"{k} {v}" for k, v in m2.value_counts().items()))
    p(f"Consensus pocket: {len(pocket)} HMM columns (<= 10 A from Ser OG in >= 50 % of {len(pockets)} references); "
      f"scaffold {len(scaffold)} columns")
    p("")
    p("Discrimination among the references (nearest neighbour = anchors whose most similar other reference is in the same "
      "group / has the same motif-2 type; within - between = mean similarity difference, permutation p):")
    p(D.to_string(index=False))
    p("")
    p("Nearest neighbour in the same anchor group, per group:")
    p(byg.to_string())
    p("")
    p(f"Viral PF00144 domains: {len(V)} ({int(V.confident.sum())} confident)")
    for key in ("pocket", "global"):
        sub = V[V.confident]
        p(f"  by {key}: median best {sub[f'{key}_best'].median():.3f}, median margin {sub[f'{key}_margin'].median():.4f}, "
          f"margin >= 0.02 in {(sub[f'{key}_margin'] >= 0.02).sum()}; NCLDV margin >= 0.02 in "
          f"{(sub[sub.ncldv][f'{key}_margin'] >= 0.02).sum()}/{int(sub.ncldv.sum())}")
        p("    " + "; ".join(f"{k} {v}" for k, v in sub[f"{key}_best_group"].value_counts().items()))
    sub = V[V.confident]
    p(f"  pocket and global call agree: {(sub.pocket_best_group == sub.global_best_group).sum()}/{len(sub)}")
    p("  pocket best group x motif-2 type of the viral domain (confident):")
    p(pd.crosstab(sub.pocket_best_group, sub.motif2).to_string())
    res = sub[~sub.v2_assignment.fillna("unresolved").str.startswith("unresolved")]
    p(f"  tips resolved on the v2 tree: {len(res)}; pocket call equals the v2 group {(res.pocket_best_group == res.v2_assignment).sum()}, "
      f"global call equals it {(res.global_best_group == res.v2_assignment).sum()}")
    (OUT / "pocket_summary.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
