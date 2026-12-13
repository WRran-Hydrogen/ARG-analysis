#!/usr/bin/env python3
"""
Can fold similarity tell the PF00144 functional anchor groups apart, and where do the viral domains fall among them?

Complements the 3Di trees (scripts 42-44), which ask whether the groups form clades, and the Foldseek
esterase-likeness module (script 46), which scores every viral domain against six broad classes. Here the reference
panel is the 11 anchor groups of the v2 anchor trees (32 AlphaFold DB models, data/structures/anchor_af_models/,
plus the 6 crystals of struct_3di_PF00144/reference_structures.tsv put in their anchor group), each cut to its
PF00144 domain envelope (pyhmmer hmmsearch against the official HMM), as in script 42.

1 Leave-one-out on the references. Each reference is searched against the other 37 (Foldseek easy-search, release
  10-941cd33, --exhaustive-search 1 -e 10, as in script 46). Its structural nearest neighbour is the target with the
  highest query TM-score; the call is correct when that target is in the same group. Sequence baseline: the reference
  with the highest identity over the PF00144 match columns of the v2 anchor alignment (anchors only; crystals have no
  row there), self excluded. A group of n has n - 1 possible correct partners, so groups of two are a hard test.
2 Viral PF00144 domains. Queries: the uniform ESMFold models (data/structures/esmfold_2026/, script 45) of the PF00144
  viral tips of the primary tree that pass the viral-evidence QC. For every query: the best anchor group (highest
  max-qTM over the group's members), its qTM, and the margin to the best other group; confident = model mean pLDDT
  >= 70 (query_map of script 46). Compared with the v2 anchor-tree assignment of the same tip (v2_tip_assignments.tsv)
  and with the six-class best6_class of script 46.

Outputs (results/reanalysis_2026/06_structure_and_ecology/anchor_group_structure_2026/):
  reference_loo.tsv, reference_loo_by_group.tsv, viral_best_anchor_group.tsv, viral_vs_v2_assignment.tsv, summary.txt
Run   : python scripts/local_analysis/52_anchor_group_structure_discrimination_2026.py --foldseek <foldseek binary>
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select
from Bio.PDB.Polypeptide import index_to_one, three_to_index

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results" / "reanalysis_2026"
OUT = R / "06_structure_and_ecology" / "anchor_group_structure_2026"
HMM = ROOT / "data" / "hmm_models" / "PF00144_official.hmm"
REFS = R / "03_primary_trees" / "struct_3di_PF00144" / "reference_structures.tsv"
V2_ALN = R / "03_primary_trees" / "v2_anchors" / "alignments" / "PF00144.v2.hmm_out.fa"
V2_ASSIGN = R / "03_primary_trees" / "v2_anchors" / "analysis" / "v2_tip_assignments.tsv"
TIPS = R / "06_structure_and_ecology" / "structure_trait_asr_2026" / "PF00144_structure_trait_tips.tsv"
QMAP = R / "06_structure_and_ecology" / "esterase_similarity_esmfold2026" / "query_map.tsv"
B6 = R / "06_structure_and_ecology" / "esterase_similarity_esmfold2026" / "per_sequence.tsv"
ESM = ROOT / "data" / "structures" / "esmfold_2026"
CRYSTAL_GROUP = {"AmpC": "Class_C_lactamase_AmpC", "R61": "DD_peptidase_LMM_PBP_R61_like",
                 "DAP": "D_aminopeptidase_D_stereospecific_amidase", "Esterase_VIII": "Family_VIII_esterase_EstB_like"}


def one(res) -> str:
    try:
        return index_to_one(three_to_index(res.get_resname()))
    except (KeyError, ValueError):
        return "X"


def write_domain(src: Path, chain: str, dst: Path) -> str:
    """Write the chain cut to its best PF00144 envelope; returns 'from-to of n'."""
    import pyhmmer
    parser = MMCIFParser(QUIET=True) if src.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    st = parser.get_structure("s", str(src))
    ch = st[0][chain] if chain else next(iter(st[0]))
    residues = [r for r in ch if r.id[0] == " "]
    seq = "".join(one(r) for r in residues)
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.plan7.HMMFile(str(HMM)) as fh:
        hmm = fh.read()
    hits = next(pyhmmer.hmmsearch([hmm], [pyhmmer.easel.TextSequence(name=b"q", sequence=seq).digitize(alphabet)]))
    d = max((d for h in hits for d in h.domains), key=lambda x: x.score)
    keep = {id(r) for r in residues[d.env_from - 1:d.env_to]}

    class Keep(Select):
        def accept_model(self, model):
            return model.id == 0

        def accept_chain(self, c):
            return c.id == ch.id

        def accept_residue(self, residue):
            return id(residue) in keep

        def accept_atom(self, atom):
            return atom.get_altloc() in (" ", "A")
    io = PDBIO()
    io.set_structure(st)
    io.save(str(dst), Keep())
    return f"{d.env_from}-{d.env_to} of {len(residues)}"


def search(fs: str, q: Path, t: Path, out: Path, tmp: Path) -> pd.DataFrame:
    cmd = [fs, "easy-search", str(q), str(t), str(out), str(tmp), "--exhaustive-search", "1", "-e", "10",
           "--format-output", "query,target,qtmscore,ttmscore,fident,evalue", "--threads", "4"]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(p.stderr[-2000:])
    m = pd.read_csv(out, sep="\t", header=None, names=["query", "target", "qtm", "ttm", "fident", "evalue"])
    for c in ("query", "target"):
        m[c] = m[c].str.replace(r"\.pdb$", "", regex=True)
    return m


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--foldseek", default=shutil.which("foldseek") or "foldseek")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="anchor_groups_"))
    rdir, qdir = work / "refs", work / "queries"
    rdir.mkdir(); qdir.mkdir()

    refs = pd.read_csv(REFS, sep="\t", keep_default_na=False, dtype=str)
    refs["group"] = [lab.split("|")[2] if lab.startswith("ANCHOR|") else CRYSTAL_GROUP[c]
                     for lab, c in zip(refs.label, refs.ref_class)]
    refs["rid"] = [f"r{i:03d}" for i in range(len(refs))]
    refs["domain_slice"] = [write_domain(ROOT / f, c, rdir / f"{rid}.pdb") for f, c, rid in zip(refs.file, refs.chain, refs.rid)]
    rid2lab = dict(zip(refs.rid, refs.label)); lab2grp = dict(zip(refs.label, refs.group))

    # 1 leave-one-out among the references
    m = search(args.foldseek, rdir, rdir, work / "rr.m8", work / "tmp1")
    m = m[m["query"] != m["target"]]
    m["query"] = m["query"].map(rid2lab); m["target"] = m["target"].map(rid2lab)
    v2 = {r.id: str(r.seq).upper() for r in SeqIO.parse(V2_ALN, "fasta")}

    def ident(a: str, b: str) -> float:
        pairs = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
        return sum(x == y for x, y in pairs) / len(pairs) if pairs else 0.0
    rows = []
    for lab, grp in zip(refs.label, refs.group):
        h = m[m["query"] == lab].sort_values("qtm", ascending=False)
        top = h.iloc[0] if len(h) else None
        n_same = int((refs.group == grp).sum()) - 1
        row = dict(reference=lab, group=grp, n_same_group_partners=n_same,
                   struct_nn=top.target if top is not None else "", struct_nn_group=lab2grp.get(top.target, "") if top is not None else "",
                   struct_nn_qTM=round(top.qtm, 4) if top is not None else None)
        row["struct_correct"] = row["struct_nn_group"] == grp
        same = h[h.target.map(lab2grp) == grp]; other = h[h.target.map(lab2grp) != grp]
        row["best_same_qTM"] = round(same.qtm.max(), 4) if len(same) else None
        row["best_other_qTM"] = round(other.qtm.max(), 4) if len(other) else None
        if lab in v2:
            ids = {o: ident(v2[lab], v2[o]) for o in refs.label if o != lab and o in v2}
            nn = max(ids, key=ids.get)
            row.update(seq_nn=nn, seq_nn_group=lab2grp[nn], seq_nn_identity=round(ids[nn], 4), seq_correct=lab2grp[nn] == grp)
        rows.append(row)
    loo = pd.DataFrame(rows)
    loo.to_csv(OUT / "reference_loo.tsv", sep="\t", index=False)
    anc = loo[loo.reference.str.startswith("ANCHOR|")]
    byg = loo.groupby("group").agg(n=("reference", "size"), struct_correct=("struct_correct", "sum"),
                                   seq_correct=("seq_correct", lambda s: int(s.fillna(False).sum())),
                                   median_same_qTM=("best_same_qTM", "median"), median_other_qTM=("best_other_qTM", "median")).reset_index()
    byg.to_csv(OUT / "reference_loo_by_group.tsv", sep="\t", index=False)

    # 2 viral PF00144 domains against the anchor groups
    tips = pd.read_csv(TIPS, sep="\t")
    vt = tips[(tips.domain == "Viral") & ~tips.qc_exclude.astype(str).isin(["True", "TRUE"])]
    qm = pd.read_csv(QMAP, sep="\t")
    qm = qm[qm.uid.isin(vt.tip) & (qm.family == "PF00144")]
    for sid in qm.str_id:
        shutil.copy(ESM / f"{sid}.pdb", qdir / f"{sid}.pdb")
    q = search(args.foldseek, qdir, rdir, work / "qr.m8", work / "tmp2")
    q["group"] = q.target.map(rid2lab).map(lab2grp)
    g = q.groupby(["query", "group"]).qtm.max().unstack(fill_value=0.0)
    best = g.idxmax(axis=1); top = g.max(axis=1)
    second = g.apply(lambda r: r.drop(r.idxmax()).max(), axis=1)
    res = pd.DataFrame({"str_id": g.index, "best_group": best.values, "best_qTM": top.round(4).values,
                        "second_group": g.apply(lambda r: r.drop(r.idxmax()).idxmax(), axis=1).values,
                        "margin": (top - second).round(4).values})
    res = qm[["str_id", "uid", "architecture_class", "viral_phylum", "mean_plddt", "confident", "in_viral_nr85_rep"]].merge(res, on="str_id", how="left")
    b6 = pd.read_csv(B6, sep="\t")[["uid", "best6_class"]].drop_duplicates("uid")
    va = pd.read_csv(V2_ASSIGN, sep="\t"); va = va[va.family == "PF00144"][["tip", "assignment", "supported"]]
    res = res.merge(b6, on="uid", how="left").merge(va.rename(columns={"tip": "uid", "assignment": "v2_assignment", "supported": "v2_supported"}), on="uid", how="left")
    res["ncldv"] = res.viral_phylum.eq("Nucleocytoviricota")
    res.to_csv(OUT / "viral_best_anchor_group.tsv", sep="\t", index=False)
    res["v2_resolved"] = ~res.v2_assignment.fillna("unresolved").str.startswith("unresolved")
    res["v2_contains_struct"] = [isinstance(a, str) and b in a for a, b in zip(res.v2_assignment, res.best_group)]
    cmp_ = res.groupby(["ncldv", "v2_resolved"]).agg(n=("uid", "size"), struct_group_equals_or_within_v2=("v2_contains_struct", "sum")).reset_index()
    cmp_.to_csv(OUT / "viral_vs_v2_assignment.tsv", sep="\t", index=False)

    L = []
    p = L.append
    p("Fold similarity and the PF00144 functional anchor groups (Foldseek 10-941cd33, exhaustive, e <= 10)")
    p(f"References: {len(refs)} ({refs.label.str.startswith('ANCHOR|').sum()} AlphaFold anchors, "
      f"{(~refs.label.str.startswith('ANCHOR|')).sum()} crystals) in {refs.group.nunique()} groups, cut to the PF00144 domain")
    p("")
    p("1 Leave-one-out: is the nearest other reference in the same group?")
    p(f"  all references: structure {int(loo.struct_correct.sum())}/{len(loo)}")
    p(f"  anchors only  : structure {int(anc.struct_correct.sum())}/{len(anc)}, sequence (v2 alignment identity) "
      f"{int(anc.seq_correct.sum())}/{len(anc)}")
    p(byg.to_string(index=False))
    wrong = loo[~loo.struct_correct][["reference", "struct_nn_group", "struct_nn_qTM", "best_same_qTM"]]
    p("  structure misses (nearest group, its qTM, best same-group qTM):")
    p(wrong.to_string(index=False))
    p("")
    p(f"2 Viral PF00144 domains (uniform ESMFold models; {len(res)} tips, {int(res.confident.sum())} confident)")
    for lab, sub in (("all", res), ("confident", res[res.confident]), ("confident NCLDV", res[res.confident & res.ncldv]),
                     ("confident phage/other", res[res.confident & ~res.ncldv])):
        vc = sub.best_group.value_counts()
        p(f"  {lab} (n = {len(sub)}): " + "; ".join(f"{k} {v}" for k, v in vc.items()))
        p(f"    median best qTM {sub.best_qTM.median():.3f}, median margin to next group {sub.margin.median():.3f}; "
          f"margin >= 0.05 in {(sub.margin >= 0.05).sum()}")
    p("  best anchor group x best6_class (script 46), confident:")
    p(pd.crosstab(res[res.confident].best_group, res[res.confident].best6_class).to_string())
    p("  against the v2 anchor-tree assignment (structure group equal to, or one of, the v2 groups):")
    p(cmp_.to_string(index=False))
    (OUT / "summary.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    shutil.rmtree(work)


if __name__ == "__main__":
    main()
