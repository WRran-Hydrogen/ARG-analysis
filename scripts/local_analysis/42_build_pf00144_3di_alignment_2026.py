#!/usr/bin/env python3
"""
Amino-acid and 3Di alignments of the PF00144 structures on one column grid (input of the 3Di sensitivity trees).

Taxa
  viral tips   tips of PF00144.primary.rooted.treefile that have an ESMFold domain model in
               data/structures/ProteinStructure/ and pass the viral-evidence QC (qc_exclude False). File stem ->
               tip: the "|" of the tip name are "__" in the stem and the trailing "_<n>_<from>-<to>" is the
               domain slice; when a tip has several domain files the one with most residues is used.
  references   structures listed in <out>/reference_structures.tsv (label, ref_class, file, chain). The file is
               written on the first run with the reference crystals that are in the repository (AmpC 1BLS, 1KE4;
               R61 DD-peptidase 3PTE; D-aminopeptidase 1EI5; family VIII esterases EstB 1CI8 and EstU1 4IVK) and
               can be extended by hand, e.g. with models of the v2 functional anchors. Optional columns:
                 plddt_scale  the structure is a model whose B-factor holds pLDDT on this scale (100 for
                              AlphaFold DB, 1 for the ESMFold domain models); empty for crystals (no masking)
                 slice        "hmm": cut the chain to the envelope of its best PF00144 domain (pyhmmer hmmsearch
                              against the official HMM) before Foldseek, so that full-length models are reduced to
                              the SBL domain like the viral domain models; empty: use the chain as it is
Columns
  Each structure is turned into its amino-acid and 3Di strings by Foldseek (createdb; one 3Di letter per residue).
  The amino-acid string is aligned to the official Pfam HMM (hmmalign, A2M) and its match columns (329) form the
  amino-acid alignment, as in the primary trees; the 3Di letter of the same residue is written to the same column,
  so both alignments have identical rows and columns. 3Di letters of residues with pLDDT < --min-plddt (on a 0-1
  scale; the viral ESMFold models and every reference with a plddt_scale) are set to a gap in the 3Di alignment only.
Checks
  For every viral tip the match-column row is compared with its row of the v2 anchor alignment (the alignment of
  the sequence trees); identity over columns filled in both is written to the taxa table.

Outputs (results/reanalysis_2026/03_primary_trees/struct_3di_PF00144/):
  reference_structures.tsv, PF00144.struct.aa.fa, PF00144.struct.3di.fa, PF00144.struct.taxa.tsv
Run    : python scripts/local_analysis/42_build_pf00144_3di_alignment_2026.py --foldseek <foldseek binary>
         (Foldseek release 10-941cd33; hmmalign from the pixi environment)
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results" / "reanalysis_2026"
OUT = R / "03_primary_trees" / "struct_3di_PF00144"
STRUCT = ROOT / "data" / "structures"
HMM = ROOT / "data" / "hmm_models" / "PF00144_official.hmm"
TRAITS = R / "06_structure_and_ecology" / "structure_trait_asr_2026" / "PF00144_structure_trait_tips.tsv"
V2_ALN = R / "03_primary_trees" / "v2_anchors" / "alignments" / "PF00144.v2.hmm_out.fa"
HMM_LEN = 329
DEFAULT_REFS = [
    ("REF|AmpC|1BLS", "AmpC", "data/structures/ref_pdbs/1bls_P99.pdb", ""),
    ("REF|AmpC|1KE4", "AmpC", "data/structures/ref_pdbs/esterase_refs/1KE4.pdb", "A"),
    ("REF|R61|3PTE", "R61", "data/structures/ref_pdbs/esterase_refs/3PTE.pdb", "A"),
    ("REF|DAP|1EI5", "DAP", "data/structures/ProteinStructure/1ei5_OCHROBACTRUM_PF00144.pdb", "A"),
    ("REF|Esterase_VIII|1CI8", "Esterase_VIII", "data/structures/ref_pdbs/esterase_refs/1CI8.pdb", "A"),
    ("REF|Esterase_VIII|4IVK", "Esterase_VIII", "data/structures/ref_pdbs/esterase_refs/4IVK.pdb", "A"),
]


class OneChain(Select):
    def __init__(self, chain_id: str):
        self.chain_id = chain_id

    def accept_model(self, model):
        return model.id == 0

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        return residue.id[0] == " "

    def accept_atom(self, atom):
        return atom.get_altloc() in (" ", "A")


def write_chain(src: Path, chain: str, dst: Path) -> None:
    parser = MMCIFParser(QUIET=True) if src.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    st = parser.get_structure("s", str(src))
    chains = [c.id for c in st[0]]
    cid = chain if chain else chains[0]
    if cid not in chains:
        raise SystemExit(f"{src}: chain {cid} not found ({chains})")
    io = PDBIO()
    io.set_structure(st)
    io.save(str(dst), OneChain(cid))


def slice_to_hmm_envelope(pdb: Path) -> tuple[int, int, int]:
    """Keep the residues of the best PF00144 domain envelope (1-based, inclusive); returns (from, to, n_before)."""
    import pyhmmer
    st = PDBParser(QUIET=True).get_structure("s", str(pdb))
    residues = [r for r in st[0].get_residues() if r.id[0] == " "]
    from Bio.PDB.Polypeptide import three_to_index, index_to_one
    def one(r):
        try:
            return index_to_one(three_to_index(r.get_resname()))
        except (KeyError, ValueError):
            return "X"
    seq = "".join(one(r) for r in residues)
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.plan7.HMMFile(str(HMM)) as fh:
        hmm = fh.read()
    target = pyhmmer.easel.TextSequence(name=b"q", sequence=seq).digitize(alphabet)
    hits = next(pyhmmer.hmmsearch([hmm], [target]))
    doms = [d for h in hits for d in h.domains]
    if not doms:
        raise SystemExit(f"{pdb}: no PF00144 domain found for slicing")
    d = max(doms, key=lambda x: x.score)
    lo, hi = d.env_from, d.env_to
    keep = {id(r) for r in residues[lo - 1:hi]}

    class Keep(Select):
        def accept_residue(self, residue):
            return id(residue) in keep
    io = PDBIO()
    io.set_structure(st)
    io.save(str(pdb), Keep())
    return lo, hi, len(residues)


def ca_bfactors(pdb: Path) -> list[float]:
    out = []
    for line in pdb.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            out.append(float(line[60:66]))
    return out


def run(cmd: list[str]) -> None:
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise SystemExit(f"command failed: {' '.join(cmd)}\n{p.stdout[-2000:]}\n{p.stderr[-2000:]}")


def a2m_to_columns(a2m_row: str) -> list[int | None]:
    """Residue index (0-based, in the unaligned sequence) at every match column; None for a deletion."""
    cols, i = [], 0
    for ch in a2m_row:
        if ch == "-":
            cols.append(None)
        elif ch == ".":
            continue
        elif ch.isupper():
            cols.append(i)
            i += 1
        else:  # insert state
            i += 1
    return cols


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--foldseek", default=shutil.which("foldseek") or "foldseek")
    ap.add_argument("--hmmalign", default=shutil.which("hmmalign") or "hmmalign")
    ap.add_argument("--min-plddt", type=float, default=0.5)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    ref_tsv = OUT / "reference_structures.tsv"
    if not ref_tsv.exists():
        pd.DataFrame(DEFAULT_REFS, columns=["label", "ref_class", "file", "chain"]).to_csv(ref_tsv, sep="\t", index=False)
    refs = pd.read_csv(ref_tsv, sep="\t", keep_default_na=False, dtype=str)
    for col in ("plddt_scale", "slice"):
        if col not in refs:
            refs[col] = ""

    traits = pd.read_csv(TRAITS, sep="\t")
    viral = traits[(traits.domain == "Viral") & (~traits.qc_exclude.astype(str).isin(["True", "TRUE"]))]
    key2tip = {t.replace("|", "__"): t for t in viral.tip}
    best: dict[str, tuple[int, Path]] = {}
    for f in sorted((STRUCT / "ProteinStructure").glob("*.pdb")):
        tip = key2tip.get(re.sub(r"_\d+_\d+-\d+$", "", f.stem))
        if tip is None:
            continue
        n = len(ca_bfactors(f))
        if tip not in best or n > best[tip][0]:
            best[tip] = (n, f)

    work = Path(tempfile.mkdtemp(prefix="pf00144_3di_"))
    pdb_dir = work / "pdb"
    pdb_dir.mkdir()
    taxa = []  # (name, kind, ref_class, source, id in the Foldseek db, pLDDT scale or None, slice note)
    for i, (tip, (_, f)) in enumerate(sorted(best.items())):
        sid = f"v{i:04d}"
        shutil.copy(f, pdb_dir / f"{sid}.pdb")
        taxa.append((tip, "viral_tip", "", str(f.relative_to(ROOT)), sid, 1.0, ""))
    for i, r in enumerate(refs.itertuples()):
        sid = f"r{i:04d}"
        write_chain(ROOT / r.file, r.chain, pdb_dir / f"{sid}.pdb")
        note = ""
        if r.slice == "hmm":
            lo, hi, n = slice_to_hmm_envelope(pdb_dir / f"{sid}.pdb")
            note = f"{lo}-{hi} of {n}"
        scale = float(r.plddt_scale) if r.plddt_scale else None
        taxa.append((r.label, "reference", r.ref_class, r.file, sid, scale, note))

    db = work / "db"
    run([args.foldseek, "createdb", str(pdb_dir), str(db), "--threads", "4"])
    run([args.foldseek, "lndb", str(db) + "_h", str(db) + "_ss_h"])
    run([args.foldseek, "convert2fasta", str(db), str(work / "aa.fa")])
    run([args.foldseek, "convert2fasta", str(db) + "_ss", str(work / "3di.fa")])

    def by_id(fa: Path) -> dict[str, str]:
        d = {}
        for rec in SeqIO.parse(fa, "fasta"):
            d[re.sub(r"(\.pdb)?(_[A-Za-z0-9])?$", "", rec.id)] = str(rec.seq)
        return d
    aa, tdi = by_id(work / "aa.fa"), by_id(work / "3di.fa")

    with open(work / "q.fa", "w") as fh:
        for _, _, _, _, sid, _, _ in taxa:
            assert len(aa[sid]) == len(tdi[sid]), sid
            fh.write(f">{sid}\n{aa[sid]}\n")
    run([args.hmmalign, "--outformat", "A2M", "-o", str(work / "q.a2m"), str(HMM), str(work / "q.fa")])
    a2m = {rec.id: str(rec.seq) for rec in SeqIO.parse(work / "q.a2m", "fasta")}

    v2 = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(V2_ALN, "fasta")}
    rows, aa_out, tdi_out = [], [], []
    for name, kind, ref_class, src, sid, scale, slice_note in taxa:
        cols = a2m_to_columns(a2m[sid])
        assert len(cols) == HMM_LEN, (sid, len(cols))
        seq, ss = aa[sid], tdi[sid]
        bf = ca_bfactors(pdb_dir / f"{sid}.pdb")
        plddt = [b / scale for b in bf] if scale and len(bf) == len(seq) else None
        aa_row = "".join("-" if c is None else seq[c] for c in cols)
        ss_row = "".join("-" if c is None or (plddt is not None and plddt[c] < args.min_plddt) else ss[c] for c in cols)
        n_masked = sum(1 for c in cols if c is not None and plddt is not None and plddt[c] < args.min_plddt)
        ident = None
        if name in v2:
            both = [(a, b) for a, b in zip(aa_row, v2[name]) if a != "-" and b != "-"]
            ident = round(sum(a == b for a, b in both) / max(1, len(both)), 4)
        rows.append(dict(name=name, kind=kind, ref_class=ref_class, source=src, domain_slice=slice_note, n_residues=len(seq),
                         n_match_columns=sum(c is not None for c in cols),
                         mean_plddt=round(sum(plddt) / len(plddt), 3) if plddt else None,
                         n_3di_masked_low_plddt=n_masked, identity_to_v2_row=ident,
                         n_columns_in_v2_row=sum(ch != "-" for ch in v2[name]) if name in v2 else None))
        aa_out.append((name, aa_row))
        tdi_out.append((name, ss_row))
    for path, recs in ((OUT / "PF00144.struct.aa.fa", aa_out), (OUT / "PF00144.struct.3di.fa", tdi_out)):
        with open(path, "w") as fh:
            for n, s in recs:
                fh.write(f">{n}\n{s}\n")
    t = pd.DataFrame(rows)
    t = t.merge(traits[["tip", "architecture_state", "motif2_state", "motif3_state", "struct_best6_class", "localisation",
                        "viral_phylum", "host_group", "anchor_assignment", "anchor_supported"]].rename(columns={"tip": "name"}),
                on="name", how="left")
    t.to_csv(OUT / "PF00144.struct.taxa.tsv", sep="\t", index=False)
    shutil.rmtree(work)

    v = t[t.kind == "viral_tip"]
    print(f"taxa {len(t)}: viral tips {len(v)}, references {len(t) - len(v)}")
    print(f"match columns per row: median {t.n_match_columns.median():.0f}, min {t.n_match_columns.min()}")
    print(f"viral mean pLDDT: median {v.mean_plddt.median():.3f}, <0.7 in {(v.mean_plddt < 0.7).sum()} models; "
          f"3Di letters masked: {int(v.n_3di_masked_low_plddt.sum())}")
    print(f"identity to the v2 alignment row: median {v.identity_to_v2_row.median():.4f}, min {v.identity_to_v2_row.min():.4f}, "
          f"rows < 0.99: {(v.identity_to_v2_row < 0.99).sum()}")


if __name__ == "__main__":
    main()
