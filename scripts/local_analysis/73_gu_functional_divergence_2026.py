#!/usr/bin/env python3
"""Gu-style site-specific functional divergence for the giant-virus PF00144 cohort.

Contrast-FEL has already asked whether the giant-virus copies differ from their
bacterial and phage relatives *in dN/dS*, site by site, on this exact alignment and
tree.  It answered no in the pocket: zero of the twenty-one sites within 10 A of the
catalytic serine differ, under either branch-tagging rule.  This script asks the same
spatial question with a statistic Contrast-FEL cannot see.

Gu's framework tests for a *rearrangement of constraint* between two clusters rather
than for functional change itself, and splits it in two:

  type-I  (Gu 1999, MBE 16:1664)  a site is highly constrained in one cluster and free
          in the other.  Two states: under F0 the site's evolutionary rate in the two
          clusters is one and the same gamma draw, so per-site substitution counts are
          maximally correlated; under F1 the two rates are drawn independently.  The
          coefficient theta_I is P(F1).  DIVERGE reports it twice, as the moment
          estimator 1 - r_X/r_max and as a mixture maximum likelihood with an LRT.

  type-II (Gu 2006, MBE 23:1937)  both clusters are conserved, but conserved on
          residues of different physicochemical class.  This is the dimension a dN/dS
          method is blind to: dN/dS can be unchanged while the amino-acid property at a
          site is systematically swapped.  Amino acids fall in four classes (KRH / DE /
          STNQCGP / AILMFWVY); each cluster's ancestral sequence is inferred and every
          site scored identical / same-class / different-class; theta_II is the excess of
          sites frozen inside both clusters yet frozen on different residues, over what a
          homogeneous gamma-rate process predicts.

Enzymologically the signature that would mean "changed substrate" is type-II sites
*clustered around the pocket* with the catalytic residues untouched.  Constraint
rearrangement spread evenly over the distal scaffold means something else - fold
stability, an oligomeric interface, a protein interaction - not a new substrate.  So
the result that matters here is not theta but where the high-posterior sites sit.

THE GAP PROBLEM, AND WHY THIS SCRIPT SWEEPS OCCUPANCY
-----------------------------------------------------
DIVERGE deletes any alignment column carrying a gap or an X in *any* loaded sequence
(src/*/sequence.cpp, clean_gaps).  On the 90-sequence, 316-codon giant-virus set that
leaves 57 columns, and - fatally for this question - only *one* of the twenty-one
pocket sites.  Individually the giant-virus domains are not especially gappy (186 to
309 of 316 codons occupied); it is the union of forty-five different gap patterns that
empties the alignment.  A single run on the full cohort therefore cannot answer the
pocket question at all.  That is not a negative result, it is no measurement, and it is
not reported as one.

So the test is run over a pre-specified ladder of per-sequence occupancy thresholds -
60, 70, 80 and 90 percent of the 316 columns, applied symmetrically to all three pools.
Raising the threshold trades cohort size for scored sites: at 90 percent the giant-virus
cluster is down to a dozen domains but all twenty-one pocket sites are scored.  The
ladder is reported whole rather than cut at one point, so the trade-off is visible and
the stability of the answer across it can be judged.

A NOTE ON THE TWO BRANCH-TAGGING RULES
--------------------------------------
The rest of this revision reports every selection row twice, under the tip-only rule and
under the maximal-clade rule.  That sensitivity does not exist for this method and is not
faked here.  Gu's test is defined on *clusters of sequences*; the two tagging rules assign
these 90 sequences to the same three pools, residue for residue (verified against both
branch_labels.tsv files).  They differ only in whether 22 giant-virus internal branches
carry a tag, which is a HyPhy input and not a DIVERGE one.  The method therefore has one
answer, not two.

Run under the DIVERGE 4.1 environment, not the project pixi environment:
    ~/.local/share/diverge4-venv/bin/python scripts/local_analysis/73_gu_functional_divergence_2026.py
See results/.../functional_divergence/ENVIRONMENT.md for how that environment was built.
"""

from __future__ import annotations

import csv
import io
import os
import re
import sys
from pathlib import Path

import pandas as pd
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[2]
SETS = ROOT / "results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/sets"
SET_DIR = SETS / "PF00144_NCLDV_tiponly"
CLADE_SET_DIR = SETS / "PF00144_NCLDV"
# The shallow set is the same construction the rest of this revision uses for a
# saturation sensitivity: 27 sequences from the least-divergent clade carrying both
# pools, tree length 35.5 against 132.2 for the full set.  It is run here for a
# specific reason, not for symmetry: the type-II estimator is built on the class of
# sites that are unchanged inside *both* clusters, and on a tree this deep that class
# can be empty, which makes theta_II inestimable rather than zero.  If the shallow set
# has a non-empty class, type-II has somewhere to be measured.
SHALLOW_SET_DIR = SETS / "PF00144_NCLDV_shallow"
OUT_DIR = ROOT / "results/reanalysis_2026/09_revision_panels_2026/functional_divergence"
WORK_DIR = OUT_DIR / "diverge_inputs"

# Pre-specified before any result was looked at; see the module docstring.
OCCUPANCY_THRESHOLDS = [0.60, 0.70, 0.80, 0.90]
POOLS = ["NCLDV", "Phage", "Bacterial"]
PAIRS = [("NCLDV", "Bacterial"), ("NCLDV", "Phage"), ("Phage", "Bacterial")]
MIN_CLUSTER_SIZE = 4  # DIVERGE needs a cluster tree of depth >= 3

CODON_TABLE = {}


def _build_codon_table() -> None:
    bases = "TCAG"
    aas = (
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    )
    i = 0
    for b1 in bases:
        for b2 in bases:
            for b3 in bases:
                CODON_TABLE[b1 + b2 + b3] = aas[i]
                i += 1


_build_codon_table()


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def translate(nt: str) -> str:
    """Codon alignment -> protein.  Gaps stay gaps; anything unreadable becomes X,
    which DIVERGE treats exactly as a gap."""
    out = []
    for i in range(0, len(nt), 3):
        cod = nt[i : i + 3].upper()
        if cod == "---":
            out.append("-")
        elif "-" in cod or len(cod) < 3:
            out.append("X")
        else:
            aa = CODON_TABLE.get(cod, "X")
            out.append("X" if aa == "*" else aa)
    return "".join(out)


def read_groups(path: Path) -> dict[str, str]:
    """tip -> pool, from the tip-only branch_labels.tsv."""
    groups = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            groups[row["hyphy_name"]] = row["group"]
    return groups


def read_groups_clade(path: Path) -> dict[str, str]:
    """tip -> pool, from the clade-rule branch_labels.tsv (edge table)."""
    groups = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["is_tip"] == "TRUE":
                groups[row["hyphy_name"]] = row["group"].strip('"')
    return groups


def load_tree(path: Path):
    newick = path.read_text().strip()
    newick = re.sub(r"\{[^}]*\}", "", newick)  # drop HyPhy {POOL} tags
    tree = Phylo.read(io.StringIO(newick), "newick")
    for clade in tree.get_nonterminals():
        clade.name = None  # DIVERGE's parser wants bare internal nodes
        clade.confidence = None
    return tree


def induced_subtree(tree, keep: set[str]):
    """The subtree the kept tips induce, with path lengths preserved.

    For a pool whose tips are scattered over the tree - which is the case for the
    giant-virus copies, and the reason the clade rule exists at all - the induced
    subtree necessarily absorbs internal path length that is shared with the other
    pool.  That inflates both clusters' substitution counts in a *correlated* way,
    which pushes theta_I down, not up: the construction is conservative for a positive
    finding and cannot manufacture one.  It is reported as a limitation.
    """
    sub = Phylo.read(io.StringIO(tree.format("newick")), "newick")
    drop = [t.name for t in sub.get_terminals() if t.name not in keep]
    for name in drop:
        sub.prune(name)
    for clade in sub.get_nonterminals():
        clade.name = None
        clade.confidence = None
    return sub


def write_newick(tree, path: Path) -> None:
    path.write_text(tree.format("newick"))


def occupancy(protein: dict[str, str]) -> dict[str, float]:
    return {
        k: sum(1 for c in v if c not in "-X") / len(v) for k, v in protein.items()
    }


def main() -> int:
    try:
        from diverge import Gu99, Type2
    except ImportError:
        sys.stderr.write(
            "diverge is not importable.  Run this script with the DIVERGE 4.1 "
            "interpreter, not the project pixi python; see the module docstring.\n"
        )
        return 2

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    codon = read_fasta(SET_DIR / "codon.fna")
    protein = {k: translate(v) for k, v in codon.items()}
    n_col = len(next(iter(protein.values())))
    groups = read_groups(SET_DIR / "branch_labels.tsv")

    # The tagging-rule claim in the docstring, checked rather than asserted.
    clade_groups = read_groups_clade(CLADE_SET_DIR / "branch_labels.tsv")
    tagging_identical = clade_groups == groups
    if not tagging_identical:
        sys.stderr.write(
            "WARNING: the two tagging rules do NOT assign the same tips to the same "
            "pools.  The single-answer claim in this script's header no longer holds; "
            "re-read it before using these results.\n"
        )

    summary_rows: list[dict] = []
    site_rows: list[dict] = []

    run_set("full", SET_DIR, groups, protein, summary_rows, site_rows, Gu99, Type2)

    # Shallow sensitivity, for the reason given beside SHALLOW_SET_DIR above.
    sh_codon = read_fasta(SHALLOW_SET_DIR / "codon.fna")
    sh_protein = {k: translate(v) for k, v in sh_codon.items()}
    sh_groups = read_groups_clade(SHALLOW_SET_DIR / "branch_labels.tsv")
    run_set(
        "shallow", SHALLOW_SET_DIR, sh_groups, sh_protein,
        summary_rows, site_rows, Gu99, Type2,
    )

    pd.DataFrame(summary_rows).to_csv(
        OUT_DIR / "Gu_FunctionalDivergence_DIVERGE_Summary_2026.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(site_rows).to_csv(
        OUT_DIR / "Gu_FunctionalDivergence_DIVERGE_Sites_2026.tsv",
        sep="\t",
        index=False,
    )
    with open(OUT_DIR / "Gu_FunctionalDivergence_RunNotes_2026.txt", "w") as fh:
        fh.write(
            "Gu type-I / type-II functional divergence, PF00144 giant-virus cohort\n"
            f"primary set: {SET_DIR.relative_to(ROOT)}\n"
            f"shallow set: {SHALLOW_SET_DIR.relative_to(ROOT)}\n"
            f"primary alignment: {len(protein)} sequences, {n_col} columns "
            "(translated from codon.fna)\n"
            f"tagging rules assign identical tip->pool maps: {tagging_identical}\n"
            "occupancy thresholds: "
            + ", ".join(f"{t:.2f}" for t in OCCUPANCY_THRESHOLDS)
            + "\n"
            "DIVERGE deletes any column gapped or X in any loaded sequence, so the\n"
            "number of scored sites is set by the union of gap patterns, not by any\n"
            "single sequence.\n"
        )
    print("wrote", OUT_DIR)
    return 0


def run_set(
    set_label: str,
    set_dir: Path,
    groups: dict[str, str],
    protein: dict[str, str],
    summary_rows: list[dict],
    site_rows: list[dict],
    Gu99,
    Type2,
) -> None:
    n_col = len(next(iter(protein.values())))
    occ = occupancy(protein)
    tree = load_tree(set_dir / "tree.nwk")

    for thr in OCCUPANCY_THRESHOLDS:
        tag = f"{set_label}_occ{int(round(thr * 100))}"
        kept = {s for s, o in occ.items() if o >= thr}
        by_pool = {p: sorted(s for s in kept if groups.get(s) == p) for p in POOLS}
        run_dir = WORK_DIR / tag
        run_dir.mkdir(parents=True, exist_ok=True)

        if any(len(by_pool[p]) < MIN_CLUSTER_SIZE for p in POOLS):
            for a, b in PAIRS:
                summary_rows.append(
                    dict(
                        set_label=set_label,
                        occupancy_threshold=thr,
                        cluster_a=a,
                        cluster_b=b,
                        n_a=len(by_pool[a]),
                        n_b=len(by_pool[b]),
                        status="skipped_cluster_too_small",
                    )
                )
            continue

        aln_path = run_dir / "pools.aln"
        with open(aln_path, "w") as fh:
            for p in POOLS:
                for s in by_pool[p]:
                    fh.write(f">{s}\n{protein[s]}\n")

        tree_paths = {}
        for p in POOLS:
            tp = run_dir / f"{p}.tree"
            write_newick(induced_subtree(tree, set(by_pool[p])), tp)
            tree_paths[p] = tp

        for a, b in PAIRS:
            row = dict(
                set_label=set_label,
                occupancy_threshold=thr,
                cluster_a=a,
                cluster_b=b,
                n_a=len(by_pool[a]),
                n_b=len(by_pool[b]),
                n_columns_total=n_col,
            )
            # Gu99: type-I
            try:
                g = Gu99(
                    str(aln_path),
                    str(tree_paths[a]),
                    str(tree_paths[b]),
                    cluster_name=[a, b],
                )
                gs = g.summary if isinstance(g.summary, pd.DataFrame) else g.summary()
                gr = g.results if isinstance(g.results, pd.DataFrame) else g.results()
                col = gs.columns[0]
                row["n_sites_scored"] = int(len(gr))
                for k in gs.index:
                    row["typeI_" + str(k).replace(" ", "_")] = float(gs.loc[k, col])
                for pos, val in gr[gr.columns[0]].items():
                    site_rows.append(
                        dict(
                            set_label=set_label,
                            occupancy_threshold=thr,
                            cluster_a=a,
                            cluster_b=b,
                            statistic="type_I",
                            aln_column=int(pos),
                            posterior=float(val),
                        )
                    )
                row["typeI_status"] = "ok"
            except Exception as exc:  # DIVERGE raises RuntimeError on degenerate fits
                row["typeI_status"] = f"failed: {type(exc).__name__}: {exc}"

            # Type2: type-II
            try:
                t = Type2(
                    str(aln_path),
                    str(tree_paths[a]),
                    str(tree_paths[b]),
                    cluster_name=[a, b],
                )
                ts = t.summary if isinstance(t.summary, pd.DataFrame) else t.summary()
                tr = t.results if isinstance(t.results, pd.DataFrame) else t.results()
                col = ts.columns[0]
                for k in ts.index:
                    row["typeII_" + str(k).replace(" ", "_")] = float(ts.loc[k, col])
                for pos, val in tr[tr.columns[0]].items():
                    site_rows.append(
                        dict(
                            set_label=set_label,
                            occupancy_threshold=thr,
                            cluster_a=a,
                            cluster_b=b,
                            statistic="type_II",
                            aln_column=int(pos),
                            posterior=float(val),
                        )
                    )
                row["typeII_status"] = "ok"
            except Exception as exc:
                row["typeII_status"] = f"failed: {type(exc).__name__}: {exc}"

            row["status"] = "ok"
            summary_rows.append(row)
            print(
                f"[{tag}] {a} vs {b}: n={len(by_pool[a])}/{len(by_pool[b])} "
                f"sites={row.get('n_sites_scored', 'NA')} "
                f"thetaI={row.get('typeI_ThetaML', float('nan')):.4f} "
                f"thetaII={row.get('typeII_Theta-II', float('nan')):.4f}",
                flush=True,
            )


if __name__ == "__main__":
    raise SystemExit(main())
