#!/usr/bin/env python3
"""Build tdg09 inputs for the giant-virus PF00144 contrasts.

Gu's type-II estimator could not be fitted on this cohort (Section 3): it is built on
the class of sites unchanged inside *both* clusters, and with 7.7 to 48.7 substitutions
per site between clusters that class is empty.  tdg09 asks the same question - has the
amino acid preferred at this site changed between the two groups - without needing that
class.  It fits site-specific amino-acid frequencies under one model shared across the
whole tree (WAG+ssF) and then under a model with one frequency vector per group
(WAG+lssF), and reports a per-site likelihood-ratio test with an FDR.

  Tamuri AU, dos Reis M, Hay AJ, Goldstein RA (2009) Identifying Changes in Selective
  Constraints: Host Shifts in Influenza.  PLoS Comput Biol 5(11): e1000564.

Two properties of the implementation, both read off the source rather than assumed,
decide that it can answer the pocket question where DIVERGE could not:

  Gaps are missing data, not deleted columns.  PhyloAlignment.loadAlignmentAtSite maps
  any state outside the twenty amino acids to state 20, which the likelihood treats as
  missing.  So all 316 columns are scorable and all 21 pocket sites are in, with no
  occupancy ladder trading cohort size for sites.

  Groups are read off a two-letter prefix on the sequence name, so a polyphyletic pool
  needs no cluster subtree.  Internal nodes are labelled by unanimity of their children
  and a branch whose ends disagree is split in half between the two models
  (LikelihoodCalculator, lines 143-153).  That is the maximal-clade rule by
  construction.

The tip-only rule cannot be expressed, for the same structural reason it could not be
expressed for DIVERGE, and the reason is worth stating because it is a property of this
whole family of methods rather than of either program.  Group membership here is a
property of the sequence, not of the branch: Analyse.validate checks every named group
against the taxon names and drops any group no tip carries
("WARNING: group(s) [Bg] unused and will be ignored"), after which internal nodes
labelled with it match nothing and the run dies.  So every internal branch must inherit
one of the tip groups, and the labelling is necessarily the clade rule.  A background
class for internal branches, which is what the tip-only HyPhy rule uses, has nowhere to
live.  This was found by giving it one and watching the program refuse.

The sensitivity therefore runs on the shallow cohort instead, as the Gu type-I panel did
when its two rules collapsed: the eight shallowest giant-virus domains against eight
bacterial and eleven phage, on 318 columns.  Two cohorts, one labelling rule.

That rule is applied here rather than left to the program, because the program's own
TreeNodeLabeller cannot finish it on a pool this polyphyletic.  Its algorithm labels a
node when all its children agree, then gives every remaining node its parent's group with
a _GS suffix - but that last pass is a single sweep, so where mixed nodes are nested, a
child whose parent is also mixed is still unlabelled when the sweep reaches it.  With 45
giant-virus tips scattered among the bacterial ones that happens, and the run dies with a
NullPointerException in printGroupChanges.  label_internal_nodes below applies the same
rule and finishes it: unanimity first, bottom-up, then the nearest labelled ancestor's
group with _GS, top-down so no ancestor is read before it is resolved.  The two-letter
prefix is what the likelihood actually keys on, so a _GS node uses its clade's model and
the branch whose ends disagree is still split half and half, exactly as published.

The root is labelled with the first group named on the command line, which is what the
program assumes for it anyway ("Assuming that root of tree is in group [...]"), and the
first group named is the test group, matching the test-versus-reference convention
Contrast-FEL uses elsewhere in this revision.

One preparation step is needed that the other analyses did not need: tdg09 wants branch
lengths optimised under an amino-acid model, and the tree in hand carries codon-model
lengths from HyPhy.  Each contrast's pruned topology is therefore re-optimised under
WAG+G4 with the topology held fixed, which is what script 75b does.

Also worth recording because it changes what a site means: tdg09 runs with
DELETE_SINGLES = true, so a residue occurring exactly once at a site is converted to
missing before the models are fitted.  On 45 giant-virus sequences that removes real
observations, and it is the published behaviour, left alone.

Run:  .pixi/envs/default/bin/python scripts/local_analysis/75_tdg09_prepare_inputs_2026.py
"""

from __future__ import annotations

import csv
import io
import re
import subprocess
import sys
from pathlib import Path

from Bio import Phylo

ROOT = Path(__file__).resolve().parents[2]
SETS = ROOT / "results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/sets"
OUT = ROOT / "results/reanalysis_2026/09_revision_panels_2026/functional_divergence/tdg09"

PREFIX = {"NCLDV": "Nc", "Phage": "Ph", "Bacterial": "Ba"}
CONTRASTS = [("NCLDV", "Bacterial"), ("NCLDV", "Phage"), ("Phage", "Bacterial")]
COHORTS = {"full": SETS / "PF00144_NCLDV_tiponly", "shallow": SETS / "PF00144_NCLDV_shallow"}

CODON_TABLE: dict[str, str] = {}


def _build_codon_table() -> None:
    bases = "TCAG"
    aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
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
    """Tip to pool.  Both branch_labels.tsv shapes are accepted: the tip-only set lists
    one row per tip, the shallow set one row per edge with an is_tip flag and quoted
    group names on the internal ones."""
    groups = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("is_tip", "TRUE").upper() != "TRUE":
                continue
            g = row["group"].strip().strip('"')
            if g:
                groups[row["hyphy_name"]] = g
    return groups


def load_tree(path: Path):
    newick = re.sub(r"\{[^}]*\}", "", path.read_text().strip())
    tree = Phylo.read(io.StringIO(newick), "newick")
    for clade in tree.get_nonterminals():
        clade.name = None
        clade.confidence = None
    return tree


def label_internal_nodes(tree, root_group: str) -> int:
    """Give every internal node a two-letter group, by TreeNodeLabeller's rule.

    Returns how many nodes needed the _GS fallback, which is the number of group-shift
    points on the tree and worth recording: it is large here because the pools are
    interleaved, and it is why the original single-sweep fallback was not enough."""
    parents = {}
    for clade in tree.find_clades(order="level"):
        for child in clade.clades:
            parents[id(child)] = clade

    label = {}
    for tip in tree.get_terminals():
        label[id(tip)] = tip.name[:2]

    # unanimity, bottom-up
    for clade in reversed(list(tree.find_clades(order="level"))):
        if clade.is_terminal():
            continue
        seen = {label[id(c)][:2] for c in clade.clades if id(c) in label}
        if len(seen) == 1:
            label[id(clade)] = seen.pop()

    # nearest labelled ancestor, top-down
    n_shift = 0
    for clade in tree.find_clades(order="level"):
        if clade.is_terminal() or id(clade) in label:
            continue
        anc = parents.get(id(clade))
        while anc is not None and id(anc) not in label:
            anc = parents.get(id(anc))
        label[id(clade)] = (label[id(anc)][:2] if anc is not None else root_group) + "_GS"
        n_shift += 1

    for clade in tree.get_nonterminals():
        clade.name = label[id(clade)]
        clade.confidence = None
    if tree.root.name is None:
        tree.root.name = root_group
    return n_shift


def induced_subtree(tree, keep: set[str]):
    sub = Phylo.read(io.StringIO(tree.format("newick")), "newick")
    for name in [t.name for t in sub.get_terminals() if t.name not in keep]:
        sub.prune(name)
    for clade in sub.get_nonterminals():
        clade.name = None
        clade.confidence = None
    return sub


def write_phylip(path: Path, seqs: dict[str, str]) -> None:
    """Sequential PHYLIP, in the shape tdg09's own example files use: a count/length
    header, then one line per sequence with the name padded out.  PAL's reader takes
    long names, so the HyPhy ids survive with their two-letter prefix."""
    n = len(seqs)
    width = len(next(iter(seqs.values())))
    pad = max(len(k) for k in seqs) + 4
    with open(path, "w") as fh:
        fh.write(f"{n} {width}\n")
        for k, v in seqs.items():
            fh.write(f"{k.ljust(pad)}{v}\n")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)

    manifest = []
    for cohort, set_dir in COHORTS.items():
        codon = read_fasta(set_dir / "codon.fna")
        protein = {k: translate(v) for k, v in codon.items()}
        groups = read_groups(set_dir / "branch_labels.tsv")
        tree = load_tree(set_dir / "tree.nwk")
        n_col = len(next(iter(protein.values())))

        for a, b in CONTRASTS:
            tag = f"{PREFIX[a]}v{PREFIX[b]}"
            d = OUT / cohort / tag
            d.mkdir(parents=True, exist_ok=True)

            tips = [s for s in protein if groups.get(s) in (a, b)]
            rename = {s: f"{PREFIX[groups[s]]}_{s}" for s in tips}

            aln = {rename[s]: protein[s] for s in tips}
            write_phylip(d / "aln.phy", aln)
            with open(d / "aln.faa", "w") as fh:  # the branch-length step reads FASTA
                for k, v in aln.items():
                    fh.write(f">{k}\n{v}\n")

            sub = induced_subtree(tree, set(tips))
            for t in sub.get_terminals():
                t.name = rename[t.name]
            (d / "topology.nwk").write_text(sub.format("newick"))

            manifest.append(
                dict(
                    cohort=cohort,
                    contrast=tag,
                    group_a=a,
                    group_b=b,
                    prefix_a=PREFIX[a],
                    prefix_b=PREFIX[b],
                    n_a=sum(1 for s in tips if groups[s] == a),
                    n_b=sum(1 for s in tips if groups[s] == b),
                    n_seq=len(tips),
                    n_columns=n_col,
                    dir=str(d.relative_to(ROOT)),
                )
            )
            print(f"[{cohort}/{tag}] {len(tips)} sequences, {n_col} columns")

    with open(OUT / "tdg09_contrasts.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0]), delimiter="\t")
        w.writeheader()
        w.writerows(manifest)

    # Branch lengths under an amino-acid model, topology fixed.
    rscript = ROOT / "scripts/local_analysis/75b_tdg09_optimise_branch_lengths_2026.R"
    print(f"\noptimising branch lengths under WAG+G4 ({rscript.name}) ...", flush=True)
    r = subprocess.run(["Rscript", str(rscript)], cwd=str(ROOT))
    if r.returncode != 0:
        sys.stderr.write("branch-length optimisation failed; inputs are incomplete\n")
        return r.returncode

    # Labels go on the optimised trees, not the input topologies, so that nothing the
    # branch-length step does to the node set can silently detach a label from its node.
    print("\nlabelling internal nodes ...")
    shifts = {}
    for row in manifest:
        d = ROOT / row["dir"]
        tree = Phylo.read(d / "tree_opt.nwk", "newick")
        n_shift = label_internal_nodes(tree, row["prefix_a"])
        (d / "tree_clade.nwk").write_text(tree.format("newick"))
        shifts[(row["cohort"], row["contrast"])] = n_shift
        n_int = len(tree.get_nonterminals())
        print(f"[{row['cohort']}/{row['contrast']}] {n_int} internal nodes, "
              f"{n_shift} needed the group-shift fallback")

    for row in manifest:
        row["n_group_shift_nodes"] = shifts[(row["cohort"], row["contrast"])]
    with open(OUT / "tdg09_contrasts.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0]), delimiter="\t")
        w.writeheader()
        w.writerows(manifest)

    print("inputs ready in", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
