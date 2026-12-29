#!/usr/bin/env python
# =============================================================================
# Where do the giant-virus PF00144 copies sit relative to their hosts' own?
#
# Script 69 answers the provenance question with pairwise scores: every one of
# the 45 giant-virus domains is closer to a bacterial domain than to any of the
# 83 host hits. A pairwise score is one sequence against one sequence, so it
# can be right about similarity and still wrong about history - two sequences
# can be each other's best hit without being each other's closest relatives on
# a tree that uses every site at once. This script asks the same question
# topologically, on the joint tree script 69 builds, and it also settles two
# things a score cannot:
#
#   contamination   Acanthamoeba eats bacteria and its assembly is 77.6%
#                   complete, so its eleven hits could be bacterial contigs
#                   rather than amoebal genes. A contaminant sits among
#                   bacteria with a short branch to one of them. A real
#                   eukaryotic gene sits with other eukaryotes, and - the
#                   decisive form - with eukaryotes from other supergroups.
#                   The composition of each maximal all-eukaryote clade is
#                   printed for exactly this reason.
#
#   exchange        a eukaryotic tip nested inside the viral part of the tree
#                   would be a candidate virus-to-host transfer, and a viral
#                   tip inside the eukaryotic part a host-to-virus one. Both
#                   directions are counted, each with the support of the node
#                   that places it, because at this family's identity levels
#                   an unsupported placement is not a finding.
#
# Reports support as SH-aLRT / UFBoot, in that order, and leans on SH-aLRT:
# the bootstrap analysis of this alignment does not converge (IQ-TREE says so
# in its own log), which is itself the expected behaviour for a family whose
# deep relationships are unresolved, and means the UFBoot column should be
# read as the more optimistic of the two.
#
# Reads only the tree script 69 wrote. Writes one table beside it.
# =============================================================================

import collections
import csv
import os
import re
import sys

sys.setrecursionlimit(20000)

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIR = os.path.join(REPO, "results/reanalysis_2026/09_revision_panels_2026/euk_host_homologs")
TREE = os.path.join(OUT_DIR, "tree", "joint_tree.treefile")


class Node:
    __slots__ = ("children", "name", "label")

    def __init__(self):
        self.children, self.name, self.label = [], None, None


def parse_newick(text):
    """Enough Newick for IQ-TREE's output: internal labels are 'alrt/ufboot'."""
    tokens = re.findall(r"\(|\)|,|[^(),:;]+|:[-\d.eE+]+|;", text)
    root = Node()
    cur, stack, expect_label = root, [], False
    for t in tokens:
        if t == "(":
            n = Node(); cur.children.append(n); stack.append(cur); cur = n; expect_label = False
        elif t == ",":
            cur = stack[-1]; n = Node(); cur.children.append(n); cur = n; expect_label = False
        elif t == ")":
            cur = stack.pop(); expect_label = True
        elif t.startswith(":") or t == ";":
            expect_label = False
        elif expect_label:
            cur.label = t; expect_label = False
        else:
            cur.name = t
    return root


def tips(n):
    if not n.children:
        return [n.name] if n.name else []
    out = []
    for c in n.children:
        out += tips(c)
    return out


def support(n):
    if n is None or not n.label:
        return (None, None)
    m = re.match(r"^([\d.]+)/([\d.]+)$", n.label)
    return (float(m.group(1)), float(m.group(2))) if m else (None, None)


def group_of(tip):
    return tip.split("__")[0]


def maximal_clades(root, want):
    """Largest clades whose tips are all of one group, with >1 tip."""
    found = []

    def walk(n):
        tl = [x for x in tips(n) if x]
        if not tl:
            return
        if {group_of(x) for x in tl} == {want} and len(tl) > 1:
            found.append((n, tl))
            return
        for c in n.children:
            walk(c)

    walk(root)
    return found


def main():
    if not os.path.exists(TREE):
        sys.exit(f"tree not found: {TREE}\nrun script 69 without --skip-tree first")
    root = parse_newick(open(TREE).read().strip())
    all_tips = [t for t in tips(root) if t]
    counts = collections.Counter(group_of(t) for t in all_tips)
    print(f"tips: {len(all_tips)}  {dict(counts)}")

    parent, by_name = {}, {}

    def index(n):
        if n.name:
            by_name[n.name] = n
        for c in n.children:
            parent[id(c)] = n
            index(c)

    index(root)

    def sisters(tip):
        n = by_name[tip]
        p = parent.get(id(n))
        if p is None:
            return None, []
        return p, [x for c in p.children if c is not n for x in tips(c) if x]

    rows = []

    # --- where each giant-virus tip sits -------------------------------------
    comp = collections.Counter()
    near_euk = []
    for t in all_tips:
        if group_of(t) != "NCLDV":
            continue
        p, sib = sisters(t)
        if p is None:
            continue
        cc = collections.Counter(group_of(x) for x in sib)
        # a sister group that holds every other tip means the tip hangs off the
        # root and is unplaced, not placed next to anything
        unplaced = len(sib) >= len(all_tips) - 2
        comp["unplaced (root-adjacent)" if unplaced else tuple(sorted(cc))] += 1
        if "Euk" in cc and not unplaced:
            a, u = support(p)
            near_euk.append((t, dict(cc), a, u))
    print("\nsister-group composition of the giant-virus tips:")
    for k, v in comp.most_common():
        print(f"  {v:3d}  {k}")
    print(f"\ngiant-virus tips placed next to a eukaryote: {len(near_euk)}")
    for t, cc, a, u in near_euk:
        print(f"  {t:<22} sister={cc}  SH-aLRT {a} / UFBoot {u}")
        rows.append(dict(observation="viral tip sister to eukaryote", tip=t,
                         sister=str(cc), sh_alrt=a, ufboot=u))

    # --- contamination check -------------------------------------------------
    euk_clades = maximal_clades(root, "Euk")
    covered = sum(len(t) for _, t in euk_clades)
    n_euk = counts["Euk"]
    print(f"\nmaximal all-eukaryote clades: {len(euk_clades)}, "
          f"covering {covered} of {n_euk} eukaryotic tips")
    for n, tl in sorted(euk_clades, key=lambda kt: -len(kt[1])):
        orgs = collections.Counter(x.split("__")[1] for x in tl)
        a, u = support(n)
        print(f"  {len(tl):3d} tips  SH-aLRT {a} / UFBoot {u}   {dict(orgs)}")
        rows.append(dict(observation="maximal all-eukaryote clade", tip=f"{len(tl)} tips",
                         sister=str(dict(orgs)), sh_alrt=a, ufboot=u))

    # --- the other direction -------------------------------------------------
    inside = []
    for t in all_tips:
        if group_of(t) != "Euk":
            continue
        p, sib = sisters(t)
        if p is None or not sib:
            continue
        if all(group_of(x) in ("NCLDV", "Phage") for x in sib):
            a, u = support(p)
            inside.append((t, collections.Counter(group_of(x) for x in sib), a, u))
    print(f"\neukaryotic tips whose sister group is entirely viral: {len(inside)}")
    for t, cc, a, u in inside:
        print(f"  {t:<42} sister={dict(cc)}  SH-aLRT {a} / UFBoot {u}")
        rows.append(dict(observation="eukaryotic tip sister to virus only", tip=t,
                         sister=str(dict(cc)), sh_alrt=a, ufboot=u))

    with open(os.path.join(OUT_DIR, "Joint_Tree_Placements_2026.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t",
                           fieldnames=["observation", "tip", "sister", "sh_alrt", "ufboot"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"\nwrote {os.path.join(OUT_DIR, 'Joint_Tree_Placements_2026.tsv')}")


if __name__ == "__main__":
    main()
