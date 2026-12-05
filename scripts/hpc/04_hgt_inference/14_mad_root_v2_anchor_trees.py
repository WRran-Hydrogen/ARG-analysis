#!/usr/bin/env python3
"""MAD rooting of the v2 anchor trees (results/reanalysis_2026/03_primary_trees/v2_anchors/trees/<PF>/<PF>.v2.hmm_out.treefile).

The sister-PRE outgroup is not monophyletic in these trees (as in the primary hmm_out trees), so the
primary-tree convention is followed instead: drop the outgroup tips, then root the ingroup (anchors kept)
with the same exact MAD implementation as 01_hgt_inference.root_mad. Writes <PF>.v2.mad_rooted.treefile
next to the input, with SH-aLRT/UFBoot labels, and prints the MAD score and RAI.

Usage: python 14_mad_root_v2_anchor_trees.py <results/reanalysis_2026/03_primary_trees/v2_anchors dir> <dir with <PF>_outgroup.txt>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
hgt = __import__("01_hgt_inference")

base, og_dir = Path(sys.argv[1]), Path(sys.argv[2])
for fam in ("PF00144", "PF00905", "PF13354"):
    src = base / "trees" / fam / f"{fam}.v2.hmm_out.treefile"
    og = hgt.read_outgroup_ids(og_dir / f"{fam}_outgroup.txt")
    t = hgt.Tree(src.read_text().strip(), parser=1)
    names = [lf.name for lf in t.leaves()]
    keep = [n for n in names if n not in og]
    t.prune(keep, preserve_branch_length=True)
    rooted, meta = hgt.root_mad(t.write(parser=1))
    out = base / "trees" / fam / f"{fam}.v2.mad_rooted.treefile"
    hgt.write_rooted_treefile(rooted, out)
    print(fam, f"dropped_outgroup={len(names) - len(keep)}", f"tips={len(keep)}", meta, out)
