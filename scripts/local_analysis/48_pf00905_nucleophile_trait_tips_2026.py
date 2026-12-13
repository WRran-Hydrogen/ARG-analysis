#!/usr/bin/env python3
"""Where did the PF00905 pseudo-PBPs lose the catalytic nucleophile: before or after the transfer?

The pseudo-PBPs of Section 4.9 item 8 are viral PF00905 domains that keep the PBP fold but fail the
catalytic-motif test. This script prepares the data needed to decide whether the viral lineages lost
the SXXK nucleophile themselves, after acquiring an intact bacterial gene, or acquired a bacterial
gene in which it was already gone. It does three things:

  1. Scores the nucleophile motif (HMM match states 44-47, the `SXXK` window of Section 2.4) for
     *every* sequence in both pools -- all 14,339 bacterial nr85 representatives and all 1,242
     curated viral domains -- from one hmmalign A2M grid, so the viral rate has a bacterial
     background to be compared with rather than an assumption.
  2. Writes the per-tip trait table of the PF00905 primary tree for the ancestral-state
     reconstruction (script 49), in the format script 41 uses for PF00144.
  3. Selects the sequences for a donor tree (script 50) that, unlike the primary tree, *contains*
     the bacterial sequences which have themselves lost the nucleophile -- without them the
     reconstruction cannot place a bacterial loss even if one happened, and the "acquired already
     pseudo" hypothesis would be rejected by sampling rather than by evidence.

A gap in the motif window is not read as a loss unless the domain is present on both sides of it:
`state` is `lost_deletion` only when the 10 match states either side are at least 80% occupied,
and `NA_truncated` otherwise. Truncated slices are missing data, not pseudo-PBPs.

Usage: 48_pf00905_nucleophile_trait_tips_2026.py
Writes results/reanalysis_2026/06_structure_and_ecology/pseudo_pbp_origin_2026/.
"""
import os
import re
import subprocess
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = os.path.join(ROOT, "results", "reanalysis_2026")
OUT = os.path.join(R, "06_structure_and_ecology", "pseudo_pbp_origin_2026")
HMM = os.path.join(ROOT, "data", "hmm_models", "PF00905_official.hmm")
BACT_FAA = os.path.join(ROOT, "data", "curated_2026", "PF00905_bacterial_nr85_dom.faa")
VIR_FAA = os.path.join(ROOT, "data", "curated_2026", "PF00905_viral_dom.faa")
TREE = os.path.join(R, "03_primary_trees", "PF00905.primary.rooted.treefile")
TIPST = os.path.join(R, "06_structure_and_ecology", "asr_architecture", "PF00905_tip_states.tsv")
FUNC = os.path.join(R, "06_structure_and_ecology", "functional_hypothesis_2026",
                    "Viral_SBL_Functional_Hypotheses_2026.tsv")
BCAT = os.path.join(R, "01_curation_and_context", "Final_Bacterial_TripleSource_Catalog.tsv")
ANCH = os.path.join(R, "03_primary_trees", "v2_anchors", "analysis", "v2_tip_assignments.tsv")
OUTGRP = os.path.join(R, "03_primary_trees", "PF00905_outgroup.txt")

HMM_LEN = 300
M1 = (44, 47)            # SXXK window, 1-based HMM match states (Section 2.4)
FLANK = 10               # match states scored either side of the window
FLANK_MIN = 0.80         # below this the window is unscoreable, not lost
HMMALIGN = os.path.join(ROOT, ".pixi", "envs", "default", "bin", "hmmalign")
BLASTP = os.path.join(ROOT, ".pixi", "envs", "default", "bin", "blastp")
MAKEDB = os.path.join(ROOT, ".pixi", "envs", "default", "bin", "makeblastdb")
NEIGH = 10               # bacterial neighbours BLAST returns per focal sequence
KEEP_NEIGH = 5           # of those, how many are kept as donor-tree tips
PER_CLUSTER = 3          # viral sequences kept per mmseqs85 cluster of a loss lineage


def run(cmd, **kw):
    print("  $", " ".join(str(c) for c in cmd[:6]), "...", flush=True)
    subprocess.run([str(c) for c in cmd], check=True, **kw)


def read_fasta(path):
    recs, sid, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if sid is not None:
                    recs[sid] = "".join(buf)
                sid, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if sid is not None:
        recs[sid] = "".join(buf)
    return recs


def match_states(a2m):
    """A2M -> the HMM match-state string (uppercase residues and '-' deletions only)."""
    return {k: "".join(c for c in v if c.isupper() or c == "-") for k, v in a2m.items()}


def align(faa, cache):
    if not os.path.exists(cache):
        run([HMMALIGN, "--amino", "--outformat", "A2M", "--trim", HMM, faa],
            stdout=open(cache, "w"))
    ms = match_states(read_fasta(cache))
    bad = {k: len(v) for k, v in ms.items() if len(v) != HMM_LEN}
    if bad:
        sys.exit(f"{cache}: {len(bad)} sequences are not {HMM_LEN} match states, e.g. {list(bad)[:3]}")
    return ms


def score(ms):
    """state, the motif window, and the occupancy of its flanks."""
    a, b = M1
    win = ms[a - 1:b]
    flank = ms[max(0, a - 1 - FLANK):a - 1] + ms[b:b + FLANK]
    focc = sum(1 for c in flank if c != "-") / len(flank)
    if win[0] == "S" and win[-1] == "K":
        st = "SxxK"
    elif "-" not in win:
        st = "lost_substitution"
    elif focc >= FLANK_MIN:
        st = "lost_deletion"
    else:
        st = "NA_truncated"
    return st, win, round(focc, 3)


def scored_frame(ms, pool):
    rows = []
    for k, v in ms.items():
        st, win, focc = score(v)
        rows.append(dict(id=k, pool=pool, nucleophile_state=st, motif1=win, flank_occupancy=focc))
    d = pd.DataFrame(rows)
    d["nucleophile_lost"] = d.nucleophile_state.str.startswith("lost")
    d["scoreable"] = d.nucleophile_state != "NA_truncated"
    return d


def main():
    os.makedirs(OUT, exist_ok=True)
    aln_dir = os.path.join(OUT, "alignments")
    os.makedirs(aln_dir, exist_ok=True)

    print("[1/4] aligning both pools to the PF00905 HMM", flush=True)
    bms = align(BACT_FAA, os.path.join(aln_dir, "bacterial_nr85.a2m"))
    vms = align(VIR_FAA, os.path.join(aln_dir, "viral_all.a2m"))
    bac = scored_frame(bms, "bacterial_nr85")
    vir = scored_frame(vms, "viral_curated")
    both = pd.concat([bac, vir], ignore_index=True)
    both.to_csv(os.path.join(OUT, "PF00905_Nucleophile_States_2026.tsv"), sep="\t", index=False)

    # --- background rates, sequence level and cluster level ---
    func = pd.read_csv(FUNC, sep="\t")
    func = func[func.family == "PF00905"]
    bcat = pd.read_csv(BCAT, sep="\t", low_memory=False).set_index("uid")
    vmain = vir[vir.id.isin(set(func.uid))].merge(
        func[["uid", "mmseqs85_cluster_id", "viral_phylum", "architecture_class", "pseudo_PBP",
              "functional_hypothesis", "fold_call", "maxqTM_PBP", "consensus_localisation"]],
        left_on="id", right_on="uid", how="left")
    bac2 = bac.join(bcat[["mmseqs85_cluster_id", "phylum", "in_bacterial_prophage",
                          "is_viral_contig_in_genome", "hmm_cov"]], on="id")

    def rates(d, label):
        s = d[d.scoreable]
        cl = s.groupby("mmseqs85_cluster_id").nucleophile_lost.mean()
        return dict(set=label, n=len(d), n_scoreable=len(s), n_truncated=int((~d.scoreable).sum()),
                    n_lost=int(s.nucleophile_lost.sum()),
                    pct_lost_sequence=round(100 * s.nucleophile_lost.mean(), 2),
                    n_clusters=len(cl), n_clusters_lost=int((cl > 0.5).sum()),
                    pct_lost_cluster=round(100 * (cl > 0.5).mean(), 2))

    bg = pd.DataFrame([rates(bac2, "bacterial_nr85"), rates(vmain, "viral_main_text")])
    bg.to_csv(os.path.join(OUT, "PF00905_Nucleophile_Background_2026.tsv"), sep="\t", index=False)
    print(bg.to_string(index=False))
    bl = bac2[bac2.nucleophile_lost]
    bl.to_csv(os.path.join(OUT, "PF00905_Bacterial_Nucleophile_Losses_2026.tsv"), sep="\t", index=False)
    print(f"\n  bacterial loss-carriers: {len(bl)}; phyla {bl.phylum.value_counts().head(6).to_dict()}")
    print(f"  prophage-flagged {int(bl.in_bacterial_prophage.fillna(False).astype(bool).sum())}, "
          f"viral-contig-flagged {int(bl.is_viral_contig_in_genome.fillna(False).astype(bool).sum())}")

    # --- per-tip trait table of the primary tree ---
    print("\n[2/4] per-tip traits of the PF00905 primary tree", flush=True)
    tips = sorted(set(re.findall(r'[(,]([^(),:]+):', open(TREE).read())))
    ts = pd.read_csv(TIPST, sep="\t")
    if set(ts.tip) != set(tips):
        sys.exit("tip_states and the primary tree disagree on the tip set")
    allms = dict(bms)
    allms.update(vms)
    miss = [t for t in tips if t not in allms]
    if miss:
        sys.exit(f"{len(miss)} tree tips are in neither pool alignment, e.g. {miss[:3]}")
    tt = pd.DataFrame([dict(tip=t, **dict(zip(
        ["nucleophile_state", "motif1", "flank_occupancy"], score(allms[t]))))
        for t in tips])
    tt = tt.merge(ts, on="tip", how="left")
    anch = pd.read_csv(ANCH, sep="\t")
    anch = anch[anch.family == "PF00905"].drop_duplicates("tip")
    tt = tt.merge(anch[["tip", "assignment", "supported", "node_UFBoot", "viral_origin_tier"]]
                  .rename(columns={"assignment": "anchor_assignment", "supported": "anchor_supported",
                                   "node_UFBoot": "anchor_node_UFBoot"}), on="tip", how="left")
    tt = tt.merge(vmain[["id", "viral_phylum", "mmseqs85_cluster_id", "pseudo_PBP",
                         "functional_hypothesis", "fold_call", "maxqTM_PBP",
                         "consensus_localisation"]],
                  left_on="tip", right_on="id", how="left").drop(columns=["id"])
    tt = tt.merge(bcat[["phylum"]].rename(columns={"phylum": "bacterial_phylum"}),
                  left_on="tip", right_index=True, how="left")
    # missing data for the ASR: unscoreable window, or a viral tip the viral-evidence QC excludes
    qcx = tt.qc_exclude.astype(str).isin(["True", "TRUE", "1"])
    tt["asr_state"] = tt.nucleophile_state.map(
        {"SxxK": "SxxK", "lost_substitution": "no_SxxK", "lost_deletion": "no_SxxK"})
    tt.loc[qcx, "asr_state"] = pd.NA
    tt.to_csv(os.path.join(OUT, "PF00905_nucleophile_tips.tsv"), sep="\t", index=False)
    print(f"  {len(tt)} tips; asr_state {tt.asr_state.value_counts(dropna=False).to_dict()}")
    print("  by domain:")
    print(pd.crosstab(tt.domain, tt.asr_state.fillna("NA")).to_string())

    # --- donor-tree sequence selection ---
    print("\n[3/4] selecting the donor-tree sequences", flush=True)
    bfaa, vfaa = read_fasta(BACT_FAA), read_fasta(VIR_FAA)
    keep_b, keep_v, why = set(), set(), {}

    def mark(i, tag):
        why.setdefault(i, []).append(tag)

    for i in bl.id:                                              # every bacterial loss-carrier
        keep_b.add(i); mark(i, "bacterial_nucleophile_loss")
    for i in [l.strip() for l in open(OUTGRP) if l.strip()]:     # the primary tree's outgroup
        if i in bfaa:
            keep_b.add(i); mark(i, "outgroup")
    # exact match only: the "unresolved: A / B / C" assignments are not this clade
    anb = set(anch[(anch.origin == "Bacterial") &
                   (anch.assignment == "Bacteroidota_class_B_PBP_pseudo_PBP_donor_side")].tip)
    for i in anb & set(bfaa):                                    # the named donor-side anchor clade
        keep_b.add(i); mark(i, "donor_side_anchor_clade")
    vlost = vmain[vmain.nucleophile_lost]
    for _, g in vlost.groupby("mmseqs85_cluster_id"):            # every viral loss lineage
        for i in g.sort_values("flank_occupancy", ascending=False).id.head(PER_CLUSTER):
            keep_v.add(i); mark(i, "viral_nucleophile_loss")
    vtree = set(ts[ts.domain == "Viral"].tip) & set(vfaa)
    for i in vtree:                                              # the viral nr85 reps of the tree
        keep_v.add(i); mark(i, "viral_primary_tree_rep")

    focal = os.path.join(OUT, "donor_tree_focal.faa")
    with open(focal, "w") as fh:
        for i in sorted(keep_v) + sorted(bl.id):
            seq = vfaa.get(i) or bfaa.get(i)
            fh.write(f">{i}\n{seq}\n")
    db = os.path.join(aln_dir, "bact_nr85_blastdb")
    if not os.path.exists(db + ".phr"):
        run([MAKEDB, "-in", BACT_FAA, "-dbtype", "prot", "-out", db],
            stdout=subprocess.DEVNULL)
    hits = os.path.join(OUT, "donor_tree_neighbours.m8")
    if not os.path.exists(hits):
        run([BLASTP, "-query", focal, "-db", db, "-outfmt",
             "6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp",
             "-max_target_seqs", str(NEIGH), "-evalue", "1e-5",
             "-num_threads", str(os.cpu_count() or 4), "-out", hits])
    nb = pd.read_csv(hits, sep="\t", names="qseqid sseqid pident length evalue bitscore "
                                           "qcovhsp scovhsp".split())
    nb = (nb.sort_values("bitscore", ascending=False)
            .groupby("qseqid").head(KEEP_NEIGH))
    for i in set(nb.sseqid) & set(bfaa):                         # their nearest bacterial relatives
        keep_b.add(i); mark(i, "bacterial_neighbour")

    sel = os.path.join(OUT, "donor_tree_input.faa")
    with open(sel, "w") as fh:
        for i in sorted(keep_v):
            fh.write(f">{i}\n{vfaa[i]}\n")
        for i in sorted(keep_b):
            fh.write(f">{i}\n{bfaa[i]}\n")
    prov = pd.DataFrame([dict(id=i, pool="viral" if i in keep_v else "bacterial",
                              reasons=",".join(sorted(set(why.get(i, ["bacterial_neighbour"])))))
                         for i in sorted(keep_v | keep_b)])
    prov.to_csv(os.path.join(OUT, "donor_tree_membership.tsv"), sep="\t", index=False)
    print(f"  donor tree: {len(keep_v)} viral + {len(keep_b)} bacterial = {len(keep_v | keep_b)} tips")
    print("  reasons:", prov.reasons.value_counts().to_dict())

    print("\n[4/4] done; next: scripts/local_analysis/49 (ASR) and 50 (donor tree)")


if __name__ == "__main__":
    main()
