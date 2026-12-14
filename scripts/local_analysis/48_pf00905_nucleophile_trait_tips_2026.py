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
and `NA_truncated` otherwise. `NA_truncated` is a statement about what can be scored, not about the
protein: these sequences carry no nucleophile state into the reconstruction, which is the
conservative choice, but most of them are not truncated proteins at all. `truncation_class` says
which, from two pieces of evidence that do not depend on the motif window:

  partial_ORF_contig_edge   the gene runs off its contig within PARTIAL_BP of the 5' end, so the
                            protein really is incomplete (the rule of 08_asr_architecture_tips_2026.py)
  N_terminal_trim           the gene is not cut at its 5' end and no match state before the motif
                            window is occupied: the *domain* begins at or after the window
  internal_gap              the gene is not cut at its 5' end and match states before the window are
                            occupied: the domain begins where it should and the gap is inside it
  no_contig_record          no genomic-neighbourhood record, so the contig-edge test cannot be run and
                            the other two classes cannot be told apart. All bacterial sequences are in
                            this state: the bacterial pool is a protein set with no contig coordinates

`orf_span_excess_bp` is the independent check on the same question and does not use the contig-edge
rule: the annotated gene span minus `3 * (protein length + 1)`. It is `0` when the called ORF is
exactly the distributed protein plus its stop codon (1,170 of the 1,241 viral sequences that have a
usable record), and positive when the ORF is longer than the protein accounts for (67), which is what
a gene whose protein starts at a downstream in-frame codon looks like. Four are negative (-3 to -27):
there the span is shorter than the protein, so the coordinates and the distributed sequence disagree
and neither reading is available. All four are scoreable, so none reaches `truncation_class`.

The distinction matters for Section 4.9 of the methods, which counts these sequences as pseudo-PBPs
(fold kept, catalytic motif absent), and Section 4.10, which cannot give them an ancestral state.

Usage: 48_pf00905_nucleophile_trait_tips_2026.py
Writes results/reanalysis_2026/06_structure_and_ecology/pseudo_pbp_origin_2026/.
"""
import os
import re
import subprocess
import sys

import numpy as np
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
NBHD = os.path.join(R, "01_curation_and_context", "Phase2_Viral_Genomic_Neighborhoods_Full.tsv")
VCAT = os.path.join(R, "01_curation_and_context", "Final_Viral_SBL_Catalog.tsv")
BCAT = os.path.join(R, "01_curation_and_context", "Final_Bacterial_TripleSource_Catalog.tsv")
ANCH = os.path.join(R, "03_primary_trees", "v2_anchors", "analysis", "v2_tip_assignments.tsv")
OUTGRP = os.path.join(R, "03_primary_trees", "PF00905_outgroup.txt")

HMM_LEN = 300
M1 = (44, 47)            # SXXK window, 1-based HMM match states (Section 2.4)
FLANK = 10               # match states scored either side of the window
FLANK_MIN = 0.80         # below this the window is unscoreable, not lost
PARTIAL_BP = 3           # a gene this close to a contig end has no start / stop codon on the contig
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


def profile(ms):
    """Which match states the sequence occupies: first, last, how many, and how many before the window."""
    occ = [i + 1 for i, c in enumerate(ms) if c != "-"]
    if not occ:
        return 0, 0, 0, 0
    return occ[0], occ[-1], len(occ), sum(1 for i in occ if i < M1[0])


def contig_edge(row):
    """N / C / NC for a gene whose 5' / 3' end is within PARTIAL_BP of its contig end; "" otherwise.

    None when the record cannot support the test: missing coordinates, or coordinates that cannot be
    real (a gene outside its contig, or start = end = 0, which this table carries for a few rows).
    Returning a verdict on those would read as evidence.
    """
    try:
        d5 = float(row.sbl_start_bp) - 1
        d3 = float(row.contig_length_bp) - float(row.sbl_end_bp)
    except (TypeError, ValueError):
        return None
    if pd.isna(d5) or pd.isna(d3) or d5 < 0 or d3 < 0 or float(row.sbl_end_bp) <= 0:
        return None
    plus = str(row.sbl_strand).strip() in ("1", "1.0", "+")
    dn, dc = (d5, d3) if plus else (d3, d5)
    return ("N" if dn <= PARTIAL_BP else "") + ("C" if dc <= PARTIAL_BP else "")


def scored_frame(ms, pool, edges=None, excess=None):
    """One row per sequence. `edges` maps id -> contig-edge code; without it the edge is untested."""
    rows = []
    for k, v in ms.items():
        st, win, focc = score(v)
        first, last, nocc, before = profile(v)
        rows.append(dict(id=k, pool=pool, nucleophile_state=st, motif1=win, flank_occupancy=focc,
                         first_match_state=first, last_match_state=last, n_match_states=nocc,
                         match_states_before_motif1=before,
                         contig_edge=(edges or {}).get(k),
                         orf_span_excess_bp=(excess or {}).get(k)))
    d = pd.DataFrame(rows)
    d["orf_span_excess_bp"] = pd.to_numeric(d.orf_span_excess_bp, errors="coerce")   # all-NA on bacteria
    d["nucleophile_lost"] = d.nucleophile_state.str.startswith("lost")
    d["scoreable"] = d.nucleophile_state != "NA_truncated"
    # why a sequence is unscoreable; empty for the ones that are scoreable
    d["contig_edge_tested"] = d.contig_edge.notna()
    edge_n = d.contig_edge.fillna("").str.contains("N")
    # Without a contig-edge test there is no way to separate a trimmed domain from a cut gene, so
    # those rows get `no_contig_record` rather than the N_terminal_trim they would otherwise fall
    # into: a class must not be an artefact of the evidence being absent. Only the 5' edge is tested;
    # a gene at its contig's 3' edge alone still has its own start, so it takes an occupancy class and
    # keeps the "C" in contig_edge.
    d["truncation_class"] = np.where(
        d.scoreable, "",
        np.where(~d.contig_edge_tested, "no_contig_record",
                 np.where(edge_n, "partial_ORF_contig_edge",
                          np.where(d.match_states_before_motif1 == 0, "N_terminal_trim",
                                   "internal_gap"))))
    return d


def main():
    os.makedirs(OUT, exist_ok=True)
    aln_dir = os.path.join(OUT, "alignments")
    os.makedirs(aln_dir, exist_ok=True)

    print("[1/4] aligning both pools to the PF00905 HMM", flush=True)
    bms = align(BACT_FAA, os.path.join(aln_dir, "bacterial_nr85.a2m"))
    vms = align(VIR_FAA, os.path.join(aln_dir, "viral_all.a2m"))
    nb = pd.read_csv(NBHD, sep="\t", low_memory=False,
                     usecols=["uid", "contig_length_bp", "sbl_start_bp", "sbl_end_bp", "sbl_strand"])
    nb = nb.drop_duplicates("uid").set_index("uid")
    edges = {i: contig_edge(r) for i, r in nb.iterrows()}
    vlen = pd.read_csv(VCAT, sep="\t", low_memory=False,
                       usecols=["uid", "seq_len"]).drop_duplicates("uid").set_index("uid").seq_len
    span = (nb.sbl_end_bp - nb.sbl_start_bp + 1) - 3 * (vlen.reindex(nb.index) + 1)
    span = span.where(nb.index.map(lambda i: edges.get(i) is not None))     # no usable coordinates
    excess = span.to_dict()
    bac = scored_frame(bms, "bacterial_nr85")           # no genomic-neighbourhood record for these
    vir = scored_frame(vms, "viral_curated", edges, excess)
    both = pd.concat([bac, vir], ignore_index=True)
    both.to_csv(os.path.join(OUT, "PF00905_Nucleophile_States_2026.tsv"), sep="\t", index=False)

    # --- background rates, sequence level and cluster level ---
    func = pd.read_csv(FUNC, sep="\t")
    func = func[func.family == "PF00905"]
    bcat = pd.read_csv(BCAT, sep="\t", low_memory=False).set_index("uid")
    vmain = vir[vir.id.isin(set(func.uid))].merge(
        func[["uid", "mmseqs85_cluster_id", "viral_phylum", "architecture_class", "pseudo_PBP",
              "functional_hypothesis", "fold_call", "maxqTM_PBP", "consensus_localisation",
              "in_viral_nr85_rep"]],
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
    # --- what the unscoreable sequences actually are ---
    unsc = vmain[~vmain.scoreable].copy()
    if len(unsc):
        tc = unsc.groupby("truncation_class")
        rep_rows = tc.agg(n=("id", "size"), clusters=("mmseqs85_cluster_id", "nunique"),
                          nr85_reps=("in_viral_nr85_rep", "sum"),
                          median_first_match_state=("first_match_state", "median"),
                          median_match_states=("n_match_states", "median"),
                          median_flank_occupancy=("flank_occupancy", "median"),
                          orf_span_matches_protein=("orf_span_excess_bp", lambda c: int((c == 0).sum())),
                          orf_runs_past_protein=("orf_span_excess_bp", lambda c: int((c > 0).sum())))
        loc = pd.crosstab(unsc.truncation_class, unsc.consensus_localisation)
        unsc_tab = rep_rows.join(loc, how="left").reset_index()
        unsc_tab.to_csv(os.path.join(OUT, "PF00905_Unscoreable_Classes_2026.tsv"), sep="\t", index=False)
        print(f"\n  the {len(unsc)} unscoreable main-text viral sequences are not one thing:")
        print(unsc_tab.to_string(index=False))
        print("    (orf_span_matches_protein is the contig-edge-free check: the called ORF is exactly the protein\n"
              "     plus its stop codon, so the gene is complete. It splits the same way, which is why the first two\n"
              "     classes are read as whole proteins with a short or gapped domain, pseudo-PBPs in the sense of\n"
              "     Section 4.9 and missing data in the sense of Section 4.10.)")
        unsc[["id", "mmseqs85_cluster_id", "truncation_class", "contig_edge", "orf_span_excess_bp",
              "first_match_state",
              "last_match_state", "n_match_states", "match_states_before_motif1", "flank_occupancy",
              "consensus_localisation", "fold_call", "maxqTM_PBP", "architecture_class"]].to_csv(
            os.path.join(OUT, "PF00905_Unscoreable_Sequences_2026.tsv"), sep="\t", index=False)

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
        ["nucleophile_state", "motif1", "flank_occupancy"], score(allms[t]))),
        **dict(zip(["first_match_state", "last_match_state", "n_match_states",
                    "match_states_before_motif1"], profile(allms[t]))))
        for t in tips])
    # contig_edge_tested travels with contig_edge: an empty contig_edge means "tested, no edge" for a
    # viral tip and "never tested" for a bacterial one, and a TSV cannot tell those apart on its own.
    tt = tt.merge(both[["id", "truncation_class", "contig_edge", "contig_edge_tested"]]
                  .rename(columns={"id": "tip"}), on="tip", how="left")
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
    tt.loc[qcx, "asr_state"] = None          # one sentinel: .map leaves NaN, this would leave pd.NA,
    tt["asr_state"] = tt.asr_state.where(tt.asr_state.notna(), None)   # and both print separately
    tt.to_csv(os.path.join(OUT, "PF00905_nucleophile_tips.tsv"), sep="\t", index=False)
    print(f"  {len(tt)} tips; asr_state {tt.asr_state.fillna('NA').value_counts().to_dict()}")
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
        for i in g.sort_values(["flank_occupancy", "id"], ascending=[False, True],
                               kind="mergesort").id.head(PER_CLUSTER):     # same tie problem
            keep_v.add(i); mark(i, "viral_nucleophile_loss")
    vtree = set(ts[ts.domain == "Viral"].tip) & set(vfaa)
    for i in vtree:                                              # the viral nr85 reps of the tree
        keep_v.add(i); mark(i, "viral_primary_tree_rep")

    # Kept rather than rewritten, for the reason the selection is (see below): this file is the
    # query set the cached BLAST output was produced from, so overwriting it would leave
    # donor_tree_neighbours.m8 describing a query set that is no longer on disk.
    focal = os.path.join(OUT, "donor_tree_focal.faa")
    focal_ids = sorted(keep_v) + sorted(bl.id)
    if os.path.exists(focal):
        if sorted(read_fasta(focal)) != sorted(focal_ids):
            print(f"  ! donor_tree_focal.faa on disk holds {len(read_fasta(focal))} queries, this run "
                  f"selects {len(focal_ids)}. Kept the file on disk.")
    else:
        with open(focal, "w") as fh:
            for i in focal_ids:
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
    # 46 of the 345 queries have a bitscore tie straddling the KEEP_NEIGH boundary, and sort_values
    # defaults to an unstable quicksort, so which of the tied subjects was kept depended on their row
    # order in the BLAST output rather than on the data. (It was deterministic for a fixed file --
    # the same input always gave the same answer -- but it was not a property of the hits.) evalue
    # then sseqid break the tie and mergesort keeps the order stable, which changes the selection:
    # 640 bacterial subjects against 638 under the old rule, 14 added and 12 dropped.
    nb = (nb.sort_values(["bitscore", "evalue", "sseqid"], ascending=[False, True, True],
                         kind="mergesort")
            .groupby("qseqid").head(KEEP_NEIGH))
    for i in set(nb.sseqid) & set(bfaa):                         # their nearest bacterial relatives
        keep_b.add(i); mark(i, "bacterial_neighbour")

    # The taxon set is the record the donor trees were built from (scripts 50 and
    # scripts/hpc/03_alignment_and_trees/04_run_pf00905_donor_tree.sh), so an existing selection is
    # kept rather than rewritten: replacing it would leave the trees in the repository unexplained
    # by their own input. A difference is reported, never applied silently.
    sel = os.path.join(OUT, "donor_tree_input.faa")
    keep_all = sorted(keep_v | keep_b)
    if os.path.exists(sel):
        on_disk = sorted(read_fasta(sel))
        if on_disk != keep_all:
            print(f"  ! donor_tree_input.faa on disk has {len(on_disk)} tips, this run selects "
                  f"{len(keep_all)}: {len(set(keep_all) - set(on_disk))} added, "
                  f"{len(set(on_disk) - set(keep_all))} dropped. Expected: this script as committed "
                  f"selects 1154 from the BLAST output it ships, so the file predates its recorded "
                  f"inputs, and the tie-breaks added since move it again. The trees in the repository "
                  f"and the counts in Section 4.10 item 3 are built from the file, so it is kept. "
                  f"Deleting it to rebuild means rerunning scripts 50 and 51 and renumbering them.")
        else:
            print(f"  donor tree: selection unchanged ({len(on_disk)} tips)")
    else:
        with open(sel, "w") as fh:
            for i in sorted(keep_v):
                fh.write(f">{i}\n{vfaa[i]}\n")
            for i in sorted(keep_b):
                fh.write(f">{i}\n{bfaa[i]}\n")
        prov = pd.DataFrame([dict(id=i, pool="viral" if i in keep_v else "bacterial",
                                  reasons=",".join(sorted(set(why.get(i, ["bacterial_neighbour"])))))
                             for i in keep_all])
        prov.to_csv(os.path.join(OUT, "donor_tree_membership.tsv"), sep="\t", index=False)
        print(f"  donor tree: {len(keep_v)} viral + {len(keep_b)} bacterial = {len(keep_all)} tips")
        print("  reasons:", prov.reasons.value_counts().to_dict())

    print("\n[4/4] done; next: scripts/local_analysis/49 (ASR) and 50 (donor tree)")


if __name__ == "__main__":
    main()
