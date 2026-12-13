#!/usr/bin/env python3
"""Ancient HGT, step 2: reduced "backbone" alignments for deep-node phylogenies (one per PRE family).

The primary trees (1,500-1,900 tips, hmmalign + a single-matrix model) are built to place recent
transfers; deep nodes in trees of that size are poorly supported and the most exposed to long-branch
artefacts. The backbone keeps the sequence and taxonomic breadth of each family with ~420 tips, so a
site-heterogeneous model (LG+C60 PMSF) and nonparametric bootstrap (TBE) become affordable.

Sampling per family (defaults; --n-viral / --n-bacterial):
  viral (140)      viral nr85 domain slices, clustered with MMseqs2 (50% identity, 80% coverage).
                   First every hydrolytic SBL and every viral recipient of a Tier-1/Tier-2 event, then
                   one sequence per 50% cluster (largest first), then further members of large clusters
                   with a host phylum not yet sampled in that cluster. Within a cluster, sequences with
                   an IMG/VR host lineage are preferred, then by viral-origin evidence (Tier 1 > Tier 2
                   and MOSAiC > Tier 3), then by HMM coverage. Then, outside this
                   budget, every viral member of every deep viral clade of the primary trees (from
                   10_ancient_hgt_analysis.py --tree-sets primary), so that each primary deep clade
                   can be tested in the backbone tree (revision of 2026-11-25).
  bacterial (260)  bacterial nr85 domain slices with a GTDB lineage to class (reference genomes, marine
                   MAGs; HMM coverage >= 0.8). First the closest bacterial hit of every sampled viral
                   sequence (MMseqs2 search; up to half the budget), so candidate donor lineages are
                   present, and every bacterial recipient of a Tier-1/Tier-2 event; then one sequence of
                   every phylum; then one sequence per 50% cluster (largest first), choosing the order
                   least represented so far.
  outgroup         all Sister-PRE outgroup sequences of the primary tree.

Alignment: each sequence aligned with its own family HMM and projected onto the FoldMason 3D grid of
the CL0013 crystal anchors (03_alignment_and_trees/07, Part A must have run), then ClipKIT
(-m gappy -g 0.5); as for the structure-guided CL0013 and joint trees.

Inputs: 01_final_curated/{fam}_{viral,bacterial}_nr85_dom.faa, {fam}_sister_pre_outgroup_dom.faa,
        ancient_hgt/{Viral_Host_Lineage,Bacterial_Lineage}.tsv (06), Primary_HGT_Events_Catalog_2026.tsv,
        ancient_hgt/Ancient_HGT_Clades.tsv (10 --tree-sets primary; primary deep clades).
Outputs (ancient_hgt/backbone/):
  {fam}/backbone_out.fa, {fam}/outgroup_taxa.txt, {fam}/Backbone_Sampling.tsv
  backbone_alignment_qc.tsv, backbone_tree_tasks.tsv (name, alignment, outgroup file) for 08.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # scripts/hpc/hpc_config.py
import hpc_config as hpc  # noqa: E402

csv.field_size_limit(2**31 - 1)


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


struct = _load(HERE.parent / "03_alignment_and_trees" / "07_build_structural_cl0013_and_clean_outgroups.py", "p3_struct")

CURATED_DIR = hpc.BASE / "01_final_curated"
HGT_DIR = hpc.path_setting("SBL_HPC_HGT_DIR", hpc.BASE / "04_hgt_inference")
ANC_DIR = hpc.path_setting("SBL_HPC_ANCIENT_DIR", HGT_DIR / "ancient_hgt")
BB_DIR = ANC_DIR / "backbone"
FAMILIES = ("PF00144", "PF00905", "PF13354", "PF00768")
CLUSTER_ID = 0.5
CLUSTER_COV = 0.8
MIN_HMM_COV = 0.8
THREADS = 16


def read_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def mmseqs_clusters(recs: list[tuple[str, str]], work: Path, tag: str) -> dict[str, list[str]]:
    """rep -> members (MMseqs2 easy-cluster, 50% identity / 80% coverage of both sequences)."""
    fa = work / f"{tag}.fa"
    struct.write_fasta(fa, recs)
    pre, tmp = work / f"{tag}_clu", work / f"{tag}_tmp"
    struct.run(f"{hpc.MMSEQS_BIN} easy-cluster {fa} {pre} {tmp} --min-seq-id {CLUSTER_ID} -c {CLUSTER_COV} "
               f"--cov-mode 0 --threads {THREADS} -v 1")
    clusters: dict[str, list[str]] = defaultdict(list)
    with open(f"{pre}_cluster.tsv", encoding="utf-8") as fh:
        for line in fh:
            rep, mem = line.rstrip("\n").split("\t")[:2]
            clusters[rep].append(mem)
    shutil.rmtree(tmp, ignore_errors=True)
    return clusters


def mmseqs_top_hits(query: list[tuple[str, str]], target: list[tuple[str, str]], work: Path) -> dict[str, str]:
    """query uid -> best-scoring target uid (MMseqs2 easy-search, e-value <= 1e-5)."""
    qfa, tfa, m8, tmp = work / "nn_q.fa", work / "nn_t.fa", work / "nn.m8", work / "nn_tmp"
    struct.write_fasta(qfa, query)
    struct.write_fasta(tfa, target)
    struct.run(f"{hpc.MMSEQS_BIN} easy-search {qfa} {tfa} {m8} {tmp} -e 1e-5 --max-seqs 50 --threads {THREADS} -v 1")
    best: dict[str, tuple[float, str]] = {}
    with open(m8, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q, t, bits = f[0], f[1], float(f[11])
            if q not in best or bits > best[q][0] or (bits == best[q][0] and t < best[q][1]):
                best[q] = (bits, t)
    shutil.rmtree(tmp, ignore_errors=True)
    return {q: t for q, (_, t) in best.items()}


def event_tips(fam: str) -> tuple[set[str], set[str]]:
    """Viral and bacterial recipient tips of Tier-1/Tier-2 events on the primary tree of `fam`."""
    path = HGT_DIR / "Primary_HGT_Events_Catalog_2026.tsv"
    vir, bac = set(), set()
    if not path.is_file():
        return vir, bac
    for r in read_tsv(path):
        if r["family"] != fam or not (r.get("is_tier1_hgt") == "True" or r.get("is_tier2_hgt") == "True"):
            continue
        tips = [t for t in r.get("all_recipient_tips", "").split(";") if t]
        (vir if r.get("recipient_domain") == "Viral" else bac).update(tips)
    return vir, bac


def viral_origin_rank(tier: str) -> int:
    """Strength of the evidence that a locus is viral: Tier 1 > Tier 2 and MOSAiC (proteome-verified
    vMAG) > Tier 3 (fragment or borderline) and unlabelled."""
    if tier.startswith("Tier1"):
        return 2
    if tier.startswith("Tier2") or tier.startswith("MOSAiC"):
        return 1
    return 0


def primary_deep_tips(fam: str) -> set[str]:
    """Viral tips of the deep viral clades of the primary trees of `fam` (and of the joint tree)."""
    path = ANC_DIR / "Ancient_HGT_Clades.tsv"
    if not path.is_file():
        raise FileNotFoundError(f"{path} missing: run 10_ancient_hgt_analysis.py --tree-sets primary first")
    fams = {fam} | ({"PF13354_PF00768"} if fam in ("PF13354", "PF00768") else set())
    tips: set[str] = set()
    for r in read_tsv(path):
        if (r["tree_set"] == "primary" and r["family"] in fams and r["clade_domain"] == "Viral"
                and r["is_deep"] == "True"):
            tips.update(t for t in r["clade_tips"].split(";") if t.startswith(("IMGVR_", "MOSAiC")))
    return tips


def sample_viral(fam: str, recs: dict[str, str], vcat: dict[str, dict], vhost: dict[str, dict],
                 must_tips: set[str], n_target: int, work: Path,
                 deep_tips: set[str] = frozenset()) -> tuple[list[str], dict[str, str], dict[str, str]]:
    clusters = mmseqs_clusters(sorted(recs.items()), work, f"{fam}_viral")
    clu_of = {m: rep for rep, mems in clusters.items() for m in mems}

    def prio(u: str) -> tuple:
        c, h = vcat.get(u, {}), vhost.get(u, {})
        return (bool(h.get("host_class")), bool(h.get("host_phylum")),
                viral_origin_rank(c.get("viral_origin_tier", "")),
                float(c.get("hmm_cov") or 0.0), u)

    picked: list[str] = []
    reason: dict[str, str] = {}

    def take(u: str, why: str) -> None:
        if u not in reason and len(picked) < n_target:
            picked.append(u)
            reason[u] = why

    hydro = sorted(u for u in recs if "Hydrolytic" in vcat.get(u, {}).get("functional_tier", ""))
    for u in hydro:
        take(u, "hydrolytic_SBL")
    for u in sorted(must_tips & set(recs)):
        take(u, "Tier1_Tier2_recipient")
    order = sorted(clusters, key=lambda r: (-len(clusters[r]), r))
    covered = {clu_of[u] for u in picked}
    for rep in order:
        if rep not in covered:
            take(max(clusters[rep], key=prio), "cluster50_representative")
            covered.add(rep)
    # further members of large clusters: a host phylum not yet sampled in that cluster first
    added = True
    while len(picked) < n_target and added:
        added = False
        for rep in order:
            if len(picked) >= n_target:
                break
            left = [m for m in clusters[rep] if m not in reason]
            if not left:
                continue
            have = {vhost.get(m, {}).get("host_phylum", "") for m in clusters[rep] if m in reason}
            new_host = [m for m in left if vhost.get(m, {}).get("host_phylum", "") not in have]
            take(max(new_host or left, key=prio), "cluster50_extra_member")
            added = True
    # outside the budget: every member of a primary deep clade
    for u in sorted(deep_tips & set(recs)):
        if u not in reason:
            picked.append(u)
            reason[u] = "primary_deep_clade_member"
    return picked, reason, clu_of


def sample_bacterial(fam: str, recs: dict[str, str], bcat: dict[str, dict], blin: dict[str, dict],
                     viral_picked: list[tuple[str, str]], must_tips: set[str], n_target: int,
                     work: Path) -> tuple[list[str], dict[str, str], dict[str, str]]:
    cands = {u: s for u, s in recs.items()
             if blin.get(u, {}).get("class") and float(bcat.get(u, {}).get("hmm_cov") or 0.0) >= MIN_HMM_COV}
    clusters = mmseqs_clusters(sorted(cands.items()), work, f"{fam}_bacterial")
    clu_of = {m: rep for rep, mems in clusters.items() for m in mems}
    picked: list[str] = []
    reason: dict[str, str] = {}
    order_count: Counter = Counter()

    def take(u: str, why: str) -> None:
        if u in cands and u not in reason and len(picked) < n_target:
            picked.append(u)
            reason[u] = why
            order_count[blin[u].get("order", "")] += 1

    nn = mmseqs_top_hits(viral_picked, sorted(cands.items()), work)
    for vu, _ in viral_picked:
        if len(picked) >= n_target // 2:
            break
        if vu in nn:
            take(nn[vu], "nearest_bacterial_hit_of_sampled_virus")
    for u in sorted(must_tips):
        take(u, "Tier1_Tier2_recipient")
    phylum_members: dict[str, list[str]] = defaultdict(list)
    for u in cands:
        phylum_members[blin[u]["phylum"]].append(u)
    have_phyla = {blin[u]["phylum"] for u in picked}
    for ph in sorted(phylum_members, key=lambda p: (-len(phylum_members[p]), p)):
        if ph in have_phyla:
            continue
        best = max(phylum_members[ph], key=lambda u: (len(clusters[clu_of[u]]), float(bcat[u].get("hmm_cov") or 0), u))
        take(best, "phylum_coverage")
        have_phyla.add(ph)
    order = sorted(clusters, key=lambda r: (-len(clusters[r]), r))

    def pick_member(mems: list[str]) -> str:
        return min(mems, key=lambda u: (order_count[blin[u].get("order", "")], -float(bcat[u].get("hmm_cov") or 0), u))

    covered = {clu_of[u] for u in picked}
    for rep in order:
        if len(picked) >= n_target:
            break
        if rep not in covered:
            take(pick_member(clusters[rep]), "cluster50_least_sampled_order")
            covered.add(rep)
    added = True
    while len(picked) < n_target and added:
        added = False
        for rep in order:
            if len(picked) >= n_target:
                break
            have = {blin[m].get("order", "") for m in clusters[rep] if m in reason}
            left = [m for m in clusters[rep] if m not in reason and blin[m].get("order", "") not in have]
            if left:
                take(pick_member(left), "cluster50_new_order")
                added = True
    return picked, reason, clu_of


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--families", nargs="*", default=list(FAMILIES))
    ap.add_argument("--n-viral", type=int, default=140)
    ap.add_argument("--n-bacterial", type=int, default=260)
    args = ap.parse_args()

    for need in (ANC_DIR / "Viral_Host_Lineage.tsv", ANC_DIR / "Bacterial_Lineage.tsv"):
        if not need.is_file():
            raise FileNotFoundError(f"{need} missing: run 06_parse_host_lineages.py first")
    vcat = {r["uid"]: r for r in read_tsv(CURATED_DIR / "Final_Viral_SBL_Catalog.tsv")}
    bcat = {r["uid"]: r for r in read_tsv(CURATED_DIR / "Final_Bacterial_TripleSource_Catalog.tsv")}
    vhost = {r["uid"]: r for r in read_tsv(ANC_DIR / "Viral_Host_Lineage.tsv")}
    blin = {r["uid"]: r for r in read_tsv(ANC_DIR / "Bacterial_Lineage.tsv")}
    anchor_seqs, fm_recs = struct.load_foldmason_seed()

    qc_rows, tasks = [], []
    for fam in args.families:
        fdir = BB_DIR / fam
        work = fdir / "_work"
        work.mkdir(parents=True, exist_ok=True)
        v_recs = dict(struct.read_fasta(CURATED_DIR / f"{fam}_viral_nr85_dom.faa"))
        b_recs = dict(struct.read_fasta(CURATED_DIR / f"{fam}_bacterial_nr85_dom.faa"))
        og_recs = struct.read_fasta(CURATED_DIR / f"{fam}_sister_pre_outgroup_dom.faa")
        must_v, must_b = event_tips(fam)
        deep_v = primary_deep_tips(fam)

        v_pick, v_why, v_clu = sample_viral(fam, v_recs, vcat, vhost, must_v, args.n_viral, work, deep_v)
        b_pick, b_why, b_clu = sample_bacterial(fam, b_recs, bcat, blin, [(u, v_recs[u]) for u in v_pick],
                                                must_b, args.n_bacterial, work)

        seqs_by_fam: dict[str, list[tuple[str, str]]] = defaultdict(list)
        seqs_by_fam[fam] = [(u, v_recs[u]) for u in v_pick] + [(u, b_recs[u]) for u in b_pick]
        og_ids = set()
        for u, s in og_recs:
            og_fam = (bcat.get(u) or vcat.get(u) or {}).get("winning_acc", "")
            if og_fam not in struct.CRYSTAL_ANCHORS or og_fam == fam:
                raise RuntimeError(f"{fam}: outgroup {u} has family '{og_fam}'")
            seqs_by_fam[og_fam].append((u, s))
            og_ids.add(u)
        fams = [fam] + sorted(f for f in seqs_by_fam if f != fam)
        slots, assembled = struct.project_onto_fm_grid(fams, seqs_by_fam, anchor_seqs, fm_recs, work)
        raw_fa, out_fa = fdir / "backbone_out.raw.fa", fdir / "backbone_out.fa"
        struct.write_fasta(raw_fa, assembled)
        struct.run(f"{hpc.CLIPKIT_BIN} {raw_fa} -m gappy -g {struct.CLIPKIT_GAP_THRESHOLD} -o {out_fa}")
        recs = struct.read_fasta(out_fa)
        (fdir / "outgroup_taxa.txt").write_text("\n".join(sorted(og_ids)) + "\n", encoding="utf-8")

        samp = []
        for u in v_pick:
            h = vhost.get(u, {})
            samp.append({"uid": u, "role": "viral", "reason": v_why[u], "cluster50_rep": v_clu.get(u, ""),
                         "functional_tier": vcat.get(u, {}).get("functional_tier", ""),
                         "phylum": h.get("host_phylum", ""), "class": h.get("host_class", ""), "order": h.get("host_order", "")})
        for u in b_pick:
            b = blin.get(u, {})
            samp.append({"uid": u, "role": "bacterial", "reason": b_why[u], "cluster50_rep": b_clu.get(u, ""),
                         "functional_tier": bcat.get(u, {}).get("functional_tier", ""),
                         "phylum": b.get("phylum", ""), "class": b.get("class", ""), "order": b.get("order", "")})
        for u in sorted(og_ids):
            samp.append({"uid": u, "role": "outgroup", "reason": "sister_PRE_outgroup", "cluster50_rep": "",
                         "functional_tier": "", "phylum": "", "class": "", "order": ""})
        with open(fdir / "Backbone_Sampling.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(samp[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(samp)

        n_cols = len(recs[0][1])
        occ = sum(sum(c not in "-." for c in s) for _, s in recs) / max(len(recs) * n_cols, 1)
        ing = [(u, s) for u, s in recs if u not in og_ids]
        qc = {"family": fam, "n_viral": len(v_pick),
              "n_viral_primary_deep_added": sum(1 for u in v_pick if v_why[u] == "primary_deep_clade_member"),
              "n_bacterial": len(b_pick), "n_outgroup": len(og_ids),
              "n_viral_with_host_phylum": sum(1 for u in v_pick if vhost.get(u, {}).get("host_phylum")),
              "n_bacterial_phyla": len({blin[u]["phylum"] for u in b_pick}),
              "n_bacterial_orders": len({blin[u]["order"] for u in b_pick}),
              "raw_columns": len(slots), "n_columns": n_cols, "mean_occupancy": round(occ, 4),
              "SXXK_lock_in_rate": struct.motif_lock_rate(ing, r"S..K"),
              "KTG_lock_in_rate": struct.motif_lock_rate(ing, r"[KH][TS]G")}
        qc_rows.append(qc)
        tasks.append({"name": f"{fam}.backbone", "alignment": str(out_fa), "outgroup": str(fdir / "outgroup_taxa.txt")})
        shutil.rmtree(work, ignore_errors=True)
        print(f"{fam}: " + ", ".join(f"{k}={v}" for k, v in qc.items() if k != "family"), flush=True)

    BB_DIR.mkdir(parents=True, exist_ok=True)
    for path, rows in ((BB_DIR / "backbone_alignment_qc.tsv", qc_rows), (BB_DIR / "backbone_tree_tasks.tsv", tasks)):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"Wrote {BB_DIR / 'backbone_tree_tasks.tsv'} ({len(tasks)} trees)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
