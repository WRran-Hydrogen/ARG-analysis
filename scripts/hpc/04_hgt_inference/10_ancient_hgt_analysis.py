#!/usr/bin/env python3
"""Ancient HGT, step 4: deep viral/bacterial clades, donor lineages and host concordance.

The Tier-1/Tier-2 criteria of 01_hgt_inference.py (focal clade < 25% of the tree, nested two levels
deep, supported parent and grandparent) detect recent transfers. This script asks the deep questions
on the primary trees and on the LG+C60 backbone trees (07-08):

1. Deep clades. Every maximal supported (UFBoot >= 95, SH-aLRT >= 80) viral clade (viral purity >= 0.8,
   >= 3 viral tips), and every maximal supported bacterial clade (>= 2 tips) nested in a viral background,
   is listed under several roots. A clade is "deep" when it exceeds the Tier-1 size caps, is a child of
   the root, or its own diversification (mean node-to-tip distance) is >= 0.5 of the tree radius (half
   the median patristic distance between tips; root-free, so comparable across roots and tree sets).
   Direction (nested in the other domain, two levels deep, background >= 75% donor) is called per root;
   "root-invariant" means the same tip set is a clade with the same call under every root.
   Roots: primary trees MAD (reference), MinVar, Sister-PRE outgroup, clean GTDB outgroup;
   backbone trees Sister-PRE outgroup (reference), MAD and MinVar of the ingroup.

2. Donor lineage. For each viral clade, the GTDB lineage of the bacterial tips in its sister subtree
   (the aunt subtree when the sister holds no bacteria): consensus phylum/class/order (>= 70%).

3. Host concordance. The IMG/VR host lineage of the viral clade (consensus over its tips; a tip's
   label is the consensus of its viral nr85 cluster) is compared with the donor lineage. Concordance
   means the gene was captured from (or kept in) the lineage the viruses infect. Significance: the host
   labels are permuted among the labelled viral tips of the tree (10,000 permutations), all clades and
   deep clades separately, per family and pooled (stratified by family). Every host test is run twice:
   with all IMG/VR predictions and without "Isolate taxonomy" hosts (a provirus in an isolate genome
   is assigned that genome as its host, which is circular for a comparison with bacterial neighbours).

4. Root-free host proximity. For each labelled viral tip, the majority lineage of its 3 nearest
   bacterial tips (patristic distance) is compared with its host, by distance quartile; permutation as
   above. A host signal that persists in the far quartiles is evidence for old host-derived capture.

5. AU tests (backbone, outgroup root; deep supported viral clades):
     basal  the bacterial ingroup is a clade that excludes the viral clade (the viral clade branches
            outside the bacterial crown). Rejection = the viral clade is nested within bacterial diversity.
     host   when the host phylum differs from the donor phylum: the viral clade is sister to the nearest
            bacterial clade of its host phylum. Rejection = capture from the host phylum is rejected.
   Constraint trees and ancient_au_test_tasks.tsv are written for 11_run_ancient_au.sh;
   --summarize-au collects the results.

Outputs (ancient_hgt/): Ancient_HGT_Clades.tsv (one row per clade, reference root, direction under
every root), Ancient_HGT_Clades_Long.tsv (one row per clade x root), Host_Concordance_Permutation.tsv,
Viral_Tip_Host_Proximity.tsv, Host_Proximity_Permutation.tsv, ancient_au_test_tasks.tsv,
au_tests/*.constraint.nwk, Ancient_HGT_Report.txt; with --summarize-au Ancient_AU_Test_Results.tsv.
Host-dependent parts are skipped when Viral_Host_Lineage.tsv has no host labels.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from ete4 import Tree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # scripts/hpc/hpc_config.py
import hpc_config as hpc  # noqa: E402

csv.field_size_limit(2**31 - 1)


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


hgt = _load(HERE / "01_hgt_inference.py", "hgt01")       # rooting, support and track helpers
au_sum = _load(HERE / "04_summarize_au_tests.py", "au04")  # parse_au()

HGT_DIR = hgt.OUT_DIR
ANC_DIR = hpc.path_setting("SBL_HPC_ANCIENT_DIR", HGT_DIR / "ancient_hgt")
# backbone trees can be read from another folder (viral-evidence QC rerun: outputs in a new folder, trees reused)
BB_DIR = hpc.path_setting("SBL_HPC_BACKBONE_DIR", ANC_DIR / "backbone")
QC_EXCL = hgt.load_qc_exclude()   # SBL_HGT_QC_EXCLUDE: tips pruned from every tree (missing data)
AU_DIR = ANC_DIR / "au_tests"
PRIMARY_FAMILIES = ("PF00144", "PF00905", "PF13354", "PF00768", "PF13354_PF00768")
BACKBONE_FAMILIES = ("PF00144", "PF00905", "PF13354", "PF00768")

MIN_UFBOOT = 95.0
MIN_SHALRT = 80.0
PURITY = 0.80
BG_DONOR_FRAC = 0.75
MIN_VIRAL_TIPS = 3
MIN_NESTED_BAC_TIPS = 2
SIZE_FRAC = 0.25                 # Tier-1 cap: focal clade < 25% of tips
RECIP_FRAC = 0.50                # Tier-1 cap: < 50% of the recipient domain
DEPTH_RATIO = 0.50               # clade diversification / tree radius (half the median patristic distance)
CONSENSUS = 0.70
LIN_RANKS = ("phylum", "class", "order")
K_NEIGHBOURS = 3
N_PERM = 10_000
ALPHA = 0.05
SEED = 20261125
# Host label sets: all IMG/VR predictions, and predictions independent of the carrying genome (without
# "Isolate taxonomy": a provirus in an isolate genome is assigned that genome as host, which makes a
# comparison with its bacterial neighbours partly circular)
HOST_SETS = (("all_methods", "host_"), ("non_isolate", "indep_host_"))


# ---------------------------------------------------------------------------
# Labels
# ---------------------------------------------------------------------------
def read_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def consensus(labels: list[str]) -> tuple[str, float, int]:
    """Majority label if it reaches CONSENSUS among the non-empty labels."""
    lab = [x for x in labels if x]
    if not lab:
        return "", 0.0, 0
    name, n = Counter(lab).most_common(1)[0]
    frac = n / len(lab)
    return (name if frac >= CONSENSUS else ""), round(frac, 3), len(lab)


def load_labels() -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]], bool]:
    """Per host set: tip -> {rank: host label} (viral nr85 cluster consensus); bacterial uid -> {rank: lineage}."""
    vrows = read_tsv(ANC_DIR / "Viral_Host_Lineage.tsv")
    members: dict[str, list[dict]] = defaultdict(list)
    for r in vrows:
        members[r.get("viral_nr85_rep_uid") or r["uid"]].append(r)
    by_uid = {r["uid"]: r for r in vrows}
    vsets: dict[str, dict[str, dict[str, str]]] = {}
    for set_name, prefix in HOST_SETS:
        vsets[set_name] = {}
        for uid in by_uid:
            mem = members.get(uid) or [by_uid[uid]]
            vsets[set_name][uid] = {rk: consensus([m.get(f"{prefix}{rk}", "") for m in mem])[0] for rk in LIN_RANKS}
    blab = {r["uid"]: {rk: r.get(rk, "") for rk in LIN_RANKS} for r in read_tsv(ANC_DIR / "Bacterial_Lineage.tsv")}
    has_hosts = any(v["phylum"] for v in vsets["all_methods"].values())
    return vsets, blab, has_hosts


def tip_domain(uid: str) -> str:
    return "Viral" if uid.startswith(("IMGVR_", "MOSAiC")) else "Bacterial"


# ---------------------------------------------------------------------------
# Trees and roots
# ---------------------------------------------------------------------------
def read_tree_text(path: Path) -> str | None:
    if not path.is_file():
        return None
    nw = path.read_text(encoding="utf-8").strip()
    if not hgt.verify_tree_bootstrap_complete(path, nw):
        return None
    return hgt.qc_prune_newick(nw, QC_EXCL)[0]


def tbe_by_split(path: Path, ingroup: set[str]) -> dict[frozenset, float]:
    """TBE (percent) of every ingroup split of an IQ-TREE -b --tbe tree, keyed by either side's tip set.
    Empty until the bootstrap run has finished (a running -b job already writes an unlabelled treefile)."""
    nw = read_tree_text(path)
    if nw is None:
        return {}
    t = Tree(nw, parser=1)
    split_sup, bit_map, all_mask = hgt.extract_unrooted_split_supports(t, leaf_subset=ingroup)
    vals = [v[1] for v in split_sup.values()]
    scale = 100.0 if vals and max(vals) <= 1.0 else 1.0
    names = sorted(bit_map, key=bit_map.get)
    everyone = frozenset(names)
    out = {}
    for key, (_, val) in split_sup.items():
        side = frozenset(n for i, n in enumerate(names) if key >> i & 1)
        out[side] = out[everyone - side] = val * scale
    return out


def tree_jobs(tree_set: str, fam: str) -> tuple[list[tuple[str, Tree]], str | None, dict[frozenset, float], set[str]]:
    """[(root label, rooted ingroup tree)], unrooted ingroup Newick, TBE map, outgroup ids."""
    roots: list[tuple[str, Tree]] = []
    if tree_set == "primary":
        track = hgt.primary_track(fam)
        nw_in = read_tree_text(hgt.TREES_DIR / fam / f"{fam}.primary.{track}_in.treefile")
        nw_out = read_tree_text(hgt.TREES_DIR / fam / f"{fam}.primary.{track}_out.treefile")
        og_p = hgt.ALN_DIR / fam / "outgroup_taxa.txt"
        og = hgt.read_outgroup_ids(og_p) if og_p.is_file() else set()
        if nw_in is None:
            return [], None, {}, og
        roots.append(("MAD", hgt.root_mad(nw_in)[0]))
        roots.append(("MinVar", hgt.root_minvar_or_midpoint(nw_in, "MinVar")[0]))
        if nw_out and og:
            roots.append(("Outgroup_SisterPRE", hgt.root_sister_pre(nw_out, og)[0]))
        s_track = hgt.sensitivity_track(fam)
        clean_og = hgt.ALN_DIR / fam / "outgroup_clean_gtdb12.txt"
        nw_clean = read_tree_text(hgt.TREES_DIR / fam / f"{fam}.clean_prof_out.{s_track}_out.treefile")
        if nw_clean and clean_og.is_file():
            roots.append(("Outgroup_CleanGTDB", hgt.root_sister_pre(nw_clean, hgt.read_outgroup_ids(clean_og))[0]))
        return roots, nw_in, {}, og
    tdir = BB_DIR / fam / "trees"
    nw = read_tree_text(tdir / f"{fam}.backbone.c60.treefile")
    og = hgt.read_outgroup_ids(BB_DIR / fam / "outgroup_taxa.txt") if (BB_DIR / fam / "outgroup_taxa.txt").is_file() else set()
    if nw is None or not og:
        return [], None, {}, og
    roots.append(("Outgroup_SisterPRE", hgt.root_sister_pre(nw, og)[0]))
    nw_in = hgt.prune_to_ingroup_newick(nw, og)
    roots.append(("MAD", hgt.root_mad(nw_in)[0]))
    roots.append(("MinVar", hgt.root_minvar_or_midpoint(nw_in, "MinVar")[0]))
    ingroup = {lf.name for lf in Tree(nw_in, parser=1).leaves()}
    return roots, nw_in, tbe_by_split(tdir / f"{fam}.backbone.c60_tbe.treefile", ingroup), og


def tree_radius(t: Tree) -> float:
    """Half the median patristic distance between tips: a root-free scale for the depth ratio (the median
    root-to-tip distance depends on where the tree is rooted, e.g. on a long outgroup stem)."""
    d = hgt._compute_patristic_and_dfs(t)[2]
    iu = np.triu_indices(d.shape[0], k=1)
    return 0.5 * float(np.median(d[iu])) if iu[0].size else 0.0


def annotate(t: Tree) -> None:
    for nd in t.traverse("postorder"):
        if nd.is_leaf:
            nd.add_prop("tips", frozenset([nd.name]))
            dom = tip_domain(nd.name)
            nd.add_prop("n_v", int(dom == "Viral"))
            nd.add_prop("n_b", int(dom == "Bacterial"))
            nd.add_prop("h_mean", 0.0)        # mean node-to-tip distance
        else:
            tips = frozenset().union(*(c.props["tips"] for c in nd.children))
            nd.add_prop("tips", tips)
            nd.add_prop("n_v", sum(c.props["n_v"] for c in nd.children))
            nd.add_prop("n_b", sum(c.props["n_b"] for c in nd.children))
            tot = sum(len(c.props["tips"]) for c in nd.children)
            nd.add_prop("h_mean", sum(len(c.props["tips"]) * (c.props["h_mean"] + max(0.0, float(c.dist or 0.0)))
                                      for c in nd.children) / max(tot, 1))


def supported(nd: Tree) -> bool:
    return float(nd.props.get("ufboot", 0.0)) >= MIN_UFBOOT and float(nd.props.get("sh_alrt", 0.0)) >= MIN_SHALRT


def side_counts(nodes: list[Tree]) -> tuple[int, int, list[str]]:
    nv = sum(n.props["n_v"] for n in nodes)
    nb = sum(n.props["n_b"] for n in nodes)
    tips = sorted(set().union(*(n.props["tips"] for n in nodes))) if nodes else []
    return nv, nb, tips


def find_clades(t: Tree) -> list[tuple[str, Tree]]:
    """Maximal supported viral clades, and maximal supported bacterial clades nested in viruses."""
    out: list[tuple[str, Tree]] = []
    vir = set()
    for nd in t.traverse("preorder"):
        if nd is t or nd.is_leaf or not supported(nd):
            continue
        n_v, n_b = nd.props["n_v"], nd.props["n_b"]
        if n_v >= MIN_VIRAL_TIPS and n_v / (n_v + n_b) >= PURITY:
            anc = nd.up
            while anc is not None and id(anc) not in vir:
                anc = anc.up
            if anc is None:
                vir.add(id(nd))
                out.append(("Viral", nd))
    nested = set()
    for nd in t.traverse("preorder"):
        if nd is t or nd.is_leaf or not supported(nd):
            continue
        n_v, n_b = nd.props["n_v"], nd.props["n_b"]
        if n_b < MIN_NESTED_BAC_TIPS or n_b / (n_v + n_b) < PURITY:
            continue
        if nesting(nd, t, "Viral")[0]:
            anc = nd.up
            while anc is not None and id(anc) not in nested:
                anc = anc.up
            if anc is None:
                nested.add(id(nd))
                out.append(("Bacterial", nd))
    return out


def nesting(nd: Tree, t: Tree, donor: str) -> tuple[bool, dict]:
    p = nd.up
    sis = [c for c in p.children if c is not nd]
    aunt = [c for c in p.up.children if c is not p] if p.up is not None else []
    s1v, s1b, s1_tips = side_counts(sis)
    s2v, s2b, s2_tips = side_counts(aunt)
    d1, d2 = (s1v, s2v) if donor == "Viral" else (s1b, s2b)
    bg = s1v + s1b + s2v + s2b
    frac = (d1 + d2) / max(bg, 1)
    ok = p is not t and d1 >= 1 and d2 >= 1 and frac >= BG_DONOR_FRAC
    return ok, {"s1_tips": s1_tips, "s2_tips": s2_tips, "s1_donor": d1, "s2_donor": d2,
                "s1_total": s1v + s1b, "s2_total": s2v + s2b, "bg_donor_frac": round(frac, 3)}


def clade_record(dom: str, nd: Tree, t: Tree, root_label: str, tbe: dict[frozenset, float],
                 vlab: dict, blab: dict, radius: float) -> dict:
    donor = "Bacterial" if dom == "Viral" else "Viral"
    tips = nd.props["tips"]
    n_v, n_b = nd.props["n_v"], nd.props["n_b"]
    n_all = len(t.props["tips"])
    tot_recip = t.props["n_v"] if dom == "Viral" else t.props["n_b"]
    ok, ctx = nesting(nd, t, donor)
    root_child = nd.up is t
    direction = "Root_Child" if root_child else (("B->V" if dom == "Viral" else "V->B") if ok else "Not_Nested")
    size_cap = (n_v + n_b) >= SIZE_FRAC * n_all or (n_v if dom == "Viral" else n_b) >= RECIP_FRAC * max(tot_recip, 1)
    depth_ratio = nd.props["h_mean"] / radius if radius > 0 else 0.0
    rec = {
        "root": root_label, "clade_domain": dom, "n_tips": n_v + n_b, "n_viral": n_v, "n_bacterial": n_b,
        "frac_of_tree": round((n_v + n_b) / n_all, 4), "ufboot": nd.props.get("ufboot", 0.0),
        "sh_alrt": nd.props.get("sh_alrt", 0.0),
        "tbe": round(tbe[tips], 1) if tips in tbe else "",
        "parent_ufboot": nd.up.props.get("ufboot", 0.0), "parent_sh_alrt": nd.up.props.get("sh_alrt", 0.0),
        "direction": direction, "s1_donor": ctx["s1_donor"], "s1_total": ctx["s1_total"],
        "s2_donor": ctx["s2_donor"], "s2_total": ctx["s2_total"], "bg_donor_frac": ctx["bg_donor_frac"],
        "depth_ratio": round(depth_ratio, 3), "flag_size_cap": size_cap, "flag_root_child": root_child,
        "flag_deep_diversification": depth_ratio >= DEPTH_RATIO,
    }
    rec["is_deep"] = size_cap or root_child or depth_ratio >= DEPTH_RATIO
    # donor lineage (viral clade: bacterial sister / aunt) or viral-background host (bacterial clade)
    sis_side = [u for u in ctx["s1_tips"] if tip_domain(u) == donor]
    level = "sister"
    if not sis_side:
        sis_side, level = [u for u in ctx["s2_tips"] if tip_domain(u) == donor], "aunt"
    rec["neighbour_level"] = level if sis_side else ""
    own_lab = vlab if dom == "Viral" else blab
    nb_lab = blab if dom == "Viral" else vlab
    for rk in LIN_RANKS:
        c_name, c_frac, c_n = consensus([own_lab.get(u, {}).get(rk, "") for u in tips])
        n_name, n_frac, n_n = consensus([nb_lab.get(u, {}).get(rk, "") for u in sis_side])
        own_key = "host" if dom == "Viral" else "lineage"
        nb_key = "donor_lineage" if dom == "Viral" else "background_host"
        rec[f"{own_key}_{rk}"] = c_name
        rec[f"{own_key}_{rk}_frac_n"] = f"{c_frac}/{c_n}"
        rec[f"{nb_key}_{rk}"] = n_name
        rec[f"{nb_key}_{rk}_frac_n"] = f"{n_frac}/{n_n}"
        rec[f"concordant_{rk}"] = (c_name == n_name) if (c_name and n_name) else ""
    rec["_tips"] = tips
    rec["_neighbour_tips"] = sis_side
    return rec


# ---------------------------------------------------------------------------
# Permutation tests
# ---------------------------------------------------------------------------
def clade_perm_counts(clades: list[dict], vlab: dict, tree_tips: set[str], rank: str,
                      rng: np.random.Generator) -> tuple[int, int, np.ndarray] | None:
    """Observed concordant count, evaluable clades, permuted counts (host labels shuffled among tips)."""
    lab_tips = sorted(u for u in tree_tips if tip_domain(u) == "Viral" and vlab.get(u, {}).get(rank))
    if not lab_tips:
        return None
    idx = {u: i for i, u in enumerate(lab_tips)}
    names = sorted({vlab[u][rank] for u in lab_tips})
    code = {n: i for i, n in enumerate(names)}
    labels = np.array([code[vlab[u][rank]] for u in lab_tips])
    units = []
    for c in clades:
        donor = c.get(f"donor_lineage_{rank}", "")
        members = [idx[u] for u in c["_tips"] if u in idx]
        if donor and members:
            units.append((np.array(members), code.get(donor, -1)))
    if not units:
        return None

    def count(lbl: np.ndarray) -> tuple[int, int]:
        conc = evaluable = 0
        for members, d in units:
            bc = np.bincount(lbl[members], minlength=len(names))
            top = int(bc.argmax())
            if bc[top] >= CONSENSUS * len(members):
                evaluable += 1
                conc += int(top == d)
        return conc, evaluable

    obs, n_eval = count(labels)
    perm = np.empty(N_PERM, dtype=np.int64)
    for i in range(N_PERM):
        perm[i] = count(rng.permutation(labels))[0]
    return obs, n_eval, perm


def proximity_rows(tree_set: str, fam: str, nw_in: str, vlab: dict, blab: dict, host_set: str) -> list[dict]:
    t = Tree(nw_in, parser=1)
    leaves, _, D, _ = hgt._compute_patristic_and_dfs(t)
    names = [lf.name for lf in leaves]
    rows = []
    for rk in LIN_RANKS:
        b_idx = [i for i, u in enumerate(names) if tip_domain(u) == "Bacterial" and blab.get(u, {}).get(rk)]
        if len(b_idx) < K_NEIGHBOURS:
            continue
        b_idx = np.array(b_idx)
        for i, u in enumerate(names):
            if tip_domain(u) != "Viral" or not vlab.get(u, {}).get(rk):
                continue
            d = D[i, b_idx]
            near = b_idx[np.argsort(d, kind="stable")[:K_NEIGHBOURS]]
            labs = [blab[names[j]][rk] for j in near]
            cnt = Counter(labs)
            top = max(cnt.values())
            neigh = next(lab for lab in labs if cnt[lab] == top)    # ties -> nearest
            rows.append({"host_set": host_set, "tree_set": tree_set, "family": fam, "rank": rk, "viral_tip": u,
                         "host": vlab[u][rk], "neighbour_lineage": neigh,
                         "neighbour_tips": ";".join(names[j] for j in near),
                         "mean_patristic_distance": round(float(np.sort(d)[:K_NEIGHBOURS].mean()), 5),
                         "concordant": vlab[u][rk] == neigh})
    return rows


def proximity_perm(rows: list[dict], rng: np.random.Generator) -> list[dict]:
    """Per tree set x family (and pooled) x rank x distance quartile: observed vs permuted concordance."""
    out = []
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for r in rows:
        groups[(r["host_set"], r["tree_set"], r["family"], r["rank"])].append(r)
    for (hs, ts, fam, rk), g in sorted(groups.items()):
        d = np.array([r["mean_patristic_distance"] for r in g])
        q = np.quantile(d, [0.25, 0.5, 0.75]) if len(g) >= 8 else None
        strata = np.digitize(d, q) if q is not None else np.zeros(len(g), dtype=int)
        for r, s in zip(g, strata):
            r["distance_quartile"] = f"Q{int(s) + 1}" if q is not None else "all"
        hosts = [r["host"] for r in g]
        neigh = np.array([r["neighbour_lineage"] for r in g], dtype=object)
        names = sorted(set(hosts) | set(neigh))
        code = {n: i for i, n in enumerate(names)}
        h = np.array([code[x] for x in hosts])
        nb = np.array([code[x] for x in neigh])
        perms = np.stack([rng.permutation(h) for _ in range(N_PERM)])
        conc_perm = perms == nb[None, :]
        for label, mask in [("all", np.ones(len(g), dtype=bool))] + \
                [(f"Q{k + 1}", strata == k) for k in range(4) if q is not None]:
            if not mask.any():
                continue
            obs = float((h[mask] == nb[mask]).mean())
            null = conc_perm[:, mask].mean(axis=1)
            out.append({"host_set": hs, "tree_set": ts, "family": fam, "rank": rk, "distance_stratum": label,
                        "n_viral_tips": int(mask.sum()),
                        "distance_range": f"{d[mask].min():.3f}-{d[mask].max():.3f}",
                        "observed_concordance": round(obs, 4), "expected_concordance": round(float(null.mean()), 4),
                        "p_perm": round((1 + int((null >= obs - 1e-12).sum())) / (N_PERM + 1), 5)})
    return out


# ---------------------------------------------------------------------------
# AU constraints (backbone, reference root)
# ---------------------------------------------------------------------------
def nearest_host_clade(t: Tree, clade_tips: frozenset, host_phylum: str, blab: dict,
                       dist: dict[tuple[str, str], float]) -> list[str]:
    best, best_d = [], float("inf")
    for nd in t.traverse("preorder"):
        if nd is t or nd.props["n_b"] < 2 or nd.props["tips"] & clade_tips:
            continue
        labs = [blab.get(u, {}).get("phylum", "") for u in nd.props["tips"] if tip_domain(u) == "Bacterial"]
        if len(labs) != len(nd.props["tips"]) or sum(lab == host_phylum for lab in labs) < PURITY * len(labs):
            continue
        par = nd.up
        if par is not None and par is not t and par.props["n_b"] == len(par.props["tips"]):
            plabs = [blab.get(u, {}).get("phylum", "") for u in par.props["tips"]]
            if sum(lab == host_phylum for lab in plabs) >= PURITY * len(plabs):
                continue                                   # not maximal
        d = np.mean([dist.get((a, b), np.nan) for a in clade_tips for b in nd.props["tips"]])
        if d < best_d:
            best, best_d = sorted(nd.props["tips"]), d
    return best


def write_au_tasks(bb_clades: dict[str, list[dict]], bb_trees: dict[str, tuple[Tree, str]],
                   blab: dict) -> int:
    AU_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for fam, clades in bb_clades.items():
        t_ref, og_ids_str = bb_trees[fam]
        tdir = BB_DIR / fam / "trees"
        prefix = tdir / f"{fam}.backbone.c60"
        aln = BB_DIR / fam / "backbone_out.fa"
        if not (Path(f"{prefix}.treefile").is_file() and Path(f"{prefix}.sitefreq").is_file()):
            continue
        ml_plain = AU_DIR / f"{fam}.backbone.ml_plain.nwk"
        ml_plain.write_text(re.sub(r"\)[0-9.]+/[0-9.]+", ")", Path(f"{prefix}.treefile").read_text(encoding="utf-8")),
                            encoding="utf-8")
        og = sorted(og_ids_str.split(";"))
        ingroup = sorted(t_ref.props["tips"])
        bac_all = [u for u in ingroup if tip_domain(u) == "Bacterial"]
        leaves, _, D, _ = hgt._compute_patristic_and_dfs(t_ref)
        names = [lf.name for lf in leaves]
        dist = {(names[i], names[j]): D[i, j] for i in range(len(names)) for j in range(len(names))}
        for c in clades:
            if c["clade_domain"] != "Viral" or not c["is_deep"] or c["n_viral"] < MIN_VIRAL_TIPS:
                continue
            v = sorted(c["_tips"])
            b_out = [u for u in bac_all if u not in c["_tips"]]
            cons = AU_DIR / f"{c['clade_id']}.basal.constraint.nwk"
            cons.write_text("(" + ",".join(og + v) + ",(" + ",".join(b_out) + "));\n", encoding="utf-8")
            rows.append({"test_id": f"{c['clade_id']}.basal", "family": fam, "alignment": str(aln),
                         "model": "LG+C60+F+G", "sitefreq": f"{prefix}.sitefreq", "ml_tree": str(ml_plain),
                         "constraint": str(cons), "clade_id": c["clade_id"], "test": "basal"})
            hp, dp = c.get("host_phylum", ""), c.get("donor_lineage_phylum", "")
            if hp and hp != dp:
                s_h = nearest_host_clade(t_ref, c["_tips"], hp, blab, dist)
                if s_h:
                    rest = [u for u in og + ingroup if u not in c["_tips"] and u not in s_h]
                    cons = AU_DIR / f"{c['clade_id']}.host.constraint.nwk"
                    cons.write_text("(" + ",".join(rest) + ",(" + ",".join(v + s_h) + "));\n", encoding="utf-8")
                    rows.append({"test_id": f"{c['clade_id']}.host", "family": fam, "alignment": str(aln),
                                 "model": "LG+C60+F+G", "sitefreq": f"{prefix}.sitefreq", "ml_tree": str(ml_plain),
                                 "constraint": str(cons), "clade_id": c["clade_id"], "test": f"host:{hp}"})
    fields = ["test_id", "family", "alignment", "model", "sitefreq", "ml_tree", "constraint", "clade_id", "test"]
    with open(ANC_DIR / "ancient_au_test_tasks.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def summarize_au() -> int:
    tasks = read_tsv(ANC_DIR / "ancient_au_test_tasks.tsv")
    rows = []
    for t in tasks:
        row = {"test_id": t["test_id"], "clade_id": t["clade_id"], "family": t["family"], "test": t["test"]}
        row.update(au_sum.au_result(AU_DIR / t["test_id"]))
        rows.append(row)
    fields = ["test_id", "clade_id", "family", "test"] + au_sum.AU_FIELDS
    with open(ANC_DIR / "Ancient_AU_Test_Results.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    done = [r for r in rows if r["status"] in ("done", "ml_tree_suboptimal")]
    lines = ["", "--- AU tests of deep viral clades (backbone, outgroup root) ---",
             "basal: bacterial ingroup forced to exclude the viral clade; host: viral clade forced sister to its host phylum",
             "deltaL = logL(ML tree) - logL(constrained tree); ml_tree_suboptimal = constrained tree more likely",
             f"Tasks: {len(rows)}, finished: {len(done)}, alternative rejected (p-AU < {ALPHA}): "
             f"{sum(1 for r in done if r['alternative_rejected'])}, ml_tree_suboptimal: "
             f"{sum(1 for r in done if r['status'] == 'ml_tree_suboptimal')}"]
    lines += [f"  {r['test_id']} ({r['test']}): {r['status']} p-AU={r['p_AU_constrained']} deltaL={r['deltaL_constrained']}"
              for r in rows]
    rep = ANC_DIR / "Ancient_HGT_Report.txt"
    txt = rep.read_text(encoding="utf-8") if rep.is_file() else ""
    txt = txt.split("\n--- AU tests of deep viral clades")[0].rstrip("\n") + "\n"
    rep.write_text(txt + "\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def fmt(v):
    if isinstance(v, float):
        return "" if v != v else round(v, 4)
    return v


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--summarize-au", action="store_true", help="collect the AU test results and stop")
    ap.add_argument("--tree-sets", nargs="*", default=["primary", "backbone"])
    args = ap.parse_args()
    if args.summarize_au:
        return summarize_au()

    ANC_DIR.mkdir(parents=True, exist_ok=True)
    vsets, blab, has_hosts = load_labels()
    vlab = vsets["all_methods"]          # clade tables use all predictions
    rng = np.random.default_rng(SEED)
    long_rows, summary_rows, perm_rows, prox_rows = [], [], [], []
    perm_pool: dict[tuple, list] = defaultdict(list)
    bb_clades: dict[str, list[dict]] = {}
    bb_trees: dict[str, tuple[Tree, str]] = {}
    report = ["Ancient HGT analysis (deep clades, donor lineages, host concordance)",
              f"Support: UFBoot >= {MIN_UFBOOT:g}, SH-aLRT >= {MIN_SHALRT:g}; purity >= {PURITY}; "
              f"deep = size cap / root child / depth ratio >= {DEPTH_RATIO}; consensus >= {CONSENSUS}",
              f"IMG/VR host labels: {'yes' if has_hosts else 'no (host tests skipped)'}", ""]

    for tree_set in args.tree_sets:
        fams = PRIMARY_FAMILIES if tree_set == "primary" else BACKBONE_FAMILIES
        tag = "P" if tree_set == "primary" else "BB"
        for fam in fams:
            roots, nw_in, tbe, og = tree_jobs(tree_set, fam)
            if not roots:
                report.append(f"[{tree_set}] {fam}: tree not available, skipped")
                continue
            # pass 1: clades detected (maximal and supported) under each root
            by_key: dict[tuple, dict] = {}
            order: list[tuple] = []
            ref_label = roots[0][0]
            annotated = []
            radius_by_tips: dict[frozenset, float] = {}
            for root_label, t in roots:
                annotate(t)
                if t.props["tips"] not in radius_by_tips:   # patristic distances do not depend on the root
                    radius_by_tips[t.props["tips"]] = tree_radius(t)
                radius = radius_by_tips[t.props["tips"]]
                tipsets = {nd.props["tips"]: nd for nd in t.traverse() if not nd.is_leaf and nd is not t}
                annotated.append((root_label, t, radius, tipsets))
                for dom, nd in find_clades(t):
                    key = (dom, nd.props["tips"])
                    if key not in by_key:
                        n = sum(1 for k in order if k[0] == dom) + 1
                        by_key[key] = {"clade_id": f"{tag}-{fam}-{'VC' if dom == 'Viral' else 'BC'}{n:03d}",
                                       "detected": [], "per_root": {}}
                        order.append(key)
                    by_key[key]["detected"].append(root_label)
            # pass 2: status of every clade under every root (same tip set as a clade, or not a clade)
            for key in order:
                for root_label, t, radius, tipsets in annotated:
                    nd = tipsets.get(key[1])
                    by_key[key]["per_root"][root_label] = (
                        clade_record(key[0], nd, t, root_label, tbe, vlab, blab, radius) if nd is not None
                        else {"direction": "Not_A_Clade"})

            labels = [r for r, _ in roots]
            nested = {"B->V", "V->B"}
            ref_clades = []
            for key in order:
                entry = by_key[key]
                pr = entry["per_root"]
                base = ref_label if "_tips" in pr[ref_label] else entry["detected"][0]
                rec = dict(pr[base])
                dirs = {r: pr[r].get("direction", "Not_A_Clade") for r in labels}
                calls = set(dirs.values())
                rec["root_invariant_direction"] = len(calls) == 1 and calls <= nested
                rec["n_roots_nested"] = sum(1 for d in dirs.values() if d in nested)
                row = {"tree_set": tree_set, "family": fam, "clade_id": entry["clade_id"], "reference_root": ref_label,
                       "detected_under_roots": ";".join(entry["detected"]),
                       "detected_under_reference_root": ref_label in entry["detected"]}
                row.update({k: fmt(v) for k, v in rec.items() if not k.startswith("_")})
                row.update({f"direction_{r}": d for r, d in dirs.items()})
                row["clade_tips"] = ";".join(sorted(key[1]))
                row["neighbour_tips"] = ";".join(rec.get("_neighbour_tips", []))
                summary_rows.append(row)
                for r in labels:
                    lr = {"tree_set": tree_set, "family": fam, "clade_id": entry["clade_id"], "root": r,
                          "detected": r in entry["detected"]}
                    lr.update({k: fmt(v) for k, v in pr[r].items() if not k.startswith("_") and k != "root"})
                    long_rows.append(lr)
                if ref_label in entry["detected"]:
                    rec["clade_id"] = entry["clade_id"]
                    ref_clades.append(rec)

            vc = [c for c in ref_clades if c["clade_domain"] == "Viral"]
            deep = [c for c in vc if c["is_deep"]]
            inv = [c for c in deep if c["root_invariant_direction"]]
            bc = [c for c in ref_clades if c["clade_domain"] == "Bacterial"]
            report.append(f"[{tree_set}] {fam} ({', '.join(labels)}; reference {ref_label}): viral clades {len(vc)}, "
                          f"deep {len(deep)}, deep nested in bacteria under every root {len(inv)}; "
                          f"bacterial clades nested in viruses {len(bc)}")
            for c in deep:
                report.append(f"    {c['clade_id']}: {c['n_viral']}V/{c['n_bacterial']}B, UFBoot {c['ufboot']:.0f}, "
                              f"{c['direction']} (root-invariant {c['root_invariant_direction']}), donor "
                              f"{c.get('donor_lineage_phylum') or '?'}/{c.get('donor_lineage_class') or '?'}, host "
                              f"{c.get('host_phylum') or '?'}/{c.get('host_class') or '?'}")

            if has_hosts:
                tree_tips = set(roots[0][1].props["tips"])
                for hs, vl in vsets.items():
                    for rk in LIN_RANKS:
                        for subset, cl in (("all_viral_clades", vc), ("deep_viral_clades", deep)):
                            res = clade_perm_counts(cl, vl, tree_tips, rk, rng)
                            if res is None:
                                continue
                            obs, n_eval, perm = res
                            perm_pool[(hs, tree_set, rk, subset)].append((obs, n_eval, perm))
                            perm_rows.append({"host_set": hs, "tree_set": tree_set, "family": fam, "rank": rk,
                                              "clade_subset": subset, "n_clades_evaluable": n_eval,
                                              "observed_concordant": obs,
                                              "expected_concordant": round(float(perm.mean()), 3),
                                              "p_perm": round((1 + int((perm >= obs).sum())) / (N_PERM + 1), 5)})
                    if nw_in:
                        prox_rows += proximity_rows(tree_set, fam, nw_in, vl, blab, hs)
            if tree_set == "backbone":
                bb_clades[fam] = ref_clades
                bb_trees[fam] = (roots[0][1], ";".join(sorted(og)))

    for (hs, ts, rk, subset), lst in sorted(perm_pool.items()):
        if len(lst) < 2:
            continue
        obs = sum(x[0] for x in lst)
        perm = np.sum([x[2] for x in lst], axis=0)
        perm_rows.append({"host_set": hs, "tree_set": ts, "family": "pooled", "rank": rk, "clade_subset": subset,
                          "n_clades_evaluable": sum(x[1] for x in lst), "observed_concordant": obs,
                          "expected_concordant": round(float(perm.mean()), 3),
                          "p_perm": round((1 + int((perm >= obs).sum())) / (N_PERM + 1), 5)})
    prox_perm = proximity_perm(prox_rows, rng) if prox_rows else []

    def write(path: Path, rows: list[dict]) -> None:
        fields: list[str] = []
        for r in rows:
            fields += [k for k in r if k not in fields]
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields or ["empty"], delimiter="\t", lineterminator="\n", restval="")
            w.writeheader()
            w.writerows(rows)

    write(ANC_DIR / "Ancient_HGT_Clades.tsv", summary_rows)
    write(ANC_DIR / "Ancient_HGT_Clades_Long.tsv", long_rows)
    write(ANC_DIR / "Host_Concordance_Permutation.tsv", perm_rows)
    write(ANC_DIR / "Viral_Tip_Host_Proximity.tsv", prox_rows)
    write(ANC_DIR / "Host_Proximity_Permutation.tsv", prox_perm)
    n_au = write_au_tasks(bb_clades, bb_trees, blab) if bb_clades else 0

    if perm_rows:
        report += ["", "Host concordance of viral clades with their donor lineage (permutation of host labels):"]
        report += [f"  [{r['host_set']}] {r['tree_set']} {r['family']} {r['rank']} {r['clade_subset']}: {r['observed_concordant']}/"
                   f"{r['n_clades_evaluable']} (expected {r['expected_concordant']}), p = {r['p_perm']}"
                   for r in perm_rows if r["n_clades_evaluable"]]
    if prox_perm:
        report += ["", f"Root-free host proximity ({K_NEIGHBOURS} nearest bacterial tips), by distance quartile:"]
        report += [f"  [{r['host_set']}] {r['tree_set']} {r['family']} {r['rank']} {r['distance_stratum']} (d {r['distance_range']}): "
                   f"n={r['n_viral_tips']}, observed {r['observed_concordance']}, expected {r['expected_concordance']}, "
                   f"p = {r['p_perm']}" for r in prox_perm if r["rank"] in ("phylum", "class")]
    report += ["", f"AU test tasks written: {n_au} (ancient_au_test_tasks.tsv)"]
    (ANC_DIR / "Ancient_HGT_Report.txt").write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))
    if n_au and any(AU_DIR.glob("*.au.iqtree")):
        summarize_au()                        # keep finished AU results in the rewritten report
    return 0


if __name__ == "__main__":
    sys.exit(main())
