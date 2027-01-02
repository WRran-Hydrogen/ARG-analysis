#!/usr/bin/env python3
"""What the viral PF00144 copies sit next to, and whether that context repeats.

The question this answers is Yao's: do the NCLDV PF00144 copies land, again and again, beside a
particular kind of gene? The published neighbourhood panel
(06_structure_and_ecology/Architecture_Class_Genomic_Context_2026.tsv) only ever asked this of the
architecture classes, with three phage-shaped categories, and only ever compared viral classes with
one another. Applied to the NCLDV arm that design has two failure modes, and both of them invent a
result:

  1. Annotation depth. An NCLDV locus carries a median of 3 annotated neighbours against a phage
     locus's 6 (this script prints both). Counting "loci with a category gene nearby" therefore
     scores NCLDV lower for every category at once, because there is less annotation to hit, not
     because the context is different. Every rate here is reported twice: per locus, and per
     ANNOTATED NEIGHBOUR, which puts the depth in the denominator.
  2. Gene repertoire. PF04451 (Capsid_NCLDV) sits near 6.9% of NCLDV loci and 0.0% of phage loci.
     That is not a statement about the SBL: phage do not encode that gene anywhere. Any
     NCLDV-versus-phage contrast on a lineage-specific Pfam is confounded by the whole repertoire,
     so NCLDV-versus-phage is reported but is NOT the test. The test is against the carrier's own
     genome.

So the enrichment test here asks: does Pfam X sit within five ORFs of the SBL more often than it
sits within five ORFs of an ordinary gene on the same contigs? Two nulls, both by permutation:

  BG_contig  For each locus, a decoy ORF is drawn on the SAME contig, at least six ORFs away so the
             decoy window cannot overlap the real one, and its window is read the same way. Matched
             for contig and for window size; the tightest null, but it needs a contig with enough
             ORFs, and the NCLDV contigs here are fragments (median 18 ORFs), so it drops about a
             quarter of the NCLDV loci.
  BG_pooled  The decoy is drawn from every ORF on every contig of that host group, outside any focal
             window. Keeps all loci; controls the repertoire but not position within a genome.

A positive control runs the whole thing on the phage arm, where the answer is known: the published
panel finds virion-structure genes beside the phage copies. A method that cannot recover that is not
to be trusted on NCLDV.

Unit. Near-identical copies are not independent observations, and on this cohort that is not a
quibble: PF04451 (Capsid_NCLDV) sits beside 14 NCLDV loci drawn from 4 mmseqs85 clusters, and counted
as 14 it clears a permutation null built for 14 independent draws (q = 0.006) while the same Pfam
beside 4 representatives does not come close (q = 0.43). Three units are therefore reported:
  nr85_rep  the nr85 representatives only (88 NCLDV, 278 phage), one per cluster already
  cluster   every locus, but a cluster counts once however many copies it holds -- it uses all the
            data and still counts independent copies, so this and nr85_rep are the ones to quote
  all_loci  every locus counted separately; kept as a sensitivity and anticonservative in exact
            proportion to how few clusters a Pfam's loci come from

Inputs
  results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/NCLDV_vs_Phage_Cohort_2026.tsv
  results/reanalysis_2026/01_curation_and_context/Phase2_Viral_Genomic_Neighborhoods_Full.tsv
  results/reanalysis_2026/09_revision_panels_2026/neighbourhood_2026/inputs/
      contig_orf_pfam.tsv.gz, contig_orf_len.tsv.gz, contig_orf_inventory.tsv.gz, pfam_names.tsv
      Reduced on hali from the pipeline's own whole-genome Pfam-A --cut_ga scan of every ORF on
      every SBL-carrying contig (upstream_jobs/orfs_pfam.domtbl, the same file that built the
      published neighbourhood columns) and from Pfam-A.clans.tsv; the reduction keeps the ORFs of
      the 1,810 cohort contigs only.

Which ORF is the focal gene, and why the obvious answer is wrong
  A uid ends in the source's own gene number (".../Ga0063356_100011352_4"), and the Prodigal ORFs of
  the reduction are numbered "<uvig>_<n>". Those two numberings agree for about half the NCLDV loci
  and differ, almost always by one, for the rest: taking the uid's trailing integer puts the focal
  ORF one place to the left of the real gene for 91 of the 202 NCLDV loci and 355 of the 1,620 phage
  loci. The damage is not subtle. A window centred one ORF early contains the SBL gene itself, so the
  SBL's own family turns up "next to" the SBL at offset +1 again and again, and the analysis reports a
  tandem duplication of the gene it is actually looking at -- which is exactly what an earlier version
  of this script reported (PF00144 beside 39 of 88 NCLDV representatives, 9.8x chance, q = 0.03)
  before the check below was written.
  The focal ORF is therefore read off the published window instead: the pipeline mapped each locus to
  its ORF by coordinate, so max(upstream_5_orfs) + 1 and min(downstream_5_orfs) - 1 both name it, and
  they never disagree. Each one is then confirmed against the catalogue's own protein length, which is
  the Prodigal length less the stop codon: seq_len + 1 == tlen(focal). That holds for 99.0% of the
  NCLDV loci and 97.9% of the phage loci; the handful that fail are dropped, and the script stops if
  the rate falls below 95%. The per-neighbour comparison with the published columns is also printed,
  but it only checks that this reduction gives an ORF the same Pfams the pipeline gave it -- it reads
  the index off the published column, so it cannot catch a wrong focal index and must not be relied on
  for that.

Outputs (results/reanalysis_2026/09_revision_panels_2026/neighbourhood_2026/)
  Neighbourhood_Coverage_2026.tsv          what there is to work with, per host group
  Neighbourhood_Pfam_Enrichment_2026.tsv   per-Pfam test against both nulls, BH per block, and for
                                           each the smallest enrichment that null could have detected
  Neighbourhood_Category_Rates_2026.tsv    the three published categories, per locus and per neighbour
  Neighbourhood_Top_Pfams_2026.tsv         the plain ranked list, no test, both host groups
  Neighbourhood_Focal_Domain_Audit_2026.tsv  loci whose focal ORF carries a non-SBL domain instead
  Neighbourhood_Focal_Index_Check_2026.tsv   per locus: the two candidate focal ORFs and the length check
  Neighbourhood_Summary_2026.txt           the above as text
"""

from __future__ import annotations

import csv
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

csv.field_size_limit(10 ** 7)

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "reanalysis_2026"
COH = RES / "09_revision_panels_2026" / "ncldv_pf00144" / "NCLDV_vs_Phage_Cohort_2026.tsv"
NBH = RES / "01_curation_and_context" / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv"
CAT = RES / "01_curation_and_context" / "Final_Viral_SBL_Catalog.tsv"
OUT = RES / "09_revision_panels_2026" / "neighbourhood_2026"
INP = OUT / "inputs"

WINDOW = 5          # ORFs on each side, as in the published neighbourhood columns
MIN_GAP = WINDOW + 1  # a decoy this far away cannot share an ORF with the real window
DRAWS = 2000
SEED = 20270102
MIN_LOCI = 3        # a Pfam is tested when it is beside at least this many loci of the block ...
MIN_CLUSTERS = 3    # ... from at least this many mmseqs85 clusters. The cluster floor is the part
                    # that matters: PF13456 (RVT_3) sits beside 15 NCLDV loci that are ONE cluster,
                    # i.e. one gene copied, not fifteen observations. Counting loci would hand such a
                    # Pfam a q of 0.004 and a third of the BH budget; the floor keeps it out of the
                    # test and leaves it in Neighbourhood_Top_Pfams_2026.tsv to be read as what it is.
SBL_FAMS = {"PF00144", "PF00905", "PF13354", "PF00768"}

# The three categories of the published panel (04_validate_architecture_classes_2026.py), matched on
# the Pfam NAME exactly as there, so the two analyses stay comparable. They are phage-shaped by
# construction -- that is the point of also reporting the untyped per-Pfam table.
CONTEXT = {
    "virion_structure": re.compile(r"(?<!secre_)tail|sipho|capsid|portal|baseplate|\btmp|(?<![a-z])tape|phage_tac|spike"
                                   r"|fib(er|re)|\bhead|neck|terminase|ltfc|gp37"
                                   r"|sheath|phage_tube|phage_ttp|caudo_tap|hk97|phage_t4_gp19|gp18_dom|caudo_bapla"
                                   r"|phage_coat|phage_cap_|phage_p2_gpu|phage_connect|\bcollar|phage_nu1", re.I),
    "lysis": re.compile(r"(?<![a-z])holin|lysozyme|endolysin|\blysin|amidase|glucosaminidase|peptidase_m15|muramid|\bchap\b|nlpc_p60"
                        r"|spanin|glyco_hydro_25|\bslt\b|lysm|phage_lysis|peptidase_m23|transglycosylas", re.I),
    "replication_recombination": re.compile(r"integrase|resolvase|recombinase|\brve\b|dnab|reca|helicase|primase"
                                            r"|polymerase|excisionase", re.I),
}


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    if p.size == 0:
        return p
    o = np.argsort(p)
    q = p[o] * p.size / np.arange(1, p.size + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1.0)
    return out


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def host_group(row: dict) -> str:
    return "NCLDV" if "Nucleocyto" in str(row.get("viral_phylum")) else "phage"


# ---------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------
def load_background() -> tuple[dict, dict, dict, dict]:
    """contig -> (lo, hi); (contig, idx) -> {pfam}; pfam -> (name, clan, description); and ORF lengths."""
    orfs: dict[str, list[int]] = {}
    with gzip.open(INP / "contig_orf_inventory.tsv.gz", "rt", encoding="utf-8") as f:
        inv = {r["contig"]: (int(r["min_idx"]), int(r["max_idx"]), int(r["n_orfs"]))
               for r in csv.DictReader(f, delimiter="\t")}
    pf: dict[tuple[str, int], set[str]] = defaultdict(set)
    with gzip.open(INP / "contig_orf_pfam.tsv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pf[(r["contig"], int(r["orf_idx"]))].add(r["pfam"])
    # every ORF's length, annotated or not: the focal-index check needs the unannotated ones too
    tl: dict[tuple[str, int], int] = {}
    with gzip.open(INP / "contig_orf_len.tsv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tl[(r["contig"], int(r["orf_idx"]))] = int(r["aa_len"])
    names = {r["pfam"]: (r["name"], r["clan"], r["description"]) for r in read_tsv(INP / "pfam_names.tsv")}
    for c, (lo, hi, _n) in inv.items():
        orfs[c] = (lo, hi)
    return orfs, pf, names, tl


ORF_SPLIT = re.compile(r";\s*(?=\d+\()")
ORF_ITEM = re.compile(r"\s*(\d+)\((.*)\)\s*$")


def published_window(nrow: dict | None) -> dict[int, set[str]]:
    """The published upstream_5_orfs / downstream_5_orfs columns, as {orf index: {PFxxxxx}}."""
    out: dict[int, set[str]] = {}
    for col in ("upstream_5_orfs", "downstream_5_orfs"):
        v = (nrow or {}).get(col) or ""
        if v.strip() in ("", "NONE", "NA", "UNMAPPED"):
            continue
        for item in ORF_SPLIT.split(v):
            m = ORF_ITEM.match(item)
            if m:
                out[int(m.group(1))] = {p.strip().split(":")[0].split(".")[0]
                                        for p in re.split(r"[+;]", m.group(2)) if p.strip().startswith("PF")}
    return out


def published_indices(nrow: dict | None, col: str) -> list[int]:
    """The ORF indices listed in one of the published neighbourhood columns."""
    v = (nrow or {}).get(col) or ""
    if v.strip() in ("", "NONE", "NA", "UNMAPPED"):
        return []
    out = []
    for item in ORF_SPLIT.split(v):
        m = ORF_ITEM.match(item)
        if m:
            out.append(int(m.group(1)))
    return out


def published_annotated(nrow: dict | None) -> tuple[int, int]:
    """(neighbours on record, of which annotated) from the published columns, hypothetical included."""
    tot = ann = 0
    for col in ("upstream_5_orfs", "downstream_5_orfs"):
        v = (nrow or {}).get(col) or ""
        if v.strip() in ("", "NONE", "NA", "UNMAPPED"):
            continue
        for item in ORF_SPLIT.split(v):
            m = ORF_ITEM.match(item)
            if not m:
                continue
            tot += 1
            if m.group(2).strip().lower() != "hypothetical":
                ann += 1
    return tot, ann


_WIN_CACHE: dict[tuple[str, int, int, int], tuple[frozenset, int]] = {}
_PNAME: dict[str, str] = {}   # filled in main() before any window is read


def window_pfams(contig: str, idx: int, lo: int, hi: int, pf: dict) -> tuple[frozenset, int]:
    """Features within +-WINDOW ORFs of idx (focal ORF excluded), and how many ORFs the window held.

    A feature is a Pfam accession, or "CAT:<category>" when any Pfam name in the window matches one of
    the three published category patterns, so the categories are tested by the same permutation as
    the accessions instead of being quoted as bare percentages.

    Memoised: the permutation draws ask for the same windows many thousands of times.
    """
    key = (contig, idx, lo, hi)
    hit = _WIN_CACHE.get(key)
    if hit is None:
        got: set[str] = set()
        n = 0
        for j in range(max(lo, idx - WINDOW), min(hi, idx + WINDOW) + 1):
            if j == idx:
                continue
            n += 1
            got |= pf.get((contig, j), set())
        for cname, rx in CONTEXT.items():
            if any(rx.search(_PNAME.get(a, "")) for a in got):
                got.add(f"CAT:{cname}")
        hit = (frozenset(got), n)
        _WIN_CACHE[key] = hit
    return hit


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    coh = read_tsv(COH)
    nbh = {r["uid"]: r for r in read_tsv(NBH)}
    cat = {r["uid"]: r for r in read_tsv(CAT)}
    bounds, pf, names, tlen_of = load_background()
    pname = {a: v[0] for a, v in names.items()}
    _PNAME.update(pname)

    # --- locate every focal ORF, and check the reduction against the published columns -----------
    loci = []
    agree = Counter()
    fate = Counter()
    fcheck = []
    for r in coh:
        g = host_group(r)
        nrow = nbh.get(r["uid"])
        contig = r["uvig"]
        up = published_indices(nrow, "upstream_5_orfs")
        dn = published_indices(nrow, "downstream_5_orfs")
        cands = {max(up) + 1} if up else set()
        if dn:
            cands.add(min(dn) - 1)
        uid_idx = int(m.group(1)) if (m := re.search(r"_(\d+)$", r["uid"])) else None
        seq_len = (cat.get(r["uid"], {}) or {}).get("seq_len")
        seq_len = int(float(seq_len)) if seq_len not in (None, "") else None
        rec = {"uid": r["uid"], "host_group": g, "contig": contig,
               "focal_from_uid": uid_idx, "focal_from_window": sorted(cands)[0] if len(cands) == 1 else "",
               "candidates_agree": len(cands) == 1, "catalog_seq_len": seq_len if seq_len is not None else ""}
        if len(cands) != 1 or contig not in bounds:
            fate[(g, "no_window_to_place_the_focal_ORF")] += 1
            rec["verdict"] = "dropped_no_window"
            fcheck.append(rec)
            continue
        idx = cands.pop()
        lo, hi = bounds[contig]
        tl = tlen_of.get((contig, idx))
        rec["prodigal_tlen"] = tl if tl is not None else ""
        if not lo <= idx <= hi:
            fate[(g, "focal_outside_contig")] += 1
            rec["verdict"] = "dropped_outside_contig"
            fcheck.append(rec)
            continue
        if seq_len is not None and tl is not None and tl != seq_len + 1:
            fate[(g, "length_check_failed")] += 1
            rec["verdict"] = "dropped_length_mismatch"
            fcheck.append(rec)
            continue
        fate[(g, "kept_length_confirmed" if (seq_len is not None and tl == seq_len + 1)
              else "kept_length_not_checkable")] += 1
        rec["verdict"] = "kept"
        fcheck.append(rec)
        for j, tpf in published_window(nrow).items():
            mine = pf.get((contig, j), set())
            agree["same" if mine == tpf else ("nested" if mine <= tpf or tpf <= mine else "differ")] += 1
        tot, ann = published_annotated(nrow)
        loci.append({"uid": r["uid"], "contig": contig, "idx": idx, "lo": lo, "hi": hi,
                     "group": g, "rep": str(r["in_viral_nr85_rep"]).lower() in ("true", "1"),
                     "cluster": r["mmseqs85_cluster_id"], "arch": r["architecture_class"],
                     "n_nb_record": tot, "n_nb_annotated": ann,
                     "n_orfs_contig": hi - lo + 1})
    with open(OUT / "Neighbourhood_Focal_Index_Check_2026.tsv", "w", newline="", encoding="utf-8") as f:
        cols = ["uid", "host_group", "contig", "focal_from_uid", "focal_from_window", "candidates_agree",
                "catalog_seq_len", "prodigal_tlen", "verdict"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(fcheck)
    for g in ("NCLDV", "phage"):
        d = {k[1]: v for k, v in fate.items() if k[0] == g}
        tot = sum(d.values())
        conf = d.get("kept_length_confirmed", 0)
        print(f"[focal] {g}: {tot} loci -> {d}; length-confirmed {100 * conf / max(tot, 1):.1f}%")
        if tot and conf / tot < 0.95:
            sys.exit(f"the focal ORF could be confirmed by protein length for only {100 * conf / tot:.1f}% "
                     f"of the {g} loci -- stopping rather than guessing which gene is the focal one")
    shifted = sum(1 for r in fcheck if r["verdict"] == "kept" and r["focal_from_uid"] != r["focal_from_window"])
    print(f"[focal] the uid's trailing integer names a different ORF for {shifted} of the {len(loci)} kept loci")
    checked = agree["same"] + agree["nested"] + agree["differ"]
    bad = agree["differ"] / max(checked, 1)
    print(f"[check] ORF -> Pfam map vs the published columns: same {agree['same']}, nested "
          f"{agree['nested']}, disagreeing {agree['differ']} ({100 * bad:.2f}%) "
          f"-- this checks the annotation, NOT the focal index")
    if bad > 0.02:
        sys.exit("the reduction does not reproduce the published neighbourhood columns -- stopping")

    # --- what there is to work with ---------------------------------------------------------------
    cov_rows = []
    for g in ("NCLDV", "phage"):
        sub = [l for l in loci if l["group"] == g]
        for unit, ss in (("nr85_rep", [l for l in sub if l["rep"]]), ("cluster", sub), ("all_loci", sub)):
            obs, _ = zip(*[window_pfams(l["contig"], l["idx"], l["lo"], l["hi"], pf) for l in ss]) if ss else ((), ())
            cov_rows.append({
                "host_group": g, "unit": unit, "n_loci": len(ss),
                "n_contigs": len({l["contig"] for l in ss}), "n_mmseqs85_clusters": len({l["cluster"] for l in ss}),
                "median_orfs_on_contig": int(np.median([l["n_orfs_contig"] for l in ss])),
                "median_neighbours_on_record": float(np.median([l["n_nb_record"] for l in ss])),
                "median_annotated_neighbours": float(np.median([l["n_nb_annotated"] for l in ss])),
                "mean_annotated_neighbours": round(float(np.mean([l["n_nb_annotated"] for l in ss])), 2),
                "pct_loci_with_any_annotated_neighbour": round(100 * np.mean([l["n_nb_annotated"] > 0 for l in ss]), 1),
                "n_loci_eligible_for_BG_contig": sum(1 for l in ss if l["n_orfs_contig"] >= 2 * MIN_GAP + 1),
                "pct_loci_eligible_for_BG_contig": round(100 * np.mean([l["n_orfs_contig"] >= 2 * MIN_GAP + 1 for l in ss]), 1),
                "mean_pfams_in_window": round(float(np.mean([len(o) for o in obs])), 2) if ss else "",
            })
    with open(OUT / "Neighbourhood_Coverage_2026.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(cov_rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(cov_rows)

    # --- the plain ranked list, no test ------------------------------------------------------------
    per_group_loci = {g: [l for l in loci if l["group"] == g] for g in ("NCLDV", "phage")}
    hits = {g: defaultdict(set) for g in per_group_loci}
    for g, ss in per_group_loci.items():
        for l in ss:
            got, _ = window_pfams(l["contig"], l["idx"], l["lo"], l["hi"], pf)
            for a in got:
                hits[g][a].add(l["uid"])
    top_rows = []
    for a in sorted({a for a in set(hits["NCLDV"]) | set(hits["phage"]) if not a.startswith("CAT:")},
                    key=lambda x: (-len(hits["NCLDV"].get(x, ())), -len(hits["phage"].get(x, ())))):
        nu, pu = hits["NCLDV"].get(a, set()), hits["phage"].get(a, set())
        if not nu and not pu:
            continue
        nl = {l["uid"]: l for l in loci}
        top_rows.append({
            "pfam": a, "pfam_name": pname.get(a, ""), "description": names.get(a, ("", "", ""))[2],
            "n_NCLDV_loci": len(nu), "pct_NCLDV_loci": round(100 * len(nu) / len(per_group_loci["NCLDV"]), 1),
            "n_NCLDV_clusters": len({nl[u]["cluster"] for u in nu}),
            "n_NCLDV_nr85_reps": sum(1 for u in nu if nl[u]["rep"]),
            "n_phage_loci": len(pu), "pct_phage_loci": round(100 * len(pu) / len(per_group_loci["phage"]), 1),
            "n_phage_clusters": len({nl[u]["cluster"] for u in pu}),
        })
    with open(OUT / "Neighbourhood_Top_Pfams_2026.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(top_rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(top_rows)

    # --- the permutation test ----------------------------------------------------------------------
    enr_rows = []
    for g in ("NCLDV", "phage"):
        pool = [(c, j) for c in {l["contig"] for l in per_group_loci[g]}
                for j in range(bounds[c][0], bounds[c][1] + 1)]
        focal_windows = {(l["contig"], j) for l in per_group_loci[g]
                         for j in range(l["idx"] - WINDOW, l["idx"] + WINDOW + 1)}
        pool = [x for x in pool if x not in focal_windows]
        pool_arr = np.arange(len(pool))
        for unit in ("nr85_rep", "cluster", "all_loci"):
            ss = [l for l in per_group_loci[g] if l["rep"]] if unit == "nr85_rep" else per_group_loci[g]
            if not ss:
                continue
            by_cluster = unit == "cluster"
            observed = [window_pfams(l["contig"], l["idx"], l["lo"], l["hi"], pf)[0] for l in ss]
            obs_cl = defaultdict(set)
            for l, st in zip(ss, observed):
                for a in st:
                    obs_cl[a].add(l["cluster"])
            # "cluster" counts an mmseqs85 cluster once however many near-identical copies it holds,
            # which is what an independent observation is; "all_loci" counts every copy, and is
            # anticonservative exactly in proportion to how few clusters those copies come from.
            obs_n = ({a: len(c) for a, c in obs_cl.items()} if by_cluster
                     else Counter(a for s in observed for a in s))
            tested = [a for a, n in obs_n.items()
                      if n >= MIN_LOCI and (a.startswith("CAT:") or len(obs_cl[a]) >= MIN_CLUSTERS)]
            if not tested:
                continue
            ti = {a: i for i, a in enumerate(tested)}

            # Every window a draw can land on becomes one row of a membership matrix over the tested
            # Pfams, so a replicate is a gather-and-add rather than thousands of set intersections.
            # The rows are registered first and the matrix is stacked once, before any draw.
            tset = set(tested)
            rowid: dict[tuple, int] = {}

            def row_of(c: str, j: int) -> int:
                key = (c, j)
                r = rowid.get(key)
                if r is None:
                    r = len(rowid)
                    rowid[key] = r
                return r

            elig = [l for l in ss if l["n_orfs_contig"] >= 2 * MIN_GAP + 1]
            elig_ids = {id(l) for l in elig}
            contig_choices = [np.array([row_of(l["contig"], j) for j in range(l["lo"], l["hi"] + 1)
                                        if abs(j - l["idx"]) >= MIN_GAP], dtype=np.int64) for l in elig]
            pool_rows = np.array([row_of(c, j) for c, j in pool], dtype=np.int64)

            M = np.zeros((len(rowid), len(tested)), dtype=np.int32)
            for (c, j), r in rowid.items():
                got, _ = window_pfams(c, j, bounds[c][0], bounds[c][1], pf)
                for a in got & tset:
                    M[r, ti[a]] = 1

            def accumulate(draw_rows, members) -> np.ndarray:
                """Replicate counts: one per locus, or one per cluster however many loci it holds."""
                if not by_cluster:
                    acc = np.zeros((DRAWS, len(tested)), dtype=np.int32)
                    for rows_i in draw_rows:
                        acc += M[rows_i]
                    return acc
                groups: dict[str, list] = defaultdict(list)
                for rows_i, l in zip(draw_rows, members):
                    groups[l["cluster"]].append(rows_i)
                acc = np.zeros((DRAWS, len(tested)), dtype=np.int32)
                for rows_list in groups.values():
                    hit = M[rows_list[0]]
                    for rows_i in rows_list[1:]:
                        hit = np.maximum(hit, M[rows_i])
                    acc += hit
                return acc

            # BG_contig: a decoy on the same contig, at least MIN_GAP ORFs away
            null_c = accumulate([ch[rng.integers(ch.size, size=DRAWS)] for ch in contig_choices], elig)
            if by_cluster:
                obs_elig = {a: len({l["cluster"] for l, st in zip(ss, observed)
                                    if id(l) in elig_ids and a in st}) for a in tested}
                obs_elig = Counter(obs_elig)
            else:
                obs_elig = Counter(a for l, s in zip(ss, observed) if id(l) in elig_ids for a in s)

            # BG_pooled: a decoy anywhere on the group's contigs, outside every focal window
            null_p = accumulate([pool_rows[rng.integers(pool_rows.size, size=DRAWS)] for _ in ss], ss)

            block = []
            for a in tested:
                i = ti[a]
                is_cat = a.startswith("CAT:")
                row = {"host_group": g, "unit": unit, "pfam": a,
                       "pfam_name": a[4:] if is_cat else pname.get(a, ""),
                       "description": ("published neighbour-gene category (04_validate_architecture_classes_2026.py)"
                                       if is_cat else names.get(a, ("", "", ""))[2]),
                       "n_loci": len({l["cluster"] for l in ss}) if by_cluster else len(ss),
                       "n_loci_with_pfam": obs_n[a],
                       "pct_loci_with_pfam": round(100 * obs_n[a] / (len({l["cluster"] for l in ss})
                                                                     if by_cluster else len(ss)), 1),
                       "n_clusters_with_pfam": len({l["cluster"] for l, s in zip(ss, observed) if a in s}),
                       "n_contigs_with_pfam": len({l["contig"] for l, s in zip(ss, observed) if a in s})}
                n_elig = len({l["cluster"] for l in elig}) if by_cluster else len(elig)
                n_all = len({l["cluster"] for l in ss}) if by_cluster else len(ss)
                for tag, null, o, nd in (("BG_contig", null_c, obs_elig[a], n_elig),
                                         ("BG_pooled", null_p, obs_n[a], n_all)):
                    col = null[:, i]
                    exp = float(col.mean())
                    hi_p = (np.sum(col >= o) + 1) / (DRAWS + 1)
                    lo_p = (np.sum(col <= o) + 1) / (DRAWS + 1)
                    row[f"{tag}_n_loci_tested"] = nd
                    row[f"{tag}_observed"] = o
                    row[f"{tag}_expected"] = round(exp, 2)
                    row[f"{tag}_ratio"] = round(o / exp, 2) if exp > 0 else ("inf" if o else "")
                    row[f"{tag}_p"] = round(min(1.0, 2 * min(hi_p, lo_p)), 5)
                    row[f"{tag}_direction"] = "enriched" if o > exp else ("depleted" if o < exp else "equal")
                    # What a negative result here is worth: the smallest count this null would have
                    # called significant at a nominal two-sided 0.05, and that count as a fold change.
                    # Without it "not enriched" could mean anything from "flat" to "no power at all".
                    crit = int(np.quantile(col, 0.975)) + 1
                    row[f"{tag}_min_significant_count"] = crit
                    row[f"{tag}_detectable_ratio"] = round(crit / exp, 2) if exp > 0 else ""
                block.append(row)
            for tag in ("BG_contig", "BG_pooled"):
                q = bh(np.array([r[f"{tag}_p"] for r in block]))
                for r, v in zip(block, q):
                    r[f"{tag}_q_BH"] = round(float(v), 5)
            enr_rows += block
    enr_rows.sort(key=lambda r: (r["host_group"], r["unit"], r["BG_contig_q_BH"], -r["n_loci_with_pfam"]))
    with open(OUT / "Neighbourhood_Pfam_Enrichment_2026.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(enr_rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(enr_rows)

    # --- the three published categories, per locus and per annotated neighbour ----------------------
    cat_rows = []
    for g in ("NCLDV", "phage"):
        for unit in ("nr85_rep", "all_loci"):
            ss = [l for l in per_group_loci[g] if l["rep"]] if unit == "nr85_rep" else per_group_loci[g]
            n_nb = sum(l["n_nb_annotated"] for l in ss)
            for cname, rx in CONTEXT.items():
                loci_hit = 0
                nb_hit = 0
                for l in ss:
                    got, _ = window_pfams(l["contig"], l["idx"], l["lo"], l["hi"], pf)
                    if any(rx.search(pname.get(a, "")) for a in got):
                        loci_hit += 1
                    for j in range(max(l["lo"], l["idx"] - WINDOW), min(l["hi"], l["idx"] + WINDOW) + 1):
                        if j != l["idx"] and any(rx.search(pname.get(a, "")) for a in pf.get((l["contig"], j), ())):
                            nb_hit += 1
                cat_rows.append({"host_group": g, "unit": unit, "category": cname, "n_loci": len(ss),
                                 "n_loci_with_category": loci_hit,
                                 "pct_loci_with_category": round(100 * loci_hit / len(ss), 1),
                                 "n_annotated_neighbours": n_nb, "n_neighbours_in_category": nb_hit,
                                 "pct_of_annotated_neighbours": round(100 * nb_hit / max(n_nb, 1), 2)})
    with open(OUT / "Neighbourhood_Category_Rates_2026.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(cat_rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(cat_rows)

    # --- focal-ORF audit: the locus whose own ORF looks like something else -------------------------
    aud = []
    for l in loci:
        ds = [(a, 1) for a in pf.get((l["contig"], l["idx"]), set())]
        if not ds:
            state = "no_cut_ga_hit_on_focal_ORF"
        elif any(a in SBL_FAMS for a, _ in ds):
            state = "SBL_family_confirmed"
        else:
            state = "only_non_SBL_domains"
        if state == "only_non_SBL_domains":
            aud.append({"uid": l["uid"], "host_group": l["group"], "architecture_class": l["arch"],
                        "nr85_rep": l["rep"],
                        "focal_ORF_pfams": ",".join(sorted(a for a, _ in ds)),
                        "focal_ORF_pfam_names": ",".join(sorted(pname.get(a, a) for a, _ in ds)),
                        "architecture_string": (cat.get(l["uid"], {}) or {}).get("domain_architecture", "")})
    with open(OUT / "Neighbourhood_Focal_Domain_Audit_2026.tsv", "w", newline="", encoding="utf-8") as f:
        cols = ["uid", "host_group", "architecture_class", "nr85_rep", "focal_ORF_pfams",
                "focal_ORF_pfam_names", "architecture_string"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(aud)

    # --- text summary -------------------------------------------------------------------------------
    t = [f"Genomic neighbourhood of the viral PF00144 copies  (window +-{WINDOW} ORFs, {DRAWS} permutations, seed {SEED})",
         "",
         "What there is to work with", "-" * 74]
    for r in cov_rows:
        t.append(f"  {r['host_group']:<6} {r['unit']:<9} n={r['n_loci']:<5} contigs={r['n_contigs']:<5} "
                 f"clusters={r['n_mmseqs85_clusters']:<4} ORFs/contig median={r['median_orfs_on_contig']:<4} "
                 f"annotated neighbours median={r['median_annotated_neighbours']:<4} mean={r['mean_annotated_neighbours']:<5} "
                 f"BG_contig eligible={r['pct_loci_eligible_for_BG_contig']}%")
    t += ["", "The three published categories, per locus and per annotated neighbour", "-" * 74,
          f"  {'group':<6} {'unit':<9} {'category':<26} {'% of loci':>10} {'% of annotated neighbours':>27}"]
    for r in cat_rows:
        t.append(f"  {r['host_group']:<6} {r['unit']:<9} {r['category']:<26} "
                 f"{r['pct_loci_with_category']:>9.1f}% {r['pct_of_annotated_neighbours']:>26.2f}%")
    for g in ("NCLDV", "phage"):
        t += ["", f"{g}: Pfams beside the SBL more or less often than beside an ordinary gene on the same contigs",
              "  (one count per mmseqs85 cluster; BH q over the features tested in this block)", "-" * 74,
              f"  {'pfam':<10} {'name':<22} {'clu':>5} {'loci':>5} {'obs':>5} {'exp':>7} {'ratio':>6} {'q_contig':>9} {'q_pooled':>9}"]
        block = [r for r in enr_rows if r["host_group"] == g and r["unit"] == "cluster"]
        for r in block:
            if r["pfam"].startswith("CAT:"):
                t.append(f"  [{r['pfam'][4:]}: a ratio of {r['BG_contig_detectable_ratio']}x against BG_contig "
                         f"or {r['BG_pooled_detectable_ratio']}x against BG_pooled would have been detected]")
        cats = [r for r in block if r["pfam"].startswith("CAT:")]
        shown = cats + [r for r in block if not r["pfam"].startswith("CAT:")
                        and (r["BG_contig_q_BH"] < 0.10 or r["BG_pooled_q_BH"] < 0.10)]
        for r in cats + sorted([r for r in shown if r not in cats], key=lambda r: r["BG_contig_q_BH"])[:25]:
            t.append(f"  {r['pfam'].replace('CAT:', ''):<10} {r['pfam_name'][:22]:<22} {r['n_loci_with_pfam']:>5} "
                     f"{r['n_clusters_with_pfam']:>5} {r['BG_contig_observed']:>5} {r['BG_contig_expected']:>7} "
                     f"{str(r['BG_contig_ratio']):>6} {r['BG_contig_q_BH']:>9} {r['BG_pooled_q_BH']:>9}")
        if len(shown) == len(cats):
            t.append("  no Pfam accession reaches q < 0.10 against either null")
        t.append(f"  ({len(block)} features tested: every Pfam beside at least {MIN_LOCI} loci from at "
                 f"least {MIN_CLUSTERS} mmseqs85 clusters of this block, plus the three categories)")
    nc = sum(1 for a in aud if a["host_group"] == "NCLDV")
    t += ["", "Focal-ORF audit", "-" * 74,
          f"  loci whose own ORF carries only non-SBL Pfam domains in the whole-genome --cut_ga scan: "
          f"NCLDV {nc}/{len(per_group_loci['NCLDV'])}, phage {len(aud) - nc}/{len(per_group_loci['phage'])}",
          "  (an empty list is the expected answer and a further check that the focal ORF is the right",
          "   one: the earlier, uid-numbered version of this script put 43 NCLDV loci here, each of them",
          "   the gene one place along from the SBL)"]
    (OUT / "Neighbourhood_Summary_2026.txt").write_text("\n".join(t) + "\n", encoding="utf-8")
    print("\n".join(t))


if __name__ == "__main__":
    main()
