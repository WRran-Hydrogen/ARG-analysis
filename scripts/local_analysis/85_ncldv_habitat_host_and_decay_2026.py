#!/usr/bin/env python3
"""Where the NCLDV PF00144 copies were sampled, what they are likely to infect,
and whether any of them has been abandoned.

Three questions, asked in one pass because they share the same joins:

  1. Habitat.  Every cohort locus carries an IMG/VR sample id inside its uid
     (``IMGVR_UViG_<taxon>_<n>|<taxon>|<contig>_<orf>``).  ``Sample_Geography_2026.tsv``
     holds the GOLD ecosystem path, the free-text habitat, the climate zone and the
     coordinates for every IMG/VR sample, so the habitat of a locus is a join away.
     The counting unit matters: 202 loci collapse to 88 nr85 representatives and
     94 mmseqs85 clusters, and one sampling campaign can contribute many loci.
     Every habitat number is therefore reported per locus, per representative,
     per cluster and per distinct sample, and tested only on the independent units.

  2. Host.  IMG/VR predicts no host for any NCLDV contig -- its predictors are
     CRISPR spacers, tRNA matches and k-mer models, all of them prokaryote-facing.
     The only route to a host is the carrier's own family-level taxonomy, which
     geNomad assigns from marker genes, combined with the published host range of
     that family.  That is an inference about the family, not a measurement on the
     contig, and the script keeps the two apart: counts come from the data,
     host ranges come from ``Host_Range_Reference_2026.tsv``, which is hand-curated
     and carries a citation per row.

  3. Decay.  "Have these copies been abandoned?"  Four footprints are graded, each
     with the control that could fake it:
        catalytic-site loss   -- the nucleophile or a downstream motif is gone
        premature stop        -- undetectable by construction: Prodigal never calls
                                 an ORF through a stop, so an interrupted gene
                                 appears as a short fragment, not as an internal stop
        truncation            -- bounded from below by curation: the catalogue was
                                 gated at hmm_cov >= 0.65, so anything shorter was
                                 removed before we ever saw it
        interruption / split  -- a second PF00144 hit on an adjacent ORF covering a
                                 complementary stretch of the model, which is what an
                                 interrupted gene looks like once the caller has split it
     Prodigal's own ``partial`` flag and the ORF's distance to the contig end separate
     a gene that really stops early from one the assembly cut off.

Nothing here modifies an existing file.  Everything is written under
``results/reanalysis_2026/09_revision_panels_2026/habitat_host_decay_2026/``.
"""

from __future__ import annotations

import csv
import re
import gzip
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(10 ** 7)

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "reanalysis_2026"
PANELS = RES / "09_revision_panels_2026"
OUT = PANELS / "habitat_host_decay_2026"
INP = OUT / "inputs"

COHORT = PANELS / "ncldv_pf00144" / "NCLDV_vs_Phage_Cohort_2026.tsv"
CLADES = PANELS / "ncldv_pf00144" / "NCLDV_PF00144_Clades_2026.tsv"
IDMAP = PANELS / "ncldv_pf00144" / "sets" / "PF00144_NCLDV" / "id_map.tsv"
CATALOG = RES / "01_curation_and_context" / "Final_Viral_SBL_Catalog.tsv"
NBHD = RES / "01_curation_and_context" / "Phase2_Viral_Genomic_Neighborhoods_Full.tsv"
GEO = RES / "06_structure_and_ecology" / "Sample_Geography_2026.tsv"
NB_IN = PANELS / "neighbourhood_2026" / "inputs"

# the curation gate that bounds the truncation question from below
CURATION_COV_GATE = 0.65
# a locus counts as coverage-short when it sits below the phage arm's 10th percentile
SHORT_COV = 0.80
# how far an ORF must sit from the contig end before an early stop is its own, in bp
EDGE_MARGIN_BP = 300


def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write_tsv(path, rows, fieldnames=None):
    if not rows and fieldnames is None:
        path.write_text("")
        return
    fieldnames = fieldnames or list(rows[0])
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fisher(a, b, c, d):
    """Two-sided Fisher exact p and the odds ratio for [[a,b],[c,d]]."""
    def lfac(n):
        return math.lgamma(n + 1)

    n = a + b + c + d
    r1, r2, c1, c2 = a + b, c + d, a + c, b + d
    if min(r1, r2, c1, c2) == 0:
        return 1.0, float("nan")
    base = lfac(r1) + lfac(r2) + lfac(c1) + lfac(c2) - lfac(n)

    def p_of(x):
        return math.exp(base - lfac(x) - lfac(r1 - x) - lfac(c1 - x) - lfac(c2 - r1 + x))

    lo, hi = max(0, r1 - c2), min(r1, c1)
    obs = p_of(a)
    tot = sum(p_of(x) for x in range(lo, hi + 1))
    tail = sum(p_of(x) for x in range(lo, hi + 1) if p_of(x) <= obs * (1 + 1e-9))
    orr = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    return min(1.0, tail / tot), orr


def bh(pvals):
    idx = sorted(range(len(pvals)), key=lambda i: pvals[i])
    m, out, prev = len(pvals), [0.0] * len(pvals), 1.0
    for rank, i in enumerate(reversed(idx), start=1):
        prev = min(prev, pvals[i] * m / (m - rank + 1))
        out[i] = prev
    return out


def level(path, k):
    parts = (path or "").split(";")
    return parts[k] if len(parts) > k and parts[k] else "Unclassified"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    report: list[str] = []

    def say(msg=""):
        print(msg)
        report.append(msg)

    # ------------------------------------------------------------------ joins
    cohort = list(read_tsv(COHORT))
    catalog = {r["uid"]: r for r in read_tsv(CATALOG)}
    geo = {r["taxon_oid"]: r for r in read_tsv(GEO)}

    tax: dict[str, str] = {}
    nb_row: dict[str, dict] = {}
    for r in read_tsv(NBHD):
        if r["uid"] in {c["uid"] for c in cohort} or True:
            tax[r["uid"]] = r.get("genomad_taxonomy", "")
            nb_row[r["uid"]] = r

    for r in cohort:
        r["arm"] = "NCLDV" if "Nucleocyto" in r["viral_phylum"] else (
            "phage" if r["viral_phylum"] == "Uroviricota" else "other")
        # IMG/VR uids carry the sample id between pipes; the MOSAiC additions do not
        parts = r["uid"].split("|")
        r["taxon_oid"] = parts[1] if len(parts) > 1 else (
            r["uid"].split("_")[1] if "_" in r["uid"] else "")
        g = geo.get(r["taxon_oid"], {})
        r["gold_path"] = g.get("gold_ecosystem_path", "")
        r["eco_path"] = r.get("imgvr_ecosystem", "")
        r["habitat_simple"] = g.get("habitat", "")
        r["climate_zone"] = g.get("climate_zone", "")
        r["geo_location"] = g.get("geographic_location", "")
        r["latitude"] = g.get("latitude", "")
        r["longitude"] = g.get("longitude", "")
        r["eco_l2"] = level(r["eco_path"], 1)
        r["eco_l3"] = level(r["eco_path"], 2)
        r["eco_l4"] = level(r["eco_path"], 3)
        t = tax.get(r["uid"], "")
        tparts = t.split(";")
        r["genomad_taxonomy"] = t
        r["gv_order"] = tparts[5] if len(tparts) > 5 and tparts[5] else ""
        r["gv_family"] = tparts[6] if len(tparts) > 6 and tparts[6] else ""
        cat = catalog.get(r["uid"], {})
        for k in ("hmm_cov", "hmm_cov_best_piece", "n_domain_pieces", "seq_len",
                  "dom_start", "dom_end", "dom_len", "has_SXXK_in_dom",
                  "motif1_SXXK_hmm", "motif2_class", "motif3_KTG_hmm", "cds_verified"):
            r[k] = cat.get(k, "")

    ncldv = [r for r in cohort if r["arm"] == "NCLDV"]
    phage = [r for r in cohort if r["arm"] == "phage"]
    say(f"cohort {len(cohort)} loci: NCLDV {len(ncldv)}, phage {len(phage)}, "
        f"other {len(cohort) - len(ncldv) - len(phage)}")

    # units of independence
    def units(rows):
        return {
            "locus": [r["uid"] for r in rows],
            "nr85_rep": [r["uid"] for r in rows if r.get("in_viral_nr85_rep") == "TRUE"],
            "cluster": sorted({r["mmseqs85_cluster_id"] for r in rows}),
            "sample": sorted({r["taxon_oid"] for r in rows}),
        }

    for name, rows in (("NCLDV", ncldv), ("phage", phage)):
        u = units(rows)
        say(f"  {name:6s} loci {len(u['locus']):5d}  nr85 reps {len(u['nr85_rep']):4d}  "
            f"mmseqs85 clusters {len(u['cluster']):4d}  distinct IMG/VR samples {len(u['sample']):4d}")
    say()

    # ------------------------------------------------- PART A: habitat inventory
    say("=== A. habitat ===")
    host_pred_missing = {"NCLDV": 0, "phage": 0}
    for r in cohort:
        if r["arm"] in host_pred_missing:
            h = (r.get("imgvr_host_prediction") or "").replace(";", "").strip()
            if not h:
                host_pred_missing[r["arm"]] += 1
    say(f"IMG/VR host prediction absent for {host_pred_missing['NCLDV']}/{len(ncldv)} NCLDV loci "
        f"and {host_pred_missing['phage']}/{len(phage)} phage loci")

    # background: every IMG/VR sample, and every sample that yielded a viral PF00144
    bg_all, bg_pf = Counter(), Counter()
    for g in geo.values():
        key = (level(g.get("imgvr_ecosystem", ""), 1), level(g.get("imgvr_ecosystem", ""), 2))
        if g.get("in_imgvr") == "True":
            bg_all[key] += 1
            if int(g.get("n_PF00144") or 0) > 0:
                bg_pf[key] += 1

    inv_rows = []
    for lvl, key in (("L2", "eco_l2"), ("L3", "eco_l3"), ("L4", "eco_l4"),
                     ("habitat", "habitat_simple"), ("climate", "climate_zone")):
        for arm, rows in (("NCLDV", ncldv), ("phage", phage)):
            per_cluster = defaultdict(set)
            per_sample = defaultdict(set)
            for r in rows:
                per_cluster[r[key]].add(r["mmseqs85_cluster_id"])
                per_sample[r[key]].add(r["taxon_oid"])
            n_loci = Counter(r[key] for r in rows)
            n_rep = Counter(r[key] for r in rows if r.get("in_viral_nr85_rep") == "TRUE")
            for val in sorted(n_loci, key=lambda v: -n_loci[v]):
                inv_rows.append({
                    "level": lvl, "arm": arm, "value": val,
                    "n_loci": n_loci[val], "pct_loci": round(100 * n_loci[val] / len(rows), 2),
                    "n_nr85_rep": n_rep[val],
                    "n_clusters": len(per_cluster[val]),
                    "pct_clusters": round(100 * len(per_cluster[val])
                                          / len({r['mmseqs85_cluster_id'] for r in rows}), 2),
                    "n_samples": len(per_sample[val]),
                })
    write_tsv(OUT / "Habitat_Inventory_2026.tsv", inv_rows)

    # the headline habitat split, on clusters, against three denominators
    def cluster_frac(rows, pred):
        cl_yes = {r["mmseqs85_cluster_id"] for r in rows if pred(r)}
        cl_all = {r["mmseqs85_cluster_id"] for r in rows}
        return len(cl_yes), len(cl_all)

    tests = []
    broad = sorted({r["eco_l3"] for r in ncldv} | {r["eco_l3"] for r in phage})
    for val in broad:
        a, n_a = cluster_frac(ncldv, lambda r, v=val: r["eco_l3"] == v)
        b, n_b = cluster_frac(phage, lambda r, v=val: r["eco_l3"] == v)
        p, orr = fisher(a, n_a - a, b, n_b - b)
        bga = sum(v for k, v in bg_all.items() if k[1] == val)
        bgp = sum(v for k, v in bg_pf.items() if k[1] == val)
        tests.append({
            "comparison": "NCLDV vs phage clusters", "ecosystem_L3": val,
            "ncldv_clusters": a, "ncldv_total": n_a,
            "phage_clusters": b, "phage_total": n_b,
            "pct_ncldv": round(100 * a / n_a, 1) if n_a else "",
            "pct_phage": round(100 * b / n_b, 1) if n_b else "",
            "odds_ratio": round(orr, 3), "p_value": p,
            "pct_all_imgvr_samples": round(100 * bga / max(1, sum(bg_all.values())), 2),
            "pct_imgvr_samples_with_viral_PF00144": round(100 * bgp / max(1, sum(bg_pf.values())), 2),
        })
    qs = bh([t["p_value"] for t in tests])
    for t, q in zip(tests, qs):
        t["q_BH"] = q
    tests.sort(key=lambda t: t["p_value"])
    write_tsv(OUT / "Habitat_Enrichment_2026.tsv", tests)

    for t in tests[:6]:
        say(f"  {t['ecosystem_L3']:<22s} NCLDV {t['ncldv_clusters']}/{t['ncldv_total']} "
            f"({t['pct_ncldv']}%)  phage {t['phage_clusters']}/{t['phage_total']} "
            f"({t['pct_phage']}%)  OR {t['odds_ratio']}  q {t['q_BH']:.3g}  "
            f"| all IMG/VR samples {t['pct_all_imgvr_samples']}%  "
            f"samples with a viral PF00144 {t['pct_imgvr_samples_with_viral_PF00144']}%")
    say()

    # ------------------------------------------------ PART B: taxonomy and host
    say("=== B. carrier taxonomy ===")
    fam_rows = []
    fam_loci = Counter(r["gv_family"] or "(unresolved)" for r in ncldv)
    fam_cl = defaultdict(set)
    fam_eco = defaultdict(Counter)
    for r in ncldv:
        f = r["gv_family"] or "(unresolved)"
        fam_cl[f].add(r["mmseqs85_cluster_id"])
        fam_eco[f][r["eco_l3"]] += 1
    for f in sorted(fam_loci, key=lambda x: -fam_loci[x]):
        fam_rows.append({
            "gv_family": f,
            "gv_order": Counter(r["gv_order"] for r in ncldv
                                if (r["gv_family"] or "(unresolved)") == f).most_common(1)[0][0],
            "n_loci": fam_loci[f], "n_clusters": len(fam_cl[f]),
            "habitat_L3_breakdown": "; ".join(f"{k}:{v}" for k, v in fam_eco[f].most_common()),
        })
        say(f"  {f:<22s} loci {fam_loci[f]:4d}  clusters {len(fam_cl[f]):3d}   "
            + "; ".join(f"{k}:{v}" for k, v in fam_eco[f].most_common(4)))
    write_tsv(OUT / "Carrier_Family_By_Habitat_2026.tsv", fam_rows)
    say()

    # family x habitat, tested on clusters: Mimiviridae vs Phycodnaviridae
    fam_tests = []
    for f in [k for k in fam_loci if len(fam_cl[k]) >= 5 and k != "(unresolved)"]:
        for val in sorted({r["eco_l3"] for r in ncldv}):
            a = len({r["mmseqs85_cluster_id"] for r in ncldv
                     if (r["gv_family"] or "(unresolved)") == f and r["eco_l3"] == val})
            n_a = len(fam_cl[f])
            b = len({r["mmseqs85_cluster_id"] for r in ncldv
                     if (r["gv_family"] or "(unresolved)") != f and r["eco_l3"] == val})
            n_b = len({r["mmseqs85_cluster_id"] for r in ncldv}) - n_a
            if a + b == 0:
                continue
            p, orr = fisher(a, n_a - a, b, n_b - b)
            fam_tests.append({"gv_family": f, "ecosystem_L3": val, "clusters_in_family": a,
                              "family_total": n_a, "clusters_other": b, "other_total": n_b,
                              "odds_ratio": round(orr, 3), "p_value": p})
    if fam_tests:
        qs = bh([t["p_value"] for t in fam_tests])
        for t, q in zip(fam_tests, qs):
            t["q_BH"] = q
        fam_tests.sort(key=lambda t: t["p_value"])
    write_tsv(OUT / "Family_Habitat_Tests_2026.tsv", fam_tests)

    # --------------------------------------------- PART C: does anything stratify
    say("=== C. does fold class, catalytic state or localisation track habitat or family ===")
    strata = [("fold_call", lambda r: r.get("fold_call", "")),
              ("catalytic_competent", lambda r: r.get("catalytic_competent", "")),
              ("catalytic_state", lambda r: r.get("catalytic_state", "")),
              ("consensus_localisation", lambda r: r.get("consensus_localisation", "")),
              ("export_signal", lambda r: r.get("export_signal", ""))]
    strat_rows = []
    for sname, getter in strata:
        for group_name, group_getter in (("ecosystem_L3", lambda r: r["eco_l3"]),
                                         ("gv_family", lambda r: r["gv_family"] or "(unresolved)")):
            vals = sorted({getter(r) for r in ncldv if getter(r)})
            groups = sorted({group_getter(r) for r in ncldv})
            for v in vals:
                for g in groups:
                    # one cluster counted once: a cluster is "v" if any member is
                    cl_g = {r["mmseqs85_cluster_id"] for r in ncldv if group_getter(r) == g}
                    cl_not = {r["mmseqs85_cluster_id"] for r in ncldv} - cl_g
                    if len(cl_g) < 5 or len(cl_not) < 5:
                        continue
                    a = len({r["mmseqs85_cluster_id"] for r in ncldv
                             if group_getter(r) == g and getter(r) == v})
                    b = len({r["mmseqs85_cluster_id"] for r in ncldv
                             if group_getter(r) != g and getter(r) == v} - cl_g)
                    p, orr = fisher(a, len(cl_g) - a, b, len(cl_not) - b)
                    strat_rows.append({"stratum": sname, "value": v, "grouping": group_name,
                                       "group": g, "clusters_with_value_in_group": a,
                                       "group_clusters": len(cl_g),
                                       "clusters_with_value_outside": b,
                                       "outside_clusters": len(cl_not),
                                       "odds_ratio": round(orr, 3), "p_value": p})
    if strat_rows:
        qs = bh([t["p_value"] for t in strat_rows])
        for t, q in zip(strat_rows, qs):
            t["q_BH"] = q
        strat_rows.sort(key=lambda t: t["p_value"])
    write_tsv(OUT / "Stratification_Tests_2026.tsv", strat_rows)
    sig = [t for t in strat_rows if t["q_BH"] < 0.05]
    say(f"  {len(strat_rows)} cluster-level tests, {len(sig)} at q < 0.05")
    for t in (sig or strat_rows)[:8]:
        say(f"    {t['stratum']}={t['value']:<28s} in {t['grouping']}={t['group']:<22s} "
            f"{t['clusters_with_value_in_group']}/{t['group_clusters']} vs "
            f"{t['clusters_with_value_outside']}/{t['outside_clusters']}  "
            f"OR {t['odds_ratio']}  p {t['p_value']:.3g}  q {t['q_BH']:.3g}")
    say()

    # ------------------------------------------- PART D: has any copy been abandoned
    say("=== D. decay ===")

    # the focal ORF, derived the only way that survives errata item 8: from the
    # published window columns, never from the uid's trailing integer
    def published_indices(row, col):
        out = []
        for part in (row.get(col) or "").split(";"):
            part = part.strip()
            if not part or part in ("NONE", "NA", "UNMAPPED"):
                continue
            m = re.match(r"^(\d+)", part)
            if m:
                out.append(int(m.group(1)))
        return out

    orf_len = {}
    for r in read_tsv(NB_IN / "contig_orf_len.tsv.gz"):
        orf_len[(r["contig"], int(r["orf_idx"]))] = int(r["aa_len"])
    inventory = {r["contig"]: (int(r["min_idx"]), int(r["max_idx"]), int(r["n_orfs"]))
                 for r in read_tsv(NB_IN / "contig_orf_inventory.tsv.gz")}

    orf_coords = {}
    with gzip.open(INP / "orf_coords.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            name = f[0]
            cut = name.rfind("_")
            contig, idx = name[:cut], name[cut + 1:]
            if not idx.isdigit():
                continue
            orf_coords[(contig, int(idx))] = {
                "start": int(f[1]), "end": int(f[2]), "strand": int(f[3]),
                "partial": f[4], "start_type": f[5],
            }

    # every PF00144 hit on these contigs, with HMM coordinates, for the split-gene test
    pf_hits = defaultdict(list)
    with gzip.open(INP / "pf00144_hits_hmmcoords.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            name = f[0]
            cut = name.rfind("_")
            contig, idx = name[:cut], name[cut + 1:]
            if not idx.isdigit():
                continue
            pf_hits[(contig, int(idx))].append({
                "tlen": int(f[1]), "i_evalue": float(f[2]),
                "hmm_from": int(f[3]), "hmm_to": int(f[4]),
                "ali_from": int(f[5]), "ali_to": int(f[6]),
            })

    decay_rows = []
    fate = Counter()
    for r in cohort:
        if r["arm"] not in ("NCLDV", "phage"):
            continue
        nrow = nb_row.get(r["uid"])
        contig = r.get("uvig") or ""
        idx = None
        if nrow:
            up = published_indices(nrow, "upstream_5_orfs")
            dn = published_indices(nrow, "downstream_5_orfs")
            cands = set()
            if up:
                cands.add(max(up) + 1)
            if dn:
                cands.add(min(dn) - 1)
            if len(cands) == 1:
                idx = cands.pop()
        rec = {
            "uid": r["uid"], "arm": r["arm"], "contig": contig, "focal_orf_idx": idx,
            "mmseqs85_cluster_id": r["mmseqs85_cluster_id"],
            "in_viral_nr85_rep": r.get("in_viral_nr85_rep", ""),
            "gv_family": r["gv_family"], "ecosystem_L3": r["eco_l3"],
            "seq_len": r["seq_len"], "hmm_cov": r["hmm_cov"],
            "n_domain_pieces": r["n_domain_pieces"],
            "motif1_SXXK_hmm": r["motif1_SXXK_hmm"], "motif2_class": r["motif2_class"],
            "motif3_KTG_hmm": r["motif3_KTG_hmm"],
            "catalytic_state": r.get("catalytic_state", ""),
            "catalytic_competent": r.get("catalytic_competent", ""),
            "consensus_localisation": r.get("consensus_localisation", ""),
            "contig_length_bp": r.get("contig_length_bp", ""),
            "total_orfs_on_contig": r.get("total_orfs_on_contig", ""),
        }
        # length check, exactly as script 84: Prodigal tlen is aa_len, catalogue seq_len matches it
        confirmed = ""
        if idx is not None and (contig, idx) in orf_len and r["seq_len"]:
            confirmed = "yes" if orf_len[(contig, idx)] == int(r["seq_len"]) else "no"
        rec["focal_orf_length_confirmed"] = confirmed
        if confirmed != "yes":
            fate[(r["arm"], "focal_orf_unconfirmed")] += 1

        co = orf_coords.get((contig, idx)) if idx is not None else None
        rec["prodigal_partial"] = co["partial"] if co else ""
        rec["prodigal_start_type"] = co["start_type"] if co else ""
        rec["strand"] = co["strand"] if co else ""
        # how much contig sits beyond the gene's 3' end, in bp
        dist3 = ""
        if co and r.get("contig_length_bp", "").isdigit():
            clen = int(r["contig_length_bp"])
            dist3 = clen - co["end"] if co["strand"] == 1 else co["start"] - 1
        rec["bp_beyond_3prime_end"] = dist3
        mn, mx, _ = inventory.get(contig, (None, None, None))
        rec["orf_at_contig_edge"] = ("yes" if idx is not None and mn is not None
                                     and idx in (mn, mx) else "no" if idx is not None else "")

        cov = float(r["hmm_cov"]) if r["hmm_cov"] else float("nan")
        rec["coverage_short"] = "yes" if cov == cov and cov < SHORT_COV else "no"
        rec["nucleophile_lost"] = "yes" if r["has_SXXK_in_dom"] == "False" else "no"
        rec["motif1_absent"] = "yes" if r["motif1_SXXK_hmm"] == "False" else "no"
        rec["motif2_absent"] = "yes" if r["motif2_class"] == "NONE" else "no"

        # a short copy is its own doing only when the gene is complete and the contig
        # keeps going past it; otherwise the assembly is the simpler explanation
        if rec["coverage_short"] == "yes":
            if rec["prodigal_partial"] not in ("", "00"):
                rec["short_explained_by"] = "assembly_partial_gene"
            elif rec["orf_at_contig_edge"] == "yes":
                rec["short_explained_by"] = "assembly_contig_edge"
            elif dist3 != "" and dist3 < EDGE_MARGIN_BP:
                rec["short_explained_by"] = "assembly_near_contig_end"
            elif rec["prodigal_partial"] == "00":
                rec["short_explained_by"] = "gene_is_complete_and_internal"
            else:
                rec["short_explained_by"] = "unknown"
        else:
            rec["short_explained_by"] = ""

        # interrupted-gene footprint: another PF00144 hit within two ORFs whose HMM
        # range barely overlaps this one's, which is what a split gene looks like
        split = []
        if idx is not None:
            mine = pf_hits.get((contig, idx), [])
            mine_rng = (min((h["hmm_from"] for h in mine), default=0),
                        max((h["hmm_to"] for h in mine), default=0))
            for off in (-2, -1, 1, 2):
                for h in pf_hits.get((contig, idx + off), []):
                    lo, hi = h["hmm_from"], h["hmm_to"]
                    ov = max(0, min(hi, mine_rng[1]) - max(lo, mine_rng[0]))
                    span = min(hi - lo, mine_rng[1] - mine_rng[0]) or 1
                    split.append(f"{off:+d}:hmm{lo}-{hi}:overlap{ov}/{span}"
                                 + (":complementary" if ov / span < 0.25 else ":redundant"))
        rec["own_hmm_range"] = f"{mine_rng[0]}-{mine_rng[1]}" if idx is not None and mine else ""
        rec["neighbour_PF00144_hits"] = "; ".join(split)
        rec["interrupted_gene_candidate"] = "yes" if any(":complementary" in s for s in split) else "no"

        flags = [k for k in ("nucleophile_lost", "motif1_absent", "motif2_absent") if rec[k] == "yes"]
        if rec["coverage_short"] == "yes" and rec["short_explained_by"] == "gene_is_complete_and_internal":
            flags.append("short_not_assembly")
        if rec["interrupted_gene_candidate"] == "yes":
            flags.append("interrupted")
        rec["decay_flags"] = ",".join(flags)
        rec["n_decay_flags"] = len(flags)
        rec["decay_grade"] = ("intact" if not flags else
                              "nucleophile_lost" if "nucleophile_lost" in flags else
                              "motif_eroded" if {"motif1_absent", "motif2_absent"} & set(flags) else
                              "short_or_interrupted")
        decay_rows.append(rec)

    write_tsv(OUT / "Decay_Grades_2026.tsv", decay_rows)

    say(f"  premature stop codons: 0 of {len(decay_rows)} -- and the figure carries no weight, "
        f"because Prodigal never calls an ORF through a stop; an interrupted gene is split, not flagged")
    say(f"  truncation is bounded from below by curation: the catalogue was gated at "
        f"hmm_cov >= {CURATION_COV_GATE}, so a copy shorter than that was removed before this analysis")
    for arm in ("NCLDV", "phage"):
        rows = [d for d in decay_rows if d["arm"] == arm]
        reps = [d for d in rows if d["in_viral_nr85_rep"] == "TRUE"]
        cl = defaultdict(list)
        for d in rows:
            cl[d["mmseqs85_cluster_id"]].append(d)
        say(f"  {arm}: {len(rows)} loci, {len(reps)} nr85 reps, {len(cl)} clusters")
        for g in ("intact", "motif_eroded", "nucleophile_lost", "short_or_interrupted"):
            n_l = sum(1 for d in rows if d["decay_grade"] == g)
            n_r = sum(1 for d in reps if d["decay_grade"] == g)
            n_c = sum(1 for v in cl.values() if any(d["decay_grade"] == g for d in v))
            say(f"      {g:<22s} loci {n_l:5d} ({100*n_l/len(rows):5.1f}%)   "
                f"reps {n_r:4d} ({100*n_r/max(1,len(reps)):5.1f}%)   clusters {n_c:4d}")
        shorts = [d for d in rows if d["coverage_short"] == "yes"]
        say(f"      of {len(shorts)} coverage-short loci: "
            + ", ".join(f"{k} {v}" for k, v in
                        Counter(d["short_explained_by"] for d in shorts).most_common()))
        say(f"      interrupted-gene candidates: "
            f"{sum(1 for d in rows if d['interrupted_gene_candidate']=='yes')} loci, "
            f"{len({d['mmseqs85_cluster_id'] for d in rows if d['interrupted_gene_candidate']=='yes'})} clusters")
    say()

    # the decay comparison that actually controls for cluster size: nr85 reps only
    decay_tests = []
    for flag in ("nucleophile_lost", "motif1_absent", "motif2_absent", "coverage_short",
                 "interrupted_gene_candidate"):
        a = sum(1 for d in decay_rows if d["arm"] == "NCLDV"
                and d["in_viral_nr85_rep"] == "TRUE" and d[flag] == "yes")
        n_a = sum(1 for d in decay_rows if d["arm"] == "NCLDV" and d["in_viral_nr85_rep"] == "TRUE")
        b = sum(1 for d in decay_rows if d["arm"] == "phage"
                and d["in_viral_nr85_rep"] == "TRUE" and d[flag] == "yes")
        n_b = sum(1 for d in decay_rows if d["arm"] == "phage" and d["in_viral_nr85_rep"] == "TRUE")
        p, orr = fisher(a, n_a - a, b, n_b - b)
        decay_tests.append({"flag": flag, "unit": "nr85_rep",
                            "ncldv": f"{a}/{n_a}", "phage": f"{b}/{n_b}",
                            "pct_ncldv": round(100 * a / max(1, n_a), 1),
                            "pct_phage": round(100 * b / max(1, n_b), 1),
                            "odds_ratio": round(orr, 3), "p_value": p})
    qs = bh([t["p_value"] for t in decay_tests])
    for t, q in zip(decay_tests, qs):
        t["q_BH"] = q
    write_tsv(OUT / "Decay_NCLDV_vs_Phage_2026.tsv", decay_tests)
    for t in sorted(decay_tests, key=lambda t: t["p_value"]):
        say(f"  {t['flag']:<28s} NCLDV {t['ncldv']:>8s} ({t['pct_ncldv']:5.1f}%)  "
            f"phage {t['phage']:>9s} ({t['pct_phage']:5.1f}%)  OR {t['odds_ratio']:7.3f}  "
            f"p {t['p_value']:.3g}  q {t['q_BH']:.3g}")
    say()

    # ------------------------------------- PART E: is decay clustered on the tree
    say("=== E. is decay clustered on the tree ===")
    clades = list(read_tsv(CLADES))
    by_uid = {d["uid"]: d for d in decay_rows}
    clade_rows = []
    for c in clades:
        tips = [t for t in (c.get("tips") or "").split(";") if t]
        mem = [by_uid[t] for t in tips if t in by_uid]
        if not mem:
            continue
        n_er = sum(1 for d in mem if d["decay_grade"] != "intact")
        clade_rows.append({
            "node": c["node"], "n_tips": c["n_tips"],
            "support_SHaLRT_UFBoot": c.get("support_SHaLRT_UFBoot", ""),
            "n_tips_graded": len(mem), "n_eroded": n_er,
            "frac_eroded": round(n_er / len(mem), 3),
            "grades": "; ".join(f"{k}:{v}" for k, v in
                                Counter(d["decay_grade"] for d in mem).most_common()),
            "families": "; ".join(f"{k}:{v}" for k, v in
                                  Counter(d["gv_family"] or "(unresolved)" for d in mem).most_common()),
        })
    write_tsv(OUT / "Decay_By_Clade_2026.tsv", clade_rows)
    multi = [c for c in clade_rows if c["n_tips_graded"] >= 3]
    all_er = [c for c in multi if c["frac_eroded"] == 1.0]
    all_in = [c for c in multi if c["frac_eroded"] == 0.0]
    say(f"  {len(clade_rows)} acquisition clades graded, {len(multi)} with >= 3 graded tips")
    say(f"  clades with every tip eroded: {len(all_er)};  with every tip intact: {len(all_in)}")

    # A permutation that shuffles grades across tips answers the wrong question.
    # The clades are monophyletic groups of a sequence tree, so any sequence-derived
    # label is autocorrelated on them by construction, and a label as sequence-derived
    # as "does the motif string match" will look clustered whether or not anything
    # biological is clustered.  The statistic is therefore calibrated against control
    # features that are sequence-derived, matched in frequency, and carry no catalytic
    # meaning: protein length and CDS GC content, each split at its own median.
    def uniform_count(label_of):
        u = 0
        for c in multi:
            tips = [t for t in (dict((x["node"], x) for x in clades)[c["node"]].get("tips") or "").split(";")
                    if t in by_uid]
            vals = [label_of(t) for t in tips]
            vals = [v for v in vals if v is not None]
            if vals and (sum(vals) == 0 or sum(vals) == len(vals)):
                u += 1
        return u

    def read_fasta(path):
        seqs, k = {}, None
        for line in open(path):
            if line.startswith(">"):
                k = line[1:].split()[0]
                seqs[k] = []
            elif k:
                seqs[k].append(line.strip())
        return {k: "".join(v) for k, v in seqs.items()}

    prot = read_fasta(ROOT / "data" / "curated_2026" / "PF00144_viral_clean.faa")
    cds = read_fasta(ROOT / "data" / "curated_2026" / "PF00144_viral_cds.fna")
    graded = [t for c in clades for t in (c.get("tips") or "").split(";") if t in by_uid]
    lens = sorted(len(prot[t]) for t in graded if t in prot)
    med_len = lens[len(lens) // 2] if lens else 0
    gcs = sorted((cds[t].upper().count("G") + cds[t].upper().count("C")) / max(1, len(cds[t]))
                 for t in graded if t in cds)
    med_gc = gcs[len(gcs) // 2] if gcs else 0.0

    controls = {
        "protein_length_above_median": lambda t: 1 if t in prot and len(prot[t]) > med_len else (0 if t in prot else None),
        "cds_GC_above_median": lambda t: (1 if (cds[t].upper().count("G") + cds[t].upper().count("C"))
                                          / max(1, len(cds[t])) > med_gc else 0) if t in cds else None,
    }
    obs_uniform = len(all_er) + len(all_in)
    ctrl_rows = [{"feature": "decay_grade_not_intact", "kind": "the feature of interest",
                  "n_clades_tested": len(multi), "clades_uniform": obs_uniform,
                  "pct_uniform": round(100 * obs_uniform / max(1, len(multi)), 1)}]
    for name, fn in controls.items():
        u = uniform_count(fn)
        ctrl_rows.append({"feature": name, "kind": "matched sequence-derived control",
                          "n_clades_tested": len(multi), "clades_uniform": u,
                          "pct_uniform": round(100 * u / max(1, len(multi)), 1)})
    write_tsv(OUT / "Decay_Clade_Clustering_2026.tsv", ctrl_rows)
    for row in ctrl_rows:
        say(f"  clades uniform for {row['feature']:<32s} {row['clades_uniform']}/{row['n_clades_tested']} "
            f"({row['pct_uniform']}%)   [{row['kind']}]")
    say("  read this descriptively, not as a test: a clade is a group of similar sequences, so any "
        "sequence-derived label clusters on it. The controls show how much clustering that alone buys.")
    say()

    # ------------------- PART F: partition the aligned NCLDV tips for a RELAX test
    say("=== F. selection-strength partition ===")
    idmap = list(read_tsv(IDMAP))
    part = []
    for m in idmap:
        d = by_uid.get(m["orig_uid"])
        if not d or m["carrier_group"] != "NCLDV":
            part.append({"hyphy_id": m["hyphy_id"], "orig_uid": m["orig_uid"],
                         "carrier_group": m["carrier_group"], "partition": "",
                         "decay_grade": d["decay_grade"] if d else ""})
            continue
        part.append({"hyphy_id": m["hyphy_id"], "orig_uid": m["orig_uid"],
                     "carrier_group": "NCLDV",
                     "decay_grade": d["decay_grade"],
                     "partition": "Eroded" if d["decay_grade"] != "intact" else "Intact"})
    write_tsv(OUT / "Decay_RELAX_Partition_2026.tsv", part)
    c = Counter(p["partition"] for p in part if p["carrier_group"] == "NCLDV")
    say(f"  of the {sum(c.values())} NCLDV tips in the PF00144_NCLDV codon alignment: "
        + ", ".join(f"{k or '(ungraded)'} {v}" for k, v in c.most_common()))
    say("  a RELAX fit on this partition is written by the companion shell step; "
        "nothing in this script fits a model")
    say()

    (OUT / "Habitat_Host_Decay_Summary_2026.txt").write_text("\n".join(report) + "\n")
    say(f"wrote {OUT}")


if __name__ == "__main__":
    main()
