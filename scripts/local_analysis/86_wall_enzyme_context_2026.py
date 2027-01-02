#!/usr/bin/env python3
"""Does the carrier genome hold the rest of a cell-wall-breaching toolkit?

The habitat and taxonomy work puts most of the NCLDV PF00144 carriers in two
families whose hosts are walled algae or wall-less protists, and the one family
with a rigid-walled host -- Phycodnaviridae, whose chloroviruses infect Chlorella --
is also the family with a published wall-degrading repertoire: PBCV-1 carries two
chitinases, a chitosanase, a beta-1,3-glucanase and an alginate-lyase-like enzyme,
while entry itself is done by the packaged protein A561L.

So the entry hypothesis -- that a serine hydrolase helps the virus get in -- makes a
prediction that can be checked without any new biology: if these copies are part of
a wall-breaching toolkit, the rest of that toolkit should sit on the same genome.
This script asks whether it does, for a panel of Pfam families fixed before the
counting, at two scales: the whole carrier contig, and the same five-ORF window the
neighbourhood analysis used.

The panel is split three ways, because the three mean different things:
  host_wall_polysaccharide  enzymes that act on the polysaccharides of a eukaryotic
                            algal wall -- the PBCV-1 repertoire and its relatives
  peptidoglycan             the bacterial-wall set, which is the phage arm's positive
                            control and which should be absent from a eukaryotic-host
                            virus if the annotation is behaving
  carbohydrate_esterase     ester-bond enzymes on sugars, the activity a family VIII
                            fold would be closest to

Counting is cluster-aware, as in script 84: an mmseqs85 cluster counts once, so a
family that happens to sit beside forty near-identical copies contributes one
observation and not forty.  Reads script 85's Decay_Grades_2026.tsv for the focal ORF
index, which is derived from the published window columns rather than from the uid
(errata item 8).  Writes nothing outside habitat_host_decay_2026/.
"""

from __future__ import annotations

import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(10 ** 7)

ROOT = Path(__file__).resolve().parents[2]
PANELS = ROOT / "results" / "reanalysis_2026" / "09_revision_panels_2026"
OUT = PANELS / "habitat_host_decay_2026"
NB_IN = PANELS / "neighbourhood_2026" / "inputs"
WINDOW = 5

PANEL = {
    "host_wall_polysaccharide": {
        "PF00704": "Glyco_hydro_18 (chitinase, the PBCV-1 chitinase family)",
        "PF00182": "Glyco_hydro_19 (chitinase class I)",
        "PF00187": "Chitin_bind_1",
        "PF01522": "Polysacc_deac_1 (polysaccharide deacetylase, CE4; chitin deacetylase)",
        "PF00933": "Glyco_hydro_3",
        "PF01055": "Glyco_hydro_31_2nd",
        "PF10566": "Glyco_hydro_97",
        "PF12708": "Pect-lyase_RHGA_epim (pectate-lyase-like)",
        "PF03283": "PAE (pectinacetylesterase)",
        "PF02018": "CBM_4_9 (carbohydrate binding)",
        "PF13385": "Laminin_G_3 (concanavalin-A-like lectin/glucanase)",
    },
    "peptidoglycan": {
        "PF00959": "Phage_lysozyme",
        "PF01510": "Amidase_2 (N-acetylmuramoyl-L-alanine amidase)",
        "PF01520": "Amidase_3 (N-acetylmuramoyl-L-alanine amidase)",
        "PF01183": "Glyco_hydro_25 (lysozyme-like)",
        "PF05838": "Glyco_hydro_108",
        "PF01471": "PG_binding_1",
    },
    "carbohydrate_esterase": {
        "PF03629": "SASA (sialic-acid-specific acetylesterase)",
        "PF00756": "Esterase (putative esterase)",
        "PF00135": "COesterase (carboxylesterase)",
        "PF02230": "Abhydrolase_2 (phospholipase/carboxylesterase)",
        "PF00884": "Sulfatase",
    },
}
ALL_PANEL = {acc: (cat, name) for cat, d in PANEL.items() for acc, name in d.items()}


def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def fisher(a, b, c, d):
    def lfac(n):
        return math.lgamma(n + 1)
    n = a + b + c + d
    r1, r2, c1, c2 = a + b, c + d, a + c, b + d
    if min(r1, r2, c1, c2) == 0:
        return 1.0, float("nan")
    base = lfac(r1) + lfac(r2) + lfac(c1) + lfac(c2) - lfac(n)
    p_of = lambda x: math.exp(base - lfac(x) - lfac(r1 - x) - lfac(c1 - x) - lfac(c2 - r1 + x))
    lo, hi = max(0, r1 - c2), min(r1, c1)
    obs = p_of(a)
    tot = sum(p_of(x) for x in range(lo, hi + 1))
    tail = sum(p_of(x) for x in range(lo, hi + 1) if p_of(x) <= obs * (1 + 1e-9))
    return min(1.0, tail / tot), ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))


def bh(p):
    idx = sorted(range(len(p)), key=lambda i: p[i])
    m, out, prev = len(p), [0.0] * len(p), 1.0
    for rank, i in enumerate(reversed(idx), start=1):
        prev = min(prev, p[i] * m / (m - rank + 1))
        out[i] = prev
    return out


def main() -> None:
    loci = [r for r in read_tsv(OUT / "Decay_Grades_2026.tsv") if r["focal_orf_idx"]]
    contig_pfams: dict[str, set[str]] = defaultdict(set)
    by_orf: dict[tuple[str, int], set[str]] = defaultdict(set)
    for r in read_tsv(NB_IN / "contig_orf_pfam.tsv.gz"):
        contig_pfams[r["contig"]].add(r["pfam"])
        by_orf[(r["contig"], int(r["orf_idx"]))].add(r["pfam"])

    rows = []
    for r in loci:
        c, i = r["contig"], int(r["focal_orf_idx"])
        whole = contig_pfams.get(c, set())
        win = set()
        for j in range(i - WINDOW, i + WINDOW + 1):
            if j != i:
                win |= by_orf.get((c, j), set())
        rows.append({
            "uid": r["uid"], "arm": r["arm"], "mmseqs85_cluster_id": r["mmseqs85_cluster_id"],
            "gv_family": r["gv_family"], "ecosystem_L3": r["ecosystem_L3"],
            "decay_grade": r["decay_grade"],
            "panel_on_contig": ";".join(sorted(whole & set(ALL_PANEL))),
            "panel_in_window": ";".join(sorted(win & set(ALL_PANEL))),
            "_whole": whole, "_win": win,
        })

    tests = []
    for scale, key in (("whole_contig", "_whole"), ("window_5_orfs", "_win")):
        for cat, members in PANEL.items():
            for label, accs in [(f"ANY {cat}", set(members))] + [
                    (f"{a} {members[a]}", {a}) for a in members]:
                counts = {}
                for arm in ("NCLDV", "phage"):
                    sub = [x for x in rows if x["arm"] == arm]
                    cl_all = {x["mmseqs85_cluster_id"] for x in sub}
                    cl_hit = {x["mmseqs85_cluster_id"] for x in sub if x[key] & accs}
                    counts[arm] = (len(cl_hit), len(cl_all),
                                   sum(1 for x in sub if x[key] & accs), len(sub))
                (a, n_a, la, nla), (b, n_b, lb, nlb) = counts["NCLDV"], counts["phage"]
                if a + b == 0 and not label.startswith("ANY"):
                    continue
                p, orr = fisher(a, n_a - a, b, n_b - b)
                tests.append({
                    "scale": scale, "category": cat, "feature": label,
                    "ncldv_clusters": a, "ncldv_clusters_total": n_a,
                    "ncldv_loci": la, "ncldv_loci_total": nla,
                    "phage_clusters": b, "phage_clusters_total": n_b,
                    "phage_loci": lb, "phage_loci_total": nlb,
                    "pct_ncldv_clusters": round(100 * a / max(1, n_a), 2),
                    "pct_phage_clusters": round(100 * b / max(1, n_b), 2),
                    "odds_ratio": round(orr, 3) if orr == orr else "",
                    "p_value": p,
                })
    qs = bh([t["p_value"] for t in tests])
    for t, q in zip(tests, qs):
        t["q_BH"] = q

    with (OUT / "Wall_Enzyme_Context_2026.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tests[0]), delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(tests)
    with (OUT / "Wall_Enzyme_Per_Locus_2026.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[k for k in rows[0] if not k.startswith("_")],
                           delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    out = []
    out.append(f"{len(rows)} loci with a confirmed focal ORF: "
               f"NCLDV {sum(1 for r in rows if r['arm']=='NCLDV')}, "
               f"phage {sum(1 for r in rows if r['arm']=='phage')}")
    out.append("")
    for scale in ("whole_contig", "window_5_orfs"):
        out.append(f"--- {scale}, clusters carrying the panel ---")
        for t in [x for x in tests if x["scale"] == scale and x["feature"].startswith("ANY")]:
            out.append(f"  {t['feature']:<34s} NCLDV {t['ncldv_clusters']:3d}/{t['ncldv_clusters_total']:3d} "
                       f"({t['pct_ncldv_clusters']:5.2f}%)   phage {t['phage_clusters']:3d}/"
                       f"{t['phage_clusters_total']:3d} ({t['pct_phage_clusters']:5.2f}%)   "
                       f"OR {t['odds_ratio']}  p {t['p_value']:.3g}  q {t['q_BH']:.3g}")
        hits = [t for t in tests if t["scale"] == scale and not t["feature"].startswith("ANY")
                and t["ncldv_clusters"] > 0]
        out.append(f"  individual families present beside an NCLDV copy at this scale: {len(hits)}")
        for t in sorted(hits, key=lambda x: -x["ncldv_clusters"]):
            out.append(f"      {t['feature']:<62s} NCLDV {t['ncldv_clusters']}/{t['ncldv_clusters_total']} "
                       f"clusters, phage {t['phage_clusters']}/{t['phage_clusters_total']}")
        out.append("")
    # how much of a genome a "whole contig" actually is, which bounds every
    # absence reported above
    cohort = {r["uid"]: r for r in read_tsv(PANELS / "ncldv_pf00144" / "NCLDV_vs_Phage_Cohort_2026.tsv")}
    out.append("--- how much genome the contig scale covers ---")
    for arm in ("NCLDV", "phage"):
        L = sorted(int(cohort[x["uid"]]["contig_length_bp"]) for x in rows
                   if x["arm"] == arm and cohort.get(x["uid"], {}).get("contig_length_bp", "").isdigit())
        N = sorted(int(cohort[x["uid"]]["total_orfs_on_contig"]) for x in rows
                   if x["arm"] == arm and cohort.get(x["uid"], {}).get("total_orfs_on_contig", "").isdigit())
        q = lambda a, f: a[int(f * (len(a) - 1))] if a else 0
        out.append(f"  {arm}: contig length median {q(L,0.5):,} bp (q25 {q(L,0.25):,}, q75 {q(L,0.75):,}), "
                   f"ORFs median {q(N,0.5)}")
        if arm == "NCLDV":
            out.append(f"     a Mimiviridae genome runs 0.4-1.5 Mb, so the median carrier contig is about "
                       f"{100*q(L,0.5)/600000:.1f}% of a 600 kb genome: an absence on the contig is weak "
                       f"evidence of absence in the genome, and only the five-ORF window negative is firm")
    out.append("")
    # the chlorovirus repertoire itself, named
    pbcv = {"PF00704", "PF00182", "PF01522"}
    for arm in ("NCLDV", "phage"):
        sub = [x for x in rows if x["arm"] == arm]
        n = len({x["mmseqs85_cluster_id"] for x in sub if x["_whole"] & pbcv})
        out.append(f"{arm}: chitinase or chitin deacetylase anywhere on the carrier contig in "
                   f"{n} of {len({x['mmseqs85_cluster_id'] for x in sub})} clusters")
    text = "\n".join(out)
    (OUT / "Wall_Enzyme_Summary_2026.txt").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
