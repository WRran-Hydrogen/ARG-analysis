#!/usr/bin/env python
# =============================================================================
# Do the giant viruses' hosts already carry this domain family?
#
# Section 3 argues that the giant-virus PF00144 copies are being actively
# maintained, bare and cytoplasmic, in hosts that have no peptidoglycan. The
# obvious next question is what the host already had. If the host genome has no
# beta-lactamase-fold protein of its own, the virus is handing it a capability
# it did not have. If the host has a dozen of them, the virus is adding to a
# pool that already exists, and the interesting claim becomes a narrower one
# about which kind it is adding.
#
# Those two readings are not distinguished by presence or absence alone, so
# this script answers three questions, not one:
#
#   Part A  presence     does the host lineage encode PF00144 at all?
#                        hmmsearch with the official Pfam model at the
#                        gathering threshold, across host and control
#                        proteomes. Human is the positive control: a search
#                        that cannot recover LACTB is not sensitive enough to
#                        call absence anywhere.
#
#   Part B  provenance   are the viral copies the host's own gene, or a
#                        bacterial one? Every viral domain is scored against
#                        the eukaryotic hits and against the full bacterial
#                        nr85 reference, and the two best hits compared. This
#                        is the question that decides supplement versus
#                        addition, and presence alone cannot answer it.
#
#   Part C  architecture if the viral copies are not host-derived, do they at
#                        least look like the host's? Domain-only versus
#                        multidomain, and annotated signal peptide, for both
#                        sides.
#
# Part B is the one that carries the conclusion. A host that already encodes
# the fold does not make the viral copy redundant if the viral copy comes from
# somewhere else entirely and is built differently.
#
# Sensitivity limits that the write-up must carry, because absence is a claim
# about the search and not only about the genome:
#   - proteome completeness varies a lot (BUSCO C: 56% for Emiliania huxleyi,
#     78% for Acanthamoeba castellanii, 99% for Micromonas pusilla), so a zero
#     is weak evidence in a fragmentary assembly and strong evidence in a
#     complete one. BUSCO is recorded next to every count for that reason.
#   - the gathering threshold is Pfam's own and is deliberately strict. The
#     permissive E < 1e-3 pass is run alongside it; where the two disagree the
#     extra hits are fragments, not new families.
#   - signal-peptide calls on the host side are UniProt annotations, mostly
#     computational (ECO:0000255), not predictions made here under the same
#     tool as the viral side. The two columns are not interchangeable and the
#     comparison is indicative only.
#
# Reads the official PF00144 model, the curated 2026 viral and bacterial domain
# FASTAs, and the NCLDV selection set written by script 63. Downloads proteomes
# from UniProt into data/euk_host_proteomes_2026/ (gitignored, ~170 MB) and
# caches them. Writes only into
# results/reanalysis_2026/09_revision_panels_2026/euk_host_homologs/.
# =============================================================================

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HMM = os.path.join(REPO, "data/hmm_models/PF00144_official.hmm")
VIRAL_DOM = os.path.join(REPO, "data/curated_2026/PF00144_viral_dom.faa")
BACT_DOM = os.path.join(REPO, "data/curated_2026/PF00144_bacterial_nr85_dom.faa")
SET_DIR = os.path.join(
    REPO, "results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/sets/PF00144_NCLDV"
)
PROT_DIR = os.path.join(REPO, "data/euk_host_proteomes_2026")
OUT_DIR = os.path.join(REPO, "results/reanalysis_2026/09_revision_panels_2026/euk_host_homologs")

# organism, UniProt proteome id (or taxid: form), lineage, why it is here.
# The host set is chosen from what Megaviricetes are known or inferred to
# infect; 197 of our 202 NCLDV carriers are Megaviricetes and 170 of 202 come
# from aquatic environmental samples, which is what puts the haptophytes,
# pelagophytes and heterotrophic flagellates on the list beside the amoebae.
TARGETS = [
    ("Acanthamoeba_castellanii", "UP000011083", "Amoebozoa", "Mimiviridae host (canonical)"),
    ("Dictyostelium_discoideum", "UP000002195", "Amoebozoa", "amoebozoan reference"),
    ("Naegleria_gruberi", "UP000006671", "Discoba", "free-living amoeba"),
    ("Cafeteria_roenbergensis", "taxid:33653", "Stramenopiles", "CroV host"),
    ("Emiliania_huxleyi", "UP000013827", "Haptista", "coccolithovirus host"),
    ("Aureococcus_anophagefferens", "taxid:44056", "Stramenopiles", "pelagophyte, bloom alga"),
    ("Phaeodactylum_tricornutum", "taxid:2850", "Stramenopiles", "diatom"),
    ("Chlorella_variabilis", "UP000008141", "Chloroplastida", "chlorovirus host"),
    ("Micromonas_pusilla", "UP000001876", "Chloroplastida", "prasinovirus host"),
    ("Ostreococcus_tauri", "taxid:70448", "Chloroplastida", "prasinovirus host"),
    ("Chlamydomonas_reinhardtii", "UP000006906", "Chloroplastida", "green alga reference"),
    ("Paramecium_tetraurelia", "UP000000600", "Alveolata", "ciliate"),
    ("Tetrahymena_thermophila", "UP000009168", "Alveolata", "ciliate"),
    ("Saccharomyces_cerevisiae", "UP000002311", "Fungi", "outgroup control"),
    ("Arabidopsis_thaliana", "UP000006548", "Chloroplastida", "outgroup control"),
    ("Homo_sapiens", "UP000005640+reviewed", "Metazoa", "positive control (LACTB)"),
]

UNIPROT = "https://rest.uniprot.org"


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def fetch(url, params, dest=None, tries=4):
    q = f"{url}?{urllib.parse.urlencode(params)}"
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(q, timeout=900) as r:
                data = r.read()
            if dest:
                with open(dest, "wb") as fh:
                    fh.write(data)
                return dest
            return data.decode("utf-8", "replace")
        except Exception as exc:  # network hiccup; UniProt streams can drop
            if attempt == tries - 1:
                raise
            log(f"  retry {attempt + 1}/{tries - 1} after {exc}")
            time.sleep(5 * (attempt + 1))


def read_fasta(path):
    seqs, hdr, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if hdr is not None:
                    seqs[hdr] = "".join(buf)
                hdr, buf = line[1:].rstrip("\n"), []
            else:
                buf.append(line.strip())
    if hdr is not None:
        seqs[hdr] = "".join(buf)
    return seqs


def write_fasta(path, pairs):
    with open(path, "w") as fh:
        for name, seq in pairs:
            fh.write(f">{name}\n{seq}\n")


def need(tool):
    p = shutil.which(tool) or os.path.join(REPO, ".pixi/envs/default/bin", tool)
    if not os.path.exists(p) and not shutil.which(tool):
        sys.exit(f"required tool not found: {tool}")
    return shutil.which(tool) or p


# ---------------------------------------------------------------- Part A ----
def download_proteomes(cpus):
    os.makedirs(PROT_DIR, exist_ok=True)
    meta = []
    for name, pid, clade, note in TARGETS:
        dest = os.path.join(PROT_DIR, f"{name}.fa")
        if not (os.path.exists(dest) and os.path.getsize(dest) > 0):
            if pid.startswith("taxid:"):
                query = f"taxonomy_id:{pid.split(':', 1)[1]}"
                upid = ""
            elif pid.endswith("+reviewed"):
                upid = pid.split("+", 1)[0]
                query = f"proteome:{upid} AND reviewed:true"
            else:
                upid = pid
                query = f"proteome:{upid}"
            log(f"downloading {name}")
            fetch(f"{UNIPROT}/uniprotkb/stream", {"query": query, "format": "fasta"}, dest)
        else:
            upid = "" if pid.startswith("taxid:") else pid.split("+", 1)[0]
        n = sum(1 for line in open(dest) if line.startswith(">"))
        busco = ""
        if upid:
            tsv = fetch(
                f"{UNIPROT}/proteomes/search",
                {"query": f"upid:{upid}", "format": "tsv", "fields": "upid,busco"},
            )
            rows = [r for r in tsv.splitlines()[1:] if r.strip()]
            if rows:
                busco = rows[0].split("\t")[-1]
        meta.append(dict(organism=name, clade=clade, role=note, proteome=pid,
                         n_proteins=n, busco=busco, path=dest))
        log(f"  {name}: {n} proteins")
    return meta


def hmmsearch_all(meta, cpus):
    hmmsearch = need("hmmsearch")
    work = os.path.join(OUT_DIR, "hmmsearch")
    os.makedirs(work, exist_ok=True)
    for m in meta:
        for tag, flags in (("ga", ["--cut_ga"]), ("e3", ["-E", "1e-3", "--domE", "1e-3"])):
            dom = os.path.join(work, f"{m['organism']}.{tag}.domtbl")
            if not os.path.exists(dom):
                subprocess.run(
                    [hmmsearch, "--cpu", str(cpus), *flags, "--noali",
                     "--domtblout", dom, "-o", os.devnull, HMM, m["path"]],
                    check=True,
                )
            n = len({ln.split()[0] for ln in open(dom) if not ln.startswith("#")})
            m[f"n_{tag}"] = n
    return meta


def collate_hits(meta):
    """Best domain per protein, plus the domain subsequence for the tree."""
    work = os.path.join(OUT_DIR, "hmmsearch")
    rows, domains = [], []
    for m in meta:
        dom = os.path.join(work, f"{m['organism']}.ga.domtbl")
        seqs = read_fasta(m["path"])
        byid = {h.split()[0]: (h, s) for h, s in seqs.items()}
        best = {}
        for ln in open(dom):
            if ln.startswith("#"):
                continue
            p = ln.split()
            tname, ie, a0, a1 = p[0], float(p[12]), int(p[17]), int(p[18])
            if tname not in best or ie < best[tname][0]:
                best[tname] = (ie, a0, a1, int(p[2]))
        for tname, (ie, a0, a1, tlen) in sorted(best.items(), key=lambda kv: kv[1][0]):
            hdr, seq = byid.get(tname, ("", ""))
            desc = re.sub(r"\s+OS=.*", "", re.sub(r"^\S+\s*", "", hdr))
            acc = tname.split("|")[1] if "|" in tname else tname
            rows.append(dict(organism=m["organism"], clade=m["clade"], accession=acc,
                             i_evalue=f"{ie:.1e}", protein_len=tlen,
                             domain_len=a1 - a0 + 1, description=desc[:80]))
            if seq:
                domains.append((f"{m['organism']}__{acc}", seq[a0 - 1:a1]))
    return rows, domains


def annotate_hits(rows):
    """UniProt signal peptide / Pfam content, in batches of 20 accessions."""
    accs = [r["accession"] for r in rows]
    fields = ("accession,organism_name,ft_signal,ft_transit,"
              "cc_subcellular_location,xref_pfam,protein_name")
    out = {}
    for i in range(0, len(accs), 20):
        chunk = accs[i:i + 20]
        tsv = fetch(f"{UNIPROT}/uniprotkb/search",
                    {"query": " OR ".join(f"accession:{a}" for a in chunk),
                     "format": "tsv", "size": "100", "fields": fields})
        rd = csv.DictReader(tsv.splitlines(), delimiter="\t")
        for r in rd:
            out[r["Entry"]] = r
    for r in rows:
        a = out.get(r["accession"], {})
        r["signal_peptide"] = "TRUE" if a.get("Signal peptide") else "FALSE"
        r["transit_peptide"] = "TRUE" if a.get("Transit peptide") else "FALSE"
        r["pfam"] = a.get("Pfam", "").strip(";")
        r["uniprot_name"] = a.get("Protein names", "")
    return rows


# ---------------------------------------------------------------- Part B ----
def set_domains():
    """The 45 NCLDV / 30 phage / 15 bacterial domains of the script-63 set."""
    want = {}
    with open(os.path.join(SET_DIR, "id_map.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            want[r["orig_uid"]] = (r["hyphy_id"], r["carrier_group"])
    pool = dict(read_fasta(VIRAL_DOM))
    pool.update(read_fasta(BACT_DOM))
    tagmap = {"NCLDV": "NCLDV", "Phage": "Phage", "Bacterial": "Bact"}
    out, missing = [], []
    for uid, (hid, grp) in want.items():
        s = pool.get(uid)
        if s is None:
            missing.append(uid)
            continue
        out.append((f"{tagmap[grp]}__{hid}", s))
    if missing:
        log(f"  WARNING {len(missing)} set tips had no domain sequence")
    return out


def best_hit_comparison(domains, cpus):
    """For each viral domain: closer to a eukaryotic host protein, or to a bacterium?"""
    makeblastdb, blastp = need("makeblastdb"), need("blastp")
    work = os.path.join(OUT_DIR, "besthit")
    os.makedirs(work, exist_ok=True)
    write_fasta(os.path.join(work, "euk.faa"), domains)
    shutil.copyfile(BACT_DOM, os.path.join(work, "bact.faa"))
    for d in ("euk", "bact"):
        subprocess.run([makeblastdb, "-in", os.path.join(work, f"{d}.faa"),
                        "-dbtype", "prot", "-out", os.path.join(work, d)],
                       check=True, stdout=subprocess.DEVNULL)
    sets = set_domains()
    results = {}
    for grp, tag in (("ncldv", "NCLDV__"), ("phage", "Phage__")):
        q = os.path.join(work, f"query_{grp}.faa")
        write_fasta(q, [(n, s) for n, s in sets if n.startswith(tag)])
        best = {}
        for d in ("euk", "bact"):
            o = os.path.join(work, f"bh_{grp}_{d}.tsv")
            subprocess.run([blastp, "-query", q, "-db", os.path.join(work, d),
                            "-outfmt", "6 qseqid sseqid bitscore pident evalue",
                            "-max_target_seqs", "1", "-evalue", "10",
                            "-num_threads", str(cpus), "-out", o], check=True)
            for ln in open(o):
                f = ln.rstrip("\n").split("\t")
                if len(f) < 5:
                    continue
                cur = best.setdefault(f[0], {})
                if d not in cur or float(f[2]) > cur[d][1]:
                    cur[d] = (f[1], float(f[2]), float(f[3]))
        results[grp] = best
    return results, sets


# ---------------------------------------------------------------- Part C ----
def joint_tree(domains, sets, model, cpus, run_tree):
    """HMM-align viral + phage + bacterial + host domains, then infer one tree."""
    hmmalign, reformat = need("hmmalign"), need("esl-reformat")
    work = os.path.join(OUT_DIR, "tree")
    os.makedirs(work, exist_ok=True)
    joint = os.path.join(work, "joint_PF00144.faa")
    write_fasta(joint, list(sets) + [(f"Euk__{n}", s) for n, s in domains])
    sto, afa = os.path.join(work, "joint.sto"), os.path.join(work, "joint_full.afa")
    subprocess.run([hmmalign, "--amino", "--trim", "--outformat", "Stockholm",
                    "-o", sto, HMM, joint], check=True)
    with open(afa, "w") as fh:
        subprocess.run([reformat, "afa", sto], check=True, stdout=fh)

    aln = read_fasta(afa)
    width = len(next(iter(aln.values())))
    match = [i for i in range(width)
             if all(s[i].isupper() or s[i] == "-" for s in aln.values())]
    trimmed = {k.split()[0]: "".join(v[i] for i in match) for k, v in aln.items()}
    kept, dropped = [], Counter()
    for k, v in trimmed.items():
        cov = sum(1 for c in v if c != "-") / len(match)
        if cov < 0.5:
            dropped[k.split("__")[0]] += 1
        else:
            kept.append((k, v))
    write_fasta(os.path.join(work, "joint_tree.afa"), kept)
    log(f"  tree alignment: {len(match)} match columns, {len(kept)} sequences kept, "
        f"dropped <50% coverage: {dict(dropped)}")
    if run_tree:
        iqtree = need("iqtree")
        subprocess.run([iqtree, "-s", os.path.join(work, "joint_tree.afa"),
                        "-m", model, "-B", "1000", "-alrt", "1000",
                        "-T", str(cpus), "-pre", os.path.join(work, "joint_tree"),
                        "--quiet", "-redo"], check=True)
    return dict(n_match=len(match), n_kept=len(kept), dropped=dict(dropped))


# ------------------------------------------------------------------ main ----
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--model", default="LG+F+R4",
                    help="substitution model for the joint tree; MFP to re-select")
    ap.add_argument("--skip-tree", action="store_true")
    args = ap.parse_args()

    os.makedirs(OUT_DIR, exist_ok=True)
    log("Part A: proteomes and hmmsearch")
    meta = hmmsearch_all(download_proteomes(args.cpus), args.cpus)
    rows, domains = collate_hits(meta)
    log(f"  {len(rows)} PF00144 hits across {len({r['organism'] for r in rows})} organisms")
    rows = annotate_hits(rows)

    with open(os.path.join(OUT_DIR, "Euk_Host_PF00144_Proteomes_2026.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t",
                           fieldnames=["organism", "clade", "role", "proteome",
                                       "n_proteins", "busco", "n_ga", "n_e3"],
                           extrasaction="ignore")
        w.writeheader()
        for m in sorted(meta, key=lambda m: (m["clade"], m["organism"])):
            w.writerow(m)
    with open(os.path.join(OUT_DIR, "Euk_Host_PF00144_Hits_2026.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t",
                           fieldnames=["organism", "clade", "accession", "i_evalue",
                                       "protein_len", "domain_len", "signal_peptide",
                                       "transit_peptide", "pfam", "description",
                                       "uniprot_name"], extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    write_fasta(os.path.join(OUT_DIR, "Euk_Host_PF00144_Domains_2026.faa"), domains)

    # positive control: the search must recover LACTB in human
    human = [r for r in rows if r["organism"] == "Homo_sapiens"]
    lactb = [r for r in human if "LACTB" in r["uniprot_name"] or "LACTB" in r["description"]]
    log(f"  positive control: human hits {len(human)}, LACTB recovered: {bool(lactb)}")
    if not lactb:
        log("  WARNING positive control failed - absence calls below are not supported")

    log("Part B: provenance of the viral copies")
    bh, sets = best_hit_comparison(domains, args.cpus)
    prov = []
    for grp, best in bh.items():
        win = Counter()
        deltas, pid_e, pid_b = [], [], []
        for q, d in best.items():
            be = d.get("euk", (None, 0.0, 0.0))
            bb = d.get("bact", (None, 0.0, 0.0))
            win["bacterial" if bb[1] > be[1] else
                ("eukaryotic" if be[1] > bb[1] else "tie")] += 1
            deltas.append(bb[1] - be[1])
            if "euk" in d:
                pid_e.append(be[2])
            if "bact" in d:
                pid_b.append(bb[2])
        deltas.sort(); pid_e.sort(); pid_b.sort()

        def med(xs):
            if not xs:
                return float("nan")
            h = len(xs) // 2
            return xs[h] if len(xs) % 2 else (xs[h - 1] + xs[h]) / 2
        prov.append(dict(group=grp, n=len(best),
                         closer_to_bacterial=win["bacterial"],
                         closer_to_eukaryotic=win["eukaryotic"],
                         median_bitscore_advantage_bacterial=round(med(deltas), 1),
                         median_pct_id_best_eukaryotic=round(med(pid_e), 1),
                         median_pct_id_best_bacterial=round(med(pid_b), 1)))
        log(f"  {grp}: {win['bacterial']}/{len(best)} closer to a bacterium, "
            f"median bitscore advantage {med(deltas):.1f}")
    with open(os.path.join(OUT_DIR, "Viral_vs_Host_Provenance_2026.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(prov[0].keys()))
        w.writeheader()
        for r in prov:
            w.writerow(r)

    log("Part C: joint tree")
    tre = joint_tree(domains, sets, args.model, args.cpus, not args.skip_tree)

    with open(os.path.join(OUT_DIR, "Euk_Host_Search_Summary_2026.txt"), "w") as fh:
        fh.write("PF00144 in the hosts of giant viruses: search summary\n")
        fh.write("=" * 60 + "\n\n")
        fh.write(f"proteomes searched            : {len(meta)}\n")
        fh.write(f"proteins searched            : {sum(m['n_proteins'] for m in meta)}\n")
        fh.write(f"PF00144 hits at Pfam GA       : {sum(m['n_ga'] for m in meta)}\n")
        fh.write(f"PF00144 hits at E < 1e-3      : {sum(m['n_e3'] for m in meta)}\n")
        fh.write(f"organisms with >= 1 hit       : {len({r['organism'] for r in rows})}"
                 f" of {len(meta)}\n")
        fh.write(f"positive control (human LACTB): {'recovered' if lactb else 'FAILED'}\n")
        sp = sum(1 for r in rows if r["signal_peptide"] == "TRUE")
        fh.write(f"host hits with signal peptide : {sp} of {len(rows)}"
                 f" ({100 * sp / max(len(rows), 1):.0f}%)\n\n")
        for r in prov:
            fh.write(f"{r['group']}: {r['closer_to_bacterial']} of {r['n']} domains closer to a "
                     f"bacterium than to any host hit\n")
        fh.write(f"\njoint tree: {tre['n_kept']} sequences over {tre['n_match']} match columns; "
                 f"dropped below 50% coverage: {tre['dropped']}\n")
    log(f"wrote {OUT_DIR}")


if __name__ == "__main__":
    main()
