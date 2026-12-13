#!/usr/bin/env python3
"""Ancient HGT, step 1: host lineages of the viral SBLs and GTDB lineages of the bacterial SBLs.

Viral hosts are taken from the IMG/VR host predictions (no new host prediction is made); bacterial
lineages come from GTDB (reference genomes) and GTDB-Tk (marine MAGs). Both are written with the same
normalised rank names, so 07 (backbone sampling) and 10 (ancient HGT analysis) compare them directly.

Inputs
  IMG/VR table(s) with one row per UViG (or per UViG x host prediction). Pass one or more paths with
  --imgvr, or set SBL_HPC_IMGVR_HOST_TABLE (colon-separated); plain or .gz. Columns are found by name:
    UViG id        a column named like "UVIG" / "uvig_id"
    host lineage   a column whose name contains "host" and "taxonomy" (or "lineage")
    method         a column named like "Host prediction method" / "Prediction method" (optional)
  This covers IMGVR_all_Host_information*.tsv (one row per UViG x prediction method; preferred) and
  IMGVR_all_Sequence_information*.tsv (one summary prediction per UViG). Used here: IMG/VR v4.1
  (release 2022-12-19), IMGVR_all_Host_information-high_confidence.tsv. The lineage may
  carry GTDB prefixes (d__;p__;...) or be a plain ';'-separated list ordered domain..species. Without
  any IMG/VR table the script still writes Bacterial_Lineage.tsv and an empty host column.

  Bacterial lineages:
    $SBL_HPC_BASE/01b_bacterial_ref_db/metadata/selected_3000_genomes.tsv     GTDB reference genomes
    $SBL_HPC_BASE/01b_bacterial_ref_db/marine_mags/Marine_MAGs_SBL_Audit.tsv  marine MAGs (GTDB-Tk)
  Clinical CARD/SARG sequences carry only an NCBI phylum, which is mapped to its GTDB name.

Several predictions for one UViG are merged to the deepest rank on which they all agree; when an
isolate-genome host is given, only isolate predictions are used. Older GTDB / NCBI names are mapped
to current GTDB names (e.g. Firmicutes -> Bacillota, Proteobacteria -> Pseudomonadota, class
Betaproteobacteria -> Gammaproteobacteria), so IMG/VR and our GTDB release can be compared.

Outputs ($SBL_HPC_BASE/04_hgt_inference/ancient_hgt/, or SBL_HPC_ANCIENT_DIR)
  Viral_Host_Lineage.tsv      one row per viral catalog sequence: UViG, host lineage (domain..genus),
                              deepest agreed rank, methods, number of predictions; indep_host_* = the
                              same merge without "Isolate taxonomy" predictions
  Bacterial_Lineage.tsv       one row per bacterial catalog sequence: lineage (domain..species), source
  Host_Lineage_Summary.txt    match rates, methods, host phyla, names that were not recognised
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/hpc/hpc_config.py
import hpc_config as hpc  # noqa: E402

csv.field_size_limit(2**31 - 1)

CURATED_DIR = hpc.BASE / "01_final_curated"
REF_DB_DIR = hpc.BASE / "01b_bacterial_ref_db"
GTDB_GENOMES_TSV = hpc.path_setting("SBL_HPC_GTDB_GENOMES_TSV", REF_DB_DIR / "metadata" / "selected_3000_genomes.tsv")
MARINE_AUDIT_TSV = hpc.path_setting("SBL_HPC_MARINE_AUDIT_TSV", REF_DB_DIR / "marine_mags" / "Marine_MAGs_SBL_Audit.tsv")
HGT_DIR = hpc.path_setting("SBL_HPC_HGT_DIR", hpc.BASE / "04_hgt_inference")
ANC_DIR = hpc.path_setting("SBL_HPC_ANCIENT_DIR", HGT_DIR / "ancient_hgt")

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
HOST_RANKS = RANKS[:6]          # IMG/VR host predictions stop at genus
PREFIX_RANK = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}
EMPTY_NAMES = {"", "na", "nan", "none", "unclassified", "unknown", "-", "environmental samples"}

# Older GTDB releases and NCBI names -> current GTDB names (r214 onward). Extend when a new name appears
# in the "not recognised" list of the summary.
PHYLUM_SYNONYMS = {
    "Proteobacteria": "Pseudomonadota", "Actinobacteriota": "Actinomycetota", "Actinobacteria": "Actinomycetota",
    "Bacteroidetes": "Bacteroidota", "Cyanobacteria": "Cyanobacteriota", "Chloroflexi": "Chloroflexota",
    "Verrucomicrobia": "Verrucomicrobiota", "Planctomycetes": "Planctomycetota", "Acidobacteria": "Acidobacteriota",
    "Spirochaetes": "Spirochaetota", "Fusobacteria": "Fusobacteriota", "Deinococcus-Thermus": "Deinococcota",
    "Thermodesulfobacteriota": "Desulfobacterota", "Gemmatimonadetes": "Gemmatimonadota",
    "Nitrospirae": "Nitrospirota", "Chlamydiae": "Chlamydiota", "Synergistetes": "Synergistota",
    "Elusimicrobia": "Elusimicrobiota", "Armatimonadetes": "Armatimonadota", "Thermotogae": "Thermotogota",
    "Aquificae": "Aquificota", "Deferribacteres": "Deferribacterota", "Dictyoglomi": "Dictyoglomota",
    "Calditrichaeota": "Calditrichota", "Tenericutes": "Bacillota", "Mycoplasmatota": "Bacillota",
    "Lentisphaerae": "Verrucomicrobiota", "Kiritimatiellaeota": "Verrucomicrobiota",
    "Chlorobi": "Bacteroidota", "Ignavibacteriae": "Bacteroidota", "Balneolaeota": "Bacteroidota",
    "Rhodothermaeota": "Bacteroidota", "Campylobacterota": "Campylobacterota",
}
KNOWN_OTHER_PHYLA = {"Patescibacteria"}   # current GTDB phylum names without the -ota ending
CLASS_SYNONYMS = {
    "Actinobacteria": "Actinomycetes", "Actinomycetia": "Actinomycetes",
    "Betaproteobacteria": "Gammaproteobacteria", "Epsilonproteobacteria": "Campylobacteria",
    "Deltaproteobacteria": "",   # split across several GTDB phyla: no class-level equivalent
}


def norm_name(rank: str, raw: str | None) -> str:
    """Strip a GTDB prefix, drop empty / unclassified names and map old names to current GTDB names."""
    s = (raw or "").strip()
    s = re.sub(r"^[dpcofgs]__", "", s).strip()
    if s.lower() in EMPTY_NAMES:
        return ""
    if rank == "phylum":
        m = re.match(r"^Firmicutes(_[A-Z]+)?$", s)
        if m:
            return "Bacillota" + (m.group(1) or "")
        return PHYLUM_SYNONYMS.get(s, s)
    if rank == "class":
        return CLASS_SYNONYMS.get(s, s)
    return s


def parse_lineage(text: str) -> dict[str, str]:
    """'d__Bacteria;p__X;...' or 'Bacteria;X;...' -> {rank: normalised name}."""
    out = {r: "" for r in RANKS}
    parts = [p.strip() for p in re.split(r"[;|]", text or "") if p.strip()]
    if not parts:
        return out
    prefixed = any(re.match(r"^[dpcofgs]__", p) for p in parts)
    for i, p in enumerate(parts):
        if prefixed:
            m = re.match(r"^([dpcofgs])__(.*)$", p)
            if not m:
                continue
            rank = PREFIX_RANK[m.group(1)]
        else:
            if i >= len(RANKS):
                break
            rank = RANKS[i]
        out[rank] = norm_name(rank, p)
    return out


def merge_predictions(preds: list[tuple[dict[str, str], str]]) -> tuple[dict[str, str], str, str]:
    """Deepest rank on which all predictions agree; isolate-genome hosts override other methods."""
    iso = [p for p in preds if re.search(r"isolate", p[1], re.I)]
    use = iso or preds
    merged = {r: "" for r in RANKS}
    agreed = ""
    for rank in HOST_RANKS:
        names = {lin[rank] for lin, _ in use if lin[rank]}
        if len(names) != 1:
            break
        merged[rank] = names.pop()
        agreed = rank
    methods = ";".join(sorted({m for _, m in use if m}))
    return merged, agreed, methods


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if str(path).endswith(".gz") \
        else open(path, encoding="utf-8", errors="replace")


def find_column(header: list[str], *pattern_sets: tuple[str, ...]) -> int | None:
    """Index of the first column matching all patterns of the first pattern set that matches anything."""
    for patterns in pattern_sets:
        for i, h in enumerate(header):
            if all(re.search(p, h, re.I) for p in patterns):
                return i
    return None


def read_imgvr_tables(paths: list[Path], wanted: set[str], log: list[str]) -> dict[str, list[tuple[dict[str, str], str]]]:
    preds: dict[str, list[tuple[dict[str, str], str]]] = {}
    for path in paths:
        with open_text(path) as fh:
            header = fh.readline().rstrip("\n\r").split("\t")
            i_uvig = find_column(header, (r"^\s*uvig",), (r"uvig",))
            i_tax = find_column(header, (r"host", r"taxonom"), (r"host", r"lineage"))
            i_meth = find_column(header, (r"host", r"method"), (r"predict", r"method"))
            if i_uvig is None or i_tax is None:
                raise RuntimeError(f"{path}: no UViG or host-taxonomy column in header {header}")
            log.append(f"  {path.name}: UViG='{header[i_uvig]}', host='{header[i_tax]}', "
                       f"method='{header[i_meth] if i_meth is not None else '-'}'")
            n_rows = n_hit = 0
            for line in fh:
                n_rows += 1
                f = line.rstrip("\n\r").split("\t")
                if len(f) <= i_tax:
                    continue
                uvig = f[i_uvig].strip()
                if uvig not in wanted:
                    continue
                lin = parse_lineage(f[i_tax])
                if not lin["domain"] and not lin["phylum"]:
                    continue
                n_hit += 1
                meth = f[i_meth].strip() if i_meth is not None and len(f) > i_meth else ""
                preds.setdefault(uvig, []).append((lin, meth))
            log.append(f"    rows read {n_rows:,}; host predictions for our UViGs {n_hit:,}")
    return preds


def uvig_of(uid: str, source: str) -> str:
    return uid.split("|")[0] if source == "IMG_VR" else ""


def load_bacterial_lineages() -> tuple[list[dict], Counter]:
    gtdb: dict[str, dict[str, str]] = {}
    with open(GTDB_GENOMES_TSV, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gtdb[row["accession"]] = {r: norm_name(r, row.get(r, "")) for r in RANKS if r != "domain"}
    marine: dict[str, dict[str, str]] = {}
    with open(MARINE_AUDIT_TSV, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            marine[row["uid"]] = {r: norm_name(r, row.get(f"gtdb_{r}", "")) for r in RANKS if r != "domain"}

    rows, src_count = [], Counter()
    with open(CURATED_DIR / "Final_Bacterial_TripleSource_Catalog.tsv", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            uid, src = row["uid"], row["source_db"]
            lin, how = None, ""
            if uid.startswith("GTDB|"):
                lin, how = gtdb.get(uid.split("|")[1]), "GTDB_reference_genome"
            elif uid.startswith("MMAG|"):
                lin, how = marine.get(uid.split("|", 1)[1]), "GTDB-Tk_marine_MAG"
            if lin is None:
                lin = {r: "" for r in RANKS if r != "domain"}
                lin["phylum"] = norm_name("phylum", row.get("phylum", ""))
                how = "NCBI_phylum_only" if lin["phylum"] else "none"
            src_count[how] += 1
            out = {"uid": uid, "source_db": src, "winning_acc": row.get("winning_acc", ""),
                   "lineage_source": how, "domain": "Bacteria" if lin.get("phylum") else ""}
            out.update({r: lin.get(r, "") for r in RANKS if r != "domain"})
            rows.append(out)
    return rows, src_count


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--imgvr", nargs="*", default=None, help="IMG/VR host / sequence-information table(s)")
    args = ap.parse_args()
    paths = [Path(p) for p in (args.imgvr if args.imgvr is not None
                               else [p for p in hpc.setting("SBL_HPC_IMGVR_HOST_TABLE").split(":") if p])]
    ANC_DIR.mkdir(parents=True, exist_ok=True)
    log = ["Ancient HGT step 1: host and bacterial lineages", ""]

    viral = list(csv.DictReader(open(CURATED_DIR / "Final_Viral_SBL_Catalog.tsv", encoding="utf-8"), delimiter="\t"))
    wanted = {uvig_of(r["uid"], r["source"]) for r in viral} - {""}
    log.append(f"Viral catalog: {len(viral):,} sequences on {len(wanted):,} IMG/VR UViGs")
    if paths:
        missing = [p for p in paths if not p.is_file()]
        if missing:
            raise FileNotFoundError(f"IMG/VR table not found: {missing}")
        log.append("IMG/VR tables:")
        preds = read_imgvr_tables(paths, wanted, log)
    else:
        preds = {}
        log.append("IMG/VR tables: none given (--imgvr or SBL_HPC_IMGVR_HOST_TABLE); host columns left empty")

    v_rows, method_count, agreed_count, host_phyla, raw_names = [], Counter(), Counter(), Counter(), Counter()
    for r in viral:
        uvig = uvig_of(r["uid"], r["source"])
        p = preds.get(uvig, [])
        merged, agreed, methods = merge_predictions(p) if p else ({k: "" for k in RANKS}, "", "")
        # independent of the carrying genome: predictions other than "Isolate taxonomy" (a provirus in an
        # isolate genome takes that genome as its host, which is circular for a donor-lineage test)
        p_ind = [x for x in p if not re.search(r"isolate", x[1], re.I)]
        ind = merge_predictions(p_ind)[0] if p_ind else {k: "" for k in RANKS}
        if p:
            for m in methods.split(";"):
                method_count[m or "unspecified"] += 1
            agreed_count[agreed or "conflict_at_domain"] += 1
            if merged["phylum"]:
                host_phyla[merged["phylum"]] += 1
                if merged["phylum"] not in PHYLUM_SYNONYMS.values() and merged["phylum"] not in KNOWN_OTHER_PHYLA                         and not re.match(r"^[A-Z][a-z]+ota(_[A-Z]+)?$", merged["phylum"]):
                    raw_names[merged["phylum"]] += 1
        row = {"uid": r["uid"], "source": r["source"], "winning_acc": r["winning_acc"],
               "functional_tier": r.get("functional_tier", ""), "viral_nr85_rep_uid": r.get("viral_nr85_rep_uid", ""),
               "uvig": uvig, "n_host_predictions": len(p), "host_agreed_rank": agreed, "host_methods": methods}
        row.update({f"host_{k}": merged[k] for k in HOST_RANKS})
        row.update({f"indep_host_{k}": ind[k] for k in HOST_RANKS})
        v_rows.append(row)
    v_fields = ["uid", "source", "winning_acc", "functional_tier", "viral_nr85_rep_uid", "uvig",
                "n_host_predictions", "host_agreed_rank", "host_methods"] + [f"host_{k}" for k in HOST_RANKS]         + [f"indep_host_{k}" for k in HOST_RANKS]
    write_tsv(ANC_DIR / "Viral_Host_Lineage.tsv", v_rows, v_fields)

    b_rows, b_src = load_bacterial_lineages()
    b_fields = ["uid", "source_db", "winning_acc", "lineage_source"] + list(RANKS)
    write_tsv(ANC_DIR / "Bacterial_Lineage.tsv", b_rows, b_fields)

    n_host = sum(1 for r in v_rows if r["n_host_predictions"])
    log += ["", f"Viral sequences with an IMG/VR host prediction: {n_host:,} / {len(v_rows):,} "
                f"({100 * n_host / max(len(v_rows), 1):.1f}%)"]
    for fam in ("PF00144", "PF00905", "PF13354", "PF00768"):
        fr = [r for r in v_rows if r["winning_acc"] == fam]
        fh_ = [r for r in fr if r["host_phylum"]]
        hyd = [r for r in fr if "Hydrolytic" in r["functional_tier"]]
        log.append(f"  {fam}: {len(fh_)}/{len(fr)} with host phylum ({sum(1 for r in fr if r['indep_host_phylum'])} "
                   f"from non-isolate methods); hydrolytic {sum(1 for r in hyd if r['host_phylum'])}/{len(hyd)}")
    if preds:
        log.append("Deepest rank on which all predictions of a UViG agree (sequences): "
                   + ", ".join(f"{k}={v}" for k, v in agreed_count.most_common()))
        log.append("Prediction methods (sequences): " + ", ".join(f"{k}={v}" for k, v in method_count.most_common()))
        log.append("Host phyla (sequences): " + ", ".join(f"{k}={v}" for k, v in host_phyla.most_common(20)))
        if raw_names:
            log.append("Host phylum names not recognised as current GTDB names (add to PHYLUM_SYNONYMS if needed): "
                       + ", ".join(f"{k}={v}" for k, v in raw_names.most_common()))
    log += ["", "Bacterial lineage sources: " + ", ".join(f"{k}={v:,}" for k, v in b_src.most_common())]
    (ANC_DIR / "Host_Lineage_Summary.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log))
    return 0


if __name__ == "__main__":
    sys.exit(main())
