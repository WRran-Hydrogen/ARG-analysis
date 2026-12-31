#!/usr/bin/env python
"""Does the spatial claim depend on how the catalytic pocket was drawn? (2026 revision)

Every spatial statement in this revision -- Contrast-FEL's differing sites avoiding the
pocket, Gu type-I's high-posterior sites all sitting outside it, tdg09's deficit of
amino-acid preference change inside it, and the distance gradient -- rests on one
partition of the PF00144 HMM columns into 21 pocket and 286 scaffold.  That partition
comes from a single rule applied to a single crystal structure:

    pocket  =  columns whose 1BLS C-alpha lies within 10.0 A of the C-alpha of the
               catalytic SXXK serine (HMM column 54)

Two things about that rule deserve a test rather than a footnote.

1.  It is a C-alpha rule, so it measures where a residue's backbone sits, not where its
    side chain points.  Elsewhere in the same project the pocket is drawn differently:
    Fig. 4A's lDDT panel (37_fig4_pocket_scaffold_lddt_2026.py) uses "any heavy atom
    within 10 A of the catalytic Ser OG".  The two rules do not have to agree.

2.  Under the C-alpha rule two of the ten catalytic-motif-core columns fall OUTSIDE the
    pocket: HMM 145 at 10.164 A and HMM 144 at 10.687 A, both in the Motif 2
    (SDN / YAN / SxN) loop.  A partition meant to isolate the catalytic machinery that
    leaves out part of that machinery, by less than a seventh of an angstrom in one
    case, is a partition whose boundary the result should not hinge on.

So this script re-draws the pocket seven ways and re-runs the same tests under each:

    CA C-alpha to C-alpha, at 6, 8, 9, 10, 11, 12 and 14 A      (10 is the published rule)
    OG minimum heavy atom to the catalytic Ser OG, at 10 A      (the Fig. 4A rule)
    HH minimum heavy atom to any heavy atom of the Ser, at 10 A
    CA10+motif  the published pocket united with every catalytic-motif-core column
    motif       the ten catalytic-motif-core columns alone

Distances are recomputed from data/structures/ref_pdbs/1bls_P99.pdb using the
column-to-residue mapping already stored in PerSite_3D_Biophysics_2026.tsv, so the
hmmalign step is not repeated and cannot drift; the C-alpha distances are recomputed
too and checked against the stored ref_dist_ser_A, which is what makes the mapping
auditable rather than assumed.

Outputs (results/reanalysis_2026/09_revision_panels_2026/functional_divergence/):
  Pocket_Definition_Distances_2026.tsv    per HMM column, every distance and membership
  Pocket_Definition_Sensitivity_2026.tsv  every test under every definition
  Pocket_Definition_Sensitivity_2026.txt  readable summary
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom, mannwhitneyu, spearmanr

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd()
os.chdir(ROOT)

PDB = ROOT / "data/structures/ref_pdbs/1bls_P99.pdb"
BIO = ROOT / "results/reanalysis_2026/06_structure_and_ecology/PerSite_3D_Biophysics_2026.tsv"
REV = ROOT / "results/reanalysis_2026/09_revision_panels_2026"
FD = REV / "functional_divergence"
TDG = FD / "Tdg09_AminoAcidShift_Sites_2026.tsv"
GU = FD / "Gu_FunctionalDivergence_SiteStructure_2026.tsv"
CFEL = REV / "Carrier_ContrastFEL_Sites_2026.tsv"

SER_COL = 54          # the catalytic SXXK serine, PF00144 HMM numbering
Q_MAIN = 0.2
RADII = [6.0, 8.0, 9.0, 10.0, 11.0, 12.0, 14.0]


# ---------------------------------------------------------------------------
def read_pdb_residues(path: Path) -> dict:
    """chain-insensitive {resseq: {atom_name: xyz}} for the first chain seen.

    1bls is a two-chain crystal; PerSite_3D_Biophysics mapped Chain A (the first
    polypeptide extract_pdb_biophysics walks), so only the first chain is read here
    and the C-alpha check below confirms the choice.
    """
    res: dict[int, dict[str, np.ndarray]] = {}
    chain0 = None
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        resname = line[17:20].strip()
        chain = line[21]
        if chain0 is None:
            chain0 = chain
        if chain != chain0:
            continue
        icode = line[26]
        if icode != " ":
            continue
        try:
            resseq = int(line[22:26])
        except ValueError:
            continue
        atom = line[12:16].strip()
        if atom.startswith("H") or line[76:78].strip() == "H":
            continue
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        res.setdefault(resseq, {})["__name__"] = resname  # type: ignore[assignment]
        res[resseq][atom] = xyz
    return res


def build_distance_table() -> pd.DataFrame:
    bio = pd.read_csv(BIO, sep="\t")
    bio = bio[bio.family == "PF00144"].copy()
    bio = bio[bio.ref_resname_resseq.notna()]
    res = read_pdb_residues(PDB)

    def resseq_of(tag: str) -> int | None:
        s = "".join(ch for ch in str(tag) if ch.isdigit() or ch == "-")
        return int(s) if s else None

    ser_tag = bio.loc[bio.hmm_col == SER_COL, "ref_resname_resseq"]
    if ser_tag.empty:
        raise SystemExit("no reference residue for the catalytic serine column")
    ser_id = resseq_of(ser_tag.iloc[0])
    ser_atoms = res.get(ser_id, {})
    if "OG" not in ser_atoms:
        raise SystemExit(f"catalytic serine {ser_tag.iloc[0]} (resseq {ser_id}) has no OG atom")
    ser_ca = ser_atoms["CA"]
    ser_og = ser_atoms["OG"]
    ser_heavy = np.array([v for k, v in ser_atoms.items() if k != "__name__"])

    rows = []
    for _, r in bio.iterrows():
        rid = resseq_of(r.ref_resname_resseq)
        atoms = res.get(rid, {})
        heavy = np.array([v for k, v in atoms.items() if k != "__name__"])
        if "CA" not in atoms or not len(heavy):
            continue
        rows.append(dict(
            hmm_col=int(r.hmm_col),
            ref_resname_resseq=r.ref_resname_resseq,
            stored_dist_ser_A=r.ref_dist_ser_A,
            d_ca_ca=float(np.linalg.norm(atoms["CA"] - ser_ca)),
            d_heavy_og=float(np.min(np.linalg.norm(heavy - ser_og, axis=1))),
            d_heavy_heavy=float(np.min(np.linalg.norm(
                heavy[:, None, :] - ser_heavy[None, :, :], axis=2))),
            motif_role=r.motif_role,
            in_catalytic_motif_core=bool(r.in_catalytic_motif_core),
        ))
    return pd.DataFrame(rows)


def definitions(dist: pd.DataFrame) -> dict:
    """name -> set of hmm_col in the pocket."""
    out = {}
    for r in RADII:
        out[f"CA{r:g}"] = set(dist.loc[dist.d_ca_ca <= r, "hmm_col"])
    out["OG10"] = set(dist.loc[dist.d_heavy_og <= 10.0, "hmm_col"])
    out["HH10"] = set(dist.loc[dist.d_heavy_heavy <= 10.0, "hmm_col"])
    motif = set(dist.loc[dist.in_catalytic_motif_core, "hmm_col"])
    out["CA10+motif"] = out["CA10"] | motif
    out["motif"] = motif
    return out


# ---------------------------------------------------------------------------
def test_tdg09(defs: dict, dist: pd.DataFrame) -> list[dict]:
    d = pd.read_csv(TDG, sep="\t")
    d = d[d.testable.astype(str).str.lower().isin(["true", "1"]) | d.p_recomputed.notna()]
    d = d[d.hmm_col.notna() & d.p_recomputed.notna()].copy()
    d["neg_log10_p"] = -np.log10(d.p_recomputed.clip(lower=1e-300))
    rows = []
    for (coh, con), g in d.groupby(["cohort", "contrast"]):
        g = g[g.hmm_col.isin(set(dist.hmm_col))]
        for name, cols in defs.items():
            pk = g[g.hmm_col.isin(cols)]
            sc = g[~g.hmm_col.isin(cols)]
            if len(pk) < 3 or len(sc) < 3:
                rows.append(dict(method="tdg09", cohort=coh, contrast=con, definition=name,
                                 n_pocket=len(pk), n_scaffold=len(sc), statistic="mannwhitney_neglog10p",
                                 median_pocket=np.nan, median_scaffold=np.nan, p_value=np.nan,
                                 note="too few sites"))
                continue
            u, p = mannwhitneyu(pk.neg_log10_p, sc.neg_log10_p, alternative="two-sided")
            rows.append(dict(method="tdg09", cohort=coh, contrast=con, definition=name,
                             n_pocket=len(pk), n_scaffold=len(sc), statistic="mannwhitney_neglog10p",
                             median_pocket=float(pk.neg_log10_p.median()),
                             median_scaffold=float(sc.neg_log10_p.median()),
                             p_value=float(p), note=""))
    return rows


def test_gu(defs: dict, dist: pd.DataFrame) -> list[dict]:
    if not GU.exists():
        return []
    d = pd.read_csv(GU, sep="\t")
    d = d[d.hmm_col.notna() & d.posterior.notna()].copy()
    rows = []
    for (stat, thr, run), g in d.groupby(["statistic", "occupancy_threshold", "run_id"]):
        g = g[g.hmm_col.isin(set(dist.hmm_col))]
        for name, cols in defs.items():
            pk = g[g.hmm_col.isin(cols)]
            sc = g[~g.hmm_col.isin(cols)]
            base = dict(method=f"gu_{stat}", cohort=f"occ{thr:g}", contrast=str(run),
                        definition=name, n_pocket=len(pk), n_scaffold=len(sc),
                        statistic="mannwhitney_posterior")
            if len(pk) < 3 or len(sc) < 3:
                rows.append({**base, "median_pocket": np.nan, "median_scaffold": np.nan,
                             "p_value": np.nan, "note": "too few sites"})
                continue
            u, p = mannwhitneyu(pk.posterior, sc.posterior, alternative="two-sided")
            rows.append({**base, "median_pocket": float(pk.posterior.median()),
                         "median_scaffold": float(sc.posterior.median()),
                         "p_value": float(p), "note": ""})
            for tier in (0.67, 0.90):
                hi = g[g.posterior >= tier]
                if not len(hi):
                    continue
                k = int(hi.hmm_col.isin(cols).sum())
                exp = len(hi) * len(pk) / max(len(g), 1)
                pv = hypergeom.sf(k - 1, len(g), len(pk), len(hi)) if k else 1.0
                rows.append(dict(method=f"gu_{stat}", cohort=f"occ{thr:g}", contrast=str(run),
                                 definition=name, n_pocket=len(pk), n_scaffold=len(sc),
                                 statistic=f"pocket_hits_posterior_ge_{tier}",
                                 median_pocket=float(k), median_scaffold=float(exp),
                                 p_value=float(pv), note=f"n_high={len(hi)}"))
    return rows


def test_cfel(defs: dict, dist: pd.DataFrame) -> list[dict]:
    d = pd.read_csv(CFEL, sep="\t")
    d = d[d.family == "PF00144"].copy()
    # d["shift"], never d.shift: attribute access resolves to DataFrame.shift, the
    # method, and comparing a bound method with a string is silently False for every
    # row, which turns the differing-site count into a uniform zero.
    d["differing"] = (d["q"] < Q_MAIN) & (d["shift"] == "higher_in_test")
    rows = []
    for (sid, run), g in d.groupby(["set_id", "run_id"]):
        g = g[g.hmm_col.isin(set(dist.hmm_col)) & g.q.notna()]
        if not len(g):
            continue
        hi = g[g.differing]
        for name, cols in defs.items():
            pk = g[g.hmm_col.isin(cols)]
            if len(pk) < 3:
                continue
            k = int(hi.hmm_col.isin(cols).sum())
            exp = len(hi) * len(pk) / len(g)
            table = [[k, len(hi) - k], [len(pk) - k, len(g) - len(pk) - (len(hi) - k)]]
            try:
                _, pv = fisher_exact(table, alternative="two-sided")
            except ValueError:
                pv = np.nan
            rows.append(dict(method="contrast_fel", cohort=sid, contrast=run, definition=name,
                             n_pocket=len(pk), n_scaffold=len(g) - len(pk),
                             statistic="differing_sites_in_pocket",
                             median_pocket=float(k), median_scaffold=float(exp),
                             p_value=float(pv), note=f"n_differing={len(hi)}"))
    return rows


def gradient(defs: dict, dist: pd.DataFrame) -> list[dict]:
    """The distance gradient does not use a partition, so it is reported once per
    distance measure rather than per definition."""
    d = pd.read_csv(TDG, sep="\t")
    d = d[d.hmm_col.notna() & d.p_recomputed.notna()].copy()
    d["neg_log10_p"] = -np.log10(d.p_recomputed.clip(lower=1e-300))
    d = d.merge(dist[["hmm_col", "d_ca_ca", "d_heavy_og", "d_heavy_heavy"]], on="hmm_col", how="inner")
    rows = []
    for (coh, con), g in d.groupby(["cohort", "contrast"]):
        for measure in ("d_ca_ca", "d_heavy_og", "d_heavy_heavy"):
            rho, p = spearmanr(g.neg_log10_p, g[measure])
            rows.append(dict(method="tdg09", cohort=coh, contrast=con, definition=measure,
                             n_pocket=len(g), n_scaffold=0,
                             statistic="spearman_neglog10p_vs_distance",
                             median_pocket=float(rho), median_scaffold=np.nan,
                             p_value=float(p), note="rho in median_pocket"))
    return rows


def main() -> int:
    dist = build_distance_table()
    check = dist.dropna(subset=["stored_dist_ser_A"])
    worst = float((check.d_ca_ca - check.stored_dist_ser_A).abs().max())
    print(f"# 1BLS: {len(dist)} HMM columns mapped to a residue")
    print(f"# C-alpha distance check against stored ref_dist_ser_A: worst |delta| = {worst:.4f} A "
          f"over {len(check)} columns")
    if worst > 0.01:
        print("# WARNING: the recomputed C-alpha distances do not reproduce the stored column, "
              "so the column-to-residue mapping used here is not the one the panels used.")
    defs = definitions(dist)
    print()
    print(f"{'definition':<12}{'n_pocket':>9}  {'motif core inside':>18}")
    motif_cols = set(dist.loc[dist.in_catalytic_motif_core, "hmm_col"])
    for name, cols in defs.items():
        print(f"{name:<12}{len(cols):>9}  {len(cols & motif_cols):>13} of {len(motif_cols)}")

    rows = test_tdg09(defs, dist) + test_gu(defs, dist) + test_cfel(defs, dist) + gradient(defs, dist)
    out = pd.DataFrame(rows)
    dist.to_csv(FD / "Pocket_Definition_Distances_2026.tsv", sep="\t", index=False)
    out.to_csv(FD / "Pocket_Definition_Sensitivity_2026.tsv", sep="\t", index=False)

    with (FD / "Pocket_Definition_Sensitivity_2026.txt").open("w") as fh:
        fh.write("Pocket-definition sensitivity, PF00144 giant-virus cohort (2026 revision)\n")
        fh.write(f"reference structure 1bls_P99, catalytic serine at HMM column {SER_COL}\n")
        fh.write(f"C-alpha check against the stored distances: worst |delta| = {worst:.4f} A\n\n")
        fh.write(f"{'definition':<12}{'n_pocket':>9}{'motif core inside':>20}\n")
        for name, cols in defs.items():
            fh.write(f"{name:<12}{len(cols):>9}{len(cols & motif_cols):>14} of {len(motif_cols)}\n")
        fh.write("\n")
        key = out[(out.method == "tdg09") & (out.statistic == "mannwhitney_neglog10p")]
        for (coh, con), g in key.groupby(["cohort", "contrast"]):
            fh.write(f"\ntdg09 {coh} {con}: median -log10 p, pocket vs scaffold\n")
            for _, r in g.iterrows():
                fh.write(f"  {r.definition:<12} n={r.n_pocket:>3}  "
                         f"{r.median_pocket:>7.3f} vs {r.median_scaffold:>7.3f}  p={r.p_value:.4g} {r.note}\n")
    print()
    print(f"# wrote {FD / 'Pocket_Definition_Sensitivity_2026.tsv'} ({len(out)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
