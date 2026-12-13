#!/usr/bin/env python3
"""One functional hypothesis per viral SBL domain, from the evidence already on disk.

Every main-text curated viral SBL domain (3,208 of PF00144 / PF00905 / PF13354) gets one row
carrying the four independent evidence channels and one rule-based call built from them:

  1. domain architecture   -- what the SBL domain is fused to (curated architecture class)
  2. catalytic motifs      -- SXXK nucleophile, the second motif (SxN / YxN / SDN / YGN), KTG
  3. fold                  -- Foldseek qTM of the uniform ESMFold model against the reference classes
  4. cell context          -- localisation consensus, and the anchor-tree assignment of the
                             bacterial/eukaryotic relatives the domain falls among

The call is a transparent first-match-wins ladder (RULES below); no model is fitted and no
threshold is tuned on the outcome. Channels 3 and 4 are reported with their own confidence
fields so a weak model or an unresolved anchor clade never silently firms up a call.

Localisation and the anchor trees were run on a subset (the nr85 cluster representatives, plus
for localisation a wider pre-QC selection), so each is joined first on the sequence's own uid and
then, failing that, on its mmseqs85 cluster representative; <channel>_source records which, and
coverage.tsv counts both.

Usage: 47_functional_hypothesis_table_2026.py
Writes results/reanalysis_2026/06_structure_and_ecology/functional_hypothesis_2026/.
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = os.path.join(ROOT, "results", "reanalysis_2026")

BASE = os.path.join(R, "06_structure_and_ecology", "esterase_similarity_esmfold2026", "per_sequence.tsv")
VERIF = os.path.join(R, "01_curation_and_context", "Viral_Enzymatic_Function_Verification_2026.tsv")
LOCAL = os.path.join(R, "06_structure_and_ecology", "localisation_2026", "consensus",
                     "Localisation_Consensus_2026.tsv")
ANCHOR = os.path.join(R, "03_primary_trees", "v2_anchors", "analysis", "v2_tip_assignments.tsv")
OUT = os.path.join(R, "06_structure_and_ecology", "functional_hypothesis_2026")

# Foldseek reference class -> the fold the structure is being called
FOLD_NAME = {
    "PBP": "PBP_transpeptidase_fold",
    "R61": "DD_peptidase_R61_fold",
    "Esterase_VIII": "Family_VIII_esterase_fold",
    "ClassA": "Class_A_lactamase_fold",
    "AmpC": "Class_C_lactamase_fold",
    "DAP": "D_aminopeptidase_fold",
}
CLASSES6 = ["Esterase_VIII", "R61", "DAP", "AmpC", "ClassA", "PBP"]
MARGIN_MIN = 0.05   # top-minus-runner-up qTM below this and the fold call is not called clear
CARD_PIDENT = 40.0  # the CARD identity and coverage at which a resistance-gene hit is
CARD_COV = 0.80     # treated as plausible rather than background similarity
KTG_INFORMATIVE = 0.25  # see ktg_required(): a family whose KTG HMM fires in fewer than this
                        # fraction of its own domains is not evidence that KTG is absent

RULES = """\
R1 verified beta-lactam hydrolase   enzymatic_validation_class == Verified_Hydrolytic_SBL
R2 lactam sensor / transducer       BlaR1-type validation class, or Signalling / sensor architecture
R3 PG hydrolase, lysis module       Lysis / peptidoglycan hydrolysis architecture
R4 virion structural SBL            Virion structure architecture
R5 host-surface adhesion module     Cell-surface binding architecture
R6 PG transpeptidase (cell wall)    Cell-wall synthesis (PBP) architecture + catalytic_competent
R7 pseudo-PBP, catalysis lost       PBP fold (or PBP architecture), not catalytic_competent
R8 fold-led call                    everything else, from the fold plus the motif state

catalytic_competent = SXXK present + second motif present + KTG present where the family's KTG
HMM is informative at all (PF00905, PF13354; not PF00144 -- see ktg_required in the script).
"""


def read(path, **kw):
    if not os.path.exists(path):
        sys.exit(f"missing input: {path}")
    return pd.read_csv(path, sep="\t", **kw)


def catalytic_state(row):
    """Which of the three SBL catalytic motifs the HMM scan found.

    Named for what was observed, not for an inferred activity, because the third motif's HMM is
    not equally informative across the three families (see ktg_required).
    """
    sxxk = bool(row.motif1_SXXK_hmm)
    ktg = bool(row.motif3_KTG_hmm)
    m2 = str(row.motif2_class) not in ("NONE", "nan")
    if not sxxk:
        return "Nucleophile_lost"        # no SXXK: the catalytic serine itself is gone
    if m2 and ktg:
        return "Full_triad"
    if m2 or ktg:
        return "SXXK_plus_one"
    return "SXXK_only"


def ktg_required(df):
    """Per family, whether a missing KTG means anything.

    The KTG motif HMM fires in about 70% of PF00905 and PF13354 domains but in 0.1% of PF00144
    ones, so in PF00144 its absence is a property of the HMM, not of the sequence. KTG is
    therefore only demanded of a family in which the HMM demonstrably fires; the threshold is
    read off the data (KTG_INFORMATIVE) and the decision is written into the output table.
    """
    rate = df.groupby("family").motif3_KTG_hmm.mean()
    return df.family.map(rate >= KTG_INFORMATIVE)


def catalytic_competent(row):
    """All the motifs that can be scored in this family are present."""
    return (bool(row.motif1_SXXK_hmm)
            and str(row.motif2_class) not in ("NONE", "nan")
            and (bool(row.motif3_KTG_hmm) or not bool(row.ktg_required)))


def fold_fields(row):
    """Fold call, its margin over the runner-up class, and whether it is usable."""
    if not bool(row.confident):
        return pd.Series(["Low_confidence_model", np.nan, False])
    q = {c: (0.0 if pd.isna(row[f"maxqTM_{c}"]) else float(row[f"maxqTM_{c}"]))
         for c in CLASSES6}
    order = sorted(q.items(), key=lambda kv: (-kv[1], kv[0]))
    margin = float(order[0][1] - order[1][1])
    return pd.Series([FOLD_NAME[order[0][0]], round(margin, 4), margin >= MARGIN_MIN])


def hypothesis(row):
    arch, fold = row.architecture_class, row.fold_call
    able = bool(row.catalytic_competent)
    pbp_fold = fold == "PBP_transpeptidase_fold"
    if row.enzymatic_validation_class == "Verified_Hydrolytic_SBL":
        return "Beta_lactam_hydrolase_verified", "R1"
    if row.enzymatic_validation_class == "BlaR1_Sensor_Receptor" or arch == "Signalling / sensor":
        return "Lactam_sensor_signal_transducer", "R2"
    if arch == "Lysis / peptidoglycan hydrolysis":
        return "Peptidoglycan_hydrolase_lysis_module", "R3"
    if arch == "Virion structure":
        return "Virion_structural_module", "R4"
    if arch == "Cell-surface binding":
        return "Host_surface_binding_module", "R5"
    if arch == "Cell-wall synthesis (PBP)":
        if able:
            return "Peptidoglycan_transpeptidase_cell_wall", "R6"
        return "Pseudo_PBP_fold_retained_catalysis_lost", "R7"
    if pbp_fold and not able:
        return "Pseudo_PBP_fold_retained_catalysis_lost", "R7"
    if pbp_fold:
        return "Free_standing_transpeptidase_candidate", "R8"
    if row.catalytic_state == "Nucleophile_lost":
        return "Unassigned_SBL_nucleophile_lost", "R8"
    if fold in ("DD_peptidase_R61_fold", "D_aminopeptidase_fold"):
        return "DD_peptidase_D_amidase_candidate", "R8"
    if fold == "Family_VIII_esterase_fold":
        return "Family_VIII_esterase_candidate", "R8"
    if fold in ("Class_A_lactamase_fold", "Class_C_lactamase_fold"):
        if able:
            return "Divergent_lactamase_candidate_unverified", "R8"
        return "Lactamase_fold_motif_incomplete", "R8"
    return "Unassigned_SBL_low_confidence_model", "R8"


def resistance_flag(row):
    """How far the evidence for an actual antibiotic-resistance function goes."""
    if row.enzymatic_validation_class == "Verified_Hydrolytic_SBL":
        return "Verified_hydrolytic"
    strong_card = (row.card_pident >= CARD_PIDENT) and (row.card_cov >= CARD_COV)
    lactamase_fold = row.fold_call in ("Class_A_lactamase_fold", "Class_C_lactamase_fold")
    if strong_card and bool(row.catalytic_competent) and lactamase_fold:
        return "Plausible_unverified"
    if strong_card:
        return "CARD_hit_only"
    return "No_support"


def confidence(row):
    """High needs all four channels to be usable and the fold call to be clear."""
    if row.fold_call == "Low_confidence_model":
        return "Low"
    score = sum([bool(row.fold_call_clear),
                 bool(row.catalytic_competent) or row.catalytic_state == "Nucleophile_lost",
                 row.localisation_source != "unavailable",
                 row.anchor_source != "unavailable" and bool(row.anchor_resolved)])
    return {4: "High", 3: "Medium", 2: "Medium"}.get(score, "Low")


def evidence_string(row):
    bits = [f"arch={row.architecture_class}",
            f"motifs={row.catalytic_state}({row.motif2_class})"
            + ("" if row.catalytic_competent else ", not competent")]
    if row.fold_call == "Low_confidence_model":
        bits.append(f"fold=low_confidence(pLDDT {row.mean_plddt:.0f})")
    else:
        bits.append(f"fold={row.fold_call} qTM={row.best_qTM:.3f} margin={row.fold_margin:.3f}")
    if row.localisation_source != "unavailable":
        bits.append(f"loc={row.consensus_localisation}({row.localisation_source})")
    if row.anchor_source != "unavailable":
        bits.append(f"anchor={row.anchor_assignment}({row.anchor_source},"
                    f"{'supported' if row.anchor_supported else 'unsupported'})")
    if row.resistance_evidence != "No_support":
        bits.append(f"CARD={row.card_gene_family} {row.card_pident:.0f}%/{row.card_cov:.2f}")
    return "; ".join(bits)


def join_by_uid_then_rep(base, other, cols, prefix):
    """Left-join `other` on uid, then fill the misses from the row's nr85 cluster representative."""
    own = other.set_index("uid")[cols]
    direct = base.uid.map(lambda u: u in own.index)
    viarep = (~direct) & base.viral_nr85_rep_uid.map(lambda u: u in own.index)
    key = base.uid.where(direct, base.viral_nr85_rep_uid.where(viarep))
    out = own.reindex(key).reset_index(drop=True)
    out.columns = [prefix + c if not c.startswith(prefix) else c for c in out.columns]
    src = np.where(direct, "own", np.where(viarep, "cluster_rep", "unavailable"))
    return out, pd.Series(src, index=base.index)


def main():
    os.makedirs(OUT, exist_ok=True)
    base = read(BASE)
    ver = read(VERIF)
    loc = read(LOCAL)
    anc = read(ANCHOR)

    # --- channel 2: catalytic motifs, and the CARD screen (one row per uid, full coverage) ---
    mcols = ["motif1_SXXK_hmm", "motif2_class", "motif3_KTG_hmm", "has_omega_E166",
             "best_card_hit", "card_gene_family", "card_pident", "card_cov",
             "functional_tier", "enzymatic_validation_class", "domain_architecture"]
    df = base.merge(ver[["uid"] + mcols], on="uid", how="left", validate="one_to_one")
    df["catalytic_state"] = df.apply(catalytic_state, axis=1)
    df["ktg_required"] = ktg_required(df)
    df["catalytic_competent"] = df.apply(catalytic_competent, axis=1)

    # --- channel 3: fold ---
    df[["fold_call", "fold_margin", "fold_call_clear"]] = df.apply(fold_fields, axis=1)

    # --- channel 4a: localisation consensus ---
    lcols = ["consensus_localisation", "consensus_note", "any_disagreement"]
    lo, lsrc = join_by_uid_then_rep(df, loc, lcols, "")
    df = pd.concat([df, lo], axis=1)
    df["localisation_source"] = lsrc

    # --- channel 4b: anchor-tree assignment of the clade the domain sits in ---
    av = anc[anc.origin == "Viral"].rename(columns={"tip": "uid"})
    av = av.drop_duplicates("uid")
    acols = ["assignment", "supported", "node_UFBoot", "clade_size", "viral_origin_tier", "qc_fail"]
    an, asrc = join_by_uid_then_rep(df, av, acols, "anchor_")
    df = pd.concat([df, an], axis=1)
    df["anchor_source"] = asrc
    df["anchor_resolved"] = df.anchor_assignment.notna() & ~df.anchor_assignment.fillna(
        "").str.startswith("unresolved:")

    # --- the call ---
    df[["functional_hypothesis", "hypothesis_rule"]] = df.apply(
        lambda r: pd.Series(hypothesis(r)), axis=1)
    df["resistance_evidence"] = df.apply(resistance_flag, axis=1)
    df["hypothesis_confidence"] = df.apply(confidence, axis=1)
    df["evidence"] = df.apply(evidence_string, axis=1)

    keep = ["uid", "str_id", "family", "group", "viral_phylum", "dom_len", "architecture_class",
            "domain_architecture", "pseudo_PBP", "mmseqs85_cluster_id", "viral_nr85_rep_uid",
            "in_viral_nr85_rep", "viral_cluster_size",
            "motif1_SXXK_hmm", "motif2_class", "motif3_KTG_hmm", "has_omega_E166",
            "catalytic_state", "ktg_required", "catalytic_competent",
            "enzymatic_validation_class", "functional_tier",
            "best_card_hit", "card_gene_family", "card_pident", "card_cov",
            "mean_plddt", "ptm", "confident", "best_class", "best_qTM", "best6_class",
            "fold_call", "fold_margin", "fold_call_clear"] + \
           [f"maxqTM_{c}" for c in CLASSES6] + \
           ["consensus_localisation", "consensus_note", "localisation_source",
            "anchor_assignment", "anchor_resolved", "anchor_supported", "anchor_node_UFBoot",
            "anchor_clade_size", "anchor_viral_origin_tier", "anchor_qc_fail", "anchor_source",
            "functional_hypothesis", "hypothesis_rule", "resistance_evidence",
            "hypothesis_confidence", "evidence"]
    missing = [c for c in keep if c not in df.columns]
    if missing:
        sys.exit(f"columns went missing: {missing}")
    out = df[keep].sort_values(["family", "architecture_class", "functional_hypothesis", "uid"])
    out.to_csv(os.path.join(OUT, "Viral_SBL_Functional_Hypotheses_2026.tsv"),
               sep="\t", index=False)

    # --- coverage, per column ---
    cov = pd.DataFrame({
        "column": keep,
        "n_non_null": [int(out[c].notna().sum()) for c in keep],
        "frac_non_null": [round(float(out[c].notna().mean()), 4) for c in keep],
    })
    cov.to_csv(os.path.join(OUT, "coverage.tsv"), sep="\t", index=False)

    # --- summary ---
    lines = [f"Functional hypotheses for {len(out)} curated viral SBL domains",
             f"input: {os.path.relpath(BASE, ROOT)}", "", "RULE LADDER (first match wins)", RULES]

    def block(title, s):
        lines.append(title)
        for k, v in s.items():
            lines.append(f"  {str(k):55s} {v:5d}  {100 * v / len(out):5.1f}%")
        lines.append("")

    block("functional_hypothesis", out.functional_hypothesis.value_counts())
    block("hypothesis_rule", out.hypothesis_rule.value_counts().sort_index())
    block("hypothesis_confidence", out.hypothesis_confidence.value_counts())
    block("resistance_evidence", out.resistance_evidence.value_counts())
    block("catalytic_state", out.catalytic_state.value_counts())
    block("catalytic_competent", out.catalytic_competent.value_counts())
    block("fold_call", out.fold_call.value_counts())
    block("localisation_source", out.localisation_source.value_counts())
    block("anchor_source", out.anchor_source.value_counts())

    lines.append("functional_hypothesis x family")
    lines.append(pd.crosstab(out.functional_hypothesis, out.family).to_string())
    lines.append("")
    lines.append("catalytic_state x fold_call")
    lines.append(pd.crosstab(out.catalytic_state, out.fold_call).to_string())
    lines.append("")
    lines.append("HMM motif detection rate per family (why ktg_required differs)")
    mr = out.groupby("family").agg(n=("uid", "size"),
                                   SXXK=("motif1_SXXK_hmm", "mean"),
                                   motif2=("motif2_class", lambda s: (s != "NONE").mean()),
                                   KTG=("motif3_KTG_hmm", "mean"),
                                   ktg_required=("ktg_required", "first"),
                                   competent=("catalytic_competent", "mean"))
    lines.append(mr.round(3).to_string())
    lines.append("")
    lines.append("catalytic_state x family")
    lines.append(pd.crosstab(out.catalytic_state, out.family).to_string())
    lines.append("")
    sbl = out[out.architecture_class == "SBL domain only"]
    lines.append(f"SBL domain only ({len(sbl)}): functional_hypothesis x group")
    lines.append(pd.crosstab(sbl.functional_hypothesis, sbl.group).to_string())
    lines.append("")
    lines.append("SBL domain only, localisation consensus where known x hypothesis")
    k = sbl[sbl.localisation_source != "unavailable"]
    lines.append(pd.crosstab(k.functional_hypothesis, k.consensus_localisation).to_string())
    lines.append("")
    rep = out[out.in_viral_nr85_rep.astype(bool)]
    lines.append(f"nr85 representatives only ({len(rep)}): functional_hypothesis")
    lines.append(rep.functional_hypothesis.value_counts().to_string())
    lines.append("")
    lines.append("columns with incomplete coverage")
    lines.append(cov[cov.n_non_null < len(out)].to_string(index=False))

    txt = "\n".join(lines) + "\n"
    with open(os.path.join(OUT, "summary.txt"), "w") as fh:
        fh.write(txt)
    print(txt)


if __name__ == "__main__":
    main()
