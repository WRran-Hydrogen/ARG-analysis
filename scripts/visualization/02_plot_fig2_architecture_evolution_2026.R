#!/usr/bin/env Rscript
# ==============================================================================
# Figure 2 - evolutionary origin of the viral SBL architecture classes
# Main-text families PF00144, PF00905 and PF13354.
#
#   A-C  Left: primary circular trees as used for the ancestral-state reconstruction
#        (viral nr85 + bacterial references; polytomies resolved). Branches: dark
#        grey thick = all-viral clade, light grey thin = bacterial/mixed. Maximal
#        all-bacterial clades >= 2 tips collapsed into grey wedges. Rings (inner to
#        outer): architecture state, habitat (HABG_COL), virus type (VT_COL).
#        Tips that the ASR treats as missing data (asr_exclude in <family>_tip_states.tsv) are pruned from the
#        drawn trees (DROP_ASR_EXCLUDED): viral single-domain tips encoded by partial ORFs (gene runs off the
#        contig, so a fusion partner may be missing) and tips failing the viral-evidence QC (qc_exclude). A tip
#        without a state adds nothing to the likelihood, so the reconstruction on the pruned tree is the one
#        that was run; node states and gains are matched by node label. Tip counts in the panel headers are
#        the drawn tips.
#        "Other fusion" tips are white in the architecture ring (Fig. 2 only; Fig. 1 keeps the palette grey), so
#        the ring shows the four focal classes and single-domain SBL. The "Other fusion" and "Single-domain SBL"
#        key swatches are split: left half = ring colour, right half = colour of the painted subtree branches.
#        Class names (2026-12-06): Predicted β-lactamase (state Hydrolytic), Tail-protein fusion (Virion_fusion),
#        SLH/lysin-domain fusion (Surface_lysis_fusion), Multidomain PBP (Complete_PBP), Single-domain SBL
#        (SBL_only); the state keys and the class names inside the result tables are unchanged.
#        Outer event markers distinguish evidence tiers:
#          - Amber diamond: Tier-1 recent B->V HGT (star in label if AU-rejected)
#          - Triangle:      Tier-2 recent B->V HGT (filled if SH-aLRT>=80 & UFBoot>=95)
#          - Square:        Exploratory deep viral clade (double-dagger if C60-replicated)
#        Outermost arcs: nearest functional anchor group of each run of tips, transferred by uid from the
#        v2 anchor trees (results/reanalysis_2026/03_primary_trees/v2_anchors/analysis/v2_tip_assignments.tsv, 15_v2_anchor_tree_groups.R;
#        groups of the smallest clade holding the tip and an anchor). Labels: one group = its name; one
#        functional group beside a function-unknown anchor = "<group>-proximal"; two groups = "A / B";
#        phage-contrast or structure-only anchors alone = "... (function unknown)"; three or more groups =
#        "Unresolved" (drawn for mostly viral stretches only). Dark arc = at least half of the viral tips of
#        the run assigned at a node with UFBoot >= 95, pale = lower support. Arcs without a readable label
#        are not drawn. Tips listed in config/manual_exclude_uids.tsv are dropped from the trees.
#        Right: pruned B->V HGT & deep-clade subtree with CARD/SARG bacterial
#        lineages resolved to class/phylum, clinical ARG enzyme tags ([OXA-48], [OXA-679],
#        [BlaZ], [AER]; [MUN] and [Bc] are weakly attached and appear in the all-events
#        figure only), and numbered anchors [1]-[7] linking the circular trees to the pruned
#        subtrees ([8] = P-PF00144-VC031, all-events figure only).
#        Gain markers: fused-state gains on all-viral branches (P > 0.25 in the primary and the
#        sensitivity maps), drawn as dots only; counts are read from panel D. The lineage bracket for
#        families whose virion-fusion gains all sit in one all-viral clade is off (SHOW_LINEAGE).
#        Rooting: MAD root of the primary trees (same root as the ASR and the HGT inference).
#        HGT events: the main figure keeps Tier-1 events plus Tier-2 events and deep clades whose
#        attachment node has SH-aLRT >= 80 and UFBoot >= 95; anchors are renumbered over the kept events.
#        Weakly attached events are not drawn and not used in the text. --all-events writes a check
#        version with every event (figures/supplementary_2026/FigS_Fig2_All_HGT_Events), not a manuscript figure.
#        Node support is not drawn on the circular trees (marks were unreadable at print size and clashed with
#        the gain dots). It is printed as SH-aLRT/UFBoot numbers on the subtree labels: attachment node for HGT
#        events, the clade's own node and its attachment node for deep clades.
#   D    ASR gains (right of each family axis) and losses (left) per architecture state, mean of 200
#        stochastic maps (<family>_transitions.tsv, primary run): solid = inside all-viral clades,
#        pale = elsewhere, bar length proportional to sqrt(count). The SBL-only row carries no bars
#        (module losses are shown as losses of the fused state). Neighbour cells carry an up / down
#        arrow against the other viral classes when q < 0.05. The motif columns described below were
#        removed from the panel (motif composition is in Fig. 3).
#        Evidence matrix of the five main-text classes on three parallel fates (no umbrella path):
#          Path A   Hitchhiking       hydrolytic SBL, acquired intact, no gain inside viral clades
#          Path B1  Virion co-option  virion fusion, gained inside all-viral clades; envelope-binding /
#                                     lytic fusion also B1 but of mixed origin (fused in bacteria too)
#          Path B2  PBP capture       complete PBP, captured intact (24 all-viral clades with a
#                                     Complete_PBP stem), modules lost inside viral clades
#          Unresolved                 SBL domain only, split into PF00144 domain-only, PF00905
#                                     pseudo-PBP / domain-only and PF13354 single-domain (sequence
#                                     count and active-site motifs only; one pooled ASR state)
#        Paths come from the path column of Architecture_Class_Evidence_Matrix_2026.tsv
#        (04_validate_architecture_classes_2026.py). Neighbour-gene cells compare each class with the
#        other viral SBL classes pooled (rest), not with bacteria. Active site: SxxK, motif 2 and KTG.
#        Motif 2 is the share with the family's canonical form (SxN PF13354 / PF00905, YxN PF00144,
#        SxV class D), with the non-canonical share as an orange bar (Architecture_Class_Motif2_
#        PerProtein_2026.tsv, 14_architecture_motif2_states_2026.py). KTG is computed for PF00905 /
#        PF13354 only; the PF00144 bacterial relatives rarely carry a canonical KTG (share computed
#        from Architecture_Class_Motif_Retention_2026.tsv).
#
# Output: figures/main_2026/Fig2_Architecture_Evolution.{pdf,tiff}
# Usage:  Rscript scripts/visualization/02_plot_fig2_architecture_evolution_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ape); library(ggtree); library(ggnewscale); library(ggplot2); library(dplyr); library(readr)
  library(patchwork); library(scales); library(tidyr)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
CUR <- file.path(BASE, "results", "reanalysis_2026", "01_curation_and_context")
ECO <- file.path(BASE, "results", "reanalysis_2026", "06_structure_and_ecology")
ASR <- file.path(ECO, "asr_architecture")
TREES <- file.path(BASE, "results", "reanalysis_2026", "03_primary_trees")
HGT <- file.path(BASE, "results", "reanalysis_2026", "04_hgt_inference")
OUT <- file.path(BASE, "figures", "main_2026")
# --all-events: supplementary version with every Tier-2 and deep-clade event (main figure keeps Tier-1 plus
# Tier-2 / deep clades whose attachment node has SH-aLRT >= 80 and UFBoot >= 95)
ALL_EVENTS <- "--all-events" %in% commandArgs(trailingOnly = TRUE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(script_dir, "sbl_palette_2026.R"))
GAIN_STATES <- c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion", "Complete_PBP")
GAIN_LAB <- c("Hydrolytic" = "Predicted \u03b2-lactamase", "Virion_fusion" = "Tail-protein fusion",
              "Surface_lysis_fusion" = "SLH/lysin-domain\nfusion", "Complete_PBP" = "Multidomain PBP")
FAM_TITLE <- c("PF00144" = "PF00144 (β-lactamase)", "PF00905" = "PF00905 (Transpeptidase)",
               "PF13354" = "PF13354 (β-lactamase2)")
PAINT_COL <- c(STATE_COL[c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion", "Complete_PBP")],
               "Other" = "#6B6B6B", "SBL_only" = "#7B8D9E", "background" = "#DCDCDC", "Partial_ORF" = "#C4C4C4")
STATE_COL <- c(STATE_COL, "Partial_ORF" = "#FFFFFF")  # architecture unknown: partial ORF, missing data in the ASR
STATE_COL[["Other"]] <- "#FFFFFF"  # Fig. 2 only: other fusions are left white in the architecture ring
POST_SURE <- 0.8
DROP_ASR_EXCLUDED <- TRUE   # prune the tips the ASR treats as missing data (partial ORFs, viral-QC failures)
SHOW_LINEAGE <- FALSE   # lineage bracket off: panel D already shows that all virion-fusion gains are inside viral clades
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a)) b else a
node_robust <- function(lab) {
  v <- suppressWarnings(as.numeric(strsplit(lab, "/")[[1]]))
  length(v) == 2 && !anyNA(v) && v[1] >= 80 && v[2] >= 95
}
CAP_Q <- 0.985
GAIN_P <- 0.25
MIN_COLLAPSE <- 2
SUP_SH <- 80; SUP_MIN_TIPS <- 5
# Support marks at the key nodes: white discs with a dark rim, so that they stay visible on the dark viral branches
SUP_SIZE <- c("80-94" = 0.45, "95-99" = 0.8, "100" = 1.15)
GAP <- 14 * pi / 180
GROUP_RAD <- 0.12
LABEL_SEP <- 0.42
SIS_MAX <- 20
HGT_CLASSES <- c("Tier1_HGT", "Tier2_Supported_HGT")
MANUAL_EXCL <- read_tsv(file.path(BASE, "config", "manual_exclude_uids.tsv"), show_col_types = FALSE)$uid
FG_ABBR <- c(
  "Archaeal_Pab87_type_peptidase" = "Pab87", "Class_C_lactamase_AmpC" = "AmpC",
  "D_aminopeptidase_D_stereospecific_amidase" = "D-aminopeptidase", "DD_peptidase_LMM_PBP_R61_like" = "R61 DD-peptidase",
  "Eukaryotic_LACTB_lactamase_like" = "LACTB", "Family_VIII_esterase_EstB_like" = "EstB esterase",
  "FmtA_like_teichoic_acid_esterase" = "FmtA-like", "Fungal_polyglycine_hydrolase" = "Polygly. hydrolase",
  "Fungal_statin_esterase_acyltransferase" = "Statin esterase", "Nylon_oligomer_hydrolase_NylB" = "NylB",
  "Phage_encoded_PF00144_contrast" = "Phage ref.", "Structure_backed_function_unassigned" = "Unassigned (structure)",
  "Bacteroidota_class_B_PBP_pseudo_PBP_donor_side" = "Bacteroidota pseudo-PBP",
  "Class_A_HMM_PBP_bifunctional" = "Class A HMM PBP", "Class_B_HMM_PBP_monofunctional_TPase" = "Class B HMM PBP",
  "Class_D_lactamase_OXA" = "Class D (OXA)", "lactam_sensor_BlaR1_MecR1" = "BlaR1/MecR1",
  "Class_A1_Gram_negative" = "Class A1 (Gram−)", "Class_A1_Gram_positive_Actinomycetota" = "Class A1 (Actino.)",
  "Class_A2_PER_VEB_CfxA_type" = "Class A2 (PER/VEB/CfxA)")
# Label of each tip from the anchor groups of the smallest clade holding it and an anchor. Contrast anchors (two
# phage-encoded UniProt proteins per family, no assigned function) and structure-only anchors (function unassigned)
# name no function: with one functional group beside them the tip is "<group>-proximal" (nearest functional anchor,
# not resolved from the function-unknown anchor); alone, the phage contrast gives "Phage-anchor clade (function
# unknown)" (drawn only where the run is mostly viral; the clade also holds some bacterial and giant-virus tips),
# the structure-only group gives "Structure-only clade (function unknown)"; two functional groups give "A / B"
# (not resolved between them); three or more stay unlabelled.
# Arc style = support of the assigning clade: dark where at least half of the viral tips of the run (all tips if
# the run has no viral tip) were assigned at a node with UFBoot >= 95, pale otherwise.
FG_NONFUN <- c("Phage_encoded_PF13354_contrast", "Phage_encoded_PF00144_contrast", "Structure_backed_function_unassigned")
FG_PHAGE_LAB <- "Phage-anchor clade (function unknown)"
FG_STRUCT_LAB <- "Structure-only clade (function unknown)"
FG_UNRES_LAB <- "Unresolved (three or more anchor groups)"
FG_MIN_TIPS <- 12; FG_MIN_FRAC <- 0.015; FG_GAP_FRAC <- 0.02
FG_MIN_TIPS_VIRAL <- 4; FG_MIN_VIRAL <- 3          # runs holding >= 3 viral tips are drawn from 4 tips on
FG_COL <- "#5A5A5A"; FG_COL_SUP <- "#2B2B2B"; FG_COL_WEAK <- "#A6A6A6"; FG_SZ <- 1.5
fg_label <- function(assignment) vapply(assignment, function(a) {
  g <- strsplit(sub("^unresolved: ", "", a), " / ", fixed = TRUE)[[1]]
  fun <- setdiff(g, FG_NONFUN)
  if (length(fun) == 1) return(if (length(g) == 1) FG_ABBR[[fun]] else paste0(FG_ABBR[[fun]], "-proximal"))
  if (length(fun) == 2) return(paste(FG_ABBR[fun], collapse = " / "))
  if (length(fun) == 0 && length(g) == 1)
    return(if (startsWith(g, "Phage_encoded")) FG_PHAGE_LAB else FG_STRUCT_LAB)
  NA_character_
}, character(1), USE.NAMES = FALSE)
fg_tab <- read_tsv(file.path(BASE, "results", "reanalysis_2026", "03_primary_trees", "v2_anchors", "analysis", "v2_tip_assignments.tsv"), show_col_types = FALSE) %>%
  mutate(fg = fg_label(assignment), sup95 = !is.na(node_UFBoot) & node_UFBoot >= 95) %>%
  select(family, tip, fg, sup95)

vt_ann <- read_tsv(file.path(ASR, "Viral_Tip_Annotation_2026.tsv"), show_col_types = FALSE) %>%
  mutate(habitat = HAB_GROUP[habitat])
anc_hgt <- read_tsv(file.path(HGT, "ancient_hgt", "Ancient_HGT_Clades.tsv"), show_col_types = FALSE) %>%
  filter(tree_set == "primary")
recent_hgt <- read_tsv(file.path(HGT, "Primary_HGT_Events_Catalog_2026.tsv"), show_col_types = FALSE) %>%
  filter(direction == "Bacterial_to_Viral", event_class %in% HGT_CLASSES)

# ---- Resolve missing GTDB class/phylum for CARD_SARG_Clinical sequences ------------------------------------
bact_lin_raw <- read_tsv(file.path(HGT, "ancient_hgt", "Bacterial_Lineage.tsv"), show_col_types = FALSE,
                         col_select = c("uid", "source_db", "phylum", "class", "genus"))
bcat_cs <- read_tsv(file.path(CUR, "Final_Bacterial_TripleSource_Catalog.tsv"), show_col_types = FALSE,
                    col_select = c("uid", "source_db", "species")) %>%
  filter(source_db == "CARD_SARG_Clinical")

gtdb_g2c <- bact_lin_raw %>%
  filter(source_db == "GTDB_RefSeq_3000", !is.na(genus), !is.na(class)) %>%
  mutate(g_base = sub("_[A-Z]+$", "", genus)) %>%
  count(g_base, phylum, class) %>%
  group_by(g_base) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup()

FALLBACK_CLS <- c(
  "Escherichia" = "Gammaproteobacteria", "Shigella" = "Gammaproteobacteria", "Proteus" = "Gammaproteobacteria",
  "Hafnia" = "Gammaproteobacteria", "Morganella" = "Gammaproteobacteria", "Aeromonas" = "Gammaproteobacteria",
  "Shewanella" = "Gammaproteobacteria", "Acinetobacter" = "Gammaproteobacteria", "Accumulibacter" = "Gammaproteobacteria",
  "Achromobacter" = "Gammaproteobacteria", "Enterobacteriaceae" = "Gammaproteobacteria",
  "Erwiniaceae" = "Gammaproteobacteria", "Pasteurellaceae" = "Gammaproteobacteria",
  "Rhodocyclaceae" = "Gammaproteobacteria", "Competibacteraceae" = "Gammaproteobacteria",
  "Prevotellaceae" = "Bacteroidia", "Bacteroidaceae" = "Bacteroidia", "Weeksellaceae" = "Bacteroidia",
  "Sphingobacteriaceae" = "Bacteroidia", "Tannerellaceae" = "Bacteroidia", "Coprovivens" = "Bacteroidia",
  "Staphylococcus" = "Bacilli", "Oscillospiraceae" = "Clostridia",
  "Mycobacteroides" = "Actinomycetes", "Mycolicibacterium" = "Actinomycetes"
)
FALLBACK_PHY <- c(
  "Escherichia" = "Pseudomonadota", "Shigella" = "Pseudomonadota", "Proteus" = "Pseudomonadota",
  "Hafnia" = "Pseudomonadota", "Morganella" = "Pseudomonadota", "Aeromonas" = "Pseudomonadota",
  "Shewanella" = "Pseudomonadota", "Acinetobacter" = "Pseudomonadota", "Accumulibacter" = "Pseudomonadota",
  "Achromobacter" = "Pseudomonadota", "Enterobacteriaceae" = "Pseudomonadota",
  "Erwiniaceae" = "Pseudomonadota", "Pasteurellaceae" = "Pseudomonadota",
  "Rhodocyclaceae" = "Pseudomonadota", "Competibacteraceae" = "Pseudomonadota",
  "Prevotellaceae" = "Bacteroidota", "Bacteroidaceae" = "Bacteroidota", "Weeksellaceae" = "Bacteroidota",
  "Sphingobacteriaceae" = "Bacteroidota", "Tannerellaceae" = "Bacteroidota", "Coprovivens" = "Bacteroidota",
  "Staphylococcus" = "Bacillota", "Oscillospiraceae" = "Bacillota",
  "Mycobacteroides" = "Actinomycetota", "Mycolicibacterium" = "Actinomycetota"
)

extract_genus <- function(sp) {
  s <- ifelse(is.na(sp), "", trimws(sp))
  s <- sub("^(unclassified|uncultured|Candidatus)\\s+", "", s, ignore.case = TRUE)
  s <- sub("\\s.*", "", s)
  gsub("^[\\[']+|[\\]']+$", "", s)
}

bact_lin <- bact_lin_raw %>%
  left_join(bcat_cs %>% select(uid, cs_species = species), by = "uid") %>%
  mutate(g_cs = extract_genus(cs_species)) %>%
  left_join(gtdb_g2c %>% select(g_cs = g_base, g_phy = phylum, g_cls = class), by = "g_cs") %>%
  mutate(
    phylum = case_when(
      phylum == "Terrabacteria group" & g_cs %in% names(FALLBACK_PHY) ~ unname(FALLBACK_PHY[g_cs]),
      (is.na(phylum) | phylum == "" | phylum == "Terrabacteria group") & !is.na(g_phy) ~ g_phy,
      (is.na(phylum) | phylum == "") & g_cs %in% names(FALLBACK_PHY) ~ unname(FALLBACK_PHY[g_cs]),
      TRUE ~ phylum
    ),
    class = case_when(
      !is.na(class) & class != "" ~ class,
      !is.na(g_cls) & g_cls != "" ~ g_cls,
      g_cs %in% names(FALLBACK_CLS) ~ unname(FALLBACK_CLS[g_cs]),
      TRUE ~ NA_character_
    )
  ) %>%
  select(uid, phylum, class)

vh <- read_tsv(file.path(HGT, "ancient_hgt", "Viral_Host_Lineage.tsv"), show_col_types = FALSE,
               col_select = c("uid", "viral_nr85_rep_uid", "host_class")) %>% filter(!is.na(host_class), host_class != "")
vh <- bind_rows(vh %>% transmute(key = uid, host_class), vh %>% transmute(key = viral_nr85_rep_uid, host_class))
vt_phy <- read_tsv(file.path(ASR, "Viral_Tip_Annotation_2026.tsv"), show_col_types = FALSE) %>%
  filter(host_phylum != "Unknown") %>% select(tip, host_phylum)
mode_of <- function(x) { x <- x[!is.na(x) & x != ""]; if (length(x)) names(sort(table(x), decreasing = TRUE))[1] else NA_character_ }

short_card_tag <- function(cf) {
  if (is.na(cf) || cf == "") return("")
  s <- sub("\\s*beta-lactamase.*$", "", cf, ignore.case = TRUE)
  s <- sub("-like$", "", trimws(s), ignore.case = TRUE)
  if (grepl("Bacillus cereus Bc", s, ignore.case = TRUE)) s <- "Bc"
  sprintf("[%s]", s)
}

# ---- Shared polar & tree helpers ---------------------------------------------------------------------------
alloc <- function(counts, k) {
  q <- counts / sum(counts) * k; base <- floor(q); r <- k - sum(base)
  if (r > 0) base[order(q - base, decreasing = TRUE)[seq_len(r)]] <- base[order(q - base, decreasing = TRUE)[seq_len(r)]] + 1
  rep(names(counts), base)
}
pol_x <- function(r, th) r * sin(th)
pol_y <- function(r, th) r * cos(th)
arc_df <- function(r, t0, t1, n_per_rad = 120) {
  th <- seq(t0, t1, length.out = max(2, ceiling(abs(t1 - t0) * n_per_rad)))
  tibble(X = pol_x(r, th), Y = pol_y(r, th))
}
sector <- function(r0, r1, t0, t1) bind_rows(arc_df(r1, t0, t1, 240), arc_df(r0, t1, t0, 240))
sup_class <- function(lab) {
  sh <- suppressWarnings(as.numeric(sub("/.*", "", lab))); uf <- suppressWarnings(as.numeric(sub(".*/", "", lab)))
  ifelse(is.na(sh) | sh < SUP_SH | is.na(uf) | uf < 80, NA,
         ifelse(uf >= 100, "100", ifelse(uf >= 95, "95-99", "80-94")))
}

# Key numbered anchors linking circular tree to HGT subtree
ANCHOR_MAP <- c(
  "PF00144:HGT134" = "1",
  "PF00144:HGT182" = "2",
  "PF00144:HGT207" = "3",
  "PF00905:HGT012" = "4",
  "PF00905:HGT007" = "5",
  "PF13354:P-PF13354-VC003" = "6",
  "PF13354:HGT051" = "7",
  "PF00144:P-PF00144-VC031" = "8"   # weakly attached: all-events figure only
)
REP_C60_CLADES <- c("P-PF00905-VC001", "P-PF13354-VC003")

hgt_events <- function(fam) {
  rec <- recent_hgt %>% filter(family == fam) %>%
    transmute(
      id = sub(".*__", "", event_id),
      tier = ifelse(event_class == "Tier1_HGT", "Tier1_recent", "Tier2_recent"),
      au_pass = !is.na(au_alternative_rejected) & (au_alternative_rejected %in% c(TRUE, "True", "TRUE")),
      card_tag = vapply(card_families, short_card_tag, character(1)),
      t = all_recipient_tips,
      donor = NA_character_,
      rep_c60 = FALSE
    )
  anc <- anc_hgt %>% filter(family == fam, clade_domain == "Viral", is_deep %in% c(TRUE, "True"), direction == "B->V") %>%
    transmute(
      id = clade_id,
      tier = "Deep_clade",
      au_pass = FALSE,
      card_tag = "",
      t = clade_tips,
      donor = donor_lineage_class,
      rep_c60 = clade_id %in% REP_C60_CLADES
    )
  # Deduplicate deep clades sharing >= 50% viral tips with a recent event (e.g. P-PF00905-VC001 == HGT012)
  keep_anc <- rep(TRUE, nrow(anc))
  if (nrow(anc) > 0 && nrow(rec) > 0) {
    rec_sets <- lapply(strsplit(rec$t, ";"), identity)
    anc_sets <- lapply(strsplit(anc$t, ";"), identity)
    for (i in seq_len(nrow(anc))) {
      for (j in seq_len(nrow(rec))) {
        ov <- length(intersect(anc_sets[[i]], rec_sets[[j]])) / max(1, length(rec_sets[[j]]))
        if (ov >= 0.5) {
          keep_anc[i] <- FALSE
          if (anc$rep_c60[i]) rec$rep_c60[j] <- TRUE
        }
      }
    }
  }
  bind_rows(rec, anc[keep_anc, ]) %>%
    filter(is.null(EV_KEEP) | paste0(fam, ":", id) %in% EV_KEEP) %>%
    mutate(anchor = ifelse(paste0(fam, ":", id) %in% names(ANCHOR_LIVE), unname(ANCHOR_LIVE[paste0(fam, ":", id)]), ""))
}
EV_KEEP <- NULL; ANCHOR_LIVE <- ANCHOR_MAP

load_family <- function(fam) {
  tips <- read_tsv(file.path(ASR, paste0(fam, "_tip_states.tsv")), show_col_types = FALSE) %>%
    mutate(state = ifelse(as.character(asr_exclude) %in% c("TRUE", "True"), "Partial_ORF", state)) %>%
    filter(!tip %in% MANUAL_EXCL)
  drop <- MANUAL_EXCL
  if (DROP_ASR_EXCLUDED) {
    ex <- tips %>% filter(state == "Partial_ORF")
    message(sprintf("%s: %d ASR-excluded tips pruned (%d partial ORF, %d viral QC only)", fam, nrow(ex),
                    sum(grepl("partial_orf", ex$asr_exclude_reason)), sum(!grepl("partial_orf", ex$asr_exclude_reason))))
    drop <- c(drop, ex$tip); tips <- tips %>% filter(!tip %in% drop)
  }
  tr <- read.tree(file.path(ASR, paste0(fam, "_asr_tree.nwk")))
  tr <- reorder(drop.tip(tr, intersect(drop, tr$tip.label)), "cladewise")
  nT <- Ntip(tr); nN <- nT + tr$Nnode
  parts <- prop.part(tr)
  pr <- read.tree(file.path(TREES, paste0(fam, ".primary.rooted.treefile")))
  pr <- drop.tip(pr, intersect(drop, pr$tip.label))
  ckey <- function(pp) vapply(pp, function(s) paste(sort(attr(pp, "labels")[s]), collapse = "\t"), character(1))
  sup <- c(rep(NA, nT), setNames(pr$node.label, ckey(prop.part(pr)))[ckey(parts)])
  sens <- read_tsv(file.path(ASR, paste0(fam, "_branch_changes_sensitivity.tsv")), show_col_types = FALSE) %>%
    filter(to %in% GAIN_STATES, prob > GAIN_P) %>% select(child, to, prob_sens = prob)
  gains <- read_tsv(file.path(ASR, paste0(fam, "_branch_changes.tsv")), show_col_types = FALSE) %>%
    filter(to %in% GAIN_STATES, prob > GAIN_P, child_all_viral %in% c(TRUE, "TRUE")) %>%
    inner_join(sens, by = c("child", "to"))
  # drop.tip keeps the label of every node that still has two lineages; a gain on a branch that pruning removed
  # (child label gone) could not be drawn
  stopifnot(all(gains$child %in% c(tr$tip.label, tr$node.label)))
  list(tips = tips, tr = tr, nT = nT, nN = nN, parts = parts, sup = unname(sup), gains = gains,
       desc = c(as.list(seq_len(nT)), lapply(parts, as.integer)))
}
FD <- setNames(lapply(names(FAM_TITLE), load_family), names(FAM_TITLE))

# Robustness of every event = support of its attachment (parent) node on the primary tree
EV_ALL <- bind_rows(lapply(names(FD), function(fam) {
  f <- FD[[fam]]; tr <- f$tr
  par_node <- integer(f$nN); par_node[tr$edge[, 2]] <- tr$edge[, 1]
  ev <- hgt_events(fam)
  m <- vapply(ev$t, function(t) {
    t <- intersect(strsplit(t, ";")[[1]], tr$tip.label)
    if (length(t) == 1) match(t, tr$tip.label) else as.integer(getMRCA(tr, t))
  }, integer(1), USE.NAMES = FALSE)
  ev %>% transmute(fam = fam, key = paste0(fam, ":", id), tier,
                   rob = vapply(f$sup[par_node[m]], node_robust, logical(1)),
                   main = tier == "Tier1_recent" | rob)
}))
if (!ALL_EVENTS) {
  EV_KEEP <- EV_ALL$key[EV_ALL$main]
  ANCHOR_LIVE <- ANCHOR_MAP[names(ANCHOR_MAP) %in% EV_KEEP]
  stopifnot(identical(unname(ANCHOR_LIVE), as.character(seq_along(ANCHOR_LIVE))))
}
EV_SUPP <- EV_ALL %>% group_by(fam) %>% summarise(n_supp = sum(!main), .groups = "drop")
message("Events: ", nrow(EV_ALL), " total, ", sum(!EV_ALL$main), " weakly attached (not drawn)")

# ---- Circular tree panel -----------------------------------------------------------------------------------
tree_panel <- function(fam) {
  f <- FD[[fam]]; tips <- f$tips; tr <- f$tr; nT <- f$nT; nN <- f$nN; desc <- f$desc
  depth <- node.depth.edgelength(tr)
  d2 <- pmin(depth, quantile(depth[seq_len(nT)], CAP_Q))
  tr$edge.length <- pmax(0, d2[tr$edge[, 2]] - d2[tr$edge[, 1]])
  lab_all <- c(tr$tip.label, tr$node.label)
  dom <- tips$domain[match(tr$tip.label, tips$tip)]
  tip_order <- match(tr$tip.label, tr$tip.label[tr$edge[tr$edge[, 2] <= nT, 2]])
  all_bact <- vapply(desc, function(s) all(dom[s] == "Bacterial"), logical(1))
  par_node <- integer(nN); par_node[tr$edge[, 2]] <- tr$edge[, 1]
  cand <- which(all_bact & lengths(desc) >= MIN_COLLAPSE & seq_len(nN) > nT)
  cand <- cand[par_node[cand] == 0 | !all_bact[pmax(par_node[cand], 1)]]
  wedges <- lapply(cand, function(c) {
    s <- desc[[c]]; s <- s[order(tip_order[s])]; n <- length(s)
    k <- min(n, max(1, ceiling(log2(n) / 2)))
    reps <- s[unique(round(seq(1, n, length.out = k)))]
    list(node = c, tips = s, reps = tr$tip.label[reps], n = n, x0 = d2[c], x1 = max(d2[s]))
  })
  keep <- setdiff(tr$tip.label, unlist(lapply(wedges, function(w) setdiff(tr$tip.label[w$tips], w$reps))))
  trp <- keep.tip(tr, keep)
  ppt <- prop.part(trp)
  mapped <- vapply(ppt, function(s) as.integer(getMRCA(tr, attr(ppt, "labels")[s])), integer(1))
  nTp <- Ntip(trp); nNp <- nTp + trp$Nnode
  trp_to_tr <- c(match(trp$tip.label, tr$tip.label), mapped)

  pd <- ggtree(trp)$data
  M <- max(c(pd$x, vapply(wedges, `[[`, numeric(1), "x1")), na.rm = TRUE)
  ang <- function(y) GAP / 2 + (y - 0.5) / nTp * (2 * pi - GAP)
  vflag <- logical(nNp); vflag[seq_len(nTp)] <- tips$domain[match(trp$tip.label, tips$tip)] == "Viral"
  vflag[(nTp + 1):nNp] <- TRUE
  po <- reorder(trp, "postorder")$edge
  for (i in seq_len(nrow(po))) vflag[po[i, 1]] <- vflag[po[i, 1]] && vflag[po[i, 2]]
  pd <- pd %>% arrange(node) %>% mutate(th = ang(y), lineage = ifelse(vflag[node], "Viral", "Bacterial"),
                                        px = x[match(parent, node)])
  radial <- pd %>% filter(node != parent) %>%
    transmute(X = pol_x(px, th), Y = pol_y(px, th), Xend = pol_x(x, th), Yend = pol_y(x, th), lineage)
  arcs <- bind_rows(lapply(pd$node[!pd$isTip], function(n) {
    ch <- pd$th[pd$parent == n & pd$node != n]
    arc_df(pd$x[n], min(ch), max(ch)) %>% mutate(id = n, lineage = pd$lineage[n])
  }))
  ptips <- c(as.list(seq_len(nTp)), lapply(ppt, as.integer))
  ty <- pd$y[seq_len(nTp)]

  rep_lab <- unlist(lapply(wedges, `[[`, "reps"))
  wapex <- vapply(wedges, function(w) mean(range(pd$y[match(w$reps, pd$label)])), numeric(1))
  wdf <- bind_rows(lapply(seq_along(wedges), function(i) {
    w <- wedges[[i]]; y <- pd$y[match(w$reps, pd$label)]
    bind_rows(tibble(X = pol_x(w$x0, ang(wapex[i])), Y = pol_y(w$x0, ang(wapex[i]))),
              arc_df(w$x1, ang(min(y) - 0.42), ang(max(y) + 0.42))) %>% mutate(id = i)
  }))
  wring <- bind_rows(lapply(wedges, function(w) {
    y <- sort(pd$y[match(w$reps, pd$label)])
    st <- table(tips$state[match(tr$tip.label[w$tips], tips$tip)])
    st <- st[order(match(names(st), names(STATE_LAB)))]
    tibble(y = y, value = alloc(setNames(as.numeric(st), names(st)), length(y)))
  }))
  tip_xy <- pd %>% filter(isTip, !label %in% rep_lab) %>% select(label, y) %>%
    left_join(tips %>% select(label = tip, state, domain), by = "label")
  vt <- tip_xy %>% filter(domain == "Viral") %>%
    left_join(vt_ann %>% filter(family == fam) %>% select(label = tip, habitat, virus_type), by = "label")
  RW <- M * 0.055; R1 <- M * 1.04; R2 <- R1 + RW * 1.12; R3 <- R2 + RW * 1.12; RO <- R3 + RW
  ring <- function(df, r) bind_rows(lapply(seq_len(nrow(df)), function(i)
    sector(r, r + RW, ang(df$y[i] - 0.5), ang(df$y[i] + 0.5)) %>% mutate(id = i, value = df$value[i])))
  ring_arch <- ring(bind_rows(tip_xy %>% transmute(y, value = state), wring), R1)
  ring_hab <- ring(vt %>% transmute(y, value = habitat), R2)
  ring_vt <- ring(vt %>% transmute(y, value = virus_type), R3)

  cls <- sup_class(f$sup)

  gains <- f$gains %>% mutate(tr_node = match(child, lab_all), pnode = match(tr_node, trp_to_tr)) %>%
    filter(!is.na(pnode)) %>%
    mutate(r0 = (pd$px[pnode] + pd$x[pnode]) / 2, th = pd$th[pnode], X = pol_x(r0, th), Y = pol_y(r0, th))

  # One all-viral lineage holding every virion-fusion gain (>= 2 gains, e.g. PF00144 node n3035): the maximal
  # all-viral clade above the MRCA of the gain branches, found from the data; drawn as an arc bracket outside the
  # rings and named in the gain callout ("1 lineage, n transitions").
  lin <- NULL
  vg <- f$gains %>% filter(to == "Virion_fusion")
  if (SHOW_LINEAGE && nrow(vg) >= 2) {
    gtips <- unique(unlist(desc[match(vg$child, lab_all)]))
    m <- as.integer(getMRCA(tr, gtips))
    if (all(dom[desc[[m]]] == "Viral")) {
      while (par_node[m] > 0 && all(dom[desc[[par_node[m]]]] == "Viral")) m <- par_node[m]
      ly <- range(pd$y[match(tr$tip.label[desc[[m]]], pd$label)], na.rm = TRUE)
      RB <- RO * 1.012
      lin <- list(node = lab_all[m], m = m, n = nrow(vg), a0 = ang(ly[1] - 0.45), a1 = ang(ly[2] + 0.45),
                  arc = arc_df(RB, ang(ly[1] - 0.45), ang(ly[2] + 0.45)),
                  ticks = tibble(a = ang(ly + c(-0.45, 0.45))) %>%
                    mutate(X = pol_x(RB, a), Y = pol_y(RB, a), Xend = pol_x(RO * 0.985, a), Yend = pol_y(RO * 0.985, a)))
      message(sprintf("%s: virion-fusion gains in one all-viral lineage %s (%d viral tips): %d transitions",
                      fam, lin$node, length(desc[[m]]), lin$n))
    }
  }

  ev <- hgt_events(fam)
  ev_m <- vapply(ev$t, function(t) {
    t <- intersect(strsplit(t, ";")[[1]], tr$tip.label)
    if (length(t) == 1) match(t, tr$tip.label) else as.integer(getMRCA(tr, t))
  }, integer(1), USE.NAMES = FALSE)
  hp <- match(ev_m, trp_to_tr)
  # Support dots only at nodes the figure argues from: each HGT / deep-clade recipient clade and its attachment
  # (parent) node, the child node of every gain branch and the virion-fusion lineage node.
  imp <- unique(c(ev_m[ev_m > nT], par_node[ev_m], match(f$gains$child, lab_all), if (!is.null(lin)) lin$m))
  imp <- imp[!is.na(imp) & imp > nT & !is.na(cls[imp])]
  ip <- match(imp, trp_to_tr)
  sdf <- tibble(X = pol_x(pd$x[ip], pd$th[ip]), Y = pol_y(pd$x[ip], pd$th[ip]), cls = cls[imp]) %>% filter(!is.na(X))
  htri <- bind_rows(lapply(which(!is.na(hp)), function(i) {
    n <- hp[i]; y <- mean(range(ty[ptips[[n]]])); th <- ang(y)
    tibble(mth = th, X = pol_x(RO * 1.045, th), Y = pol_y(RO * 1.045, th),
           rob = node_robust(f$sup[par_node[ev_m[i]]]),
           tier = ev$tier[i], anchor = ev$anchor[i])
  }))

  if (nrow(gains) > 0) {
    gains <- gains %>% arrange(to, th) %>% group_by(to) %>%
      mutate(grp = paste(to, cumsum(c(TRUE, diff(th) > GROUP_RAD)))) %>% ungroup()
    labs_df <- gains %>% group_by(grp, to) %>%
      summarise(n = n(), th = mean(th), plo = min(prob), phi = max(prob), .groups = "drop") %>% arrange(th)
  } else {
    gains$grp <- character(0)
    labs_df <- tibble(grp = character(), to = character(), n = integer(), th = numeric(), plo = numeric(), phi = numeric())
  }

  # Enforce collision-free angular positions for gain callouts and [1]-[8] anchor badges
  anch_idx <- which(htri$anchor != "")
  htri$ath <- htri$mth
  htri$ar <- RO * 1.135
  ang_diff <- function(a, b) atan2(sin(a - b), cos(a - b))

  if (nrow(labs_df) > 0 && length(anch_idx) > 0) {
    for (ai in anch_idx) {
      mth <- htri$mth[ai]
      d <- ang_diff(labs_df$th, mth)
      # Resolve [1] vs Virion fusion x6 (PF00144) and [7] vs Envelope / lytic (PF13354)
      hit <- which(abs(d) < 0.20)
      if (length(hit) > 0) {
        if (htri$anchor[ai] == "1") {
          labs_df$th[hit] <- pmin(2 * pi - GAP / 2 + 0.05, mth + 0.18)
          htri$ath[ai] <- mth - 0.14
          htri$ar[ai] <- RO * 1.15
        } else {
          labs_df$th[hit] <- pmax(labs_df$th[hit], mth + 0.17)
          htri$ath[ai] <- mth - 0.14
          htri$ar[ai] <- RO * 1.15
        }
      }
    }
  }
  if (nrow(labs_df) > 1) {
    labs_df <- labs_df %>% arrange(th)
    for (k in 2:nrow(labs_df))
      labs_df$th[k] <- max(labs_df$th[k], labs_df$th[k - 1] + LABEL_SEP)
  }

  # Space anchored badges relative to each other and non-anchored outer-ring markers
  if (length(anch_idx) > 0) {
    non_anch_th <- htri$mth[htri$anchor == ""]
    for (ai in anch_idx) {
      if (length(non_anch_th) > 0) {
        d_na <- ang_diff(htri$ath[ai], non_anch_th)
        near <- which(abs(d_na) < 0.10)
        if (length(near) > 0) {
          sgn <- ifelse(d_na[near[1]] >= 0, 1, -1)
          htri$ath[ai] <- non_anch_th[near[1]] + sgn * 0.11
          htri$ar[ai] <- RO * 1.15
        }
      }
    }
    if (length(anch_idx) > 1) {
      ord <- order(htri$ath[anch_idx])
      ath_s <- htri$ath[anch_idx][ord]
      for (k in 2:length(ath_s)) {
        if (ath_s[k] - ath_s[k - 1] < 0.15) ath_s[k] <- ath_s[k - 1] + 0.15
      }
      htri$ath[anch_idx][ord] <- ath_s
    }
  }
  htri$ax <- pol_x(htri$ar, htri$ath)
  htri$ay <- pol_y(htri$ar, htri$ath)

  RL <- RO * 1.25
  labs_df <- labs_df %>%
    mutate(s = sin(th), c = cos(th),
           text = paste0(GAIN_LAB[to], ifelse(n > 1, paste0(" \u00d7", n), ""),
                         ifelse(grepl("\n", GAIN_LAB[to]), ", ", "\n"),  # two-line names keep P on their last line
                         ifelse(round(plo, 2) == round(phi, 2), sprintf("P = %.2f", phi),
                                sprintf("P = %.2f\u2013%.2f", plo, phi))),
           text = if (is.null(lin)) text else ifelse(to == "Virion_fusion" & n == lin$n,
                    paste0(GAIN_LAB[to], "\n1 lineage, ", n, " transitions\n",
                           ifelse(round(plo, 2) == round(phi, 2), sprintf("P = %.2f", phi),
                                  sprintf("P = %.2f–%.2f", plo, phi))), text),
           lx = pol_x(RL, th), ly = pol_y(RL, th),
           hj = ifelse(s > 0.2, 0, ifelse(s < -0.2, 1, 0.5)), vj = ifelse(abs(s) <= 0.2, ifelse(c > 0, 0, 1), 0.5))
  leaders <- gains %>% left_join(labs_df %>% select(grp, lth = th), by = "grp") %>%
    mutate(Xend = pol_x(RO * 1.21, lth), Yend = pol_y(RO * 1.21, lth))

  # Gain counts and P are read from panel D and the legend: the trees keep only the gain dots
  labs_df <- labs_df[0, ]; leaders <- leaders[0, ]
  # Anchor-based functional groups: angular position of every tree tip (collapsed tips spread over their
  # wedge), then runs of one group along the circle; short unresolved stretches do not break a run.
  yy <- setNames(pd$y[match(tr$tip.label, pd$label)], tr$tip.label)
  for (w in wedges) {
    yw <- range(pd$y[match(w$reps, pd$label)]) + c(-0.42, 0.42)
    yy[tr$tip.label[w$tips]] <- seq(yw[1], yw[2], length.out = length(w$tips))
  }
  fgt <- tibble(tip = names(yy), y = unname(yy)) %>% filter(!is.na(y)) %>%
    left_join(fg_tab %>% filter(family == fam) %>% select(tip, fg, sup95), by = "tip") %>%
    mutate(vir = tip %in% tips$tip[tips$domain == "Viral"]) %>% arrange(y)
  runs <- list(); cur <- NULL; gap <- 0; gap_max <- FG_GAP_FRAC * nT
  close_run <- function() if (!is.null(cur)) runs[[length(runs) + 1]] <<- cur
  for (i in seq_len(nrow(fgt))) {
    g <- fgt$fg[i]
    if (is.na(g)) { gap <- gap + 1; if (gap > gap_max) { close_run(); cur <- NULL }; next }
    if (!is.null(cur) && cur$g == g) { cur$y1 <- fgt$y[i]; cur$n <- cur$n + 1; cur$nv <- cur$nv + fgt$vir[i]
                                       cur$ns <- cur$ns + fgt$sup95[i]; cur$nsv <- cur$nsv + (fgt$sup95[i] & fgt$vir[i]) }
    else { close_run(); cur <- list(g = g, y0 = fgt$y[i], y1 = fgt$y[i], n = 1, nv = as.integer(fgt$vir[i]),
                                    ns = as.integer(fgt$sup95[i]), nsv = as.integer(fgt$sup95[i] & fgt$vir[i])) }
    gap <- 0
  }
  close_run()
  fg_runs <- bind_rows(lapply(runs, as_tibble)) %>%
    filter(n >= max(FG_MIN_TIPS, FG_MIN_FRAC * nT) | (nv >= FG_MIN_VIRAL & n >= FG_MIN_TIPS_VIRAL)) %>%
    filter(g != FG_PHAGE_LAB | nv / n >= 0.5)
  # Mostly viral stretches that no arc covers because the smallest anchor clade holds three or more groups are
  # named as unresolved, so that a viral clade without a functional placement is not read as "not analysed".
  covered <- vapply(fgt$y, function(y) any(y >= fg_runs$y0 & y <= fg_runs$y1), logical(1))
  iu <- which(is.na(fgt$fg) & !covered & fgt$vir)          # unresolved viral tips; a block may skip up to 3 other tips
  un <- if (length(iu)) bind_rows(lapply(split(iu, cumsum(c(TRUE, diff(iu) > 4))), function(ix) {
    rg <- min(ix):max(ix)
    tibble(g = FG_UNRES_LAB, y0 = fgt$y[min(ix)], y1 = fgt$y[max(ix)], n = length(rg), nv = sum(fgt$vir[rg]), ns = 0L, nsv = 0L)
  })) %>% filter(nv >= FG_MIN_VIRAL, n >= FG_MIN_TIPS_VIRAL, nv / n >= 0.5) else NULL
  fg_runs <- bind_rows(fg_runs, un) %>% arrange(y0)
  n_vir <- sum(fgt$vir)
  RF <- RO * 1.085; RFL <- RO * 1.115
  # Labels: largest run of each group first, then further runs; a label is kept only if it clears the
  # gain callouts, the [1]-[8] badges and labels already placed (angular gap widens near top and bottom,
  # where labels run horizontally); it may slide along its own arc. Runs left unlabelled keep the arc.
  fg_runs <- fg_runs %>% group_by(g) %>% mutate(first = nv == max(nv) & n == max(n[nv == max(nv)])) %>% ungroup() %>%
    mutate(a0 = ang(y0 - 0.15), a1 = ang(y1 + 0.15))
  # Labels are placed with 2-D box checks against the gain callouts, the [1]-[8] badges and labels already
  # placed (boxes from text length; 1 mm = DU data units for a ~79 mm wide tree panel). Each label may slide
  # along its arc and falls back to a radius beyond the badges; a run that still has no room keeps its arc only.
  DU <- RO * 3.08 / 70
  box <- function(x, y, hj, vj, nch, nl, sz) {
    w <- nch * 0.62 * sz * DU; h <- nl * 1.1 * sz * DU; x0 <- x - hj * w; y0 <- y - vj * h
    c(x0 - 0.35 * DU, x0 + w + 0.35 * DU, y0 - 0.35 * DU, y0 + h + 0.35 * DU)
  }
  hit <- function(b, B) any(b[1] < B[, 2] & b[2] > B[, 1] & b[3] < B[, 4] & b[4] > B[, 3])
  ob <- list()
  for (k in seq_len(nrow(labs_df))) {
    ln <- strsplit(labs_df$text[k], "
")[[1]]
    ob[[length(ob) + 1]] <- box(labs_df$lx[k], labs_df$ly[k], labs_df$hj[k], labs_df$vj[k], max(nchar(ln)), length(ln), 1.75)
  }
  for (k in which(htri$anchor != "")) ob[[length(ob) + 1]] <- box(htri$ax[k], htri$ay[k], 0.5, 0.5, 3, 1, 1.75)
  B <- if (length(ob)) do.call(rbind, ob) else matrix(numeric(0), 0, 4)
  # two-group and long labels are set on two lines so that they stay inside the tree panel
  wrap2 <- function(s) ifelse(grepl(" / ", s, fixed = TRUE) & nchar(s) > 20, sub(" / ", " /\n", s, fixed = TRUE),
                              ifelse(grepl(" (", s, fixed = TRUE) & nchar(s) > 28, sub(" (", "\n(", s, fixed = TRUE), s))
  fg_runs$text <- wrap2(fg_runs$g); fg_runs$th <- NA_real_; fg_runs$r <- NA_real_; fg_runs$near <- FALSE
  nch <- vapply(strsplit(fg_runs$text, "\n", fixed = TRUE), function(l) max(nchar(l)), numeric(1))
  nln <- lengths(strsplit(fg_runs$text, "\n", fixed = TRUE))
  # a leader (arc midpoint to label) is an obstacle too: small boxes along it, tested and stored with the label
  lead_boxes <- function(mid, r, th) {
    t <- seq(0.25, 0.9, length.out = 5)
    x <- pol_x(RF, mid) + t * (pol_x(r * 0.985, th) - pol_x(RF, mid)); y <- pol_y(RF, mid) + t * (pol_y(r * 0.985, th) - pol_y(RF, mid))
    cbind(x - 0.5 * DU, x + 0.5 * DU, y - 0.5 * DU, y + 0.5 * DU)
  }
  hit_any <- function(lb, B) !is.null(lb) && nrow(B) > 0 && any(vapply(seq_len(nrow(lb)), function(k) hit(lb[k, ], B), logical(1)))
  hjv <- function(th) { s <- sin(th); c <- cos(th)
    c(ifelse(s > 0.2, 0, ifelse(s < -0.2, 1, 0.5)), ifelse(abs(s) <= 0.2, ifelse(c > 0, 0, 1), 0.5)) }
  for (i in order(!fg_runs$first, -fg_runs$nv, -fg_runs$n)) {
    mid <- (fg_runs$a0[i] + fg_runs$a1[i]) / 2
    # a further run of a group already labelled close by (< 0.3 rad, or the arcs nearly touch) is left to that label
    same <- fg_runs$th[fg_runs$g == fg_runs$g[i] & !is.na(fg_runs$th)]
    sj <- which(fg_runs$g == fg_runs$g[i] & !is.na(fg_runs$th))
    adj <- length(sj) && any(pmax(fg_runs$a0[i], fg_runs$a0[sj]) - pmin(fg_runs$a1[i], fg_runs$a1[sj]) < 0.12)
    if (!fg_runs$first[i] && length(same) && (adj || min(abs(ang_diff(mid, same))) < 0.3)) { fg_runs$near[i] <- TRUE; next }
    span <- seq(fg_runs$a0[i], fg_runs$a1[i], length.out = 9)
    cand <- span[order(abs(span - mid))]
    for (r in c(RFL, RO * 1.19)) {
      for (th in cand) {
        j <- hjv(th); bx <- box(pol_x(r, th), pol_y(r, th), j[1], j[2], nch[i], nln[i], FG_SZ)
        lb <- if (r > RFL) lead_boxes(mid, r, th) else NULL
        if (!nrow(B) || (!hit(bx, B) && !hit_any(lb, B))) { fg_runs$th[i] <- th; fg_runs$r[i] <- r; B <- rbind(B, bx, lb); break }
      }
      if (!is.na(fg_runs$th[i])) break
    }
    if (is.na(fg_runs$th[i])) {   # last resort: off the arc, joined to its midpoint by a thin leader
      off <- c(0.12, -0.12, 0.2, -0.2, 0.28, -0.28, 0.36, -0.36)
      for (r in c(RO * 1.19, RO * 1.3)) {
        for (th in mid + off) {
          j <- hjv(th); bx <- box(pol_x(r, th), pol_y(r, th), j[1], j[2], nch[i], nln[i], FG_SZ)
          lb <- lead_boxes(mid, r, th)
          if (!hit(bx, B) && !hit_any(lb, B)) { fg_runs$th[i] <- th; fg_runs$r[i] <- r; B <- rbind(B, bx, lb); break }
        }
        if (!is.na(fg_runs$th[i])) break
      }
    }
  }
  # An arc is drawn only where the reader can name it: it carries its own label, or a label of the same group
  # sits close by. Short radial ticks close both ends, so that neighbouring arcs of different groups separate.
  # support is judged on the viral tips of the run (the tips the labels are meant to identify), else on all tips
  fg_runs <- fg_runs %>% mutate(keep = !is.na(th) | near, strong = ifelse(nv > 0, nsv / pmax(nv, 1), ns / n) >= 0.5)
  message(sprintf("%s: viral tips under a named arc %d / %d (%.0f%%); under an arc with UFBoot >= 95 support %d",
                  fam, sum(fg_runs$nv[fg_runs$keep]), n_vir, 100 * sum(fg_runs$nv[fg_runs$keep]) / n_vir,
                  sum(fg_runs$nv[fg_runs$keep & fg_runs$strong])))
  fg_runs <- fg_runs %>% filter(keep)
  fg_arc <- bind_rows(lapply(seq_len(nrow(fg_runs)), function(i)
    arc_df(RF, fg_runs$a0[i], fg_runs$a1[i]) %>% mutate(id = i, strong = fg_runs$strong[i])))
  fg_tick <- bind_rows(lapply(seq_len(nrow(fg_runs)), function(i)
    tibble(th = c(fg_runs$a0[i], fg_runs$a1[i]), strong = fg_runs$strong[i]))) %>%
    mutate(X = pol_x(RF * 0.988, th), Y = pol_y(RF * 0.988, th), Xend = pol_x(RF * 1.012, th), Yend = pol_y(RF * 1.012, th))
  fg_lab <- fg_runs %>% filter(!is.na(th)) %>%
    mutate(s = sin(th), c = cos(th), lx = pol_x(r, th), ly = pol_y(r, th),
           hj = ifelse(s > 0.2, 0, ifelse(s < -0.2, 1, 0.5)), vj = ifelse(abs(s) <= 0.2, ifelse(c > 0, 0, 1), 0.5))
  fg_lead <- fg_lab %>% mutate(am = pmin(pmax(th, a0), a1)) %>% filter(abs(th - am) > 1e-6 | r > RFL + 1e-9) %>%
    mutate(X = pol_x(RF, (a0 + a1) / 2), Y = pol_y(RF, (a0 + a1) / 2), Xend = pol_x(r * 0.985, th), Yend = pol_y(r * 0.985, th)) %>%
    filter(abs(th - (a0 + a1) / 2) > 0.05 | r > RO * 1.25)
  if (!nrow(fg_arc)) { fg_arc <- tibble(X = numeric(), Y = numeric(), id = integer(), strong = logical())
    fg_tick <- tibble(X = numeric(), Y = numeric(), Xend = numeric(), Yend = numeric(), strong = logical()) }
  message(sprintf("%s: %d functional-group arcs, %d labelled (%s)", fam, nrow(fg_runs), nrow(fg_lab), paste(fg_lab$text, collapse = "; ")))

  # room above (PF00144) and below (PF13354) the tree for gain callouts
  ky <- ifelse(fam == "PF00144", 1.45, 1.15)
  ky_bot <- c("PF00144" = 1.25, "PF00905" = 1.15, "PF13354" = 1.42)[[fam]]
  p <- ggplot() +
    geom_polygon(data = wdf, aes(X, Y, group = id), fill = "#E4E4E4", colour = "#C2C2C2", linewidth = 0.12) +
    geom_segment(data = radial, aes(X, Y, xend = Xend, yend = Yend, colour = lineage, linewidth = lineage),
                 lineend = "round") +
    geom_path(data = arcs, aes(X, Y, group = id, colour = lineage, linewidth = lineage)) +
    scale_colour_manual(values = BR_COL, guide = "none") +
    scale_linewidth_manual(values = c("Viral" = 0.28, "Bacterial" = 0.13), guide = "none") +
    geom_polygon(data = ring_arch, aes(X, Y, group = id, fill = value), colour = NA) +
    scale_fill_manual(values = STATE_COL, guide = "none") + new_scale_fill() +
    geom_polygon(data = ring_hab, aes(X, Y, group = id, fill = value), colour = NA) +
    scale_fill_manual(values = HABG_COL, guide = "none") + new_scale_fill() +
    geom_polygon(data = ring_vt, aes(X, Y, group = id, fill = value), colour = NA) +
    scale_fill_manual(values = VT_COL, guide = "none") +
    { if (!is.null(lin)) list(
        geom_path(data = lin$arc, aes(X, Y), colour = STATE_COL[["Virion_fusion"]], linewidth = 0.55),
        geom_segment(data = lin$ticks, aes(X, Y, xend = Xend, yend = Yend), colour = STATE_COL[["Virion_fusion"]],
                     linewidth = 0.55)) } +
    # Three distinct evidence-tier markers outside the rings
    geom_point(data = htri %>% filter(tier == "Tier1_recent"), aes(X, Y), shape = 23, size = 1.55, stroke = 0.35,
               colour = "black", fill = "#F9A825") +
    geom_point(data = htri %>% filter(tier == "Tier2_recent", rob), aes(X, Y), shape = 17, size = 1.15, colour = "black") +
    geom_point(data = htri %>% filter(tier == "Tier2_recent", !rob), aes(X, Y), shape = 24, size = 1.05, stroke = 0.3,
               colour = "black", fill = "white") +
    geom_point(data = htri %>% filter(tier == "Deep_clade", rob), aes(X, Y), shape = 15, size = 1.1, colour = "black") +
    geom_point(data = htri %>% filter(tier == "Deep_clade", !rob), aes(X, Y), shape = 22, size = 1.05, stroke = 0.3,
               colour = "black", fill = "white") +
    geom_path(data = fg_arc, aes(X, Y, group = id), colour = ifelse(fg_arc$strong, FG_COL_SUP, FG_COL_WEAK),
              linewidth = ifelse(fg_arc$strong, 0.5, 0.35), lineend = "butt") +
    geom_segment(data = fg_tick, aes(X, Y, xend = Xend, yend = Yend), colour = ifelse(fg_tick$strong, FG_COL_SUP, FG_COL_WEAK),
                 linewidth = 0.25) +
    geom_segment(data = fg_lead, aes(X, Y, xend = Xend, yend = Yend), colour = FG_COL, linewidth = 0.18) +
    geom_text(data = fg_lab, aes(lx, ly, label = text, hjust = hj, vjust = vj), size = FG_SZ, colour = FG_COL,
              fontface = "italic", lineheight = 0.85) +
    new_scale_colour() +
    scale_colour_manual(values = STATE_COL, guide = "none") + new_scale_fill() +
    geom_point(data = gains, aes(X, Y, fill = to), shape = 21, size = 1.45, stroke = 0.32, colour = "white") +
    scale_fill_manual(values = STATE_COL, guide = "none") +
    geom_segment(data = htri %>% filter(anchor != ""), aes(x = X, y = Y, xend = ax, yend = ay),
                 linewidth = 0.22, colour = "#1F3B5C") +
    geom_label(data = htri %>% filter(anchor != ""), aes(ax, ay, label = paste0("[", anchor, "]")),
               fill = alpha("white", 0.88), linewidth = 0, label.padding = unit(0.05, "lines"),
               label.r = unit(0.04, "lines"), size = 1.75, fontface = "bold", colour = "#1F3B5C") +
    coord_fixed(xlim = c(-RO, RO) * 1.54, ylim = c(-RO * ky_bot, RO * ky), expand = FALSE, clip = "off") +
    theme_void()
  sub <- sprintf("%s tips (%s viral); %d bacterial clades collapsed", comma(nT), comma(sum(tips$domain == "Viral")),
                 length(wedges))
  p + labs(title = FAM_TITLE[[fam]], subtitle = sub) +
    theme(plot.title = element_text(size = 7.4, face = "bold", hjust = 0, margin = margin(l = 12)),
          plot.subtitle = element_text(size = 5.9, hjust = 0, colour = "grey30", lineheight = 0.95, margin = margin(l = 12, b = 1)),
          plot.margin = margin(2, 2, 1, 2), plot.tag = element_text(size = 12, face = "bold"))
}

# ---- Pruned HGT & deep-clade subtree panel -----------------------------------------------------------------
hgt_panel <- function(fam) {
  f <- FD[[fam]]; tr <- f$tr; tips <- f$tips; desc <- f$desc; nT <- f$nT
  par_node <- integer(f$nN); par_node[tr$edge[, 2]] <- tr$edge[, 1]
  lab_all <- c(tr$tip.label, tr$node.label)
  ns <- read_tsv(file.path(ASR, paste0(fam, "_node_states.tsv")), show_col_types = FALSE)
  pst <- as.matrix(ns[, intersect(names(STATE_LAB), names(ns))]); rownames(pst) <- ns$node
  tip_order <- match(seq_len(nT), tr$edge[tr$edge[, 2] <= nT, 2])

  ev <- hgt_events(fam)
  ev$m <- vapply(ev$t, function(t) {
    t <- intersect(strsplit(t, ";")[[1]], tr$tip.label)
    if (length(t) == 1) match(t, tr$tip.label) else as.integer(getMRCA(tr, t))
  }, integer(1))
  ev$j <- par_node[ev$m]
  ev$stem <- colnames(pst)[max.col(pst[lab_all[ev$j], , drop = FALSE], ties.method = "first")]
  recip <- unique(unlist(desc[ev$m]))
  K <- recip
  for (k in seq_len(nrow(ev))) {
    s <- setdiff(desc[[ev$j[k]]], desc[[ev$m[k]]]); s <- s[order(tip_order[s])]
    K <- union(K, if (length(s) <= SIS_MAX) s else s[c(1, length(s))])
  }
  sub <- keep.tip(tr, tr$tip.label[K])
  snT <- Ntip(sub); spp <- prop.part(sub)
  sdesc <- c(as.list(seq_len(snT)), lapply(spp, as.integer))
  sub_tr <- c(match(sub$tip.label, tr$tip.label), match(sub$node.label, lab_all))
  isR <- sub$tip.label %in% tr$tip.label[recip]
  st <- tips$state[match(sub$tip.label, tips$tip)]
  gain_nodes <- match(f$gains$child, lab_all)
  protect <- unique(c(ev$m, ev$j, gain_nodes))
  inside <- function(k, nodes) any(vapply(nodes, function(p) all(desc[[p]] %in% desc[[sub_tr[k]]]), logical(1)))

  bg <- vapply(seq_along(sdesc), function(k) k > snT && !any(isR[sdesc[[k]]]), logical(1))
  rc <- vapply(seq_along(sdesc), function(k) {
    s <- sdesc[[k]]
    if (k <= snT || inside(k, protect)) return(FALSE)
    if (length(s) >= 2 && all(isR[s]) && length(unique(st[s])) == 1) return(TRUE)
    if (length(s) >= 5 && mean(isR[s]) >= 0.90 && max(table(st[s])) / length(s) >= 0.85) return(TRUE)
    FALSE
  }, logical(1))

  spar <- integer(snT + sub$Nnode); spar[sub$edge[, 2]] <- sub$edge[, 1]
  ok_all <- bg | rc
  has_anc_ok <- function(k) {
    p <- spar[k]
    while (p > 0L) {
      if (ok_all[p]) return(TRUE)
      p <- spar[p]
    }
    FALSE
  }
  coll <- which(ok_all & !vapply(seq_along(ok_all), has_anc_ok, logical(1)))
  sdep <- node.depth.edgelength(sub)
  rep_set <- setNames(as.list(sub$tip.label), sub$tip.label)
  crow <- tibble(label = character(), x0 = numeric(), x1 = numeric(), n = integer(),
                 kind = character(), maj_state = character())
  for (k in coll) {
    s <- sub$tip.label[sdesc[[k]]]
    mst <- names(sort(table(st[sdesc[[k]]]), decreasing = TRUE))[1]
    rep_set[s[-1]] <- NULL; rep_set[[s[1]]] <- s
    crow <- bind_rows(crow, tibble(label = s[1], x0 = sdep[k], x1 = max(sdep[sdesc[[k]]]),
                                   n = length(s), kind = ifelse(bg[k], "background", "recipient"),
                                   maj_state = mst))
  }
  sp <- keep.tip(sub, names(rep_set))
  covers <- function(tt) names(rep_set)[vapply(rep_set, function(s) any(s %in% tt), logical(1))]
  pdz <- ggtree(sp)$data %>% arrange(node)
  nTs <- Ntip(sp)
  maj <- function(x) { x <- x[!is.na(x)]; if (length(x)) names(sort(table(x), decreasing = TRUE))[1] else NA_character_ }
  pdz <- pdz %>% left_join(crow, by = "label") %>%
    mutate(n = ifelse(is.na(n), 1L, n), x = ifelse(isTip & n > 1, x0, x),
           state = ifelse(!is.na(maj_state), maj_state, tips$state[match(label, tips$tip)]),
           domain = ifelse(isTip, vapply(label, function(l) if (is.na(l) || is.null(rep_set[[l]])) NA_character_ else
             maj(tips$domain[match(rep_set[[l]], tips$tip)]), ""), NA))
  vf <- logical(nrow(pdz)); vf[seq_len(nTs)] <- (pdz$domain[seq_len(nTs)] == "Viral" & is.na(pdz$kind[seq_len(nTs)])) |
    (pdz$kind[seq_len(nTs)] %in% "recipient")
  vf[(nTs + 1):nrow(pdz)] <- TRUE
  po <- reorder(sp, "postorder")$edge
  for (k in seq_len(nrow(po))) vf[po[k, 1]] <- vf[po[k, 1]] && vf[po[k, 2]]
  pdz <- pdz %>% mutate(lineage = ifelse(vf[node], "Viral", "Bacterial"), px = x[match(parent, node)])
  X1 <- max(c(pdz$x, pdz$x1), na.rm = TRUE)
  node_of <- function(l) if (length(l) == 1) pdz$node[match(l, pdz$label)] else as.integer(getMRCA(sp, l))

  inpst <- !pdz$isTip & !is.na(pdz$label) & pdz$label %in% rownames(pst)
  imode <- rep(NA_character_, nrow(pdz)); ipost <- rep(1, nrow(pdz))
  if (any(inpst)) {
    m <- pst[pdz$label[inpst], , drop = FALSE]
    imode[inpst] <- colnames(m)[max.col(m, ties.method = "first")]; ipost[inpst] <- apply(m, 1, max)
  }
  pdz <- pdz %>% mutate(
    astate = ifelse(isTip, ifelse(kind %in% "background", "background", state), ifelse(is.na(imode), "SBL_only", imode)),
    apost = ipost, sure = apost >= POST_SURE
  )
  hseg <- pdz %>% filter(node != parent)
  stopifnot(!anyDuplicated(crow$label), all(hseg$x >= hseg$px - 1e-9))
  vseg <- pdz %>% filter(!isTip) %>%
    mutate(y0 = vapply(node, function(n) min(pdz$y[pdz$parent == n & pdz$node != n]), numeric(1)),
           y1 = vapply(node, function(n) max(pdz$y[pdz$parent == n & pdz$node != n]), numeric(1)))
  tipz <- pdz %>% filter(isTip) %>% mutate(xt = ifelse(n > 1, x1, x))
  wz <- tipz %>% filter(n > 1)
  wpoly <- bind_rows(lapply(seq_len(nrow(wz)), function(k)
    tibble(id = k, x = c(wz$x0[k], wz$x1[k], wz$x1[k]), y = c(wz$y[k], wz$y[k] - 0.4, wz$y[k] + 0.4),
           astate = wz$astate[k])))
  if (!nrow(wpoly)) wpoly <- tibble(id = integer(), x = numeric(), y = numeric(), astate = character())

  tri <- bind_rows(lapply(seq_len(nrow(ev)), function(k) {
    l <- covers(tr$tip.label[desc[[ev$m[k]]]]); if (!length(l)) return(NULL)
    n0 <- node_of(l)
    rt <- tr$tip.label[desc[[ev$m[k]]]]
    st_b <- intersect(tr$tip.label[setdiff(desc[[ev$j[k]]], desc[[ev$m[k]]])], bact_lin$uid)
    d_cls <- mode_of(bact_lin$class[match(st_b, bact_lin$uid)])
    d_phy <- mode_of(bact_lin$phylum[match(st_b, bact_lin$uid)])
    h_cls <- mode_of(vh$host_class[vh$key %in% rt])
    h_phy <- mode_of(vt_phy$host_phylum[vt_phy$tip %in% rt])
    host <- if (!is.na(h_cls)) h_cls else h_phy
    dlab <- if (!is.na(d_cls) && !(is.na(h_cls) && !is.na(h_phy))) d_cls else if (!is.na(d_phy)) d_phy else d_cls
    # deep clades: donor from the ancient-HGT catalog only ("?" where it names none), not from the sister tips
    conc <- (!is.na(h_cls) && !is.na(d_cls) && identical(h_cls, d_cls)) ||
      ((is.na(h_cls) || is.na(d_cls)) && !is.na(h_phy) && !is.na(d_phy) && identical(h_phy, d_phy))
    if (ev$tier[k] == "Deep_clade") {
      dlab <- ev$donor[k]; if (is.na(dlab) || dlab == "") dlab <- NA_character_
      conc <- !is.na(dlab) && !is.na(h_cls) && identical(h_cls, dlab)
    }
    base_txt <- sprintf("%s \u2192 %s", ifelse(is.na(dlab), "?", dlab), ifelse(is.na(host), "host ?", host))
    base_txt <- gsub("Gammaproteobacteria", "\u03b3-Proteobacteria", gsub("Alphaproteobacteria", "\u03b1-Proteobacteria", base_txt))
    pref <- if (ev$anchor[k] != "") paste0("[", ev$anchor[k], "] ") else ""
    suf <- paste0(
      ifelse(ev$au_pass[k], " \u2605", ""),
      ifelse(ev$rep_c60[k], " \u2021", ""),
      ifelse(ev$card_tag[k] != "", paste0(" ", ev$card_tag[k]), "")
    )
    is_hyd <- ev$card_tag[k] != ""
    sv <- suppressWarnings(as.numeric(strsplit(f$sup[ev$j[k]] %||% "", "/")[[1]]))
    so <- suppressWarnings(as.numeric(strsplit(f$sup[ev$m[k]] %||% "", "/")[[1]]))
    tibble(
      x = (pdz$px[n0] + pdz$x[n0]) / 2, y = pdz$y[n0],
      rob = node_robust(f$sup[ev$j[k]]), tier = ev$tier[k],
      sup_txt = if (length(sv) == 2 && !anyNA(sv)) sprintf("%.0f/%.0f", floor(sv[1]), floor(sv[2])) else "",
      own_txt = if (length(so) == 2 && !anyNA(so)) sprintf("%.0f/%.0f", floor(so[1]), floor(so[2])) else "",
      y0 = min(pdz$y[match(l, pdz$label)]), y1 = max(pdz$y[match(l, pdz$label)]),
      xe = max(c(pdz$x[match(l, pdz$label)], pdz$x1[match(l, pdz$label)]), na.rm = TRUE),
      single = length(l) == 1,
      text = paste0(pref, base_txt, suf),   # SH-aLRT/UFBoot of the attachment node appended below
      conc = conc, is_hyd = is_hyd,
      txt_col = case_when(is_hyd ~ STATE_COL[["Hydrolytic"]], conc ~ "grey10", TRUE ~ "grey42"),
      txt_face = ifelse(is_hyd | conc | ev$tier[k] == "Tier1_recent", "bold", "plain")
    )
  }))

  XR <- X1 * 1.03; XL <- XR + X1 * 0.04
  tri <- tri %>% mutate(text = ifelse(sup_txt == "", text,
                                      ifelse(tier == "Deep_clade" & own_txt != "",
                                             paste0(text, "\n(clade ", own_txt, "; attachment ", sup_txt, ")"),
                                             paste0(text, "  (", sup_txt, ")"))))
  al <- tri %>% mutate(ym = (y0 + y1) / 2, yl = ym) %>% arrange(ym)
  min_gap <- max(1.3, (max(pdz$y) - min(pdz$y)) / max(10, nrow(al) + 3))
  if (nrow(al) > 1) for (k in 2:nrow(al)) al$yl[k] <- max(al$yl[k], al$yl[k - 1] + min_gap)
  lbl_sz <- ifelse(fam == "PF00144", 1.82, 1.95)

  p <- ggplot() +
    geom_segment(data = hseg, aes(x = px, xend = x, y = y, yend = y, colour = astate, linewidth = lineage,
                                  linetype = sure)) +
    geom_segment(data = vseg, aes(x = x, xend = x, y = y0, yend = y1, colour = astate, linewidth = lineage,
                                  linetype = sure)) +
    scale_colour_manual(values = PAINT_COL, guide = "none") +
    scale_linewidth_manual(values = c("Viral" = 0.62, "Bacterial" = 0.25), guide = "none") +
    scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "22"), guide = "none") +
    geom_polygon(data = wpoly, aes(x, y, group = id, fill = astate), colour = NA, alpha = 0.6) +
    scale_fill_manual(values = PAINT_COL, guide = "none") + new_scale_fill() +
    # Three distinct evidence-tier markers at the attachment branch
    geom_point(data = tri %>% filter(tier == "Tier2_recent", rob), aes(x, y), shape = 17, size = 1.5, colour = "black") +
    geom_point(data = tri %>% filter(tier == "Tier2_recent", !rob), aes(x, y), shape = 24, size = 1.4, stroke = 0.35,
               colour = "black", fill = "white") +
    geom_point(data = tri %>% filter(tier == "Deep_clade", rob), aes(x, y), shape = 15, size = 1.45, colour = "black") +
    geom_point(data = tri %>% filter(tier == "Deep_clade", !rob), aes(x, y), shape = 22, size = 1.35, stroke = 0.35,
               colour = "black", fill = "white") +
    geom_point(data = tri %>% filter(tier == "Tier1_recent"), aes(x, y), shape = 23, size = 2.0, stroke = 0.45,
               colour = "black", fill = "#F9A825") +
    # Leaders & brackets
    geom_segment(data = al %>% filter(single), aes(x = xe + X1 * 0.01, xend = XR, y = ym, yend = ym), linewidth = 0.2,
                 colour = "grey55", linetype = "11") +
    geom_segment(data = al %>% filter(!single), aes(x = XR, xend = XR, y = y0 - 0.3, yend = y1 + 0.3), linewidth = 0.35,
                 colour = "grey30") +
    geom_segment(data = al, aes(x = XR, xend = XL - X1 * 0.005, y = ym, yend = yl), linewidth = 0.16,
                 colour = "grey55") +
    geom_text(data = al, aes(x = XL, y = yl, label = text), hjust = 0, size = lbl_sz, lineheight = 0.9,
              colour = al$txt_col, fontface = al$txt_face) +
    scale_x_continuous(limits = c(-X1 * 0.02, XL + X1 * 1.30), expand = expansion(0, 0)) +
    scale_y_continuous(limits = c(min(pdz$y, al$yl) - 0.8, max(pdz$y, al$yl) + 0.8), expand = expansion(add = 0.4)) +
    coord_cartesian(clip = "off") + theme_void()

  n_deep <- sum(ev$tier == "Deep_clade")
  sbt <- sprintf("%d Tier-1 & %d Tier-2 B\u2192V HGT%s", sum(ev$tier == "Tier1_recent"), sum(ev$tier == "Tier2_recent"),
                 if (n_deep > 0) sprintf(" | %d exploratory deep %s", n_deep, ifelse(n_deep == 1, "clade", "clades")) else "")



  ttl <- if (fam == "PF00144") "Bacteria-to-virus HGT & deep viral clades" else NULL
  p + labs(title = ttl, subtitle = sbt) +
    theme(plot.title = element_text(size = 7.4, face = "bold", hjust = 0, margin = margin(l = 4)),
          plot.subtitle = element_text(size = 5.7, hjust = 0, colour = "grey30",
                                       margin = margin(t = ifelse(fam == "PF00144", 0, 2), l = 4, b = 2)),
          plot.margin = margin(2, 4, 1, 2))
}

trees <- lapply(names(FAM_TITLE), tree_panel)
hgts <- lapply(names(FAM_TITLE), hgt_panel)

# ---- Shared key --------------------------------------------------------------------------------------------
# gain dots are coloured by the class gained; the key shows the classes that occur in the trees
GAIN_SHORT <- c("Hydrolytic" = "\u03b2-lactamase", "Virion_fusion" = "tail-protein", "Surface_lysis_fusion" = "SLH/lysin",
                "Complete_PBP" = "multidomain PBP")
GAIN_SHOWN <- intersect(GAIN_STATES, unique(unlist(lapply(FD, function(f) f$gains$to))))
kswatch <- function(labs, cols, x0, y0, ncol, dx, dy = 0.43) {
  i <- seq_along(labs) - 1
  tibble(lab = labs, col = cols, x = x0 + (i %% ncol) * dx, y = y0 - (i %/% ncol) * dy)
}
arch_lab <- STATE_LAB
# two columns; the long envelope-binding label sits in the right column, next to the habitat block
ARCH_ORD <- c("Hydrolytic", "Virion_fusion", "Complete_PBP", "Surface_lysis_fusion", "Other", "SBL_only")
k1 <- kswatch(unname(arch_lab[ARCH_ORD]), unname(STATE_COL[ARCH_ORD]), 0.12, 3.28, 2, 2.90, 0.46)
hab_lab <- sub("Other environmental", "Other env.", sub("Other host-associated", "Other host-assoc.", names(HABG_COL)))
k2 <- kswatch(hab_lab, unname(HABG_COL), 5.95, 3.28, 2, 1.95, 0.43)
vt_lab <- sub("Caudoviricetes, free genome", "Caudoviricetes, free", names(VT_COL))
k3 <- kswatch(vt_lab, unname(VT_COL), 9.67, 3.28, 1, 2.5, 0.43)
ksw <- bind_rows(k1 %>% filter(!lab %in% arch_lab[c("SBL_only", "Other")]), k2, k3)
sbl_row <- k1 %>% filter(lab == arch_lab[["SBL_only"]])
# white in the ring, dark grey on the painted subtree branches (a white line would not show): split, outlined swatch
oth_row <- k1 %>% filter(lab == arch_lab[["Other"]])

khead <- tibble(lab = c("Architecture", "Habitat", "Virus type", "Branches & support", "HGT & clade tiers"),
                x = c(0.0, 5.83, 9.55, 13.05, 17.60), y = rep(3.72, 5))
pKey <- ggplot() +
  geom_text(data = khead, aes(x, y, label = lab), hjust = 0, size = 1.9, fontface = "bold") +
  geom_tile(data = ksw, aes(x, y, fill = I(col)), width = 0.18, height = 0.25) +
  geom_tile(aes(x = sbl_row$x - 0.045, y = sbl_row$y), fill = STATE_COL[["SBL_only"]], width = 0.09, height = 0.25) +
  geom_tile(aes(x = sbl_row$x + 0.045, y = sbl_row$y), fill = PAINT_COL[["SBL_only"]], width = 0.09, height = 0.25) +
  geom_tile(aes(x = oth_row$x - 0.045, y = oth_row$y), fill = STATE_COL[["Other"]], width = 0.09, height = 0.25) +
  geom_tile(aes(x = oth_row$x + 0.045, y = oth_row$y), fill = PAINT_COL[["Other"]], width = 0.09, height = 0.25) +
  annotate("tile", x = oth_row$x, y = oth_row$y, width = 0.18, height = 0.25, fill = NA, colour = "grey55", linewidth = 0.2) +
  geom_text(data = bind_rows(ksw, sbl_row, oth_row), aes(x + 0.18, y, label = lab), hjust = 0, size = 1.65) +
  annotate("polygon", x = c(0.03, 0.21, 0.21), y = c(1.90, 1.79, 2.01), fill = "#DCDCDC", colour = "#B8B8B8", linewidth = 0.2) +
  annotate("text", x = 0.30, y = 1.90, label = "Collapsed bacterial", hjust = 0, size = 1.65) +
  # Column 4: Branches & support (charcoal solid vs dashed for ASR P >= 0.8 vs < 0.8)
  annotate("segment", x = 13.08, xend = 13.38, y = 3.28, yend = 3.28, colour = BR_COL[["Viral"]], linewidth = 0.78) +
  annotate("text", x = 13.48, y = 3.28, label = "Viral clade", hjust = 0, size = 1.65) +
  annotate("segment", x = 15.05, xend = 15.35, y = 3.28, yend = 3.28, colour = BR_COL[["Bacterial"]], linewidth = 0.42) +
  annotate("text", x = 15.45, y = 3.28, label = "Bacterial", hjust = 0, size = 1.65) +
  annotate("point", x = 13.14 + 0.24 * (seq_along(GAIN_SHOWN) - 1), y = 2.82, shape = 21, size = 1.65, stroke = 0.32, colour = "white",
           fill = unname(STATE_COL[GAIN_SHOWN])) +
  annotate("text", x = 13.14 + 0.24 * length(GAIN_SHOWN), y = 2.82, hjust = 0, size = 1.65,
           label = paste0("Viral-branch gain: ", paste(GAIN_SHORT[GAIN_SHOWN], collapse = ", "))) +
  annotate("segment", x = 13.08, xend = 13.52, y = 2.36, yend = 2.36, colour = "#3A3A3A", linewidth = 0.75) +
  annotate("text", x = 13.60, y = 2.36, hjust = 0, size = 1.65, label = "ASR P \u2265 0.8") +
  annotate("segment", x = 15.10, xend = 15.60, y = 2.36, yend = 2.36, colour = "#3A3A3A", linewidth = 0.75, linetype = "32") +
  annotate("text", x = 15.68, y = 2.36, hjust = 0, size = 1.65, label = "P < 0.8") +
  # Column 5: HGT & clade tiers (one symbol/pair per row)
  annotate("point", x = 17.75, y = 3.28, shape = 23, size = 1.75, stroke = 0.4, fill = "#F9A825", colour = "black") +
  annotate("text", x = 18.02, y = 3.28, hjust = 0, size = 1.65, label = "Tier-1 HGT (\u2605 AU p < 0.05)") +
  annotate("point", x = 17.70, y = 2.82, shape = 17, size = 1.4, colour = "black") +
  { if (ALL_EVENTS) annotate("point", x = 17.98, y = 2.82, shape = 24, size = 1.3, stroke = 0.35, fill = "white", colour = "black") } +
  annotate("text", x = ifelse(ALL_EVENTS, 18.22, 18.02), y = 2.82, hjust = 0, size = 1.65,
           label = ifelse(ALL_EVENTS, "Tier-2 HGT (filled: SH \u2265 80 & UF \u2265 95)", "Tier-2 HGT (SH \u2265 80 & UF \u2265 95)")) +
  annotate("point", x = 17.70, y = 2.36, shape = 15, size = 1.35, colour = "black") +
  { if (ALL_EVENTS) annotate("point", x = 17.98, y = 2.36, shape = 22, size = 1.3, stroke = 0.35, fill = "white", colour = "black") } +
  annotate("text", x = ifelse(ALL_EVENTS, 18.22, 18.02), y = 2.36, hjust = 0, size = 1.65,
           label = "Exploratory deep clade; \u2021 = seen at C60") +
  annotate("text", x = 17.60, y = 1.88, label = sprintf("[1]\u2013[%d]", length(ANCHOR_LIVE)), hjust = 0, size = 1.65, fontface = "bold", colour = "#1F3B5C") +
  annotate("text", x = 18.45, y = 1.88, hjust = 0, size = 1.65, label = "Tree \u2194 subtree link") +
  # Outermost functional-group arcs (from the v2 anchor trees)
  annotate("path", x = seq(13.08, 13.36, length.out = 20), y = 1.86 + 0.07 * cos(seq(-1.3, 1.3, length.out = 20)),
           colour = FG_COL_SUP, linewidth = 0.5) +
  annotate("path", x = seq(13.42, 13.70, length.out = 20), y = 1.86 + 0.07 * cos(seq(-1.3, 1.3, length.out = 20)),
           colour = FG_COL_WEAK, linewidth = 0.35) +
  annotate("text", x = 13.78, y = 1.88, hjust = 0, size = 1.65, fontface = "italic", colour = FG_COL,
           label = "Anchor group (UFBoot \u2265 95 / lower)") +
  annotate("text", x = 17.60, y = 1.42, hjust = 0, size = 1.65, label = "(SH-aLRT/UFBoot) of attachment node") +
  coord_cartesian(xlim = c(-0.1, 22.3), ylim = c(1.30, 3.92), clip = "off", expand = FALSE) + theme_void() +
  theme(plot.margin = margin(2, 4, 2, 6))

# ---- Panel D: ASR gains and losses per architecture class, neighbour genes, inferred origin -----------------
# Gains = mapped transitions into a state, losses = transitions out of it (primary run, mean over the 200 stochastic
# maps, <family>_transitions.tsv); dark part = on branches inside all-viral clades. Bar length is proportional to the
# square root of the count (counts span 0.4-109), the number gives the mean. Active-site motifs are in Fig. 3E.
EV_STATE <- c("Hydrolytic SBL" = "Hydrolytic", "Virion fusion" = "Virion_fusion",
              "Envelope-binding / lytic fusion" = "Surface_lysis_fusion", "Complete PBP" = "Complete_PBP",
              "SBL domain only" = "SBL_only")
ALL_ROWS <- c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion", "Complete_PBP", "SBL_only")
NC <- length(ALL_ROWS)
ev <- read_tsv(file.path(ECO, "Architecture_Class_Evidence_Matrix_2026.tsv"), show_col_types = FALSE) %>%
  mutate(state = EV_STATE[class5])
stopifnot(!anyNA(ev$state), nrow(ev) == NC)
ev_d <- ev %>% mutate(y = NC + 1 - match(state, ALL_ROWS))
star <- function(q) case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "")

trans <- bind_rows(lapply(names(FAM_TITLE), function(fam)
  read_tsv(file.path(ASR, paste0(fam, "_transitions.tsv")), show_col_types = FALSE) %>%
    filter(run == "primary") %>% mutate(family = fam)))
gl <- bind_rows(
  trans %>% group_by(family, state = to) %>% summarise(tot = sum(mean), vir = sum(mean_within_viral_clades), .groups = "drop") %>%
    mutate(dir = "gain"),
  trans %>% group_by(family, state = from) %>% summarise(tot = sum(mean), vir = sum(mean_within_viral_clades), .groups = "drop") %>%
    mutate(dir = "loss")) %>%
  filter(state %in% ALL_ROWS) %>%
  complete(family = names(FAM_TITLE), state = ALL_ROWS, dir = c("gain", "loss"), fill = list(tot = 0, vir = 0))
FX <- c("PF00144" = 6.30, "PF00905" = 7.75, "PF13354" = 9.20); HW <- 0.62
# The SBL-only row carries no bars: its changes are the counterpart of the fused-state bars (PF00905) or exchanges
# with the "Other fusion" state, which has no row in this panel (PF00144, PF13354); a note in the row says so.
gl <- gl %>% filter(state != "SBL_only")
VMAX <- max(gl$tot); blen <- function(v) HW * sqrt(pmax(v, 0) / VMAX)
ccol <- c(STATE_COL); ccol[["SBL_only"]] <- PAINT_COL[["SBL_only"]]
# total and viral part are both drawn on the square-root scale, so dark segments compare between bars
gl <- gl %>% mutate(y = NC + 1 - match(state, ALL_ROWS), x0 = FX[family], sg = ifelse(dir == "gain", 1, -1),
                    L = blen(tot), Lv = blen(pmin(vir, tot)), col = ccol[state])
bars_all <- gl %>% filter(tot >= 0.05) %>% transmute(xmin = pmin(x0, x0 + sg * L), xmax = pmax(x0, x0 + sg * L), y, col)
bars_vir <- gl %>% filter(vir >= 0.05) %>% transmute(xmin = pmin(x0, x0 + sg * Lv), xmax = pmax(x0, x0 + sg * Lv), y, col)
bar_txt <- gl %>% filter(tot >= 0.05) %>%
  mutate(lab = ifelse(tot >= 9.95, sprintf("%.0f", tot), sprintf("%.1f", tot)),
         x = x0 + sg * (L + 0.04), hj = ifelse(dir == "gain", 0, 1))
no_state <- gl %>% group_by(family, state, y, x0) %>% summarise(t = sum(tot), .groups = "drop") %>% filter(t < 0.05)

arrow <- function(v, rest, q) ifelse(q < 0.05, ifelse(v > rest, "↑", "↓"), "")
CXN <- c(10.62, 11.62); CWN <- 0.92
cells <- bind_rows(
  ev_d %>% transmute(y, k = 1, val = pct_virion_structure_neighbour,
                     lab = sprintf("%.0f%%%s%s", val, arrow(val, pct_virion_structure_neighbour_rest, BH_q_virion_structure_neighbour),
                                   star(BH_q_virion_structure_neighbour))),
  ev_d %>% transmute(y, k = 2, val = pct_lysis_neighbour,
                     lab = sprintf("%.0f%%%s%s", val, arrow(val, pct_lysis_neighbour_rest, BH_q_lysis_neighbour),
                                   star(BH_q_lysis_neighbour)))
) %>% mutate(x = CXN[k], txt = ifelse(!is.na(val) & val > 60, "white", "grey10"))
ORIGIN <- c("Hydrolytic" = "Host-acquired intact",
            "Virion_fusion" = "Virus-only post-capture fusion",
            "Surface_lysis_fusion" = "Independent B & V fusions",
            "Complete_PBP" = "Intact capture; module loss in B & V",
            "SBL_only" = "Mostly ancestral stand-alone (unresolved)")
PATHS <- tibble(lab = c("Path A:\nHitchhiking", "Path B1:\nCo-option", "Path B2:\nPBP capture", "Single-domain"),
                y1 = c(5, 3, 2, 1), y2 = c(5, 4, 2, 1))
ctx_n <- read_tsv(file.path(ECO, "Architecture_Class_Genomic_Context_2026.tsv"), show_col_types = FALSE) %>%
  filter(unit == "nr85_rep", family == "All_main", context == "virion_structure") %>%
  transmute(state = EV_STATE[class5], n = n_with_context) %>% filter(!is.na(state)) %>%
  mutate(y = NC + 1 - match(state, ALL_ROWS))
stopifnot(nrow(ctx_n) == NC)
NX <- CXN[2] + CWN / 2 + 0.07
OX <- CXN[2] + CWN / 2 + 0.62
ROW_NAME <- STATE_LAB[ALL_ROWS]
row_lab <- ev_d %>% transmute(y, fill = ccol[state], lab = sprintf("%s (%s)", ROW_NAME[state], comma(n_viral_sequences)))
fam_head <- tibble(x = FX, lab = names(FX))

pD <- ggplot() +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2.5, ymax = 4.5, fill = "grey96") +
  geom_segment(data = PATHS, aes(x = 1.4, xend = 1.4, y = y1 - 0.36, yend = y2 + 0.36), linewidth = 0.5, colour = "grey30") +
  geom_text(data = PATHS, aes(x = 1.25, y = (y1 + y2) / 2, label = lab), hjust = 1, size = 1.95, lineheight = 0.85,
            fontface = "bold", colour = "grey20") +
  geom_point(data = row_lab, aes(x = 1.62, y = y), shape = 22, size = 2.6, stroke = 0.3, fill = row_lab$fill, colour = "grey30") +
  geom_text(data = row_lab, aes(x = 1.85, y = y, label = lab), hjust = 0, size = 1.98) +
  # ASR gains (right) and losses (left) per family
  geom_segment(data = fam_head, aes(x = x, xend = x, y = 1.55, yend = NC + 0.45), linewidth = 0.25, colour = "grey55") +
  geom_rect(data = bars_all, aes(xmin = xmin, xmax = xmax, ymin = y - 0.27, ymax = y + 0.27), fill = alpha(bars_all$col, 0.35)) +
  geom_rect(data = bars_vir, aes(xmin = xmin, xmax = xmax, ymin = y - 0.27, ymax = y + 0.27), fill = bars_vir$col) +
  geom_text(data = bar_txt, aes(x, y, label = lab, hjust = hj), size = 1.6, colour = "grey15") +
  geom_text(data = no_state, aes(x0, y, label = "\u2013"), size = 1.8, colour = "grey60") +
  geom_text(data = fam_head, aes(x, NC + 0.62, label = lab), size = 1.8, vjust = 0, colour = "grey15") +
  annotate("text", x = FX - 0.05, y = NC + 0.62, label = "\u2190 loss", size = 1.5, hjust = 1, vjust = 1.3, colour = "grey45") +
  annotate("text", x = FX + 0.05, y = NC + 0.62, label = "gain \u2192", size = 1.5, hjust = 0, vjust = 1.3, colour = "grey45") +
  annotate("text", x = mean(FX), y = 1, label = "not shown: counterpart of the bars above or exchange with other fusions",
           size = 1.5, fontface = "italic", colour = "grey45") +
  geom_text(data = ctx_n, aes(x = NX, y = y, label = n), hjust = 0, size = 1.5, colour = "grey35") +
  annotate("text", x = NX, y = NC + 0.58, label = "n", hjust = 0, vjust = 0, size = 1.6, fontface = "italic", colour = "grey35") +
  annotate("segment", x = FX[[1]] - HW, xend = FX[[3]] + HW, y = NC + 1.24, yend = NC + 1.24, linewidth = 0.35) +
  annotate("text", x = mean(FX), y = NC + 1.32, label = "ASR transitions (mean of 200 maps)", size = 1.9,
           fontface = "bold", vjust = 0) +
  # neighbour genes
  geom_rect(data = cells, aes(xmin = x - CWN / 2, xmax = x + CWN / 2, ymin = y - 0.40, ymax = y + 0.40, fill = val),
            colour = "white", linewidth = 0.45) +
  geom_text(data = cells, aes(x, y, label = lab), colour = cells$txt, size = 1.85) +
  annotate("text", x = CXN, y = NC + 0.58, label = c("Virion\ngene", "Lysis\ngene"), size = 1.75, lineheight = 0.85,
           vjust = 0, colour = "grey15") +
  annotate("segment", x = CXN[1] - CWN / 2 + 0.03, xend = CXN[2] + CWN / 2 - 0.03, y = NC + 1.24, yend = NC + 1.24, linewidth = 0.35) +
  annotate("text", x = mean(CXN), y = NC + 1.32, label = "Neighbours", size = 1.9, fontface = "bold", vjust = 0) +
  annotate("text", x = OX, y = NC + 1.32, label = "Inferred origin", hjust = 0, vjust = 0, size = 1.9, fontface = "bold") +
  geom_text(data = ev_d, aes(x = OX, y = y, label = ORIGIN[state]), hjust = 0, size = 1.82, colour = "grey15") +
  scale_fill_gradient(low = "#F3F5F9", high = "#3E5C8A", limits = c(0, 100), oob = squish, na.value = "grey93", guide = "none") +
  # key
  annotate("rect", xmin = FX[[1]] - HW, xmax = FX[[1]] - HW + 0.22, ymin = -0.17, ymax = 0.05, fill = STATE_COL[["Virion_fusion"]]) +
  annotate("rect", xmin = FX[[1]] - HW + 0.22, xmax = FX[[1]] - HW + 0.44, ymin = -0.17, ymax = 0.05,
           fill = alpha(STATE_COL[["Virion_fusion"]], 0.35)) +
  annotate("text", x = FX[[1]] - HW + 0.52, y = -0.06, hjust = 0, size = 1.58, colour = "grey25",
           label = "inside all-viral clades / all branches (sqrt scale)\nloss = any change out of the state", lineheight = 0.9) +
  geom_rect(data = tibble(x = CXN[1] - 0.45 + seq(0, 1.9, length.out = 21), v = seq(0, 100, 5)),
            aes(xmin = x - 0.05, xmax = x + 0.05, ymin = -0.15, ymax = 0.08, fill = v), colour = NA) +
  annotate("text", x = CXN[1] - 0.45 + c(0, 1.9), y = -0.22, label = c("0%", "100%"), size = 1.65, vjust = 1) +
  annotate("text", x = OX, y = -0.04, hjust = 0, vjust = 0.5, size = 1.58, colour = "grey25",
           label = "Viral nr85 reps; neighbours \u00b15 ORFs\n(↑/↓ vs other viral classes; * q < 0.05, *** q < 0.001)", lineheight = 0.9) +
  coord_cartesian(xlim = c(0, OX + 3.45), ylim = c(-0.55, NC + 1.65), clip = "off", expand = FALSE) +
  theme_void(base_size = 8.5) +
  theme(plot.tag = element_text(size = 12, face = "bold"), plot.margin = margin(2, 4, 2, 2))

# ---- Assemble Main Figure 2 (A-C + shared key + D) ---------------------------------------------------------
save_fig <- function(fig, stem, h) {
  tmp <- tempfile()
  ggsave(paste0(tmp, ".pdf"), fig, width = 183, height = h, units = "mm", device = cairo_pdf, family = "Arial")
  ggsave(paste0(tmp, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300,
         device = grDevices::tiff, compression = "lzw", family = "Arial")
  for (ext in c(".pdf", ".tiff")) {
    src <- paste0(tmp, ext); dst <- paste0(stem, ext)
    stopifnot(file.exists(src), file.copy(src, dst, overwrite = TRUE))
    unlink(src)
  }
  cat("Written:", stem, "{.pdf,.tiff}\n")
}
tag_in <- theme(plot.tag.position = c(0.008, 0.995))
rows <- lapply(1:3, function(i)
  wrap_elements(full = (trees[[i]] | hgts[[i]]) + plot_layout(widths = c(1, 1.32)) &
                  theme(plot.tag = element_blank())) + labs(tag = LETTERS[i]) + tag_in +
    theme(plot.tag = element_text(size = 12, face = "bold")))
fig2 <- wrap_plots(
  c(rows, list(wrap_elements(full = pKey), wrap_elements(full = pD + labs(tag = "D") + tag_in))),
  ncol = 1, heights = c(1.00, 0.93, 0.93, 0.26, 0.66)
)
if (ALL_EVENTS) {
  save_fig(fig2, file.path(BASE, "figures", "supplementary_2026", "FigS_Fig2_All_HGT_Events"), 228)
} else {
  save_fig(fig2, file.path(OUT, "Fig2_Architecture_Evolution"), 228)
}
