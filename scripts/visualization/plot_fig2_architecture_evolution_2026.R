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
#        Viral SBL-only tips encoded by partial ORFs (gene runs off the contig, so a
#        fusion partner may be missing) are blank in the architecture ring: the ASR
#        treats them as missing data (asr_exclude in <family>_tip_states.tsv). Tips failing the
#        viral-evidence QC (qc_exclude, also asr_exclude) are blank in the same way.
#        Outer event markers distinguish evidence tiers:
#          - Amber diamond: Tier-1 recent B->V HGT (star in label if AU-rejected)
#          - Triangle:      Tier-2 recent B->V HGT (filled if SH-aLRT>=80 & UFBoot>=95)
#          - Square:        Exploratory deep viral clade (double-dagger if C60-replicated)
#        Right: pruned B->V HGT & deep-clade subtree with CARD/SARG bacterial
#        lineages resolved to class/phylum, clinical ARG enzyme tags ([OXA-48],
#        [BlaZ], [AER], [MUN], [Bc]), and numbered anchors [1]-[8] linking the
#        circular trees to the pruned subtrees.
#        Gain markers: fused-state gains on all-viral branches (P > 0.25 in the primary and the
#        sensitivity maps). When every virion-fusion gain of a family lies in one maximal all-viral
#        clade (PF00144: node n3035, found from the data as the maximal all-viral clade above the
#        MRCA of the gain branches), the clade gets an arc bracket outside the rings and the callout
#        reads "1 lineage, n transitions": gains are counted per all-viral lineage, not as
#        independent captures.
#   D    Evidence matrix of the five main-text classes on three parallel fates (no umbrella path):
#          Path A   Hitchhiking       hydrolytic SBL, acquired intact, no gain inside viral clades
#          Path B1  Virion co-option  virion fusion, gained inside all-viral clades; envelope-binding /
#                                     lytic fusion also B1 but of mixed origin (fused in bacteria too)
#          Path B2  PBP capture       complete PBP, captured intact (24 all-viral clades with a
#                                     Complete_PBP stem), modules lost inside viral clades
#          Unresolved                 SBL domain only, split into PF00144 domain-only, PF00905
#                                     pseudo-PBP / domain-only and PF13354 single-domain (sequence
#                                     count and active-site motifs only; one pooled ASR state)
#        Paths come from the path column of Architecture_Class_Evidence_Matrix_2026.tsv
#        (validate_architecture_classes_2026.py). Neighbour-gene cells compare each class with the
#        other viral SBL classes pooled (rest), not with bacteria. Active site: SxxK, motif 2 and KTG.
#        Motif 2 is the share with the family's canonical form (SxN PF13354 / PF00905, YxN PF00144,
#        SxV class D), with the non-canonical share as an orange bar (Architecture_Class_Motif2_
#        PerProtein_2026.tsv, architecture_motif2_states_2026.py). KTG is computed for PF00905 /
#        PF13354 only; the PF00144 bacterial relatives rarely carry a canonical KTG (share computed
#        from Architecture_Class_Motif_Retention_2026.tsv).
#
# Output: figures/main_2026/Fig2_Architecture_Evolution.{pdf,png,tiff}
# Usage:  Rscript scripts/visualization/plot_fig2_architecture_evolution_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ape); library(ggtree); library(ggnewscale); library(ggplot2); library(dplyr); library(readr)
  library(patchwork); library(scales)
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
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(script_dir, "sbl_palette_2026.R"))
GAIN_STATES <- c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion", "Complete_PBP")
GAIN_LAB <- c("Hydrolytic" = "Hydrolytic SBL", "Virion_fusion" = "Virion fusion",
              "Surface_lysis_fusion" = "Envelope-binding /\nlytic fusion", "Complete_PBP" = "Complete PBP")
FAM_TITLE <- c("PF00144" = "PF00144 (β-lactamase)", "PF00905" = "PF00905 (Transpeptidase)",
               "PF13354" = "PF13354 (β-lactamase2)")
PAINT_COL <- c(STATE_COL[c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion", "Complete_PBP")],
               "Other" = "#6B6B6B", "SBL_only" = "#7B8D9E", "background" = "#DCDCDC", "Partial_ORF" = "#C4C4C4")
STATE_COL <- c(STATE_COL, "Partial_ORF" = "#FFFFFF")  # architecture unknown: partial ORF, missing data in the ASR
POST_SURE <- 0.8
node_robust <- function(lab) {
  v <- suppressWarnings(as.numeric(strsplit(lab, "/")[[1]]))
  length(v) == 2 && !anyNA(v) && v[1] >= 80 && v[2] >= 95
}
CAP_Q <- 0.985
GAIN_P <- 0.25
MIN_COLLAPSE <- 2
SUP_SH <- 80; SUP_MIN_TIPS <- 5
SUP_SIZE <- c("80-94" = 0.2, "95-99" = 0.42, "100" = 0.7)
GAP <- 14 * pi / 180
GROUP_RAD <- 0.12
LABEL_SEP <- 0.42
SIS_MAX <- 20
HGT_CLASSES <- c("Tier1_HGT", "Tier2_Supported_HGT")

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
  "P-PF00144-VC031" = "1",
  "HGT134" = "2",
  "HGT187" = "3",
  "HGT212" = "4",
  "HGT012" = "5",
  "HGT007" = "6",
  "P-PF13354-VC003" = "7",
  "HGT054" = "8"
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
    mutate(anchor = ifelse(id %in% names(ANCHOR_MAP), unname(ANCHOR_MAP[id]), ""))
}

load_family <- function(fam) {
  tips <- read_tsv(file.path(ASR, paste0(fam, "_tip_states.tsv")), show_col_types = FALSE) %>%
    mutate(state = ifelse(as.character(asr_exclude) %in% c("TRUE", "True"), "Partial_ORF", state))
  tr <- reorder(read.tree(file.path(ASR, paste0(fam, "_asr_tree.nwk"))), "cladewise")
  nT <- Ntip(tr); nN <- nT + tr$Nnode
  parts <- prop.part(tr)
  pr <- read.tree(file.path(TREES, paste0(fam, ".primary.rooted.treefile")))
  ckey <- function(pp) vapply(pp, function(s) paste(sort(attr(pp, "labels")[s]), collapse = "\t"), character(1))
  sup <- c(rep(NA, nT), setNames(pr$node.label, ckey(prop.part(pr)))[ckey(parts)])
  sens <- read_tsv(file.path(ASR, paste0(fam, "_branch_changes_sensitivity.tsv")), show_col_types = FALSE) %>%
    filter(to %in% GAIN_STATES, prob > GAIN_P) %>% select(child, to, prob_sens = prob)
  gains <- read_tsv(file.path(ASR, paste0(fam, "_branch_changes.tsv")), show_col_types = FALSE) %>%
    filter(to %in% GAIN_STATES, prob > GAIN_P, child_all_viral %in% c(TRUE, "TRUE")) %>%
    inner_join(sens, by = c("child", "to"))
  list(tips = tips, tr = tr, nT = nT, nN = nN, parts = parts, sup = unname(sup), gains = gains,
       desc = c(as.list(seq_len(nT)), lapply(parts, as.integer)))
}
FD <- setNames(lapply(names(FAM_TITLE), load_family), names(FAM_TITLE))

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

  in_wedge_node <- vapply(mapped, function(m) any(vapply(wedges, function(w) all(desc[[m]] %in% w$tips), TRUE)), TRUE)
  cls <- sup_class(f$sup)
  big <- lengths(ptips[(nTp + 1):nNp]) >= SUP_MIN_TIPS
  sn <- (nTp + seq_along(mapped))[!is.na(cls[mapped]) & !in_wedge_node & big]
  sdf <- bind_rows(
    tibble(X = pol_x(pd$x[sn], pd$th[sn]), Y = pol_y(pd$x[sn], pd$th[sn]), cls = cls[trp_to_tr[sn]]),
    bind_rows(lapply(seq_along(wedges), function(i) {
      if (is.na(cls[wedges[[i]]$node]) || wedges[[i]]$n < SUP_MIN_TIPS) return(NULL)
      tibble(X = pol_x(wedges[[i]]$x0, ang(wapex[i])), Y = pol_y(wedges[[i]]$x0, ang(wapex[i])),
             cls = cls[wedges[[i]]$node])
    })))

  gains <- f$gains %>% mutate(tr_node = match(child, lab_all), pnode = match(tr_node, trp_to_tr)) %>%
    filter(!is.na(pnode)) %>%
    mutate(r0 = (pd$px[pnode] + pd$x[pnode]) / 2, th = pd$th[pnode], X = pol_x(r0, th), Y = pol_y(r0, th))

  # One all-viral lineage holding every virion-fusion gain (>= 2 gains, e.g. PF00144 node n3035): the maximal
  # all-viral clade above the MRCA of the gain branches, found from the data; drawn as an arc bracket outside the
  # rings and named in the gain callout ("1 lineage, n transitions").
  lin <- NULL
  vg <- f$gains %>% filter(to == "Virion_fusion")
  if (nrow(vg) >= 2) {
    gtips <- unique(unlist(desc[match(vg$child, lab_all)]))
    m <- as.integer(getMRCA(tr, gtips))
    if (all(dom[desc[[m]]] == "Viral")) {
      while (par_node[m] > 0 && all(dom[desc[[par_node[m]]]] == "Viral")) m <- par_node[m]
      ly <- range(pd$y[match(tr$tip.label[desc[[m]]], pd$label)], na.rm = TRUE)
      RB <- RO * 1.012
      lin <- list(node = lab_all[m], n = nrow(vg), a0 = ang(ly[1] - 0.45), a1 = ang(ly[2] + 0.45),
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
    geom_point(data = sdf, aes(X, Y, size = cls), shape = 21, fill = "black", colour = "white", stroke = 0.15) +
    scale_size_manual(values = SUP_SIZE, guide = "none") +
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
    geom_point(data = htri %>% filter(tier == "Tier2_recent", rob), aes(X, Y), shape = 17, size = 1.15, colour = "black") +
    geom_point(data = htri %>% filter(tier == "Tier2_recent", !rob), aes(X, Y), shape = 24, size = 1.05, stroke = 0.3,
               colour = "black", fill = "white") +
    geom_point(data = htri %>% filter(tier == "Deep_clade", rob), aes(X, Y), shape = 15, size = 1.1, colour = "black") +
    geom_point(data = htri %>% filter(tier == "Deep_clade", !rob), aes(X, Y), shape = 22, size = 1.05, stroke = 0.3,
               colour = "black", fill = "white") +
    geom_point(data = htri %>% filter(tier == "Tier1_recent"), aes(X, Y), shape = 23, size = 1.55, stroke = 0.35,
               colour = "black", fill = "#F9A825") +
    new_scale_colour() +
    geom_segment(data = leaders, aes(X, Y, xend = Xend, yend = Yend, colour = to), linewidth = 0.28) +
    geom_text(data = labs_df, aes(lx, ly, label = text, colour = to, hjust = hj, vjust = vj), size = 1.75,
              lineheight = 0.88, fontface = "bold") +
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
  ev$stem <- colnames(pst)[max.col(pst[paste0("n", ev$j), , drop = FALSE], ties.method = "first")]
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
    conc <- (!is.na(h_cls) && !is.na(d_cls) && identical(h_cls, d_cls)) ||
      ((is.na(h_cls) || is.na(d_cls)) && !is.na(h_phy) && !is.na(d_phy) && identical(h_phy, d_phy))
    base_txt <- sprintf("%s \u2192 %s", ifelse(is.na(dlab), "?", dlab), ifelse(is.na(host), "host ?", host))
    pref <- if (ev$anchor[k] != "") paste0("[", ev$anchor[k], "] ") else ""
    suf <- paste0(
      ifelse(ev$au_pass[k], " \u2605", ""),
      ifelse(ev$rep_c60[k], " \u2021", ""),
      ifelse(ev$card_tag[k] != "", paste0(" ", ev$card_tag[k]), "")
    )
    is_hyd <- ev$card_tag[k] != ""
    tibble(
      x = (pdz$px[n0] + pdz$x[n0]) / 2, y = pdz$y[n0],
      rob = node_robust(f$sup[ev$j[k]]), tier = ev$tier[k],
      y0 = min(pdz$y[match(l, pdz$label)]), y1 = max(pdz$y[match(l, pdz$label)]),
      xe = max(c(pdz$x[match(l, pdz$label)], pdz$x1[match(l, pdz$label)]), na.rm = TRUE),
      single = length(l) == 1,
      text = paste0(pref, base_txt, suf),
      conc = conc, is_hyd = is_hyd,
      txt_col = case_when(is_hyd ~ STATE_COL[["Hydrolytic"]], conc ~ "grey10", TRUE ~ "grey42"),
      txt_face = ifelse(is_hyd | conc | ev$tier[k] == "Tier1_recent", "bold", "plain")
    )
  }))

  XR <- X1 * 1.03; XL <- XR + X1 * 0.04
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
    geom_text(data = al, aes(x = XL, y = yl, label = text), hjust = 0, size = lbl_sz,
              colour = al$txt_col, fontface = al$txt_face) +
    scale_x_continuous(limits = c(-X1 * 0.02, XL + X1 * 1.24), expand = expansion(0, 0)) +
    scale_y_continuous(limits = c(min(pdz$y, al$yl) - 0.8, max(pdz$y, al$yl) + 0.8), expand = expansion(add = 0.4)) +
    coord_cartesian(clip = "off") + theme_void()

  n_deep <- sum(ev$tier == "Deep_clade")
  sbt <- sprintf("%d Tier-1 & %d Tier-2 B\u2192V HGT | %d exploratory deep %s",
                 sum(ev$tier == "Tier1_recent"), sum(ev$tier == "Tier2_recent"),
                 n_deep, ifelse(n_deep == 1, "clade", "clades"))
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
kswatch <- function(labs, cols, x0, y0, ncol, dx, dy = 0.43) {
  i <- seq_along(labs) - 1
  tibble(lab = labs, col = cols, x = x0 + (i %% ncol) * dx, y = y0 - (i %/% ncol) * dy)
}
arch_lab <- c("Hydrolytic" = "Hydrolytic SBL", "Virion_fusion" = "Virion fusion",
              "Surface_lysis_fusion" = "Envelope-binding / lytic fusion", "Complete_PBP" = "Complete PBP",
              "Other" = "Other fusion", "SBL_only" = "SBL only (ring / branch)")
# two columns; the long envelope-binding label sits in the right column, next to the habitat block
ARCH_ORD <- c("Hydrolytic", "Virion_fusion", "Complete_PBP", "Surface_lysis_fusion", "Other", "SBL_only")
k1 <- kswatch(unname(arch_lab[ARCH_ORD]), unname(STATE_COL[ARCH_ORD]), 0.12, 3.28, 2, 2.45, 0.46)
hab_lab <- sub("Other environmental", "Other env.", sub("Other host-associated", "Other host-assoc.", names(HABG_COL)))
k2 <- kswatch(hab_lab, unname(HABG_COL), 5.95, 3.28, 2, 1.95, 0.43)
vt_lab <- sub("Caudoviricetes, free genome", "Caudoviricetes, free", names(VT_COL))
k3 <- kswatch(vt_lab, unname(VT_COL), 9.67, 3.28, 1, 2.5, 0.43)
ksw <- bind_rows(k1 %>% filter(lab != "SBL only (ring / branch)"), k2, k3)
sbl_row <- k1 %>% filter(lab == "SBL only (ring / branch)")

khead <- tibble(lab = c("Architecture (ring & subtree)", "Habitat (middle ring)",
                        "Virus type (outer ring)", "Branches & node support", "B\u2192V HGT & clade tiers"),
                x = c(0.0, 5.83, 9.55, 13.05, 17.60), y = rep(3.72, 5))
pKey <- ggplot() +
  geom_text(data = khead, aes(x, y, label = lab), hjust = 0, size = 1.9, fontface = "bold") +
  geom_tile(data = ksw, aes(x, y, fill = I(col)), width = 0.18, height = 0.25) +
  geom_tile(aes(x = sbl_row$x - 0.045, y = sbl_row$y), fill = STATE_COL[["SBL_only"]], width = 0.09, height = 0.25) +
  geom_tile(aes(x = sbl_row$x + 0.045, y = sbl_row$y), fill = PAINT_COL[["SBL_only"]], width = 0.09, height = 0.25) +
  geom_text(data = bind_rows(ksw, sbl_row), aes(x + 0.18, y, label = lab), hjust = 0, size = 1.65) +
  annotate("tile", x = 0.12, y = 1.90, width = 0.18, height = 0.25, fill = "white", colour = "grey55", linewidth = 0.2) +
  annotate("text", x = 0.30, y = 1.90, label = "Partial ORF /\nviral QC (not coded)", hjust = 0, size = 1.65, lineheight = 0.85) +
  annotate("polygon", x = c(2.48, 2.69, 2.69), y = c(1.90, 1.79, 2.01), fill = "#DCDCDC", colour = "#B8B8B8", linewidth = 0.2) +
  annotate("text", x = 2.75, y = 1.90, label = "Collapsed bacterial clade", hjust = 0, size = 1.65) +
  # Column 4: Branches & node support (charcoal solid vs dashed for ASR P >= 0.8 vs < 0.8)
  annotate("segment", x = 13.08, xend = 13.38, y = 3.28, yend = 3.28, colour = BR_COL[["Viral"]], linewidth = 0.78) +
  annotate("text", x = 13.48, y = 3.28, label = "Viral clade", hjust = 0, size = 1.65) +
  annotate("segment", x = 15.05, xend = 15.35, y = 3.28, yend = 3.28, colour = BR_COL[["Bacterial"]], linewidth = 0.42) +
  annotate("text", x = 15.45, y = 3.28, label = "Bacterial", hjust = 0, size = 1.65) +
  annotate("point", x = 13.08 + c(0, 0.23, 0.50), y = 2.82, size = SUP_SIZE, shape = 21, fill = "black", colour = "white", stroke = 0.15) +
  annotate("text", x = 13.78, y = 2.82, hjust = 0, size = 1.65,
           label = sprintf("UFBoot 80\u201394 / 95\u201399 / 100 (SH \u2265 %d%%)", SUP_SH)) +
  annotate("point", x = 13.20, y = 2.36, shape = 21, size = 1.65, stroke = 0.32, colour = "white", fill = STATE_COL[["Virion_fusion"]]) +
  annotate("text", x = 13.48, y = 2.36, hjust = 0, size = 1.65, label = "Gain on viral branch (P = map share)") +
  annotate("segment", x = 13.08, xend = 13.52, y = 1.88, yend = 1.88, colour = "#3A3A3A", linewidth = 0.75) +
  annotate("text", x = 13.60, y = 1.88, hjust = 0, size = 1.65, label = "ASR P \u2265 0.8") +
  annotate("segment", x = 15.10, xend = 15.60, y = 1.88, yend = 1.88, colour = "#3A3A3A", linewidth = 0.75, linetype = "32") +
  annotate("text", x = 15.68, y = 1.88, hjust = 0, size = 1.65, label = "P < 0.8 (subtree)") +
  # Column 5: B->V HGT & clade tiers (one symbol/pair per row)
  annotate("point", x = 17.75, y = 3.28, shape = 23, size = 1.75, stroke = 0.4, fill = "#F9A825", colour = "black") +
  annotate("text", x = 18.02, y = 3.28, hjust = 0, size = 1.65, label = "Tier-1 B\u2192V HGT (\u2605 AU p < 0.01)") +
  annotate("point", x = 17.70, y = 2.82, shape = 17, size = 1.4, colour = "black") +
  annotate("point", x = 17.98, y = 2.82, shape = 24, size = 1.3, stroke = 0.35, fill = "white", colour = "black") +
  annotate("text", x = 18.22, y = 2.82, hjust = 0, size = 1.65, label = "Tier-2 B\u2192V HGT (filled = robust)") +
  annotate("point", x = 17.70, y = 2.36, shape = 15, size = 1.35, colour = "black") +
  annotate("point", x = 17.98, y = 2.36, shape = 22, size = 1.3, stroke = 0.35, fill = "white", colour = "black") +
  annotate("text", x = 18.22, y = 2.36, hjust = 0, size = 1.65, label = "Exploratory deep clade (\u2021 in C60)") +
  annotate("text", x = 17.60, y = 1.88, label = "[1]\u2013[8]", hjust = 0, size = 1.65, fontface = "bold", colour = "#1F3B5C") +
  annotate("text", x = 18.45, y = 1.88, hjust = 0, size = 1.65, label = "Main-tree \u2194 subtree anchor link") +
  coord_cartesian(xlim = c(-0.1, 22.3), ylim = c(1.30, 3.95), clip = "off", expand = FALSE) + theme_void() +
  theme(plot.margin = margin(2, 4, 2, 6))

# ---- Panel D: three fates - Path A (hitchhiking), B1 (virion co-option), B2 (PBP capture) -----------------
# Rows: the four classes on a path and the three Unresolved (SBL domain only) subgroups. Subgroup rows carry the
# sequence count and the active-site motifs only: SBL domain only is one pooled ASR state, so its gains, losses and
# tree tips are not split by family, and no neighbour-gene test is given per subgroup.
EV_STATE <- c("Hydrolytic SBL" = "Hydrolytic", "Virion fusion" = "Virion_fusion",
              "Envelope-binding / lytic fusion" = "Surface_lysis_fusion", "Complete PBP" = "Complete_PBP",
              "SBL domain only" = "SBL_only")
C_ROWS <- c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion", "Complete_PBP")
SUBG <- c("PF00144 domain-only", "PF00905 pseudo-PBP / domain-only", "PF13354 single-domain")
SUBG_LAB <- c("PF00144 domain-only", "PF00905 pseudo-PBP /\ndomain-only", "PF13354 single-domain")
NC <- length(C_ROWS) + length(SUBG)
ev <- read_tsv(file.path(ECO, "Architecture_Class_Evidence_Matrix_2026.tsv"), show_col_types = FALSE) %>%
  mutate(state = EV_STATE[class5])
stopifnot(!anyNA(ev$state), nrow(ev) == 5)
ev_c <- ev %>% filter(state %in% C_ROWS) %>% mutate(y = NC + 1 - match(state, C_ROWS))
# Motif 2 (architecture_motif2_states_2026.py): canonical form by family (SxN PF13354 / PF00905, YxN PF00144; SxV
# for the class D hydrolytic PF00905), read at the HMM core columns of the ASR codon alignments; viral nr85 reps.
# Reps without an aligned motif (not tips of the ASR tree) are left out of the motif 2 denominator.
m2pp <- read_tsv(file.path(ECO, "Architecture_Class_Motif2_PerProtein_2026.tsv"), show_col_types = FALSE)
m2_sum <- function(d) d %>% filter(nr85_rep) %>%
  summarise(n_inf = sum(!motif2_state %in% c("partial", "not_aligned")),
            n_can = sum(canonical), n_na = sum(motif2_state %in% c("partial", "not_aligned")),
            n_missing = sum(motif2_state == "missing"))
m2_c <- m2pp %>% filter(class5 %in% names(EV_STATE)[1:4]) %>% group_by(class5) %>% m2_sum() %>%
  mutate(state = EV_STATE[class5])
m2_s <- m2pp %>% filter(group %in% SUBG) %>% group_by(group) %>% m2_sum()
sub_rows <- m2pp %>% filter(group %in% SUBG) %>% group_by(group, family) %>%
  summarise(n_seq = n(), n_rep = sum(nr85_rep), pct_SxxK = 100 * mean(catalogue_motif1_SxxK[nr85_rep]),
            pct_KTG = 100 * mean(catalogue_motif3_KTG[nr85_rep]), .groups = "drop") %>%
  left_join(m2_s, by = "group") %>%
  mutate(y = NC + 1 - length(C_ROWS) - match(group, SUBG), lab = SUBG_LAB[match(group, SUBG)],
         ktg_ok = family %in% c("PF00905", "PF13354"))
stopifnot(nrow(sub_rows) == 3, sum(sub_rows$n_seq) == ev$n_viral_sequences[ev$state == "SBL_only"],
          sum(sub_rows$n_rep) == ev$n_viral_nr85[ev$state == "SBL_only"])
ev_c <- ev_c %>% left_join(m2_c %>% select(-class5), by = "state")
# SxxK of the class rows recomputed from the per-protein table must equal the evidence matrix
chk <- m2pp %>% filter(nr85_rep, class5 %in% names(EV_STATE)[1:4]) %>% group_by(class5) %>%
  summarise(p = round(100 * mean(catalogue_motif1_SxxK), 1)) %>% mutate(state = EV_STATE[class5])
stopifnot(all.equal(chk$p[match(ev_c$state, chk$state)], ev_c$pct_SxxK_viral))
m2_lab <- function(can, inf) ifelse(inf > 0, sprintf("%.0f%%", 100 * can / inf), "n/a")
star <- function(q) case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "")
CX <- 5.95 + c(0, 1.02, 2.2, 3.47, 4.58, 5.62, 6.80, 8.05, 9.06)
CW <- c(0.94, 0.94, 1.26, 1.13, 0.94, 1.0, 1.16, 0.94, 0.94)
cells <- bind_rows(
  ev_c %>% transmute(y, k = 1, val = NA_real_, lab = sprintf("%.1f", asr_gains)),
  ev_c %>% transmute(y, k = 2, val = 100 * asr_share_gains_within_viral_clades, lab = sprintf("%.0f%%", val)),
  ev_c %>% transmute(y, k = 3, val = NA_real_, lab = sprintf("%.1f (%.1f)", asr_losses, asr_losses_within_viral_clades)),
  ev_c %>% transmute(y, k = 4, val = 100 * tips_viral / (tips_viral + tips_bacterial),
                     lab = sprintf("%s / %s", comma(tips_viral), comma(tips_bacterial))),
  ev_c %>% transmute(y, k = 5, val = pct_SxxK_viral, lab = sprintf("%.0f%%", val)),
  ev_c %>% transmute(y, k = 6, val = 100 * n_can / n_inf, lab = m2_lab(n_can, n_inf)),
  ev_c %>% transmute(y, k = 7, val = pct_KTG_viral, lab = sprintf("%.0f%% (%d)", val, n_KTG_informative_viral)),
  ev_c %>% transmute(y, k = 8, val = pct_virion_structure_neighbour,
                     lab = sprintf("%.0f%%%s", val, star(BH_q_virion_structure_neighbour))),
  ev_c %>% transmute(y, k = 9, val = pct_lysis_neighbour, lab = sprintf("%.0f%%%s", val, star(BH_q_lysis_neighbour))),
  sub_rows %>% transmute(y, k = 5, val = pct_SxxK, lab = sprintf("%.0f%%", val)),
  sub_rows %>% transmute(y, k = 6, val = 100 * n_can / n_inf, lab = m2_lab(n_can, n_inf)),
  sub_rows %>% transmute(y, k = 7, val = ifelse(ktg_ok, pct_KTG, NA_real_),
                         lab = ifelse(ktg_ok, sprintf("%.0f%% (%d)", pct_KTG, n_rep), "n/a"))
) %>%
  mutate(x = CX[k], w = CW[k], txt = ifelse(!is.na(val) & val > 60, "white", "grey10"))
# motif 2: non-canonical (nc) reps as an orange bar along the bottom of the cell (width = nc share of the assessable
# reps) and a second line with their number; reps with no aligned motif (n/a) are named in the footnote
m2_note <- bind_rows(ev_c %>% transmute(y, n_can, n_inf, n_na), sub_rows %>% transmute(y, n_can, n_inf, n_na)) %>%
  filter(n_inf - n_can > 0) %>%
  mutate(lab = sprintf("%d nc", n_inf - n_can), share = (n_inf - n_can) / n_inf,
         txt = ifelse(100 * n_can / n_inf > 60, "white", "grey10"))
N_NA <- sub_rows %>% filter(n_na > 0) %>% arrange(desc(y))
stopifnot(sum(ev_c$n_na) == 0)
cells <- cells %>% mutate(ylab = ifelse(k == 6 & y %in% m2_note$y, y + 0.1, y))
C_HEAD <- tibble(k = 1:9, lab = c("Gains", "Gains inside\nviral clades", "Losses (inside\nviral clades)",
                                  "Viral / bacterial", "SxxK", "Motif 2", "KTG (n)", "Virion-structure\ngene",
                                  "Lysis\ngene")) %>%
  mutate(x = CX[k])
C_GROUP <- tibble(lab = c("Ancestral-state reconstruction", "Tree tips", "Active site", "Neighbours (vs rest)"),
                  x1 = CX[c(1, 4, 5, 8)] - CW[c(1, 4, 5, 8)] / 2, x2 = CX[c(3, 4, 7, 9)] + CW[c(3, 4, 7, 9)] / 2)
ORIGIN <- c("Hydrolytic" = "Acquired intact from host;\nno gain inside viral clades",
            "Virion_fusion" = "Fused after capture; virus-only,\nrarely lost",
            "Surface_lysis_fusion" = "Independent fusions in bacteria\nand viruses",
            "Complete_PBP" = "Captured intact; modules lost\ninside viral clades")
YU <- range(sub_rows$y)
PATHS <- tibble(lab = c("Path A:\nHitchhiking", "Path B1:\nVirion\nco-option", "Path B2:\nPBP capture", "Unresolved:\nSBL domain\nonly"),
                y1 = c(NC, NC - 2, NC - 3, YU[1]), y2 = c(NC, NC - 1, NC - 3, YU[2]))
# KTG note: computed for PF00905 / PF13354 only; PF00144 bacterial relatives (nr85, all classes) rarely carry KTG
mret <- read_tsv(file.path(ECO, "Architecture_Class_Motif_Retention_2026.tsv"), show_col_types = FALSE) %>%
  filter(unit == "nr85_rep", family == "PF00144", domain == "Bacterial")
KTG_B144 <- sum(mret$n * mret$pct_motif3_KTG) / sum(mret$n)
KTG_BREF <- unique(ev$pct_KTG_bacterial_same_families)
stopifnot(length(KTG_BREF) == 1)
OX <- CX[9] + CW[9] / 2 + 0.45
ccol <- c(STATE_COL); ccol[["SBL_only"]] <- "#BDBDBD"
NCOL <- "#B35806"
row_lab <- bind_rows(
  ev_c %>% transmute(y, fill = ccol[state],
                     lab = paste0(sprintf("%s (%s)", STATE_LAB[state], comma(n_viral_sequences)),
                                  ifelse(state == "Surface_lysis_fusion", "\nB1, mixed origin", ""))),
  sub_rows %>% transmute(y, fill = ccol[["SBL_only"]], lab = sprintf("%s (%s)", lab, comma(n_seq)))
)

pD <- ggplot() +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = NC - 2.5, ymax = NC - 0.5, fill = "grey96") +
  geom_segment(data = PATHS, aes(x = 1.4, xend = 1.4, y = y1 - 0.38, yend = y2 + 0.38), linewidth = 0.5, colour = "grey30") +
  geom_text(data = PATHS, aes(x = 1.25, y = (y1 + y2) / 2, label = lab), hjust = 1, size = 1.95, lineheight = 0.85,
            fontface = "bold", colour = "grey20") +
  geom_point(data = row_lab, aes(x = 1.62, y = y), shape = 22, size = 2.6, stroke = 0.3, fill = row_lab$fill, colour = "grey30") +
  geom_text(data = row_lab, aes(x = 1.85, y = y, label = lab), hjust = 0, size = 1.98, lineheight = 0.85) +
  annotate("text", x = (CX[1] - CW[1] / 2 + CX[4] + CW[4] / 2) / 2, y = mean(YU), size = 1.75, colour = "grey40",
           fontface = "italic", lineheight = 0.9,
           label = sprintf(paste0("One pooled ASR state:\n%.1f gains, %.0f%% inside viral clades;\n",
                                  "gains, losses and tips not split by family"),
                           ev$asr_gains[ev$state == "SBL_only"], 100 * ev$asr_share_gains_within_viral_clades[ev$state == "SBL_only"])) +
  # Use geom_rect instead of variable-width geom_tile to avoid pixel-grid cyan/blue border rendering artifacts
  geom_rect(data = cells, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - 0.42, ymax = y + 0.42, fill = val),
            colour = "white", linewidth = 0.45) +
  geom_text(data = cells, aes(x, ylab, label = lab), colour = cells$txt, size = 1.82) +
  geom_rect(data = m2_note, aes(xmin = CX[6] - CW[6] / 2, xmax = CX[6] - CW[6] / 2 + share * CW[6], ymin = y - 0.42,
                                ymax = y - 0.31), fill = NCOL, colour = NA) +
  geom_text(data = m2_note, aes(x = CX[6], y = y - 0.17, label = lab), colour = m2_note$txt, size = 1.5) +
  geom_text(data = C_HEAD, aes(x, NC + 0.62, label = lab), size = 1.72, lineheight = 0.85, vjust = 0, colour = "grey15") +
  geom_segment(data = C_GROUP, aes(x = x1 + 0.03, xend = x2 - 0.03, y = NC + 1.32, yend = NC + 1.32), linewidth = 0.35) +
  geom_text(data = C_GROUP, aes(x = (x1 + x2) / 2, y = NC + 1.4, label = lab), size = 1.9, fontface = "bold", vjust = 0) +
  annotate("text", x = OX, y = NC + 1.4, label = "Inferred origin", hjust = 0, vjust = 0, size = 1.9, fontface = "bold") +
  geom_text(data = ev_c, aes(x = OX, y = y, label = ORIGIN[state]), hjust = 0, size = 1.78, lineheight = 0.85, colour = "grey15") +
  annotate("text", x = OX, y = mean(YU), hjust = 0, size = 1.78, lineheight = 0.85, colour = "grey15",
           label = "Mixed: stand-alone SBLs and\ntrimmed PBPs (partial ORFs\nnot coded)") +
  scale_fill_gradient(low = "#F3F5F9", high = "#3E5C8A", limits = c(0, 100), oob = squish, na.value = "grey93", guide = "none") +
  geom_rect(data = tibble(x = CX[1] - 0.45 + seq(0, 1.9, length.out = 21), v = seq(0, 100, 5)),
            aes(xmin = x - 0.05, xmax = x + 0.05, ymin = 0.0, ymax = 0.2, fill = v), colour = NA) +
  annotate("text", x = CX[1] - 0.45 + c(0, 1.9), y = -0.08, label = c("0%", "100%"), size = 1.65, vjust = 1) +
  annotate("text", x = CX[1] + 1.95, y = 0.42, hjust = 0, vjust = 1, size = 1.65, colour = "grey25", lineheight = 0.9,
           label = sprintf(paste0("Active site & neighbour genes: viral nr85 reps. Motif 2: share with the family's canonical form ",
                                  "(SxN PF13354 / PF00905,\nYxN PF00144, SxV class D OXA); orange bar and nc: non-canonical reps; ",
                                  "%s Unresolved reps (top to bottom) without\nan aligned motif are left out. ",
                                  "KTG for PF00905 / PF13354 only (bacterial homologues %.0f%%); PF00144 bacterial relatives\n",
                                  "lack canonical KTG (%.1f%%). Neighbour genes within 5 ORFs each side; ",
                                  "* q < 0.05, ** < 0.01, *** < 0.001 vs the other viral SBL\nclasses pooled (rest), not bacteria"),
                           paste(N_NA$n_na, collapse = " / "), KTG_BREF, KTG_B144)) +
  coord_cartesian(xlim = c(0, OX + 3.25), ylim = c(-1.0, NC + 1.85), clip = "off", expand = FALSE) +
  theme_void(base_size = 8.5) +
  theme(plot.tag = element_text(size = 12, face = "bold"), plot.margin = margin(2, 4, 2, 2))

# ---- Assemble Main Figure 2 (A-C + shared key + D) ---------------------------------------------------------
save_fig <- function(fig, stem, h) {
  tmp <- tempfile()
  ggsave(paste0(tmp, ".pdf"), fig, width = 183, height = h, units = "mm", device = cairo_pdf)
  ggsave(paste0(tmp, ".png"), fig, width = 183, height = h, units = "mm", dpi = 300)
  ggsave(paste0(tmp, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300,
         device = grDevices::tiff, compression = "lzw")
  for (ext in c(".pdf", ".png", ".tiff")) {
    src <- paste0(tmp, ext); dst <- paste0(stem, ext)
    stopifnot(file.exists(src), file.copy(src, dst, overwrite = TRUE))
    unlink(src)
  }
  cat("Written:", stem, "{.pdf,.png,.tiff}\n")
}
tag_in <- theme(plot.tag.position = c(0.008, 0.995))
rows <- lapply(1:3, function(i)
  wrap_elements(full = (trees[[i]] | hgts[[i]]) + plot_layout(widths = c(1, 1.32)) &
                  theme(plot.tag = element_blank())) + labs(tag = LETTERS[i]) + tag_in)
fig2 <- wrap_plots(
  c(rows, list(wrap_elements(full = pKey), wrap_elements(full = pD + labs(tag = "D") + tag_in))),
  ncol = 1, heights = c(1.00, 0.93, 0.93, 0.30, 0.98)
)
save_fig(fig2, file.path(OUT, "Fig2_Architecture_Evolution"), 248)
