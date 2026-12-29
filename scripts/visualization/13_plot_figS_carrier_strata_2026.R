#!/usr/bin/env Rscript
# ==============================================================================
# Does the selection signal of Fig. 3C come from prophage-borne lineages, from free-particle
# lineages, or from both? 183 mm wide, PDF + TIFF 300 dpi.
#
#   A  How the cohort splits. Left: the 3,208 main-text viral SBL loci by the IMG/VR topology of
#      the contig they sit on. Right: the same cohort as mmseqs85 lineages, each called by a 70%
#      consensus over its own observations. The two bars are not the same picture, and that is the
#      point: prophage-borne loci collapse into far fewer lineages than free-particle loci, so every
#      test below is run on lineage-level labels.
#   B  Four channels that do not use the topology field, Integrated against Free.
#   C  Gene-wide dN/dS of each branch pool, from the partitioned MG94xREV fit that RELAX reports
#      before its own models -- one joint fit per set, so the pools are directly comparable. The
#      red rule is the published pooled value of the same set (Fig. 3C).
#   D  RELAX K per contrast. K < 1 relaxed, K > 1 intensified; the published pooled K is the open
#      diamond. A cross marks a run whose log carries RELAX's flat-likelihood warning.
#   E  Contrast-FEL: of the sites whose dN rose on the Test branches, the share within 10 A of the
#      catalytic serine against the share further away.
#   F  The confound to declare. Integrated loci sit on longer, better-assembled contigs, so any
#      difference between the strata could be a difference in assembly depth.
#
# Panels C, D and E are drawn only once their HyPhy runs are summarized
# (65_summarize_carrier_strata_hyphy_2026.R); the script reports which it had to leave out.
#
# Inputs : results/reanalysis_2026/09_revision_panels_2026/carrier_strata/*.tsv,
#          Carrier_RELAX_Summary_2026.tsv, Carrier_ContrastFEL_Pocket_2026.tsv
#          results/reanalysis_2026/05_selection_pressure/architecture_sets/Architecture_RELAX_Summary_2026.tsv
# Output : figures/supplementary_2026/FigS_Carrier_Strata.{pdf,tiff}
# Usage  : Rscript scripts/visualization/13_plot_figS_carrier_strata_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(scales); library(forcats)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
REV <- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026")
IN <- file.path(REV, "carrier_strata")
OUT <- file.path(BASE, "figures/supplementary_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(script_dir, "sbl_palette_2026.R"))

SCOL <- c("Integrated (prophage / endogenised)" = "#B5B5B5", "Free particle" = "#4A4A4A",
          "Mixed lineage" = "#9E7BB5", "Giant virus (NCLDV)" = unname(VLIN_COL["Megaviricetes"]),
          "Unscored" = "#F2F2F2")
POOL_COL <- c("Integrated" = "#B5B5B5", "Free" = "#4A4A4A", "MixedCarrier" = "#9E7BB5",
              "Bacterial" = "#C4C4C4", "SBLonly" = "#DDDDDD", "Unclassified" = "#F7F7F7",
              "NCLDV" = unname(VLIN_COL["Megaviricetes"]), "Phage" = "#4A4A4A")
SET_LAB <- c("PF13354_Hydrolytic_Carrier" = "PF13354\nPredicted \u03b2-lactamase",
             "PF00905_CompletePBP_Carrier" = "PF00905\nMultidomain PBP",
             "PF00144_VirionFusion_Carrier" = "PF00144\nTail-protein fusion")
PUB_SET <- c("PF13354_Hydrolytic_Carrier" = "PF13354_Hydrolytic",
             "PF00905_CompletePBP_Carrier" = "PF00905_CompletePBP",
             "PF00144_VirionFusion_Carrier" = "PF00144_VirionFusion")
base_theme <- theme_bw(base_size = 7.2) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 6.3, colour = "grey25"),
        legend.key.size = unit(3.2, "mm"), legend.text = element_text(size = 6.2),
        legend.title = element_text(size = 6.6), strip.text = element_text(size = 6.6),
        axis.text = element_text(size = 6.2), axis.title = element_text(size = 6.8))
rd <- function(f) if (file.exists(f)) suppressWarnings(read_tsv(f, show_col_types = FALSE)) else NULL

strata <- rd(file.path(IN, "Viral_Carrier_Strata_2026.tsv"))
agree <- rd(file.path(IN, "Carrier_Strata_Agreement_2026.tsv"))
rel <- rd(file.path(REV, "Carrier_RELAX_Summary_2026.tsv"))
pk <- rd(file.path(REV, "Carrier_ContrastFEL_Pocket_2026.tsv"))
pub <- rd(file.path(BASE, "results/reanalysis_2026/05_selection_pressure/architecture_sets/Architecture_RELAX_Summary_2026.tsv"))
mt <- strata %>% filter(main_text)
missing <- character()

# ---- A  how the cohort splits ----------------------------------------------------------------
OBS_MAP <- c("Integrated" = "Integrated (prophage / endogenised)", "Free_whole_contig" = "Free particle",
             "Free_terminal_repeat" = "Free particle", "NCLDV" = "Giant virus (NCLDV)", "Unscored" = "Unscored")
LIN_MAP <- c("Integrated_lineage" = "Integrated (prophage / endogenised)", "Free_lineage" = "Free particle",
             "Mixed_lineage" = "Mixed lineage", "NCLDV_lineage" = "Giant virus (NCLDV)",
             "NCLDV" = "Giant virus (NCLDV)", "Unscored_lineage" = "Unscored", "Unscored" = "Unscored")
a_obs <- mt %>% count(k = OBS_MAP[carrier_observation]) %>% mutate(unit = sprintf("observations\n(n = %s loci)", comma(sum(n))))
# one row per cluster: the nr85 representative's call, so that a cluster holding both NCLDV and
# phage observations is counted once, as that cluster's representative sequence
a_lin <- mt %>% arrange(desc(in_viral_nr85_rep)) %>% group_by(mmseqs85_cluster_id) %>% slice(1) %>% ungroup() %>%
  count(k = LIN_MAP[carrier_lineage]) %>% mutate(unit = sprintf("lineages\n(n = %s mmseqs85 clusters)", comma(sum(n))))
aA <- bind_rows(a_obs, a_lin) %>% group_by(unit) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(k = factor(k, levels = rev(names(SCOL))), unit = factor(unit, levels = c(a_lin$unit[1], a_obs$unit[1])))
pA <- ggplot(aA, aes(pct, unit, fill = k)) +
  geom_col(width = 0.56, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = ifelse(pct >= 5, sprintf("%.0f%%", pct), "")), position = position_stack(vjust = 0.5),
            size = 1.95, colour = ifelse(aA$k %in% c("Free particle"), "white", "grey15")) +
  scale_fill_manual(values = SCOL, name = NULL, breaks = names(SCOL)) +
  scale_x_continuous(expand = expansion(0), labels = function(x) paste0(x, "%")) +
  labs(title = "A  Who carries the viral SBL loci, and how much of that survives clustering",
       subtitle = "A lineage is called integrated when at least 70% of its own observations sit on a provirus contig.\nThe strata differ far more as loci than as lineages: prophage-borne loci collapse into fewer, larger clusters.",
       x = NULL, y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# ---- B  channels that do not use the topology field --------------------------------------------
pctn <- function(x) as.numeric(sub("^.*\\(([0-9.]+)%\\).*$", "\\1", x))
CH_LAB <- c("own geNomad/CheckV provirus interval" = "own geNomad / CheckV provirus call",
            "integrase/recombinase/lysogeny gene within 5 ORFs" = "integrase, recombinase or lysogeny\ngene within 5 ORFs",
            "geNomad virus hallmark in region" = "geNomad virus hallmark in the region",
            "CheckV High-quality or Complete" = "CheckV High-quality or Complete",
            "CheckV host gene on the contig" = "CheckV host gene on the contig")
bB <- agree %>% filter(kind == "binary") %>%
  mutate(lab = ifelse(channel %in% names(CH_LAB), CH_LAB[channel], channel),
         int = pctn(integrated_value), fre = pctn(free_value)) %>%
  mutate(lab = fct_reorder(lab, int))
bL <- bB %>% select(lab, effect, `Integrated (prophage / endogenised)` = int, `Free particle` = fre) %>%
  pivot_longer(3:4, names_to = "stratum", values_to = "pct")
pB <- ggplot(bL, aes(pct, lab, fill = stratum)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62) +
  # outside the bar end, one dark grey for both series: inside, the light-grey series had white
  # numerals on a near-white fill and neither series' label could be read against its own bar
  geom_text(aes(label = sprintf("%.1f%%", pct)),
            position = position_dodge(width = 0.7), hjust = -0.12, size = 1.85,
            colour = "grey20", show.legend = FALSE) +
  geom_text(data = bB, aes(x = 103, y = lab, label = sub("OR = ", "", effect)), inherit.aes = FALSE,
            hjust = 0, size = 1.95, colour = "#B2182B") +
  annotate("text", x = 103, y = nlevels(bB$lab) + 0.68, label = "OR", hjust = 0, size = 2.1, colour = "#B2182B") +
  scale_fill_manual(values = SCOL[1:2], name = NULL) +
  scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 122), expand = expansion(0),
                     labels = function(x) ifelse(x <= 100, paste0(x, "%"), "")) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.0))) +
  labs(title = "B  The integrated call, checked against channels it does not use",
       subtitle = "share of loci in each stratum; the topology field is not one of these channels. Every OR is p < 1e-5.\nThe own-provirus-call row is uninformative by construction: IMG/VR already trims\nthe provirus to its boundary.",
       x = "loci in the stratum", y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
                     panel.border = element_blank(), axis.line.x = element_line(linewidth = 0.3, colour = "grey30"))

# ---- C  gene-wide omega of each branch pool -----------------------------------------------------
# HyPhy names the partitioned pools Test / Reference / Unclassified, so they are renamed here to the
# tag each run actually passed as --test and --reference.
POOL_LAB <- c("Integrated" = "integrated lineages", "Free" = "free-particle lineages",
              "MixedCarrier" = "mixed lineages", "Bacterial" = "bacterial branches",
              "SBLonly" = "single-domain branches", "Unclassified" = "rest of the tree")
POOL_COL2 <- c("integrated lineages" = "#B5B5B5", "free-particle lineages" = "#3C3C3C",
               "mixed lineages" = "#9E7BB5", "bacterial branches" = "#7FA8C9",
               "single-domain branches" = "#8FBF8F", "rest of the tree" = "#C8A165")
RUN_LAB <- c("IntVsFree" = "integrated vs free", "IntVsBact" = "integrated vs bacterial",
             "FreeVsBact" = "free vs bacterial", "IntVsSBLonly" = "integrated vs single-domain",
             "FreeVsSBLonly" = "free vs single-domain")
SET_SHORT <- c("PF13354_Hydrolytic_Carrier" = "PF13354 Predicted \u03b2-lactamase",
               "PF00905_CompletePBP_Carrier" = "PF00905 Multidomain PBP",
               "PF00144_VirionFusion_Carrier" = "PF00144 Tail-protein fusion")
pC <- NULL
if (!is.null(rel) && any(rel$block == "carrier_strata" & rel$run_id == "IntVsFree")) {
  oc <- rel %>% filter(block == "carrier_strata", run_id == "IntVsFree") %>%
    select(set_id, test, reference, starts_with("omega_mg94_")) %>%
    pivot_longer(starts_with("omega_mg94_"), names_to = "slot", values_to = "omega",
                 names_prefix = "omega_mg94_") %>%
    filter(!is.na(omega)) %>%
    mutate(pool = ifelse(slot == "Test", test, ifelse(slot == "Reference", reference, slot)),
           pool = factor(POOL_LAB[pool], levels = unname(POOL_LAB)),
           set = factor(SET_SHORT[set_id],
                        levels = rev(unname(SET_SHORT[names(SET_SHORT) %in% set_id])))) %>%
    filter(!is.na(pool), !is.na(set))
  pubo <- if (!is.null(pub)) pub %>% filter(set_id %in% PUB_SET) %>%
    transmute(set = factor(SET_SHORT[names(PUB_SET)[match(set_id, PUB_SET)]],
                           levels = levels(oc$set)),
              omega = omega_mg94_test) %>% filter(!is.na(set)) else NULL
  pC <- ggplot(oc, aes(omega, set, colour = pool)) +
    geom_vline(xintercept = 1, linetype = "22", colour = "grey55", linewidth = 0.3) +
    geom_point(size = 1.9, position = position_dodge(width = 0.78)) +
    # one grey for every value label: the pool colours are light, and a #B5B5B5 number on white is
    # unreadable at 1.8 pt. The point already carries the colour.
    # repelled, because two pools of the same set can land within 0.001 of each other (PF13354's
    # integrated pool and the rest of its tree do), and plain labels there print on top of one another
    ggrepel::geom_text_repel(aes(label = sprintf("%.3f", omega)),
                             position = position_dodge(width = 0.78),
                             size = 1.8, colour = "grey20", show.legend = FALSE,
                             direction = "y", hjust = 0,
                             min.segment.length = Inf, box.padding = 0.10,
                             point.padding = 0.14, max.overlaps = Inf, seed = 1) +
    # the published value as a short vertical rule rather than a diamond, which landed on top of a
    # dodged point whenever a stratum happened to sit near the pooled estimate
    { if (!is.null(pubo) && nrow(pubo))
        geom_segment(data = pubo %>% mutate(yn = as.numeric(factor(set, levels = levels(oc$set)))),
                     aes(x = omega, xend = omega, y = yn - 0.40, yend = yn + 0.40),
                     inherit.aes = FALSE, colour = "#B2182B", linewidth = 0.45) } +
    scale_colour_manual(values = POOL_COL2, name = NULL, drop = TRUE) +
    scale_x_log10(limits = c(0.012, 1.9), breaks = c(0.02, 0.05, 0.1, 0.2, 0.5, 1),
                  labels = c("0.02", "0.05", "0.1", "0.2", "0.5", "1"), expand = expansion(mult = 0.01)) +
    coord_cartesian(clip = "off") +
    labs(title = "C  Gene-wide dN/dS of each branch pool, one joint fit per set",
         subtitle = "partitioned MG94xREV fit of the Integrated-vs-Free run: every pool estimated jointly on one topology.\nRed rule: the published pooled viral value of the same set.\nLog axis; dashed line at the neutral \u03c9 = 1.",
         x = expression(paste("gene-wide ", omega, " = dN/dS  (log scale)")), y = NULL) +
    base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
                       plot.margin = margin(2, 4, 2, 2)) +
    guides(colour = guide_legend(nrow = 1))
} else missing <- c(missing, "C (gene-wide omega)")

# ---- D  RELAX K ----------------------------------------------------------------------------------
pD <- NULL
K_BLOCKS <- c("carrier_strata", "carrier_saturation")
# the tier suffixes of a set id, in the order they should stack in the panel
TIER_SUF <- c("", "shallow", "sat_broad", "sat_tight")
TIER_LAB <- c("", " (shallow)", " (saturation, broad)", " (saturation, tight)")
if (!is.null(rel) && any(rel$block %in% K_BLOCKS)) {
  kd <- rel %>% filter(block %in% K_BLOCKS) %>%
    mutate(suffix = ifelse(grepl("_(shallow|sat_tight|sat_broad)$", set_id),
                           sub("^.*_(shallow|sat_tight|sat_broad)$", "\\1", set_id), ""),
           base = sub("_(shallow|sat_tight|sat_broad)$", "", set_id),
           tier = TIER_LAB[match(suffix, TIER_SUF)],
           tier_rank = match(suffix, TIER_SUF) - 1L,
           row = paste0(SET_SHORT[base], tier, "   \u00b7   ", RUN_LAB[run_id]),
           # each p formatted on its own, or format.pval gives every row the digits the smallest needs
           lab = sprintf("K = %.3f, p = %s", K,
                         vapply(p, function(z) if (is.na(z)) "NA" else if (z < 1e-3)
                                  formatC(z, format = "e", digits = 1) else
                                  formatC(z, format = "f", digits = 3), character(1))),
           ok = !is.na(p) & p < 0.05) %>%
    filter(!is.na(SET_SHORT[base])) %>%
    mutate(key = 100 * match(base, names(SET_SHORT)) + 10 * tier_rank + match(run_id, names(RUN_LAB)))
  row_order <- kd %>% arrange(desc(key)) %>% pull(row) %>% unique()   # bottom of the panel first
  kd$row <- factor(kd$row, levels = row_order)   # both layers on the same levels, or they shift apart
  pubk <- if (!is.null(pub)) kd %>% filter(tier == "") %>% select(row, base) %>%
    left_join(pub %>% transmute(base = names(PUB_SET)[match(set_id, PUB_SET)], Kpub = K) %>% filter(!is.na(base)),
              by = "base") %>% filter(!is.na(Kpub)) else NULL
  kr <- range(c(kd$K, if (!is.null(pubk)) pubk$Kpub else NULL), na.rm = TRUE)
  brk <- c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2)
  brk <- brk[brk >= kr[1] * 0.93 & brk <= kr[2] * 1.07]
  pD <- ggplot(kd, aes(K, row)) +
    geom_vline(xintercept = 1, linetype = "22", colour = "grey55", linewidth = 0.3) +
    { if (!is.null(pubk) && nrow(pubk)) geom_point(data = pubk, aes(Kpub, row), inherit.aes = FALSE,
                                     shape = 5, size = 2.1, stroke = 0.45, colour = "#B2182B") } +
    geom_point(aes(colour = ok, shape = unreliable_K), size = 1.9) +
    geom_text(aes(x = kr[2] * 1.11, label = lab), hjust = 0, size = 1.8, colour = "grey20") +
    scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey45"), name = "p < 0.05",
                        labels = c(`TRUE` = "yes", `FALSE` = "no")) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), name = "flat likelihood",
                       labels = c(`FALSE` = "no", `TRUE` = "yes")) +
    scale_x_continuous(trans = "log2", breaks = brk, limits = c(kr[1] * 0.93, kr[2] * 1.62),
                       expand = expansion(mult = 0.01)) +
    scale_y_discrete(limits = row_order) +
    coord_cartesian(clip = "off") +
    labs(title = "D  Selection intensity inside each stratum (RELAX K)",
         subtitle = paste0("K < 1 relaxed, K > 1 intensified, both relative to the run's own reference pool.\n",
                           "Open red diamond: the published pooled K of the same architecture set. Log axis.\n",
                           "Saturation tiers prune the viral contrast and keep the outgroup; the shallow tiers do the reverse."),
         x = "K  (log scale)", y = NULL) +
    base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
                       plot.margin = margin(2, 4, 2, 2)) +
    guides(colour = guide_legend(nrow = 1, order = 1), shape = guide_legend(nrow = 1, order = 2))
} else missing <- c(missing, "D (RELAX K)")

# ---- E  Contrast-FEL pocket ------------------------------------------------------------------------
pE <- NULL
if (!is.null(pk) && nrow(pk)) {
  pe <- pk %>%
    mutate(suffix = ifelse(grepl("_(shallow|sat_tight|sat_broad)$", set_id),
                           sub("^.*_(shallow|sat_tight|sat_broad)$", "\\1", set_id), ""),
           base = sub("_(shallow|sat_tight|sat_broad)$", "", set_id),
           tier = TIER_LAB[match(suffix, TIER_SUF)],
           tier_rank = match(suffix, TIER_SUF) - 1L) %>%
    filter(base %in% names(SET_SHORT)) %>%
    mutate(row = paste0(SET_SHORT[base], tier, "   \u00b7   ", RUN_LAB[run_id]),
           key = 100 * match(base, names(SET_SHORT)) + 10 * tier_rank + match(run_id, names(RUN_LAB)))
}
if (exists("pe") && is.data.frame(pe) && nrow(pe)) {
  peL <- pe %>% select(row, `< 10 Å of the serine` = pct_near_up, `≥ 10 Å` = pct_far_up) %>%
    pivot_longer(-row, names_to = "zone", values_to = "pct")
  peT <- pe %>% transmute(row, lab = ifelse(n_up == 0,
                 sprintf("no site reached q < 0.2 (%d scored near the serine, %d further away)", n_near, n_far),
                 sprintf("%d of %d near vs %d of %d far, p = %s", n_up_near, n_near, n_up_far, n_far,
                         format.pval(fisher_p, digits = 2))))
  # The shares here are all under 2%, so a 0-100% axis would render every bar as a hairline and waste
  # the panel. The axis is cut to the data, and the counts behind each row carry the actual evidence.
  xmax <- max(3, ceiling(max(peL$pct, na.rm = TRUE) * 1.25))
  pE <- ggplot(peL, aes(pct, row, fill = zone)) +
    geom_col(position = position_dodge(width = 0.66), width = 0.6) +
    geom_text(data = peT, aes(x = xmax * 1.06, y = row, label = lab), inherit.aes = FALSE,
              hjust = 0, size = 1.8, colour = "grey25") +
    scale_fill_manual(values = c("< 10 Å of the serine" = "#B2182B", "≥ 10 Å" = "#BBBBBB"), name = NULL) +
    scale_x_continuous(limits = c(0, xmax * 3.05), breaks = seq(0, xmax, length.out = 4),
                       expand = expansion(mult = c(0, 0)),
                       labels = function(x) ifelse(x > xmax, "", sprintf("%.1f%%", x))) +
    scale_y_discrete(limits = pe %>% arrange(desc(key)) %>% pull(row) %>% unique(),
                     expand = expansion(add = c(0.6, 0.6))) +
    coord_cartesian(clip = "off") +
    labs(title = "E  Where the sites that gained dN sit",
         subtitle = paste("share of scored sites shifted up on the Test branches at q < 0.2, split by distance",
                          "from the catalytic serine of the set's own structure. Note the axis: every share is",
                          "under 2%, and no pocket site differs in any set.", sep = "\n"),
         x = "sites shifted up", y = NULL) +
    base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom")
} else missing <- c(missing, "E (Contrast-FEL pocket)")

# ---- F  the assembly confound -------------------------------------------------------------------
fF <- mt %>% filter(carrier_observation %in% c("Integrated", "Free_whole_contig", "Free_terminal_repeat")) %>%
  mutate(stratum = ifelse(carrier_observation == "Integrated", "Integrated (prophage / endogenised)", "Free particle")) %>%
  select(stratum, `contig length (kb)` = contig_length_bp, `ORFs on the contig` = total_orfs_on_contig,
         `CheckV viral genes (+1)` = checkv_viral_genes) %>%
  mutate(`contig length (kb)` = `contig length (kb)` / 1000,
         `CheckV viral genes (+1)` = `CheckV viral genes (+1)` + 1) %>%
  pivot_longer(-stratum, names_to = "measure", values_to = "v") %>% filter(!is.na(v)) %>%
  mutate(measure = factor(measure, levels = c("contig length (kb)", "ORFs on the contig", "CheckV viral genes (+1)")))
pF <- ggplot(fF, aes(stratum, v, fill = stratum)) +
  geom_boxplot(width = 0.48, outlier.size = 0.2, outlier.alpha = 0.2, linewidth = 0.25) +
  facet_wrap(~measure, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = SCOL[1:2], guide = "none") +
  scale_y_log10(labels = label_number(accuracy = 1)) +
  scale_x_discrete(labels = function(x) gsub(" \\(", "\n(", x)) +
  labs(title = "F  The confound to declare with any difference above",
       subtitle = "integrated loci sit on longer, better-assembled contigs, so a stratum difference\ncan be an assembly difference. CheckV viral genes carries a +1 offset so that\ncontigs with none stay on the log axis.",
       x = NULL, y = "value (log scale)") +
  base_theme

parts <- list(pA, pB, pC, pD, pE, pF)
hts <- c(0.80, 1.50, 0.95, 1.55, 0.95, 0.85)
if (!is.null(pC)) hts[3] <- 0.60 + 0.23 * nlevels(oc$set)
if (!is.null(pD)) hts[4] <- 0.52 + 0.115 * nrow(kd)      # one row per contrast
if (!is.null(pE)) hts[5] <- 0.58 + 0.150 * length(unique(pe$row))
keep <- !vapply(parts, is.null, TRUE)
fig <- Reduce(`/`, parts[keep]) + plot_layout(heights = hts[keep])
H <- 36 * sum(hts[keep]) + 24
ggsave(file.path(OUT, "FigS_Carrier_Strata.pdf"), fig, width = 183, height = H, units = "mm", device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(OUT, "FigS_Carrier_Strata.tiff"), fig, width = 183, height = H, units = "mm", dpi = 300, compression = "lzw", limitsize = FALSE)
cat(sprintf("written: FigS_Carrier_Strata.{pdf,tiff}  (%.0f mm tall)\n", H))
if (length(missing)) cat("panels left out, HyPhy not summarized yet:", paste(missing, collapse = ", "), "\n")
