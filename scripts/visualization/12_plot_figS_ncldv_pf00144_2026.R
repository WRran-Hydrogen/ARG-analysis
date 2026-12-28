#!/usr/bin/env Rscript
# ==============================================================================
# The PF00144 domains carried by giant viruses (Nucleocytoviricota), 183 mm wide, PDF + TIFF 300 dpi.
#
#   A  How the 88 NCLDV tips sit on the PF00144 primary tree. Left: the number of maximal
#      all-NCLDV clades observed, next to the null obtained by shuffling the NCLDV labels
#      among the viral tips (1,000 replicates), and next to the same count after collapsing
#      every branch with SH-aLRT < 80 or UFBoot < 95. Fewer clades than the null means the
#      NCLDV tips are clustered; 45 clades out of 88 tips means they are nonetheless not
#      one capture. Right: how large those clades are.
#   B  The NCLDV cohort against the phage-carried cohort, one row per criterion, odds ratio
#      with its exact 95% interval on a log scale (nr85 representatives, two-sided Fisher,
#      BH over the nine tests). Right of each row, the two percentages behind it.
#   C  What the two cohorts are made of: usage class and predicted subcellular fate.
#
# A second plate, FigS_NCLDV_Selection, carries the evolutionary half, because the two together
# ran past the printable height of a page:
#
#   A  How far each viral tip sits from the nearest bacterial tip of the same tree, and its
#      root-to-tip path as the control for rate (Mann-Whitney in the panel).
#   B  RELAX on the giant-virus branches against the phage branches of the same single-domain
#      class: the gene-wide omega of each pool, with K and its p. Drawn only once script 64 has
#      written its fits, so this script can be rerun while they are still going.
#
# Inputs : results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/*.tsv
#          (62_ncldv_pf00144_profile_2026.R)
#          results/reanalysis_2026/09_revision_panels_2026/Carrier_RELAX_Summary_2026.tsv
#          (65_summarize_carrier_strata_hyphy_2026.R), for the second plate's panel B
# Output : figures/supplementary_2026/FigS_NCLDV_PF00144.{pdf,tiff}
#          figures/supplementary_2026/FigS_NCLDV_Selection.{pdf,tiff}
# Usage  : Rscript scripts/visualization/12_plot_figS_ncldv_pf00144_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(scales); library(forcats)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
IN <- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144")
OUT <- file.path(BASE, "figures/supplementary_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(script_dir, "sbl_palette_2026.R"))

GCOL <- c("Giant virus (Nucleocytoviricota)" = unname(VLIN_COL["Megaviricetes"]),
          "Phage / other virus" = unname(VLIN_COL["Caudoviricetes, free"]))
GLAB <- c("NCLDV" = "Giant virus (Nucleocytoviricota)", "phage/other" = "Phage / other virus")
base_theme <- theme_bw(base_size = 7.2) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 6.3, colour = "grey25"),
        legend.key.size = unit(3.2, "mm"), legend.text = element_text(size = 6.2),
        legend.title = element_text(size = 6.6), strip.text = element_text(size = 6.6),
        axis.text = element_text(size = 6.2), axis.title = element_text(size = 6.8))

clades <- read_tsv(file.path(IN, "NCLDV_PF00144_Clades_2026.tsv"), show_col_types = FALSE)
cstat <- read_tsv(file.path(IN, "NCLDV_PF00144_Clade_Statistics_2026.tsv"), show_col_types = FALSE)
perm <- read_tsv(file.path(IN, "NCLDV_PF00144_Clade_Permutation_2026.tsv"), show_col_types = FALSE)
tests <- read_tsv(file.path(IN, "NCLDV_vs_Phage_Tests_2026.tsv"), show_col_types = FALSE)
coh <- read_tsv(file.path(IN, "NCLDV_vs_Phage_Cohort_2026.tsv"), show_col_types = FALSE)
dv <- read_tsv(file.path(IN, "NCLDV_PF00144_Divergence_2026.tsv"), show_col_types = FALSE)
gv <- function(k) as.numeric(cstat$value[cstat$statistic == k])
obs <- gv("maximal all-NCLDV clades, ASR tree")
coll <- gv("maximal all-NCLDV clades after collapsing SH-aLRT < 80 or UFBoot < 95")
pperm <- cstat$value[grepl("^one-sided permutation p", cstat$statistic)]

# ---- A  placement on the tree ---------------------------------------------------------------
marks <- tibble(
  x = c(obs, coll, median(perm$n_maximal_clades)),
  lab = c(sprintf("observed\n%d", obs), sprintf("weak branches\ncollapsed: %d", coll),
          sprintf("null median\n%d", median(perm$n_maximal_clades))),
  col = c("#E6AB02", "#8C6D00", "grey35"))
pA1 <- ggplot(perm, aes(n_maximal_clades)) +
  geom_histogram(binwidth = 1, fill = "grey82", colour = "grey55", linewidth = 0.15) +
  geom_vline(data = marks, aes(xintercept = x, colour = col), linewidth = 0.45) +
  geom_text(data = marks, aes(x = x, y = c(Inf, Inf, Inf), label = lab, colour = col),
            vjust = c(1.25, 3.1, 1.25), hjust = c(-0.08, -0.06, 1.08), size = 1.95, lineheight = 0.95) +
  scale_colour_identity() +
  scale_x_continuous(limits = c(min(obs, coll) - 6, max(perm$n_maximal_clades) + 6)) +
  labs(title = "A  Not one capture, but not scattered at random either",
       subtitle = sprintf("maximal all-NCLDV clades on the PF00144 tree (88 NCLDV tips).\nNull: the NCLDV labels shuffled among the 387 viral tips,\n1,000 replicates; one-sided p = %s", pperm),
       x = "number of maximal all-NCLDV clades", y = "replicates") +
  base_theme

csz <- clades %>% count(n_tips) %>% mutate(n_tips = factor(n_tips, levels = sort(unique(n_tips))))
pA2 <- ggplot(csz, aes(n_tips, n)) +
  geom_col(fill = unname(VLIN_COL["Megaviricetes"]), width = 0.72) +
  geom_text(aes(label = n), vjust = -0.35, size = 2.1) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(title = NULL,
       subtitle = sprintf("How large those clades are: %d of the %d hold\na single tip. One tip per clade is what the\nselection set samples.",
                          sum(clades$is_single_tip), nrow(clades)),
       x = "tips in the clade", y = "clades") +
  base_theme

# ---- B  criterion-by-criterion contrast ------------------------------------------------------
CRIT_LAB <- c(motif1 = "SXXK nucleophile motif", motif2 = "second catalytic motif (SDN/YSN/YAN)",
              motif3 = "KTG(S) motif", cat_comp = "catalytically competent (Section 4.9)",
              single_domain = "single SBL domain, no co-domain", any_fusion = "fused to any co-domain",
              export_signal = "any export / membrane signal", cleaved_sp = "cleaved signal peptide",
              lact_fold = "class A or C \u03b2-lactamase fold")
CAP <- 40  # ORs of 0 or Inf are drawn at the edge, with the arrow of the open interval
fb <- tests %>%
  mutate(label = CRIT_LAB[criterion],
         or_p = pmin(pmax(ifelse(OR == 0, 1 / CAP, ifelse(is.infinite(OR), CAP, OR)), 1 / CAP), CAP),
         lo = pmax(ifelse(OR_lo == 0, 1 / CAP, OR_lo), 1 / CAP),
         hi = pmin(ifelse(is.infinite(OR_hi), CAP, OR_hi), CAP),
         sig = q_BH < 0.05,
         stars = ifelse(q_BH < 1e-3, "***", ifelse(q_BH < 0.01, "**", ifelse(q_BH < 0.05, "*", "n.s."))),
         ann = sprintf("%.1f%% vs %.1f%%  %s", pct_ncldv, pct_phage, stars)) %>%
  arrange(or_p) %>% mutate(label = factor(label, levels = label))
pB <- ggplot(fb, aes(or_p, label)) +
  geom_vline(xintercept = 1, linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = sig), height = 0.22, linewidth = 0.35) +
  geom_point(aes(colour = sig), size = 1.5) +
  geom_text(aes(x = CAP * 1.35, label = ann), hjust = 0, size = 1.95, colour = "grey20") +
  scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey55"), guide = "none") +
  scale_x_log10(breaks = c(0.05, 0.2, 1, 5, 20), labels = c("0.05", "0.2", "1", "5", "20"),
                limits = c(1 / (CAP * 1.4), CAP * 11)) +
  labs(title = "B  Giant-virus copies against phage-carried copies of the same family",
       subtitle = "odds ratio with exact 95% interval, nr85 representatives (88 vs 299); two-sided Fisher, BH over nine tests.\nRight of each row: the share in each cohort. Red: q < 0.05. Arrowed bounds are open intervals.",
       x = "odds ratio, giant virus vs phage (log scale)", y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank())

# ---- C  what each cohort is made of -----------------------------------------------------------
reps <- coh %>% filter(is_rep, carrier_group %in% names(GLAB)) %>% mutate(grp = GLAB[carrier_group])
arch <- reps %>% count(grp, architecture_class) %>% group_by(grp) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
ARCH_SHOW <- c("SBL domain only" = "Single-domain SBL", "Complete PBP" = "Multidomain PBP",
               "Virion structure" = "Tail-protein fusion", "Cell-surface binding" = "SLH/lysin-domain fusion",
               "Lysis" = "SLH/lysin-domain fusion", "Cell-wall synthesis" = "Multidomain PBP",
               "Verified hydrolytic SBL" = "Predicted \u03b2-lactamase", "Other" = "Other fusion")
arch <- arch %>% mutate(cls = ifelse(architecture_class %in% names(ARCH_SHOW), ARCH_SHOW[architecture_class], "Other fusion")) %>%
  group_by(grp, cls) %>% summarise(pct = sum(pct), n = sum(n), .groups = "drop") %>%
  mutate(cls = factor(cls, levels = rev(c("Single-domain SBL", "Multidomain PBP", "Tail-protein fusion",
                                          "SLH/lysin-domain fusion", "Predicted \u03b2-lactamase", "Other fusion"))))
ACOL <- setNames(unname(STATE_COL[c("SBL_only", "Complete_PBP", "Virion_fusion", "Surface_lysis_fusion", "Hydrolytic", "Other")]),
                 c("Single-domain SBL", "Multidomain PBP", "Tail-protein fusion", "SLH/lysin-domain fusion",
                   "Predicted \u03b2-lactamase", "Other fusion"))
pC1 <- ggplot(arch, aes(pct, grp, fill = cls)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = ACOL, name = NULL, breaks = names(ACOL)) +
  scale_x_continuous(expand = expansion(0), labels = function(x) paste0(x, "%")) +
  scale_y_discrete(labels = function(x) sub(" \\(", "\n(", x)) +
  labs(title = "C  Usage class", subtitle = "nr85 representatives", x = NULL, y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
                     plot.margin = margin(4, 9, 4, 4)) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE, reverse = FALSE))

LOC_COL <- c("Lipoprotein" = "#B2182B", "Secreted_SPI" = "#EF8A62", "Signal_anchor" = "#FDDBC7",
             "Membrane_TM" = "#67A9CF", "Cytoplasmic_globular" = "#DDDDDD", "Unresolved" = "#F7F7F7")
LOC_LAB <- c("Lipoprotein" = "Lipoprotein", "Secreted_SPI" = "Secreted (SPI)", "Signal_anchor" = "Signal anchor",
             "Membrane_TM" = "Membrane TM", "Cytoplasmic_globular" = "Cytoplasmic", "Unresolved" = "Unresolved")
loc <- reps %>% filter(!is.na(consensus_localisation)) %>% count(grp, consensus_localisation) %>%
  group_by(grp) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(consensus_localisation = factor(consensus_localisation, levels = rev(names(LOC_COL))))
pC2 <- ggplot(loc, aes(pct, grp, fill = consensus_localisation)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = LOC_COL, labels = LOC_LAB, name = NULL, breaks = names(LOC_COL)) +
  scale_x_continuous(expand = expansion(0), labels = function(x) paste0(x, "%")) +
  labs(title = "  Predicted subcellular fate",
       subtitle = "DeepTMHMM + PEFT-SP consensus", x = NULL, y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank(), axis.text.y = element_blank(),
                     axis.ticks.y = element_blank(), legend.position = "bottom",
                     plot.margin = margin(4, 4, 4, 9)) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE))

# ---- D  divergence ------------------------------------------------------------------------------
dvl <- dv %>% filter(group %in% names(GLAB)) %>% mutate(grp = GLAB[group]) %>%
  pivot_longer(c(dist_nearest_bacterial, root_to_tip), names_to = "measure", values_to = "d") %>%
  filter(!is.na(d)) %>%
  mutate(measure = factor(measure, levels = c("dist_nearest_bacterial", "root_to_tip"),
                          labels = c("to the nearest bacterial tip", "root-to-tip (rate control)")))
mw <- dvl %>% group_by(measure) %>%
  summarise(p = wilcox.test(d[grp == names(GCOL)[1]], d[grp == names(GCOL)[2]])$p.value,
            med_n = median(d[grp == names(GCOL)[1]]), med_p = median(d[grp == names(GCOL)[2]]), .groups = "drop") %>%
  mutate(lab = sprintf("median %.2f vs %.2f\nMann-Whitney p = %s", med_n, med_p, format.pval(p, digits = 2)))
pD <- ggplot(dvl, aes(grp, d, fill = grp)) +
  geom_boxplot(width = 0.5, outlier.size = 0.25, outlier.alpha = 0.35, linewidth = 0.25) +
  geom_text(data = mw, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE,
            vjust = 1.15, size = 1.95, lineheight = 0.95, colour = "grey20") +
  facet_wrap(~measure, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = GCOL, guide = "none") +
  scale_x_discrete(labels = function(x) gsub(" \\(", "\n(", x)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(title = "A  Where the two cohorts sit relative to the bacterial domains",
       subtitle = "patristic distance on the PF00144 primary tree, one point per viral tip",
       x = NULL, y = "substitutions per site") +
  base_theme

# ---- E  selection on the two cohorts -------------------------------------------------------------
# Drawn only once the RELAX fits of script 64 exist, so the figure can be rebuilt at any point while
# they are still running. One row per contrast: the two pools' gene-wide omega, K and its p on the
# right. A fit HyPhy flagged as flat-likelihood is drawn hollow and says so instead of carrying a K.
REL <- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026/Carrier_RELAX_Summary_2026.tsv")
pE <- NULL
if (file.exists(REL)) {
  rel <- read_tsv(REL, show_col_types = FALSE) %>% filter(block == "ncldv")
  SET_E <- c("PF00144_NCLDV_tiponly" = "terminal branches",
             "PF00144_NCLDV"         = "clade rule",
             "PF00144_NCLDV_shallow" = "shallow tier")
  RUN_E <- c("NCLDVvsPhage" = "NCLDV vs phage",
             "NCLDVvsBact"  = "NCLDV vs bacterial",
             "PhageVsBact"  = "phage vs bacterial")
  POOL_E <- c("NCLDV" = "Giant virus (Nucleocytoviricota)", "Phage" = "Phage / other virus",
              "Bacterial" = "Bacterial domains")
  POOL_E_COL <- c(GCOL, "Bacterial domains" = "#7FA8C9")
  rel <- rel %>% filter(set_id %in% names(SET_E), run_id %in% names(RUN_E))
  if (nrow(rel)) {
    ed <- rel %>%
      mutate(row = paste0(RUN_E[run_id], "   \u00b7   ", SET_E[set_id]),
             key = 10 * match(set_id, names(SET_E)) + match(run_id, names(RUN_E)),
             lab = ifelse(unreliable_K, "flat likelihood, K not interpretable",
                          sprintf("K = %.3f, p = %s", K,
                                  vapply(p, function(z) if (is.na(z)) "NA" else if (z < 1e-3)
                                           formatC(z, format = "e", digits = 1) else
                                           formatC(z, format = "f", digits = 3), character(1)))))
    ord <- ed %>% arrange(desc(key)) %>% pull(row) %>% unique()
    ed$row <- factor(ed$row, levels = ord)
    ptE <- ed %>%
      select(row, unreliable_K, test, reference, omega_mg94_Test, omega_mg94_Reference) %>%
      pivot_longer(c(omega_mg94_Test, omega_mg94_Reference), names_to = "slot", values_to = "omega") %>%
      mutate(pool = POOL_E[ifelse(slot == "omega_mg94_Test", test, reference)]) %>%
      filter(!is.na(pool), !is.na(omega), omega > 0)
    xr <- range(ptE$omega, na.rm = TRUE)
    pE <- ggplot(ptE, aes(omega, row)) +
      geom_line(aes(group = row), colour = "grey70", linewidth = 0.3) +
      geom_point(aes(colour = pool, alpha = !unreliable_K), size = 2.1) +
      geom_text(data = ed, aes(x = xr[2] * 1.35, y = row, label = lab), inherit.aes = FALSE,
                hjust = 0, size = 1.9, colour = "grey20") +
      scale_colour_manual(values = POOL_E_COL, name = NULL, breaks = unname(POOL_E)) +
      scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
      scale_x_continuous(trans = "log10", limits = c(xr[1] * 0.85, xr[2] * 3.4),
                         breaks = c(0.05, 0.1, 0.2, 0.3, 0.5, 1),
                         expand = expansion(mult = 0.01)) +
      coord_cartesian(clip = "off") +
      labs(title = "B  Selection on each cohort against the others on one tree (RELAX)",
           subtitle = paste("gene-wide \u03c9 of each branch pool, from the partitioned MG94 fit inside each RELAX run.",
                            "K > 1 means selection on the first-named pool is intensified relative to the second;",
                            "the branch set each row uses follows the contrast. Faded: a fit HyPhy flagged.",
                            sep = "\n"),
           x = expression(paste("gene-wide ", omega, " = dN/dS  (log scale)")), y = NULL) +
      base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
                         plot.margin = margin(2, 4, 2, 2)) +
      guides(colour = guide_legend(nrow = 1))
  }
}

# ---- C (second plate)  where the sites that differ sit -------------------------------------------
# The site-level companion to the RELAX panel: Contrast-FEL on the same two branch pools, every site
# placed by its distance to the catalytic serine. Drawn only once script 64's Contrast-FEL has run.
PK <- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026/Carrier_ContrastFEL_Pocket_2026.tsv")
pF <- NULL
if (exists("SET_E") && file.exists(PK)) {
  pfd <- read_tsv(PK, show_col_types = FALSE) %>%
    filter(set_id %in% names(SET_E), run_id %in% names(RUN_E))
  if (nrow(pfd)) {
    pfd <- pfd %>%
      mutate(row = paste0(RUN_E[run_id], "   \u00b7   ", SET_E[set_id]),
             key = 10 * match(set_id, names(SET_E)) + match(run_id, names(RUN_E)))
    ford <- pfd %>% arrange(desc(key)) %>% pull(row) %>% unique()
    pfd$row <- factor(pfd$row, levels = ford)
    pfL <- pfd %>%
      select(row, `< 10 Å of the serine` = pct_near_up, `≥ 10 Å` = pct_far_up) %>%
      pivot_longer(-row, names_to = "zone", values_to = "pct")
    pfT <- pfd %>% transmute(row, lab = sprintf("%d of %d in pocket vs %d of %d on scaffold   \u00b7   OR %.2f, p = %.2f   \u00b7   median %s",
                                                n_up_near, n_near, n_up_far, n_far, fisher_or, fisher_p,
                                                ifelse(is.na(median_dist_up), "\u2014",
                                                       sprintf("%.1f vs %.1f \u00c5, MW p = %.3f",
                                                               median_dist_up, median_dist_rest, mw_p))))
    fx <- max(2, ceiling(max(pfL$pct, na.rm = TRUE) * 1.25))
    pF <- ggplot(pfL, aes(pct, row, fill = zone)) +
      geom_col(position = position_dodge(width = 0.66), width = 0.58) +
      geom_text(data = pfT, aes(x = fx * 1.10, y = row, label = lab), inherit.aes = FALSE,
                hjust = 0, size = 1.85, colour = "grey25") +
      scale_fill_manual(values = c("< 10 Å of the serine" = "#B2182B", "≥ 10 Å" = "#BBBBBB"),
                        name = NULL) +
      scale_y_discrete(limits = ford) +
      scale_x_continuous(limits = c(0, fx * 4.6), breaks = seq(0, fx, length.out = 3),
                         expand = expansion(mult = c(0, 0)),
                         labels = function(x) ifelse(x > fx, "", sprintf("%.1f%%", x))) +
      coord_cartesian(clip = "off") +
      labs(title = "C  Where the sites that differ between each pair of cohorts sit",
           subtitle = paste("share of scored sites whose dN differs at q < 0.2, split by distance from the catalytic serine.",
                            "Each run scores 307 sites, 21 of them in the pocket. Against the bacterial domains not one",
                            "differing site falls in the pocket, and the differing sites sit further out than the rest:",
                            "where the giant-virus copies have diverged, they have diverged away from the active site.",
                            sep = "\n"),
           x = "sites that differ", y = NULL) +
      base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom")
  }
}

# ---- output ---------------------------------------------------------------------------------------
# Two figures, not one. With the selection panel added, a single plate ran to 246 mm, at the top of
# what this paper's supplementary figures use (the tallest already in it is 254 mm), and the content
# falls on a clean seam: the first plate is what the cohort is, the second is how it is evolving.
# Nothing forces the split, so it can be undone by putting pD and pE back on the first layout.
save2 <- function(p, name, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = 183, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(OUT, paste0(name, ".tiff")), p, width = 183, height = h, units = "mm",
         dpi = 300, compression = "lzw")
  cat(sprintf("written: %s.{pdf,tiff}  (%d mm tall)\n", name, h))
}

fig1 <- (pA1 | pA2) / pB / (pC1 | pC2) + plot_layout(heights = c(1.0, 1.25, 0.85))
save2(fig1, "FigS_NCLDV_PF00144", 162)

if (!is.null(pE)) {
  eh <- 0.42 + 0.14 * nlevels(ptE$row)
  if (!is.null(pF)) {
    fh <- 0.46 + 0.15 * length(unique(pfd$row))
    fig2 <- pD / pE / pF + plot_layout(heights = c(0.95, eh, fh))
    save2(fig2, "FigS_NCLDV_Selection", round(46 + 48 * (eh + fh)))
  } else {
    fig2 <- pD / pE + plot_layout(heights = c(0.95, eh))
    save2(fig2, "FigS_NCLDV_Selection", round(52 + 48 * eh))
  }
} else {
  save2(pD, "FigS_NCLDV_Selection", 62)
  cat("note: no RELAX output yet, so the second plate holds the divergence panel only\n")
}
