#!/usr/bin/env Rscript
# ==============================================================================
# Figure 1 - how widely the SBL fold is carried in the virosphere, what had to be
# decided to count it, and what the domains structurally are (183 mm wide).
#
#   A  The curation cascade: every gate between a clan CL0013 HMM hit and a
#      curated locus, with what each gate removed, viral and bacterial tracks.
#   B  What a conventional resistance-gene screen would have reported on the same
#      sequences, at four identity/coverage thresholds, against the project's own
#      verified-hydrolytic set.
#   C  Carriage of the fold per 100,000 IMG/VR genomes, by viral phylum, before
#      and after dereplication, with the habitat-stratified Mantel-Haenszel OR.
#   D  Breadth decomposition: loci, independent lineages, and how much of the
#      diversity was seen at all.
#   E  The breadth is many locally confined lineages rather than a few global ones.
#   F  What the domains are: fold calls across the cohort, and where the fold call
#      is least reliable.
#
# Output: figures/main_2026/Fig1_Fold_Breadth_And_Curation.{pdf,tiff}
# Usage:  Rscript scripts/visualization/15_plot_fig1_fold_breadth_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(forcats); library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
CUR  <- file.path(BASE, "results/reanalysis_2026/01_curation_and_context")
ECO  <- file.path(BASE, "results/reanalysis_2026/06_structure_and_ecology")
EXPL <- file.path(BASE, "exploratory_2026/tables")
EXPO <- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026/export_signal")
MAINF<- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026/main_figures_2026")
OUT  <- file.path(BASE, "figures/main_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(script_dir, "sbl_palette_2026.R"))

theme_f1 <- theme_bw(base_size = 7.2) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
        panel.border     = element_rect(linewidth = 0.4, colour = "grey40"),
        axis.ticks       = element_line(linewidth = 0.3),
        axis.text        = element_text(size = 6.2, colour = "grey15"),
        axis.title       = element_text(size = 6.8),
        strip.background = element_rect(fill = "grey92", colour = "grey50", linewidth = 0.35),
        strip.text       = element_text(size = 6.3, face = "bold", margin = margin(1.5, 2, 1.5, 2)),
        legend.key.size  = unit(2.8, "mm"),
        legend.text      = element_text(size = 6.2),
        legend.title     = element_text(size = 6.4, face = "bold"),
        plot.title       = element_text(size = 7.5, face = "bold", margin = margin(b = 1.6)),
        plot.subtitle    = element_text(size = 6.2, colour = "grey28", margin = margin(b = 2.4),
                                        lineheight = 0.98),
        plot.tag         = element_text(size = 11, face = "bold", colour = "black", hjust = 0, vjust = 1))
TAG_POS <- c(0.002, 0.995)

# ==============================================================================
# A  The curation cascade
#    Every per-gate count in this panel is transcribed, with its source file and
#    locator, into Fig1_Curation_Cascade_2026.tsv, because the repo holds the
#    cascade only as free text in four audit reports. Nothing here is recomputed:
#    the TSV's source_file / source_locator columns name the line each number
#    was read from. Steps 1-6 are exclusions on a single cohort and close
#    arithmetically; step 7 is a change of unit and step 8 a subset of step 6,
#    so both sit below a rule and are not drawn as further losses.
# ==============================================================================
casc <- read_tsv(file.path(MAINF, "Fig1_Curation_Cascade_2026.tsv"), show_col_types = FALSE)
stopifnot(nrow(casc) == 8, !any(is.na(casc$n_pass)))
# the exclusion arm must close: each step's survivors plus its drop is the step above
chk <- casc %>% filter(kind %in% c("entry", "exclusion", "scope"))
stopifnot(all(chk$n_pass[-nrow(chk)] - chk$n_drop[-1] + chk$n_inflow[-1] == chk$n_pass[-1]))

SHORT <- c("1" = "viral SBL candidates",
           "2" = "viral-origin decontamination",
           "3" = "strict CL0013 assignment",
           "4" = "own-seed motif and coverage",
           "5" = "viral-evidence QC",
           "6" = "three focal SBL families",
           "7" = "dereplicated at 85% identity",
           "8" = "verified hydrolytic enzyme")
DROP <- c("2" = "host flank, plasmid, non-viral fragment",
          "3" = "no family over its gathering threshold",
          "4" = "weak motif or partial domain",
          "5" = "no viral gene on contig, or host region",
          "6" = "PF00768 kept aside as the sister set")
# An explicit numeric y keeps the row order fixed and lets the "removed" rectangles
# share one coordinate system with the bars; a discrete axis mixed with numeric
# rect bounds silently re-orders the rows.
casc <- casc %>%
  mutate(block = ifelse(kind %in% c("unit_change", "subset"), "below", "cascade"),
         prev  = lag(n_pass),
         y     = 9 - step,
         note  = SHORT[as.character(step)],
         drop_note = DROP[as.character(step)])
casc_c <- filter(casc, block == "cascade")
casc_b <- filter(casc, block == "below")
stopifnot(nrow(casc_c) == 6, nrow(casc_b) == 2)

X_N <- 7450   # in-panel annotation columns, past the last x break
X_END <- 9400
pCasc <- ggplot(casc, aes(n_pass, y)) +
  geom_rect(data = filter(casc_c, n_drop > 0),
            aes(xmin = n_pass - n_inflow, xmax = prev, ymin = y - 0.30, ymax = y + 0.30),
            inherit.aes = FALSE, fill = "#F4C9C4", colour = "grey60", linewidth = 0.18) +
  geom_rect(data = casc_c, aes(xmin = 0, xmax = n_pass, ymin = y - 0.30, ymax = y + 0.30),
            inherit.aes = FALSE, fill = "#4A4A4A") +
  geom_rect(data = casc_b, aes(xmin = 0, xmax = n_pass, ymin = y - 0.30, ymax = y + 0.30),
            inherit.aes = FALSE, fill = "#9ECAE1", colour = "grey35", linewidth = 0.22) +
  annotate("segment", x = 0, xend = X_END, y = 2.62, yend = 2.62,
           linewidth = 0.3, colour = "grey45", linetype = "22") +
  geom_text(aes(x = X_N, label = format(n_pass, big.mark = ",", trim = TRUE)),
            hjust = 1, size = 1.95, colour = "grey10") +
  geom_text(data = filter(casc, n_drop > 0),
            aes(x = X_N + 380, label = sprintf("\u2212%s",
                format(n_drop, big.mark = ",", trim = TRUE))),
            hjust = 0, size = 1.85, colour = "#9B4A3E") +
  annotate("text", x = X_N, y = 8.78, label = "kept", hjust = 1, size = 1.8,
           fontface = "bold", colour = "grey20") +
  annotate("text", x = X_N + 380, y = 8.78, label = "removed", hjust = 0, size = 1.8,
           fontface = "bold", colour = "grey20") +
  scale_x_continuous(breaks = seq(0, 6000, 3000), labels = label_comma(),
                     expand = expansion(0)) +
  scale_y_continuous(breaks = casc$y, labels = casc$note, expand = expansion(add = c(0.62, 1.15))) +
  coord_cartesian(xlim = c(0, X_END), clip = "off") +
  labs(title = "The curation cascade",
       subtitle = paste0("Pale bars are what each gate removed. The six rows above\n",
                         "the rule sum exactly; below it the unit changes and the last\n",
                         "row is a subset, not a further loss. Row 3 also takes in 25\n",
                         "MOSAiC vMAGs, the only sequences not drawn from IMG/VR."),
       x = "Viral sequences", y = NULL, tag = "A") +
  theme_f1 +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 6.1, colour = "grey15"),
        axis.title.x = element_text(size = 6.8, hjust = 0.10),
        plot.tag.position = TAG_POS, plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# B  What a naive resistance-gene screen would have called
#    E08_Naive_Gate_By_Class_And_Threshold.tsv, not E98_Naive_ARG_Gate_Precision.tsv.
#    The two tables compute the same gate ladder and disagree at pid25_cov50 and
#    pid30_cov60: E98 compares card_cov (a 0-100 percent column) against the
#    fractions 0.5/0.6, so its coverage filter is effectively absent there and its
#    precision at pid30_cov60 reads 58% instead of 88%. E08's own script and
#    scripts/hpc/01_curation/09_build_curated_datasets.py line 728 both treat
#    card_cov as a percent, so E08 is the authoritative ladder.
#    precision_vs_verified scores each gate against this project's own verified
#    set, so the project's gate scores against a set it defines: the panel is
#    about how much a permissive gate over-calls, not an external validation.
# ==============================================================================
gate <- read_tsv(file.path(EXPL, "E08_Naive_Gate_By_Class_And_Threshold.tsv"),
                 show_col_types = FALSE) %>% filter(architecture_class == "__ALL__")
GATE_LAB <- c("any_named_family" = "any named\nCARD/SARG hit",
              "pid25_cov50"      = "\u2265 25% id\n\u2265 50% cov",
              "pid30_cov60"      = "\u2265 30% id\n\u2265 60% cov",
              "pid40_cov80"      = "\u2265 40% id\n\u2265 70% cov\n(this project)",
              "pid95_cov90"      = "\u2265 95% id\n\u2265 90% cov")
stopifnot(all(names(GATE_LAB) %in% gate$gate), all(gate$n_in_class == 3208))

gd <- gate %>% filter(gate %in% names(GATE_LAB)) %>%
  mutate(glab = factor(GATE_LAB[gate], levels = rev(unname(GATE_LAB))),
         `not verified hydrolytic` = gate_hits_loci - verified_among_hits,
         `verified hydrolytic SBL` = verified_among_hits)
gl <- gd %>%
  pivot_longer(c(`verified hydrolytic SBL`, `not verified hydrolytic`),
               names_to = "kind", values_to = "k") %>%
  mutate(kind = factor(kind, levels = c("verified hydrolytic SBL", "not verified hydrolytic")))

pGate <- ggplot(gl, aes(k, glab, fill = kind)) +
  geom_col(width = 0.62, colour = "grey35", linewidth = 0.22,
           position = position_stack(reverse = TRUE)) +
  geom_text(data = gd, aes(x = gate_hits_loci + 45, y = glab,
                           label = sprintf("%s loci, %s lineages \u00b7 %.0f%% verified",
                                           format(gate_hits_loci, big.mark = ",", trim = TRUE),
                                           gate_hits_clusters, gate_precision_pct)),
            inherit.aes = FALSE, hjust = 0, size = 1.85, colour = "grey15") +
  scale_fill_manual(values = c("verified hydrolytic SBL" = "#B2182B",
                               "not verified hydrolytic" = "#E0E0E0"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 1500, 500), expand = expansion(0)) +
  coord_cartesian(xlim = c(0, 3400), clip = "off") +
  labs(title = "What a resistance-gene screen would report",
       subtitle = paste0("The same 3,208 curated loci, scored against this project's 153\n",
                         "verified hydrolytic SBLs. The project's own gate is the fourth\nrow, ",
                         "so its precision is definitional, not an independent check."),
       x = "Viral loci called a resistance gene", y = NULL, tag = "B") +
  guides(fill = guide_legend(nrow = 1)) +
  theme_f1 +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 6.8, hjust = 0.18),
        legend.position = "bottom", legend.margin = margin(t = -2, b = 0),
        legend.box.spacing = unit(1.2, "mm"),
        plot.tag.position = TAG_POS, plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# C  Normalised carriage baseline by viral phylum
#    E02_ViralPhylum_Enrichment.tsv. Two things are deliberately kept apart here.
#    The CARRIAGE RATE is printed only for family == "any_main": the
#    "any_main_nr85rep_only" rows restrict the numerator to mmseqs85
#    representatives while leaving the denominator at the whole IMG/VR census
#    (E02_breadth_statistics.py lines 805-812), so that quantity is a ratio of
#    two different populations and is not a rate. What IS comparable across the
#    two units is the habitat-stratified Mantel-Haenszel odds ratio, because the
#    numerator restriction applies to both arms of the contrast; that is what the
#    forest shows, and it is the test of whether an excess survives dereplication.
# ==============================================================================
phy <- read_tsv(file.path(EXPL, "E02_ViralPhylum_Enrichment.tsv"), show_col_types = FALSE)
CARRIERS <- c("Uroviricota", "Nucleocytoviricota", "Hofneiviricota")
pc <- phy %>%
  filter(family %in% c("any_main", "any_main_nr85rep_only"), viral_phylum %in% CARRIERS) %>%
  mutate(unit = ifelse(family == "any_main", "all curated loci", "one per lineage (nr85)"),
         unit = factor(unit, levels = c("all curated loci", "one per lineage (nr85)")),
         ph = factor(viral_phylum, levels = rev(CARRIERS)))
stopifnot(nrow(pc) == 6, all(!is.na(pc$mh_or_habitat_stratified)))

PH_NOTE <- c("Uroviricota" = "tailed bacteriophages",
             "Nucleocytoviricota" = "giant eukaryotic viruses",
             "Hofneiviricota" = "filamentous inoviruses")
stars <- function(q) ifelse(is.na(q), "", ifelse(q < 1e-3, "***", ifelse(q < 0.01, "**",
                     ifelse(q < 0.05, "*", "n.s."))))
pc <- pc %>% mutate(sig = stars(BH_q_cmh))
pc_rate <- pc %>% filter(family == "any_main")

X_CNT <- 32      # in-panel annotation columns; no x break is drawn past 10
X_RATE <- 190
X_END <- 900
# The two units are separated by fill, not by lightness: a pale point and whisker
# is the failure this figure set has already hit once at print size.
pBase <- ggplot(pc, aes(mh_or_habitat_stratified, ph, fill = unit)) +
  annotate("segment", x = 1, xend = 1, y = 0.45, yend = 3.55,
           linewidth = 0.35, colour = "grey45", linetype = "22") +
  annotate("segment", x = 26, xend = 26, y = 0.45, yend = 3.9,
           linewidth = 0.3, colour = "grey70") +
  geom_errorbar(aes(xmin = mh_or_lo, xmax = mh_or_hi), orientation = "y",
                position = position_dodge(width = 0.58), width = 0.17, linewidth = 0.4,
                colour = "grey30") +
  geom_point(position = position_dodge(width = 0.58), size = 1.6, shape = 21,
             colour = "grey20", stroke = 0.38) +
  geom_text(aes(x = mh_or_hi * 1.2, label = sig), position = position_dodge(width = 0.58),
            hjust = 0, size = 1.85, colour = "grey15", show.legend = FALSE) +
  geom_text(data = pc_rate, aes(x = X_CNT, label = sprintf("%s of %s",
                     format(sbl_uvig_hc, big.mark = ",", trim = TRUE),
                     format(phylum_uvig_hc_total, big.mark = ",", trim = TRUE))),
            hjust = 0, size = 1.9, colour = "grey10", show.legend = FALSE) +
  geom_text(data = pc_rate, aes(x = X_RATE, label = sprintf("%.1f  [%.0f\u2013%.0f]",
                     carriage_rate_per_1e5_uvig, carriage_ci95_low_per_1e5,
                     carriage_ci95_high_per_1e5)),
            hjust = 0, size = 1.9, colour = "grey10", show.legend = FALSE) +
  annotate("text", x = X_CNT, y = 3.78, label = "carriers of genomes searched", hjust = 0,
           size = 1.8, fontface = "bold", colour = "grey20") +
  annotate("text", x = X_RATE, y = 3.78, label = "per 100,000  [95% CI]", hjust = 0,
           size = 1.8, fontface = "bold", colour = "grey20") +
  scale_fill_manual(values = c("all curated loci" = "#FFFFFF",
                               "one per lineage (nr85)" = "#2A2A2A"), name = NULL) +
  scale_y_discrete(labels = function(x) sprintf("%s\n%s", x, PH_NOTE[x]),
                   expand = expansion(add = c(0.55, 1.0))) +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10), labels = c("0.5", "1", "2", "5", "10"),
                expand = expansion(0)) +
  coord_cartesian(xlim = c(0.28, X_END), clip = "off") +
  labs(title = "Three phyla of eighteen carry the fold, and only one excess survives dereplication",
       subtitle = paste0("Habitat-stratified Mantel-Haenszel odds ratio against all other phyla, ",
                         "with 95% CI and BH q over the 18 phyla. Open\npoints count every curated ",
                         "locus, filled points one per mmseqs85 lineage, which is the unit the methods ",
                         "require for\ngroup-level claims. The tailed-phage excess is clonal and does ",
                         "not survive (2.66 \u2192 0.89); the giant-virus excess does.\nThe other 15 ",
                         "phyla have no carrier among their high-confidence genomes, including every ",
                         "RNA phylum searched\n(Lenarviricota 140,477 genomes, Pisuviricota 124,833, ",
                         "Kitrinoviricota 79,684). Rate and CI are printed for curated loci\nonly: at ",
                         "the lineage unit the numerator is dereplicated and the census denominator ",
                         "is not, so that ratio is not a rate."),
       x = "Mantel-Haenszel odds ratio (log scale)", y = NULL, tag = "C") +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 1.8))) +
  theme_f1 +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 6.8, hjust = 0.08),
        legend.position = "bottom", legend.margin = margin(t = -2, b = 0),
        legend.box.spacing = unit(1.2, "mm"),
        plot.tag.position = TAG_POS, plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# D  How much of the diversity was seen at all
#    Mao-tau accumulation of mmseqs85 lineages over genomes, with the permutation
#    band, against the Chao1 extrapolation. Redundancy is quoted beside it because
#    the two are the same fact from opposite ends: a few huge clusters and a long
#    tail of singletons is what makes the curve keep rising.
# ==============================================================================
rare <- read_tsv(file.path(EXPL, "E02_Rarefaction_Curves.tsv"), show_col_types = FALSE) %>%
  filter(kind == "overall", group == "All_main_families")
rich <- read_tsv(file.path(EXPL, "E02_Richness_Estimators.tsv"), show_col_types = FALSE) %>%
  filter(kind == "overall", group == "All_main_families")
red <- read_tsv(file.path(EXPL, "E02_Breadth_Redundancy.tsv"), show_col_types = FALSE) %>%
  filter(level == "overall", scope == "all")
stopifnot(nrow(rich) == 1, nrow(red) == 1, nrow(rare) > 10)

red_txt <- sprintf(paste0("%s curated loci fall into %s mmseqs85 lineages\n",
                          "largest lineage %s loci (%.0f%% of all loci)\n",
                          "%.0f%% of lineages seen once\n",
                          "effective lineages (Hill q=1) %.0f"),
                   format(red$n_loci, big.mark = ",", trim = TRUE),
                   format(red$n_c85_clusters, big.mark = ",", trim = TRUE),
                   format(red$largest_cluster_n, big.mark = ",", trim = TRUE),
                   100 * red$frac_loci_top1_cluster, 100 * red$frac_singleton_clusters,
                   red$hill_q1_eff_clusters)

pRare <- ggplot(rare, aes(t_uvig, expected_clusters_maotau)) +
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = rich$Chao1_abundance - rich$Chao1_se, ymax = rich$Chao1_abundance + rich$Chao1_se,
           fill = "#C26A1B", alpha = 0.13) +
  annotate("segment", x = -Inf, xend = Inf, y = rich$Chao1_abundance, yend = rich$Chao1_abundance,
           linetype = "22", linewidth = 0.4, colour = "#C26A1B") +
  geom_ribbon(aes(ymin = perm_lo95, ymax = perm_hi95), fill = "grey72", alpha = 0.55) +
  geom_line(linewidth = 0.55, colour = "grey15") +
  annotate("text", x = 120, y = rich$Chao1_abundance + 58, hjust = 0, size = 1.95,
           colour = "#8C4A12",
           label = sprintf("Chao1 %s \u00b1 %.0f lineages", format(round(rich$Chao1_abundance),
                           big.mark = ",", trim = TRUE), rich$Chao1_se)) +
  annotate("text", x = 3150, y = 400, hjust = 1, size = 1.95, colour = "grey10",
           label = sprintf("observed %d (%.0f%% of Chao1)", rich$S_obs_clusters,
                           100 * rich$completeness_obs_over_Chao1)) +
  annotate("label", x = 130, y = 1120, hjust = 0, vjust = 1, size = 1.82, lineheight = 1.14,
           colour = "grey15", fill = alpha("white", 0.86),
           label.padding = unit(0.9, "mm"), label = red_txt) +
  scale_x_continuous(breaks = seq(0, 3000, 1000), labels = label_comma(), expand = expansion(0)) +
  scale_y_continuous(breaks = seq(0, 1400, 200), expand = expansion(0)) +
  coord_cartesian(xlim = c(0, 3200), ylim = c(0, 1440), clip = "off") +
  labs(title = "About half the lineages have not been seen yet",
       subtitle = paste0("Mao-tau accumulation over the ",
                         format(rich$n_uvig, big.mark = ",", trim = TRUE),
                         " carrier genomes; grey band, 95% of\n200 seeded permutations. Still rising ",
                         "at ", sprintf("%.1f", rich$new_clusters_per_100_uvig_goodturing),
                         " new lineages per 100\nfurther genomes, so the breadth is a floor. Five ",
                         "lineages known\nonly from vMAGs have no genome identifier, so the curve\n",
                         "runs over 650 of the 655."),
       x = "Carrier genomes sampled", y = "Independent lineages", tag = "D") +
  theme_f1 +
  theme(plot.tag.position = TAG_POS, plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# E  The breadth is many locally confined lineages, not a few global ones
#    E94: habitat labels shuffled across samples, 2,000 permutations, seed 20261226.
#    The file carries two blocks separated by a '#' line; both are read by key.
# ==============================================================================
e94 <- readLines(file.path(EXPL, "E94_Cluster_Habitat_Confinement.tsv"))
e94_tab <- function(key, cols) {
  rows <- grep(paste0("^", key, "\t"), e94, value = TRUE)
  m <- do.call(rbind, strsplit(rows, "\t", fixed = TRUE))
  d <- as_tibble(as.data.frame(m, stringsAsFactors = FALSE))
  names(d) <- c("key", cols)[seq_len(ncol(d))]
  d
}
conf <- e94_tab("clusters_in_2plus_samples",
                c("n_clusters", "obs_single_habitat", "pct_obs", "null_mean", "pct_null",
                  "null_sd", "null_max", "z", "n_perm_ge_obs", "n_perm",
                  "median_samples_per_cluster", "max_samples_per_cluster")) %>%
  mutate(across(-key, as.numeric))
span <- e94_tab("multi_locus_clusters_habitat_span", c("n_habitats_spanned", "n_clusters")) %>%
  mutate(across(-key, as.numeric))
stopifnot(nrow(conf) == 1, nrow(span) >= 4)

pSpan <- ggplot(span, aes(factor(n_habitats_spanned), n_clusters)) +
  geom_col(width = 0.66, fill = "#2A8C82", colour = "grey30", linewidth = 0.25) +
  geom_text(aes(label = n_clusters), vjust = -0.35, size = 2.0, colour = "grey15") +
  annotate("label", x = 2.45, y = 205, hjust = 0, vjust = 1, size = 1.85, lineheight = 1.16,
           colour = "grey15", fill = alpha("white", 0.9),
           label.padding = unit(1.0, "mm"),
           label = sprintf(paste0("Of the %d lineages in \u2265 2 samples,\n",
                                  "%d (%.0f%%) sit in one habitat.\n",
                                  "Shuffling habitat across samples\ngives %.1f (%.0f%%); z = %.1f, and\n",
                                  "%d of %s permutations reach\nthe observed value."),
                           conf$n_clusters, conf$obs_single_habitat, conf$pct_obs,
                           conf$null_mean, conf$pct_null, conf$z, conf$n_perm_ge_obs,
                           format(conf$n_perm, big.mark = ",", trim = TRUE))) +
  scale_y_continuous(expand = expansion(0)) +
  coord_cartesian(ylim = c(0, 245), clip = "off") +
  labs(title = "Breadth is many local lineages, not a few global ones",
       subtitle = paste0("Habitats spanned by each lineage seen in more than one\nsample and ",
                         "carrying a habitat call (n = ", sum(span$n_clusters), " lineages). The\n",
                         "shuffle breaks the sample-habitat link but not the\nsequencing-project ",
                         "structure, so this shows the redundancy\nis local, not that these lineages ",
                         "could not live elsewhere."),
       x = "Habitats a lineage was found in", y = "Lineages", tag = "E") +
  theme_f1 +
  theme(panel.grid.major.x = element_blank(),
        plot.tag.position = TAG_POS, plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# F  What the domains structurally are
#    Export_Signal_Cluster_Decomposition_2026.tsv is one row per mmseqs85 cluster
#    (655 rows), carrying the ESMFold/Foldseek fold call for that cluster. The
#    file's own lactamase_fold column is TRUE for exactly the Class A and Class C
#    rows (62 + 49 = 111), so the beta-lactamase slice is read off the same column
#    the export-signal module published, not re-derived here.
#    Two things the panel must carry and does, in the subtitle: Low_confidence_model
#    is a model-quality category rather than a seventh fold, and only 415 of the
#    655 calls clear the project's own margin for an unambiguous call.
# ==============================================================================
dec <- read_tsv(file.path(EXPO, "Export_Signal_Cluster_Decomposition_2026.tsv"),
                show_col_types = FALSE)
cov1 <- read_tsv(file.path(EXPL, "E01_Annotation_Coverage.tsv"), show_col_types = FALSE) %>%
  filter(unit == "one_random_per_cluster", column == "fold_call_clear[==True]")
stopifnot(nrow(dec) == 655, nrow(cov1) == 1)
stopifnot(sum(dec$lactamase_fold) == 111)

FOLD_LAB <- c("PBP_transpeptidase_fold"   = "PBP transpeptidase",
              "Family_VIII_esterase_fold" = "family VIII esterase",
              "DD_peptidase_R61_fold"     = "DD-peptidase R61",
              "Class_A_lactamase_fold"    = "class A \u03b2-lactamase",
              "Class_C_lactamase_fold"    = "class C \u03b2-lactamase",
              "Low_confidence_model"      = "low-confidence model",
              "D_aminopeptidase_fold"     = "D-aminopeptidase")
stopifnot(all(dec$fold_call %in% names(FOLD_LAB)))
fc <- dec %>% count(fold_call, name = "n") %>%
  mutate(lab = factor(FOLD_LAB[fold_call], levels = rev(unname(FOLD_LAB))),
         is_bla = fold_call %in% c("Class_A_lactamase_fold", "Class_C_lactamase_fold"),
         pct = 100 * n / nrow(dec))
stopifnot(sum(fc$n) == 655)
N_BLA <- sum(fc$n[fc$is_bla])

pFold <- ggplot(fc, aes(n, lab, fill = is_bla)) +
  geom_col(width = 0.66, colour = "grey35", linewidth = 0.22) +
  geom_text(aes(x = n + 4, label = sprintf("%d  (%.1f%%)", n, pct)),
            hjust = 0, size = 1.9, colour = "grey15") +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#C8C8C8"), guide = "none") +
  scale_x_continuous(breaks = seq(0, 200, 50), expand = expansion(0)) +
  coord_cartesian(xlim = c(0, 262), clip = "off") +
  labs(title = sprintf("A \u03b2-lactamase fold in %d of the %d lineages", N_BLA, nrow(dec)),
       subtitle = paste0("Structural fold of each mmseqs85 lineage, from its ESMFold model against ",
                         "the Foldseek reference set. The two \u03b2-lactamase\nfolds are ",
                         "crimson; everything else is a transpeptidase, esterase or peptidase fold. ",
                         "Two caveats travel with this panel:\nlow-confidence model is a model-",
                         "quality flag, not a seventh fold, and only ", cov1$n_informative, " of the ",
                         nrow(dec), " calls clear the project's\nown margin for an unambiguous ",
                         "assignment (top minus runner-up qTM \u2265 0.05), so the split between ",
                         "neighbouring folds\nis softer than the bars imply."),
       x = "Independent lineages (mmseqs85)", y = NULL, tag = "F") +
  theme_f1 +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 6.8, hjust = 0.22),
        plot.tag.position = TAG_POS, plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# Export
# ==============================================================================
save_fig <- function(fig, stem, h, w = 183) {
  ggsave(paste0(stem, ".pdf"), fig, width = w, height = h, units = "mm",
         device = cairo_pdf, family = "Arial")
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(paste0(stem, ".tiff"), fig, width = w, height = h, units = "mm",
           dpi = 300, device = ragg::agg_tiff, compression = "lzw")
  } else {
    ggsave(paste0(stem, ".tiff"), fig, width = w, height = h, units = "mm",
           dpi = 300, compression = "lzw")
  }
  cat("Written:", stem, "{.pdf,.tiff}\n")
}

# ==============================================================================
# Assembly
#    Inner tags are blanked before wrapping so each wrapper prints one letter.
# ==============================================================================
row1 <- pCasc + pGate + plot_layout(widths = c(1.06, 1.00))
row3 <- pRare + pSpan + plot_layout(widths = c(0.98, 1.00))

fig1 <- wrap_plots(row1, pBase, row3, pFold, ncol = 1,
                   heights = c(1.00, 0.80, 0.94, 0.56))

save_fig(fig1, file.path(OUT, "Fig1_Fold_Breadth_And_Curation"), h = 236)
