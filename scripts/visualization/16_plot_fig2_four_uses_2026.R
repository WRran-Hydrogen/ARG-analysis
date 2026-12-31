#!/usr/bin/env Rscript
# ==============================================================================
# Figure 2 - the four ways viruses use the SBL fold (183 mm wide)
#
#   A  Census of the usage classes at two units: curated loci and independent
#      mmseqs85 lineages. Drawn at both because three of the classes collapse
#      under dereplication and a locus-level panel alone would overstate them.
#   B  Does the protein carry a way out of the cell? Subcellular fate of every
#      class (DeepTMHMM 1.0 + PEFT-SP consensus), stacked so that the two
#      definitions used in the text are readable off the same bar:
#        cleaved signal peptide  = lipoprotein + Sec/SPI secreted
#        any export / membrane   = those two + signal anchor + membrane TM
#      The multidomain PBPs are signalled but not cleaved, i.e. membrane
#      anchored, which is the real topology of a PBP.
#   C  The classes are not circular. Inside the single-domain class, where
#      there is no co-domain for either caller to read, loci with an export
#      signal sit next to virion-structure genes three times less often.
#      Neighbouring ORFs are a channel the protein sequence does not touch.
#   D  Fusion-partner repertoire, at locus and lineage level.
#
# Inputs : results/reanalysis_2026/09_revision_panels_2026/export_signal/*.tsv
#          results/reanalysis_2026/06_structure_and_ecology/*.tsv
#          exploratory_2026/tables/E03_*.tsv
# Output : figures/main_2026/Fig2_Four_Uses_Of_The_Fold.{pdf,tiff}
# Usage  : Rscript scripts/visualization/16_plot_fig2_four_uses_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(forcats); library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
EXP  <- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026/export_signal")
ECO  <- file.path(BASE, "results/reanalysis_2026/06_structure_and_ecology")
EXPL <- file.path(BASE, "exploratory_2026/tables")
OUT  <- file.path(BASE, "figures/main_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(script_dir, "sbl_palette_2026.R"))

# ---- shared look -------------------------------------------------------------------------------
# House minimum type size is 6 pt (fig4_common_2026.R); nothing here goes below 6.2.
theme_f2 <- theme_bw(base_size = 7.2) +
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
        legend.title      = element_text(size = 6.4, face = "bold"),
        plot.title       = element_text(size = 7.5, face = "bold", margin = margin(b = 1.6)),
        plot.subtitle    = element_text(size = 6.2, colour = "grey28", margin = margin(b = 2.4),
                                        lineheight = 0.98),
        plot.tag         = element_text(size = 11, face = "bold", colour = "black", hjust = 0, vjust = 1))

# Usage classes, in the order the text introduces them, with the palette's own colours.
CLASS_ORDER <- c("Predicted beta-lactamase", "Tail-protein fusion", "SLH/lysin-domain fusion",
                 "Multidomain PBP", "Single-domain SBL")
CLASS_LAB <- c("Predicted beta-lactamase" = "Predicted \u03b2-lactamase",
               "Tail-protein fusion"      = "Tail-protein fusion",
               "SLH/lysin-domain fusion"  = "SLH/lysin-domain fusion",
               "Multidomain PBP"          = "Multidomain PBP",
               "Single-domain SBL"        = "Single-domain SBL")
CLASS_COL <- setNames(unname(STATE_COL[c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion",
                                         "Complete_PBP", "SBL_only")]), CLASS_ORDER)
cls_f <- function(x) factor(CLASS_LAB[x], levels = rev(unname(CLASS_LAB[CLASS_ORDER])))
stars <- function(q) ifelse(is.na(q), "", ifelse(q < 1e-3, "***", ifelse(q < 0.01, "**",
                     ifelse(q < 0.05, "*", "n.s."))))

# Subcellular fate. Sequential blues for everything that carries an export or membrane signal,
# neutral greys for what does not, so the two bracketed definitions in panel B read off the ramp
# and no hue collides with the architecture colours (crimson / blue / green / purple).
FATE_LEVELS <- c("Lipoprotein", "Secreted (Sec/SPI)", "Signal anchor", "Membrane TM",
                 "Cytoplasmic globular", "Unresolved")
FATE_COL <- c("Lipoprotein" = "#08519C", "Secreted (Sec/SPI)" = "#3182BD",
              "Signal anchor" = "#6BAED6", "Membrane TM" = "#BDD7E7",
              "Cytoplasmic globular" = "#8C8C8C", "Unresolved" = "#E3E3E3")

# ==============================================================================
# A  Census of the usage classes at two units
#
# The result tables carry eight architecture classes; the manuscript shows five.
# The pooling is not invented here - it is the pooling the authoritative export-signal
# table already uses - but it is asserted against that table below rather than trusted.
#   Verified hydrolytic SBL            -> Predicted beta-lactamase
#   Virion structure                   -> Tail-protein fusion
#   Cell-surface binding + Lysis / peptidoglycan hydrolysis -> SLH/lysin-domain fusion
#   Cell-wall synthesis (PBP)          -> Multidomain PBP
#   SBL domain only                    -> Single-domain SBL
#   Other fusion + Signalling / sensor -> not discussed (counted in the subtitle)
# ==============================================================================
POOL <- c("Verified hydrolytic SBL"          = "Predicted beta-lactamase",
          "Virion structure"                 = "Tail-protein fusion",
          "Cell-surface binding"             = "SLH/lysin-domain fusion",
          "Lysis / peptidoglycan hydrolysis" = "SLH/lysin-domain fusion",
          "Cell-wall synthesis (PBP)"        = "Multidomain PBP",
          "SBL domain only"                  = "Single-domain SBL",
          "Other fusion"                     = "Other / sensor",
          "Signalling / sensor"              = "Other / sensor")

brd <- read_tsv(file.path(EXPL, "E02_Breadth_Redundancy.tsv"), show_col_types = FALSE) %>%
  filter(level == "architecture_class", scope %in% c("all", "nr85_rep")) %>%
  select(scope, architecture_class = group, n_loci)
stopifnot(setequal(brd$architecture_class, names(POOL)))

census <- brd %>%
  mutate(class_display = unname(POOL[architecture_class])) %>%
  group_by(class_display, scope) %>% summarise(n = sum(n_loci), .groups = "drop") %>%
  pivot_wider(names_from = scope, values_from = n) %>%
  rename(n_loci = all, n_lineages = nr85_rep)

# The pooled lineage counts must reproduce, class for class, the n of the independently
# written export-signal table; if a class is ever re-pooled upstream this stops the figure.
chk <- read_tsv(file.path(EXP, "Export_Signal_By_Class_2026.tsv"), show_col_types = FALSE) %>%
  filter(unit == "nr85_rep") %>%
  transmute(class_display = sub(" \\(supplement\\)$", "", class_display), n) %>%
  mutate(class_display = ifelse(class_display == "Other / sensor", "Other / sensor", class_display))
stopifnot(nrow(inner_join(census, chk, by = "class_display")) == nrow(chk))
stopifnot(with(inner_join(census, chk, by = "class_display"), all(n_lineages == n)))

cen <- census %>% filter(class_display %in% CLASS_ORDER) %>%
  mutate(cls = cls_f(class_display),
         pct_lineages = 100 * n_lineages / sum(census$n_lineages),
         collapse = n_loci / n_lineages)
other <- census %>% filter(class_display == "Other / sensor")

cen_long <- cen %>%
  pivot_longer(c(n_loci, n_lineages), names_to = "unit", values_to = "n") %>%
  mutate(unit = factor(ifelse(unit == "n_loci", "curated loci", "independent lineages (nr85)"),
                       levels = c("curated loci", "independent lineages (nr85)")))

A_XMAX <- 1e5   # log decade beyond the data, to hold the two annotation columns
pA <- ggplot(cen_long, aes(n, cls)) +
  geom_line(aes(group = cls), linewidth = 0.5, colour = "grey60") +
  geom_point(aes(fill = unit, size = unit), shape = 21, colour = "grey25", stroke = 0.3) +
  geom_text(data = cen, aes(x = 4200, y = cls, label = sprintf("%.0f%%", pct_lineages)),
            inherit.aes = FALSE, hjust = 0.5, size = 1.95, colour = "grey15") +
  geom_text(data = cen, aes(x = 24000, y = cls, label = sprintf("%.0f\u00d7", collapse)),
            inherit.aes = FALSE, hjust = 0.5, size = 1.95, colour = "grey15") +
  annotate("segment", x = 2300, xend = 2300, y = 0.45, yend = 5.75,
           linewidth = 0.3, colour = "grey75") +
  annotate("text", x = 4200, y = 5.62, hjust = 0.5, vjust = 0, size = 1.85, lineheight = 0.95,
           fontface = "bold", colour = "grey25", label = "share of\nlineages") +
  annotate("text", x = 24000, y = 5.62, hjust = 0.5, vjust = 0, size = 1.85, lineheight = 0.95,
           fontface = "bold", colour = "grey25", label = "loci per\nlineage") +
  scale_fill_manual(values = c("curated loci" = "#E0E0E0",
                               "independent lineages (nr85)" = "#4A4A4A"), name = NULL) +
  scale_size_manual(values = c("curated loci" = 1.5, "independent lineages (nr85)" = 1.9),
                    name = NULL) +
  scale_x_log10(breaks = c(10, 30, 100, 300, 1000), labels = c("10", "30", "100", "300", "1000"),
                expand = expansion(0)) +
  coord_cartesian(xlim = c(5, A_XMAX), ylim = c(0.4, 6.05), clip = "off") +
  labs(title = "Four ways of using the fold, and a bare domain",
       subtitle = paste0("Each class at both units it can honestly be counted in. Two classes are ",
                         "almost entirely clonal expansion:\ntail-protein fusions and SLH/lysin ",
                         "fusions shrink 22- and 26-fold when every mmseqs85 lineage is\ncounted ",
                         "once, so a locus-level panel would overstate them. ", other$n_loci,
                         " further loci (", other$n_lineages, " lineages) are\nother fusions or ",
                         "sensors and are not discussed here."),
       x = "Count (log scale)", y = NULL, tag = "A") +
  guides(fill = guide_legend(nrow = 1), size = guide_legend(nrow = 1)) +
  theme_f2 +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 6.8, hjust = 0.27),
        legend.position = "bottom", legend.margin = margin(t = -2, b = 0),
        legend.box.spacing = unit(1.2, "mm"),
        plot.tag.position = c(0.002, 0.995), plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# B  Subcellular fate per usage class
# ==============================================================================
byc <- read_tsv(file.path(EXP, "Export_Signal_By_Class_2026.tsv"), show_col_types = FALSE) %>%
  filter(unit == "nr85_rep", class_display %in% CLASS_ORDER)

stopifnot(nrow(byc) == length(CLASS_ORDER))
# The two definitions are sums of the fate columns; assert it rather than trust it.
stopifnot(all(byc$n_export_signal == byc$n_Lipoprotein + byc$n_Secreted_SPI +
                byc$n_Signal_anchor + byc$n_Membrane_TM))
stopifnot(all(byc$n_cleaved_sp == byc$n_Lipoprotein + byc$n_Secreted_SPI))

fate <- byc %>%
  transmute(cls = cls_f(class_display), n, pct_export_signal, pct_cleaved_sp, q_BH_export,
            Lipoprotein = n_Lipoprotein, `Secreted (Sec/SPI)` = n_Secreted_SPI,
            `Signal anchor` = n_Signal_anchor, `Membrane TM` = n_Membrane_TM,
            `Cytoplasmic globular` = n_Cytoplasmic_globular, Unresolved = n_Unresolved) %>%
  pivot_longer(all_of(FATE_LEVELS), names_to = "fate", values_to = "k") %>%
  group_by(cls) %>% mutate(pct = 100 * k / sum(k)) %>% ungroup() %>%
  mutate(fate = factor(fate, levels = FATE_LEVELS))

# The y-axis label carries n, so the right-hand column holds only the two definitions.
fate <- fate %>%
  mutate(cls_n = factor(sprintf("%s  (%d)", as.character(cls), n),
                        levels = unique(sprintf("%s  (%d)", as.character(cls), n)[order(cls)])))
fate_ann <- fate %>% distinct(cls_n, pct_export_signal, pct_cleaved_sp, q_BH_export)

# The annotation columns live inside the panel (x > 100, no x break drawn there) rather than in the
# plot margin: margin-drawn text clips silently at print size, in-panel text cannot.
X_RULE <- 104; X_EXP <- 115; X_CLV <- 139; X_MAX <- 152

pB <- ggplot(fate, aes(pct, cls_n, fill = fate)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.18, position = position_stack(reverse = TRUE)) +
  geom_text(data = fate_ann, aes(x = X_EXP, y = cls_n,
                                 label = sprintf("%.0f%% %s", pct_export_signal, stars(q_BH_export))),
            inherit.aes = FALSE, hjust = 0.5, size = 1.95, colour = "grey15") +
  geom_text(data = fate_ann, aes(x = X_CLV, y = cls_n, label = sprintf("%.0f%%", pct_cleaved_sp)),
            inherit.aes = FALSE, hjust = 0.5, size = 1.95, colour = "grey15") +
  annotate("segment", x = X_RULE, xend = X_RULE, y = 0.45, yend = 5.75,
           linewidth = 0.3, colour = "grey75") +
  annotate("text", x = X_EXP, y = 5.62, hjust = 0.5, vjust = 0, size = 1.85, lineheight = 0.95,
           fontface = "bold", colour = "grey25", label = "export or\nmembrane") +
  annotate("text", x = X_CLV, y = 5.62, hjust = 0.5, vjust = 0, size = 1.85, lineheight = 0.95,
           fontface = "bold", colour = "grey25", label = "cleaved\nsignal") +
  scale_fill_manual(values = FATE_COL, name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%"),
                     expand = expansion(0)) +
  coord_cartesian(xlim = c(0, X_MAX), ylim = c(0.4, 6.05), clip = "off") +
  labs(title = "Does the protein carry a way out of the cell?",
       subtitle = paste0("One representative per mmseqs85 lineage (n in brackets); DeepTMHMM 1.0 + ",
                         "PEFT-SP consensus.\nThe two definitions used in the text are sums of these ",
                         "fates: the first four, and the first two.\nStars: BH q of the broad definition ",
                         "against the pooled other classes. The multidomain PBPs are\nsignalled but not ",
                         "cleaved \u2014 membrane anchored, which is the real topology of a PBP."),
       x = "Representatives of the class", y = NULL, tag = "B") +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_f2 +
  theme(panel.grid.major.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(t = -2, b = 0),
        legend.box.spacing = unit(1.2, "mm"),
        plot.tag.position = c(0.002, 0.995),
        plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# C  The orthogonal channel: neighbouring ORFs, inside the single-domain class
# ==============================================================================
ctx <- read_tsv(file.path(EXP, "Export_Signal_Context_Orthogonal_2026.tsv"), show_col_types = FALSE)
c2 <- ctx %>% filter(block == "C2_export_vs_context", unit == "nr85_rep",
                     class_display == "Single-domain SBL", channel == "virion_structure")
c3 <- ctx %>% filter(block == "C3_export_vs_context_CMH", unit == "nr85_rep",
                     channel == "virion_structure")
stopifnot(nrow(c2) == 1, nrow(c3) == 1)

dC <- tibble(k = factor(c("export signal", "no export signal"),
                        levels = c("export signal", "no export signal")),
             pct = c(c2$pct_context_given_export, c2$pct_context_given_no_export),
             n   = c(c2$n_export_signal, c2$n_no_export_signal))

pC <- ggplot(dC, aes(k, pct, fill = k)) +
  geom_col(width = 0.54, colour = "grey35", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f%%\nn = %d", pct, n)), vjust = -0.28, size = 2.0,
            lineheight = 0.95, colour = "grey15") +
  annotate("text", x = 1.5, y = 36.5, size = 1.95, lineheight = 1.05, colour = "grey20",
           label = sprintf("OR = %.2f, Fisher p = %s\nclass-stratified CMH:\nOR = %.2f, p = %s",
                           c2$OR, format.pval(c2$p_value, digits = 2),
                           c3$OR, format.pval(c3$p_value, digits = 2))) +
  scale_fill_manual(values = c("export signal" = "#3182BD", "no export signal" = "#DDDDDD"),
                    guide = "none") +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(0)) +
  coord_cartesian(ylim = c(0, 44), clip = "off") +
  labs(title = "The classes are not circular",
       subtitle = paste0("Single-domain SBL only, where no co-domain\ncan be read by either caller. ",
                         "The denominator is\n410 of the 413 lineages in panel B: three have no\n",
                         "parsable neighbouring ORF."),
       x = NULL, y = "% with virion-structure genes next door", tag = "C") +
  theme_f2 +
  theme(panel.grid.major.x = element_blank(),
        plot.tag.position = c(0.002, 0.995),
        plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# Assemble (filled in once panels A and D are wired)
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
# D  What the fold is actually fused to
#
# E03_Fusion_Partner_Catalogue.tsv, one row per Pfam partner accession. The cut is
# n_loci >= 6, which falls in a clear gap: the next partners down are a six-way
# tie at 4 loci, so a "top 15" would have picked an arbitrary member of that tie.
# The bar is n_nr85, independent lineages, because that is the unit the methods
# document requires for group-level statements; n_loci and loci per lineage are
# printed beside it so the clonality is visible rather than hidden by the bar.
# The catalogue stores no single usage class per partner - architecture_classes is
# a semicolon-joined string with embedded counts - so the colour is the partner's
# majority usage class, parsed from that string under the same 8 -> 5 pooling used
# in panel A. The rule is stated here because no file in the repo states it.
# ==============================================================================
fp <- read_tsv(file.path(EXPL, "E03_Fusion_Partner_Catalogue.tsv"), show_col_types = FALSE) %>%
  filter(n_loci >= 6)
stopifnot(nrow(fp) == 13, all(!is.na(fp$n_nr85)))
# the subtitle names the size of the tie just below the cut, so assert it
tie <- read_tsv(file.path(EXPL, "E03_Fusion_Partner_Catalogue.tsv"), show_col_types = FALSE)
stopifnot(sum(tie$n_loci == 4) == 6, min(fp$n_loci) == 6)

majority_class <- function(s) {
  vapply(strsplit(s, ";", fixed = TRUE), function(parts) {
    acc <- sub("\\(\\d+\\)$", "", parts)
    k   <- as.numeric(sub("^.*\\((\\d+)\\)$", "\\1", parts))
    stopifnot(all(acc %in% names(POOL)))
    pooled <- tapply(k, unname(POOL[acc]), sum)
    names(pooled)[which.max(pooled)]
  }, character(1))
}
fp <- fp %>%
  mutate(class_display = majority_class(architecture_classes),
         plab = factor(sprintf("%s  %s", name, acc),
                       levels = rev(sprintf("%s  %s", name, acc))),
         cls  = factor(ifelse(class_display %in% CLASS_ORDER, CLASS_LAB[class_display],
                              "Other fusion"),
                       levels = c(unname(CLASS_LAB[CLASS_ORDER]), "Other fusion")))
D_COL <- c(setNames(unname(CLASS_COL[CLASS_ORDER]), unname(CLASS_LAB[CLASS_ORDER])),
           "Other fusion" = unname(STATE_COL[["Other"]]))

D_LOCI <- 168   # annotation columns inside the panel, past the last break
D_CLON <- 212
D_MOD  <- 258
D_END  <- 470
pD <- ggplot(fp, aes(n_nr85, plab, fill = cls)) +
  geom_col(width = 0.66, colour = "grey35", linewidth = 0.22) +
  annotate("segment", x = 158, xend = 158, y = 0.4, yend = 14.3,
           linewidth = 0.3, colour = "grey70") +
  geom_text(aes(x = D_LOCI, label = format(n_loci, big.mark = ",", trim = TRUE)),
            hjust = 1, size = 1.9, colour = "grey10") +
  geom_text(aes(x = D_CLON, label = sprintf("%.1f", loci_per_cluster)),
            hjust = 1, size = 1.9, colour = "grey10") +
  geom_text(aes(x = D_MOD, label = module), hjust = 0, size = 1.8, colour = "grey35") +
  annotate("text", x = D_LOCI, y = 13.9, label = "loci", hjust = 1, size = 1.8,
           fontface = "bold", colour = "grey20") +
  annotate("text", x = D_CLON, y = 13.9, label = "per lineage", hjust = 1, size = 1.8,
           fontface = "bold", colour = "grey20") +
  annotate("text", x = D_MOD, y = 13.9, label = "curated module", hjust = 0, size = 1.8,
           fontface = "bold", colour = "grey20") +
  scale_fill_manual(values = D_COL, name = NULL, drop = TRUE) +
  scale_x_continuous(breaks = seq(0, 150, 50), expand = expansion(0)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.3))) +
  coord_cartesian(xlim = c(0, D_END), clip = "off") +
  labs(title = "What the fold is fused to",
       subtitle = paste0("Every Pfam partner domain seen in at least 6 curated loci (the next ",
                         "partners down are a six-way tie at 4). Bars are\nindependent lineages, ",
                         "the unit group-level claims are made on; beside them the locus count and ",
                         "loci per lineage, which\nis where the four uses differ most. The ",
                         "transpeptidase partner of the multidomain PBPs is both the commonest and ",
                         "the\nleast clonal; the S-layer homology domain is 165 loci in a single ",
                         "lineage. Colour is the partner's majority usage class, which\nis not ",
                         "always its curated module: the glycine-rich linker and the endolysin are ",
                         "both carried mostly by tail-protein fusions."),
       x = "Independent lineages (nr85)", y = NULL, tag = "D") +
  guides(fill = guide_legend(nrow = 1)) +
  theme_f2 +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 6.1, colour = "grey15"),
        axis.title.x = element_text(size = 6.8, hjust = 0.14),
        legend.position = "bottom", legend.margin = margin(t = -2, b = 0),
        legend.box.spacing = unit(1.2, "mm"),
        plot.tag.position = c(0.002, 0.995), plot.margin = margin(4, 3, 2, 3))

# ==============================================================================
# Assembly
# ==============================================================================
row_bc <- pB + pC + plot_layout(widths = c(1.72, 1.00))
fig2 <- wrap_plots(pA, row_bc, pD, ncol = 1, heights = c(0.86, 1.00, 1.08))

save_fig(fig2, file.path(OUT, "Fig2_Four_Uses_Of_The_Fold"), h = 208)
