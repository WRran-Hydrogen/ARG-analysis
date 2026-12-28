#!/usr/bin/env Rscript
# ==============================================================================
# A compact export-signal panel, sized to be dropped into Figure 2 as one more row
# (183 x 58 mm, PDF + TIFF 300 dpi). It is written to its own file and touches no
# existing Figure 2 asset; the full version of the same evidence, with the
# subcellular-fate breakdown and the 655-lineage decomposition, is FigS_Export_Signal
# (11_plot_figS_export_signal_2026.R).
#
#   left   Does the protein carry a way out of the cell? Two definitions per usage
#          class: any export or membrane signal (broad) and a cleaved signal peptide
#          (narrow). The two have to be shown together, because the multidomain PBPs
#          are almost all signalled and almost none of it is cleaved -- they are
#          membrane-anchored, not secreted.
#   right  The check that the classes are not circular. The usage class and the export
#          call both read the protein; the neighbouring ORFs are other genes. Inside
#          the single-domain class, where there is no co-domain to read, loci with an
#          export signal sit next to virion-structure genes three times less often.
#
# Inputs : results/reanalysis_2026/09_revision_panels_2026/export_signal/*.tsv
# Output : figures/main_2026/Fig2_Export_Signal_Panel.{pdf,tiff}
# Usage  : Rscript scripts/visualization/14_plot_fig2_export_signal_panel_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(forcats)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
IN <- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026/export_signal")
OUT <- file.path(BASE, "figures/main_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(script_dir, "sbl_palette_2026.R"))

CLASS_ORDER <- c("Predicted beta-lactamase", "Tail-protein fusion", "SLH/lysin-domain fusion",
                 "Multidomain PBP", "Single-domain SBL")
CLASS_LAB <- c("Predicted beta-lactamase" = "Predicted \u03b2-lactamase", "Tail-protein fusion" = "Tail-protein fusion",
               "SLH/lysin-domain fusion" = "SLH/lysin-domain fusion", "Multidomain PBP" = "Multidomain PBP",
               "Single-domain SBL" = "Single-domain SBL")
CLASS_COL <- setNames(unname(STATE_COL[c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion",
                                         "Complete_PBP", "SBL_only")]), CLASS_ORDER)
base_theme <- theme_bw(base_size = 7.2) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 6.2, colour = "grey25"),
        legend.key.size = unit(3.2, "mm"), legend.text = element_text(size = 6.2),
        legend.title = element_text(size = 6.4),
        axis.text = element_text(size = 6.2), axis.title = element_text(size = 6.8))
stars <- function(q) ifelse(is.na(q), "", ifelse(q < 1e-3, "***", ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", "n.s."))))

byc <- read_tsv(file.path(IN, "Export_Signal_By_Class_2026.tsv"), show_col_types = FALSE) %>%
  filter(unit == "nr85_rep", class_display %in% CLASS_ORDER)
ctx <- read_tsv(file.path(IN, "Export_Signal_Context_Orthogonal_2026.tsv"), show_col_types = FALSE)

# ---- left: the two definitions, per class ------------------------------------------------------
dl <- byc %>%
  transmute(cls = factor(CLASS_LAB[class_display], levels = rev(unname(CLASS_LAB[CLASS_ORDER]))),
            n, `any export / membrane signal` = pct_export_signal, `cleaved signal peptide` = pct_cleaved_sp,
            ann = sprintf("n = %d  %s", n, stars(q_BH_export))) %>%
  pivot_longer(3:4, names_to = "definition", values_to = "pct") %>%
  mutate(definition = factor(definition, levels = c("any export / membrane signal", "cleaved signal peptide")))
pL <- ggplot(dl, aes(pct, cls, fill = definition)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), position = position_dodge(width = 0.72),
            hjust = -0.14, size = 1.9, colour = "grey20") +
  geom_text(data = distinct(dl, cls, ann), aes(x = 118, y = cls, label = ann), inherit.aes = FALSE,
            hjust = 0, size = 1.9, colour = "grey30") +
  scale_fill_manual(values = c("any export / membrane signal" = "#3182BD",
                               "cleaved signal peptide" = "#08519C"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 142), expand = expansion(0),
                     labels = function(x) ifelse(x <= 100, paste0(x, "%"), "")) +
  labs(title = "Does the protein carry a way out of the cell?",
       subtitle = "nr85 representatives; DeepTMHMM 1.0 + PEFT-SP consensus.\nStars: BH q of the broad definition against the pooled other classes.\nThe multidomain PBPs are signalled but not cleaved -- membrane-anchored,\nwhich is the real topology of a PBP.",
       x = "representatives of the class", y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
                     panel.border = element_blank(), axis.line.x = element_line(linewidth = 0.3, colour = "grey30")) +
  guides(fill = guide_legend(nrow = 1))

# ---- right: the orthogonal check inside the single-domain class ---------------------------------
c2 <- ctx %>% filter(block == "C2_export_vs_context", unit == "nr85_rep",
                     class_display == "Single-domain SBL", channel == "virion_structure") %>% slice(1)
c3 <- ctx %>% filter(block == "C3_export_vs_context_CMH", unit == "nr85_rep", channel == "virion_structure") %>% slice(1)
dr <- tibble(k = factor(c("export signal", "no export signal"), levels = c("export signal", "no export signal")),
             pct = c(c2$pct_context_given_export, c2$pct_context_given_no_export),
             n = c(c2$n_export_signal, c2$n_no_export_signal))
pR <- ggplot(dr, aes(k, pct, fill = k)) +
  geom_col(width = 0.56, colour = "grey35", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f%%\nn = %d", pct, n)), vjust = -0.3, size = 2.0, lineheight = 0.95) +
  annotate("text", x = 1.5, y = Inf, vjust = 1.25, size = 1.95, lineheight = 1.0, colour = "grey20",
           label = sprintf("OR = %.2f, Fisher p = %s\nclass-stratified CMH: OR = %.2f, p = %s",
                           c2$OR, format.pval(c2$p_value, digits = 2), c3$OR, format.pval(c3$p_value, digits = 2))) +
  scale_fill_manual(values = c("export signal" = "#3182BD", "no export signal" = "#DDDDDD"), guide = "none") +
  scale_y_continuous(limits = c(0, 46), expand = expansion(0), labels = function(x) paste0(x, "%")) +
  labs(title = "The classes are not circular",
       subtitle = "single-domain SBL only, where no\nco-domain can be read. Neighbouring\nORFs are a channel the protein\nsequence does not touch.",
       x = NULL, y = "% with virion-structure genes next door") +
  base_theme + theme(panel.grid.major.x = element_blank())

fig <- pL + pR + plot_layout(widths = c(1.9, 1))
ggsave(file.path(OUT, "Fig2_Export_Signal_Panel.pdf"), fig, width = 183, height = 68, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "Fig2_Export_Signal_Panel.tiff"), fig, width = 183, height = 68, units = "mm", dpi = 300, compression = "lzw")
cat("written: Fig2_Export_Signal_Panel.{pdf,tiff}\n")
