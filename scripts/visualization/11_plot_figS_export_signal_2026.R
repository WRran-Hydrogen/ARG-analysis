#!/usr/bin/env Rscript
# ==============================================================================
# Export signals of the viral SBL proteins (183 mm wide, PDF + TIFF at 300 dpi).
#
#   A  Predicted subcellular fate by usage class (DeepTMHMM 1.0 + PEFT-SP consensus,
#      Section 4.7 item 2), one stacked bar per class over the nr85 representatives,
#      with the share carrying any export / membrane signal and the share carrying a
#      cleaved signal peptide, and the BH q of each class against the pooled rest.
#   B  What the 655 mmseqs85 lineages are: usage class and ESMFold + Foldseek fold call,
#      so the "how many are really beta-lactamases" count is made on lineages.
#   C  The circularity check. The usage class and the export call both read the protein;
#      the neighbour genes read other ORFs. C left: the two channels ranked side by side
#      per class. C right: inside the single-domain class, where the co-domain channel is
#      silent, loci with an export signal sit next to virion-structure genes three times
#      less often (Fisher and class-stratified CMH in the panel).
#
# Inputs : results/reanalysis_2026/09_revision_panels_2026/export_signal/*.tsv
#          (61_export_signal_panel_2026.py)
# Output : figures/supplementary_2026/FigS_Export_Signal.{pdf,tiff}
# Usage  : Rscript scripts/visualization/11_plot_figS_export_signal_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(scales); library(forcats)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
IN <- file.path(BASE, "results/reanalysis_2026/09_revision_panels_2026/export_signal")
OUT <- file.path(BASE, "figures/supplementary_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(script_dir, "sbl_palette_2026.R"))

CLASS_ORDER <- c("Predicted beta-lactamase", "Tail-protein fusion", "SLH/lysin-domain fusion",
                 "Multidomain PBP", "Single-domain SBL", "Other / sensor (supplement)")
CLASS_LAB <- c("Predicted beta-lactamase" = "Predicted \u03b2-lactamase",
               "Tail-protein fusion" = "Tail-protein fusion",
               "SLH/lysin-domain fusion" = "SLH/lysin-domain fusion",
               "Multidomain PBP" = "Multidomain PBP",
               "Single-domain SBL" = "Single-domain SBL",
               "Other / sensor (supplement)" = "Other / sensor")
CLASS_COL <- c("Predicted beta-lactamase" = unname(STATE_COL[["Hydrolytic"]]),
               "Tail-protein fusion" = unname(STATE_COL[["Virion_fusion"]]),
               "SLH/lysin-domain fusion" = unname(STATE_COL[["Surface_lysis_fusion"]]),
               "Multidomain PBP" = unname(STATE_COL[["Complete_PBP"]]),
               "Single-domain SBL" = "#7F7F7F",
               "Other / sensor (supplement)" = "#BFBFBF")

LOC_ORDER <- c("Lipoprotein", "Secreted_SPI", "Signal_anchor", "Membrane_TM",
               "Cytoplasmic_globular", "Unresolved")
LOC_LAB <- c("Lipoprotein" = "Lipoprotein (SpII)", "Secreted_SPI" = "Secreted (SpI)",
             "Signal_anchor" = "Signal anchor", "Membrane_TM" = "Membrane TM",
             "Cytoplasmic_globular" = "Cytoplasmic", "Unresolved" = "Unresolved")
LOC_COL <- c("Lipoprotein" = "#08519C", "Secreted_SPI" = "#4292C6", "Signal_anchor" = "#9ECAE1",
             "Membrane_TM" = "#C6DBEF", "Cytoplasmic_globular" = "#F0F0F0", "Unresolved" = "#FFFFFF")

FOLD_ORDER <- c("Class_A_lactamase_fold", "Class_C_lactamase_fold", "PBP_transpeptidase_fold",
                "DD_peptidase_R61_fold", "Family_VIII_esterase_fold", "D_aminopeptidase_fold",
                "Low_confidence_model")
FOLD_LAB <- c("Class_A_lactamase_fold" = "class A \u03b2-lactamase", "Class_C_lactamase_fold" = "class C \u03b2-lactamase",
              "PBP_transpeptidase_fold" = "PBP transpeptidase", "DD_peptidase_R61_fold" = "DD-peptidase (R61)",
              "Family_VIII_esterase_fold" = "family VIII esterase", "D_aminopeptidase_fold" = "D-aminopeptidase",
              "Low_confidence_model" = "low-confidence model")
FOLD_COL <- c("Class_A_lactamase_fold" = "#B2182B", "Class_C_lactamase_fold" = "#D6604D",
              "PBP_transpeptidase_fold" = "#762A83", "DD_peptidase_R61_fold" = "#2166AC",
              "Family_VIII_esterase_fold" = "#4DAF4A", "D_aminopeptidase_fold" = "#A6761D",
              "Low_confidence_model" = "#D9D9D9")

theme_fig <- theme_bw(base_size = 7.2) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(linewidth = 0.25, colour = "grey90"),
        panel.border = element_rect(linewidth = 0.3, colour = "grey35"),
        axis.ticks = element_line(linewidth = 0.25),
        plot.title = element_text(size = 7.6, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 6.4, colour = "grey25"),
        legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = 6.2),
        legend.title = element_text(size = 6.4), legend.margin = margin(0, 0, 0, 0),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.3),
        strip.text = element_text(size = 6.6, face = "bold"))

star <- function(q) ifelse(is.na(q), "", ifelse(q < 1e-4, "***", ifelse(q < 1e-2, "**", ifelse(q < 0.05, "*", "n.s."))))

# ---- data ---------------------------------------------------------------------------------
cls <- read_tsv(file.path(IN, "Export_Signal_By_Class_2026.tsv"), show_col_types = FALSE) |>
  filter(unit == "nr85_rep")
clu <- read_tsv(file.path(IN, "Export_Signal_Cluster_Decomposition_2026.tsv"), show_col_types = FALSE)
ort <- read_tsv(file.path(IN, "Export_Signal_Context_Orthogonal_2026.tsv"), show_col_types = FALSE) |>
  filter(unit == "nr85_rep")

# ---- Panel A ------------------------------------------------------------------------------
longA <- cls |>
  select(class_display, n, starts_with("n_"), -n_qc_pass, -n_export_signal, -n_cleaved_sp) |>
  pivot_longer(cols = all_of(paste0("n_", LOC_ORDER)), names_to = "loc", values_to = "k") |>
  mutate(loc = factor(sub("^n_", "", loc), levels = rev(LOC_ORDER)),
         class_display = factor(class_display, levels = rev(CLASS_ORDER)),
         frac = k / n)

annA <- cls |>
  mutate(class_display = factor(class_display, levels = rev(CLASS_ORDER)),
         lab = sprintf("n = %d   export %.0f%%  (cleaved SP %.0f%%) %s",
                       n, pct_export_signal, pct_cleaved_sp, star(q_BH_export)))

pA <- ggplot(longA, aes(frac, class_display, fill = loc)) +
  geom_col(width = 0.68, colour = "grey30", linewidth = 0.22) +
  geom_text(data = annA, aes(x = 1.02, y = class_display, label = lab), inherit.aes = FALSE,
            hjust = 0, size = 2.05, colour = "grey15") +
  scale_fill_manual(values = LOC_COL, labels = LOC_LAB, breaks = LOC_ORDER, name = NULL,
                    guide = guide_legend(nrow = 1, reverse = FALSE)) +
  scale_x_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.58)),
                     breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  scale_y_discrete(labels = CLASS_LAB) +
  labs(title = "A   Predicted subcellular fate by usage class",
       subtitle = "nr85 representatives; DeepTMHMM 1.0 + PEFT-SP consensus; stars: BH q of export signal against the pooled other classes",
       x = "share of representatives", y = NULL) +
  theme_fig + theme(legend.position = "bottom", plot.margin = margin(1, 1, 1, 1))

# ---- Panel B ------------------------------------------------------------------------------
bB1 <- clu |>
  count(class_display) |>
  mutate(class_display = factor(class_display, levels = rev(CLASS_ORDER)),
         pct = 100 * n / sum(n), channel = "usage class")
bB2 <- clu |>
  count(fold_call) |>
  mutate(fold_call = factor(fold_call, levels = rev(FOLD_ORDER)),
         pct = 100 * n / sum(n))

pB1 <- ggplot(bB1, aes(n, class_display, fill = class_display)) +
  geom_col(width = 0.68, colour = "grey30", linewidth = 0.22) +
  geom_text(aes(label = sprintf("%d  (%.1f%%)", n, pct)), hjust = -0.08, size = 2.05, colour = "grey15") +
  scale_fill_manual(values = CLASS_COL, guide = "none") +
  scale_y_discrete(labels = CLASS_LAB) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.30))) +
  labs(title = sprintf("B   What the %d lineages are", nrow(clu)),
       subtitle = "one mmseqs85 cluster = one lineage\nusage class of the cluster representative", x = "lineages", y = NULL) +
  theme_fig + theme(plot.margin = margin(1, 1, 1, 1))

nl <- sum(clu$lactamase_fold, na.rm = TRUE)
nv <- sum(clu$resistance_evidence == "Verified_hydrolytic", na.rm = TRUE)
pB2 <- ggplot(bB2, aes(n, fold_call, fill = fold_call)) +
  geom_col(width = 0.68, colour = "grey30", linewidth = 0.22) +
  geom_text(aes(label = sprintf("%d  (%.1f%%)", n, pct)), hjust = -0.08, size = 2.05, colour = "grey15") +
  scale_fill_manual(values = FOLD_COL, guide = "none") +
  scale_y_discrete(labels = FOLD_LAB) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.34))) +
  labs(subtitle = sprintf("fold of the ESMFold model (Foldseek)\n%d of %d lineages (%.1f%%) take a \u03b2-lactamase fold",
                          nl, nrow(clu), 100 * nl / nrow(clu)),
       x = "lineages", y = NULL) +
  theme_fig + theme(plot.margin = margin(1, 1, 1, 1))

# ---- Panel C ------------------------------------------------------------------------------
c1 <- ort |> filter(block == "C1_context_separates_classes", channel == "virion_structure") |>
  transmute(class_display, value = pct, channel = "virion-structure genes next door\n(other ORFs: independent of the protein)")
c0 <- cls |> transmute(class_display, value = pct_export_signal,
                       channel = "export / membrane signal\n(the protein's own sequence)")
cC <- bind_rows(c0, c1) |>
  mutate(class_display = factor(class_display, levels = rev(CLASS_ORDER)))

pC1 <- ggplot(cC, aes(value, class_display, fill = channel)) +
  geom_col(width = 0.66, position = position_dodge(width = 0.72), colour = "grey30", linewidth = 0.22) +
  scale_fill_manual(values = c("#4292C6", "#E6AB02"), name = NULL) +
  scale_y_discrete(labels = CLASS_LAB) +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "C   The two channels, side by side",
       subtitle = "sequence-derived call against the context call\nnr85 representatives",
       x = "% of representatives", y = NULL) +
  theme_fig + theme(legend.position = "bottom", plot.margin = margin(1, 1, 1, 1))

sd <- ort |> filter(block == "C2_export_vs_context", class_display == "Single-domain SBL",
                    channel == "virion_structure")
cmh <- ort |> filter(block == "C3_export_vs_context_CMH", channel == "virion_structure")
dC2 <- tibble(
  grp = factor(c("export signal", "no export signal"), levels = c("export signal", "no export signal")),
  pct = c(sd$pct_context_given_export[1], sd$pct_context_given_no_export[1]),
  n = c(sd$n_export_signal[1], sd$n_no_export_signal[1]))

pC2 <- ggplot(dC2, aes(grp, pct, fill = grp)) +
  geom_col(width = 0.55, colour = "grey30", linewidth = 0.22) +
  geom_text(aes(label = sprintf("%.1f%%\nn = %d", pct, n)), vjust = -0.22, size = 2.05, colour = "grey15") +
  annotate("text", x = 1.5, y = max(dC2$pct) * 1.52,
           label = sprintf("OR = %.2f, Fisher p = %s\nclass-stratified CMH: OR = %.2f, p = %s",
                           sd$OR[1], format(sd$p_value[1], digits = 2, scientific = TRUE),
                           cmh$OR[1], format(cmh$p_value[1], digits = 2, scientific = TRUE)),
           size = 2.0, colour = "grey15", lineheight = 1.05) +
  scale_fill_manual(values = c("export signal" = "#4292C6", "no export signal" = "#F0F0F0"), guide = "none") +
  scale_y_continuous(limits = c(0, max(dC2$pct) * 1.78), expand = expansion(mult = c(0, 0.02))) +
  labs(subtitle = "single-domain SBL only\nthe co-domain channel is silent here",
       x = NULL, y = "% with virion-structure genes next door") +
  theme_fig + theme(panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey90"),
                    panel.grid.major.x = element_blank(), plot.margin = margin(1, 1, 1, 1))

fig <- (pA) /
  (pB1 | pB2) /
  (pC1 | pC2) +
  plot_layout(heights = c(1.00, 0.86, 0.96))

ggsave(file.path(OUT, "FigS_Export_Signal.pdf"), fig, width = 183, height = 200, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "FigS_Export_Signal.tiff"), fig, width = 183, height = 200, units = "mm",
       dpi = 300, compression = "lzw")
cat("Written:", file.path(OUT, "FigS_Export_Signal"), "{.pdf,.tiff}\n")
