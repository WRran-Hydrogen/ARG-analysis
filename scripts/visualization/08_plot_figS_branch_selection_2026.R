#!/usr/bin/env Rscript
# ==============================================================================
# Supplementary figure - branch-level selection at the recruitment of the SBL domain into viruses
#
#   A  aBSREL: per-branch omega (baseline MG94 model, one omega per branch) of the tested branches, by branch class:
#      Recruitment (stem of a maximal all-viral clade = bacterial-to-viral transition), Gain (fused state gained on the
#      branch, posterior >= 0.5 at the child node and < 0.5 at the parent), Control (two length-matched branches of the
#      same kind per focal branch). Branches without synonymous change on the branch (omega reported as 1e10) are drawn
#      as open triangles in the top band. Mann-Whitney test Recruitment vs bacterial Control where both have >= 5
#      branches with a defined omega. aBSREL with synonymous rate variation and double + triple hits.
#   B  BUSTED per branch class (synonymous rate variation, error-sink class): p value of episodic diversifying
#      selection on that class; full alignments and the recombination-free GARD segments. Filled: p < 0.05.
#      Subtitle: AU tests of the segments (Segment_Topology_Tests_2026.tsv): every segment accepts the tree with the viral
#      tips monophyletic (smallest p) and rejects the ML tree of the other segment of its set (largest p), so the segments
#      share the recruitment clade on which the branch classes are defined but differ elsewhere in their histories.
#   C  GARD (nucleotide GTR + GDD, Faster): recombination breakpoints on the Pfam HMM columns of each set, with the
#      catalytic motif core (SxxK, SDN / YAN / SxN, KTG) marked.
#
# Inputs (results/reanalysis_2026/05_selection_pressure/):
#   branch_sets/Branch_aBSREL_Tests_2026.tsv, Branch_BUSTED_Tests_2026.tsv, Branch_GARD_2026.tsv, branch_segments.tsv,
#   branch_sets/<set_id>/col_map.tsv (scripts/local_analysis/28_summarize_branch_selection_2026.R and
#   25_split_branch_sets_by_gard_2026.R); branch_sets/Segment_Topology_Tests_2026.tsv
#   (scripts/local_analysis/27_summarize_segment_topology_2026.R; optional, subtitle of B); PerSite_Domain_Selection_Metrics_2026.tsv (motif columns, HMM lengths)
# Output: figures/supplementary_2026/FigS_Branch_Selection.{pdf,tiff}
# Usage:  Rscript scripts/visualization/08_plot_figS_branch_selection_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork); library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
SEL <- file.path(BASE, "results", "reanalysis_2026", "05_selection_pressure")
BR <- file.path(SEL, "branch_sets")
OUT <- file.path(BASE, "figures", "supplementary_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(script_dir, "sbl_palette_2026.R"))  # STATE_COL, ENR_HIGH

SETS <- tribble(
  ~set_id,               ~set_lab,                                   ~family,
  "PF13354_HydroBranch", "Predicted \u03b2-lactamase (PF13354)\nhitchhiking",    "PF13354",
  "PF00905_Branch",      "Multidomain PBP (PF00905)",                   "PF00905",
  "PF00144_Branch",      "Tail-protein fusion clade (PF00144)",            "PF00144",
  "PF13354_Branch",      "Virion / envelope fusion\n(PF13354)",      "PF13354")
CLASS_LEV <- c("Recruitment", "Gain", "Control")
CLASS_COL <- c("Recruitment" = "#3A3A3A", "Gain" = STATE_COL[["Virion_fusion"]], "Control" = "#A8A8A8")
UNDEF <- 1e3  # omega at or above this = no synonymous change on the branch (aBSREL reports 1e10)

theme_fig <- theme_bw(base_size = 8.5) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
        panel.border = element_rect(linewidth = 0.4, colour = "grey40"),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 6.2, colour = "grey15"),
        axis.title = element_text(size = 7),
        strip.background = element_rect(fill = "grey92", colour = "grey50", linewidth = 0.35),
        strip.text = element_text(size = 6.2, face = "bold", margin = margin(2, 3, 2, 3), lineheight = 0.9),
        legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = 5.9),
        legend.title = element_text(size = 6.4, face = "bold"),
        plot.title = element_text(size = 7.4, face = "bold", margin = margin(b = 2)),
        plot.subtitle = element_text(size = 6, colour = "grey30", margin = margin(b = 3)),
        plot.tag = element_text(size = 12, face = "bold"))
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p)))

# ---- A: per-branch omega --------------------------------------------------------------------------------------
ab <- read_tsv(file.path(BR, "Branch_aBSREL_Tests_2026.tsv"), show_col_types = FALSE) %>%
  filter(tier == "full", status == "tested") %>%
  mutate(event = ifelse(class == "Control", "Control", ifelse(grepl("Recruitment", class), "Recruitment", "Gain")),
         event = factor(event, CLASS_LEV)) %>%
  inner_join(SETS, by = "set_id") %>%
  mutate(set_lab = factor(set_lab, SETS$set_lab), undefined = baseline_omega >= UNDEF)
n_tested <- nrow(ab)
n_sig <- sum(ab$p_uncorrected < 0.05, na.rm = TRUE)
Y_UNDEF <- 30  # plotting position of the undefined band
dA <- ab %>% mutate(y = ifelse(undefined, Y_UNDEF, pmax(baseline_omega, 1e-5)))
mw <- dA %>% filter(!undefined) %>% group_by(set_lab) %>%
  summarise(p = {
    r <- y[event == "Recruitment"]; c <- y[event == "Control" & domain == "bacterial"]
    if (length(r) >= 5 && length(c) >= 5) wilcox.test(r, c)$p.value else NA_real_ }, .groups = "drop") %>%
  filter(!is.na(p)) %>% mutate(lab = paste0("Recruitment vs bacterial\ncontrol: MW p = ", fmt_p(p)))
set.seed(1)
pA <- ggplot(dA, aes(event, y)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 10, ymax = Inf, fill = "grey95") +
  geom_hline(yintercept = 1, linewidth = 0.3, linetype = "22", colour = "grey45") +
  geom_point(data = filter(dA, !undefined), aes(fill = event), shape = 21, colour = "grey20", stroke = 0.25,
             size = 1.5, position = position_jitter(width = 0.18, height = 0)) +
  geom_point(data = filter(dA, undefined), aes(colour = event), shape = 2, size = 1.3, stroke = 0.45,
             position = position_jitter(width = 0.18, height = 0.15)) +
  geom_text(data = mw, aes(x = 2, y = 3e-5, label = lab), size = 1.75, colour = "grey20", lineheight = 0.9,
            inherit.aes = FALSE) +
  facet_wrap(~set_lab, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = CLASS_COL, guide = "none") +
  scale_colour_manual(values = CLASS_COL, guide = "none") +
  scale_y_log10(breaks = c(1e-5, 1e-3, 1e-1, 1, Y_UNDEF), labels = c("≤10⁻⁵", "10⁻³", "0.1", "1", "undef."),
                limits = c(1e-5, 80)) +
  labs(x = NULL, y = "Branch ω (aBSREL baseline)",
       title = "No episodic positive selection on recruitment or fusion-gain branches",
       subtitle = sprintf("aBSREL: %d of %d tested branches with p < 0.05; undef. = no synonymous change on the branch",
                          n_sig, n_tested)) +
  theme_fig + theme(axis.text.x = element_text(size = 6, angle = 30, hjust = 1))

# ---- B: BUSTED p values per branch class ---------------------------------------------------------------------
bu <- read_tsv(file.path(BR, "Branch_BUSTED_Tests_2026.tsv"), show_col_types = FALSE)
seg <- read_tsv(file.path(BR, "branch_segments.tsv"), show_col_types = FALSE)
rows <- bind_rows(
  SETS %>% transmute(set_id, parent = set_id, row_lab = gsub("\n", " ", set_lab), order = row_number() * 10),
  seg %>% left_join(SETS %>% transmute(parent = set_id, o = row_number() * 10), by = "parent") %>%
    transmute(set_id, parent, row_lab = sprintf("   segment HMM %d–%d", hmm_from, hmm_to),
              order = o + as.integer(sub(".*_seg", "", set_id))))
grid <- expand_grid(set_id = rows$set_id, branch_class = c("recruitment", "gain", "control")) %>%
  left_join(rows, by = "set_id") %>%
  left_join(bu %>% select(set_id, branch_class, p), by = c("set_id", "branch_class")) %>%
  mutate(cls = factor(tools::toTitleCase(branch_class), CLASS_LEV),
         row_lab = factor(row_lab, rows$row_lab[order(-rows$order)]),
         state = case_when(is.na(p) ~ "none", p < 0.05 ~ "sig", TRUE ~ "ns"),
         lab = ifelse(is.na(p), "–", fmt_p(p)))
topo_f <- file.path(BR, "Segment_Topology_Tests_2026.tsv")
topo_note <- ""
if (file.exists(topo_f)) {
  topo <- read_tsv(topo_f, show_col_types = FALSE)
  # Both bounds are rounded away from the data (floor for the lower, ceiling for the upper) so the
  # printed inequality is never tighter than the values it summarises.
  ceil_sig1 <- function(x) { e <- floor(log10(x)); ceiling(x / 10^e) * 10^e }
  topo_note <- sprintf("\nAU, every segment: viral clade kept (p \u2265 %.2f),\nother segment's tree rejected (p \u2264 %s)",
                       floor(min(topo$pAU_viral_constrained) * 100) / 100,
                       format(ceil_sig1(max(topo$pAU_other_segment_ml)), scientific = TRUE))
}
pB <- ggplot(grid, aes(cls, row_lab)) +
  geom_tile(aes(fill = state), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab, colour = state), size = 1.9) +
  scale_fill_manual(values = c("sig" = ENR_HIGH, "ns" = "grey90", "none" = "white"), guide = "none") +
  scale_colour_manual(values = c("sig" = "white", "ns" = "grey20", "none" = "grey60"), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "BUSTED per branch class",
       subtitle = paste0("p value; coloured: p < 0.05
segments: GARD recombination-free parts", topo_note)) +
  theme_fig + theme(panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
                    axis.text.y = element_text(size = 5.8, hjust = 0), axis.text.x.top = element_text(size = 6.2))

# ---- C: GARD breakpoints on the domain -----------------------------------------------------------------------
ps <- read_tsv(file.path(SEL, "PerSite_Domain_Selection_Metrics_2026.tsv"), show_col_types = FALSE)
hmm_len <- ps %>% group_by(family) %>% summarise(L = max(hmm_col), .groups = "drop")
motifs <- ps %>% filter(in_catalytic_motif_core) %>% group_by(family, motif_role) %>%
  summarise(x0 = min(hmm_col) - 0.5, x1 = max(hmm_col) + 0.5, .groups = "drop") %>%
  mutate(lab = recode(motif_role, "Motif1_SXXK" = "SxxK", "Motif2_SDN_YAN_SXN" = "SDN", "Motif3_KTG" = "KTG",
                      "OmegaLoop_E166" = "Ω"))
gd <- read_tsv(file.path(BR, "Branch_GARD_2026.tsv"), show_col_types = FALSE) %>% inner_join(SETS, by = "set_id")
bp <- gd %>% filter(n_breakpoints > 0) %>%
  mutate(codon = lapply(strsplit(as.character(breakpoints_codon), ";"), as.integer)) %>% unnest(codon) %>%
  rowwise() %>%
  mutate(hmm = {
    cm <- read_tsv(file.path(BR, set_id, "col_map.tsv"), show_col_types = FALSE)
    (cm$hmm_col[codon - 1] + cm$hmm_col[codon]) / 2 }) %>% ungroup()
dC <- gd %>% left_join(hmm_len, by = "family") %>%
  mutate(y = rev(seq_len(n()))[match(set_id, SETS$set_id)],
         row_lab = gsub("\n", " ", set_lab),
         note = ifelse(n_breakpoints == 0, "no breakpoint", sprintf("%d breakpoint%s, ΔcAIC = %.0f", n_breakpoints, ifelse(n_breakpoints > 1, "s", ""), delta_cAIC_total)))
mC <- motifs %>% inner_join(dC %>% select(family, y), by = "family", relationship = "many-to-many")
bpC <- bp %>% left_join(dC %>% select(set_id, y), by = "set_id")
pC <- ggplot(dC) +
  geom_rect(aes(xmin = 0.5, xmax = L + 0.5, ymin = y - 0.18, ymax = y + 0.18), fill = "grey88", colour = "grey55",
            linewidth = 0.25) +
  geom_rect(data = mC, aes(xmin = x0, xmax = x1, ymin = y - 0.18, ymax = y + 0.18), fill = "grey25") +
  geom_text(data = mC, aes(x = (x0 + x1) / 2, y = y + 0.3, label = lab), size = 1.6, colour = "grey25") +
  geom_segment(data = bpC, aes(x = hmm, xend = hmm, y = y - 0.34, yend = y + 0.34), colour = ENR_HIGH,
               linewidth = 0.8) +
  geom_text(aes(x = 345, y = y, label = note), hjust = 0, size = 1.85, colour = "grey20") +
  scale_y_continuous(breaks = dC$y, labels = dC$row_lab, limits = c(0.5, nrow(dC) + 0.6)) +
  scale_x_continuous(breaks = seq(0, 300, 50), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 335), clip = "off") +
  labs(x = "Pfam HMM column", y = NULL, title = "GARD recombination breakpoints on the domain",
       subtitle = "dark: catalytic motif core; orange: breakpoint
(branch tests rerun on each segment, B)") +
  theme_fig + theme(panel.grid.major.y = element_blank(), plot.margin = margin(4, 62, 4, 4),
                    axis.text.y = element_text(size = 6))

# ---- assemble --------------------------------------------------------------------------------------------------
save_fig <- function(fig, stem, h) {
  ggsave(paste0(stem, ".pdf"), fig, width = 183, height = h, units = "mm", device = cairo_pdf, family = "Arial")
  ggsave(paste0(stem, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300, compression = "lzw")
  cat("Written:", stem, "{.pdf,.tiff}\n")
}
tag <- function(p, l) p + labs(tag = l) + theme(plot.tag.position = c(0, 1), plot.tag = element_text(hjust = 0, vjust = 1))
fig <- wrap_plots(wrap_elements(full = tag(pA, "A")),
                  wrap_elements(full = (tag(pB, "B") | tag(pC, "C")) + plot_layout(widths = c(0.85, 1.3))),
                  ncol = 1, heights = c(1, 0.95))
save_fig(fig, file.path(OUT, "FigS_Branch_Selection"), 150)
