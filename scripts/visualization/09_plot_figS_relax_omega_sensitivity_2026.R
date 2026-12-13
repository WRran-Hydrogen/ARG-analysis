#!/usr/bin/env Rscript
# ==============================================================================
# Supplementary figure - RELAX omega classes, sensitivity of K and agreement between methods (support for Fig. 3C, D
# and for the PF00905 pseudo-PBP selection tests of Section 4.10)
#
# Rows: the four comparisons of a viral architecture class with its bacterial relatives (Fig. 3C, D), the two
# comparisons within all-viral clades (fused class against SBL-only branches of the same clade: fusion gain alone), and
# the two PF00905 nucleophile-loss comparisons (scripts/local_analysis/52_build_pseudo_pbp_selection_sets_2026.R): the
# all-viral clade that holds every nucleophile-lost tip against its nearest bacterial multidomain-PBP relatives (same
# rule as the multidomain-PBP row), and the nucleophile-lost branches against the nearest viral multidomain-PBP
# branches (viral reference only).
#
# q values: for the six architecture comparisons, BH over those six tests (q_BH, the values of Fig. 3C). The two
# nucleophile-loss tests were defined after the six had been fitted; their q is BH over all eight tests (q_BH_all).
#
#   A  Omega classes of the RELAX alternative model: each class is an arrow from its Reference to its Test omega
#      (Test = Reference ^ K, proportions shared; width = share of sites). Arrows away from omega = 1 are intensified,
#      towards it relaxed. Because the classes are tied, the omega > 1 class moves with K by construction; with
#      saturated dS its values are not evidence of positive selection. Faded: BH q >= 0.05.
#   B  K of each comparison (circle, filled when BH q < 0.05) and of its shallow subset (diamond; clade with >= 4 Test
#      and >= 4 Reference tips and the smallest median patristic distance; filled when it passes the Xia test, open when
#      third positions are still saturated). "flat": RELAX warning that the likelihood surface is flat in K.
#   C  Domain-wide omega of the single-omega MG94 fit per branch set (HMM match-state codon alignment), Reference ->
#      Test.
#   D  Contrast-FEL sites whose dN differs between Test and Reference branches: dark = q < 0.2, light = p < 0.05 only;
#      left = lower on Test. Labels: sites at q < 0.2 (at p < 0.05). Right: sites among the p < 0.05 shifts with
#      omega > 1 on Test branches.
#      Sites flagged ser_codon_box_switch are left out (Ser in every sequence, coded by both TCN and AGY: MG94 scores
#      the switch as beta > 0 through a Thr / Cys intermediate although no residue changes; 4 sites at p < 0.05,
#      all catalytic serines).
#
# Inputs : results/reanalysis_2026/05_selection_pressure/architecture_sets/{Architecture_RELAX_Summary_2026.tsv,
#          Architecture_RELAX_Omega_Classes_2026.tsv, Architecture_ContrastFEL_Sites_2026.tsv}
#          (scripts/local_analysis/19_summarize_architecture_hyphy_2026.R), architecture_selection_tasks_shallow.tsv,
#          architecture_selection_tasks_pseudopbp.tsv (its shallow-tier set)
# Output : figures/supplementary_2026/FigS_RELAX_Omega_Classes_and_Sensitivity.{pdf,tiff}
# Usage  : Rscript scripts/visualization/09_plot_figS_relax_omega_sensitivity_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(patchwork)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
ARCH <- file.path(BASE, "results", "reanalysis_2026", "05_selection_pressure", "architecture_sets")
OUT <- file.path(BASE, "figures", "supplementary_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(script_dir, "sbl_palette_2026.R"))  # STATE_COL
PT_COL <- STATE_COL
PT_COL[["SBL_only"]] <- "#8C8C8C"
PT_COL[["Other"]] <- "#5E5E5E"

theme_fig <- theme_bw(base_size = 8.5) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
        panel.border = element_rect(linewidth = 0.4, colour = "grey40"),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 6.2, colour = "grey15"),
        axis.title = element_text(size = 7),
        legend.key.size = unit(2.6, "mm"),
        legend.text = element_text(size = 5.9),
        plot.title = element_text(size = 7.4, face = "bold", margin = margin(b = 2)),
        plot.subtitle = element_text(size = 6, colour = "grey30", margin = margin(b = 3)),
        plot.tag = element_text(size = 12, face = "bold"))

SUP <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹",
         "-" = "⁻")
fmt_p <- function(p) vapply(p, function(x) {
  if (is.na(x)) return("")
  if (x >= 1e-3) return(sprintf("p = %.3f", x))
  e <- floor(log10(x))
  sprintf("p = %.1f×10%s", x / 10^e, paste(SUP[strsplit(as.character(e), "")[[1]]], collapse = ""))
}, "")
fmt_q <- function(q) sub("^p", "q", fmt_p(q))

# ---- data -----------------------------------------------------------------------------------------------------
relax <- read_tsv(file.path(ARCH, "Architecture_RELAX_Summary_2026.tsv"), show_col_types = FALSE)
omc <- read_tsv(file.path(ARCH, "Architecture_RELAX_Omega_Classes_2026.tsv"), show_col_types = FALSE)
cfel <- read_tsv(file.path(ARCH, "Architecture_ContrastFEL_Sites_2026.tsv"), show_col_types = FALSE)
cfel <- cfel %>% filter(!coalesce(as.logical(ser_codon_box_switch), FALSE))  # serine codon-box artefacts (header)
shal_tasks <- read_tsv(file.path(ARCH, "architecture_selection_tasks_shallow.tsv"), show_col_types = FALSE)
pseudo_tasks_file <- file.path(ARCH, "architecture_selection_tasks_pseudopbp.tsv")
if (file.exists(pseudo_tasks_file)) {
  shal_tasks <- bind_rows(shal_tasks, read_tsv(pseudo_tasks_file, show_col_types = FALSE) %>%
                            filter(tier == "shallow") %>% select(any_of(names(shal_tasks))))
}

SET_INFO <- tribble(
  ~set_id,                         ~set_lab,                                                          ~state,          ~y,
  "PF13354_Hydrolytic",            "Predicted \u03b2-lactamase (PF13354)\nhitchhiking",               "Hydrolytic",    12,
  "PF00905_CompletePBP",           "Multidomain PBP (PF00905)",                                       "Complete_PBP",  11,
  "PF00144_VirionFusion_bact",     "Tail-protein fusion (PF00144)",                                   "Virion_fusion", 10,
  "PF13354_Fused",                 "Virion / envelope fusion (PF13354)\nref. mostly bacterial",       "Virion_fusion", 9,
  "PF00144_VirionFusion",          "Tail-protein fusion (PF00144)\nvs viral single-domain SBL",       "Virion_fusion", 6,
  "PF13354_Fused_viral",           "Tail-protein / SLH fusion (PF13354)\nvs viral single-domain SBL", "Virion_fusion", 5,
  "PF00905_PseudoPBP",             "Pseudo-PBP clade (PF00905)\nvs bacterial multidomain PBP",        "SBL_only",      2,
  "PF00905_PseudoPBP_vs_viralPBP", "Nucleophile-lost branches (PF00905)\nvs viral multidomain PBP",   "SBL_only",      1)
HEADS <- tibble(y = c(13, 7, 3), lab = c("vs bacterial relatives", "within viral clades",
                                         "PF00905 nucleophile loss (pseudo-PBP)"))
ROW_LIM <- c(0.4, 14.1)
GROUP_SEP <- c(7.75, 3.75)

# q shown per row: BH over the six architecture tests (q_BH), or over all eight for the nucleophile-loss rows (header)
dS <- relax %>% filter(tier %in% c("primary", "contrast")) %>% inner_join(SET_INFO, by = "set_id") %>%
  mutate(q_show = ifelse(test_family == "architecture", q_BH, q_BH_all),
         sig = !is.na(q_show) & q_show < 0.05, saturated = !is.na(pos3_unsaturated_sym) & !pos3_unsaturated_sym,
         flat = unreliable_K %in% TRUE)
if (nrow(dS) < nrow(SET_INFO)) message("no RELAX result for: ", paste(setdiff(SET_INFO$set_id, dS$set_id), collapse = ", "))
sat_note <- if (all(dS$saturated)) "; dS saturated in all sets" else ""

y_scale <- function(labels) scale_y_continuous(breaks = SET_INFO$y, labels = if (labels) SET_INFO$set_lab else NULL,
                                               expand = c(0, 0))
row_theme <- function(labels, right) theme_fig +
  theme(plot.margin = margin(4, right, 4, 4), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.text.y = if (labels) element_text(size = 5.6, lineheight = 0.88) else element_blank(),
        axis.ticks.y = if (labels) element_line(linewidth = 0.3) else element_blank())
sep_line <- geom_hline(yintercept = GROUP_SEP, linewidth = 0.3, colour = "grey60", linetype = "22")
heads <- function(x) geom_text(data = HEADS, aes(x = x, y = y, label = lab), hjust = 0, size = 1.85, fontface = "bold",
                               colour = "grey25", inherit.aes = FALSE)

# ---- A: omega classes behind K ----------------------------------------------------------------------------------
OM_LIM <- c(1e-4, 300)
dA <- omc %>% inner_join(dS %>% select(set_id, y, state, sig), by = "set_id") %>%
  mutate(x0 = pmin(pmax(omega_reference, OM_LIM[1]), OM_LIM[2]), x1 = pmin(pmax(omega_test, OM_LIM[1]), OM_LIM[2]),
         moved = abs(log10(x1 / x0)) > 0.04, pct = sprintf("%.0f%%", 100 * proportion),
         # a label centred within a factor of 1.8 of omega = 1 would sit on that line: set it beside the line instead,
         # on the side of its class
         xm = sqrt(x0 * x1), near1 = abs(log10(xm)) < 0.25,
         x_lab = ifelse(near1, ifelse(xm >= 1, 1.12, 1 / 1.12), xm),
         hj_lab = ifelse(near1, ifelse(xm >= 1, 0, 1), 0.5))
pA <- ggplot(dA, aes(y = y)) +
  annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey95") +
  sep_line +
  geom_vline(xintercept = 1, linewidth = 0.35, colour = "grey40") +
  heads(OM_LIM[1] * 1.4) +
  geom_point(aes(x = x0), shape = 21, fill = "white", colour = "grey35", size = 1.0, stroke = 0.35) +
  geom_segment(data = filter(dA, moved), aes(x = x0, xend = x1, yend = y, colour = state, linewidth = proportion,
                                             alpha = ifelse(sig, 1, 0.4)),
               arrow = arrow(length = unit(0.85, "mm"), angle = 28, type = "closed"), linejoin = "mitre") +
  geom_point(data = filter(dA, !moved), aes(x = x1, colour = state, alpha = ifelse(sig, 1, 0.55)), shape = 21,
             fill = "white", size = 1.3, stroke = 0.5) +
  geom_text(aes(x = x_lab, y = y + 0.36, label = pct, hjust = hj_lab), size = 1.45, colour = "grey40") +
  annotate("text", x = 0.8, y = ROW_LIM[2] - 0.05, label = "purifying (ω < 1)", hjust = 1, vjust = 1, size = 1.8,
           colour = "grey35") +
  annotate("text", x = 1.25, y = ROW_LIM[2] - 0.05, label = "positive", hjust = 0, vjust = 1, size = 1.8,
           colour = "grey35") +
  scale_colour_manual(values = PT_COL, guide = "none") +
  scale_linewidth(range = c(0.3, 1.3), limits = c(0, 0.7), guide = "none") +
  scale_alpha_identity() +
  y_scale(TRUE) +
  scale_x_log10(breaks = 10^(-3:2), labels = c("10⁻³", "10⁻²", "0.1", "1", "10", "100"), expand = c(0, 0)) +
  coord_cartesian(xlim = OM_LIM, ylim = ROW_LIM, clip = "off") +
  labs(x = "ω (dN/dS) of the three RELAX rate classes", y = NULL, title = "ω classes behind K",
       subtitle = paste0("arrow: Reference → Test branches; width = share of sites\nfaded: BH q ≥ 0.05", sat_note)) +
  row_theme(TRUE, 8)

# ---- B: K and its shallow subsets ---------------------------------------------------------------------------------
shal <- shal_tasks %>% transmute(set_id, parent = sub("_shallow$", "", set_id), n_sub = n_seqs) %>%
  left_join(relax %>% filter(tier == "shallow") %>%
              transmute(set_id, K, p, unsat = pos3_unsaturated_sym %in% TRUE, flat = unreliable_K %in% TRUE),
            by = "set_id") %>%
  inner_join(SET_INFO %>% select(parent = set_id, y, state), by = "parent") %>%
  mutate(lab = ifelse(is.na(K), sprintf("subset n = %d: not fitted", n_sub),
                      sprintf("subset n = %d: K = %.2f, %s%s", n_sub, K, fmt_p(p), ifelse(flat, ", flat", ""))))
limB <- max(1, ceiling(2 * max(abs(log2(c(dS$K, shal$K))), na.rm = TRUE)) / 2)
K_BREAKS <- c(0.25, 0.5, 0.75, 1, 1.5, 2, 4)
K_BREAKS <- K_BREAKS[abs(log2(K_BREAKS)) <= limB + 1e-9]
SUB_DY <- 0.36
pB <- ggplot(dS, aes(log2(K), y)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "grey96") +
  sep_line +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey40") +
  geom_segment(aes(x = 0, xend = log2(K), yend = y, colour = state), linewidth = 0.55) +
  geom_point(aes(colour = state, fill = ifelse(sig, state, "none")), shape = 21, size = 2.3, stroke = 0.6) +
  geom_point(data = filter(shal, !is.na(K)), aes(x = log2(K), y = y - SUB_DY, colour = state,
                                                fill = ifelse(unsat, state, "none")),
             shape = 23, size = 1.5, stroke = 0.5) +
  geom_text(aes(x = limB * 1.08, label = paste0(sprintf("K = %.2f, %s", K, fmt_q(q_show)), ifelse(flat, ", flat", ""))),
            hjust = 0, size = 1.75, colour = "grey15") +
  geom_text(data = shal, aes(x = limB * 1.08, y = y - SUB_DY, label = lab), hjust = 0, size = 1.45, colour = "grey45") +
  annotate("text", x = -limB * 0.97, y = ROW_LIM[2] - 0.05, label = "← relaxed", hjust = 0, vjust = 1, size = 1.8,
           colour = "grey35") +
  annotate("text", x = limB * 0.97, y = ROW_LIM[2] - 0.05, label = "intensified →", hjust = 1, vjust = 1, size = 1.8,
           colour = "grey35") +
  scale_colour_manual(values = PT_COL, guide = "none") +
  scale_fill_manual(values = c(PT_COL, "none" = "white"), guide = "none") +
  y_scale(FALSE) +
  scale_x_continuous(breaks = log2(K_BREAKS), labels = format(K_BREAKS, drop0trailing = TRUE, trim = TRUE),
                     expand = c(0, 0)) +
  coord_cartesian(xlim = c(-limB, limB), ylim = ROW_LIM, clip = "off") +
  labs(x = "RELAX selection-intensity parameter K", y = NULL, title = "Sensitivity of K",
       subtitle = paste0("circle: full set, filled when BH q < 0.05 (upper six rows: q over those six tests;\n",
                         "nucleophile-loss rows: over all eight); diamond: shallow subset, filled when\n",
                         "unsaturated (Xia test)")) +
  row_theme(FALSE, 82)

# ---- C: domain-wide omega, single-omega MG94 fit -----------------------------------------------------------------
xmC <- ceiling(max(c(dS$omega_mg94_reference, dS$omega_mg94_test), na.rm = TRUE) * 20) / 20 + 0.02
pC <- ggplot(dS, aes(y = y)) +
  sep_line +
  heads(xmC * 0.02) +
  geom_segment(aes(x = omega_mg94_reference, xend = omega_mg94_test, yend = y, colour = state), linewidth = 0.6,
               arrow = arrow(length = unit(0.9, "mm"), angle = 28, type = "closed"), linejoin = "mitre") +
  geom_point(aes(x = omega_mg94_reference), shape = 21, fill = "white", colour = "grey35", size = 1.3, stroke = 0.4) +
  geom_text(aes(x = xmC * 1.04, label = sprintf("%.2f → %.2f", omega_mg94_reference, omega_mg94_test)), hjust = 0,
            size = 1.75, colour = "grey15") +
  scale_colour_manual(values = PT_COL, guide = "none") +
  y_scale(TRUE) +
  scale_x_continuous(breaks = seq(0, xmC, 0.1), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, xmC), ylim = ROW_LIM, clip = "off") +
  labs(x = "Domain-wide ω (single-ω MG94 fit)", y = NULL, title = "Domain-wide ω per branch set",
       subtitle = paste0("arrow: Reference → Test branches",
                         if (all(c(dS$omega_mg94_reference, dS$omega_mg94_test) < 1, na.rm = TRUE)) "; every ω < 1" else "")) +
  row_theme(TRUE, 40)

# ---- D: Contrast-FEL at two thresholds ----------------------------------------------------------------------------
dD <- cfel %>% filter(tier %in% c("primary", "contrast"), p < 0.05) %>%
  inner_join(SET_INFO %>% select(set_id, y, state), by = "set_id") %>%
  mutate(level = factor(ifelse(!is.na(q) & q < 0.2, "q < 0.2", "p < 0.05 only"), c("p < 0.05 only", "q < 0.2"))) %>%
  count(set_id, y, state, shift, level) %>%
  mutate(x = ifelse(shift == "lower_in_test", -n, n))
totD <- cfel %>% filter(tier %in% c("primary", "contrast")) %>% inner_join(SET_INFO %>% select(set_id, y), by = "set_id") %>%
  group_by(set_id, y) %>%
  summarise(lo_p = sum(p < 0.05 & shift == "lower_in_test", na.rm = TRUE),
            hi_p = sum(p < 0.05 & shift == "higher_in_test", na.rm = TRUE),
            lo_q = sum(p < 0.05 & q < 0.2 & shift == "lower_in_test", na.rm = TRUE),
            hi_q = sum(p < 0.05 & q < 0.2 & shift == "higher_in_test", na.rm = TRUE),
            pos = sum(p < 0.05 & shift == "higher_in_test" & omega_test > 1, na.rm = TRUE), .groups = "drop") %>%
  mutate(lab_lo = ifelse(lo_p > lo_q, sprintf("%d (%d)", lo_q, lo_p), as.character(lo_q)),
         lab_hi = ifelse(hi_p > hi_q, sprintf("%d (%d)", hi_q, hi_p), as.character(hi_q)))
xmD <- max(c(totD$lo_p, totD$hi_p)) * 1.45
pD <- ggplot(dD, aes(x, y)) +
  sep_line +
  geom_col(aes(fill = state, alpha = level), width = 0.6, colour = "white", linewidth = 0.2, orientation = "y") +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey40") +
  geom_text(data = totD, aes(x = -lo_p, label = lab_lo), hjust = 1.1, size = 1.7, colour = "grey15") +
  geom_text(data = totD, aes(x = hi_p, label = lab_hi), hjust = -0.15, size = 1.7, colour = "grey15") +
  geom_text(data = totD, aes(x = xmD * 1.04, label = pos), hjust = 0, size = 1.75, colour = "grey15") +
  annotate("text", x = xmD * 1.04, y = ROW_LIM[2] - 0.05, label = "ω > 1\non Test", hjust = 0, vjust = 1, size = 1.6,
           lineheight = 0.9, colour = "grey35") +
  annotate("text", x = -xmD * 0.98, y = ROW_LIM[2] - 0.05, label = "← lower dN on Test", hjust = 0, vjust = 1,
           size = 1.8, colour = "grey35") +
  annotate("text", x = xmD * 0.98, y = ROW_LIM[2] - 0.05, label = "higher →", hjust = 1, vjust = 1, size = 1.8,
           colour = "grey35") +
  scale_fill_manual(values = PT_COL, guide = "none") +
  scale_alpha_manual(values = c("q < 0.2" = 1, "p < 0.05 only" = 0.35), guide = "none") +
  scale_x_continuous(labels = abs, expand = c(0, 0)) +
  y_scale(FALSE) +
  coord_cartesian(xlim = c(-xmD, xmD), ylim = ROW_LIM, clip = "off") +
  labs(x = "Sites with shifted selection (Contrast-FEL)", y = NULL, title = "Site-level shifts",
       subtitle = "dark: q < 0.2; light: p < 0.05 only\nlabels: sites at q < 0.2 (at p < 0.05)") +
  row_theme(FALSE, 30)

# ---- assemble ----------------------------------------------------------------------------------------------------
save_fig <- function(fig, stem, h) {
  ggsave(paste0(stem, ".pdf"), fig, width = 183, height = h, units = "mm", device = cairo_pdf, family = "Arial")
  ggsave(paste0(stem, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300, compression = "lzw")
  cat("Written:", stem, "{.pdf,.tiff}\n")
}
tag <- function(p, l) p + labs(tag = l) + theme(plot.tag.position = c(0, 1), plot.tag = element_text(hjust = 0, vjust = 1))
# right-hand panels have no row labels, so their tag gets its own margin column instead of covering the title
tag_margin <- function(p, l) p + labs(tag = l) + theme(plot.tag.location = "margin", plot.tag.position = "topleft",
                                                       plot.tag = element_text(hjust = 0, vjust = 1))
row <- function(a, b, w) wrap_elements(full = (a | b) + plot_layout(widths = w))
figS <- wrap_plots(row(tag(pA, "A"), tag_margin(pB, "B"), c(1.3, 1)),
                   row(tag(pC, "C"), tag_margin(pD, "D"), c(1.3, 1)), ncol = 1)
save_fig(figS, file.path(OUT, "FigS_RELAX_Omega_Classes_and_Sensitivity"), 218)
