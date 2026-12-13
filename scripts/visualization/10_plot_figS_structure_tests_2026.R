#!/usr/bin/env Rscript
# ==============================================================================
# Supplementary figure - structure tests behind Fig. 4 that came out negative or
# unresolved (moved out of the main figure in the 2026 revision).
#
#   A  Single-domain 3D distribution of Contrast-FEL shift sites (q < 0.1,
#      serine codon-box switches dropped, as in Fig. 3F): 1cef map and observed
#      vs stratified-null 95% intervals for non-local 3D contacts, distance to
#      the SBL termini and distance to the catalytic Ser. No robust 3D patch
#      (all BH q >= 0.097; unstable across references and nulls). PF00905
#      complete PBP (on 1k25; not in the BH family of primary tests, so p only)
#      is null as well.
#   B  Ser - partner distance across all 39 AF3 fusion models against median
#      inter-domain PAE. Only 2/39 models have PAE < 10 A, so for most models
#      the partner's position relative to the SBL is not resolved; no model
#      places a partner residue within 10 A of the Ser.
#   C  Interface predictions fixed in advance (Fig4B_Frozen_Predictions_2026.md),
#      from 35_fig4_panelD_af3_interface_test_2026.py (panelD_af3_interface/; it
#      supersedes the 11-30 run in panelD_interfaces/): P1 (lower-omega sites
#      enriched at the partner interface) is not supported (ratio and 95% CI
#      read from ratio_ci95_lo/hi), P2 holds; P1 stays
#      non-significant with the AF3-RSA strata, the circular-shift null, the
#      3-of-5-model consensus interface and the geometry-only interface.
#   D  Example of an unresolved placement: VF_24 (PF13354 TMP window, PAE 26.7 A).
#   E  Pocket vs scaffold CA-lDDT of the AF3 SBL domains against the primary
#      crystal (1cef / 1bue; residues paired by HMM column; pocket = residues
#      with a heavy atom <= 10 A of the catalytic Ser OG), with the per-column
#      profile (median over models). 37_fig4_pocket_scaffold_lddt_2026.py.
#
# Not shown as a figure: the homotrimer AF3 test (T1 not supported; ipTM
# 0.19-0.43 vs controls 0.14 / 0.20), reported in
# results/reanalysis_2026/07_structure_fig4/panelD_trimer/Fig4D_Trimer_Model_Summary_2026.tsv.
#
# Output: figures/supplementary_2026/FigS_Structure_Tests.{pdf,tiff}
# Usage:  Rscript scripts/visualization/10_plot_figS_structure_tests_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(png); library(grid); library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
S4   <- file.path(BASE, "results", "reanalysis_2026", "07_structure_fig4")
ABC  <- file.path(S4, "panelABC_metrics")
DINT <- file.path(S4, "panelD_af3_interface")
REND <- file.path(S4, "pymol_renders")
OUT  <- file.path(BASE, "figures", "supplementary_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(script_dir, "sbl_palette_2026.R"))
source(file.path(script_dir, "fig4_common_2026.R"))

geom_df <- read_tsv(file.path(ABC, "Fig4A_Catalytic_Geometry_2026.tsv"), show_col_types = FALSE)
pat_df  <- read_tsv(file.path(ABC, "Fig4C_Site_Patch_Tests_Clean_2026.tsv"), show_col_types = FALSE)
mod_df  <- read_tsv(file.path(DINT, "Fig4D_AF3_Model_Summary_2026.tsv"), show_col_types = FALSE)
test_df <- read_tsv(file.path(DINT, "Fig4D_P1_P2_Interface_Tests_2026.tsv"), show_col_types = FALSE)

LDDT <- file.path(S4, "panelA_lddt")
lddt_df <- read_tsv(file.path(LDDT, "Fig4A_Pocket_Scaffold_LDDT_2026.tsv"), show_col_types = FALSE)
lres_df <- read_tsv(file.path(LDDT, "Fig4A_LDDT_Per_Residue_2026.tsv"), show_col_types = FALSE)

VF_COL <- STATE_COL[["Virion_fusion"]]

# ==============================================================================
# A: single-domain 3D patch tests
# ==============================================================================
pA_3d <- load_png_panel(file.path(REND, "fig4C_1cef_sites_3d.png"),
                        title = "1cef: PF00144 vs bacteria",
                        subtitle = "Blue: lower ω (52); orange: higher ω (19)\nRed: Ser62")

a_sets <- tribble(
  ~set_id,                     ~direction,       ~reference,                  ~row_lab,                               ~col_key, ~ord,
  "PF00144_VirionFusion_bact", "lower_in_test",  "1cef_STREPTOMYCES_PF00144", "PF00144 vs bacteria, lower (52)",      "low",    6,
  "PF00144_VirionFusion_bact", "higher_in_test", "1cef_STREPTOMYCES_PF00144", "PF00144 vs bacteria, higher (19)",     "high",   5,
  "PF00144_VirionFusion",      "lower_in_test",  "1cef_STREPTOMYCES_PF00144", "PF00144 within viral, lower (8)",      "low",    4,
  "PF00144_VirionFusion",      "higher_in_test", "1cef_STREPTOMYCES_PF00144", "PF00144 within viral, higher (3)",     "high",   3,
  "PF13354_Fused",             "lower_in_test",  "1bue_ENTEROBACTER_PF13354", "PF13354 fused, lower (20)",            "low",    2,
  "PF13354_Fused",             "higher_in_test", "1bue_ENTEROBACTER_PF13354", "PF13354 fused, higher (6)",            "high",   1,
  "PF00905_CompletePBP",       "lower_in_test",  "1k25_pneumoniae_PF00905",   "PF00905 multidomain PBP, lower (111)",    "low",    0,
  "PF00905_CompletePBP",       "higher_in_test", "1k25_pneumoniae_PF00905",   "PF00905 multidomain PBP, higher (5)",     "high",  -1
)
dA <- pat_df %>% filter(threshold == "q<0.1", null == "stratified") %>%
  inner_join(a_sets, by = c("set_id", "direction", "reference"))
p_fmt <- function(p, q) ifelse(is.na(q), sprintf("p = %.2f", p), sprintf("p = %.3f, q = %.2f", p, q))
dA_long <- bind_rows(
  # contacts divided by the number of sites, so sets of 3 and 111 sites share one axis (same test, rescaled)
  dA %>% transmute(row_lab, ord, col_key, metric = "Non-local 3D contacts per site",
                   obs = contacts_obs / n_sig, q025 = contacts_null_q025 / n_sig, q500 = contacts_null_q500 / n_sig,
                   q975 = contacts_null_q975 / n_sig, p_txt = p_fmt(p_cluster, q_cluster_BH8)),
  dA %>% transmute(row_lab, ord, col_key, metric = "Distance to SBL termini (Å)",
                   obs = median_dist_terminus_obs, q025 = median_dist_terminus_null_q025,
                   q500 = median_dist_terminus_null_q500, q975 = median_dist_terminus_null_q975,
                   p_txt = p_fmt(p_junction, q_junction_BH8)),
  dA %>% transmute(row_lab, ord, col_key, metric = "Distance to catalytic Ser (Å)",
                   obs = median_dist_ser_obs, q025 = median_dist_ser_null_q025,
                   q500 = median_dist_ser_null_q500, q975 = median_dist_ser_null_q975,
                   p_txt = sprintf("p = %.2f", p_ser_two_sided))
) %>%
  mutate(metric = factor(metric, levels = c("Non-local 3D contacts per site", "Distance to SBL termini (Å)",
                                            "Distance to catalytic Ser (Å)")),
         row_lab = factor(row_lab, levels = a_sets$row_lab[order(a_sets$ord)]),
         pt_col = ifelse(col_key == "high", ENR_HIGH, VF_COL))

pA_plot <- ggplot(dA_long, aes(y = row_lab)) +
  geom_errorbar(aes(xmin = q025, xmax = q975), width = 0.25, linewidth = 0.45, colour = "grey55", orientation = "y") +
  geom_point(aes(x = q500), size = 1.4, shape = 21, fill = "white", colour = "grey45", stroke = 0.55) +
  geom_point(aes(x = obs, colour = pt_col), size = 1.9) +
  facet_grid(. ~ metric, scales = "free_x") +
  scale_colour_identity() +
  scale_x_continuous(breaks = breaks_pretty(n = 3)) +
  labs(x = "Observed (filled) vs stratified null median and 95% interval (grey)", y = NULL,
       title = "No robust 3D patch of shift sites in the single SBL domain",
       subtitle = "Contrast-FEL q < 0.1, serine codon-box switches dropped; p values in the legend table") +
  theme_fig4 + theme(panel.grid.major.y = element_blank(), panel.spacing.x = unit(3, "mm"))

pA_full <- wrap_tagged((pA_3d | pA_plot) + plot_layout(widths = c(0.62, 1.9)), "A")

# p values go to a table file for the legend instead of crowding the panel
write_tsv(dA_long %>% select(row_lab, metric, obs, q025, q500, q975, p_txt) %>% arrange(metric, row_lab),
          file.path(OUT, "FigS_Structure_Tests_PanelA_pvalues.tsv"))

# ==============================================================================
# B: Ser - partner distance in 39 models
# ==============================================================================
dB <- mod_df %>%
  left_join(select(geom_df, structure_id, min_dist_ser_partner_A), by = c("job_name" = "structure_id")) %>%
  mutate(cls = factor(ifelse(class == "VF", "Virion_fusion", "Surface_lysis_fusion"),
                      levels = c("Virion_fusion", "Surface_lysis_fusion")),
         family = factor(family, levels = c("PF00144", "PF13354")),
         has_iface = n_interface_top > 0)

pB <- ggplot(dB, aes(inter_domain_pae_median, min_dist_ser_partner_A)) +
  annotate("rect", xmin = -Inf, xmax = 10, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = 10, linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  geom_hline(yintercept = 10, linetype = "dotted", linewidth = 0.4, colour = STATE_COL[["Hydrolytic"]]) +
  geom_point(aes(colour = cls, shape = family, alpha = has_iface), size = 1.7, stroke = 0.6) +
  scale_colour_manual(values = STATE_COL[c("Virion_fusion", "Surface_lysis_fusion")],
                      labels = c(Virion_fusion = "Tail-protein fusion (30)", Surface_lysis_fusion = "SLH/lysin-domain (9)"),
                      name = NULL) +
  scale_shape_manual(values = c(PF00144 = 16, PF13354 = 17), name = NULL) +
  scale_alpha_manual(values = c(`TRUE` = 0.95, `FALSE` = 0.45), guide = "none") +
  scale_x_continuous(limits = c(6, 33), breaks = seq(10, 30, 5)) +
  scale_y_continuous(limits = c(0, 43), breaks = seq(0, 40, 10)) +
  labs(x = "Median inter-domain PAE (Å)", y = "Ser Oγ – nearest partner atom (Å)",
       title = "Ser–partner distance in 39 AF3 models",
       subtitle = "2/39 with PAE < 10 Å: placement mostly unresolved\nDotted: 10 Å; faint: no confident contact") +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 1.8)), shape = guide_legend(nrow = 2)) +
  theme_fig4 + theme(legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0))

# ==============================================================================
# C: predictions fixed in advance
# ==============================================================================
c_rows <- tribble(
  ~key,          ~test, ~subset,    ~variant,         ~null,                ~lab,
  "P1",          "P1",  "all",      "primary",        "stratified_ref_rsa", "P1: lower ω, all VF",
  "P1_Clayout",  "P1",  "C_layout", "primary",        "stratified_ref_rsa", "P1: lower ω, C-layout",
  "P2",          "P2",  "all",      "primary",        "stratified_ref_rsa", "P2: higher ω, all VF",
  "P1_af3rsa",   "P1",  "all",      "primary",        "stratified_af3_rsa", "P1, strata on AF3 RSA",
  "P1_circ",     "P1",  "all",      "primary",        "circular_shift",     "P1, circular-shift null",
  "P1_cons",     "P1",  "all",      "consensus_3of5", "stratified_ref_rsa", "P1, interface in ≥ 3/5 models",
  "P1_geom",     "P1",  "all",      "geometry_only",  "stratified_ref_rsa", "P1, no PAE filter"
)
dC <- test_df %>% filter(threshold == "q<0.1") %>%
  inner_join(c_rows, by = c("test", "subset", "variant", "null")) %>%
  mutate(lab = factor(lab, levels = rev(c_rows$lab)),
         grp = ifelse(primary, "Fixed in advance", "Sensitivity"),
         col_val = case_when(key %in% c("P1", "P1_Clayout") ~ VF_COL, key == "P2" ~ ENR_HIGH, TRUE ~ "grey40"),
         p_lbl = sprintf("p = %s", formatC(p_enrich, format = "fg", digits = 2)))
stopifnot(nrow(dC) == nrow(c_rows))
p1 <- dC %>% filter(key == "P1")
c_sub <- sprintf("P1 not supported (ratio %.2f, 95%% CI %.2f–%.2f); P2 holds;\nP1 is not significant under any sensitivity variant",
                 p1$ratio, p1$ratio_ci95_lo, p1$ratio_ci95_hi)

pC <- ggplot(dC, aes(y = lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  geom_segment(aes(x = 1, xend = ratio, yend = lab, colour = col_val), linewidth = 0.65) +
  geom_point(aes(x = ratio, colour = col_val, shape = grp), size = 1.9) +
  geom_text(aes(x = pmax(ratio, 1) + 0.06, label = p_lbl), hjust = 0, size = 2.1, colour = "grey15") +
  scale_colour_identity() +
  scale_shape_manual(values = c("Fixed in advance" = 16, "Sensitivity" = 17), name = NULL) +
  scale_x_continuous(limits = c(0, 2.5), breaks = seq(0, 2, 0.5)) +
  labs(x = "Observed / null interface frequency", y = NULL,
       title = "Predictions fixed in advance",
       subtitle = c_sub) +
  theme_fig4 + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
                     legend.margin = margin(0, 0, 0, 0))

# ==============================================================================
# D: an unresolved placement
# ==============================================================================
pD <- load_png_panel(file.path(REND, "fig4D_vf24_monomer.png"),
                     title = "VF_24, PF13354 TMP window",
                     subtitle = "Endolysin (green) placement unresolved\n(inter-domain PAE 26.7 Å)")

# ==============================================================================
# E: pocket vs scaffold lDDT against the primary crystal
# ==============================================================================
fam_ref <- c(PF00144 = "PF00144 vs 1cef", PF13354 = "PF13354 vs 1bue")
dE <- lddt_df %>% filter(primary_reference, atom_set == "CA") %>%
  mutate(fam_lab = factor(fam_ref[family], levels = fam_ref),
         grp = case_when(source_type == "crystal" ~ "Other crystal",
                         class == "VF" ~ "Virion_fusion", TRUE ~ "Surface_lysis_fusion"),
         grp = factor(grp, levels = c("Virion_fusion", "Surface_lysis_fusion", "Other crystal")))
nE <- dE %>% filter(source_type == "af3", pass_triad_plddt80) %>% count(fam_lab)
pE1 <- ggplot(dE, aes(lddt_scaffold, lddt_pocket)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  geom_point(data = filter(dE, source_type == "af3", pass_triad_plddt80), aes(colour = grp), size = 1.3, alpha = 0.85) +
  geom_point(data = filter(dE, source_type == "af3", !pass_triad_plddt80), aes(colour = grp),
             size = 1.3, shape = 21, fill = "white", stroke = 0.55) +
  geom_point(data = filter(dE, source_type == "crystal"), shape = 2, colour = "grey10", size = 1.5, stroke = 0.5) +
  facet_wrap(~ fam_lab, nrow = 1) +
  scale_colour_manual(values = c(STATE_COL[c("Virion_fusion", "Surface_lysis_fusion")], "Other crystal" = "grey10"),
                      breaks = c("Virion_fusion", "Surface_lysis_fusion"),
                      labels = c(Virion_fusion = "Tail-protein fusion", Surface_lysis_fusion = "SLH/lysin-domain"),
                      name = NULL) +
  guides(colour = guide_legend(override.aes = list(shape = 16, size = 1.8))) +
  coord_equal(xlim = c(0.25, 0.9), ylim = c(0.25, 0.9)) +
  labs(x = "Scaffold CA-lDDT", y = "Pocket CA-lDDT (≤ 10 Å of Ser Oγ)",
       title = "Pocket vs rest of the SBL fold",
       subtitle = "Triangles: other crystals of the family; open: triad pLDDT < 80") +
  theme_fig4 + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

dE2 <- lres_df %>% filter(source_type == "af3") %>%
  semi_join(filter(lddt_df, pass_triad_plddt80, source_type == "af3"), by = "structure_id") %>%
  group_by(family, hmm_col, pocket) %>%
  summarise(med = median(ca_lddt, na.rm = TRUE), lo = quantile(ca_lddt, 0.25, na.rm = TRUE),
            hi = quantile(ca_lddt, 0.75, na.rm = TRUE), .groups = "drop") %>%
  mutate(fam_lab = factor(fam_ref[family], levels = fam_ref))
pE2 <- ggplot(dE2, aes(hmm_col, med)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") +
  geom_line(linewidth = 0.35, colour = "grey30") +
  geom_point(data = filter(dE2, pocket), colour = STATE_COL[["Hydrolytic"]], size = 0.9) +
  facet_wrap(~ fam_lab, ncol = 1, scales = "free_x") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5)) +
  labs(x = "Pfam HMM column", y = "CA-lDDT (median, IQR)",
       title = "Per-column lDDT of the AF3 models (triad pLDDT ≥ 80)",
       subtitle = "Red: pocket columns") +
  theme_fig4

row2 <- (wrap_tagged(pB, "B") | wrap_tagged(pC, "C") | wrap_tagged(pD, "D")) + plot_layout(widths = c(1, 1.15, 0.8))
row3 <- wrap_tagged((pE1 | pE2) + plot_layout(widths = c(1.15, 1)), "E")
figS <- wrap_plots(pA_full, row2, row3, ncol = 1, heights = c(1.05, 1, 0.95))
save_fig(figS, file.path(OUT, "FigS_Structure_Tests"), 228)
