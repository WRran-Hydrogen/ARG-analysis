#!/usr/bin/env Rscript
# ==============================================================================
# Figure 4 - structure of the co-opted SBL domains (PF00144, PF13354, PF00905 motifs).
#
#   A  Active-site geometry in AF3 fusion models. PyMOL superpositions (VF_06 on
#      1cef; VF_24 on 1bue) and triad / oxyanion-hole distances for the 37/39
#      models with triad pLDDT >= 80 (LY_38/39 excluded) against bacterial
#      crystals. Oxyanion hole = backbone N of the catalytic Ser and of the
#      residue after the motif-3 Gly (Ambler 237 in class A, T301 in 1cef,
#      A318 in AmpC). The geometry is compatible with catalysis; AF3 builds it
#      from homologous templates, so this does not show activity.
#   B  Motif-3 and subsite composition by ASR tip state.
#      PF00144 (family-wide, Architecture_Class_Motif_Residues): motif 3 is HxG
#      in bacterial and viral SBL-only tips as well as in virion fusions, so HxG
#      is inherited, not gained with fusion; KTG is confined to hydrolytic
#      bacteria.
#      PF13354 (the 44 tips of the Fig. 3 PF13354_Fused Contrast-FEL set, split
#      by tip state with 33_fig4_panelB_tipstate_composition_2026.py): Ambler 235
#      T/S, E233 and Q214 are lost in every viral tip of the set, fused or not;
#      Ile at 235 (KIG) and Gly at 233 are fixed only in the virion fusions
#      (9 tips, about one gain event).
#      PF00905 (ASR tree tips grouped by lineage, partial-ORF tips excluded;
#      39_pf00905_pseudo_pbp_lineage_2026.py): the core residues of SxxK, SxN and
#      KTG are kept in every viral complete-PBP tip (S/K 160/160, S/N 162/162,
#      K 162/162), as in bacterial PBPs. The single-domain viral clade from gut
#      Bacteroidota (Ancient_HGT_Clades P-PF00905-VC001, UFBoot 100, B->V;
#      341 sequences, 99 % Digestive) has lost the SxxK Lys (H/Q/R) and the KTG
#      Lys/Thr (MQG, KQG), and often the motif-1 loop (gap); SxN is kept. Grouped
#      by clade, not by motif state, so the panel is not circular. Complete PBPs
#      arrived whole by HGT, so there is no new fusion interface to model.
#      Column labels give the CA distance to the catalytic Ser in 1cef / 1bue
#      (not for PF00905: in 1k25 the SxN Ser residues S395/S396 have no
#      coordinates, so HMM columns 102-103 have no reference distance).
#   C  Where the fused partner sits. The 8 PF00144 SBL -> C-terminal
#      Phage_tail_CBM models with >= 4 confident interface columns, superposed
#      on the VF_06 SBL, and the per-model interface map along the SBL HMM
#      (confident = heavy atoms <= 5 A and pair PAE < 10 A; face = columns hit
#      in >= 2 of the 14 C-layout models). The CBM docks on one face about
#      25 A from the Ser in every model; the face holds no catalytic-motif
#      column and is not enriched for Contrast-FEL shift sites (descriptive;
#      36_fig4_panelC_docking_face_2026.py). PF13354 and N-terminal-partner
#      PF00144 models do not place the partner (inter-domain PAE > 23 A).
#
# Moved to FigS_Structure_Tests: single-domain 3D patch tests, the 39-model
# Ser-partner scan, and the interface predictions fixed in advance (P1-P3).
# The homotrimer test (T1 not supported) is reported as text and the table
# panelD_trimer/Fig4D_Trimer_Model_Summary_2026.tsv, not as a figure.
#
# Inputs: results/reanalysis_2026/07_structure_fig4/{panelABC_metrics,panelC_docking_face,pymol_renders}
# Output: figures/main_2026/Fig4_Structure_And_Cooption.{pdf,tiff}
# Usage:  Rscript scripts/visualization/05_plot_fig4_structure_cooption_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork); library(png); library(grid); library(ggrepel)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
S4   <- file.path(BASE, "results", "reanalysis_2026", "07_structure_fig4")
ABC  <- file.path(S4, "panelABC_metrics")
DOCK <- file.path(S4, "panelC_docking_face")
REND <- file.path(S4, "pymol_renders")
CF_PATH <- file.path(BASE, "results", "reanalysis_2026", "05_selection_pressure",
                     "architecture_sets", "Architecture_ContrastFEL_Sites_2026.tsv")
OUT  <- file.path(BASE, "figures", "main_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(script_dir, "sbl_palette_2026.R"))
source(file.path(script_dir, "fig4_common_2026.R"))

# ---- Read data ----------------------------------------------------------------
geom_df  <- read_tsv(file.path(ABC, "Fig4A_Catalytic_Geometry_2026.tsv"), show_col_types = FALSE)
sub_df   <- read_tsv(file.path(ABC, "Fig4B_Subsite_Composition_2026.tsv"), show_col_types = FALSE)
tip_df   <- read_tsv(file.path(ABC, "Fig4B_Subsite_By_TipState_2026.tsv"), show_col_types = FALSE)
dock_col <- read_tsv(file.path(DOCK, "Fig4C_Docking_Face_Columns_2026.tsv"), show_col_types = FALSE)
dock_mod <- read_tsv(file.path(DOCK, "Fig4C_Docking_Face_Models_2026.tsv"), show_col_types = FALSE)
cf_all   <- read_tsv(CF_PATH, show_col_types = FALSE)

ser_dist <- cf_all %>%
  filter(set_id %in% c("PF00144_VirionFusion_bact", "PF13354_Fused")) %>%
  transmute(family, hmm_col, ref_dist_ser_A) %>%
  distinct(family, hmm_col, .keep_all = TRUE)
dist_lab <- function(fam, col) {
  d <- ser_dist$ref_dist_ser_A[ser_dist$family == fam & ser_dist$hmm_col == col]
  sprintf("%.1f Å", d)
}

# ==============================================================================
# PANEL A: active-site geometry
# ==============================================================================
pA_img1 <- load_png_panel(file.path(REND, "fig4A_pf00144_pocket.png"),
                          title = "PF00144: VF_06 (blue) on 1cef (grey)",
                          subtitle = "Motif 3 HPG vs HTG", pad_frac = 0.01)
pA_img2 <- load_png_panel(file.path(REND, "fig4A_pf13354_pocket_kig.png"),
                          title = "PF13354: VF_24 (blue) on 1bue (grey)",
                          subtitle = "Motif 3 KIG vs KTG (orange)", pad_frac = 0.01)

METRIC_LEVELS <- c("Ser Oγ–Lys Nζ", "Ser Oγ–motif 2 O", "Oxyanion hole N–N")
dA <- geom_df %>%
  filter(pass_triad_plddt80) %>%
  mutate(short_id = ifelse(source_type == "crystal", sub("_.*", "", structure_id),
                           sub("_[0-9]+_.*", "", sub("^F4_PF[0-9]+_", "", structure_id)))) %>%
  select(short_id, source_type, family, asr_tip_state, pass_plddt80,
         ser_og_lys1_nz, ser_og_motif2_polar, oxyanion_hole_n_n) %>%
  pivot_longer(c(ser_og_lys1_nz, ser_og_motif2_polar, oxyanion_hole_n_n),
               names_to = "metric", values_to = "dist_A") %>%
  filter(!is.na(dist_A)) %>%
  mutate(metric_lab = factor(metric, levels = c("ser_og_lys1_nz", "ser_og_motif2_polar", "oxyanion_hole_n_n"),
                             labels = METRIC_LEVELS),
         y_num = match(as.character(metric_lab), rev(METRIC_LEVELS)),
         family = factor(family, levels = c("PF00144", "PF13354")))

crys <- dA %>% filter(source_type == "crystal") %>%
  mutate(crys_role = ifelse(short_id %in% c("1cef", "1bue"), "Template crystal", "Other crystal"))
af3  <- dA %>% filter(source_type != "crystal")
# Median over every shown model (triad pLDDT >= 80, the 37/39 in the subtitle); the
# SBL-domain pLDDT < 80 models are only drawn open, not dropped from the median.
af3_med <- af3 %>%
  group_by(family, metric_lab, y_num) %>% summarise(med = median(dist_A), .groups = "drop")

pA_plot <- ggplot() +
  geom_point(data = filter(af3, pass_plddt80), aes(dist_A, y_num, colour = asr_tip_state),
             position = position_jitter(height = 0.12, width = 0, seed = 42), size = 1.1, alpha = 0.85) +
  geom_point(data = filter(af3, !pass_plddt80), aes(dist_A, y_num, colour = asr_tip_state),
             position = position_jitter(height = 0.08, width = 0, seed = 43),
             size = 1.2, shape = 21, fill = "white", stroke = 0.55) +
  geom_segment(data = af3_med, aes(x = med, xend = med, y = y_num - 0.24, yend = y_num + 0.24),
               colour = "grey10", linewidth = 0.6) +
  geom_point(data = crys, aes(dist_A, y_num + 0.30, shape = crys_role),
             colour = "grey10", fill = "grey25", size = 1.5, stroke = 0.45) +
  facet_grid(family ~ .) +
  scale_colour_manual(values = STATE_COL[c("Virion_fusion", "Surface_lysis_fusion")],
                      labels = c(Virion_fusion = "Tail-protein fusion", Surface_lysis_fusion = "SLH/lysin-domain fusion"),
                      name = "AF3 model") +
  scale_shape_manual(values = c("Template crystal" = 23, "Other crystal" = 2), name = NULL) +
  scale_y_continuous(breaks = 1:3, labels = rev(METRIC_LEVELS), limits = c(0.6, 3.55)) +
  scale_x_continuous(limits = c(2.4, 5.25), breaks = seq(2.5, 5.0, 0.5)) +
  labs(x = "Distance (Å)", y = NULL, title = "Triad and oxyanion-hole distances",
       subtitle = "37/39 models with triad pLDDT ≥ 80; bar: median
Open circle: SBL-domain pLDDT 73–79") +
  guides(colour = guide_legend(order = 1, nrow = 2, override.aes = list(size = 1.6, shape = 16)),
         shape = guide_legend(order = 2, nrow = 2)) +
  theme_fig4 +
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.5, "mm"),
        panel.grid.major.y = element_blank(), strip.text.y = element_text(angle = 0))

pA_full <- wrap_tagged((pA_img1 | pA_img2 | pA_plot) + plot_layout(widths = c(1, 1, 1.12)), "A")

# ==============================================================================
# PANEL B: motif 3 and subsites by tip state
# ==============================================================================
# PF00144: family-wide tip states
b1_rows <- tribble(
  ~domain,     ~state,          ~row_lab,
  "Bacterial", "Hydrolytic",    "Bacterial hydrolytic",
  "Bacterial", "SBL_only",      "Bacterial single-domain SBL",
  "Bacterial", "Other",         "Bacterial other fusion",
  "Viral",     "SBL_only",      "Viral single-domain SBL",
  "Viral",     "Virion_fusion", "Viral tail-protein fusion"
)
dB1 <- sub_df %>%
  filter(source == "Architecture_Class_Motif_Residues", family == "PF00144", hmm_col %in% 285:287) %>%
  inner_join(b1_rows, by = c("domain", "state")) %>%
  group_by(domain, state) %>% mutate(n_state = max(n_total)) %>% ungroup() %>%
  mutate(row_lab = sprintf("%s (%d)", row_lab, n_state)) %>%
  select(row_lab, domain, state, hmm_col, composition, chem_class, proportion)
b1_levels <- rev(unique(dB1$row_lab[order(match(paste(dB1$domain, dB1$state),
                                                 paste(b1_rows$domain, b1_rows$state)))]))
b1_cols <- setNames(sprintf("%s\n%s", c("H298", "T299", "G300"),
                            vapply(285:287, function(c) dist_lab("PF00144", c), "")), 285:287)

# PF13354: the PF13354_Fused Contrast-FEL set, split by tip state
b2_map <- function(domain, state) {
  case_when(domain == "Bacterial" ~ "Bacterial (matched clade)",
            state %in% c("SBL_only", "Other") ~ "Viral, no SBL-partner fusion",
            state == "Surface_lysis_fusion" ~ "Viral SLH/lysin-domain fusion",
            state == "Virion_fusion" ~ "Viral tail-protein fusion")
}
b2_order <- c("Bacterial (matched clade)", "Viral, no SBL-partner fusion",
              "Viral SLH/lysin-domain fusion", "Viral tail-protein fusion")
dB2 <- tip_df %>%
  filter(set_id == "PF13354_Fused") %>%
  mutate(grp = b2_map(domain, state)) %>%
  pool_composition(grp) %>%
  mutate(row_lab = sprintf("%s (%d)", grp, n_tips))
b2_levels <- rev(unique(dB2$row_lab[order(match(dB2$grp, b2_order))]))
b2_cols <- setNames(sprintf("%s\n%s", c("N214", "D233", "K234", "A235", "G236"),
                            vapply(c(185, 203:206), function(c) dist_lab("PF13354", c), "")),
                    c(185, 203:206))

# PF00905: grouped by lineage on the ASR tree, not by motif state (39_pf00905_pseudo_pbp_lineage_2026.py).
# The clade is the single-domain viral lineage from gut Bacteroidota (Ancient_HGT_Clades P-PF00905-VC001,
# UFBoot 100, B->V); partial-ORF tips excluded; gaps kept, because the motif-1 loop is often deleted.
AA_CHEM <- c(S = "Hydroxyl", T = "Hydroxyl", H = "Basic", K = "Basic", R = "Basic", D = "Acidic", E = "Acidic",
             N = "Amide", Q = "Amide", I = "Hydrophobic", V = "Hydrophobic", L = "Hydrophobic", F = "Hydrophobic",
             W = "Hydrophobic", A = "Hydrophobic", M = "Hydrophobic", G = "Glycine", P = "Proline", `-` = "Gap")
b3_rows <- tribble(
  ~lineage,                 ~row_lab,
  "Bacterial_Complete_PBP", "Bacterial multidomain PBP",
  "Bacterial_SBL_only",     "Bacterial TP domain only",
  "Viral_Complete_PBP",     "Viral multidomain PBP",
  "Viral_VC001_lineage",    "Viral gut-Bacteroidota clade"
)
b3_cols <- c(`44` = "S\nSxxK", `47` = "K\nSxxK", `102` = "S\nSxN", `104` = "N\nSxN",
             `238` = "K\nKTG", `239` = "T\nKTG")
lin_res <- read_tsv(file.path(S4, "pf00905_pseudo_pbp", "PF00905_Motif_Residues_By_Lineage_2026.tsv"),
                    show_col_types = FALSE)
dB3 <- lin_res %>%
  filter(hmm_col %in% as.integer(names(b3_cols))) %>%
  inner_join(b3_rows, by = "lineage") %>%
  rowwise() %>%
  mutate(chem = list({
    v <- parse_comp(composition)
    tapply(v, ifelse(names(v) %in% names(AA_CHEM), AA_CHEM[names(v)], "Other"), sum)
  })) %>%
  ungroup() %>%
  mutate(chem_class = lapply(chem, names), count = lapply(chem, as.integer)) %>%
  select(-chem) %>%
  unnest(c(chem_class, count)) %>%
  group_by(lineage, hmm_col) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup() %>%
  mutate(row_lab = sprintf("%s (%d)", row_lab, n_tips))
b3_levels <- rev(unique(dB3$row_lab[order(match(dB3$lineage, b3_rows$lineage))]))

pB1 <- composition_plot(dB1, b1_levels, b1_cols,
                        title = "PF00144 motif 3: HxG is inherited",
                        subtitle = "KTG only in hydrolytic bacteria
Family-wide tip states")
pB2 <- composition_plot(dB2, b2_levels, b2_cols,
                        title = "PF13354 subsites change across the viral clade",
                        subtitle = "KIG and G233 only in tail-protein fusions (9 tips ≈ one gain)
Tips of the Fig. 3 PF13354_Fused set")

pB3 <- composition_plot(dB3, b3_levels, b3_cols,
                        title = "PF00905: motifs eroded in one gut-phage clade",
                        subtitle = "Single-domain viral clade from gut Bacteroidota (UFBoot 100, 341 seqs)\nSxxK Lys and KTG lost, motif-1 loop often deleted (gap); SxN kept")

pB_top <- ((pB1 + theme(legend.position = "none")) | (pB3 + theme(legend.position = "none"))) +
  plot_layout(widths = c(0.78, 1.32))
pB_bot <- (pB2 + theme(legend.position = "right", legend.margin = margin(0, 0, 0, 2),
                       legend.box.spacing = unit(1, "mm")) +
             guides(fill = guide_legend(ncol = 1)))
pB_full <- wrap_tagged((wrap_elements(full = pB_top) / wrap_elements(full = pB_bot)) +
                         plot_layout(heights = c(1, 0.95)), "B")

# ==============================================================================
# PANEL C: where the C-terminal Phage_tail_CBM docks
# ==============================================================================
pC_img <- load_png_panel(file.path(REND, "fig4C_cbm_docking_overlay.png"),
                         title = "8 models superposed on the VF_06 SBL",
                         subtitle = "Green: Phage_tail_CBM; amber: docking face
Red: catalytic Ser136",
                         pad_frac = 0.02)

n_face_docked <- sum(dock_mod$face_docked)
mod_order <- dock_mod %>% arrange(n_face_cols, desc(model)) %>% pull(model)
face_cols <- dock_col$hmm_col[dock_col$face]
face_runs <- split(face_cols, cumsum(c(1, diff(face_cols) > 3)))
face_rect <- tibble(xmin = sapply(face_runs, min) - 0.5, xmax = sapply(face_runs, max) + 0.5)

iface_long <- dock_mod %>%
  select(model, interface_cols) %>%
  filter(!is.na(interface_cols)) %>%
  separate_rows(interface_cols, sep = ";") %>%
  transmute(model, hmm_col = as.integer(interface_cols)) %>%
  mutate(on_face = hmm_col %in% face_cols, model = factor(model, levels = mod_order))

motif_df <- dock_col %>% filter(motif_role != "Background") %>%
  mutate(motif = recode(motif_role, Motif1_SXXK = "SxxK", Motif2_SDN_YAN_SXN = "YxN", Motif3_KTG = "HxG"))
motif_lab <- motif_df %>% group_by(motif) %>% summarise(x = mean(hmm_col), .groups = "drop")
cf_sites <- dock_col %>% filter(shift != "") %>%
  mutate(shift = factor(shift, levels = c("lower_in_test", "higher_in_test"),
                        labels = c("Lower ω in tail-protein fusion", "Higher ω in tail-protein fusion")))

x_scale <- list(scale_x_continuous(breaks = c(1, 50, 100, 150, 200, 250, 300), expand = c(0, 0)),
                coord_cartesian(xlim = c(0.5, 318.5), clip = "off"))
face_layer <- geom_rect(data = face_rect, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
                        inherit.aes = FALSE, fill = "#E6AB02", alpha = 0.22)

pC_motif <- ggplot() + face_layer +
  geom_segment(data = motif_df, aes(x = hmm_col, xend = hmm_col, y = 0, yend = 1),
               colour = STATE_COL[["Hydrolytic"]], linewidth = 0.5) +
  geom_text(data = motif_lab, aes(x = x, y = 1.25, label = motif), size = 2.1, vjust = 0,
            colour = STATE_COL[["Hydrolytic"]], fontface = "bold") +
  x_scale + scale_y_continuous(expand = c(0, 0)) + expand_limits(y = c(0, 2.4)) +
  labs(x = NULL, y = NULL, title = "PF00144 Phage_tail_CBM docks on one SBL face, ~25 Å from Ser",
       subtitle = sprintf(paste0("CBM contacts (≤ 5 Å, pair PAE < 10 Å) in the 14 SBL → C-terminal CBM models;
",
                                 "green: on the shared face (amber band), grey: elsewhere; %d models with ≥ 4 face columns"),
                          n_face_docked)) +
  theme_fig4 + theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.border = element_blank(),
                     panel.grid = element_blank(), panel.grid.major = element_blank(), plot.margin = margin(1, 4, 0, 2))

pC_map <- ggplot(iface_long, aes(x = hmm_col, y = model)) + face_layer +
  geom_tile(aes(fill = on_face), width = 1.6, height = 0.72) +
  geom_text(data = dock_mod, aes(x = 321, y = model, label = sprintf("%.1f", ser_partner_min_dist_A)),
            inherit.aes = FALSE, hjust = 0, size = 2.0, colour = "grey20") +
  annotate("text", x = 321, y = length(mod_order) + 1.5, label = "Ser–CBM (Å)", hjust = 0, size = 2.0,
           fontface = "bold", colour = "grey20") +
  scale_fill_manual(values = c(`TRUE` = STATE_COL[["Surface_lysis_fusion"]], `FALSE` = "grey45"),
                    guide = "none") +
  scale_y_discrete(limits = mod_order, expand = expansion(add = c(0.6, 1.2))) +
  x_scale +
  labs(x = NULL, y = NULL) +
  theme_fig4 + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                     panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "grey93"),
                     plot.margin = margin(0, 30, 0, 2))

pC_cf <- ggplot(cf_sites, aes(x = hmm_col, y = shift)) + face_layer +
  geom_segment(aes(xend = hmm_col, y = as.numeric(shift) - 0.35, yend = as.numeric(shift) + 0.35, colour = shift),
               linewidth = 0.45) +
  scale_colour_manual(values = c("Lower ω in tail-protein fusion" = STATE_COL[["Virion_fusion"]],
                                 "Higher ω in tail-protein fusion" = ENR_HIGH), guide = "none") +
  scale_y_discrete(labels = c("Lower ω in tail-protein fusion" = "Lower ω", "Higher ω in tail-protein fusion" = "Higher ω")) +
  x_scale +
  labs(x = "PF00144 HMM column (SBL domain)", y = NULL,
       caption = paste0("Bottom: Contrast-FEL sites, tail-protein fusion vs bacterial relatives (q < 0.1).
",
                        "Face: 0/10 catalytic-motif columns; 4/15 lower-ω sites vs 51/303 elsewhere (Fisher p = 0.25)")) +
  theme_fig4 + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), plot.margin = margin(0, 30, 1, 2),
                     plot.caption = element_text(size = 6, colour = "grey30", hjust = 0))

pC_track <- (pC_motif / pC_map / pC_cf) + plot_layout(heights = c(0.16, 1, 0.22))
pC_full <- wrap_tagged((pC_img | wrap_elements(full = pC_track)) + plot_layout(widths = c(0.62, 1.38)), "C")

# ==============================================================================
# Assemble and export (183 mm wide)
# ==============================================================================
fig4 <- wrap_plots(pA_full, pB_full, pC_full, ncol = 1, heights = c(0.92, 1.62, 1.08))
save_fig(fig4, file.path(OUT, "Fig4_Structure_And_Cooption"), 240)
