# ARCHIVED (superseded by scripts/visualization/03_plot_fig3_selection_architecture_2026.R). Kept for provenance; output Fig3_Selection_And_Architecture.{pdf,tiff} is in this folder.
#!/usr/bin/env Rscript
# ==============================================================================
# Figure 3 - selection on the SBL domain after changes of protein architecture
# Main-text families PF00144, PF00905 and PF13354.
#
#   A  Family level: per-site codon omega (Nei-Gojobori, HMM match columns) of the catalytic motif core (SxxK,
#      SDN / YAN / SxN, KTG) against all other columns (Mann-Whitney p from Catalytic_Motif_Purifying_Proof_2026.tsv).
#   B  Family level, structure: per-site omega against distance to the catalytic serine (reference crystal structure),
#      sites coloured by class (catalytic core / high diversification: MEME p < 0.05 and omega >= 0.5 / background);
#      the three families pooled, LOESS fit.
#   C  RELAX on branches labelled by the reconstructed architecture (posterior mode of the 200 stochastic maps,
#      Fig. 2): K of the viral Test branches of each class against their bacterial relatives (K < 1 relaxed, K > 1
#      intensified); text K and BH q over the six RELAX tests (the four shown plus the two comparisons within viral
#      clades of the supplementary figure). Subtitle: third-position dS saturated in every set (Xia I_SS >= I_SS.c),
#      and the share of sites in the omega < 1 classes of the alternative model.
#      Legend sentence: "K > 1 denotes intensified selection. In every comparison 88-95 % of sites fall in omega < 1
#      classes, and Contrast-FEL finds at most three sites with omega > 1 on Test branches; the shifts therefore reflect
#      changes in purifying selection (Supplementary Fig. Sx)." Omega classes, within-viral comparisons and shallow
#      subsets: scripts/visualization/plot_figS_relax_omega_sensitivity_2026.R.
#   D  Catalytic-site constraint at the protein level (independent of synonymous saturation): amino-acid entropy of
#      the motif core relative to the rest of the domain, per reconstructed architecture state and domain, rarefied to
#      8 sequences (500 draws; point = mean, bar = 95 % of draws).
#   E  Residues at the motif core per architecture state: sequence logo per class, letter height = residue frequency
#      (glyphs from ggseqlogo); residues that differ from the most frequent residue of the bacterial reference class of
#      the family (hydrolytic SBL; PF00905: complete PBP) in the class colour.
#   F  Contrast-FEL for the four comparisons of C: number of sites whose dN differs between Test and Reference
#      branches (p < 0.05), left = lower on Test branches, right = higher; dark = within 10 Å of the catalytic serine
#      (reference crystal structure).
#      Sites flagged ser_codon_box_switch are left out (Ser in every sequence, coded by both TCN and AGY: MG94 scores
#      the switch as beta > 0 through a Thr / Cys intermediate although no residue changes; 4 sites at p < 0.05,
#      all catalytic serines).
#
# Inputs (results/reanalysis_2026/):
#   05_selection_pressure/PerSite_Domain_Selection_Metrics_2026.tsv, Catalytic_Motif_Purifying_Proof_2026.tsv
#   06_structure_and_ecology/PerSite_3D_Biophysics_2026.tsv
#   05_selection_pressure/architecture_sets/Architecture_RELAX_Summary_2026.tsv, Architecture_RELAX_Omega_Classes_2026.tsv,
#     Architecture_ContrastFEL_Sites_2026.tsv (scripts/local_analysis/summarize_architecture_hyphy_2026.R),
#     Architecture_Class_Site_Constraint_2026.tsv, Architecture_Class_Motif_Residues_2026.tsv
#     (scripts/local_analysis/architecture_class_site_conservation_2026.R)
# Output: figures/main_2026/Fig3_Selection_And_Architecture.{pdf,tiff}
# Usage:  Rscript scripts/visualization/archive/fig3_v1/plot_fig3_selection_architecture_2026.R
# Needs:  R packages ggplot2, dplyr, tidyr, readr, patchwork, scales, ggh4x, ggseqlogo (CRAN)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork); library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
SEL <- file.path(BASE, "results", "reanalysis_2026", "05_selection_pressure")
ARCH <- file.path(SEL, "architecture_sets")
ECO <- file.path(BASE, "results", "reanalysis_2026", "06_structure_and_ecology")
OUT <- file.path(BASE, "figures", "main_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(BASE, "scripts", "visualization", "sbl_palette_2026.R"))  # STATE_LAB, STATE_COL, ENR_HIGH
FAMS <- c("PF00144", "PF00905", "PF13354")
FAM_LAB <- c("PF00144" = "PF00144 (β-lactamase)", "PF00905" = "PF00905 (Transpeptidase)",
             "PF13354" = "PF13354 (β-lactamase2)")
FAM_SHORT <- c("PF00144" = "PF00144", "PF00905" = "PF00905", "PF13354" = "PF13354")
# the light grey of "SBL domain only" in the trees is too pale for points and text
PT_COL <- STATE_COL
PT_COL[["SBL_only"]] <- "#8C8C8C"
PT_COL[["Other"]] <- "#5E5E5E"
SITE_COL <- c("Catalytic motif core" = "grey10", "High diversification" = ENR_HIGH, "Background" = "grey78")
BLOCK_LAB <- c("Motif1_SXXK" = "SxxK", "Motif2_SDN_YAN_SXN" = "SDN / YAN / SxN", "Motif3_KTG" = "KTG",
               "OmegaLoop_E166" = "Ω-loop")

theme_fig <- theme_bw(base_size = 8.5) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
        panel.border = element_rect(linewidth = 0.4, colour = "grey40"),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 6.2, colour = "grey15"),
        axis.title = element_text(size = 7),
        strip.background = element_rect(fill = "grey92", colour = "grey50", linewidth = 0.35),
        strip.text = element_text(size = 6.6, face = "bold", margin = margin(2, 3, 2, 3)),
        legend.key.size = unit(2.6, "mm"),
        legend.text = element_text(size = 5.9),
        legend.title = element_text(size = 6.4, face = "bold"),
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
read_opt <- function(f) if (file.exists(f)) read_tsv(f, show_col_types = FALSE) else NULL
placeholder <- function(title, msg) ggplot() + annotate("text", 0, 0, label = msg, size = 2.2, colour = "grey40") +
  theme_void() + labs(title = title) +
  theme(plot.title = element_text(size = 7.4, face = "bold"), plot.tag = element_text(size = 12, face = "bold"),
        plot.margin = margin(4, 4, 4, 14))

# ---- data -----------------------------------------------------------------------------------------------------
bio <- read_tsv(file.path(ECO, "PerSite_3D_Biophysics_2026.tsv"), show_col_types = FALSE) %>%
  filter(family %in% FAMS) %>%
  mutate(fam_lab = factor(FAM_SHORT[family], FAM_SHORT),
         site = case_when(in_catalytic_motif_core ~ "Catalytic motif core",
                          site_class == "2_High_Diversification_Sites" ~ "High diversification",
                          site_class == "4_Low_Occupancy" ~ NA_character_,
                          TRUE ~ "Background"),
         site = factor(site, names(SITE_COL)))
proof <- read_tsv(file.path(SEL, "Catalytic_Motif_Purifying_Proof_2026.tsv"), show_col_types = FALSE) %>%
  filter(family %in% FAMS)

relax <- read_opt(file.path(ARCH, "Architecture_RELAX_Summary_2026.tsv"))
omc <- read_opt(file.path(ARCH, "Architecture_RELAX_Omega_Classes_2026.tsv"))
cfel <- read_opt(file.path(ARCH, "Architecture_ContrastFEL_Sites_2026.tsv"))
if (!is.null(cfel)) cfel <- cfel %>% filter(!coalesce(as.logical(ser_codon_box_switch), FALSE))  # serine codon-box artefacts (header)
cons <- read_tsv(file.path(ARCH, "Architecture_Class_Site_Constraint_2026.tsv"), show_col_types = FALSE)
resid <- read_tsv(file.path(ARCH, "Architecture_Class_Motif_Residues_2026.tsv"), show_col_types = FALSE)

# ---- A: catalytic core vs rest of the domain (family level) ---------------------------------------------------
dA <- bio %>% filter(!is.na(site), !is.na(codon_omega_ng)) %>%
  mutate(grp = ifelse(site == "Catalytic motif core", "Motif core", "Other columns"),
         grp = factor(grp, c("Other columns", "Motif core")))
labA <- proof %>% transmute(fam_lab = factor(FAM_SHORT[family], FAM_SHORT), lab = fmt_p(MW_p_omega_motif_lt_bg),
                            med = sprintf("%.2f vs %.2f", motif_median_omega_ng, bg_median_omega_ng))
pA <- ggplot(dA, aes(grp, codon_omega_ng)) +
  geom_boxplot(data = filter(dA, grp == "Other columns"), width = 0.55, outlier.shape = NA, fill = "grey92",
               colour = "grey45", linewidth = 0.3) +
  geom_jitter(data = filter(dA, grp == "Other columns"), width = 0.16, height = 0, size = 0.25, colour = "grey65",
              alpha = 0.6) +
  geom_boxplot(data = filter(dA, grp == "Motif core"), width = 0.55, outlier.shape = NA, fill = NA,
               colour = "grey25", linewidth = 0.3) +
  geom_jitter(data = filter(dA, grp == "Motif core"), width = 0.12, height = 0, size = 0.9, shape = 18,
              colour = "grey10") +
  geom_text(data = labA, aes(x = 1.5, y = 1.22, label = lab), size = 1.9, colour = "grey15", inherit.aes = FALSE) +
  facet_wrap(~fam_lab, nrow = 1) +
  scale_y_continuous(breaks = seq(0, 1.2, 0.4), limits = c(0, 1.3)) +
  labs(x = NULL, y = "Per-site ω (Nei–Gojobori)", title = "Catalytic core under purifying selection",
       subtitle = "family-level codon alignments") +
  theme_fig + theme(axis.text.x = element_text(size = 5.8, angle = 30, hjust = 1))

# ---- B: omega vs distance to the catalytic serine -------------------------------------------------------------
dB <- bio %>% filter(!is.na(site), !is.na(codon_omega_ng), !is.na(ref_dist_ser_A))
pB <- ggplot(dB, aes(ref_dist_ser_A, codon_omega_ng)) +
  annotate("rect", xmin = -Inf, xmax = 10, ymin = -Inf, ymax = Inf, fill = "grey94") +
  geom_point(data = filter(dB, site == "Background"), aes(colour = site), size = 0.35, alpha = 0.7) +
  geom_point(data = filter(dB, site == "High diversification"), aes(colour = site), size = 0.5, alpha = 0.85) +
  geom_point(data = filter(dB, site == "Catalytic motif core"), aes(colour = site), size = 1.1, shape = 18) +
  geom_smooth(method = "loess", formula = y ~ x, span = 0.6, se = TRUE, colour = "grey20", fill = "grey75",
              linewidth = 0.45) +
  annotate("text", x = 5, y = 1.25, label = "< 10 Å", size = 1.9, colour = "grey35") +
  scale_colour_manual(values = SITE_COL, name = NULL) +
  scale_y_continuous(breaks = seq(0, 1.2, 0.4), limits = c(0, 1.3)) +
  labs(x = "Distance to catalytic Ser (Å)", y = "Per-site ω", title = "Constraint decays away from the active site",
       subtitle = "three families pooled; reference crystal structures") +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1), ncol = 1)) +
  theme_fig + theme(legend.position = c(0.98, 0.04), legend.justification = c(1, 0),
                    legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
                    legend.key = element_blank(), legend.text = element_text(size = 5.6))

# ---- C: RELAX --------------------------------------------------------------------------------------------------
# The four comparisons of a viral architecture class with its bacterial relatives (bacterial-to-viral step plus any
# fusion). PF13354_Fused: bacterial sister clade (26 tips) plus 5 viral SBL-only tips. The comparisons within viral
# clades (fusion gain alone), the shallow subsets and the omega classes behind K are in the supplementary figure
# (scripts/visualization/plot_figS_relax_omega_sensitivity_2026.R). Same rows in F.
SET_INFO <- tribble(
  ~set_id,                     ~set_lab,                                                    ~state,          ~y,
  "PF13354_Hydrolytic",        "Hydrolytic SBL (PF13354)\nhitchhiking",                     "Hydrolytic",    4,
  "PF00905_CompletePBP",       "Complete PBP (PF00905)",                                    "Complete_PBP",  3,
  "PF00144_VirionFusion_bact", "Virion fusion (PF00144)",                                   "Virion_fusion", 2,
  "PF13354_Fused",             "Virion / envelope fusion (PF13354)\nref. mostly bacterial", "Virion_fusion", 1)
ROW_LIM <- c(0.45, 4.85)
fmt_q <- function(q) sub("^p", "q", fmt_p(q))

if (!is.null(relax) && nrow(relax)) {
  dC <- relax %>% filter(tier %in% c("primary", "contrast")) %>% inner_join(SET_INFO, by = "set_id") %>%
    mutate(lk = log2(K), sig = !is.na(q_BH) & q_BH < 0.05,
           saturated = !is.na(pos3_unsaturated_sym) & !pos3_unsaturated_sym)
  # share of sites in the omega < 1 classes of the RELAX alternative model: K > 1 then mostly means stronger purifying
  # selection (the omega > 1 class moves with K by construction and is not credible under saturated dS)
  pur <- if (!is.null(omc)) omc %>% filter(set_id %in% dC$set_id, omega_reference < 1) %>%
    group_by(set_id) %>% summarise(share = 100 * sum(proportion), .groups = "drop") else NULL
  sub_lines <- c(paste0("viral class vs its bacterial relatives",
                        if (all(dC$saturated)) "; dS saturated" else "",
                        if (all(dC$sig)) "" else "; open: BH q ≥ 0.05"),
                 if (!is.null(pur) && nrow(pur))
                   sprintf("%d–%d %% of sites ω < 1: shifts in purifying selection",
                           floor(min(pur$share)), ceiling(max(pur$share))))
  lim <- max(1, ceiling(2 * max(abs(dC$lk), na.rm = TRUE)) / 2)
  K_BREAKS <- c(0.25, 0.5, 0.75, 1, 1.5, 2, 4)
  K_BREAKS <- K_BREAKS[abs(log2(K_BREAKS)) <= lim + 1e-9]
  pC <- ggplot(dC, aes(lk, y)) +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "grey96") +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey40") +
    geom_segment(aes(x = 0, xend = lk, yend = y, colour = state), linewidth = 0.6) +
    geom_point(aes(colour = state, fill = ifelse(sig, state, "none")), shape = 21, size = 2.5, stroke = 0.7) +
    geom_text(aes(x = lim * 1.1, label = sprintf("K = %.2f, %s", K, fmt_q(q_BH))), hjust = 0, size = 1.8,
              colour = "grey15") +
    annotate("text", x = -lim * 0.97, y = ROW_LIM[2] - 0.05, label = "← relaxed", hjust = 0, vjust = 1, size = 1.8,
             colour = "grey35") +
    annotate("text", x = lim * 0.97, y = ROW_LIM[2] - 0.05, label = "intensified →", hjust = 1, vjust = 1, size = 1.8,
             colour = "grey35") +
    scale_colour_manual(values = PT_COL, guide = "none") +
    scale_fill_manual(values = c(PT_COL, "none" = "white"), guide = "none") +
    scale_y_continuous(breaks = SET_INFO$y, labels = SET_INFO$set_lab, expand = c(0, 0)) +
    scale_x_continuous(breaks = log2(K_BREAKS), labels = format(K_BREAKS, drop0trailing = TRUE, trim = TRUE),
                       expand = c(0, 0)) +
    coord_cartesian(xlim = c(-lim, lim), ylim = ROW_LIM, clip = "off") +
    labs(x = "RELAX selection-intensity parameter K", y = NULL,
         title = "Selection intensity after an architecture change", subtitle = paste(sub_lines, collapse = "\n")) +
    theme_fig + theme(plot.margin = margin(4, 62, 4, 4), panel.grid.major.y = element_blank(),
                      panel.grid.minor = element_blank(), axis.text.y = element_text(size = 5.6, lineheight = 0.88))
} else {
  pC <- placeholder("Selection intensity after an architecture change", "RELAX results pending")
}

# ---- D: catalytic-site constraint per architecture state (protein level) --------------------------------------
dD <- cons %>% filter(family %in% FAMS) %>%
  mutate(fam_lab = factor(FAM_SHORT[family], FAM_SHORT),
         lab = sprintf("%s, %s (%d)", ifelse(domain == "Viral", "viral", "bact."), STATE_LAB[state], n_tips),
         ord = match(state, c("SBL_only", "Other", "Surface_lysis_fusion", "Virion_fusion", "Complete_PBP",
                              "Hydrolytic")) + ifelse(domain == "Viral", 0.5, 0)) %>%
  group_by(family) %>% arrange(ord, .by_group = TRUE) %>% ungroup() %>%
  mutate(lab = factor(lab, unique(rev(lab))))
pD <- ggplot(dD, aes(constraint, lab)) +
  geom_errorbar(aes(xmin = constraint_lo, xmax = constraint_hi, colour = state), width = 0, linewidth = 0.45,
                orientation = "y") +
  geom_point(aes(colour = state, shape = domain, fill = ifelse(domain == "Viral", state, "none")), size = 1.9,
             stroke = 0.6) +
  facet_grid(fam_lab ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = PT_COL, guide = "none") +
  scale_fill_manual(values = c(PT_COL, "none" = "white"), guide = "none") +
  scale_shape_manual(values = c("Viral" = 21, "Bacterial" = 24), name = NULL,
                     labels = c("Viral" = "viral (filled)", "Bacterial" = "bacterial (open)")) +
  scale_x_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
  labs(x = "Motif-core / domain entropy (amino acids)", y = NULL, title = "Catalytic-site constraint",
       subtitle = "rarefied to 8 sequences
lower = more constrained") +
  guides(shape = guide_legend(override.aes = list(fill = c("white", "grey40"), colour = "grey30"))) +
  theme_fig + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                    legend.box.spacing = unit(0.5, "mm"), strip.text.y = element_text(angle = 0, size = 5.8),
                    axis.text.y = element_text(size = 5.6), panel.grid.major.y = element_blank())

# ---- E: residues at the motif core ------------------------------------------------------------------------------
ref_state <- c("PF00144" = "Hydrolytic", "PF00905" = "Complete_PBP", "PF13354" = "Hydrolytic")
dE <- resid %>% filter(family %in% FAMS, motif_block != "OmegaLoop_E166") %>%
  group_by(family) %>%
  mutate(ref_res = top_residue[match(paste(hmm_col, "Bacterial", ref_state[family[1]]),
                                     paste(hmm_col, domain, state))]) %>%
  ungroup() %>%
  group_by(family, domain, state) %>% mutate(pos = rank(hmm_col)) %>% ungroup() %>%
  mutate(fam_lab = factor(FAM_SHORT[family], FAM_SHORT),
         differs = top_residue != ref_res,
         row = sprintf("%s %s (%d)", ifelse(domain == "Viral", "V", "B"), STATE_LAB[state], n_tips),
         ord = match(state, c("Hydrolytic", "Complete_PBP", "SBL_only", "Other", "Surface_lysis_fusion",
                              "Virion_fusion")) + ifelse(domain == "Viral", 0.5, 0)) %>%
  filter(!(domain == "Bacterial" & state != ref_state[family])) %>%
  group_by(family) %>% arrange(ord, .by_group = TRUE) %>% ungroup() %>%
  mutate(row = factor(row, unique(rev(row))))
blocks <- dE %>% distinct(fam_lab, motif_block, pos) %>% group_by(fam_lab, motif_block) %>%
  summarise(x0 = min(pos) - 0.5, x1 = max(pos) + 0.5, .groups = "drop") %>%
  mutate(lab = BLOCK_LAB[motif_block])
# one sequence logo per class row, letter height = residue frequency (information content in bits would let classes
# with few sequences look conserved: n = 5 cannot fall below 2 of 4.3 bits; constraint is compared, rarefied, in D);
# glyph polygons from ggseqlogo, stacked by hand so that rows share the family strips of panel D
AA <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
LOGO_H <- 1
ROW_STEP <- LOGO_H * 1.3
rows_E <- dE %>% distinct(family, fam_lab, row, state, domain) %>%
  mutate(key = paste(family, row, sep = "|")) %>%
  group_by(family) %>% mutate(idx = dense_rank(as.integer(row))) %>% ungroup() %>%
  mutate(y0 = (idx - 1) * ROW_STEP)
logo_mats <- lapply(split(dE, paste(dE$family, dE$row, sep = "|")), function(d) {
  d <- d[order(d$pos), ]
  m <- matrix(0, length(AA), nrow(d), dimnames = list(AA, NULL))
  for (j in seq_len(nrow(d))) {
    for (kv in strsplit(strsplit(d$composition[j], ";")[[1]], ":")) if (kv[1] %in% AA) m[kv[1], j] <- as.numeric(kv[2])
    m[, j] <- m[, j] / sum(m[, j])
  }
  m
})
logo <- suppressWarnings(ggseqlogo::geom_logo(logo_mats, method = "prob", seq_type = "aa"))[[1]]$data %>%
  mutate(key = as.character(seq_group)) %>%
  inner_join(rows_E, by = "key") %>%
  left_join(dE %>% distinct(family, position = pos, ref_res), by = c("family", "position")) %>%
  mutate(y = y + y0, col = ifelse(domain == "Viral" & letter != ref_res, state, "same"))
yscales_E <- lapply(levels(droplevels(rows_E$fam_lab)), function(f) {
  r <- rows_E %>% filter(fam_lab == f) %>% arrange(idx)
  scale_y_continuous(breaks = r$y0 + LOGO_H / 2, labels = as.character(r$row), expand = expansion(add = 0.5))
})
pE <- ggplot(logo) +
  annotate("rect", xmin = 0.5, xmax = 10.5, ymin = -Inf, ymax = Inf, fill = NA) +
  geom_segment(data = rows_E, aes(x = 0.5, xend = 10.5, y = y0, yend = y0), colour = "grey75", linewidth = 0.25) +
  geom_rect(data = rows_E, aes(xmin = 0.08, xmax = 0.36, ymin = y0 + 0.25, ymax = y0 + LOGO_H - 0.25,
                               fill = ifelse(domain == "Viral", state, "none"), colour = state), linewidth = 0.3) +
  geom_polygon(aes(x, y, group = interaction(key, group_by), fill = col), colour = NA) +
  geom_vline(data = blocks %>% filter(x0 > 0.5), aes(xintercept = x0), colour = "grey55", linewidth = 0.3,
             linetype = "22") +
  facet_grid(fam_lab ~ ., scales = "free_y", space = "free_y") +
  ggh4x::facetted_pos_scales(y = yscales_E) +
  scale_fill_manual(values = c(PT_COL, "same" = "grey20", "none" = "white"), guide = "none") +
  scale_colour_manual(values = PT_COL, guide = "none") +
  scale_x_continuous(breaks = c(2.5, 6, 9), labels = BLOCK_LAB[c("Motif1_SXXK", "Motif2_SDN_YAN_SXN", "Motif3_KTG")],
                     limits = c(0, 10.5), expand = c(0, 0.1)) +
  labs(x = NULL, y = NULL, title = "Motif-core residues by architecture",
       subtitle = "letter height = residue frequency\ncoloured: residue differs from the bacterial reference") +
  theme_fig + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), strip.text.y = element_text(angle = 0, size = 5.8),
                    axis.text.y = element_text(size = 5.6), axis.text.x = element_text(size = 5.8, colour = "grey15"),
                    axis.ticks.x = element_blank())

# ---- F: Contrast-FEL --------------------------------------------------------------------------------------------
if (!is.null(cfel) && nrow(cfel)) {
  # sites with p < 0.05, split by direction (left: lower dN on Test branches) and distance to the catalytic serine;
  # same rows as C
  dF <- cfel %>% filter(tier %in% c("primary", "contrast"), p < 0.05) %>% inner_join(SET_INFO, by = "set_id") %>%
    mutate(zone = ifelse(!is.na(ref_dist_ser_A) & ref_dist_ser_A < 10, "< 10 Å from Ser", "≥ 10 Å"),
           zone = factor(zone, c("< 10 Å from Ser", "≥ 10 Å"))) %>%
    count(set_id, y, state, shift, zone) %>%
    mutate(x = ifelse(shift == "lower_in_test", -n, n))
  tot <- cfel %>% filter(tier %in% c("primary", "contrast")) %>% inner_join(SET_INFO, by = "set_id") %>%
    group_by(set_id, y) %>%
    summarise(lo = sum(p < 0.05 & shift == "lower_in_test"), hi = sum(p < 0.05 & shift == "higher_in_test"),
              n = n(), .groups = "drop")
  xm <- max(c(tot$lo, tot$hi)) * 1.3
  pF <- ggplot(dF, aes(x, y)) +
    geom_col(aes(fill = state, alpha = zone), width = 0.62, colour = "white", linewidth = 0.2, orientation = "y") +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey40") +
    geom_text(data = tot, aes(x = -lo, label = lo), hjust = 1.25, size = 1.8, colour = "grey15") +
    geom_text(data = tot, aes(x = hi, label = hi), hjust = -0.35, size = 1.8, colour = "grey15") +
    geom_text(data = tot, aes(x = xm, label = sprintf("of %d", n)), hjust = 1, size = 1.55, colour = "grey50") +
    annotate("text", x = -xm * 0.98, y = ROW_LIM[2] - 0.05, label = "← lower dN on Test", hjust = 0, vjust = 1,
             size = 1.8, colour = "grey35") +
    annotate("text", x = xm * 0.98, y = ROW_LIM[2] - 0.05, label = "higher →", hjust = 1, vjust = 1, size = 1.8,
             colour = "grey35") +
    scale_fill_manual(values = PT_COL, guide = "none") +
    scale_alpha_manual(values = c("< 10 Å from Ser" = 1, "≥ 10 Å" = 0.45), name = NULL) +
    scale_x_continuous(labels = abs) +
    scale_y_continuous(breaks = SET_INFO$y, labels = SET_INFO$set_lab, expand = c(0, 0)) +
    coord_cartesian(xlim = c(-xm, xm), ylim = ROW_LIM, clip = "off") +
    labs(x = "Sites with shifted selection (Contrast-FEL p < 0.05)", y = NULL, title = "Where selection shifted",
         subtitle = "Test vs Reference branches; same comparisons as C") +
    guides(alpha = guide_legend(override.aes = list(fill = "grey30"))) +
    theme_fig + theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
                      axis.text.y = element_text(size = 5.6, lineheight = 0.88),
                      legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                      legend.box.spacing = unit(0.5, "mm"))
} else {
  pF <- placeholder("Sites with shifted selection", "Contrast-FEL results pending")
}

# ---- assemble ----------------------------------------------------------------------------------------------------
save_fig <- function(fig, stem, h) {
  ggsave(paste0(stem, ".pdf"), fig, width = 183, height = h, units = "mm", device = cairo_pdf)
  ggsave(paste0(stem, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300, compression = "lzw")
  cat("Written:", stem, "{.pdf,.tiff}\n")
}
# each row is wrapped so that long y labels in one row do not shift the panels of the others
tag <- function(p, l) p + labs(tag = l) + theme(plot.tag.position = c(0, 1), plot.tag = element_text(hjust = 0, vjust = 1))
row <- function(a, b, w) wrap_elements(full = (a | b) + plot_layout(widths = w))
fig3 <- wrap_plots(row(tag(pA, "A"), tag(pB, "B"), c(1.25, 1)),
                   row(tag(pC, "C"), tag(pD, "D"), c(1.3, 1)),
                   row(tag(pE, "E"), tag(pF, "F"), c(1, 1.1)), ncol = 1, heights = c(0.85, 1, 1.25))
save_fig(fig3, file.path(OUT, "Fig3_Selection_And_Architecture"), 225)
