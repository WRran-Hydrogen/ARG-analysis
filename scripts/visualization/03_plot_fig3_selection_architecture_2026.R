#!/usr/bin/env Rscript
# ==============================================================================
# Figure 3 (version 2, four panels) - selection on the SBL domain in viral and bacterial carriers
# Main-text families PF00144, PF00905 and PF13354. Replaces the six-panel layout of
# archive/fig3_v1/plot_fig3_selection_architecture_2026.R (old A + B -> A, old D + E -> B, old C -> C with all six RELAX tests,
# old F -> D).
#
#   A  Per-site codon omega (pooled pairwise Nei-Gojobori, HMM match columns) against the distance to the catalytic
#      serine (reference crystal structure), computed separately for the viral and the bacterial sequences of each
#      family after removal of the viral sequences that fail the viral-evidence QC
#      (scripts/local_analysis/21_persite_omega_by_carrier_2026.py). Diamonds: residues that take part in catalysis
#      (SxxK Ser and Lys; second motif S/Y and Asn; K-T-G, in PF00144 K/H and Gly of K/H-x-G; PF13354 Glu166 and Asn170); crosses: the variable x
#      positions of the motifs; LOESS fit per carrier. Text: one-sided Mann-Whitney p, catalytic residues against
#      columns outside the motifs (occupancy >= 0.5). The catalytic serine is coded by both TCN and AGY codons, which
#      the Nei-Gojobori pathway counts as nonsynonymous changes; its omega is therefore an overestimate.
#   B  Motif residues and catalytic-site constraint per architecture class and carrier. Left: sequence logo, letter
#      height = residue frequency; x positions grey; at catalytic positions, residues that differ from the most
#      frequent residue of the bacterial reference class of the family (hydrolytic SBL; PF00905: complete PBP) in
#      orange. Right: amino-acid entropy of the motif core relative to the rest of the domain, rarefied to 8
#      sequences (500 draws; point = mean, bar = 95 % of draws); classes with fewer than 8 sequences have no point.
#      Logos of classes with fewer than 5 sequences are faded. Hydrolytic classes absent from the codon alignment
#      (PF00905 class D, viral PF00144) come from the protein alignment of the v2 trees.
#      "Other fusion" classes are left out (Supplementary).
#   C  RELAX, all six tests (BH q over the six). Upper block: viral branches of a class against their bacterial
#      relatives (a difference between lineages). Lower block: fused against unfused branches within the viral clade
#      (the effect of the fusion itself). Filled: q < 0.05. dS is saturated at third positions in every set.
#   D  Contrast-FEL for the same six comparisons: number of sites whose dN differs between Test and Reference
#      branches (p < 0.05), left = lower on Test branches, right = higher; dark = within 10 A of the catalytic
#      serine. Sites flagged ser_codon_box_switch are left out.
#
# Inputs (results/reanalysis_2026/):
#   05_selection_pressure/PerSite_Omega_By_Carrier_2026.tsv, Catalytic_Residue_Purifying_By_Carrier_2026.tsv
#   05_selection_pressure/architecture_sets/Architecture_RELAX_Summary_2026.tsv, Architecture_ContrastFEL_Sites_2026.tsv,
#     Architecture_Class_Site_Constraint_2026.tsv, Architecture_Class_Motif_Residues_2026.tsv
#   06_structure_and_ecology/asr_architecture/<family>_tip_states.tsv (n of classes without a logo)
# Output: figures/main_2026/Fig3_Selection_And_Architecture.{pdf,tiff}
# Usage:  Rscript scripts/visualization/03_plot_fig3_selection_architecture_2026.R
# Needs:  R packages ggplot2, dplyr, tidyr, readr, patchwork, scales, ggseqlogo (CRAN)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork); library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
SEL <- file.path(BASE, "results", "reanalysis_2026", "05_selection_pressure")
ARCH <- file.path(SEL, "architecture_sets")
ASR <- file.path(BASE, "results", "reanalysis_2026", "06_structure_and_ecology", "asr_architecture")
OUT <- file.path(BASE, "figures", "main_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(script_dir, "sbl_palette_2026.R"))  # STATE_LAB, STATE_COL, ENR_HIGH
FAMS <- c("PF00144", "PF00905", "PF13354")
PT_COL <- STATE_COL
PT_COL[["SBL_only"]] <- "#8C8C8C"
PT_COL[["Other"]] <- "#5E5E5E"
CAR_COL <- c("Viral" = "grey10", "Bacterial" = "grey60")
MOTIF2_LAB <- c("PF00144" = "YxN", "PF00905" = "SxN", "PF13354" = "SDN")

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
fmt_q <- function(q) sub("^p", "q", fmt_p(q))

# ---- data -----------------------------------------------------------------------------------------------------
ps <- read_tsv(file.path(SEL, "PerSite_Omega_By_Carrier_2026.tsv"), show_col_types = FALSE, na = "NA")
ptest <- read_tsv(file.path(SEL, "Catalytic_Residue_Purifying_By_Carrier_2026.tsv"), show_col_types = FALSE)
relax <- read_tsv(file.path(ARCH, "Architecture_RELAX_Summary_2026.tsv"), show_col_types = FALSE)
cfel <- read_tsv(file.path(ARCH, "Architecture_ContrastFEL_Sites_2026.tsv"), show_col_types = FALSE) %>%
  filter(!coalesce(as.logical(ser_codon_box_switch), FALSE))
cons <- read_tsv(file.path(ARCH, "Architecture_Class_Site_Constraint_2026.tsv"), show_col_types = FALSE)
resid <- read_tsv(file.path(ARCH, "Architecture_Class_Motif_Residues_2026.tsv"), show_col_types = FALSE)
# hydrolytic classes that the codon alignment does not cover (PF00905 class D references and their viral
# counterparts, the single viral PF00144 class C enzyme): protein alignment of the v2 trees
# (scripts/local_analysis/22_architecture_class_motif_residues_extra_2026.py)
for (x in c("cons", "resid")) {
  f <- file.path(ARCH, sprintf("Architecture_Class_%s_Extra_2026.tsv", c(cons = "Site_Constraint", resid = "Motif_Residues")[[x]]))
  if (file.exists(f)) assign(x, bind_rows(get(x), read_tsv(f, show_col_types = FALSE)))
}
tips <- bind_rows(lapply(FAMS, function(f) read_tsv(file.path(ASR, paste0(f, "_tip_states.tsv")), show_col_types = FALSE) %>%
                           mutate(family = f, across(c(qc_exclude, asr_exclude), as.logical))))

# ---- A: omega against distance to the catalytic serine, viral and bacterial ---------------------------------------
dA <- ps %>% filter(carrier %in% c("Viral", "Bacterial"), occupancy >= 0.5, !is.na(codon_omega_ng),
                    !is.na(ref_dist_ser_A)) %>%
  mutate(carrier = factor(carrier, c("Viral", "Bacterial")), family = factor(family, FAMS),
         site_role = factor(site_role, c("Catalytic residue", "Motif x position", "Other")))
nA <- ps %>% filter(carrier %in% c("Viral", "Bacterial")) %>% distinct(family, carrier, n_seqs)
labA <- ptest %>% filter(carrier %in% c("Viral", "Bacterial"), family %in% FAMS) %>%
  left_join(nA, by = c("family", "carrier"), suffix = c("", ".y")) %>%
  mutate(family = factor(family, FAMS), carrier = factor(carrier, c("Viral", "Bacterial")),
         lab = sprintf("%s (n = %s): %s", tolower(as.character(carrier)), format(n_seqs, big.mark = ",", trim = TRUE),
                       fmt_p(MW_p_catalytic_lt_other)),
         y = ifelse(carrier == "Viral", 1.36, 1.25))
pA <- ggplot(dA, aes(ref_dist_ser_A, codon_omega_ng, colour = carrier)) +
  annotate("rect", xmin = -Inf, xmax = 10, ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_point(data = filter(dA, site_role == "Other"), size = 0.25, alpha = 0.35, stroke = 0, show.legend = FALSE) +
  geom_smooth(aes(linetype = carrier), method = "loess", formula = y ~ x, span = 0.6, se = TRUE, fill = "grey60",
              linewidth = 0.5, alpha = 0.25) +
  geom_line(data = filter(dA, site_role == "Catalytic residue"), aes(group = hmm_col), colour = "grey45",
            linewidth = 0.25) +
  geom_point(data = filter(dA, site_role == "Motif x position"), shape = 4, size = 0.9, stroke = 0.45,
             show.legend = FALSE) +
  geom_point(data = filter(dA, site_role == "Catalytic residue"), aes(fill = carrier), shape = 23, size = 1.5,
             stroke = 0.45, colour = "grey10", show.legend = FALSE) +
  geom_text(data = labA, aes(x = 44, y = y, label = lab), hjust = 1, size = 1.85, colour = "grey15",
            inherit.aes = FALSE) +
  facet_wrap(~family, nrow = 1) +
  scale_colour_manual(values = CAR_COL, name = NULL, labels = c("Viral" = "viral", "Bacterial" = "bacterial")) +
  scale_fill_manual(values = c("Viral" = "grey10", "Bacterial" = "white"), name = NULL,
                    labels = c("Viral" = "viral", "Bacterial" = "bacterial")) +
  scale_linetype_manual(values = c("Viral" = "solid", "Bacterial" = "42"), name = NULL,
                        labels = c("Viral" = "viral", "Bacterial" = "bacterial")) +
  scale_y_continuous(breaks = seq(0, 1.2, 0.4)) +
  coord_cartesian(ylim = c(0, 1.4), xlim = c(0, 45)) +
  labs(x = "Distance to catalytic Ser (Å)", y = "Per-site ω (Nei–Gojobori)",
       title = "Catalytic residues are under purifying selection in viral and in bacterial carriers",
       subtitle = paste0("diamonds: catalytic residues, filled viral, open bacterial (line joins the same residue); ",
                         "crosses: motif x positions; dots: other columns;\nshaded: < 10 Å; p: catalytic residues ",
                         "against columns outside the motifs (one-sided Mann–Whitney)")) +
  guides(fill = "none") +
  theme_fig + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                    legend.box.spacing = unit(0.5, "mm"), legend.key.width = unit(7, "mm"))

# ---- B: motif logos and catalytic-site constraint per class and carrier -------------------------------------------
ref_state <- c("PF00144" = "Hydrolytic", "PF00905" = "Complete_PBP", "PF13354" = "Hydrolytic")
ROWS <- tribble(
  ~family,   ~domain,     ~state,                 ~note,
  "PF00144", "Bacterial", "Hydrolytic",           "",
  "PF00144", "Viral",     "Hydrolytic",           "",
  "PF00144", "Viral",     "Virion_fusion",        "",
  "PF00144", "Bacterial", "Surface_lysis_fusion", "",
  "PF00144", "Bacterial", "SBL_only",             "",
  "PF00144", "Viral",     "SBL_only",             "",
  "PF00905", "Bacterial", "Hydrolytic",           "; class D",
  "PF00905", "Viral",     "Hydrolytic",           "; class D",
  "PF00905", "Bacterial", "Complete_PBP",         "",
  "PF00905", "Viral",     "Complete_PBP",         "",
  "PF00905", "Bacterial", "SBL_only",             "",
  "PF00905", "Viral",     "SBL_only",             "; pseudo-PBP",
  "PF13354", "Bacterial", "Hydrolytic",           "",
  "PF13354", "Viral",     "Hydrolytic",           "",
  "PF13354", "Viral",     "Virion_fusion",        "",
  "PF13354", "Viral",     "Surface_lysis_fusion", "",
  "PF13354", "Bacterial", "SBL_only",             "",
  "PF13354", "Viral",     "SBL_only",             "")
n_tree <- tips %>% filter(!coalesce(asr_exclude, FALSE)) %>% count(family, domain, state, name = "n_tree")
n_logo <- resid %>% distinct(family, domain, state, n_tips)
ROWS <- ROWS %>% left_join(n_logo, by = c("family", "domain", "state")) %>%
  left_join(n_tree, by = c("family", "domain", "state")) %>%
  mutate(has_logo = !is.na(n_tips), n = coalesce(n_tips, n_tree, 0L),
         SHORT = c("Hydrolytic" = "predicted \u03b2-lactamase", "Virion_fusion" = "tail-protein fusion",
                   "Surface_lysis_fusion" = "SLH/lysin-domain fusion", "Complete_PBP" = "multidomain PBP",
                   "SBL_only" = "single-domain SBL")[state],
         lab = sprintf("%s, %s (%s%s)", ifelse(domain == "Viral", "viral", "bact."), SHORT,
                       format(n, big.mark = ",", trim = TRUE), note),
         key = paste(family, domain, state, sep = "|")) %>%
  group_by(family) %>% mutate(idx = row_number(), y0 = (n() - idx) * 1.3) %>% ungroup()

# SxxK 1 and 4, second motif 1 and 3, KTG 1-3 (PF00144: K/H-x-G, 1 and 3)
CAT_POS <- list("PF00144" = c(1, 4, 5, 7, 8, 10), "PF00905" = c(1, 4, 5, 7, 8, 9, 10), "PF13354" = c(1, 4, 5, 7, 8, 9, 10))
is_cat <- function(f, p) mapply(function(a, b) b %in% CAT_POS[[a]], f, p)
dE <- resid %>% filter(family %in% FAMS, motif_block != "OmegaLoop_E166") %>%
  mutate(key = paste(family, domain, state, sep = "|")) %>% filter(key %in% ROWS$key) %>%
  group_by(key) %>% mutate(pos = rank(hmm_col)) %>% ungroup()
ref_res <- dE %>% filter(domain == "Bacterial", state == ref_state[family]) %>% distinct(family, pos, ref_res = top_residue)
AA <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
logo_mats <- lapply(split(dE, dE$key), function(d) {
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
  inner_join(ROWS %>% select(key, family, domain, state, y0, n), by = "key") %>%
  left_join(ref_res, by = c("family", "position" = "pos")) %>%
  mutate(y = y + y0, col = case_when(!is_cat(family, position) ~ "x", letter != ref_res ~ "diff", TRUE ~ "cat"))
consB <- cons %>% mutate(key = paste(family, domain, state, sep = "|")) %>% inner_join(ROWS %>% select(key, y0), by = "key")

fam_panel <- function(f, last) {
  r <- ROWS %>% filter(family == f)
  ylim <- c(-0.25, max(r$y0) + 1.25)
  lg <- logo %>% filter(family == f)
  pl <- ggplot(lg) +
    geom_segment(data = r, aes(x = 0.5, xend = 10.5, y = y0, yend = y0), colour = "grey75", linewidth = 0.25) +
    geom_rect(data = r, aes(xmin = 0.05, xmax = 0.33, ymin = y0 + 0.25, ymax = y0 + 0.75,
                            fill = ifelse(domain == "Viral", state, "none"), colour = state), linewidth = 0.3) +
    geom_polygon(aes(x, y, group = interaction(key, group_by), fill = col, alpha = n < 5), colour = NA) +
    scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = 0.5), guide = "none") +
    geom_text(data = filter(r, !has_logo), aes(x = 5.5, y = y0 + 0.5, label = sprintf("n = %d: too few sequences", n)),
              size = 1.9, colour = "grey45", fontface = "italic") +
    geom_vline(xintercept = c(4.5, 7.5), colour = "grey55", linewidth = 0.3, linetype = "22") +
    scale_fill_manual(values = c(PT_COL, "cat" = "grey12", "x" = "grey68", "diff" = ENR_HIGH, "none" = "white"),
                      guide = "none") +
    scale_colour_manual(values = PT_COL, guide = "none") +
    scale_y_continuous(breaks = r$y0 + 0.5, labels = r$lab, limits = ylim, expand = c(0, 0)) +
    scale_x_continuous(breaks = c(2.5, 6, 9), labels = c("SxxK", MOTIF2_LAB[[f]], if (f == "PF00144") "K/H-x-G" else "KTG"), limits = c(0, 10.5),
                       expand = c(0, 0.1)) +
    labs(x = NULL, y = NULL) +
    theme_fig + theme(panel.grid = element_blank(), axis.text.y = element_text(size = 5.6),
                      axis.text.x = element_text(size = 5.8, colour = "grey15"), axis.ticks.x = element_blank(),
                      plot.margin = margin(1, 1, 1, 2))
  cb <- consB %>% filter(family == f) %>% mutate(fam = f)
  pd <- ggplot(cb, aes(constraint, y0 + 0.5)) +
    geom_hline(data = r, aes(yintercept = y0), colour = "grey88", linewidth = 0.25) +
    geom_errorbar(aes(xmin = constraint_lo, xmax = pmin(constraint_hi, 1.1), colour = state), width = 0,
                  linewidth = 0.45, orientation = "y") +
    geom_point(aes(colour = state, shape = domain, fill = ifelse(domain == "Viral", state, "none")), size = 1.6,
               stroke = 0.55) +
    facet_grid(fam ~ .) +
    scale_colour_manual(values = PT_COL, guide = "none") +
    scale_fill_manual(values = c(PT_COL, "none" = "white"), guide = "none") +
    scale_shape_manual(values = c("Viral" = 21, "Bacterial" = 24), guide = "none") +
    scale_y_continuous(limits = ylim, expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, 1.1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = if (last) "Motif-core / domain\nentropy" else NULL, y = NULL) +
    theme_fig + theme(panel.grid.major.y = element_blank(), axis.text.y = element_blank(),
                      axis.ticks.y = element_blank(), strip.text.y = element_text(angle = 270, size = 6),
                      axis.title.x = element_text(size = 6, lineheight = 0.9), plot.margin = margin(1, 1, 1, 1))
  if (!last) pd <- pd + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  list(pl, pd)
}
fp <- lapply(seq_along(FAMS), function(i) fam_panel(FAMS[i], i == length(FAMS)))
nr <- table(factor(ROWS$family, FAMS))
pB <- wrap_plots(c(fp[[1]], fp[[2]], fp[[3]]), ncol = 2, widths = c(2.6, 1), heights = as.numeric(nr)) +
  # leading spaces keep the title clear of the panel tag
  plot_annotation(title = "        Motif residues and constraint by class and carrier",
                  subtitle = paste0("          letter height = residue frequency; grey: x positions; orange: differs from ",
                                    "the bacterial\n          reference class. Right: lower = more constrained ",
                                    "(rarefied to 8 sequences);\n          filled: viral, open: bacterial; faded logo: fewer than 5 sequences"),
                  theme = theme(plot.title = element_text(size = 7.4, face = "bold", margin = margin(b = 2, l = 14)),
                                plot.subtitle = element_text(size = 6, colour = "grey30", lineheight = 0.95,
                                                             margin = margin(b = 3, l = 14))))

# ---- C: RELAX, six tests in two blocks ----------------------------------------------------------------------------
SET_INFO <- tribble(
  ~set_id,                     ~set_lab,                                   ~state,          ~y,  ~block,
  "PF13354_Hydrolytic",        "PF13354 predicted \u03b2-lactamase",       "Hydrolytic",    6.6, 1,
  "PF00905_CompletePBP",       "PF00905 multidomain PBP",                  "Complete_PBP",  5.6, 1,
  "PF00144_VirionFusion_bact", "PF00144 tail-protein-fusion clade",        "Virion_fusion", 4.6, 1,
  "PF13354_Fused",             "PF13354 fusion clade",                     "Virion_fusion", 3.6, 1,
  "PF00144_VirionFusion",      "PF00144 fused vs unfused",                 "Virion_fusion", 2,   2,
  "PF13354_Fused_viral",       "PF13354 fused vs unfused",                 "Virion_fusion", 1,   2)
ROW_LIM <- c(0.4, 8.1)
HEAD <- tibble(y = c(7.55, 2.95), lab = c("Viral vs bacterial", "Within viral clade"))
dC <- relax %>% inner_join(SET_INFO, by = "set_id") %>% mutate(lk = log2(K), sig = !is.na(q_BH) & q_BH < 0.05)
stopifnot(nrow(dC) == nrow(SET_INFO))
lim <- 1
K_BREAKS <- c(0.5, 0.75, 1, 1.5, 2)
pC <- ggplot(dC, aes(lk, y)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "grey96") +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = HEAD$y - 0.4, ymax = HEAD$y + 0.4, fill = "grey88") +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey40") +
  geom_segment(aes(x = 0, xend = lk, yend = y, colour = state), linewidth = 0.6) +
  geom_point(aes(colour = state, fill = ifelse(sig, state, "none")), shape = 21, size = 2.3, stroke = 0.7) +
  geom_text(aes(x = lim * 1.08, label = sprintf("K = %.2f, %s", K, fmt_q(q_BH))), hjust = 0, size = 1.8,
            colour = "grey15") +
  geom_text(data = HEAD, aes(x = 0, y = y, label = lab), size = 1.95, fontface = "bold", colour = "grey15") +
  annotate("text", x = -lim * 0.96, y = 7.0, label = "← relaxed", hjust = 0, size = 1.75, colour = "grey35") +
  annotate("text", x = lim * 0.96, y = 7.0, label = "intensified →", hjust = 1, size = 1.75, colour = "grey35") +
  scale_colour_manual(values = PT_COL, guide = "none") +
  scale_fill_manual(values = c(PT_COL, "none" = "white"), guide = "none") +
  scale_y_continuous(breaks = SET_INFO$y, labels = SET_INFO$set_lab, expand = c(0, 0)) +
  scale_x_continuous(breaks = log2(K_BREAKS), labels = format(K_BREAKS, drop0trailing = TRUE, trim = TRUE),
                     expand = c(0, 0)) +
  coord_cartesian(xlim = c(-lim, lim), ylim = ROW_LIM, clip = "off") +
  labs(x = "RELAX selection-intensity parameter K", y = NULL,
       title = "Selection intensity (RELAX)",
       subtitle = "filled: BH q < 0.05; dS saturated in every set") +
  theme_fig + theme(plot.margin = margin(4, 50, 2, 4), panel.grid.major.y = element_blank(),
                    axis.text.y = element_text(size = 5.6))

# ---- D: Contrast-FEL, same rows -----------------------------------------------------------------------------------
cf <- cfel %>% inner_join(SET_INFO, by = "set_id")
dD <- cf %>% filter(p < 0.05) %>%
  mutate(zone = factor(ifelse(!is.na(ref_dist_ser_A) & ref_dist_ser_A < 10, "< 10 Å from Ser", "≥ 10 Å"),
                       c("< 10 Å from Ser", "≥ 10 Å"))) %>%
  count(set_id, y, state, shift, zone) %>% mutate(x = ifelse(shift == "lower_in_test", -n, n))
tot <- cf %>% group_by(set_id, y) %>%
  summarise(lo = sum(p < 0.05 & shift == "lower_in_test"), hi = sum(p < 0.05 & shift == "higher_in_test"), n = n(),
            .groups = "drop")
if (!setequal(tot$set_id, SET_INFO$set_id)) message("Contrast-FEL missing for: ",
                                                    paste(setdiff(SET_INFO$set_id, tot$set_id), collapse = ", "))
xm <- max(c(tot$lo, tot$hi)) * 1.3
pD <- ggplot(dD, aes(x, y)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = HEAD$y - 0.4, ymax = HEAD$y + 0.4, fill = "grey88") +
  geom_col(aes(fill = state, alpha = zone), width = 0.6, colour = "white", linewidth = 0.2, orientation = "y") +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey40") +
  geom_text(data = tot, aes(x = -lo, label = lo), hjust = 1.25, size = 1.8, colour = "grey15") +
  geom_text(data = tot, aes(x = hi, label = hi), hjust = -0.35, size = 1.8, colour = "grey15") +
  geom_text(data = tot, aes(x = xm, label = sprintf("of %d", n)), hjust = 1, size = 1.55, colour = "grey50") +
  geom_text(data = HEAD, aes(x = 0, y = y, label = lab), size = 1.95, fontface = "bold", colour = "grey15") +
  annotate("text", x = -xm * 0.97, y = 7.0, label = "← lower dN in test", hjust = 0, size = 1.75, colour = "grey35") +
  annotate("text", x = xm * 0.97, y = 7.0, label = "higher →", hjust = 1, size = 1.75, colour = "grey35") +
  scale_fill_manual(values = PT_COL, guide = "none") +
  scale_alpha_manual(values = c("< 10 Å from Ser" = 1, "≥ 10 Å" = 0.45), name = NULL) +
  scale_x_continuous(labels = abs) +
  scale_y_continuous(breaks = SET_INFO$y, labels = SET_INFO$set_lab, expand = c(0, 0)) +
  coord_cartesian(xlim = c(-xm, xm), ylim = ROW_LIM, clip = "off") +
  labs(x = "Sites with shifted dN (Contrast-FEL p < 0.05)", y = NULL, title = "Sites where selection shifted",
       subtitle = "same comparisons as C") +
  guides(alpha = guide_legend(override.aes = list(fill = "grey30"))) +
  theme_fig + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 5.6),
                    legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                    legend.box.spacing = unit(0.5, "mm"))

# ---- assemble ----------------------------------------------------------------------------------------------------
save_fig <- function(fig, stem, h) {
  ggsave(paste0(stem, ".pdf"), fig, width = 183, height = h, units = "mm", device = cairo_pdf, family = "Arial")
  # PDF and TIFF only (project rule: the TIFF replaces the PNG). ragg (if installed) falls back to another font
  # for glyphs the default font lacks (ω, Å, superscripts)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(paste0(stem, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300, device = ragg::agg_tiff,
           compression = "lzw")
  } else {
    ggsave(paste0(stem, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300, compression = "lzw")
  }
  cat("Written:", stem, "{.pdf,.tiff}\n")
}
tag <- function(p, l) wrap_elements(full = p) + labs(tag = l) +
  theme(plot.tag.position = c(0, 1), plot.tag = element_text(size = 12, face = "bold", hjust = 0, vjust = 1))
right <- wrap_plots(tag(pC, "C"), tag(pD, "D"), ncol = 1, heights = c(1, 1.08))
bottom <- wrap_plots(tag(pB, "B"), wrap_elements(full = right), nrow = 1, widths = c(1.22, 1))
fig3 <- wrap_plots(tag(pA, "A"), wrap_elements(full = bottom), ncol = 1, heights = c(0.5, 1))
save_fig(fig3, file.path(OUT, "Fig3_Selection_And_Architecture"), 210)
