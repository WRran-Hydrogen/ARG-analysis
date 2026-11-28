#!/usr/bin/env Rscript
# ==============================================================================
# Figure 2 - evolutionary origin of the viral SBL architecture classes
# Main-text families PF00144, PF00905 and PF13354.
#
#   A-C  Primary trees as used for the ancestral-state reconstruction (viral nr85 representatives plus bacterial
#        references; polytomies resolved). Branches: all tips below viral (red) or not (grey). Ring: architecture
#        state of each tip (five main-text classes; other fusions in grey). Triangles: branches on which a fused or
#        hydrolytic state was gained in at least half of the 200 stochastic maps.
#   D    Evidence for the five architecture classes on two evolutionary paths (A hitchhiking, B co-option).
#
# Inputs (results/reanalysis_2026/06_structure_and_ecology/):
#   asr_architecture/<family>_tip_states.tsv, asr_architecture/<family>_asr_tree.nwk and
#   asr_architecture/<family>_branch_changes.tsv (scripts/hpc/06_asr/asr_branch_changes.R; without them the
#   rooted primary tree is drawn and the gain triangles are left out), Architecture_Class_Evidence_Matrix_2026.tsv
# Output: figures/main_2026/Fig2_Architecture_Evolution.{pdf,png,tiff}
#
# Usage: Rscript scripts/visualization/plot_fig2_architecture_evolution_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ape); library(ggtree); library(ggnewscale); library(ggplot2); library(dplyr); library(readr)
  library(patchwork); library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
ECO <- file.path(BASE, "results", "reanalysis_2026", "06_structure_and_ecology")
ASR <- file.path(ECO, "asr_architecture")
TREES <- file.path(BASE, "results", "reanalysis_2026", "03_primary_trees")
OUT <- file.path(BASE, "figures", "main_2026")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# class names and colours shared with Fig. 1B
STATE_LAB <- c("Hydrolytic" = "Hydrolytic SBL", "Virion_fusion" = "Virion fusion",
               "Surface_lysis_fusion" = "Envelope-binding / lytic fusion", "Complete_PBP" = "Complete PBP",
               "Other" = "Other fusion", "SBL_only" = "SBL domain only")
STATE_COL <- c("Hydrolytic" = "#B2182B", "Virion_fusion" = "#2166AC", "Surface_lysis_fusion" = "#4DAF4A",
               "Complete_PBP" = "#762A83", "Other" = "#969696", "SBL_only" = "#DDDDDD")
GAIN_STATES <- c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion", "Complete_PBP")
FAM_TITLE <- c("PF00144" = "PF00144 (β-lactamase)", "PF00905" = "PF00905 (Transpeptidase)",
               "PF13354" = "PF13354 (β-lactamase2)")
BR_COL <- c("Viral" = "#D62728", "Bacterial" = "#A7B1C2")
CAP_Q <- 0.985  # cap the deepest 1.5 % of root-to-tip depths so long outlier branches do not shrink the topology
GAIN_P <- 0.5

tree_panel <- function(fam) {
  tips <- read_tsv(file.path(ASR, paste0(fam, "_tip_states.tsv")), show_col_types = FALSE)
  nwk <- file.path(ASR, paste0(fam, "_asr_tree.nwk"))
  have_asr <- file.exists(nwk)
  if (have_asr) {
    tr <- read.tree(nwk)
  } else {
    tr <- multi2di(read.tree(file.path(TREES, paste0(fam, ".primary.rooted.treefile"))), random = FALSE)
    tr$node.label <- paste0("n", Ntip(tr) + seq_len(tr$Nnode))
    message(fam, ": ", basename(nwk), " not found; drawing the rooted primary tree without gain markers")
  }
  nT <- Ntip(tr); nN <- nT + tr$Nnode
  depth <- node.depth.edgelength(tr)
  cap <- quantile(depth[seq_len(nT)], CAP_Q)
  d2 <- pmin(depth, cap)
  tr$edge.length <- pmax(0, d2[tr$edge[, 2]] - d2[tr$edge[, 1]])

  viral <- logical(nN); viral[seq_len(nT)] <- tips$domain[match(tr$tip.label, tips$tip)] == "Viral"
  viral[(nT + 1):nN] <- TRUE
  po <- reorder(tr, "postorder")$edge
  for (i in seq_len(nrow(po))) viral[po[i, 1]] <- viral[po[i, 1]] && viral[po[i, 2]]
  node_df <- tibble(node = seq_len(nN), lineage = ifelse(viral, "Viral", "Bacterial"))

  p <- ggtree(tr, layout = "fan", open.angle = 8, aes(colour = lineage, linewidth = lineage)) %<+% node_df +
    scale_colour_manual(values = BR_COL, guide = "none") +
    scale_linewidth_manual(values = c("Viral" = 0.22, "Bacterial" = 0.1), guide = "none")
  M <- max(p$data$x, na.rm = TRUE)
  tip_xy <- p$data %>% filter(isTip) %>% select(label, y) %>%
    left_join(tips %>% select(label = tip, state, domain), by = "label")
  p <- p + new_scale_fill() +
    geom_tile(data = tip_xy, aes(x = M * 1.06, y = y, fill = state), width = M * 0.08, height = 1, colour = NA,
              inherit.aes = FALSE) +
    scale_fill_manual(values = STATE_COL, guide = "none")
  n_gain <- NA_integer_
  if (have_asr && file.exists(file.path(ASR, paste0(fam, "_branch_changes.tsv")))) {
    ch <- read_tsv(file.path(ASR, paste0(fam, "_branch_changes.tsv")), show_col_types = FALSE) %>%
      filter(to %in% GAIN_STATES, prob >= GAIN_P)
    lab_all <- c(tr$tip.label, tr$node.label)
    gx <- ch %>% mutate(node = match(child, lab_all)) %>%
      left_join(p$data %>% select(node, branch.x = branch, y), by = "node")
    n_gain <- nrow(gx)
    p <- p + new_scale_fill() +
      geom_point(data = gx, aes(x = branch.x, y = y, fill = to), shape = 24, size = 1.45, stroke = 0.25,
                 colour = "black", inherit.aes = FALSE) +
      scale_fill_manual(values = STATE_COL, guide = "none")
  }
  sub <- sprintf("%s tips (%s viral)", comma(nT), comma(sum(tips$domain == "Viral")))
  p + labs(title = FAM_TITLE[[fam]], subtitle = sub) +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 6.5, hjust = 0.5, colour = "grey30"),
          plot.margin = margin(0, 0, 0, 0), plot.tag = element_text(size = 14, face = "bold"))
}
trees <- lapply(names(FAM_TITLE), tree_panel)

# shared key for A-C
key_df <- tibble(state = names(STATE_LAB), lab = STATE_LAB, x = c(0, 1.55, 3.0, 5.65, 7.25, 8.7))
pKey <- ggplot() +
  geom_tile(data = key_df, aes(x = x, y = 1, fill = state), width = 0.16, height = 0.5) +
  geom_text(data = key_df, aes(x = x + 0.14, y = 1, label = lab), hjust = 0, size = 2.1) +
  scale_fill_manual(values = STATE_COL, guide = "none") +
  annotate("text", x = -0.2, y = 1, label = "Tip ring", hjust = 1, size = 2.1, fontface = "bold") +
  annotate("segment", x = 0.0 - 0.08, xend = 0.3, y = 0.35, yend = 0.35, colour = BR_COL[["Viral"]], linewidth = 0.6) +
  annotate("text", x = 0.4, y = 0.35, label = "all tips viral", hjust = 0, size = 2.1) +
  annotate("segment", x = 1.92, xend = 2.3, y = 0.35, yend = 0.35, colour = BR_COL[["Bacterial"]], linewidth = 0.6) +
  annotate("text", x = 2.4, y = 0.35, label = "other branches", hjust = 0, size = 2.1) +
  annotate("point", x = 4.15, y = 0.35, shape = 24, size = 2, fill = "grey60", colour = "black", stroke = 0.3) +
  annotate("text", x = 4.3, y = 0.35, hjust = 0, size = 2.1,
           label = sprintf("gain of the state (fill colour) in ≥ %d %% of 200 stochastic maps", round(100 * GAIN_P))) +
  annotate("text", x = -0.2, y = 0.35, label = "Branches", hjust = 1, size = 2.1, fontface = "bold") +
  coord_cartesian(xlim = c(-1.4, 10.9), ylim = c(0.1, 1.25), clip = "off") + theme_void()

# ---- D: evidence for the five architecture classes, grouped by evolutionary path ---------------------------
# One row per main-text class. Columns:
#   ancestral-state reconstruction (200 stochastic maps per family, summed over the three families): mean gains of
#   the state, share of gains on branches inside all-viral clades, mean losses (inside all-viral clades);
#   tree tips: viral / bacterial tips carrying the state (fill: viral share);
#   active site (viral nr85 representatives): catalytic serine motif SxxK, and KTG (PF00905 and PF13354 only, as the
#   KTG model does not fit the family VIII esterases of PF00144; 95 % of their bacterial homologues carry it);
#   genomic context (viral nr85 representatives): a virion-structure or a lysis gene among the five ORFs on each
#   side; stars: BH q of the Fisher test against all other classes (enrichment or depletion).
# Input: Architecture_Class_Evidence_Matrix_2026.tsv (scripts/local_analysis/validate_architecture_classes_2026.py)
EV_STATE <- c("Hydrolytic SBL" = "Hydrolytic", "Virion fusion" = "Virion_fusion",
              "Envelope-binding / lytic fusion" = "Surface_lysis_fusion", "Complete PBP" = "Complete_PBP",
              "SBL domain only" = "SBL_only")
C_ROWS <- c("Hydrolytic", "Virion_fusion", "Surface_lysis_fusion", "Complete_PBP", "SBL_only")
NC <- length(C_ROWS)
ev <- read_tsv(file.path(ECO, "Architecture_Class_Evidence_Matrix_2026.tsv"), show_col_types = FALSE) %>%
  mutate(state = EV_STATE[class5], y = NC + 1 - match(state, C_ROWS))
stopifnot(!anyNA(ev$y), nrow(ev) == NC)
star <- function(q) case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "")
CX <- 6.1 + c(0, 1.05, 2.25, 3.55, 4.75, 5.91, 7.2, 8.25)   # matrix columns
CW <- c(0.98, 0.98, 1.3, 1.2, 0.98, 1.2, 0.98, 0.98)
cells <- bind_rows(
  ev %>% transmute(y, k = 1, val = NA_real_, lab = sprintf("%.1f", asr_gains)),
  ev %>% transmute(y, k = 2, val = 100 * asr_share_gains_within_viral_clades, lab = sprintf("%.0f%%", val)),
  ev %>% transmute(y, k = 3, val = NA_real_, lab = sprintf("%.1f (%.1f)", asr_losses, asr_losses_within_viral_clades)),
  ev %>% transmute(y, k = 4, val = 100 * tips_viral / (tips_viral + tips_bacterial),
                   lab = sprintf("%s / %s", comma(tips_viral), comma(tips_bacterial))),
  ev %>% transmute(y, k = 5, val = pct_SxxK_viral, lab = sprintf("%.0f%%", val)),
  ev %>% transmute(y, k = 6, val = pct_KTG_viral, lab = sprintf("%.0f%% (%d)", val, n_KTG_informative_viral)),
  ev %>% transmute(y, k = 7, val = pct_virion_structure_neighbour,
                   lab = sprintf("%.0f%%%s", val, star(BH_q_virion_structure_neighbour))),
  ev %>% transmute(y, k = 8, val = pct_lysis_neighbour, lab = sprintf("%.0f%%%s", val, star(BH_q_lysis_neighbour)))) %>%
  mutate(x = CX[k], w = CW[k], txt = ifelse(!is.na(val) & val > 60, "white", "grey10"))
C_HEAD <- tibble(k = 1:8, lab = c("Gains", "Gains inside\nviral clades", "Losses (inside\nviral clades)",
                                  "Viral / bacterial", "SxxK", "KTG (n)", "Virion-structure\ngene", "Lysis\ngene")) %>%
  mutate(x = CX[k])
C_GROUP <- tibble(lab = c("Ancestral-state reconstruction", "Tree tips", "Active site", "Neighbour genes"),
                  x1 = CX[c(1, 4, 5, 7)] - CW[c(1, 4, 5, 7)] / 2, x2 = CX[c(3, 4, 6, 8)] + CW[c(3, 4, 6, 8)] / 2)
ORIGIN <- c("Hydrolytic" = "Acquired from bacteria intact;\nno gain inside viral clades",
            "Virion_fusion" = "Fused after capture; virus-only,\nnever lost",
            "Surface_lysis_fusion" = "Independent fusions in bacteria\nand viruses",
            "Complete_PBP" = "Captured intact; modules lost\ninside viral clades",
            "SBL_only" = "Mixed: stand-alone, trimmed PBPs,\ngenes cut by contig ends")
PATHS <- tibble(lab = c("Path A\nhitchhiking", "Path B\nco-option", "Unresolved"),
                y1 = c(NC, NC - 3, 1), y2 = c(NC, NC - 1, 1))
OX <- CX[8] + CW[8] / 2 + 0.35
ccol <- c(STATE_COL); ccol[["SBL_only"]] <- "#BDBDBD"
pD <- ggplot() +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = NC - 3.5, ymax = NC - 0.5, fill = "grey96") +
  geom_segment(data = PATHS, aes(x = 1.35, xend = 1.35, y = y1 - 0.38, yend = y2 + 0.38), linewidth = 0.5, colour = "grey30") +
  geom_text(data = PATHS, aes(x = 1.2, y = (y1 + y2) / 2, label = lab), hjust = 1, size = 2, lineheight = 0.85,
            fontface = "bold", colour = "grey20") +
  geom_point(data = ev, aes(x = 1.65, y = y), shape = 22, size = 2.7, stroke = 0.3, fill = ccol[ev$state], colour = "grey30") +
  geom_text(data = ev, aes(x = 1.9, y = y, label = sprintf("%s (%s)", STATE_LAB[state], comma(n_viral_sequences))),
            hjust = 0, size = 2.05) +
  geom_tile(data = cells, aes(x, y, width = w, fill = val), height = 0.86, colour = "white", linewidth = 0.4) +
  geom_text(data = cells, aes(x, y, label = lab), colour = cells$txt, size = 1.85) +
  geom_text(data = C_HEAD, aes(x, NC + 0.62, label = lab), size = 1.75, lineheight = 0.85, vjust = 0, colour = "grey15") +
  geom_segment(data = C_GROUP, aes(x = x1 + 0.03, xend = x2 - 0.03, y = NC + 1.32, yend = NC + 1.32), linewidth = 0.35) +
  geom_text(data = C_GROUP, aes(x = (x1 + x2) / 2, y = NC + 1.4, label = lab), size = 1.95, fontface = "bold", vjust = 0) +
  annotate("text", x = OX, y = NC + 1.4, label = "Inferred origin", hjust = 0, vjust = 0, size = 1.95, fontface = "bold") +
  geom_text(data = ev, aes(x = OX, y = y, label = ORIGIN[state]), hjust = 0, size = 1.8, lineheight = 0.85, colour = "grey15") +
  scale_fill_gradient(low = "#F3F5F9", high = "#3E5C8A", limits = c(0, 100), na.value = "grey93", guide = "none") +
  # colour key and notes
  geom_tile(data = tibble(x = CX[1] - 0.45 + seq(0, 2, length.out = 21), v = seq(0, 100, 5)),
            aes(x = x, y = 0.12, fill = v), height = 0.2, width = 0.1) +
  annotate("text", x = CX[1] - 0.45 + c(0, 2), y = -0.08, label = c("0%", "100%"), size = 1.7, vjust = 1) +
  annotate("text", x = CX[1] + 2.0, y = 0.12, hjust = 0, size = 1.7, colour = "grey25", lineheight = 0.9,
           label = paste0("Active site and neighbour genes: viral nr85 representatives; KTG in PF00905 / PF13354 only ",
                          "(bacterial homologues 95%);\nneighbour genes within five ORFs on each side; ",
                          "* q < 0.05, ** < 0.01, *** < 0.001 against all other classes (enrichment or depletion)")) +
  coord_cartesian(xlim = c(0, OX + 3.9), ylim = c(-0.3, NC + 1.85), clip = "off", expand = FALSE) +
  theme_void(base_size = 9) +
  theme(plot.tag = element_text(size = 14, face = "bold"), plot.margin = margin(2, 4, 2, 2))

# ---- assemble ---------------------------------------------------------------------------------------------
save_fig <- function(fig, stem, h) {
  ggsave(paste0(stem, ".pdf"), fig, width = 183, height = h, units = "mm", device = cairo_pdf)
  ggsave(paste0(stem, ".png"), fig, width = 183, height = h, units = "mm", dpi = 300)
  ggsave(paste0(stem, ".tiff"), fig, width = 183, height = h, units = "mm", dpi = 300, compression = "lzw")
  cat("Written:", stem, "{.pdf,.png,.tiff}\n")
}
row1 <- wrap_plots(trees[[1]] + labs(tag = "A"), trees[[2]] + labs(tag = "B"), trees[[3]] + labs(tag = "C"), nrow = 1)
fig2 <- wrap_plots(row1, pKey, wrap_elements(full = pD + labs(tag = "D")), ncol = 1, heights = c(1, 0.1, 0.78))
save_fig(fig2, file.path(OUT, "Fig2_Architecture_Evolution"), 138)
