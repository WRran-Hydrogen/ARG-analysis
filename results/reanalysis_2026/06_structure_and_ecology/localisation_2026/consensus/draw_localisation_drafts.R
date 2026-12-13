# Draft localisation figures (panels A-D) from the plotdata_*.tsv files written by build_localisation_consensus.py.
# Run from the repository root: Rscript results/reanalysis_2026/06_structure_and_ecology/localisation_2026/consensus/draw_localisation_drafts.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ggseqlogo)})
D <- "results/reanalysis_2026/06_structure_and_ecology/localisation_2026/consensus"
O <- "figures/supplementary_2026/drafts_localisation"
dir.create(O, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read.delim(file.path(D, f), stringsAsFactors = FALSE, na.strings = c("", "NA"))
oi <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")
th <- theme_classic(base_size = 9) + theme(legend.key.size = unit(3, "mm"), plot.title = element_text(face = "bold", size = 10))
save2 <- function(p, name, w, h) {
  ggsave(file.path(O, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(O, paste0(name, ".tiff")), p, width = w, height = h, dpi = 300, compression = "lzw")
}

# A: consensus localisation per group
CL <- c("Lipoprotein", "Secreted_SPI", "Signal_anchor", "Membrane_TM", "Cytoplasmic_globular", "Unresolved")
cl_col <- setNames(c(oi[1], oi[2], oi[3], oi[7], oi[5], oi[8]), CL)
a <- rd("plotdata_A_groups.tsv")
G <- c("Verified hydrolytic", "Complete PBP", "Pseudo-PBP", "PF00144 SBL-only phage", "PF00144 SBL-only NCLDV", "PF13354 SBL-only")
a$group <- factor(a$group, levels = rev(G)); a$consensus_localisation <- factor(a$consensus_localisation, levels = rev(CL))
ns <- table(a$group)
lab <- setNames(paste0(names(ns), " (n=", as.integer(ns), ")"), names(ns))
pA <- ggplot(a, aes(y = group, fill = consensus_localisation)) +
  geom_bar(position = "fill", width = 0.75) +
  scale_fill_manual(values = cl_col, breaks = CL, name = NULL, labels = gsub("_", " ", CL)) +
  scale_y_discrete(labels = lab) + scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(x = "Proteins", y = NULL, title = "A  Consensus localisation") + th + theme(legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 2))

# B: paired max-qTM Esterase_VIII vs AmpC, PF00144 SBL-only
b <- rd("plotdata_B_qtm.tsv")
b$motif2 <- factor(ifelse(is.na(b$motif2), "NONE", b$motif2), levels = c("NONE", "SXN", "YAN"))
b$host_group <- factor(b$host_group, levels = c("phage", "NCLDV"))
nB <- table(b$host_group)
b$panel <- factor(paste0(b$host_group, " (n=", nB[as.character(b$host_group)], ")"))
pB <- ggplot(b, aes(struct_maxqTM_AmpC, struct_maxqTM_Esterase_VIII, colour = motif2)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  geom_point(size = 1.1, alpha = 0.8) + facet_wrap(~panel) + coord_equal() +
  scale_colour_manual(values = c(NONE = oi[6], SXN = oi[5], YAN = oi[1]), name = "Motif 2") +
  labs(x = "Max qTM to AmpC", y = "Max qTM to family VIII esterase",
       title = "B  PF00144 SBL-only: esterase vs AmpC similarity") + th

# C: tool agreement on the 780 co-run sequences
cc <- rd("plotdata_C_corun.tsv")
cc$peft <- sub("NO_SP", "none", cc$peft_class_std); cc$sp6 <- sub("OTHER", "none", cc$signalp6_class_std)
cc$dtm <- c(SP = "SP", `SP+TM` = "SP+TM", TM = "TM", GLOB = "GLOB")[cc$deeptmhmm_class]
lv_sp <- c("Sec/SPI", "Sec/SPII", "Tat/SPI", "none")
mk <- function(x, y, xl, yl, ylv) {
  t <- as.data.frame(table(factor(x, levels = lv_sp), factor(y, levels = ylv)))
  names(t) <- c("x", "y", "n"); t$comp <- paste(xl, "vs", yl); t
}
cm <- rbind(mk(cc$peft, cc$sp6, "PEFT-SP", "SignalP 6", lv_sp),
            mk(cc$peft, cc$dtm, "PEFT-SP", "DeepTMHMM", c("SP", "SP+TM", "TM", "GLOB")),
            mk(cc$sp6, cc$dtm, "SignalP 6", "DeepTMHMM", c("SP", "SP+TM", "TM", "GLOB")))
cm$comp <- factor(cm$comp, levels = unique(cm$comp))
agree <- sprintf("PEFT-SP = SignalP 6 class: %d/%d", sum(cc$peft == cc$sp6), nrow(cc))
pC <- ggplot(cm[cm$n > 0, ], aes(x, y, fill = n)) + geom_tile(colour = "white") +
  geom_text(aes(label = n, colour = n > 150), size = 2.6, show.legend = FALSE) + scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) + scale_x_discrete(drop = FALSE) +
  facet_wrap(~comp, scales = "free_y") + scale_fill_viridis_c(option = "cividis", trans = "sqrt", direction = -1, begin = 0.15) +
  labs(x = "first tool (columns)", y = "second tool", title = "C  Tool agreement (780 sequences run on all three)",
       subtitle = agree) + th + theme(axis.text.x = element_text(angle = 30, hjust = 1))

# D: lipobox logo, pseudo-PBP Sec/SPII, positions -4..+2 around the cleavage site
lb <- rd("plotdata_D_lipobox.tsv")
pD <- ggseqlogo(lb$window_m4_p2, method = "bits", seq_type = "aa") +
  scale_x_continuous(breaks = 1:6, labels = c("-4", "-3", "-2", "-1", "+1", "+2")) +
  labs(x = "Position relative to PEFT-SP cleavage site", title = sprintf("D  Pseudo-PBP lipobox (n=%d)", nrow(lb))) + th

save2(pA, "FigS_Localisation_A_consensus", 6.5, 3)
save2(pB, "FigS_Localisation_B_esterase_vs_AmpC", 6.5, 3.4)
save2(pC, "FigS_Localisation_C_tool_agreement", 9, 3.4)
save2(pD, "FigS_Localisation_D_lipobox", 4, 2.6)
all <- (pA | pB) / (pC) / (pD | plot_spacer()) + plot_layout(heights = c(1, 1, 0.8))
save2(all, "FigS_Localisation_draft_combined", 13, 10.5)
cat("done\n")
