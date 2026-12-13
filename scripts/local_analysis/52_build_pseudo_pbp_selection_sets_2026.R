#!/usr/bin/env Rscript
# ==============================================================================
# Did purifying selection relax when the PF00905 pseudo-PBPs lost the catalytic nucleophile?
#
# Section 4.10 shows the SXXK nucleophile was lost once, on the viral side, after an ancient B->V transfer. What it
# does not say is what happened to selection afterwards: Architecture_RELAX_Summary_2026.tsv covers
# PF00905_CompletePBP but no set has ever used the nucleophile-lost branches as the RELAX test set.
#
# This script adds them, inside the existing architecture-set framework rather than beside it: it sources
# 16_build_architecture_selection_sets_2026.R for write_set / label_branches / nearest_tips / shallow_tips, and swaps
# the architecture character for the nucleophile character. The task table it writes matches the
# architecture_selection_tasks*.tsv glob of 17_architecture_sets_saturation_2026.py, 18_run_architecture_hyphy_2026.sh
# and 19_summarize_architecture_hyphy_2026.R. Unlike the three tables of script 16 it holds sets of more than one
# tier, so it states the tier of each set in a `tier` column (primary: viral clade vs bacterial relatives; shallow:
# its shallow subset; contrast: viral reference only), and `test_family` = nucleophile_loss keeps these tests, which
# were defined after the architecture sets had been fitted, out of the BH family of the six architecture tests
# (script 19: q_BH over the architecture family, q_BH_all over every primary and contrast test).
#
# Part 1. Ancestral states of the nucleophile on PF00905_asr_tree.nwk (the architecture ASR tree: same topology as
#   PF00905.primary.rooted.treefile, but with the n#### node labels the framework keys on). Same method as
#   scripts/local_analysis/49 and scripts/hpc/06_asr/01_asr_architecture.R: fitMk (root prior "fitzjohn"), ER vs ARD
#   by AIC, make.simmap under the fitted Q, node posterior = state frequency over the maps. Tips whose motif window
#   is unscoreable, and viral tips failing the viral-evidence QC, are missing data.
#
# Part 2. Two sets, and a shallow sensitivity subset of the first:
#   PF00905_PseudoPBP               the maximal all-viral clade holding the nucleophile-lost tips plus the 30 nearest
#                                   bacterial Complete-PBP tips; Test = branches with only viral tips below. Built by
#                                   exactly the rule of PF00905_CompletePBP, so the two K values are comparable: that
#                                   set asks what happened to the complete PBP when it entered a phage, this one asks
#                                   the same of the lineage that then lost the nucleophile.
#   PF00905_PseudoPBP_vs_viralPBP   contrast, viral reference only: the nucleophile-lost tips plus the 30 nearest
#                                   *viral* Complete-PBP tips; Test = branches whose child is reconstructed no_SxxK
#                                   (posterior >= 0.5). This isolates the motif loss from the bacteria-to-virus step,
#                                   which the first set cannot separate.
#
# Inputs : 06_structure_and_ecology/asr_architecture/PF00905_{asr_tree.nwk,node_states.tsv,tip_states.tsv},
#          06_structure_and_ecology/pseudo_pbp_origin_2026/PF00905_nucleophile_tips.tsv (script 48),
#          05_selection_pressure/codon_alignments/PF00905.full.hmm_codon.fna
# Outputs: 05_selection_pressure/architecture_sets/<set_id>/{codon.fna,tree.nwk,id_map.tsv,col_map.tsv,
#          branch_labels.tsv}, architecture_sets/architecture_selection_tasks_pseudopbp.tsv,
#          06_structure_and_ecology/pseudo_pbp_origin_2026/PF00905_nucleophile_asrtree_{node_states,model_fit}.tsv
# Run    : Rscript scripts/local_analysis/52_build_pseudo_pbp_selection_sets_2026.R [nsim] [ncores]
#          then bash scripts/local_analysis/18_run_architecture_hyphy_2026.sh <the new set dirs>
#          then Rscript scripts/local_analysis/19_summarize_architecture_hyphy_2026.R
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools); library(data.table); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
NSIM <- if (length(a) >= 1) as.integer(a[1]) else 200
NCORES <- if (length(a) >= 2) as.integer(a[2]) else max(1L, detectCores() - 1L)
SEED <- 20261207
set.seed(SEED)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "..", ".."))
R <- file.path(root, "results", "reanalysis_2026")
ORIG <- file.path(R, "06_structure_and_ecology", "pseudo_pbp_origin_2026")
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

SBL_SOURCE_ONLY <- TRUE
source(file.path(root, "scripts", "local_analysis", "16_build_architecture_selection_sets_2026.R"))

# ---------------- Part 1: nucleophile ASR on the labelled ASR tree ----------------
F <- load_family("PF00905")                       # tree + architecture states + codon alignment, cod already pruned
tr <- F$tree
tp <- fread(file.path(ORIG, "PF00905_nucleophile_tips.tsv"), na.strings = c("", "NA"))
setkey(tp, tip)
st <- tp[J(tr$tip.label), asr_state]               # SxxK / no_SxxK / NA
msg("tips %d; nucleophile states %s", Ntip(tr),
    paste(names(table(st, useNA = "always")), table(st, useNA = "always"), sep = ":", collapse = " "))

states <- c("SxxK", "no_SxxK"); k <- 2L
pm <- matrix(0, Ntip(tr), k, dimnames = list(tr$tip.label, states))
for (i in seq_len(Ntip(tr))) pm[i, ] <- if (is.na(st[i])) rep(1 / k, k) else as.integer(states == st[i])
trf <- multi2di(tr, random = FALSE)
trf$edge.length[trf$edge.length <= 0] <- 1e-6
lab_keep <- trf$node.label                         # node labels survive multi2di for the original nodes
trf$node.label <- NULL

msg("fitting Mk models")
fits <- list(ER = fitMk(trf, pm, model = "ER", pi = "fitzjohn"),
             ARD = fitMk(trf, pm, model = "ARD", pi = "fitzjohn"))
mf <- data.table(model = names(fits), logLik = sapply(fits, logLik),
                 npar = sapply(fits, function(f) length(f$rates)), AIC = sapply(fits, AIC))
mf[, dAIC := round(AIC - min(AIC), 3)]
best <- mf$model[which.min(mf$AIC)]
fwrite(mf, file.path(ORIG, "PF00905_nucleophile_asrtree_model_fit.tsv"), sep = "\t")
print(mf)
msg("best model %s; %d stochastic maps on %d cores", best, NSIM, NCORES)
Q <- as.Qmatrix(fits[[best]])
chunks <- split(seq_len(NSIM), cut(seq_len(NSIM), NCORES, labels = FALSE))
maps <- unlist(mclapply(seq_along(chunks), function(i) {
  set.seed(SEED + i)
  m <- make.simmap(trf, pm, Q = Q, nsim = length(chunks[[i]]), pi = "fitzjohn", message = FALSE)
  if (inherits(m, "simmap")) list(m) else unclass(m)
}, mc.cores = NCORES), recursive = FALSE)
msg("maps done: %d", length(maps))

nT <- Ntip(trf); nodes <- seq(nT + 1, nT + trf$Nnode)
post <- matrix(0, length(nodes), k, dimnames = list(nodes, states))
for (m in maps) {
  nd <- getStates(m, "nodes")
  for (j in seq_along(nodes)) post[j, nd[[as.character(nodes[j])]]] <- post[j, nd[[as.character(nodes[j])]]] + 1
}
post <- post / length(maps)
# all_viral flag, as in the architecture node_states table
dom <- setNames(F$ts$domain, F$ts$tip)
av <- rep(TRUE, nT + trf$Nnode); av[seq_len(nT)] <- dom[trf$tip.label] == "Viral"
po <- reorder(trf, "postorder")$edge
for (i in seq_len(nrow(po))) av[po[i, 1]] <- av[po[i, 1]] && av[po[i, 2]]
ns_nuc <- data.table(node = lab_keep[nodes - nT], all_viral = av[nodes],
                     SxxK = round(post[, "SxxK"], 4), no_SxxK = round(post[, "no_SxxK"], 4))
ns_nuc <- ns_nuc[!is.na(node)]
fwrite(ns_nuc, file.path(ORIG, "PF00905_nucleophile_asrtree_node_states.tsv"), sep = "\t")
msg("nodes with no_SxxK posterior >= 0.5: %d", ns_nuc[no_SxxK >= 0.5, .N])

# ---------------- Part 2: the two sets ----------------
# F is reused with the nucleophile character in place of the architecture character, so write_set / label_branches
# work unchanged; "unscoreable" is a state of its own so it can never be mistaken for intact reference.
arch_state <- setNames(F$ts$state, F$ts$tip)
Fn <- F
Fn$ts <- copy(F$ts)
Fn$ts[, state := ifelse(is.na(st[match(tip, tr$tip.label)]), "unscoreable", st[match(tip, tr$tip.label)])]
Fn$ns <- ns_nuc

lost <- Fn$ts[state == "no_SxxK", tip]
lost <- lost[lost %in% names(F$cod)]
msg("nucleophile-lost tips with a codon row: %d", length(lost))

# the maximal all-viral clade that holds them, named by its node label
parent_of <- integer(nT + tr$Nnode); parent_of[tr$edge[, 2]] <- tr$edge[, 1]
av_full <- rep(TRUE, nT + tr$Nnode); av_full[seq_len(nT)] <- dom[tr$tip.label] == "Viral"
po2 <- reorder(tr, "postorder")$edge
for (i in seq_len(nrow(po2))) av_full[po2[i, 1]] <- av_full[po2[i, 1]] && av_full[po2[i, 2]]
tops <- unique(vapply(match(lost, tr$tip.label), function(i) {
  n <- i; while (av_full[parent_of[n]] && parent_of[n] != nT + 1) n <- parent_of[n]; n }, 0L))
if (length(tops) != 1) msg("WARNING: the lost tips sit in %d maximal all-viral clades: %s",
                           length(tops), paste(tr$node.label[tops - nT], collapse = ", "))
clade_node <- tops[which.max(vapply(tops, function(n) length(extract.clade(tr, n)$tip.label), 0L))]
clade_lab <- tr$node.label[clade_node - nT]
vc <- extract.clade(tr, clade_node)$tip.label
msg("maximal all-viral clade %s: %d tips (%d nucleophile-lost, %d intact, %d unscoreable)",
    clade_lab, length(vc), sum(Fn$ts$state[match(vc, Fn$ts$tip)] == "no_SxxK"),
    sum(Fn$ts$state[match(vc, Fn$ts$tip)] == "SxxK"), sum(Fn$ts$state[match(vc, Fn$ts$tip)] == "unscoreable"))

bp <- F$ts[domain == "Bacterial" & state == "Complete_PBP", tip]
vp <- F$ts[domain == "Viral" & state == "Complete_PBP", tip]

tasks <- list()
tasks[[1]] <- write_set("PF00905_PseudoPBP", "PF00905", Fn,
  c(vc, nearest_tips(tr, vc, bp, k = 30, per_query = FALSE)), viral_only = TRUE,
  note = sprintf("nucleophile loss: all-viral clade %s (holds every nucleophile-lost tip) vs nearest bacterial Complete-PBP tips; same rule as PF00905_CompletePBP", clade_lab))
st_sh <- shallow_tips(Fn, c(vc, nearest_tips(tr, vc, bp, k = 30, per_query = FALSE)), NULL, TRUE)
if (!is.null(st_sh))
  tasks[[length(tasks) + 1]] <- write_set("PF00905_PseudoPBP_shallow", "PF00905", Fn, st_sh, viral_only = TRUE,
    note = "shallow subset of PF00905_PseudoPBP: clade with >= 4 Test and >= 4 Reference tips, smallest median patristic distance")
tasks[[length(tasks) + 1]] <- write_set("PF00905_PseudoPBP_vs_viralPBP", "PF00905", Fn,
  c(lost, nearest_tips(tr, lost, vp, k = 30, per_query = FALSE)), test_states = "no_SxxK",
  note = "contrast, viral reference only: nucleophile-lost branches vs nearest viral Complete-PBP branches; isolates the motif loss from the B->V step")

tt <- rbindlist(tasks)
tt[, set_dir := sub(paste0("^", root, "/?"), "", set_dir)]
# tier and test family of each set, read by 19_summarize_architecture_hyphy_2026.R (see the header)
tt[, tier := fcase(grepl("_shallow$", set_id), "shallow", grepl("_vs_viralPBP$", set_id), "contrast",
                   default = "primary")]
tt[, test_family := "nucleophile_loss"]
fwrite(tt, file.path(OUT_DIR, "architecture_selection_tasks_pseudopbp.tsv"), sep = "\t")
print(tt[, .(set_id, n_seqs, n_codons, n_viral, n_bacterial, n_test_branches, n_reference_branches, tree_length)])
cat("\ntip states per set:\n"); print(tt[, .(set_id, tip_states)])
msg("wrote %s", file.path(OUT_DIR, "architecture_selection_tasks_pseudopbp.tsv"))
