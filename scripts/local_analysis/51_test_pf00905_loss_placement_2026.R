#!/usr/bin/env Rscript
# ==============================================================================
# Before or after the transfer? Placing the PF00905 nucleophile loss on a tree that contains the
# bacterial sequences which have themselves lost it.
#
# Usage : Rscript scripts/local_analysis/51_test_pf00905_loss_placement_2026.R <mad_rooted.treefile> <membership.tsv> <tag> [nsim] [ncores]
#   e.g.  ... pseudo_pbp_origin_2026/focused/PF00905.focused.mad_rooted.treefile \
#             pseudo_pbp_origin_2026/focused/focused_membership.tsv focused
#
# The primary tree holds none of the 105 bacterial nr85 representatives that lack the SXXK
# nucleophile, so on it a bacterial loss cannot be reconstructed and "the gene was already pseudo
# when the virus took it" cannot be tested. This script runs on a tree that holds all 105.
#
# It answers three things:
#   1. ASR, same method as scripts/local_analysis/49 (fitMk ER vs ARD by AIC, root prior "fitzjohn",
#      make.simmap under the fitted Q, node posteriors = state frequencies over maps): how many
#      losses, and on which branches.
#   2. For the clade holding the viral pseudo-PBPs: the reconstructed state of its stem node, i.e.
#      the last ancestor it shares with bacterial relatives, and the state of its sister group.
#   3. For every bacterial loss-carrier: whether it falls inside that clade (its loss is then a
#      consequence of the viral one, by back-transfer, not its cause), in the sister group (the loss
#      would predate the split), or elsewhere in the tree (an independent bacterial loss).
#
# Outputs (pseudo_pbp_origin_2026/): <tag>_model_fit.tsv, <tag>_transitions.tsv,
#   <tag>_loss_clades.tsv, <tag>_bacterial_loss_placement.tsv, PF00905_<tag>_placement_report.txt
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools); library(phangorn); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 3) stop("need <treefile> <membership.tsv> <tag>")
TREEF <- a[1]; MEMF <- a[2]; TAG <- a[3]
NSIM <- if (length(a) >= 4) as.integer(a[4]) else 200
NCORES <- if (length(a) >= 5) as.integer(a[5]) else max(1L, detectCores() - 1L)
SEED <- 20261207
set.seed(SEED)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "..", ".."))
OUT <- file.path(root, "results", "reanalysis_2026", "06_structure_and_ecology", "pseudo_pbp_origin_2026")
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
rep_lines <- character()
say <- function(...) { s <- sprintf(...); rep_lines <<- c(rep_lines, s); cat(s, sep = "\n") }

mem <- read.delim(MEMF, stringsAsFactors = FALSE, na.strings = c("", "NA"))
tr <- read.tree(TREEF)
supp <- tr$node.label                      # IQ-TREE "SH-aLRT/UFBoot" labels, kept by the MAD rooting
tr <- multi2di(tr, random = FALSE)
tr$edge.length[tr$edge.length <= 0] <- 1e-6
tr$node.label <- NULL
tr <- reorder(tr, "cladewise")
mem <- mem[match(tr$tip.label, mem$tip), ]
stopifnot(!any(is.na(mem$tip)))
nT <- Ntip(tr); nN <- nT + tr$Nnode
is_viral <- mem$pool == "viral_curated"
lost <- mem$nucleophile_state %in% c("lost_substitution", "lost_deletion")
st <- ifelse(mem$nucleophile_state == "SxxK", "SxxK",
      ifelse(lost, "no_SxxK", NA_character_))

say("PF00905 nucleophile loss placed on %s", basename(TREEF))
say("tips %d (%d viral, %d bacterial); simmap %d maps, seed %d", nT, sum(is_viral), sum(!is_viral), NSIM, SEED)
say("")
say("tip states by pool")
say(paste(capture.output(print(table(ifelse(is_viral, "viral", "bacterial"),
                                     ifelse(is.na(st), "NA", st)))), collapse = "\n"))
say("")
say("bacterial loss-carriers on this tree: %d", sum(!is_viral & lost))
say("viral loss tips on this tree: %d", sum(is_viral & lost))

states <- sort(unique(na.omit(st))); k <- length(states)
pm <- matrix(0, nT, k, dimnames = list(tr$tip.label, states))
for (i in seq_len(nT)) pm[i, ] <- if (is.na(st[i])) rep(1 / k, k) else as.integer(states == st[i])

msg("fitting Mk models")
fits <- list(ER = fitMk(tr, pm, model = "ER", pi = "fitzjohn"),
             ARD = fitMk(tr, pm, model = "ARD", pi = "fitzjohn"))
ft <- data.frame(model = names(fits), logLik = sapply(fits, logLik),
                 npar = sapply(fits, function(f) length(f$rates)), AIC = sapply(fits, AIC),
                 row.names = NULL)
ft$dAIC <- round(ft$AIC - min(ft$AIC), 3)
best <- names(fits)[which.min(ft$AIC)]
write.table(ft, file.path(OUT, sprintf("%s_model_fit.tsv", TAG)), sep = "\t", quote = FALSE, row.names = FALSE)
say(""); say("Mk model fit"); say(paste(capture.output(print(ft, row.names = FALSE)), collapse = "\n"))
say("best model: %s", best)
Q <- as.Qmatrix(fits[[best]])

msg("%d stochastic character maps on %d cores", NSIM, NCORES)
chunks <- split(seq_len(NSIM), cut(seq_len(NSIM), NCORES, labels = FALSE))
maps <- unlist(mclapply(seq_along(chunks), function(i) {
  set.seed(SEED + i)
  m <- make.simmap(tr, pm, Q = Q, nsim = length(chunks[[i]]), pi = "fitzjohn", message = FALSE)
  if (inherits(m, "simmap")) list(m) else unclass(m)
}, mc.cores = NCORES), recursive = FALSE)
class(maps) <- c("multiSimmap", "multiPhylo")

nodes <- seq(nT + 1, nN)
post <- matrix(0, length(nodes), k, dimnames = list(nodes, states))
for (m in maps) {
  nd <- getStates(m, "nodes")
  for (j in seq_along(nodes)) post[j, nd[[as.character(nodes[j])]]] <- post[j, nd[[as.character(nodes[j])]]] + 1
}
post <- post / length(maps)

cnt <- matrix(0, nrow(tr$edge), 2, dimnames = list(NULL, c("to_no_SxxK", "to_SxxK")))
for (m in maps) for (e in seq_along(m$maps)) {
  s <- names(m$maps[[e]])
  if (length(s) > 1) for (z in 2:length(s)) if (s[z] != s[z - 1]) {
    j <- if (s[z] == "no_SxxK") 1L else 2L; cnt[e, j] <- cnt[e, j] + 1
  }
}
cnt <- cnt / length(maps)
child <- tr$edge[, 2]
csize <- sapply(child, function(n) if (n <= nT) 1L else length(unlist(Descendants(tr, n, "tips"))))
nvir <- sapply(child, function(n) { ti <- if (n <= nT) n else unlist(Descendants(tr, n, "tips")); sum(is_viral[ti]) })
tx <- data.frame(parent = tr$edge[, 1], child = child, child_is_tip = child <= nT,
                 child_label = ifelse(child <= nT, tr$tip.label[pmin(child, nT)], NA),
                 clade_size = csize, n_viral_below = nvir, branch_length = tr$edge.length,
                 exp_to_no_SxxK = round(cnt[, 1], 4), exp_to_SxxK = round(cnt[, 2], 4))
write.table(tx[order(-tx$exp_to_no_SxxK), ], file.path(OUT, sprintf("%s_transitions.tsv", TAG)),
            sep = "\t", quote = FALSE, row.names = FALSE)
say("")
say("expected changes over the maps: SxxK -> no_SxxK %.2f ; no_SxxK -> SxxK %.2f", sum(cnt[, 1]), sum(cnt[, 2]))
big <- tx[tx$exp_to_no_SxxK >= 0.5, ]
say("branches carrying an expected loss >= 0.5: %d  (%.2f of the total)", nrow(big), sum(big$exp_to_no_SxxK))
say(paste(capture.output(print(big[order(-big$exp_to_no_SxxK),
          c("child", "child_is_tip", "clade_size", "n_viral_below", "exp_to_no_SxxK")],
          row.names = FALSE)), collapse = "\n"))

# --- the clade holding the viral loss tips, its stem and its sister group ---
vlost <- which(is_viral & lost)
mrca <- if (length(vlost) > 1) getMRCA(tr, tr$tip.label[vlost]) else vlost
mt <- unlist(Descendants(tr, mrca, "tips"))
parent_of <- integer(nN); parent_of[tr$edge[, 2]] <- tr$edge[, 1]
stem <- parent_of[mrca]
sibs <- setdiff(tr$edge[tr$edge[, 1] == stem, 2], mrca)
sibt <- unlist(lapply(sibs, function(n) if (n <= nT) n else unlist(Descendants(tr, n, "tips"))))
say("")
say("MRCA of the %d viral loss tips: node %d, %d tips (%d viral, %d bacterial)",
    length(vlost), mrca, length(mt), sum(is_viral[mt]), sum(!is_viral[mt]))
say("  of its tips: no_SxxK %d, SxxK %d, unscoreable %d",
    sum(st[mt] == "no_SxxK", na.rm = TRUE), sum(st[mt] == "SxxK", na.rm = TRUE), sum(is.na(st[mt])))
say("  bacterial tips inside it: %d  (nucleophile-lost %d)", sum(!is_viral[mt]), sum(!is_viral[mt] & lost[mt]))
say("  posterior at the MRCA : SxxK %.3f, no_SxxK %.3f",
    post[as.character(mrca), "SxxK"], post[as.character(mrca), "no_SxxK"])
say("  posterior at its STEM : SxxK %.3f, no_SxxK %.3f    <- the last ancestor shared with bacteria",
    post[as.character(stem), "SxxK"], post[as.character(stem), "no_SxxK"])
say("  sister group: %d tips (%d viral, %d bacterial); nucleophile-lost %d",
    length(sibt), sum(is_viral[sibt]), sum(!is_viral[sibt]), sum(lost[sibt]))
say("  sister group motif forms: %s",
    paste(names(sort(table(mem$motif1[sibt]), decreasing = TRUE))[1:min(5, length(unique(mem$motif1[sibt])))],
          collapse = ", "))
lc <- data.frame(node = c(mrca, stem), role = c("viral_loss_MRCA", "stem_of_MRCA"),
                 n_tips = c(length(mt), length(unlist(Descendants(tr, stem, "tips")))),
                 post_SxxK = round(post[as.character(c(mrca, stem)), "SxxK"], 4),
                 post_no_SxxK = round(post[as.character(c(mrca, stem)), "no_SxxK"], 4))
write.table(lc, file.path(OUT, sprintf("%s_loss_clades.tsv", TAG)), sep = "\t", quote = FALSE, row.names = FALSE)

# --- where each bacterial loss-carrier sits ---
blc <- which(!is_viral & lost)
pl <- data.frame(tip = tr$tip.label[blc], motif1 = mem$motif1[blc],
                 inside_viral_loss_clade = blc %in% mt,
                 in_sister_group = blc %in% sibt)
pl$placement <- ifelse(pl$inside_viral_loss_clade, "inside_viral_loss_clade",
                ifelse(pl$in_sister_group, "sister_group_of_viral_loss_clade", "elsewhere"))
pl$nearest_tip <- NA_character_; pl$nearest_tip_state <- NA_character_; pl$nearest_tip_viral <- NA
dd <- cophenetic(tr)
for (i in seq_along(blc)) {
  d <- dd[tr$tip.label[blc[i]], ]; d[tr$tip.label[blc[i]]] <- Inf
  j <- which.min(d); pl$nearest_tip[i] <- names(j)
  m <- match(names(j), tr$tip.label)
  pl$nearest_tip_state[i] <- ifelse(is.na(st[m]), "NA", st[m]); pl$nearest_tip_viral[i] <- is_viral[m]
}
write.table(pl, file.path(OUT, sprintf("%s_bacterial_loss_placement.tsv", TAG)),
            sep = "\t", quote = FALSE, row.names = FALSE)
say("")
say("the %d bacterial loss-carriers: where they fall relative to the viral loss clade", nrow(pl))
say(paste(capture.output(print(table(pl$placement))), collapse = "\n"))
say("  their nearest tip is viral: %d of %d", sum(pl$nearest_tip_viral), nrow(pl))
ins <- pl[pl$placement != "elsewhere", ]
if (nrow(ins)) say(paste(capture.output(print(ins[, c("tip", "motif1", "placement", "nearest_tip_state",
                                                      "nearest_tip_viral")], row.names = FALSE)), collapse = "\n"))

say("")
say("READING")
if (post[as.character(stem), "SxxK"] >= 0.8 && sum(!is_viral[mt] & lost[mt]) == 0) {
  say("The last ancestor the pseudo-PBP clade shares with its bacterial relatives is reconstructed")
  say("with an intact nucleophile (posterior %.3f) and no bacterial loss-carrier sits inside the",
      post[as.character(stem), "SxxK"])
  say("clade or in its sister group: the loss happened on the viral side, after the transfer.")
} else if (any(pl$placement == "sister_group_of_viral_loss_clade")) {
  say("A bacterial loss-carrier is the sister group of the viral clade: on this tree the loss")
  say("cannot be placed after the transfer.")
} else {
  say("The stem posterior is %.3f for SxxK and %d bacterial loss-carriers fall inside the clade;",
      post[as.character(stem), "SxxK"], sum(!is_viral[mt] & lost[mt]))
  say("read the tables before concluding.")
}

writeLines(rep_lines, file.path(OUT, sprintf("PF00905_%s_placement_report.txt", TAG)))
msg("wrote %s", file.path(OUT, sprintf("PF00905_%s_placement_report.txt", TAG)))
