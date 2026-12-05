#!/usr/bin/env Rscript
# ==============================================================================
# Per-branch state changes from the stochastic maps of 01_asr_architecture.R (figure input)
#
# Usage : Rscript 03_asr_branch_changes.R <family> <out_dir>
# Input : <out_dir>/<family>_simmaps.rds (tree, tip states, Q and the primary-run maps)
# Output: <out_dir>/<family>_asr_tree.nwk         tree as mapped (polytomies resolved, internal nodes labelled n<id>)
#         <out_dir>/<family>_branch_changes.tsv   per branch and target state: share of maps with a change into the
#                                                 state on the branch (>= 0.05 only), the most frequent source
#                                                 state, and whether all tips below the branch are viral
#                                                 (terminal branches of tips treated as missing data are skipped)
#         <out_dir>/<family>_node_states.tsv      posterior state frequencies at every internal node
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("usage: 03_asr_branch_changes.R <family> <out_dir>")
fam <- a[1]; OUT <- a[2]
obj <- readRDS(file.path(OUT, paste0(fam, "_simmaps.rds")))
tr <- obj$tree; maps <- obj$maps; x <- obj$states
nT <- Ntip(tr); nN <- nT + tr$Nnode
states <- levels(x)
lab <- c(tr$tip.label, paste0("n", (nT + 1):nN))
tr_out <- tr; tr_out$node.label <- lab[(nT + 1):nN]
write.tree(tr_out, file.path(OUT, paste0(fam, "_asr_tree.nwk")))

tips <- read.delim(file.path(OUT, paste0(fam, "_tip_states.tsv")), stringsAsFactors = FALSE)
viral <- logical(nN); viral[seq_len(nT)] <- tips$domain[match(tr$tip.label, tips$tip)] == "Viral"
viral[(nT + 1):nN] <- TRUE
po <- reorder(tr, "postorder")$edge
for (i in seq_len(nrow(po))) viral[po[i, 1]] <- viral[po[i, 1]] && viral[po[i, 2]]
# terminal branches of partial-ORF tips treated as missing data (01_asr_architecture.R): no change counted
excl_edge <- which(tr$edge[, 2] %in% match(obj$excluded, tr$tip.label))

rows <- list()
for (s in seq_along(maps)) {
  mp <- maps[[s]]$maps
  idx <- setdiff(which(lengths(mp) > 1), excl_edge)
  for (i in idx) {
    st <- names(mp[[i]]); k <- which(st[-1] != st[-length(st)])
    rows[[length(rows) + 1]] <- data.frame(edge = i, from = st[k], to = st[k + 1], sim = s)
  }
}
ch <- do.call(rbind, rows)
ch <- unique(ch)  # one count per map, edge and transition
out <- do.call(rbind, lapply(split(ch, list(ch$edge, ch$to), drop = TRUE), function(d) {
  data.frame(edge = d$edge[1], child = lab[tr$edge[d$edge[1], 2]], parent = lab[tr$edge[d$edge[1], 1]],
             to = d$to[1], prob = length(unique(d$sim)) / length(maps),
             main_from = names(sort(table(d$from), decreasing = TRUE))[1],
             child_all_viral = viral[tr$edge[d$edge[1], 2]],
             n_tips_below = if (tr$edge[d$edge[1], 2] <= nT) 1L else length(extract.clade(tr, tr$edge[d$edge[1], 2])$tip.label))
}))
out <- out[out$prob >= 0.05, ]
out <- out[order(out$to, -out$prob), ]
write.table(out, file.path(OUT, paste0(fam, "_branch_changes.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)

st <- vapply(maps, function(m) getStates(m, "nodes"), character(tr$Nnode))
ps <- t(apply(st, 1, function(r) table(factor(r, levels = states)) / length(r)))
ns <- data.frame(node = lab[(nT + 1):nN], all_viral = viral[(nT + 1):nN], ps, check.names = FALSE)
write.table(ns, file.path(OUT, paste0(fam, "_node_states.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
cat(fam, ": ", nrow(out), " branch-state rows; gains with prob >= 0.5 by state:\n", sep = "")
print(table(out$to[out$prob >= 0.5]))
