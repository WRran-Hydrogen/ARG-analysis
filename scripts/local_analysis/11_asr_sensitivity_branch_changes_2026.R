#!/usr/bin/env Rscript
# ==============================================================================
# Per-branch state changes under the contig-edge sensitivity coding of the architecture ASR (figure input)
#
# The primary ASR (scripts/hpc/06_asr/01_asr_architecture.R) reports only the totals of its sensitivity run, in which
# viral SBL_only tips whose gene ends within 1 kb of a contig end (edge_truncated) are coded as uncertain between
# SBL_only and the fused states present in the tree. This script repeats that run on the mapped tree and writes, per
# branch and target state, the share of maps with a change into the state, so that Fig. 2 can show only gains that
# hold under both codings.
#
# Method (as in 01_asr_architecture.R): Mk models ER and SYM fitted by maximum likelihood (phytools::fitMk, root prior
# "fitzjohn"), best by AIC; stochastic character mapping (phytools::make.simmap) under the fitted Q with the
# uncertain tips given equal prior probability over SBL_only and the fused states. Tips failing the viral-evidence QC
# (qc_exclude) are missing data (equal prior over all states; no change counted on their terminal branch).
#
# Usage : Rscript scripts/local_analysis/11_asr_sensitivity_branch_changes_2026.R [nsim] [ncores] [family ...]
# Input : results/reanalysis_2026/06_structure_and_ecology/asr_architecture/<family>_asr_tree.nwk and
#         <family>_tip_states.tsv
# Output: results/reanalysis_2026/06_structure_and_ecology/asr_architecture/<family>_branch_changes_sensitivity.tsv
#         (edge, child, parent, to, prob, main_from, child_all_viral, n_tips_below; prob >= 0.05 only)
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools); library(parallel) })
args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
OUT <- Sys.getenv("SBL_ASR_DIR", file.path(BASE, "results", "reanalysis_2026", "06_structure_and_ecology", "asr_architecture"))
a <- commandArgs(trailingOnly = TRUE)
NSIM <- if (length(a) >= 1) as.integer(a[1]) else 100
NCORES <- if (length(a) >= 2) as.integer(a[2]) else max(1L, detectCores() - 2L)
FAMS <- if (length(a) >= 3) a[-(1:2)] else c("PF00144", "PF00905", "PF13354")
FUSED <- c("Virion_fusion", "Surface_lysis_fusion", "Complete_PBP", "Other")
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

for (fam in FAMS) {
  set.seed(20261129)
  tr <- read.tree(file.path(OUT, paste0(fam, "_asr_tree.nwk")))
  tr$edge.length[tr$edge.length <= 0] <- 1e-6
  lab <- c(tr$tip.label, tr$node.label)
  tr$node.label <- NULL
  tp <- read.delim(file.path(OUT, paste0(fam, "_tip_states.tsv")), stringsAsFactors = FALSE)
  tp <- tp[match(tr$tip.label, tp$tip), ]
  stopifnot(!anyNA(tp$state))
  nT <- Ntip(tr); nN <- nT + tr$Nnode
  states <- sort(unique(tp$state))
  x <- setNames(factor(tp$state, levels = states), tp$tip)
  msg("%s: %d tips, %d edge-truncated viral SBL_only tips", fam, nT, sum(tp$edge_truncated %in% c(TRUE, "True")))
  fits <- lapply(c("ER", "SYM"), function(m) fitMk(tr, x, model = m, pi = "fitzjohn"))
  aic <- vapply(fits, AIC, numeric(1))
  Q <- unclass(as.Qmatrix(fits[[which.min(aic)]]))[states, states]
  msg("%s: best model %s", fam, c("ER", "SYM")[which.min(aic)])
  pm <- to.matrix(x, states)
  amb <- tp$tip[tp$edge_truncated %in% c(TRUE, "True")]
  alt <- intersect(c("SBL_only", FUSED), states)
  pm[amb, ] <- 0; pm[amb, alt] <- 1 / length(alt)
  # viral-evidence QC failures (qc_exclude): missing data, as in the primary run; changes on their terminal branch skipped
  qcx <- if ("qc_exclude" %in% names(tp)) tp$qc_exclude %in% c(TRUE, "True", "TRUE") else rep(FALSE, nT)
  pm[qcx, ] <- 1 / length(states)
  qc_edge <- which(tr$edge[, 2] %in% which(qcx))
  chunks <- split(seq_len(NSIM), rep_len(seq_len(min(NCORES, NSIM)), NSIM))
  cl <- makeCluster(length(chunks))
  clusterEvalQ(cl, suppressPackageStartupMessages(library(phytools)))
  clusterExport(cl, c("tr", "pm", "Q"))
  msg("%s: make.simmap %d maps on %d workers", fam, NSIM, length(chunks))
  res <- parLapply(cl, seq_along(chunks), function(i, chunks) {
    set.seed(20261129 + i)
    m <- make.simmap(tr, pm, Q = Q, nsim = length(chunks[[i]]), pi = "fitzjohn", message = FALSE)
    m <- if (inherits(m, "multiSimmap")) unclass(m) else list(m)
    lapply(m, `[[`, "maps")
  }, chunks = chunks)
  stopCluster(cl)
  maps <- do.call(c, res)
  # all tips below viral
  viral <- logical(nN); viral[seq_len(nT)] <- tp$domain == "Viral"; viral[(nT + 1):nN] <- TRUE
  po <- reorder(tr, "postorder")$edge
  for (i in seq_len(nrow(po))) viral[po[i, 1]] <- viral[po[i, 1]] && viral[po[i, 2]]
  rows <- list()
  for (s in seq_along(maps)) {
    mp <- maps[[s]]; idx <- setdiff(which(lengths(mp) > 1), qc_edge)
    for (i in idx) {
      st <- names(mp[[i]]); k <- which(st[-1] != st[-length(st)])
      rows[[length(rows) + 1]] <- data.frame(edge = i, from = st[k], to = st[k + 1], sim = s)
    }
  }
  ch <- unique(do.call(rbind, rows))
  ntips <- vapply(seq_len(nN), function(n) if (n <= nT) 1L else length(extract.clade(tr, n)$tip.label), integer(1))
  out <- do.call(rbind, lapply(split(ch, list(ch$edge, ch$to), drop = TRUE), function(d) {
    e <- d$edge[1]; cn <- tr$edge[e, 2]
    data.frame(edge = e, child = lab[cn], parent = lab[tr$edge[e, 1]], to = d$to[1],
               prob = length(unique(d$sim)) / length(maps),
               main_from = names(sort(table(d$from), decreasing = TRUE))[1],
               child_all_viral = viral[cn], n_tips_below = ntips[cn])
  }))
  out <- out[out$prob >= 0.05, ]
  out <- out[order(out$to, -out$prob), ]
  write.table(out, file.path(OUT, paste0(fam, "_branch_changes_sensitivity.tsv")), sep = "\t", row.names = FALSE,
              quote = FALSE)
  msg("%s: %d branch-state rows written", fam, nrow(out))
}
