#!/usr/bin/env Rscript
# ==============================================================================
# Architecture ASR under the re-scanned tip states (sensitivity to hidden fusion partners)
#
# Tip states from scripts/local_analysis/rescan_unannotated_regions_2026.py (<family>_tip_states_rescan.tsv):
# SBL_only tips whose unannotated parts match a partner module of another protein are recoded; the remaining SBL_only
# tips are flagged uncertain when they carry only the spike Gly-rich linker (PF21722), an unannotated stretch of
# >= 150 aa, or end near a contig edge. Two codings per family:
#   rescan            recoded states, all tips certain
#   rescan_uncertain  recoded states; linker-only tips equally likely SBL_only or Virion_fusion (the linker occurs only
#                     in spike fusions); other uncertain tips equally likely SBL_only or any fused state in the tree
# Method as in scripts/hpc/06_asr/asr_architecture.R: Mk models ER and SYM (phytools::fitMk, root prior "fitzjohn"),
# best by AIC, stochastic character maps (phytools::make.simmap) under the fitted Q, maps split over PSOCK workers.
#
# Usage : Rscript scripts/local_analysis/asr_rescan_sensitivity_2026.R [nsim] [ncores] [family ...]
# Output: results/reanalysis_2026/06_structure_and_ecology/asr_architecture/
#           ASR_Rescan_Sensitivity_Gains_2026.tsv   gains / losses of every fused state per family and coding, next to
#                                                   the primary run (<family>_transitions.tsv)
#           <family>_branch_changes_rescan.tsv      per-branch share of maps with a change into each state (>= 0.05),
#                                                   rescan_uncertain coding
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools); library(parallel) })
args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
BASE <- normalizePath(file.path(script_dir, "..", ".."))
OUT <- file.path(BASE, "results", "reanalysis_2026", "06_structure_and_ecology", "asr_architecture")
a <- commandArgs(trailingOnly = TRUE)
NSIM <- if (length(a) >= 1) as.integer(a[1]) else 100
NCORES <- if (length(a) >= 2) as.integer(a[2]) else max(1L, detectCores() - 2L)
FAMS <- if (length(a) >= 3) a[-(1:2)] else c("PF00144", "PF00905", "PF13354")
FUSED <- c("Virion_fusion", "Surface_lysis_fusion", "Complete_PBP", "Other")
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

run_maps <- function(tr, pm, Q, seed) {
  chunks <- split(seq_len(NSIM), rep_len(seq_len(min(NCORES, NSIM)), NSIM))
  cl <- makeCluster(length(chunks))
  on.exit(stopCluster(cl))
  clusterEvalQ(cl, suppressPackageStartupMessages(library(phytools)))
  clusterExport(cl, c("tr", "pm", "Q", "seed"), envir = environment())
  res <- parLapply(cl, seq_along(chunks), function(i, chunks) {
    set.seed(seed + i)
    m <- make.simmap(tr, pm, Q = Q, nsim = length(chunks[[i]]), pi = "fitzjohn", message = FALSE)
    m <- if (inherits(m, "multiSimmap")) unclass(m) else list(m)
    lapply(m, `[[`, "maps")
  }, chunks = chunks)
  do.call(c, res)
}

changes <- function(maps) {
  rows <- list()
  for (s in seq_along(maps)) {
    mp <- maps[[s]]
    for (i in which(lengths(mp) > 1)) {
      st <- names(mp[[i]]); k <- which(st[-1] != st[-length(st)])
      rows[[length(rows) + 1]] <- data.frame(edge = i, from = st[k], to = st[k + 1], sim = s)
    }
  }
  do.call(rbind, rows)
}

gain_rows <- list()
for (fam in FAMS) {
  set.seed(20261130)
  tr <- read.tree(file.path(OUT, paste0(fam, "_asr_tree.nwk")))
  tr$edge.length[tr$edge.length <= 0] <- 1e-6
  lab <- c(tr$tip.label, tr$node.label)
  tr$node.label <- NULL
  tp <- read.delim(file.path(OUT, paste0(fam, "_tip_states_rescan.tsv")), stringsAsFactors = FALSE)
  tp <- tp[match(tr$tip.label, tp$tip), ]
  stopifnot(!anyNA(tp$state))
  nT <- Ntip(tr); nN <- nT + tr$Nnode
  states <- sort(unique(tp$state))
  x <- setNames(factor(tp$state, levels = states), tp$tip)
  viral <- logical(nN); viral[seq_len(nT)] <- tp$domain == "Viral"; viral[(nT + 1):nN] <- TRUE
  po <- reorder(tr, "postorder")$edge
  for (i in seq_len(nrow(po))) viral[po[i, 1]] <- viral[po[i, 1]] && viral[po[i, 2]]
  viral_edge <- viral[tr$edge[, 2]]

  fits <- lapply(c("ER", "SYM"), function(m) fitMk(tr, x, model = m, pi = "fitzjohn"))
  aic <- vapply(fits, AIC, numeric(1))
  Q <- unclass(as.Qmatrix(fits[[which.min(aic)]]))[states, states]
  msg("%s: %d tips; states %s; best model %s", fam, nT, paste(states, collapse = ","), c("ER", "SYM")[which.min(aic)])

  pm_cert <- to.matrix(x, states)
  pm_unc <- pm_cert
  fused_here <- intersect(FUSED, states)
  lk <- tp$tip[tp$uncertain %in% c(TRUE, "True") & tp$rescan == "linker_only"]
  ot <- setdiff(tp$tip[tp$uncertain %in% c(TRUE, "True")], lk)
  if (length(lk) && "Virion_fusion" %in% states) {
    pm_unc[lk, ] <- 0; pm_unc[lk, c("SBL_only", "Virion_fusion")] <- 0.5
  } else ot <- c(ot, lk)
  alt <- c("SBL_only", fused_here)
  pm_unc[ot, ] <- 0; pm_unc[ot, alt] <- 1 / length(alt)
  msg("%s: uncertain tips %d linker-only, %d other", fam, length(lk), length(ot))

  prim <- read.delim(file.path(OUT, paste0(fam, "_transitions.tsv")), stringsAsFactors = FALSE)
  prim <- prim[prim$run == "primary", ]
  for (coding in c("rescan", "rescan_uncertain")) {
    msg("%s: make.simmap %s (%d maps)", fam, coding, NSIM)
    maps <- run_maps(tr, if (coding == "rescan") pm_cert else pm_unc, Q, 20261130)
    ch <- changes(maps)
    for (s in fused_here) {
      g <- ch[ch$to == s, ]; l <- ch[ch$from == s, ]
      per_sim <- function(d, v = FALSE) tabulate(if (v) d$sim[viral_edge[d$edge]] else d$sim, nbins = length(maps))
      pg <- prim[prim$to == s, ]; pl <- prim[prim$from == s, ]
      gain_rows[[length(gain_rows) + 1]] <- data.frame(
        family = fam, coding = coding, state = s,
        n_tips = sum(tp$state == s), n_tips_viral = sum(tp$state == s & tp$domain == "Viral"),
        gains_mean = round(mean(per_sim(g)), 2), gains_lo95 = unname(quantile(per_sim(g), 0.025)),
        gains_hi95 = unname(quantile(per_sim(g), 0.975)), gains_within_viral = round(mean(per_sim(g, TRUE)), 2),
        losses_mean = round(mean(per_sim(l)), 2), losses_within_viral = round(mean(per_sim(l, TRUE)), 2),
        primary_gains = round(sum(pg$mean), 2), primary_gains_within_viral = round(sum(pg$mean_within_viral_clades), 2),
        primary_losses = round(sum(pl$mean), 2))
    }
    if (coding == "rescan_uncertain") {
      ntips <- vapply(seq_len(nN), function(n) if (n <= nT) 1L else length(extract.clade(tr, n)$tip.label), integer(1))
      ch1 <- unique(ch)
      out <- do.call(rbind, lapply(split(ch1, list(ch1$edge, ch1$to), drop = TRUE), function(d) {
        e <- d$edge[1]; cn <- tr$edge[e, 2]
        data.frame(edge = e, child = lab[cn], parent = lab[tr$edge[e, 1]], to = d$to[1],
                   prob = length(unique(d$sim)) / length(maps),
                   main_from = names(sort(table(d$from), decreasing = TRUE))[1],
                   child_all_viral = viral[cn], n_tips_below = ntips[cn])
      }))
      out <- out[out$prob >= 0.05, ]
      write.table(out[order(out$to, -out$prob), ], file.path(OUT, paste0(fam, "_branch_changes_rescan.tsv")),
                  sep = "\t", row.names = FALSE, quote = FALSE)
    }
  }
}
res <- do.call(rbind, gain_rows)
write.table(res, file.path(OUT, "ASR_Rescan_Sensitivity_Gains_2026.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
print(res[, c("family", "coding", "state", "n_tips_viral", "gains_mean", "gains_within_viral", "losses_mean",
              "primary_gains", "primary_gains_within_viral", "primary_losses")], row.names = FALSE)
