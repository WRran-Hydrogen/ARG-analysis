#!/usr/bin/env Rscript
# ==============================================================================
# Ancestral-state reconstruction of SBL protein architecture on one main-family primary tree
#
# Usage : Rscript 01_asr_architecture.R <family> <tip_states.tsv> <rooted.treefile> <out_dir> [nsim] [models]
#         models: comma-separated subset of ER,SYM,ARD (default ER,SYM; ARD has k(k-1) rates and several states
#         have only a handful of tips, so its rates are poorly identified)
# Tip states: scripts/local_analysis/08_asr_architecture_tips_2026.py
# Method: Mk models fitted by maximum likelihood (phytools::fitMk, root prior "fitzjohn"), best model by AIC;
#         stochastic character mapping (phytools::make.simmap) under the ML-fitted Q of the best model, maps split
#         over SLURM_CPUS_PER_TASK cores; node posteriors are state frequencies across maps.
#         Tips flagged asr_exclude (viral SBL_only proteins encoded by partial ORFs, whose fusion partner may lie beyond
#         the contig end) are missing data: equal prior probability for every state, which leaves the likelihood of
#         the rest of the tree exactly as if the tip were pruned, and no state change on their terminal branch is
#         counted. Keeping them in the tree keeps the node numbering of the mapped tree that downstream sets use.
#         Viral tips that fail the viral-evidence QC (qc_exclude, also flagged asr_exclude) are missing data the same way.
#         The hidden-partner sensitivity run is scripts/local_analysis/10_asr_rescan_sensitivity_2026.R.
# Every state change of every map is located on its branch; a change is "within a viral clade" when all tips
# below the branch are viral. For each maximal all-viral clade carrying a fused tip, the posterior state of its
# stem node (bacterial-viral junction) and crown node is reported.
# Outputs (out_dir): <family>_model_fit.tsv, <family>_transitions.tsv, <family>_viral_clade_origins.tsv,
#                    <family>_ASR_report.txt
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools); library(parallel) })
set.seed(20261126)
NCORES <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 4) stop("usage: 01_asr_architecture.R <family> <tip_states.tsv> <rooted.treefile> <out_dir> [nsim] [models]")
fam <- a[1]; tips_tsv <- a[2]; tree_file <- a[3]; OUT <- a[4]
NSIM <- if (length(a) >= 5) as.integer(a[5]) else 200
MODELS <- if (length(a) >= 6) strsplit(a[6], ",")[[1]] else c("ER", "SYM")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FUSED <- c("Virion_fusion", "Surface_lysis_fusion", "Complete_PBP", "Other")
t0 <- Sys.time()
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

tp <- read.delim(tips_tsv, stringsAsFactors = FALSE)
tr <- read.tree(tree_file)
tr <- multi2di(tr, random = FALSE)
tr$edge.length[tr$edge.length <= 0] <- 1e-6
tr$node.label <- NULL
tr <- reorder(tr, "cladewise")
tp <- tp[match(tr$tip.label, tp$tip), ]
stopifnot(!anyNA(tp$state))
nT <- Ntip(tr); nN <- nT + tr$Nnode
states <- sort(unique(tp$state))
x <- setNames(factor(tp$state, levels = states), tp$tip)
excl <- tp$asr_exclude %in% c(TRUE, "True", "TRUE")
pm <- to.matrix(x, states)
pm[excl, ] <- 1 / length(states)  # missing data
excl_edge <- which(tr$edge[, 2] %in% which(excl))  # terminal branches of excluded tips: changes not counted

# all-viral flag of every node in one post-order pass
# (post-order: every child is final before it is used for its parent)
all_viral <- rep(TRUE, nN); all_viral[seq_len(nT)] <- tp$domain == "Viral"
po <- reorder(tr, "postorder")$edge
for (i in seq_len(nrow(po))) all_viral[po[i, 1]] <- all_viral[po[i, 1]] && all_viral[po[i, 2]]
viral_below <- all_viral[tr$edge[, 2]]
parent_of <- integer(nN); parent_of[tr$edge[, 2]] <- tr$edge[, 1]
qcx <- if ("qc_exclude" %in% names(tp)) tp$qc_exclude %in% c(TRUE, "True", "TRUE") else rep(FALSE, nT)
msg("%s: %d tips (%d viral), %d states; %d tips as missing data (%d viral QC)", fam, nT,
    sum(tp$domain == "Viral"), length(states), sum(excl), sum(qcx))

fits <- lapply(MODELS, function(m) { msg("fitMk %s", m); fitMk(tr, pm, model = m, pi = "fitzjohn") })
aic <- data.frame(model = MODELS, logLik = sapply(fits, function(f) as.numeric(logLik(f))),
                  k = sapply(fits, function(f) attr(logLik(f), "df")))
aic$AIC <- -2 * aic$logLik + 2 * aic$k
best <- aic$model[which.min(aic$AIC)]
write.table(aic, file.path(OUT, paste0(fam, "_model_fit.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
msg("best model %s", best)

summarise_maps <- function(maps, label) {
  rows <- vector("list", length(maps))
  for (s in seq_along(maps)) {
    mp <- maps[[s]]$maps
    nst <- lengths(mp)
    idx <- setdiff(which(nst > 1), excl_edge)
    if (!length(idx)) next
    rows[[s]] <- do.call(rbind, lapply(idx, function(i) {
      st <- names(mp[[i]]); k <- which(st[-1] != st[-length(st)])
      data.frame(from = st[k], to = st[k + 1], viral_clade = viral_below[i], sim = s)
    }))
  }
  all_t <- do.call(rbind, rows)
  keys <- unique(all_t[, c("from", "to")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(j) {
    sub <- all_t[all_t$from == keys$from[j] & all_t$to == keys$to[j], ]
    n_sim <- tabulate(sub$sim, nbins = length(maps)); v_sim <- tabulate(sub$sim[sub$viral_clade], nbins = length(maps))
    data.frame(run = label, from = keys$from[j], to = keys$to[j], mean = round(mean(n_sim), 2),
               lo95 = unname(quantile(n_sim, 0.025)), hi95 = unname(quantile(n_sim, 0.975)),
               mean_within_viral_clades = round(mean(v_sim), 2),
               share_within_viral_clades = round(sum(v_sim) / max(1, sum(n_sim)), 3))
  }))
  out[order(-out$mean), ]
}

# stochastic maps under the fitted Q (no refit per batch), split over cores
Qfit <- unclass(as.Qmatrix(fits[[which.min(aic$AIC)]]))
Qfit <- Qfit[states, states]
simmap_par <- function(xx, n) {
  chunks <- split(seq_len(n), rep_len(seq_len(min(NCORES, n)), n))
  res <- mclapply(seq_along(chunks), function(i) {
    set.seed(20261126 + i)
    m <- make.simmap(tr, xx, Q = Qfit, nsim = length(chunks[[i]]), pi = "fitzjohn", message = FALSE)
    if (inherits(m, "multiSimmap")) unclass(m) else list(m)
  }, mc.cores = min(NCORES, n))
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop(as.character(res[[which(bad)[1]]]))
  do.call(c, res)
}
node_posterior <- function(maps) {
  st <- vapply(maps, function(m) getStates(m, "nodes"), character(tr$Nnode))
  p <- t(apply(st, 1, function(r) table(factor(r, levels = states)) / length(r)))
  rownames(p) <- as.character(nT + seq_len(tr$Nnode)); p
}

msg("make.simmap primary (%d maps, %d cores)", NSIM, NCORES)
maps <- simmap_par(pm, NSIM)
saveRDS(list(tree = tr, states = x, excluded = tp$tip[excl], Q = Qfit, maps = maps), file.path(OUT, paste0(fam, "_simmaps.rds")))
msg("summarising primary maps")
tr_primary <- summarise_maps(maps, "primary")
ace <- node_posterior(maps)
msg("node posteriors done")

# maximal all-viral clades (node is all-viral, its parent is not) that carry a fused tip
cand <- which(all_viral & seq_len(nN) != nT + 1)
maximal <- cand[!all_viral[parent_of[cand]]]
orig <- do.call(rbind, lapply(maximal, function(nd) {
  tips <- if (nd <= nT) nd else match(extract.clade(tr, nd)$tip.label, tr$tip.label)
  tst <- ifelse(qcx[tips], "QC_excluded", ifelse(excl[tips], "Partial_ORF_missing", as.character(x[tips]))); fused <- intersect(unique(tst), FUSED)
  if (!length(fused)) return(NULL)
  stem <- parent_of[nd]
  p_node <- function(n) if (n <= nT) setNames(as.numeric(states == as.character(x[n])), states) else ace[as.character(n), ]
  ps <- p_node(stem); pc <- p_node(nd)
  data.frame(clade_node = nd, n_viral_tips = length(tips),
             tip_states = paste(names(table(tst)), table(tst), sep = ":", collapse = ";"),
             stem_top_state = names(ps)[which.max(ps)], stem_P_SBL_only = if ("SBL_only" %in% names(ps)) round(ps[["SBL_only"]], 3) else NA,
             stem_P_fused_tipstate = round(sum(ps[fused]), 3),
             crown_top_state = names(pc)[which.max(pc)], crown_P_fused_tipstate = round(sum(pc[fused]), 3))
}))
if (is.null(orig)) orig <- data.frame()
write.table(orig, file.path(OUT, paste0(fam, "_viral_clade_origins.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)

tr_sens <- NULL
write.table(rbind(tr_primary, tr_sens), file.path(OUT, paste0(fam, "_transitions.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)

rep <- c(sprintf("--- %s: %d tips (%d viral); %d stochastic maps ---", fam, nT, sum(tp$domain == "Viral"), NSIM),
         paste(capture.output(print(table(tp$state, tp$domain))), collapse = "\n"),
         sprintf("Tips treated as missing data: %d (partial-ORF SBL_only %d, viral QC %d)", sum(excl), sum(excl & !qcx), sum(qcx)),
         sprintf("Model fit (AIC): %s; best = %s", paste(sprintf("%s %.1f", aic$model, aic$AIC), collapse = ", "), best),
         "Gains of fused states (primary run; mean [95%] total / mean within viral clades):")
for (s in intersect(FUSED, states)) {
  g <- tr_primary[tr_primary$to == s, ]; l <- tr_primary[tr_primary$from == s, ]
  rep <- c(rep, sprintf("  -> %-22s %6.1f [%g-%g], %5.1f within viral clades (share %.2f); losses %5.1f (%5.1f within viral clades)",
                        s, sum(g$mean), sum(g$lo95), sum(g$hi95), sum(g$mean_within_viral_clades),
                        sum(g$mean_within_viral_clades) / max(1e-9, sum(g$mean)), sum(l$mean), sum(l$mean_within_viral_clades)))
}
if (nrow(orig)) rep <- c(rep, "Maximal all-viral clades with fused tips (stem = bacterial-viral junction):",
                         paste0("  ", capture.output(print(orig[order(-orig$n_viral_tips), ], row.names = FALSE))))
rep <- c(rep, sprintf("Run time: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
writeLines(rep, file.path(OUT, paste0(fam, "_ASR_report.txt")))
cat(rep, sep = "\n")
