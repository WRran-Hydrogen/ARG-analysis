#!/usr/bin/env Rscript
# ==============================================================================
# Structure-linked traits on the PF00144 primary tree: ancestral states of the catalytic-motif forms and the
# phylogenetic signal of the Foldseek structure class and of the predicted localisation.
#
# Usage : Rscript scripts/local_analysis/41_asr_structure_traits_PF00144_2026.R [nsim] [ncores]
# Input : 06_structure_and_ecology/structure_trait_asr_2026/PF00144_structure_trait_tips.tsv (script 40),
#         03_primary_trees/PF00144.primary.rooted.treefile (MAD root, the tree of the architecture ASR)
#
# Part 1, ASR of motif2_state and motif3_state (known for bacterial and viral tips alike). Same method as
#   scripts/hpc/06_asr/01_asr_architecture.R: Mk models by maximum likelihood (phytools::fitMk, root prior
#   "fitzjohn"), ER / SYM / ARD compared by AIC, stochastic character maps (make.simmap) under the fitted Q of the
#   best model, node posteriors = state frequencies over maps. Missing data (tip likelihood 1/k, no change counted
#   on the terminal branch): tips with a gap in the motif columns and viral tips that fail the viral-evidence QC.
#   A change is "within a viral clade" when every tip below its branch is viral. For each viral tip the state of
#   the stem node of its maximal all-viral clade (the bacterial-viral junction) is compared with the tip state:
#   inherited (posterior of the tip state at the stem >= 0.8), changed_after_junction (<= 0.2), ambiguous otherwise.
# Part 2, phylogenetic signal of traits known for viral tips only (Foldseek best6_class, localisation) and, on the
#   same tips, of motif2_state: Fitch parsimony steps on the tree pruned to the tips with the trait against
#   tip-label permutations (one-sided, fewer steps than expected).
# Outputs (structure_trait_asr_2026/): <trait>_model_fit.tsv, <trait>_transitions.tsv, <trait>_node_states.tsv,
#   <trait>_viral_clades.tsv, <trait>_viral_tip_origin.tsv, Phylogenetic_Signal_2026.tsv,
#   PF00144_Structure_Trait_ASR_report.txt
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools); library(phangorn); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
NSIM <- if (length(a) >= 1) as.integer(a[1]) else 200
NCORES <- if (length(a) >= 2) as.integer(a[2]) else max(1L, detectCores() - 1L)
NPERM <- 9999
SEED <- 20261206
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "..", ".."))
R <- file.path(root, "results", "reanalysis_2026")
OUT <- file.path(R, "06_structure_and_ecology", "structure_trait_asr_2026")
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
rep_lines <- character()
say <- function(...) { s <- sprintf(...); rep_lines <<- c(rep_lines, s); cat(s, sep = "\n") }

tp <- read.delim(file.path(OUT, "PF00144_structure_trait_tips.tsv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
tr <- read.tree(file.path(R, "03_primary_trees", "PF00144.primary.rooted.treefile"))
tr <- multi2di(tr, random = FALSE)
tr$edge.length[tr$edge.length <= 0] <- 1e-6
tr$node.label <- NULL
tr <- reorder(tr, "cladewise")
stopifnot(setequal(tr$tip.label, tp$tip))
tp <- tp[match(tr$tip.label, tp$tip), ]
nT <- Ntip(tr); nN <- nT + tr$Nnode
viral <- tp$domain == "Viral"
qcx <- tp$qc_exclude %in% c(TRUE, "True", "TRUE")

all_viral <- rep(TRUE, nN); all_viral[seq_len(nT)] <- viral
po <- reorder(tr, "postorder")$edge
for (i in seq_len(nrow(po))) all_viral[po[i, 1]] <- all_viral[po[i, 1]] && all_viral[po[i, 2]]
viral_below <- all_viral[tr$edge[, 2]]
parent_of <- integer(nN); parent_of[tr$edge[, 2]] <- tr$edge[, 1]
# maximal all-viral clade of every viral tip, and its stem (first ancestor with a bacterial descendant)
top_of <- integer(nT)
for (i in which(viral)) { n <- i; while (all_viral[parent_of[n]] && parent_of[n] != nT + 1) n <- parent_of[n]; top_of[i] <- n }
desc_tips <- function(nd) if (nd <= nT) nd else match(extract.clade(tr, nd)$tip.label, tr$tip.label)

say("PF00144 structure-linked traits on %s", "PF00144.primary.rooted.treefile")
say("Tips %d (viral %d, of which viral-evidence QC failures %d); maximal all-viral clades %d (singletons %d)",
    nT, sum(viral), sum(qcx), length(unique(top_of[viral])), sum(unique(top_of[viral]) <= nT))

# ------------------------------------------------------------------------------ Part 1
asr_trait <- function(trait, models = c("ER", "SYM", "ARD")) {
  raw <- tp[[trait]]
  miss <- is.na(raw) | qcx
  states <- sort(unique(raw[!miss]))
  x <- factor(raw, levels = states)
  pm <- to.matrix(setNames(x, tp$tip), states)
  pm[miss, ] <- 1 / length(states)
  excl_edge <- which(tr$edge[, 2] %in% which(miss))
  msg("%s: %d states, %d tips missing", trait, length(states), sum(miss))
  fits <- mclapply(models, function(m) fitMk(tr, pm, model = m, pi = "fitzjohn"), mc.cores = min(NCORES, length(models)))
  aic <- data.frame(trait = trait, model = models, logLik = sapply(fits, function(f) as.numeric(logLik(f))),
                    k = sapply(fits, function(f) attr(logLik(f), "df")))
  aic$AIC <- -2 * aic$logLik + 2 * aic$k
  best <- which.min(aic$AIC)
  write.table(aic, file.path(OUT, paste0(trait, "_model_fit.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
  Q <- unclass(as.Qmatrix(fits[[best]]))[states, states]
  msg("%s: best model %s; simmap %d maps on %d cores", trait, models[best], NSIM, NCORES)
  chunks <- split(seq_len(NSIM), rep_len(seq_len(min(NCORES, NSIM)), NSIM))
  res <- mclapply(seq_along(chunks), function(i) {
    set.seed(SEED + i)
    m <- make.simmap(tr, pm, Q = Q, nsim = length(chunks[[i]]), pi = "fitzjohn", message = FALSE)
    if (inherits(m, "multiSimmap")) unclass(m) else list(m)
  }, mc.cores = min(NCORES, NSIM))
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop(as.character(res[[which(bad)[1]]]))
  maps <- do.call(c, res)

  rows <- lapply(seq_along(maps), function(s) {
    mp <- maps[[s]]$maps
    idx <- setdiff(which(lengths(mp) > 1), excl_edge)
    if (!length(idx)) return(NULL)
    do.call(rbind, lapply(idx, function(i) {
      st <- names(mp[[i]]); k <- which(st[-1] != st[-length(st)])
      data.frame(from = st[k], to = st[k + 1], viral_clade = viral_below[i], sim = s)
    }))
  })
  all_t <- do.call(rbind, rows)
  keys <- unique(all_t[, c("from", "to")])
  trans <- do.call(rbind, lapply(seq_len(nrow(keys)), function(j) {
    sub <- all_t[all_t$from == keys$from[j] & all_t$to == keys$to[j], ]
    n_sim <- tabulate(sub$sim, nbins = length(maps)); v_sim <- tabulate(sub$sim[sub$viral_clade], nbins = length(maps))
    data.frame(trait = trait, from = keys$from[j], to = keys$to[j], mean = round(mean(n_sim), 2),
               lo95 = unname(quantile(n_sim, 0.025)), hi95 = unname(quantile(n_sim, 0.975)),
               mean_within_viral_clades = round(mean(v_sim), 2),
               lo95_viral = unname(quantile(v_sim, 0.025)), hi95_viral = unname(quantile(v_sim, 0.975)),
               share_within_viral_clades = round(sum(v_sim) / max(1, sum(n_sim)), 3))
  }))
  trans <- trans[order(-trans$mean), ]
  write.table(trans, file.path(OUT, paste0(trait, "_transitions.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)

  st <- vapply(maps, function(m) getStates(m, "nodes"), character(tr$Nnode))
  post <- t(apply(st, 1, function(r) table(factor(r, levels = states)) / length(r)))
  rownames(post) <- as.character(nT + seq_len(tr$Nnode))
  write.table(data.frame(node = rownames(post), all_viral = all_viral[nT + seq_len(tr$Nnode)], round(post, 4), check.names = FALSE),
              file.path(OUT, paste0(trait, "_node_states.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
  p_node <- function(n) if (n <= nT) pm[n, ] else post[as.character(n), ]

  tops <- sort(unique(top_of[viral]))
  clades <- do.call(rbind, lapply(tops, function(nd) {
    tips <- desc_tips(nd)
    tst <- ifelse(miss[tips], "missing", as.character(x[tips]))
    ps <- p_node(parent_of[nd]); pc <- p_node(nd)
    data.frame(trait = trait, clade_node = nd, stem_node = parent_of[nd], n_viral_tips = length(tips),
               tip_states = paste(names(table(tst)), table(tst), sep = ":", collapse = ";"),
               stem_top_state = names(ps)[which.max(ps)], stem_P_top = round(max(ps), 3),
               crown_top_state = names(pc)[which.max(pc)], crown_P_top = round(max(pc), 3),
               t(setNames(round(ps, 3), paste0("stem_P_", states))), check.names = FALSE)
  }))
  write.table(clades[order(-clades$n_viral_tips), ], file.path(OUT, paste0(trait, "_viral_clades.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)

  vt <- which(viral & !miss)
  origin <- do.call(rbind, lapply(vt, function(i) {
    p <- p_node(parent_of[top_of[i]])[[as.character(x[i])]]
    data.frame(tip = tp$tip[i], trait = trait, tip_state = as.character(x[i]), clade_node = top_of[i],
               clade_n_viral_tips = length(desc_tips(top_of[i])), stem_P_tip_state = round(p, 3),
               origin = if (p >= 0.8) "inherited" else if (p <= 0.2) "changed_after_junction" else "ambiguous",
               struct_best6_class = tp$struct_best6_class[i], localisation = tp$localisation[i],
               viral_phylum = tp$viral_phylum[i], host_group = tp$host_group[i])
  }))
  write.table(origin, file.path(OUT, paste0(trait, "_viral_tip_origin.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)

  say("")
  say("=== ASR of %s ===", trait)
  say("%s", paste(capture.output(print(table(state = ifelse(miss, "missing", as.character(x)), domain = tp$domain))), collapse = "\n"))
  say("Model fit (AIC): %s; best = %s", paste(sprintf("%s %.1f", aic$model, aic$AIC), collapse = ", "), models[best])
  say("State changes over %d maps (mean [95%%]; within all-viral clades mean [95%%], share):", NSIM)
  for (j in seq_len(nrow(trans))) say("  %-8s -> %-8s %7.1f [%g-%g];  viral %6.1f [%g-%g], share %.3f", trans$from[j], trans$to[j],
                                      trans$mean[j], trans$lo95[j], trans$hi95[j], trans$mean_within_viral_clades[j],
                                      trans$lo95_viral[j], trans$hi95_viral[j], trans$share_within_viral_clades[j])
  tot <- tabulate(all_t$sim, nbins = length(maps)); totv <- tabulate(all_t$sim[all_t$viral_clade], nbins = length(maps))
  vlen <- sum(tr$edge.length[viral_below & !(seq_len(nrow(tr$edge)) %in% excl_edge)]); alen <- sum(tr$edge.length[-excl_edge])
  say("  all changes %.1f [%g-%g]; within viral clades %.1f [%g-%g]; viral share of changes %.3f, of counted tree length %.3f",
      mean(tot), quantile(tot, 0.025), quantile(tot, 0.975), mean(totv), quantile(totv, 0.025), quantile(totv, 0.975),
      sum(totv) / sum(tot), vlen / alen)
  say("Viral tips against the stem of their maximal all-viral clade (bacterial-viral junction):")
  say("%s", paste(capture.output(print(addmargins(table(tip_state = origin$tip_state, origin = origin$origin)))), collapse = "\n"))
  big <- clades[clades$n_viral_tips >= 5, ]
  if (nrow(big)) {
    say("All-viral clades with >= 5 tips:")
    say("%s", paste(capture.output(print(big[order(-big$n_viral_tips), c("clade_node", "n_viral_tips", "tip_states", "stem_top_state", "stem_P_top", "crown_top_state", "crown_P_top")], row.names = FALSE)), collapse = "\n"))
  }
  sc <- origin[!is.na(origin$struct_best6_class), ]
  if (nrow(sc)) {
    say("Viral tips with a Foldseek class: tip state x origin x best6_class")
    say("%s", paste(capture.output(print(ftable(table(tip_state = sc$tip_state, origin = sc$origin, best6 = sc$struct_best6_class)))), collapse = "\n"))
  }
  invisible(list(origin = origin, trans = trans))
}

res <- lapply(c("motif2_state", "motif3_state"), asr_trait)

# ------------------------------------------------------------------------------ Part 2
fitch_signal <- function(values, label) {
  keep <- which(!is.na(values) & !qcx)
  sub <- keep.tip(tr, tr$tip.label[keep])
  v <- setNames(values[keep], tp$tip[keep])[sub$tip.label]
  lev <- sort(unique(v))
  mk <- function(vals) phyDat(matrix(vals, ncol = 1, dimnames = list(sub$tip.label, NULL)), type = "USER", levels = lev)
  obs <- parsimony(sub, mk(v), method = "fitch")
  set.seed(SEED)
  null <- unlist(mclapply(split(seq_len(NPERM), rep_len(seq_len(NCORES), NPERM)), function(ix) {
    vapply(ix, function(i) parsimony(sub, mk(sample(v)), method = "fitch"), numeric(1))
  }, mc.cores = NCORES, mc.set.seed = TRUE))
  # maximum steps on any tree = n - (count of the commonest state); minimum = k - 1
  smax <- length(v) - max(table(v)); smin <- length(lev) - 1
  data.frame(trait = label, n_tips = length(v), n_states = length(lev),
             state_counts = paste(names(table(v)), table(v), sep = ":", collapse = ";"),
             fitch_steps = obs, null_mean = round(mean(null), 1), null_lo95 = unname(quantile(null, 0.025)),
             null_hi95 = unname(quantile(null, 0.975)), min_steps = smin, max_steps = smax,
             retention_index = round((smax - obs) / (smax - smin), 3),
             p_fewer_steps = (sum(null <= obs) + 1) / (NPERM + 1))
}
has_struct <- !is.na(tp$struct_best6_class)
loc <- ifelse(tp$localisation == "Unresolved", NA, tp$localisation)
est_vs_rest <- ifelse(has_struct, ifelse(tp$struct_best6_class == "Esterase_VIII", "Esterase_VIII", "not_Esterase_VIII"), NA)
msg("phylogenetic signal (%d permutations)", NPERM)
sig <- rbind(
  fitch_signal(tp$struct_best6_class, "struct_best6_class (viral tips with a model)"),
  fitch_signal(est_vs_rest, "Esterase_VIII vs other class (viral tips with a model)"),
  fitch_signal(ifelse(has_struct, tp$motif2_state, NA), "motif2_state (same tips as the structure class)"),
  fitch_signal(ifelse(viral, loc, NA), "localisation (viral tips, Unresolved dropped)"),
  fitch_signal(ifelse(viral, tp$motif2_state, NA), "motif2_state (all viral tips)"))
write.table(sig, file.path(OUT, "Phylogenetic_Signal_2026.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
say("")
say("=== Phylogenetic signal on the pruned primary tree (Fitch steps vs %d tip-label permutations) ===", NPERM)
say("%s", paste(capture.output(print(sig[, c("trait", "n_tips", "n_states", "fitch_steps", "null_mean", "null_lo95", "null_hi95", "retention_index", "p_fewer_steps")], row.names = FALSE)), collapse = "\n"))

# motif 2 against the structure class on the tips that have both (not phylogenetically independent)
b <- tp[has_struct & !qcx & tp$motif2_state %in% c("YxN", "Yx_nonN"), ]
ft <- fisher.test(table(b$motif2_state == "Yx_nonN", b$struct_best6_class == "Esterase_VIII"))
say("")
say("Yx_nonN vs Esterase_VIII best class on %d viral tips: odds ratio %.2f (95%% CI %.2f-%.2f), Fisher p = %.2e (tips are not independent)",
    nrow(b), ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value)
writeLines(rep_lines, file.path(OUT, "PF00144_Structure_Trait_ASR_report.txt"))
