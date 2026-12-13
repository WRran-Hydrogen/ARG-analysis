#!/usr/bin/env Rscript
# ==============================================================================
# Ancestral states of the PF00905 catalytic nucleophile (SXXK, HMM match states 44-47) on the primary tree:
# how many times, and how deep, did the viral pseudo-PBP lineages lose it?
#
# Usage : Rscript scripts/local_analysis/49_asr_pf00905_nucleophile_2026.R [nsim] [ncores]
# Input : 06_structure_and_ecology/pseudo_pbp_origin_2026/PF00905_nucleophile_tips.tsv (script 48),
#         03_primary_trees/PF00905.primary.rooted.treefile (MAD root; the tree of the architecture ASR)
#
# Method follows scripts/local_analysis/41_asr_structure_traits_PF00144_2026.R and scripts/hpc/06_asr/
# 01_asr_architecture.R: Mk models by maximum likelihood (phytools::fitMk, root prior "fitzjohn"), ER vs ARD
# compared by AIC, stochastic character maps (make.simmap) under the fitted Q of the best model, node
# posteriors = state frequencies over maps. Missing data (tip likelihood 1/k, no change counted on the terminal
# branch): tips whose motif window is unscoreable because the domain slice is truncated there, and viral tips
# that fail the viral-evidence QC. A change is "within a viral clade" when every tip below its branch is viral.
# For each viral tip the state of the stem node of its maximal all-viral clade (the bacterial-viral junction) is
# compared with the tip state: inherited (posterior of the tip state at the stem >= 0.8), changed_after_junction
# (<= 0.2), ambiguous otherwise.
#
# IMPORTANT, and why script 50 exists: none of the 105 bacterial nr85 representatives that have themselves lost
# the nucleophile is among this tree's 1,500 bacterial tips. On this tree a bacterial loss therefore cannot be
# reconstructed, and the junction test can only ever say "changed after the junction". What this script does
# answer is how many independent viral losses there are and how deep they sit. The before-or-after question is
# settled on the donor tree, which contains all 105.
#
# Outputs (pseudo_pbp_origin_2026/): nucleophile_model_fit.tsv, nucleophile_transitions.tsv,
#   nucleophile_node_states.tsv, nucleophile_viral_clades.tsv, nucleophile_viral_tip_origin.tsv,
#   PF00905_Nucleophile_ASR_report.txt
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools); library(phangorn); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
NSIM <- if (length(a) >= 1) as.integer(a[1]) else 200
NCORES <- if (length(a) >= 2) as.integer(a[2]) else max(1L, detectCores() - 1L)
SEED <- 20261207
set.seed(SEED)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "..", ".."))
R <- file.path(root, "results", "reanalysis_2026")
OUT <- file.path(R, "06_structure_and_ecology", "pseudo_pbp_origin_2026")
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
rep_lines <- character()
say <- function(...) { s <- sprintf(...); rep_lines <<- c(rep_lines, s); cat(s, sep = "\n") }

tp <- read.delim(file.path(OUT, "PF00905_nucleophile_tips.tsv"), stringsAsFactors = FALSE,
                 na.strings = c("", "NA"))
tr <- read.tree(file.path(R, "03_primary_trees", "PF00905.primary.rooted.treefile"))
tr <- multi2di(tr, random = FALSE)
tr$edge.length[tr$edge.length <= 0] <- 1e-6
tr$node.label <- NULL
tr <- reorder(tr, "cladewise")
stopifnot(setequal(tr$tip.label, tp$tip))
tp <- tp[match(tr$tip.label, tp$tip), ]
nT <- Ntip(tr); nN <- nT + tr$Nnode
viral <- tp$domain == "Viral"

# --- all-viral clades, and the stem (bacterial-viral junction) of each viral tip's maximal one ---
all_viral <- rep(TRUE, nN); all_viral[seq_len(nT)] <- viral
po <- reorder(tr, "postorder")$edge
for (i in seq_len(nrow(po))) all_viral[po[i, 1]] <- all_viral[po[i, 1]] && all_viral[po[i, 2]]
viral_below <- all_viral[tr$edge[, 2]]
parent_of <- integer(nN); parent_of[tr$edge[, 2]] <- tr$edge[, 1]
top_of <- integer(nT)
for (i in which(viral)) { n <- i; while (all_viral[parent_of[n]] && parent_of[n] != nT + 1) n <- parent_of[n]; top_of[i] <- n }

say("PF00905 catalytic nucleophile (SXXK, HMM match states 44-47) on PF00905.primary.rooted.treefile")
say("tips %d (%d bacterial, %d viral); nodes %d; simmap %d maps, seed %d",
    nT, sum(!viral), sum(viral), tr$Nnode, NSIM, SEED)
st <- tp$asr_state
say("")
say("tip states (NA = unscoreable motif window or viral-evidence QC failure)")
tab <- table(tp$domain, ifelse(is.na(st), "NA", st))
say(paste(capture.output(print(tab)), collapse = "\n"))
say("")
say("SAMPLING LIMIT: %d bacterial tips carry no_SxxK. The %d bacterial nr85 representatives that do",
    sum(!viral & st == "no_SxxK", na.rm = TRUE), 105L)
say("are absent from this tree, so a bacterial loss cannot be reconstructed here; see the donor tree.")

states <- sort(unique(na.omit(st)))
k <- length(states)
pm <- matrix(0, nT, k, dimnames = list(tr$tip.label, states))
for (i in seq_len(nT)) pm[i, ] <- if (is.na(st[i])) rep(1 / k, k) else as.integer(states == st[i])

msg("fitting Mk models")
fits <- list(ER = fitMk(tr, pm, model = "ER", pi = "fitzjohn"),
             ARD = fitMk(tr, pm, model = "ARD", pi = "fitzjohn"))
fit_tab <- data.frame(model = names(fits),
                      logLik = sapply(fits, logLik),
                      npar = sapply(fits, function(f) length(f$rates)),
                      AIC = sapply(fits, AIC), row.names = NULL)
fit_tab$dAIC <- round(fit_tab$AIC - min(fit_tab$AIC), 3)
best <- names(fits)[which.min(fit_tab$AIC)]
write.table(fit_tab, file.path(OUT, "nucleophile_model_fit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("")
say("Mk model fit (root prior fitzjohn)")
say(paste(capture.output(print(fit_tab, row.names = FALSE)), collapse = "\n"))
Q <- as.Qmatrix(fits[[best]])
say("best model: %s", best)
say("Q (per unit branch length):")
say(paste(capture.output(print(round(unclass(Q), 5))), collapse = "\n"))

msg("%d stochastic character maps on %d cores", NSIM, NCORES)
chunks <- split(seq_len(NSIM), cut(seq_len(NSIM), NCORES, labels = FALSE))
maps <- unlist(mclapply(seq_along(chunks), function(i) {
  set.seed(SEED + i)
  m <- make.simmap(tr, pm, Q = Q, nsim = length(chunks[[i]]), pi = "fitzjohn", message = FALSE)
  if (inherits(m, "simmap")) list(m) else unclass(m)
}, mc.cores = NCORES), recursive = FALSE)
class(maps) <- c("multiSimmap", "multiPhylo")
msg("maps done: %d", length(maps))

# --- node posteriors ---
nodes <- seq(nT + 1, nN)
post <- matrix(0, length(nodes), k, dimnames = list(nodes, states))
for (m in maps) {
  nd <- getStates(m, "nodes")
  for (j in seq_along(nodes)) post[j, nd[[as.character(nodes[j])]] ] <- post[j, nd[[as.character(nodes[j])]] ] + 1
}
post <- post / length(maps)
nd_df <- data.frame(node = nodes, all_viral_below = all_viral[nodes],
                    clade_size = sapply(nodes, function(n) length(unlist(Descendants(tr, n, "tips")))),
                    round(post, 4), check.names = FALSE)
write.table(nd_df, file.path(OUT, "nucleophile_node_states.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- transitions, counted over the maps and placed on branches ---
tr_edge <- tr$edge
cnt <- matrix(0, nrow(tr_edge), 2, dimnames = list(NULL, c("to_no_SxxK", "to_SxxK")))
for (m in maps) {
  for (e in seq_along(m$maps)) {
    s <- names(m$maps[[e]])
    if (length(s) > 1) for (z in 2:length(s)) if (s[z] != s[z - 1])
      cnt[e, if (s[z] == "no_SxxK") 1L else 2L] <- cnt[e, if (s[z] == "no_SxxK") 1L else 2L] + 1
  }
}
cnt <- cnt / length(maps)
child <- tr_edge[, 2]
tx <- data.frame(parent = tr_edge[, 1], child = child,
                 child_is_tip = child <= nT,
                 child_label = ifelse(child <= nT, tr$tip.label[pmin(child, nT)], NA),
                 all_viral_below = viral_below,
                 clade_size = sapply(child, function(n) if (n <= nT) 1L else length(unlist(Descendants(tr, n, "tips")))),
                 branch_length = tr$edge.length,
                 exp_to_no_SxxK = round(cnt[, 1], 4), exp_to_SxxK = round(cnt[, 2], 4))
tx <- tx[order(-tx$exp_to_no_SxxK), ]
write.table(tx, file.path(OUT, "nucleophile_transitions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

say("")
say("expected number of changes over the maps")
say("  SxxK -> no_SxxK : %.2f   (%.2f on branches with only viral tips below, %.2f elsewhere)",
    sum(cnt[, 1]), sum(cnt[viral_below, 1]), sum(cnt[!viral_below, 1]))
say("  no_SxxK -> SxxK : %.2f   (%.2f viral-only, %.2f elsewhere)",
    sum(cnt[, 2]), sum(cnt[viral_below, 2]), sum(cnt[!viral_below, 2]))
say("")
say("where the losses sit (branches with expected loss >= 0.5)")
big <- tx[tx$exp_to_no_SxxK >= 0.5, ]
say("  %d such branches; %d lead to a single tip, %d to a clade (sizes %s)",
    nrow(big), sum(big$child_is_tip), sum(!big$child_is_tip),
    if (any(!big$child_is_tip)) paste(sort(big$clade_size[!big$child_is_tip], decreasing = TRUE), collapse = ", ") else "-")
say("  all of them have only viral tips below: %s", all(big$all_viral_below))
say("  total expected loss on those branches: %.2f of %.2f", sum(big$exp_to_no_SxxK), sum(cnt[, 1]))

# --- per viral clade, and the junction test ---
say("")
say("maximal all-viral clades that contain a no_SxxK tip")
vc <- unique(top_of[viral])
rows <- list()
for (n in vc) {
  ti <- if (n <= nT) n else match(extract.clade(tr, n)$tip.label, tr$tip.label)
  s <- st[ti]
  if (!any(s == "no_SxxK", na.rm = TRUE)) next
  stem <- parent_of[n]
  p <- if (stem >= nT + 1) post[as.character(stem), ] else setNames(rep(NA, k), states)
  rows[[length(rows) + 1]] <- data.frame(
    clade_node = n, clade_size = length(ti),
    n_no_SxxK = sum(s == "no_SxxK", na.rm = TRUE), n_SxxK = sum(s == "SxxK", na.rm = TRUE),
    n_NA = sum(is.na(s)), stem_node = stem,
    stem_post_SxxK = round(p[["SxxK"]], 4), stem_post_no_SxxK = round(p[["no_SxxK"]], 4),
    crown_post_no_SxxK = if (n > nT) round(post[as.character(n), "no_SxxK"], 4) else NA,
    phyla = paste(sort(unique(na.omit(tp$viral_phylum[ti]))), collapse = ","),
    clusters = paste(sort(unique(na.omit(tp$mmseqs85_cluster_id[ti]))), collapse = ","))
  }
vcd <- do.call(rbind, rows)
write.table(vcd, file.path(OUT, "nucleophile_viral_clades.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say(paste(capture.output(print(vcd, row.names = FALSE)), collapse = "\n"))

to <- data.frame(tip = tr$tip.label[which(viral)], state = st[which(viral)],
                 clade_node = top_of[which(viral)], stem_node = parent_of[top_of[which(viral)]])
to$stem_post_own_state <- mapply(function(s, n) if (is.na(s) || n < nT + 1) NA_real_ else post[as.character(n), s],
                                 to$state, to$stem_node)
to$origin <- ifelse(is.na(to$stem_post_own_state), "undetermined",
             ifelse(to$stem_post_own_state >= 0.8, "inherited",
             ifelse(to$stem_post_own_state <= 0.2, "changed_after_junction", "ambiguous")))
write.table(to, file.path(OUT, "nucleophile_viral_tip_origin.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("")
say("viral tips: state at the bacterial-viral junction vs the tip's own state")
say(paste(capture.output(print(table(to$state, to$origin))), collapse = "\n"))

writeLines(rep_lines, file.path(OUT, "PF00905_Nucleophile_ASR_report.txt"))
msg("wrote %s", file.path(OUT, "PF00905_Nucleophile_ASR_report.txt"))
