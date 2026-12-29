#!/usr/bin/env Rscript
# =============================================================================
# Are the 45 giant-virus groups 45 acquisitions, or fewer and then divergence?
#
# Script 62 reports that the giant-virus PF00144 copies fall into 45 maximal
# all-NCLDV clades, 30 of them single tips, against a permutation null of 83.
# That number is often read as "45 independent acquisitions", and it is not:
# 45 is what you get if every change on the tree is a transfer *into* the
# giant-virus pool and none is a transfer out of it. Allow transfers out and
# the same topology can be explained by far fewer acquisitions. So the honest
# output is a pair of bounds and the price of each, not one number.
#
# The character is the carrier of each gene copy - giant virus, phage, or
# bacterium - mapped on the gene tree. A change along an edge is a transfer
# between carrier classes. An acquisition is an edge whose parent is not a
# giant virus and whose child is. Two quantities follow from that, and both
# are computed exactly rather than estimated:
#
#   upper bound  the most acquisitions any most-parsimonious reconstruction
#                uses. This is the reading behind "45 independent transfers".
#   lower bound  the fewest acquisitions any most-parsimonious reconstruction
#                uses. Getting below the upper bound means paying in transfers
#                the other way, out of the giant-virus pool and into phage.
#
# Both come from one dynamic program over the rooted tree: for each node and
# each state, the minimum subtree cost, and - among the reconstructions that
# achieve it - the smallest and largest number of acquisition edges. Fitch
# alone cannot do this: it gives the cost, not the range of acquisition counts
# that share the cost.
#
# Then the price. Parsimony treats a transfer out of a giant virus and into a
# phage as costing exactly what the reverse costs, and biologically it does
# not: it requires the gene to cross between a eukaryotic virus and a
# bacteriophage, that is between hosts in different domains of life. So the
# script reports, for each acquisition count down from the upper bound, how
# many extra out-transfers buying it would require, and leaves the reader to
# decide what that is worth. A cost sweep is the defensible form of the answer
# because the answer genuinely depends on a ratio nobody has measured.
#
# Three robustness passes, because a bound on a tree is a bound on that tree:
#   - the support-collapsed tree (SH-aLRT < 80 or UFBoot < 95 collapsed to
#     polytomies), so no bound rests on a branch the primary tree does not
#     support;
#   - the 29 viral tips with no carrier call treated as ambiguous rather than
#     as non-giant-virus, which can only widen the bounds;
#   - bacterial tips dropped, leaving the viral-only subtree, to show the
#     bounds are not an artefact of the bacterial backbone's resolution.
#
# Inputs  : the ASR tree and tip states (script 10 / 11 era), the carrier
#           strata table, and the primary rooted tree for support labels.
# Outputs : results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/
#           NCLDV_PF00144_Acquisition_Bounds_2026.tsv
#           NCLDV_PF00144_Acquisition_CostSweep_2026.tsv
# Writes nothing any earlier script owns.
# =============================================================================

suppressPackageStartupMessages({ library(ape); library(data.table) })

root <- normalizePath(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."), winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
ECO <- file.path(root, "results/reanalysis_2026/06_structure_and_ecology")
REV <- file.path(root, "results/reanalysis_2026/09_revision_panels_2026")
OUT <- file.path(REV, "ncldv_pf00144")

strata <- fread(file.path(REV, "carrier_strata/Viral_Carrier_Strata_2026.tsv"))
ts <- fread(file.path(ECO, "asr_architecture/PF00144_tip_states.tsv"))
tr <- read.tree(file.path(ECO, "asr_architecture/PF00144_asr_tree.nwk"))
sup_tr <- read.tree(file.path(root, "results/reanalysis_2026/03_primary_trees/PF00144.primary.rooted.treefile"))

sub <- strata[main_text == TRUE & family == "PF00144"]
sub[, carrier_group := fifelse(viral_phylum == "Nucleocytoviricota", "NCLDV", "phage/other")]
dom <- setNames(ts$domain, ts$tip)
grp <- setNames(sub$carrier_group, sub$uid)
tip_grp <- ifelse(dom[tr$tip.label] == "Bacterial", "Bacterial", grp[tr$tip.label])
tip_grp[is.na(tip_grp)] <- "viral_other"
names(tip_grp) <- tr$tip.label

# ---------------------------------------------------------------------------
# acquisition_bounds()
#
# tree          a rooted phylo, binary or multifurcating
# state         named vector over tree$tip.label: 1 giant virus, 0 not, NA
#               ambiguous (costs nothing in either state)
# cost_out      cost of a transfer out of the giant-virus pool (1 -> 0);
#               a transfer in (0 -> 1) always costs 1
#
# returns the minimum total cost and, among the reconstructions that achieve
# it, the smallest and largest number of acquisition edges (0 -> 1).
# ---------------------------------------------------------------------------
# root_state    0 forces the root to be non-giant-virus, which is the only
#               biologically available option on a tree of 1,500 bacterial and
#               416 viral tips: the family is ancestrally bacterial. NA leaves
#               the root free and is kept as a sensitivity, where it produces
#               the degenerate story of a giant-virus root losing the gene 159
#               times over - cheap under parsimony, impossible in fact.
acquisition_bounds <- function(tree, state, cost_out = 1, root_state = 0L) {
  nt <- Ntip(tree); nn <- nt + Nnode(tree)
  kids <- split(tree$edge[, 2], factor(tree$edge[, 1], levels = seq_len(nn)))
  # post-order: children before parents
  order_pp <- rev(unique(c(tree$edge[, 1][order(nrow(tree$edge):1)])))
  visit <- integer(0); stack <- nt + 1L
  while (length(stack)) {
    v <- stack[length(stack)]; stack <- stack[-length(stack)]
    visit <- c(visit, v)
    k <- kids[[v]]
    if (length(k)) stack <- c(stack, k[k > nt])
  }
  visit <- rev(visit)                      # internal nodes, children first

  INF <- Inf
  f <- matrix(INF, nn, 2)                  # cost | node has state 0 or 1
  gmin <- matrix(0L, nn, 2); gmax <- matrix(0L, nn, 2)
  for (i in seq_len(nt)) {
    s <- state[[tree$tip.label[i]]]
    if (is.na(s)) { f[i, ] <- 0 } else { f[i, s + 1L] <- 0 }
  }
  # cost of parent state s -> child state t
  tcost <- function(s, t) if (s == t) 0 else if (s == 0L) 1 else cost_out

  for (v in visit) {
    for (s in 0:1) {
      tot <- 0; lo <- 0L; hi <- 0L; ok <- TRUE
      for (c in kids[[v]]) {
        cand <- c(f[c, 1] + tcost(s, 0L), f[c, 2] + tcost(s, 1L))
        m <- min(cand)
        if (!is.finite(m)) { ok <- FALSE; break }
        tot <- tot + m
        best <- which(cand == m) - 1L               # child states achieving it
        g <- vapply(best, function(t) gmin[c, t + 1L] +
                      as.integer(s == 0L && t == 1L), 0L)
        h <- vapply(best, function(t) gmax[c, t + 1L] +
                      as.integer(s == 0L && t == 1L), 0L)
        lo <- lo + min(g); hi <- hi + max(h)
      }
      if (ok) { f[v, s + 1L] <- tot; gmin[v, s + 1L] <- lo; gmax[v, s + 1L] <- hi }
    }
  }
  r <- nt + 1L
  allowed <- if (is.na(root_state)) 0:1 else as.integer(root_state)
  best_cost <- min(f[r, allowed + 1L])
  at <- allowed[f[r, allowed + 1L] == best_cost]
  # acquisitions are 0 -> 1 edges. A root already in state 1 implies one more
  # acquisition before the root, counted separately so the arithmetic below
  # stays exact: cost = edge_gains * 1 + out_transfers * cost_out.
  eg_lo <- min(vapply(at, function(s) gmin[r, s + 1L], 0L))
  eg_hi <- max(vapply(at, function(s) gmax[r, s + 1L], 0L))
  root1 <- as.integer(any(at == 1L))
  list(cost = best_cost, edge_gains_lower = eg_lo, edge_gains_upper = eg_hi,
       root_in_state_1 = root1,
       min_acq = eg_lo + root1, max_acq = eg_hi + root1,
       out_transfers_at_lower = round((best_cost - eg_lo) / cost_out))
}

collapse_unsupported <- function(tree, sup, alrt = 80, boot = 95) {
  # map support labels from the primary tree onto the same splits, then
  # collapse the edges the primary tree does not support
  num <- function(x) {
    if (is.na(x) || x == "") return(c(NA_real_, NA_real_))
    p <- suppressWarnings(as.numeric(strsplit(x, "/")[[1]]))
    if (length(p) < 2) return(c(NA_real_, NA_real_))
    p[1:2]
  }
  keep <- vapply(sup$node.label, function(x) { v <- num(x); isTRUE(v[1] >= alrt && v[2] >= boot) }, TRUE)
  t2 <- sup
  t2$edge.length[match(which(!keep) + Ntip(t2), t2$edge[, 2])] <- 0
  di2multi(t2, tol = 1e-9)
}

st_strict <- setNames(as.integer(tip_grp[tr$tip.label] == "NCLDV"), tr$tip.label)
st_amb <- st_strict
st_amb[tip_grp[names(st_amb)] == "viral_other"] <- NA_integer_

viral_tips <- names(tip_grp)[tip_grp != "Bacterial"]
tr_viral <- keep.tip(tr, viral_tips)
sup_col <- collapse_unsupported(tr, sup_tr)
st_col <- setNames(as.integer(tip_grp[sup_col$tip.label] == "NCLDV"), sup_col$tip.label)

st_viral <- setNames(as.integer(tip_grp[tr_viral$tip.label] == "NCLDV"), tr_viral$tip.label)
rows <- rbindlist(list(
  data.table(pass = "ASR tree, carrier call strict", tree = "ASR", n_tips = Ntip(tr),
             as.data.table(acquisition_bounds(tr, st_strict))),
  data.table(pass = "ASR tree, 29 unassigned viral tips ambiguous", tree = "ASR", n_tips = Ntip(tr),
             as.data.table(acquisition_bounds(tr, st_amb))),
  data.table(pass = "viral-only subtree (bacterial tips dropped)", tree = "ASR/viral",
             n_tips = Ntip(tr_viral), as.data.table(acquisition_bounds(tr_viral, st_viral))),
  data.table(pass = "support-collapsed tree (SH-aLRT >= 80 and UFBoot >= 95)",
             tree = "primary, collapsed", n_tips = Ntip(sup_col),
             as.data.table(acquisition_bounds(sup_col, st_col))),
  data.table(pass = "root left free (sensitivity; gives a giant-virus root)",
             tree = "ASR", n_tips = Ntip(tr),
             as.data.table(acquisition_bounds(tr, st_strict, root_state = NA_integer_)))
))
setnames(rows, c("cost", "min_acq", "max_acq"),
         c("parsimony_changes", "acquisitions_lower", "acquisitions_upper"))
fwrite(rows, file.path(OUT, "NCLDV_PF00144_Acquisition_Bounds_2026.tsv"), sep = "\t")
cat("\n=== acquisition bounds ===\n"); print(rows)

# --- the price of each cheaper story ---------------------------------------
# Raise the cost of a transfer out of the giant-virus pool and watch the
# acquisition count move. cost_out = 1 is plain parsimony; large cost_out is
# the story in which leaving a giant virus for a phage is effectively
# forbidden, which is the gains-only reading behind "45".
sweep <- rbindlist(lapply(c(0.01, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1, 1.5, 2, 3, 5, 10), function(co) {
  b <- acquisition_bounds(tr, st_strict, cost_out = co)
  data.table(cost_out = co, parsimony_cost = b$cost,
             acquisitions_lower = b$min_acq, acquisitions_upper = b$max_acq,
             out_transfers_at_lower = b$out_transfers_at_lower)
}))
fwrite(sweep, file.path(OUT, "NCLDV_PF00144_Acquisition_CostSweep_2026.tsv"), sep = "\t")
cat("\n=== cost sweep (cost of a transfer out of the giant-virus pool) ===\n"); print(sweep)
cat("\nwritten to", OUT, "\n")
