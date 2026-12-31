#!/usr/bin/env Rscript
# Branch lengths for tdg09, under an amino-acid model with the topology held fixed.
#
# The trees in 09_revision_panels_2026/ncldv_pf00144/sets carry branch lengths fitted by
# HyPhy under a codon model, in codon substitutions per site.  tdg09 computes amino-acid
# transition probabilities from those lengths directly (CladeModel.getProbabilityMatrix
# takes the branch length as given), so handing it codon lengths would stretch every
# branch by roughly the codon-to-amino-acid ratio and inflate the apparent divergence.
# Each contrast's pruned topology is therefore re-fitted here under WAG+G4 - WAG because
# that is the exchangeability matrix tdg09 itself uses - with optEdge only, so the
# topology, and with it the clade structure the group labels rest on, is untouched.
#
# Writes, per contrast directory:
#   tree_opt.nwk       the optimised tree, internal nodes unlabelled.  Script 75 labels
#                      them afterwards and writes tree_clade.nwk; doing it in that order
#                      keeps the labels off this step, where multi2di can add nodes and
#                      optim.pml need not preserve a node.label vector.
#   branch_lengths.tsv the before-and-after totals, so the rescaling is on the record
#
# Called by 75_tdg09_prepare_inputs_2026.py; needs ape and phangorn.

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])), "..", ".."))
out  <- file.path(root, "results/reanalysis_2026/09_revision_panels_2026/functional_divergence/tdg09")
contrasts <- read.delim(file.path(out, "tdg09_contrasts.tsv"), stringsAsFactors = FALSE)

rows <- list()
for (i in seq_len(nrow(contrasts))) {
  tag <- contrasts$contrast[i]
  key <- paste(contrasts$cohort[i], tag, sep = "/")
  d   <- file.path(root, contrasts$dir[i])
  cat(sprintf("[%s] ", key))

  tr  <- read.tree(file.path(d, "topology.nwk"))
  dat <- read.phyDat(file.path(d, "aln.faa"), format = "fasta", type = "AA")

  stopifnot(setequal(tr$tip.label, names(dat)))
  tr <- multi2di(tr, random = FALSE)                 # PAL wants a bifurcating tree
  tr$edge.length[is.na(tr$edge.length)] <- 1e-8
  tr$edge.length <- pmax(tr$edge.length, 1e-8)
  before <- sum(tr$edge.length)

  fit <- pml(tr, dat, model = "WAG", k = 4, inv = 0)
  fit <- optim.pml(fit, model = "WAG",
                   optEdge = TRUE, optNni = FALSE, optBf = FALSE, optQ = FALSE,
                   optGamma = TRUE, optInv = FALSE,
                   control = pml.control(trace = 0, epsilon = 1e-8, maxit = 100))
  tr2 <- fit$tree
  tr2$edge.length <- pmax(tr2$edge.length, 1e-8)
  after <- sum(tr2$edge.length)

  # tdg09 labels internal nodes itself when the tree carries none, by child unanimity.
  tr2$node.label <- NULL
  write.tree(tr2, file.path(d, "tree_opt.nwk"))

  rows[[key]] <- data.frame(
    cohort = contrasts$cohort[i], contrast = tag, n_tip = length(tr2$tip.label), n_internal = tr2$Nnode,
    tree_length_codon_model = before, tree_length_WAG_G4 = after,
    ratio = after / before, gamma_alpha = fit$shape, logLik = fit$logLik,
    stringsAsFactors = FALSE)
  cat(sprintf("%d tips, tree length %.2f -> %.2f (x%.3f), alpha %.3f, lnL %.1f\n",
              length(tr2$tip.label), before, after, after / before, fit$shape, fit$logLik))
}

write.table(do.call(rbind, rows), file.path(out, "branch_lengths.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("branch lengths written\n")
