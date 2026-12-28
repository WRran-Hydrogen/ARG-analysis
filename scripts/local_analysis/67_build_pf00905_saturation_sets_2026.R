#!/usr/bin/env Rscript
# =============================================================================
# A saturation tier for PF00905 that prunes the contrast instead of the anchor.
#
# Why this exists. The shallow tier script 59 builds for this set is degenerate:
# it keeps the SAME 9 integrated, 29 free and 9 mixed viral branches as the full
# set and differs only in having the bacterial outgroup cut from 28 tips to 2.
# RELAX fits the untagged branches as a third, anchoring class, so removing that
# class is what makes the fit collapse -- the integrated-versus-free contrast is
# numerically unchanged. That tier therefore tests nothing, and its failure says
# nothing about the full-set result in either direction.
#
# The cause is the rule, not the data. Script 59 scores a candidate clade by the
# median pairwise distance over ALL of its tips, so the cheapest way to lower
# that median is to drop distant bacterial tips -- which is exactly the anchor
# the fit needs. This script scores candidates over the VIRAL tips only and
# keeps every bacterial tip, so pruning reduces the divergence of the contrast
# rather than dismantling the model.
#
# Two tiers, because the trade-off has no single right answer:
#
#   _sat_tight   the least divergent viral clade holding >= 4 of each stratum.
#                9 viral tips, median pairwise distance 1.28 against 2.02 for
#                the full viral set -- a 37% reduction, but only 4 + 4 branches
#                in the contrast.
#   _sat_broad   the least divergent viral clade holding >= 6 integrated and
#                >= 10 free. 24 viral tips, median 1.74 -- a 14% reduction that
#                keeps 6 + 11 branches.
#
# One trades power for depth, the other the reverse. If both agree with the full
# set, saturation is answered. If a tier degenerates, that is reported as
# degeneracy and used neither for nor against the full-set K: the diagnostic for
# that is whether the anchoring class survived, which here it does by
# construction.
#
# Topology and branch lengths are inherited by pruning the existing tree, and
# the alignment by subsetting the existing codon file, so nothing is re-aligned
# or re-inferred and the tiers are directly comparable to the full set.
#
# Writes a new directory. Touches no file script 59 or 60 owns.
#
# Usage:  Rscript scripts/local_analysis/67_build_pf00905_saturation_sets_2026.R
# =============================================================================
suppressMessages({
  library(ape)
  library(data.table)
})

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."), winslash = "/")
PANELS <- file.path(root, "results", "reanalysis_2026", "09_revision_panels_2026")
SRC    <- file.path(PANELS, "carrier_strata", "sets", "PF00905_CompletePBP_Carrier")
OUT    <- file.path(PANELS, "carrier_saturation", "sets")

# the two tiers: minimum branches of each stratum a candidate clade must hold
TIERS <- list(
  list(id = "PF00905_CompletePBP_Carrier_sat_tight", min_int = 4L, min_free = 4L,
       note = "least divergent viral clade with >= 4 of each stratum; full bacterial outgroup kept"),
  list(id = "PF00905_CompletePBP_Carrier_sat_broad", min_int = 6L, min_free = 10L,
       note = "least divergent viral clade with >= 6 integrated and >= 10 free; full bacterial outgroup kept")
)
VIRAL_POOLS <- c("Integrated", "Free", "MixedCarrier")

read_tagged_tree <- function(path) {
  tr <- read.tree(path)
  tags <- sub("^[^{]*\\{", "", sub("\\}$", "", tr$tip.label))
  tr$tip.label <- sub("\\{.*$", "", tr$tip.label)
  list(tree = tr, pool = setNames(tags, tr$tip.label))
}

# A branch's tag depends on the tips below it, so pruning invalidates every
# internal tag the source tree carries: a node that was MixedCarrier because one
# Free tip sat under it becomes Integrated once that tip is pruned away. Tags are
# therefore recomputed from scratch here, by the rule script 59 uses in
# `tag_branches` -- all-bacterial below is Bacterial, any mix of domains is
# untagged, and an all-viral branch takes the carrier state its tips share, or
# MixedCarrier when they do not share one. Every viral tip of the source set is
# already in the architecture Test class, so the ancestral-state term in script
# 59's version is 1 throughout and drops out here.
CARRIER_OF_TIP <- c(Integrated = "Integrated_lineage", Free = "Free_lineage",
                    MixedCarrier = "Mixed_lineage")

tag_pruned_branches <- function(pt, tip_pool) {
  n <- Ntip(pt)
  carrier <- CARRIER_OF_TIP[tip_pool[pt$tip.label]]
  names(carrier) <- pt$tip.label
  child <- pt$edge[, 2]
  tags <- vapply(child, function(c) {
    tp <- if (c <= n) pt$tip.label[c] else extract.clade(pt, c)$tip.label
    pl <- tip_pool[tp]
    if (all(pl == "Bacterial")) return("Bacterial")
    if (any(pl == "Bacterial")) return("")
    cs <- unique(carrier[tp]); cs <- cs[!is.na(cs)]
    if (length(cs) == 1 && cs == "Integrated_lineage") return("Integrated")
    if (length(cs) == 1 && cs == "Free_lineage") return("Free")
    "MixedCarrier"
  }, "")
  data.table(edge = seq_along(child), child = child, is_tip = child <= n, group = tags)
}

median_pairwise <- function(D, tips) {
  if (length(tips) < 2) return(NA_real_)
  sub <- D[tips, tips, drop = FALSE]
  median(sub[upper.tri(sub)])
}

# --- pick the viral clade -----------------------------------------------------
src <- read_tagged_tree(file.path(SRC, "tree.nwk"))
tr <- src$tree
pool <- src$pool
D <- cophenetic.phylo(tr)
viral_all <- names(pool)[pool %in% VIRAL_POOLS]
bact_all  <- names(pool)[pool == "Bacterial"]
base_med <- median_pairwise(D, viral_all)

cat(sprintf("source set: %d tips (%d viral, %d bacterial); viral median pairwise distance %.3f\n",
            Ntip(tr), length(viral_all), length(bact_all), base_med))

pick_clade <- function(min_int, min_free) {
  best <- NULL; best_med <- Inf
  for (i in (Ntip(tr) + 1):(Ntip(tr) + Nnode(tr))) {
    tp <- extract.clade(tr, i)$tip.label
    pl <- pool[tp]
    if (sum(pl == "Integrated") < min_int || sum(pl == "Free") < min_free) next
    tv <- tp[pl %in% VIRAL_POOLS]
    m <- median_pairwise(D, tv)
    if (!is.na(m) && m < best_med) { best_med <- m; best <- tv }
  }
  if (is.null(best)) return(NULL)
  attr(best, "median_distance") <- best_med
  best
}

# --- build each tier ----------------------------------------------------------
codon <- read.dna(file.path(SRC, "codon.fna"), format = "fasta", as.character = TRUE)
labels <- fread(file.path(SRC, "branch_labels.tsv"), colClasses = "character")
idmap  <- fread(file.path(SRC, "id_map.tsv"), colClasses = "character")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
summary_rows <- list()

for (tier in TIERS) {
  viral_keep <- pick_clade(tier$min_int, tier$min_free)
  if (is.null(viral_keep)) {
    cat(sprintf("%-42s no clade satisfies the rule; tier skipped\n", tier$id))
    next
  }
  keep <- c(viral_keep, bact_all)
  pt <- keep.tip(tr, keep)
  pl <- pool[pt$tip.label]

  d <- file.path(OUT, tier$id)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

  # A set that is already on disk is left alone, so that re-running this script
  # to refresh the manifests can never truncate an alignment or a tree a HyPhy
  # job still has open. SAT_REBUILD=1 forces the files to be written again.
  built <- all(file.exists(file.path(d, c("codon.fna", "tree.nwk", "branch_labels.tsv"))))
  rebuild <- !built || nzchar(Sys.getenv("SAT_REBUILD"))

  # every branch tag recomputed on the pruned topology, never inherited
  lab <- tag_pruned_branches(pt, pool)

  # tree, with the {Tag} suffixes HyPhy reads, node labels renumbered for this
  # tree and the root left untagged exactly as script 59 writes them
  ht <- pt
  ht$node.label <- paste0("N", seq_len(Nnode(ht)))
  tag <- setNames(ifelse(lab$group == "", "", paste0("{", lab$group, "}")), lab$child)
  ht$tip.label <- paste0(pt$tip.label, tag[as.character(seq_len(Ntip(ht)))])
  inn <- Ntip(ht) + seq_len(Nnode(ht))
  ht$node.label <- ifelse(inn == Ntip(ht) + 1, ht$node.label,
                          paste0(ht$node.label, tag[as.character(inn)]))
  if (rebuild) writeLines(write.tree(ht), file.path(d, "tree.nwk"))

  # alignment, same columns, only the kept rows
  sub <- codon[rownames(codon) %in% pt$tip.label, , drop = FALSE]
  sub <- sub[match(pt$tip.label, rownames(sub)), , drop = FALSE]
  if (rebuild) write.dna(sub, file.path(d, "codon.fna"), format = "fasta", nbcol = -1, colsep = "")

  # the records that travel with a set; branch_labels is rebuilt from the new
  # tags rather than filtered from the source, whose internal rows are stale
  src_names <- setNames(labels[is_tip %in% c("TRUE", TRUE)]$child_name,
                        labels[is_tip %in% c("TRUE", TRUE)]$hyphy_name)
  lab[, hyphy_name := ifelse(is_tip, pt$tip.label[pmin(child, Ntip(pt))],
                             paste0("N", child - Ntip(pt)))]
  lab[, child_name := ifelse(is_tip, src_names[hyphy_name], hyphy_name)]
  setcolorder(lab, c("edge", "child", "child_name", "is_tip", "group", "hyphy_name"))
  if (rebuild) {
    fwrite(lab, file.path(d, "branch_labels.tsv"), sep = "\t")
    fwrite(idmap[hyphy_id %in% pt$tip.label], file.path(d, "id_map.tsv"), sep = "\t")
    file.copy(file.path(SRC, "col_map.tsv"), file.path(d, "col_map.tsv"), overwrite = TRUE)
  }

  med <- attr(viral_keep, "median_distance")
  row <- data.table(
    set_id = tier$id, family = "PF00905", rule = tier$note,
    # the five fields script 65 joins on, named exactly as the other two blocks name them
    n_seqs = Ntip(pt), n_codons = ncol(codon) %/% 3L,
    set_dir = sub(paste0(root, "/"), "", d, fixed = TRUE),
    tips = Ntip(pt), viral_tips = length(viral_keep), bacterial_tips = length(bact_all),
    integrated = sum(pl == "Integrated"), free = sum(pl == "Free"),
    mixed = sum(pl == "MixedCarrier"),
    viral_median_distance = round(med, 4),
    source_viral_median_distance = round(base_med, 4),
    pct_reduction = round(100 * (1 - med / base_med), 1)
  )
  summary_rows[[length(summary_rows) + 1]] <- row
  cat(sprintf("%-42s %2d tips (%2d viral + %2d bacterial)  int %d / free %d / mixed %d  median %.3f (%.0f%% below full)\n",
              tier$id, Ntip(pt), length(viral_keep), length(bact_all),
              row$integrated, row$free, row$mixed, med, row$pct_reduction))
}

if (length(summary_rows)) {
  st <- rbindlist(summary_rows)
  p <- file.path(PANELS, "carrier_saturation", "Saturation_Sets_2026.tsv")
  fwrite(st, p, sep = "\t")
  cat(sprintf("\nwritten: %s\n", sub(paste0(root, "/"), "", p, fixed = TRUE)))

  # the contrast manifest script 65 reads, in the shape the other two blocks use
  ct <- st[, .(set_id, run_id = "IntVsFree", test = "Integrated", reference = "Free",
               purpose = paste0("saturation tier, ", rule))]
  pc <- file.path(PANELS, "carrier_saturation", "saturation_contrasts.tsv")
  fwrite(ct, pc, sep = "\t")
  cat(sprintf("written: %s\n", sub(paste0(root, "/"), "", pc, fixed = TRUE)))
}
