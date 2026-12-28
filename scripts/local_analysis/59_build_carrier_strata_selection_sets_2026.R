#!/usr/bin/env Rscript
# ==============================================================================
# Carrier-stratified selection sets: the Fig. 3 architecture sets with their viral branches split
# into integrated (prophage) and free-particle lineages.
#
# Nothing about the data changes. Each set keeps the tips, the codon alignment and the tree topology
# of the architecture set it comes from (16_build_architecture_selection_sets_2026.R); only the
# branch tags change, so that one RELAX / Contrast-FEL run can contrast the two carrier strata
# against each other and against the same reference the published test used.
#
# Branch tags (a branch takes its tag from the tips below it; a branch mixing viral and bacterial
# tips, or mixing carrier strata, stays untagged and is a HyPhy nuisance branch with its own rate):
#   Integrated     all tips below are viral and belong to Integrated_lineage mmseqs85 clusters
#   Free           all tips below are viral and belong to Free_lineage clusters
#   MixedCarrier   all tips below are viral, but the lineages are Mixed_lineage or disagree
#   Bacterial      all tips below are bacterial
#   SBLonly        PF00144_VirionFusion only: viral branches outside the virion-fusion state, i.e.
#                  the reference the published PF00144_VirionFusion test used
# For the two `all tips below viral` sets (PF13354_Hydrolytic, PF00905_CompletePBP) the viral tags
# replace the published Test class and `Bacterial` is the published Reference class. For
# PF00144_VirionFusion the viral tags apply to the virion-fusion branches only.
#
# The carrier label is the lineage-level label of 58_build_viral_carrier_strata_2026.py: the tree
# holds one nr85 representative per mmseqs85 cluster, and a cluster that a metagenome reports both
# as a prophage and as a free genome (a temperate phage) carries no stratum.
#
# Inputs : results/reanalysis_2026/06_structure_and_ecology/asr_architecture/<family>_{asr_tree.nwk,
#            node_states.tsv,tip_states.tsv}
#          results/reanalysis_2026/05_selection_pressure/codon_alignments/<family>.full.hmm_codon.fna
#          results/reanalysis_2026/09_revision_panels_2026/carrier_strata/Viral_Carrier_Strata_2026.tsv
# Outputs: results/reanalysis_2026/09_revision_panels_2026/carrier_strata/sets/<set_id>/
#            {codon.fna, tree.nwk, id_map.tsv, col_map.tsv, branch_labels.tsv}
#          .../carrier_strata/carrier_strata_selection_tasks.tsv   (one row per RELAX contrast)
# Run    : Rscript scripts/local_analysis/59_build_carrier_strata_selection_sets_2026.R
#          then  bash scripts/local_analysis/60_run_carrier_strata_hyphy_2026.sh
# ==============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(data.table)
})

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."), winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")

SBL_SOURCE_ONLY <- TRUE
source(file.path(root, "scripts/local_analysis/16_build_architecture_selection_sets_2026.R"))

STRATA_DIR <- file.path(root, "results/reanalysis_2026/09_revision_panels_2026/carrier_strata")
SETS_DIR <- file.path(STRATA_DIR, "sets")
dir.create(SETS_DIR, showWarnings = FALSE, recursive = TRUE)

strata <- fread(file.path(STRATA_DIR, "Viral_Carrier_Strata_2026.tsv"))
CARRIER <- setNames(strata$carrier_lineage, strata$uid)
OBS <- setNames(strata$carrier_observation, strata$uid)
CLUSTER <- setNames(strata$mmseqs85_cluster_id, strata$uid)

tips_below <- function(pt, child) if (child <= Ntip(pt)) pt$tip.label[child] else extract.clade(pt, child)$tip.label

# Tag every branch of a pruned tree. `arch_test` is the per-branch indicator of the architecture
# Test class (1 for every all-viral branch in the `viral_only` sets).
tag_branches <- function(pt, F, test_states, viral_only, viral_reference_tag = NA_character_) {
  n <- Ntip(pt)
  child <- pt$edge[, 2]
  dom <- setNames(F$ts$domain, F$ts$tip)
  tip_state <- setNames(F$ts$state, F$ts$tip)
  ns <- as.data.frame(F$ns); rownames(ns) <- ns$node
  sc <- intersect(test_states, colnames(ns))

  out <- vapply(child, function(c) {
    tp <- tips_below(pt, c)
    dm <- dom[tp]
    if (all(dm == "Bacterial")) return("Bacterial")
    if (!all(dm == "Viral")) return("")
    p_test <- if (viral_only) 1 else if (c <= n) as.numeric(tip_state[tp] %in% test_states) else sum(unlist(ns[pt$node.label[c - n], sc]))
    if (p_test < 0.5) return(if (is.na(viral_reference_tag)) "" else viral_reference_tag)
    cs <- unique(CARRIER[tp])
    cs <- cs[!is.na(cs)]
    if (length(cs) == 1 && cs == "Integrated_lineage") return("Integrated")
    if (length(cs) == 1 && cs == "Free_lineage") return("Free")
    "MixedCarrier"
  }, "")
  data.table(edge = seq_along(child), child = child,
             child_name = ifelse(child <= n, pt$tip.label[pmin(child, n)], pt$node.label[pmax(child - n, 1)]),
             is_tip = child <= n, group = out)
}

write_strata_set <- function(set_id, fam, F, tips, test_states = NULL, viral_only = FALSE,
                             viral_reference_tag = NA_character_, note = "") {
  tips <- unique(tips[tips %in% names(F$cod)])
  pt <- ladderize(keep.tip(F$tree, tips))
  lab <- tag_branches(pt, F, test_states, viral_only, viral_reference_tag)

  sdir <- file.path(SETS_DIR, set_id)
  cf <- write_codon_files(sdir, pt, F)
  hid <- cf$hid

  ht <- pt
  ht$tip.label <- hid
  ht$node.label <- paste0("N", seq_len(Nnode(ht)))
  tag <- setNames(ifelse(lab$group == "", "", paste0("{", lab$group, "}")), lab$child)
  ht$tip.label <- paste0(ht$tip.label, tag[as.character(seq_len(Ntip(ht)))])
  inn <- Ntip(ht) + seq_len(Nnode(ht))
  root_node <- Ntip(ht) + 1
  ht$node.label <- ifelse(inn == root_node, ht$node.label, paste0(ht$node.label, tag[as.character(inn)]))
  writeLines(write.tree(ht), file.path(sdir, "tree.nwk"))

  lab[, hyphy_name := ifelse(is_tip, hid[pmin(child, Ntip(ht))], paste0("N", child - Ntip(ht)))]
  # carrier label and cluster of every viral tip, for the record
  mp <- cf$map
  mp[, carrier_lineage := ifelse(domain == "Viral", CARRIER[orig_uid], "")]
  mp[, carrier_observation := ifelse(domain == "Viral", OBS[orig_uid], "")]
  mp[, mmseqs85_cluster_id := ifelse(domain == "Viral", CLUSTER[orig_uid], "")]
  fwrite(mp, file.path(sdir, "id_map.tsv"), sep = "\t")
  fwrite(lab, file.path(sdir, "branch_labels.tsv"), sep = "\t")

  cnt <- lab[, .N, by = group]
  tipcnt <- mp[domain == "Viral", .N, by = carrier_lineage]
  data.table(set_id = set_id, family = fam, n_seqs = Ntip(pt), n_codons = length(cf$keep),
             n_viral = sum(mp$domain == "Viral"), n_bacterial = sum(mp$domain == "Bacterial"),
             n_tips_integrated = sum(mp$domain == "Viral" & mp$carrier_lineage == "Integrated_lineage"),
             n_tips_free = sum(mp$domain == "Viral" & mp$carrier_lineage == "Free_lineage"),
             n_tips_mixed = sum(mp$domain == "Viral" & mp$carrier_lineage == "Mixed_lineage"),
             n_br_Integrated = cnt[group == "Integrated", N][1], n_br_Free = cnt[group == "Free", N][1],
             n_br_MixedCarrier = cnt[group == "MixedCarrier", N][1], n_br_Bacterial = cnt[group == "Bacterial", N][1],
             n_br_SBLonly = cnt[group == "SBLonly", N][1], n_br_untagged = cnt[group == "", N][1],
             tree_length = round(sum(pt$edge.length), 3), note = note, set_dir = sdir)
}


# ---- shallow tier ------------------------------------------------------------------------------
# Every published architecture set carries a shallow sensitivity tier: the clade with the smallest
# median patristic distance that still holds enough tips of each pool (Section 4.3). The same tier is
# built here for the carrier strata, for two reasons. It is the saturation control -- the full sets
# run to 28-52 substitutions per site, so their third positions are partly saturated. And it is small
# enough to fit in minutes rather than hours, so the two-stratum K and LRT table exists before the
# full sets finish.
tip_pool <- function(F, tips, test_states, viral_only, viral_reference_tag) {
  dom <- setNames(F$ts$domain, F$ts$tip); st <- setNames(F$ts$state, F$ts$tip)
  vapply(tips, function(t) {
    if (dom[t] == "Bacterial") return("Bacterial")
    if (dom[t] != "Viral") return("")
    is_test <- if (viral_only) TRUE else st[t] %in% test_states
    if (!is_test) return(if (is.na(viral_reference_tag)) "" else viral_reference_tag)
    cl <- CARRIER[t]
    if (is.na(cl)) return("")
    switch(cl, Integrated_lineage = "Integrated", Free_lineage = "Free", Mixed_lineage = "MixedCarrier", "")
  }, "")
}

shallow_strata_tips <- function(F, tips, ref_pool, test_states = NULL, viral_only = FALSE,
                                viral_reference_tag = NA_character_) {
  pt <- ladderize(keep.tip(F$tree, tips))
  pool <- tip_pool(F, pt$tip.label, test_states, viral_only, viral_reference_tag)
  D <- cophenetic.phylo(pt)
  for (need in c(4L, 3L, 2L)) {
    best <- NULL; best_med <- Inf
    for (i in (Ntip(pt) + 1):(Ntip(pt) + Nnode(pt))) {
      tp <- extract.clade(pt, i)$tip.label
      pl <- pool[tp]
      if (sum(pl == "Integrated") < need || sum(pl == "Free") < need || sum(pl == ref_pool) < 2) next
      sub <- D[tp, tp]; m <- median(sub[upper.tri(sub)])
      if (m < best_med) { best_med <- m; best <- tp }
    }
    if (!is.null(best) && length(best) < Ntip(pt)) {
      attr(best, "median_distance") <- best_med; attr(best, "min_each") <- need
      return(best)
    }
  }
  NULL
}

tasks <- list()

# ---- 1. PF13354_Hydrolytic: viral hydrolytic branches vs nearest bacterial hydrolytic branches ----
F <- load_family("PF13354")
vh <- F$ts[domain == "Viral" & state == "Hydrolytic", tip]
bh <- F$ts[domain == "Bacterial" & state == "Hydrolytic", tip]
tasks[[1]] <- write_strata_set("PF13354_Hydrolytic_Carrier", "PF13354", F,
  c(vh, nearest_tips(F$tree, vh, bh, k = 3)), viral_only = TRUE,
  note = "carrier strata of the published PF13354_Hydrolytic set (K = 0.816, p = 1.5e-3)")

# ---- 2. PF00905_CompletePBP ----
F <- load_family("PF00905")
vc <- clade_tips(F$tree, "n3337")
bp <- F$ts[domain == "Bacterial" & state == "Complete_PBP", tip]
tasks[[2]] <- write_strata_set("PF00905_CompletePBP_Carrier", "PF00905", F,
  c(vc, nearest_tips(F$tree, vc, bp, k = 30, per_query = FALSE)), viral_only = TRUE,
  note = "carrier strata of the published PF00905_CompletePBP set (K = 1.144, p = 8.1e-5)")

# ---- 3. PF00144_VirionFusion: virion-fusion branches, reference = viral SBL-only of the same clade ----
F <- load_family("PF00144")
tasks[[3]] <- write_strata_set("PF00144_VirionFusion_Carrier", "PF00144", F,
  c(clade_tips(F$tree, "n3035"), sister_tips(F$tree, "n3035")), test_states = "Virion_fusion",
  viral_reference_tag = "SBLonly",
  note = "carrier strata of the published PF00144_VirionFusion set (K = 0.990, p = 0.67); reference tag SBLonly")

# ---- shallow tiers of the same three sets -------------------------------------------------------
SHALLOW <- list(
  list(set = "PF13354_Hydrolytic_Carrier", fam = "PF13354", ref = "Bacterial", viral_only = TRUE,
       test_states = NULL, vref = NA_character_),
  list(set = "PF00905_CompletePBP_Carrier", fam = "PF00905", ref = "Bacterial", viral_only = TRUE,
       test_states = NULL, vref = NA_character_),
  list(set = "PF00144_VirionFusion_Carrier", fam = "PF00144", ref = "SBLonly", viral_only = FALSE,
       test_states = "Virion_fusion", vref = "SBLonly"))
shallow_rows <- list()
for (sh in SHALLOW) {
  F <- load_family(sh$fam)
  full <- fread(file.path(SETS_DIR, sh$set, "id_map.tsv"))$orig_uid
  tp <- shallow_strata_tips(F, full, sh$ref, sh$test_states, sh$viral_only, sh$vref)
  if (is.null(tp)) { message("no shallow clade for ", sh$set); next }
  shallow_rows[[length(shallow_rows) + 1]] <- write_strata_set(
    paste0(sh$set, "_shallow"), sh$fam, F, tp, test_states = sh$test_states, viral_only = sh$viral_only,
    viral_reference_tag = sh$vref,
    note = sprintf("shallow tier of %s: smallest-median-distance clade with >= %d integrated and >= %d free tips (median %.3f)",
                   sh$set, attr(tp, "min_each"), attr(tp, "min_each"), attr(tp, "median_distance")))
}
tasks <- c(tasks, shallow_rows)

tt <- rbindlist(tasks, fill = TRUE)
for (j in names(tt)) if (is.integer(tt[[j]]) || is.numeric(tt[[j]])) set(tt, which(is.na(tt[[j]])), j, 0)
tt[, set_dir := sub(paste0("^", root, "/?"), "", set_dir)]
fwrite(tt, file.path(STRATA_DIR, "carrier_strata_sets.tsv"), sep = "\t")
print(tt[, .(set_id, n_seqs, n_codons, n_tips_integrated, n_tips_free, n_tips_mixed,
             n_br_Integrated, n_br_Free, n_br_MixedCarrier, n_br_Bacterial, n_br_SBLonly, n_br_untagged)])

# Contrast list: which RELAX / Contrast-FEL runs 60_run_carrier_strata_hyphy_2026.sh performs
contr <- rbindlist(list(
  data.table(set_id = "PF13354_Hydrolytic_Carrier", run_id = "IntVsFree", test = "Integrated", reference = "Free",
             purpose = "direct contrast: integrated vs free viral hydrolytic branches"),
  data.table(set_id = "PF13354_Hydrolytic_Carrier", run_id = "IntVsBact", test = "Integrated", reference = "Bacterial",
             purpose = "published test restricted to integrated lineages"),
  data.table(set_id = "PF13354_Hydrolytic_Carrier", run_id = "FreeVsBact", test = "Free", reference = "Bacterial",
             purpose = "published test restricted to free lineages"),
  data.table(set_id = "PF00905_CompletePBP_Carrier", run_id = "IntVsFree", test = "Integrated", reference = "Free",
             purpose = "direct contrast: integrated vs free viral Complete-PBP branches"),
  data.table(set_id = "PF00905_CompletePBP_Carrier", run_id = "IntVsBact", test = "Integrated", reference = "Bacterial",
             purpose = "published test restricted to integrated lineages"),
  data.table(set_id = "PF00905_CompletePBP_Carrier", run_id = "FreeVsBact", test = "Free", reference = "Bacterial",
             purpose = "published test restricted to free lineages"),
  data.table(set_id = "PF00144_VirionFusion_Carrier", run_id = "IntVsFree", test = "Integrated", reference = "Free",
             purpose = "direct contrast: integrated vs free virion-fusion branches"),
  data.table(set_id = "PF00144_VirionFusion_Carrier", run_id = "IntVsSBLonly", test = "Integrated", reference = "SBLonly",
             purpose = "published test restricted to integrated lineages"),
  data.table(set_id = "PF00144_VirionFusion_Carrier", run_id = "FreeVsSBLonly", test = "Free", reference = "SBLonly",
             purpose = "published test restricted to free lineages")))
# the shallow tiers run the same three contrasts as the set they come from
sh_contr <- contr[set_id %in% sub("_shallow$", "", grep("_shallow$", tt$set_id, value = TRUE))][
  , .(set_id = paste0(set_id, "_shallow"), run_id, test, reference,
      purpose = paste0(purpose, " (shallow tier)"))][set_id %in% tt$set_id]
contr <- rbind(contr, sh_contr)
fwrite(contr, file.path(STRATA_DIR, "carrier_strata_contrasts.tsv"), sep = "\t")
cat("\ncontrasts written:", nrow(contr), "\n")
