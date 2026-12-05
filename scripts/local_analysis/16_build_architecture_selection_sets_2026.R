#!/usr/bin/env Rscript
# ==============================================================================
# Architecture-stratified selection tests: HyPhy datasets with branches labelled by reconstructed architecture.
#
# The family-level selection sets (scripts/hpc/05_selection) are split by viral / bacterial / HGT status only. Here the
# ASR of the architecture classes (scripts/hpc/06_asr) labels the branches, so RELAX and Contrast-FEL can ask whether
# the SBL domain is under relaxed or intensified constraint after a change of architecture, and at which sites.
#
# Sets (tips taken from the primary ASR tree; codon sequences from the verified HMM-anchored codon alignments, whose
# columns are the Pfam HMM match states, so col_map gives the HMM column directly):
#   PF00144_VirionFusion     maximal all-viral clade n3035 (41 coded SBL-only, 22 virion-fusion tips; all six virion-fusion
#                            gains of PF00144 fall inside it) plus its two-tip sister.
#                            Test = branches leading to a virion-fusion node / tip; Reference = all other branches.
#   PF13354_Fused            maximal all-viral clade n2375 (virion fusion, envelope-binding / lytic fusion, SBL only)
#                            plus its 26-tip bacterial sister clade.
#                            Test = branches leading to a virion-fusion or envelope-binding / lytic fusion node / tip.
#   PF13354_Hydrolytic       hitchhiking path: all viral hydrolytic tips plus, for each, its three nearest bacterial
#                            hydrolytic tips (patristic distance); Test = branches with only viral tips below.
#   PF00905_CompletePBP      co-option of the complete PBP: maximal all-viral clade n3337 (Complete PBP) plus its 30
#                            nearest bacterial Complete-PBP tips; Test = branches with only viral tips below.
# Each set also gets a '_shallow' sensitivity subset (architecture_selection_tasks_shallow.tsv; see shallow_tips()).
# Two contrast sets (architecture_selection_tasks_contrast.tsv) separate the fusion gain from the bacterial-to-viral step.
# A node's state is the posterior mode of the 200 stochastic maps; a branch is Test when the summed posterior of the
# test states at its child node is >= 0.5.
#
# Inputs : results/reanalysis_2026/06_structure_and_ecology/asr_architecture/<family>_{asr_tree.nwk,node_states.tsv,
#          tip_states.tsv}; results/reanalysis_2026/05_selection_pressure/codon_alignments/<family>.full.hmm_codon.fna
# Outputs: results/reanalysis_2026/05_selection_pressure/architecture_sets/<set_id>/{codon.fna, tree.nwk,
#          id_map.tsv, col_map.tsv, branch_labels.tsv} and architecture_sets/architecture_selection_tasks{,_shallow,_contrast}.tsv
# Run    : Rscript scripts/local_analysis/16_build_architecture_selection_sets_2026.R  (then 18_run_architecture_hyphy_2026.sh)
# ==============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(data.table)
})

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."), winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
ASR_DIR <- file.path(root, "results/reanalysis_2026/06_structure_and_ecology/asr_architecture")
COD_DIR <- file.path(root, "results/reanalysis_2026/05_selection_pressure/codon_alignments")
OUT_DIR <- file.path(root, "results/reanalysis_2026/05_selection_pressure/architecture_sets")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

STATES <- c("Hydrolytic", "Other", "SBL_only", "Surface_lysis_fusion", "Virion_fusion", "Complete_PBP")

read_codon <- function(fam) {
  l <- readLines(file.path(COD_DIR, sprintf("%s.full.hmm_codon.fna", fam)))
  h <- which(startsWith(l, ">"))
  ids <- sub("^>", "", l[h])
  ends <- c(h[-1] - 1, length(l))
  setNames(vapply(seq_along(h), function(k) toupper(paste(l[(h[k] + 1):ends[k]], collapse = "")), ""), ids)
}

load_family <- function(fam) {
  tr <- read.tree(file.path(ASR_DIR, paste0(fam, "_asr_tree.nwk")))
  ns <- fread(file.path(ASR_DIR, paste0(fam, "_node_states.tsv")))
  ts <- fread(file.path(ASR_DIR, paste0(fam, "_tip_states.tsv")))
  cod <- read_codon(fam)
  # viral SBL_only proteins encoded by partial ORFs have an unknown architecture (missing data in the ASR): every set
  # keeps only tips with a codon sequence, so dropping them here leaves them out of all sets
  if ("asr_exclude" %in% names(ts)) cod <- cod[!names(cod) %in% ts[as.character(asr_exclude) %in% c("TRUE", "True"), tip]]
  list(tree = tr, ns = ns, ts = ts, cod = cod)
}

clade_tips <- function(tr, node_label) extract.clade(tr, match(node_label, tr$node.label) + Ntip(tr))$tip.label

sister_tips <- function(tr, node_label) {
  i <- match(node_label, tr$node.label) + Ntip(tr)
  p <- tr$edge[tr$edge[, 2] == i, 1]
  unlist(lapply(setdiff(tr$edge[tr$edge[, 1] == p, 2], i), function(s)
    if (s <= Ntip(tr)) tr$tip.label[s] else extract.clade(tr, s)$tip.label))
}

nearest_tips <- function(tr, query, pool, k, per_query = TRUE) {
  d <- cophenetic.phylo(keep.tip(tr, unique(c(query, pool))))
  dq <- d[query, pool, drop = FALSE]
  if (per_query) unique(unlist(apply(dq, 1, function(r) names(sort(r))[seq_len(min(k, length(r)))])))
  else names(sort(colMeans(dq)))[seq_len(min(k, ncol(dq)))]
}

# Posterior of the test states at every node / tip of the pruned tree, then Test / Reference per branch (by child).
# ref_rule = "not_test": every non-Test branch is Reference; "bacterial": only branches with all tips below bacterial
# are Reference, the remaining non-Test branches are left unlabelled (HyPhy: unclassified nuisance branches with their
# own rates, outside the Test-vs-Reference contrast).
label_branches <- function(pt, F, test_states = NULL, viral_only = FALSE, ref_rule = "not_test") {
  n <- Ntip(pt)
  child <- pt$edge[, 2]
  dom <- setNames(F$ts$domain, F$ts$tip)
  if (viral_only) {
    desc_all_viral <- vapply(child, function(c) {
      tips <- if (c <= n) pt$tip.label[c] else extract.clade(pt, c)$tip.label
      all(dom[tips] == "Viral")
    }, TRUE)
    p_test <- as.numeric(desc_all_viral)
  } else {
    tip_state <- setNames(F$ts$state, F$ts$tip)
    ns <- as.data.frame(F$ns)
    rownames(ns) <- ns$node
    sc <- intersect(test_states, colnames(ns))
    p_test <- vapply(child, function(c) {
      if (c <= n) as.numeric(tip_state[pt$tip.label[c]] %in% test_states)
      else sum(unlist(ns[pt$node.label[c - n], sc]))
    }, 0)
  }
  group <- ifelse(p_test >= 0.5, "Test", "Reference")
  if (ref_rule == "bacterial") {
    all_bact <- vapply(child, function(c) {
      tips <- if (c <= n) pt$tip.label[c] else extract.clade(pt, c)$tip.label
      all(dom[tips] == "Bacterial")
    }, TRUE)
    group <- ifelse(p_test >= 0.5, "Test", ifelse(all_bact, "Reference", "Nuisance"))
  }
  data.table(edge = seq_along(child), child = child,
             child_name = ifelse(child <= n, pt$tip.label[pmin(child, n)], pt$node.label[pmax(child - n, 1)]),
             is_tip = child <= n, p_test = round(p_test, 3), group = group)
}

# codon.fna (tips renamed SEQ0001...), id_map.tsv and col_map.tsv for the tips of a pruned tree
write_codon_files <- function(sdir, pt, F) {
  seqs <- F$cod[pt$tip.label]
  n_cod <- nchar(seqs[1]) / 3
  cods <- t(vapply(seqs, function(s) substring(s, seq(1, 3 * n_cod, 3), seq(3, 3 * n_cod, 3)), character(n_cod)))
  occ <- colMeans(cods != "---")
  keep <- which(occ >= 0.2)  # codon columns present in >= 20 % of the set's sequences
  cods[!grepl("^[ACGT]{3}$", cods) & cods != "---"] <- "NNN"
  cods[cods %in% c("TAA", "TAG", "TGA")] <- "NNN"
  dir.create(sdir, showWarnings = FALSE, recursive = TRUE)
  hid <- sprintf("SEQ%04d", seq_len(Ntip(pt)))
  map <- data.table(hyphy_id = hid, orig_uid = pt$tip.label,
                    domain = F$ts$domain[match(pt$tip.label, F$ts$tip)],
                    state = F$ts$state[match(pt$tip.label, F$ts$tip)])
  fwrite(map, file.path(sdir, "id_map.tsv"), sep = "\t")
  writeLines(paste0(">", hid, "\n", apply(cods[, keep, drop = FALSE], 1, paste, collapse = "")), file.path(sdir, "codon.fna"))
  fwrite(data.table(hyphy_site_1based = seq_along(keep), hmm_col = keep), file.path(sdir, "col_map.tsv"), sep = "\t")
  list(hid = hid, keep = keep, map = map)
}

write_set <- function(set_id, fam, F, tips, test_states = NULL, viral_only = FALSE, note = "", ref_rule = "not_test") {
  tips <- unique(tips[tips %in% names(F$cod)])
  pt <- keep.tip(F$tree, tips)  # keeps node labels of the retained nodes; merged branches take the child's label
  pt <- ladderize(pt)
  lab <- label_branches(pt, F, test_states, viral_only, ref_rule)

  sdir <- file.path(OUT_DIR, set_id)
  cf <- write_codon_files(sdir, pt, F)
  hid <- cf$hid
  keep <- cf$keep
  map <- cf$map

  # HyPhy tree: tips renamed, internal nodes named N<k>, branches tagged {Test} or {Reference} (Nuisance: no tag)
  ht <- pt
  ht$tip.label <- hid
  ht$node.label <- paste0("N", seq_len(Nnode(ht)))
  tag <- setNames(ifelse(lab$group == "Nuisance", "", paste0("{", lab$group, "}")), lab$child)
  ht$tip.label <- paste0(ht$tip.label, tag[as.character(seq_len(Ntip(ht)))])
  inn <- Ntip(ht) + seq_len(Nnode(ht))
  root_node <- Ntip(ht) + 1
  ht$node.label <- ifelse(inn == root_node, ht$node.label, paste0(ht$node.label, tag[as.character(inn)]))
  nw <- write.tree(ht)
  writeLines(nw, file.path(sdir, "tree.nwk"))
  lab[, hyphy_name := ifelse(is_tip, hid[pmin(child, Ntip(ht))], paste0("N", child - Ntip(ht)))]
  fwrite(lab, file.path(sdir, "branch_labels.tsv"), sep = "\t")

  data.table(set_id = set_id, family = fam, n_seqs = Ntip(pt), n_codons = length(keep),
             n_viral = sum(map$domain == "Viral"), n_bacterial = sum(map$domain == "Bacterial"),
             n_test_branches = sum(lab$group == "Test"), n_reference_branches = sum(lab$group == "Reference"),
             n_nuisance_branches = sum(lab$group == "Nuisance"), reference_rule = ref_rule,
             test_definition = if (viral_only) "all tips below viral" else paste(test_states, collapse = "+"),
             tree_length = round(sum(pt$edge.length), 3),
             tip_states = paste(names(table(map$state)), table(map$state), sep = ":", collapse = ";"),
             note = note, set_dir = sdir)
}

# Shallow sensitivity subset: the clade of the set's tree with >= 4 Test and >= 4 Reference tips whose median patristic
# distance is smallest (dS saturation is checked afterwards by 17_architecture_sets_saturation_2026.py).
shallow_tips <- function(F, tips, test_states, viral_only, min_each = 4) {
  pt <- keep.tip(F$tree, unique(tips[tips %in% names(F$cod)]))
  lab <- label_branches(pt, F, test_states, viral_only)
  grp <- setNames(lab[is_tip == TRUE, group], lab[is_tip == TRUE, child_name])
  D <- cophenetic.phylo(pt)
  n <- Ntip(pt)
  best <- NULL
  best_med <- Inf
  for (i in (n + 1):(n + Nnode(pt))) {
    tp <- extract.clade(pt, i)$tip.label
    if (sum(grp[tp] == "Test") < min_each || sum(grp[tp] == "Reference") < min_each) next
    med <- median(D[tp, tp][upper.tri(D[tp, tp])])
    if (med < best_med) { best_med <- med; best <- tp }
  }
  best
}

# ---- main (skipped when another script sources this file for its functions: set SBL_SOURCE_ONLY <- TRUE) ----
if (!isTRUE(get0("SBL_SOURCE_ONLY"))) {
  tasks <- list()
  tasks_shallow <- list()
  add_set <- function(set_id, fam, F, tips, test_states = NULL, viral_only = FALSE, note = "") {
    tasks[[length(tasks) + 1]] <<- write_set(set_id, fam, F, tips, test_states, viral_only, note)
    st <- shallow_tips(F, tips, test_states, viral_only)
    if (!is.null(st) && length(st) < length(unique(tips)))
      tasks_shallow[[length(tasks_shallow) + 1]] <<- write_set(paste0(set_id, "_shallow"), fam, F, st, test_states,
        viral_only, paste0("shallow subset of ", set_id, ": clade with >= 4 Test and >= 4 Reference tips, smallest median patristic distance"))
  }

  F <- load_family("PF00144")
  add_set("PF00144_VirionFusion", "PF00144", F, c(clade_tips(F$tree, "n3035"), sister_tips(F$tree, "n3035")),
    test_states = "Virion_fusion",
    note = "co-option: virion-fusion branches vs SBL-only branches of the same all-viral clade (n3035)")

  F <- load_family("PF13354")
  add_set("PF13354_Fused", "PF13354", F, c(clade_tips(F$tree, "n2375"), sister_tips(F$tree, "n2375")),
    test_states = c("Virion_fusion", "Surface_lysis_fusion"),
    note = "co-option: fused (virion / envelope-lytic) branches vs SBL-only branches; viral clade n2375 + bacterial sister")
  vh <- F$ts[domain == "Viral" & state == "Hydrolytic", tip]
  bh <- F$ts[domain == "Bacterial" & state == "Hydrolytic", tip]
  add_set("PF13354_Hydrolytic", "PF13354", F, c(vh, nearest_tips(F$tree, vh, bh, k = 3)), viral_only = TRUE,
    note = "hitchhiking: viral hydrolytic branches vs nearest bacterial hydrolytic branches")

  F <- load_family("PF00905")
  vc <- clade_tips(F$tree, "n3337")
  bp <- F$ts[domain == "Bacterial" & state == "Complete_PBP", tip]
  add_set("PF00905_CompletePBP", "PF00905", F, c(vc, nearest_tips(F$tree, vc, bp, k = 30, per_query = FALSE)),
    viral_only = TRUE, note = "co-option of the complete PBP: viral clade n3337 vs nearest bacterial Complete-PBP tips")

  # Contrast sets separating the two effects mixed in PF13354_Fused (viral fused vs a mostly bacterial reference):
  #   PF13354_Fused_viral       fused vs SBL-only branches inside the all-viral clade n2375 only (viral vs viral)
  #   PF00144_VirionFusion_bact virion-fusion branches vs the 30 bacterial SBL-only tips nearest to them (viral vs
  #                             bacterial); viral non-fusion branches are unlabelled nuisance branches
  tasks_contrast <- list()
  F <- load_family("PF13354")
  tasks_contrast[[1]] <- write_set("PF13354_Fused_viral", "PF13354", F, clade_tips(F$tree, "n2375"),
    test_states = c("Virion_fusion", "Surface_lysis_fusion"),
    note = "contrast: fused vs SBL-only branches inside all-viral clade n2375 (viral reference only)")
  F <- load_family("PF00144")
  vf <- F$ts[domain == "Viral" & state == "Virion_fusion", tip]
  bs <- F$ts[domain == "Bacterial" & state == "SBL_only", tip]
  tasks_contrast[[2]] <- write_set("PF00144_VirionFusion_bact", "PF00144", F,
    c(vf, nearest_tips(F$tree, vf, bs, k = 30, per_query = FALSE)), test_states = "Virion_fusion", ref_rule = "bacterial",
    note = "contrast: virion-fusion branches vs nearest bacterial SBL-only branches (bacterial reference only)")

  for (x in list(list(tasks, "architecture_selection_tasks.tsv"), list(tasks_shallow, "architecture_selection_tasks_shallow.tsv"),
                 list(tasks_contrast, "architecture_selection_tasks_contrast.tsv"))) {
    tt <- rbindlist(x[[1]])
    tt[, set_dir := sub(paste0("^", root, "/?"), "", set_dir)]
    fwrite(tt, file.path(OUT_DIR, x[[2]]), sep = "\t")
    print(tt[, .(set_id, n_seqs, n_codons, n_viral, n_bacterial, n_test_branches, n_reference_branches,
                 n_nuisance_branches, tree_length)])
  }
}
