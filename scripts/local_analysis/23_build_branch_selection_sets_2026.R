#!/usr/bin/env Rscript
# ==============================================================================
# Branch-level selection tests: which ancestral branches show episodic selection, and is it the branch on which a
# virus recruited the SBL domain (bacterial-to-viral transition) or gained a fusion partner?
#
# For each set the primary ASR tree (Fig. 2) is pruned to the tips below and every branch is classed:
#   Recruitment  stem branch of a maximal all-viral clade (all tips below viral, not all tips below its parent): the
#                bacterial-to-viral transition of that lineage
#   Gain         the summed posterior of the fused states (virion fusion, envelope-binding / lytic fusion) is >= 0.5
#                at the child node and < 0.5 at the parent node (posterior of the 200 stochastic maps)
#   Control      for every Recruitment / Gain branch, the two other branches of the same kind (internal / terminal)
#                with the closest length, excluding branches into a fused node, next to the root or shorter than
#                MIN_LEN: they share the depth-related saturation, so their test rates calibrate the false-positive
#                rate of long, deep branches
# Only branches of length >= MIN_LEN are tested.
# Sets:
#   PF00144_Branch   all-viral clade n3035 (SBL-only + virion fusion; six fusion gains) + the 30 bacterial tips
#                    nearest to it
#   PF13354_Branch   all-viral clade n2375 (virion / envelope fusion) + its 26-tip bacterial sister clade + the 10
#                    nearest bacterial tips outside both (so that the recruitment stem is not next to the root)
#   PF00905_Branch   all-viral complete-PBP clade n3337 + the 30 nearest bacterial complete-PBP tips (no fusion gain)
#   PF13354_HydroBranch  hitchhiking: viral hydrolytic tips + their three nearest bacterial hydrolytic tips each;
#                    Recruitment = stems of the viral hydrolytic lineages
#
# Outputs (results/reanalysis_2026/05_selection_pressure/branch_sets/<set_id>/): codon.fna, id_map.tsv, col_map.tsv,
#   branch_classes.tsv, tree_absrel.nwk (Recruitment, Gain and Control branches tagged {Tested}),
#   tree_busted_<class>.nwk (that class tagged {Foreground}); branch_sets/branch_selection_tasks.tsv
# Run: Rscript scripts/local_analysis/23_build_branch_selection_sets_2026.R  (then 24_run_branch_selection_hyphy_2026.sh)
# ==============================================================================

SBL_SOURCE_ONLY <- TRUE
script_file <- normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), winslash = "/")
source(file.path(dirname(script_file), "16_build_architecture_selection_sets_2026.R"))  # load_family, nearest_tips, ...
BR_DIR <- file.path(root, "results/reanalysis_2026/05_selection_pressure/branch_sets")
dir.create(BR_DIR, showWarnings = FALSE, recursive = TRUE)
FUSED <- c("Virion_fusion", "Surface_lysis_fusion")
N_CONTROL <- 2
MIN_LEN <- 0.01  # branches shorter than this are not tested (no substitutions to model)

classify_branches <- function(pt, F, fused_states) {
  n <- Ntip(pt)
  dom <- setNames(F$ts$domain, F$ts$tip)
  tip_state <- setNames(F$ts$state, F$ts$tip)
  ns <- as.data.frame(F$ns)
  rownames(ns) <- ns$node
  below <- function(v) if (v <= n) pt$tip.label[v] else extract.clade(pt, v)$tip.label
  p_fused <- function(v) {
    if (is.null(fused_states)) return(NA_real_)
    if (v <= n) return(as.numeric(tip_state[pt$tip.label[v]] %in% fused_states))
    sum(unlist(ns[pt$node.label[v - n], intersect(fused_states, colnames(ns))]))
  }
  root_node <- n + 1
  e <- data.table(child = pt$edge[, 2], parent = pt$edge[, 1], length = pt$edge.length)
  e[, is_tip := child <= n]
  e[, tips_below := lapply(child, below)]
  e[, all_viral := vapply(tips_below, function(t) all(dom[t] == "Viral"), TRUE)]
  e[, all_bacterial := vapply(tips_below, function(t) all(dom[t] == "Bacterial"), TRUE)]
  e[, parent_all_viral := vapply(parent, function(p) all(dom[below(p)] == "Viral"), TRUE)]
  e[, p_fused_child := vapply(child, p_fused, 0)]
  e[, p_fused_parent := vapply(parent, p_fused, 0)]
  e[, recruitment := all_viral & !parent_all_viral]
  e[, gain := !is.na(p_fused_child) & p_fused_child >= 0.5 & p_fused_parent < 0.5]
  e[, class := fifelse(recruitment & gain, "Recruitment+Gain",
               fifelse(recruitment, "Recruitment", fifelse(gain, "Gain", "")))]
  # length-matched controls, same kind (internal / terminal), drawn without replacement, closest focal branch first;
  # the pool excludes branches into a fused node (after a gain), branches next to the root and too-short branches
  focal <- which(e$class != "" & e$length >= MIN_LEN)
  pool <- setdiff(which(e$length >= MIN_LEN & e$parent != root_node & !(e$p_fused_child %in% 1) &
                        !(!is.na(e$p_fused_child) & e$p_fused_child >= 0.5)), which(e$class != ""))
  for (k in focal[order(e$length[focal])]) {
    cand <- pool[e$is_tip[pool] == e$is_tip[k]]
    if (!length(cand)) next
    pick <- cand[order(abs(e$length[cand] - e$length[k]))][seq_len(min(N_CONTROL, length(cand)))]
    e$class[pick] <- "Control"
    pool <- setdiff(pool, pick)
  }
  e[, domain := fifelse(all_viral, "viral", fifelse(all_bacterial, "bacterial", "mixed"))]
  e[, n_tips_below := lengths(tips_below)]
  e[, states_below := vapply(tips_below, function(t) {
    tb <- table(tip_state[t]); paste(names(tb), tb, sep = ":", collapse = ";") }, "")]
  e[, node_label := ifelse(is_tip, pt$tip.label[pmin(child, n)], pt$node.label[pmax(child - n, 1)])]
  e[, tested := class != "" & length >= MIN_LEN]
  e[, root_adjacent := parent == root_node]
  if (any(e$tested & e$class != "Control" & e$root_adjacent))
    warning("a Recruitment / Gain branch is next to the root and is merged with its sister branch in the unrooted tree")
  e[, tips_below := NULL]
  e[]
}

write_tagged_tree <- function(pt, hid, tag_by_child, file) {
  ht <- pt
  n <- Ntip(ht)
  ht$tip.label <- paste0(hid, tag_by_child[as.character(seq_len(n))])
  inn <- n + seq_len(Nnode(ht))
  ht$node.label <- paste0("N", seq_len(Nnode(ht)), ifelse(inn == n + 1, "", tag_by_child[as.character(inn)]))
  ht$node.label[is.na(ht$node.label)] <- paste0("N", which(is.na(ht$node.label)))
  writeLines(write.tree(ht), file)
}

write_branch_set <- function(set_id, fam, F, tips, fused_states = NULL, note = "") {
  tips <- unique(tips[tips %in% names(F$cod)])
  pt <- ladderize(keep.tip(F$tree, tips))
  e <- classify_branches(pt, F, fused_states)
  sdir <- file.path(BR_DIR, set_id)
  cf <- write_codon_files(sdir, pt, F)
  n <- Ntip(pt)
  e[, hyphy_name := ifelse(is_tip, cf$hid[pmin(child, n)], paste0("N", child - n))]
  fwrite(e, file.path(sdir, "branch_classes.tsv"), sep = "\t")
  tag <- function(cls, label) {
    v <- setNames(rep("", nrow(e)), e$child)
    v[as.character(e$child[e$class %in% cls & e$tested])] <- paste0("{", label, "}")
    v[is.na(v)] <- ""
    c(v, setNames("", n + 1))  # root has no branch
  }
  write_tagged_tree(pt, cf$hid, tag(c("Recruitment", "Gain", "Recruitment+Gain", "Control"), "Tested"),
                    file.path(sdir, "tree_absrel.nwk"))
  busted <- list(recruitment = c("Recruitment", "Recruitment+Gain"), gain = c("Gain", "Recruitment+Gain"),
                 control = "Control")
  for (b in names(busted)) {
    f <- file.path(sdir, sprintf("tree_busted_%s.nwk", b))
    if (any(e$class %in% busted[[b]] & e$tested)) write_tagged_tree(pt, cf$hid, tag(busted[[b]], "Foreground"), f)
    else if (file.exists(f)) file.remove(f)
  }
  data.table(set_id = set_id, family = fam, n_seqs = n, n_codons = length(cf$keep),
             n_recruitment = sum(e$class %in% c("Recruitment", "Recruitment+Gain") & e$tested),
             n_gain = sum(e$class %in% c("Gain", "Recruitment+Gain") & e$tested),
             n_recruitment_and_gain = sum(e$class == "Recruitment+Gain" & e$tested),
             n_control = sum(e$class == "Control"), n_focal_too_short = sum(e$class != "" & !e$tested),
             focal_root_adjacent = sum(e$tested & e$class != "Control" & e$root_adjacent),
             note = note, set_dir = sub(paste0("^", root, "/?"), "", sdir))
}

tasks <- list()
F <- load_family("PF00144")
vc <- clade_tips(F$tree, "n3035")
bact <- F$ts[domain == "Bacterial", tip]
tasks[[1]] <- write_branch_set("PF00144_Branch", "PF00144", F, c(vc, nearest_tips(F$tree, vc, bact, k = 30, per_query = FALSE)),
  fused_states = FUSED, note = "all-viral clade n3035 (SBL only + virion fusion) + 30 nearest bacterial tips")

F <- load_family("PF13354")
# 10 further bacterial tips outside clade + sister keep the recruitment stem away from the root
inner <- c(clade_tips(F$tree, "n2375"), sister_tips(F$tree, "n2375"))
outer <- nearest_tips(F$tree, inner, setdiff(F$ts[domain == "Bacterial", tip], inner), k = 10, per_query = FALSE)
tasks[[2]] <- write_branch_set("PF13354_Branch", "PF13354", F, c(inner, outer), fused_states = FUSED,
  note = "all-viral clade n2375 (virion / envelope fusion) + bacterial sister clade + 10 nearest outer bacterial tips")
vh <- F$ts[domain == "Viral" & state == "Hydrolytic", tip]
bh <- F$ts[domain == "Bacterial" & state == "Hydrolytic", tip]
tasks[[3]] <- write_branch_set("PF13354_HydroBranch", "PF13354", F, c(vh, nearest_tips(F$tree, vh, bh, k = 3)),
  note = "hitchhiking: viral hydrolytic tips + three nearest bacterial hydrolytic tips each")

F <- load_family("PF00905")
vc <- clade_tips(F$tree, "n3337")
bp <- F$ts[domain == "Bacterial" & state == "Complete_PBP", tip]
tasks[[4]] <- write_branch_set("PF00905_Branch", "PF00905", F, c(vc, nearest_tips(F$tree, vc, bp, k = 30, per_query = FALSE)),
  note = "all-viral complete-PBP clade n3337 + 30 nearest bacterial complete-PBP tips")

tasks <- rbindlist(tasks)
fwrite(tasks, file.path(BR_DIR, "branch_selection_tasks.tsv"), sep = "\t")
print(tasks[, !c("note", "set_dir")])
