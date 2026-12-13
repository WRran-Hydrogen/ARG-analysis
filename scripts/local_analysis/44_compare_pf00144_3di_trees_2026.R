#!/usr/bin/env Rscript
# ==============================================================================
# Comparison of the PF00144 structure-set trees (script 43): amino acids (aa), 3Di (tdi), both (aa_tdi), with the
# primary sequence tree and the v2 functional-anchor tree pruned to the same taxa. All comparisons are root-free
# (bipartitions, parsimony steps, patristic distances), so no rooting choice enters.
#
# Usage : Rscript scripts/local_analysis/44_compare_pf00144_3di_trees_2026.R [tree_dir]
#         tree_dir defaults to struct_3di_PF00144/trees; trees that are not there yet are skipped.
# Input : struct_3di_PF00144/trees/{aa,tdi,aa_tdi}.treefile (node labels SH-aLRT/UFBoot),
#         struct_3di_PF00144/PF00144.struct.taxa.tsv, 03_primary_trees/PF00144.primary.rooted.treefile,
#         v2_anchors/trees/PF00144/PF00144.v2.hmm_out.treefile, v2_anchors/analysis/v2_tip_assignments.tsv
# Groups: references carry a functional group. Anchors (ANCHOR|PF00144|<group>|<accession>, AlphaFold DB models)
#         take theirs from the label; the crystals (REF|<class>|<pdb>) are put in the matching anchor group
#         (AmpC -> Class_C_lactamase_AmpC, R61 -> DD_peptidase_LMM_PBP_R61_like, DAP -> D_aminopeptidase_..., 
#         Esterase_VIII -> Family_VIII_esterase_EstB_like). ref_class is the Foldseek best6 vocabulary of a reference
#         (empty for the groups that have no Foldseek class).
# Tests : 1 branch support per tree (internal branches; UFBoot >= 95, and SH-aLRT >= 80 with UFBoot >= 95);
#         2 topology on the viral tips: normalised Robinson-Foulds distance, and for every ordered pair the supported
#           bipartitions (UFBoot >= 95) of tree X that are present in tree Y / incompatible with a supported one of Y;
#         3 Fitch parsimony steps of viral tip traits on each tree (fewer = more clustered), with a tip-label
#           permutation null on the aa tree: Foldseek best6_class (derived from the same models as the 3Di letters,
#           so not independent of tdi), motif 2 / motif 3 state, viral phylum, localisation;
#         4 functional groups with >= 2 references: is there a bipartition holding exactly the group, and its support;
#         5 nearest reference by patristic distance for every viral tip, against the Foldseek best6_class;
#         6 anchor-group assignment of the viral tips, the rule of v2_tip_assignments.tsv made root-free: among the
#           bipartitions, take the smallest side that holds the tip and at least one anchor; one group on that side =
#           resolved, several = unresolved; supported = resolved and UFBoot >= 95 on that split. Anchors only (the
#           crystals are not in the v2 tree), on the same taxa in every tree: the structure trees, and the v2 tree
#           pruned to these viral tips and anchors. The assignments of v2_tip_assignments.tsv (full v2 tree, rooted)
#           are reported alongside. NCLDV tips (viral_phylum Nucleocytoviricota) are summarised separately.
#           Pruning keeps the support label of each remaining node, so a pruned split can carry the support of a
#           larger original clade; the pruned v2 numbers are therefore an approximation.
# Output: struct_3di_PF00144/analysis/{Tree_Support,Tree_Pairwise_Topology,Trait_Parsimony,Reference_Group_Monophyly,
#         Nearest_Reference_Per_Tip,Nearest_Reference_Agreement,Anchor_Assignment_Per_Tip,Anchor_Assignment_Summary,
#         Anchor_Assignment_Agreement}_2026.tsv, Struct_3Di_Tree_Comparison_report.txt
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phangorn) })
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "..", ".."))
R <- file.path(root, "results", "reanalysis_2026")
D <- file.path(R, "03_primary_trees", "struct_3di_PF00144")
a <- commandArgs(trailingOnly = TRUE)
TD <- if (length(a) >= 1) a[1] else file.path(D, "trees")
OUT <- file.path(D, "analysis"); dir.create(OUT, showWarnings = FALSE)
NPERM <- 999; SEED <- 20261206
CRYSTAL_GROUP <- c(AmpC = "Class_C_lactamase_AmpC", R61 = "DD_peptidase_LMM_PBP_R61_like",
                   DAP = "D_aminopeptidase_D_stereospecific_amidase", Esterase_VIII = "Family_VIII_esterase_EstB_like")
rep_lines <- character()
say <- function(...) { s <- sprintf(...); rep_lines <<- c(rep_lines, s); cat(s, sep = "\n") }
show <- function(df) say("%s", paste(capture.output(print(df, row.names = FALSE)), collapse = "\n"))
wr <- function(df, f) write.table(df, file.path(OUT, f), sep = "\t", row.names = FALSE, quote = FALSE)

taxa <- read.delim(file.path(D, "PF00144.struct.taxa.tsv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
is_anchor <- grepl("^ANCHOR\\|", taxa$name)
taxa$group <- ifelse(is_anchor, sapply(strsplit(taxa$name, "|", fixed = TRUE), function(p) p[3]),
                     ifelse(taxa$kind == "reference", CRYSTAL_GROUP[taxa$ref_class], NA))
names_avail <- c("aa", "tdi", "aa_tdi")
names_avail <- names_avail[file.exists(file.path(TD, paste0(names_avail, ".treefile")))]
stopifnot(length(names_avail) >= 1)
trees <- setNames(lapply(names_avail, function(p) unroot(read.tree(file.path(TD, paste0(p, ".treefile"))))), names_avail)
for (t in trees) stopifnot(setequal(t$tip.label, taxa$name))
labs <- sort(taxa$name)
viral_tips <- taxa$name[taxa$kind == "viral_tip"]
anchors <- taxa$name[is_anchor]
prim <- read.tree(file.path(R, "03_primary_trees", "PF00144.primary.rooted.treefile"))
prim <- unroot(keep.tip(prim, viral_tips)); prim$node.label <- NULL
v2full <- read.tree(file.path(R, "03_primary_trees", "v2_anchors", "trees", "PF00144", "PF00144.v2.hmm_out.treefile"))
stopifnot(all(c(viral_tips, anchors) %in% v2full$tip.label))
v2 <- unroot(keep.tip(v2full, c(viral_tips, anchors)))

# bipartitions of a tree over a tip set: logical matrix (rows = internal branches) with support columns
splits_of <- function(tr, tips) {
  tr <- unroot(keep.tip(tr, tips)); tips <- sort(tips)
  pp <- prop.part(tr)
  lab <- attr(pp, "labels")
  nl <- if (is.null(tr$node.label)) rep(NA_character_, tr$Nnode) else tr$node.label
  rows <- list(); alrt <- ufb <- numeric()
  for (i in seq_along(pp)) {
    s <- tips %in% lab[pp[[i]]]
    if (sum(s) < 2 || sum(!s) < 2) next
    if (s[1]) s <- !s                       # canonical side: without the first tip
    sup <- suppressWarnings(as.numeric(strsplit(nl[i], "/", fixed = TRUE)[[1]]))
    rows[[length(rows) + 1]] <- s
    alrt <- c(alrt, if (length(sup) == 2) sup[1] else NA); ufb <- c(ufb, if (length(sup) == 2) sup[2] else NA)
  }
  m <- do.call(rbind, rows); colnames(m) <- tips
  key <- apply(m, 1, function(r) paste(which(r), collapse = ","))
  dup <- duplicated(key)                    # the two root-adjacent branches of a rooted input give one split
  list(m = m[!dup, , drop = FALSE], key = key[!dup], alrt = alrt[!dup], ufb = ufb[!dup], tips = tips)
}
incompatible <- function(a, B) apply(B, 1, function(b) any(a & b) && any(a & !b) && any(!a & b) && any(!a & !b))

say("PF00144 structure-set trees in %s: %s", TD, paste(names_avail, collapse = ", "))
say("Taxa %d: %d viral tips, %d references (%d AlphaFold anchor models, %d crystals)", nrow(taxa), length(viral_tips),
    sum(taxa$kind == "reference"), length(anchors), sum(taxa$kind == "reference") - length(anchors))

# ---- 1 support
sp <- lapply(trees, splits_of, tips = labs)
support <- do.call(rbind, lapply(names(sp), function(n) with(sp[[n]], data.frame(
  tree = n, internal_branches = length(ufb), median_UFBoot = median(ufb), mean_UFBoot = round(mean(ufb), 1),
  n_UFBoot_ge95 = sum(ufb >= 95), share_UFBoot_ge95 = round(mean(ufb >= 95), 3),
  n_alrt80_UFBoot95 = sum(ufb >= 95 & alrt >= 80), share_alrt80_UFBoot95 = round(mean(ufb >= 95 & alrt >= 80), 3),
  tree_length = round(sum(trees[[n]]$edge.length), 2)))))
wr(support, "Tree_Support_2026.tsv")
say(""); say("=== 1 Branch support (all taxa) ==="); show(support)

# ---- 2 topology
allt <- c(trees, list(primary_pruned = prim, v2_pruned = v2))
spv <- lapply(allt, splits_of, tips = viral_tips)
pairs <- expand.grid(x = names(allt), y = names(allt), stringsAsFactors = FALSE); pairs <- pairs[pairs$x != pairs$y, ]
topo <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
  X <- spv[[pairs$x[i]]]; Y <- spv[[pairs$y[i]]]
  rf <- (sum(!X$key %in% Y$key) + sum(!Y$key %in% X$key)) / (length(X$key) + length(Y$key))
  sx <- which(!is.na(X$ufb) & X$ufb >= 95); sy <- which(!is.na(Y$ufb) & Y$ufb >= 95)
  conf <- if (length(sx) && length(sy)) sum(vapply(sx, function(j) any(incompatible(X$m[j, ], Y$m[sy, , drop = FALSE])), logical(1))) else NA
  data.frame(tree_x = pairs$x[i], tree_y = pairs$y[i], normalised_RF = round(rf, 3),
             x_supported_splits = if (length(sx)) length(sx) else NA,
             present_in_y = if (length(sx)) sum(X$key[sx] %in% Y$key) else NA,
             share_present_in_y = if (length(sx)) round(mean(X$key[sx] %in% Y$key), 3) else NA,
             conflict_with_supported_y = conf)
}))
wr(topo, "Tree_Pairwise_Topology_2026.tsv")
say(""); say("=== 2 Topology on the %d viral tips (supported = UFBoot >= 95; primary_pruned has no support values; v2_pruned carries the labels of the full v2 tree) ===", length(viral_tips)); show(topo)

# ---- 3 trait parsimony
fitch <- function(tr, v) {
  v <- v[!is.na(v)]; sub <- keep.tip(tr, names(v)); lev <- sort(unique(v))
  parsimony(sub, phyDat(matrix(v[sub$tip.label], ncol = 1, dimnames = list(sub$tip.label, NULL)), type = "USER", levels = lev), method = "fitch")
}
tv <- taxa[taxa$kind == "viral_tip", ]
traits <- list(struct_best6_class = tv$struct_best6_class, motif2_state = tv$motif2_state, motif3_state = tv$motif3_state,
               viral_phylum = ifelse(tv$viral_phylum %in% c("Unassigned"), NA, tv$viral_phylum),
               localisation = ifelse(tv$localisation == "Unresolved", NA, tv$localisation))
set.seed(SEED)
ref_tree <- allt[[names_avail[1]]]
pars <- do.call(rbind, lapply(names(traits), function(n) {
  v <- setNames(traits[[n]], tv$name); v <- v[!is.na(v)]
  null <- replicate(NPERM, fitch(ref_tree, setNames(sample(v), names(v))))
  st <- sapply(allt, fitch, v = v)
  data.frame(trait = n, n_tips = length(v), n_states = length(unique(v)), t(st),
             null_mean = round(mean(null), 1), null_tree = names_avail[1], max_steps = length(v) - max(table(v)), check.names = FALSE)
}))
wr(pars, "Trait_Parsimony_2026.tsv")
say(""); say("=== 3 Fitch steps of viral tip traits (fewer = more clustered) ==="); show(pars)

# ---- 4 functional groups of the references
ref <- taxa[taxa$kind == "reference", ]
grp <- split(ref$name, ref$group); grp <- grp[lengths(grp) >= 2]
mono_one <- function(g, n, members, S, tipset) {
  s <- tipset %in% members; if (s[1]) s <- !s
  j <- match(paste(which(s), collapse = ","), S$key)
  data.frame(group = g, n_members = length(members), tree = n, exact_bipartition = !is.na(j),
             SH_aLRT = if (is.na(j)) NA else S$alrt[j], UFBoot = if (is.na(j)) NA else S$ufb[j])
}
mono <- do.call(rbind, lapply(names(grp), function(g) do.call(rbind, lapply(names(trees), function(n) mono_one(g, n, grp[[g]], sp[[n]], labs)))))
# same test with anchors only, on the structure trees and the pruned v2 tree (same taxa)
at <- sort(c(viral_tips, anchors))
spa <- lapply(c(trees, list(v2_pruned = v2)), splits_of, tips = at)
agrp <- split(anchors, taxa$group[match(anchors, taxa$name)]); agrp <- agrp[lengths(agrp) >= 2]
mono_a <- do.call(rbind, lapply(names(agrp), function(g) do.call(rbind, lapply(names(spa), function(n) mono_one(g, n, agrp[[g]], spa[[n]], at)))))
mono_a$taxon_set <- "viral tips + anchors"; mono$taxon_set <- "all taxa (anchors + crystals)"
mono_all <- rbind(mono, mono_a)
wr(mono_all, "Reference_Group_Monophyly_2026.tsv")
say(""); say("=== 4 Functional groups with >= 2 references: exact bipartition and its support ===")
wide <- reshape(mono_a[, c("group", "n_members", "tree", "UFBoot")], idvar = c("group", "n_members"), timevar = "tree", direction = "wide")
names(wide) <- sub("^UFBoot\\.", "", names(wide))
say("Anchors only (viral tips + anchors; UFBoot of the exact bipartition, NA = not a clade):"); show(wide)
say("Groups that are a clade: %s", paste(sapply(names(spa), function(n) sprintf("%s %d/%d", n, sum(mono_a$exact_bipartition[mono_a$tree == n]), length(agrp))), collapse = ", "))
say("Same, all references (crystals in their anchor group): %s",
    paste(sapply(names(trees), function(n) sprintf("%s %d/%d", n, sum(mono$exact_bipartition[mono$tree == n]), length(grp))), collapse = ", "))

# ---- 5 nearest reference
refs <- ref$name; rgroup <- setNames(ref$group, refs); rclass <- setNames(ref$ref_class, refs)
near <- do.call(rbind, lapply(names(trees), function(n) {
  d <- cophenetic(trees[[n]])[viral_tips, refs, drop = FALSE]
  nr <- refs[apply(d, 1, which.min)]
  data.frame(tree = n, tip = viral_tips, nearest_reference = nr, nearest_group = rgroup[nr],
             nearest_ref_class = rclass[nr], distance = round(apply(d, 1, min), 4))
}))
near <- merge(near, tv[, c("name", "struct_best6_class", "viral_phylum", "motif2_state")], by.x = "tip", by.y = "name")
wr(near, "Nearest_Reference_Per_Tip_2026.tsv")
nb <- near[!is.na(near$struct_best6_class), ]
agree <- do.call(rbind, lapply(split(nb, nb$tree), function(x) {
  ok <- !is.na(x$nearest_ref_class) & x$nearest_ref_class == x$struct_best6_class
  data.frame(tree = x$tree[1], n_tips = nrow(x), nearest_has_best6_class = sum(!is.na(x$nearest_ref_class)),
             agree_with_best6 = sum(ok), share = round(mean(ok), 3),
             NCLDV_n = sum(x$viral_phylum %in% "Nucleocytoviricota"), NCLDV_agree = sum(ok & x$viral_phylum %in% "Nucleocytoviricota"))
}))
wr(agree, "Nearest_Reference_Agreement_2026.tsv")
say(""); say("=== 5 Nearest reference by patristic distance vs Foldseek best6_class (tips with a class) ==="); show(agree)
say("Nearest-reference group per tree (all %d viral tips):", length(viral_tips))
say("%s", paste(capture.output(print(t(table(near$tree, near$nearest_group)))), collapse = "\n"))

# ---- 6 anchor-group assignment
agroup <- setNames(taxa$group[match(anchors, taxa$name)], anchors)
assign_tips <- function(S) {
  is_a <- S$tips %in% anchors
  do.call(rbind, lapply(viral_tips, function(tip) {
    j <- match(tip, S$tips)
    side <- S$m; flip <- !side[, j]; side[flip, ] <- !side[flip, ]   # side of every split that holds the tip
    na <- side %*% is_a; size <- rowSums(side)
    ok <- which(na >= 1)
    k <- ok[which.min(size[ok])]
    g <- sort(unique(agroup[S$tips[side[k, ] & is_a]]))
    data.frame(tip = tip, n_groups = length(g), assignment = if (length(g) == 1) g else paste0("unresolved: ", paste(g, collapse = " / ")),
               clade_size = size[k], UFBoot = S$ufb[k], SH_aLRT = S$alrt[k])
  }))
}
asg <- do.call(rbind, lapply(names(spa), function(n) cbind(tree = n, assign_tips(spa[[n]]))))
asg$resolved <- asg$n_groups == 1
asg$supported <- asg$resolved & !is.na(asg$UFBoot) & asg$UFBoot >= 95
va <- read.delim(file.path(R, "03_primary_trees", "v2_anchors", "analysis", "v2_tip_assignments.tsv"), stringsAsFactors = FALSE)
va <- va[va$family == "PF00144" & va$tip %in% viral_tips, ]
asg <- rbind(asg, data.frame(tree = "v2_full_table", tip = va$tip, n_groups = va$n_groups, assignment = va$assignment,
                             clade_size = va$clade_size, UFBoot = va$node_UFBoot, SH_aLRT = va$node_SH,
                             resolved = va$n_groups == 1, supported = va$supported %in% c(TRUE, "TRUE")))
asg$ncldv <- tv$viral_phylum[match(asg$tip, tv$name)] %in% "Nucleocytoviricota"
wr(asg, "Anchor_Assignment_Per_Tip_2026.tsv")
summ <- do.call(rbind, lapply(split(asg, asg$tree), function(x) data.frame(
  tree = x$tree[1], viral_tips = nrow(x), resolved = sum(x$resolved), supported = sum(x$supported),
  median_UFBoot = median(x$UFBoot, na.rm = TRUE), NCLDV = sum(x$ncldv), NCLDV_resolved = sum(x$resolved & x$ncldv),
  NCLDV_supported = sum(x$supported & x$ncldv), NCLDV_median_UFBoot = median(x$UFBoot[x$ncldv], na.rm = TRUE),
  NCLDV_AmpC = sum(x$ncldv & x$assignment == "Class_C_lactamase_AmpC"))))
summ <- summ[match(c(names(spa), "v2_full_table"), summ$tree), ]
wr(summ, "Anchor_Assignment_Summary_2026.tsv")
say(""); say("=== 6 Anchor-group assignment of the viral tips (root-free smallest side with >= 1 anchor; supported = UFBoot >= 95) ===")
show(summ)
wa <- reshape(asg[, c("tree", "tip", "assignment", "resolved")], idvar = "tip", timevar = "tree", direction = "wide")
ag <- do.call(rbind, lapply(setdiff(unique(asg$tree), "v2_pruned"), function(n) {
  r1 <- wa[[paste0("resolved.", n)]]; r2 <- wa$resolved.v2_pruned; both <- r1 & r2
  data.frame(tree = n, versus = "v2_pruned", both_resolved = sum(both),
             same_group = sum(both & wa[[paste0("assignment.", n)]] == wa$assignment.v2_pruned))
}))
wr(ag, "Anchor_Assignment_Agreement_2026.tsv")
say("Agreement with the pruned v2 tree on tips resolved in both:"); show(ag)
for (n in names(spa)) {
  x <- asg[asg$tree == n & asg$ncldv & asg$resolved, ]
  if (nrow(x)) say("NCLDV resolved on %s: %s", n, paste(names(table(x$assignment)), table(x$assignment), sep = " ", collapse = "; "))
}
writeLines(rep_lines, file.path(OUT, "Struct_3Di_Tree_Comparison_report.txt"))
