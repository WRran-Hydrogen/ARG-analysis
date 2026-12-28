#!/usr/bin/env Rscript
# ==============================================================================
# Selection set for the PF00144 domains carried by giant viruses (Nucleocytoviricota).
#
# No HyPhy set of the paper contains an NCLDV tip: the PF00144 architecture sets are built on the
# virion-fusion clade n3035 and on the single-domain clade n2087, and neither holds one
# (62_ncldv_pf00144_profile_2026.R). This script builds the missing contrast with the machinery of
# 16_build_architecture_selection_sets_2026.R, so that it reads on the same scale as Fig. 3C.
#
# Sampling, and why. The 88 NCLDV tips of the PF00144 ASR tree fall in 45 maximal all-NCLDV clades,
# so they are 45 lineages observed 88 times. The set takes ONE tip per maximal all-NCLDV clade --
# the lineage-level unit this project quotes everywhere else (Section 4.8 item 1) -- and matches it
# with the 30 phage-carried single-domain tips and the 15 bacterial single-domain tips nearest to
# that set by mean patristic distance. The result is 90 tips, the size of the published
# PF00905_CompletePBP set (75) rather than of the whole family.
#
# Branch tags: {NCLDV} all tips below are NCLDV, {Phage} all tips below are phage-carried viral,
# {Bacterial} all tips below are bacterial; anything mixed is untagged (a HyPhy nuisance branch).
# Contrasts: NCLDV vs Phage (the one that answers whether the giant-virus copies are under a
# different regime), NCLDV vs Bacterial and Phage vs Bacterial (each pool against the same
# bacterial background, as the published viral-vs-bacterial sets do).
#
# Inputs : asr_architecture/PF00144_{asr_tree.nwk,tip_states.tsv,node_states.tsv}
#          codon_alignments/PF00144.full.hmm_codon.fna
#          09_revision_panels_2026/carrier_strata/Viral_Carrier_Strata_2026.tsv
# Outputs: results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/sets/PF00144_NCLDV/
#          + ncldv_selection_sets.tsv, ncldv_contrasts.tsv
# Run    : Rscript scripts/local_analysis/63_build_ncldv_selection_sets_2026.R
#          then  bash scripts/local_analysis/64_run_ncldv_hyphy_2026.sh
# ==============================================================================

suppressPackageStartupMessages({ library(ape); library(data.table) })

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."), winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
SBL_SOURCE_ONLY <- TRUE
source(file.path(root, "scripts/local_analysis/16_build_architecture_selection_sets_2026.R"))

REV <- file.path(root, "results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144")
SETS_DIR <- file.path(REV, "sets")
dir.create(SETS_DIR, showWarnings = FALSE, recursive = TRUE)

strata <- fread(file.path(root, "results/reanalysis_2026/09_revision_panels_2026/carrier_strata/Viral_Carrier_Strata_2026.tsv"))
PHY <- setNames(strata$viral_phylum, strata$uid)
ARCH <- setNames(strata$architecture_class, strata$uid)

F <- load_family("PF00144")
dom <- setNames(F$ts$domain, F$ts$tip)
state <- setNames(F$ts$state, F$ts$tip)
tips_all <- F$tree$tip.label
grp <- ifelse(dom[tips_all] == "Bacterial", "Bacterial",
              ifelse(PHY[tips_all] %in% "Nucleocytoviricota", "NCLDV", "Phage"))
names(grp) <- tips_all

ncldv <- names(grp)[grp == "NCLDV" & tips_all %in% names(F$cod)]
phage_sblonly <- names(grp)[grp == "Phage" & state[tips_all] == "SBL_only" & tips_all %in% names(F$cod)]
bact_sblonly <- names(grp)[grp == "Bacterial" & state[tips_all] == "SBL_only" & tips_all %in% names(F$cod)]

# one tip per maximal all-NCLDV clade
tr <- F$tree
n <- Ntip(tr)
desc <- vector("list", n + Nnode(tr))
for (i in seq_len(n)) desc[[i]] <- i
for (e in rev(seq_len(nrow(tr$edge)))) desc[[tr$edge[e, 1]]] <- c(desc[[tr$edge[e, 1]]], desc[[tr$edge[e, 2]]])
is_nc <- vapply(seq_along(desc), function(i) length(desc[[i]]) > 0 && all(tr$tip.label[desc[[i]]] %in% ncldv), TRUE)
par <- setNames(tr$edge[, 1], tr$edge[, 2])
maximal <- which(is_nc & (is.na(par[as.character(seq_along(desc))]) | !is_nc[par[as.character(seq_along(desc))]]))
set.seed(20261227)
ncldv_reps <- vapply(maximal, function(i) {
  tp <- tr$tip.label[desc[[i]]]
  tp[1]  # ladderized tree order, deterministic
}, "")
cat("maximal all-NCLDV clades:", length(maximal), "-> one tip each:", length(ncldv_reps), "\n")

ph <- nearest_tips(F$tree, ncldv_reps, phage_sblonly, k = 30, per_query = FALSE)
bc <- nearest_tips(F$tree, ncldv_reps, bact_sblonly, k = 15, per_query = FALSE)
tips <- unique(c(ncldv_reps, ph, bc))
cat("set tips:", length(tips), " NCLDV", length(ncldv_reps), " phage", length(ph), " bacterial", length(bc), "\n")

tag_ncldv <- function(pt) {
  nn <- Ntip(pt)
  child <- pt$edge[, 2]
  out <- vapply(child, function(c) {
    tp <- if (c <= nn) pt$tip.label[c] else extract.clade(pt, c)$tip.label
    g <- unique(grp[tp])
    if (length(g) == 1) g else ""
  }, "")
  data.table(edge = seq_along(child), child = child,
             child_name = ifelse(child <= nn, pt$tip.label[pmin(child, nn)], pt$node.label[pmax(child - nn, 1)]),
             is_tip = child <= nn, group = out)
}

pt <- ladderize(keep.tip(F$tree, tips))
lab <- tag_ncldv(pt)
sdir <- file.path(SETS_DIR, "PF00144_NCLDV")
cf <- write_codon_files(sdir, pt, F)
hid <- cf$hid
ht <- pt
ht$tip.label <- hid
ht$node.label <- paste0("N", seq_len(Nnode(ht)))
tg <- setNames(ifelse(lab$group == "", "", paste0("{", lab$group, "}")), lab$child)
ht$tip.label <- paste0(ht$tip.label, tg[as.character(seq_len(Ntip(ht)))])
inn <- Ntip(ht) + seq_len(Nnode(ht))
ht$node.label <- ifelse(inn == Ntip(ht) + 1, ht$node.label, paste0(ht$node.label, tg[as.character(inn)]))
writeLines(write.tree(ht), file.path(sdir, "tree.nwk"))
lab[, hyphy_name := ifelse(is_tip, hid[pmin(child, Ntip(ht))], paste0("N", child - Ntip(ht)))]
fwrite(lab, file.path(sdir, "branch_labels.tsv"), sep = "\t")
mp <- cf$map
mp[, carrier_group := grp[orig_uid]]
mp[, architecture_class := ARCH[orig_uid]]
fwrite(mp, file.path(sdir, "id_map.tsv"), sep = "\t")

cnt <- lab[, .N, by = group]
tt <- data.table(set_id = "PF00144_NCLDV", family = "PF00144", n_seqs = Ntip(pt), n_codons = length(cf$keep),
                 n_NCLDV = length(ncldv_reps), n_phage = length(ph), n_bacterial = length(bc),
                 n_br_NCLDV = cnt[group == "NCLDV", N][1], n_br_Phage = cnt[group == "Phage", N][1],
                 n_br_Bacterial = cnt[group == "Bacterial", N][1], n_br_untagged = cnt[group == "", N][1],
                 tree_length = round(sum(pt$edge.length), 3),
                 note = "one tip per maximal all-NCLDV clade + 30 nearest phage single-domain + 15 nearest bacterial single-domain",
                 set_dir = sub(paste0("^", root, "/?"), "", sdir))
print(tt)

# ---- tip-only tagging --------------------------------------------------------------------------
# The NCLDV tips are polyphyletic (45 maximal clades), so an internal branch of the PRUNED tree whose
# descendants are all NCLDV is not an NCLDV branch: in the full tree that path also leads to phage and
# bacterial tips that pruning removed. The clade rule above is the one every published architecture set
# uses, and it is kept as a sensitivity; the primary reading is this tree, where only terminal branches
# carry a pool tag and every internal branch is a HyPhy nuisance branch.
write_tiponly <- function(sdir_from, sdir_to, pt_in, cf_in) {
  dir.create(sdir_to, showWarnings = FALSE, recursive = TRUE)
  for (f in c("codon.fna", "col_map.tsv", "id_map.tsv")) file.copy(file.path(sdir_from, f), file.path(sdir_to, f), overwrite = TRUE)
  ht <- pt_in
  ht$tip.label <- paste0(cf_in$hid, ifelse(grp[pt_in$tip.label] == "", "", paste0("{", grp[pt_in$tip.label], "}")))
  ht$node.label <- paste0("N", seq_len(Nnode(ht)))
  writeLines(write.tree(ht), file.path(sdir_to, "tree.nwk"))
  data.table(tip = pt_in$tip.label, hyphy_name = cf_in$hid, group = grp[pt_in$tip.label])
}
sdir_t <- file.path(SETS_DIR, "PF00144_NCLDV_tiponly")
lt <- write_tiponly(sdir, sdir_t, pt, cf)
fwrite(lt, file.path(sdir_t, "branch_labels.tsv"), sep = "\t")
tt <- rbind(tt, data.table(set_id = "PF00144_NCLDV_tiponly", family = "PF00144", n_seqs = Ntip(pt),
                           n_codons = length(cf$keep), n_NCLDV = length(ncldv_reps), n_phage = length(ph),
                           n_bacterial = length(bc), n_br_NCLDV = sum(lt$group == "NCLDV"),
                           n_br_Phage = sum(lt$group == "Phage"), n_br_Bacterial = sum(lt$group == "Bacterial"),
                           n_br_untagged = Ntip(pt) + Nnode(pt) - 1 - nrow(lt),
                           tree_length = round(sum(pt$edge.length), 3),
                           note = "same alignment and topology as PF00144_NCLDV, but only terminal branches carry a pool tag",
                           set_dir = sub(paste0("^", root, "/?"), "", sdir_t)))
cat("tip-only set: NCLDV", sum(lt$group == "NCLDV"), "Phage", sum(lt$group == "Phage"),
    "Bacterial", sum(lt$group == "Bacterial"), "branches tagged;", Ntip(pt) + Nnode(pt) - 1 - nrow(lt), "untagged\n")

# ---- shallow sensitivity subset -------------------------------------------------------------
# The broad set spans the whole depth of PF00144 (tree length above), so third positions will be
# saturated and only the direction of K is readable. The shallow subset is the clade of the set's
# own tree with >= 4 NCLDV and >= 4 phage tips and the smallest median patristic distance, the rule
# 16_build_architecture_selection_sets_2026.R uses for every architecture set.
D <- cophenetic.phylo(pt)
best <- NULL; best_med <- Inf
for (i in (Ntip(pt) + 1):(Ntip(pt) + Nnode(pt))) {
  tp <- extract.clade(pt, i)$tip.label
  if (sum(grp[tp] == "NCLDV") < 4 || sum(grp[tp] == "Phage") < 4) next
  m <- median(D[tp, tp][upper.tri(D[tp, tp])])
  if (m < best_med) { best_med <- m; best <- tp }
}
if (!is.null(best) && length(best) < Ntip(pt)) {
  pts <- ladderize(keep.tip(F$tree, best))
  labs <- tag_ncldv(pts)
  sdir2 <- file.path(SETS_DIR, "PF00144_NCLDV_shallow")
  cf2 <- write_codon_files(sdir2, pts, F)
  ht2 <- pts
  ht2$tip.label <- cf2$hid
  ht2$node.label <- paste0("N", seq_len(Nnode(ht2)))
  tg2 <- setNames(ifelse(labs$group == "", "", paste0("{", labs$group, "}")), labs$child)
  ht2$tip.label <- paste0(ht2$tip.label, tg2[as.character(seq_len(Ntip(ht2)))])
  inn2 <- Ntip(ht2) + seq_len(Nnode(ht2))
  ht2$node.label <- ifelse(inn2 == Ntip(ht2) + 1, ht2$node.label, paste0(ht2$node.label, tg2[as.character(inn2)]))
  writeLines(write.tree(ht2), file.path(sdir2, "tree.nwk"))
  labs[, hyphy_name := ifelse(is_tip, cf2$hid[pmin(child, Ntip(ht2))], paste0("N", child - Ntip(ht2)))]
  fwrite(labs, file.path(sdir2, "branch_labels.tsv"), sep = "\t")
  mp2 <- cf2$map; mp2[, carrier_group := grp[orig_uid]]; mp2[, architecture_class := ARCH[orig_uid]]
  fwrite(mp2, file.path(sdir2, "id_map.tsv"), sep = "\t")
  cnt2 <- labs[, .N, by = group]
  tt2 <- data.table(set_id = "PF00144_NCLDV_shallow", family = "PF00144", n_seqs = Ntip(pts),
                    n_codons = length(cf2$keep), n_NCLDV = sum(grp[pts$tip.label] == "NCLDV"),
                    n_phage = sum(grp[pts$tip.label] == "Phage"),
                    n_bacterial = sum(grp[pts$tip.label] == "Bacterial"),
                    n_br_NCLDV = cnt2[group == "NCLDV", N][1], n_br_Phage = cnt2[group == "Phage", N][1],
                    n_br_Bacterial = cnt2[group == "Bacterial", N][1], n_br_untagged = cnt2[group == "", N][1],
                    tree_length = round(sum(pts$edge.length), 3),
                    note = sprintf("shallow subset of PF00144_NCLDV: smallest-median-distance clade with >= 4 NCLDV and >= 4 phage tips (median %.3f)", best_med),
                    set_dir = sub(paste0("^", root, "/?"), "", sdir2))
  tt <- rbind(tt, tt2)
  print(tt2)
}
fwrite(tt, file.path(REV, "ncldv_selection_sets.tsv"), sep = "\t")

contr <- CJ(set_id = unique(tt$set_id), k = 1:3)[, .(
  set_id,
  run_id = c("NCLDVvsPhage", "NCLDVvsBact", "PhageVsBact")[k],
  test = c("NCLDV", "NCLDV", "Phage")[k],
  reference = c("Phage", "Bacterial", "Bacterial")[k],
  purpose = c("giant-virus copies against phage copies of the same single-domain class",
              "giant-virus copies against their bacterial single-domain background",
              "phage copies against the same bacterial background (the comparison for the row above)")[k])]
fwrite(contr, file.path(REV, "ncldv_contrasts.tsv"), sep = "\t")
cat("contrasts written:", nrow(contr), "\n")
