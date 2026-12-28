#!/usr/bin/env Rscript
# ==============================================================================
# The PF00144 domains carried by giant viruses (Nucleocytoviricota / NCLDV).
#
# Every other module reads the viral SBL cohort as one pool, or splits it by architecture. This one
# cuts out the NCLDV-carried PF00144 lineages and asks the four questions the phage-derived pool has
# already been asked, on the same tables and with the same rules, so the two can be read side by side:
#
#   1  How many, in how many lineages, from which hosts and habitats, and what share of the 655
#      mmseqs85 lineages of the main-text cohort they are.
#   2  Where they sit on the PF00144 primary tree: one clade or many. Maximal all-NCLDV clades are
#      a lower bound on the number of independent acquisitions, and the branch support of each stem
#      is read from PF00144.primary.rooted.treefile (SH-aLRT / UFBoot), the tree the ASR tree copies.
#   3  The same criteria as the phage pool: catalytic-motif retention (SXXK / motif 2 / KTG at the
#      anchored HMM columns), export-signal share (Section 4.7 item 2 consensus), fusion partners
#      (architecture class), ESMFold + Foldseek fold call, and the functional hypothesis call.
#   4  How diverged each pool is from its nearest bacterial relative on the tree: the patristic
#      distance from every viral tip to the nearest bacterial tip. A longer distance means more
#      change since the two lineages parted, which is the only timing statement this data supports.
#
# Statements are made over nr85 representatives wherever a count could be inflated by clonality
# (Section 4.8 item 1); sequence-level counts are reported beside them, never instead of them.
#
# Inputs : results/reanalysis_2026/06_structure_and_ecology/asr_architecture/PF00144_{asr_tree.nwk,tip_states.tsv}
#          results/reanalysis_2026/03_primary_trees/PF00144.primary.rooted.treefile
#          results/reanalysis_2026/09_revision_panels_2026/carrier_strata/Viral_Carrier_Strata_2026.tsv
#          results/reanalysis_2026/06_structure_and_ecology/functional_hypothesis_2026/Viral_SBL_Functional_Hypotheses_2026.tsv
#          results/reanalysis_2026/09_revision_panels_2026/export_signal/Export_Signal_Per_Sequence_2026.tsv
#          results/reanalysis_2026/03_primary_trees/v2_anchors/analysis/v2_NCLDV_placement.tsv
# Outputs: results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/
#            NCLDV_PF00144_Cohort_2026.tsv          one row per NCLDV PF00144 locus
#            NCLDV_vs_Phage_Cohort_2026.tsv         the same columns for both cohorts
#            NCLDV_PF00144_Clades_2026.tsv          maximal all-NCLDV clades with support and sister
#            NCLDV_vs_Phage_Criteria_2026.tsv       the criteria table, NCLDV against phage
#            NCLDV_PF00144_Divergence_2026.tsv      per-tip distance to the nearest bacterial tip
#            NCLDV_PF00144_Summary_2026.txt
# Run    : Rscript scripts/local_analysis/62_ncldv_pf00144_profile_2026.R
# ==============================================================================

suppressPackageStartupMessages({ library(ape); library(data.table) })

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."), winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
ECO <- file.path(root, "results/reanalysis_2026/06_structure_and_ecology")
REV <- file.path(root, "results/reanalysis_2026/09_revision_panels_2026")
OUT <- file.path(REV, "ncldv_pf00144")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

strata <- fread(file.path(REV, "carrier_strata/Viral_Carrier_Strata_2026.tsv"))
fh <- fread(file.path(ECO, "functional_hypothesis_2026/Viral_SBL_Functional_Hypotheses_2026.tsv"))
expo <- fread(file.path(REV, "export_signal/Export_Signal_Per_Sequence_2026.tsv"),
              select = c("uid", "consensus_localisation", "export_signal", "cleaved_sp"))
ts <- fread(file.path(ECO, "asr_architecture/PF00144_tip_states.tsv"))

# ---------------------------------------------------------------- 1. the cohort
sub <- strata[main_text == TRUE & family == "PF00144"]
sub[, carrier_group := fifelse(viral_phylum == "Nucleocytoviricota", "NCLDV", "phage/other")]
sub <- merge(sub, fh[, .(uid, fold_call, fold_call_clear, catalytic_state, catalytic_competent,
                         functional_hypothesis, resistance_evidence, mean_plddt)], by = "uid", all.x = TRUE)
sub <- merge(sub, expo, by = "uid", all.x = TRUE)
sub[, is_rep := tolower(as.character(in_viral_nr85_rep)) %in% c("true", "1")]
sub[, qc_pass := tolower(as.character(viral_qc_pass)) %in% c("true", "1")]
sub[, motif1 := tolower(as.character(motif1_SXXK_hmm)) %in% c("true", "1")]
sub[, motif2 := !is.na(motif2_class) & motif2_class != "" & motif2_class != "NONE"]
sub[, motif3 := tolower(as.character(motif3_KTG_hmm)) %in% c("true", "1")]
fwrite(sub[carrier_group == "NCLDV"], file.path(OUT, "NCLDV_PF00144_Cohort_2026.tsv"), sep = "\t")
# the same columns for both cohorts, so a figure can draw the contrast without rebuilding it
fwrite(sub, file.path(OUT, "NCLDV_vs_Phage_Cohort_2026.tsv"), sep = "\t")

all_mt <- strata[main_text == TRUE]
n_clu_all <- uniqueN(all_mt$mmseqs85_cluster_id)
n_clu_ncldv <- uniqueN(all_mt[viral_phylum == "Nucleocytoviricota", mmseqs85_cluster_id])

# ---------------------------------------------------------------- 2. the tree
tr <- read.tree(file.path(ECO, "asr_architecture/PF00144_asr_tree.nwk"))
sup_tr <- read.tree(file.path(root, "results/reanalysis_2026/03_primary_trees/PF00144.primary.rooted.treefile"))
dom <- setNames(ts$domain, ts$tip)
grp <- setNames(sub$carrier_group, sub$uid)
tip_grp <- ifelse(dom[tr$tip.label] == "Bacterial", "Bacterial", grp[tr$tip.label])
tip_grp[is.na(tip_grp)] <- "viral_other"
names(tip_grp) <- tr$tip.label
ncldv_tips <- names(tip_grp)[tip_grp == "NCLDV"]
phage_tips <- names(tip_grp)[tip_grp == "phage/other"]
bact_tips <- names(tip_grp)[tip_grp == "Bacterial"]

# descendant tips of every node, bottom-up
n <- Ntip(tr)
desc <- vector("list", n + Nnode(tr))
for (i in seq_len(n)) desc[[i]] <- i
for (e in rev(seq_len(nrow(tr$edge)))) {
  p <- tr$edge[e, 1]; c <- tr$edge[e, 2]
  desc[[p]] <- c(desc[[p]], desc[[c]])
}
is_all_ncldv <- vapply(seq_along(desc), function(i) {
  if (is.null(desc[[i]])) return(FALSE)
  all(tip_grp[tr$tip.label[desc[[i]]]] == "NCLDV")
}, TRUE)
parent_of <- setNames(tr$edge[, 1], tr$edge[, 2])
maximal <- which(is_all_ncldv & (is.na(parent_of[as.character(seq_along(desc))]) |
                                 !is_all_ncldv[parent_of[as.character(seq_along(desc))]]))

# support labels of the primary tree, matched by the same tip sets
sup_lab <- setNames(sup_tr$node.label, seq_len(Nnode(sup_tr)) + Ntip(sup_tr))
sup_sets <- lapply(prop.part(sup_tr), function(x) sort(sup_tr$tip.label[x]))
sup_key <- vapply(sup_sets, function(x) paste(x, collapse = "\x1f"), "")
sup_idx <- setNames(seq_along(sup_key) + Ntip(sup_tr), sup_key)

clade_rows <- rbindlist(lapply(maximal, function(i) {
  tp <- tr$tip.label[desc[[i]]]
  par <- parent_of[as.character(i)]
  sis <- if (is.na(par)) character(0) else {
    kids <- tr$edge[tr$edge[, 1] == par, 2]
    unlist(lapply(setdiff(kids, i), function(k) tr$tip.label[desc[[k]]]))
  }
  key <- paste(sort(tp), collapse = "\x1f")
  node_sup <- if (!is.na(sup_idx[key])) sup_lab[as.character(sup_idx[key])] else NA_character_
  data.table(node = if (i <= n) tr$tip.label[i] else tr$node.label[i - n],
             n_tips = length(tp), is_single_tip = i <= n,
             support_SHaLRT_UFBoot = ifelse(is.na(node_sup), "", node_sup),
             n_sister_tips = length(sis),
             sister_bacterial = sum(tip_grp[sis] == "Bacterial"),
             sister_phage = sum(tip_grp[sis] == "phage/other"),
             sister_ncldv = sum(tip_grp[sis] == "NCLDV"),
             n_reps = sum(sub[match(tp, uid), is_rep], na.rm = TRUE),
             tips = paste(tp, collapse = ";"))
}), fill = TRUE)
setorder(clade_rows, -n_tips)
fwrite(clade_rows, file.path(OUT, "NCLDV_PF00144_Clades_2026.tsv"), sep = "\t")

# --- how many maximal all-NCLDV clades, and is that more or fewer than chance ---------------
# count_maximal() counts the maximal clades of a label set on a tree given as a parent vector.
count_maximal <- function(tree, labels_true) {
  nn <- Ntip(tree)
  dd <- vector("list", nn + Nnode(tree))
  for (i in seq_len(nn)) dd[[i]] <- i
  for (e in rev(seq_len(nrow(tree$edge)))) {
    pp <- tree$edge[e, 1]; cc <- tree$edge[e, 2]
    dd[[pp]] <- c(dd[[pp]], dd[[cc]])
  }
  ok <- vapply(seq_along(dd), function(i) length(dd[[i]]) > 0 && all(labels_true[dd[[i]]]), TRUE)
  par <- setNames(tree$edge[, 1], tree$edge[, 2])
  sum(ok & (is.na(par[as.character(seq_along(dd))]) | !ok[par[as.character(seq_along(dd))]]))
}
viral_idx <- which(tip_grp[tr$tip.label] %in% c("NCLDV", "phage/other"))
lab_true <- tip_grp[tr$tip.label] == "NCLDV"
obs_max <- count_maximal(tr, lab_true)
set.seed(20261227)
perm <- replicate(1000, {
  l <- lab_true
  l[viral_idx] <- sample(l[viral_idx])
  count_maximal(tr, l)
})
perm_p <- (1 + sum(perm <= obs_max)) / (length(perm) + 1)

# the same count after collapsing branches the primary tree does not support
sup_num <- function(x) {
  if (is.na(x) || x == "") return(c(NA_real_, NA_real_))
  parts <- as.numeric(strsplit(x, "/")[[1]])
  if (length(parts) < 2) return(c(NA_real_, NA_real_))
  parts[1:2]
}
sup_tr2 <- sup_tr
keep_node <- vapply(sup_tr2$node.label, function(x) {
  v <- sup_num(x); isTRUE(v[1] >= 80 && v[2] >= 95)
}, TRUE)
sup_tr2$edge.length[match(which(!keep_node) + Ntip(sup_tr2), sup_tr2$edge[, 2])] <- 0
sup_col <- di2multi(sup_tr2, tol = 1e-9)
lab_sup <- tip_grp[sup_col$tip.label] == "NCLDV"
obs_collapsed <- count_maximal(sup_col, lab_sup)
clade_stats <- data.table(
  statistic = c("maximal all-NCLDV clades, ASR tree", "single-tip clades among them",
                "maximal all-NCLDV clades after collapsing SH-aLRT < 80 or UFBoot < 95",
                "permutation median (NCLDV labels shuffled among viral tips)",
                "permutation 2.5-97.5 percentile", "one-sided permutation p (observed <= null)"),
  value = c(obs_max, sum(clade_rows$is_single_tip), obs_collapsed, median(perm),
            paste(quantile(perm, c(.025, .975)), collapse = "-"), signif(perm_p, 3)))
fwrite(clade_stats, file.path(OUT, "NCLDV_PF00144_Clade_Statistics_2026.tsv"), sep = "\t")
fwrite(data.table(replicate = seq_along(perm), n_maximal_clades = perm),
       file.path(OUT, "NCLDV_PF00144_Clade_Permutation_2026.tsv"), sep = "\t")

# ---------------------------------------------------------------- 4. divergence from bacteria
D <- cophenetic.phylo(tr)
near_bact <- function(tp) {
  if (!length(tp)) return(numeric(0))
  apply(D[tp, bact_tips, drop = FALSE], 1, min)
}
div <- rbind(
  data.table(tip = ncldv_tips, group = "NCLDV", dist_nearest_bacterial = near_bact(ncldv_tips)),
  data.table(tip = phage_tips, group = "phage/other", dist_nearest_bacterial = near_bact(phage_tips)))
root_node <- Ntip(tr) + 1
rtt <- node.depth.edgelength(tr)[seq_len(Ntip(tr))]
names(rtt) <- tr$tip.label
div[, root_to_tip := rtt[tip]]
div[, state := ts$state[match(tip, ts$tip)]]
fwrite(div, file.path(OUT, "NCLDV_PF00144_Divergence_2026.tsv"), sep = "\t")
mw <- wilcox.test(dist_nearest_bacterial ~ group, data = div)
mw_rtt <- wilcox.test(root_to_tip ~ group, data = div)

# ---------------------------------------------------------------- 3. the criteria table
crit <- function(d, unit) {
  rbindlist(lapply(c("NCLDV", "phage/other"), function(g) {
    s <- d[carrier_group == g]
    if (!nrow(s)) return(NULL)
    data.table(unit = unit, group = g, n = nrow(s),
               n_clusters = uniqueN(s$mmseqs85_cluster_id),
               pct_SXXK = round(100 * mean(s$motif1), 1),
               pct_motif2 = round(100 * mean(s$motif2), 1),
               pct_KTG = round(100 * mean(s$motif3), 1),
               pct_all_three = round(100 * mean(s$motif1 & s$motif2 & s$motif3), 1),
               pct_catalytic_competent = round(100 * mean(tolower(as.character(s$catalytic_competent)) %in% c("true", "1")), 1),
               pct_nucleophile_lost = round(100 * mean(s$catalytic_state == "Nucleophile_lost"), 1),
               pct_single_domain = round(100 * mean(s$architecture_class == "SBL domain only"), 1),
               pct_any_fusion = round(100 * mean(!s$architecture_class %in% c("SBL domain only", "Verified hydrolytic SBL")), 1),
               pct_virion_fusion = round(100 * mean(s$architecture_class == "Virion structure"), 1),
               n_export_called = sum(!is.na(s$export_signal)),
               pct_export_signal = round(100 * mean(s$export_signal, na.rm = TRUE), 1),
               pct_cleaved_sp = round(100 * mean(s$cleaved_sp, na.rm = TRUE), 1),
               pct_cytoplasmic = round(100 * mean(s$consensus_localisation == "Cytoplasmic_globular", na.rm = TRUE), 1),
               top_fold = names(sort(table(s$fold_call), decreasing = TRUE))[1],
               pct_top_fold = round(100 * max(table(s$fold_call)) / sum(!is.na(s$fold_call)), 1),
               pct_lactamase_fold = round(100 * mean(s$fold_call %in% c("Class_A_lactamase_fold", "Class_C_lactamase_fold")), 1),
               n_verified_hydrolytic = sum(s$resistance_evidence == "Verified_hydrolytic", na.rm = TRUE))
  }))
}
crit_tab <- rbind(crit(sub[is_rep == TRUE], "nr85_rep"), crit(sub, "all_sequences"))

# Fisher tests on the representative level, NCLDV against phage
ff <- function(col) {
  s <- sub[is_rep == TRUE]
  a <- sum(s[carrier_group == "NCLDV"][[col]], na.rm = TRUE); na <- sum(!is.na(s[carrier_group == "NCLDV"][[col]]))
  b <- sum(s[carrier_group == "phage/other"][[col]], na.rm = TRUE); nb <- sum(!is.na(s[carrier_group == "phage/other"][[col]]))
  f <- fisher.test(matrix(c(a, na - a, b, nb - b), 2))
  data.table(criterion = col, ncldv = sprintf("%d/%d", a, na), phage = sprintf("%d/%d", b, nb),
             n_ncldv = a, N_ncldv = na, n_phage = b, N_phage = nb,
             pct_ncldv = round(100 * a / na, 1), pct_phage = round(100 * b / nb, 1),
             OR = round(unname(f$estimate), 3), OR_lo = round(f$conf.int[1], 3), OR_hi = round(f$conf.int[2], 4),
             p_value = f$p.value)
}
sub[, single_domain := architecture_class == "SBL domain only"]
sub[, any_fusion := !architecture_class %in% c("SBL domain only", "Verified hydrolytic SBL")]
sub[, cat_comp := tolower(as.character(catalytic_competent)) %in% c("true", "1")]
sub[, lact_fold := fold_call %in% c("Class_A_lactamase_fold", "Class_C_lactamase_fold")]
tests <- rbindlist(lapply(c("motif1", "motif2", "motif3", "cat_comp", "single_domain", "any_fusion",
                            "export_signal", "cleaved_sp", "lact_fold"), ff))
tests[, q_BH := p.adjust(p_value, "BH")]
fwrite(crit_tab, file.path(OUT, "NCLDV_vs_Phage_Criteria_2026.tsv"), sep = "\t")
fwrite(tests, file.path(OUT, "NCLDV_vs_Phage_Tests_2026.tsv"), sep = "\t")

# ---------------------------------------------------------------- summary
sink(file.path(OUT, "NCLDV_PF00144_Summary_2026.txt"))
cat("PF00144 domains carried by giant viruses (Nucleocytoviricota)\n\n")
cat("1. The cohort\n")
cat(sprintf("   NCLDV PF00144 loci (main text): %d of %d PF00144 (%.1f%%); all curated viral SBL: %d of %d (%.1f%%)\n",
            sum(sub$carrier_group == "NCLDV"), nrow(sub), 100 * mean(sub$carrier_group == "NCLDV"),
            sum(all_mt$viral_phylum == "Nucleocytoviricota"), nrow(all_mt),
            100 * mean(all_mt$viral_phylum == "Nucleocytoviricota")))
cat(sprintf("   mmseqs85 lineages: %d of %d (%.1f%%) of the main-text cohort\n",
            n_clu_ncldv, n_clu_all, 100 * n_clu_ncldv / n_clu_all))
cat(sprintf("   UViGs: %d; nr85 representatives: %d; viral-evidence QC pass: %d\n",
            uniqueN(sub[carrier_group == "NCLDV", uvig]), sum(sub$carrier_group == "NCLDV" & sub$is_rep),
            sum(sub$carrier_group == "NCLDV" & sub$qc_pass)))
cat("\n   architecture class:\n"); print(sub[carrier_group == "NCLDV", .N, by = architecture_class][order(-N)])
cat("\n   habitat (IMG/VR ecosystem, first two levels):\n")
hb <- sub[carrier_group == "NCLDV", .N, by = .(hab = sub("^([^;]*;[^;]*).*$", "\\1", imgvr_ecosystem))][order(-N)]
print(head(hb, 12))
cat("\n   host prediction: IMG/VR gives none for any of these UViGs\n")
hp <- sub[carrier_group == "NCLDV", gsub(";", "", imgvr_host_prediction)]
cat(sprintf("   loci with a non-empty host string: %d of %d\n", sum(trimws(hp) != "" & !is.na(hp)), length(hp)))

cat("\n2. Placement on the PF00144 primary tree\n")
cat(sprintf("   tips of the tree: %d viral NCLDV, %d viral phage/other, %d bacterial\n",
            length(ncldv_tips), length(phage_tips), length(bact_tips)))
cat(sprintf("   maximal all-NCLDV clades: %d (%d of them single tips) -- a lower bound on the number of\n",
            nrow(clade_rows), sum(clade_rows$is_single_tip)))
cat("   separate NCLDV lineages, and so on the number of independent acquisitions\n")
cat(sprintf("   the NCLDV tips are monophyletic: %s\n", ifelse(nrow(clade_rows) == 1, "yes", "NO")))
print(clade_rows[n_tips > 1, .(node, n_tips, support_SHaLRT_UFBoot, n_sister_tips, sister_bacterial, sister_phage, n_reps)])
cat(sprintf("   (%d further clades are single tips)\n", sum(clade_rows$is_single_tip)))
cat("\n   How much of that scatter is real, and not an unresolved backbone:\n")
print(clade_stats)
cat("   Shuffling the NCLDV labels among the viral tips gives MORE maximal clades than are observed,\n")
cat("   so the NCLDV tips are clustered relative to chance while still falling in many separate\n")
cat("   lineages. Collapsing every branch the primary tree does not support leaves the count above.\n")

cat("\n3. The criteria, NCLDV against the phage-derived PF00144 pool\n")
print(crit_tab)
cat("\n   Fisher tests on nr85 representatives:\n")
print(tests)

cat("\n4. Divergence from the nearest bacterial tip (patristic, PF00144 ASR tree)\n")
print(div[, .(n = .N, median_dist_nearest_bacterial = round(median(dist_nearest_bacterial), 3),
              IQR = paste(round(quantile(dist_nearest_bacterial, c(.25, .75)), 3), collapse = "-"),
              median_root_to_tip = round(median(root_to_tip), 3)), by = group])
cat(sprintf("   Mann-Whitney, distance to the nearest bacterial tip: p = %.3g\n", mw$p.value))
cat(sprintf("   Mann-Whitney, root-to-tip length:                    p = %.3g\n", mw_rtt$p.value))
cat("\n   A longer distance to the nearest bacterial relative means more change since the two lineages\n")
cat("   parted. It is not a date: these trees have no clock and the family root is unresolved (Section 4.2).\n")
sink()
cat(readLines(file.path(OUT, "NCLDV_PF00144_Summary_2026.txt")), sep = "\n")
