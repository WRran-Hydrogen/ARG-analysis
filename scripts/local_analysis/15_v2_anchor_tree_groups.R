# Functional-group assignment and viral / NCLDV placement on the v2 anchor trees
# (results/reanalysis_2026/03_primary_trees/v2_anchors/trees/<PF>/<PF>.v2.hmm_out.treefile, IQ-TREE, labels "SH-aLRT/UFBoot").
#
# Rooting: <PF>.v2.mad_rooted.treefile from scripts/hpc/04_hgt_inference/14_mad_root_v2_anchor_trees.py
#   (sister-PRE outgroup dropped, MAD on the ingroup with anchors, as for the primary trees). The outgroup is
#   not monophyletic in any v2 tree (12-18 of 24 outgroup tips nest inside the ingroup on every outgroup root).
# Assignment: each ingroup non-anchor tip takes the anchor groups found in the smallest clade that holds it
#   and at least one anchor (same rule as fasttree_preview/summary.txt). One group = assigned; several = unresolved.
#   "supported" additionally requires UFBoot >= 95 on that clade.
# Origin: Tree_Tip_Annotations_Merged.tsv (Bacterial / Viral); NCLDV = used_phylum Nucleocytoviricota in
#   QC_Viral_Origin_Audit_PerSequence.tsv; viral QC failures (QC_exclude) are flagged, not removed.
#   Tips in config/manual_exclude_uids.tsv are dropped before any assignment.
#
# Usage: Rscript scripts/local_analysis/15_v2_anchor_tree_groups.R   (from the repository root)
suppressMessages({ library(ape); library(phangorn); library(data.table) })

FAMS <- c("PF00144", "PF00905", "PF13354")
EXCL <- fread("config/manual_exclude_uids.tsv")$uid   # removed from all downstream analyses
OUT  <- "results/reanalysis_2026/03_primary_trees/v2_anchors/analysis"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

ann <- fread("results/reanalysis_2026/03_primary_trees/Tree_Tip_Annotations_Merged.tsv",
             select = c("uid", "origin", "taxon_group", "viral_origin_tier"))
qc  <- fread("results/reanalysis_2026/01_curation_and_context/QC_audit_2026-12-02/QC_Viral_Origin_Audit_PerSequence.tsv",
             select = c("uid", "used_phylum", "QC_exclude"))
ann <- merge(ann, qc, by = "uid", all.x = TRUE)
ann[, cls := fifelse(origin == "Viral" & used_phylum %in% "Nucleocytoviricota", "NCLDV",
             fifelse(origin == "Viral", "viral", "bacterial"))]
ann[, qc_fail := origin == "Viral" & QC_exclude %in% c(TRUE, "True")]

all_tips <- list(); grp_tab <- list(); mono_tab <- list(); fam_sum <- list()
for (fam in FAMS) {
  t  <- read.tree(sprintf("results/reanalysis_2026/03_primary_trees/v2_anchors/trees/%s/%s.v2.mad_rooted.treefile", fam, fam))
  t  <- drop.tip(t, intersect(EXCL, t$tip.label))
  nt <- Ntip(t); lab <- t$tip.label
  sup <- strsplit(ifelse(is.na(t$node.label) | t$node.label == "", "NA/NA", t$node.label), "/")
  sh  <- suppressWarnings(as.numeric(sapply(sup, `[`, 1)))
  uf  <- suppressWarnings(as.numeric(sapply(sup, `[`, 2)))
  is_anchor <- startsWith(lab, "ANCHOR|")
  agrp <- ifelse(is_anchor, sapply(strsplit(lab, "|", fixed = TRUE), `[`, 3), NA_character_)

  desc <- Descendants(t, (nt + 1):(nt + t$Nnode), "tips")
  node_groups <- lapply(desc, function(d) sort(unique(agrp[d][!is.na(agrp[d])])))
  anc <- Ancestors(t, seq_len(nt), "all")

  rows <- lapply(which(!is_anchor), function(i) {
    for (a in anc[[i]]) {
      g <- node_groups[[a - nt]]
      if (length(g)) return(data.table(tip = lab[i], node = a, groups = paste(g, collapse = " / "),
                                       n_groups = length(g), clade_size = length(desc[[a - nt]]),
                                       node_SH = sh[a - nt], node_UFBoot = uf[a - nt]))
    }
    data.table(tip = lab[i], node = NA_integer_, groups = NA_character_, n_groups = 0L,
               clade_size = NA_integer_, node_SH = NA_real_, node_UFBoot = NA_real_)
  })
  tips <- rbindlist(rows)
  tips[, family := fam]
  tips <- merge(tips, ann, by.x = "tip", by.y = "uid", all.x = TRUE)
  tips[, assignment := fifelse(n_groups == 1, groups, paste0("unresolved: ", groups))]
  tips[, supported := n_groups == 1 & node_UFBoot >= 95]
  all_tips[[fam]] <- tips

  g <- tips[, .(n = .N, bacterial = sum(cls == "bacterial"), viral = sum(cls == "viral"),
                NCLDV = sum(cls == "NCLDV"), viral_qc_pass = sum(cls != "bacterial" & !qc_fail),
                supported_UFBoot95 = sum(supported)), by = .(family, assignment)][order(-(viral + NCLDV), -n)]
  grp_tab[[fam]] <- g

  for (G in sort(unique(na.omit(agrp)))) {
    a_tips <- which(agrp %in% G)
    if (length(a_tips) == 1) {
      mono_tab[[paste(fam, G)]] <- data.table(family = fam, group = G, n_anchors = 1L, status = "single anchor",
                                              other_anchor_groups = "", clade_size = NA, UFBoot = NA, SH = NA)
      next
    }
    m <- getMRCA(t, a_tips); d <- desc[[m - nt]]
    oth <- table(agrp[d][!is.na(agrp[d]) & agrp[d] != G])
    mono_tab[[paste(fam, G)]] <- data.table(
      family = fam, group = G, n_anchors = length(a_tips),
      status = if (length(oth)) "mixed" else "monophyletic",
      other_anchor_groups = paste(sprintf("%s:%d", names(oth), as.integer(oth)), collapse = ", "),
      clade_size = length(d), UFBoot = uf[m - nt], SH = sh[m - nt])
  }
  fam_sum[[fam]] <- data.table(family = fam, ingroup_tips = nt - sum(is_anchor), anchors = sum(is_anchor),
                               anchor_groups = length(unique(na.omit(agrp))),
                               resolved = sum(tips$n_groups == 1), unresolved = sum(tips$n_groups > 1),
                               resolved_UFBoot95 = sum(tips$supported),
                               unannotated = sum(is.na(tips$cls)))
}

tips <- rbindlist(all_tips, fill = TRUE)
fwrite(tips[, .(family, tip, cls, origin, taxon_group, viral_origin_tier, qc_fail, assignment, n_groups,
                clade_size, node_SH, node_UFBoot, supported)],
       file.path(OUT, "v2_tip_assignments.tsv"), sep = "\t")
fwrite(rbindlist(grp_tab), file.path(OUT, "v2_group_composition.tsv"), sep = "\t")
fwrite(rbindlist(mono_tab), file.path(OUT, "v2_anchor_group_monophyly.tsv"), sep = "\t")
fwrite(rbindlist(fam_sum), file.path(OUT, "v2_family_summary.tsv"), sep = "\t")
fwrite(tips[cls == "NCLDV", .(family, tip, qc_fail, assignment, clade_size, node_UFBoot)][order(family, assignment)],
       file.path(OUT, "v2_NCLDV_placement.tsv"), sep = "\t")

print(rbindlist(fam_sum))
for (fam in FAMS) { cat("\n##", fam, "\n"); print(grp_tab[[fam]][, -1], nrows = 100) }
cat("\n"); print(rbindlist(mono_tab)[, .(family, group, n_anchors, status, clade_size, UFBoot)], nrows = 100)
