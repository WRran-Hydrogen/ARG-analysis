#!/usr/bin/env Rscript
# ==============================================================================
# Summarize the GARD-segment topology tests (scripts/hpc/05_selection/08_segment_topology_tests.sh).
#
# Per segment: best model; whether the viral tips are monophyletic in the unconstrained ML tree and the UFBoot
# support of their clade (rooted on the bacterial tip farthest from them); AU test p values of the segment's
# alignment for its own ML tree, the tree constrained to a monophyletic viral clade, and the ML tree of each other
# segment of the set. One row per segment and other segment (a set with two segments gives one row per segment).
#
# Inputs : results/reanalysis_2026/05_selection_pressure/branch_sets/branch_segments.tsv and <set>_seg<k>/{ml.iqtree,
#          ml.treefile, au.iqtree, au_candidates.labels, id_map.tsv}
# Output : branch_sets/Segment_Topology_Tests_2026.tsv
# Run    : Rscript scripts/local_analysis/27_summarize_segment_topology_2026.R
# ==============================================================================

suppressPackageStartupMessages({ library(ape); library(data.table) })
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."),
                      winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
BR <- file.path(root, "results/reanalysis_2026/05_selection_pressure/branch_sets")

au_table <- function(f) {
  l <- readLines(f)
  i <- grep("^Tree +logL +deltaL", l)
  if (!length(i)) return(NULL)
  rows <- l[(i + 2):length(l)]
  rows <- rows[grepl("^ +[0-9]+ ", rows)]
  rbindlist(lapply(rows, function(r) {
    v <- strsplit(trimws(gsub("[+-] *$|[+-] ", " ", r)), " +")[[1]]
    data.table(tree = as.integer(v[1]), logL = as.numeric(v[2]), deltaL = as.numeric(v[3]),
               p_AU = as.numeric(v[length(v)]))
  }))
}

seg <- fread(file.path(BR, "branch_segments.tsv"))
out <- list()
for (k in seq_len(nrow(seg))) {
  d <- file.path(BR, seg$set_id[k])
  if (!file.exists(file.path(d, "au.iqtree"))) next
  model <- sub(".*: ", "", sub(" chosen.*", "", grep("^Best-fit model", readLines(file.path(d, "ml.iqtree")), value = TRUE)[1]))
  m <- fread(file.path(d, "id_map.tsv"))
  vir <- m[domain == "Viral", hyphy_id]
  t <- read.tree(file.path(d, "ml.treefile"))
  far <- setdiff(t$tip.label, vir)[which.max(colMeans(cophenetic(t)[vir, setdiff(t$tip.label, vir), drop = FALSE]))]
  t <- root(t, far, resolve.root = TRUE)
  mono <- is.monophyletic(t, vir)
  supp <- if (mono) suppressWarnings(as.numeric(t$node.label[getMRCA(t, vir) - Ntip(t)])) else NA_real_
  au <- au_table(file.path(d, "au.iqtree"))
  lab <- readLines(file.path(d, "au_candidates.labels"))
  stopifnot(nrow(au) == length(lab), lab[1:2] == c("own_ml", "viral_constrained"))
  au[, label := lab[tree]]
  oth_seg <- au[!label %in% c("own_ml", "viral_constrained")]
  out[[length(out) + 1]] <- data.table(
    set_id = seg$set_id[k], parent = seg$parent[k], hmm_from = seg$hmm_from[k], hmm_to = seg$hmm_to[k],
    n_tips = Ntip(t), n_viral = length(vir), model = model, viral_monophyletic_ml = mono, viral_clade_ufboot = supp,
    pAU_own_ml = au[label == "own_ml", p_AU], pAU_viral_constrained = au[label == "viral_constrained", p_AU],
    deltaL_viral_constrained = au[label == "viral_constrained", deltaL], other_segment = oth_seg$label,
    pAU_other_segment_ml = oth_seg$p_AU, deltaL_other_segment_ml = oth_seg$deltaL)
}
res <- rbindlist(out)
fwrite(res, file.path(BR, "Segment_Topology_Tests_2026.tsv"), sep = "\t")
print(res)
