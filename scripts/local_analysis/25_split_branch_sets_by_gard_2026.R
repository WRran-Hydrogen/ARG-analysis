#!/usr/bin/env Rscript
# ==============================================================================
# Segment-wise robustness check of the branch-level tests: for every branch set whose GARD screen finished with at
# least one breakpoint, split the codon alignment at the breakpoints and write one set per segment (<set_id>_seg<k>)
# with the same labelled trees, so aBSREL and BUSTED can be rerun on each recombination-free segment. A Recruitment /
# Gain result that holds in every segment is not an artefact of recombination.
#
# GARD reports nucleotide breakpoints on the set's codon.fna; a breakpoint at nucleotide b ends a segment with codon
# floor(b / 3). Segments shorter than MIN_CODONS are skipped.
#
# Inputs : results/reanalysis_2026/05_selection_pressure/branch_sets/<set_id>/{codon.fna, col_map.tsv, gard.json,
#          gard.status, tree_*.nwk, branch_classes.tsv, id_map.tsv}
# Outputs: branch_sets/<set_id>_seg<k>/ (same files, codon.fna and col_map.tsv cut to the segment) and
#          branch_sets/branch_hpc_tasks_segments_<set_id>.tsv (set_id, analysis; one per parent set) for
#          scripts/hpc/05_selection/06_run_branch_selection.sh, and branch_sets/branch_segments.tsv
# Run    : Rscript scripts/local_analysis/25_split_branch_sets_by_gard_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."),
                      winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
BR <- file.path(root, "results/reanalysis_2026/05_selection_pressure/branch_sets")
MIN_CODONS <- 40

tasks <- fread(file.path(BR, "branch_selection_tasks.tsv"))
out <- list()
for (s in tasks$set_id) {
  d <- file.path(BR, s)
  st <- file.path(d, "gard.status")
  if (!file.exists(st) || trimws(readLines(st, warn = FALSE)[1]) != "complete") next
  gd <- fromJSON(file.path(d, "gard.json"), simplifyVector = FALSE)
  n_nt <- as.numeric(gd$input[["number of sites"]])
  ends <- sort(unique(unlist(lapply(gd$breakpointData, function(x) vapply(x$bps, function(v) as.numeric(v[[2]]), 0)))))
  ends <- ends[ends < n_nt - 1]
  if (!length(ends)) next
  l <- readLines(file.path(d, "codon.fna"))
  h <- which(startsWith(l, ">"))
  seqs <- vapply(seq_along(h), function(k) paste(l[(h[k] + 1):(c(h[-1] - 1, length(l))[k])], collapse = ""), "")
  n_cod <- nchar(seqs[1]) / 3
  cuts <- c(0, floor(ends / 3), n_cod)
  cm <- fread(file.path(d, "col_map.tsv"))
  for (k in seq_len(length(cuts) - 1)) {
    a <- cuts[k] + 1
    b <- cuts[k + 1]
    if (b - a + 1 < MIN_CODONS) { message(sprintf("%s segment %d: %d codons, skipped", s, k, b - a + 1)); next }
    sid <- sprintf("%s_seg%d", s, k)
    sd <- file.path(BR, sid)
    dir.create(sd, showWarnings = FALSE)
    writeLines(paste0(l[h], "\n", substr(seqs, 3 * (a - 1) + 1, 3 * b)), file.path(sd, "codon.fna"))
    fwrite(cm[a:b][, hyphy_site_1based := seq_len(.N)], file.path(sd, "col_map.tsv"), sep = "\t")
    for (f in c(list.files(d, pattern = "^tree_.*\\.nwk$"), "branch_classes.tsv", "id_map.tsv"))
      file.copy(file.path(d, f), file.path(sd, f), overwrite = TRUE)
    an <- c("absrel", sub("^tree_busted_(.*)\\.nwk$", "busted_\\1", list.files(d, pattern = "^tree_busted_.*\\.nwk$")))
    out[[length(out) + 1]] <- data.table(set_id = sid, analysis = an, parent = s, codon_from = a, codon_to = b,
                                         hmm_from = cm$hmm_col[a], hmm_to = cm$hmm_col[b])
  }
}
seg <- rbindlist(out)
if (nrow(seg)) {
  # one task file per parent set, so that splitting a newly finished set never rewrites the task file of an array
  # job that is still reading its lines
  for (ps in unique(seg$parent))
    fwrite(seg[parent == ps, .(set_id, analysis)], file.path(BR, sprintf("branch_hpc_tasks_segments_%s.tsv", ps)),
           sep = "\t", col.names = FALSE)
  fwrite(unique(seg[, !"analysis"]), file.path(BR, "branch_segments.tsv"), sep = "\t")
  print(unique(seg[, !"analysis"]))
  cat(nrow(seg), "segment tasks written\n")
} else cat("no finished GARD run with breakpoints\n")
