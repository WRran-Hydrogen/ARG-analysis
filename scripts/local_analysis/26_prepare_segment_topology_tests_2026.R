#!/usr/bin/env Rscript
# ==============================================================================
# Does the KTG-bearing segment have a different evolutionary origin? Inputs for a topology test of the GARD segments.
#
# For each branch set with a GARD breakpoint (PF13354_Branch, PF00905_Branch) and each of its segments in
# branch_segments.tsv (branch_sets/<set>_seg<k>/codon.fna; k need not be consecutive), this writes
#   seg.faa          the segment translated to amino acids (stop / ambiguous codons as X): protein models are less
#                    affected by the synonymous saturation of these deep alignments
#   constraint.nwk   a constraint tree that only forces the viral tips of the set to be monophyletic (all other tips
#                    unresolved), i.e. the recruitment clade of the branch tests
# scripts/hpc/05_selection/08_segment_topology_tests.sh then builds the ML tree of each segment (IQ-TREE, ModelFinder,
# UFBoot), the ML tree under the constraint, and runs AU tests of each segment alignment against its own tree, the
# constrained tree and the ML tree of every other segment of the set.
#
# Inputs : results/reanalysis_2026/05_selection_pressure/branch_sets/branch_segments.tsv, <set>_seg<k>/{codon.fna,
#          id_map.tsv}
# Outputs: <set>_seg<k>/seg.faa, <set>_seg<k>/constraint.nwk, branch_sets/segment_topology_tasks.tsv (one line per set)
# Run    : Rscript scripts/local_analysis/26_prepare_segment_topology_tests_2026.R
# ==============================================================================

suppressPackageStartupMessages(library(data.table))
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."),
                      winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
BR <- file.path(root, "results/reanalysis_2026/05_selection_pressure/branch_sets")

bases <- c("T", "C", "A", "G")
aa_tab <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]]
names(aa_tab) <- apply(expand.grid(bases, bases, bases)[, 3:1], 1, paste, collapse = "")
translate <- function(s) {
  cod <- substring(s, seq(1, nchar(s) - 2, 3), seq(3, nchar(s), 3))
  a <- ifelse(cod == "---", "-", aa_tab[toupper(cod)])
  a[is.na(a) | a == "*"] <- "X"
  paste(a, collapse = "")
}

seg <- fread(file.path(BR, "branch_segments.tsv"))
for (sid in seg$set_id) {
  d <- file.path(BR, sid)
  l <- readLines(file.path(d, "codon.fna"))
  h <- which(startsWith(l, ">"))
  seqs <- vapply(seq_along(h), function(k) paste(l[(h[k] + 1):(c(h[-1] - 1, length(l))[k])], collapse = ""), "")
  writeLines(paste0(l[h], "\n", vapply(seqs, translate, "")), file.path(d, "seg.faa"))
  m <- fread(file.path(d, "id_map.tsv"))
  vir <- m[domain == "Viral", hyphy_id]
  oth <- m[domain != "Viral", hyphy_id]
  writeLines(sprintf("((%s),%s);", paste(vir, collapse = ","), paste(oth, collapse = ",")), file.path(d, "constraint.nwk"))
}
tasks <- unique(seg$parent)
fwrite(data.table(set_id = tasks), file.path(BR, "segment_topology_tasks.tsv"), col.names = FALSE)
print(seg[, .(set_id, parent, codon_from, codon_to, hmm_from, hmm_to)])
