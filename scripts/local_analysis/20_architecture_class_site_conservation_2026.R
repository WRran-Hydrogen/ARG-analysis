#!/usr/bin/env Rscript
# ==============================================================================
# Catalytic-site constraint by architecture class (protein level, independent of synonymous saturation).
#
# For every family x domain (viral / bacterial) x reconstructed architecture state with >= 8 tips on the primary ASR
# tree, amino-acid Shannon entropy is computed per Pfam HMM column from the verified codon alignment (translated;
# columns are HMM match states). Entropy depends on sample size, so each group is rarefied to 8 sequences (500 draws)
# and every statistic is the mean over draws, with the 2.5 / 97.5 % quantiles across draws as interval. Viral SBL_only
# tips encoded by partial ORFs (asr_exclude in the tip states) have an unknown architecture and are left out.
#   H_motif      mean entropy over the catalytic motif core columns (PerSite_Domain_Selection_Metrics_2026.tsv,
#                in_catalytic_motif_core: SxxK, SDN / YAN / SxN, KTG; PF13354 also the omega-loop E166 block)
#   H_background mean entropy over all other columns with >= 50 % occupancy in the group
#   constraint   H_motif / H_background (low = catalytic site constrained relative to the rest of the domain)
#   per motif    H per motif block (Motif1_SXXK, Motif2_SDN_YAN_SXN, Motif3_KTG, OmegaLoop_E166)
#
# Inputs : results/reanalysis_2026/06_structure_and_ecology/asr_architecture/<family>_tip_states.tsv,
#          results/reanalysis_2026/05_selection_pressure/codon_alignments/<family>.full.hmm_codon.fna,
#          results/reanalysis_2026/05_selection_pressure/PerSite_Domain_Selection_Metrics_2026.tsv
# Outputs: results/reanalysis_2026/05_selection_pressure/architecture_sets/Architecture_Class_Site_Constraint_2026.tsv
#          (one row per group), Architecture_Class_Motif_Entropy_2026.tsv (one row per group x motif block) and
#          Architecture_Class_Motif_Residues_2026.tsv (residue composition per group x motif column; groups >= 5 tips)
# Run    : Rscript scripts/local_analysis/20_architecture_class_site_conservation_2026.R
# ==============================================================================

suppressPackageStartupMessages(library(data.table))

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."),
                      winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
ASR_DIR <- file.path(root, "results/reanalysis_2026/06_structure_and_ecology/asr_architecture")
SEL_DIR <- file.path(root, "results/reanalysis_2026/05_selection_pressure")
OUT_DIR <- file.path(SEL_DIR, "architecture_sets")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

N_RARE <- 8
N_DRAW <- 500
MIN_OCC <- 0.5
set.seed(20261129)

bases <- c("T", "C", "A", "G")
aa_tab <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]]
names(aa_tab) <- apply(expand.grid(bases, bases, bases)[, 3:1], 1, paste, collapse = "")

read_codon <- function(fam) {
  l <- readLines(file.path(SEL_DIR, "codon_alignments", sprintf("%s.full.hmm_codon.fna", fam)))
  h <- which(startsWith(l, ">"))
  ends <- c(h[-1] - 1, length(l))
  setNames(vapply(seq_along(h), function(k) toupper(paste(l[(h[k] + 1):ends[k]], collapse = "")), ""), sub("^>", "", l[h]))
}

translate_matrix <- function(seqs) {
  n_cod <- nchar(seqs[1]) / 3
  cods <- t(vapply(seqs, function(s) substring(s, seq(1, 3 * n_cod, 3), seq(3, 3 * n_cod, 3)), character(n_cod)))
  aa <- matrix(aa_tab[cods], nrow = nrow(cods), dimnames = list(names(seqs), NULL))
  aa[is.na(aa) | aa == "*"] <- NA  # gaps, ambiguous codons and stops are missing
  aa
}

col_entropy <- function(m) {
  apply(m, 2, function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 2) return(NA_real_)
    p <- table(x) / length(x)
    -sum(p * log2(p))
  })
}

persite <- fread(file.path(SEL_DIR, "PerSite_Domain_Selection_Metrics_2026.tsv"))
rows <- list()
mrows <- list()
rrows <- list()
for (fam in c("PF00144", "PF00905", "PF13354")) {
  ts <- fread(file.path(ASR_DIR, paste0(fam, "_tip_states.tsv")))
  aa <- translate_matrix(read_codon(fam))
  ps <- persite[family == fam]
  motif_cols <- ps[in_catalytic_motif_core == TRUE, hmm_col]
  motif_block <- setNames(ps[in_catalytic_motif_core == TRUE, motif_role], motif_cols)
  ts <- ts[tip %in% rownames(aa)]
  # viral SBL_only tips encoded by partial ORFs have an unknown architecture (missing data in the ASR): left out
  if ("asr_exclude" %in% names(ts)) ts <- ts[!as.character(asr_exclude) %in% c("TRUE", "True")]
  for (g in split(ts, by = c("domain", "state"))) {
    if (nrow(g) >= 5) {  # residue composition at every motif column (groups of >= 5 tips, not rarefied)
      for (j in motif_cols) {
        x <- aa[g$tip, j]
        x <- x[!is.na(x)]
        tb <- sort(table(x), decreasing = TRUE)
        rrows[[length(rrows) + 1]] <- data.table(family = fam, domain = g$domain[1], state = g$state[1],
          n_tips = nrow(g), motif_block = motif_block[[as.character(j)]], hmm_col = j, n_residues = length(x),
          top_residue = if (length(tb)) names(tb)[1] else NA_character_,
          top_freq = if (length(tb)) round(as.numeric(tb[1]) / length(x), 3) else NA_real_,
          composition = paste(sprintf("%s:%d", names(tb), as.integer(tb)), collapse = ";"))
      }
    }
    if (nrow(g) < N_RARE) next
    m <- aa[g$tip, , drop = FALSE]
    occ <- colMeans(!is.na(m))
    bg_cols <- setdiff(which(occ >= MIN_OCC), motif_cols)
    draws <- replicate(N_DRAW, {
      h <- col_entropy(m[sample(nrow(m), N_RARE), , drop = FALSE])
      c(H_motif = mean(h[motif_cols], na.rm = TRUE), H_background = mean(h[bg_cols], na.rm = TRUE),
        vapply(split(motif_cols, motif_block[as.character(motif_cols)]), function(cc) mean(h[cc], na.rm = TRUE), 0))
    })
    ratio <- draws["H_motif", ] / draws["H_background", ]
    q <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.table(
      family = fam, domain = g$domain[1], state = g$state[1], n_tips = nrow(g), n_rarefied = N_RARE,
      n_motif_cols = length(motif_cols), n_background_cols = length(bg_cols),
      H_motif = mean(draws["H_motif", ]), H_motif_lo = q(draws["H_motif", ])[1], H_motif_hi = q(draws["H_motif", ])[2],
      H_background = mean(draws["H_background", ]),
      H_background_lo = q(draws["H_background", ])[1], H_background_hi = q(draws["H_background", ])[2],
      constraint = mean(ratio, na.rm = TRUE), constraint_lo = q(ratio)[1], constraint_hi = q(ratio)[2])
    for (b in setdiff(rownames(draws), c("H_motif", "H_background"))) {
      mrows[[length(mrows) + 1]] <- data.table(family = fam, domain = g$domain[1], state = g$state[1], n_tips = nrow(g),
        motif_block = b, H = mean(draws[b, ], na.rm = TRUE), H_lo = q(draws[b, ])[1], H_hi = q(draws[b, ])[2])
    }
  }
}
res <- rbindlist(rows)
num <- names(res)[vapply(res, is.double, TRUE)]
res[, (num) := lapply(.SD, round, 4), .SDcols = num]
fwrite(res[order(family, domain, state)], file.path(OUT_DIR, "Architecture_Class_Site_Constraint_2026.tsv"), sep = "\t")
mres <- rbindlist(mrows)
mres[, c("H", "H_lo", "H_hi") := lapply(.SD, round, 4), .SDcols = c("H", "H_lo", "H_hi")]
fwrite(mres[order(family, domain, state, motif_block)], file.path(OUT_DIR, "Architecture_Class_Motif_Entropy_2026.tsv"), sep = "\t")
fwrite(rbindlist(rrows)[order(family, domain, state, hmm_col)], file.path(OUT_DIR, "Architecture_Class_Motif_Residues_2026.tsv"),
       sep = "\t")
print(res[, .(family, domain, state, n_tips, H_motif = round(H_motif, 2), H_bg = round(H_background, 2),
              constraint = round(constraint, 2), lo = round(constraint_lo, 2), hi = round(constraint_hi, 2))])
print(dcast(mres[, .(family, domain, state, motif_block, H = round(H, 2))], family + domain + state ~ motif_block,
            value.var = "H"))
