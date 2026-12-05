#!/usr/bin/env Rscript
# ==============================================================================
# Summarize the architecture-stratified HyPhy runs (scripts/local_analysis/18_run_architecture_hyphy_2026.sh).
#
#   Architecture_RELAX_Summary_2026.tsv       one row per set: K, LRT, p, BH q over primary + contrast sets, a flag
#                                             for RELAX's flat-likelihood warning (unreliable_K), omega distributions
#                                             of Test and Reference branches (alternative model), saturation flags
#                                             (Architecture_Sets_Saturation_2026.tsv)
#   Architecture_RELAX_Omega_Classes_2026.tsv one row per set x RELAX omega class (alternative model): share of sites,
#                                             omega on Reference and Test branches (Test = Reference ^ K)
#   Architecture_ContrastFEL_Sites_2026.tsv   one row per set x codon site: HMM column, motif role, omega of Test and
#                                             Reference branches (beta / alpha), p and q of the Test-vs-Reference
#                                             contrast, distance to the catalytic serine and RSA
#                                             (PerSite_3D_Biophysics_2026.tsv, reference crystal structure), residue
#                                             composition of Test and Reference tips, and ser_codon_box_switch: Ser in
#                                             every sequence but coded by both TCN and AGY, so beta > 0 can arise
#                                             without any amino-acid change (MG94 routes AGY <-> TCN via Thr / Cys)
#
# Inputs : results/reanalysis_2026/05_selection_pressure/architecture_sets/<set_id>/{relax.json, contrast_fel.json,
#          col_map.tsv, codon.fna, branch_labels.tsv}, architecture_selection_tasks{,_shallow,_contrast}.tsv, Architecture_Sets_Saturation_2026.tsv;
#          results/reanalysis_2026/06_structure_and_ecology/PerSite_3D_Biophysics_2026.tsv
# Run    : Rscript scripts/local_analysis/19_summarize_architecture_hyphy_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."),
                      winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
SETS <- file.path(root, "results/reanalysis_2026/05_selection_pressure/architecture_sets")
BIO <- fread(file.path(root, "results/reanalysis_2026/06_structure_and_ecology/PerSite_3D_Biophysics_2026.tsv"))

tier_files <- c(primary = "architecture_selection_tasks.tsv", shallow = "architecture_selection_tasks_shallow.tsv",
                contrast = "architecture_selection_tasks_contrast.tsv")
tasks <- rbindlist(lapply(names(tier_files), function(k) {
  f <- file.path(SETS, tier_files[[k]])
  if (file.exists(f)) fread(f)[, tier := k] else NULL
}), fill = TRUE)
sat_file <- file.path(SETS, "Architecture_Sets_Saturation_2026.tsv")
sat <- if (file.exists(sat_file)) fread(sat_file)[, .(set_id = dataset, median_dS, pos3_Iss, pos3_Iss_c_sym,
                                                      pos3_unsaturated_sym)] else NULL

read_json_safe <- function(f) if (file.exists(f) && file.size(f) > 0) fromJSON(f, simplifyVector = FALSE) else NULL

# ---- amino-acid states behind each Contrast-FEL site ------------------------------------------------------------
# Serine has two codon boxes (TCN and AGY) that no single-nucleotide change connects. Under MG94 an AGY <-> TCN switch
# passes through a Thr or Cys intermediate, so a site that is Ser in every sequence can still get beta > 0 and a
# Contrast-FEL call. Such sites are flagged (ser_codon_box_switch) together with the per-group residue composition.
nt <- c("T", "C", "A", "G")
gc <- expand.grid(n3 = nt, n2 = nt, n1 = nt, stringsAsFactors = FALSE)
GENETIC <- setNames(strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]],
                    paste0(gc$n1, gc$n2, gc$n3))
stopifnot(GENETIC[["ATG"]] == "M", GENETIC[["TGG"]] == "W", GENETIC[["AGC"]] == "S", GENETIC[["TCA"]] == "S")
GENETIC[c("TAA", "TAG", "TGA")] <- NA  # stop codons count as missing
read_fasta <- function(f) {
  l <- readLines(f, warn = FALSE)
  h <- grep("^>", l)
  setNames(vapply(seq_along(h), function(i) {
    e <- if (i < length(h)) h[i + 1] - 1 else length(l)
    if (e > h[i]) toupper(paste(trimws(l[(h[i] + 1):e]), collapse = "")) else ""
  }, ""), sub("^>(\\S+).*", "\\1", l[h]))
}
comp <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return("")
  tb <- sort(table(x), decreasing = TRUE)
  paste(sprintf("%s:%d", names(tb), as.integer(tb)), collapse = ";")
}
site_states <- function(d, n_sites) {
  f <- file.path(d, "codon.fna")
  bl_f <- file.path(d, "branch_labels.tsv")
  if (!file.exists(f) || !file.exists(bl_f)) return(NULL)
  s <- read_fasta(f)
  if (any(nchar(s) != 3 * n_sites)) stop(d, ": codon alignment width differs from the Contrast-FEL site count")
  bl <- fread(bl_f)
  bl <- bl[as.logical(is_tip)]
  grp <- setNames(bl$group, bl$hyphy_name)[names(s)]
  starts <- seq(1, 3 * n_sites, 3)
  cod <- t(vapply(s, function(x) substring(x, starts, starts + 2), character(n_sites)))
  aa <- matrix(GENETIC[cod], nrow = nrow(cod))
  box <- ifelse(!is.na(aa) & aa == "S", ifelse(substr(cod, 1, 2) == "AG", "AGY", "TCN"), NA_character_)
  rbindlist(lapply(seq_len(n_sites), function(j) {
    a <- aa[, j]
    inv_ser <- length(unique(na.omit(a))) == 1 && identical(unique(na.omit(a)), "S")
    data.table(aa_test = comp(a[grp %in% "Test"]), aa_reference = comp(a[grp %in% "Reference"]),
               aa_invariant = length(unique(na.omit(a))) == 1,
               ser_codon_box_switch = inv_ser && all(c("AGY", "TCN") %in% box[, j]),
               ser_box_test = if (inv_ser) comp(box[grp %in% "Test", j]) else "",
               ser_box_reference = if (inv_ser) comp(box[grp %in% "Reference", j]) else "")
  }))
}

rate_dist <- function(rd) {
  # list of {"omega", "proportion"} -> "omega:pct;..." and the mean omega
  om <- vapply(rd, function(x) as.numeric(x$omega), 0)
  pr <- vapply(rd, function(x) as.numeric(x$proportion), 0)
  list(txt = paste(sprintf("%.4g:%.1f", om, 100 * pr), collapse = ";"), mean = sum(om * pr),
       pos_omega = om[length(om)], pos_prop = pr[length(pr)], omega = om, prop = pr)
}

relax_rows <- list()
class_rows <- list()
site_rows <- list()
for (i in seq_len(nrow(tasks))) {
  t <- tasks[i]
  d <- file.path(SETS, t$set_id)
  rx <- read_json_safe(file.path(d, "relax.json"))
  if (!is.null(rx)) {
    tr <- rx[["test results"]]
    alt <- rx$fits[["RELAX alternative"]]
    rd <- alt[["Rate Distributions"]]
    rt <- rate_dist(rd[["Test"]])
    rr <- rate_dist(rd[["Reference"]])
    # single-omega MG94 fit per branch set: gene-wide dN/dS of Test and Reference branches
    mg <- rx$fits[["MG94xREV with separate rates for branch sets"]][["Rate Distributions"]]
    mg_om <- function(g) {
      v <- mg[[sprintf("non-synonymous/synonymous rate ratio for *%s*", g)]]
      if (is.null(v)) NA_real_ else as.numeric(v[[1]][[1]])
    }
    class_rows[[length(class_rows) + 1]] <- data.table(
      set_id = t$set_id, tier = t$tier, rate_class = seq_along(rr$omega), proportion = rr$prop,
      omega_reference = rr$omega, omega_test = rt$omega)
    relax_rows[[length(relax_rows) + 1]] <- data.table(
      set_id = t$set_id, tier = t$tier, family = t$family, n_seqs = t$n_seqs, n_codons = t$n_codons,
      n_test_branches = t$n_test_branches, n_reference_branches = t$n_reference_branches,
      test_definition = t$test_definition,
      K = as.numeric(tr[["relaxation or intensification parameter"]]), LRT = as.numeric(tr$LRT),
      p = as.numeric(tr[["p-value"]]),
      omega_test = rt$txt, omega_reference = rr$txt, mean_omega_test = rt$mean, mean_omega_reference = rr$mean,
      omega_mg94_test = mg_om("Test"), omega_mg94_reference = mg_om("Reference"),
      logL_alt = as.numeric(alt[["Log Likelihood"]]), logL_null = as.numeric(rx$fits[["RELAX null"]][["Log Likelihood"]]),
      reference_rule = if ("reference_rule" %in% names(t)) t$reference_rule else NA_character_,
      # RELAX prints this when the likelihood surface is flat and K could go either way
      unreliable_K = file.exists(file.path(d, "relax.log")) &&
        any(grepl("highly unreliable K inference", readLines(file.path(d, "relax.log"), warn = FALSE), fixed = TRUE)))
  }
  cf <- read_json_safe(file.path(d, "contrast_fel.json"))
  if (!is.null(cf)) {
    hdr <- vapply(cf$MLE$headers, function(h) h[[1]], "")
    m <- do.call(rbind, lapply(cf$MLE$content[["0"]], function(r) as.numeric(unlist(r))))
    colnames(m) <- hdr
    m <- as.data.table(m)
    cm <- fread(file.path(d, "col_map.tsv"))
    pcol <- grep("^P-value", hdr, value = TRUE)[1]
    qcol <- grep("^Q-value", hdr, value = TRUE)[1]
    bt <- grep("beta.*Test", hdr, value = TRUE)[1]
    br <- grep("beta.*Reference", hdr, value = TRUE)[1]
    out <- data.table(set_id = t$set_id, tier = t$tier, family = t$family, hyphy_site = seq_len(nrow(m)),
                      hmm_col = cm$hmm_col, alpha = m$alpha, beta_test = m[[bt]], beta_reference = m[[br]],
                      p = m[[pcol]], q = if (!is.na(qcol)) m[[qcol]] else p.adjust(m[[pcol]], "BH"))
    out[, omega_test := ifelse(alpha > 0, beta_test / alpha, NA_real_)]
    out[, omega_reference := ifelse(alpha > 0, beta_reference / alpha, NA_real_)]
    out[, shift := fifelse(beta_test > beta_reference, "higher_in_test", "lower_in_test")]
    ss <- site_states(d, nrow(m))
    if (!is.null(ss)) out <- cbind(out, ss)
    site_rows[[length(site_rows) + 1]] <- out
  }
}

if (length(relax_rows)) {
  rel <- rbindlist(relax_rows)
  rel[tier %in% c("primary", "contrast"), q_BH := p.adjust(p, "BH")]  # BH over the primary and contrast tests
  rel[, direction := fifelse(K > 1, "intensified", "relaxed")]
  if (!is.null(sat)) rel <- merge(rel, sat, by = "set_id", all.x = TRUE, sort = FALSE)
  num <- names(rel)[vapply(rel, is.double, TRUE)]
  rel[, (num) := lapply(.SD, signif, 4), .SDcols = num]
  fwrite(rel, file.path(SETS, "Architecture_RELAX_Summary_2026.tsv"), sep = "\t")
  print(rel[, .(set_id, tier, K, p, q_BH, direction, unreliable_K, pos3_unsaturated_sym)])
  # RELAX alternative model: Test omega of each class = Reference omega ^ K, proportions shared by both branch sets
  cls <- rbindlist(class_rows)
  cls[, (c("proportion", "omega_reference", "omega_test")) := lapply(.SD, signif, 5),
      .SDcols = c("proportion", "omega_reference", "omega_test")]
  fwrite(cls, file.path(SETS, "Architecture_RELAX_Omega_Classes_2026.tsv"), sep = "\t")
}
if (length(site_rows)) {
  st <- rbindlist(site_rows)
  st <- merge(st, BIO[, .(family, hmm_col, motif_role, in_catalytic_motif_core, ref_dist_ser_A, ref_rsa, site_class)],
              by = c("family", "hmm_col"), all.x = TRUE, sort = FALSE)
  setorder(st, set_id, hyphy_site)
  num <- names(st)[vapply(st, is.double, TRUE)]
  st[, (num) := lapply(.SD, signif, 4), .SDcols = num]
  fwrite(st, file.path(SETS, "Architecture_ContrastFEL_Sites_2026.tsv"), sep = "\t")
  print(st[, .(n_sites = .N, p05 = sum(p < 0.05, na.rm = TRUE), q20 = sum(q < 0.2, na.rm = TRUE),
               higher_in_test_p05 = sum(p < 0.05 & shift == "higher_in_test", na.rm = TRUE),
               motif_p05 = sum(p < 0.05 & in_catalytic_motif_core == TRUE, na.rm = TRUE)), by = set_id])
}
