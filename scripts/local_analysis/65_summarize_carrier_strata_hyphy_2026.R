#!/usr/bin/env Rscript
# ==============================================================================
# Summarize the carrier-stratified and NCLDV HyPhy runs
# (60_run_carrier_strata_hyphy_2026.sh, 64_run_ncldv_hyphy_2026.sh), in the columns
# 19_summarize_architecture_hyphy_2026.R writes for the published architecture sets, so that a
# stratified row can be laid next to the Fig. 3C row it splits.
#
# What the tables answer. The published PF13354_Hydrolytic test says the viral hydrolytic clade is
# under RELAXED selection (K = 0.816, p = 1.5e-3) and the published PF00905_CompletePBP test says the
# viral PBPs are under INTENSIFIED selection (K = 1.144, p = 8.1e-5). Both tests pool prophage-borne
# and free-particle-borne lineages. These runs repeat each test inside one stratum at a time, and the
# one run per set that contrasts Integrated against Free asks the question directly.
#
#   Carrier_RELAX_Summary_2026.tsv       one row per set x contrast: K, LRT, p, BH q over the runs of the
#                                        same question, the flat-likelihood warning, the omega classes of
#                                        the alternative model, and -- the column to read first --
#                                        omega_mg94_<pool> for EVERY branch pool of the tree, taken from the
#                                        partitioned MG94xREV fit RELAX reports before its own models. Those
#                                        are gene-wide dN/dS values estimated jointly on one topology, so
#                                        omega_mg94_Integrated and omega_mg94_Free are directly comparable.
#   Carrier_RELAX_Omega_Classes_2026.tsv one row per set x contrast x omega class.
#   Carrier_ContrastFEL_Sites_2026.tsv   one row per set x contrast x codon site, with the distance to the
#                                        catalytic serine of the reference structure.
#   Carrier_ContrastFEL_Pocket_2026.tsv  the pocket-against-scaffold test of script 19, repeated per contrast:
#                                        Fisher on (< 10 A of the serine) x (dN shifted up at q < 0.2), the
#                                        same at q < 0.05, and Mann-Whitney on the distances.
#
# Inputs : results/reanalysis_2026/09_revision_panels_2026/{carrier_strata,ncldv_pf00144,carrier_saturation}/
#            carrier_strata_sets.tsv | ncldv_selection_sets.tsv, *_contrasts.tsv,
#            sets/<set_id>/{relax_<run>.json, contrast_fel_<run>.json, col_map.tsv}
#          results/reanalysis_2026/06_structure_and_ecology/PerSite_3D_Biophysics_2026.tsv
# Run    : Rscript scripts/local_analysis/65_summarize_carrier_strata_hyphy_2026.R
# ==============================================================================

suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."), winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
REV <- file.path(root, "results/reanalysis_2026/09_revision_panels_2026")
BIO <- fread(file.path(root, "results/reanalysis_2026/06_structure_and_ecology/PerSite_3D_Biophysics_2026.tsv"))

# The revision's pocket is the side-chain one: a column counts as pocket when any of its
# heavy atoms lies within 10 A of the catalytic serine's OG, which is how Figure 4A's
# lDDT panel always drew it.  The C-alpha rule this script used before put two of the ten
# PF00144 catalytic motif columns outside the pocket -- one of them Tyr150, the general
# base of class C beta-lactamases, whose side chain reaches 2.92 A of the Ser64 OG -- so
# it is kept only as a declared sensitivity.  POCKET_DEF=ca10 reproduces it.
POCKETS <- fread(file.path(REV, "functional_divergence/PerSite_PocketDefinitions_2026.tsv"))
POCKET_DEF <- Sys.getenv("POCKET_DEF", "primary")
stopifnot(POCKET_DEF %in% c("primary", "ca10"))
POCKETS[, in_pocket := if (POCKET_DEF == "primary") pocket_primary else pocket_ca10]
POCKETS <- POCKETS[, .(family, hmm_col, in_pocket)]

jobs <- rbindlist(list(
  if (file.exists(file.path(REV, "carrier_strata/carrier_strata_contrasts.tsv")))
    merge(fread(file.path(REV, "carrier_strata/carrier_strata_contrasts.tsv")),
          fread(file.path(REV, "carrier_strata/carrier_strata_sets.tsv"))[, .(set_id, family, n_seqs, n_codons, set_dir)],
          by = "set_id", sort = FALSE)[, block := "carrier_strata"],
  if (file.exists(file.path(REV, "ncldv_pf00144/ncldv_contrasts.tsv")))
    merge(fread(file.path(REV, "ncldv_pf00144/ncldv_contrasts.tsv")),
          fread(file.path(REV, "ncldv_pf00144/ncldv_selection_sets.tsv"))[, .(set_id, family, n_seqs, n_codons, set_dir)],
          by = "set_id", sort = FALSE, allow.cartesian = TRUE)[, block := "ncldv"],
  if (file.exists(file.path(REV, "carrier_saturation/saturation_contrasts.tsv")))
    merge(fread(file.path(REV, "carrier_saturation/saturation_contrasts.tsv")),
          fread(file.path(REV, "carrier_saturation/Saturation_Sets_2026.tsv"))[, .(set_id, family, n_seqs, n_codons, set_dir)],
          by = "set_id", sort = FALSE)[, block := "carrier_saturation"]), fill = TRUE)

read_json_safe <- function(f) if (file.exists(f) && file.size(f) > 0) tryCatch(fromJSON(f, simplifyVector = FALSE), error = function(e) NULL) else NULL
rate_dist <- function(rd) {
  om <- vapply(rd, function(x) as.numeric(x$omega), 0); pr <- vapply(rd, function(x) as.numeric(x$proportion), 0)
  list(txt = paste(sprintf("%.4g:%.1f", om, 100 * pr), collapse = ";"), mean = sum(om * pr), omega = om, prop = pr)
}

relax_rows <- list(); class_rows <- list(); site_rows <- list()
for (i in seq_len(nrow(jobs))) {
  j <- jobs[i]
  d <- file.path(root, j$set_dir)
  rx <- read_json_safe(file.path(d, sprintf("relax_%s.json", j$run_id)))
  if (!is.null(rx)) {
    tr <- rx[["test results"]]; alt <- rx$fits[["RELAX alternative"]]; rd <- alt[["Rate Distributions"]]
    rt <- rate_dist(rd[["Test"]]); rr <- rate_dist(rd[["Reference"]])
    # gene-wide dN/dS of every branch pool, from the partitioned MG94xREV fit
    mg <- rx$fits[["MG94xREV with separate rates for branch sets"]][["Rate Distributions"]]
    keys <- grep("^non-synonymous/synonymous rate ratio for \\*", names(mg), value = TRUE)
    pools <- sub("^.*\\*(.+)\\*$", "\\1", keys)
    om_pool <- setNames(as.list(vapply(keys, function(k) as.numeric(mg[[k]][[1]][[1]]), 0)), paste0("omega_mg94_", pools))
    log_path <- file.path(d, sprintf("relax_%s.log", j$run_id))
    class_rows[[length(class_rows) + 1]] <- data.table(
      set_id = j$set_id, run_id = j$run_id, test = j$test, reference = j$reference,
      rate_class = seq_along(rr$omega), proportion = rr$prop, omega_reference = rr$omega, omega_test = rt$omega)
    relax_rows[[length(relax_rows) + 1]] <- cbind(data.table(
      block = j$block, set_id = j$set_id, run_id = j$run_id, family = j$family, test = j$test,
      reference = j$reference, purpose = j$purpose, n_seqs = j$n_seqs, n_codons = j$n_codons,
      K = as.numeric(tr[["relaxation or intensification parameter"]]), LRT = as.numeric(tr$LRT),
      p = as.numeric(tr[["p-value"]]),
      omega_test = rt$txt, omega_reference = rr$txt, mean_omega_test = rt$mean, mean_omega_reference = rr$mean,
      logL_alt = as.numeric(alt[["Log Likelihood"]]), logL_null = as.numeric(rx$fits[["RELAX null"]][["Log Likelihood"]]),
      unreliable_K = file.exists(log_path) &&
        any(grepl("highly unreliable K inference", readLines(log_path, warn = FALSE), fixed = TRUE))),
      as.data.table(om_pool))
  }
  cf <- read_json_safe(file.path(d, sprintf("contrast_fel_%s.json", j$run_id)))
  if (!is.null(cf)) {
    hdr <- vapply(cf$MLE$headers, function(h) h[[1]], "")
    m <- as.data.table(setNames(as.data.frame(do.call(rbind, lapply(cf$MLE$content[["0"]], function(r) as.numeric(unlist(r))))), hdr))
    cm <- fread(file.path(d, "col_map.tsv"))
    pcol <- grep("^P-value", hdr, value = TRUE)[1]; qcol <- grep("^Q-value", hdr, value = TRUE)[1]
    bt <- grep(sprintf("beta.*%s", j$test), hdr, value = TRUE)[1]
    br <- grep(sprintf("beta.*%s", j$reference), hdr, value = TRUE)[1]
    if (is.na(bt) || is.na(br)) next
    out <- data.table(block = j$block, set_id = j$set_id, run_id = j$run_id, family = j$family,
                      hyphy_site = seq_len(nrow(m)), hmm_col = cm$hmm_col, alpha = m$alpha,
                      beta_test = m[[bt]], beta_reference = m[[br]], p = m[[pcol]],
                      q = if (!is.na(qcol)) m[[qcol]] else p.adjust(m[[pcol]], "BH"))
    out[, omega_test := fifelse(alpha > 0, beta_test / alpha, NA_real_)]
    out[, omega_reference := fifelse(alpha > 0, beta_reference / alpha, NA_real_)]
    out[, shift := fifelse(beta_test > beta_reference, "higher_in_test", "lower_in_test")]
    site_rows[[length(site_rows) + 1]] <- out
  }
}

if (length(relax_rows)) {
  rel <- rbindlist(relax_rows, fill = TRUE)
  # BH within each question: the Integrated-vs-Free runs are one family of tests, each stratum-against-its-own
  # -reference run another, and the NCLDV runs a third. Grouping by block as well as run_id is what keeps the
  # saturation tiers from changing the q values already reported for the carrier and NCLDV blocks.
  rel[, q_BH := p.adjust(p, "BH"), by = .(block, run_id)]
  rel[, direction := fifelse(K > 1, "intensified", "relaxed")]
  num <- names(rel)[vapply(rel, is.double, TRUE)]
  rel[, (num) := lapply(.SD, signif, 4), .SDcols = num]
  setcolorder(rel, c("block", "set_id", "run_id", "test", "reference", "K", "LRT", "p", "q_BH", "direction"))
  fwrite(rel, file.path(REV, "Carrier_RELAX_Summary_2026.tsv"), sep = "\t")
  ocols <- grep("^omega_mg94_", names(rel), value = TRUE)
  cat("\n=== RELAX ===\n"); print(rel[, c("set_id", "run_id", "K", "p", "q_BH", "direction", "unreliable_K", ocols), with = FALSE])
  miss <- jobs[!paste(set_id, run_id) %in% rel[, paste(set_id, run_id)], paste(set_id, run_id)]
  if (length(miss)) message("still running / no relax json: ", paste(miss, collapse = ", "))
  cls <- rbindlist(class_rows)
  cls[, (c("proportion", "omega_reference", "omega_test")) := lapply(.SD, signif, 5), .SDcols = c("proportion", "omega_reference", "omega_test")]
  fwrite(cls, file.path(REV, "Carrier_RELAX_Omega_Classes_2026.tsv"), sep = "\t")
}

if (length(site_rows)) {
  st <- rbindlist(site_rows, fill = TRUE)
  st <- merge(st, BIO[, .(family, hmm_col, motif_role, in_catalytic_motif_core, ref_dist_ser_A, ref_rsa, site_class)],
              by = c("family", "hmm_col"), all.x = TRUE, sort = FALSE)
  st <- merge(st, POCKETS, by = c("family", "hmm_col"), all.x = TRUE, sort = FALSE)
  st[is.na(in_pocket), in_pocket := FALSE]
  setorder(st, block, set_id, run_id, hyphy_site)
  num <- names(st)[vapply(st, is.double, TRUE)]
  st[, (num) := lapply(.SD, signif, 5), .SDcols = num]
  fwrite(st, file.path(REV, "Carrier_ContrastFEL_Sites_2026.tsv"), sep = "\t")

  Q_MAIN <- 0.2; Q_STRICT <- 0.05
  pocket_counts <- function(x, thr) {
    x[, up := q < thr & shift == "higher_in_test"]
    x[, near := in_pocket]
    tb <- matrix(c(sum(x$near & x$up), sum(x$near & !x$up), sum(!x$near & x$up), sum(!x$near & !x$up)), 2, 2, byrow = TRUE)
    ft <- tryCatch(fisher.test(tb), error = function(e) list(p.value = NA_real_, estimate = NA_real_))
    list(n_up = sum(x$up), n_up_near = tb[1, 1], n_up_far = tb[2, 1], n_near = sum(x$near), n_far = sum(!x$near),
         pct_near_up = 100 * tb[1, 1] / max(1, sum(tb[1, ])), pct_far_up = 100 * tb[2, 1] / max(1, sum(tb[2, ])),
         or = unname(ft$estimate), p = ft$p.value)
  }
  pk <- rbindlist(lapply(split(st, by = c("set_id", "run_id"), keep.by = TRUE, drop = TRUE), function(x) {
    x <- x[!is.na(ref_dist_ser_A) & !is.na(q)]
    if (!nrow(x)) return(NULL)
    a <- pocket_counts(copy(x), Q_MAIN); b <- pocket_counts(copy(x), Q_STRICT)
    up <- x[q < Q_MAIN & shift == "higher_in_test"]
    mw <- if (nrow(up) >= 3 && nrow(x) - nrow(up) >= 3)
      tryCatch(wilcox.test(up$ref_dist_ser_A, x[!(q < Q_MAIN & shift == "higher_in_test"), ref_dist_ser_A])$p.value, error = function(e) NA_real_) else NA_real_
    data.table(set_id = x$set_id[1], run_id = x$run_id[1], n_sites_scored = nrow(x),
               n_up = a$n_up, n_up_near = a$n_up_near, n_up_far = a$n_up_far, n_near = a$n_near, n_far = a$n_far,
               pct_near_up = signif(a$pct_near_up, 3), pct_far_up = signif(a$pct_far_up, 3),
               fisher_or = signif(a$or, 3), fisher_p = signif(a$p, 3),
               n_up_q05 = b$n_up, n_up_near_q05 = b$n_up_near, n_up_far_q05 = b$n_up_far,
               fisher_or_q05 = signif(b$or, 3), fisher_p_q05 = signif(b$p, 3),
               median_dist_up = signif(median(up$ref_dist_ser_A), 4),
               median_dist_rest = signif(median(x[!(q < Q_MAIN & shift == "higher_in_test"), ref_dist_ser_A]), 4),
               mw_p = signif(mw, 3))
  }))
  fwrite(pk, file.path(REV, "Carrier_ContrastFEL_Pocket_2026.tsv"), sep = "\t")
  cat("\n=== Contrast-FEL pocket ===\n"); print(pk)
}
