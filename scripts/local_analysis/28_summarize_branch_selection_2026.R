#!/usr/bin/env Rscript
# ==============================================================================
# Summarize the branch-level selection tests (scripts/local_analysis/24_run_branch_selection_hyphy_2026.sh).
#
#   Branch_aBSREL_Tests_2026.tsv   one row per tested branch: class (Recruitment / Gain / Recruitment+Gain / Control),
#                                  domain, length, aBSREL uncorrected and Holm-corrected p (correction over the tested
#                                  branches of the set), number of omega classes, largest omega and its proportion;
#                                  branches HyPhy dropped as zero-length in its codon fit are kept with status
#   Branch_BUSTED_Tests_2026.tsv   one row per set x branch class: BUSTED p, LRT, largest non-error-sink omega and its
#                                  proportion on the tested class
#   Branch_GARD_2026.tsv           one row per set: GARD status, number of breakpoints, their codon positions, cAIC gain
#   Branch_Class_Summary_2026.tsv  per class (pooled over the full sets): branches tested, aBSREL p < 0.05 (uncorrected
#                                  and corrected), Fisher test of each event class against Control
# GARD segment sets (branch_segments.tsv) are reported with tier = "segment" and their parent set.
#
# Inputs : results/reanalysis_2026/05_selection_pressure/branch_sets/branch_selection_tasks.tsv and each set's
#          branch_classes.tsv, absrel.json, busted_<class>.json, gard.json / gard.status
# Run    : Rscript scripts/local_analysis/28_summarize_branch_selection_2026.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."),
                      winslash = "/")
if (!dir.exists(file.path(root, "results"))) root <- normalizePath(getwd(), winslash = "/")
BR <- file.path(root, "results/reanalysis_2026/05_selection_pressure/branch_sets")
tasks <- fread(file.path(BR, "branch_selection_tasks.tsv"))[, .(set_id, parent = set_id, tier = "full")]
seg_file <- file.path(BR, "branch_segments.tsv")  # GARD segments (scripts/local_analysis/25_split_branch_sets_by_gard_2026.R)
if (file.exists(seg_file)) tasks <- rbind(tasks, fread(seg_file)[, .(set_id, parent, tier = "segment")])
read_json_safe <- function(f) if (file.exists(f) && file.size(f) > 0) fromJSON(f, simplifyVector = FALSE) else NULL
num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)

ab_rows <- list(); bu_rows <- list(); gd_rows <- list()
for (i in seq_len(nrow(tasks))) {
  s <- tasks$set_id[i]
  tier <- tasks$tier[i]
  parent <- tasks$parent[i]
  d <- file.path(BR, s)
  cls <- fread(file.path(d, "branch_classes.tsv"))[tested == TRUE]

  ab <- read_json_safe(file.path(d, "absrel.json"))
  if (!is.null(ab)) {
    ba <- ab[["branch attributes"]][["0"]]
    for (k in seq_len(nrow(cls))) {
      b <- ba[[cls$hyphy_name[k]]]
      rd <- if (!is.null(b)) b[["Rate Distributions"]] else NULL
      om <- if (length(rd)) vapply(rd, function(x) num(x[[1]]), 0) else NA_real_
      pr <- if (length(rd)) vapply(rd, function(x) num(x[[2]]), 0) else NA_real_
      ab_rows[[length(ab_rows) + 1]] <- data.table(
        set_id = s, tier = tier, parent = parent, hyphy_name = cls$hyphy_name[k], class = cls$class[k], domain = cls$domain[k],
        is_tip = cls$is_tip[k], asr_length = cls$length[k], n_tips_below = cls$n_tips_below[k],
        states_below = cls$states_below[k],
        status = if (is.null(b)) "not in output" else if (is.null(b[["Uncorrected P-value"]])) "dropped (zero length)" else "tested",
        p_uncorrected = num(b[["Uncorrected P-value"]]), p_holm = num(b[["Corrected P-value"]]),
        LRT = num(b[["LRT"]]), n_omega_classes = num(b[["Rate classes"]]),
        omega_max = max(om), omega_max_prop = pr[which.max(om)],
        baseline_omega = num(b[["Baseline MG94xREV omega ratio"]]))
    }
  }

  for (bc in c("recruitment", "gain", "control")) {
    bu <- read_json_safe(file.path(d, sprintf("busted_%s.json", bc)))
    if (is.null(bu)) next
    tr <- bu[["test results"]]
    rd <- bu$fits[["Unconstrained model"]][["Rate Distributions"]][["Test"]]
    om <- vapply(rd, function(x) num(x$omega), 0)
    pr <- vapply(rd, function(x) num(x$proportion), 0)
    keep <- om < 100  # the error-sink class (omega >= 100, tiny weight) captures misalignment, not selection
    bu_rows[[length(bu_rows) + 1]] <- data.table(
      set_id = s, tier = tier, parent = parent, branch_class = bc, p = num(tr[["p-value"]]), LRT = num(tr$LRT),
      omega_max = if (any(keep)) max(om[keep]) else NA_real_,
      omega_max_prop = if (any(keep)) pr[keep][which.max(om[keep])] else NA_real_,
      error_sink_prop = if (any(!keep)) sum(pr[!keep]) else 0,
      omega_classes = paste(sprintf("%.3g:%.3f", om, pr), collapse = ";"))
  }

  if (tier != "full") next  # GARD ran on the full alignments only
  st <- if (file.exists(file.path(d, "gard.status"))) trimws(readLines(file.path(d, "gard.status"), warn = FALSE)[1]) else NA
  # gard.json is a checkpoint while GARD runs; read it only after the run finished (gard.status = complete)
  gd <- if (identical(st, "complete")) read_json_safe(file.path(d, "gard.json")) else NULL
  bps <- if (!is.null(gd) && !is.null(gd$breakpointData))
    unlist(lapply(gd$breakpointData, function(x) vapply(x$bps, function(v) num(v[[2]]), 0))) else numeric(0)
  bps <- sort(unique(bps))
  n_nt <- if (!is.null(gd)) num(gd$input[["number of sites"]]) else NA_real_
  bps <- bps[is.na(n_nt) | bps < n_nt - 1]  # the last segment ends at the alignment end, not a breakpoint
  imp <- if (!is.null(gd$improvements)) vapply(gd$improvements, function(x) num(x$deltaAICc), 0) else numeric(0)
  gd_rows[[length(gd_rows) + 1]] <- data.table(
    set_id = s, gard_status = if (is.na(st)) "not finished" else st,
    n_breakpoints = if (is.null(gd)) NA_integer_ else length(bps),
    breakpoints_codon = paste(ceiling((bps + 1) / 3), collapse = ";"),
    delta_cAIC_total = if (length(imp)) sum(imp) else NA_real_)
}

ab <- rbindlist(ab_rows, fill = TRUE)
bu <- rbindlist(bu_rows, fill = TRUE)
gd <- rbindlist(gd_rows, fill = TRUE)
if (nrow(ab)) fwrite(ab, file.path(BR, "Branch_aBSREL_Tests_2026.tsv"), sep = "\t")
if (nrow(bu)) fwrite(bu, file.path(BR, "Branch_BUSTED_Tests_2026.tsv"), sep = "\t")
fwrite(gd, file.path(BR, "Branch_GARD_2026.tsv"), sep = "\t")

if (nrow(ab)) {
  ab[, event := fifelse(class == "Control", "Control", fifelse(grepl("Recruitment", class), "Recruitment", "Gain"))]
  t1 <- ab[status == "tested" & tier == "full"]  # segments re-test the same branches; keep them out of the counts
  sm <- t1[, .(n_tested = .N, n_p05 = sum(p_uncorrected < 0.05), n_holm05 = sum(p_holm < 0.05),
               pct_p05 = round(100 * mean(p_uncorrected < 0.05), 1)), by = event]
  ctrl <- t1[event == "Control"]
  sm[, fisher_p_vs_control := vapply(event, function(ev) {
    if (ev == "Control" || !nrow(ctrl)) return(NA_real_)
    x <- t1[event == ev]
    fisher.test(matrix(c(sum(x$p_uncorrected < 0.05), sum(x$p_uncorrected >= 0.05),
                         sum(ctrl$p_uncorrected < 0.05), sum(ctrl$p_uncorrected >= 0.05)), 2))$p.value
  }, 0)]
  fwrite(sm, file.path(BR, "Branch_Class_Summary_2026.tsv"), sep = "\t")
  cat("\naBSREL per branch (focal classes):\n")
  print(ab[class != "Control", .(set_id, tier, hyphy_name, class, domain, len = round(asr_length, 3), status,
                                  p = signif(p_uncorrected, 3), p_holm = signif(p_holm, 3),
                                  w_max = signif(omega_max, 3), prop = round(omega_max_prop, 3))])
  cat("\nBy class:\n"); print(sm)
}
if (nrow(bu)) { cat("\nBUSTED:\n"); print(bu[, .(set_id, tier, branch_class, p = signif(p, 3), omega_max = signif(omega_max, 3),
                                                  omega_max_prop = round(omega_max_prop, 3), error_sink_prop)]) }
cat("\nGARD:\n"); print(gd)
