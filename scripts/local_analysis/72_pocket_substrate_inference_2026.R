#!/usr/bin/env Rscript
# =============================================================================
# Can the pocket say what these enzymes act on? A validation, then a verdict.
#
# The last open question on the giant-virus cohort is substrate: the copies are
# serine hydrolases of a fold that does many things, and the architecture and
# selection work says what they are *not* doing (not cell-wall chemistry, pocket
# avoided by every differing site) without saying what they *are* doing. The
# structural route to that is pocket-residue comparison against enzymes whose
# substrates are known.
#
# Script 36 already built the material: 38 reference structures in 11 anchor
# groups, a 30-column consensus pocket (<= 10 A from the catalytic serine OG in
# >= 50 % of references), all 703 reference pairs scored for pocket and global
# similarity, and a best-group call for each of 387 viral domains. What it did
# not do is ask whether the pocket call can be trusted, and that has to come
# first, because a classifier that cannot recover the substrate of a
# characterised enzyme cannot assign one to an uncharacterised virus.
#
# So this script validates before it infers:
#
#   Part A  Leave-one-out nearest-neighbour classification of the 38 references
#           by pocket similarity, at anchor-group level. Script 36's own
#           leave-one-out used whole-structure qTM and global sequence identity;
#           the pocket-specific version is the one that bears on substrate
#           inference and was never run. Global similarity is scored alongside
#           as the baseline, to see whether restricting to the pocket helps.
#   Part B  The same at the level that substrate inference actually needs: which
#           bond the serine attacks, amide or ester. Eleven-way is a harder
#           question than anyone is asking. If the pocket can separate two
#           classes it is useful even when it cannot name a group.
#   Part C  Only if Part B clears its base rate, the giant-virus calls. If it
#           does not, the verdict is that this route does not support a
#           substrate claim, which is reported as the result rather than
#           dressed up.
#
# Substrate classes are assigned by the chemistry of the scissile bond, not by
# family name. Nylon oligomer hydrolase is grouped with the amide enzymes
# because it cleaves an amide; FmtA with the esterases because it cleaves an
# ester, even though its substrate is a cell-wall polymer. Two groups are left
# unclassified because their substrates are genuinely unknown - eukaryotic LACTB
# and the structure-backed-function-unassigned set - and they are reported but
# kept out of the accuracy figures.
#
# Inputs  : results/reanalysis_2026/06_structure_and_ecology/
#             anchor_group_structure_2026/{reference_pair_similarity,
#             viral_pocket_best_group,pocket_columns}.tsv
# Outputs : results/reanalysis_2026/09_revision_panels_2026/pocket_substrate/
# Reads script 36's products and writes none of them.
# =============================================================================

suppressPackageStartupMessages({ library(data.table) })

A   <- "results/reanalysis_2026/06_structure_and_ecology/anchor_group_structure_2026"
OUT <- "results/reanalysis_2026/09_revision_panels_2026/pocket_substrate"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

pr  <- fread(file.path(A, "reference_pair_similarity.tsv"))
vir <- fread(file.path(A, "viral_pocket_best_group.tsv"))

SUBSTRATE <- c(
  Class_C_lactamase_AmpC                    = "amide",
  DD_peptidase_LMM_PBP_R61_like             = "amide",
  D_aminopeptidase_D_stereospecific_amidase = "amide",
  Archaeal_Pab87_type_peptidase             = "amide",
  Fungal_polyglycine_hydrolase              = "amide",
  Nylon_oligomer_hydrolase_NylB             = "amide",
  Family_VIII_esterase_EstB_like            = "ester",
  Fungal_statin_esterase_acyltransferase    = "ester",
  FmtA_like_teichoic_acid_esterase          = "ester",
  Eukaryotic_LACTB_lactamase_like           = "unknown",
  Structure_backed_function_unassigned      = "unknown")

# the pair table is one row per unordered pair; make it symmetric so that every
# reference can be asked for its own nearest neighbour
grp <- unique(rbind(pr[, .(ref = a, group = NA_character_)], pr[, .(ref = b, group = NA_character_)]))$ref
sym <- rbind(pr[, .(q = a, t = b, lddt_pocket, ident_pocket, lddt_global, ident_global)],
             pr[, .(q = b, t = a, lddt_pocket, ident_pocket, lddt_global, ident_global)])

# group of each reference: recover it from the same_group flag by union-find on
# the pairs flagged TRUE, which is exact because same_group is an equivalence
same <- pr[same_group == TRUE]
parent <- setNames(grp, grp)
find <- function(x) { while (parent[[x]] != x) x <- parent[[x]]; x }
for (i in seq_len(nrow(same))) {
  ra <- find(same$a[i]); rb <- find(same$b[i]); if (ra != rb) parent[[ra]] <- rb
}
ref_group <- vapply(grp, find, "")
# name each component by the anchor group embedded in the ANCHOR| ids it holds
comp_name <- sapply(split(names(ref_group), ref_group), function(ids) {
  anc <- grep("^ANCHOR\\|", ids, value = TRUE)
  if (length(anc)) sub("^ANCHOR\\|PF00144\\|([^|]+)\\|.*$", "\\1", anc[1]) else NA_character_
})
ref_group <- setNames(unname(comp_name[ref_group]), names(ref_group))
cat(sprintf("references %d in %d groups; groups recovered: %d named\n",
            length(ref_group), length(unique(ref_group)), sum(!is.na(unique(ref_group)))))

ref_sub <- SUBSTRATE[ref_group]; names(ref_sub) <- names(ref_group)

# ---------------------------------------------------------------------------
# leave-one-out nearest neighbour: for each reference, its most similar OTHER
# reference under a given similarity, and whether that neighbour shares the
# query's label. A group of size 1 has no same-group partner and cannot be
# classified correctly by any nearest-neighbour rule, so it is excluded and the
# exclusion is reported rather than scored as a failure.
# ---------------------------------------------------------------------------
loo <- function(sim, label) {
  lab <- label[names(label) %in% grp]
  usable <- names(lab)[!is.na(lab) & lab != "unknown"]
  n_part <- table(lab[usable])
  usable <- usable[lab[usable] %in% names(n_part)[n_part >= 2]]
  res <- rbindlist(lapply(usable, function(qry) {
    d <- sym[q == qry][t %in% usable]
    if (!nrow(d)) return(NULL)
    nn <- d[which.max(get(sim))]
    data.table(ref = qry, true = lab[[qry]], nn = nn$t, nn_label = lab[[nn$t]],
               sim = nn[[sim]], correct = lab[[qry]] == lab[[nn$t]])
  }))
  res
}

passes <- CJ(sim = c("lddt_pocket", "ident_pocket", "lddt_global", "ident_global"),
             level = c("anchor_group", "substrate_class"), sorted = FALSE)
summ <- rbindlist(lapply(seq_len(nrow(passes)), function(i) {
  lab <- if (passes$level[i] == "anchor_group") ref_group else ref_sub
  r <- loo(passes$sim[i], lab)
  if (!nrow(r)) return(NULL)
  # base rate of the commonest class among the scored references
  br <- max(table(r$true)) / nrow(r)
  data.table(similarity = passes$sim[i], level = passes$level[i], n_scored = nrow(r),
             n_correct = sum(r$correct), accuracy = round(mean(r$correct), 4),
             base_rate = round(br, 4),
             p_binom = signif(binom.test(sum(r$correct), nrow(r), br,
                                         alternative = "greater")$p.value, 3))
}))
fwrite(summ, file.path(OUT, "Pocket_LOO_Accuracy_2026.tsv"), sep = "\t")
cat("\n=== Part A/B: can pocket similarity classify enzymes of known substrate? ===\n")
print(summ)

det <- rbindlist(lapply(c("lddt_pocket", "ident_pocket"), function(s) {
  r <- loo(s, ref_sub); if (nrow(r)) data.table(similarity = s, r) else NULL
}))
fwrite(det, file.path(OUT, "Pocket_LOO_SubstrateClass_Detail_2026.tsv"), sep = "\t")
cat("\n=== substrate-class confusion, pocket lDDT ===\n")
if (nrow(det)) print(dcast(det[similarity == "lddt_pocket"], true ~ nn_label,
                           fun.aggregate = length, value.var = "ref"))

# ---------------------------------------------------------------------------
# Part C: the giant-virus calls, reported with the Part B ceiling attached.
# Written whatever Part B says, because the margin distribution is itself the
# evidence about whether a call means anything.
# ---------------------------------------------------------------------------
vir[, pocket_substrate := SUBSTRATE[pocket_best_group]]
vir[, global_substrate := SUBSTRATE[global_best_group]]
nc <- vir[ncldv == TRUE & confident == TRUE]
cat(sprintf("\n=== Part C: giant-virus domains (confident) n = %d ===\n", nrow(nc)))
cat("pocket-call substrate class:\n"); print(table(nc$pocket_substrate, useNA = "ifany"))
cat(sprintf("pocket and global agree on the group: %d of %d (%.0f%%)\n",
            sum(nc$pocket_best_group == nc$global_best_group), nrow(nc),
            100 * mean(nc$pocket_best_group == nc$global_best_group)))
cat(sprintf("pocket and global agree on the substrate class: %d of %d (%.0f%%)\n",
            sum(nc$pocket_substrate == nc$global_substrate), nrow(nc),
            100 * mean(nc$pocket_substrate == nc$global_substrate)))
cat(sprintf("margin to the runner-up group: median %.4f, IQR %.4f-%.4f, >= 0.02 in %d of %d\n",
            median(nc$pocket_margin), quantile(nc$pocket_margin, .25),
            quantile(nc$pocket_margin, .75), sum(nc$pocket_margin >= 0.02), nrow(nc)))

ncs <- nc[, .(n = .N, median_best = round(median(pocket_best), 4),
              median_margin = round(median(pocket_margin), 4),
              n_margin_ge_002 = sum(pocket_margin >= 0.02)),
          by = .(pocket_best_group, substrate_class = pocket_substrate)][order(-n)]
fwrite(ncs, file.path(OUT, "NCLDV_Pocket_Substrate_Calls_2026.tsv"), sep = "\t")
cat("\n"); print(ncs)
cat("\nwritten to", OUT, "\n")
