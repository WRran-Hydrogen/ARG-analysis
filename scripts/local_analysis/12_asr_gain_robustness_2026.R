#!/usr/bin/env Rscript
# ==============================================================================
# Robustness of the architecture-state ASR (Fig. 2): Fitch parsimony and a scaled two-rate hidden-rate model
#
# Usage : D:\R-4.6.0\bin\x64\Rscript scripts/local_analysis/12_asr_gain_robustness_2026.R [nsim]
# Input : results/reanalysis_2026/06_structure_and_ecology/asr_architecture/<family>_{asr_tree.nwk,tip_states.tsv,
#         model_fit.tsv,transitions.tsv,node_states.tsv,branch_changes.tsv}  (single-rate SYM run of
#         scripts/hpc/06_asr/01_asr_architecture.R + 03_asr_branch_changes.R)
# Same tree, same tip states; tips flagged asr_exclude (viral SBL_only proteins on partial ORFs) are missing data
# (every state allowed, tip likelihood 1/k each as in the primary run) and no change on their terminal branch is counted.
#
# 1. Fitch parsimony (unit cost between every pair of states). Changes are averaged over ALL most-parsimonious
#    reconstructions: a Sankoff down-pass and up-pass carry, for every node and state, the minimum cost and the
#    (log) number of optimal assignments, so the share of MPRs with state a at a parent and b at its child is exact.
#    Reported per target state: expected number of changes into it, the part on branches whose child clade is
#    all-viral, the part inside the key lineages (PF00144 n3035; PF13354 n2375, n2377), and node-state shares.
# 2. Scaled two-rate hidden-rate model. One symmetric relative-rate matrix Q (the SYM parameters) is used in two
#    hidden rate categories, Q in category 1 (r1 = 1) and r2*Q in category 2 (r2 free), with one symmetric switching
#    rate alpha between the categories of the same observed state: k(k-1)/2 + 2 parameters (not the unconstrained
#    corHMM rate.cat = 2 model). The 2k-state generator is symmetric, so transition matrices come from one
#    eigen-decomposition per likelihood call; pruning with per-node rescaling; root prior "fitzjohn" (as phytools
#    fitMk in the primary run); maximum likelihood with optim (L-BFGS-B, log rates, several starts). The single-rate
#    SYM model is refitted with the same code and its logLik checked against the primary model_fit.tsv. AIC compares
#    the two. Under the fitted hidden-rate generator, nsim stochastic maps (phytools::make.simmap, pi = "fitzjohn")
#    are drawn; hidden categories are collapsed to the observed state before changes and node states are counted.
# 3. Side by side with the primary single-rate SYM run (200 maps): gains into Virion_fusion, Surface_lysis_fusion and
#    Complete_PBP (total, inside all-viral clades, inside the key lineages) and the state at the stem and crown of
#    PF00144 n3035, PF13354 n2375 and n2377, and the PF00905 maximal all-viral clades carrying a Complete_PBP tip.
#
# Outputs (asr_architecture/robustness/)
#   ASR_Robustness_Model_Fit_2026.tsv    SYM refit and hidden-rate model: logLik, k, AIC, r2, alpha
#   ASR_Robustness_Gains_2026.tsv        gains per family x target state x method (SYM maps / Fitch MPR / HRM maps)
#   ASR_Robustness_Key_Nodes_2026.tsv    stem and crown states of the key clades per method
#   ASR_Robustness_PF00905_Clades_2026.tsv  stem state of every PF00905 all-viral Complete_PBP clade per method
#   ASR_Robustness_Summary_2026.txt
# ==============================================================================
suppressPackageStartupMessages({ library(ape); library(phytools) })
set.seed(20261202)
args <- commandArgs(trailingOnly = TRUE)
NSIM <- if (length(args) >= 1) as.integer(args[1]) else 100
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
BASE <- normalizePath(file.path(dirname(script), "..", ".."))
ASR <- Sys.getenv("SBL_ASR_DIR", file.path(BASE, "results", "reanalysis_2026", "06_structure_and_ecology", "asr_architecture"))
OUT <- file.path(ASR, "robustness")
dir.create(OUT, showWarnings = FALSE)
FAMS <- c("PF00144", "PF00905", "PF13354")
FOCAL <- c("Virion_fusion", "Surface_lysis_fusion", "Complete_PBP")
KEY <- list(PF00144 = "n3035", PF00905 = character(0), PF13354 = c("n2375", "n2377"))
BIG <- 1e9
msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
lse <- function(v) { m <- max(v); if (!is.finite(m)) return(-Inf); m + log(sum(exp(v - m))) }

load_family <- function(fam) {
  tr <- read.tree(file.path(ASR, paste0(fam, "_asr_tree.nwk")))
  tp <- read.delim(file.path(ASR, paste0(fam, "_tip_states.tsv")), stringsAsFactors = FALSE)
  tp <- tp[match(tr$tip.label, tp$tip), ]
  stopifnot(!anyNA(tp$state))
  nT <- Ntip(tr); nN <- nT + tr$Nnode
  states <- sort(unique(tp$state)); k <- length(states)
  excl <- tp$asr_exclude %in% c(TRUE, "True", "TRUE")
  obs <- matrix(0, nT, k, dimnames = list(tr$tip.label, states))
  obs[cbind(seq_len(nT), match(tp$state, states))] <- 1
  obs[excl, ] <- 1 / k   # as 01_asr_architecture.R (to.matrix rows set to 1/k), so logLik matches fitMk
  lab <- c(tr$tip.label, tr$node.label)
  po <- reorder(tr, "postorder")$edge
  viral <- rep(TRUE, nN); viral[seq_len(nT)] <- tp$domain == "Viral"
  for (i in seq_len(nrow(po))) viral[po[i, 1]] <- viral[po[i, 1]] && viral[po[i, 2]]
  parent <- integer(nN); parent[tr$edge[, 2]] <- tr$edge[, 1]
  # node -> key lineage it lies in (node itself or a descendant); stem branch of the key node included
  in_key <- rep(NA_character_, nN)
  for (kn in KEY[[fam]]) { nd <- match(kn, lab); in_key[c(nd, getDescendants(tr, nd))] <- kn }
  # maximal all-viral clades carrying a Complete_PBP tip (PF00905)
  cand <- which(viral & seq_len(nN) != nT + 1)
  maximal <- cand[!viral[parent[cand]]]
  pbp <- if ("Complete_PBP" %in% states) Filter(function(nd) {
    tips <- if (nd <= nT) nd else getDescendants(tr, nd)
    tips <- tips[tips <= nT]; any(tp$state[tips] == "Complete_PBP" & !excl[tips])
  }, maximal) else integer(0)
  list(fam = fam, tr = tr, tp = tp, nT = nT, nN = nN, states = states, k = k, excl = excl, obs = obs, lab = lab,
       viral = viral, parent = parent, in_key = in_key, pbp_clades = pbp,
       excl_edge = which(tr$edge[, 2] %in% which(excl)))
}

# ---------------------------------------------------------------- Fitch over all MPRs
fitch_mpr <- function(d) {
  tr <- d$tr; nT <- d$nT; nN <- d$nN; k <- d$k
  D <- matrix(0, nN, k); lND <- matrix(0, nN, k)
  D[seq_len(nT), ] <- ifelse(d$obs > 0, 0, BIG); lND[seq_len(nT), ] <- ifelse(d$obs > 0, 0, -Inf)
  M <- matrix(0, nN, k); lNM <- matrix(0, nN, k)       # message child -> parent, indexed by child
  cost <- 1 - diag(k)
  kids <- split(tr$edge[, 2], tr$edge[, 1])
  post <- unique(reorder(tr, "postorder")$edge[, 1])
  msg_child <- function(c) {
    for (a in seq_len(k)) {
      v <- D[c, ] + cost[a, ]; m <- min(v); M[c, a] <<- m; lNM[c, a] <<- lse(lND[c, v == m])
    }
  }
  for (p in post) {
    ch <- kids[[as.character(p)]]
    for (c in ch) msg_child(c)
    D[p, ] <- colSums(M[ch, , drop = FALSE]); lND[p, ] <- colSums(lNM[ch, , drop = FALSE])
  }
  root <- nT + 1
  L <- min(D[root, ]); lT <- lse(lND[root, D[root, ] == L])
  U <- matrix(0, nN, k); lNU <- matrix(0, nN, k)
  pair <- vector("list", nrow(tr$edge))                 # share of MPRs with (parent a, child b) per edge
  for (p in rev(post)) {
    ch <- kids[[as.character(p)]]
    for (c in ch) {
      sib <- setdiff(ch, c)
      R <- U[p, ] + colSums(M[sib, , drop = FALSE]); lR <- lNU[p, ] + colSums(lNM[sib, , drop = FALSE])
      for (b in seq_len(k)) {
        v <- R + cost[, b]; m <- min(v); U[c, b] <- m; lNU[c, b] <- lse(lR[v == m])
      }
      tot <- outer(R, D[c, ], "+") + cost
      lw <- outer(lR, lND[c, ], "+")
      pr <- ifelse(tot == L, exp(lw - lT), 0)
      pair[[which(tr$edge[, 2] == c)]] <- pr
    }
  }
  node_p <- ifelse(U + D == L, exp(lNU + lND - lT), 0)
  colnames(node_p) <- d$states
  list(score = L, log_n_mpr = lT, pair = pair, node_p = node_p)
}

# ---------------------------------------------------------------- likelihood with a symmetric generator
make_lik <- function(d, hidden) {
  tr <- d$tr; nT <- d$nT; nN <- d$nN; k <- d$k
  po <- reorder(tr, "postorder")
  E <- po$edge; bl <- po$edge.length
  tipL <- if (hidden) cbind(d$obs, d$obs) else d$obs
  m <- ncol(tipL); root <- nT + 1
  iu <- which(upper.tri(diag(k)))
  build <- function(par) {
    q <- exp(par[seq_along(iu)])
    Q <- matrix(0, k, k); Q[iu] <- q; Q <- Q + t(Q); diag(Q) <- -rowSums(Q)
    if (!hidden) return(Q)
    r2 <- exp(par[length(iu) + 1]); al <- exp(par[length(iu) + 2])
    I <- diag(k)
    rbind(cbind(Q - al * I, al * I), cbind(al * I, r2 * Q - al * I))
  }
  nll <- function(par) {
    G <- build(par)
    e <- eigen(G, symmetric = TRUE); V <- e$vectors; W <- exp(outer(bl, e$values))
    L <- matrix(1, nN, m); L[seq_len(nT), ] <- tipL; ls <- 0
    for (i in seq_len(nrow(E))) {
      p <- E[i, 1]; c <- E[i, 2]
      v <- pmax(as.vector(V %*% (W[i, ] * crossprod(V, L[c, ]))), 0)
      L[p, ] <- L[p, ] * v
      s <- max(L[p, ]); if (s <= 0) return(1e12)
      L[p, ] <- L[p, ] / s; ls <- ls + log(s)
    }
    Lr <- L[root, ]
    -(log(sum(Lr^2) / sum(Lr)) + ls)
  }
  list(nll = nll, build = build, npar = length(iu) + if (hidden) 2 else 0, m = m)
}

fit_ml <- function(lk, starts) {
  best <- NULL
  for (s in starts) {
    o <- tryCatch(optim(s, lk$nll, method = "L-BFGS-B", lower = log(1e-8), upper = log(1e4),
                        control = list(maxit = 2000, factr = 1e7)), error = function(e) NULL)
    if (is.null(o)) next
    msg("    start -> logLik %.3f (conv %d, %d evals)", -o$value, o$convergence, o$counts[1])
    if (is.null(best) || o$value < best$value) best <- o
  }
  best
}

# ---------------------------------------------------------------- change counting on maps
map_changes <- function(d, maps, collapse) {
  rows <- list()
  for (s in seq_along(maps)) {
    mp <- maps[[s]]$maps
    for (i in setdiff(which(lengths(mp) > 1), d$excl_edge)) {
      st <- collapse(names(mp[[i]])); st <- st[c(TRUE, st[-1] != st[-length(st)])]
      if (length(st) < 2) next
      rows[[length(rows) + 1]] <- data.frame(sim = s, edge = i, from = st[-length(st)], to = st[-1])
    }
  }
  do.call(rbind, rows)
}
node_post_maps <- function(d, maps, collapse) {
  st <- vapply(maps, function(m) collapse(getStates(m, "nodes")), character(d$tr$Nnode))
  p <- t(apply(st, 1, function(r) table(factor(r, levels = d$states)) / length(r)))
  rownames(p) <- d$lab[(d$nT + 1):d$nN]; p
}

gain_rows <- function(d, method, per_edge_to, nrep = 1) {
  # per_edge_to: data.frame(edge, to, w[, sim]) expected/observed changes into `to`
  child <- d$tr$edge[per_edge_to$edge, 2]
  per_edge_to$viral <- d$viral[child]; per_edge_to$key <- d$in_key[child]
  do.call(rbind, lapply(intersect(FOCAL, d$states), function(s) {
    x <- per_edge_to[per_edge_to$to == s, ]
    keys <- KEY[[d$fam]]
    data.frame(family = d$fam, method = method, to = s, total = round(sum(x$w) / nrep, 2),
               within_all_viral = round(sum(x$w[x$viral]) / nrep, 2),
               key_lineages = if (length(keys)) paste(sprintf("%s:%.2f", keys,
                 sapply(keys, function(kn) sum(x$w[x$key %in% kn]) / nrep)), collapse = ";") else "")
  }))
}

node_row <- function(d, method, node_lab, role, clade, p) {
  p <- p[d$states]
  data.frame(family = d$fam, clade = clade, role = role, node = node_lab, method = method,
             top_state = names(p)[which.max(p)], P_top = round(max(p), 3),
             P_SBL_only = round(if ("SBL_only" %in% names(p)) p[["SBL_only"]] else NA, 3),
             P_states = paste(sprintf("%s:%.3f", names(p)[p > 0.0005], p[p > 0.0005]), collapse = ";"))
}
state_of <- function(d, nd, nodeP) {
  if (nd <= d$nT) { v <- d$obs[nd, ]; return(v / sum(v)) }
  nodeP[d$lab[nd], ]
}

fit_tab <- gains <- keyn <- pbpn <- list()
summ <- character(0)
for (fam in FAMS) {
  d <- load_family(fam)
  msg("%s: %d tips, %d states, %d missing-data tips, %d PF00905-type PBP clades", fam, d$nT, d$k, sum(d$excl),
      length(d$pbp_clades))
  # --- primary SYM (stored)
  mf <- read.delim(file.path(ASR, paste0(fam, "_model_fit.tsv")))
  tra <- read.delim(file.path(ASR, paste0(fam, "_transitions.tsv")))
  tra <- tra[tra$run == "primary", ]
  bc <- read.delim(file.path(ASR, paste0(fam, "_branch_changes.tsv")), stringsAsFactors = FALSE)
  ns <- read.delim(file.path(ASR, paste0(fam, "_node_states.tsv")), check.names = FALSE)
  symP <- as.matrix(ns[, d$states]); rownames(symP) <- ns$node
  sym_g <- do.call(rbind, lapply(intersect(FOCAL, d$states), function(s) {
    x <- bc[bc$to == s, ]; ch <- match(x$child, d$lab)
    keys <- KEY[[fam]]
    data.frame(family = fam, method = "SYM_simmap_primary", to = s, total = sum(tra$mean[tra$to == s]),
               within_all_viral = sum(tra$mean_within_viral_clades[tra$to == s]),
               key_lineages = if (length(keys)) paste(sprintf("%s:%.2f", keys, sapply(keys, function(kn)
                 sum(x$prob[d$in_key[ch] %in% kn]))), collapse = ";") else "")
  }))
  # --- Fitch
  msg("  Fitch over all MPRs")
  fp <- fitch_mpr(d)
  fe <- do.call(rbind, lapply(setdiff(seq_len(nrow(d$tr$edge)), d$excl_edge), function(i) {
    pr <- fp$pair[[i]]; diag(pr) <- 0
    data.frame(edge = i, to = d$states, w = colSums(pr))
  }))
  fe <- fe[fe$w > 0, ]
  fit_g <- gain_rows(d, "Fitch_MPR_average", fe)
  fitP <- fp$node_p[(d$nT + 1):d$nN, , drop = FALSE]; rownames(fitP) <- d$lab[(d$nT + 1):d$nN]
  msg("  parsimony score %d, log(#MPR) %.1f", fp$score, fp$log_n_mpr)
  # --- single-rate SYM refit and scaled two-rate HRM
  lk1 <- make_lik(d, hidden = FALSE)
  tl <- sum(d$tr$edge.length); r0 <- log(max(fp$score, 1) / tl)
  msg("  SYM refit")
  f1 <- fit_ml(lk1, list(rep(r0, lk1$npar)))
  ll_check <- mf$logLik[mf$model == "SYM"]
  msg("  SYM logLik own %.3f vs primary fitMk %.3f", -f1$value, ll_check)
  lk2 <- make_lik(d, hidden = TRUE)
  p1 <- f1$par
  msg("  scaled two-rate HRM")
  f2 <- fit_ml(lk2, list(c(p1 + log(2), log(0.05), r0), c(p1 + log(1.2), log(0.2), r0 + 1),
                         c(p1 + log(3), log(0.01), r0 - 1)))
  r2 <- exp(f2$par[lk1$npar + 1]); al <- exp(f2$par[lk1$npar + 2])
  ft <- data.frame(family = fam, model = c("SYM_primary_fitMk", "SYM_refit", "HRM_scaled_2rate"),
                   logLik = round(c(ll_check, -f1$value, -f2$value), 3), k = c(lk1$npar, lk1$npar, lk2$npar))
  ft$AIC <- round(-2 * ft$logLik + 2 * ft$k, 2)
  ft$r2 <- c(NA, NA, signif(r2, 4)); ft$alpha <- c(NA, NA, signif(al, 4))
  ft$deltaAIC_vs_SYM <- round(ft$AIC - ft$AIC[1], 2)
  fit_tab[[fam]] <- ft
  # --- HRM stochastic maps
  G <- lk2$build(f2$par)
  hs <- c(paste0(d$states, "|r1"), paste0(d$states, "|r2"))
  dimnames(G) <- list(hs, hs)
  xh <- cbind(d$obs, d$obs); colnames(xh) <- hs
  msg("  make.simmap HRM (%d maps)", NSIM)
  maps <- make.simmap(d$tr, xh, Q = G, nsim = NSIM, pi = "fitzjohn", message = FALSE)
  collapse <- function(s) sub("\\|r[12]$", "", s)
  ch <- map_changes(d, maps, collapse)
  he <- if (is.null(ch)) data.frame(edge = integer(0), to = character(0), w = numeric(0)) else
    transform(aggregate(sim ~ edge + to, ch, length), w = sim)
  hrm_g <- gain_rows(d, "HRM_simmap", he, nrep = NSIM)
  hrmP <- node_post_maps(d, maps, collapse)
  catP <- vapply(maps, function(m) grepl("\\|r2$", getStates(m, "nodes")), logical(d$tr$Nnode))
  gains[[fam]] <- rbind(sym_g, fit_g, hrm_g)
  # --- key nodes
  rows <- list()
  for (kn in KEY[[fam]]) {
    nd <- match(kn, d$lab); st <- d$parent[nd]
    for (meth in list(list("SYM_simmap_primary", symP), list("Fitch_MPR_share", fitP), list("HRM_simmap", hrmP))) {
      rows[[length(rows) + 1]] <- node_row(d, meth[[1]], d$lab[st], "stem", kn, state_of(d, st, meth[[2]]))
      rows[[length(rows) + 1]] <- node_row(d, meth[[1]], kn, "crown", kn, state_of(d, nd, meth[[2]]))
    }
  }
  keyn[[fam]] <- do.call(rbind, rows)
  if (length(d$pbp_clades)) {
    pbpn[[fam]] <- do.call(rbind, lapply(d$pbp_clades, function(nd) {
      st <- d$parent[nd]
      ntip <- if (nd <= d$nT) 1L else sum(getDescendants(d$tr, nd) <= d$nT)
      data.frame(family = fam, clade = d$lab[nd], n_viral_tips = ntip, stem = d$lab[st],
                 SYM_P_CompletePBP = round(state_of(d, st, symP)[["Complete_PBP"]], 3),
                 Fitch_P_CompletePBP = round(state_of(d, st, fitP)[["Complete_PBP"]], 3),
                 HRM_P_CompletePBP = round(state_of(d, st, hrmP)[["Complete_PBP"]], 3))
    }))
  }
  summ <- c(summ, sprintf("%s  parsimony score %d; SYM logLik %.3f (refit %.3f, k = %d, AIC %.1f); HRM logLik %.3f (k = %d, AIC %.1f, dAIC %+.1f), r2 = %.3g, alpha = %.3g; share of node states in the r2 category %.2f",
                          fam, fp$score, ll_check, -f1$value, lk1$npar, ft$AIC[1], -f2$value, lk2$npar, ft$AIC[3],
                          ft$deltaAIC_vs_SYM[3], r2, al, mean(catP)))
}

fit_tab <- do.call(rbind, fit_tab); gains <- do.call(rbind, gains); keyn <- do.call(rbind, keyn)
pbpn <- do.call(rbind, pbpn)
w <- function(x, f) write.table(x, file.path(OUT, f), sep = "\t", row.names = FALSE, quote = FALSE)
w(fit_tab, "ASR_Robustness_Model_Fit_2026.tsv"); w(gains, "ASR_Robustness_Gains_2026.tsv")
w(keyn, "ASR_Robustness_Key_Nodes_2026.tsv"); w(pbpn, "ASR_Robustness_PF00905_Clades_2026.tsv")

fmt_tab <- function(x) capture.output(print(x, row.names = FALSE))
pb <- function(col, thr = 0.5) sum(pbpn[[col]] >= thr)
txt <- c(sprintf("ASR robustness (12_asr_gain_robustness_2026.R; %s; HRM maps = %d)", format(Sys.Date()), NSIM), "",
         "Model fit", summ, "", fmt_tab(fit_tab), "",
         "Gains into fused states: total / on branches into all-viral clades / inside key lineages", fmt_tab(gains), "",
         "Key clades: stem (parent of the maximal all-viral clade) and crown states", fmt_tab(keyn[, -ncol(keyn)]), "",
         sprintf("PF00905 maximal all-viral clades with a Complete_PBP tip: %d; stem Complete_PBP with P >= 0.5: SYM %d, Fitch %d, HRM %d; minimum stem P: SYM %.3f, Fitch %.3f, HRM %.3f",
                 nrow(pbpn), pb("SYM_P_CompletePBP"), pb("Fitch_P_CompletePBP"), pb("HRM_P_CompletePBP"),
                 min(pbpn$SYM_P_CompletePBP), min(pbpn$Fitch_P_CompletePBP), min(pbpn$HRM_P_CompletePBP)))
writeLines(txt, file.path(OUT, "ASR_Robustness_Summary_2026.txt"))
cat(txt, sep = "\n")
