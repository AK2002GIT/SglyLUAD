# SglyLUAD_17_core.R  (part of script 17; plain functions without file access, sourced by SglyLUAD_17_helpers.R)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_17_structure_glycan.R (fixed 2026-10-27, detection >= 1 sample).
# Added after the primary analysis: nothing here changes a B or C label.

# ---- traits and design constants (pre-specification points 2 to 5) ----
TR17      <- c("F", "S", "BR", "HM")
EXPECT17  <- c(F = 1, S = 0, BR = 1, HM = -1)       # expected sign of the exposure (RSA) effect (Thaysen-Andersen and Packer 2012, PubMed 22798492); 0 = no stated expectation
MIN_GLY17 <- 3L                                      # a site enters with >= 3 detected glycoforms
DET17     <- c(primary = 1L, det10 = 10L, det22 = 22L)   # detected = measured in >= this many of the 211 samples
LOGMARGIN17 <- log(1.15)                             # Equivalent margin on the log odds ratio per SD
ALPHA17   <- 0.05
FP_MAX17  <- 0.07                                    # pooled false-positive rate
FP_TRAIT_MAX17 <- 0.10                               # per trait
POWER_MIN17 <- 0.80; E1_MAX17 <- 0.05; E2_MIN17 <- 0.80
HM_MIN_SITES17 <- 200L                               # HM is testable if >= 200 analysis sites have >= 1 HM-like glycoform
N_REP17 <- if (exists("TEST_N17")) TEST_N17$rep else 100L; N_RECHECK17 <- if (exists("TEST_N17")) TEST_N17$recheck else 10L                        # TEST_N17 is set only in test runs
N_PERM17 <- if (exists("TEST_N17")) TEST_N17$perm else 200L; N_PERM2_17 <- if (exists("TEST_N17")) TEST_N17$perm2 else 500L; B_BIN17 <- if (exists("TEST_N17")) TEST_N17$bin else 200L
SC17 <- data.frame(name = c("null", "or115", "or130", "or150", "conf"), b = log(c(1, 1.15, 1.3, 1.5, 1)), conf = c(0, 0, 0, 0, 0.5), stringsAsFactors = FALSE)
SC17$idx <- seq_len(nrow(SC17))

# ---- seeds (pre-specification point 8) ----
SETS17 <- list(A = list(name = "A", K = 24700000L), B = list(name = "B", K = 24800000L))
PERM_BASE17 <- 24900000L; BIN_BASE17 <- 25000000L
EARLIER17 <- c(20261021L, 20261022L, seq(20300000L, 24600000L, by = 100000L))
sim_seed17  <- function(base, tri, sc, rep) as.integer(base + 10000L * tri + 1000L * sc + rep)
perm_seed17 <- function(tri, r) as.integer(PERM_BASE17 + 1000L * tri + r)
perm2_seed17 <- function(r) as.integer(PERM_BASE17 + 50000L + r)
bin_seed17  <- function(which, r) as.integer(BIN_BASE17 + 50000L * which + r)      # which = 0 (main seed set) or 1 (other seed set)
check_seeds17 <- function() {
  mk <- function(base) unlist(lapply(1:4, function(t) unlist(lapply(SC17$idx, function(s) sim_seed17(base, t, s, seq_len(N_REP17))))))
  a <- mk(SETS17$A$K); b <- mk(SETS17$B$K)
  p1 <- unlist(lapply(1:4, function(t) perm_seed17(t, seq_len(N_PERM17)))); p2 <- perm2_seed17(seq_len(N_PERM2_17))
  bb <- c(bin_seed17(0, 1:(B_BIN17 + 1L)), bin_seed17(1, 1:(B_BIN17 + 1L)))
  allv <- c(a, b, p1, p2, bb)
  earlier <- as.vector(outer(EARLIER17, 0:99999, "+"))
  bases <- c(SETS17$A$K, SETS17$B$K, PERM_BASE17, BIN_BASE17)
  dd <- abs(outer(bases, bases, "-")); diag(dd) <- Inf
  stopifnot(!anyDuplicated(allv), !any(allv %in% earlier), !(1L %in% allv), min(dd) >= 100000L, min(bases) - max(EARLIER17) >= 100000L)
  length(allv)
}

# ---- trait flags from the glycan composition (same definitions as script 15) ----
glycan_flags17 <- function(glycan) {
  rx <- "^N([0-9]+)H([0-9]+)F([0-9]+)S([0-9]+)G([0-9]+)$"
  stopifnot(all(grepl(rx, glycan)))
  n <- as.integer(sub(rx, "\\1", glycan)); h <- as.integer(sub(rx, "\\2", glycan)); f <- as.integer(sub(rx, "\\3", glycan)); s <- as.integer(sub(rx, "\\4", glycan))
  cbind(one = 1L, F = as.integer(f >= 1L), S = as.integer(s >= 1L), BR = as.integer(n >= 5L), HM = as.integer(n == 2L & h >= 5L & h <= 12L & f == 0L & s == 0L))
}
# per site: number of detected glycoforms and the number with each trait; detected = measured in >= det_min samples (nmeas)
site_counts17 <- function(site_id, gene, glycan, nmeas, det_min) {
  keep <- nmeas >= det_min
  if (!any(keep)) stop("No glycoform is detected at this threshold. Stopping.")
  sid <- site_id[keep]; gn <- gene[keep]
  fl <- glycan_flags17(glycan[keep])
  rs <- rowsum(fl, sid)
  gpos <- match(rownames(rs), sid)
  if (any(tapply(gn, sid, function(x) length(unique(x))) != 1L)) stop("A site has more than one gene symbol. Stopping.")
  data.frame(site_id = rownames(rs), gene = gn[gpos], n_det = as.integer(rs[, "one"]), k_F = as.integer(rs[, "F"]), k_S = as.integer(rs[, "S"]),
             k_BR = as.integer(rs[, "BR"]), k_HM = as.integer(rs[, "HM"]), stringsAsFactors = FALSE)
}
zs17 <- function(x) (x - mean(x, na.rm = TRUE)) / stats::sd(x, na.rm = TRUE)
# analysis table: counts joined with the structure features (mapped sites with finite rsa and plddt), sorted by gene
prep_sites17 <- function(counts, feat, min_gly = MIN_GLY17) {
  need <- c("site_id", "status", "rsa", "plddt", "in_domain", "dist_nearest_site", "fragment_model")
  if (!all(need %in% names(feat))) stop("The feature table lacks columns: ", paste(setdiff(need, names(feat)), collapse = ", "))
  ft <- feat[feat$status == "mapped", c("site_id", "rsa", "plddt", "in_domain", "dist_nearest_site", "fragment_model")]
  d <- merge(counts, ft, by = "site_id")
  d <- d[d$n_det >= min_gly & is.finite(d$rsa) & is.finite(d$plddt), , drop = FALSE]
  d <- d[order(d$gene, d$site_id), , drop = FALSE]; rownames(d) <- NULL
  d$gene_idx <- match(d$gene, unique(d$gene))
  d$rsa_z <- zs17(d$rsa); d$plddt_z <- zs17(d$plddt); d$logn <- log(d$n_det)
  d$dom <- as.numeric(d$in_domain); d$dist_z <- zs17(log1p(d$dist_nearest_site))
  d
}

# ---- designs: within-protein and between-protein parts of every covariate (Mundlak), or the plain pooled design ----
make_X17 <- function(d, vars, mundlak = TRUE) {
  cols <- list("(Intercept)" = rep(1, nrow(d)))
  for (v in vars) {
    x <- d[[v]]
    if (anyNA(x)) stop("Missing value in covariate ", v, ". Stopping.")
    if (mundlak) { b <- stats::ave(x, d$gene_idx); cols[[paste0(v, "_w")]] <- x - b; cols[[paste0(v, "_b")]] <- b }
    else cols[[v]] <- x
  }
  do.call(cbind, cols)
}
# cluster-robust (gene) sandwich; score = the per-row score multiplier (n (y - mu) for the logit model, residual for least squares), W = the weight of the bread
cl_vcov17 <- function(X, score, W, gidx) {
  U <- X * score
  Ug <- rowsum(U, gidx, reorder = FALSE)
  G <- nrow(Ug); N <- nrow(X); p <- ncol(X)
  bread <- solve(crossprod(X, X * W))
  (G / (G - 1)) * ((N - 1) / (N - p)) * (bread %*% crossprod(Ug) %*% bread)
}
slow_cl_vcov17 <- function(X, score, W, gidx) {     # synthetic check only: the same by explicit loops over clusters
  G <- length(unique(gidx)); N <- nrow(X); p <- ncol(X)
  meat <- matrix(0, p, p)
  for (g in unique(gidx)) { i <- which(gidx == g); s <- colSums(X[i, , drop = FALSE] * score[i]); meat <- meat + tcrossprod(s) }
  bread <- solve(t(X) %*% (X * W))
  (G / (G - 1)) * ((N - 1) / (N - p)) * (bread %*% meat %*% bread)
}
coef_tab17 <- function(est, V, G) {
  se <- sqrt(diag(V)); t <- est / se; df <- G - 1
  q95 <- stats::qt(0.975, df); q90 <- stats::qt(0.95, df)
  data.frame(term = names(est), est = unname(est), se = unname(se), p = 2 * stats::pt(-abs(t), df), lo95 = unname(est - q95 * se), hi95 = unname(est + q95 * se),
             lo90 = unname(est - q90 * se), hi90 = unname(est + q90 * se), stringsAsFactors = FALSE)
}
# logit model of the detected-glycoform counts (k of n) with gene-cluster robust errors; NULL if it does not converge or is rank deficient
fit_site17 <- function(X, k, n, gidx) {
  y <- k / n
  f <- suppressWarnings(stats::glm.fit(X, y, weights = n, family = stats::binomial(), control = list(epsilon = 1e-8, maxit = 50)))
  if (!isTRUE(f$converged) || f$rank < ncol(X)) return(NULL)
  mu <- f$fitted.values
  V <- try(cl_vcov17(X, n * (y - mu), n * mu * (1 - mu), gidx), silent = TRUE)
  if (inherits(V, "try-error") || anyNA(V)) return(NULL)
  est <- stats::setNames(f$coefficients, colnames(X))
  coef_tab17(est, V, length(unique(gidx)))
}
fit_ols17 <- function(X, y, gidx) {
  qrx <- qr(X); if (qrx$rank < ncol(X)) return(NULL)
  b <- solve(crossprod(X), crossprod(X, y)); e <- as.numeric(y - X %*% b)
  V <- try(cl_vcov17(X, e, rep(1, nrow(X)), gidx), silent = TRUE)
  if (inherits(V, "try-error") || anyNA(V)) return(NULL)
  coef_tab17(stats::setNames(as.numeric(b), colnames(X)), V, length(unique(gidx)))
}

# ---- labels (pre-specification point 4) ----
raw_label17 <- function(est, lo90, hi90, p_holm) {
  ifelse(!is.na(p_holm) & p_holm < ALPHA17, ifelse(est > 0, "Associated_up", "Associated_down"),
         ifelse(!is.na(lo90) & !is.na(hi90) & lo90 > -LOGMARGIN17 & hi90 < LOGMARGIN17, "Equivalent", "Inconclusive"))
}
# V = list(fp_ok = logical, power = named logical per trait, e1 = named logical, e2 = named logical)
final_label17 <- function(raw, trait, V) {
  vapply(seq_along(raw), function(i) {
    r <- raw[i]; tr <- trait[i]
    if (grepl("^Associated", r)) return(if (isTRUE(V$fp_ok)) r else paste0(r, "_control_FAILED"))
    if (r == "Equivalent") return(if (isTRUE(V$e1[[tr]]) && isTRUE(V$e2[[tr]])) r else "Equivalent_not_reported")
    if (isTRUE(V$power[[tr]])) "Inconclusive" else "Inconclusive_test_not_sensitive"
  }, "")
}
replication17 <- function(final, trait) {
  e <- unname(EXPECT17[trait]); base <- sub("_control_FAILED$", "", final); suf <- ifelse(grepl("_control_FAILED$", final), "_control_FAILED", "")
  r <- ifelse(e == 0, "No_expectation",
       ifelse(base == "Associated_up" & e > 0 | base == "Associated_down" & e < 0, "Replicated",
       ifelse(base %in% c("Associated_up", "Associated_down"), "Opposite",
       ifelse(base == "Equivalent", "Not_replicated_equivalent", "Not_replicated_inconclusive"))))
  ifelse(r == "No_expectation", r, paste0(r, suf))
}

# ---- permutations (rows must be sorted by gene) ----
perm_within17 <- function(gene_idx) order(gene_idx, stats::runif(length(gene_idx)))     # shuffles rows inside every gene, genes stay in place
perm_blocks17 <- function(gene_idx) {                                                      # swaps whole gene blocks of equal size (keeps the within-gene structure)
  sizes <- tabulate(gene_idx); starts <- cumsum(c(1L, sizes))[seq_along(sizes)]
  idx <- seq_along(gene_idx)
  for (s in sort(unique(sizes))) {
    gs <- which(sizes == s); pg <- gs[sample.int(length(gs))]
    idx[as.vector(outer(starts[gs], 0:(s - 1L), "+"))] <- as.vector(outer(starts[pg], 0:(s - 1L), "+"))
  }
  idx
}

# ---- planted simulation (pre-specification point 5) ----
sim_k17 <- function(d, par, b, conf, seed) {
  set.seed(seed)
  G <- max(d$gene_idx)
  ug <- stats::rnorm(G, 0, par$s_g)
  gm <- as.numeric(tapply(d$rsa_z, d$gene_idx, mean)); sdg <- stats::sd(gm)
  gz <- if (is.finite(sdg) && sdg > 0) (gm - mean(gm)) / sdg else rep(0, G)
  eta <- par$a + b * d$rsa_z + ug[d$gene_idx] + conf * gz[d$gene_idx] + stats::rnorm(nrow(d), 0, par$s_s)
  stats::rbinom(nrow(d), d$n_det, stats::plogis(eta))
}
TERMS17 <- c(rsa_w = "rsa_z_w", plddt_w = "plddt_z_w", rsa_b = "rsa_z_b")
one_sim17 <- function(tr, tri, D, X1, X0, par, sc, rep, base) {
  seed <- sim_seed17(base, tri, sc$idx, rep)
  k <- sim_k17(D, par, sc$b, sc$conf, seed)
  f1 <- fit_site17(X1, k, D$n_det, D$gene_idx); f0 <- fit_site17(X0, k, D$n_det, D$gene_idx)
  r <- data.frame(trait = tr, scenario = sc$name, rep = rep, seed = seed, ok = !is.null(f1) && !is.null(f0), stringsAsFactors = FALSE)
  get <- function(f, term, nm) {
    cols <- c("est", "se", "p", "lo90", "hi90")
    v <- if (is.null(f)) rep(NA_real_, 5) else unlist(f[f$term == term, cols])
    stats::setNames(as.list(v), paste0(nm, "_", cols))
  }
  r <- cbind(r, as.data.frame(c(get(f1, "rsa_z_w", "rsa_w"), get(f1, "plddt_z_w", "plddt_w"), get(f1, "rsa_z_b", "rsa_b"), get(f0, "rsa_z", "pool_rsa"))))
  r$k_sum <- sum(k)
  r
}
is_equiv17 <- function(lo90, hi90) !is.na(lo90) & !is.na(hi90) & lo90 > -LOGMARGIN17 & hi90 < LOGMARGIN17
# judge one control table (all traits): per-trait and pooled measures against the pre-specified rules
judge17 <- function(tab) {
  rows <- list()
  add <- function(measure, trait, value, rule = NA_real_, pass = NA) rows[[length(rows) + 1L]] <<- data.frame(measure = measure, trait = trait, value = value, rule = rule, pass = pass, stringsAsFactors = FALSE)
  fpv <- function(tt, sc) { t <- tt[tt$scenario == sc, ]; c(t$rsa_w_p, t$plddt_w_p) }
  for (tr in c(TR17, "pooled")) {
    tt <- if (tr == "pooled") tab else tab[tab$trait == tr, ]
    mx <- if (tr == "pooled") FP_MAX17 else FP_TRAIT_MAX17
    for (sc in c("null", "conf")) { p <- fpv(tt, sc); v <- mean(p < ALPHA17, na.rm = TRUE); add(paste0("fp_", sc), tr, v, mx, v <= mx) }
    if (tr != "pooled") {
      t3 <- tt[tt$scenario == "or130", ]; v <- mean(t3$rsa_w_p < ALPHA17 & t3$rsa_w_est > 0, na.rm = TRUE); add("power_or130", tr, v, POWER_MIN17, v >= POWER_MIN17)
      v <- mean(is_equiv17(t3$rsa_w_lo90, t3$rsa_w_hi90)); add("e1_or130", tr, v, E1_MAX17, v <= E1_MAX17)
      tn <- tt[tt$scenario == "null", ]; v <- mean(c(is_equiv17(tn$rsa_w_lo90, tn$rsa_w_hi90), is_equiv17(tn$plddt_w_lo90, tn$plddt_w_hi90))); add("e2_null", tr, v, E2_MIN17, v >= E2_MIN17)
      for (sc in c("or115", "or150")) { t2 <- tt[tt$scenario == sc, ]; add(paste0("power_", sc), tr, mean(t2$rsa_w_p < ALPHA17 & t2$rsa_w_est > 0, na.rm = TRUE)) }
      tc <- tt[tt$scenario == "conf", ]
      add("conf_between_detect", tr, mean(tc$rsa_b_p < ALPHA17 & tc$rsa_b_est > 0, na.rm = TRUE))
      add("conf_pooled_detect", tr, mean(tc$pool_rsa_p < ALPHA17 & tc$pool_rsa_est > 0, na.rm = TRUE))
      add("est_ratio_or130", tr, mean(t3$rsa_w_est, na.rm = TRUE) / log(1.3))
      add("fit_failed", tr, mean(!tt$ok), 0.02, mean(!tt$ok) <= 0.02)
    }
  }
  do.call(rbind, rows)
}
# verdict lines from a judged table (set A decides) plus the permutation results
verdict17 <- function(J, perm_fp, perm_fp_trait, perm2_fp) {
  g <- function(m, tr) J$pass[J$measure == m & J$trait == tr]
  lines <- c(
    paste0("fp_null\t", ifelse(g("fp_null", "pooled") && all(sapply(TR17, function(t) g("fp_null", t))), "PASSED", "FAILED")),
    paste0("fp_conf\t", ifelse(g("fp_conf", "pooled") && all(sapply(TR17, function(t) g("fp_conf", t))), "PASSED", "FAILED")),
    paste0("perm_real\t", ifelse(perm_fp <= FP_MAX17 && all(perm_fp_trait <= FP_TRAIT_MAX17), "PASSED", "FAILED")),
    paste0("perm_part2\t", ifelse(perm2_fp <= FP_MAX17, "PASSED", "FAILED")))
  for (tr in TR17) lines <- c(lines, paste0("power_", tr, "\t", ifelse(g("power_or130", tr), "PASSED", "FAILED")),
                              paste0("e1_", tr, "\t", ifelse(g("e1_or130", tr), "PASSED", "FAILED")), paste0("e2_", tr, "\t", ifelse(g("e2_null", tr), "PASSED", "FAILED")),
                              paste0("fitok_", tr, "\t", ifelse(g("fit_failed", tr), "PASSED", "FAILED")))
  lines
}
parse_verdict17 <- function(lines) {
  kv <- do.call(rbind, strsplit(lines, "\t", fixed = TRUE)); v <- stats::setNames(kv[, 2], kv[, 1])
  P <- function(k) unname(v[k]) == "PASSED"
  list(fp_ok = P("fp_null") && P("fp_conf") && P("perm_real"), perm_part2 = P("perm_part2"),
       power = stats::setNames(sapply(TR17, function(t) P(paste0("power_", t))), TR17),
       e1 = stats::setNames(sapply(TR17, function(t) P(paste0("e1_", t))), TR17),
       e2 = stats::setNames(sapply(TR17, function(t) P(paste0("e2_", t))), TR17), raw = v)
}

# ---- planted parameters of the control from the null model of the real counts (outcomes only; no association is estimated) ----
est_params17 <- function(d, k) {
  p0 <- sum(k) / sum(d$n_det)
  fb <- list(a = stats::qlogis(min(max(p0, 1e-3), 1 - 1e-3)), s_g = 0.6, s_s = 0.6, source = "fallback")
  dd <- data.frame(k = k, nn = d$n_det, gene = factor(d$gene_idx), site = factor(seq_len(nrow(d))))
  m <- try(suppressWarnings(lme4::glmer(cbind(k, nn - k) ~ 1 + (1 | gene) + (1 | site), data = dd, family = stats::binomial(), nAGQ = 0,
                                        control = lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))), silent = TRUE)
  if (inherits(m, "try-error")) return(fb)
  vc <- as.data.frame(lme4::VarCorr(m)); sg <- sqrt(vc$vcov[vc$grp == "gene"]); ss <- sqrt(vc$vcov[vc$grp == "site"])
  if (length(sg) != 1L || length(ss) != 1L || !is.finite(sg) || !is.finite(ss)) return(fb)
  list(a = unname(lme4::fixef(m)[[1]]), s_g = min(max(sg, 0.2), 1.5), s_s = min(max(ss, 0.2), 1.5), source = "glmer", s_g_raw = sg, s_s_raw = ss)
}

# ---- binned descriptive shares with gene-cluster bootstrap intervals ----
bin_defs17 <- function(d) {
  q <- stats::quantile(d$rsa, c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
  list(rsa_quartile = factor(cut(d$rsa, unique(q), include.lowest = TRUE, labels = FALSE), levels = 1:4, labels = paste0("Q", 1:4)),
       plddt_class = factor(ifelse(d$plddt < 70, "lt70", ifelse(d$plddt < 90, "70to90", "ge90")), levels = c("lt70", "70to90", "ge90")))
}
bin_table17 <- function(d, seed_which, B = B_BIN17) {
  bd <- bin_defs17(d); G <- max(d$gene_idx); out <- list()
  seeds <- bin_seed17(seed_which, seq_len(B))
  W <- vapply(seeds, function(s) { set.seed(s); tabulate(sample.int(G, G, replace = TRUE), G) }, numeric(G))   # G x B resample weights
  for (bt in names(bd)) for (lv in levels(bd[[bt]])) {
    r <- which(bd[[bt]] == lv)
    for (tr in TR17) {
      k <- d[[paste0("k_", tr)]][r]; n <- d$n_det[r]; gi <- d$gene_idx[r]
      Kg <- numeric(G); Ng <- numeric(G); Kg[as.integer(rownames(rowsum(k, gi)))] <- rowsum(k, gi); Ng[as.integer(rownames(rowsum(n, gi)))] <- rowsum(n, gi)
      est <- sum(k) / sum(n)
      bs <- (as.numeric(crossprod(W, Kg))) / (as.numeric(crossprod(W, Ng)))
      ci <- stats::quantile(bs, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
      out[[length(out) + 1L]] <- data.frame(bin_type = bt, bin = lv, trait = tr, n_sites = length(r), n_genes = length(unique(gi)), glycoforms = sum(n),
                                            share_pooled = est, share_site_mean = mean(k / n), lo95 = ci[1], hi95 = ci[2], stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

# ---- synthetic data for the guards (made-up, shaped like the real tables) ----
mock_sites17 <- function(G = 300, seed = 1) {
  set.seed(seed)
  ns <- sample(1:5, G, replace = TRUE, prob = c(0.5, 0.2, 0.15, 0.1, 0.05))
  gene <- rep(sprintf("G%04d", seq_len(G)), ns)
  N <- length(gene)
  d <- data.frame(site_id = sprintf("ENSP%08d_%s_%d", seq_len(N), gene, seq_len(N)), gene = gene, stringsAsFactors = FALSE)
  d$n_det <- sample(3:40, N, replace = TRUE)
  d$rsa <- stats::runif(N, 0, 1); d$plddt <- stats::runif(N, 30, 98)
  d$in_domain <- rbinom(N, 1, 0.3); d$dist_nearest_site <- ifelse(runif(N) < 0.2, NA, runif(N, 2, 60)); d$fragment_model <- rbinom(N, 1, 0.08)
  d$status <- "mapped"
  d
}
