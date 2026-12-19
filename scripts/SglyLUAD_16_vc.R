# SglyLUAD_16_vc.R  (part of script 16; plain functions with no project dependency, so that parallel workers can source this file alone)
# SglyLUAD. Written 2026-10-27.
# Variance-component model of the tumour vs normal change: pair differences of a glycoform nested in a site nested in a gene.
# Added after the primary analysis: nothing here changes a B or C label. Finished scripts are never modified.

VC_GROUPS <- c("gene", "site", "gly")

# ---- cell table: one row per (glycoform, pair) with a value. Uc, Ac = glycoforms x pairs (pair-median centred); same missing pattern. ----
# Xc = glycoforms x covariates (already centred within site) or NULL.
build_cells <- function(Uc, Ac, gene, site, gid, Xc = NULL) {
  stopifnot(is.matrix(Uc), identical(dim(Uc), dim(Ac)), identical(is.na(Uc), is.na(Ac)), length(gene) == nrow(Uc), length(site) == nrow(Uc), length(gid) == nrow(Uc),
            !anyNA(gene), !anyNA(site), !anyNA(gid), !anyDuplicated(gid))
  w <- which(!is.na(Uc), arr.ind = TRUE)
  w <- w[order(w[, 1], w[, 2]), , drop = FALSE]
  cells <- data.frame(y = Uc[w], yA = Ac[w], gene = factor(gene[w[, 1]]), site = factor(site[w[, 1]]), gly = factor(gid[w[, 1]]), pair = factor(w[, 2]))
  if (!is.null(Xc)) {
    stopifnot(nrow(Xc) == nrow(Uc), !is.null(colnames(Xc)))
    for (j in seq_len(ncol(Xc))) cells[[colnames(Xc)[j]]] <- Xc[w[, 1], j]
  }
  cells
}

# ---- composition covariates, centred within site (pre-specification point 3) ----
comp_matrix <- function(ir) {
  fb <- factor(ir$fuc_bin, levels = c("0", "1", "2", "3+")); sb <- factor(ir$sia_bin, levels = c("0", "1", "2", "3+")); hb <- factor(ir$hexnac_bin, levels = c("<=3", "4", ">=5"))
  stopifnot(!anyNA(fb), !anyNA(sb), !anyNA(hb))
  mm <- stats::model.matrix(~ fb + sb + hb)[, -1, drop = FALSE]
  labs <- colnames(mm)
  sid <- match(ir$site_id, unique(ir$site_id))
  ns <- as.numeric(table(sid)[as.character(seq_len(max(sid)))])
  mean_by_site <- rowsum(mm, sid, reorder = TRUE) / ns
  Xc <- mm - mean_by_site[sid, , drop = FALSE]
  colnames(Xc) <- paste0("cc", seq_len(ncol(Xc)))
  attr(Xc, "labels") <- labs
  Xc
}

# ---- one fit ----
vc_formula <- function(resp, ccols, extra = character(0)) {
  fx <- if (length(ccols)) paste(c("1", ccols), collapse = " + ") else "1"
  stats::as.formula(paste(resp, "~", fx, "+ (1 | gene) + (1 | site) + (1 | gly)", if (length(extra)) paste("+", paste(extra, collapse = " + ")) else ""))
}
vc_control <- function() lme4::lmerControl(optimizer = "bobyqa", calc.derivs = FALSE, check.conv.singular = "ignore", check.rankX = "silent.drop.cols", check.nobs.vs.nRE = "ignore")
theta_named <- function(fit) { th <- lme4::getME(fit, "theta"); names(th) <- sub("\\.\\(Intercept\\)$", "", names(th)); th }

# theta0: named vector (by grouping term) of a fit of the same model, used as start when given
fit_vc <- function(cells, resp = "y", ccols = character(0), theta0 = NULL, extra = character(0)) {
  fml <- vc_formula(resp, ccols, extra); ctl <- vc_control()
  t0 <- Sys.time()
  start <- NULL
  if (!is.null(theta0)) {
    nm <- names(lme4::lFormula(fml, data = cells, REML = TRUE, control = ctl)$reTrms$cnms)
    if (all(nm %in% names(theta0))) start <- list(theta = unname(theta0[nm]))
  }
  fit <- if (is.null(start)) lme4::lmer(fml, data = cells, REML = TRUE, control = ctl) else lme4::lmer(fml, data = cells, REML = TRUE, control = ctl, start = start)
  conv <- fit@optinfo$conv$opt
  list(fit = fit, theta = theta_named(fit), singular = lme4::isSingular(fit, tol = 1e-4), conv_opt = if (is.null(conv)) NA_integer_ else as.integer(conv),
       seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# variance components of a fit (named; Residual last) and the variance of the fixed composition effects across glycoforms
vc_vars <- function(fit) {
  vc <- lme4::VarCorr(fit)
  v <- vapply(names(vc), function(g) as.numeric(attr(vc[[g]], "stddev"))[1]^2, 0)
  c(v, resid = attr(vc, "sc")^2)
}
fixed_var <- function(cells, fit, ccols) {
  if (!length(ccols)) return(list(v = 0, xb = NULL, idx = NULL))
  b <- lme4::fixef(fit); b <- b[intersect(names(b), ccols)]
  if (!length(b)) return(list(v = 0, xb = NULL, idx = NULL))
  idx <- match(levels(cells$gly), cells$gly)
  Xg <- as.matrix(cells[idx, names(b), drop = FALSE])
  xb <- as.numeric(Xg %*% b)
  list(v = mean(xb^2), xb = xb, idx = idx)
}
# shares of the variance of the tumour vs normal change among glycoforms
shares16 <- function(v, vcomp = 0) {
  g <- v[["gene"]]; s <- v[["site"]]; l <- v[["gly"]]
  tot <- g + s + l + vcomp
  c(share_gene = g / tot, share_site = s / tot, share_gly_total = (l + vcomp) / tot, share_gly_shared = vcomp / tot, share_gly_specific = l / tot,
    total_var = tot, var_gene = g, var_site = s, var_gly = l, var_shared = vcomp, var_resid = v[["resid"]])
}

# ---- gene-cluster resampling (genes drawn with replacement; every drawn copy gets its own gene, site and glycoform labels) ----
gene_index <- function(cells) split(seq_len(nrow(cells)), cells$gene)
resample_cells <- function(cells, gidx, pick) {
  rows <- unlist(gidx[pick], use.names = FALSE)
  rep_id <- rep(seq_along(pick), lengths(gidx[pick]))
  out <- cells[rows, , drop = FALSE]
  out$gene <- factor(rep_id)
  out$site <- factor(paste(rep_id, as.integer(cells$site)[rows], sep = "_"))
  out$gly  <- factor(paste(rep_id, as.integer(cells$gly)[rows], sep = "_"))
  rownames(out) <- NULL
  out
}

# ---- simulation on a real cell table (controls): y = gene + site + glycoform effect + composition effect + pair shift + noise, then pair-median centred ----
# sds = c(gene, site, gly); comp_var = target variance of the composition effect across glycoforms; abund_sd = sd of an extra gene effect added to the unadjusted response only
simulate_cells <- function(cells, sds, comp_var, noise, pair_sd, abund_sd, abund_noise, ccols, seed) {
  set.seed(seed)
  ng <- nlevels(cells$gene); ns <- nlevels(cells$site); nl <- nlevels(cells$gly)
  a <- stats::rnorm(ng) * sds[1]; b <- stats::rnorm(ns) * sds[2]; cc <- stats::rnorm(nl) * sds[3]
  idx <- match(levels(cells$gly), cells$gly)
  xb <- rep(0, nl)
  if (comp_var > 0) {
    beta0 <- stats::rnorm(length(ccols))
    x0 <- as.numeric(as.matrix(cells[idx, ccols, drop = FALSE]) %*% beta0)
    xb <- x0 * sqrt(comp_var / mean(x0^2))
  }
  ps <- stats::rnorm(nlevels(cells$pair)) * pair_sd
  n <- nrow(cells)
  base <- a[as.integer(cells$gene)] + b[as.integer(cells$site)] + cc[as.integer(cells$gly)] + xb[as.integer(cells$gly)] + ps[as.integer(cells$pair)] + stats::rnorm(n) * noise
  yA <- base
  yU <- base
  if (abund_sd > 0) {
    p <- stats::rnorm(ng) * abund_sd
    gp <- matrix(stats::rnorm(ng * nlevels(cells$pair)) * abund_noise, ng)
    yU <- base + p[as.integer(cells$gene)] + gp[cbind(as.integer(cells$gene), as.integer(cells$pair))]
  }
  cen <- function(y) y - stats::ave(y, cells$pair, FUN = stats::median)
  # realized variances of the drawn effects (the estimands): gene and site levels unweighted, glycoform level over glycoforms
  real <- c(gene = stats::var(a), site = stats::var(b), gly = stats::var(cc), comp = mean(xb^2), abund_gene = if (abund_sd > 0) stats::var(a + p) else NA_real_)
  list(y = cen(yU), yA = cen(yA), real = real)
}

# ---- best linear unbiased predictions (conditional modes) as plain tables ----
blups <- function(fit) {
  re <- lme4::ranef(fit)
  lapply(re[intersect(names(re), VC_GROUPS)], function(d) setNames(d[["(Intercept)"]], rownames(d)))
}

# ---- exact additive split of the pair-centred unadjusted difference: Uc = P + S + G ----
# P = Uc - Ac (protein change); S = mean of Ac over the glycoforms of the site measured in that pair (>= 2); G = Ac - S
det_split <- function(Uc, Ac, gene, site, min_cells = 20L, tol = 1e-9) {
  stopifnot(identical(is.na(Uc), is.na(Ac)))
  P <- Uc - Ac
  gi <- match(gene, unique(gene)); sid <- match(site, unique(site))
  # guard: P is the same for every glycoform of a gene in a pair (the protein join)
  mx <- 0
  for (k in seq_len(ncol(P))) {
    r <- tapply(P[, k], gi, function(x) { x <- x[!is.na(x)]; if (length(x) < 2L) 0 else max(x) - min(x) })
    mx <- max(mx, unlist(r))
  }
  if (mx > tol) stop(sprintf("Protein-join guard FAILED: unadjusted minus adjusted differs between glycoforms of one gene in the same pair by up to %.3g.", mx))
  Z <- Ac; Z[is.na(Z)] <- 0; N <- !is.na(Ac); storage.mode(N) <- "double"
  Ss <- rowsum(Z, sid, reorder = TRUE); Sn <- rowsum(N, sid, reorder = TRUE)
  S <- Ss[sid, , drop = FALSE] / pmax(Sn[sid, , drop = FALSE], 1)
  S[is.na(Ac) | Sn[sid, , drop = FALSE] < 2] <- NA
  G <- Ac - S
  ok <- !is.na(S)
  chk <- max(abs((P + S + G - Uc)[ok]))
  if (chk > tol) stop(sprintf("Additivity guard FAILED: P + S + G differs from the unadjusted difference by up to %.3g.", chk))
  cm <- function(X) { Y <- X; Y[!ok] <- NA; rowMeans(Y, na.rm = TRUE) }
  n <- rowSums(ok)
  keep <- n >= min_cells
  d <- data.frame(n_cells = n, d_total = cm(Uc), d_protein = cm(P), d_site = cm(S), d_glycan = cm(G), stringsAsFactors = FALSE)
  d[!keep, c("d_total", "d_protein", "d_site", "d_glycan")] <- NA
  list(d = d, keep = keep, guard_protein_join = mx, guard_additivity = chk)
}
wcov <- function(x, y, w) { mx <- sum(w * x) / sum(w); my <- sum(w * y) / sum(w); sum(w * (x - mx) * (y - my)) / sum(w) }
det_shares <- function(d, site) {
  k <- !is.na(d$d_total)
  nsite <- table(site[k])
  out <- list()
  for (wt in c("glycoform", "site_balanced")) {
    w <- if (wt == "glycoform") rep(1, sum(k)) else 1 / as.numeric(nsite[as.character(site[k])])
    tv <- wcov(d$d_total[k], d$d_total[k], w)
    sh <- c(protein = wcov(d$d_protein[k], d$d_total[k], w), site = wcov(d$d_site[k], d$d_total[k], w), glycan = wcov(d$d_glycan[k], d$d_total[k], w)) / tv
    stopifnot(abs(sum(sh) - 1) < 1e-9)
    out[[wt]] <- data.frame(weighting = wt, n_glycoforms = sum(k), n_sites = length(nsite), var_total = tv, share_protein = sh[["protein"]], share_site = sh[["site"]], share_glycan = sh[["glycan"]],
                            sd_protein = sqrt(wcov(d$d_protein[k], d$d_protein[k], w)), sd_site = sqrt(wcov(d$d_site[k], d$d_site[k], w)), sd_glycan = sqrt(wcov(d$d_glycan[k], d$d_glycan[k], w)),
                            stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
# ---- parallel workers: globals are sent once with worker_init(); the tasks read them ----
worker_init <- function(g) { list2env(g, envir = globalenv()); invisible(NULL) }

# one gene-cluster bootstrap resample: composition model on the unadjusted response, plain model on the adjusted response (paired by resample)
boot_task16 <- function(b) {
  set.seed(BOOT_BASE_W + b)
  pick <- sample(length(gidx_W), replace = TRUE)
  rc <- resample_cells(cells_W, gidx_W, pick)
  fu <- fit_vc(rc, "y", ccols_W, theta0 = th_U_W)
  fa <- fit_vc(rc, "yA", character(0), theta0 = th_A_W)
  vu <- vc_vars(fu$fit); su <- shares16(vu, fixed_var(rc, fu$fit, ccols_W)$v)
  va <- vc_vars(fa$fit); sa <- shares16(va, 0)
  data.frame(b = b, t(su[c("share_gene", "share_site", "share_gly_total", "share_gly_shared", "share_gly_specific", "total_var")]),
             A_share_gene = sa[["share_gene"]], A_share_site = sa[["share_site"]], A_share_gly = sa[["share_gly_total"]], A_total_var = sa[["total_var"]],
             explained_gene = 1 - va[["gene"]] / vu[["gene"]], singular_U = fu$singular, singular_A = fa$singular,
             conv_U = fu$conv_opt, conv_A = fa$conv_opt, seconds = fu$seconds + fa$seconds, stringsAsFactors = FALSE)
}

# one control repeat on the quarter design: job = c(scenario row, repeat)
ctl_task16 <- function(job) {
  s <- job[[1]]; r <- job[[2]]; sc <- scen_W[s, ]
  sim <- simulate_cells(cq_W, c(sc$sd_gene, sc$sd_site, sc$sd_gly), sc$comp_var, NOISE_W, PAIR_W, sc$abund_sd, ABN_W, ccols_W, KSEED_W + 1000L * s + r)
  d <- cq_W; d$y <- sim$y; d$yA <- sim$yA
  f <- fit_vc(d, "y", ccols_W); v <- vc_vars(f$fit); est <- shares16(v, fixed_var(d, f$fit, ccols_W)$v)
  rv <- c(gene = sim$real[["gene"]], site = sim$real[["site"]], gly = sim$real[["gly"]], resid = NOISE_W^2)
  pl <- shares16(rv, sim$real[["comp"]])
  ex_est <- NA_real_; ex_pl <- NA_real_
  if (sc$abund_sd > 0) {
    fa <- fit_vc(d, "yA", character(0)); va <- vc_vars(fa$fit)
    ex_est <- 1 - va[["gene"]] / v[["gene"]]; ex_pl <- 1 - sim$real[["gene"]] / sim$real[["abund_gene"]]
  }
  data.frame(scenario = sc$name, rep = r, seed = KSEED_W + 1000L * s + r,
             pl_gene = pl[["share_gene"]], pl_site = pl[["share_site"]], pl_gly_total = pl[["share_gly_total"]], pl_gly_shared = pl[["share_gly_shared"]], pl_gly_specific = pl[["share_gly_specific"]],
             es_gene = est[["share_gene"]], es_site = est[["share_site"]], es_gly_total = est[["share_gly_total"]], es_gly_shared = est[["share_gly_shared"]], es_gly_specific = est[["share_gly_specific"]],
             sd_gene = sqrt(est[["var_gene"]]), sd_site = sqrt(est[["var_site"]]), sd_gly_all = sqrt(est[["var_gly"]] + est[["var_shared"]]),
             expl_planted = ex_pl, expl_est = ex_est, singular = f$singular, conv = f$conv_opt, stringsAsFactors = FALSE)
}
# ---- END OF SglyLUAD_16_vc.R ----
