# SglyLUAD_05_helpers.R  (part of script 05; sourced by both sections of SglyLUAD_05_subgroups.R)
# SglyLUAD. Written 2026-10-22.
# Constants and functions fixed by the pre-specification block in SglyLUAD_05_subgroups.R (fixed 2026-10-22).
# SglyLUAD_04_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_03_helpers.R (md5 checked there). Finished scripts are never modified.

ROOT5  <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H4_MD5 <- "3b8eee7b1d86962b29008364b5ce74aa"
if (unname(tools::md5sum(file.path(ROOT5, "scripts/SglyLUAD_04_helpers.R"))) != H4_MD5) stop("SglyLUAD_04_helpers.R md5 differs from the analysis plan (45bb2161...). Stopping.")
source(file.path(ROOT5, "scripts/SglyLUAD_04_helpers.R"))   # gives ROOT, PROC, FDR_CUT, LFC_CUT, N_REP, fmt, load_inputs, pass_group, test_S, DELTA, SE_CAP,
                                                   # N_E_GROUP, E_SHIFTS, E_GROUP_NAMES, MIN_CAPABLE, E1_MAX, E2_MIN, lab3, final_label, judge_E,
                                                   # verdict_text, site_table, P3_MIN_RECOVERY, P3_MAX_FDR

# ---- comparisons (names as in 02_comparison_groups.tsv; sensitivity model = complete case on sex, smoking, purity, suffix _cc) ----
CMP_MAIN    <- c("EGFR", "KRAS", "C1_vs_rest", "C2_vs_rest", "C3_vs_rest", "C4_vs_rest", "STK11", "KEAP1", "Stage_I_vs_IIIII", "C1_vs_rest_no11LU")
CMP_SENS    <- paste0(CMP_MAIN, "_cc")
CMP_PRIMARY <- c("EGFR", "KRAS", "C1_vs_rest", "C2_vs_rest", "C3_vs_rest", "C4_vs_rest")      # site tables for C are saved for these (main model)
EXP_MAIN <- rbind(EGFR = c(38, 72), KRAS = c(33, 77), C1_vs_rest = c(31, 79), C2_vs_rest = c(13, 97), C3_vs_rest = c(30, 80), C4_vs_rest = c(36, 74),
                  STK11 = c(20, 90), KEAP1 = c(12, 98), Stage_I_vs_IIIII = c(46, 30), C1_vs_rest_no11LU = c(27, 79))          # analysis plan section 8
EXP_CC   <- rbind(EGFR = c(37, 65), KRAS = c(30, 72), C1_vs_rest = c(31, 71), C2_vs_rest = c(9, 93), C3_vs_rest = c(29, 73), C4_vs_rest = c(33, 69),
                  STK11 = c(18, 84), KEAP1 = c(9, 93), Stage_I_vs_IIIII = c(44, 27), C1_vs_rest_no11LU = c(27, 71))            # analysis plan section 8
P4_PASS  <- c(EGFR = TRUE, KRAS = TRUE, C1_vs_rest = TRUE, C2_vs_rest = TRUE, C3_vs_rest = TRUE, C4_vs_rest = TRUE, STK11 = TRUE, KEAP1 = FALSE,
              Stage_I_vs_IIIII = TRUE)            # P4 labels (analysis plan section 10); they stand for the nine main comparisons
# se inflation of the group coefficient by sex, smoking and purity: computed independently in Python on 2026-10-22 [assumed: copied from that run, 3 decimals]
INFL_EXPECT <- c(EGFR = 1.049, KRAS = 1.041, C1_vs_rest = 1.083, C2_vs_rest = 1.095, C3_vs_rest = 1.108, C4_vs_rest = 1.077, STK11 = 1.058,
                 KEAP1 = 1.028, Stage_I_vs_IIIII = 1.013, C1_vs_rest_no11LU = 1.083)

# ---- seeds: seed = base + repeat (1..20) + 1000 x comparison number (1..10); the same seed is used for the adjusted and the raw matrix and for both models ----
F_SEED_MAIN   <- 20600000L        # run twice (run1, run2)
F_SEED_ALT    <- 20700000L        # run once
F_EARLIER     <- c(20261021L, 20261022L, 20300000L, 20400000L, 20500000L)
f_seed        <- function(base, r, k) as.integer(base + r + 1000L * k)
all_f_seeds   <- function(base) as.vector(outer(seq_len(N_REP), 1000L * seq_len(length(CMP_MAIN)), function(r, k) base + r + k))
check_f_seeds <- function() {
  earlier <- as.vector(outer(F_EARLIER, 0:12000, "+"))
  a <- all_f_seeds(F_SEED_MAIN); b <- all_f_seeds(F_SEED_ALT)
  stopifnot(!any(a %in% earlier), !any(b %in% earlier), !any(a %in% b), length(unique(a)) == length(a), length(unique(b)) == length(b),
            abs(F_SEED_MAIN - F_SEED_ALT) >= 100000L, min(abs(c(F_SEED_MAIN, F_SEED_ALT) - rep(F_EARLIER, each = 2))) >= 100000L)
  invisible(TRUE)
}
F_RUNS <- list(list(base = F_SEED_MAIN, run = "run1"), list(base = F_SEED_MAIN, run = "run2"), list(base = F_SEED_ALT, run = "run1"))
f_tag  <- function(r) sprintf("seed%d_%s", r$base, r$run)

H5_FILE <- file.path(ROOT5, "scripts/SglyLUAD_05_helpers.R")
H5_SIG  <- unname(tools::md5sum(H5_FILE))            # stamped into every cache file; a changed helper file invalidates the cache
CACHE   <- file.path(ROOT5, "results/tables/05_cache")

# ---- covariates and groups ----
cov_table <- function(st) {
  data.frame(sex_male = ifelse(st$sex %in% "male", 1, ifelse(st$sex %in% "female", 0, NA_real_)),
             smoker   = ifelse(st$smoking %in% "smoker", 1, ifelse(st$smoking %in% "non-smoker", 0, NA_real_)),
             purity   = suppressWarnings(as.numeric(st$purity)))
}
load_groups <- function(st) {
  g <- read.delim(file.path(PROC, "02_comparison_groups.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(identical(g$key, st$key))
  g
}
# design for one comparison: columns 1 = intercept, 2 = group (1 for g1, 0 for g2); the sensitivity model adds sex, smoking, purity (same tumours, same order)
make_design <- function(cov, g1, g2, model) {
  s   <- c(g1, g2)
  des <- cbind(base = 1, group = c(rep(1, length(g1)), rep(0, length(g2))))
  if (model == "sens") des <- cbind(des, sex_male = cov$sex_male[s], smoker = cov$smoker[s], purity = cov$purity[s])
  des
}
se_inflation <- function(des) sqrt(solve(crossprod(des))[2, 2] / solve(crossprod(des[, 1:2]))[2, 2])

build_ctx <- function(inp, g, cov) {
  ctx <- list()
  for (m in c("main", "sens")) for (j in seq_along(CMP_MAIN)) {
    k  <- if (m == "main") CMP_MAIN[j] else CMP_SENS[j]
    g1 <- which(g[[k]] %in% 1L); g2 <- which(g[[k]] %in% 2L)
    stopifnot(length(intersect(g1, g2)) == 0L, all(inp$st$type[c(g1, g2)] == "T"))
    des <- make_design(cov, g1, g2, m)
    stopifnot(!anyNA(des))
    ctx[[k]] <- list(name = k, base = CMP_MAIN[j], model = m, k = j, g1 = g1, g2 = g2, n1 = length(g1), n2 = length(g2), set_idx = c(g1, g2), des = des, cov = cov,
                     rows_U = which(inp$flags[[paste0(k, "__pass_unadj")]]), rows_A = which(inp$flags[[paste0(k, "__pass_adj")]]))
  }
  ctx
}

# ---- unpaired test with an arbitrary design: limma lmFit + eBayes (defaults), coefficient coef = group; TOST against +-DELTA as in SglyLUAD_04_helpers.R ----
# Rows whose design is not full rank on their observed samples (or with no residual df) are dropped before the fit and returned as NA; the count is attr "n_dropped".
# [assumed] limma object names s2.post, df.total, stdev.unscaled, t, p.value: guarded by rebuilding limma's own t and p in every call.
fit_unpaired <- function(X, des, coef = 2L) {
  stopifnot(is.matrix(X), nrow(des) == ncol(X), coef <= ncol(des), nrow(X) > 0L)
  n <- nrow(X); p <- ncol(des)
  obs <- !is.na(X)
  bad <- (rowSums(obs) - p) <= 0
  for (i in which(!bad)) if (qr(des[obs[i, ], , drop = FALSE])$rank < p) bad[i] <- TRUE
  idx <- which(!bad)
  if (length(idx) == 0L) stop("fit_unpaired: no row can be fitted.")
  fit <- limma::lmFit(X[idx, , drop = FALSE], des)
  eb  <- limma::eBayes(fit)
  stopifnot(all(c("s2.post", "df.total", "t", "p.value") %in% names(eb)), !is.null(fit$stdev.unscaled))
  b  <- unname(fit$coefficients[, coef])
  se <- unname(sqrt(eb$s2.post) * fit$stdev.unscaled[, coef])
  df <- rep_len(unname(eb$df.total), length(idx))
  tt <- unname(eb$t[, coef]); pp <- unname(eb$p.value[, coef])
  stopifnot(all(is.finite(b)), all(is.finite(se)), all(se > 0), all(is.finite(df)), all(is.finite(tt)), all(is.finite(pp)))
  t_re <- b / se; p_re <- 2 * stats::pt(-abs(t_re), df)
  if (max(abs(t_re - tt) / pmax(1, abs(tt))) > 1e-8 || max(abs(p_re - pp)) > 1e-8)
    stop("fit_unpaired guard failed: b / se / df do not reproduce limma's own t and p.value.")
  p_tost <- pmax(stats::pt((b + DELTA) / se, df, lower.tail = FALSE), stats::pt((b - DELTA) / se, df, lower.tail = TRUE))
  out <- data.frame(logFC = rep(NA_real_, n), se = NA_real_, df = NA_real_, p = NA_real_, fdr = NA_real_, p_tost = NA_real_, fdr_tost = NA_real_)
  out$logFC[idx] <- b; out$se[idx] <- se; out$df[idx] <- df; out$p[idx] <- pp; out$fdr[idx] <- p.adjust(pp, "BH")
  out$p_tost[idx] <- p_tost; out$fdr_tost[idx] <- p.adjust(p_tost, "BH")
  attr(out, "n_dropped") <- sum(bad)
  out
}
# raw labels for every row of a fit_unpaired result (rows that could not be fitted are labelled "Not_tested_design")
label_all <- function(res) {
  ok <- !is.na(res$p)
  raw <- rep("Not_tested_design", nrow(res))
  if (any(ok)) raw[ok] <- lab3(res[ok, , drop = FALSE])
  raw
}
real_fit <- function(M, cx, rows) fit_unpaired(M[rows, c(cx$g1, cx$g2), drop = FALSE], cx$des)

# ---- synthetic checks (no real values): the new test reproduces test_S, recovers a planted effect with covariates, drops a rank-deficient row, TOST logic ----
synthetic_checks <- function() {
  set.seed(7L)
  # (a) same answer as test_S (SglyLUAD_03_helpers.R) when the design is intercept + group, with missing values
  n1 <- 15L; n2 <- 25L; n <- 400L
  X <- matrix(rnorm(n * (n1 + n2), 0, 0.5), n)
  X[sample(length(X), round(0.35 * length(X)))] <- NA
  thin <- which(rowSums(!is.na(X[, seq_len(n1)])) < 6 | rowSums(!is.na(X[, n1 + seq_len(n2)])) < 6)
  if (length(thin) > 0L) X[thin, ] <- rnorm(length(thin) * (n1 + n2), 0, 0.5)
  a <- fit_unpaired(X, cbind(base = 1, group = c(rep(1, n1), rep(0, n2))))
  b <- test_S(X, n1, n2)
  d <- max(abs(a$logFC - b$logFC), abs(a$p - b$p), abs(a$fdr - b$fdr))
  cat(sprintf("(a) fit_unpaired against test_S on synthetic data with missing values: largest difference %.2e (must be < 1e-10)\n", d))
  stopifnot(d < 1e-10, attr(a, "n_dropped") == 0L)
  # (b) covariate design: planted group effect 1.0 recovered, null rows never Changed
  m1 <- 20L; m2 <- 40L; s <- m1 + m2
  sex <- rbinom(s, 1, 0.6); smk <- rbinom(s, 1, 0.5); pur <- runif(s, 0.2, 0.9)
  des5 <- cbind(base = 1, group = c(rep(1, m1), rep(0, m2)), sex_male = sex, smoker = smk, purity = pur)
  eff <- c(rep(1.0, 100), rep(0, 100))
  Y <- matrix(rnorm(200 * s, 0, 0.3), 200) + outer(eff, des5[, 2]) + 0.8 * outer(rep(1, 200), sex) + 0.6 * outer(rep(1, 200), pur)
  Y[sample(length(Y), round(0.25 * length(Y)))] <- NA
  thin <- which(rowSums(!is.na(Y[, seq_len(m1)])) < 8 | rowSums(!is.na(Y[, m1 + seq_len(m2)])) < 8)
  if (length(thin) > 0L) Y[thin, ] <- matrix(rnorm(length(thin) * s, 0, 0.3), length(thin)) + outer(eff[thin], des5[, 2]) +
    0.8 * outer(rep(1, length(thin)), sex) + 0.6 * outer(rep(1, length(thin)), pur)
  r <- fit_unpaired(Y, des5)
  lab <- label_all(r)
  cat(sprintf("(b) covariate design: median log2FC of the 100 planted rows (true 1.0) = %.3f; planted rows Changed_up %d of 100; null rows Changed %d of 100\n",
              median(r$logFC[1:100]), sum(lab[1:100] == "Changed_up"), sum(lab[101:200] %in% c("Changed_up", "Changed_down"))))
  stopifnot(median(r$logFC[1:100]) > 0.85, median(r$logFC[1:100]) < 1.15, sum(lab[1:100] == "Changed_up") >= 85,
            sum(lab[101:200] %in% c("Changed_up", "Changed_down")) <= 2, attr(r, "n_dropped") == 0L)
  # (c) a row observed only in smokers cannot estimate the smoking term: it must be dropped and counted
  Y2 <- Y; Y2[1, smk == 0] <- NA
  stopifnot(sum(smk[seq_len(m1)] == 1) >= 3, sum(smk[m1 + seq_len(m2)] == 1) >= 3)
  r2 <- fit_unpaired(Y2, des5)
  cat(sprintf("(c) rank-deficient row (observed only in smokers): dropped %d (must be 1); other rows fitted %d of 199\n", attr(r2, "n_dropped"), sum(!is.na(r2$p[-1]))))
  stopifnot(is.na(r2$p[1]), attr(r2, "n_dropped") == 1L, all(is.finite(r2$p[-1])))
  # (d) TOST logic, intercept + group design: true 0 with small noise -> Equivalent, true 1.0 -> Changed_up
  Z <- rbind(matrix(rnorm(50 * s, 0, 0.1), 50), matrix(rnorm(50 * s, 0, 0.1), 50) + outer(rep(1, 50), des5[, 2]))
  rz <- fit_unpaired(Z, des5[, 1:2]); lz <- label_all(rz)
  cat(sprintf("(d) TOST logic: true-0 rows Equivalent %d of 50; true-1.0 rows Changed_up %d of 50\n", sum(lz[1:50] == "Equivalent"), sum(lz[51:100] == "Changed_up")))
  stopifnot(sum(lz[1:50] == "Equivalent") >= 45, sum(lz[51:100] == "Changed_up") >= 48)
  invisible(TRUE)
}

# ---- real data: moderated se per comparison (only se is kept; no log2FC and no p-value is printed) ----
real_se_table <- function(inp, ctx) {
  caps <- list(); rows <- list()
  for (nm in names(ctx)) {
    cx <- ctx[[nm]]
    caps[[nm]] <- list()
    for (mx in c("adjusted", "unadjusted")) {
      M <- if (mx == "adjusted") inp$A else inp$U
      rw <- if (mx == "adjusted") cx$rows_A else cx$rows_U
      se <- real_fit(M, cx, rw)$se
      cap <- rw[!is.na(se) & se <= SE_CAP]
      caps[[nm]][[mx]] <- cap
      q <- quantile(se, c(0.05, 0.5, 0.95), na.rm = TRUE)
      rows[[length(rows) + 1L]] <- data.frame(comparison = nm, matrix = mx, n_tested = length(rw), se_q05 = q[[1]], se_median = q[[2]], se_q95 = q[[3]],
                                              n_capable = length(cap), pct_capable = 100 * length(cap) / length(rw), stringsAsFactors = FALSE)
    }
  }
  list(caps = caps, table = do.call(rbind, rows))
}

# ---- control F, one repeat: tumour labels shuffled inside the real analysis set (covariates stay with each tumour), D3 filter re-applied,
# disjoint groups of 100 glycoforms get planted shifts 0.16, 0.32, 0.58, 1.0 (half up, half down, added to group-1 samples); the shift-0 group
# (nothing added) is drawn from the capable set. Same structure as control E (one_E in SglyLUAD_04_helpers.R), unpaired test, any design. ----
one_F <- function(M, OBS, cx, cap_rows, seed) {
  set.seed(seed)
  perm <- sample(cx$set_idx)
  g1 <- perm[seq_len(cx$n1)]; g2 <- perm[cx$n1 + seq_len(cx$n2)]
  keep <- which(pass_group(OBS, g1) & pass_group(OBS, g2))
  X    <- M[keep, c(g1, g2), drop = FALSE]
  des  <- make_design(cx$cov, g1, g2, cx$model)
  zero <- which(keep %in% cap_rows)
  if (length(zero) > N_E_GROUP) zero <- zero[sample.int(length(zero), N_E_GROUP)]
  pool <- setdiff(seq_along(keep), zero)
  stopifnot(length(pool) >= length(E_SHIFTS) * N_E_GROUP)
  pick <- pool[sample.int(length(pool), length(E_SHIFTS) * N_E_GROUP)]
  grp  <- split(pick, rep(seq_along(E_SHIFTS), each = N_E_GROUP))
  dirs <- vector("list", length(E_SHIFTS))
  for (k in seq_along(E_SHIFTS)) {
    idx <- grp[[k]]
    dirs[[k]] <- sample(rep(c(1, -1), N_E_GROUP / 2))
    X[idx, seq_len(cx$n1)] <- X[idx, seq_len(cx$n1), drop = FALSE] + dirs[[k]] * E_SHIFTS[k]     # dir recycles down the columns: row i gets dir[i]
  }
  res <- fit_unpaired(X, des)
  lab <- rep(NA_character_, nrow(X)); okr <- !is.na(res$p); lab[okr] <- lab3(res[okr, , drop = FALSE])
  grps <- c(list(zero), unname(grp))
  out  <- c(n_tested = nrow(X), n_zero = length(zero))
  for (k in seq_along(grps)) {
    l <- lab[grps[[k]]]
    out[paste0("eq_",  E_GROUP_NAMES[k])] <- mean(l %in% "Equivalent")
    out[paste0("chg_", E_GROUP_NAMES[k])] <- mean(l %in% c("Changed_up", "Changed_down"))
    out[paste0("inc_", E_GROUP_NAMES[k])] <- mean(l %in% "Inconclusive")
  }
  for (k in match(c(0.58, 1.0), E_SHIFTS)) {
    want <- ifelse(dirs[[k]] > 0, "Changed_up", "Changed_down")
    out[paste0("rec_", E_GROUP_NAMES[k + 1L])] <- mean(!is.na(lab[grp[[k]]]) & lab[grp[[k]]] == want)
  }
  un <- setdiff(seq_along(keep), unlist(grps))
  out["eq_unplanted"]  <- mean(lab[un] %in% "Equivalent")
  out["chg_unplanted"] <- mean(lab[un] %in% c("Changed_up", "Changed_down"))
  called <- lab %in% c("Changed_up", "Changed_down")
  hi <- c(grp[[match(0.58, E_SHIFTS)]], grp[[match(1.0, E_SHIFTS)]])
  out["obs_fdr"] <- if (sum(called) == 0) 0 else sum(called[-hi]) / sum(called)       # Changed calls outside the 0.58 and 1.0 groups count as false
  out
}

judge_F <- function(tab, cx, mx, n_cap_real) {
  jE <- judge_E(tab, median(tab[, "n_zero"]))
  pw <- median(tab[, "rec_s1.00"]) >= P3_MIN_RECOVERY && median(tab[, "obs_fdr"]) <= P3_MAX_FDR
  data.frame(comparison = cx$name, model = cx$model, matrix = mx, n1 = cx$n1, n2 = cx$n2, n_tested_median = median(tab[, "n_tested"]),
             n_capable_real = n_cap_real, n_zero_median = median(tab[, "n_zero"]), rec_s1.00 = median(tab[, "rec_s1.00"]),
             rec_s0.58 = median(tab[, "rec_s0.58"]), obs_fdr = median(tab[, "obs_fdr"]), power_pass = pw, E1 = jE$E1, e1_max = jE$e1_max,
             E2 = jE$E2, e2_median = jE$e2_median, verdict = verdict_text(jE), stringsAsFactors = FALSE)
}

# ---- one control run (all 20 comparisons x 2 matrices), with a cache of finished pieces; run = list(base, run) ----
run_control_F <- function(inp, ctx, caps, run, verbose = TRUE) {
  tag <- f_tag(run)
  dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)
  V <- list(); R <- list(); t0 <- Sys.time()
  for (mx in c("adjusted", "unadjusted")) {
    M <- if (mx == "adjusted") inp$A else inp$U
    OBS <- if (mx == "adjusted") inp$obsA else inp$obsU
    for (nm in names(ctx)) {
      cx <- ctx[[nm]]; cap <- caps[[nm]][[mx]]
      cf <- file.path(CACHE, sprintf("F_%s_%s_%s.rds", tag, mx, nm))
      tab <- NULL
      if (file.exists(cf)) { z <- readRDS(cf); if (identical(z$sig, H5_SIG)) tab <- z$tab }
      from_cache <- !is.null(tab)
      if (is.null(tab)) {
        tab <- do.call(rbind, lapply(seq_len(N_REP), function(r) one_F(M, OBS, cx, cap, f_seed(run$base, r, cx$k))))
        saveRDS(list(sig = H5_SIG, tab = tab), cf)
      }
      V[[length(V) + 1L]] <- judge_F(tab, cx, mx, length(cap))
      R[[length(R) + 1L]] <- data.frame(comparison = nm, model = cx$model, matrix = mx, rep_no = seq_len(N_REP),
                                        seed = f_seed(run$base, seq_len(N_REP), cx$k), tab, check.names = FALSE)
      if (verbose) cat(sprintf("  [%s] %s %s done%s (%.1f min since start of this run)\n", tag, mx, nm, ifelse(from_cache, " (from cache)", ""),
                               as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  Vd <- do.call(rbind, V); Rd <- do.call(rbind, R); rownames(Vd) <- NULL; rownames(Rd) <- NULL
  tb <- file.path(ROOT5, "results/tables")
  vf <- file.path(tb, sprintf("05_F_verdict_%s.tsv", tag)); rf <- file.path(tb, sprintf("05_F_repeats_%s.tsv", tag))
  write.table(Vd, vf, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(Rd, rf, sep = "\t", quote = FALSE, row.names = FALSE)
  list(verdict = Vd, repeats = Rd, files = c(vf, rf))
}

# ---- decisions: what Part B uses. Adjusted matrix, run1 of the main seed decides E1 / E2 and the control-F power verdict; the nine main comparisons
# of P4 keep their P4 power label (the control-F power result is shown beside it). Differences between runs and seeds are flagged "borderline", labels do not change. ----
make_decisions <- function(V1, V2, VA) {
  rows <- list()
  for (nm in c(CMP_MAIN, CMP_SENS)) {
    r1 <- V1[V1$matrix == "adjusted" & V1$comparison == nm, ]; r2 <- V2[V2$matrix == "adjusted" & V2$comparison == nm, ]
    rA <- VA[VA$matrix == "adjusted" & VA$comparison == nm, ]
    stopifnot(nrow(r1) == 1L, nrow(r2) == 1L, nrow(rA) == 1L)
    is_main_p4 <- nm %in% names(P4_PASS)
    used <- if (is_main_p4) P4_PASS[[nm]] else r1$power_pass
    E_alt_same <- identical(as.logical(rA$E1), as.logical(r1$E1)) && identical(as.logical(rA$E2), as.logical(r1$E2))
    rows[[length(rows) + 1L]] <- data.frame(comparison = nm, model = r1$model, n1 = r1$n1, n2 = r1$n2, label_source = ifelse(is_main_p4, "P4", "F"),
                                            power_pass_used = used, F_power_run1 = r1$power_pass, F_power_run2 = r2$power_pass, F_power_alt = rA$power_pass,
                                            rec_s1.00_run1 = r1$rec_s1.00, rec_s1.00_alt = rA$rec_s1.00, E1 = r1$E1, E2 = r1$E2, e2_median = r1$e2_median,
                                            n_zero_median = r1$n_zero_median, verdict_E = r1$verdict,
                                            borderline = (r2$power_pass != r1$power_pass) || (rA$power_pass != r1$power_pass) || (is_main_p4 && r1$power_pass != used) || !E_alt_same,
                                            stringsAsFactors = FALSE)
  }
  D <- do.call(rbind, rows); rownames(D) <- NULL
  D
}

# ---- final label (pre-specification): Equivalent rules of script 04, plus "Inconclusive_test_not_sensitive" when the power rule failed ----
final_label_F <- function(raw, power_pass, E1, E2) {
  out <- final_label(raw, E1, E2)
  if (isFALSE(power_pass)) out[out == "Inconclusive"] <- "Inconclusive_test_not_sensitive"
  out
}

# ---- compact comparison of two result sets on the glycoforms tested in both (X = reference) ----
cross_summary <- function(resX, rawX, rowsX, resY, rawY, rowsY) {
  both <- intersect(rowsX, rowsY)
  ix <- match(both, rowsX); iy <- match(both, rowsY)
  ok <- !is.na(resX$p[ix]) & !is.na(resY$p[iy])
  ix <- ix[ok]; iy <- iy[ok]
  lx <- rawX[ix]; ly <- rawY[iy]
  chg <- c("Changed_up", "Changed_down")
  sp <- if (length(ix) > 2L) suppressWarnings(stats::cor(resX$logFC[ix], resY$logFC[iy], method = "spearman")) else NA_real_
  data.frame(n_both = length(ix), spearman_log2FC = sp, X_changed = sum(lx %in% chg), X_changed_same_direction_in_Y = sum(lx %in% chg & lx == ly),
             X_changed_reversed_in_Y = sum((lx == "Changed_up" & ly == "Changed_down") | (lx == "Changed_down" & ly == "Changed_up")),
             X_changed_Equivalent_in_Y = sum(lx %in% chg & ly == "Equivalent"), Y_changed_not_changed_in_X = sum(ly %in% chg & !(lx %in% chg)),
             stringsAsFactors = FALSE)
}

# ---- real results, all 20 comparisons, written with tag; verbose = FALSE for the repeat that checks byte-identical tables ----
real_pass <- function(inp, ctx, dec, tag, verbose = TRUE) {
  tb <- file.path(ROOT5, "results/tables"); info <- inp$info
  PR <- function(x) if (verbose) print(x)
  files <- character(); summ <- list(); store <- list(); siteA <- list(); siteU <- list()
  fin_levels <- c("Changed_up", "Changed_down", "Equivalent", "Inconclusive", "Inconclusive_test_not_sensitive", "Equivalent_untested", "Equivalent_not_reported", "Not_tested_design")
  for (nm in names(ctx)) {
    cx <- ctx[[nm]]; d <- dec[dec$comparison == nm, ]; stopifnot(nrow(d) == 1L)
    resU <- real_fit(inp$U, cx, cx$rows_U); resA <- real_fit(inp$A, cx, cx$rows_A)
    rawU <- label_all(resU); rawA <- label_all(resA)
    okU <- rawU != "Not_tested_design"; okA <- rawA != "Not_tested_design"
    finU <- rawU; finU[okU] <- final_label_F(rawU[okU], d$power_pass_used, d$E1, d$E2)
    finA <- rawA; finA[okA] <- final_label_F(rawA[okA], d$power_pass_used, d$E1, d$E2)
    store[[nm]] <- list(resU = resU, rawU = rawU, rowsU = cx$rows_U, resA = resA, rawA = rawA, rowsA = cx$rows_A)
    for (mx in c("unadjusted", "adjusted")) {
      fin <- if (mx == "adjusted") finA else finU; raw <- if (mx == "adjusted") rawA else rawU
      cnt <- table(factor(fin, levels = fin_levels))
      summ[[length(summ) + 1L]] <- data.frame(comparison = nm, model = cx$model, matrix = mx, n1 = cx$n1, n2 = cx$n2, tested = length(fin),
                                              as.list(setNames(as.integer(cnt), paste0("n_", names(cnt)))), power_pass_used = d$power_pass_used,
                                              label_source = d$label_source, check.names = FALSE, stringsAsFactors = FALSE)
    }
    allrows <- sort(union(cx$rows_U, cx$rows_A)); mU <- match(allrows, cx$rows_U); mA <- match(allrows, cx$rows_A)
    gt <- data.frame(id = info$id[allrows], site_id = info$site_id[allrows], gene = info$gene[allrows], site = info$site[allrows],
                     glycan = info$glycan[allrows], gclass = info$gclass[allrows], has_protein = info$has_protein[allrows],
                     n_g1_unadj = rowSums(inp$obsU[allrows, cx$g1, drop = FALSE]), n_g2_unadj = rowSums(inp$obsU[allrows, cx$g2, drop = FALSE]),
                     n_g1_adj = rowSums(inp$obsA[allrows, cx$g1, drop = FALSE]), n_g2_adj = rowSums(inp$obsA[allrows, cx$g2, drop = FALSE]),
                     logFC_unadj = resU$logFC[mU], se_unadj = resU$se[mU], p_unadj = resU$p[mU], fdr_unadj = resU$fdr[mU], fdr_tost_unadj = resU$fdr_tost[mU],
                     label_raw_unadj = rawU[mU], label_unadj = finU[mU],
                     logFC_adj = resA$logFC[mA], se_adj = resA$se[mA], p_adj = resA$p[mA], fdr_adj = resA$fdr[mA], fdr_tost_adj = resA$fdr_tost[mA],
                     label_raw_adj = rawA[mA], label_adj = finA[mA],
                     note = ifelse(!info$has_protein[allrows], "protein missing", ifelse(is.na(mA), "not tested adjusted (filter)", "")), stringsAsFactors = FALSE)
    f1 <- file.path(tb, sprintf("05_SG_glyco_%s_%s.tsv", nm, tag)); write.table(gt, f1, sep = "\t", quote = FALSE, row.names = FALSE); files <- c(files, f1)
    if (verbose && cx$model == "main") {
      cat(sprintf("\n--- %s (%d vs %d), adjusted matrix, raw labels by glycan class (F and S counts) ---\n", nm, cx$n1, cx$n2))
      print(table(class = info$gclass[cx$rows_A][okA], label = rawA[okA]))
    }
    if (cx$model == "main" && nm %in% CMP_PRIMARY) {
      sA <- site_table(resA[okA, , drop = FALSE], rawA[okA], cx$rows_A[okA], info); sA$comparison <- nm; siteA[[nm]] <- sA
      sU <- site_table(resU[okU, , drop = FALSE], rawU[okU], cx$rows_U[okU], info); sU$comparison <- nm; siteU[[nm]] <- sU
    }
  }
  S <- do.call(rbind, summ); rownames(S) <- NULL
  f2 <- file.path(tb, sprintf("05_SG_summary_%s.tsv", tag)); write.table(S, f2, sep = "\t", quote = FALSE, row.names = FALSE); files <- c(files, f2)
  if (verbose) { cat("\n--- Final label counts per comparison, model and matrix (power_pass_used and label_source from the decisions file) ---\n"); print(S, row.names = FALSE) }
  fA <- file.path(tb, sprintf("05_SG_site_adj_%s.tsv", tag)); fU <- file.path(tb, sprintf("05_SG_site_unadj_%s.tsv", tag))
  write.table(do.call(rbind, siteA), fA, sep = "\t", quote = FALSE, row.names = FALSE); write.table(do.call(rbind, siteU), fU, sep = "\t", quote = FALSE, row.names = FALSE)
  files <- c(files, fA, fU)
  # main model against sensitivity model, and raw against protein-adjusted (main model)
  ms <- list(); ua <- list(); lo <- list()
  for (j in seq_along(CMP_MAIN)) {
    a <- store[[CMP_MAIN[j]]]; b <- store[[CMP_SENS[j]]]
    ms[[length(ms) + 1L]] <- data.frame(comparison = CMP_MAIN[j], matrix = "adjusted", cross_summary(a$resA, a$rawA, a$rowsA, b$resA, b$rawA, b$rowsA), stringsAsFactors = FALSE)
    ms[[length(ms) + 1L]] <- data.frame(comparison = CMP_MAIN[j], matrix = "unadjusted", cross_summary(a$resU, a$rawU, a$rowsU, b$resU, b$rawU, b$rowsU), stringsAsFactors = FALSE)
    ua[[length(ua) + 1L]] <- data.frame(comparison = CMP_MAIN[j], model = "main", cross_summary(a$resU, a$rawU, a$rowsU, a$resA, a$rawA, a$rowsA), stringsAsFactors = FALSE)
    ua[[length(ua) + 1L]] <- data.frame(comparison = CMP_SENS[j], model = "sens", cross_summary(b$resU, b$rawU, b$rowsU, b$resA, b$rawA, b$rowsA), stringsAsFactors = FALSE)
  }
  for (pair in list(c("C1_vs_rest", "C1_vs_rest_no11LU", "main"), c("C1_vs_rest_cc", "C1_vs_rest_no11LU_cc", "sens"))) {
    a <- store[[pair[1]]]; b <- store[[pair[2]]]
    lo[[length(lo) + 1L]] <- data.frame(model = pair[3], matrix = "adjusted", cross_summary(a$resA, a$rawA, a$rowsA, b$resA, b$rawA, b$rowsA), stringsAsFactors = FALSE)
    lo[[length(lo) + 1L]] <- data.frame(model = pair[3], matrix = "unadjusted", cross_summary(a$resU, a$rawU, a$rowsU, b$resU, b$rawU, b$rowsU), stringsAsFactors = FALSE)
  }
  MS <- do.call(rbind, ms); UA <- do.call(rbind, ua); LO <- do.call(rbind, lo)
  f3 <- file.path(tb, sprintf("05_SG_main_vs_sens_%s.tsv", tag)); f4 <- file.path(tb, sprintf("05_SG_unadj_vs_adj_%s.tsv", tag)); f5 <- file.path(tb, sprintf("05_SG_C1_leaveout_%s.tsv", tag))
  write.table(MS, f3, sep = "\t", quote = FALSE, row.names = FALSE); write.table(UA, f4, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(LO, f5, sep = "\t", quote = FALSE, row.names = FALSE); files <- c(files, f3, f4, f5)
  if (verbose) {
    cat("\n--- Main model (X) against sensitivity model (Y), glycoforms tested in both; raw labels ---\n"); print(format(MS, digits = 3), row.names = FALSE)
    cat("\n--- Raw (X) against protein-adjusted (Y) values, same model; raw labels ---\n"); print(format(UA, digits = 3), row.names = FALSE)
    cat("\n--- C1 vs rest (X) against C1 vs rest without the four 11LU tumours (Y; amendment 2); raw labels ---\n"); print(format(LO, digits = 3), row.names = FALSE)
  }
  files
}
# ---- md5 of the 02_ outputs against the analysis plan (printed; stops on a mismatch) ----
md5_check_02 <- function() {
  md5_expected <- c("02_glyco_unadjusted.rds"   = "30679483098f084655b6547e317d77b8",
                    "02_glyco_adjusted.rds"     = "c02cd5c6e91c64b4708c2cfc4e069e66",
                    "02_filter_flags.rds"       = "d4171e2c11a1214ac7464cbb4fd0152b",
                    "02_site_table.tsv"         = "d695fdd006f2cffb35641c62634f72ac",
                    "02_sample_table.tsv"       = "be5ab6e8e8e215f965e11589024049ad",
                    "02_comparison_groups.tsv"  = "46fbeffe912179e487a1a7cbd5270ac6")
  o <- unname(tools::md5sum(file.path(PROC, names(md5_expected))))
  print(data.frame(file = names(md5_expected), observed = o, expected = unname(md5_expected), match = o == unname(md5_expected)), row.names = FALSE)
  if (!all(o == unname(md5_expected))) stop("At least one md5 differs from the analysis plan. Stopping before any test.")
  invisible(TRUE)
}

# ---- guards on inputs, groups, covariates and filter flags (stops on any failure) ----
guard_inputs <- function(inp, ctx) {
  st <- inp$st; tum <- which(st$type == "T")
  stopifnot(length(tum) == 110L, anyDuplicated(st$participant[tum]) == 0L)
  # independent recount from the sample table (not from the group file)
  stopifnot(sum(st$egfr[tum] %in% 1) == 38L, sum(st$kras[tum] %in% 1) == 33L, sum(st$stk11[tum] %in% 1) == 20L, sum(st$keap1[tum] %in% 1) == 12L,
            identical(as.integer(table(factor(st$cluster[tum], levels = c("C1", "C2", "C3", "C4")))), c(31L, 13L, 30L, 36L)))
  for (j in seq_along(CMP_MAIN)) {
    a <- ctx[[CMP_MAIN[j]]]; b <- ctx[[CMP_SENS[j]]]
    stopifnot(all(c(a$n1, a$n2) == EXP_MAIN[CMP_MAIN[j], ]), all(c(b$n1, b$n2) == EXP_CC[CMP_MAIN[j], ]))
  }
  stopifnot(sum(st$cc[tum]) == 102L, identical(as.logical(st$cc[tum]), unname(complete.cases(cov_table(st)[tum, ]))))
  for (nm in names(ctx)) {
    cx <- ctx[[nm]]
    stopifnot(identical(unname(which(pass_group(inp$obsA, cx$g1) & pass_group(inp$obsA, cx$g2))), cx$rows_A),
              identical(unname(which(pass_group(inp$obsU, cx$g1) & pass_group(inp$obsU, cx$g2))), cx$rows_U))
  }
  invisible(TRUE)
}

# ---- END OF SglyLUAD_05_helpers.R ----
