# SglyLUAD_12_helpers.R  (part of script 12; sourced by every section of SglyLUAD_12_fair_retest_C.R and by every parallel worker)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_12_fair_retest_C.R (fixed 2026-10-27: decisions 1A, 2A, 3A, 4A).
# SglyLUAD_08_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_07_helpers.R, SglyLUAD_05_helpers.R, SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there).
# Reused unchanged: load_inputs, test_TOST, lab3, site_table, cov_table, load_groups, build_ctx, guard_inputs, real_fit, label_all, md5_check_02 (03 to 05);
# prank, label_ci, boot_weights, colcum, wauc, compare_pair, CMP_PRIMARY, ASSOC_FDR, MIN_ASSOC, MARGIN, MIN_BOOT_OK, N_BOOT, PASS_HIT, MAX_FALSE (07);
# read_sg, bh_gap, count_in, assoc_min, make_assoc, alone_metric, final_label8, content_md5, SG_COLS, N_SET8 (08). Finished scripts are never modified.

ROOT12 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H8_MD5 <- "b2e5c1930316b0f40a5e42a718ffeb85"
if (unname(tools::md5sum(file.path(ROOT12, "scripts/SglyLUAD_08_helpers.R"))) != H8_MD5) stop("SglyLUAD_08_helpers.R md5 differs from the recorded value (56e2f382...). Stopping.")
source(file.path(ROOT12, "scripts/SglyLUAD_08_helpers.R"))
TB12 <- file.path(ROOT12, "results/tables")

# ---- inputs and their md5 (recorded values: analysis plan, the script 8 log, the script 10 log, the script 11 log) ----
MD5_12 <- c("data/processed/07_site_scores.tsv"              = MD5_07_SCORES,
            "data/processed/07_P5_verdict.txt"               = MD5_07_VERDICT,
            "results/tables/05_SG_site_adj_run1.tsv"         = MD5_05_ADJ,
            "results/tables/04_TvN_site_adj_run1.tsv"        = MD5_04_ADJ,
            "data/processed/06_site_structure_features.tsv"  = MD5_06,
            "results/tables/08_C_site_assoc.tsv"             = "f76d5d45424b67e9c23e410757cca669",
            "data/processed/08_C_verdict.txt"                = "2d4d9a306ce01231c09bc2ed06fc93b2",
            "results/tables/11_SG_comp_site_adj_run1.tsv"    = "bc91e0f03129b3c3c600154b834380bd",
            "results/tables/11_TvN_comp_site_adj_run1.tsv"   = "79909f5b708c6a6e400ca37ecac1e5ea",
            "data/processed/02_adjusted_sample_shifts.tsv"   = "cf8e4dfb2bb46e3d7d06108d990e0717")
md5_check12 <- function() {
  o <- unname(tools::md5sum(file.path(ROOT12, names(MD5_12))))
  print(data.frame(file = names(MD5_12), observed = o, expected = unname(MD5_12), match = o == unname(MD5_12)), row.names = FALSE)
  if (!all(o == unname(MD5_12))) stop("At least one input md5 differs from the recorded value. Stopping before any test.")
  invisible(TRUE)
}
T4_COLS <- c("site_id", "gene", "site", "n_tested", "simes_p", "maxabs_logFC", "maxabs_glycoform", "n_changed", "simes_fdr")
read_t4 <- function(f, cols = T4_COLS) {
  x <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  if (!identical(names(x), cols)) stop(sprintf("%s: columns differ from the expected site table columns.", basename(f)))
  if (anyDuplicated(x$site_id)) stop(sprintf("%s: a site appears twice.", basename(f)))
  x
}

# ---- constants (pre-specification points 2 to 12) ----
N_ASSOC12 <- 477L          # primary associated sites [from the script 8 log]; section 1 recomputes it and stops if it differs
N_REP12   <- 200L          # control repeats per arm (point 11)
N_CAL     <- 30L           # fixed draws for the calibration of b and c
TARGET_V  <- 0.70          # median pooled AUROC of V alone in the calibration (nuisance strength)
ARMS12 <- data.frame(j = 1:5, arm = c("N_nuisance_only", "S_strong", "S_weak", "A_strong", "A_weak"),
                     plant = c("none", "S4", "S4", "A_adj", "A_adj"), target = c(NA, 0.65, 0.60, 0.65, 0.60), stringsAsFactors = FALSE)
LRT_P    <- 0.05
N_FOLD   <- 10L            # learned model: 10-fold CV
N_CV_REP <- 10L            # repeated 10 times
N_NULL   <- 200L           # permutation null (random labels with exactly N_ASSOC12 associated)
N_CVCTRL <- 100L           # learned-model control repeats per arm (arms N and S_strong)
CV_P     <- 0.05

# ---- seeds (point 12) ----
CB_A <- 22400000L; CB_B <- 22500000L; RB_A <- 22600000L; RB_B <- 22700000L; CVB <- 22800000L
EARLIER12 <- c(B8_EARLIER, B8_MAIN, B8_ALT, 21400000L, 21500000L, 21600000L, 21700000L, 21800000L, 21900000L, 22000000L, 22100000L, 22200000L, 22300000L)
s_cal  <- function(B, d)    as.integer(B + 90000L + d)
s_rep  <- function(B, j, r) as.integer(B + 1000L * j + r)
s_boot <- function(B, j, r) as.integer(B + 20000L + 1000L * j + r)
s_cvc  <- function(B, j, r) as.integer(B + 40000L + 1000L * j + r)
check_seeds12 <- function() {
  bases <- c(CB_A, CB_B, RB_A, RB_B, CVB)
  offs <- c(s_cal(0L, N_CAL), s_rep(0L, 5L, N_REP12), s_boot(0L, 5L, N_REP12), s_cvc(0L, 2L, N_CVCTRL), 1L,
            20000L + 10000L + N_NULL, 50000L + 4L, 90010L)
  stopifnot(!anyDuplicated(bases), all(bases %% 100000L == 0L), min(abs(outer(bases, EARLIER12, "-"))) >= 100000L,
            min(stats::dist(bases)) >= 100000, max(offs) < 100000L, s_rep(0L, 5L, N_REP12) < 20000L, s_boot(0L, 5L, N_REP12) < 40000L,
            s_cvc(0L, 2L, N_CVCTRL) < 90000L)
  invisible(TRUE)
}

# ---- nuisance features (point 3) ----
# per glycoform: SD of the measured values over the columns cols (at least MIN_N measured); per site: largest and median SD, number of rows
site_var <- function(M, rows, cols, info, ids) {
  X <- M[rows, cols, drop = FALSE]; ob <- !is.na(X); nob <- rowSums(ob)
  X0 <- X; X0[!ob] <- 0
  mu <- rowSums(X0) / pmax(nob, 1)
  R2 <- (X - mu)^2; R2[!ob] <- 0
  sdv <- ifelse(nob >= MIN_N, sqrt(rowSums(R2) / pmax(nob - 1, 1)), NA_real_)
  sid <- info$site_id[rows]
  mx <- tapply(sdv, sid, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE))
  md <- tapply(sdv, sid, function(v) if (all(is.na(v))) NA_real_ else stats::median(v, na.rm = TRUE))
  ng <- tapply(sdv, sid, length)
  m <- match(ids, names(mx))
  list(V = unname(as.numeric(mx[m])), Vm = unname(as.numeric(md[m])), nG = as.integer(unname(ng[m])), n_sd = sum(!is.na(sdv)), n_rows = length(rows))
}
# 3 x 3 strata by thirds of the percentile ranks (point 4)
third <- function(x) findInterval(prank(x), c(1/3, 2/3), left.open = TRUE) + 1L
strat9 <- function(G, V) (third(G) - 1L) * 3L + third(V)

# ---- stratified AUROC (point 4): AUROC over associated / not-associated pairs inside the same stratum, one value per column of W ----
wauc_nd <- function(x, y, W) {
  g <- match(x, sort(unique(x)))
  P <- rowsum(W * y, g, reorder = TRUE); N <- rowsum(W * (!y), g, reorder = TRUE)
  below <- colcum(N) - N
  list(num = colSums(P * (below + 0.5 * N)), den = colSums(P) * colSums(N))
}
sauc <- function(x, y, s, W) {
  num <- 0; den <- 0
  for (k in sort(unique(s))) {
    i <- which(s == k)
    r <- wauc_nd(x[i], y[i], W[i, , drop = FALSE]); num <- num + r$num; den <- den + r$den
  }
  out <- num / den; out[den <= 0] <- NA_real_
  out
}
auc1  <- function(x, y)    wauc(x, y, matrix(1L, length(x), 1L))[1]
sauc1 <- function(x, y, s) sauc(x, y, s, matrix(1L, length(x), 1L))[1]
ci_of <- function(v) { ok <- !is.na(v); if (sum(ok) >= MIN_BOOT_OK) stats::quantile(v[ok], c(0.025, 0.975), names = FALSE) else c(NA_real_, NA_real_) }
compare_strat <- function(x1, x2, y, s, W) {
  na_out <- list(n_assoc = sum(y), e1 = NA_real_, e2 = NA_real_, diff = NA_real_, lo = NA_real_, hi = NA_real_, n_drop = NA_integer_, label = "NA_too_few_associated")
  if (sum(y) < MIN_ASSOC || sum(!y) < 1L) return(na_out)
  a <- sauc(x1, y, s, W); b <- sauc(x2, y, s, W); d <- a - b; db <- d[-1]
  ci <- ci_of(db)
  list(n_assoc = sum(y), e1 = a[1], e2 = b[1], diff = d[1], lo = ci[1], hi = ci[2], n_drop = sum(is.na(db)), label = label_ci(ci[1], ci[2]))
}
alone_strat <- function(x, y, s, W) {
  if (sum(y) < 1L || sum(!y) < 1L) return(list(est = NA_real_, lo = NA_real_, hi = NA_real_, n_drop = NA_integer_))
  a <- sauc(x, y, s, W); ci <- ci_of(a[-1])
  list(est = a[1], lo = ci[1], hi = ci[2], n_drop = sum(is.na(a[-1])))
}

# ---- logistic model and likelihood-ratio tests (point 5) ----
glm_dev <- function(X, y) {
  f <- suppressWarnings(stats::glm.fit(cbind(int = 1, X), as.numeric(y), family = stats::binomial()))
  list(dev = f$deviance, coef = f$coefficients, conv = f$converged)
}
lrt12 <- function(y, X, term) {
  full <- glm_dev(X, y); red <- glm_dev(X[, setdiff(colnames(X), term), drop = FALSE], y)
  stat <- max(red$dev - full$dev, 0)
  list(stat = stat, p = stats::pchisq(stat, 1, lower.tail = FALSE), b = unname(full$coef[term]), conv = isTRUE(full$conv) && isTRUE(red$conv))
}
lab_lrt <- function(l, what) {
  if (is.na(l$p) || is.na(l$b)) return("NA")
  if (what == "S") { if (l$p < LRT_P) return(if (l$b > 0) "Structure_adds" else "Structure_inverse"); return("No_added_value_found") }
  if (l$p < LRT_P) return(if (l$b > 0) "Abundance_holds" else "Abundance_inverse")
  "Abundance_not_found_after_nuisance"
}

# ---- learned structural model (point 8): repeated 10-fold CV of a logistic regression, AUROC of the pooled out-of-fold predictions ----
x_struct <- function(st, nz) cbind(u1 = st$u1, u2 = st$u2, u3 = st$u3, u4 = st$u4, has_dist = as.numeric(as.logical(nz$has_dist)), frag = as.numeric(as.logical(nz$frag)))
cv_auc <- function(X, y, seed, nrep = N_CV_REP) {
  n <- length(y); X1 <- cbind(1, X); out <- numeric(nrep)
  set.seed(seed)
  for (q in seq_len(nrep)) {
    f <- integer(n)
    f[y]  <- sample(rep_len(seq_len(N_FOLD), sum(y)))
    f[!y] <- sample(rep_len(seq_len(N_FOLD), sum(!y)))
    pr <- numeric(n)
    for (k in seq_len(N_FOLD)) {
      tr <- f != k
      fit <- suppressWarnings(stats::glm.fit(X1[tr, , drop = FALSE], as.numeric(y[tr]), family = stats::binomial()))
      b <- fit$coefficients; b[is.na(b)] <- 0
      pr[!tr] <- as.vector(X1[!tr, , drop = FALSE] %*% b)
    }
    out[q] <- auc1(pr, y)
  }
  c(mean = mean(out), min = min(out), max = max(out))
}
cv_null_one <- function(p, model, D) {
  off <- if (model == "str") 0L else 10000L
  X <- if (model == "str") D$Xstr else D$Xstr2
  set.seed(CVB + off + p); y <- seq_len(D$n) %in% sample.int(D$n, D$k)
  unname(cv_auc(X, y, CVB + 20000L + off + p)["mean"])
}
perm_p <- function(obs, null) (1 + sum(null >= obs)) / (1 + length(null))
lab_cv <- function(p) if (is.na(p)) "NA" else if (p < CV_P) "Learned_structure_predicts" else "No_prediction_found"

# ---- control simulation (point 11) ----
zsc <- function(x) stats::qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
sim_y <- function(b, c, nuis, zT, e, k) { L <- b * nuis + c * zT + e; rank(-L, ties.method = "first") <= k }
build_D <- function(st, nz) {
  nuis <- zsc(nz$V) + 0.5 * zsc(nz$G); nuis <- nuis / stats::sd(nuis)
  Xs <- x_struct(st, nz)
  list(n = nrow(st), k = N_ASSOC12, V = nz$V, G = nz$G, S4 = st$S4, A = st$A_adj, nuis = nuis, zS = zsc(st$S4), zA = zsc(st$A_adj),
       s = as.integer(nz$stratum), pG = prank(nz$G), pV = prank(nz$V), pA = prank(st$A_adj), pS = prank(st$S4),
       Xstr = Xs, Xstr2 = cbind(Xs, pF = prank(nz$n_func)))
}
calibrate <- function(f, target, lo = 0, hi = 4, it = 25L) {
  flo <- f(lo); if (flo >= target) return(list(par = lo, achieved = flo, note = "at_lower_bound"))
  fhi <- f(hi); if (fhi < target) return(list(par = hi, achieved = fhi, note = "target_not_reached"))
  for (i in seq_len(it)) { m <- (lo + hi) / 2; if (f(m) < target) lo <- m else hi <- m }
  p <- (lo + hi) / 2
  list(par = p, achieved = f(p), note = "ok")
}
cal_set <- function(B, D) {
  E <- sapply(seq_len(N_CAL), function(d) { set.seed(s_cal(B, d)); stats::rnorm(D$n) })
  fb <- function(b) stats::median(apply(E, 2, function(e) auc1(D$V, sim_y(b, 0, D$nuis, rep(0, D$n), e, D$k))))
  cb <- calibrate(fb, TARGET_V)
  pars <- data.frame(j = ARMS12$j, arm = ARMS12$arm, b = cb$par, b_achieved_auc_V = cb$achieved, b_note = cb$note,
                     c = 0, c_achieved_strat_auc = NA_real_, c_note = "none", stringsAsFactors = FALSE)
  for (j in which(ARMS12$plant != "none")) {
    zT <- if (ARMS12$plant[j] == "S4") D$zS else D$zA
    xT <- if (ARMS12$plant[j] == "S4") D$S4 else D$A
    fc <- function(c) stats::median(apply(E, 2, function(e) sauc1(xT, sim_y(cb$par, c, D$nuis, zT, e, D$k), D$s)))
    cc <- calibrate(fc, ARMS12$target[j])
    pars$c[j] <- cc$par; pars$c_achieved_strat_auc[j] <- cc$achieved; pars$c_note[j] <- cc$note
  }
  pars
}
ctrl_y <- function(j, r, B, D, pars) {
  set.seed(s_rep(B, j, r)); e <- stats::rnorm(D$n)
  zT <- switch(ARMS12$plant[j], none = rep(0, D$n), S4 = D$zS, A_adj = D$zA)
  sim_y(pars$b[j], pars$c[j], D$nuis, zT, e, D$k)
}
one_ctrl <- function(j, r, B, D, pars) {
  y <- ctrl_y(j, r, B, D, pars)
  W <- boot_weights(D$n, s_boot(B, j, r))
  cs <- compare_strat(D$S4, D$A, y, D$s, W)
  cp <- compare_pair(D$S4, D$A, y, as.numeric(y), W, "AUROC")
  X <- cbind(pG = D$pG, pV = D$pV, pA = D$pA, pS = D$pS)
  lS <- lrt12(y, X, "pS"); lA <- lrt12(y, X, "pA")
  data.frame(j = j, arm = ARMS12$arm[j], r = r, base = B, n_assoc = sum(y), auc_V = auc1(D$V, y), auc_G = auc1(D$G, y),
             s_S4 = cs$e1, s_A = cs$e2, s_diff = cs$diff, s_lo = cs$lo, s_hi = cs$hi, s_label = cs$label,
             p_S4 = cp$e1, p_A = cp$e2, p_diff = cp$diff, p_lo = cp$lo, p_hi = cp$hi, p_label = cp$label,
             lrtS_p = lS$p, lrtS_b = lS$b, lrtS_label = lab_lrt(lS, "S"), lrtA_p = lA$p, lrtA_b = lA$b, lrtA_label = lab_lrt(lA, "A"),
             stringsAsFactors = FALSE)
}
cv_ctrl_one <- function(j, r, B, D, pars) { y <- ctrl_y(j, r, B, D, pars); unname(cv_auc(D$Xstr, y, s_cvc(B, j, r))["mean"]) }
judge12 <- function(R) {
  sh <- function(a, col, val) mean(R[[col]][R$arm == a] == val)
  N <- "N_nuisance_only"; S <- "S_strong"; A <- "A_strong"
  rules <- data.frame(key = c("fairS", "fairA", "fairLS", "fairLA", "powS", "powLS", "powA", "powLA"),
                      rule = c("N: Structure_better (stratified) <= 0.05", "N: Abundance_better (stratified) <= 0.05", "N: Structure_adds (LRT) <= 0.05",
                               "N: Abundance_holds (LRT) <= 0.05", "S_strong: Structure_better (stratified) >= 0.80", "S_strong: Structure_adds (LRT) >= 0.80",
                               "A_strong: Abundance_better (stratified) >= 0.80", "A_strong: Abundance_holds (LRT) >= 0.80"),
                      value = c(sh(N, "s_label", "Structure_better"), sh(N, "s_label", "Abundance_better"), sh(N, "lrtS_label", "Structure_adds"), sh(N, "lrtA_label", "Abundance_holds"),
                                sh(S, "s_label", "Structure_better"), sh(S, "lrtS_label", "Structure_adds"), sh(A, "s_label", "Abundance_better"), sh(A, "lrtA_label", "Abundance_holds")),
                      limit = c(rep(MAX_FALSE, 4L), rep(PASS_HIT, 4L)), stringsAsFactors = FALSE)
  rules$pass <- c(rules$value[1:4] <= rules$limit[1:4], rules$value[5:8] >= rules$limit[5:8])
  list(rules = rules, v = setNames(rules$pass, rules$key))
}
summ12 <- function(R) do.call(rbind, lapply(ARMS12$arm, function(a) {
  x <- R[R$arm == a, , drop = FALSE]; md <- function(v) stats::median(v, na.rm = TRUE)
  data.frame(arm = a, n = nrow(x), med_n_assoc = md(x$n_assoc), med_auc_V = md(x$auc_V), med_auc_G = md(x$auc_G),
             med_strat_S4 = md(x$s_S4), med_strat_A = md(x$s_A), med_pool_S4 = md(x$p_S4), med_pool_A = md(x$p_A),
             strat_Structure_better = mean(x$s_label == "Structure_better"), strat_Abundance_better = mean(x$s_label == "Abundance_better"),
             pool_Structure_better = mean(x$p_label == "Structure_better"), pool_Abundance_better = mean(x$p_label == "Abundance_better"),
             lrt_Structure_adds = mean(x$lrtS_label == "Structure_adds"), lrt_Abundance_holds = mean(x$lrtA_label == "Abundance_holds"), stringsAsFactors = FALSE)
}))

# ---- use of the verdicts (point 11) ----
final_fair <- function(raw, v) {
  if (raw == "Structure_better" && !v[["fairS"]]) return("Inconclusive, test not fair")
  if (raw == "Abundance_better" && !v[["fairA"]]) return("Inconclusive, test not fair")
  final_label8(raw, v[["powS"]] && v[["powA"]])
}
final_lrt <- function(raw, what, v) {
  if (what == "S") {
    if (raw == "Structure_adds" && !v[["fairLS"]]) return("Inconclusive, test not fair")
    if (raw == "No_added_value_found" && !v[["powLS"]]) return("Inconclusive, test not sensitive")
    return(raw)
  }
  if (raw == "Abundance_holds" && !v[["fairLA"]]) return("Inconclusive, test not fair")
  if (raw == "Abundance_not_found_after_nuisance" && !v[["powLA"]]) return("Inconclusive, test not sensitive")
  raw
}
final_cv <- function(raw, v) {
  if (raw == "Learned_structure_predicts" && !v[["cvN"]]) return("Inconclusive, test not fair")
  if (raw == "No_prediction_found" && !v[["cvS"]]) return("Inconclusive, test not sensitive")
  raw
}
V12_KEYS <- c("fairS", "fairA", "fairLS", "fairLA", "powS", "powLS", "powA", "powLA", "cvN", "cvS")
read_verdict12 <- function(f) {
  x <- readLines(f, warn = FALSE); x <- x[grepl("\t", x)]
  kv <- strsplit(x, "\t", fixed = TRUE)
  vals <- setNames(vapply(kv, `[`, "", 2L), vapply(kv, `[`, "", 1L))
  if (!all(V12_KEYS %in% names(vals))) stop("12_controls_verdict.txt does not hold every control verdict.")
  v <- as.logical(vals[V12_KEYS]); names(v) <- V12_KEYS
  if (anyNA(v)) stop("12_controls_verdict.txt: a verdict is not TRUE or FALSE.")
  v
}

# ---- inputs of sections 2 and 3 ----
load_site12 <- function() {
  st <- read.delim(file.path(PROC, "07_site_scores.tsv"), stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  nz <- read.delim(file.path(PROC, "12_site_nuisance.tsv"), stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  stopifnot(nrow(st) == N_SET8, identical(st$site_id, nz$site_id), !anyNA(nz$V), !anyNA(nz$G), !anyNA(nz$stratum))
  list(st = st, nz = nz)
}
read_shift <- function(stab) {
  sh <- read.delim(file.path(PROC, "02_adjusted_sample_shifts.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
  if (!identical(names(sh), c("key", "adjusted_sample_shift_removed"))) stop("02_adjusted_sample_shifts.tsv: columns differ.")
  if (anyDuplicated(sh$key) || !setequal(sh$key, stab$key)) stop("02_adjusted_sample_shifts.tsv: keys differ from the sample table.")
  x <- sh$adjusted_sample_shift_removed[match(stab$key, sh$key)]
  stopifnot(!anyNA(x))
  x
}
write_tsv12 <- function(x, f) { write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); unname(tools::md5sum(f)) }

# ---- rows of the real results (points 4 to 10) ----
r_pool <- function(fam, an, r1, r2, x1, x2, a, W, k100) {
  cp <- compare_pair(x1, x2, a$y, a$z, W, a$metric)
  data.frame(family = fam, assoc = an, kind = "pooled", ranking1 = r1, ranking2 = r2, metric = a$metric, n_sites = length(x1), n_assoc = a$n,
             est1 = cp$e1, est2 = cp$e2, diff = cp$diff, lo = cp$lo, hi = cp$hi, n_boot_drop = cp$n_drop, label = cp$label,
             final = final_label8(cp$label, k100 && a$metric == "AUROC"), stringsAsFactors = FALSE)
}
r_strat <- function(fam, an, r1, r2, x1, x2, a, s, W, v) {
  cs <- compare_strat(x1, x2, a$y, s, W)
  data.frame(family = fam, assoc = an, kind = "stratified", ranking1 = r1, ranking2 = r2, metric = "AUROC_stratified", n_sites = length(x1), n_assoc = a$n,
             est1 = cs$e1, est2 = cs$e2, diff = cs$diff, lo = cs$lo, hi = cs$hi, n_boot_drop = cs$n_drop, label = cs$label,
             final = final_fair(cs$label, v), stringsAsFactors = FALSE)
}
r_alone <- function(fam, an, r1, x, a, W, s = NULL) {
  if (is.null(s)) { am <- alone_metric(x, a$y, a$z, W, a$metric); kind <- "pooled"; met <- a$metric }
  else { am <- alone_strat(x, a$y, s, W); kind <- "stratified"; met <- "AUROC_stratified" }
  ref <- if (met == "Spearman") 0 else 0.5
  data.frame(family = fam, assoc = an, kind = kind, ranking1 = r1, ranking2 = "chance", metric = met, n_sites = length(x), n_assoc = a$n,
             est1 = am$est, est2 = ref, diff = am$est - ref, lo = am$lo - ref, hi = am$hi - ref, n_boot_drop = am$n_drop, label = "not_labelled",
             final = "not_labelled", stringsAsFactors = FALSE)
}
run_all12 <- function(X, W, v, k100) {
  st <- X$st; nz <- X$nz; AS <- X$AS; s <- X$s; P <- AS$primary
  R <- list(r_strat("primary_fair", "primary", "S4", "A_adj",   st$S4, st$A_adj,   P, s, W, v),
            r_pool ("reported",     "primary", "S4", "A_adj",   st$S4, st$A_adj,   P, W, k100),
            r_strat("reported",     "primary", "S3", "A_adj",   st$S3, st$A_adj,   P, s, W, v),
            r_strat("reported",     "primary", "S4", "A_unadj", st$S4, st$A_unadj, P, s, W, v))
  al <- list(G = nz$G, G2 = nz$G2, V = nz$V, V_med = nz$V_med, S4 = st$S4, S3 = st$S3, A_adj = st$A_adj, A_unadj = st$A_unadj,
             u1_plddt = st$u1, u2_exposure = st$u2, u3_domain = st$u3, u4_distance = st$u4, n_func_annotated = nz$n_func)
  for (nm in names(al)) R[[length(R) + 1L]] <- r_alone("a_c_alone", "primary", nm, al[[nm]], P, W)
  for (nm in setdiff(names(al), c("G", "G2", "V", "V_med"))) R[[length(R) + 1L]] <- r_alone("a_c_alone", "primary", nm, al[[nm]], P, W, s)
  for (k in CMP_PRIMARY) {
    a <- AS[[paste0("loo_", k)]]; an <- paste0("without_", k)
    R[[length(R) + 1L]] <- r_pool ("d_leave_one_out", an, "S4", "A_adj", st$S4, st$A_adj, a, W, k100)
    R[[length(R) + 1L]] <- r_strat("d_leave_one_out", an, "S4", "A_adj", st$S4, st$A_adj, a, s, W, v)
  }
  a <- AS$composition
  R <- c(R, list(r_pool ("f_composition", "composition", "S4", "A_adj",  st$S4, st$A_adj, a, W, k100),
                 r_pool ("f_composition", "composition", "S4", "A_comp", st$S4, X$A_comp, a, W, k100),
                 r_strat("f_composition", "composition", "S4", "A_adj",  st$S4, st$A_adj, a, s, W, v),
                 r_strat("f_composition", "composition", "S4", "A_comp", st$S4, X$A_comp, a, s, W, v),
                 r_alone("f_composition", "composition", "A_comp", X$A_comp, a, W),
                 r_alone("f_composition", "composition", "S4", st$S4, a, W)))
  a <- AS$uncentred
  R <- c(R, list(r_pool ("item93_uncentred", "uncentred", "S4", "A_unc", st$S4, X$A_unc, a, W, k100),
                 r_strat("item93_uncentred", "uncentred", "S4", "A_unc", st$S4, X$A_unc, a, X$s_unc, W, v),
                 r_pool ("item93_uncentred", "primary",   "S4", "A_unc", st$S4, X$A_unc, P, W, k100),
                 r_pool ("item93_uncentred", "uncentred", "S4", "A_adj", st$S4, st$A_adj, a, W, k100),
                 r_alone("item93_uncentred", "uncentred", "A_unc", X$A_unc, a, W)))
  out <- do.call(rbind, R); out$row <- seq_len(nrow(out))
  out
}
lrt_table <- function(y, nz, st) {
  vv <- list(main = c("G", "V"), V_med = c("G", "V_med"), G2 = c("G2", "V"))
  out <- list()
  for (nm in names(vv)) {
    X <- cbind(pG = prank(nz[[vv[[nm]][1]]]), pV = prank(nz[[vv[[nm]][2]]]), pA = prank(st$A_adj), pS = prank(st$S4))
    tests <- list(S4_given_nuisance_and_A_adj = list(X = X, term = "pS", what = "S"),
                  A_adj_given_nuisance_and_S4 = list(X = X, term = "pA", what = "A"),
                  S4_given_nuisance_only      = list(X = X[, c("pG", "pV", "pS")], term = "pS", what = "S"))
    for (tn in names(tests)) {
      tt <- tests[[tn]]; l <- lrt12(y, tt$X, tt$term)
      out[[length(out) + 1L]] <- data.frame(nuisance = nm, test = tn, what = tt$what, n_sites = length(y), n_assoc = sum(y), lr_stat = l$stat, p = l$p,
                                            b_full_range = l$b, odds_ratio_full_range = exp(l$b), converged = l$conv, label = lab_lrt(l, tt$what), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}
# ---- END OF SglyLUAD_12_helpers.R ----
