# SglyLUAD_11_helpers.R  (part of script 11; sourced at the start of every section of SglyLUAD_11_composition.R)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_11_composition.R (fixed 2026-10-27, decisions 1A, 2A, 3A, 4A).
# SglyLUAD_05_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there). Finished scripts are never modified.
# Added after the primary analysis: nothing here changes a B or C label.

ROOT11 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H5_MD5_EXPECT <- "dd3c27d7e3148f343accb6c589898f1c"
if (unname(tools::md5sum(file.path(ROOT11, "scripts/SglyLUAD_05_helpers.R"))) != H5_MD5_EXPECT) stop("SglyLUAD_05_helpers.R md5 differs from the analysis plan (44eaf72e...). Stopping.")
source(file.path(ROOT11, "scripts/SglyLUAD_05_helpers.R"))  # gives load_inputs, pass_group, fit_unpaired, label_all, lab3, final_label_F, judge_E, verdict_text,
                                                   # site_table, cross_summary, build_ctx, cov_table, load_groups, guard_inputs, md5_check_02, se_inflation,
                                                   # CMP_PRIMARY, N_REP, N_E_GROUP, E_SHIFTS, E_GROUP_NAMES, SE_CAP, P3_MIN_RECOVERY, P3_MAX_FDR, FDR_CUT, fmt

TB11 <- file.path(ROOT11, "results/tables")
S1_FILE <- file.path(ROOT11, "data/raw/Gillette2020_TableS1.xlsx")
S1_MD5  <- "1f09ac22b21744499749c768cc5f24e7"
SCORE_COLS <- c(stromal = "ESTIMATE StromalScore", immune = "ESTIMATE ImmuneScore", estimate = "ESTIMATEScore")   # Table S1 headers, read 2026-10-27
SCALE <- 1000                                     # scores enter the models per 1,000 ESTIMATE units (the intercept does not depend on this)
MARK <- list(stromal = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"),   # [assumed] textbook fibroblast / extracellular matrix markers
             immune  = c("PTPRC", "LCP1", "ITGB2", "CORO1A"))           # [assumed] leukocyte markers (PTPRC = CD45)
MARK_MIN_PRESENT <- c(stromal = 3L, immune = 2L)  # control stops if fewer markers are in the protein file
RHO_MIN <- 0.4                                    # score control: Spearman rho >= 0.4 within tumours and within normals, both scores
CMP_SECONDARY <- c("STK11", "KEAP1", "Stage_I_vs_IIIII")
MATS <- c("adjusted", "unadjusted")
CHG  <- c("Changed_up", "Changed_down")
FIN_LEVELS11 <- c("Changed_up", "Changed_down", "Equivalent", "Inconclusive", "Inconclusive_test_not_sensitive", "Equivalent_untested",
                  "Equivalent_not_reported", "Inconclusive_score_not_validated", "Not_tested_design")

# ---- seeds: TvN composition control seed = base + repeat; subgroup control F-comp seed = base + repeat + 1000 x comparison number (1..6) ----
SETS11 <- list(A = list(name = "A", T = 22000000L, F = 22200000L),   # set A run twice (run1, run2)
               B = list(name = "B", T = 22100000L, F = 22300000L))   # set B run once
EARLIER11 <- c(20261021L, 20261022L, seq(20300000L, 21900000L, by = 100000L))
tc_seed <- function(base, r) as.integer(base + r)
fc_seed <- function(base, r, k) as.integer(base + r + 1000L * k)
check_seeds11 <- function() {
  sT <- function(b) tc_seed(b, seq_len(N_REP))
  sF <- function(b) as.vector(outer(seq_len(N_REP), seq_along(CMP_PRIMARY), function(r, k) fc_seed(b, r, k)))
  bases <- c(SETS11$A$T, SETS11$B$T, SETS11$A$F, SETS11$B$F)
  allS <- c(sT(SETS11$A$T), sT(SETS11$B$T), sF(SETS11$A$F), sF(SETS11$B$F))
  if (anyDuplicated(allS) > 0L) stop("Seed overlap inside the new seed sets.")
  if (any(diff(sort(bases)) < 100000L)) stop("New seed bases are less than 100,000 apart.")
  for (b in EARLIER11) if (any(allS >= b & allS < b + 100000L) || min(abs(bases - b)) < 100000L) stop("A new seed falls in the range of an earlier base: ", b)
  if (max(allS) >= 2^31 - 1) stop("A seed is too large for set.seed.")
  invisible(length(allS))
}

# ---- scores from Table S1 (decision 1A); replicate tumours use the original row (amendment 3) ----
load_scores <- function(st) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Package readxl is not installed. In the R console run: install.packages(\"readxl\")")
  s1 <- as.data.frame(readxl::read_excel(S1_FILE, sheet = "Annotions_S1A", guess_max = 5000))
  miss <- setdiff(c("Sample.ID", unname(SCORE_COLS)), names(s1))
  if (length(miss) > 0L) stop("Table S1 columns not found: ", paste(miss, collapse = ", "))
  if (any(grepl("\\.1$", st$s1_sample_id))) stop("A sample uses a '.1' Table S1 row (amendment 3 forbids it).")
  i <- match(st$s1_sample_id, s1$Sample.ID)
  if (anyNA(i)) stop("Some samples have no Table S1 row.")
  if (sum(s1$Sample.ID %in% st$s1_sample_id) != nrow(st)) stop("A Table S1 Sample.ID used here occurs more than once.")
  out <- data.frame(key = st$key, type = st$type, s1_sample_id = st$s1_sample_id,
                    stromal  = suppressWarnings(as.numeric(s1[[SCORE_COLS[["stromal"]]]][i])),
                    immune   = suppressWarnings(as.numeric(s1[[SCORE_COLS[["immune"]]]][i])),
                    estimate = suppressWarnings(as.numeric(s1[[SCORE_COLS[["estimate"]]]][i])), stringsAsFactors = FALSE)
  if (anyNA(out[, c("stromal", "immune", "estimate")])) stop("A score is missing or not numeric for some sample.")
  out
}

# ---- protein marker scores for the score control (decision 2A): mean of the centred protein values of the markers measured in that sample ----
marker_scores <- function(st) {
  pmc <- readRDS(file.path(PROC, "02_protein_centred.rds"))
  stopifnot(is.matrix(pmc), !is.null(rownames(pmc)), identical(colnames(pmc), st$key))
  out <- data.frame(key = st$key); info <- list()
  for (s in names(MARK)) {
    pres <- intersect(MARK[[s]], rownames(pmc))
    if (length(pres) < MARK_MIN_PRESENT[[s]]) stop("Too few ", s, " markers in the protein file: ", paste(pres, collapse = ", "))
    if (any(duplicated(rownames(pmc)[rownames(pmc) %in% pres]))) stop("A marker gene has more than one protein row.")
    X <- pmc[pres, , drop = FALSE]
    need <- ceiling(length(pres) / 2)
    nobs <- colSums(!is.na(X))
    v <- colMeans(X, na.rm = TRUE); v[nobs < need] <- NA_real_
    out[[paste0("mk_", s)]] <- unname(v)
    info[[s]] <- data.frame(score = s, gene = MARK[[s]], in_protein_file = MARK[[s]] %in% pres,
                            measured_T = sapply(MARK[[s]], function(gg) if (gg %in% pres) sum(!is.na(pmc[gg, st$type == "T"])) else NA_integer_),
                            measured_N = sapply(MARK[[s]], function(gg) if (gg %in% pres) sum(!is.na(pmc[gg, st$type == "N"])) else NA_integer_),
                            stringsAsFactors = FALSE, row.names = NULL)
  }
  list(mk = out, info = do.call(rbind, info))
}

score_control <- function(sc, mk) {
  rows <- list()
  for (s in c("stromal", "immune")) for (m in c("stromal", "immune")) for (ty in c("T", "N")) {
    k <- sc$type == ty; x <- sc[[s]][k]; y <- mk[[paste0("mk_", m)]][k]; ok <- !is.na(y)
    ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    rows[[length(rows) + 1L]] <- data.frame(score = s, markers = m, type = ty, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value,
                                            judged = (s == m), stringsAsFactors = FALSE)
  }
  R <- do.call(rbind, rows)
  J <- R[R$judged, ]
  list(table = R, pass = all(J$rho >= RHO_MIN), min_rho_judged = min(J$rho))
}

# ---- tumour vs normal with composition (decision 3A): pair difference = intercept + d_stromal + d_immune; intercept = change at equal scores ----
tvn_inputs <- function(inp, sc) {
  tc <- inp$tc; nc <- inp$nc
  des <- cbind(base = 1, d_stromal = (sc$stromal[tc] - sc$stromal[nc]) / SCALE, d_immune = (sc$immune[tc] - sc$immune[nc]) / SCALE)
  stopifnot(!anyNA(des), nrow(des) == 101L, ncol(inp$DA) == 101L, ncol(inp$DU) == 101L,
            identical(sc$key[tc], inp$st$key[tc]), all(sc$type[tc] == "T"), all(sc$type[nc] == "N"),
            identical(sub("\\.T$", "", sc$key[tc]), sub("\\.N$", "", sc$key[nc])))
  list(des = des, adjusted = list(D = inp$DA, rows = inp$rA), unadjusted = list(D = inp$DU, rows = inp$rU))
}
int_inflation <- function(des) sqrt(solve(crossprod(des))[1, 1] * nrow(des))   # se of the intercept against intercept-only, all pairs complete (design only)

# ---- subgroup comparisons with composition (decision 4A): main model + stromal + immune score of each tumour ----
make_design_comp <- function(scS, scI, g1, g2) {
  s <- c(g1, g2)
  cbind(base = 1, group = c(rep(1, length(g1)), rep(0, length(g2))), stromal = scS[s] / SCALE, immune = scI[s] / SCALE)
}
build_ctx_comp <- function(inp, g, cov, sc) {
  ctx5 <- build_ctx(inp, g, cov)
  out <- list()
  for (j in seq_along(CMP_PRIMARY)) {
    nm <- CMP_PRIMARY[j]; cx <- ctx5[[nm]]
    cx$model <- "comp"; cx$k <- j; cx$scS <- sc$stromal; cx$scI <- sc$immune
    cx$des <- make_design_comp(sc$stromal, sc$immune, cx$g1, cx$g2)
    stopifnot(!anyNA(cx$des), all(sc$type[c(cx$g1, cx$g2)] == "T"))
    out[[nm]] <- cx
  }
  list(main = ctx5, comp = out)
}

# ---- one set-up used by every section: md5, inputs, scores, groups, guards ----
setup11 <- function() {
  md5_check_02()
  s1m <- unname(tools::md5sum(S1_FILE))
  cat("Table S1 md5:", s1m, ifelse(s1m == S1_MD5, "(matches the recorded value)", "(DIFFERS)"), "\n")
  if (s1m != S1_MD5) stop("Table S1 md5 differs from the recorded value. Stopping.")
  inp <- load_inputs(); g <- load_groups(inp$st); cov <- cov_table(inp$st)
  sc <- load_scores(inp$st)
  cc <- build_ctx_comp(inp, g, cov, sc)
  guard_inputs(inp, cc$main)
  list(inp = inp, g = g, sc = sc, ctx5 = cc$main, ctxc = cc$comp, TX = tvn_inputs(inp, sc))
}

# ---- capable sets (moderated se of the tested coefficient <= SE_CAP), only se is used ----
caps_T <- function(TX) {
  out <- list(); tab <- list()
  for (mx in MATS) {
    se <- fit_unpaired(TX[[mx]]$D, TX$des, 1L)$se
    out[[mx]] <- which(!is.na(se) & se <= SE_CAP)
    q <- quantile(se, c(0.05, 0.5, 0.95), na.rm = TRUE)
    tab[[mx]] <- data.frame(test = "TvN_comp", matrix = mx, n_tested = nrow(TX[[mx]]$D), se_q05 = q[[1]], se_median = q[[2]], se_q95 = q[[3]],
                            n_capable = length(out[[mx]]), stringsAsFactors = FALSE)
  }
  list(caps = out, table = do.call(rbind, tab))
}
caps_F <- function(inp, ctxc) {
  out <- list(); tab <- list()
  for (nm in names(ctxc)) {
    cx <- ctxc[[nm]]; out[[nm]] <- list()
    for (mx in MATS) {
      M <- if (mx == "adjusted") inp$A else inp$U; rw <- if (mx == "adjusted") cx$rows_A else cx$rows_U
      se <- real_fit(M, cx, rw)$se
      out[[nm]][[mx]] <- rw[!is.na(se) & se <= SE_CAP]
      q <- quantile(se, c(0.05, 0.5, 0.95), na.rm = TRUE)
      tab[[length(tab) + 1L]] <- data.frame(test = nm, matrix = mx, n_tested = length(rw), se_q05 = q[[1]], se_median = q[[2]], se_q95 = q[[3]],
                                            n_capable = length(out[[nm]][[mx]]), stringsAsFactors = FALSE)
    }
  }
  list(caps = out, table = do.call(rbind, tab))
}

# ---- scoring of one control repeat (same outputs as one_F in SglyLUAD_05_helpers.R) ----
score_groups <- function(lab, zero, grp, dirs, n) {
  grps <- c(list(zero), unname(grp))
  out <- c(n_tested = n, n_zero = length(zero))
  for (k in seq_along(grps)) {
    l <- lab[grps[[k]]]
    out[paste0("eq_",  E_GROUP_NAMES[k])] <- mean(l %in% "Equivalent")
    out[paste0("chg_", E_GROUP_NAMES[k])] <- mean(l %in% CHG)
    out[paste0("inc_", E_GROUP_NAMES[k])] <- mean(l %in% "Inconclusive")
  }
  for (k in match(c(0.58, 1.0), E_SHIFTS)) {
    want <- ifelse(dirs[[k]] > 0, "Changed_up", "Changed_down")
    out[paste0("rec_", E_GROUP_NAMES[k + 1L])] <- mean(lab[grp[[k]]] == want)
  }
  un <- setdiff(seq_len(n), unlist(grps))
  out["eq_unplanted"]  <- mean(lab[un] %in% "Equivalent")
  out["chg_unplanted"] <- mean(lab[un] %in% CHG)
  called <- lab %in% CHG
  hi <- c(grp[[match(0.58, E_SHIFTS)]], grp[[match(1.0, E_SHIFTS)]])
  out["obs_fdr"] <- if (sum(called) == 0) 0 else sum(called[-hi]) / sum(called)
  out
}
plant_groups <- function(nrow_all, zero_pool) {
  zero <- if (length(zero_pool) > N_E_GROUP) zero_pool[sample.int(length(zero_pool), N_E_GROUP)] else zero_pool
  pool <- setdiff(seq_len(nrow_all), zero)
  stopifnot(length(pool) >= length(E_SHIFTS) * N_E_GROUP)
  pick <- pool[sample.int(length(pool), length(E_SHIFTS) * N_E_GROUP)]
  grp  <- split(pick, rep(seq_along(E_SHIFTS), each = N_E_GROUP))
  dirs <- lapply(seq_along(E_SHIFTS), function(k) sample(rep(c(1, -1), N_E_GROUP / 2)))
  list(zero = zero, grp = grp, dirs = dirs)
}

# control T-comp, one repeat: signs of the glycoform pair differences flipped at random (the real score differences stay), then shifts planted on the intercept
one_Tc <- function(D, des, cap, seed) {
  set.seed(seed)
  s <- sample(c(-1, 1), ncol(D), replace = TRUE)
  D <- sweep(D, 2, s, "*")
  pg <- plant_groups(nrow(D), cap)
  for (k in seq_along(E_SHIFTS)) { idx <- pg$grp[[k]]; D[idx, ] <- D[idx, , drop = FALSE] + pg$dirs[[k]] * E_SHIFTS[k] }   # row i gets dirs[i]
  lab <- label_all(fit_unpaired(D, des, 1L))
  score_groups(lab, pg$zero, pg$grp, pg$dirs, nrow(D))
}
# control F-comp, one repeat: tumour labels shuffled inside the real analysis set (scores stay with each tumour), D3 filter re-applied, shifts planted in group 1
one_Fc <- function(M, OBS, cx, cap_rows, seed) {
  set.seed(seed)
  perm <- sample(cx$set_idx)
  g1 <- perm[seq_len(cx$n1)]; g2 <- perm[cx$n1 + seq_len(cx$n2)]
  keep <- which(pass_group(OBS, g1) & pass_group(OBS, g2))
  X <- M[keep, c(g1, g2), drop = FALSE]
  des <- make_design_comp(cx$scS, cx$scI, g1, g2)
  pg <- plant_groups(length(keep), which(keep %in% cap_rows))
  for (k in seq_along(E_SHIFTS)) { idx <- pg$grp[[k]]; X[idx, seq_len(cx$n1)] <- X[idx, seq_len(cx$n1), drop = FALSE] + pg$dirs[[k]] * E_SHIFTS[k] }
  lab <- label_all(fit_unpaired(X, des))
  score_groups(lab, pg$zero, pg$grp, pg$dirs, length(keep))
}
judge11 <- function(tab, test, mx, n_cap_real) {
  jE <- judge_E(tab, median(tab[, "n_zero"]))
  pw <- median(tab[, "rec_s1.00"]) >= P3_MIN_RECOVERY && median(tab[, "obs_fdr"]) <= P3_MAX_FDR
  data.frame(test = test, matrix = mx, n_tested_median = median(tab[, "n_tested"]), n_capable_real = n_cap_real, n_zero_median = median(tab[, "n_zero"]),
             rec_s1.00 = median(tab[, "rec_s1.00"]), rec_s0.58 = median(tab[, "rec_s0.58"]), obs_fdr = median(tab[, "obs_fdr"]), power_pass = pw,
             E1 = jE$E1, e1_max = jE$e1_max, E2 = jE$E2, e2_median = jE$e2_median, verdict = verdict_text(jE), stringsAsFactors = FALSE)
}
run_controls11 <- function(S, cT, cF, set, run) {
  tag <- sprintf("set%s_%s", set$name, run); V <- list(); R <- list(); t0 <- Sys.time()
  for (mx in MATS) {
    tab <- do.call(rbind, lapply(seq_len(N_REP), function(r) one_Tc(S$TX[[mx]]$D, S$TX$des, cT[[mx]], tc_seed(set$T, r))))
    V[[length(V) + 1L]] <- judge11(tab, "TvN_comp", mx, length(cT[[mx]]))
    R[[length(R) + 1L]] <- data.frame(test = "TvN_comp", matrix = mx, rep_no = seq_len(N_REP), seed = tc_seed(set$T, seq_len(N_REP)), tab, check.names = FALSE)
    cat(sprintf("  [%s] %s TvN_comp done (%.1f min)\n", tag, mx, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    M <- if (mx == "adjusted") S$inp$A else S$inp$U; OBS <- if (mx == "adjusted") S$inp$obsA else S$inp$obsU
    for (nm in names(S$ctxc)) {
      cx <- S$ctxc[[nm]]
      tab <- do.call(rbind, lapply(seq_len(N_REP), function(r) one_Fc(M, OBS, cx, cF[[nm]][[mx]], fc_seed(set$F, r, cx$k))))
      V[[length(V) + 1L]] <- judge11(tab, nm, mx, length(cF[[nm]][[mx]]))
      R[[length(R) + 1L]] <- data.frame(test = nm, matrix = mx, rep_no = seq_len(N_REP), seed = fc_seed(set$F, seq_len(N_REP), cx$k), tab, check.names = FALSE)
      cat(sprintf("  [%s] %s %s done (%.1f min)\n", tag, mx, nm, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  Vd <- do.call(rbind, V); Rd <- do.call(rbind, R); rownames(Vd) <- NULL; rownames(Rd) <- NULL
  vf <- file.path(TB11, sprintf("11_C_verdict_%s.tsv", tag)); rf <- file.path(TB11, sprintf("11_C_repeats_%s.tsv", tag))
  write.table(Vd, vf, sep = "\t", quote = FALSE, row.names = FALSE); write.table(Rd, rf, sep = "\t", quote = FALSE, row.names = FALSE)
  list(verdict = Vd, files = c(vf, rf))
}
# decisions: adjusted matrix, set A run1 decides power, E1 and E2 (applied to both matrices); differences in run2 or set B flagged borderline, labels unchanged
decide11 <- function(V1, V2, VB) {
  D <- do.call(rbind, lapply(unique(V1$test), function(t) {
    r1 <- V1[V1$test == t & V1$matrix == "adjusted", ]; r2 <- V2[V2$test == t & V2$matrix == "adjusted", ]; rB <- VB[VB$test == t & VB$matrix == "adjusted", ]
    stopifnot(nrow(r1) == 1L, nrow(r2) == 1L, nrow(rB) == 1L)
    data.frame(test = t, power_pass = r1$power_pass, E1 = r1$E1, E2 = r1$E2, rec_s1.00_A = r1$rec_s1.00, rec_s1.00_B = rB$rec_s1.00, obs_fdr_A = r1$obs_fdr,
               e2_median = r1$e2_median, n_zero_median = r1$n_zero_median, verdict_E = r1$verdict,
               borderline = (r2$power_pass != r1$power_pass) || (rB$power_pass != r1$power_pass) || !identical(rB$E1, r1$E1) || !identical(rB$E2, r1$E2),
               stringsAsFactors = FALSE)
  }))
  rownames(D) <- NULL
  D
}
final11 <- function(raw, d, score_ok) {
  out <- raw; ok <- raw != "Not_tested_design"
  if (any(ok)) out[ok] <- final_label_F(raw[ok], d$power_pass, d$E1, d$E2)
  if (!score_ok) out[ok] <- "Inconclusive_score_not_validated"
  out
}

# ---- synthetic checks (no real values) ----
synthetic11 <- function() {
  set.seed(11L)
  n <- 300L; p <- 60L
  D <- matrix(rnorm(n * p, 0, 0.4), n); D[sample(length(D), round(0.3 * length(D)))] <- NA
  thin <- which(rowSums(!is.na(D)) < 10L); if (length(thin) > 0L) D[thin, ] <- rnorm(length(thin) * p, 0, 0.4)
  a <- fit_unpaired(D, cbind(base = rep(1, p)), 1L); b <- test_TOST(D)
  d <- max(abs(a$logFC - b$logFC), abs(a$p - b$p), abs(a$fdr_tost - b$fdr_tost))
  cat(sprintf("(a) fit_unpaired with an intercept-only design against test_TOST (script 04): largest difference %.2e (must be < 1e-10)\n", d))
  stopifnot(d < 1e-10)
  dS <- rnorm(p, -1, 1); dI <- rnorm(p, -0.5, 1)
  des <- cbind(base = 1, d_stromal = dS, d_immune = dI)
  eff <- c(rep(1, 100), rep(0, 200))
  Y <- outer(eff, rep(1, p)) + 0.5 * outer(rep(1, n), dS) + matrix(rnorm(n * p, 0, 0.3), n)
  r1 <- fit_unpaired(Y, des, 1L); r2 <- fit_unpaired(Y, des, 2L); r3 <- fit_unpaired(Y, des, 3L); l1 <- label_all(r1)
  cat(sprintf("(b) composition design: intercept of planted rows median %.3f (true 1.0); d_stromal slope median %.3f (true 0.5); d_immune slope median %.3f (true 0);",
              median(r1$logFC[1:100]), median(r2$logFC), median(r3$logFC)),
      sprintf("planted rows Changed_up %d of 100; null rows Changed %d of 200\n", sum(l1[1:100] == "Changed_up"), sum(l1[101:300] %in% CHG)))
  stopifnot(abs(median(r1$logFC[1:100]) - 1) < 0.15, abs(median(r2$logFC) - 0.5) < 0.1, abs(median(r3$logFC)) < 0.1,
            sum(l1[1:100] == "Changed_up") >= 85, sum(l1[101:300] %in% CHG) <= 3)
  invisible(TRUE)
}

# ---- real results: score tests ----
wil <- function(x, y, paired) {
  w <- suppressWarnings(stats::wilcox.test(x, y, paired = paired, conf.int = TRUE, exact = FALSE))
  c(estimate = unname(w$estimate), ci_lo = w$conf.int[1], ci_hi = w$conf.int[2], p = w$p.value)
}
scores_tvn <- function(sc, tc, nc) {
  do.call(rbind, lapply(c("stromal", "immune", "estimate"), function(s) {
    x <- sc[[s]][tc]; y <- sc[[s]][nc]; w <- wil(x, y, TRUE)
    data.frame(score = s, n_pairs = length(tc), median_T = median(x), median_N = median(y), median_diff = median(x - y), share_T_lower = mean(x < y),
               pseudomedian_T_minus_N = w[["estimate"]], ci_lo = w[["ci_lo"]], ci_hi = w[["ci_hi"]], p = w[["p"]],
               label = ifelse(w[["p"]] < 0.05, "Differs", "No_difference_found"), stringsAsFactors = FALSE)
  }))
}
scores_groups <- function(sc, g) {
  out <- list()
  for (fam in c("primary", "secondary")) for (s in c("stromal", "immune", "estimate")) {
    cmps <- if (fam == "primary") CMP_PRIMARY else CMP_SECONDARY
    rr <- do.call(rbind, lapply(cmps, function(nm) {
      g1 <- which(g[[nm]] %in% 1L); g2 <- which(g[[nm]] %in% 2L)
      stopifnot(all(sc$type[c(g1, g2)] == "T"))
      w <- wil(sc[[s]][g1], sc[[s]][g2], FALSE)
      data.frame(family = fam, score = s, comparison = nm, n1 = length(g1), n2 = length(g2), median_g1 = median(sc[[s]][g1]), median_g2 = median(sc[[s]][g2]),
                 shift_g1_minus_g2 = w[["estimate"]], ci_lo = w[["ci_lo"]], ci_hi = w[["ci_hi"]], p = w[["p"]], stringsAsFactors = FALSE)
    }))
    rr$fdr <- p.adjust(rr$p, "BH"); rr$label <- ifelse(rr$fdr < 0.05, "Differs", "No_difference_found")
    out[[length(out) + 1L]] <- rr
  }
  do.call(rbind, out)
}
scores_clusters <- function(sc, st) {
  tum <- which(st$type == "T"); cl <- factor(st$cluster[tum], levels = c("C1", "C2", "C3", "C4"))
  stopifnot(!anyNA(cl))
  do.call(rbind, lapply(c("stromal", "immune", "estimate"), function(s) {
    v <- sc[[s]][tum]; kw <- stats::kruskal.test(v, cl); md <- tapply(v, cl, median)
    data.frame(score = s, n = length(v), median_C1 = md[["C1"]], median_C2 = md[["C2"]], median_C3 = md[["C3"]], median_C4 = md[["C4"]],
               kruskal_stat = unname(kw$statistic), p = kw$p.value, label = ifelse(kw$p.value < 0.05, "Differs", "No_difference_found"), stringsAsFactors = FALSE)
  }))
}
scores_corr <- function(sc, st) {
  pur <- suppressWarnings(as.numeric(st$purity))
  r <- list()
  for (ty in c("T", "N")) { k <- sc$type == ty
    r[[length(r) + 1L]] <- data.frame(pair = "stromal_vs_immune", type = ty, n = sum(k), rho = stats::cor(sc$stromal[k], sc$immune[k], method = "spearman")) }
  k <- sc$type == "T" & !is.na(pur)
  for (s in c("stromal", "immune", "estimate"))
    r[[length(r) + 1L]] <- data.frame(pair = paste0(s, "_vs_TSNet_purity"), type = "T", n = sum(k), rho = stats::cor(sc[[s]][k], pur[k], method = "spearman"))
  do.call(rbind, r)
}

# ---- real results: glycoform-level composition models, tables written with tag ----
real11 <- function(S, dec, score_ok, tag, verbose = TRUE) {
  inp <- S$inp; info <- inp$info; files <- character(); summ <- list(); cross <- list(); slopes <- list(); siteA <- list(); siteU <- list()
  wr <- function(x, f) { write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE); f }
  # scores
  sc <- S$sc; mk <- marker_scores(inp$st)$mk
  per <- data.frame(sc, participant = inp$st$participant, cluster = inp$st$cluster, mk[, -1, drop = FALSE], stringsAsFactors = FALSE)
  files <- c(files, wr(per, file.path(TB11, sprintf("11_X_scores_per_sample_%s.tsv", tag))))
  T1 <- scores_tvn(sc, inp$tc, inp$nc); T2 <- scores_groups(sc, S$g); T3 <- scores_clusters(sc, inp$st); T4 <- scores_corr(sc, inp$st)
  dz <- data.frame(term = c("d_stromal", "d_immune"), min = apply(S$TX$des[, 2:3], 2, min), q25 = apply(S$TX$des[, 2:3], 2, quantile, 0.25),
                   median = apply(S$TX$des[, 2:3], 2, median), q75 = apply(S$TX$des[, 2:3], 2, quantile, 0.75), max = apply(S$TX$des[, 2:3], 2, max),
                   share_below_0 = colMeans(S$TX$des[, 2:3] < 0), row.names = NULL)
  files <- c(files, wr(T1, file.path(TB11, sprintf("11_X_scores_TvN_%s.tsv", tag))), wr(T2, file.path(TB11, sprintf("11_X_scores_groups_%s.tsv", tag))),
             wr(T3, file.path(TB11, sprintf("11_X_scores_clusters_%s.tsv", tag))), wr(T4, file.path(TB11, sprintf("11_X_scores_corr_%s.tsv", tag))),
             wr(dz, file.path(TB11, sprintf("11_X_pair_score_differences_%s.tsv", tag))))
  if (verbose) {
    cat("\n--- Scores, tumour vs normal (paired Wilcoxon, 101 pairs; label fixed before reading: Differs if p < 0.05) ---\n"); print(format(T1, digits = 4), row.names = FALSE)
    cat("\n--- Pair score differences (tumour minus normal, per 1,000 ESTIMATE units) = the composition design of the tumour vs normal model ---\n"); print(format(dz, digits = 3), row.names = FALSE)
    cat("\n--- Scores by subgroup (tumours; Wilcoxon; BH within family and score; Differs if FDR < 0.05) ---\n"); print(format(T2, digits = 3), row.names = FALSE)
    cat("\n--- Scores by cluster (Kruskal-Wallis, tumours) ---\n"); print(format(T3, digits = 4), row.names = FALSE)
    cat("\n--- Spearman correlations (descriptive) ---\n"); print(format(T4, digits = 3), row.names = FALSE)
  }
  dT <- dec[dec$test == "TvN_comp", ]; stopifnot(nrow(dT) == 1L)
  f4 <- file.path(TB11, "04_TvN_glycoform_run1.tsv")
  if (unname(tools::md5sum(f4)) != "81ff88308f9f7112725133ef401c2e5a") stop("04_TvN_glycoform_run1.tsv md5 differs from the recorded value. Stopping.")
  t4 <- read.delim(f4, stringsAsFactors = FALSE)
  glyT <- list()
  for (mx in MATS) {
    D <- S$TX[[mx]]$D; rows <- S$TX[[mx]]$rows; suf <- ifelse(mx == "adjusted", "adj", "unadj")
    prim <- fit_unpaired(D, cbind(base = rep(1, ncol(D))), 1L); rawP <- label_all(prim)
    i4 <- match(info$id[rows], t4$id)
    if (anyNA(i4) || !identical(rawP, t4[[paste0("label_raw_", suf)]][i4]) || max(abs(prim$logFC - t4[[paste0("logFC_", suf)]][i4])) > 1e-8)
      stop("Guard failed: the recomputed primary tumour vs normal result (", mx, ") does not equal 04_TvN_glycoform_run1.tsv.")
    cmp <- fit_unpaired(D, S$TX$des, 1L); sS <- fit_unpaired(D, S$TX$des, 2L); sI <- fit_unpaired(D, S$TX$des, 3L)
    rawC <- label_all(cmp); finC <- final11(rawC, dT, score_ok)
    glyT[[mx]] <- data.frame(matrix = mx, id = info$id[rows], site_id = info$site_id[rows], gene = info$gene[rows], site = info$site[rows], glycan = info$glycan[rows],
                             gclass = info$gclass[rows], n_pairs = rowSums(!is.na(D)), logFC_primary = prim$logFC, label_primary = rawP,
                             logFC_comp = cmp$logFC, se_comp = cmp$se, p_comp = cmp$p, fdr_comp = cmp$fdr, fdr_tost_comp = cmp$fdr_tost, label_raw_comp = rawC,
                             label_comp = finC, slope_stromal = sS$logFC, fdr_stromal = sS$fdr, slope_immune = sI$logFC, fdr_immune = sI$fdr, stringsAsFactors = FALSE)
    summ[[length(summ) + 1L]] <- data.frame(test = "TvN_comp", matrix = mx, tested = length(finC),
                                            as.list(setNames(as.integer(table(factor(finC, levels = FIN_LEVELS11))), paste0("n_", FIN_LEVELS11))), check.names = FALSE)
    cross[[length(cross) + 1L]] <- data.frame(test = "TvN", matrix = mx, cross_summary(prim, rawP, rows, cmp, rawC, rows), stringsAsFactors = FALSE)
    slopes[[length(slopes) + 1L]] <- data.frame(matrix = mx, n_fitted = sum(!is.na(sS$p)),
                                                stromal_pos = sum(sS$fdr < FDR_CUT & sS$logFC > 0, na.rm = TRUE), stromal_neg = sum(sS$fdr < FDR_CUT & sS$logFC < 0, na.rm = TRUE),
                                                immune_pos = sum(sI$fdr < FDR_CUT & sI$logFC > 0, na.rm = TRUE), immune_neg = sum(sI$fdr < FDR_CUT & sI$logFC < 0, na.rm = TRUE),
                                                primary_changed = sum(rawP %in% CHG), primary_changed_with_any_slope = sum(rawP %in% CHG & ((sS$fdr < FDR_CUT) | (sI$fdr < FDR_CUT)), na.rm = TRUE))
    ok <- rawC != "Not_tested_design"
    st_ <- site_table(cmp[ok, , drop = FALSE], rawC[ok], rows[ok], info); st_$comparison <- "TvN_comp"
    files <- c(files, wr(st_, file.path(TB11, sprintf("11_TvN_comp_site_%s_%s.tsv", suf, tag))))
  }
  files <- c(files, wr(do.call(rbind, glyT), file.path(TB11, sprintf("11_TvN_comp_glyco_%s.tsv", tag))))
  for (nm in names(S$ctxc)) {
    cx <- S$ctxc[[nm]]; c5 <- S$ctx5[[nm]]; d <- dec[dec$test == nm, ]; stopifnot(nrow(d) == 1L)
    t5 <- read.delim(file.path(TB11, sprintf("05_SG_glyco_%s_run1.tsv", nm)), stringsAsFactors = FALSE)
    glyS <- list()
    for (mx in MATS) {
      M <- if (mx == "adjusted") inp$A else inp$U; rows <- if (mx == "adjusted") cx$rows_A else cx$rows_U; suf <- ifelse(mx == "adjusted", "adj", "unadj")
      mn <- real_fit(M, c5, rows); rawM <- label_all(mn)
      i5 <- match(info$id[rows], t5$id)
      if (anyNA(i5) || !identical(rawM, t5[[paste0("label_raw_", suf)]][i5])) stop("Guard failed: the recomputed main model (", nm, ", ", mx, ") does not equal the script 05 table.")
      cm <- real_fit(M, cx, rows); rawC <- label_all(cm); finC <- final11(rawC, d, score_ok)
      glyS[[mx]] <- data.frame(matrix = mx, id = info$id[rows], site_id = info$site_id[rows], gene = info$gene[rows], site = info$site[rows], glycan = info$glycan[rows],
                               gclass = info$gclass[rows], logFC_main = mn$logFC, label_raw_main = rawM, logFC_comp = cm$logFC, se_comp = cm$se, p_comp = cm$p,
                               fdr_comp = cm$fdr, fdr_tost_comp = cm$fdr_tost, label_raw_comp = rawC, label_comp = finC, stringsAsFactors = FALSE)
      summ[[length(summ) + 1L]] <- data.frame(test = nm, matrix = mx, tested = length(finC),
                                              as.list(setNames(as.integer(table(factor(finC, levels = FIN_LEVELS11))), paste0("n_", FIN_LEVELS11))), check.names = FALSE)
      cross[[length(cross) + 1L]] <- data.frame(test = nm, matrix = mx, cross_summary(mn, rawM, rows, cm, rawC, rows), stringsAsFactors = FALSE)
      ok <- rawC != "Not_tested_design"
      st_ <- site_table(cm[ok, , drop = FALSE], rawC[ok], rows[ok], info); st_$comparison <- nm
      if (mx == "adjusted") siteA[[nm]] <- st_ else siteU[[nm]] <- st_
    }
    files <- c(files, wr(do.call(rbind, glyS), file.path(TB11, sprintf("11_SG_comp_glyco_%s_%s.tsv", nm, tag))))
  }
  files <- c(files, wr(do.call(rbind, siteA), file.path(TB11, sprintf("11_SG_comp_site_adj_%s.tsv", tag))),
             wr(do.call(rbind, siteU), file.path(TB11, sprintf("11_SG_comp_site_unadj_%s.tsv", tag))))
  SU <- do.call(rbind, summ); CR <- do.call(rbind, cross); SL <- do.call(rbind, slopes); rownames(SU) <- NULL; rownames(CR) <- NULL
  files <- c(files, wr(SU, file.path(TB11, sprintf("11_comp_summary_%s.tsv", tag))), wr(CR, file.path(TB11, sprintf("11_comp_vs_primary_%s.tsv", tag))),
             wr(SL, file.path(TB11, sprintf("11_TvN_comp_slopes_%s.tsv", tag))))
  if (verbose) {
    cat("\n--- Final label counts, composition models (labels fixed before reading; control decisions applied) ---\n"); print(SU, row.names = FALSE)
    cat("\n--- Primary result (X: script 04 tumour vs normal, script 05 main model) against the composition model (Y), raw labels ---\n"); print(format(CR, digits = 3), row.names = FALSE)
    cat("\n--- Tumour vs normal: glycoforms whose pair difference tracks the score difference (slope FDR < 0.05; slopes per 1,000 units) ---\n"); print(SL, row.names = FALSE)
  }
  list(files = files, T1 = T1, T2 = T2, T3 = T3, SU = SU, CR = CR)
}
# ---- END OF SglyLUAD_11_helpers.R ----
