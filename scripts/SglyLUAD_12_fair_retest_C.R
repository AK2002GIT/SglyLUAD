# SglyLUAD_12_fair_retest_C.R  SglyLUAD, script 12: fair re-test of C (points 1 to 9, with part 2 of the composition analysis of script 11) and the uncentred-matrix check
# SglyLUAD. Written 2026-10-27.
# One command: source("scripts/SglyLUAD_12_fair_retest_C.R")
# Packages: limma (as in scripts 03 to 05 and 11) and parallel (base R). Functions: SglyLUAD_12_helpers.R (sources SglyLUAD_08_helpers.R and, through it, 07, 05, 04 and 03).
#
# ==== PRE-SPECIFICATION (fixed 2026-10-27: decisions 1A, 2A, 3A, 4A) ====
# Added after the primary analysis (post hoc). Nothing here changes a B or C label: the primary C result stays "Abundance better" (script 08).
# Before approval the inputs were looked at by header and row counts only.
#  1. Question. Is the "Abundance better" result of C (AUROC S4 0.543 against A_adj 0.666) explained by two nuisance features that can raise both the abundance ranking and the
#     association without any structural cause: the number of tested glycoforms at a site and the site's variability between samples? Does structure add anything once
#     they are accounted for? And how do the results look with the composition-adjusted association and on the uncentred matrix?
#  2. Sites and association. The 1,159 sites of 07_site_scores.tsv. Primary association as in script 08: smallest within-comparison site FDR over the six primary comparisons of
#     05_SG_site_adj_run1.tsv, associated = FDR < 0.10 (recomputed and checked against 08_C_site_assoc.tsv; 477 associated, a number already known from script 8 and used to fix
#     the number of associated sites in the controls).
#  3. Nuisance features (decision 2A). G = n_tested of the site in 04_TvN_site_adj_run1.tsv (the glycoforms A_adj picks from; recomputed from the 02 filter flags and checked);
#     G2 = the largest n_tested over the six primary comparisons (reported). V: for each glycoform of the site tested in tumour vs normal (adjusted matrix 02_glyco_adjusted.rds),
#     the SD of its measured values across the 110 tumours (at least 5 measured, MIN_N); V = the largest of these SDs at the site; V_med = the median (reported).
#  4. Primary fair test (decision 1A). Stratified AUROC: the sites are split into 3 x 3 strata by thirds of the percentile rank of G and of V; an associated and a not-associated
#     site are compared only when they share a stratum (AUROC over within-stratum pairs = sum over strata of the Mann-Whitney numerators / sum of the pair counts).
#     Difference S4 minus A_adj, 95% percentile CI from 2,000 paired bootstrap resamples over the 1,159 sites (07 boot_weights; strata fixed), margin 0.05, labels of script 08
#     (Structure_better, Abundance_better, Equivalent, Inconclusive). With fewer than 20 associated sites no stratified label is given (NA_too_few_associated).
#  5. Logistic model. associated ~ pG + pV + pA + pS (percentile ranks of G, V, A_adj, S4; glm.fit, binomial). Likelihood-ratio tests (1 df) of pS and of pA.
#     pS: p < 0.05 and positive = Structure_adds; p < 0.05 and negative = Structure_inverse; otherwise No_added_value_found.
#     pA: Abundance_holds / Abundance_inverse / Abundance_not_found_after_nuisance. b = log-odds over the full rank range (0 to 1). Reported beside: the same with V_med and with G2,
#     and pS given pG and pV only.
#  6. Reported beside the primary, same resamples, not judged: pooled S4 vs A_adj (the 08 metric); stratified S3 vs A_adj and S4 vs A_unadj; each of G, G2,
#     V, V_med, S4, S3, A_adj, A_unadj, u1 (pLDDT), u2 (exposure), u3 (domain), u4 (distance) and n_func_annotated (06 table; NA counted as 0) on its own against chance,
#     pooled and (except G, G2, V and V_med) stratified.
#  7. Leave one comparison out. Association from five of the six comparisons, each comparison left out once; pooled S4 vs A_adj (08 metric: AUROC with >= 20
#     associated sites, otherwise Spearman) and stratified S4 vs A_adj.
#  8. Learned structural model (decision 4A). Logistic regression on u1, u2, u3, u4, has_distance (0/1) and fragment_model (0/1); 10-fold cross-validation (folds balanced
#     by association), repeated 10 times; CV AUROC = AUROC of the pooled out-of-fold predictions, averaged over the 10 repetitions. Nothing is tuned, so the inner loop of a nested
#     design is not needed (the plan said "nested"; this plain repeated CV was chosen). Judged against a permutation null: 200 random label vectors with exactly 477
#     associated sites (no real label used), each through the same CV; p = (1 + number of null values >= observed) / 201; p < 0.05 = Learned_structure_predicts, otherwise
#     No_prediction_found. Reported: the same model plus n_func_annotated (its own null); CV AUROC of pG + pV + pA and of pG + pV + pA plus the six structural features (no label).
#  9. Composition (part 2 of the composition analysis of script 11). Association from 11_SG_comp_site_adj_run1.tsv by the rule of point 2; pooled and stratified S4 vs A_adj and S4 vs A_comp
#     (A_comp = |maxabs_logFC| of 11_TvN_comp_site_adj_run1.tsv). Reported, labelled by the same rules.
# 10. Uncentred matrix (decision 3A). Uncentred adjusted = 02_glyco_adjusted + the per-sample shift of 02_adjusted_sample_shifts.tsv (the script 10 log).
#     Tumour vs normal refitted with test_TOST on complete pairs and the 04 site table -> A_unc; guard: every glycoform's uncentred logFC = centred logFC + the mean of
#     (shift_T - shift_N) over its complete pairs (1e-8). The six primary subgroup comparisons refitted with fit_unpaired (main model, the same rows and designs as script 05)
#     -> site tables -> uncentred association. Guards before (section 1): the same code on the centred matrix reproduces 04_TvN_site_adj_run1.tsv and 05_SG_site_adj_run1.tsv
#     (Simes FDR and maxabs_logFC, 1e-9). Rows: pooled S4 vs A_unc with the uncentred association (the C question uncentred), the same stratified (strata from G and the uncentred V),
#     pooled S4 vs A_unc with the primary association, pooled S4 vs A_adj with the uncentred association.
# 11. Controls (run before any real result; site-level simulation on the real G, V, S4 and A_adj, no limma). Latent L = b x nuis + c x z_T + e, e ~ N(0, 1), nuis = standardised
#     (z_V + 0.5 z_G), z = normal scores of the ranks; the 477 sites with the largest L are associated. b is calibrated (bisection, 30 fixed draws) so that V alone gives a median
#     pooled AUROC of 0.70; c is calibrated so that the planted ranking gives a median stratified AUROC of 0.65 (strong) or 0.60 (weak).
#     Arms: N (c = 0, nuisance only), S_strong and S_weak (plant S4), A_strong and A_weak (plant A_adj); 200 repeats each, 2,000 bootstrap resamples per repeat.
#     Rules (share of the 200 repeats): fairness, arm N: Structure_better <= 0.05 and Abundance_better <= 0.05 (stratified), Structure_adds <= 0.05 and Abundance_holds <= 0.05 (LRT);
#     power, strong arms: S_strong Structure_better >= 0.80 and Structure_adds >= 0.80; A_strong Abundance_better >= 0.80 and Abundance_holds >= 0.80. The weak arms and the pooled
#     08 metric in every arm are reported, not judged. Learned model: arms N and S_strong, 100 repeats each, labelled as in point 8 against the null of point 8:
#     S_strong Learned_structure_predicts >= 0.80 (cvS) and N <= 0.05 (cvN).
#     Use of the verdicts: a real Better call in a direction whose fairness rule failed becomes "Inconclusive, test not fair"; if a power rule failed, a real Equivalent or Inconclusive
#     becomes "Inconclusive, test not sensitive" and a real Better call keeps the flag "(low-sensitivity)" (final_label8). The same for the LRT labels (Structure_adds or
#     Abundance_holds -> not fair; No_added_value_found or Abundance_not_found_after_nuisance -> not sensitive) and for the learned model (Learned_structure_predicts -> not fair;
#     No_prediction_found -> not sensitive). Pooled rows use the script 07 K100 verdict (PASSED) as in script 08 (Spearman rows: K15 FAILED).
# 12. Seeds. Controls: set A base 22400000 (run twice), set B 22500000 (once); calibration draws B + 90000 + d, repeats B + 1000 j + r, bootstrap B + 20000 + 1000 j + r,
#     learned-model control folds B + 40000 + 1000 j + r. Real bootstrap: 22600000 (run twice, seed B + 1) and 22700000 (once). Cross-validation 22800000 (null labels + p and
#     + 10000 + p, null folds + 20000 + p and + 30000 + p, real folds + 50000 + m, synthetic tests + 90001 on). Overlap check against every earlier base. Verdicts from set A run1 and
#     labels from real run1; run2 must be identical in content or no verdict is written; a different label under the second seed is reported as borderline (run1 stands).
#     The learned-model null and controls and the real CV run once (fixed seeds). Next free seed base 22900000.
# Details fixed while writing, before any data: the 3 x 3 strata use findInterval on the percentile rank at 1/3 and 2/3 (left-open); calibration searches b and c in 0 to 4
# (25 bisection steps); the shift sign is re-checked from 02_protein_aligned.rds when that file has the glycoform shape (otherwise the sign is taken from the script 10 log).
# Note 2026-10-27 (before any control or real result was read): the first run stopped at synthetic test 6, a test error (the made-up vector had a tie,
# so its normal scores do not sum to 0); the test vector now has no ties; nothing else changed. In that run 02_protein_aligned.rds was gene-level, so the sign check of point 10
# was skipped; the sign was then confirmed from the code of SglyLUAD_02_preprocess.R line 282 (adj <- sweep(adj, 2, sma0), default minus): uncentred = centred + shift.
# Sections: 1 checks, nuisance features, guards, synthetic tests, timing (log 12_section1_checks.txt); 2 controls and verdict (12_section2_controls.txt); 3 real results (12_section3_results.txt).
# ==== END OF PRE-SPECIFICATION ====

# ======================================================================================
# SECTION 1: checks, nuisance features, reproduction guards, synthetic tests, timing
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
sink(file.path(root, "results/logs/12_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_12_helpers.R"))
  cat("SglyLUAD_12_fair_retest_C.R, section 1: checks, nuisance features, guards, synthetic tests, timing\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat(sprintf("R %s.%s; limma %s; cores %d\n", R.version$major, R.version$minor, as.character(utils::packageVersion("limma")), parallel::detectCores()))
  check_seeds12(); cat("Seed bases 22400000 to 22800000 and the overlap check against every earlier base: passed\n")
  cat("\n--- md5 of the inputs ---\n"); md5_check12(); md5_check_02()
  v7 <- readLines(file.path(PROC, "07_P5_verdict.txt"), warn = FALSE)
  v8 <- readLines(file.path(PROC, "08_C_verdict.txt"), warn = FALSE)
  cat("07 verdict:", v7[1], "|", v7[2], "\n08 verdict:", v8[1], "\n")
  if (!grepl("\tPASSED$", v7[1]) || v8[1] != "C_primary_final\tAbundance_better") stop("07 or 08 verdict differs from the recorded value. Stopping.")

  # ---- analysis set, association, A_adj ----
  st <- read.delim(file.path(PROC, "07_site_scores.tsv"), stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  sa <- read_sg(file.path(TB12, "05_SG_site_adj_run1.tsv"))
  t4 <- read_t4(file.path(TB12, "04_TvN_site_adj_run1.tsv"))
  ids <- st$site_id
  stopifnot(nrow(st) == N_SET8, !anyDuplicated(ids), all(ids %in% t4$site_id))
  if (bh_gap(sa) > 1e-12) stop("05 adjusted site table: simes_fdr is not BH within comparison.")
  if (any(count_in(sa, ids) != st$n_primary_tested_real)) stop("05 adjusted site table does not match n_primary_tested_real.")
  ga <- max(abs(st$A_adj - abs(t4$maxabs_logFC[match(ids, t4$site_id)])))
  cat(sprintf("\nA_adj equals |maxabs_logFC| of 04_TvN_site_adj_run1.tsv: largest gap %.1e\n", ga)); if (ga > 1e-12) stop("A_adj does not match the 04 table.")
  P <- make_assoc(assoc_min(sa, ids))
  a8 <- read.delim(file.path(TB12, "08_C_site_assoc.tsv"), stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  stopifnot(identical(a8$site_id, ids))
  g8 <- max(abs(a8$fdr_primary - P$fdr)); s8 <- sum(as.logical(a8$assoc_primary) != P$y)
  cat(sprintf("Primary association recomputed: largest FDR gap against 08_C_site_assoc.tsv %.1e; flags differing %d; associated %d (the script 8 log: 477)\n", g8, s8, P$n))
  if (g8 > 1e-12 || s8 > 0L || P$n != N_ASSOC12) stop("The primary association does not reproduce script 08.")

  # ---- nuisance features (point 3) ----
  inp <- load_inputs()
  sv <- site_var(inp$A, inp$rA, inp$tum, inp$info, ids)
  G <- as.integer(t4$n_tested[match(ids, t4$site_id)])
  cat(sprintf("\nGlycoforms tested in tumour vs normal (adjusted): %s rows, SD computable for %s (>= %d measured tumours)\n", fmt(sv$n_rows), fmt(sv$n_sd), MIN_N))
  cat(sprintf("G from the 02 filter flags equals n_tested of the 04 table: %s\n", identical(sv$nG, G))); if (!identical(sv$nG, G)) stop("G differs between the 02 flags and the 04 table.")
  if (anyNA(sv$V)) stop(sprintf("%d set sites have no glycoform with >= %d measured tumours.", sum(is.na(sv$V)), MIN_N))
  G2 <- as.integer(tapply(sa$n_tested, sa$site_id, max)[ids])
  f6 <- read.delim(file.path(PROC, "06_site_structure_features.tsv"), stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  nf <- f6$n_func_annotated[match(ids, f6$site_id)]
  cat(sprintf("n_func_annotated: NA for %d set sites (counted as 0)\n", sum(is.na(nf)))); nf[is.na(nf)] <- 0
  nz <- data.frame(site_id = ids, G = G, G2 = G2, V = sv$V, V_med = sv$Vm, stratum = strat9(G, sv$V), n_func = nf,
                   has_dist = !is.na(st$dist_nearest_site), frag = as.logical(st$fragment_model), stringsAsFactors = FALSE)
  stopifnot(!anyNA(nz$frag), !anyNA(nz$G2))
  cat("\nG, G2, V, V_med, n_func (quantiles 0, 25, 50, 75, 100%):\n")
  print(round(sapply(nz[, c("G", "G2", "V", "V_med", "n_func")], stats::quantile, probs = c(0, 0.25, 0.5, 0.75, 1)), 3))
  cat("\nSites per stratum (rows = third of G, columns = third of V):\n"); print(table(G_third = third(G), V_third = third(sv$V)))
  cat(sprintf("Sites with a distance: %d; in fragment models: %d\n", sum(nz$has_dist), sum(nz$frag)))
  cat("\nSpearman between the features and the rankings (descriptive; no association value):\n")
  print(round(stats::cor(cbind(G = nz$G, G2 = nz$G2, V = nz$V, V_med = nz$V_med, S4 = st$S4, S3 = st$S3, A_adj = st$A_adj, A_unadj = st$A_unadj, n_func = nz$n_func),
                         method = "spearman"), 3))

  # ---- shift of amendment 5 and its sign (point 10) ----
  shift <- read_shift(inp$st)
  mT <- stats::median(shift[inp$st$type == "T"]); mN <- stats::median(shift[inp$st$type == "N"])
  cat(sprintf("\nShift file: median tumours %.4f, normals %.4f (the script 10 log: +0.252 and -0.296)\n", mT, mN))
  if (abs(mT - 0.252) > 0.0006 || abs(mN + 0.296) > 0.0006) stop("Shift medians differ from the script 10 log.")
  Pal <- readRDS(file.path(PROC, "02_protein_aligned.rds"))
  if (is.matrix(Pal) && identical(dim(Pal), dim(inp$A)) && identical(colnames(Pal), colnames(inp$A))) {
    md <- rg <- rep(NA_real_, ncol(inp$A))
    for (j in seq_len(ncol(inp$A))) { d <- inp$U[, j] - Pal[, j] - inp$A[, j]; d <- d[!is.na(d)]; if (length(d)) { md[j] <- stats::median(d); rg[j] <- diff(range(d)) } }
    plus <- max(abs(md - shift), na.rm = TRUE); minus <- max(abs(md + shift), na.rm = TRUE); spread <- max(rg, na.rm = TRUE)
    cat(sprintf("Sign check (unadjusted - aligned protein - adjusted, per sample): largest |median - shift| %.1e, |median + shift| %.1e, largest spread within a sample %.1e\n", plus, minus, spread))
    if (plus < 1e-6 && spread < 1e-6) cat("Sign confirmed: uncentred adjusted = adjusted + shift.\n")
    else if (minus < 1e-6 && spread < 1e-6) stop("The shift has the opposite sign (adjusted - shift). Stopping: point 10 must be corrected.")
    else cat("Sign not confirmed by this check (the difference is not one constant per sample); sign taken from the script 10 log [not re-checked].\n")
  } else cat(sprintf("02_protein_aligned.rds is not a matrix of the glycoform shape (class %s); sign taken from the script 10 log [not re-checked].\n", paste(class(Pal), collapse = " ")))
  rm(Pal); invisible(gc())

  # ---- reproduction guards on the centred matrix (point 10) ----
  resA <- test_TOST(inp$DA); s4r <- site_table(resA, lab3(resA), inp$rA, inp$info)
  m <- match(t4$site_id, s4r$site_id)
  r4 <- c(missing = sum(is.na(m)), fdr = max(abs(s4r$simes_fdr[m] - t4$simes_fdr)), lfc = max(abs(s4r$maxabs_logFC[m] - t4$maxabs_logFC)), n = nrow(s4r) - nrow(t4))
  cat(sprintf("\nTumour vs normal refit on the centred matrix against 04_TvN_site_adj_run1.tsv: sites missing %d, extra %d, largest gap Simes FDR %.1e, maxabs_logFC %.1e\n", r4[["missing"]], r4[["n"]], r4[["fdr"]], r4[["lfc"]]))
  if (r4[["missing"]] > 0 || r4[["n"]] != 0 || r4[["fdr"]] > 1e-9 || r4[["lfc"]] > 1e-9) stop("The tumour vs normal refit does not reproduce script 04.")
  ctx <- build_ctx(inp, load_groups(inp$st), cov_table(inp$st)); guard_inputs(inp, ctx)
  for (k in CMP_PRIMARY) {
    cx <- ctx[[k]]; res <- real_fit(inp$A, cx, cx$rows_A); raw <- label_all(res); ok <- raw != "Not_tested_design"
    s5 <- site_table(res[ok, , drop = FALSE], raw[ok], cx$rows_A[ok], inp$info); x5 <- sa[sa$comparison == k, ]; m <- match(x5$site_id, s5$site_id)
    gg <- c(sum(is.na(m)), nrow(s5) - nrow(x5), max(abs(s5$simes_fdr[m] - x5$simes_fdr)), max(abs(s5$maxabs_logFC[m] - x5$maxabs_logFC)))
    cat(sprintf("Subgroup refit %-11s against 05_SG_site_adj_run1.tsv: missing %d, extra %d, largest gap Simes FDR %.1e, maxabs_logFC %.1e\n", k, gg[1], gg[2], gg[3], gg[4]))
    if (gg[1] > 0 || gg[2] != 0 || gg[3] > 1e-9 || gg[4] > 1e-9) stop(sprintf("The %s refit does not reproduce script 05.", k))
  }
  rm(inp, resA, ctx); invisible(gc())

  # ---- composition tables (point 9) ----
  sc <- read_sg(file.path(TB12, "11_SG_comp_site_adj_run1.tsv"))
  if (bh_gap(sc) > 1e-12) stop("11 composition site table: simes_fdr is not BH within comparison.")
  cat(sprintf("\n11_SG_comp_site_adj_run1.tsv: %s rows; set sites whose comparison count differs from n_primary_tested_real: %d; set sites in no comparison: %d\n",
              fmt(nrow(sc)), sum(count_in(sc, ids) != st$n_primary_tested_real), sum(count_in(sc, ids) == 0L)))
  t11 <- read_t4(file.path(TB12, "11_TvN_comp_site_adj_run1.tsv"), c(T4_COLS, "comparison"))
  cat(sprintf("11_TvN_comp_site_adj_run1.tsv: %s rows; set sites without A_comp: %d\n", fmt(nrow(t11)), sum(!ids %in% t11$site_id)))
  if (!all(ids %in% t11$site_id)) stop("Some set sites have no composition-adjusted tumour vs normal value.")

  # ---- synthetic tests (made-up data only) ----
  cat("\n--- Synthetic tests (made-up data) ---\n")
  set.seed(CVB + 90001L)
  n <- 450L; y <- stats::runif(n) < 0.3; x <- stats::rnorm(n); Wt <- boot_weights(n, CVB + 90002L)
  t1 <- max(abs(sauc(x, y, rep(1L, n), Wt) - wauc(x, y, Wt)), na.rm = TRUE)
  cat(sprintf("1. Stratified AUROC with one stratum equals the 07 AUROC over 2,001 columns: largest gap %.1e\n", t1)); stopifnot(t1 < 1e-12)
  s9 <- rep(1:9, each = 50L); yc <- stats::runif(n) < s9 / 10; xc <- s9 + stats::rnorm(n, sd = 0.1)
  pa <- auc1(xc, yc); pst <- sauc1(xc, yc, s9)
  cat(sprintf("2. Association driven by the stratum only, score = stratum + noise: pooled AUROC %.3f, stratified %.3f (must be near 0.5)\n", pa, pst)); stopifnot(pa > 0.7, abs(pst - 0.5) < 0.08)
  xp <- as.numeric(y) + stats::rnorm(n, sd = 0.01)
  t3 <- compare_strat(xp, x, y, s9, Wt)$label; t3b <- compare_strat(xp, x, y > 2, s9, Wt)$label
  cat(sprintf("3. compare_strat, perfect against random ranking: %s; with no associated site: %s\n", t3, t3b)); stopifnot(t3 == "Structure_better", t3b == "NA_too_few_associated")
  x1 <- stats::rnorm(n); yl <- stats::runif(n) < stats::plogis(2 * x1); l1 <- lrt12(yl, cbind(a = x1, b = stats::rnorm(n)), "a"); l2 <- lrt12(!yl, cbind(a = x1, b = stats::rnorm(n)), "a")
  cat(sprintf("4. LRT on a planted term: p %.1e, b %.2f -> %s; reversed labels -> %s / %s\n", l1$p, l1$b, lab_lrt(l1, "S"), lab_lrt(l2, "S"), lab_lrt(l2, "A")))
  stopifnot(l1$p < 1e-6, l1$b > 0, lab_lrt(l1, "S") == "Structure_adds", lab_lrt(l2, "S") == "Structure_inverse", lab_lrt(l2, "A") == "Abundance_inverse")
  cp1 <- cv_auc(cbind(f = as.numeric(y) + stats::rnorm(n, sd = 0.1)), y, CVB + 90003L)["mean"]; cp0 <- cv_auc(cbind(f = stats::rnorm(n)), y, CVB + 90004L)["mean"]
  cat(sprintf("5. Cross-validated AUROC: informative feature %.3f, random feature %.3f\n", cp1, cp0)); stopifnot(cp1 > 0.95, cp0 > 0.35, cp0 < 0.65)
  ks <- sum(sim_y(1, 0.5, stats::rnorm(n), stats::rnorm(n), stats::rnorm(n), 100L)); zz <- zsc(c(3, 1, 2, 4, 5))
  cat(sprintf("6. sim_y gives exactly k associated: %d of 100; normal scores sum %.1e\n", ks, sum(zz))); stopifnot(ks == 100L, abs(sum(zz)) < 1e-12)
  vt <- setNames(rep(TRUE, length(V12_KEYS)), V12_KEYS); vF <- vt; vF["fairA"] <- FALSE; vP <- vt; vP["powS"] <- FALSE
  vL <- vt; vL[c("fairLS", "powLA", "cvN", "cvS")] <- FALSE
  rl <- c(final_fair("Abundance_better", vF), final_fair("Structure_better", vF), final_fair("Inconclusive", vP), final_fair("Abundance_better", vP), final_fair("Equivalent", vt),
          final_lrt("Structure_adds", "S", vL), final_lrt("No_added_value_found", "S", vt), final_lrt("Abundance_not_found_after_nuisance", "A", vL),
          final_cv("Learned_structure_predicts", vL), final_cv("No_prediction_found", vL), final_fair("NA_too_few_associated", vP))
  rl_ok <- identical(rl, c("Inconclusive, test not fair", "Structure_better", "Inconclusive, test not sensitive", "Abundance_better (low-sensitivity)", "Equivalent",
                           "Inconclusive, test not fair", "No_added_value_found", "Inconclusive, test not sensitive",
                           "Inconclusive, test not fair", "Inconclusive, test not sensitive", "NA_too_few_associated"))
  cat("7. Final label rules (point 11) on fixed labels:", rl_ok, "\n"); stopifnot(rl_ok)
  cat("All synthetic tests passed.\n")

  # ---- save the nuisance table, then time the controls ----
  fz <- file.path(PROC, "12_site_nuisance.tsv"); mz <- write_tsv12(nz, fz)
  cat(sprintf("\nSaved %s (%d rows, md5 %s)\n", basename(fz), nrow(nz), mz))
  D <- build_D(st, nz)
  tc <- Sys.time(); pars <- cal_set(CB_A, D); t_cal <- as.numeric(difftime(Sys.time(), tc, units = "secs"))
  cat(sprintf("\nCalibration of set A (simulated labels only; %.1f s):\n", t_cal)); print(pars, row.names = FALSE)
  if (pars$b_note[1] != "ok" || any(pars$c_note[-1] != "ok")) cat("NOTE: a calibration target was not reached inside 0 to 4 (see b_note and c_note); the controls still run and the achieved values are reported.\n")
  tr <- Sys.time(); invisible(one_ctrl(1L, 1L, CB_A, D, pars)); invisible(one_ctrl(2L, 1L, CB_A, D, pars)); t_rep <- as.numeric(difftime(Sys.time(), tr, units = "secs")) / 2
  tv <- Sys.time(); invisible(cv_null_one(1L, "str", D)); t_cv <- as.numeric(difftime(Sys.time(), tv, units = "secs"))
  NW <- max(1L, min(6L, parallel::detectCores() - 1L))
  proj <- (3 * t_cal + 3 * nrow(ARMS12) * N_REP12 * t_rep / NW + (2 * N_NULL + 2 * N_CVCTRL) * t_cv / NW) / 60
  cat(sprintf("Timing: one control repeat %.2f s, one cross-validation %.2f s, %d workers -> section 2 about %.0f minutes (a guess from two repeats; workers add start-up time)\n", t_rep, t_cv, NW, proj))
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: controls (fairness, power, learned model) and their verdict
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
cl <- NULL
sink(file.path(root, "results/logs/12_section2_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  l1 <- readLines(file.path(root, "results/logs/12_section1_checks.txt"), warn = FALSE)
  if (!any(l1 == "# ---- END OF SECTION 1 ----") || any(grepl("^ERROR", l1))) stop("Section 1 did not finish without error. Run section 1 first.")
  source(file.path(root, "scripts/SglyLUAD_12_helpers.R"))
  cat("SglyLUAD_12_fair_retest_C.R, section 2: controls\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  check_seeds12()
  X0 <- load_site12(); D <- build_D(X0$st, X0$nz)
  NW <- max(1L, min(6L, parallel::detectCores() - 1L))
  cl <- parallel::makeCluster(NW)
  invisible(parallel::clusterCall(cl, function(f) { source(f); TRUE }, file.path(root, "scripts/SglyLUAD_12_helpers.R")))
  cat(sprintf("%d parallel workers started\n", NW))
  RUNS <- list(list(base = CB_A, run = "run1", set = "A"), list(base = CB_A, run = "run2", set = "A"), list(base = CB_B, run = "run1", set = "B"))
  grid <- expand.grid(r = seq_len(N_REP12), j = ARMS12$j); gl <- lapply(seq_len(nrow(grid)), function(i) c(j = grid$j[i], r = grid$r[i]))
  RR <- list(); PARS <- list()
  for (ru in RUNS) {
    tag <- sprintf("set%s_%s", ru$set, ru$run); tr <- Sys.time()
    pars <- cal_set(ru$base, D); PARS[[tag]] <- pars
    res <- parallel::parLapply(cl, gl, function(g, B, D, pars) one_ctrl(as.integer(g[["j"]]), as.integer(g[["r"]]), B, D, pars), B = ru$base, D = D, pars = pars)
    R <- do.call(rbind, res); R$run <- tag
    f <- file.path(TB12, sprintf("12_C_controls_%s.tsv", tag)); mf <- write_tsv12(R, f)
    cat(sprintf("%s (base %d): %d repeats in %.1f min, saved %s (md5 %s)\n", tag, ru$base, nrow(R), as.numeric(difftime(Sys.time(), tr, units = "mins")), basename(f), mf))
    RR[[tag]] <- R
  }
  m1 <- content_md5(RR$setA_run1); m2 <- content_md5(RR$setA_run2)
  cat(sprintf("Content md5 without the run column: set A run1 %s, run2 %s -> %s\n", m1, m2, if (m1 == m2) "identical" else "DIFFERENT"))
  if (m1 != m2) stop("Set A run1 and run2 differ in content. No verdict written (point 12).")
  fp <- file.path(TB12, "12_C_calibration.tsv"); invisible(write_tsv12(do.call(rbind, lapply(names(PARS), function(t) cbind(run = t, PARS[[t]]))), fp))
  cat("\n--- Calibration (set A run1; set B beside in 12_C_calibration.tsv) ---\n"); print(PARS$setA_run1, row.names = FALSE)
  cat("\n--- Per arm, set A run1 (medians and shares of the 200 repeats; strat = stratified fair test, pool = the 08 metric, lrt = likelihood-ratio tests) ---\n")
  SA <- summ12(RR$setA_run1); SB <- summ12(RR$setB_run1)
  print(format(SA, digits = 3), row.names = FALSE)
  cat("\nSet B:\n"); print(format(SB, digits = 3), row.names = FALSE)
  invisible(write_tsv12(rbind(cbind(set = "A_run1", SA), cbind(set = "B_run1", SB)), file.path(TB12, "12_C_controls_summary.tsv")))
  JA <- judge12(RR$setA_run1); JB <- judge12(RR$setB_run1)
  rules <- cbind(JA$rules, value_setB = JB$rules$value, pass_setB = JB$rules$pass)
  cat("\n--- Rules (verdict from set A run1; set B beside) ---\n"); print(format(rules, digits = 3), row.names = FALSE)

  # ---- learned model: permutation null (random labels only) and its control ----
  tn <- Sys.time()
  nl <- list()
  for (mdl in c("str", "str_func")) {
    v <- unlist(parallel::parLapply(cl, seq_len(N_NULL), function(p, model, D) cv_null_one(p, model, D), model = if (mdl == "str") "str" else "str2", D = D))
    nl[[mdl]] <- data.frame(model = mdl, p = seq_len(N_NULL), cv_mean = v, stringsAsFactors = FALSE)
  }
  NL <- do.call(rbind, nl); mn <- write_tsv12(NL, file.path(TB12, "12_C_cv_null.tsv"))
  cat(sprintf("\nPermutation null (%d random label vectors with %d associated, %d x %d-fold CV each; %.1f min): structure model 95th percentile %.4f (median %.4f); with n_func 95th percentile %.4f; md5 %s\n",
              N_NULL, N_ASSOC12, N_CV_REP, N_FOLD, as.numeric(difftime(Sys.time(), tn, units = "mins")), stats::quantile(NL$cv_mean[NL$model == "str"], 0.95),
              stats::median(NL$cv_mean[NL$model == "str"]), stats::quantile(NL$cv_mean[NL$model == "str_func"], 0.95), mn))
  null_str <- NL$cv_mean[NL$model == "str"]
  pars <- PARS$setA_run1; cg <- list()
  for (j in c(1L, 2L)) {
    v <- unlist(parallel::parLapply(cl, seq_len(N_CVCTRL), function(r, j, B, D, pars) cv_ctrl_one(j, r, B, D, pars), j = j, B = CB_A, D = D, pars = pars))
    cg[[j]] <- data.frame(j = j, arm = ARMS12$arm[j], r = seq_len(N_CVCTRL), cv_mean = v, p = vapply(v, perm_p, numeric(1), null = null_str), stringsAsFactors = FALSE)
  }
  CG <- do.call(rbind, cg); CG$label <- vapply(CG$p, lab_cv, ""); mc <- write_tsv12(CG, file.path(TB12, "12_C_cv_controls.tsv"))
  cvN_v <- mean(CG$label[CG$j == 1L] == "Learned_structure_predicts"); cvS_v <- mean(CG$label[CG$j == 2L] == "Learned_structure_predicts")
  cat(sprintf("Learned-model control (set A, %d repeats per arm; md5 %s): N Learned_structure_predicts %.3f (<= 0.05: %s); S_strong %.3f (>= 0.80: %s); median CV AUROC N %.3f, S_strong %.3f\n",
              N_CVCTRL, mc, cvN_v, cvN_v <= MAX_FALSE, cvS_v, cvS_v >= PASS_HIT, stats::median(CG$cv_mean[CG$j == 1L]), stats::median(CG$cv_mean[CG$j == 2L])))

  # ---- verdict ----
  v <- c(JA$v, cvN = cvN_v <= MAX_FALSE, cvS = cvS_v >= PASS_HIT)
  bl <- names(JA$v)[JA$v != JB$v]
  vf <- file.path(PROC, "12_controls_verdict.txt")
  writeLines(c(sprintf("%s\t%s", names(v), ifelse(v, "TRUE", "FALSE")),
               sprintf("borderline (set B gives a different verdict): %s", if (length(bl)) paste(bl, collapse = ", ") else "none"),
               sprintf("set A run1 and run2 content identical (md5 %s); calibration b %.4f (V alone %.3f)", m1, PARS$setA_run1$b[1], PARS$setA_run1$b_achieved_auc_V[1]),
               format(Sys.time(), "%Y-%m-%d %H:%M:%S")), vf)
  cat("\n--- Verdict file ---\n"); cat(readLines(vf), sep = "\n")
  cat(sprintf("md5 %s %s\n", basename(vf), unname(tools::md5sum(vf))))
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  if (!is.null(cl)) try(parallel::stopCluster(cl), silent = TRUE)
  sink()
})
# ---- END OF SECTION 2 ----

# ======================================================================================
# SECTION 3: real results (labels fixed above; controls read from the verdict file)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
sink(file.path(root, "results/logs/12_section3_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  l2 <- readLines(file.path(root, "results/logs/12_section2_controls.txt"), warn = FALSE)
  if (!any(l2 == "# ---- END OF SECTION 2 ----") || any(grepl("^ERROR", l2))) stop("Section 2 did not finish without error. Run section 2 first.")
  source(file.path(root, "scripts/SglyLUAD_12_helpers.R"))
  cat("SglyLUAD_12_fair_retest_C.R, section 3: real results\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  v <- read_verdict12(file.path(PROC, "12_controls_verdict.txt"))
  k100 <- grepl("\tPASSED$", readLines(file.path(PROC, "07_P5_verdict.txt"), warn = FALSE)[1])
  cat("Control verdicts used:", paste(sprintf("%s %s", names(v), v), collapse = "; "), sprintf("; 07 K100 %s\n", if (k100) "PASSED" else "FAILED"))
  X0 <- load_site12(); st <- X0$st; nz <- X0$nz; ids <- st$site_id

  # ---- associations (points 2, 7, 9) ----
  sa <- read_sg(file.path(TB12, "05_SG_site_adj_run1.tsv"))
  AS <- list(primary = make_assoc(assoc_min(sa, ids)))
  if (AS$primary$n != N_ASSOC12) stop("The primary association does not give 477 sites.")
  for (k in CMP_PRIMARY) AS[[paste0("loo_", k)]] <- make_assoc(assoc_min(sa[sa$comparison != k, , drop = FALSE], ids))
  sc <- read_sg(file.path(TB12, "11_SG_comp_site_adj_run1.tsv")); AS$composition <- make_assoc(assoc_min(sc, ids))
  t11 <- read_t4(file.path(TB12, "11_TvN_comp_site_adj_run1.tsv"), c(T4_COLS, "comparison")); A_comp <- abs(t11$maxabs_logFC[match(ids, t11$site_id)]); stopifnot(!anyNA(A_comp))

  # ---- uncentred matrix (point 10) ----
  tu <- Sys.time()
  inp <- load_inputs(); shift <- read_shift(inp$st)
  Au <- sweep(inp$A, 2, shift, "+")
  DAu <- Au[inp$rA, inp$tc, drop = FALSE] - Au[inp$rA, inp$nc, drop = FALSE]
  resC <- test_TOST(inp$DA); resU <- test_TOST(DAu)
  ob <- !is.na(inp$DA); dpair <- shift[inp$tc] - shift[inp$nc]
  expect <- as.vector((ob %*% dpair) / rowSums(ob)); gap <- max(abs(resU$logFC - resC$logFC - expect))
  cat(sprintf("\nUncentred tumour vs normal: %s glycoforms; guard uncentred logFC = centred logFC + mean pair shift difference: largest gap %.1e\n", fmt(nrow(DAu)), gap))
  if (gap > 1e-8) stop("Uncentred logFC guard failed.")
  cat(sprintf("Mean pair shift difference over the glycoforms: median %.3f (range %.3f to %.3f); logFC centred median %.3f, uncentred median %.3f\n",
              stats::median(expect), min(expect), max(expect), stats::median(resC$logFC), stats::median(resU$logFC)))
  stU <- site_table(resU, lab3(resU), inp$rA, inp$info); A_unc <- abs(stU$maxabs_logFC[match(ids, stU$site_id)]); stopifnot(!anyNA(A_unc))
  ctx <- build_ctx(inp, load_groups(inp$st), cov_table(inp$st)); guard_inputs(inp, ctx)
  sl <- list()
  for (k in CMP_PRIMARY) {
    cx <- ctx[[k]]; res <- real_fit(Au, cx, cx$rows_A); raw <- label_all(res); ok <- raw != "Not_tested_design"
    s5 <- site_table(res[ok, , drop = FALSE], raw[ok], cx$rows_A[ok], inp$info); s5$comparison <- k; sl[[k]] <- s5
  }
  SU <- do.call(rbind, sl); rownames(SU) <- NULL
  AS$uncentred <- make_assoc(assoc_min(SU, ids))
  svU <- site_var(Au, inp$rA, inp$tum, inp$info, ids); s_unc <- strat9(nz$G, svU$V)
  m_tu <- write_tsv12(stU, file.path(TB12, "12_TvN_site_uncentred_adj_run1.tsv")); m_su <- write_tsv12(SU, file.path(TB12, "12_SG_site_uncentred_adj_run1.tsv"))
  cat(sprintf("Uncentred site tables saved (tumour vs normal %s rows, md5 %s; subgroups %s rows, md5 %s); %.1f min\n", fmt(nrow(stU)), m_tu, fmt(nrow(SU)), m_su,
              as.numeric(difftime(Sys.time(), tu, units = "mins"))))
  rm(inp, Au, DAu, ctx); invisible(gc())

  cat("\n--- Associated sites (FDR < 0.10) among the 1,159, overlap with the primary 477, metric chosen ---\n")
  for (nm in names(AS)) cat(sprintf("%-15s %4d associated, %4d also primary -> %s\n", nm, AS[[nm]]$n, sum(AS[[nm]]$y & AS$primary$y), AS[[nm]]$metric))
  for (nm in c("composition", "uncentred")) { cat(sprintf("Comparison giving the smallest FDR, %s, associated sites only:\n", nm)); print(table(factor(AS[[nm]]$cmp[AS[[nm]]$y], levels = CMP_PRIMARY))) }
  cat("\nPrimary association by stratum (rows = third of G, columns = third of V): sites / associated\n")
  print(table(G_third = third(nz$G), V_third = third(nz$V))); print(table(G_third = third(nz$G)[AS$primary$y], V_third = third(nz$V)[AS$primary$y]))
  cat(sprintf("Spearman A_unc vs A_adj %.3f; A_comp vs A_adj %.3f\n", stats::cor(A_unc, st$A_adj, method = "spearman"), stats::cor(A_comp, st$A_adj, method = "spearman")))

  # ---- the three bootstrap runs (points 4, 6, 7, 9, 10) ----
  X <- list(st = st, nz = nz, AS = AS, s = as.integer(nz$stratum), A_comp = A_comp, A_unc = A_unc, s_unc = s_unc)
  RUNS3 <- list(list(base = RB_A, run = "run1"), list(base = RB_A, run = "run2"), list(base = RB_B, run = "run1"))
  RR <- list()
  for (ru in RUNS3) {
    tag <- sprintf("seed%d_%s", ru$base, ru$run)
    R <- run_all12(X, boot_weights(nrow(st), ru$base + 1L), v, k100); R$run <- tag
    f <- file.path(TB12, sprintf("12_R_results_%s.tsv", tag)); cat(sprintf("%s: %d rows saved to %s (md5 %s)\n", tag, nrow(R), basename(f), write_tsv12(R, f)))
    RR[[tag]] <- R
  }
  m1 <- content_md5(RR[[1]]); m2 <- content_md5(RR[[2]])
  cat(sprintf("Content md5 without the run column: run1 %s, run2 %s -> %s\n", m1, m2, if (m1 == m2) "identical" else "DIFFERENT"))
  if (m1 != m2) stop("run1 and run2 of seed 22600000 differ in content. No verdict written (point 12).")
  R1 <- RR[[1]]; R3 <- RR[[3]]
  R1$label_seed_alt <- R3$label; R1$lo_seed_alt <- R3$lo; R1$hi_seed_alt <- R3$hi; R1$borderline <- R1$label != R3$label
  chk <- R1[R1$family == "reported" & R1$kind == "pooled" & R1$ranking2 == "A_adj" & R1$assoc == "primary", ]
  cat(sprintf("Check: pooled S4 %.4f and A_adj %.4f equal script 08 (0.543, 0.666): %s\n", chk$est1, chk$est2, abs(chk$est1 - 0.543) < 6e-4 && abs(chk$est2 - 0.666) < 6e-4))
  if (!(abs(chk$est1 - 0.543) < 6e-4 && abs(chk$est2 - 0.666) < 6e-4)) stop("The pooled AUROCs do not reproduce script 08.")
  cat("\n--- Results, seed 22600000 run1 (seed 22700000 beside). est1/est2 = AUROC (pooled), stratified AUROC, or Spearman; diff = est1 - est2 with 95% CI;\n")
  cat("    'chance' rows: difference from 0.5 (or 0); label = raw label; final = after the control verdicts (point 11) ---\n")
  show <- R1[, c("row", "family", "assoc", "kind", "ranking1", "ranking2", "metric", "n_assoc", "est1", "est2", "diff", "lo", "hi", "label", "final", "label_seed_alt", "borderline")]
  num <- c("est1", "est2", "diff", "lo", "hi"); show[num] <- lapply(show[num], function(z) round(z, 3))
  print(show, row.names = FALSE)

  # ---- logistic model (point 5) ----
  LT <- lrt_table(AS$primary$y, nz, st)
  LT$final <- vapply(seq_len(nrow(LT)), function(i) final_lrt(LT$label[i], LT$what[i], v), "")
  ml <- write_tsv12(LT, file.path(TB12, "12_R_lrt.tsv"))
  df <- data.frame(y = AS$primary$y, pG = prank(nz$G), pV = prank(nz$V), pA = prank(st$A_adj), pS = prank(st$S4))
  cat("\n--- Logistic model associated ~ pG + pV + pA + pS (percentile ranks; Wald table for reading only) ---\n")
  print(round(stats::coef(summary(stats::glm(y ~ pG + pV + pA + pS, family = stats::binomial(), data = df))), 4))
  cat("\nLikelihood-ratio tests (b and odds ratio over the full rank range; main = judged rows; md5", ml, "):\n")
  sl3 <- LT; sl3[c("lr_stat", "b_full_range", "odds_ratio_full_range")] <- lapply(sl3[c("lr_stat", "b_full_range", "odds_ratio_full_range")], function(z) round(z, 3)); sl3$p <- signif(sl3$p, 3)
  print(sl3, row.names = FALSE)

  # ---- learned structural model (point 8) ----
  D <- build_D(st, nz); y <- AS$primary$y
  NL <- read.delim(file.path(TB12, "12_C_cv_null.tsv"), stringsAsFactors = FALSE)
  Xn <- cbind(pG = D$pG, pV = D$pV, pA = D$pA)
  mods <- list(structure = D$Xstr, structure_plus_nfunc = D$Xstr2, nuisance_abundance = Xn, nuisance_abundance_structure = cbind(Xn, D$Xstr))
  CV <- do.call(rbind, lapply(seq_along(mods), function(m) { a <- cv_auc(mods[[m]], y, CVB + 50000L + m)
    data.frame(model = names(mods)[m], n_features = ncol(mods[[m]]), cv_auc_mean = a[["mean"]], cv_auc_min = a[["min"]], cv_auc_max = a[["max"]], stringsAsFactors = FALSE) }))
  CV$null_q95 <- c(stats::quantile(NL$cv_mean[NL$model == "str"], 0.95), stats::quantile(NL$cv_mean[NL$model == "str_func"], 0.95), NA, NA)
  CV$perm_p <- c(perm_p(CV$cv_auc_mean[1], NL$cv_mean[NL$model == "str"]), perm_p(CV$cv_auc_mean[2], NL$cv_mean[NL$model == "str_func"]), NA, NA)
  CV$label <- c(lab_cv(CV$perm_p[1]), lab_cv(CV$perm_p[2]), "not_labelled", "not_labelled")
  CV$final <- c(final_cv(CV$label[1], v), final_cv(CV$label[2], v), "not_labelled", "not_labelled")
  mcv <- write_tsv12(CV, file.path(TB12, "12_R_cv.tsv"))
  cat(sprintf("\n--- Learned models, %d x %d-fold CV (structure = judged; md5 %s) ---\n", N_CV_REP, N_FOLD, mcv)); print(format(CV, digits = 3), row.names = FALSE)
  cat(sprintf("Gain from adding the six structural features to pG + pV + pA: %.4f (CV AUROC, no label)\n", CV$cv_auc_mean[4] - CV$cv_auc_mean[3]))

  # ---- per-site table ----
  gene <- sa$gene[match(ids, sa$site_id)]
  out <- data.frame(site_id = ids, gene = gene, G = nz$G, G2 = nz$G2, V = nz$V, V_med = nz$V_med, V_unc = svU$V, stratum = nz$stratum, stratum_unc = s_unc,
                    S4 = st$S4, S3 = st$S3, A_adj = st$A_adj, A_comp = A_comp, A_unc = A_unc, fdr_primary = AS$primary$fdr, assoc_primary = AS$primary$y,
                    fdr_composition = AS$composition$fdr, cmp_composition = AS$composition$cmp, assoc_composition = AS$composition$y,
                    fdr_uncentred = AS$uncentred$fdr, cmp_uncentred = AS$uncentred$cmp, assoc_uncentred = AS$uncentred$y, stringsAsFactors = FALSE)
  ms <- write_tsv12(out, file.path(TB12, "12_R_site_table.tsv"))

  # ---- verdict ----
  pr <- R1[R1$family == "primary_fair", ]; stopifnot(nrow(pr) == 1L)
  lm1 <- LT[LT$nuisance == "main" & LT$test == "S4_given_nuisance_and_A_adj", ]; lm2 <- LT[LT$nuisance == "main" & LT$test == "A_adj_given_nuisance_and_S4", ]
  cat(sprintf("\n=== FAIR RE-TEST OF C, PRIMARY (stratified AUROC, S4 against A_adj, primary association, %d associated) ===\n", pr$n_assoc))
  cat(sprintf("stratified AUROC S4 %.3f, A_adj %.3f; difference %.3f (95%% CI %.3f to %.3f); raw label %s -> FINAL %s; seed 22700000: %s (%s)\n",
              pr$est1, pr$est2, pr$diff, pr$lo, pr$hi, pr$label, pr$final, pr$label_seed_alt, if (pr$borderline) "label FLIPS: borderline, run1 stands" else "same label"))
  cat(sprintf("LRT, S4 given G, V and A_adj: p %.3g, b %.3f -> %s; A_adj given G, V and S4: p %.3g, b %.3f -> %s\n", lm1$p, lm1$b_full_range, lm1$final, lm2$p, lm2$b_full_range, lm2$final))
  cat(sprintf("Learned structural model: CV AUROC %.3f, permutation p %.3f -> %s\n", CV$cv_auc_mean[1], CV$perm_p[1], CV$final[1]))
  cat("The primary C label of script 08 (Abundance better) is unchanged; everything in this script is added after the primary analysis (post hoc).\n")
  vf <- file.path(PROC, "12_results_verdict.txt")
  writeLines(c(sprintf("C_fair_primary_final\t%s", pr$final), sprintf("C_fair_primary_raw\t%s", pr$label),
               sprintf("LRT_S4_final\t%s", lm1$final), sprintf("LRT_A_adj_final\t%s", lm2$final), sprintf("CV_structure_final\t%s", CV$final[1]),
               sprintf("stratified S4 %.4f, A_adj %.4f, difference %.4f (95%% CI %.4f to %.4f), seed %d run1; seed %d label %s", pr$est1, pr$est2, pr$diff, pr$lo, pr$hi, RB_A, RB_B, pr$label_seed_alt),
               sprintf("run1 and run2 content identical (md5 %s); C primary label of script 08 unchanged (post hoc)", m1),
               format(Sys.time(), "%Y-%m-%d %H:%M:%S")), vf)
  cat("\n--- Verdict file ---\n"); cat(readLines(vf), sep = "\n")
  cat(sprintf("\nmd5: %s %s; 12_R_site_table.tsv %s\n", basename(vf), unname(tools::md5sum(vf)), ms))
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----
