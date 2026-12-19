# SglyLUAD_13_within_site.R   SglyLUAD. Written 2026-10-27.
# Files: this script + SglyLUAD_13_helpers.R (sourced by every section) + SglyLUAD_05_helpers.R, SglyLUAD_04_helpers.R, SglyLUAD_03_helpers.R (unchanged; md5 checked in the code).
# One command runs all three sections: source("scripts/SglyLUAD_13_within_site.R")
#   1 checks: md5, inputs, guards, synthetic checks, identity guard, counts (no values), capable sets (se only), seed check, timing.
#   2 controls: T-W, F-W and W0 (set A twice, set B once), decisions. Starts only if section 1 finished.
#   3 real results. Starts only if section 2 finished, set A run1 and run2 are byte-identical and W0 passed everywhere.
# Logs: results\logs\13_section1_checks.txt, 13_section2_controls.txt, 13_section3_results.txt.
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_13_within_site.R (2026-10-27). Fixed 2026-10-27: decisions 1B, 2B, 3A, 4A, 5A.
# ADDED AFTER THE PRIMARY ANALYSIS: no B or C label is changed; every result is called "added after the
# primary analysis". Before approval no glycoform value and no result was read: the inputs are the 02 files (structure fixed in scripts 01 to 05) and
# the headers of 04_TvN_glycoform_run1.tsv and 05_SG_glyco_EGFR_run1.tsv.
# 1. Question. Which glycoforms change between tumour and matched normal tissue, and between the primary subgroups, relative to the other glycoforms at
#    the same site in the same sample? Protein amount and site occupancy are the same for every glycoform of a site in one sample, so they cancel;
#    what is left is glycan processing (for example a site shifting towards more sialylated glycoforms). Every result is relative to the other
#    glycoforms at the site: at a site with two glycoforms a rise of one is the same as a fall of the other.
# 2. Within-site value W (decisions 1B, 2B). W = glycoform log ratio minus the mean of the reference glycoforms of the same site, the glycoform itself
#    left out (leave-one-out; a 2-fold change relative to the others is log2 1.0 at every site). Primary reference (B): the other glycoforms of the
#    site that pass the saved D3 filter of that comparison (02_filter_flags.rds, column <comparison>__pass_unadj) and are measured in that sample.
#    Tumour vs normal, pair-matched: W of a pair = (glycoform tumour minus normal) minus the mean of (tumour minus normal) of the reference glycoforms
#    measured in both samples of that pair, so tumour and normal are compared against the same glycoforms. Looser reference (A), shown beside:
#    all other glycoforms measured at the site in that sample, per sample; paired value = W tumour minus W normal. A value needs the glycoform
#    measured and at least one reference glycoform measured. Matrix: 02_glyco_unadjusted.rds (keeps the glycoforms with no protein row). Guard
#    (identity): W computed from 02_glyco_adjusted.rds equals W from the unadjusted matrix wherever it is defined (largest difference < 1e-9),
#    because the protein value and the amendment 5 shift are constant within a site and sample; checked for tumour vs normal (B), EGFR and
#    C4_vs_rest_cc (B and A).
# 3. Glycoforms tested: those passing the saved D3 filter of the comparison (unadjusted) and with enough W values: paired, W in at least 51 of the
#    101 pairs (>= 50% and >= 5); unpaired, the D3 rule on the W values (>= 50% and >= 5 per group). Counts per test are printed in section 1.
# 4. Tests (decision 3A). Tumour vs normal: test_TOST (SglyLUAD_04_helpers.R) on the paired W (complete pairs). Subgroups EGFR, KRAS, C1 to C4 vs rest:
#    fit_unpaired (SglyLUAD_05_helpers.R), main model and sensitivity model (sex, smoking, purity; complete cases), the designs of script 05. Labels as D3:
#    Changed = FDR < 0.05 and |log2FC| >= 0.58; Equivalent = TOST FDR < 0.05 with margin 0.32; otherwise Inconclusive.
# 5. Controls (decision 4A), on reference B, run and judged before any real result. 20 repeats.
#    T-W (tumour vs normal): random swap inside each pair (sign flip of the whole pair), then shifts 0.16, 0.32, 0.58, 1.0 added to the raw tumour minus
#    normal differences of disjoint groups of m glycoforms (half up, half down), a shift-0 group of up to m from the capable set (se of the real W test
#    <= 0.08), all 5 x m glycoforms at different sites; W recomputed after planting; test as point 4.
#    F-W (12 subgroup tests): tumour labels shuffled inside the real analysis set (covariates stay with each tumour), D3 filter and reference re-applied,
#    shifts added to the raw values of group 1, W recomputed, test as point 4. m = min(100, 2 x floor(0.9 x tested sites / 10)); stop if m < 40.
#    Scoring: Changed calls at the 0.58 and 1.0 glycoforms are true; the other glycoforms at their sites (spill-over, a real relative change) are left
#    out of the FDR, counted and reported with the share in the direction opposite to the planted one; every other Changed call is false.
#    Rules: power = median recovery at 1.0 >= 80% and median observed FDR <= 10%; null = Changed share among glycoforms at sites with nothing planted
#    <= 5% in every repeat; E1 and E2 as scripts 04 and 05 (E2 untested if the shift-0 group has fewer than 50).
#    W0: a shift of +1.0 or -1.0 added to every reference glycoform of 200 random tested sites (tumour vs normal: all pairs after the swap; subgroups:
#    group 1 after the shuffle) must leave W unchanged (largest difference < 1e-9), 5 repeats per test; a failure is a code error and section 3 does
#    not start.
#    Use: power FAILED -> Inconclusive becomes Inconclusive_test_not_sensitive; null FAILED -> Changed_up / Changed_down become Changed_up_null_failed /
#    Changed_down_null_failed; Equivalent rules as final_label (script 04). Set A run1 decides; the verdict is applied to references B and A; run2 must
#    be byte-identical; set B differing -> flagged borderline, labels unchanged.
# 6. Seeds. T-W set A 22900000 (twice), set B 23000000; F-W set A 23100000 (twice), set B 23200000. Seed = base + r (T-W), base + 100 + r
#    (W0 tumour vs normal), base + r + 1000 k (F-W, k = 1 to 12), base + 100 + r + 1000 k (W0 subgroups). Overlap check against every earlier base
#    (20261021 to 22800000, offsets up to 99,999). Timing uses seed 1. Next free base 23300000.
# 7. Reported beside, descriptive (decision 5A): W labels against the protein-adjusted labels of scripts 04 and 05 (cross_summary, raw labels);
#    reference B against A; main against sensitivity model; final labels (B) by glycan class and by fucose, sialic acid and HexNAc counts (HexNAc
#    <= 3, 4, >= 5); site table (Simes, site_table of SglyLUAD_04_helpers.R) for tumour vs normal and the six primary main comparisons (B), for scripts 14 and 19.
#    No trait test here.
# 8. Placement: analysis plan rule 8. Nothing here is a analysis plan amendment (as scripts 06 to 12).
# PRESPEC-END

root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
ok1  <- file.path(root, "data/processed/13_section1_ok.txt")
fdec <- file.path(root, "results/tables/13_W_decisions.tsv")
fver <- file.path(root, "data/processed/13_controls_verdict.txt")

# ======================================================================================
# SECTION 1: checks (no real within-site result is computed)
# ======================================================================================
if (file.exists(ok1)) invisible(file.remove(ok1))
sink(file.path(root, "results/logs/13_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_13_helpers.R"))
  cat("SglyLUAD_13_within_site.R, section 1: checks\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\nR:", R.version.string, "\n")
  cat("limma", as.character(packageVersion("limma")), "\n")
  stopifnot(is.null(formals(limma::lmFit)$design), isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust))
  cat("Guard passed: lmFit design default NULL; eBayes trend = FALSE and robust = FALSE (same as scripts 03 to 05).\n")

  cat("\n--- synthetic checks (no real values) ---\n")
  synthetic_checks(); synthetic13()
  cat("Guard passed: the four checks of script 05 and the six of script 13.\n")

  cat("\n--- md5, inputs, guards, within-site matrices ---\n")
  S <- setup13(keep_n = TRUE)
  cat("Guards passed (05 guards: group sizes, recount, complete cases, filter flags; glycan classes reproduced from the composition strings).\n")

  cat("\n--- identity guard: W from the protein-adjusted matrix = W from the unadjusted matrix (only the largest difference is printed) ---\n")
  print(identity13(S), row.names = FALSE)
  cat("Guard passed (largest difference < 1e-9 everywhere).\n")

  cat("\n--- counts per test (no values): saved D3 filter rows, glycoforms and sites tested with reference B and A, rows lost for lack of a reference,\n")
  cat("    median number of reference glycoforms per value (B: 1 = pairs or group 1, 2 = group 2; A: 1 = tumours or group 1, 2 = normals or group 2), pairs per glycoform ---\n")
  print(S$counts, row.names = FALSE)
  cat("\nPlanted group size m per test:\n"); print(S$m)

  cat("\n--- capable sets: moderated se of the real W test (reference B; only se is used) ---\n")
  cp <- caps13(S); print(format(cp$table, digits = 3), row.names = FALSE)

  cat("\n--- seed check ---\n")
  ns <- check_seeds13()
  cat("Guard passed:", ns, "new seeds; no overlap with each other or with earlier bases; bases >= 100,000 apart.\n")

  cat("\n--- timing (seed 1 used only for timing) ---\n")
  invisible(gc(reset = TRUE))
  tT  <- system.time(one_TW(S$tests$TvN, cp$caps$TvN, S$m[["TvN"]], 1L))[["elapsed"]]
  tF  <- system.time(one_FW(S, S$tests$EGFR$cx, cp$caps$EGFR, S$m[["EGFR"]], 1L))[["elapsed"]]
  t0T <- system.time(one_W0T(S$tests$TvN, 1L))[["elapsed"]]
  t0F <- system.time(one_W0F(S, S$tests$EGFR$cx, 1L))[["elapsed"]]
  mem <- gc()
  per_run <- (N_REP * (tT + length(CMP13) * tF) + N_W0 * (t0T + length(CMP13) * t0F)) / 60
  cat(sprintf("One repeat: T-W %.1f s; F-W (EGFR) %.1f s; W0 %.1f s and %.1f s. Measured estimate for section 2: about %.0f minutes (three runs).\n",
              tT, tF, t0T, t0F, 3 * per_run))
  cat(sprintf("Peak memory (max used, Mb): %.0f\n", sum(mem[, 6])))
  writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ok1)
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: controls and decisions (no real within-site result is read)
# ======================================================================================
sink(file.path(root, "results/logs/13_section2_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(ok1)) stop("Section 1 has not finished in this run. Section 2 does not start.")
  for (f in c(fdec, fver)) if (file.exists(f)) invisible(file.remove(f))
  source(file.path(root, "scripts/SglyLUAD_13_helpers.R"))
  cat("SglyLUAD_13_within_site.R, section 2: controls\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  S <- setup13(); check_seeds13()
  cp <- caps13(S)$caps

  runs <- list(list(set = SETS13$A, run = "run1"), list(set = SETS13$A, run = "run2"), list(set = SETS13$B, run = "run1"))
  ctrl <- list()
  for (i in seq_along(runs)) {
    cat(sprintf("\n=== Controls, set %s %s (T-W base %d, F-W base %d) ===\n", runs[[i]]$set$name, runs[[i]]$run, runs[[i]]$set$T, runs[[i]]$set$F))
    ctrl[[i]] <- run_controls13(S, cp, runs[[i]]$set, runs[[i]]$run)
    print(format(ctrl[[i]]$verdict[, c("test", "m", "n_tested_median", "n_capable_real", "n_zero_median", "rec_s1.00", "rec_s0.58", "obs_fdr", "power_pass",
                                       "null_max", "null_pass", "E1", "e1_max", "E2", "e2_median", "spill_calls_median", "spill_opposite_median", "w0_max_diff")],
                 digits = 3), row.names = FALSE)
    for (f in ctrl[[i]]$files) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")
  }
  same <- sapply(1:2, function(j) unname(tools::md5sum(ctrl[[1]]$files[j])) == unname(tools::md5sum(ctrl[[2]]$files[j])))
  cat("\nSet A run1 and run2: verdict byte-identical", same[1], "; repeats byte-identical", same[2], "\n")
  D <- decide13(ctrl[[1]]$verdict, ctrl[[2]]$verdict, ctrl[[3]]$verdict)
  cat("\n--- Decisions used by section 3 (reference B, set A run1; applied to references B and A) ---\n")
  print(format(D, digits = 3), row.names = FALSE)
  write.table(D, fdec, sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(c(paste0("setA_run1_run2_identical\t", all(same)),
               paste0("w0_all_passed\t", all(D$w0_pass)),
               paste0(D$test, "_power\t", ifelse(D$power_pass, "PASSED", "FAILED")),
               paste0(D$test, "_null\t", ifelse(D$null_pass, "PASSED", "FAILED")),
               paste0(D$test, "_E\t", D$verdict_E),
               paste0(D$test, "_borderline\t", D$borderline)), fver)
  cat("md5 decisions:", unname(tools::md5sum(fdec)), "; md5 verdict:", unname(tools::md5sum(fver)), "\n")
  if (!all(same)) cat("*** WARNING: set A run1 and run2 differ. Section 3 will refuse to start. ***\n")
  if (!all(D$w0_pass)) cat("*** WARNING: W0 failed (code error). Section 3 will refuse to start. ***\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----

# ======================================================================================
# SECTION 3: real results (labels and decisions fixed before this point)
# ======================================================================================
sink(file.path(root, "results/logs/13_section3_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(fdec) || !file.exists(fver)) stop("Section 2 has not finished. Section 3 does not start.")
  vv <- readLines(fver)
  if (!any(vv == "setA_run1_run2_identical\tTRUE")) stop("Set A run1 and run2 of the controls are not byte-identical. A decision is needed before results are read.")
  if (!any(vv == "w0_all_passed\tTRUE")) stop("W0 failed (code error). Section 3 does not start.")
  source(file.path(root, "scripts/SglyLUAD_13_helpers.R"))
  cat("SglyLUAD_13_within_site.R, section 3: real results (added after the primary analysis)\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  dec <- read.delim(fdec, stringsAsFactors = FALSE)
  for (cc in c("power_pass", "null_pass", "E1", "E2", "w0_pass", "borderline")) dec[[cc]] <- as.logical(dec[[cc]])
  cat("Decisions applied:\n"); print(dec[, c("test", "power_pass", "null_pass", "E1", "E2", "borderline")], row.names = FALSE)
  S <- setup13()
  cat("\n--- protein-adjusted results of scripts 04 and 05 (for the descriptive comparison) ---\n")
  adj <- adj_reference(S)

  cat("\n=== Real results, first pass (tag run1) ===\n")
  r1 <- real13(S, dec, adj, "run1", verbose = TRUE)
  cat("\n=== Second pass (tag run2, printing suppressed) to check the tables are byte-identical ===\n")
  r2 <- real13(S, dec, adj, "run2", verbose = FALSE)
  m1 <- unname(tools::md5sum(r1$files)); m2 <- unname(tools::md5sum(r2$files))
  print(data.frame(file = basename(r1$files), md5_run1 = m1, identical_to_run2 = m1 == m2), row.names = FALSE)
  cat("All", length(m1), "tables byte-identical between run1 and run2:", all(m1 == m2), "\n")
  for (f in r2$files) invisible(file.remove(f))
  cat("(run2 copies removed after the comparison; run1 tables kept)\n")

  SU <- r1$SU
  g <- function(t, col) SU[SU$test == t & SU$reference == "B", col]
  vout <- c(sprintf("%s_W_B\tup %d, down %d, Equivalent %d of %d", TESTS13, sapply(TESTS13, g, "n_Changed_up"), sapply(TESTS13, g, "n_Changed_down"),
                    sapply(TESTS13, g, "n_Equivalent"), sapply(TESTS13, g, "tested")),
            paste0("run1_run2_identical\t", all(m1 == m2)))
  fr <- file.path(root, "data/processed/13_results_verdict.txt"); writeLines(vout, fr)
  cat("\n--- Verdict file ---\n"); cat(vout, sep = "\n"); cat("md5 13_results_verdict.txt:", unname(tools::md5sum(fr)), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----
