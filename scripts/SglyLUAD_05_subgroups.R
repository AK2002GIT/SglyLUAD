# SglyLUAD_05_subgroups.R   SglyLUAD. Written 2026-10-22.
# Files: this script + SglyLUAD_05_helpers.R (constants, unpaired test with any design, control F, decisions, real-result tables; sourced by both sections)
#        + SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (unchanged; md5 checked in the code).
# Sections (each can start in a fresh session; source the whole file only if you want both sections to run in one go, see the note below):
#   1 checks + all controls: inputs, md5, synthetic checks, guards, capable sets (se only), seed check, timing, then control F for three runs
#     (seed 20600000 run1, 20600000 run2, 20700000), all automatic with a cache so a restart continues. Writes results\tables\05_F_decisions.tsv.
#   2 real subgroup results (all comparisons, both models, both matrices). Run ONLY after the section 1 verdicts have been read. It stops by itself
#     if the decisions file or the three verdict files are missing, or if run1 and run2 of the control are not byte-identical.
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_05_subgroups.R (2026-10-22). Fixed 2026-10-22 (decisions 1A, 2A, everything else as listed).
# Written before any subgroup test result was read and before control F was run. The only real-data values printed before the control verdicts
# are standard errors (section 1, as in script 04) and design-only numbers (group sizes, se inflation by the covariates).
# 1. Inputs: load_inputs() (SglyLUAD_03_helpers.R, md5 checked), groups from 02_comparison_groups.tsv, covariates from 02_sample_table. md5 of the six 02_
#    outputs checked against the analysis plan. Guards: group sizes equal the analysis plan (main and complete-case), independent recount of EGFR, KRAS, STK11,
#    KEAP1 and cluster counts from the sample table, 110 unique tumours, 102 complete cases, saved D3 filter flags reproduced for all 20 comparisons.
# 2. Test (new function fit_unpaired in SglyLUAD_05_helpers.R): limma lmFit + eBayes (defaults), unpaired, tumours only, coefficient = group 1 minus group 2.
#    Main model: intercept + group. Sensitivity model (complete case): intercept + group + sex (male = 1) + smoking (smoker = 1) + purity (TSNet
#    Purity, linear). Rows whose design is not full rank on their observed samples are dropped from that test and counted. TOST margin +-0.32 with
#    the code of SglyLUAD_04_helpers.R; guard: b / se / df reproduce limma's own t and p (1e-8). Synthetic checks: agreement with test_S (< 1e-10), planted
#    effect recovered with covariates, a rank-deficient row dropped, TOST logic.
# 3. Comparisons (10 per model): EGFR, KRAS, C1, C2, C3, C4 (primary), STK11, KEAP1, stage I vs II+III (secondary), C1 without the four 11LU
#    tumours (leave-out check, amendment 2). Sensitivity model = the same ten with suffix _cc. BH within each comparison over the glycoforms that
#    pass the saved D3 filter. Result sets per comparison: protein-adjusted and raw glycoform values x main and sensitivity model; the main result
#    is protein-adjusted values with the main model. Labels as D3: Changed = FDR < 0.05 and |log2FC| >= 0.58; Equivalent = TOST FDR < 0.05
#    (margin 0.32); else Inconclusive. Changed is assigned first; the code stops if a glycoform is both.
# 4. Control F (decision 1A and 2A): one control for every comparison of both models, at the real group sizes and the real analysis set. The group
#    labels are shuffled among the tumours of that analysis set; sex, smoking and purity stay with each tumour. The D3 filter is re-applied to the
#    shuffled groups. Disjoint random groups of 100 glycoforms get log2 shifts 0.16, 0.32, 0.58, 1.0 (half up, half down, added to the group-1
#    samples); the shift-0 group (nothing added) is drawn from the capable set (real-data moderated se of the group coefficient <= 0.08). Same
#    structure as control E (SglyLUAD_04_helpers.R one_E), unpaired test, 20 repeats. Both matrices are run; the adjusted matrix is judged, the raw one beside it.
# 5. Judged. Power: median over the 20 repeats of the share of the 100 glycoforms planted at 1.0 that are Changed in the planted direction >= 80%,
#    and median observed FDR <= 10% (observed FDR = share of Changed calls outside the 0.58 and 1.0 groups). E1: share Equivalent among the 200
#    glycoforms planted at 0.58 and 1.0 <= 5% in every repeat. E2: median share Equivalent in the shift-0 group >= 80%; judged only if the median
#    shift-0 group has >= 50 glycoforms, else Equivalent is labelled untested for that comparison. Reported, not judged: Equivalent / Changed /
#    Inconclusive shares in every planted group, recovery at 0.58, Equivalent share among unplanted glycoforms.
# 6. Which labels stand. The P4 power labels of the nine main comparisons (analysis plan section 10: all "Test can answer" except KEAP1 "Inconclusive, test
#    not sensitive") stand; the control F power result is shown beside them. Control F decides the power label of C1 without 11LU (main) and of all
#    ten sensitivity comparisons. Run1 of seed 20600000 decides; run2 and seed 20700000 are checked, and any difference (also a difference between
#    control F and P4, or in E1 / E2) is reported as "borderline" without changing a label (same rule as amendment 6).
# 7. Final labels: E1 failed -> Equivalent labelled "Equivalent_not_reported"; E1 passed and E2 untested -> "Equivalent_untested"; E2 failed ->
#    Inconclusive labelled "Inconclusive_test_not_sensitive"; power failed -> Inconclusive labelled "Inconclusive_test_not_sensitive". Changed calls
#    stay Changed. The verdict of the adjusted matrix is applied to both matrices. The pipeline is not changed until a decision is made; any change is a
#    dated post hoc amendment.
# 8. Seeds: seed = base + repeat (1..20) + 1000 x comparison number (1..10); the same seed for both matrices and both models. Base 20600000 run twice,
#    base 20700000 run once. The code stops if any seed overlaps earlier seeds (20261021, 20261022, 20300000, 20400000, 20500000, each + 0..12000)
#    or the other new base, or if bases are less than 100,000 apart. Run1 and run2 must give byte-identical tables (checked in section 1 and again
#    at the start of section 2).
# 9. Real results (section 2): glycoform tables per comparison (raw and adjusted side by side, with group observation counts), site tables (Simes p,
#    BH over sites, largest |log2FC|) for the six primary main comparisons for script 08, label counts per comparison, model and matrix, raw labels by
#    glycan class (F and S counts) for the main model, comparison main against sensitivity model, raw against adjusted, and C1 with against without the
#    four 11LU tumours (Spearman of log2FC and label agreement, reported not judged). Section 2 has no random step and runs twice inside the same
#    session; the two sets of tables must be byte-identical.
# 10. Logs: results\logs\05_section<k>_...; tables: results\tables\05_...; cache: results\tables\05_cache; each log ends with "# ---- END OF SECTION k ----".
# 11. Limits to state: the shuffled-label control breaks the real link between groups and covariates (the se inflation by the three covariates is
#    1.01 to 1.11 times, section 1 prints it); purity is assumed linear; Equivalent depends on the standard error, so for unpaired tests it will often
#    be untested; P4 and control F planted equal-size shifts in whole glycoform rows, not in glycoform-specific patterns.
# PRESPEC-END

# ======================================================================================
# SECTION 1: checks and all controls (automatic, restartable)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables/05_cache"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/05_section1_checks_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_05_helpers.R"))
  cat("SglyLUAD_05_subgroups.R, section 1: checks and controls (control F)\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "\n")
  cat("SglyLUAD_04_helpers.R md5 checked:", H4_MD5, "; SglyLUAD_03_helpers.R md5 checked inside SglyLUAD_04_helpers.R\n")
  cat("SglyLUAD_05_helpers.R md5 (stamped into the cache):", H5_SIG, "\n\n")

  cat("--- md5 of 02_ outputs (expected values from the analysis plan) ---\n")
  md5_check_02()

  cat("\n--- constants (pre-specification) ---\n")
  cat("Changed: FDR <", FDR_CUT, "and |log2FC| >=", LFC_CUT, "; Equivalent margin +-", DELTA, "(TOST, BH FDR <", FDR_CUT, ")\n")
  cat("Control F: N_REP =", N_REP, "; group size", N_E_GROUP, "; planted shifts", paste(E_SHIFTS, collapse = ", "), "and 0 (capable set)\n")
  cat("Power rule: median recovery at 1.0 >=", P3_MIN_RECOVERY * 100, "% and median observed FDR <=", P3_MAX_FDR * 100, "%; capable set: se <=", SE_CAP,
      "; E1: every repeat <=", E1_MAX * 100, "%; E2: median >=", E2_MIN * 100, "% (judged only if >=", MIN_CAPABLE, "glycoforms in the shift-0 group)\n")
  cat("Seed bases:", F_SEED_MAIN, "(run1 and run2),", F_SEED_ALT, "(run once)\n")

  cat("\n--- limma ---\n")
  if (!requireNamespace("limma", quietly = TRUE)) stop("Package limma is not installed.")
  cat("limma version:", as.character(utils::packageVersion("limma")), "\n")
  stopifnot(is.null(formals(limma::lmFit)$design), isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust))
  cat("Guard passed: lmFit design default NULL; eBayes trend = FALSE and robust = FALSE (same as scripts 03 and 04).\n")

  cat("\n--- synthetic checks of fit_unpaired (no real values) ---\n")
  synthetic_checks()
  cat("Guard passed: all four synthetic checks.\n")

  cat("\n--- inputs and guards ---\n")
  inp <- load_inputs(); g <- load_groups(inp$st); cov <- cov_table(inp$st); ctx <- build_ctx(inp, g, cov)
  guard_inputs(inp, ctx)
  cat("Guards passed: group sizes (main and complete-case) equal the analysis plan; independent recount of EGFR, KRAS, STK11, KEAP1 and clusters;",
      "110 unique tumours; 102 complete cases; D3 filter flags reproduced for all", length(ctx), "comparisons, both matrices.\n")

  cat("\n--- design only: group sizes and se inflation of the group coefficient by sex, smoking and purity (no glycoform values) ---\n")
  dz <- do.call(rbind, lapply(seq_along(CMP_MAIN), function(j) {
    a <- ctx[[CMP_MAIN[j]]]; b <- ctx[[CMP_SENS[j]]]; infl <- se_inflation(b$des)
    data.frame(comparison = CMP_MAIN[j], main = sprintf("%d/%d", a$n1, a$n2), complete_case = sprintf("%d/%d", b$n1, b$n2),
               se_inflation = infl, python_value = INFL_EXPECT[[CMP_MAIN[j]]], stringsAsFactors = FALSE)
  }))
  print(format(dz, digits = 4), row.names = FALSE)
  stopifnot(all(abs(dz$se_inflation - dz$python_value) <= 0.001))
  cat("Guard passed: the inflation factors agree with the independent Python calculation (within 0.001).\n")

  cat("\n--- capable sets: moderated se of the group coefficient on the real data (only se is used; no log2FC and no p-value is printed) ---\n")
  sec <- real_se_table(inp, ctx); caps <- sec$caps
  print(format(sec$table, digits = 3), row.names = FALSE)

  cat("\n--- seed check ---\n")
  check_f_seeds()
  cat("Guard passed: the", length(all_f_seeds(F_SEED_MAIN)), "seeds of each new base overlap neither the earlier seeds nor each other; bases are >= 100,000 apart.\n")

  cat("\n--- timing (one repeat of control F, adjusted matrix; seed 1 is used only for timing) ---\n")
  invisible(gc(reset = TRUE))
  tm <- system.time(one_F(inp$A, inp$obsA, ctx[["EGFR"]], caps[["EGFR"]]$adjusted, 1L))[["elapsed"]]
  ts <- system.time(one_F(inp$A, inp$obsA, ctx[["EGFR_cc"]], caps[["EGFR_cc"]]$adjusted, 1L))[["elapsed"]]
  mem <- gc()
  per_run <- 2 * N_REP * length(CMP_MAIN) * (tm + ts) / 60
  cat(sprintf("One repeat: main model (EGFR) %.1f s; sensitivity model (EGFR_cc) %.1f s\n", tm, ts))
  cat(sprintf("Measured estimate: one control run (20 comparisons x 2 matrices x %d repeats) about %.0f minutes; three runs about %.0f minutes (finished pieces in the cache are skipped on a restart)\n",
              N_REP, per_run, 3 * per_run))
  cat(sprintf("Peak memory (max used, Mb): %.0f\n", sum(mem[, 6])))

  show_ctrl <- function(V) {
    for (mx in c("adjusted", "unadjusted")) for (md in c("main", "sens")) {
      s <- V[V$matrix == mx & V$model == md, c("comparison", "n1", "n2", "n_tested_median", "n_capable_real", "n_zero_median", "rec_s1.00", "rec_s0.58",
                                               "obs_fdr", "power_pass", "E1", "e1_max", "E2", "e2_median")]
      cat(sprintf("\n  %s matrix, %s model:\n", mx, ifelse(md == "main", "main", "sensitivity (sex, smoking, purity)")))
      print(format(s, digits = 3), row.names = FALSE)
    }
  }
  ctrl <- list()
  for (i in seq_along(F_RUNS)) {
    run <- F_RUNS[[i]]
    cat(sprintf("\n=== Control F, %s (seed base %d, %s) ===\n", f_tag(run), run$base, run$run))
    ctrl[[i]] <- run_control_F(inp, ctx, caps, run, verbose = TRUE)
    cat("\nResult of this run (medians over", N_REP, "repeats; rec = share of the 100 glycoforms planted at that shift called Changed in the planted direction):\n")
    show_ctrl(ctrl[[i]]$verdict)
    cat("\nTables written:", paste(basename(ctrl[[i]]$files), collapse = ", "), "\n")
    for (f in ctrl[[i]]$files) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")
  }

  cat("\n--- Same seed twice: run1 and run2 of seed", F_SEED_MAIN, "---\n")
  same <- sapply(1:2, function(j) unname(tools::md5sum(ctrl[[1]]$files[j])) == unname(tools::md5sum(ctrl[[2]]$files[j])))
  cat("verdict table byte-identical:", same[1], "; repeats table byte-identical:", same[2], "\n")
  if (!all(same)) cat("*** WARNING: run1 and run2 differ. Section 2 will refuse to start. ***\n")

  D <- make_decisions(ctrl[[1]]$verdict, ctrl[[2]]$verdict, ctrl[[3]]$verdict)
  fd <- file.path(root, "results/tables/05_F_decisions.tsv")
  write.table(D, fd, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n--- Decisions used by section 2 (adjusted matrix; run1 of seed", F_SEED_MAIN, "decides E1, E2 and the control-F power verdict) ---\n")
  print(format(D[, c("comparison", "n1", "n2", "label_source", "power_pass_used", "F_power_run1", "F_power_run2", "F_power_alt", "rec_s1.00_run1",
                     "rec_s1.00_alt", "E1", "E2", "e2_median", "n_zero_median", "borderline")], digits = 3), row.names = FALSE)
  cat("\nEquivalent verdict text per comparison (adjusted matrix, run1):\n")
  print(D[, c("comparison", "verdict_E")], row.names = FALSE)
  V1 <- ctrl[[1]]$verdict
  cat("\n--- Unadjusted matrix beside the adjusted one (run1): power verdict and recovery at 1.0 ---\n")
  bes <- merge(V1[V1$matrix == "adjusted", c("comparison", "power_pass", "rec_s1.00", "E1", "E2")],
               V1[V1$matrix == "unadjusted", c("comparison", "power_pass", "rec_s1.00", "E1", "E2")], by = "comparison", suffixes = c("_adj", "_unadj"))
  bes <- bes[match(names(ctx), bes$comparison), ]
  print(format(bes, digits = 3), row.names = FALSE)
  cat(sprintf("\nComparisons whose power label is 'Inconclusive, test not sensitive' (power_pass_used FALSE): %d of %d; borderline: %d\n",
              sum(!D$power_pass_used), nrow(D), sum(D$borderline)))
  cat("md5 decisions:", unname(tools::md5sum(fd)), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: real subgroup results. Run ONLY after the section 1 verdicts have been read.
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/05_section2_real_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_05_helpers.R"))
  cat("SglyLUAD_05_subgroups.R, section 2: real subgroup results\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "\n\n")
  tb <- file.path(root, "results/tables")

  cat("--- gate: section 1 must have finished ---\n")
  fd <- file.path(tb, "05_F_decisions.tsv")
  need <- c(fd, unlist(lapply(F_RUNS, function(r) file.path(tb, c(sprintf("05_F_verdict_%s.tsv", f_tag(r)), sprintf("05_F_repeats_%s.tsv", f_tag(r)))))))
  miss <- need[!file.exists(need)]
  if (length(miss) > 0L) stop("Section 1 has not finished; missing: ", paste(basename(miss), collapse = ", "))
  r1 <- F_RUNS[[1]]; r2 <- F_RUNS[[2]]
  same <- c(unname(tools::md5sum(file.path(tb, sprintf("05_F_verdict_%s.tsv", f_tag(r1))))) == unname(tools::md5sum(file.path(tb, sprintf("05_F_verdict_%s.tsv", f_tag(r2))))),
            unname(tools::md5sum(file.path(tb, sprintf("05_F_repeats_%s.tsv", f_tag(r1))))) == unname(tools::md5sum(file.path(tb, sprintf("05_F_repeats_%s.tsv", f_tag(r2))))))
  if (!all(same)) stop("Control F run1 and run2 are not byte-identical. A decision is needed before real results are read.")
  cat("Gate passed: decisions file and all three control runs exist; run1 and run2 are byte-identical.\n")

  dec <- read.delim(fd, stringsAsFactors = FALSE)
  dec$power_pass_used <- as.logical(dec$power_pass_used); dec$E1 <- as.logical(dec$E1); dec$E2 <- as.logical(dec$E2)
  cat("\n--- decisions applied (from section 1) ---\n")
  print(format(dec[, c("comparison", "n1", "n2", "label_source", "power_pass_used", "E1", "E2", "n_zero_median", "borderline")], digits = 3), row.names = FALSE)

  cat("\n--- md5 of 02_ outputs ---\n")
  md5_check_02()
  inp <- load_inputs(); g <- load_groups(inp$st); cov <- cov_table(inp$st); ctx <- build_ctx(inp, g, cov)
  guard_inputs(inp, ctx)
  cat("Guards passed (group sizes, recount, complete cases, filter flags).\n")

  cat("\n=== Real results, first pass (tag run1) ===\n")
  f1 <- real_pass(inp, ctx, dec, "run1", verbose = TRUE)
  cat("\n=== Second pass (tag run2, printing suppressed) to check the tables are byte-identical ===\n")
  f2 <- real_pass(inp, ctx, dec, "run2", verbose = FALSE)
  stopifnot(identical(sub("_run1\\.tsv$", "_run2.tsv", f1), f2))
  m1 <- unname(tools::md5sum(f1)); m2 <- unname(tools::md5sum(f2))
  print(data.frame(file = basename(f1), md5_run1 = m1, identical_to_run2 = m1 == m2), row.names = FALSE)
  cat("All", length(f1), "tables byte-identical between run1 and run2:", all(m1 == m2), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----
