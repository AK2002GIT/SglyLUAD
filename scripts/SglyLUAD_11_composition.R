# SglyLUAD_11_composition.R   SglyLUAD. Written 2026-10-27.
# Files: this script + SglyLUAD_11_helpers.R (sourced by every section) + SglyLUAD_05_helpers.R, SglyLUAD_04_helpers.R, SglyLUAD_03_helpers.R (unchanged; md5 checked in the code).
# One command runs all three sections: source("scripts/SglyLUAD_11_composition.R")
#   1 checks: md5, inputs, scores, guards, synthetic checks, design-only numbers, capable sets (se only), seed check, timing.
#   2 controls: score control (protein markers), control T-comp and control F-comp (set A twice, set B once), decisions. Starts only if section 1 finished.
#   3 real results. Starts only if section 2 finished and set A run1 and run2 are byte-identical.
# Logs: results\logs\11_section1_checks.txt, 11_section2_controls.txt, 11_section3_results.txt.
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_11_composition.R (2026-10-27). Fixed 2026-10-27: decisions 1A, 2A, 3A, 4A.
# Composition and cell-type mix of the samples, part 1 (part 2 is in script 12). ADDED AFTER THE PRIMARY ANALYSIS: no B or C label is changed;
# every result is called "added after the primary analysis". Written after a structure check of headers and counts only (Table S1 74 columns; ESTIMATE
# StromalScore, ImmuneScore and ESTIMATEScore filled for all 211 samples, 110 tumours and 101 normals; RNA file 19,411 genes x 211 samples, same names,
# not used). No score value, no score difference and no composition-model result was read before approval.
# 1. Scores (decision 1A): Table S1 (Gillette et al. 2020, sheet Annotions_S1A) columns "ESTIMATE StromalScore" and "ESTIMATE ImmuneScore" (ESTIMATEScore
#    reported beside), joined by the 02 sample table's s1_sample_id (replicate tumours: original row, amendment 3; a ".1" row stops the script).
#    Method: ESTIMATE (Yoshihara K, Shahmoradgoli M, Martinez E, et al. Inferring tumour purity and stromal and immune cell admixture from expression data.
#    Nat Commun. 2013;4:2612. doi 10.1038/ncomms3612, PMID 24113773; verified in PubMed 2026-10-27). Table S1 Readme: "ESTIMATE stromal score",
#    "ESTIMATE immune score". Data source: Gillette MA, Satpathy S, Cao S, et al. Proteogenomic characterization reveals therapeutic vulnerabilities in
#    lung adenocarcinoma. Cell. 2020;182(1):200-225.e35. doi 10.1016/j.cell.2020.06.013, PMID 32649874 (verified in PubMed 2026-10-27).
#    Not blind: the Gillette abstract reports STK11 with immune-cold behaviour. Scores enter models per 1,000 units.
# 2. Score control (decision 2A), run before any result. Protein marker score per sample = mean of the centred protein values (02_protein_centred.rds)
#    of the markers measured in that sample (needs at least half of the markers present in the file). Stromal markers COL1A1, COL1A2, COL3A1, DCN, LUM;
#    immune markers PTPRC, LCP1, ITGB2, CORO1A [assumed: textbook markers; presence and measured counts printed; stops if fewer than 3 stromal or 2 immune
#    markers are in the file]. PASSED if Spearman rho >= 0.4 for stromal score vs stromal markers and immune score vs immune markers, within tumours and
#    within normals separately (four values). Cross pairs (stromal score vs immune markers and the reverse) are shown, not judged. If FAILED, every
#    composition-adjusted glycoform label is "Inconclusive_score_not_validated" (raw labels still written); score-level tests are still reported.
# 3. Tumour vs normal (decision 3A). For each glycoform passing the saved tumour vs normal D3 filter, on complete pairs (101 pairs, as script 04):
#    pair difference (tumour minus normal) = intercept + b1 x d_stromal + b2 x d_immune, d = tumour score minus normal score of the pair. The intercept
#    is the change left when tumour and normal have equal scores (main result, composition-adjusted). Test fit_unpaired(coef = 1) from SglyLUAD_05_helpers.R
#    (limma lmFit + eBayes defaults, TOST margin 0.32); labels as D3 (Changed: FDR < 0.05 and |log2FC| >= 0.58; Equivalent: TOST FDR < 0.05; else
#    Inconclusive). Slopes b1 and b2 tested too (coef 2 and 3; BH within; FDR < 0.05; counts reported, descriptive). Guard: the intercept-only fit
#    reproduces the script 04 labels and log2FC (04_TvN_glycoform_run1.tsv). Compared with the primary labels (kept, lost, reversed; cross_summary).
#    Site table (Simes, largest |log2FC|) saved for script 12. Caution stated: if most pairs have the same sign of d, equal scores lie at the edge of the
#    data and the intercept has a large se; design-only inflation of the intercept se is printed in section 1, the d distribution with the results.
# 4. Subgroups (decision 4A). Six primary comparisons (EGFR, KRAS, C1 to C4 vs rest), tumours, main model + stromal + immune score (composition model),
#    same rows (saved D3 filter), same test (coef = group) and labels. Guard: the main-model fit reproduces the script 05 raw labels. Compared with the
#    main model (cross_summary). Site tables for both matrices saved in the 05 format for script 12. Scores by group: Wilcoxon rank-sum
#    (normal approximation, Hodges-Lehmann shift and 95% CI) for the six primary comparisons (BH over 6 per score) and STK11, KEAP1, stage I vs II+III
#    (BH over 3 per score); Kruskal-Wallis of each score over C1 to C4. Label "Differs" if FDR (Kruskal-Wallis: p) < 0.05, else "No_difference_found".
#    Scores tumour vs normal: paired Wilcoxon signed-rank (normal approximation, pseudomedian and 95% CI), 101 pairs; "Differs" if p < 0.05.
#    Descriptive: Spearman stromal vs immune (tumours, normals), each score vs TSNet purity (tumours).
# 5. Controls for the composition models, judged before any real composition result is read, same rules as control F (script 05):
#    T-comp: real pair score differences kept; signs of the glycoform pair differences flipped at random; disjoint groups of 100 glycoforms get shifts
#    0.16, 0.32, 0.58, 1.0 on the intercept (half up, half down); shift-0 group from the capable set (se of the intercept <= 0.08 in the real model).
#    F-comp: tumour labels shuffled inside the real analysis set (scores stay with each tumour), D3 filter re-applied, shifts planted in group 1.
#    20 repeats. Power PASSED if median recovery at 1.0 >= 80% and median observed FDR <= 10%; E1 (Equivalent among 0.58 and 1.0 planted, every repeat
#    <= 5%) and E2 (median Equivalent in the shift-0 group >= 80%; untested if capable set < 50) as scripts 04 and 05. Judged on the adjusted matrix,
#    set A run1; the adjusted verdict is applied to both matrices (as scripts 04 and 05); the unadjusted verdict is shown beside. Power FAILED ->
#    Inconclusive labelled "Inconclusive_test_not_sensitive"; E rules as final_label (script 04). Run2 or set B differing -> flagged borderline, labels unchanged.
# 6. Matrices: protein-adjusted values are the main result, raw (unadjusted) values shown beside (composition reaches raw values also through protein amount).
# 7. Seeds: set A (T-comp base 22000000, F-comp base 22200000) run twice, set B (22100000, 22300000) once; seed = base + repeat (T-comp),
#    base + repeat + 1000 x comparison number (F-comp); overlap check against all earlier bases (20261021 to 21900000). Next free base 22400000.
# 8. Placement: as analysis plan rule 8. Nothing here is a analysis plan amendment (as scripts 06 to 10).
# PRESPEC-END

root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
ok1 <- file.path(root, "data/processed/11_section1_ok.txt")
fdec <- file.path(root, "results/tables/11_C_decisions.tsv")
fver <- file.path(root, "data/processed/11_controls_verdict.txt")

# ======================================================================================
# SECTION 1: checks (no real composition result is computed)
# ======================================================================================
if (file.exists(ok1)) invisible(file.remove(ok1))
sink(file.path(root, "results/logs/11_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_11_helpers.R"))
  cat("SglyLUAD_11_composition.R, section 1: checks\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\nR:", R.version.string, "\n")
  cat("limma", as.character(packageVersion("limma")), "; readxl", as.character(packageVersion("readxl")), "\n")
  stopifnot(is.null(formals(limma::lmFit)$design), isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust))
  cat("Guard passed: lmFit design default NULL; eBayes trend = FALSE and robust = FALSE (same as scripts 03 to 05).\n")

  cat("\n--- synthetic checks (no real values) ---\n")
  synthetic_checks(); synthetic11()
  cat("Guard passed: the four checks of script 05 and the two of script 11.\n")

  cat("\n--- md5, inputs, scores, guards ---\n")
  S <- setup11()
  cat("Guards passed (05 guards: group sizes, recount, complete cases, filter flags).\n")
  cat("Scores joined:", nrow(S$sc), "samples; tumours", sum(S$sc$type == "T"), "; normals", sum(S$sc$type == "N"), "; missing 0 (checked)\n")
  cat(sprintf("[assumed] ESTIMATEScore = StromalScore + ImmuneScore: largest absolute difference %.3g (printed, not judged)\n",
              max(abs(S$sc$estimate - S$sc$stromal - S$sc$immune))))
  mki <- marker_scores(S$inp$st)
  cat("\n--- protein markers for the score control (presence and measured counts only) ---\n"); print(mki$info, row.names = FALSE)
  cat("Samples with a marker score: stromal", sum(!is.na(mki$mk$mk_stromal)), "; immune", sum(!is.na(mki$mk$mk_immune)), "of 211\n")

  cat("\n--- design only: se inflation of the tested coefficient by the two scores (no glycoform values) ---\n")
  cat(sprintf("Tumour vs normal, intercept against intercept-only (101 complete pairs): %.3f\n", int_inflation(S$TX$des)))
  print(data.frame(comparison = names(S$ctxc), n1 = sapply(S$ctxc, `[[`, "n1"), n2 = sapply(S$ctxc, `[[`, "n2"),
                   se_inflation = sapply(S$ctxc, function(cx) se_inflation(cx$des)), row.names = NULL), row.names = FALSE)

  cat("\n--- capable sets: moderated se of the tested coefficient in the composition models (only se is used) ---\n")
  cT <- caps_T(S$TX); cF <- caps_F(S$inp, S$ctxc)
  print(format(rbind(cT$table, cF$table), digits = 3), row.names = FALSE)

  cat("\n--- seed check ---\n")
  ns <- check_seeds11()
  cat("Guard passed:", ns, "new seeds; no overlap with each other or with earlier bases; bases >= 100,000 apart.\n")

  cat("\n--- timing (seed 1 used only for timing) ---\n")
  invisible(gc(reset = TRUE))
  tT <- system.time(one_Tc(S$TX$adjusted$D, S$TX$des, cT$caps$adjusted, 1L))[["elapsed"]]
  tF <- system.time(one_Fc(S$inp$A, S$inp$obsA, S$ctxc[["EGFR"]], cF$caps[["EGFR"]]$adjusted, 1L))[["elapsed"]]
  mem <- gc()
  per_run <- N_REP * 2 * (tT + length(S$ctxc) * tF) / 60
  cat(sprintf("One repeat: T-comp %.1f s; F-comp (EGFR) %.1f s. Measured estimate for section 2: about %.0f minutes (three runs).\n", tT, tF, 3 * per_run))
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
# SECTION 2: controls and decisions (no real composition result is read)
# ======================================================================================
sink(file.path(root, "results/logs/11_section2_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(ok1)) stop("Section 1 has not finished in this run. Section 2 does not start.")
  for (f in c(fdec, fver)) if (file.exists(f)) invisible(file.remove(f))
  source(file.path(root, "scripts/SglyLUAD_11_helpers.R"))
  cat("SglyLUAD_11_composition.R, section 2: controls\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  S <- setup11(); check_seeds11()
  cT <- caps_T(S$TX)$caps; cF <- caps_F(S$inp, S$ctxc)$caps

  cat("\n=== Score control (decision 2A) ===\n")
  scc <- score_control(S$sc, marker_scores(S$inp$st)$mk)
  print(format(scc$table, digits = 3), row.names = FALSE)
  score_ok <- scc$pass
  cat(sprintf("Score control: %s (smallest judged rho %.3f; rule rho >= %.1f in all four judged rows)\n", ifelse(score_ok, "PASSED", "FAILED"), scc$min_rho_judged, RHO_MIN))
  write.table(scc$table, file.path(TB11, "11_C_score_control.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  runs <- list(list(set = SETS11$A, run = "run1"), list(set = SETS11$A, run = "run2"), list(set = SETS11$B, run = "run1"))
  ctrl <- list()
  for (i in seq_along(runs)) {
    cat(sprintf("\n=== Composition controls, set %s %s (T-comp base %d, F-comp base %d) ===\n", runs[[i]]$set$name, runs[[i]]$run, runs[[i]]$set$T, runs[[i]]$set$F))
    ctrl[[i]] <- run_controls11(S, cT, cF, runs[[i]]$set, runs[[i]]$run)
    print(format(ctrl[[i]]$verdict[, c("test", "matrix", "n_tested_median", "n_capable_real", "n_zero_median", "rec_s1.00", "rec_s0.58", "obs_fdr",
                                        "power_pass", "E1", "e1_max", "E2", "e2_median")], digits = 3), row.names = FALSE)
    for (f in ctrl[[i]]$files) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")
  }
  same <- sapply(1:2, function(j) unname(tools::md5sum(ctrl[[1]]$files[j])) == unname(tools::md5sum(ctrl[[2]]$files[j])))
  cat("\nSet A run1 and run2: verdict byte-identical", same[1], "; repeats byte-identical", same[2], "\n")
  D <- decide11(ctrl[[1]]$verdict, ctrl[[2]]$verdict, ctrl[[3]]$verdict)
  cat("\n--- Decisions used by section 3 (adjusted matrix, set A run1; applied to both matrices) ---\n")
  print(format(D, digits = 3), row.names = FALSE)
  write.table(D, fdec, sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(c(paste0("score_control\t", ifelse(score_ok, "PASSED", "FAILED")),
               paste0("setA_run1_run2_identical\t", all(same)),
               paste0(D$test, "_power\t", ifelse(D$power_pass, "PASSED", "FAILED")),
               paste0(D$test, "_E\t", D$verdict_E),
               paste0(D$test, "_borderline\t", D$borderline)), fver)
  cat("md5 decisions:", unname(tools::md5sum(fdec)), "; md5 verdict:", unname(tools::md5sum(fver)), "\n")
  if (!all(same)) cat("*** WARNING: set A run1 and run2 differ. Section 3 will refuse to start. ***\n")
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
sink(file.path(root, "results/logs/11_section3_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(fdec) || !file.exists(fver)) stop("Section 2 has not finished. Section 3 does not start.")
  vv <- readLines(fver)
  if (!any(vv == "setA_run1_run2_identical\tTRUE")) stop("Set A run1 and run2 of the controls are not byte-identical. A decision is needed before results are read.")
  source(file.path(root, "scripts/SglyLUAD_11_helpers.R"))
  cat("SglyLUAD_11_composition.R, section 3: real results (added after the primary analysis)\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  dec <- read.delim(fdec, stringsAsFactors = FALSE)
  dec$power_pass <- as.logical(dec$power_pass); dec$E1 <- as.logical(dec$E1); dec$E2 <- as.logical(dec$E2)
  score_ok <- any(vv == "score_control\tPASSED")
  cat("Decisions applied:\n"); print(dec[, c("test", "power_pass", "E1", "E2", "borderline")], row.names = FALSE)
  cat("Score control:", ifelse(score_ok, "PASSED", "FAILED (composition labels = Inconclusive_score_not_validated)"), "\n\n")
  S <- setup11()

  cat("\n=== Real results, first pass (tag run1) ===\n")
  r1 <- real11(S, dec, score_ok, "run1", verbose = TRUE)
  cat("\n=== Second pass (tag run2, printing suppressed) to check the tables are byte-identical ===\n")
  r2 <- real11(S, dec, score_ok, "run2", verbose = FALSE)
  m1 <- unname(tools::md5sum(r1$files)); m2 <- unname(tools::md5sum(r2$files))
  print(data.frame(file = basename(r1$files), md5_run1 = m1, identical_to_run2 = m1 == m2), row.names = FALSE)
  cat("All", length(m1), "tables byte-identical between run1 and run2:", all(m1 == m2), "\n")
  for (f in r2$files) invisible(file.remove(f))
  cat("(run2 copies removed after the comparison; run1 tables kept)\n")

  T1 <- r1$T1; SU <- r1$SU
  g <- function(t, m, col) SU[SU$test == t & SU$matrix == m, col]
  vout <- c(paste0("score_control\t", ifelse(score_ok, "PASSED", "FAILED")),
            paste0("scores_TvN_", T1$score, "\t", T1$label),
            paste0("scores_clusters_KW_", r1$T3$score, "\t", r1$T3$label),
            sprintf("TvN_comp_adjusted\tup %d, down %d, Equivalent %d of %d", g("TvN_comp", "adjusted", "n_Changed_up"), g("TvN_comp", "adjusted", "n_Changed_down"),
                    g("TvN_comp", "adjusted", "n_Equivalent"), g("TvN_comp", "adjusted", "tested")),
            sprintf("%s_comp_adjusted\tup %d, down %d of %d", CMP_PRIMARY, sapply(CMP_PRIMARY, g, "adjusted", "n_Changed_up"),
                    sapply(CMP_PRIMARY, g, "adjusted", "n_Changed_down"), sapply(CMP_PRIMARY, g, "adjusted", "tested")),
            paste0("run1_run2_identical\t", all(m1 == m2)))
  fr <- file.path(root, "data/processed/11_results_verdict.txt"); writeLines(vout, fr)
  cat("\n--- Verdict file ---\n"); cat(vout, sep = "\n"); cat("md5 11_results_verdict.txt:", unname(tools::md5sum(fr)), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----
