# SglyLUAD_14_step_map.R  (SglyLUAD, script 14)
# SglyLUAD. Written 2026-10-27.
# One command runs everything:  source("scripts/SglyLUAD_14_step_map.R")
# Logs: results\logs\14_section1_checks.txt, 14_section2_controls.txt, 14_section3_results.txt
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_14_step_map.R (2026-10-27). Fixed 2026-10-27: decisions 1A, 2A, 3A, 4A, 5A.
# Written before any step value, step result or enzyme correlation was computed or read. Added after the primary analysis; it changes no B or C label.
# 1. Question. Which one-sugar glycan building steps change between LUAD tumour and matched normal tissue, and does the fucose step follow FUT8 protein
#    from sample to sample (positive control)? Method idea from Benedetti et al. 2017 (pathway steps inferred from glycomics data; Nat Commun 8:1483,
#    doi 10.1038/s41467-017-01525-0, PMID 29133956); here a simpler one-sugar rule.
# 2. Steps (decision 1A). Two glycoforms of the same site (protein + gene + site) whose compositions differ by exactly one of: +F (one fucose), +S (one
#    sialic acid), +H (one hexose), +N (one HexNAc), +HN (one HexNAc + one hexose = one LacNAc unit, the branching / antenna-extension step).
#    The step value in a sample = log ratio of the product minus log ratio of the precursor. Protein amount, site occupancy, the pooled reference and the
#    amendment 5 sample shift cancel (identity guard below). Both glycoforms must pass the saved D3 tumour vs normal filter (unadjusted flags, as script 13
#    reference B). Unadjusted matrix used. Compositions cannot tell core from antenna fucose, or isomers (a limitation). G = 0 in every glycan
#; the code stops otherwise.
# 3. Tests. Step level: pair value = (T minus N of the product) minus (T minus N of the precursor), complete pairs; tested if measured in >= 51 of the 101
#    pairs (D3: >= 50% and >= 5); test_TOST (paired limma, eBayes defaults, as scripts 04 and 13); BH over all tested steps of all five types together.
#    Labels as D3: Changed |log2FC| >= 0.58 and FDR < 0.05; Equivalent TOST margin 0.32, FDR < 0.05; else Inconclusive. A positive log2FC means the product
#    rises relative to its precursor in tumours (the step is "further done").
#    Type level (decision 2A): for each pair, the site-balanced mean of the pair values of all tested steps of that type measured in that pair (mean per site,
#    then mean over sites; at least 5 sites, else missing). Across pairs: Wilcoxon signed-rank (two-sided, normal approximation) for the shift and TOST with
#    two one-sided Wilcoxon tests at +-0.32; Holm over the five types for each. Labels: Shift_up / Shift_down = Holm p < 0.05 (direction = Hodges-Lehmann
#    estimate); Equivalent = Holm p_TOST < 0.05; both = Small_shift_up / Small_shift_down (a shift inside +-0.32); else Inconclusive. Estimate with 95% CI
#    (Hodges-Lehmann) and the mean reported. Subsets (+F from F0, F1, F2+; +S from S0, S1, S2+) are descriptive only (no Holm, no label).
# 4. Enzyme positive control (decision 3A; judged before the real step results are computed). Per sample (all 211), site-balanced mean of the sample step
#    values of the tested steps: F01 = +F steps from F0 to F1 only (a first fucose is most likely core fucose, made only by FUT8), and S = all +S steps.
#    Spearman with the centred protein value (02_protein_centred.rds), tumours and normals separately, one-sided (rho > 0).
#    FUT8 control PASSED if rho > 0 and p < 0.05 in both groups (n >= 20 each, else untested). Sialic acid control (second control) PASSED if ST6GAL1 or
#    ST3GAL4 has rho > 0 and p < 0.025 in both groups. Reported, not judged: all +F steps against FUT8; F01 against ST6GAL1 and ST3GAL4 and S against FUT8
#    (specificity); S against ST3GAL6, ST3GAL1, ST3GAL2; +H against B4GALT1 to 3; +N and +HN against MGAT1 to MGAT5; RNA values of FUT8, ST6GAL1, ST3GAL4;
#    rank of the enzyme among all protein rows (measured in >= 50% and >= 20 samples of the group) with the top 10; partial Spearman adjusted for TSNet purity
#    (tumours); tumour vs normal of the enzyme proteins (paired Wilcoxon, descriptive). ST3GAL3 and ST6GAL2 have no protein row (checked 2026-10-27 by row name).
#    If the FUT8 control fails, the enzyme reading of the step map is labelled "not supported"; the tumour vs normal step labels still stand (they rest on
#    point 5). Enzyme roles verified 2026-10-27 in PubMed (records read from abstracts): Tomida S, Nagae M, Kizuka Y. Distinctive domains and activity
#    regulation of core fucosylation enzyme FUT8. Biochim Biophys Acta Gen Subj. 2024;1868(4):130561. doi 10.1016/j.bbagen.2024.130561, PMID 38218458.
#    Chen CY, Jan YH, Juan YH, et al. Fucosyltransferase 8 as a functional regulator of nonsmall cell lung cancer. Proc Natl Acad Sci U S A.
#    2013;110(2):630-635. doi 10.1073/pnas.1220425110, PMID 23267084 (FUT8 "the only enzyme catalyzing a1,6-fucosylation"; up in NSCLC, so not blind).
#    Gu J, Isaji T. Specific sialylation of N-glycans and its novel regulatory mechanism. Glycoconj J. 2024;41(3):175-183. doi 10.1007/s10719-024-10157-8,
#    PMID 38958800 (ST6Gal1 a2,6; ST3Gal3, ST3Gal4, ST3Gal6 a2,3 on N-glycans).
# 5. Statistical controls (decision 4A; all on pairs swapped at random, i.e. the sign of each pair flipped with probability 0.5; 20 repeats per run).
#    a. Step level (script 13 pattern): one planted glycoform per site; four groups of m glycoforms (m = min(100, 2 x floor(0.9 x sites / 10))) get
#       +-0.16, 0.32, 0.58, 1.0 added to their raw pair values (half up, half down); steps are recomputed, so every step of a planted glycoform moves
#       (+shift as product, -shift as precursor). Zero group = up to 100 capable steps (se of the real test <= 0.08) at sites with nothing planted.
#       Power PASSED if median recovery at log2 1.0 >= 80% and median observed FDR <= 10% (false = calls outside the 0.58 and 1.0 steps). Null rule:
#       Changed share among steps with nothing planted <= 5% in every repeat. E1 (Equivalent among 0.58 and 1.0 steps <= 5% every repeat) and E2 (median
#       Equivalent in the zero group >= 80%; untested if the group has fewer than 50) as scripts 04, 05 and 13. 0.58 recovery and 0.16, 0.32 reported.
#       A step cannot carry two planted glycoforms (one per site), so there is no spill-over.
#    b. Type level (new): delta x (fucose count) added to every glycoform moves every +F step by exactly delta and no other step type (synthetic check c);
#       the same with the sialic acid count for +S. Conditions: none, F 0.16, F 0.32, S 0.16, S 0.32. PASSED if +F (and +S) at 0.32 is Shift_up or
#       Small_shift_up in >= 80% of repeats, and the share of non-planted type x repeat cells with any shift label is <= 5%. 0.16 reported.
#    Failures: step power failed -> Inconclusive becomes Inconclusive_test_not_sensitive; null failed -> Changed labels get "_null_failed"; E rules as
#    script 04 (final13 of SglyLUAD_13_helpers.R). Type power failed -> type Inconclusive becomes Inconclusive_test_not_sensitive; type null failed -> shift labels
#    get "_null_failed".
# 6. Scope (decision 5A): tumour vs normal only. Per-sample step-type scores are saved (results\tables\14_sample_scores.tsv) for script 15. Tables for
#    the composition network and the FUT8 scatter are saved; the figures are drawn in script 22.
# 7. Seeds: set A = step 23300000, type 23400000 (run twice: run1, run2; must be byte-identical); set B = step 23500000, type 23600000 (run once). Seed of
#    repeat r = base + r. Set A run1 decides; a different verdict in set B or run2 is reported as borderline and changes no label. Next free base 23700000.
# 8. Checks before any value is read: md5 of the 02 inputs and of SglyLUAD_13_helpers.R; limma defaults; synthetic checks (step builder against a slow loop;
#    protein and sample shifts cancel; delta x count plant; site-balanced mean against a slow loop; type labels; plant truth; Hodges-Lehmann); identity
#    guard on real data (steps from the protein-adjusted matrix = steps from the unadjusted matrix, < 1e-9); counts; capable set (se only); seed overlap.
#    Section 3 is computed twice in the same session and the tables compared by md5.
# 9. Every result is relative to the precursor at the same site (a ratio of two glycoforms). Interpretation of the step types: +F fucosylation, +S sialylation,
#    +H galactosylation or (at high-mannose sites) a mannose difference, +N a bisecting or new-antenna GlcNAc, +HN one more LacNAc antenna or extension; these
#    readings are compositional, not structural.
# PRESPEC-END

root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
ok1  <- file.path(root, "data/processed/14_section1_ok.txt")
fdec <- file.path(root, "results/tables/14_decisions.tsv")
fver <- file.path(root, "data/processed/14_controls_verdict.txt")
fres <- file.path(root, "data/processed/14_results_verdict.txt")

# ======================= SECTION 1: checks (no value printed) =======================
if (file.exists(ok1)) invisible(file.remove(ok1))
sink(file.path(root, "results/logs/14_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_14_helpers.R"))
  cat("SglyLUAD_14_step_map.R, section 1: checks\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\nR:", R.version.string, "\n")
  cat("limma", as.character(packageVersion("limma")), "\n")
  stopifnot(is.null(formals(limma::lmFit)$design), isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust))
  cat("Guard passed: lmFit design default NULL; eBayes trend = FALSE and robust = FALSE (same as scripts 03 to 05 and 13).\n")
  cat("md5 SglyLUAD_14_helpers.R:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_14_helpers.R"))), "\n")

  cat("\n--- synthetic checks (no real values) ---\n")
  synthetic_checks(); synthetic14()
  cat("Guard passed: the four checks of script 05 and the seven of script 14 (a to g).\n")

  cat("\n--- md5, inputs, steps ---\n")
  S <- setup14()
  cat(sprintf("Glycoforms passing the saved tumour vs normal filter: %d; glycoforms in tested steps: %d at %d sites; pairs needed per step: %d of %d\n",
              length(S$rU), S$n_glyco_steps, S$n_sites_steps, S$minp, ncol(S$D)))
  cat("Steps per type (built = both glycoforms pass the filter; tested = measured in enough pairs):\n"); print(S$counts, row.names = FALSE)
  cat("Tested subsets (descriptive rows later):\n"); print(S$sub_counts)
  cat("Planted group size m:", S$m, "\n")

  cat("\n--- identity guard: steps from the protein-adjusted matrix = steps from the unadjusted matrix (only the largest difference is printed) ---\n")
  print(identity14(S), row.names = FALSE)
  cat("Guard passed (largest difference < 1e-9).\n")

  cat("\n--- capable set: moderated se of the real step test (only se is used) ---\n")
  cp <- caps14(S); print(format(cp$table, digits = 3), row.names = FALSE)

  cat("\n--- seed check ---\n")
  cat("Guard passed:", check_seeds14(), "new seeds; no overlap with each other or with earlier bases; bases >= 100,000 apart.\n")

  cat("\n--- timing (seed 1 used only for timing) ---\n")
  invisible(gc(reset = TRUE))
  tS <- system.time(one_TS(S, cp$cap, S$m, 1L))[["elapsed"]]
  tT <- system.time(one_TT(S, 1L))[["elapsed"]]
  mem <- gc()
  cat(sprintf("One repeat: step-level %.1f s; type-level (5 conditions) %.1f s. Measured estimate for section 2: about %.1f minutes (three runs) plus the enzyme control.\n",
              tS, tT, 3 * N_REP * (tS + tT) / 60))
  cat(sprintf("Peak memory (max used, Mb): %.0f\n", sum(mem[, 6])))
  writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ok1)
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})

# ======================= SECTION 2: controls (statistical and enzyme), verdict =======================
sink(file.path(root, "results/logs/14_section2_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(ok1)) stop("Section 1 has not finished in this run. Section 2 does not start.")
  for (f in c(fdec, fver, fres)) if (file.exists(f)) invisible(file.remove(f))
  source(file.path(root, "scripts/SglyLUAD_14_helpers.R"))
  cat("SglyLUAD_14_step_map.R, section 2: controls\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  S <- setup14(); check_seeds14()
  cap <- caps14(S)$cap

  runs <- list(list(set = SETS14$A, run = "run1"), list(set = SETS14$A, run = "run2"), list(set = SETS14$B, run = "run1"))
  ctrl <- list()
  for (i in seq_along(runs)) {
    cat(sprintf("\n=== Controls, set %s %s (step base %d, type base %d) ===\n", runs[[i]]$set$name, runs[[i]]$run, runs[[i]]$set$S, runs[[i]]$set$T))
    ctrl[[i]] <- run_controls14(S, cap, runs[[i]]$set, runs[[i]]$run)
    cat("Step level:\n"); print(format(ctrl[[i]]$vs, digits = 3), row.names = FALSE)
    cat("Type level:\n"); print(format(ctrl[[i]]$vt, digits = 3), row.names = FALSE)
    for (f in ctrl[[i]]$files) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")
  }
  same <- sapply(1:4, function(j) unname(tools::md5sum(ctrl[[1]]$files[j])) == unname(tools::md5sum(ctrl[[2]]$files[j])))
  cat("\nSet A run1 and run2 byte-identical (step verdict, step repeats, type verdict, type repeats):", same, "\n")
  D <- decide14(ctrl[[1]], ctrl[[2]], ctrl[[3]])
  cat("\n--- Decisions used by section 3 (set A run1) ---\n"); print(format(D, digits = 3), row.names = FALSE)
  write.table(D, fdec, sep = "\t", quote = FALSE, row.names = FALSE)

  cat("\n=== Enzyme positive control (decision 3A; computed from real sample step values and proteins; step test results not yet computed) ===\n")
  ez <- enzyme14(S)
  cat("\nSpearman correlations (judged rows first; p one-sided for rho > 0):\n")
  C <- ez$cor; C <- C[order(!C$judged), ]; print(format(C, digits = 3), row.names = FALSE)
  cat("\nRank of the enzyme among all protein rows (1 = highest rho):\n"); print(ez$rank, row.names = FALSE)
  cat("\nTop 10 proteins by rho:\n"); print(ez$top, row.names = FALSE)
  cat("\nPartial Spearman adjusted for TSNet purity (tumours):\n"); print(format(ez$partial, digits = 3), row.names = FALSE)
  cat("\nTumour vs normal of the enzyme proteins (paired Wilcoxon on centred values; descriptive):\n"); print(format(ez$tvn, digits = 3), row.names = FALSE)
  cat(sprintf("\nFUT8 control (F0 to F1 step score against FUT8 protein, tumours and normals): %s\n", ez$fut8))
  cat(sprintf("Sialic acid control (S step score against ST6GAL1 %s, ST3GAL4 %s): %s\n", ez$sia_genes[["ST6GAL1"]], ez$sia_genes[["ST3GAL4"]], ez$sia))
  fs <- file.path(TB14, "14_sample_scores.tsv"); fc <- file.path(TB14, "14_enzyme_control.tsv"); fr <- file.path(TB14, "14_enzyme_rank.tsv")
  write.table(ez$scores, fs, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(ez$cor, fc, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(rbind(data.frame(kind = "rank", ez$rank, rho = NA, stringsAsFactors = FALSE)[, c("kind", "score", "group", "gene", "rank", "n", "pct", "rho")],
                    data.frame(kind = "top10", score = ez$top$score, group = ez$top$group, gene = ez$top$gene, rank = ez$top$rank, n = NA, pct = NA, rho = ez$top$rho)),
              fr, sep = "\t", quote = FALSE, row.names = FALSE)
  for (f in c(fs, fc, fr)) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")

  writeLines(c(paste0("setA_run1_run2_identical\t", all(same)),
               paste0("step_power\t", ifelse(D$power_pass, "PASSED", "FAILED")), paste0("step_null\t", ifelse(D$null_pass, "PASSED", "FAILED")),
               paste0("step_E\t", D$verdict_E), paste0("type_power\t", ifelse(D$tt_power_pass, "PASSED", "FAILED")),
               paste0("type_null\t", ifelse(D$tt_null_pass, "PASSED", "FAILED")), paste0("borderline\t", D$borderline),
               paste0("FUT8_control\t", ez$fut8), paste0("sialic_control\t", ez$sia)), fver)
  cat("md5 decisions:", unname(tools::md5sum(fdec)), "; md5 verdict:", unname(tools::md5sum(fver)), "\n")
  if (!all(same)) cat("*** WARNING: set A run1 and run2 differ. Section 3 will refuse to start. ***\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})

# ======================= SECTION 3: real result (labels fixed by section 2) =======================
sink(file.path(root, "results/logs/14_section3_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(fdec) || !file.exists(fver)) stop("Section 2 has not finished. Section 3 does not start.")
  vv <- readLines(fver)
  if (!any(vv == "setA_run1_run2_identical\tTRUE")) stop("Set A run1 and run2 of the controls are not byte-identical. A decision is needed before results are read.")
  source(file.path(root, "scripts/SglyLUAD_14_helpers.R"))
  cat("SglyLUAD_14_step_map.R, section 3: real result (added after the primary analysis)\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  d <- read.delim(fdec, stringsAsFactors = FALSE)
  for (cc in c("power_pass", "null_pass", "E1", "E2", "tt_power_pass", "tt_null_pass", "borderline")) d[[cc]] <- as.logical(d[[cc]])
  cat("Verdict applied:\n"); writeLines(paste0("  ", vv))
  S <- setup14()
  R <- real14(S, d, "run1")
  R2 <- real14(S, d, "check", dir = tempdir())
  same <- unname(tools::md5sum(R$files)) == unname(tools::md5sum(R2$files))
  cat("\nSection 3 computed twice in this session; tables byte-identical:", all(same), "\n")
  for (f in R$files) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")

  cat("\n--- Step level: final labels per type ---\n")
  print(format(R$types[R$types$row_kind == "type (judged)", c("type", "n_steps", "n_sites", "Changed_up", "Changed_down", "Equivalent", "Inconclusive", "other")]), row.names = FALSE)
  cat("\n--- Type level (pair = unit; site-balanced mean; Holm over five types) ---\n")
  print(format(R$types[, c("type", "row_kind", "n", "hl", "lo", "hi", "mean", "p", "p_holm", "p_tost", "p_tost_holm", "label_final")], digits = 3), row.names = FALSE)
  cat("\nSubset rows: Changed_up / Changed_down per subset\n")
  print(R$types[R$types$row_kind != "type (judged)", c("type", "n_steps", "n_sites", "Changed_up", "Changed_down", "Equivalent")], row.names = FALSE)
  cat(sprintf("\nSites with at least one tested step: %d; with a Changed step: %d\n", nrow(R$sites), sum(R$sites$Changed_up + R$sites$Changed_down > 0)))
  cat("\n--- Edges with the most Changed steps (composition network; top 15) ---\n")
  E <- R$edges; E$changed <- E$Changed_up + E$Changed_down
  print(format(head(E[order(-E$changed, -E$n_sites), ], 15), digits = 3), row.names = FALSE)
  cat("\nEnzyme reading of the step map (FUT8 control):", sub("^FUT8_control\t", "", grep("^FUT8_control", vv, value = TRUE)),
      "; sialic acid control:", sub("^sialic_control\t", "", grep("^sialic_control", vv, value = TRUE)), "\n")
  tj <- R$types[R$types$row_kind == "type (judged)", ]
  writeLines(c(paste0("tables_identical_twice\t", all(same)), paste0("type_", tj$type, "\t", tj$label_final),
               paste0("steps_", tj$type, "_up_down\t", tj$Changed_up, "/", tj$Changed_down)), fres)
  cat("md5 results verdict:", unname(tools::md5sum(fres)), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
