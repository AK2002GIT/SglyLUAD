# SglyLUAD_03_controls_B.R
# SglyLUAD (CPTAC LUAD site-level N-glycoproteomics, B + C)
# Written 2026-10-21. Finished scripts are never modified; new work takes the next free number.
# Job: positive controls P1 to P4 for question B, run and judged before any real tumour vs normal or subgroup result is read.
# Files: this script + SglyLUAD_03_helpers.R (constants and test functions; sourced by every section).
# Sections: 1 inputs, md5, pre-specification printout, limma check, guards, timing on shuffled data
#           2 P1 and P2    3 P3    4 P4   (sections 2 to 4 are added in later steps of after section 1 has run)
# Marked [assumed] = written without a cited source, guarded by a check in the code.
#
# PRESPEC-BEGIN
# PRE-SPECIFICATION for SglyLUAD_03_controls_B.R (2026-10-21). Fixed, decisions 1A, 2A, 3A, 4B, 5A.
# Written before any control was run and before any real tumour vs normal or subgroup result was read.
# 1. Inputs: 02_glyco_unadjusted.rds, 02_glyco_adjusted.rds, 02_filter_flags.rds, 02_sample_table.rds, 02_glyco_info.rds,
#    02_comparison_groups.tsv. md5 values are checked against the analysis plan; the script stops on a mismatch.
# 2. Paired test T (decision 1A). For each glycoform the tumour minus normal difference is taken over complete pairs only; limma
#    lmFit (intercept only) + eBayes (defaults, printed and guarded) on the differences; BH over the glycoforms that pass the D3
#    tumour vs normal filter for that matrix. Changed = FDR < 0.05 and |log2FC| >= 0.58 (up or down). The 9 tumour-only samples
#    are not used in tumour vs normal.
# 3. Unpaired test S (used in P4). Two-group limma on tumours (design: intercept + group 1 vs group 2), same BH and same Changed
#    rule. The D3 filter (>= 50% measured per group and >= 5 values per group) is applied again to every shuffled grouping.
# 4. P1 (published truth, unadjusted). Test T runs on all unadjusted glycoforms that pass the filter (the FDR needs all of them).
#    Only the POSTN N599 rows in the fucosylated-only and fucosylated + sialylated classes are printed or saved (decision 5A);
#    nothing else from this test is printed or saved. Passed if at least one of those rows is Changed-up. The adjusted result is
#    shown beside it and is not judged. Classes come from the F and S counts in the glycan field [assumed: F = fucose, S = sialic
#    acid]; the code checks that every glycan string fits N#H#F#S#G# and prints the count of rows that do not.
# 5. P2 (natural null). Each pair is swapped with probability 0.5 (= sign flip of that pair's difference), 20 repeats, then test T.
#    Calls = share of tested glycoforms labelled Changed. Passed only if every one of the 20 repeats has <= 5% calls. The median
#    call rate and the share of raw p < 0.05 are reported, not judged.
# 6. P3 (planted change). After a swap as in P2, 200 glycoforms are drawn at random from the tested set, 100 up and 100 down; the
#    shift (log2 1.0 strong, 0.58 weak) is added to the tumour-labelled value of every pair. Recovery = share of the 200 labelled
#    Changed in the planted direction. Observed FDR = share of all Changed calls that are not planted glycoforms. Strong passes if,
#    over 20 repeats, the median recovery >= 80% and the median observed FDR <= 10%. Weak is reported, not judged (the weak shift
#    sits on the 0.58 cutoff, so about half of those glycoforms are expected to fall below it).
# 7. P4 (subgroup power, decision 4B). For the real group sizes of nine comparisons (EGFR 38/72, KRAS 33/77, C1 31/79, C2 13/97,
#    C3 30/80, C4 36/74, STK11 20/90, KEAP1 12/98, stage 46/30): n1 + n2 tumours are drawn at random from the 110 and split at
#    random; 200 glycoforms get the planted shift in group 1 (100 up, 100 down); test S; 20 repeats. Pass rule = the strong-level
#    rule of P3. A comparison that passes is labelled "Test can answer"; otherwise "Inconclusive, test not sensitive". The
#    covariate-adjusted sensitivity models and the complete-case sizes (for example 9/93) are not tested here; this is a limit.
# 8. Matrices (decision 2A). P2, P3 and P4 are judged on the protein-adjusted matrix, the unadjusted result shown beside it.
#    P1 is judged on the unadjusted matrix.
# 9. Seeds and repeats (decision 3A). Seed set before every random step as base seed + repeat number (P4: + 1000 x comparison
#    number). Base seed 20261021 run twice, 20261022 run once; differences reported.
# 10. Sections as listed above. The run time stated is the measured one (section 1 times one run of test T and one of test S).
# 11. If a control fails, the result it guards is labelled "Inconclusive, test not sensitive". The pipeline is not changed until a decision
#    decides, and any change is a dated amendment called post hoc.
# PRESPEC-END

# ======================================================================================
# SECTION 1: inputs, md5, constants, limma check, guards, timing on shuffled data
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/03_section1_inputs_limma_timing.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  source(file.path(root, "scripts/SglyLUAD_03_helpers.R"))
  cat("SglyLUAD_03_controls_B.R, section 1: inputs, md5, constants, limma check, guards, timing on shuffled data\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "\n\n")

  # ---- md5 of the 02_ outputs (expected values from the end of the analysis plan) ----
  cat("--- md5 of 02_ outputs (expected values from the analysis plan) ---\n")
  md5_expected <- c("02_glyco_unadjusted.rds"   = "30679483098f084655b6547e317d77b8",
                    "02_glyco_adjusted.rds"     = "c02cd5c6e91c64b4708c2cfc4e069e66",
                    "02_filter_flags.rds"       = "d4171e2c11a1214ac7464cbb4fd0152b",
                    "02_site_table.tsv"         = "d695fdd006f2cffb35641c62634f72ac",
                    "02_sample_table.tsv"       = "be5ab6e8e8e215f965e11589024049ad",
                    "02_comparison_groups.tsv"  = "46fbeffe912179e487a1a7cbd5270ac6")
  o <- unname(tools::md5sum(file.path(PROC, names(md5_expected))))
  print(data.frame(file = names(md5_expected), observed = o, expected = unname(md5_expected), match = o == unname(md5_expected)), row.names = FALSE)
  if (!all(o == unname(md5_expected))) stop("At least one md5 differs from the analysis plan. Stopping before any test.")

  # ---- constants in force ----
  cat("\n--- constants in force (from SglyLUAD_03_helpers.R; they are the pre-specification values) ---\n")
  cat("Seeds: main", SEED_MAIN, "(run twice); other", SEED_ALT, "(run once)\n")
  cat("Repeats per control:", N_REP, "; planted glycoforms:", N_PLANT, "(half up, half down); planted shifts (log2):",
      paste(names(SHIFTS), SHIFTS, collapse = ", "), "\n")
  cat("Changed = FDR <", FDR_CUT, "and |log2FC| >=", LFC_CUT, "; D3 filter: >=", MIN_FRAC * 100, "% measured per group and >=", MIN_N, "values\n")
  cat("P2 passes if every repeat has <=", P2_MAX_CALL * 100, "% calls; P3/P4 strong passes if median recovery >=", P3_MIN_RECOVERY * 100,
      "% and median observed FDR <=", P3_MAX_FDR * 100, "%\n")
  cat("P4 group sizes:\n"); print(data.frame(comparison = rownames(P4_SIZES), n1 = P4_SIZES[, 1], n2 = P4_SIZES[, 2]), row.names = FALSE)

  # ---- limma: version, arguments, code of the functions used (analysis plan rule 6) ----
  cat("\n--- limma ---\n")
  if (!requireNamespace("limma", quietly = TRUE)) {
    stop("Package limma is not installed. In the R console run: install.packages(\"BiocManager\") and then BiocManager::install(\"limma\")")
  }
  cat("limma version:", as.character(utils::packageVersion("limma")), "\n")
  cat("\nArguments (with defaults) of the functions used:\n")
  print(args(limma::lmFit)); print(args(limma::eBayes)); print(args(limma::squeezeVar)); print(args(stats::p.adjust))
  stopifnot(is.null(formals(limma::lmFit)$design), isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust))
  cat("\nGuard passed: lmFit design default is NULL (intercept only); eBayes trend = FALSE and robust = FALSE.\n")
  cat("\nCode of limma::eBayes:\n");    print(limma::eBayes)
  cat("\nCode of limma::squeezeVar:\n"); print(limma::squeezeVar)
  cat("\nCode of limma::lmFit:\n");     print(limma::lmFit)

  # ---- inputs and guards ----
  cat("\n--- inputs and guards ---\n")
  inp <- load_inputs()
  stopifnot(nrow(inp$U) == 97963L, ncol(inp$U) == 211L, length(inp$tum) == 110L)
  cat("Glycoform matrix:", fmt(nrow(inp$U)), "rows x", ncol(inp$U), "samples; tumours:", length(inp$tum), "; complete pairs:", length(inp$tc), "\n")
  cat("Glycoforms tested in tumour vs normal: unadjusted", fmt(length(inp$rU)), "; adjusted", fmt(length(inp$rA)), "\n")
  # guard: the filter function in SglyLUAD_03_helpers.R reproduces the flags saved by script 02
  pu <- pass_group(inp$obsU, inp$tc) & pass_group(inp$obsU, inp$nc)
  pa <- pass_group(inp$obsA, inp$tc) & pass_group(inp$obsA, inp$nc)
  stopifnot(identical(unname(pu), unname(inp$flags$TvN__pass_unadj)), identical(unname(pa), unname(inp$flags$TvN__pass_adj)))
  cat("Guard passed: pass_group() reproduces the saved tumour vs normal filter flags (unadjusted and adjusted).\n")
  grp <- read.delim(file.path(PROC, "02_comparison_groups.tsv"), check.names = FALSE, na.strings = "")
  stopifnot(identical(grp$key, inp$st$key))
  e1 <- which(grp$EGFR %in% 1); e2 <- which(grp$EGFR %in% 2)
  stopifnot(identical(unname(pass_group(inp$obsA, e1) & pass_group(inp$obsA, e2)), unname(inp$flags$EGFR__pass_adj)),
            identical(unname(pass_group(inp$obsU, e1) & pass_group(inp$obsU, e2)), unname(inp$flags$EGFR__pass_unadj)))
  cat("Guard passed: pass_group() reproduces the saved EGFR filter flags (unpaired case), group sizes", length(e1), "and", length(e2), "\n")
  # guard: glycan strings and the POSTN N599 rows P1 needs [assumed: F = fucose, S = sialic acid]
  info <- inp$info
  cat("Glycan strings not fitting N#H#F#S#G#:", sum(info$gclass == "unparsed"), "\n")
  stopifnot(sum(info$gclass == "unparsed") == 0L)
  cat("Glycan class counts:\n"); print(table(info$gclass))
  pn <- which(info$gene == "POSTN" & info$site == 599L)
  need <- pn[info$gclass[pn] %in% c("fuc_only", "fuc_sia")]
  cat("POSTN N599 rows:", length(pn), "; in the two classes P1 needs:", length(need), "; of those passing the tumour vs normal filter: unadjusted",
      sum(inp$flags$TvN__pass_unadj[need]), ", adjusted", sum(inp$flags$TvN__pass_adj[need]), "\n")
  stopifnot(length(pn) == 121L, length(need) == 91L, sum(inp$flags$TvN__pass_unadj[need]) == 20L)
  cat("Guard passed: POSTN N599 rows match the analysis plan (121 rows, 91 in the needed classes, 20 pass the filter).\n")

  # ---- timing on shuffled data: one run of test T (swap + planting) and one of test S (random groups 38/72 + planting) ----
  cat("\n--- timing on shuffled data (adjusted matrix, strong shift, seed", SEED_MAIN, "; results of these runs are not printed) ---\n")
  invisible(gc(reset = TRUE))
  tT <- system.time(rT <- one_P3(inp$DA, SEED_MAIN, SHIFTS[["strong"]]))[["elapsed"]]
  tS <- system.time(rS <- one_P4(inp$A, inp$obsA, inp$tum, 38, 72, SEED_MAIN, SHIFTS[["strong"]]))[["elapsed"]]
  mem <- gc()
  cat(sprintf("Test T run: %.1f s (%s glycoforms tested). Test S run incl. filter: %.1f s (%s glycoforms tested).\n",
              tT, fmt(rT[["n_tested"]]), tS, fmt(rS[["n_tested"]])))
  cat(sprintf("Peak memory in R during these runs: %.0f Mb\n", sum(mem[, 6])))
  nT <- 2 + 2 * N_REP + 2 * length(SHIFTS) * N_REP          # P1 (2 matrices) + P2 + P3
  nS <- nrow(P4_SIZES) * length(SHIFTS) * 2 * N_REP         # P4: comparisons x shifts x matrices x repeats
  cat(sprintf("Extrapolated from these two single runs: %d test T runs + %d test S runs = about %.0f minutes per full run of the script;\n",
              nT, nS, (nT * tT + nS * tS) / 60))
  cat(sprintf("the pre-specified three full runs (seed %d twice, seed %d once) = about %.0f minutes. This is an extrapolation, not a measurement of the full run.\n",
              SEED_MAIN, SEED_ALT, 3 * (nT * tT + nS * tS) / 60))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: P1 (POSTN N599, published truth) and P2 (natural null: labels swapped within pairs)
# Before running: SEED_BASE can be set in the console (20261021 for the main run, 20261022 for the other seed) and
# RUN_TAG ("run1", "run2" ...). If they are not set, SEED_BASE = 20261021 and RUN_TAG = "run1".
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "scripts/SglyLUAD_03_helpers.R"))
if (!exists("SEED_BASE")) SEED_BASE <- SEED_MAIN
if (!exists("RUN_TAG"))   RUN_TAG <- "run1"
sink(file.path(root, sprintf("results/logs/03_section2_P1_P2_seed%d_%s.txt", SEED_BASE, RUN_TAG)), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  cat("SglyLUAD_03_controls_B.R, section 2: P1 (POSTN N599) and P2 (labels swapped within pairs)\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; SEED_BASE =", SEED_BASE, "; RUN_TAG =", RUN_TAG, "\n")
  stopifnot(SEED_BASE %in% c(SEED_MAIN, SEED_ALT))      # only the two pre-specified seeds
  stopifnot(isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust), is.null(formals(limma::lmFit)$design))
  cat("limma version:", as.character(utils::packageVersion("limma")), "\n\n")
  inp <- load_inputs()

  # ---------------- P1 ----------------
  cat("--- P1: POSTN N599, published truth (analysis plan section 6; not blind: POSTN N599 up in tumours is already published) ---\n")
  cat("Test T (paired limma on complete pairs) on all glycoforms that pass the tumour vs normal filter, unadjusted and adjusted.\n")
  cat("Only the POSTN N599 rows in the fucosylated-only and fucosylated + sialylated classes are printed or saved.\n")
  cat("[assumed] classes read from the F and S counts: F = fucose, S = sialic acid (not stated in the data files; see the Notebook paper).\n\n")
  info <- inp$info
  pn   <- which(info$gene == "POSTN" & info$site == 599L)
  need <- pn[info$gclass[pn] %in% c("fuc_only", "fuc_sia")]
  stopifnot(length(need) == 91L)
  resU <- test_T(inp$DU); labU <- call_label(resU)
  resA <- test_T(inp$DA); labA <- call_label(resA)
  stopifnot(nrow(resU) == length(inp$rU), nrow(resA) == length(inp$rA))
  pu <- match(need, inp$rU); pa <- match(need, inp$rA)
  tested <- !is.na(pu)
  stopifnot(sum(tested) == 20L)
  p1 <- data.frame(id = info$id[need][tested], class = info$gclass[need][tested],
                   unadj_log2FC = round(resU$logFC[pu[tested]], 3), unadj_fdr = signif(resU$fdr[pu[tested]], 3), unadj_label = labU[pu[tested]],
                   adj_log2FC = round(resA$logFC[pa[tested]], 3), adj_fdr = signif(resA$fdr[pa[tested]], 3), adj_label = labA[pa[tested]],
                   stringsAsFactors = FALSE)
  print(p1, row.names = FALSE)
  write.table(p1, file.path(root, sprintf("results/tables/03_P1_POSTN_N599_seed%d_%s.tsv", SEED_BASE, RUN_TAG)), sep = "\t", quote = FALSE, row.names = FALSE)
  p1_pass <- any(p1$unadj_label == "up")
  cat("\nP1 judged on the unadjusted matrix (at least one of the", nrow(p1), "tested POSTN N599 rows in the two classes is Changed-up):",
      if (p1_pass) "PASSED" else "FAILED", "\n")
  cat("Adjusted result shown beside it, not judged: Changed-up rows =", sum(p1$adj_label == "up"), "of", sum(!is.na(pa)), "tested\n")
  if (!p1_pass) cat("P1 failed: the tumour vs normal result is to be labelled 'Inconclusive, test not sensitive' until a decision is made. Nothing is changed in the pipeline.\n")
  rm(resU, resA, labU, labA); invisible(gc())

  # ---------------- P2 ----------------
  cat("\n--- P2: tumour/normal labels swapped at random inside each pair,", N_REP, "repeats per matrix (seed = SEED_BASE + repeat number) ---\n")
  out <- NULL
  for (mat in c("adjusted", "unadjusted")) {
    D <- if (mat == "adjusted") inp$DA else inp$DU
    for (r in seq_len(N_REP)) {
      v <- one_P2(D, SEED_BASE + r)
      out <- rbind(out, data.frame(matrix = mat, rep = r, n_tested = v[["n_tested"]], call_rate = v[["call_rate"]], p05_rate = v[["p05_rate"]]))
    }
    cat("  finished", mat, "\n")
  }
  write.table(out, file.path(root, sprintf("results/tables/03_P2_seed%d_%s.tsv", SEED_BASE, RUN_TAG)), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\nPer repeat (call_rate = share of tested glycoforms labelled Changed; p05_rate = share with raw p < 0.05):\n")
  o <- out; o$call_rate <- round(100 * o$call_rate, 3); o$p05_rate <- round(100 * o$p05_rate, 2)
  names(o)[4:5] <- c("call_rate_pct", "p05_rate_pct")
  print(o, row.names = FALSE)
  cat("\nSummary (percent of tested glycoforms):\n")
  sm <- do.call(rbind, lapply(c("adjusted", "unadjusted"), function(mat) {
    z <- out[out$matrix == mat, ]
    data.frame(matrix = mat, judged = ifelse(mat == "adjusted", "yes", "no, shown beside"),
               call_median_pct = round(100 * median(z$call_rate), 3), call_max_pct = round(100 * max(z$call_rate), 3),
               p05_median_pct = round(100 * median(z$p05_rate), 2), p05_min_pct = round(100 * min(z$p05_rate), 2), p05_max_pct = round(100 * max(z$p05_rate), 2))
  }))
  print(sm, row.names = FALSE)
  p2_pass <- judge_P2(out$call_rate[out$matrix == "adjusted"])
  cat("\nP2 judged on the adjusted matrix (every repeat <=", P2_MAX_CALL * 100, "% calls):", if (p2_pass) "PASSED" else "FAILED", "\n")
  cat("Unadjusted for comparison (not judged): every repeat <=", P2_MAX_CALL * 100, "% calls:", judge_P2(out$call_rate[out$matrix == "unadjusted"]), "\n")
  if (!p2_pass) cat("P2 failed: the tumour vs normal result is to be labelled 'Inconclusive, test not sensitive' until a decision is made. Nothing is changed in the pipeline.\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----

# ======================================================================================
# SECTION 3: P3 (planted change in label-swapped pairs, strong log2 1.0 and weak log2 0.58)
# Before running: SEED_BASE (20261021 or 20261022) and RUN_TAG can be set in the console; defaults 20261021 and "run1".
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "scripts/SglyLUAD_03_helpers.R"))
if (!exists("SEED_BASE")) SEED_BASE <- SEED_MAIN
if (!exists("RUN_TAG"))   RUN_TAG <- "run1"
sink(file.path(root, sprintf("results/logs/03_section3_P3_seed%d_%s.txt", SEED_BASE, RUN_TAG)), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  cat("SglyLUAD_03_controls_B.R, section 3: P3 (planted change after random label swap inside pairs)\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; SEED_BASE =", SEED_BASE, "; RUN_TAG =", RUN_TAG, "\n")
  stopifnot(SEED_BASE %in% c(SEED_MAIN, SEED_ALT))
  stopifnot(isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust), is.null(formals(limma::lmFit)$design))
  cat("limma version:", as.character(utils::packageVersion("limma")), "\n")
  cat("Per repeat: swap each pair with probability 0.5, draw", N_PLANT, "glycoforms (", N_PLANT / 2, "up,", N_PLANT / 2, "down), add the shift to the tumour-labelled value of every pair, test T.\n")
  cat("Recovery = share of the planted glycoforms labelled Changed in the planted direction; observed FDR = share of all Changed calls that are not planted glycoforms.\n\n")
  inp <- load_inputs()

  out <- NULL
  for (mat in c("adjusted", "unadjusted")) {
    D <- if (mat == "adjusted") inp$DA else inp$DU
    for (sh in names(SHIFTS)) {
      for (r in seq_len(N_REP)) {
        v <- one_P3(D, SEED_BASE + r, SHIFTS[[sh]])
        out <- rbind(out, data.frame(matrix = mat, shift = sh, rep = r, n_tested = v[["n_tested"]],
                                     recovery = v[["recovery"]], obs_fdr = v[["obs_fdr"]], n_calls = v[["n_calls"]]))
      }
      cat("  finished", mat, sh, "\n")
    }
  }
  write.table(out, file.path(root, sprintf("results/tables/03_P3_seed%d_%s.tsv", SEED_BASE, RUN_TAG)), sep = "\t", quote = FALSE, row.names = FALSE)

  cat("\nSummary over", N_REP, "repeats (percent):\n")
  sm <- NULL
  for (mat in c("adjusted", "unadjusted")) for (sh in names(SHIFTS)) {
    z <- out[out$matrix == mat & out$shift == sh, ]
    sm <- rbind(sm, data.frame(matrix = mat, shift = sh, log2_shift = SHIFTS[[sh]],
      judged = ifelse(mat == "adjusted" & sh == "strong", "yes", ifelse(sh == "weak", "no, reported", "no, shown beside")),
      recovery_median = round(100 * median(z$recovery), 1), recovery_min = round(100 * min(z$recovery), 1), recovery_max = round(100 * max(z$recovery), 1),
      obs_fdr_median = round(100 * median(z$obs_fdr), 1), obs_fdr_max = round(100 * max(z$obs_fdr), 1), calls_median = median(z$n_calls)))
  }
  print(sm, row.names = FALSE)
  za <- out[out$matrix == "adjusted" & out$shift == "strong", ]
  p3_pass <- judge_P3(za$recovery, za$obs_fdr)
  cat("\nP3 judged on the adjusted matrix, strong level (median recovery >=", P3_MIN_RECOVERY * 100, "% and median observed FDR <=", P3_MAX_FDR * 100, "%):",
      if (p3_pass) "PASSED" else "FAILED", "\n")
  zu <- out[out$matrix == "unadjusted" & out$shift == "strong", ]
  cat("Unadjusted strong level for comparison (not judged): rule met:", judge_P3(zu$recovery, zu$obs_fdr), "\n")
  cat("Weak level (log2 0.58) is reported, not judged; the shift sits on the 0.58 cutoff.\n")
  if (!p3_pass) cat("P3 failed: the tumour vs normal result is to be labelled 'Inconclusive, test not sensitive' until a decision is made. Nothing is changed in the pipeline.\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----

# ======================================================================================
# SECTION 4: P4 (subgroup power: random tumour groups of the real sizes, planted change, unpaired test S)
# Before running: SEED_BASE (20261021 or 20261022) and RUN_TAG can be set in the console; defaults 20261021 and "run1".
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "scripts/SglyLUAD_03_helpers.R"))
if (!exists("SEED_BASE")) SEED_BASE <- SEED_MAIN
if (!exists("RUN_TAG"))   RUN_TAG <- "run1"
sink(file.path(root, sprintf("results/logs/03_section4_P4_seed%d_%s.txt", SEED_BASE, RUN_TAG)), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  cat("SglyLUAD_03_controls_B.R, section 4: P4 (subgroup power at the real group sizes)\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; SEED_BASE =", SEED_BASE, "; RUN_TAG =", RUN_TAG, "\n")
  stopifnot(SEED_BASE %in% c(SEED_MAIN, SEED_ALT))
  stopifnot(isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust), is.null(formals(limma::lmFit)$design))
  cat("limma version:", as.character(utils::packageVersion("limma")), "\n")
  cat("Per repeat: draw n1 + n2 tumours at random from the", 110, "tumours, split at random, re-apply the D3 filter to the two groups, plant the shift in group 1\n")
  cat("for", N_PLANT, "random glycoforms (", N_PLANT / 2, "up,", N_PLANT / 2, "down), unpaired limma, same Changed rule. Seed = SEED_BASE + 1000 x comparison number + repeat number.\n\n")
  inp <- load_inputs()
  stopifnot(length(inp$tum) == 110L)

  out <- NULL
  for (ci in seq_len(nrow(P4_SIZES))) {
    cmpname <- rownames(P4_SIZES)[ci]; n1 <- P4_SIZES[ci, 1]; n2 <- P4_SIZES[ci, 2]
    for (mat in c("adjusted", "unadjusted")) {
      M <- if (mat == "adjusted") inp$A else inp$U
      OBS <- if (mat == "adjusted") inp$obsA else inp$obsU
      for (sh in names(SHIFTS)) {
        for (r in seq_len(N_REP)) {
          v <- one_P4(M, OBS, inp$tum, n1, n2, SEED_BASE + 1000 * ci + r, SHIFTS[[sh]])
          out <- rbind(out, data.frame(comparison = cmpname, n1 = n1, n2 = n2, matrix = mat, shift = sh, rep = r,
                                       n_tested = v[["n_tested"]], recovery = v[["recovery"]], obs_fdr = v[["obs_fdr"]], n_calls = v[["n_calls"]]))
        }
      }
    }
    cat("  finished", cmpname, sprintf("(%d/%d), elapsed %.1f minutes\n", n1, n2, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  write.table(out, file.path(root, sprintf("results/tables/03_P4_seed%d_%s.tsv", SEED_BASE, RUN_TAG)), sep = "\t", quote = FALSE, row.names = FALSE)

  cat("\nSummary over", N_REP, "repeats (percent; judged = adjusted matrix, strong level):\n")
  sm <- NULL
  for (cmpname in rownames(P4_SIZES)) for (mat in c("adjusted", "unadjusted")) for (sh in names(SHIFTS)) {
    z <- out[out$comparison == cmpname & out$matrix == mat & out$shift == sh, ]
    sm <- rbind(sm, data.frame(comparison = cmpname, n1 = z$n1[1], n2 = z$n2[1], matrix = mat, shift = sh,
      tested_median = median(z$n_tested), recovery_median = round(100 * median(z$recovery), 1), recovery_min = round(100 * min(z$recovery), 1),
      obs_fdr_median = round(100 * median(z$obs_fdr), 1), obs_fdr_max = round(100 * max(z$obs_fdr), 1)))
  }
  print(sm, row.names = FALSE)

  cat("\nLabels (judged on the adjusted matrix, strong level; rule: median recovery >=", P3_MIN_RECOVERY * 100, "% and median observed FDR <=", P3_MAX_FDR * 100, "%):\n")
  lab <- NULL
  for (cmpname in rownames(P4_SIZES)) {
    za <- out[out$comparison == cmpname & out$matrix == "adjusted" & out$shift == "strong", ]
    zu <- out[out$comparison == cmpname & out$matrix == "unadjusted" & out$shift == "strong", ]
    lab <- rbind(lab, data.frame(comparison = cmpname, n1 = za$n1[1], n2 = za$n2[1],
      adjusted_recovery_median_pct = round(100 * median(za$recovery), 1), adjusted_obs_fdr_median_pct = round(100 * median(za$obs_fdr), 1),
      label = if (judge_P3(za$recovery, za$obs_fdr)) "Test can answer" else "Inconclusive, test not sensitive",
      unadjusted_shown_beside = if (judge_P3(zu$recovery, zu$obs_fdr)) "rule met" else "rule not met"))
  }
  print(lab, row.names = FALSE)
  cat("\nNot covered by P4: the covariate-adjusted sensitivity models and the complete-case sizes (for example 9/93). State as a limit.\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 4 ----\n")
}, error = function(e) {
  cat("\nERROR in section 4:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 4 ----
