# SglyLUAD_04_tumour_vs_normal.R   SglyLUAD. Written 2026-10-22.
# Files: this script + SglyLUAD_04_helpers.R (constants, TOST test, labels, control E, site table; sourced by every section) + SglyLUAD_03_helpers.R (unchanged).
# Sections: 1 inputs, md5, TOST guards, capable set (se only), seed check, timing
#           2 control E (Equivalent): set SEED_BASE and RUN_TAG in the console first (20400000L "run1", 20400000L "run2", 20500000L "run1")
#           3 real tumour vs normal result: set RUN_TAG ("run1", then "run2" to check the tables are byte-identical). Run ONLY after the
#             section 2 verdict has been read.
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_04_tumour_vs_normal.R (2026-10-22). Fixed 2026-10-22 (decisions 1A [resolved by Zhang et al. 2025,
# Methods], 2A, 3 as proposed). Written before any Equivalent label was computed and before any real tumour vs normal effect was read.
# 1. Inputs: load_inputs() from SglyLUAD_03_helpers.R (unchanged; md5 checked). md5 of the six 02_ outputs checked against the analysis plan.
# 2. Test TOST: limma lmFit + eBayes on the pair differences (as test_T). b = coefficient; se = sqrt(s2.post) * stdev.unscaled; df = df.total
#    [assumed: limma object names]. p_low = P(t > (b + 0.32)/se); p_high = P(t < (b - 0.32)/se); p_TOST = max; BH over all tested glycoforms.
#    Margin 0.32 (log2; 1.25-fold, D3). Guard: b / se / df must reproduce limma's own t and two-sided p (tolerance 1e-8), else stop.
# 3. Labels: Changed (FDR < 0.05 and |log2FC| >= 0.58) first; then Equivalent (TOST FDR < 0.05); else Inconclusive. Stop if a glycoform is both.
# 4. Control E: label-swapped pairs as in P2, 20 repeats, adjusted matrix judged, unadjusted beside. Disjoint random groups of 100 glycoforms get
#    log2 shifts 0.16, 0.32, 0.58, 1.0 (half up, half down; added to the tumour-labelled value of every pair, as in P3). The shift-0 group (100
#    glycoforms, nothing added) is drawn from the capable set.
# 5. Capable set: tested glycoforms whose moderated se of the real paired mean difference is <= 0.08 (formula: about 80% power for a true
#    difference of 0 at a BH-adjusted level near 0.01 to 0.02). Only se is printed from real data in section 1 (quantiles); no log2FC, no p.
# 6. Judged. E1: among the 200 glycoforms planted at 0.58 and 1.0, share labelled Equivalent <= 5% in every repeat. E2: median over the 20
#    repeats of the share labelled Equivalent in the shift-0 group >= 80%. If the capable set has < 50 glycoforms E2 is not judged and
#    Equivalent is labelled untested.
# 7. Reported, not judged: shares Equivalent / Changed / Inconclusive in every planted group (including 0.16 and 0.32); Equivalent share among
#    all unplanted glycoforms; size of the capable set as a share of the tested glycoforms.
# 8. Seeds: seed = base + repeat number (1..20). Base 20400000 run twice (run1, run2), base 20500000 run once. The code stops if any seed
#    overlaps 20261021, 20261022 or 20300000 (each + 0..40) or the other new base. Differences between runs are reported.
# 9. If a control fails: E2 failed -> Inconclusive glycoforms are labelled "Inconclusive, test not sensitive" (Equivalent calls stay, E1 passed);
#    E1 failed -> no Equivalent label reported; E2 untested -> Equivalent calls labelled untested. The adjusted verdict is applied to both
#    matrices; the unadjusted verdict is printed beside it. The pipeline is not changed until a decision is made; any change is a dated post hoc amendment.
# 10. Real result (section 3): test T / TOST on complete pairs, unadjusted and adjusted side by side (merged by glycoform id; glycoforms with
#    no protein row: unadjusted only, flagged "protein missing"). Printed: counts of Changed-up, Changed-down, Equivalent, Inconclusive per
#    matrix, by glycan class (F and S counts, as in Zhang et al. 2025 Methods), and the overlap between matrices. Saved: glycoform tables and
#    a site table per matrix (Simes p of the glycoform p-values, BH over sites, largest |log2FC| per site) for C. Section 3 has no random
#    step; a second run must give byte-identical tables. Section 3 is run only after the section 2 verdict has been seen.
# 11. Logs: results\logs\04_section<k>_...; tables: results\tables\04_...; each log ends with "# ---- END OF SECTION k ----".
# PRESPEC-END

# ======================================================================================
# SECTION 1: inputs, md5, TOST guards, capable set (se only), seed check, timing
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/04_section1_inputs_tost_guard_timing.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  source(file.path(root, "scripts/SglyLUAD_04_helpers.R"))
  cat("SglyLUAD_04_tumour_vs_normal.R, section 1: inputs, md5, TOST guards, capable set (se only), seed check, timing\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "\n")
  cat("SglyLUAD_03_helpers.R md5 checked in SglyLUAD_04_helpers.R: matches", H3_MD5, "\n\n")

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

  cat("\n--- constants (pre-specification) ---\n")
  cat("Changed: FDR <", FDR_CUT, "and |log2FC| >=", LFC_CUT, "; Equivalent margin +-", DELTA, "(TOST, BH FDR <", FDR_CUT, ")\n")
  cat("Control E: N_REP =", N_REP, "; group size", N_E_GROUP, "; planted shifts", paste(E_SHIFTS, collapse = ", "), "and 0 (capable set)\n")
  cat("Capable set: se <=", SE_CAP, "; E2 judged only if >=", MIN_CAPABLE, "capable glycoforms; E1: every repeat <=", E1_MAX * 100,
      "%; E2: median >=", E2_MIN * 100, "%\n")
  cat("Seed bases:", E_SEED_MAIN, "(run twice),", E_SEED_ALT, "(run once)\n")

  cat("\n--- limma ---\n")
  if (!requireNamespace("limma", quietly = TRUE)) stop("Package limma is not installed.")
  cat("limma version:", as.character(utils::packageVersion("limma")), "\n")
  stopifnot(is.null(formals(limma::lmFit)$design), isFALSE(formals(limma::eBayes)$trend), isFALSE(formals(limma::eBayes)$robust))
  cat("Guard passed: lmFit design default NULL; eBayes trend = FALSE and robust = FALSE (same as script 03).\n")

  cat("\n--- TOST logic test on synthetic data (no real values) ---\n")
  set.seed(1L)
  nS <- 80L
  Ds <- rbind(matrix(rnorm(20 * nS, 0, 0.2), nrow = 20), matrix(rnorm(20 * nS, 1.0, 0.2), nrow = 20), matrix(rnorm(20 * nS, 0, 3), nrow = 20))
  labS <- lab3(test_TOST(Ds))
  grpS <- factor(rep(c("true 0, small noise", "true 1.0, small noise", "true 0, large noise"), each = 20),
                 levels = c("true 0, small noise", "true 1.0, small noise", "true 0, large noise"))
  print(table(grpS, factor(labS, levels = c("Changed_up", "Changed_down", "Equivalent", "Inconclusive"))))
  stopifnot(sum(labS[1:20] == "Equivalent") >= 18, sum(labS[21:40] == "Changed_up") >= 18,
            sum(labS[41:60] == "Equivalent") == 0, sum(labS[41:60] %in% c("Changed_up", "Changed_down")) <= 2)
  cat("Guard passed: the TOST/label code behaves as expected on synthetic data, and b / se / df reproduce limma's own t and p (checked in every call).\n")

  cat("\n--- inputs and guards ---\n")
  inp <- load_inputs()
  stopifnot(length(inp$rU) == 8376L, length(inp$rA) == 7868L, length(inp$tc) == 101L)
  cat("Tested glycoforms (tumour vs normal filter): unadjusted", fmt(length(inp$rU)), "; adjusted", fmt(length(inp$rA)), "; pairs 101\n")

  cat("\n--- capable set: moderated se of the real paired mean difference (only se is used; no log2FC and no p-value is printed) ---\n")
  for (nm in c("adjusted", "unadjusted")) {
    D <- if (nm == "adjusted") inp$DA else inp$DU
    se <- test_TOST(D)$se
    q <- quantile(se, c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.99))
    cat(sprintf("%s: n tested %s; se quantiles (1,5,10,25,50,75,90,99%%): %s\n", nm, fmt(length(se)), paste(sprintf("%.3f", q), collapse = " ")))
    cat(sprintf("%s: capable set (se <= %.2f) = %s glycoforms (%.1f%% of tested); E2 %s\n", nm, SE_CAP, fmt(sum(se <= SE_CAP)),
                100 * mean(se <= SE_CAP), ifelse(sum(se <= SE_CAP) >= MIN_CAPABLE, "can be judged", "cannot be judged (untested)")))
    rm(se)
  }

  cat("\n--- seed check ---\n")
  earlier <- as.vector(outer(EARLIER_BASES, 0:40, "+"))
  sA <- E_SEED_MAIN + seq_len(N_REP); sB <- E_SEED_ALT + seq_len(N_REP)
  stopifnot(!any(sA %in% earlier), !any(sB %in% earlier), !any(sA %in% sB), abs(E_SEED_MAIN - E_SEED_ALT) >= 100000L)
  cat("Guard passed: the", N_REP, "seeds of each new base overlap neither the earlier seeds (20261021, 20261022, 20300000 + 0..40) nor each other.\n")

  cat("\n--- timing on label-swapped data ---\n")
  set.seed(E_SEED_MAIN)
  sg <- sample(c(-1, 1), ncol(inp$DA), replace = TRUE)
  invisible(gc(reset = TRUE))
  tA <- system.time(test_TOST(sweep(inp$DA, 2, sg, "*")))[["elapsed"]]
  tU <- system.time(test_TOST(sweep(inp$DU, 2, sg, "*")))[["elapsed"]]
  mem <- gc()
  cat(sprintf("One TOST run (limma + TOST + guards): adjusted %.1f s; unadjusted %.1f s\n", tA, tU))
  cat(sprintf("Measured estimate for one section 2 run (%d repeats x 2 matrices): about %.1f minutes\n", N_REP, N_REP * (tA + tU) / 60))
  cat(sprintf("Peak memory (max used, Mb): %.0f\n", sum(mem[, 6])))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: control E (Equivalent): label-swapped pairs, planted shifts, TOST. Judged on the adjusted matrix.
# Before running, in the console: SEED_BASE <- 20400000L ; RUN_TAG <- "run1"   (also run2 for 20400000L, and run1 for 20500000L)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "scripts/SglyLUAD_04_helpers.R"))
if (!exists("SEED_BASE")) SEED_BASE <- E_SEED_MAIN
if (!exists("RUN_TAG"))   RUN_TAG <- "run1"
sink(file.path(root, sprintf("results/logs/04_section2_E_seed%d_%s.txt", SEED_BASE, RUN_TAG)), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  cat("SglyLUAD_04_tumour_vs_normal.R, section 2: control E (Equivalent)\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; SEED_BASE =", SEED_BASE, "; RUN_TAG =", RUN_TAG, "\n")
  if (!(SEED_BASE %in% c(E_SEED_MAIN, E_SEED_ALT))) stop("SEED_BASE must be 20400000 or 20500000 (pre-specification point 8).")
  seeds <- SEED_BASE + seq_len(N_REP)
  other <- setdiff(c(E_SEED_MAIN, E_SEED_ALT), SEED_BASE) + seq_len(N_REP)
  earlier <- as.vector(outer(EARLIER_BASES, 0:40, "+"))
  stopifnot(!any(seeds %in% earlier), !any(seeds %in% other))
  cat("Seed check passed: seeds", min(seeds), "to", max(seeds), "overlap no earlier or other seed.\n")
  inp <- load_inputs()
  mats <- list(adjusted = inp$DA, unadjusted = inp$DU)
  verd <- list(); rep_tabs <- list()
  for (nm in names(mats)) {
    D <- mats[[nm]]
    cap <- which(test_TOST(D)$se <= SE_CAP)
    cat(sprintf("\n=== %s matrix: %s tested, capable set %s (%.1f%%) ===\n", nm, fmt(nrow(D)), fmt(length(cap)), 100 * length(cap) / nrow(D)))
    tab <- t(sapply(seq_len(N_REP), function(r) one_E(D, cap, seeds[r])))
    j <- judge_E(tab, length(cap))
    sm <- data.frame(group = E_GROUP_NAMES, shift = c(0, E_SHIFTS),
                     Equivalent_median = sapply(E_GROUP_NAMES, function(g) median(tab[, paste0("eq_", g)])),
                     Equivalent_min = sapply(E_GROUP_NAMES, function(g) min(tab[, paste0("eq_", g)])),
                     Equivalent_max = sapply(E_GROUP_NAMES, function(g) max(tab[, paste0("eq_", g)])),
                     Changed_median = sapply(E_GROUP_NAMES, function(g) median(tab[, paste0("chg_", g)])),
                     Inconclusive_median = sapply(E_GROUP_NAMES, function(g) median(tab[, paste0("inc_", g)])))
    rownames(sm) <- NULL
    cat("Share of each planted group by label over", N_REP, "repeats (shift 0 = capable set, nothing added):\n")
    print(format(sm, digits = 3), row.names = FALSE)
    cat(sprintf("Unplanted glycoforms: Equivalent median %.1f%%, Changed median %.2f%%\n", 100 * median(tab[, "eq_unplanted"]), 100 * median(tab[, "chg_unplanted"])))
    cat(sprintf("E1 (wrong Equivalent calls at shifts 0.58 and 1.0): worst repeat %.1f%% against the %.0f%% limit -> %s\n", 100 * j$e1_max, 100 * E1_MAX, ifelse(j$E1, "PASS", "FAIL")))
    cat(sprintf("E2 (Equivalent recovery at shift 0, capable set): median %.1f%% against the %.0f%% rule -> %s\n", 100 * j$e2_median, 100 * E2_MIN,
                ifelse(is.na(j$E2), "NOT JUDGED (capable set < 50)", ifelse(j$E2, "PASS", "FAIL"))))
    verd[[nm]] <- data.frame(matrix = nm, n_tested = nrow(D), n_capable = length(cap), share_capable = length(cap) / nrow(D),
                             E1 = j$E1, e1_max = j$e1_max, E2 = j$E2, e2_median = j$e2_median, verdict = verdict_text(j))
    rep_tabs[[nm]] <- data.frame(matrix = nm, rep_no = seq_len(N_REP), seed = seeds, tab, check.names = FALSE)
    rm(D, tab); invisible(gc())
  }
  V <- do.call(rbind, verd); rownames(V) <- NULL
  cat("\n--- Verdict (judged on the adjusted matrix; unadjusted printed beside it) ---\n")
  print(V[, c("matrix", "n_capable", "E1", "e1_max", "E2", "e2_median", "verdict")], row.names = FALSE)
  tb <- file.path(root, "results/tables")
  write.table(V, file.path(tb, sprintf("04_E_verdict_seed%d_%s.tsv", SEED_BASE, RUN_TAG)), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(do.call(rbind, rep_tabs), file.path(tb, sprintf("04_E_repeats_seed%d_%s.tsv", SEED_BASE, RUN_TAG)), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Tables written: 04_E_verdict and 04_E_repeats for seed", SEED_BASE, RUN_TAG, "\n")
  cat("md5 verdict:", unname(tools::md5sum(file.path(tb, sprintf("04_E_verdict_seed%d_%s.tsv", SEED_BASE, RUN_TAG)))), "\n")
  cat("md5 repeats:", unname(tools::md5sum(file.path(tb, sprintf("04_E_repeats_seed%d_%s.tsv", SEED_BASE, RUN_TAG)))), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----

# ======================================================================================
# SECTION 3: real tumour vs normal result (paired, complete pairs), unadjusted and adjusted side by side.
# Run ONLY after the section 2 verdict (seed 20400000, run1) has been seen. Before running: RUN_TAG <- "run1" (then "run2" to check the tables).
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "scripts/SglyLUAD_04_helpers.R"))
if (!exists("RUN_TAG")) RUN_TAG <- "run1"
sink(file.path(root, sprintf("results/logs/04_section3_real_TvN_%s.txt", RUN_TAG)), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  cat("SglyLUAD_04_tumour_vs_normal.R, section 3: real tumour vs normal result\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; RUN_TAG =", RUN_TAG, "\n")
  tb <- file.path(root, "results/tables")
  vf <- file.path(tb, sprintf("04_E_verdict_seed%d_run1.tsv", E_SEED_MAIN))
  if (!file.exists(vf)) stop("Verdict file of section 2 (seed 20400000, run1) not found. Run section 2 first.")
  V <- read.delim(vf, stringsAsFactors = FALSE)
  va <- V[V$matrix == "adjusted", ]; vu <- V[V$matrix == "unadjusted", ]
  E1 <- as.logical(va$E1); E2 <- as.logical(va$E2)
  cat("Verdict used (adjusted matrix, seed 20400000 run1):", va$verdict, "\n")
  cat("Verdict beside it (unadjusted matrix):", vu$verdict, "\n\n")

  inp <- load_inputs(); info <- inp$info; flags <- inp$flags
  resU <- test_TOST(inp$DU); rawU <- lab3(resU); finU <- final_label(rawU, E1, E2)
  resA <- test_TOST(inp$DA); rawA <- lab3(resA); finA <- final_label(rawA, E1, E2)

  allrows <- sort(union(inp$rU, inp$rA))
  mU <- match(allrows, inp$rU); mA <- match(allrows, inp$rA)
  gt <- data.frame(id = info$id[allrows], site_id = info$site_id[allrows], gene = info$gene[allrows], site = info$site[allrows],
                   glycan = info$glycan[allrows], gclass = info$gclass[allrows], has_protein = info$has_protein[allrows],
                   pairs_unadj = flags$TvN__pairs_both_unadj[allrows], pairs_adj = flags$TvN__pairs_both_adj[allrows],
                   logFC_unadj = resU$logFC[mU], se_unadj = resU$se[mU], p_unadj = resU$p[mU], fdr_unadj = resU$fdr[mU],
                   fdr_tost_unadj = resU$fdr_tost[mU], label_raw_unadj = rawU[mU], label_unadj = finU[mU],
                   logFC_adj = resA$logFC[mA], se_adj = resA$se[mA], p_adj = resA$p[mA], fdr_adj = resA$fdr[mA],
                   fdr_tost_adj = resA$fdr_tost[mA], label_raw_adj = rawA[mA], label_adj = finA[mA],
                   note = ifelse(!info$has_protein[allrows], "protein missing", ifelse(is.na(mA), "not tested adjusted (filter)", "")),
                   stringsAsFactors = FALSE)

  cat("--- Raw labels (paired test, complete pairs) ---\n")
  cat("Unadjusted (", fmt(length(rawU)), "glycoforms tested):\n"); print(table(rawU))
  cat("Adjusted (", fmt(length(rawA)), "glycoforms tested):\n"); print(table(rawA))
  cat("\n--- Final labels after the section 2 verdict ---\n")
  cat("Unadjusted:\n"); print(table(finU)); cat("Adjusted:\n"); print(table(finA))
  cat("\n--- By glycan class (F and S counts, as defined in Zhang et al. 2025, Methods), raw labels ---\n")
  cat("Unadjusted:\n"); print(table(class = info$gclass[inp$rU], label = rawU))
  cat("Adjusted:\n");   print(table(class = info$gclass[inp$rA], label = rawA))
  both <- intersect(inp$rU, inp$rA)
  cat("\n--- Overlap: glycoforms tested in both matrices (", fmt(length(both)), ") ---\n", sep = "")
  print(table(unadjusted = rawU[match(both, inp$rU)], adjusted = rawA[match(both, inp$rA)]))
  cat("Tested unadjusted only:", fmt(length(setdiff(inp$rU, inp$rA))), "; of these, protein missing:",
      fmt(sum(!info$has_protein[setdiff(inp$rU, inp$rA)])), "; tested adjusted only:", fmt(length(setdiff(inp$rA, inp$rU))), "\n")

  stU <- site_table(resU, rawU, inp$rU, info); stA <- site_table(resA, rawA, inp$rA, info)
  cat("\n--- Sites ---\n")
  cat("Sites tested: unadjusted", fmt(nrow(stU)), "; adjusted", fmt(nrow(stA)), "\n")
  cat("Sites with at least one Changed glycoform: unadjusted", fmt(sum(stU$n_changed > 0)), "; adjusted", fmt(sum(stA$n_changed > 0)), "\n")
  cat("Sites with Simes FDR < 0.05: unadjusted", fmt(sum(stU$simes_fdr < 0.05)), "; adjusted", fmt(sum(stA$simes_fdr < 0.05)), "\n")

  f1 <- file.path(tb, sprintf("04_TvN_glycoform_%s.tsv", RUN_TAG))
  f2 <- file.path(tb, sprintf("04_TvN_site_unadj_%s.tsv", RUN_TAG))
  f3 <- file.path(tb, sprintf("04_TvN_site_adj_%s.tsv", RUN_TAG))
  write.table(gt,  f1, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(stU, f2, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(stA, f3, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\nTables written (results\\tables): 04_TvN_glycoform, 04_TvN_site_unadj, 04_TvN_site_adj,", RUN_TAG, "\n")
  cat("md5 glycoform:", unname(tools::md5sum(f1)), "\nmd5 site unadj:", unname(tools::md5sum(f2)), "\nmd5 site adj:", unname(tools::md5sum(f3)), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----
