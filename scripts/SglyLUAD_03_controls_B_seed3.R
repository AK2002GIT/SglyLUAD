# SglyLUAD_03_controls_B_seed3.R
# SglyLUAD. Written 2026-10-22. Script SglyLUAD_03_controls_B.R is not modified.
# Job: stability check of P1 to P4 with a third, independent seed (decision 6B, 2026-10-22).
# Why: in SglyLUAD_03_controls_B.R the repeat seed is base seed + repeat number, and the two pre-specified bases (20261021 and 20261022) are
#   one apart, so repeat r of the second seed is the same draw as repeat r+1 of the first (19 of 20 repeats shared in P2, P3, P4).
#   The second seed therefore showed only that the code is deterministic. Found 2026-10-22 after P1 to P4 had been read.
# Rule fixed BEFORE this run: the labels from the main seed 20261021 (run1, identical in run2) stand. This third seed is an added
#   stability check, called post hoc. If it flips the label of KEAP1 or C2, the report says "borderline" and the pre-specified label
#   does not change. It is a dated amendment (analysis plan section 10), made after P1 to P4 were read and before any real result was read.
# Sections 2, 3 and 4 below are copies of those in SglyLUAD_03_controls_B.R with three changes only: the seed is SEED_THIRD = 20300000;
#   the seed check now requires SEED_BASE == SEED_THIRD and stops if its seeds overlap with those of the two earlier seeds;
#   the "Before running" comments are removed. Select from the "# SECTION 2:" heading to the end of the file and press Run.
# Logs: results/logs/03_section<k>_..._seed20300000_run1.txt; tables: results/tables/03_P<k>_seed20300000_run1.tsv

# ======================================================================================
# SECTION 2: P1 (POSTN N599, published truth) and P2 (natural null: labels swapped within pairs)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "scripts/SglyLUAD_03_helpers.R"))
SEED_THIRD <- 20300000L
seed_set <- function(b) c(b + seq_len(N_REP), as.vector(outer(1000 * seq_len(nrow(P4_SIZES)), seq_len(N_REP), "+")) + b)
SEED_BASE <- SEED_THIRD
if (!exists("RUN_TAG"))   RUN_TAG <- "run1"
sink(file.path(root, sprintf("results/logs/03_section2_P1_P2_seed%d_%s.txt", SEED_BASE, RUN_TAG)), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  cat("SglyLUAD_03_controls_B.R, section 2: P1 (POSTN N599) and P2 (labels swapped within pairs)\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; SEED_BASE =", SEED_BASE, "; RUN_TAG =", RUN_TAG, "\n")
  stopifnot(SEED_BASE == SEED_THIRD, !any(seed_set(SEED_THIRD) %in% c(seed_set(SEED_MAIN), seed_set(SEED_ALT))))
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
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "scripts/SglyLUAD_03_helpers.R"))
SEED_THIRD <- 20300000L
seed_set <- function(b) c(b + seq_len(N_REP), as.vector(outer(1000 * seq_len(nrow(P4_SIZES)), seq_len(N_REP), "+")) + b)
SEED_BASE <- SEED_THIRD
if (!exists("RUN_TAG"))   RUN_TAG <- "run1"
sink(file.path(root, sprintf("results/logs/03_section3_P3_seed%d_%s.txt", SEED_BASE, RUN_TAG)), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  cat("SglyLUAD_03_controls_B.R, section 3: P3 (planted change after random label swap inside pairs)\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; SEED_BASE =", SEED_BASE, "; RUN_TAG =", RUN_TAG, "\n")
  stopifnot(SEED_BASE == SEED_THIRD, !any(seed_set(SEED_THIRD) %in% c(seed_set(SEED_MAIN), seed_set(SEED_ALT))))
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
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
source(file.path(root, "scripts/SglyLUAD_03_helpers.R"))
SEED_THIRD <- 20300000L
seed_set <- function(b) c(b + seq_len(N_REP), as.vector(outer(1000 * seq_len(nrow(P4_SIZES)), seq_len(N_REP), "+")) + b)
SEED_BASE <- SEED_THIRD
if (!exists("RUN_TAG"))   RUN_TAG <- "run1"
sink(file.path(root, sprintf("results/logs/03_section4_P4_seed%d_%s.txt", SEED_BASE, RUN_TAG)), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  cat("SglyLUAD_03_controls_B.R, section 4: P4 (subgroup power at the real group sizes)\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "; SEED_BASE =", SEED_BASE, "; RUN_TAG =", RUN_TAG, "\n")
  stopifnot(SEED_BASE == SEED_THIRD, !any(seed_set(SEED_THIRD) %in% c(seed_set(SEED_MAIN), seed_set(SEED_ALT))))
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
