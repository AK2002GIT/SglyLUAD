# SglyLUAD_10_data_checks.R   SglyLUAD. Written 2026-10-27.
# Files: this script + SglyLUAD_10_helpers.R (functions, constants, seeds; base R only, no limma).
# HOW TO RUN: in RStudio, source("scripts/SglyLUAD_10_data_checks.R"). The three sections run in order; section 2 and 3 stop by themselves
#   if the section before did not finish. Logs: results\logs\10_section1_checks.txt, 10_section2_controls.txt, 10_section3_results.txt;
#   each ends with "# ---- END OF SECTION k ----".
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_10_data_checks.R (2026-10-27). Fixed 2026-10-27: decision 1A (plex flag at permutation p < 0.05),
# decision 2A (the two replicate tumours are left out of the plex counts and plex model unless data check 1 names one raw column); everything else as listed.
# Written before any real value of data checks 1 to 3 was compared. Structure only was looked at before (headers, row counts, column names, group coding,
# number format, missing-value token); no shift value, no replicate value and no plex count by group was printed.
# Everything here is "added after the primary analysis". It does not change any B or C label.
#
# NOT BLIND (stated): script 2 already reported the pooled picture of the amendment 5 shifts (range -0.64 to +0.82, SD 0.32, plex explains 5%), not split by tumour and normal.
#
# Inputs (md5 checked; expected values in SglyLUAD_10_helpers.R): raw glycoform file nglycoform-glycosite_matrix-log2_ratios-MD_norm.tsv, cleaned file
#   LUAD_P_nglycoform-glycosite_matrix-log2_ratios-MD_norm_GPNB_cleaned.tsv, 02_sample_table.tsv, 02_comparison_groups.tsv, 02_adjusted_sample_shifts.tsv.
# Facts found in the structure look (guarded in section 1): raw file 97,963 rows x 253 columns, CRLF line ends, missing = the word None (cleaned file: empty cell);
#   213 raw sample columns named <id>_<T|N>_<plex> (plex 01 to 25); the QC-fail pair C3N-00545 (_T_F_09, _N_F_09) and the TOIR/NOIR/TIR/pool columns are not samples;
#   the two replicate tumours C3N-02587 (plexes 03, 07) and C3N-02379 (plexes 08, 23) have two raw columns; every other sample has one; row ids are unique,
#   identical and in the same order in the raw and the cleaned file; the 211 cleaned columns equal the 211 keys of the sample table.
#
# DATA CHECK 1 (how the cleaned file merged the two raw columns of a replicate tumour). For each replicate tumour the cleaned column is compared row by row with the two raw columns
#   A (first in the raw file) and B. Candidate rules, fixed now: A_only, B_only, A_else_B, B_else_A, mean_avail (mean of the measured values), mean_both (mean only
#   where both are measured), linmean_avail (log2 of the mean of 2^x over the measured), linsum_avail (log2 of the sum of 2^x), max_avail, min_avail.
#   A rule agrees on a row if both are missing or both are present and differ by at most 1e-9. Rows evaluated = rows where the cleaned value or either raw value is measured.
#   Label per participant: the rule with agreement on 100% of the rows evaluated; "Ambiguous: ..." if several; "Not determined" if none; "Not testable" if fewer than 100 rows
#   have both raw columns measured. The merge rule is called settled only if one rule is named for a participant. A row-pattern table (raw measured pattern x what the cleaned value equals)
#   is printed beside. Description printed beside, not judged: Pearson correlation and median absolute difference between the cleaned value and mean_avail on rows with both measured.
#   Control 1 (single-column samples): all 209 samples with one raw column must show the same missing cells and differences <= 1e-9 in every cell.
#   Control 2 (plant): each of the ten rules written out as a fake cleaned column from the real A and B must be named correctly, and mean_avail + 1e-6 must read "Not determined".
#   If a control fails, the label is "Inconclusive, test not sensitive". No random step.
#
# DATA CHECK 2 (do the amendment 5 sample shifts differ between tumour and normal?). Shifts = 02_adjusted_sample_shifts.tsv (the per-sample median removed by amendment 5), 211 samples. d = shift of the tumour minus shift of
#   the normal over the 101 pairs (participants with both). PRIMARY: paired Wilcoxon signed-rank test on d (two-sided, normal approximation, continuity correction), estimate =
#   Hodges-Lehmann pseudomedian with 95% CI. Beside, not judged: paired t-test; the same Wilcoxon test on pairs whose tumour and normal are in the same plex; median and spread
#   of the shifts by type; the model shift ~ plex + type (plex as factor, samples with a single plex, so the two replicate tumours are out unless data check 1 names one column;
#   type coefficient with 95% CI, F-test of type given plex, R2 of plex alone, type alone and both) and a Kruskal-Wallis test of shift by plex; smallest difference the test
#   could find (2.8 x SE of d); the difference as a fraction of the 0.58 cut-off. Reading: adjusted tumour minus normal log2FC (uncentred) = centred log2FC + (shift_T - shift_N).
#   Label: "Shift differs between tumour and normal" if the primary p < 0.05; otherwise "No tumour vs normal difference in the shifts found" (not "no difference"; the CI gives the bounds).
#   A difference cannot tell biology from a TMT channel or plex effect; the label says only whether the shift is group-specific.
#   Null check: tumour and normal swapped at random in each pair (sign flip of d), 200 repeats, same test. Positive control: +0.15 (strong) and +0.10 (weak) added to the tumour
#   side after the swap, 200 repeats. PASSED if the null rate of p < 0.05 is <= 10% and the strong level is found in >= 80% of repeats; weak reported, not judged.
#   If the control fails the label is "Inconclusive, test not sensitive".
#
# ITEM 76 (plex balance of the subgroup tests). For each of the 20 comparison columns of 02_comparison_groups.tsv (10 main, 10 complete-case; tumours only, group 1 =
#   mutant / cluster member / stage I, group 2 = the rest) the number of tumours per plex in each group is counted (plex from the raw column name). Per comparison: tumours used,
#   plexes holding any tumour, plexes holding group 1 and group 2, mean number of plexes holding group 1 under random placement, largest number of group 1 in one plex and its share,
#   plexes holding both groups and the share of group 1 in them, and the permutation test of group by plex (statistic = sum over plexes of (n1k - expected)^2 / nk, 10,000 shuffles
#   of the group labels among the tumours of that comparison, p = (1 + number >= observed) / (10,000 + 1)). DECISION 1A: a comparison is "Plex-imbalanced (p < 0.05)" if p < 0.05,
#   otherwise "No plex imbalance found". Ten main tests, so about one false flag is expected by chance; BH over the 20 is printed beside, not judged. A flagged comparison gets a
#   plex sensitivity model, pre-specified in the script that needs it (limma blocking or a plex covariate), not here.
#   Replicate tumours (DECISION 2A): if data check 1 names A_only or B_only for a participant, the plex of that raw column is used; otherwise that tumour is left out of every plex count
#   and test (108 tumours) and the "n_used" columns show it. Also counted: tumour-normal pairs in the same plex (matters for the paired test); samples per plex by type.
#   Null check: groups of 12 and 38 drawn at random from the tumours with a plex, 500 repeats, 1,000 shuffles each. Positive control: group of the same size taken from the fewest
#   plexes that can hold it (plexes added in random order until they hold the group; strong = all members from them, weak = half from them, half at random), 500 repeats.
#   PASSED if for both sizes the null rate of p < 0.05 is <= 10% and the strong level is flagged in >= 80%; weak reported, not judged. If the control fails every flag is
#   "Inconclusive, test not sensitive". The control uses the 108 tumours with a clear plex.
#
# SEEDS. Bases at least 100,000 apart, overlap check in the code (analysis plan amendment 6). Set A (run twice): data check 2 control 21400000, data check 3 tests 21500000, data check 3 control 21600000.
#   Set B (run once): 21700000, 21800000, 21900000. Next free base after this script: 22000000. Same seed twice: tables must be byte-identical (md5). Set B reported beside:
#   a changed flag or control verdict is reported as borderline and does not change the label. No other random step.
# PRESPEC-END

# ======================================================================================
# SECTION 1: inputs, structure guards, controls for data check 1, tests of the functions on made-up tables
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "results/tables"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/10_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1, width = 220)
  t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_10_helpers.R"))
  cat("SglyLUAD_10_data_checks.R, section 1: inputs, structure guards, controls for data check 1, function tests\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\nR:", R.version.string, "\n")
  cat("SglyLUAD_10_helpers.R md5:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_10_helpers.R"))), "\n")
  cat("SglyLUAD_10_data_checks.R md5:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_10_data_checks.R"))), "\n\n")
  seed_overlap_check(); cat("Seed check: six bases at least 100,000 apart, no seed overlaps the earlier bases (scripts 03 to 08). Passed.\n\n")

  # ---- 1. md5
  paths <- c(raw = file.path(RAWD, F_RAW), clean = file.path(RAWD, F_CLN), sample = file.path(PROC, "02_sample_table.tsv"),
             groups = file.path(PROC, "02_comparison_groups.tsv"), shifts = file.path(PROC, "02_adjusted_sample_shifts.tsv"))
  mt <- md5_check(unname(paths), EXPECT_MD5[names(paths)]); print(mt, row.names = FALSE)
  if (!all(mt$match)) stop("md5 differs from the recorded value. Stopping.")

  # ---- 2. structure guards
  st <- read.delim(paths[["sample"]], stringsAsFactors = FALSE)
  if (nrow(st) != N_SAMPLES) stop("Sample table does not have 211 rows.")
  if (!identical(as.integer(table(st$type)[c("T", "N")]), c(N_TUMOUR, N_PAIRS))) stop("Tumour and normal counts differ from 110 and 101.")
  if (length(intersect(st$participant[st$type == "T"], st$participant[st$type == "N"])) != N_PAIRS) stop("Number of pairs is not 101.")
  h_raw <- read_header(paths[["raw"]]); h_cln <- read_header(paths[["clean"]])
  rc <- raw_columns(h_raw)
  cat(sprintf("\nRaw header: %d columns; sample columns matching <id>_<T|N>_<plex>: %d (expected %d)\n", length(h_raw), nrow(rc), N_RAWSAMPLE))
  if (nrow(rc) != N_RAWSAMPLE) stop("Number of raw sample columns is not 213.")
  other_ids <- setdiff(h_raw[grepl("(C3[NL]-[0-9]+|11LU[0-9]+|01CN[0-9]+)", h_raw)], rc$col)
  cat("Sample-like raw columns that do not match the pattern (expected only the QC-fail pair):", paste(other_ids, collapse = ", "), "\n")
  if (!identical(sort(other_ids), c("C3N-00545_N_F_09", "C3N-00545_T_F_09"))) stop("Unexpected unmatched sample-like raw columns.")
  if (!identical(sort(unique(rc$plex)), 1:N_PLEX)) stop("Plex numbers are not 1 to 25.")
  if (!all(st$key %in% rc$key)) stop("A sample-table key has no raw column.")
  multi <- sort(names(which(table(rc$key) > 1)))
  cat("Keys with more than one raw column:", paste(multi, collapse = ", "), "\n")
  if (!identical(multi, sort(paste0(REPLICATES, ".T")))) stop("The keys with two raw columns are not the two replicate tumours.")
  if (!all(rc$key %in% st$key | rc$id == "C3N-00545")) stop("A raw sample column has no key in the sample table.")
  if (anyDuplicated(h_cln) > 0 || !setequal(h_cln[-1], st$key) || length(h_cln) != N_SAMPLES + 1) stop("Cleaned header differs from the sample table keys.")
  cat("Raw plex numbers 1 to 25 found; 211 cleaned columns equal the 211 sample-table keys; replicate keys are the two expected.\n")

  # ---- 3. read both matrices
  t1 <- Sys.time()
  raw <- read_mat(paths[["raw"]], rc$col); cln <- read_mat(paths[["clean"]], st$key)
  cat(sprintf("Read both matrices in %.1f s. Raw %d x %d, cleaned %d x %d.\n", as.numeric(difftime(Sys.time(), t1, units = "secs")), nrow(raw), ncol(raw), nrow(cln), ncol(cln)))
  if (nrow(raw) != N_ROWS || nrow(cln) != N_ROWS || ncol(raw) != N_RAWSAMPLE || ncol(cln) != N_SAMPLES) stop("Matrix size differs from the expected.")
  if (anyDuplicated(rownames(raw)) > 0 || !identical(rownames(raw), rownames(cln))) stop("Row ids are not unique, identical and in the same order.")
  if (!is.numeric(raw) || !is.numeric(cln) || any(is.infinite(raw)) || any(is.infinite(cln))) stop("A matrix is not numeric or holds infinite values.")
  cat("Row ids unique, identical and in the same order in both files; both matrices numeric (None, empty, NA and NaN read as missing).\n")
  cat(sprintf("Peak memory not measured; objects: raw %.0f MB, cleaned %.0f MB.\n", as.numeric(object.size(raw)) / 1e6, as.numeric(object.size(cln)) / 1e6))

  # ---- 4. control 1 for data check 1: single-column samples
  single <- setdiff(st$key, paste0(REPLICATES, ".T"))
  res1 <- do.call(rbind, lapply(single, function(k) {
    x <- raw[, rc$col[rc$key == k]]; y <- cln[, k]
    same_na <- all(is.na(x) == is.na(y)); both <- !is.na(x) & !is.na(y)
    data.frame(key = k, same_missing = same_na, cells = sum(both), max_abs_diff = if (any(both)) max(abs(x[both] - y[both])) else 0, stringsAsFactors = FALSE)
  }))
  ok1 <- all(res1$same_missing) && all(res1$max_abs_diff <= TOL74) && nrow(res1) == N_SAMPLES - 2L
  cat(sprintf("\nControl 1 (data check 1, single-column samples): %d samples; same missing cells in %d; largest difference over %d cells %.3g (tolerance %.0e). %s\n",
              nrow(res1), sum(res1$same_missing), sum(res1$cells), max(res1$max_abs_diff), TOL74, if (ok1) "PASSED" else "FAILED"))

  # ---- 5. control 2 for data check 1: planted rules
  ok2 <- TRUE
  for (pid in REPLICATES) {
    cols <- rc$col[rc$key == paste0(pid, ".T")]
    A <- raw[, cols[1]]; B <- raw[, cols[2]]
    cat(sprintf("\nControl 2 (data check 1), %s: A = %s (%d measured), B = %s (%d measured), both measured in %d rows\n", pid, cols[1], sum(!is.na(A)), cols[2], sum(!is.na(B)), sum(!is.na(A) & !is.na(B))))
    pl <- planted74(A, B); print(pl, row.names = FALSE)
    if (sum(!is.na(A) & !is.na(B)) < MIN_BOTH74 || !all(pl$ok)) ok2 <- FALSE
  }
  cat(sprintf("\nControl 2 (data check 1, planted rules): %s\n", if (ok2) "PASSED" else "FAILED"))

  # ---- 6. tests of the functions on made-up tables
  set.seed(1)
  pl_t <- rep(1:25, length.out = 100)                            # 100 tumours, 4 per plex
  g_conc <- rep(2L, 100); g_conc[which(pl_t %in% 1:3)] <- 1L      # all of group 1 (12) in three plexes
  g_spread <- rep(2L, 100); g_spread[match(1:12, pl_t)] <- 1L   # 12 members, one in each of plexes 1 to 12
  p_conc <- perm_plex(pl_t, g_conc, 2000)$p; p_spread <- perm_plex(pl_t, g_spread, 2000)$p
  cat(sprintf("\nFunction test perm_plex: group of 12 in 3 plexes p = %.4f (expect < 0.01); group of 12 spread over 12 plexes p = %.3f (expect > 0.05)\n", p_conc, p_spread))
  if (!(p_conc < 0.01 && p_spread > 0.05)) stop("perm_plex test failed.")
  keys_t <- paste0("K", 1:100); pmap <- setNames(pl_t, keys_t); pmap["K1"] <- NA
  gcol <- as.character(c(rep(1, 8), rep(2, 92))); gcol[c(9, 10)] <- NA           # K1..K8 group 1 (K1 has no plex); K9, K10 not in the comparison
  r <- run76_one(gcol, keys_t, pmap, 1, 500, c(8, 90))$summary
  # hand count: group 1 = K2..K8 -> plexes 2..8, one each (7 tumours); group 2 uses K11..K100 minus none (90 tumours); plexes with tumours = 25
  if (!(r$n1_used == 7 && r$n2_used == 90 && r$plexes_with_g1 == 7 && r$max_g1_in_one_plex == 1 && r$plexes_with_both == 7 && r$plexes_with_tumours == 25 && r$n1_all == 8)) stop("run76_one test failed.")
  cat("Function test run76_one against a hand count: passed (a tumour without a plex is left out and counted in n1_all).\n")
  stt <- data.frame(key = c("P1.T", "P2.T", "P3.T", "P1.N", "P2.N"), participant = c("P1", "P2", "P3", "P1", "P2"), type = c("T", "T", "T", "N", "N"), stringsAsFactors = FALSE)
  shf <- data.frame(key = stt$key, adjusted_sample_shift_removed = c(0.5, 0.2, 9, 0.1, -0.1), stringsAsFactors = FALSE)
  pt <- pair_table(stt, shf, setNames(c(3L, 4L, 5L, 3L, 6L), stt$key))
  if (!(nrow(pt) == 2 && isTRUE(all.equal(pt$d, c(0.4, 0.3))) && identical(as.integer(pt$plex_N), c(3L, 6L)))) stop("pair_table test failed.")
  cat("Function test pair_table on a made-up table: passed (the tumour-only sample is not paired).\n")
  bad <- tryCatch({ seed_overlap_check(sets = list(A = c(c75 = 21400000, p76 = 21450000, c76 = 21600000))); "no error" }, error = function(e) "error")
  if (bad != "error") stop("The seed overlap guard did not stop on a bad seed set.")
  cat("Guard test: the seed check stops on bases less than 100,000 apart. Passed.\n")
  a <- c(1, NA, 3, NA, 5); b <- c(2, 2, NA, NA, 7); cc <- cand74(a, b)
  if (!(isTRUE(all.equal(cc$mean_avail, c(1.5, 2, 3, NA, 6))) && isTRUE(all.equal(cc$mean_both, c(1.5, NA, NA, NA, 6))) && isTRUE(all.equal(cc$A_else_B, c(1, 2, 3, NA, 5))) &&
        isTRUE(all.equal(cc$max_avail, c(2, 2, 3, NA, 7))) && isTRUE(all.equal(cc$linsum_avail, log2(c(2^1 + 2^2, 2^2, 2^3, NA, 2^5 + 2^7)))))) stop("cand74 test failed.")
  cat("Function test cand74 on a made-up table: passed.\n")

  rm(raw, cln); invisible(gc())
  # ---- 7. timing guess for section 2 and the file for section 2
  tp <- system.time(perm_plex(rep(1:25, length.out = 108), rep(c(1L, 2L), c(12, 96)), 1000))[["elapsed"]]
  cat(sprintf("\nTiming: one permutation test with 1,000 shuffles took %.2f s. Section 2 runs %d of them per set and three sets (a guess for the total: %.1f min).\n", tp, 2 * 3 * N_REP76, 3 * 2 * 3 * N_REP76 * tp / 60))
  writeLines(c(paste("ctrl74_single_match", if (ok1) "PASSED" else "FAILED"), paste("ctrl74_planted", if (ok2) "PASSED" else "FAILED")), file.path(PROC, "10_ctrl74.txt"))
  cat(sprintf("\nWrote data/processed/10_ctrl74.txt (md5 %s)\n", unname(tools::md5sum(file.path(PROC, "10_ctrl74.txt")))))
  cat(sprintf("\nSection 1 took %.1f s. No random step in this section except the function tests (seed 1).\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: controls for data checks 2 and 3 (seed set A twice, set B once), verdict file
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
sink(file.path(root, "results/logs/10_section2_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1, width = 220)
  t0 <- Sys.time()
  l1 <- readLines(file.path(root, "results/logs/10_section1_checks.txt"), warn = FALSE)
  if (!any(l1 == "# ---- END OF SECTION 1 ----") || any(grepl("^ERROR", l1))) stop("Section 1 did not finish without error. Run section 1 first.")
  source(file.path(root, "scripts/SglyLUAD_10_helpers.R"))
  cat("SglyLUAD_10_data_checks.R, section 2: controls for data checks 2 and 3\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  seed_overlap_check()
  c74 <- readLines(file.path(PROC, "10_ctrl74.txt"))
  st <- read.delim(file.path(PROC, "02_sample_table.tsv"), stringsAsFactors = FALSE)
  shifts <- read.delim(file.path(PROC, "02_adjusted_sample_shifts.tsv"), stringsAsFactors = FALSE)
  rc <- raw_columns(read_header(file.path(RAWD, F_RAW)))
  plexmap <- setNames(rc$plex, rc$key); plexmap <- plexmap[!(names(plexmap) %in% paste0(REPLICATES, ".T"))]   # replicate tumours have no single plex here
  plexmap <- plexmap[st$key]; names(plexmap) <- st$key
  pr <- pair_table(st, shifts, plexmap)
  if (nrow(pr) != N_PAIRS || any(is.na(pr$d))) stop("Pair table does not have 101 complete pairs.")
  plex_t <- as.integer(plexmap[st$key[st$type == "T"]]); plex_t <- plex_t[!is.na(plex_t)]
  cat(sprintf("Data check 2 control uses the %d pairs; data check 3 control uses the %d tumours with a single plex.\n", nrow(pr), length(plex_t)))
  if (length(plex_t) != N_TUMOUR - 2L) stop("Expected 108 tumours with a single plex.")

  run_ctrls <- function(set) list(c75 = ctrl75(pr$d, set[["c75"]]), c76 = ctrl76(plex_t, set[["c76"]]))
  tm <- function(s) { t1 <- Sys.time(); r <- run_ctrls(SEED_SETS[[s]]); attr(r, "secs") <- as.numeric(difftime(Sys.time(), t1, units = "secs")); r }
  A1 <- tm("A"); cat(sprintf("Set A run 1 took %.1f s.\n", attr(A1, "secs")))
  A2 <- tm("A"); cat(sprintf("Set A run 2 took %.1f s.\n", attr(A2, "secs")))
  B1 <- tm("B"); cat(sprintf("Set B run 1 took %.1f s.\n", attr(B1, "secs")))
  tb <- file.path(root, "results/tables")
  for (nm in c("c75", "c76")) {
    cat(sprintf("\n== Control %s, seed set A (run 1) ==\n", sub("c", "item ", nm))); print(A1[[nm]], row.names = FALSE)
    cat(sprintf("== Control %s, seed set B (beside) ==\n", sub("c", "item ", nm))); print(B1[[nm]], row.names = FALSE)
    write_tsv10(A1[[nm]], file.path(tb, sprintf("10_C_%s_setA_run1.tsv", nm))); write_tsv10(B1[[nm]], file.path(tb, sprintf("10_C_%s_setB_run1.tsv", nm)))
  }
  same <- identical(A1$c75, A2$c75) && identical(A1$c76, A2$c76)
  cat(sprintf("\nSet A run 1 and run 2 identical: %s\n", same))
  v75 <- judge75(A1$c75); v76 <- judge76(A1$c76); v75b <- judge75(B1$c75); v76b <- judge76(B1$c76)
  cat(sprintf("Control data check 2 (null rate <= 10%% and strong >= 80%%): set A %s, set B %s\n", v75, v75b))
  cat(sprintf("Control data check 3 (both sizes): set A %s, set B %s\n", v76, v76b))
  if (v75 != v75b || v76 != v76b) cat("NOTE: the verdict differs between the seed sets; reported as borderline, the set A verdict stands.\n")
  vf <- file.path(PROC, "10_controls_verdict.txt")
  writeLines(c(c74, paste("ctrl75", v75), paste("ctrl76", v76), paste("ctrl75_setB", v75b), paste("ctrl76_setB", v76b), paste("setA_run1_run2", if (same) "identical" else "DIFFERENT")), vf)
  cat(sprintf("\nVerdict file %s (md5 %s)\n", basename(vf), unname(tools::md5sum(vf))))
  cat(sprintf("\nSection 2 took %.1f min.\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----

# ======================================================================================
# SECTION 3: the real results for data checks 1, 2 and 3 (labels fixed above)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
sink(file.path(root, "results/logs/10_section3_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1, width = 220)
  t0 <- Sys.time()
  l2 <- readLines(file.path(root, "results/logs/10_section2_controls.txt"), warn = FALSE)
  if (!any(l2 == "# ---- END OF SECTION 2 ----") || any(grepl("^ERROR", l2))) stop("Section 2 did not finish without error. Run section 2 first.")
  source(file.path(root, "scripts/SglyLUAD_10_helpers.R"))
  cat("SglyLUAD_10_data_checks.R, section 3: real results\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  vv <- readLines(file.path(PROC, "10_controls_verdict.txt"))
  getv <- function(nm) sub(paste0("^", nm, " "), "", vv[startsWith(vv, paste0(nm, " "))])
  c74ok <- getv("ctrl74_single_match") == "PASSED" && getv("ctrl74_planted") == "PASSED"; c75ok <- getv("ctrl75") == "PASSED"; c76ok <- getv("ctrl76") == "PASSED"
  cat(sprintf("Controls: data check 1 %s, data check 2 %s, data check 3 %s\n", if (c74ok) "PASSED" else "FAILED", if (c75ok) "PASSED" else "FAILED", if (c76ok) "PASSED" else "FAILED"))
  tb <- file.path(root, "results/tables")
  st <- read.delim(file.path(PROC, "02_sample_table.tsv"), stringsAsFactors = FALSE)
  shifts <- read.delim(file.path(PROC, "02_adjusted_sample_shifts.tsv"), stringsAsFactors = FALSE)
  groups <- read.delim(file.path(PROC, "02_comparison_groups.tsv"), stringsAsFactors = FALSE)
  if (!identical(groups$key, st$key)) stop("Comparison groups and sample table are not in the same order.")
  rc <- raw_columns(read_header(file.path(RAWD, F_RAW)))
  repkeys <- paste0(REPLICATES, ".T")

  # ================= ITEM 74
  cat("\n================ ITEM 74: replicate tumour columns ================\n")
  raw <- read_mat(file.path(RAWD, F_RAW), rc$col[rc$key %in% repkeys]); cln <- read_mat(file.path(RAWD, F_CLN), repkeys)
  if (!identical(rownames(raw), rownames(cln))) stop("Row ids differ.")
  plexmap <- setNames(rc$plex, rc$key); plexmap <- plexmap[!(names(plexmap) %in% repkeys)]; plexmap <- plexmap[st$key]; names(plexmap) <- st$key
  lab74 <- character(0); cand_all <- list(); pat_all <- list()
  for (pid in REPLICATES) {
    k <- paste0(pid, ".T"); cols <- rc$col[rc$key == k]; A <- raw[, cols[1]]; B <- raw[, cols[2]]; cl <- cln[, k]
    tab <- agree74(cl, A, B); v <- verdict74(tab)
    lab <- if (!c74ok) "Inconclusive, test not sensitive" else v
    lab74[pid] <- lab
    cat(sprintf("\n%s: A = %s (plex %d), B = %s (plex %d)\n", pid, cols[1], rc$plex[rc$col == cols[1]], cols[2], rc$plex[rc$col == cols[2]]))
    cat(sprintf("Rows with data: A %d, B %d, both %d, cleaned %d\n", sum(!is.na(A)), sum(!is.na(B)), sum(!is.na(A) & !is.na(B)), sum(!is.na(cl))))
    print(tab, row.names = FALSE)
    cat("Row pattern (raw measured pattern x what the cleaned value equals):\n"); pt <- pattern74(cl, A, B); print(pt, row.names = FALSE)
    m <- cand74(A, B)$mean_avail; bt <- !is.na(A) & !is.na(B) & !is.na(cl)
    cat(sprintf("Beside, not judged: on %d rows with both measured, Pearson r of cleaned vs mean_avail %.6f, median absolute difference %.3g\n", sum(bt), cor(cl[bt], m[bt]), median(abs(cl[bt] - m[bt]))))
    cat(sprintf("LABEL %s: %s\n", pid, lab))
    cand_all[[pid]] <- cbind(participant = pid, tab, stringsAsFactors = FALSE); pat_all[[pid]] <- cbind(participant = pid, pt, stringsAsFactors = FALSE)
    if (lab %in% c("A_only", "B_only")) plexmap[k] <- rc$plex[rc$col == cols[if (lab == "A_only") 1 else 2]]
  }
  item10 <- if (all(lab74 %in% CAND74) && length(unique(lab74)) == 1) paste0("settled: the cleaned value is ", unique(lab74)[1], " for both replicate tumours") else
            if (all(lab74 %in% CAND74)) paste0("settled per participant: ", paste(names(lab74), lab74, sep = " = ", collapse = "; ")) else "open"
  cat(sprintf("\n%s\n", item10))
  cat(sprintf("Plex of the replicate tumours used below: %s\n", paste(names(plexmap)[names(plexmap) %in% repkeys], plexmap[repkeys], sep = " = ", collapse = "; ")))
  rm(raw, cln); invisible(gc())

  # ================= ITEM 75
  cat("\n================ ITEM 75: amendment 5 shifts, tumour vs normal and plex ================\n")
  pr <- pair_table(st, shifts, plexmap); if (nrow(pr) != N_PAIRS) stop("Pair table does not have 101 pairs.")
  d <- pr$d; n <- length(d)
  w <- wilcox.test(d, mu = 0, conf.int = TRUE, conf.level = 0.95, exact = FALSE); tt <- t.test(d)
  sh <- shifts$adjusted_sample_shift_removed[match(st$key, shifts$key)]
  qs <- function(x) sprintf("median %.3f, IQR %.3f to %.3f, range %.3f to %.3f (n %d)", median(x), quantile(x, 0.25), quantile(x, 0.75), min(x), max(x), length(x))
  cat("Shift removed by amendment 5, tumours:", qs(sh[st$type == "T"]), "\n"); cat("Shift removed by amendment 5, normals: ", qs(sh[st$type == "N"]), "\n")
  cat(sprintf("Pairs: %d. d = shift_T - shift_N: median %.3f, mean %.3f, SD %.3f, SE %.3f\n", n, median(d), mean(d), sd(d), sd(d) / sqrt(n)))
  cat(sprintf("PRIMARY paired Wilcoxon: pseudomedian %.3f (95%% CI %.3f to %.3f), p = %.4g\n", w$estimate, w$conf.int[1], w$conf.int[2], w$p.value))
  cat(sprintf("Beside: paired t-test mean %.3f (95%% CI %.3f to %.3f), p = %.4g\n", tt$estimate, tt$conf.int[1], tt$conf.int[2], tt$p.value))
  cat(sprintf("Smallest difference the test could find (2.8 x SE): %.3f; the pseudomedian is %.0f%% of the 0.58 cut-off and %.0f%% of the 0.32 margin\n", 2.8 * sd(d) / sqrt(n), 100 * abs(w$estimate) / 0.58, 100 * abs(w$estimate) / 0.32))
  cat("Reading: adjusted tumour minus normal log2FC without the centring of amendment 5 = centred log2FC + (shift_T - shift_N) for each pair.\n")
  ok_same <- !is.na(pr$plex_T) & !is.na(pr$plex_N) & pr$plex_T == pr$plex_N
  cat(sprintf("Pairs with tumour and normal in the same plex: %d of %d (pairs with a plex for both: %d)\n", sum(ok_same), n, sum(!is.na(pr$plex_T) & !is.na(pr$plex_N))))
  if (sum(ok_same) >= 10) { ws <- wilcox.test(pr$d[ok_same], mu = 0, conf.int = TRUE, exact = FALSE); cat(sprintf("Beside: Wilcoxon on same-plex pairs only (n %d): pseudomedian %.3f (95%% CI %.3f to %.3f), p = %.4g\n", sum(ok_same), ws$estimate, ws$conf.int[1], ws$conf.int[2], ws$p.value)) }
  dat <- data.frame(shift = sh, type = factor(st$type, levels = c("N", "T")), plex = factor(unname(plexmap[st$key])), stringsAsFactors = FALSE); dat <- dat[!is.na(dat$plex), ]
  f_full <- lm(shift ~ plex + type, dat); f_plex <- lm(shift ~ plex, dat); f_type <- lm(shift ~ type, dat)
  ci <- confint(f_full)["typeT", ]; af <- anova(f_plex, f_full)
  kw <- kruskal.test(shift ~ plex, dat)
  cat(sprintf("Beside: model shift ~ plex + type on %d samples: type (T vs N) %.3f (95%% CI %.3f to %.3f), F-test of type given plex p = %.4g\n", nrow(dat), coef(f_full)["typeT"], ci[1], ci[2], af$`Pr(>F)`[2]))
  cat(sprintf("Beside: R2 plex alone %.3f (script 2 reported about 0.05), type alone %.3f, plex + type %.3f; Kruskal-Wallis of shift by plex p = %.4g\n", summary(f_plex)$r.squared, summary(f_type)$r.squared, summary(f_full)$r.squared, kw$p.value))
  lab75 <- if (!c75ok) "Inconclusive, test not sensitive" else if (w$p.value < ALPHA) "Shift differs between tumour and normal" else "No tumour vs normal difference in the shifts found"
  cat(sprintf("LABEL data check 2: %s\n", lab75))
  rows75 <- data.frame(measure = c("n_pairs", "median_d", "mean_d", "sd_d", "wilcoxon_pseudomedian", "wilcoxon_ci_low", "wilcoxon_ci_high", "wilcoxon_p", "t_mean", "t_p", "min_detectable_2.8SE", "pairs_same_plex",
                                   "model_type_coef", "model_type_ci_low", "model_type_ci_high", "model_type_F_p", "R2_plex", "R2_type", "R2_plex_type", "kruskal_plex_p"),
                       value = unname(c(n, median(d), mean(d), sd(d), w$estimate, w$conf.int[1], w$conf.int[2], w$p.value, tt$estimate, tt$p.value, 2.8 * sd(d) / sqrt(n), sum(ok_same),
                                 coef(f_full)["typeT"], ci[1], ci[2], af$`Pr(>F)`[2], summary(f_plex)$r.squared, summary(f_type)$r.squared, summary(f_full)$r.squared, kw$p.value)), stringsAsFactors = FALSE)

  # ================= ITEM 76
  cat("\n================ ITEM 76: TMT plex balance of the subgroup comparisons ================\n")
  tum_plex <- unname(plexmap[st$key[st$type == "T"]]); nor_plex <- unname(plexmap[st$key[st$type == "N"]])
  cat(sprintf("Tumours with a single plex: %d of %d; normals: %d of %d; plexes: %d\n", sum(!is.na(tum_plex)), length(tum_plex), sum(!is.na(nor_plex)), length(nor_plex), N_PLEX))
  by_plex <- data.frame(plex = 1:N_PLEX, tumours = tabulate(tum_plex, N_PLEX), normals = tabulate(nor_plex, N_PLEX)); print(by_plex, row.names = FALSE)
  nm <- pr$participant[!is.na(pr$plex_T) & !is.na(pr$plex_N) & pr$plex_T != pr$plex_N]
  cat(sprintf("Pairs with tumour and normal in different plexes: %d (%s)\n", length(nm), paste(nm, collapse = ", ")))
  # guard: full group sizes of the ten main comparisons against the analysis plan
  for (cn in names(MAIN_SIZES)) { g <- groups[[cn]]; if (!isTRUE(all.equal(as.numeric(c(sum(g == 1, na.rm = TRUE), sum(g == 2, na.rm = TRUE))), as.numeric(MAIN_SIZES[[cn]])))) stop("Group sizes of ", cn, " differ from the analysis plan.") }
  cat("Guard: the ten main comparisons have the group sizes of the analysis plan.\n")
  run_real <- function(s) run76_all(groups, st, plexmap, SEED_SETS[[s]][["p76"]], B_PERM)
  t1 <- Sys.time(); R1 <- run_real("A"); R2 <- run_real("A"); RB <- run_real("B")
  cat(sprintf("Data check 3 tests: three runs in %.1f s.\n", as.numeric(difftime(Sys.time(), t1, units = "secs"))))
  tmpdir <- tempfile("p1r10_"); dir.create(tmpdir)
  f1 <- file.path(tmpdir, "s1.tsv"); f2 <- file.path(tmpdir, "s2.tsv"); c1 <- file.path(tmpdir, "c1.tsv"); c2 <- file.path(tmpdir, "c2.tsv")
  write_tsv10(R1$summary, f1); write_tsv10(R2$summary, f2); write_tsv10(R1$counts, c1); write_tsv10(R2$counts, c2)
  same <- identical(unname(tools::md5sum(f1)), unname(tools::md5sum(f2))) && identical(unname(tools::md5sum(c1)), unname(tools::md5sum(c2)))
  unlink(tmpdir, recursive = TRUE)
  S <- R1$summary
  S$label <- if (!c76ok) "Inconclusive, test not sensitive" else ifelse(S$perm_p < ALPHA, "Plex-imbalanced (p < 0.05)", "No plex imbalance found")
  SB <- RB$summary; SB$flag_B <- SB$perm_p < ALPHA
  S$perm_p_setB <- SB$perm_p; S$flag_setB <- SB$flag_B
  show <- S[, c("comparison", "n1_used", "n2_used", "plexes_with_g1", "plexes_with_g2", "mean_plexes_g1_if_random", "max_g1_in_one_plex", "plexes_with_both", "perm_p", "perm_p_BH", "perm_p_setB", "label")]
  show$mean_plexes_g1_if_random <- round(show$mean_plexes_g1_if_random, 1); show$perm_p <- signif(show$perm_p, 3); show$perm_p_BH <- signif(show$perm_p_BH, 3); show$perm_p_setB <- signif(show$perm_p_setB, 3)
  print(show, row.names = FALSE)
  cat(sprintf("\nSet A run 1 and run 2 byte-identical (summary and counts): %s\n", same))
  chg <- S$comparison[(S$perm_p < ALPHA) != S$flag_setB]
  cat(sprintf("Flags that change under seed set B: %s; largest p difference A vs B %.4f\n", if (length(chg)) paste(chg, collapse = ", ") else "none", max(abs(S$perm_p - S$perm_p_setB))))
  flagged <- S$comparison[S$label == "Plex-imbalanced (p < 0.05)"]
  cat(sprintf("Flagged (p < 0.05, uncorrected; about %.1f expected by chance among %d tests): %s\n", ALPHA * nrow(S), nrow(S), if (length(flagged)) paste(flagged, collapse = ", ") else "none"))
  write_tsv10(S[, setdiff(colnames(S), "flag_setB")], file.path(tb, "10_X76_summary_run1.tsv")); write_tsv10(R1$counts, file.path(tb, "10_X76_plex_counts_run1.tsv"))
  write_tsv10(by_plex, file.path(tb, "10_X75_samples_per_plex.tsv")); write_tsv10(pr, file.path(tb, "10_X75_pair_shifts.tsv")); write_tsv10(rows75, file.path(tb, "10_X75_summary_run1.tsv"))
  write_tsv10(do.call(rbind, cand_all), file.path(tb, "10_X74_candidates_run1.tsv")); write_tsv10(do.call(rbind, pat_all), file.path(tb, "10_X74_row_patterns_run1.tsv"))

  vf <- file.path(PROC, "10_checks_verdict.txt")
  writeLines(c(paste0("item74_", REPLICATES, " ", lab74), paste("item10", item10), paste("item75", lab75), paste("item76_flagged", if (length(flagged)) paste(flagged, collapse = ",") else "none"),
               paste("item76_label_if_not_flagged", if (c76ok) "No plex imbalance found" else "Inconclusive, test not sensitive"), paste("setA_run1_run2", if (same) "identical" else "DIFFERENT"),
               paste("replicate_plex", paste(names(plexmap)[names(plexmap) %in% repkeys], plexmap[repkeys], sep = "=", collapse = ";"))), vf)
  cat(sprintf("\nVerdict file %s (md5 %s)\n", basename(vf), unname(tools::md5sum(vf))))
  cat("Tables in results/tables: 10_X74_candidates_run1, 10_X74_row_patterns_run1, 10_X75_summary_run1, 10_X75_pair_shifts, 10_X75_samples_per_plex, 10_X76_summary_run1, 10_X76_plex_counts_run1\n")
  for (f in c("10_X74_candidates_run1.tsv", "10_X74_row_patterns_run1.tsv", "10_X75_summary_run1.tsv", "10_X75_pair_shifts.tsv", "10_X75_samples_per_plex.tsv", "10_X76_summary_run1.tsv", "10_X76_plex_counts_run1.tsv"))
    cat(sprintf("  %s md5 %s\n", f, unname(tools::md5sum(file.path(tb, f)))))
  cat(sprintf("\nSection 3 took %.1f s.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----
