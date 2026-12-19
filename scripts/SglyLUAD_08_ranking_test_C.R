# SglyLUAD_08_ranking_test_C.R   SglyLUAD. Written 2026-10-25.
# Files: this script + SglyLUAD_08_helpers.R (constants, association, one-ranking metric, final label, all comparisons of one run) + SglyLUAD_07_helpers.R, SglyLUAD_05_helpers.R,
#        SglyLUAD_04_helpers.R, SglyLUAD_03_helpers.R (unchanged; md5 checked in the code).
# HOW TO RUN: in RStudio, source("scripts/SglyLUAD_08_ranking_test_C.R"). The two sections run in order; section 2 stops by itself
#   if section 1 did not finish. Logs: results\logs\08_section1_checks.txt, 08_section2_result.txt; each ends with "# ---- END OF SECTION k ----".
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_08_ranking_test_C.R (real ranking test for C), 2026-10-25. Choices: 1A, 2A, 3A; text
# fixed. Written before any real association result for C was computed. Before approval one real row of 05_SG_site_adj_run1.tsv was
# printed by mistake during the structure look (M6PR site 83, EGFR, site FDR 0.41, not associated); no other real association value was seen.
# 1. Inputs and guards. md5 of 07_site_scores.tsv (94f287953b05e98a2ab5a7330f9b362e), 07_P5_verdict.txt (53fbcea3b94f05fbde931dea8e071a85; must read
#    P5_K100 PASSED and P5_K15_fallback FAILED, with no failed c_random rule), 05_SG_site_adj_run1.tsv (e9e4c459d240e2c530b06ae2d2e549b5),
#    05_SG_site_unadj_run1.tsv (d52a437cddda5e1ddf37292f84c761ab) and SglyLUAD_07_helpers.R (acb97dd1102e7b6df82c9133a180ffc2; it checks 05, 04 and 03). The script
#    stops on any mismatch. No model is fitted and no new p-value is computed.
# 2. Real association (D6). For each of the 1,159 sites of 07_site_scores.tsv: smallest simes_fdr over the comparisons of 05_SG_site_adj_run1.tsv where the
#    site appears (EGFR, KRAS, C1 to C4 vs rest; main model; protein-adjusted values; BH within each comparison over all sites tested in it, as in script 05);
#    a site in none gets 1. Associated = FDR < 0.10. This is the P5 association without planting. Guards (no value printed): the number of comparisons per
#    site in the 05 table equals n_primary_tested_real; BH recomputed from simes_p within each comparison equals simes_fdr (tolerance 1e-12).
# 3. Metric and verdict. 20 or more associated sites: AUROC, P5 K100 verdict (PASSED): the label stands as it is. Fewer than 20: Spearman of each ranking
#    with -log10(FDR), P5 K15 verdict (FAILED): a real Equivalent or Inconclusive becomes "Inconclusive, test not sensitive"; a real Better call stays with
#    the flag "low-sensitivity". Arm (c) passed in both sets, so no direction rule applies.
# 4. Primary comparison. S4 against A_adj: difference S4 - A_adj, 95% percentile CI from 2,000 paired bootstrap resamples over the 1,159 sites
#    (boot_weights, compare_pair, label_ci of SglyLUAD_07_helpers.R unchanged). Labels: Structure better = CI lower bound > +0.05; Abundance better = upper bound
#    < -0.05; Equivalent = CI inside +-0.05; Inconclusive otherwise. Expected limit: a real "no difference" reads Inconclusive, not Equivalent.
# 5. Reported beside, same resamples, not judged: S3 vs A_adj; S4 vs A_unadj; S4 vs A_adj within each of the four missing-rate bins (same metric as the
#    pooled set; a bin with fewer than 2 associated sites gets NA); the number of associated sites per comparison and per bin.
#    Choice 1A: each ranking on its own (S4, S3, A_adj, A_unadj): AUROC (or Spearman) with its 95% CI, shown as the difference from chance (0.5 or 0).
#    Choice 2A: stricter association: BH once over all site tests of the six comparisons together (simes_p of all rows of 05_SG_site_adj_run1.tsv), then the
#    smallest FDR per site; S4 vs A_adj with the metric chosen by its own count (switch at 20).
#    Choice 3A: raw association from 05_SG_site_unadj_run1.tsv (same rule as point 2; a set site in no comparison gets 1); S4 vs A_unadj and S4 vs A_adj,
#    metric by its own count. The raw subgroup signal is largely protein abundance; said with the result.
#    P5 did not test any of these, so none of them changes the primary label.
# 6. Seeds. The only random step is the bootstrap: seed B + 1 for the run (every comparison of the run uses the same resamples). B = 21200000 run1 and run2,
#    21300000 run1; overlap check against every earlier base, SqnPAN included (31000000 to 31800000). The label comes from 21200000 run1; run2 must have
#    identical content (md5 without the run column), otherwise no verdict is written; a flip under 21300000 is reported as borderline and the run1 label
#    stands. Next free base after this script: 21400000.
# 7. Sections. Section 1 prints no real association value: guards, structure of the two 05 tables (columns, rows per comparison, set sites present per
#    comparison, duplicates, NA counts), seed check, synthetic tests of the new functions and an end-to-end test on made-up data. Section 2: the real result,
#    the three runs, the labels and the verdict. Outputs: results\tables\08_C_site_assoc.tsv (per site: scores, association FDR and comparison under the
#    three definitions), results\tables\08_C_results_<run>.tsv, data\processed\08_C_verdict.txt; logs results\logs\08_section1_checks.txt and
#    08_section2_result.txt.
# 8. Placement (analysis plan rule 7.8): if the final label is "Inconclusive, test not sensitive", one line in the main text and the methods in the Supplement.
# 9. Any change after the result is read is a dated amendment and is called post hoc.
# Details fixed while writing the code, before any real association was computed (no effect on the approved rules):
# - Seed B + 90001 (synthetic tests of section 1), inside the seed check.
# - The comparison named in 08_C_site_assoc.tsv is the first of EGFR, KRAS, C1 to C4 (in that order) giving the smallest FDR; "none" when the FDR is 1.
# - The one-ranking rows (choice 1A) use the metric of the primary association and its CI from the same resamples (resamples that cannot be computed are
#   dropped and counted, at least 100 needed, as in compare_pair).
# PRESPEC-END

# ======================================================================================
# SECTION 1: checks, structure of the inputs, synthetic tests (no real association value printed)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/08_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_08_helpers.R"))
  cat("SglyLUAD_08_ranking_test_C.R, section 1: checks, structure of the inputs, synthetic tests\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "; RNGkind:", paste(RNGkind(), collapse = " / "), "\n")
  cat("SglyLUAD_07_helpers.R md5 checked:", H7_MD5, "(05, 04 and 03 checked inside it)\n")
  cat("SglyLUAD_08_helpers.R md5:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_08_helpers.R"))), "\n")
  cat("SglyLUAD_08_ranking_test_C.R md5:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_08_ranking_test_C.R"))), "\n\n")

  used <- check_b8_seeds()
  cat(sprintf("Seed check passed: bases %d (run1, run2) and %d (run1); seeds used %s; no overlap with earlier bases (+0 to 99,999), SqnPAN included.\n\n",
              B8_MAIN, B8_ALT, paste(used, collapse = ", ")))

  fs7 <- file.path(PROC, "07_site_scores.tsv"); fv7 <- file.path(PROC, "07_P5_verdict.txt")
  f5a <- file.path(root, "results/tables/05_SG_site_adj_run1.tsv"); f5u <- file.path(root, "results/tables/05_SG_site_unadj_run1.tsv")
  m <- data.frame(file = basename(c(fs7, fv7, f5a, f5u)), observed = unname(tools::md5sum(c(fs7, fv7, f5a, f5u))),
                  expected = c(MD5_07_SCORES, MD5_07_VERDICT, MD5_05_ADJ, MD5_05_UNADJ))
  m$match <- m$observed == m$expected
  cat("--- md5 of the inputs ---\n"); print(m, row.names = FALSE)
  if (!all(m$match)) stop("An md5 differs from the expected value / the analysis plan. Stopping.")

  v7 <- readLines(fv7, warn = FALSE)
  cat("\n--- 07_P5_verdict.txt ---\n"); cat(v7, sep = "\n")
  if (!identical(v7[1], "P5_K100\tPASSED") || !identical(v7[2], "P5_K15_fallback\tFAILED")) stop("07_P5_verdict.txt does not read K100 PASSED and K15 FAILED as pre-specified. Stopping.")
  fr <- grep("^failed rules:", v7, value = TRUE)
  if (length(fr) != 1L || grepl("c_random", fr)) stop("07_P5_verdict.txt: a c_random rule failed or the failed-rules line is missing. Stopping (point 3).")
  cat("Verdict read: K100 PASSED, K15 fallback FAILED, no c_random rule failed.\n")

  st <- read.delim(fs7, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  need <- c("site_id", "uniprot", "uniprot_pos", "S4", "S3", "A_adj", "A_unadj", "miss_rate", "bin", "n_primary_tested_real")
  if (!all(need %in% names(st))) stop("07_site_scores.tsv: a needed column is missing.")
  if (nrow(st) != N_SET8 || anyDuplicated(st$site_id)) stop("07_site_scores.tsv: not 1,159 unique sites.")
  if (anyNA(st$S4) || anyNA(st$S3) || anyNA(st$A_adj) || !all(st$bin %in% 1:4)) stop("07_site_scores.tsv: missing S4, S3, A_adj or bin.")
  cat(sprintf("\n--- 07_site_scores.tsv ---\n%d sites, %d columns; A_unadj missing for %d; sites per missing-rate bin: %s\n", nrow(st), ncol(st), sum(is.na(st$A_unadj)),
              paste(table(st$bin), collapse = " / ")))

  sa <- read_sg(f5a); su <- read_sg(f5u)
  cat("\n--- 05 site tables (structure only) ---\n")
  for (nm in c("adjusted", "unadjusted")) {
    x <- if (nm == "adjusted") sa else su
    cat(sprintf("%s: %s rows, columns: %s\n", nm, fmt(nrow(x)), paste(names(x), collapse = ", ")))
    cat(sprintf("  rows per comparison: %s\n", paste(sprintf("%s %d", CMP_PRIMARY, as.integer(table(factor(x$comparison, levels = CMP_PRIMARY)))), collapse = ", ")))
    cat(sprintf("  set sites present per comparison: %s\n", paste(sprintf("%s %d", CMP_PRIMARY, sapply(CMP_PRIMARY, function(k) sum(st$site_id %in% x$site_id[x$comparison == k]))), collapse = ", ")))
    cat(sprintf("  NA in simes_p / simes_fdr: 0 / 0 (checked); duplicate site in a comparison: none (checked); BH recomputed within comparison against simes_fdr: largest gap %.1e\n", bh_gap(x)))
    if (bh_gap(x) > 1e-12) stop(sprintf("%s table: simes_fdr is not BH of simes_p within comparison. Stopping (point 2).", nm))
  }
  nin <- count_in(sa, st$site_id)
  bad <- sum(nin != st$n_primary_tested_real)
  cat(sprintf("\nComparisons per set site in the adjusted 05 table equal n_primary_tested_real: %s (sites differing: %d)\n", if (bad == 0L) "yes" else "NO", bad))
  print(table(comparisons = nin))
  if (bad > 0L || any(nin == 0L)) stop("The adjusted 05 table does not match the analysis set of script 07. Stopping (point 2).")
  ninu <- count_in(su, st$site_id)
  cat(sprintf("Set sites present in the unadjusted 05 table: in >= 1 comparison %d, in none %d (these get FDR 1 in the raw association)\n", sum(ninu > 0L), sum(ninu == 0L)))
  stopifnot(all(st$site_id %in% sa$site_id))

  # ---- synthetic tests (made-up data only) ----
  cat("\n--- Synthetic tests (made-up data) ---\n")
  set.seed(seed_syn8(B8_MAIN))
  n <- 300L; y <- stats::runif(n) < 0.2; zz <- stats::runif(n); xr <- stats::rnorm(n); xp <- as.numeric(y) + stats::rnorm(n, sd = 0.01)
  W <- boot_weights(n, seed_syn8(B8_MAIN))
  t1 <- compare_pair(xp, xr, y, -log10(zz), W, "AUROC")$label
  a1 <- alone_metric(xp, y, zz, W, "AUROC"); a0 <- alone_metric(rep(0, n), y, zz, W, "AUROC"); a2 <- alone_metric(zz, y, zz, W, "Spearman")
  cat(sprintf("1. compare_pair, perfect against random ranking: %s; alone AUROC perfect %.4f, constant %.4f; alone Spearman of z with itself %.4f\n", t1, a1$est, a0$est, a2$est))
  stopifnot(t1 == "Structure_better", a1$est > 0.99, abs(a0$est - 0.5) < 1e-12, abs(a2$est - 1) < 1e-12)
  fl <- c(final_label8("Equivalent", FALSE), final_label8("Inconclusive", FALSE), final_label8("Structure_better", FALSE), final_label8("Abundance_better", FALSE),
          final_label8("Inconclusive", TRUE), final_label8("Structure_better", TRUE), final_label8("NA", FALSE))
  fl_ok <- identical(fl, c("Inconclusive, test not sensitive", "Inconclusive, test not sensitive", "Structure_better (low-sensitivity)", "Abundance_better (low-sensitivity)",
                           "Inconclusive", "Structure_better", "NA"))
  cat("2. Final label rule (point 3) on fixed labels:", fl_ok, "\n"); stopifnot(fl_ok)
  toy <- data.frame(site_id = c("a", "b", "a", "b"), comparison = c("EGFR", "EGFR", "KRAS", "C4_vs_rest"), simes_fdr = c(0.2, 0.05, 0.01, 0.05), stringsAsFactors = FALSE)
  am <- assoc_min(toy, c("a", "b", "c"))
  am_ok <- identical(am$fdr, c(0.01, 0.05, 1)) && identical(am$cmp, c("KRAS", "EGFR", "none")) && identical(am$n_in, c(2L, 2L, 0L))
  cat("3. Smallest FDR over comparisons on a toy table (none = 1, first comparison kept on a tie):", am_ok, "\n"); stopifnot(am_ok)
  # end to end on made-up tables of the real shape: association planted to follow S4 must give Structure better; to follow A_adj, Abundance better
  set.seed(seed_syn8(B8_MAIN) + 0L)
  fake <- do.call(rbind, lapply(CMP_PRIMARY, function(k) data.frame(site_id = st$site_id, comparison = k, simes_p = stats::runif(nrow(st)), stringsAsFactors = FALSE)))
  e2e <- function(score) {
    f <- fake; top <- st$site_id[order(-score)][1:100]
    i <- f$comparison == "C4_vs_rest" & f$site_id %in% top; f$simes_p[i] <- 1e-6
    f$simes_fdr <- stats::ave(f$simes_p, f$comparison, FUN = function(p) stats::p.adjust(p, "BH"))
    a <- make_assoc(assoc_min(f, st$site_id))
    c(a$metric, compare_pair(st$S4, st$A_adj, a$y, a$z, boot_weights(nrow(st), seed_syn8(B8_MAIN)), a$metric)$label)
  }
  ea <- e2e(st$S4); eb <- e2e(st$A_adj)
  cat(sprintf("4. End to end on made-up FDR tables (100 sites associated in C4): following S4 -> %s %s; following A_adj -> %s %s\n", ea[1], ea[2], eb[1], eb[2]))
  stopifnot(ea[2] == "Structure_better", eb[2] == "Abundance_better")
  cat("All synthetic tests passed. No real association value was computed in this section.\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: real result for C (three bootstrap runs, labels, verdict)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
sink(file.path(root, "results/logs/08_section2_result.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  l1 <- readLines(file.path(root, "results/logs/08_section1_checks.txt"), warn = FALSE)
  if (!any(l1 == "# ---- END OF SECTION 1 ----") || any(grepl("^ERROR", l1))) stop("Section 1 did not finish without error. Run section 1 first.")
  source(file.path(root, "scripts/SglyLUAD_08_helpers.R"))
  cat("SglyLUAD_08_ranking_test_C.R, section 2: real result for C\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  tb <- file.path(root, "results/tables")
  st <- read.delim(file.path(PROC, "07_site_scores.tsv"), stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  sa <- read_sg(file.path(tb, "05_SG_site_adj_run1.tsv")); su <- read_sg(file.path(tb, "05_SG_site_unadj_run1.tsv"))
  stopifnot(nrow(st) == N_SET8, all(count_in(sa, st$site_id) == st$n_primary_tested_real))
  v7 <- readLines(file.path(PROC, "07_P5_verdict.txt"), warn = FALSE)
  pass <- c(K100 = grepl("\tPASSED$", v7[1]), K15_fallback = grepl("\tPASSED$", v7[2]))

  # ---- association under the three definitions (points 2 and 5) ----
  sa$fdr_pool <- stats::p.adjust(sa$simes_p, "BH")
  AS <- list(primary = make_assoc(assoc_min(sa, st$site_id)),
             strict_pooledBH = make_assoc(assoc_min(sa, st$site_id, "fdr_pool")),
             raw = make_assoc(assoc_min(su, st$site_id)))
  cat("\n--- Associated sites (FDR < 0.10) among the 1,159 sites, and the metric chosen (switch at 20) ---\n")
  for (nm in names(AS)) cat(sprintf("%-16s %4d associated -> %s\n", nm, AS[[nm]]$n, AS[[nm]]$metric))
  vset <- if (AS$primary$metric == "AUROC") "K100" else "K15_fallback"
  cat(sprintf("P5 verdict used for the primary label (point 3): %s %s\n", vset, if (pass[vset]) "PASSED" else "FAILED"))
  cat("\nSet sites with FDR < 0.10 within each comparison (adjusted values; one site can count in several):\n")
  print(sapply(CMP_PRIMARY, function(k) { x <- sa[sa$comparison == k & sa$site_id %in% st$site_id, ]; c(adjusted_withinBH = sum(x$simes_fdr < ASSOC_FDR), adjusted_pooledBH = sum(x$fdr_pool < ASSOC_FDR),
                                                                                                          raw_withinBH = sum(su$simes_fdr[su$comparison == k & su$site_id %in% st$site_id] < ASSOC_FDR)) }))
  cat("\nComparison giving the smallest FDR, associated sites only (primary definition):\n"); print(table(factor(AS$primary$cmp[AS$primary$y], levels = CMP_PRIMARY)))
  cat("\nAssociated sites per missing-rate bin (1 = fewest missing), primary / strict / raw:\n")
  print(rbind(primary = tabulate(st$bin[AS$primary$y], 4), strict_pooledBH = tabulate(st$bin[AS$strict_pooledBH$y], 4), raw = tabulate(st$bin[AS$raw$y], 4)))

  # ---- the three runs (point 6) ----
  RR <- list()
  for (ru in B8_RUNS) {
    tag <- b8_tag(ru)
    W <- boot_weights(nrow(st), seed_boot8(ru$base))
    R <- run_all8(st, AS, W); R$run <- tag
    fo <- file.path(tb, sprintf("08_C_results_%s.tsv", tag)); write.table(R, fo, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    cat(sprintf("\n%s: %d rows saved to %s (md5 %s)", tag, nrow(R), basename(fo), unname(tools::md5sum(fo))))
    RR[[tag]] <- R
  }
  m1 <- content_md5(RR[[1]]); m2 <- content_md5(RR[[2]])
  cat(sprintf("\n\nContent md5 without the run column: seed %d run1 %s, run2 %s -> %s\n", B8_MAIN, m1, m2, if (m1 == m2) "identical" else "DIFFERENT"))
  if (m1 != m2) stop("run1 and run2 of seed 21200000 differ in content. No verdict written (point 6).")

  R1 <- RR[[1]]; R3 <- RR[[3]]
  R1$label_seed_alt <- R3$label; R1$lo_seed_alt <- R3$lo; R1$hi_seed_alt <- R3$hi
  R1$borderline <- R1$label != R3$label
  cat("\n--- Results, seed 21200000 run1 (seed 21300000 beside it). est1/est2 = AUROC or Spearman of ranking1/ranking2; diff = est1 - est2 with 95% CI;\n")
  cat("    'alone' rows: est1 against chance (0.5 for AUROC, 0 for Spearman), diff and CI shown as the difference from chance ---\n")
  show <- R1[, c("row", "family", "assoc", "ranking1", "ranking2", "metric", "n_sites", "n_assoc", "est1", "est2", "diff", "lo", "hi", "n_boot_drop", "label", "lo_seed_alt", "hi_seed_alt", "label_seed_alt", "borderline")]
  num <- c("est1", "est2", "diff", "lo", "hi", "lo_seed_alt", "hi_seed_alt"); show[num] <- lapply(show[num], function(v) round(v, 3))
  print(show, row.names = FALSE)

  pr <- R1[R1$family == "primary", ]
  stopifnot(nrow(pr) == 1L)
  final <- final_label8(pr$label, pass[vset])
  cat(sprintf("\n=== PRIMARY RESULT FOR C (S4 against A_adj, primary association) ===\nmetric %s; associated sites %d of %d; %s(S4) %.3f, %s(A_adj) %.3f; difference %.3f (95%% CI %.3f to %.3f)\n",
              pr$metric, pr$n_assoc, pr$n_sites, pr$metric, pr$est1, pr$metric, pr$est2, pr$diff, pr$lo, pr$hi))
  cat(sprintf("raw label: %s; P5 verdict %s %s -> FINAL LABEL: %s\n", pr$label, vset, if (pass[vset]) "PASSED" else "FAILED", final))
  cat(sprintf("seed 21300000: %s (95%% CI %.3f to %.3f) -> %s\n", R1$label_seed_alt[R1$family == "primary"], R1$lo_seed_alt[R1$family == "primary"], R1$hi_seed_alt[R1$family == "primary"],
              if (R1$borderline[R1$family == "primary"]) "label FLIPS: borderline (run1 label stands)" else "same label"))
  cat("Reported rows are not judged (P5 did not test them) and do not change the primary label.\n")

  # ---- per-site table and the most strongly associated sites ----
  gene <- sa$gene[match(st$site_id, sa$site_id)]
  out <- data.frame(site_id = st$site_id, gene = gene, uniprot = st$uniprot, uniprot_pos = st$uniprot_pos, S4 = st$S4, S3 = st$S3, A_adj = st$A_adj, A_unadj = st$A_unadj,
                    u_S4 = prank(st$S4), u_A_adj = prank(st$A_adj), miss_rate = st$miss_rate, bin = st$bin,
                    fdr_primary = AS$primary$fdr, cmp_primary = AS$primary$cmp, assoc_primary = AS$primary$y,
                    fdr_strict = AS$strict_pooledBH$fdr, cmp_strict = AS$strict_pooledBH$cmp, assoc_strict = AS$strict_pooledBH$y,
                    fdr_raw = AS$raw$fdr, cmp_raw = AS$raw$cmp, assoc_raw = AS$raw$y, stringsAsFactors = FALSE)
  fa <- file.path(tb, "08_C_site_assoc.tsv"); write.table(out, fa, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  top <- out[out$assoc_primary, ]; top <- top[order(top$fdr_primary, top$site_id), ]
  cat(sprintf("\n--- Associated sites (primary), smallest FDR first (first %d of %d); u_S4 and u_A_adj = percentile rank in the set (1 = top) ---\n", min(25L, nrow(top)), nrow(top)))
  if (nrow(top) > 0L) { tt <- utils::head(top[, c("site_id", "gene", "uniprot_pos", "fdr_primary", "cmp_primary", "u_S4", "u_A_adj", "bin")], 25L)
    tt$fdr_primary <- signif(tt$fdr_primary, 3); tt$u_S4 <- round(tt$u_S4, 3); tt$u_A_adj <- round(tt$u_A_adj, 3); print(tt, row.names = FALSE) }
  if (nrow(top) > 0L) cat(sprintf("Associated sites in the top half of S4: %d of %d; in the top half of A_adj: %d of %d\n", sum(top$u_S4 > 0.5), nrow(top), sum(top$u_A_adj > 0.5), nrow(top)))

  # ---- verdict file ----
  vf <- file.path(PROC, "08_C_verdict.txt")
  writeLines(c(sprintf("C_primary_final\t%s", final),
               sprintf("C_primary_raw_label\t%s", pr$label),
               sprintf("metric %s; associated sites %d of %d (FDR < 0.10, smallest over six primary comparisons, adjusted); P5 verdict used %s %s",
                       pr$metric, pr$n_assoc, pr$n_sites, vset, if (pass[vset]) "PASSED" else "FAILED"),
               sprintf("S4 %.4f, A_adj %.4f, difference %.4f (95%% CI %.4f to %.4f), seed %d run1, %d resamples", pr$est1, pr$est2, pr$diff, pr$lo, pr$hi, B8_MAIN, N_BOOT),
               sprintf("run1 and run2 content identical (md5 %s); seed %d label %s; borderline %s", m1, B8_ALT, R3$label[R3$family == "primary"],
                       if (R1$borderline[R1$family == "primary"]) "yes" else "no"),
               format(Sys.time(), "%Y-%m-%d %H:%M:%S")), vf)
  cat("\n--- Verdict file ---\n"); cat(readLines(vf), sep = "\n")
  cat(sprintf("\nmd5: %s %s; %s %s\n", basename(vf), unname(tools::md5sum(vf)), basename(fa), unname(tools::md5sum(fa))))
  for (nm in names(RR)) cat(sprintf("md5 08_C_results_%s.tsv %s\n", nm, unname(tools::md5sum(file.path(tb, sprintf("08_C_results_%s.tsv", nm))))))
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----
