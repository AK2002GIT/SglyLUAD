# SglyLUAD_07_controls_C.R   SglyLUAD. Written 2026-10-25.
# Files: this script + SglyLUAD_07_helpers.R (constants, score helpers, fast Simes, weighted bootstrap AUROC and Spearman, one P5 repeat, judging; sourced by
#        every section and every parallel worker) + SglyLUAD_05_helpers.R, SglyLUAD_04_helpers.R, SglyLUAD_03_helpers.R (unchanged; md5 checked in the code).
# HOW TO RUN: in RStudio, source("scripts/SglyLUAD_07_controls_C.R"). The three sections run in order; each one stops by itself
#   if the one before did not finish. A restart of section 2 continues from the saved repeats (results\tables\07_cache).
#   Logs: results\logs\07_section1_checks_timing.txt, 07_section2_runs.txt, 07_section3_verdict.txt; each ends with "# ---- END OF SECTION k ----".
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_07_controls_C.R (control P5 for C), 2026-10-25. Choices: 1A, 2A, 3A, 4A; text
# fixed. Written before any control was run and before any real association result for C was read. Script 07 reads no 05_SG_site_* table
# and computes no real subgroup p-value.
# 1. Inputs and guards. md5 of the 02_ outputs (md5_check_02), 04_TvN_site_adj_run1.tsv (346306982a5ad29d91047735626011e2), 04_TvN_site_unadj_run1.tsv
#    (b55c1316a30884edf987d7d7b5172464), 06_site_structure_features.tsv (6d798c2226b94b2cd504d576c63c1155) and the helper files 03, 04, 05 (SglyLUAD_05_helpers.R
#    dd3c27d7e3148f343accb6c589898f1c); 06_checks_verdict.txt must start with PASSED. The script stops on any mismatch. Language R (limma version
#    printed). load_inputs, pass_group, fit_unpaired, load_groups, make_design, md5_check_02 reused unchanged.
# 2. Analysis set. A Notebook site is in the set if (i) its status is mapped in the 06 table, (ii) it is in 04_TvN_site_adj_run1.tsv, and (iii)
#    n_<comparison>_adj > 0 in 02_site_table.tsv for at least one of EGFR, KRAS, C1 to C4 vs rest. Each Notebook site is one unit; sites sharing a UniProt
#    accession and position are kept and counted.
# 3. Structural score (D5, decision 1A, direction from script 6). Percentile rank u = mean rank / n within the set (ties averaged; higher u = higher score):
#    u1 pLDDT (higher = higher), u2 relative exposure (higher = higher, values above 1 kept), u3 in_domain (1 = higher), u4 distance to the nearest
#    functional site (nearer = higher, ranked among the sites with a distance). A site with no distance gets u4 = 0.5. Primary score
#    S4 = (u1 + u2 + u3 + u4) / 4; sensitivity score S3 = (u1 + u2 + u3) / 3, reported beside S4 everywhere. The script stops if pLDDT, exposure or
#    in_domain is missing for a site in the set.
# 4. Abundance ranking (decision 2A). Primary A_adj = |maxabs_logFC| from 04_TvN_site_adj_run1.tsv. A_unadj = |maxabs_logFC| from the unadjusted table,
#    reported beside it; a site not tested unadjusted is left out of that comparison only (count printed).
# 5. Site missing-value rate (fairness, analysis plan section 5) = share of missing cells over all glycoforms of the site in the 110 tumour columns of the
#    unadjusted matrix. Four quartile bins of near-equal size (ties broken by site_id order).
# 6. One P5 repeat. (a) One random permutation of the 110 tumours applied to the real groups of the six primary comparisons (sizes and overlaps stay
#    real: 38/72, 33/77, 31/79, 13/97, 30/80, 36/74). (b) Per comparison: D3 filter again on the adjusted matrix; fit_unpaired with the main-model design
#    (intercept + group). (c) Planting, analytic: for a planted site s in comparison k with sign d, every glycoform of s tested in k gets coefficient
#    b + d * delta, se and df unchanged, p = 2 * pt(-|t|, df) (exact for the main model; section 1 checks it against a full refit with delta added to the
#    group-1 values, tolerance 1e-8). (d) Site p = Simes over the site's tested glycoforms; site FDR = BH over the sites tested in that comparison (fast
#    version of the 04 site_table logic, checked against site_table on one shuffle); association FDR = smallest FDR over the comparisons where the site is
#    tested (none = 1); associated = FDR < 0.10. (e) D6 metric: with 20 or more associated sites, AUROC (Mann-Whitney, ties count 1/2) of each ranking for
#    associated against not, over the whole set; with fewer than 20, Spearman correlation of each ranking with -log10(site FDR). Difference = S4 - A_adj,
#    95% percentile CI from 2,000 paired bootstrap resamples over sites (the same resamples for every ranking); resamples that cannot be computed are
#    dropped and counted. Labels: Structure better = CI lower bound > +0.05; Abundance better = upper bound < -0.05; Equivalent = CI inside +-0.05;
#    Inconclusive otherwise. (f) Also reported every repeat, same resamples: S3 - A_adj, S4 - A_unadj, and S4 - A_adj within each missing-rate bin (same
#    metric as the pooled set; a bin with fewer than 2 associated sites gets NA).
# 7. Arms (decision 3A). Selection: (a) uniform among the half of the set with the highest S4; (b) the same for A_adj; (c) uniform among all sites (ties at
#    the cut broken by a seeded random order). Only sites tested in at least one comparison under the shuffle are eligible; each planted site's comparison
#    is drawn uniformly among those where it is tested, sign +-1 with probability 1/2; the shift goes on all its tested glycoforms in that comparison.
#    Arms: K = 100 x (a, b, c) x delta 1.0 (strong) and 0.58 (weak); K = 15 x (a, b, c) x delta 1.0; no planting. Ten arms, 100 repeats each, per run.
# 8. Pass rules (judged on S4 against A_adj). K = 100 strong: (a) Structure better in >= 80% of repeats; (b) Abundance better in >= 80%; (c) Structure
#    better <= 5% AND Abundance better <= 5% (decision 4A). K = 100 weak: (c) both directions <= 5%; (a), (b) reported. K = 15 strong (fallback check): the
#    same three rules. In each repeat the metric follows the D6 switch at 20 associated sites; the metric used is counted. Reported, not judged: the
#    no-planting arm, S3, A_unadj, the bins, Equivalent rates, mean AUROC/Spearman, associated counts. Verdict from seed 21000000 run1; run2 must have
#    identical content (md5 without the run column); seed 21100000 is a stability check (a flip there is reported as borderline, the run1 label stands).
# 9. Use in script 08: the K = 100 verdict if the real data has 20 or more associated sites, the K = 15 verdict otherwise. If (a) or (b) failed: a real
#    Equivalent or Inconclusive becomes "Inconclusive, test not sensitive"; a real Better call stays with the flag "low-sensitivity". If (c) failed in one
#    direction: a real call in that direction becomes "Inconclusive, test not sensitive".
# 10. Seeds. Base B, repeat r (1..100): shuffle B + r (shared by all arms of the repeat); planting for arm j (1..10) B + 1000 j + r; bootstrap
#    B + 20000 + 1000 j + r. B = 21000000 run1 and run2, 21100000 run1. Overlap check against every earlier base, SqnPAN included. Results do not depend
#    on the number of parallel workers.
# 11. Section 1 (no association computed): guards, set size, feature summaries, Spearman correlations between S4, S3, A_adj, A_unadj and the missing rate
#    (descriptive); synthetic tests (AUROC against wilcox.test, Simes/BH against site_table, analytic planting against a refit, label rule on fixed CIs,
#    metric switch at 20); timing of two repeats of all arms (projection called a guess). Section 2: the three runs (parallel workers, progress lines,
#    restartable). Section 3: verdict, tables, run comparison. Outputs: data\processed\07_site_scores.tsv (for script 08), data\processed\07_P5_verdict.txt,
#    results\tables\07_P5_*, logs 07_section1 to 3.
# 12. Any change after a control has run is a dated amendment and is called post hoc.
# Details fixed while writing the code, before any data (no effect on the approved rules):
# - Seeds B + 90000 (tie-break order of the top halves, per base) and B + 90001 to 90003 (synthetic tests of section 1), inside the seed check.
# - The repeats work on the glycoform rows with at least 10 measured tumour values (a row with fewer cannot pass the D3 filter: 5 per group needed);
#   section 1 checks that the real D3 flags of the six comparisons are reproduced from this reduced matrix.
# - BH of the site FDR runs over all sites tested in the comparison (as in script 05), and the set sites are read from it.
# - A CI is computed only if at least 100 of the 2,000 resamples could be computed; otherwise the label is "NA" (counted as no Better label).
# - The bootstrap is done with resample weights (how often each site is drawn); section 1 checks weighted AUROC and Spearman against the plain formulas on
#   expanded resamples. The point estimate is the value on the original sites.
# - Section 3 stops without a verdict file if run1 and run2 of seed 21000000 differ in content.
# PRESPEC-END

# ======================================================================================
# SECTION 1: checks, analysis set, scores, synthetic tests, timing (no association computed)
# ======================================================================================
root  <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
cache <- file.path(root, "results/tables/07_cache")
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
ok1 <- file.path(cache, "section1_ok.txt"); if (file.exists(ok1)) invisible(file.remove(ok1))
sink(file.path(root, "results/logs/07_section1_checks_timing.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_07_helpers.R"))
  H7_SIG <- unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_07_helpers.R")))
  cat("SglyLUAD_07_controls_C.R, section 1: checks, analysis set, scores, synthetic tests, timing\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "; limma", as.character(utils::packageVersion("limma")), "; RNGkind:", paste(RNGkind(), collapse = " / "), "\n")
  cat("SglyLUAD_05_helpers.R md5 checked:", H5_MD5, "(04 and 03 checked inside it)\n")
  cat("SglyLUAD_07_helpers.R md5 (stamped into the cache):", H7_SIG, "\n")
  cat("SglyLUAD_07_controls_C.R md5:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_07_controls_C.R"))), "\n\n")

  check_p5_seeds()
  cat(sprintf("Seed check passed: bases %d (run1, run2) and %d (run1); %d seeds per base, no overlap with each other or with earlier bases (+0 to 99,999).\n\n",
              P5_SEED_MAIN, P5_SEED_ALT, length(all_p5_seeds(P5_SEED_MAIN))))

  cat("--- md5 of the 02_ outputs ---\n"); md5_check_02()
  f04a <- file.path(root, "results/tables/04_TvN_site_adj_run1.tsv"); f04u <- file.path(root, "results/tables/04_TvN_site_unadj_run1.tsv")
  f06  <- file.path(PROC, "06_site_structure_features.tsv"); fv6 <- file.path(PROC, "06_checks_verdict.txt")
  m <- data.frame(file = basename(c(f04a, f04u, f06)), observed = unname(tools::md5sum(c(f04a, f04u, f06))), expected = c(MD5_04_ADJ, MD5_04_UNADJ, MD5_06))
  m$match <- m$observed == m$expected
  cat("\n--- md5 of the 04 site tables and the 06 table ---\n"); print(m, row.names = FALSE)
  if (!all(m$match)) stop("An md5 differs from the expected values. Stopping.")
  v6 <- readLines(fv6, warn = FALSE)
  cat("06_checks_verdict.txt first line:", v6[1], "\n")
  if (!identical(trimws(v6[1]), "PASSED")) stop("06_checks_verdict.txt does not say PASSED. Stopping.")

  inp <- load_inputs(); g <- load_groups(inp$st)
  tum <- which(inp$st$type == "T"); stopifnot(length(tum) == 110L)
  g1 <- list(); g2 <- list()
  for (k in CMP_PRIMARY) {
    a <- which(g[[k]] %in% 1L); b <- which(g[[k]] %in% 2L)
    stopifnot(all(a %in% tum), all(b %in% tum), length(intersect(a, b)) == 0L, length(a) == EXP_MAIN[k, 1], length(b) == EXP_MAIN[k, 2])
    g1[[k]] <- match(a, tum); g2[[k]] <- match(b, tum)
  }
  cat("\nGroup sizes of the six primary comparisons (group 1 / group 2):", paste(sprintf("%s %d/%d", CMP_PRIMARY, lengths(g1), lengths(g2)), collapse = ", "), "\n")
  cand <- which(rowSums(inp$obsA[, tum, drop = FALSE]) >= 2L * MIN_N)
  A_t <- inp$A[cand, tum, drop = FALSE]; obs_t <- !is.na(A_t)
  all_sites <- unique(inp$info$site_id); site_code <- match(inp$info$site_id[cand], all_sites)
  cat(sprintf("Glycoform rows with >= %d measured tumour values (adjusted matrix): %s of %s\n", 2L * MIN_N, fmt(length(cand)), fmt(nrow(inp$A))))
  for (k in CMP_PRIMARY) {
    rows <- cand[which(pass_group(obs_t, g1[[k]]) & pass_group(obs_t, g2[[k]]))]
    if (!identical(as.integer(rows), as.integer(which(inp$flags[[paste0(k, "__pass_adj")]])))) stop(sprintf("D3 flags of %s not reproduced from the reduced matrix.", k))
  }
  cat("Real D3 flags (adjusted) of the six comparisons reproduced from the reduced matrix: yes\n")

  # ---- analysis set (point 2) ----
  f6 <- read.delim(f06, stringsAsFactors = FALSE, na.strings = "NA", check.names = FALSE)
  sa <- read.delim(f04a, stringsAsFactors = FALSE, check.names = FALSE); su <- read.delim(f04u, stringsAsFactors = FALSE, check.names = FALSE)
  s2 <- read.delim(file.path(PROC, "02_site_table.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
  ncols <- paste0("n_", CMP_PRIMARY, "_adj"); stopifnot(all(ncols %in% names(s2)), !anyDuplicated(f6$site_id), !anyDuplicated(sa$site_id), !anyDuplicated(s2$site_id))
  mapped <- f6$site_id[f6$status == "mapped"]
  tested_sg <- s2$site_id[rowSums(s2[, ncols] > 0) > 0]
  set_ids <- sort(intersect(intersect(mapped, sa$site_id), tested_sg))
  cat(sprintf("\n--- Analysis set ---\nmapped in 06: %s; in 04 adjusted site table: %s; both: %s; of these tested in >= 1 primary comparison (02_site_table): %s = analysis set\n",
              fmt(length(mapped)), fmt(nrow(sa)), fmt(length(intersect(mapped, sa$site_id))), fmt(length(set_ids))))
  m6 <- f6[match(set_ids, f6$site_id), ]
  st7 <- data.frame(site_id = set_ids, uniprot = m6$uniprot, uniprot_pos = m6$uniprot_pos, plddt = as.numeric(m6$plddt), rsa = as.numeric(m6$rsa),
                    in_domain = as.integer(m6$in_domain), dist = as.numeric(m6$dist_nearest_site), func_flag = m6$func_flag,
                    fragment_model = m6$fragment_model, stringsAsFactors = FALSE)
  if (anyNA(st7$plddt) || anyNA(st7$rsa) || anyNA(st7$in_domain)) stop("pLDDT, exposure or in_domain missing for a site in the set. Stopping (point 3).")
  stopifnot(all(st7$in_domain %in% 0:1), identical(is.na(st7$dist), st7$func_flag != "none"))
  st7$u1 <- prank(st7$plddt); st7$u2 <- prank(st7$rsa); st7$u3 <- prank(st7$in_domain)
  st7$u4 <- 0.5; h <- !is.na(st7$dist); st7$u4[h] <- prank(-st7$dist[h])
  st7$S4 <- (st7$u1 + st7$u2 + st7$u3 + st7$u4) / 4; st7$S3 <- (st7$u1 + st7$u2 + st7$u3) / 3
  st7$A_adj <- abs(sa$maxabs_logFC[match(set_ids, sa$site_id)]); stopifnot(!anyNA(st7$A_adj))
  st7$A_unadj <- abs(su$maxabs_logFC[match(set_ids, su$site_id)])
  nmiss <- rowSums(is.na(inp$U[, tum, drop = FALSE]))
  ms <- rowsum(nmiss, inp$info$site_id); ng <- table(inp$info$site_id)
  st7$miss_rate <- unname(ms[set_ids, 1]) / (as.integer(ng[set_ids]) * length(tum))
  st7$bin <- as.integer(ceiling(4 * rank(st7$miss_rate, ties.method = "first") / nrow(st7)))
  st7$n_primary_tested_real <- unname(rowSums(s2[match(set_ids, s2$site_id), ncols] > 0))
  stopifnot(!anyNA(st7$miss_rate), all(st7$bin %in% 1:4))
  n7 <- nrow(st7)
  key <- paste(st7$uniprot, st7$uniprot_pos)
  cat(sprintf("Sites with a distance: %s of %s (%.1f%%); func_flag: %s\n", fmt(sum(h)), fmt(n7), 100 * mean(h),
              paste(names(table(st7$func_flag)), table(st7$func_flag), sep = " ", collapse = ", ")))
  cat(sprintf("In a UniProt domain: %.1f%%; pLDDT median %.1f (%.1f%% >= 70); exposure median %.3f; fragment models %d\n",
              100 * mean(st7$in_domain), stats::median(st7$plddt), 100 * mean(st7$plddt >= 70), stats::median(st7$rsa), sum(st7$fragment_model %in% c(1, "1", TRUE, "True"))))
  cat(sprintf("Sites sharing a UniProt accession and position with another set site (kept): %d\n", sum(duplicated(key) | duplicated(key, fromLast = TRUE))))
  cat(sprintf("Sites without an unadjusted tumour vs normal value (left out of S4 vs A_unadj only): %d\n", sum(is.na(st7$A_unadj))))
  cat("Real primary comparisons in which the set sites pass the D3 filter (count of sites by number of comparisons):\n"); print(table(st7$n_primary_tested_real))
  cat("Missing-value bins (unadjusted, 110 tumours): sites and range of the missing rate per bin\n")
  print(do.call(rbind, lapply(1:4, function(b) data.frame(bin = b, n = sum(st7$bin == b), min = round(min(st7$miss_rate[st7$bin == b]), 3),
                                                          max = round(max(st7$miss_rate[st7$bin == b]), 3)))), row.names = FALSE)
  cat("\nSpearman correlations between the features, the scores, the abundance rankings and the missing rate (descriptive, no association):\n")
  print(round(stats::cor(st7[, c("u1", "u2", "u3", "u4", "S4", "S3", "A_adj", "A_unadj", "miss_rate")], method = "spearman", use = "pairwise.complete.obs"), 3))

  # ---- synthetic tests (point 11) ----
  cat("\n--- Synthetic tests ---\n")
  set.seed(P5_SEED_MAIN + 90001L)
  x <- round(stats::rnorm(300), 1); y <- stats::runif(300) < 0.2; zz <- round(stats::runif(300), 2); xr <- stats::rnorm(300)
  w_ref <- unname(suppressWarnings(stats::wilcox.test(x[y], x[!y], exact = FALSE)$statistic)) / (sum(y) * sum(!y))
  d1 <- abs(wauc(x, y, matrix(1L, 300, 1)) - w_ref)
  cat(sprintf("1. AUROC (ties 1/2) against wilcox.test W / (n1 n0): difference %.2e\n", d1)); stopifnot(d1 < 1e-12)
  Wb <- boot_weights(300, P5_SEED_MAIN + 90002L)
  d2a <- 0; d2s <- 0
  for (cc in c(2L, 3L, 1000L, ncol(Wb))) {
    e <- rep(seq_len(300), Wb[, cc]); Wc <- Wb[, cc, drop = FALSE]
    d2a <- max(d2a, abs(wauc(x[e], y[e], matrix(1L, length(e), 1)) - wauc(x, y, Wc)))
    d2s <- max(d2s, abs(stats::cor(x[e], zz[e], method = "spearman") - wspear_R(wmidrank(x, Wc), wmidrank(zz, Wc), Wc)))
  }
  cat(sprintf("2. Weighted resample against the expanded resample (4 resamples): AUROC %.2e, Spearman %.2e\n", d2a, d2s)); stopifnot(d2a < 1e-12, d2s < 1e-10)
  lab_ok <- identical(c(label_ci(0.06, 0.2), label_ci(-0.2, -0.06), label_ci(-0.04, 0.04), label_ci(0.02, 0.1), label_ci(0.05, 0.1), label_ci(NA, 0.1)),
                      c("Structure_better", "Abundance_better", "Equivalent", "Inconclusive", "Inconclusive", "NA"))
  sw_ok <- identical(c(choose_metric(19L), choose_metric(20L)), c("Spearman", "AUROC"))
  cat("3. Label rule on fixed CIs:", lab_ok, "; metric switch at 20 associated sites:", sw_ok, "\n"); stopifnot(lab_ok, sw_ok)
  xp <- as.numeric(y) + stats::rnorm(300, sd = 0.01)
  e1 <- compare_pair(xp, xr, y, zz, Wb, "AUROC")$label; e2 <- compare_pair(xr, xp, y, zz, Wb, "AUROC")$label; e3 <- compare_pair(xr, xr, y, zz, Wb, "AUROC")$label
  e4 <- compare_pair(zz, xr, y, zz, Wb, "Spearman")$label
  cat("4. End to end: perfect against random", e1, "; random against perfect", e2, "; ranking against itself", e3, "; Spearman, z against random", e4, "\n")
  stopifnot(e1 == "Structure_better", e2 == "Abundance_better", e3 == "Equivalent", e4 == "Structure_better")

  D <- list(A = A_t, obs = obs_t, cand = cand, site_code = site_code, all_sites = all_sites, g1 = unname(g1), g2 = unname(g2), set = st7,
            set_code = match(set_ids, all_sites))
  stopifnot(!anyNA(D$set_code), !anyNA(D$site_code))
  fits <- shuffle_fits(1L, P5_SEED_MAIN, D)
  f <- fits[["EGFR"]]
  stb <- site_table(data.frame(p = f$p, logFC = f$b), rep("none", length(f$rows)), cand[f$rows], inp$info)
  fs <- fast_simes(f$p, f$site); mm <- match(stb$site_id, all_sites[fs$code])
  stopifnot(!anyNA(mm), length(mm) == length(fs$code))
  d5 <- max(abs(stb$simes_p - fs$simes_p[mm]), abs(stb$simes_fdr - fs$fdr[mm]))
  cat(sprintf("5. Fast Simes + BH against site_table (SglyLUAD_04_helpers.R), shuffled EGFR, %d sites: largest difference %.2e\n", nrow(stb), d5)); stopifnot(d5 < 1e-12)
  set.seed(P5_SEED_MAIN + 90003L)
  us <- unique(f$site); pick <- us[sample.int(length(us), 30L)]; sg <- ifelse(sample.int(2L, 30L, replace = TRUE) == 1L, 1, -1)
  idx <- which(f$site %in% pick); s_row <- sg[match(f$site[idx], pick)]
  X <- D$A[f$rows, c(f$g1, f$g2), drop = FALSE]; n1 <- length(f$g1)
  X[idx, seq_len(n1)] <- X[idx, seq_len(n1)] + s_row * 1.0
  ref <- fit_unpaired(X, make_design(NULL, f$g1, f$g2, "main"))
  b2 <- f$b; b2[idx] <- b2[idx] + s_row; t_an <- b2 / f$se; p_an <- 2 * stats::pt(-abs(t_an), f$df)
  stopifnot(!anyNA(ref$p))
  d6t <- max(abs(ref$logFC / ref$se - t_an) / pmax(1, abs(t_an))); d6p <- max(abs(ref$p - p_an))
  cat(sprintf("6. Analytic planting against a full refit (30 sites, %d glycoforms shifted by 1.0): t %.2e, p %.2e\n", length(idx), d6t, d6p)); stopifnot(d6t < 1e-8, d6p < 1e-8)
  cat(sprintf("   Repeat 1 shuffle: set sites not tested in any comparison: %d of %d; rows dropped for design rank: %s\n",
              sum(!(D$set_code %in% unlist(lapply(fits, `[[`, "site")))), n7, paste(sapply(fits, `[[`, "n_dropped"), collapse = "/")))
  cat("All synthetic tests passed.\n")

  # ---- timing (two repeats of all ten arms, one worker) ----
  tops <- list(S4 = top_half(st7$S4, P5_SEED_MAIN), A = top_half(st7$A_adj, P5_SEED_MAIN))
  invisible(gc(reset = TRUE))
  tt <- c(system.time(invisible(one_repeat(1L, P5_SEED_MAIN, D, tops)))["elapsed"], system.time(invisible(one_repeat(2L, P5_SEED_MAIN, D, tops)))["elapsed"])
  gcx <- gc(); peak <- sum(gcx[, ncol(gcx)])
  nc <- suppressWarnings(parallel::detectCores(logical = FALSE)); if (is.na(nc)) nc <- 2L
  NW <- max(1L, min(6L, nc - 1L))
  cat(sprintf("\n--- Timing ---\nOne repeat (10 arms, 6 limma fits, 2,000 resamples per arm): %.1f and %.1f s; peak memory of this R session about %.0f Mb; data object %.0f Mb\n",
              tt[1], tt[2], peak, as.numeric(utils::object.size(D)) / 2^20))
  cat(sprintf("Workers for section 2: %d (physical cores %d). Projected section 2 time: %.0f minutes for 3 runs x 100 repeats (a GUESS from two repeats).\n",
              NW, nc, mean(tt) * N_REP7 * 3 / NW * 1.2 / 60))

  saveRDS(D, file.path(cache, sprintf("07_D_%s.rds", substr(H7_SIG, 1, 8))))
  out <- st7; names(out)[names(out) == "dist"] <- "dist_nearest_site"
  fo <- file.path(PROC, "07_site_scores.tsv"); write.table(out, fo, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  cat(sprintf("\nSaved: %s (%d rows, md5 %s) and the data object for the workers in results\\tables\\07_cache\n", fo, nrow(out), unname(tools::md5sum(fo))))
  writeLines(c(H7_SIG, format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ok1)
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: the three P5 runs (parallel, restartable)
# ======================================================================================
root  <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
cache <- file.path(root, "results/tables/07_cache")
ok1 <- file.path(cache, "section1_ok.txt"); ok2 <- file.path(cache, "section2_ok.txt"); if (file.exists(ok2)) invisible(file.remove(ok2))
sink(file.path(root, "results/logs/07_section2_runs.txt"), split = TRUE)
cl <- NULL
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_07_helpers.R"))
  H7_SIG <- unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_07_helpers.R")))
  cat("SglyLUAD_07_controls_C.R, section 2: P5 runs\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  if (!file.exists(ok1) || readLines(ok1, warn = FALSE)[1] != H7_SIG) stop("Section 1 did not finish with the current SglyLUAD_07_helpers.R. Run section 1 first.")
  Dfile <- file.path(cache, sprintf("07_D_%s.rds", substr(H7_SIG, 1, 8)))
  D <- readRDS(Dfile)
  nc <- suppressWarnings(parallel::detectCores(logical = FALSE)); if (is.na(nc)) nc <- 2L
  NW <- max(1L, min(6L, nc - 1L))
  cat(sprintf("Analysis set %d sites; %d workers\n", nrow(D$set), NW))
  cl <- parallel::makeCluster(NW)
  parallel::clusterExport(cl, c("root", "Dfile"), envir = globalenv())
  invisible(parallel::clusterEvalQ(cl, { source(file.path(root, "scripts/SglyLUAD_07_helpers.R")); D <- readRDS(Dfile); NULL }))
  work <- function(r, B, tops, files) { res <- one_repeat(r, B, D, tops); saveRDS(res, files[r]); r }
  environment(work) <- globalenv()
  for (ru in P5_RUNS) {
    tag <- p5_tag(ru); B <- ru$base; t1 <- Sys.time()
    tops <- list(S4 = top_half(D$set$S4, B), A = top_half(D$set$A_adj, B))
    files <- file.path(cache, sprintf("P5_%s_rep%03d_%s.rds", tag, seq_len(N_REP7), substr(H7_SIG, 1, 8)))
    todo <- which(!file.exists(files))
    cat(sprintf("\n%s: %d of %d repeats already saved, %d to run\n", tag, N_REP7 - length(todo), N_REP7, length(todo)))
    if (length(todo) > 0L) for (ch in split(todo, ceiling(seq_along(todo) / (2L * NW)))) {
      invisible(parallel::clusterApplyLB(cl, ch, work, B = B, tops = tops, files = files))
      cat(sprintf("  %s: %d of %d repeats done, %.1f min\n", tag, sum(file.exists(files)), N_REP7, as.numeric(difftime(Sys.time(), t1, units = "mins")))); flush.console()
    }
    R <- do.call(rbind, lapply(files, readRDS)); R$run <- tag
    stopifnot(nrow(R) == N_REP7 * nrow(ARMS), setequal(unique(R$arm), ARMS$name))
    fr <- file.path(root, "results/tables", sprintf("07_P5_repeats_%s.tsv", tag))
    write.table(R, fr, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    cat(sprintf("  saved %s (%d rows, md5 %s), run time %.1f min\n", basename(fr), nrow(R), unname(tools::md5sum(fr)), as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  }
  writeLines(c(H7_SIG, format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ok2)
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
# SECTION 3: verdict, summary tables, run comparison
# ======================================================================================
root  <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
cache <- file.path(root, "results/tables/07_cache")
ok2 <- file.path(cache, "section2_ok.txt")
sink(file.path(root, "results/logs/07_section3_verdict.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_07_helpers.R"))
  H7_SIG <- unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_07_helpers.R")))
  cat("SglyLUAD_07_controls_C.R, section 3: verdict\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  if (!file.exists(ok2) || readLines(ok2, warn = FALSE)[1] != H7_SIG) stop("Section 2 did not finish with the current SglyLUAD_07_helpers.R. Run section 2 first.")
  tb <- file.path(root, "results/tables")
  RR <- lapply(P5_RUNS, function(ru) read.delim(file.path(tb, sprintf("07_P5_repeats_%s.tsv", p5_tag(ru))), stringsAsFactors = FALSE, check.names = FALSE,
                                                na.strings = "NA", colClasses = c(label = "character", label_S3 = "character", label_unadj = "character")))
  names(RR) <- sapply(P5_RUNS, p5_tag)
  for (i in seq_along(RR)) for (cn in grep("label", names(RR[[i]]), value = TRUE)) RR[[i]][[cn]][is.na(RR[[i]][[cn]])] <- "NA"
  cmd5 <- function(R) { tf <- tempfile(); write.table(R[, setdiff(names(R), "run")], tf, sep = "\t", quote = FALSE, row.names = FALSE); m <- unname(tools::md5sum(tf)); unlink(tf); m }
  m1 <- cmd5(RR[[1]]); m2 <- cmd5(RR[[2]])
  cat(sprintf("Content md5 without the run column: %s run1 %s, run2 %s -> %s\n", P5_SEED_MAIN, m1, m2, if (m1 == m2) "identical" else "DIFFERENT"))
  if (m1 != m2) stop("run1 and run2 of seed 21000000 differ in content. No verdict written (point 8).")

  J1 <- judge_p5(RR[[1]]); J3 <- judge_p5(RR[[3]])
  JJ <- data.frame(J1, observed_seed_alt = J3$observed, pass_seed_alt = J3$pass, borderline = J1$pass != J3$pass)
  cat("\n--- Pass rules (judged on S4 against A_adj; verdict from seed 21000000 run1; seed 21100000 beside it) ---\n")
  print(format(JJ, digits = 3), row.names = FALSE)
  v100 <- all(J1$pass[J1$set == "K100"]); v15 <- all(J1$pass[J1$set == "K15_fallback"])
  S <- do.call(rbind, lapply(names(RR), function(nm) summarise_p5(RR[[nm]], nm)))
  fs <- file.path(tb, "07_P5_summary.tsv"); write.table(S, fs, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  fj <- file.path(tb, "07_P5_rules.tsv"); write.table(JJ, fj, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  s1 <- S[S$run == names(RR)[1], ]
  cat("\n--- Run1: label counts per arm, primary comparison (S4 vs A_adj), with associated sites and metric used ---\n")
  print(format(s1[s1$comparison == "primary", c("arm", "n_Structure_better", "n_Abundance_better", "n_Equivalent", "n_Inconclusive", "n_NA", "median_n_assoc",
                                                  "n_AUROC", "n_Spearman", "mean_e_S4", "mean_e_Aadj", "median_diff")], digits = 3), row.names = FALSE)
  cat("\n--- Run1: reported comparisons (S3 vs A_adj; S4 vs A_unadj) ---\n")
  print(format(s1[s1$comparison %in% c("S3_vs_Aadj", "S4_vs_Aunadj"), c("arm", "comparison", "n_Structure_better", "n_Abundance_better", "n_Equivalent", "n_Inconclusive", "n_NA", "median_diff")], digits = 3), row.names = FALSE)
  cat("\n--- Run1: fairness bins (S4 vs A_adj within missing-rate quartiles; bin 1 = fewest missing) ---\n")
  print(format(s1[grepl("^bin", s1$comparison), c("arm", "comparison", "n_Structure_better", "n_Abundance_better", "n_Equivalent", "n_Inconclusive", "n_NA", "median_diff")], digits = 3), row.names = FALSE)
  R1 <- RR[[1]]
  cat("\n--- Run1: planted sites found as associated (median of n_assoc_planted / K) and associated sites in the no-planting arm ---\n")
  print(do.call(rbind, lapply(ARMS$name, function(nm) { x <- R1[R1$arm == nm, ]; data.frame(arm = nm, median_assoc = stats::median(x$n_assoc),
         median_planted_found = stats::median(x$n_assoc_planted), max_assoc = max(x$n_assoc), median_untested = stats::median(x$n_untested)) })), row.names = FALSE)

  fails <- JJ[!JJ$pass, ]
  cons <- c()
  for (st in c("K100", "K15_fallback")) {
    x <- JJ[JJ$set == st, ]
    if (any(!x$pass[grepl("a_structure|b_abundance", x$arm)])) cons <- c(cons, sprintf("%s: (a) or (b) failed -> a real Equivalent or Inconclusive becomes 'Inconclusive, test not sensitive'; a real Better call stays with the flag 'low-sensitivity'.", st))
    if (any(!x$pass[grepl("c_random", x$arm) & grepl("^Structure", x$rule)])) cons <- c(cons, sprintf("%s: (c) failed for Structure better -> a real 'Structure better' becomes 'Inconclusive, test not sensitive'.", st))
    if (any(!x$pass[grepl("c_random", x$arm) & grepl("^Abundance", x$rule)])) cons <- c(cons, sprintf("%s: (c) failed for Abundance better -> a real 'Abundance better' becomes 'Inconclusive, test not sensitive'.", st))
  }
  vf <- file.path(PROC, "07_P5_verdict.txt")
  writeLines(c(sprintf("P5_K100\t%s", if (v100) "PASSED" else "FAILED"),
               sprintf("P5_K15_fallback\t%s", if (v15) "PASSED" else "FAILED"),
               format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
               sprintf("verdict from seed %d run1; run1 and run2 content identical (md5 %s)", P5_SEED_MAIN, m1),
               sprintf("borderline rules (flip under seed %d): %s", P5_SEED_ALT, if (any(JJ$borderline)) paste(paste(JJ$arm, JJ$rule)[JJ$borderline], collapse = "; ") else "none"),
               sprintf("failed rules: %s", if (nrow(fails)) paste(paste(fails$arm, fails$rule), collapse = "; ") else "none"),
               "use in script 08: the K100 verdict if the real data has >= 20 associated sites, the K15_fallback verdict otherwise (pre-specification point 9)",
               if (length(cons)) cons else "consequences: none (all rules passed)"), vf)
  cat("\n--- Verdict file ---\n"); cat(readLines(vf), sep = "\n")
  cat(sprintf("\nmd5: %s %s; %s %s; %s %s\n", basename(vf), unname(tools::md5sum(vf)), basename(fs), unname(tools::md5sum(fs)), basename(fj), unname(tools::md5sum(fj))))
  for (nm in names(RR)) cat(sprintf("md5 07_P5_repeats_%s.tsv %s\n", nm, unname(tools::md5sum(file.path(tb, sprintf("07_P5_repeats_%s.tsv", nm))))))
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----
