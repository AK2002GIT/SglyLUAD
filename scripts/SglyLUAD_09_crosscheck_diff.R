# SglyLUAD_09_crosscheck_diff.R   SglyLUAD. Written 2026-10-25.
# Files: this script + SglyLUAD_09_helpers.R (functions, constants) + SglyLUAD_03_helpers.R (unchanged; md5 checked in the code, used for ROOT, PROC, FDR_CUT, MIN_N).
# HOW TO RUN: in RStudio, source("scripts/SglyLUAD_09_crosscheck_diff.R"). The two sections run in order; section 2 stops by itself
#   if section 1 did not finish. Logs: results\logs\09_section1_checks.txt, 09_section2_result.txt; each ends with "# ---- END OF SECTION k ----".
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_09_crosscheck_diff.R (labelled cross-check with the Notebook authors' LUAD diff files), 2026-10-25. Choices:
# 1B, 2A, 3A; text fixed. Written before any value of the authors' diff files was read. Before approval only
# headers, row counts, the key column, the key overlap with our 04 table and the five distinct Significance strings (D, NS, S-D, S-U, U) were looked at.
# The cross-check is LABELLED. The B and C labels are fixed and are not changed by it; every difference is reported, none is hidden.
# The LUAD folder of the authors holds tumour vs normal files only (glyco, protein, phospho-site, RNA, KEGG); there are no subgroup diff files, so the
# subgroup results (EGFR, KRAS, C1 to C4) cannot be cross-checked. Earlier notes that said subgroup diff files exist were wrong.
# 1. Inputs and guards. md5 of glyco_diff_tumor_nat.tsv (0bb51c5b708ac2561db7e9151d90d9eb) and protein_diff_tumor_nat.tsv (d1d059a0e82a11937bd9484c474c8a6d),
#    of 04_TvN_glycoform_run1.tsv (81ff88308f9f7112725133ef401c2e5a), 04_TvN_site_unadj_run1.tsv (b55c1316a30884edf987d7d7b5172464) and
#    04_TvN_site_adj_run1.tsv (346306982a5ad29d91047735626011e2), and of SglyLUAD_03_helpers.R (563301968bc48dd0c2101e3c8a92a540). The script stops on any mismatch.
#    Exact header guards for the authors' files (8 columns) and for our 04 glycoform table (24 columns); the authors' keys unique and no missing value; every
#    key has four parts and a glycan fitting N#H#F#S#G#. Counts seen in the structure look are guarded: authors 8,374 glycoform rows and 10,218 protein rows,
#    shared glycoforms 8,366, authors-only 8, ours-only 10; our label_unadj counts 1,446 Changed_up, 1,272 Changed_down, 1,383 Equivalent, 4,275 Inconclusive;
#    sites with at least one Changed glycoform in 04_TvN_site_unadj 732; our POSTN N599 fucosylated rows 14 up, 1 down, 5 not changed (P1 of script 03).
# 2. Matching. Exact match of the authors' Feature to our id. Unmatched glycoforms are counted and not used. Main comparison = our unadjusted matrix, because the
#    authors did not adjust for protein (the Notebook values are median-normalised log ratios to the pooled reference). The adjusted values are shown beside it.
# 3. Effect size. Our logFC_unadj (mean paired difference, complete pairs) against the authors' Log2FC(mean) = PRIMARY. Beside, not judged: against
#    Log2FC(median); our logFC_adj against Log2FC(mean); Spearman of -log10 p (our paired limma p against their unpaired Wilcoxon p). Metrics: Spearman,
#    Pearson, median absolute difference, share with the same sign (pairs where both are non-zero). No random step, so no seed is used.
# 4. Reading rule (decision 2A; the cut-offs are a guess of what "same data, different test" should give and were not tested on data):
#    Consistent = Spearman >= 0.90 and median absolute difference <= 0.10; Partly consistent = Spearman >= 0.70 (and not Consistent); Not consistent = below.
#    Applied to the primary glycoform comparison and, with the same cut-offs, to the protein comparison (point 8). Nothing else gets a verdict.
# 5. Calls. The authors' call = Changed-up (Significance S-U), Changed-down (S-D) or not changed (D, NS, U). That S stands for significant, U for up and D for
#    down is an inference [not confirmed, no Supplement seen]; the code guards the sign (S-U median log2FC > 0, S-D < 0) and prints the range of FDR and |log2FC|
#    per category to document their rule. Our call = final label_unadj (Changed_up, Changed_down, anything else = not changed). Reported, not judged: the
#    table of the five authors' strings against our four labels; the number of glycoforms Changed in both with the same direction, with opposite direction,
#    in ours only and in theirs only; the share of our Changed calls that they also call in the same direction and the reverse; a 3-class Cohen's kappa
#    (up, down, none). Beside (decision 3A): our paired-test calls at the authors' cut-off (our BH FDR < 0.05 and |logFC_unadj| >= 1, not a label), the
#    number of such glycoforms and the same measures against their calls.
# 6. Sites. A site counts as changed if at least one of its shared glycoforms is called Changed. Counts of sites changed in ours, in theirs, in both, in one
#    only. Reported, not judged. Site key = the first three parts of the glycoform key (guarded to equal our site_id).
# 7. Published control, not blind (Notebook paper): POSTN N599 glycoforms with F >= 1 (fucosylated-only and fucosylated + sialylated). Counts of their calls
#    (S-U, S-D, other) on our tested rows and on all authors' rows, beside our 14 up / 1 down / 5 not changed. Reported, not judged.
# 8. Protein check (decision 1B). Our 02_protein_centred.rds (each protein row centred on its own median, amendment 4): per gene, mean tumour minus normal over
#    complete pairs (the same 101 pairs), genes with at least 5 pairs. Compared with the authors' protein_diff Log2FC(mean) (primary) and Log2FC(median)
#    (beside) by the same metrics and the reading rule of point 4. It checks the protein join and centring that feed every adjusted value.
# 9. Reproducibility. Section 2 runs the whole comparison twice; the four tables must be byte-identical (md5), otherwise no verdict is written.
#    Verdict lines in data\processed\09_crosscheck_verdict.txt.
# 10. Placement (analysis plan rule 8): a cross-check that answered goes into Methods and Results as one short paragraph; details in the Supplement. Not blind:
#     the Notebook paper reports LUAD tumour vs normal patterns and the POSTN glycoforms; the authors' diff files were opened only now, after B and C were fixed.
# PRESPEC-END

# ======================================================================================
# SECTION 1: checks, structure of the inputs, synthetic tests
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/09_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  f3 <- file.path(root, "scripts/SglyLUAD_03_helpers.R")
  if (unname(tools::md5sum(f3)) != "563301968bc48dd0c2101e3c8a92a540") stop("SglyLUAD_03_helpers.R md5 differs. Stopping.")
  source(f3)
  source(file.path(root, "scripts/SglyLUAD_09_helpers.R"))
  cat("SglyLUAD_09_crosscheck_diff.R, section 1: checks, structure of the inputs, synthetic tests\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "\n")
  cat("SglyLUAD_03_helpers.R md5 checked: 563301968bc48dd0c2101e3c8a92a540\n")
  cat("SglyLUAD_09_helpers.R md5:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_09_helpers.R"))), "\n")
  cat("SglyLUAD_09_crosscheck_diff.R md5:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_09_crosscheck_diff.R"))), "\n\n")

  # ---- md5 of the inputs ----
  tb <- file.path(root, "results/tables")
  rawd <- file.path(root, "data/raw/pre-computed/pre-computed/LUAD_P_PDC000149/diff")
  fs <- c(file.path(rawd, "glyco_diff_tumor_nat.tsv"), file.path(rawd, "protein_diff_tumor_nat.tsv"),
          file.path(tb, "04_TvN_glycoform_run1.tsv"), file.path(tb, "04_TvN_site_unadj_run1.tsv"), file.path(tb, "04_TvN_site_adj_run1.tsv"))
  exp <- c("0bb51c5b708ac2561db7e9151d90d9eb", "d1d059a0e82a11937bd9484c474c8a6d", "81ff88308f9f7112725133ef401c2e5a",
           "b55c1316a30884edf987d7d7b5172464", "346306982a5ad29d91047735626011e2")
  m <- data.frame(file = basename(fs), observed = unname(tools::md5sum(fs)), expected = exp, stringsAsFactors = FALSE)
  m$match <- m$observed == m$expected
  cat("--- md5 of the inputs ---\n"); print(m, row.names = FALSE)
  if (!all(m$match)) stop("An md5 differs from the structure look / the analysis plan. Stopping.")

  # ---- structure of the authors' files and of our table ----
  ag <- read_auth(fs[1]); ap <- read_auth(fs[2]); ours <- read_ours(fs[3])
  cat(sprintf("\nAuthors' glyco_diff: %s rows, 8 columns, no missing value, Feature unique.\n", fmt(nrow(ag))))
  cat(sprintf("Authors' protein_diff: %s rows, 8 columns, no missing value, Feature unique.\n", fmt(nrow(ap))))
  cat(sprintf("Our 04 glycoform table: %s rows, 24 columns, no missing value in the unadjusted columns.\n", fmt(nrow(ours))))
  if (nrow(ag) != 8374L || nrow(ap) != 10218L || nrow(ours) != 8376L) stop("A row count differs from the structure look. Stopping.")
  lab <- table(ours$label_unadj)
  cat("Our label_unadj counts:", paste(names(lab), lab, collapse = "; "), "\n")
  if (!identical(as.integer(lab[c("Changed_up", "Changed_down", "Equivalent", "Inconclusive")]), c(1446L, 1272L, 1383L, 4275L))) stop("label_unadj counts differ from analysis plan section 11. Stopping.")
  ssn <- read.delim(fs[4], stringsAsFactors = FALSE, quote = "")
  cat("04_TvN_site_unadj: sites with n_changed > 0:", sum(ssn$n_changed > 0), "\n")
  if (sum(ssn$n_changed > 0) != 732L) stop("Sites with a Changed glycoform differ from analysis plan section 11 (732). Stopping.")

  # ---- keys ----
  pk <- parse_key(ag$feature); po <- parse_key(ours$id)
  if (!identical(po$site_id, ours$site_id)) stop("Our site_id is not the first three parts of id. Stopping.")
  fuc_count(pk$glycan); fuc_count(po$glycan)
  nsh <- sum(ag$feature %in% ours$id); nao <- sum(!(ag$feature %in% ours$id)); noo <- sum(!(ours$id %in% ag$feature))
  cat(sprintf("Key overlap (glycoforms): shared %s, authors-only %d, ours-only %d\n", fmt(nsh), nao, noo))
  if (nsh != 8366L || nao != 8L || noo != 10L) stop("Key overlap differs from the structure look (8,366 / 8 / 10). Stopping.")
  ix <- match(ours$id, ag$feature); kk <- !is.na(ix)
  if (!identical(pk$site_id[ix[kk]], ours$site_id[kk])) stop("Derived site key differs between the two files. Stopping.")

  # ---- the authors' Significance column: strings, sign guard, range per category (documents their rule) ----
  cat("\n--- authors' Significance strings (glyco_diff): count, FDR range, |Log2FC(median)| range, |Log2FC(mean)| range ---\n")
  for (s in AUTH_SIG) {
    z <- ag[ag$sig == s, ]
    if (nrow(z) == 0L) { cat(sprintf("%-4s n = 0\n", s)); next }
    cat(sprintf("%-4s n = %5d  FDR %.3g to %.3g  |med| %.2f to %.2f  |mean| %.2f to %.2f\n", s, nrow(z), min(z$fdr), max(z$fdr),
                min(abs(z$lfc_med)), max(abs(z$lfc_med)), min(abs(z$lfc_mean)), max(abs(z$lfc_mean))))
  }
  if (any(ag$sig == "S-U" & ag$lfc_med <= 0) || any(ag$sig == "S-D" & ag$lfc_med >= 0)) stop("Sign guard failed: S-U must have a positive and S-D a negative median log2FC. Point 5 stops here.")
  cat("Sign guard passed: S-U median log2FC > 0 and S-D < 0 in every row.\n")

  # ---- POSTN guard on our table (script 03, control P1) ----
  fo <- fuc_count(ours$glycan); pp <- ours$gene == "POSTN" & ours$site == 599 & fo > 0
  pt <- table(factor(call_from_label(ours$label_unadj[pp]), LEV3))
  cat("Our POSTN N599 fucosylated rows (tested):", sum(pp), "; up", pt[["up"]], "down", pt[["down"]], "none", pt[["none"]], "\n")
  if (sum(pp) != 20L || pt[["up"]] != 14L || pt[["down"]] != 1L || pt[["none"]] != 5L) stop("POSTN N599 counts differ from script 03 (20 = 14 up + 1 down + 5). Stopping.")

  # ---- protein side ----
  st <- readRDS(file.path(PROC, "02_sample_table.rds")); pc <- readRDS(file.path(PROC, "02_protein_centred.rds"))
  pcs <- pair_cols(st)
  cat(sprintf("\n02_protein_centred.rds: %s genes x %d samples; columns equal the sample table keys: %s; row names unique: %s\n", fmt(nrow(pc)), ncol(pc),
              identical(colnames(pc), st$key), !anyDuplicated(rownames(pc))))
  if (!is.matrix(pc) || !identical(colnames(pc), st$key) || anyDuplicated(rownames(pc))) stop("Centred protein matrix: layout differs from 02. Stopping.")
  cat("Authors' protein genes found among our row names:", sum(ap$feature %in% rownames(pc)), "of", nrow(ap), "\n")
  if (sum(ap$feature %in% rownames(pc)) != nrow(ap)) stop("Some authors' protein genes are not row names of our protein matrix. Stopping.")
  cat("Complete tumour-normal pairs used for the protein change:", length(pcs$tc), "\n")

  # ---- synthetic tests (deterministic, no random step) ----
  cat("\n--- synthetic tests ---\n")
  k <- 1:1000; x <- seq(-3, 3, length.out = 1000)
  e1 <- eff_metrics(x, x); e2 <- eff_metrics(x, x + 0.05 * sin(7 * k)); e3 <- eff_metrics(x, x + 0.5 * sin(7 * k)); e4 <- eff_metrics(x, sin(13 * k))
  l <- c(reading_label(e1[["spearman"]], e1[["median_abs_diff"]]), reading_label(e2[["spearman"]], e2[["median_abs_diff"]]),
         reading_label(e3[["spearman"]], e3[["median_abs_diff"]]), reading_label(e4[["spearman"]], e4[["median_abs_diff"]]))
  cat("Reading rule: identical ->", l[1], "; small noise ->", l[2], "; large noise (high Spearman, large difference) ->", l[3], "; unrelated ->", l[4], "\n")
  stopifnot(identical(l, c("Consistent", "Consistent", "Partly consistent", "Not consistent")), e1[["same_sign"]] == 1)
  kt <- kappa3(c(rep("up", 20), rep("up", 5), rep("none", 10), rep("none", 15)), c(rep("up", 20), rep("none", 5), rep("up", 10), rep("none", 15)))
  cat("kappa3 on a 2 x 2 example with expected 0.4:", round(kt, 6), "; perfect agreement:", kappa3(c("up", "down", "none"), c("up", "down", "none")), "\n")
  stopifnot(abs(kt - 0.4) < 1e-12, kappa3(c("up", "down", "none"), c("up", "down", "none")) == 1)
  stopifnot(identical(call_at(c(1.5, 0.7, -1.2, 1.5), c(0.01, 0.01, 0.01, 0.2), 1, 0.05), c("up", "none", "down", "none")),
            identical(auth_call(c("S-U", "S-D", "U", "D", "NS")), c("up", "down", "none", "none", "none")),
            identical(call_from_label(c("Changed_up", "Changed_down", "Equivalent", "Inconclusive")), c("up", "down", "none", "none")))
  cat("call_at, auth_call and call_from_label: passed\n")
  cs <- call_summary(c("up", "up", "none", "none", "none", "down"), c("up", "up", "down", "none", "up", "down"))
  stopifnot(cs[["auth_changed"]] == 3, cs[["ours_changed"]] == 5, cs[["both_same_direction"]] == 3, cs[["ours_only"]] == 2, cs[["auth_only"]] == 0,
            abs(cs[["share_ours_also_auth"]] - 0.6) < 1e-12, cs[["share_auth_also_ours"]] == 1)
  cat("call_summary on a small example: passed\n")
  # end-to-end test of run_all9 on made-up tables
  fk <- data.frame(id = c("E1_POSTN_599_N4H5F1S1G0", "E1_POSTN_599_N4H5F0S2G0", "E1_POSTN_599_N4H5F2S1G0", "E2_A_10_N4H5F1S1G0", "E2_A_10_N4H5F1S2G0",
                          "E3_B_20_N3H6F1S1G0", "E4_C_30_N5H5F1S0G0"), stringsAsFactors = FALSE)
  fk$site_id <- vapply(strsplit(fk$id, "_"), function(z) paste(z[1:3], collapse = "_"), ""); fk$gene <- c("POSTN", "POSTN", "POSTN", "A", "A", "B", "C")
  fk$site <- c(599L, 599L, 599L, 10L, 10L, 20L, 30L); fk$glycan <- vapply(strsplit(fk$id, "_"), `[`, "", 4); fk$gclass <- "x"; fk$pairs_unadj <- 80L
  fk$logFC_unadj <- c(1.5, 1.2, -0.7, 0.1, 0.7, -1.5, 0.2); fk$p_unadj <- c(1e-6, 1e-5, 1e-3, 0.5, 1e-3, 1e-7, 0.4)
  fk$fdr_unadj <- c(1e-3, 1e-3, 0.01, 0.6, 0.02, 1e-3, 0.5); fk$label_unadj <- c("Changed_up", "Changed_up", "Changed_down", "Equivalent", "Changed_up", "Changed_down", "Inconclusive")
  fk$logFC_adj <- fk$logFC_unadj - 0.2; fk$fdr_adj <- fk$fdr_unadj; fk$label_adj <- fk$label_unadj
  agk <- data.frame(feature = c(fk$id[1:6], "E5_W_40_N4H5F1S1G0"), lfc_med = c(1.4, 1.1, -0.6, 0.12, 0.7, -1.4, 2), lfc_mean = c(1.4, 1.1, -0.6, 0.12, 0.7, -1.4, 2),
                    w_stat = 1, w_p = c(1e-5, 1e-4, 0.02, 0.5, 0.01, 1e-6, 1e-8), fdr = c(1e-4, 1e-3, 0.05, 0.6, 0.03, 1e-4, 1e-6), mlog10fdr = 1,
                    sig = c("S-U", "S-U", "NS", "NS", "U", "S-D", "S-U"), stringsAsFactors = FALSE)
  pck <- matrix(0, 30, 10, dimnames = list(paste0("G", 1:30), paste0("s", 1:10))); for (g in 1:30) pck[g, 1:5] <- g / 10
  apk <- data.frame(feature = paste0("G", 1:25), lfc_med = (1:25) / 10, lfc_mean = (1:25) / 10 + 0.01, w_stat = 1, w_p = 0.1, fdr = 0.1, mlog10fdr = 1, sig = "NS", stringsAsFactors = FALSE)
  rk <- run_all9(agk, apk, fk, pck, 1:5, 6:10)
  sm <- rk$summary; gv <- function(b, mm) sm$value[sm$block == b & sm$measure == mm]
  stopifnot(gv("match", "shared") == 6, gv("match", "authors_only") == 1, gv("match", "ours_only") == 1, gv("match", "authors_only_sig_S-U") == 1,
            gv("calls_main", "both_same_direction") == 3, gv("calls_main", "ours_only") == 2, gv("calls_main", "auth_changed") == 3,
            gv("sites", "ours_changed") == 3, gv("sites", "auth_changed") == 2, gv("sites", "both") == 2,
            gv("POSTN_N599_fuc", "ours_tested_rows") == 2, gv("POSTN_N599_fuc", "ours_up") == 1, gv("POSTN_N599_fuc", "ours_down") == 1,
            gv("POSTN_N599_fuc", "authors_up_on_these_rows") == 1, gv("POSTN_N599_fuc", "authors_all_rows") == 2, gv("POSTN_N599_fuc", "authors_all_rows_S-U") == 1,
            gv("protein_match", "shared_with_5_or_more_pairs") == 25, abs(gv("protein_primary", "spearman") - 1) < 1e-12, rk$label_protein == "Consistent",
            gv("calls_at_authors_cutoff", "ours_fdr_lt_0.05_and_abslfc_ge_1_up_or_down") == 3)
  rk2 <- run_all9(agk, apk, fk, pck, 1:5, 6:10)
  stopifnot(identical(rk$summary, rk2$summary), identical(rk$merged, rk2$merged), identical(rk$protein, rk2$protein), identical(rk$crosstab, rk2$crosstab))
  cat("run_all9 on made-up tables: all expected counts reproduced; two runs identical\n")
  cat("All synthetic tests passed.\n")
  cat(sprintf("\nSection 1 took %.1f s. No random step in this script, so no seed is used.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: the cross-check (two runs, tables, verdict)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
sink(file.path(root, "results/logs/09_section2_result.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  t0 <- Sys.time()
  l1 <- readLines(file.path(root, "results/logs/09_section1_checks.txt"), warn = FALSE)
  if (!any(l1 == "# ---- END OF SECTION 1 ----") || any(grepl("^ERROR", l1))) stop("Section 1 did not finish without error. Run section 1 first.")
  source(file.path(root, "scripts/SglyLUAD_03_helpers.R")); source(file.path(root, "scripts/SglyLUAD_09_helpers.R"))
  cat("SglyLUAD_09_crosscheck_diff.R, section 2: the cross-check\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  tb <- file.path(root, "results/tables")
  rawd <- file.path(root, "data/raw/pre-computed/pre-computed/LUAD_P_PDC000149/diff")
  ag <- read_auth(file.path(rawd, "glyco_diff_tumor_nat.tsv")); ap <- read_auth(file.path(rawd, "protein_diff_tumor_nat.tsv"))
  ours <- read_ours(file.path(tb, "04_TvN_glycoform_run1.tsv"))
  st <- readRDS(file.path(PROC, "02_sample_table.rds")); pc <- readRDS(file.path(PROC, "02_protein_centred.rds")); pcs <- pair_cols(st)
  stopifnot(identical(colnames(pc), st$key))

  R1 <- run_all9(ag, ap, ours, pc, pcs$tc, pcs$nc); R2 <- run_all9(ag, ap, ours, pc, pcs$tc, pcs$nc)
  nm <- c(summary = "09_X_summary", crosstab = "09_X_crosstab", merged = "09_X_glycoform_merged", protein = "09_X_protein_merged")
  tmp <- tempfile("p1r9_"); dir.create(tmp)
  same <- TRUE
  for (k in names(nm)) {
    f1 <- file.path(tb, paste0(nm[[k]], "_run1.tsv")); f2 <- file.path(tmp, paste0(nm[[k]], "_run2.tsv"))
    write_tsv9(R1[[k]], f1); write_tsv9(R2[[k]], f2)
    a <- unname(tools::md5sum(f1)); b <- unname(tools::md5sum(f2)); same <- same && identical(a, b)
    cat(sprintf("%s: %s rows, md5 run1 %s, run2 %s -> %s\n", basename(f1), fmt(nrow(R1[[k]])), a, b, if (identical(a, b)) "identical" else "DIFFERENT"))
  }
  if (!same) stop("Run 1 and run 2 differ. No verdict written (point 9).")

  sm <- R1$summary
  cat("\n--- all numbers (block, measure, value) ---\n"); print(sm, row.names = FALSE)
  cat("\n--- authors' Significance string (rows) against our label_unadj (columns), shared glycoforms ---\n")
  print(xtabs(Freq ~ auth_sig + our_label, data = R1$crosstab[R1$crosstab$table == "main", ]))
  cat("\n--- authors' Significance string (rows) against our call at the authors' cut-off (FDR < 0.05 and |logFC| >= 1) ---\n")
  print(xtabs(Freq ~ auth_sig + our_label, data = R1$crosstab[R1$crosstab$table == "authors_cutoff", ]))
  cat("\nREADING (point 4): glycoform effect size, ours (unadjusted) against the authors' Log2FC(mean):", R1$label_glyco, "\n")
  cat("READING (point 4): protein change, ours against the authors' Log2FC(mean):", R1$label_protein, "\n")

  vf <- file.path(PROC, "09_crosscheck_verdict.txt")
  writeLines(c(paste0("effect_glyco_primary\t", gsub(" ", "_", R1$label_glyco)), paste0("effect_protein_primary\t", gsub(" ", "_", R1$label_protein)),
               "run1_run2\tidentical"), vf)
  cat(sprintf("\nVerdict file %s (md5 %s)\n", basename(vf), unname(tools::md5sum(vf))))
  cat(sprintf("Section 2 took %.1f s.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----
