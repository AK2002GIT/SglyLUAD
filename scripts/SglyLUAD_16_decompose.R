# SglyLUAD_16_decompose.R  (SglyLUAD, script 16)
# SglyLUAD. Written 2026-10-27.
# One command runs everything:  source("scripts/SglyLUAD_16_decompose.R")
# Logs: results\logs\16_section1_checks.txt, 16_section2_controls.txt, 16_section3_results.txt
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_16_decompose.R (2026-10-27). Fixed 2026-10-27: decisions 1A (mixed model plus exact split), 2A (gene-cluster bootstrap, time-capped),
# 3A (planted-share controls). Written before any variance component, share or exact-split value of the real data was computed or read.
# Added after the primary analysis; it changes no B or C label.
# 1. Question. The tumour vs normal change of a glycoform differs between glycoforms. How much of that variation is shared by all glycoforms of the same protein (gene level: protein amount and
#    anything else common to the protein), how much is specific to the site beyond its protein (site level: occupancy and local structure), and how much is specific to the glycoform beyond its
#    site (glycan level)? And within the glycan level, how much is a glycan program shared by all sites (fucose, sialic acid and HexNAc count effects that act the same way at every site, the
#    signature of a cell-wide Golgi state) and how much is specific to the site? A large site share means local structure matters (script 17); a large shared-program share means a cell-wide state.
# 2. Data. The glycoforms tested in tumour vs normal on the protein-adjusted matrix (inp$rA: they have a protein value), kept if their site has >= 2 such glycoforms (the site and glycoform levels are
#    not separable otherwise). Cell = (glycoform, complete pair) with a value on the adjusted matrix; the unadjusted difference is taken in the same cells. Pair differences are tumour minus normal.
#    Each pair column is centred on its own median over the analysis cells (separately for the unadjusted and the adjusted differences), which removes any pair-wide shift (the amendment 5 shift).
#    G = 0 in every glycan (glycan_counts stops otherwise); site and gene labels come from the saved glycoform table; the gene symbol is the protein join key of script 02.
# 3. Model (decision 1A). lme4::lmer (REML, bobyqa), response = centred pair difference, random intercepts (1|gene) + (1|site) + (1|glycoform), one residual. The variances of the three random
#    effects are the variances, among genes, among sites within genes and among glycoforms within sites, of the true mean tumour vs normal change; the residual (pair-to-pair noise) is not part of
#    the change. Shares = each variance / (gene + site + glycoform [+ shared program]). Model U: unadjusted response. Model A: protein-adjusted response (glycoform minus its protein, so the
#    measured protein change is removed). explained_gene = 1 - gene variance(A) / gene variance(U with composition), the fraction of the gene-level variance that the measured protein change removes.
#    Composition program: models Ucomp and Acomp add fixed effects of the glycan composition (fucose count bin 0/1/2/3+, sialic acid count bin 0/1/2/3+, HexNAc bin <=3/4/>=5; dummy columns),
#    centred within site (so they act within sites only). Their variance across glycoforms (mean of squared fixed prediction) is the shared glycan program; the glycoform variance that remains is the
#    site-specific glycan part. Headline: Ucomp for the four shares (gene, site, glycoform shared, glycoform site-specific; glycoform total = shared + specific) and A for the protein-adjusted shares.
#    U without composition is reported beside Ucomp (its glycoform variance should equal shared + specific). Singular fits and optimiser codes are reported; a fit with optimiser code != 0 is flagged.
#    Exact additive split, descriptive (decision 1A): per pair, P = unadjusted minus adjusted difference (the protein change, constant within gene and pair; guard), S = mean of the adjusted
#    differences over the glycoforms of the site measured in that pair (>= 2), G = adjusted difference minus S; P + S + G = unadjusted difference (guard < 1e-9). Per glycoform the means over its
#    pairs; shares = covariance of each part with the total / variance of the total, glycoform-weighted and site-balanced (weight 1/glycoforms per site); glycoforms with >= 20 such pairs.
#    This split has no noise correction, so its glycan share is inflated by measurement noise; the model is the headline.
# 4. Sensitivity (point estimates only, no intervals): S1 sites with >= 4 tested glycoforms (Ucomp); S2 a random quarter of the genes, nested model and the same with (1|gene:pair) + (1|site:pair)
#    added (patient-specific gene and site effects); S3 at most 20 randomly chosen glycoforms per site (Ucomp). Reported, not judged.
# 5. Controls (decision 3A; fixed and judged before the real result is read). A random quarter of the genes of the real cell table (same glycoforms, pairs and gaps). Planted: gene, site and glycoform
#    effects and a composition effect with the sds of SCEN16 (prot, site, glyc, comp, null, abund), cell noise sd 0.6 (the reported moderated se 0.07 x sqrt(78)), pair shift sd 0.3, then pair-median
#    centring; for abund an extra gene effect (sd 0.6) plus gene-by-pair noise (sd 0.3) is added to the unadjusted response only. 5 repeats per scenario. The planted shares are those of the realized
#    drawn effects. Pass: median absolute error <= 0.05 for gene, site and glycoform-total shares (prot, site, glyc), for gene, site, specific and shared shares (comp), and for explained_gene (abund);
#    null: median estimated sd of gene, site and glycoform (incl. shared) <= 0.05. Seed set A decides; set B is run once (seed stability); a scenario that passes in A and fails in B is borderline.
#    Determinism: the first repeat of every scenario is run again and must be identical. (Because lmer is deterministic given data and start, set A is not run in full twice.) If a scenario fails, the
#    shares it guards are labelled with the suffix _control_FAILED.
# 6. Intervals (decision 2A). Gene-cluster bootstrap: genes drawn with replacement (every drawn copy keeps its own site and glycoform labels), Ucomp and A refitted from the full-data estimates as
#    start, 4 workers. The first batch of 4 resamples is timed; resamples used = min(100, max(42, 4 x floor(1800 s / first-batch seconds))). Percentile 95% intervals over resamples whose fit finished.
# 7. Reading rule (fixed now). A share is Substantial if its bootstrap interval lower bound is >= 0.10, Small if its upper bound is < 0.10, otherwise Unclear. Applied to the gene, site, glycoform
#    shared and glycoform site-specific shares of Ucomp and the gene, site and glycoform shares of A. No share is called absent. Statements are about the variance of the change among glycoforms
#    in the filtered set (about 8% of all glycoforms), not about every glycoform. The gene level contains protein amount and any other gene-wide effect; the site level is relative to the protein
#    and relies on the adjusted values (amendment 5 centring); the model assumes patient-specific site and gene effects are small (S2 checks it).
# 8. Seeds. Controls set A 24300000, set B 24400000 (seed = base + 1000 x scenario + repeat; quarter of genes = base + 90000), bootstrap 24500000 (+ resample number), sensitivity 24600000 (+1, +2).
#    All at least 100,000 apart and from the earlier bases; overlap check in the code. Next free base 24700000.
# 9. Outputs. results\tables\16_*: variance components of all models, shares with intervals and labels, exact split, per-glycoform parts and conditional modes (for scripts 17 and 19), per-site parts,
#    bootstrap draws, control repeats and verdicts. No subgroup version is made (subgroup comparisons are unpaired); the link of the site part to AlphaFold features is script 17.
# PRESPEC-END

root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
ok1  <- file.path(root, "data/processed/16_section1_ok.txt")
fver <- file.path(root, "data/processed/16_controls_verdict.txt")
fres <- file.path(root, "data/processed/16_results_verdict.txt")
TBL  <- file.path(root, "results/tables")

# ======================= SECTION 1: checks (no fitted value, share or split value of the real data printed) =======================
if (file.exists(ok1)) invisible(file.remove(ok1))
sink(file.path(root, "results/logs/16_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_16_helpers.R"))
  cat("SglyLUAD_16_decompose.R, section 1: checks\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\nR:", R.version.string, "\nlme4:", as.character(utils::packageVersion("lme4")),
      "; Matrix:", as.character(utils::packageVersion("Matrix")), "; cores:", parallel::detectCores(), "; workers:", NW16, "\n")
  cat("md5 SglyLUAD_16_helpers.R:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_16_helpers.R"))), "; SglyLUAD_16_vc.R:", unname(tools::md5sum(VC_FILE16)), "\n")
  cat("\n--- synthetic checks (no real values) ---\n"); synthetic16()
  cat("Guard passed: synthetic checks (a) to (j).\n")

  cat("\n--- inputs and analysis set (counts only) ---\n")
  S <- setup16(); cm <- make_cells16(S)
  cnt <- counts16(S, cm); print(data.frame(item = names(cnt), value = unname(cnt)), row.names = FALSE)
  cat("Composition covariates (dummy columns, centred within site):", paste(paste0(cm$ccols, "=", cm$clabels), collapse = "; "), "\n")
  stopifnot(identical(is.na(S$Uc), is.na(S$Ac)), nlevels(cm$cells$gly) == length(S$rows), nrow(cm$cells) == sum(S$valid))
  cat("Guard passed: unadjusted and adjusted differences have the same missing pattern; every glycoform of the analysis set has cells.\n")

  cat("\n--- guards of the exact split on real data (only the largest differences are printed) ---\n")
  ds <- det_split(S$Uc, S$Ac, S$gene, S$site, MIN_CELLS_DET)
  cat(sprintf("Protein-join guard (unadjusted minus adjusted constant within gene and pair): largest range %.2e (< 1e-9)\nAdditivity guard (P + S + G = unadjusted): largest difference %.2e (< 1e-9)\n",
              ds$guard_protein_join, ds$guard_additivity))
  cat(sprintf("Glycoforms with >= %d usable pairs for the exact split: %d of %d\n", MIN_CELLS_DET, sum(ds$keep), length(S$rows)))

  cat("\n--- seed check ---\n")
  cat("Guard passed:", check_seeds16(), "seeds; no overlap with each other or with earlier bases; bases >= 100,000 apart.\n")

  cat("\n--- timing on planted values (the real response is not fitted here) ---\n")
  sim <- simulate_cells(cm$cells, c(0.5, 0.5, 0.4), 0.1, NOISE16, PAIR16, 0, 0, cm$ccols, 1L)
  d <- cm$cells; d$y <- sim$y; d$yA <- sim$yA
  f1 <- fit_vc(d, "y", character(0)); f2 <- fit_vc(d, "y", cm$ccols, theta0 = f1$theta)
  rc <- resample_cells(d, gene_index(d), sample(nlevels(d$gene), replace = TRUE)); f3 <- fit_vc(rc, "y", cm$ccols, theta0 = f2$theta)
  mem <- gc()
  est <- (2 * f1$seconds + 2 * f2$seconds) / 60 + (BOOT_MAX * 2 * f3$seconds / NW16) / 60 + 2 * (nrow(SCEN16) * N_REP_K * 0.4 * f2$seconds / NW16) / 60
  cat(sprintf("Full-design fits on planted values: nested model %.0f s, with composition %.0f s; one bootstrap refit %.0f s. Estimate for sections 2 and 3 together: about %.0f minutes (a guess from planted values).\n",
              f1$seconds, f2$seconds, f3$seconds, est))
  cat(sprintf("Peak memory (max used, Mb, this process): %.0f\n", sum(mem[, 6])))
  writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ok1)
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})

# ======================= SECTION 2: controls, verdict =======================
sink(file.path(root, "results/logs/16_section2_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(ok1)) stop("Section 1 has not finished in this run. Section 2 does not start.")
  if (file.exists(fver)) invisible(file.remove(fver))
  if (file.exists(fres)) invisible(file.remove(fres))
  source(file.path(root, "scripts/SglyLUAD_16_helpers.R"))
  cat("SglyLUAD_16_decompose.R, section 2: controls (planted shares on a random quarter of the real design)\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  check_seeds16()
  S <- setup16(); cm <- make_cells16(S)
  V <- list(); files <- character(0); det_ok <- TRUE
  for (st in SETS16) {
    cat(sprintf("=== Controls, set %s (seed base %d) ===\n", st$name, st$K))
    R <- run_controls16(cm, st)
    cat(sprintf("Quarter design: %d genes, %d sites, %d glycoforms, %d cells; %d repeats x %d scenarios; %.1f minutes; determinism (first repeat of each scenario run again): %s\n",
                R$n_genes, R$n_sites, R$n_gly, R$n_cells, N_REP_K, nrow(SCEN16), R$seconds / 60, ifelse(R$deterministic, "identical", "DIFFERS")))
    det_ok <- det_ok && R$deterministic
    J <- judge_K(R$tab); V[[st$name]] <- J
    fr <- file.path(TBL, sprintf("16_K_repeats_set%s_run1.tsv", st$name)); write.table(R$tab, fr, sep = "\t", quote = FALSE, row.names = FALSE)
    fj <- file.path(TBL, sprintf("16_K_verdict_set%s_run1.tsv", st$name)); write.table(J, fj, sep = "\t", quote = FALSE, row.names = FALSE)
    files <- c(files, fr, fj)
    cat("Median value per measure (absolute error of a share, or estimated sd for the null) and the rule (<= 0.05):\n"); print(format(J, digits = 3), row.names = FALSE)
    cat(sprintf("Fits: singular %d of %d; optimiser code not 0 in %d\n", sum(R$tab$singular), nrow(R$tab), sum(R$tab$conv != 0, na.rm = TRUE)))
    for (f in c(fr, fj)) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")
    cat("\n")
  }
  sc_pass <- function(J, sc) all(J$pass[J$scenario == sc])
  lines <- c(paste0("deterministic\t", det_ok))
  for (sc in SCEN16$name) lines <- c(lines, paste0("K_", sc, "\t", ifelse(sc_pass(V$A, sc), "PASSED", "FAILED")))
  for (sc in SCEN16$name) lines <- c(lines, paste0("setB_K_", sc, "\t", ifelse(sc_pass(V$B, sc), "PASSED", "FAILED")))
  bl <- sum(sapply(SCEN16$name, function(sc) sc_pass(V$A, sc) != sc_pass(V$B, sc)))
  lines <- c(lines, paste0("borderline_n\t", bl))
  writeLines(lines, fver)
  cat("Verdict (set A decides):\n"); writeLines(paste0("  ", lines))
  cat("md5 verdict:", unname(tools::md5sum(fver)), "\n")
  if (!det_ok) cat("*** WARNING: the repeated first repeats differ. Section 3 will refuse to start. ***\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})

# ======================= SECTION 3: real result (labels fixed by section 2) =======================
sink(file.path(root, "results/logs/16_section3_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(fver)) stop("Section 2 has not finished. Section 3 does not start.")
  vv <- readLines(fver)
  if (!any(vv == "deterministic\tTRUE")) stop("The determinism check of the controls failed. A decision is needed before results are read.")
  source(file.path(root, "scripts/SglyLUAD_16_helpers.R"))
  cat("SglyLUAD_16_decompose.R, section 3: real result (added after the primary analysis)\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  cat("Verdict applied:\n"); writeLines(paste0("  ", vv))
  kp <- function(sc) any(vv == paste0("K_", sc, "\tPASSED"))
  ok_main <- kp("prot") && kp("site") && kp("glyc") && kp("null")      # gene, site, glycoform-total shares
  ok_comp <- kp("comp") && kp("null")                                 # shared and site-specific glycan shares
  ok_abn  <- kp("abund") && kp("null")                                # explained_gene
  S <- setup16(); cm <- make_cells16(S); cells <- cm$cells
  cat(sprintf("Analysis set: %d glycoforms, %d sites, %d genes, %d cells.\n", nlevels(cells$gly), nlevels(cells$site), nlevels(cells$gene), nrow(cells)))

  # ---- exact split (descriptive) ----
  ds <- det_split(S$Uc, S$Ac, S$gene, S$site, MIN_CELLS_DET); dsh <- det_shares(ds$d, S$site)
  cat("\n--- Exact additive split of the unadjusted change (descriptive; no noise correction) ---\n")
  print(format(dsh, digits = 3), row.names = FALSE)
  f_det <- file.path(TBL, "16_det_split_run1.tsv"); write.table(dsh, f_det, sep = "\t", quote = FALSE, row.names = FALSE)

  # ---- the four models ----
  M <- fit_models16(cm)
  vt <- rbind(vc_row("U", M$U, cells, character(0)), vc_row("Ucomp", M$Ucomp, cells, cm$ccols), vc_row("A", M$A, cells, character(0)), vc_row("Acomp", M$Acomp, cells, cm$ccols))
  cat("\n--- Variance components and shares of the four models (shares of gene + site + glycoform [+ shared program]) ---\n")
  print(format(vt[, c("model", "var_gene", "var_site", "var_gly", "var_shared", "var_resid", "share_gene", "share_site", "share_gly_total", "share_gly_shared", "share_gly_specific", "singular", "conv_opt", "seconds")], digits = 3), row.names = FALSE)
  again <- fit_vc(cells, "y", cm$ccols, theta0 = M$U$theta)
  same_fit <- isTRUE(all.equal(unname(vc_vars(again$fit)), unname(vc_vars(M$Ucomp$fit)), tolerance = 0))
  cat("Ucomp fitted twice in this session; variance components identical:", same_fit, "\n")
  cat(sprintf("Glycoform variance without composition (U) %.4f against shared + specific in Ucomp %.4f\n", vt$var_gly[1], vt$var_gly[2] + vt$var_shared[2]))

  # ---- sensitivity ----
  sens <- list()
  n_in_site <- stats::ave(seq_along(S$site), S$site, FUN = length)
  sel1 <- which(n_in_site >= S1_MIN_GLY); cm1 <- make_cells16(S, sel1)
  sens[[1]] <- vc_row("Ucomp", fit_vc(cm1$cells, "y", cm1$ccols), cm1$cells, cm1$ccols, "S1_sites_ge4_glycoforms")
  set.seed(SUB_SEED16 + 1L); gq <- sample(unique(S$gene), ceiling(S2_FRAC * length(unique(S$gene)))); cm2 <- make_cells16(S, which(S$gene %in% gq))
  sens[[2]] <- vc_row("U", fit_vc(cm2$cells, "y", character(0)), cm2$cells, character(0), "S2_quarter_genes_nested")
  f2b <- fit_vc(cm2$cells, "y", character(0), extra = c("(1 | gene:pair)", "(1 | site:pair)"))
  sens[[3]] <- vc_row("U", f2b, cm2$cells, character(0), "S2_quarter_genes_pair_terms")
  v2b <- vc_vars(f2b$fit)
  set.seed(SUB_SEED16 + 2L)
  sel3 <- sort(unlist(lapply(split(seq_along(S$site), S$site), function(ix) if (length(ix) > S3_CAP_GLY) sample(ix, S3_CAP_GLY) else ix), use.names = FALSE)); cm3 <- make_cells16(S, sel3)
  sens[[4]] <- vc_row("Ucomp", fit_vc(cm3$cells, "y", cm3$ccols), cm3$cells, cm3$ccols, "S3_at_most_20_glycoforms_per_site")
  sv <- do.call(rbind, sens)
  cat("\n--- Sensitivity (point estimates; reported, not judged) ---\n")
  print(format(sv[, c("subset", "model", "n_glycoforms", "n_sites", "n_genes", "share_gene", "share_site", "share_gly_total", "share_gly_shared", "share_gly_specific", "singular", "conv_opt")], digits = 3), row.names = FALSE)
  cat(sprintf("Pair-specific terms (S2): variance gene:pair %.4f, site:pair %.4f (residual %.4f)\n", v2b[["gene:pair"]], v2b[["site:pair"]], v2b[["resid"]]))
  f_vc <- file.path(TBL, "16_vc_models_run1.tsv")
  vt$subset <- "main"
  write.table(rbind(vt[, names(sv)], sv), f_vc, sep = "\t", quote = FALSE, row.names = FALSE)

  # ---- bootstrap ----
  cat("\n--- Bootstrap (gene clusters) ---\n")
  B <- run_boot16(cm, M$Ucomp$theta, M$A$theta, interim = file.path(TBL, "16_boot_interim.tsv"))
  dr <- B$draws
  f_boot <- file.path(TBL, "16_boot_run1.tsv"); write.table(dr, f_boot, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("Resamples %d; singular fits U %d, A %d; optimiser code not 0: U %d, A %d; fit time per resample median %.0f s\n", nrow(dr), sum(dr$singular_U), sum(dr$singular_A),
              sum(dr$conv_U != 0, na.rm = TRUE), sum(dr$conv_A != 0, na.rm = TRUE), stats::median(dr$seconds)))
  sU <- shares16(vc_vars(M$Ucomp$fit), fixed_var(cells, M$Ucomp$fit, cm$ccols)$v); sA <- shares16(vc_vars(M$A$fit), 0)
  expl <- 1 - vc_vars(M$A$fit)[["gene"]] / vc_vars(M$Ucomp$fit)[["gene"]]
  parts <- data.frame(
    model = c("Ucomp", "Ucomp", "Ucomp", "Ucomp", "Ucomp", "A", "A", "A", "U_vs_A"),
    part = c("gene (protein level)", "site (beyond protein)", "glycoform total (within site)", "glycoform shared program (all sites)", "glycoform site-specific", "gene (protein level)", "site (beyond protein)", "glycoform total (within site)", "explained_gene (fraction of the gene-level variance removed by the measured protein change)"),
    estimate = c(sU[["share_gene"]], sU[["share_site"]], sU[["share_gly_total"]], sU[["share_gly_shared"]], sU[["share_gly_specific"]], sA[["share_gene"]], sA[["share_site"]], sA[["share_gly_total"]], expl),
    column = c("share_gene", "share_site", "share_gly_total", "share_gly_shared", "share_gly_specific", "A_share_gene", "A_share_site", "A_share_gly", "explained_gene"),
    ctrl_ok = c(ok_main, ok_main, ok_main, ok_comp, ok_comp, ok_main, ok_main, ok_main, ok_abn), stringsAsFactors = FALSE)
  ci <- t(sapply(parts$column, function(cn) ci95(dr[[cn]]))); parts$lo <- ci[, 1]; parts$hi <- ci[, 2]; parts$n_boot <- sapply(parts$column, function(cn) sum(is.finite(dr[[cn]])))
  parts$label <- ifelse(parts$model == "U_vs_A", "descriptive", lab16(parts$lo, parts$hi))
  parts$label_final <- ifelse(parts$ctrl_ok, parts$label, paste0(parts$label, "_control_FAILED"))
  cat("\n--- Shares of the variance of the tumour vs normal change among glycoforms (95% gene-cluster bootstrap interval) ---\n")
  print(format(parts[, c("model", "part", "estimate", "lo", "hi", "n_boot", "label_final")], digits = 3), row.names = FALSE)
  f_sh <- file.path(TBL, "16_shares_run1.tsv"); write.table(parts[, c("model", "part", "estimate", "lo", "hi", "n_boot", "label", "label_final", "ctrl_ok")], f_sh, sep = "\t", quote = FALSE, row.names = FALSE)

  # ---- per-glycoform and per-site tables (for scripts 17 and 19) ----
  b <- blups(M$Ucomp$fit); fx <- fixed_var(cells, M$Ucomp$fit, cm$ccols)
  ids <- levels(cells$gly); mi <- match(ids, S$gid)
  gp <- data.frame(id = ids, gene = S$gene[mi], site_id = S$site[mi], glycan = S$ir$glycan[mi], n_pairs_split = ds$d$n_cells[mi],
                   d_total = ds$d$d_total[mi], d_protein = ds$d$d_protein[mi], d_site = ds$d$d_site[mi], d_glycan = ds$d$d_glycan[mi],
                   blup_gene = unname(b$gene[S$gene[mi]]), blup_site = unname(b$site[S$site[mi]]), blup_glycoform = unname(b$gly[ids]),
                   comp_fixed = if (is.null(fx$xb)) NA_real_ else fx$xb, stringsAsFactors = FALSE)
  f_gp <- file.path(TBL, "16_glyco_parts_run1.tsv"); write.table(gp, f_gp, sep = "\t", quote = FALSE, row.names = FALSE)
  sites <- unique(gp$site_id); sm <- match(sites, gp$site_id)
  sp <- data.frame(site_id = sites, gene = gp$gene[sm], n_glycoforms = as.integer(table(gp$site_id)[sites]), blup_gene = gp$blup_gene[sm], blup_site = gp$blup_site[sm],
                   mean_d_site = as.numeric(tapply(gp$d_site, gp$site_id, mean, na.rm = TRUE)[sites]), sd_blup_glycoform = as.numeric(tapply(gp$blup_glycoform, gp$site_id, stats::sd)[sites]), stringsAsFactors = FALSE)
  f_sp <- file.path(TBL, "16_site_parts_run1.tsv"); write.table(sp, f_sp, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("\nTables written: %d glycoforms, %d sites.\n", nrow(gp), nrow(sp)))
  for (f in c(f_det, f_vc, f_boot, f_sh, f_gp, f_sp)) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")

  writeLines(c(paste0("refit_identical\t", same_fit), paste0("controls_main\t", ok_main), paste0("controls_comp\t", ok_comp), paste0("controls_abund\t", ok_abn),
               paste0("n_boot\t", nrow(dr)), paste0(gsub(" ", "_", paste(parts$model, parts$part)), "\t", parts$label_final)), fres)
  cat("md5 results verdict:", unname(tools::md5sum(fres)), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
