# SglyLUAD_17_structure_glycan.R  (SglyLUAD, script 17)
# SglyLUAD. Written 2026-10-27.
# One command runs everything:  source("scripts/SglyLUAD_17_structure_glycan.R")
# Logs: results\logs\17_section1_checks.txt, 17_section2_controls.txt, 17_section3_results.txt
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_17_structure_glycan.R (2026-10-27). Fixed 2026-10-27: detection definition A (a glycoform is detected if measured in >= 1 of the 211 samples),
#. Written before any trait share, coefficient or label of the real data was computed or read; only site counts per detection threshold were looked at.
# Added after the primary analysis; it changes no B or C label.
# 1. Question and known biology. Does the AlphaFold exposure (relative solvent accessibility, RSA) and order (pLDDT) at a glycosite predict the glycan types seen there? Verified in PubMed (PMID 22798492,
#    doi 10.1093/glycob/cws110): Thaysen-Andersen and Packer 2012 (474 sites, 169 mammalian glycoproteins, solvent accessibility from structures) found that sites carrying highly processed glycans (complex type, core
#    fucosylation, branching) were significantly more solvent-accessible than sites carrying less processed glycans; the abstract states nothing about sialylation, pLDDT or AlphaFold. Expected sign of the RSA effect:
#    fucosylation F +, branching BR +, high-mannose-like HM -, sialylation S no stated expectation (two-sided). pLDDT has no stated expectation. Limitation: our sites come from phospho-enriched data (HM under-represented),
#    AlphaFold monomer models, and detection counts of glycoforms, not abundance (values are log ratios to a pooled reference).
# 2. Data and outcome. Site table 06 (mapped sites with finite RSA and pLDDT) joined with the cleaned glycoform file (02_glyco_unadjusted.rds, 97,963 glycoforms). A glycoform is detected if measured in >= 1 sample
#    (primary; sensitivity >= 10 and >= 22 samples). Sites with >= 3 detected glycoforms enter (sensitivity >= 5). Per site and trait: k of n detected glycoforms carry the trait, with traits as in script 15:
#    F = fucose count >= 1, S = sialic acid count >= 1, BR = HexNAc >= 5, HM = N2, H5 to H12, F0, S0 (all four share the same denominator n). HM is tested only if >= 200 analysis sites have >= 1 HM-like glycoform.
# 3. Model (primary). Per trait, logit model of the counts (glm, binomial with the site's n as weight; the standard errors are gene-cluster robust, sandwich with the G/(G-1) and (N-1)/(N-p) corrections, t reference
#    with G-1 df). Covariates: RSA and pLDDT in SD units (z over the analysis sites) and log(n detected glycoforms). Each covariate is split into a within-protein part (site value minus the mean of the gene's analysis
#    sites; Mundlak) and a between-protein part (the gene mean); the within-protein coefficient is the primary result because it removes protein-level confounders (secreted or membrane protein, protein size, expression).
#    Effects are odds ratios per SD. "Pooled" model = the same covariates without the split (closest to the 2012 design; used for the replication reading). Gene = gene symbol.
#    Labels per family (prim_within, prim_between, pooled; each 4 traits x {RSA, pLDDT} = 8 tests, Holm within the family): Associated_up/down if Holm p < 0.05; Equivalent if the 90% CI lies inside +-log(1.15) per SD;
#    otherwise Inconclusive. Replication reading (RSA only): Replicated if Associated in the expected direction, Opposite if Associated against it, Not_replicated_equivalent, Not_replicated_inconclusive; S: No_expectation.
#    Secondary models (side by side, not judged): RSA alone, pLDDT alone, + domain membership, + log distance to the nearest annotated functional site (sites with a distance), sites with >= 5 glycoforms,
#    without the 953 fragment-model sites, detection >= 10 and >= 22 samples. Binned shares (RSA quartiles, pLDDT classes <70, 70-90, >=90) with gene-cluster bootstrap 95% intervals (200 resamples).
# 4. Part 2 (link to script 16). The 796 sites of 16_site_parts_run1.tsv with finite RSA and pLDDT. Outcomes (each standardised): |site-level change beyond the protein| (|blup_site|), glycoform variation within the site
#    (sd_blup_glycoform), signed blup_site. Linear model with RSA, pLDDT (z over these sites) and log(n tested glycoforms), gene-cluster robust errors; a Mundlak version is shown beside. Holm over the 6 tests (3 outcomes x 2 features).
#    Labels: Associated_up/down or Not_associated, always suffixed _descriptive_script16_site_control_FAILED because the site-level control of script 16 failed; there is no Equivalent label and no power claim.
# 5. Controls (fixed and judged before the real result is read; sized to the full design, script 16 lesson).
#    (a) Planted simulation on the real design: real sites, glycoform counts n, RSA, pLDDT, gene structure. Counts k ~ Binomial(n, plogis(a + b RSA_z + gene effect + site effect)), with a, the gene sd and the site sd per trait from a null
#        glmer (lme4, nAGQ = 0) of the real counts (outcomes only; sds limited to 0.2 to 1.5; fallback a = overall logit, sd 0.6). Scenarios: null (b = 0), or115, or130, or150 (b = log of 1.15, 1.3, 1.5 per SD of RSA),
#        conf (b = 0 within protein; gene effect = 0.5 x standardised gene mean RSA, so the protein level is confounded and only the between-protein part is real). 100 repeats x 4 traits x 5 scenarios per seed set.
#        Pass rules: false-positive rate (p < 0.05 of the within-protein RSA and pLDDT coefficients) <= 0.07 pooled and <= 0.10 per trait in null and in conf; power (p < 0.05, positive sign, within RSA) >= 0.80 at or130, judged per trait;
#        E1 Equivalent calls at or130 <= 0.05; E2 Equivalent calls in null >= 0.80 (within RSA and pLDDT); fit failures <= 2%. Reported, not judged: power at or115 and or150, between-protein and pooled detection in conf, estimate ratio at or130.
#        Set A (seed base 24700000) decides; set B (24800000) is run once; a measure that passes in A and fails in B is borderline. Determinism: the first 10 repeats of every trait and scenario are rerun and must be identical.
#    (b) Permutation null on the real outcomes: 200 within-gene shuffles of the (RSA, pLDDT) rows (seed 24900000 + 1000 x trait + repeat) refitted with the primary model; false-positive rate of the within-protein RSA and pLDDT coefficients
#        <= 0.07 pooled and <= 0.10 per trait. Part 2: 500 whole-gene-block swaps of the (RSA, pLDDT) rows among genes with the same number of sites (seed 24900000 + 50000 + repeat); false-positive rate over the 6 tests <= 0.07.
#    Verdict applied: if fp_null, fp_conf or the permutation null fails, Associated labels get the suffix _control_FAILED; a trait that fails power gets "Inconclusive_test_not_sensitive" instead of Inconclusive; an Equivalent label needs the
#    trait's E1 and E2 to pass, else it is reported as Equivalent_not_reported.
# 6. Reproducibility. The real section is run twice with the same seed (identical content required) and the bootstrap of the binned shares once with another seed set (bin_seed17: 25000000 and 25050000 + resample number); the
#    differences of the interval ends are reported. No other random step exists in section 3.
# 7. Seeds. Simulation seed = base + 10000 x trait + 1000 x scenario + repeat (bases 24700000 and 24800000); permutations 24900000; bins 25000000; all at least 100,000 apart and from the earlier bases; overlap check in the code. Next free base 25100000.
# 8. Outputs. results\tables\17_*: site table for the analysis set (17_site_types_run1.tsv: counts per trait, features, for script 19), all models, labels, bins, Part 2 results, control repeats and verdicts. The reading of
#    "structure predicts glycan type" is made from the labels of the within-protein and pooled families, the replication reading and the sensitivity models, not from any single coefficient.
# PRESPEC-END

root <- if (exists("ROOT_TEST17")) ROOT_TEST17 else local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
ok1  <- file.path(root, "data/processed/17_section1_ok.txt")
fver <- file.path(root, "data/processed/17_controls_verdict.txt")
fres <- file.path(root, "data/processed/17_results_verdict.txt")
TBL  <- file.path(root, "results/tables")
HELP <- file.path(root, "scripts/SglyLUAD_17_helpers.R")

# ======================= SECTION 1: checks (no trait share, coefficient or label of the real data printed) =======================
if (file.exists(ok1)) invisible(file.remove(ok1))
sink(file.path(root, "results/logs/17_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  source(HELP)
  cat("SglyLUAD_17_structure_glycan.R, section 1: checks\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\nR:", R.version.string, "\nlme4:", as.character(utils::packageVersion("lme4")), "; cores:", parallel::detectCores(), "\n")
  cat("md5 SglyLUAD_17_helpers.R:", unname(tools::md5sum(HELP)), "; SglyLUAD_17_core.R:", unname(tools::md5sum(CORE_FILE17)), "\n")
  cat("\n--- synthetic checks (no real values) ---\n"); synthetic17()
  cat("\n--- inputs and analysis sets (counts only) ---\n")
  raw <- load_raw17()
  cat("Glycoforms in the cleaned file:", fmt(nrow(raw$info)), "; measured in >= 1 sample:", fmt(sum(raw$nmeas >= 1)), "; in >= 10:", fmt(sum(raw$nmeas >= 10)), "; in >= 22:", fmt(sum(raw$nmeas >= 22)), "\n")
  cat("Sites of the cleaned file found in the feature table:", fmt(sum(unique(raw$info$site_id) %in% raw$feat$site_id)), "of", fmt(length(unique(raw$info$site_id))), "\n")
  S <- setup17(raw)
  cc <- counts17(S); print(cc, row.names = FALSE)
  cat("Columns: primary (detected >= 1 sample), det10, det22, part2 (script 16 sites with features).\n")
  hm_n <- sum(S$tabs$primary$k_HM > 0)
  cat(sprintf("HM testable (>= %d analysis sites with >= 1 HM-like glycoform): %s (%d sites)\n", HM_MIN_SITES17, ifelse(hm_n >= HM_MIN_SITES17, "yes", "NO"), hm_n))
  cat("\n--- seed check ---\n"); cat("Guard passed:", check_seeds17(), "seeds.\n")
  cat("\n--- timing on planted values (no real count is fitted here) ---\n")
  D <- S$tabs$primary; X1 <- make_X17(D, primary_vars17, TRUE)
  kp <- sim_k17(D, list(a = -0.5, s_g = 0.6, s_s = 0.6), 0, 0, 1L)
  tf <- system.time(f1 <- fit_site17(X1, kp, D$n_det, D$gene_idx))[["elapsed"]]
  tg <- system.time(pp <- est_params17(D, kp))[["elapsed"]]
  cat(sprintf("One primary fit (%d sites, %d genes): %.2f s; one null glmer for the planted parameters: %.0f s (%s). Fit ok: %s\n", nrow(D), length(unique(D$gene_idx)), tf, tg, pp$source, !is.null(f1)))
  nsim <- 2 * (4 * nrow(SC17) * N_REP17 + 4 * nrow(SC17) * N_RECHECK17); est <- (nsim * 2.2 * tf + 4 * N_PERM17 * tf + 4 * tg) / 60
  cat(sprintf("Estimate for sections 2 and 3 together: about %.0f minutes (a guess from planted values; the simulation does about 2 fits per repeat).\n", est + 1))
  cat(sprintf("Peak memory (max used, Mb, this process): %.0f\n", sum(gc()[, 6])))
  writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ok1)
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})

# ======================= SECTION 2: controls, verdict =======================
sink(file.path(root, "results/logs/17_section2_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(ok1)) stop("Section 1 has not finished in this run. Section 2 does not start.")
  if (file.exists(fver)) invisible(file.remove(fver))
  if (file.exists(fres)) invisible(file.remove(fres))
  source(HELP)
  cat("SglyLUAD_17_structure_glycan.R, section 2: controls (planted simulation on the full design; permutation of the real outcomes)\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  check_seeds17()
  raw <- load_raw17(); S <- setup17(raw); D <- S$tabs$primary; rm(raw); invisible(gc())
  cat(sprintf("Full design: %d sites, %d genes, %d detected glycoforms.\n", nrow(D), length(unique(D$gene_idx)), sum(D$n_det)))
  params <- list(); pt <- list()
  for (tr in TR17) {
    p <- est_params17(D, D[[paste0("k_", tr)]]); params[[tr]] <- p
    pt[[tr]] <- data.frame(trait = tr, a = p$a, s_g = p$s_g, s_s = p$s_s, source = p$source, s_g_raw = if (is.null(p$s_g_raw)) NA_real_ else p$s_g_raw, s_s_raw = if (is.null(p$s_s_raw)) NA_real_ else p$s_s_raw)
  }
  pt <- do.call(rbind, pt); cat("Planted parameters from the null glmer of the real counts (outcomes only):\n"); print(format(pt, digits = 3), row.names = FALSE)
  fpar <- file.path(TBL, "17_K_params_run1.tsv"); cat("md5", basename(fpar), wr17(pt, fpar), "\n\n")
  JJ <- list(); det_ok <- TRUE
  for (st in SETS17) {
    cat(sprintf("=== Simulation controls, set %s (seed base %d) ===\n", st$name, st$K))
    R <- run_sims17(D, params, st); J <- judge17(R$tab); JJ[[st$name]] <- J; det_ok <- det_ok && R$deterministic
    cat(sprintf("%d repeats x %d traits x %d scenarios; %.1f minutes; determinism (first %d repeats rerun): %s; fits that failed: %d of %d\n", N_REP17, length(TR17), nrow(SC17), R$seconds / 60, N_RECHECK17,
                ifelse(R$deterministic, "identical", "DIFFERS"), sum(!R$tab$ok), nrow(R$tab)))
    fr <- file.path(TBL, sprintf("17_K_repeats_set%s_run1.tsv", st$name)); fj <- file.path(TBL, sprintf("17_K_judge_set%s_run1.tsv", st$name))
    cat("md5", basename(fr), wr17(R$tab, fr), "; md5", basename(fj), wr17(J, fj), "\n")
    cat("Measures (value; rule; pass):\n"); print(format(J, digits = 3), row.names = FALSE); cat("\n")
  }
  cat("=== Permutation null on the real outcomes ===\n")
  tp <- system.time(pr <- perm_real17(D))[["elapsed"]]
  fp_all <- mean(c(pr$rsa_p, pr$plddt_p) < ALPHA17, na.rm = TRUE)
  fp_tr <- sapply(TR17, function(t) mean(c(pr$rsa_p[pr$trait == t], pr$plddt_p[pr$trait == t]) < ALPHA17, na.rm = TRUE))
  cat(sprintf("Within-gene shuffles: %d per trait, %.1f minutes; fits failed %d; false-positive rate pooled %.3f (rule <= %.2f); per trait %s (rule <= %.2f)\n", N_PERM17, tp / 60, sum(!pr$ok), fp_all, FP_MAX17,
              paste(sprintf("%s %.3f", TR17, fp_tr), collapse = ", "), FP_TRAIT_MAX17))
  cat("md5 17_perm_real_run1.tsv", wr17(pr, file.path(TBL, "17_perm_real_run1.tsv")), "\n")
  p2 <- perm_part2_17(S$p2); fp2 <- mean(p2$p < ALPHA17)
  cat(sprintf("Part 2 block swaps: %d; false-positive rate over %d tests per swap %.3f (rule <= %.2f)\n", N_PERM2_17, length(unique(paste(p2$outcome, p2$term))), fp2, FP_MAX17))
  cat("md5 17_perm_part2_run1.tsv", wr17(p2, file.path(TBL, "17_perm_part2_run1.tsv")), "\n\n")
  vA <- verdict17(JJ$A, fp_all, fp_tr, fp2); vB <- verdict17(JJ$B, fp_all, fp_tr, fp2)
  bl <- sum(sub(".*\t", "", vA) != sub(".*\t", "", vB))
  lines <- c(paste0("deterministic\t", det_ok), vA, paste0("setB_", vB), paste0("borderline_n\t", bl))
  writeLines(lines, fver)
  cat("Verdict (set A decides; setB_ lines are the same rules on set B):\n"); writeLines(paste0("  ", lines))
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
sink(file.path(root, "results/logs/17_section3_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(fver)) stop("The controls verdict does not exist (section 2 did not finish). Section 3 does not start.")
  vl <- readLines(fver); V <- parse_verdict17(vl)
  if (!identical(unname(V$raw["deterministic"]), "TRUE")) stop("The controls were not deterministic. Section 3 does not start.")
  source(HELP)
  cat("SglyLUAD_17_structure_glycan.R, section 3: real result (added after the primary analysis)\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("Controls verdict used (md5", unname(tools::md5sum(fver)), "):\n"); writeLines(paste0("  ", vl)); cat("\n")
  raw <- load_raw17(); S <- setup17(raw); rm(raw); invisible(gc())
  R1 <- real17(S, V, 0L); R2 <- real17(S, V, 0L)
  same <- sapply(c("models", "labels", "bins", "part2"), function(n) identical(content_md5_17(R1[[n]]), content_md5_17(R2[[n]])))
  cat("Run 1 and run 2 (same seed) content identical:", paste(names(same), same, collapse = "; "), "\n")
  Bo <- bin_table17(S$tabs$primary, 1L)
  cat(sprintf("Binned shares with the other bootstrap seed set: largest difference of an interval end %.4f (share scale)\n", max(abs(c(Bo$lo95 - R1$bins$lo95, Bo$hi95 - R1$bins$hi95)), na.rm = TRUE)))
  f_site <- file.path(TBL, "17_site_types_run1.tsv"); f_mod <- file.path(TBL, "17_models_run1.tsv"); f_lab <- file.path(TBL, "17_labels_run1.tsv"); f_bin <- file.path(TBL, "17_bins_run1.tsv")
  f_p2 <- file.path(TBL, "17_part2_run1.tsv"); f_p2m <- file.path(TBL, "17_part2_mundlak_run1.tsv")
  m5 <- c(site = wr17(site_table17(S), f_site), models = wr17(R1$models, f_mod), labels = wr17(R1$labels, f_lab), bins = wr17(R1$bins, f_bin), part2 = wr17(R1$part2, f_p2), part2_mundlak = wr17(R1$part2_mundlak, f_p2m))
  for (n in names(m5)) cat("md5 17 table", n, m5[[n]], "\n")
  L <- R1$labels
  cat(sprintf("\nAnalysis set (primary): %d sites, %d genes, %d genes with >= 2 sites; HM tested: %s\n", nrow(S$tabs$primary), length(unique(S$tabs$primary$gene_idx)), sum(tabulate(S$tabs$primary$gene_idx) >= 2L), R1$hm_testable))
  fm <- function(x) { nc <- sapply(x, is.numeric) & !grepl("^n_", names(x)); x[nc] <- lapply(x[nc], function(v) signif(v, 3)); x }
  for (fam in c("prim_within", "prim_between", "pooled")) {
    cat(sprintf("\n--- Family %s: odds ratio per SD (95%% CI), Holm p, label, replication reading (RSA) ---\n", fam))
    x <- L[L$family == fam, c("trait", "feature", "OR", "OR_lo95", "OR_hi95", "p", "p_holm", "final_label", "expected_sign", "reading", "n_sites", "n_genes")]
    print(fm(x), row.names = FALSE)
  }
  cat("\n--- Label counts (all three families) ---\n"); print(table(L$family, L$final_label))
  cat("\n--- Sensitivity and secondary models: odds ratios per SD (RSA and pLDDT; within/between or pooled terms) ---\n")
  Mm <- R1$models; Mm <- Mm[!is.na(Mm$term) & Mm$term %in% c("rsa_z_w", "plddt_z_w", "rsa_z_b", "plddt_z_b", "rsa_z", "plddt_z"), c("model", "trait", "term", "OR", "OR_lo95", "OR_hi95", "p", "n_sites")]
  print(fm(Mm[order(Mm$term, match(Mm$trait, TR17), Mm$model), ]), row.names = FALSE)
  cat("\n--- Binned shares (pooled share of detected glycoforms with the trait; gene-cluster bootstrap 95% interval) ---\n"); print(fm(R1$bins), row.names = FALSE)
  cat("\n--- Part 2: sites of script 16 (standardised outcome per SD of feature; Holm over 6; Mundlak version below) ---\n")
  print(fm(R1$part2[, c("outcome", "term", "est", "se", "p", "p_holm", "final_label", "n_sites", "n_genes")]), row.names = FALSE)
  if (!is.null(R1$part2_mundlak)) { cat("Mundlak version (within/between parts; not labelled):\n"); print(fm(R1$part2_mundlak[, c("outcome", "term", "est", "se", "p")]), row.names = FALSE) }
  rl <- c(paste0("controls_verdict_md5\t", unname(tools::md5sum(fver))), paste0("run1_run2_identical\t", all(same)), paste0("hm_testable\t", R1$hm_testable),
          paste0("labels_prim_within\t", paste(L$trait[L$family == "prim_within"], L$feature[L$family == "prim_within"], L$final_label[L$family == "prim_within"], sep = ":", collapse = ";")))
  writeLines(rl, fres); cat("\nmd5 results verdict:", unname(tools::md5sum(fres)), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
