# SglyLUAD_15_traits_enzymes.R  (SglyLUAD, script 15)
# SglyLUAD. Written 2026-10-27.
# One command runs everything:  source("scripts/SglyLUAD_15_traits_enzymes.R")
# Logs: results\logs\15_section1_checks.txt, 15_section2_controls.txt, 15_section3_results.txt
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_15_traits_enzymes.R (2026-10-27). Fixed 2026-10-27: decisions 1A, 2A, 3A, 4A.
# Written before any trait score, trait test or trait-enzyme correlation was computed or read. Added after the primary analysis; it changes no B or C label.
# 1. Question. Do tumour and normal tissue, and the tumour subgroups, differ in four glycan traits (fucosylation, sialylation, branching, high-mannose-like; plus the first fucose
#    of script 14), and does each trait follow the level of the glycosyltransferase that is expected to make it, from sample to sample?
# 2. Traits (decision 1A). Unadjusted matrix, the glycoforms that passed the saved tumour vs normal filter (as scripts 13 and 14), all 211 samples. In each sample and at each site (protein +
#    gene + site) the contrast is  mean log ratio of the measured glycoforms that carry the trait  minus  mean log ratio of the measured glycoforms that do not (of the eligible ones);
#    a site counts in a sample only if both sides have a measured glycoform. The sample score is the mean of the site contrasts over sites (site-balanced; at least 5 sites, else missing).
#    Protein amount, site occupancy, the pooled reference and the amendment 5 shift cancel (same cancellation as scripts 13 and 14; identity guard on real data: contrasts from the protein-adjusted
#    matrix equal contrasts from the unadjusted matrix wherever both exist, < 1e-9). Traits: F = fucosylation (F >= 1 against F = 0); S = sialylation (S >= 1 against S = 0); BR = branching
#    (HexNAc N >= 5 against N = 4; glycoforms with N <= 3 are not eligible); HM = high-mannose-like (Notebook rule N = 2, 5 <= H <= 12, F = 0, S = 0 against all other glycoforms of the site);
#    F01 = the first fucose, F0 to F1, from the one-sugar steps of script 14 (matched pairs, site-balanced, as in 14_sample_scores.tsv; reproduced here and compared with that file).
#    G = 0 in every glycan (stops otherwise). A trait is testable if the median number of sites per sample is >= 20 and >= 100 samples have a score; F, S, BR and F01 must be testable (stops
#    otherwise); HM is left untested if it fails (phospho-enriched data under-represent high-mannose glycans) and then has no test and no enzyme pair. Limitation: the F, S and BR
#    contrasts compare glycoforms of different size and composition (for example fucosylated glycoforms are also larger on average); the matched steps of script 14 are the clean version, and
#    F01 is the only trait here that is matched. Compositions cannot tell core from antenna fucose or isomers.
# 3. Enzymes (decision 2A). Panel (checked by row name in the protein file and the RNA file; missing genes are reported and skipped): FUT8, ST6GAL1, ST3GAL1, ST3GAL2, ST3GAL4, ST3GAL5, ST3GAL6,
#    MGAT1, MGAT2, MGAT3, MGAT4A, MGAT4B, MGAT5, B4GALT1 to B4GALT5, MAN1A1, MAN1A2, MAN2A1. Protein = centred values of 02_protein_centred.rds; RNA = LUAD_P_RNAseq_gene_RSEM_coding_UQ_1500_log2_GPNB_cleaned.tsv.
#    Primary pairs, direction fixed now (one-sided Spearman, tumours and normals separately, protein and RNA, Holm over the primary pairs inside each source x group): F with FUT8 (+);
#    F01 with FUT8 (+); S with ST6GAL1 (+); S with ST3GAL4 (+); BR with MGAT5 (+); HM with MGAT1 (-). Pair reading (protein judged, RNA beside it): Supported = right direction and Holm p < 0.05
#    in both tumours and normals; Supported_one_group; Not_supported. Positive control (judged in section 2, as in script 14): S against ST6GAL1 or ST3GAL4 protein, one-sided p < 0.025 in tumours
#    and in normals; if it fails, every enzyme reading is "Not_supported_control_FAILED". Known before this script (not blind): in script 14 the F01 step score failed the FUT8 control in normals
#    (tumours rho 0.17, normals -0.12, script 15) and the sialylation step score followed ST6GAL1 (rho 0.42 / 0.37); FUT8 is up in NSCLC (Chen et al. 2013). Reported beside each primary
#    pair: partial Spearman adjusted for the ESTIMATE stromal and immune scores (both groups; script 11 table), adjusted for TSNet purity (tumours), pooled over all 211 samples adjusted for tissue
#    type, and the rank of the enzyme among all protein rows (measured in >= 50% and >= 20 samples of the group; in the direction of the prediction). Exploratory screen: every trait against every
#    panel gene, two-sided, BH inside each source x group; no label. Enzyme levels by group (descriptive, BH inside each source): FUT8, ST6GAL1, ST3GAL4, MGAT5, MGAT1, tumour vs normal (paired
#    Wilcoxon, Hodges-Lehmann) and the ten tumour comparisons (unpaired). Enzyme roles verified in PubMed 2026-10-27 (records and abstracts only): FUT8 core fucose (Tomida et al. 2024, PMID 38218458;
#    Chen et al. 2013, PMID 23267084); ST6Gal1 a2,6 and ST3Gal3/4/6 a2,3 sialylation (Gu and Isaji 2024, PMID 38958800); MGAT5 makes the b1,6-GlcNAc branch (Osuka et al. 2024, doi 10.1016/j.bbagen.2024.130709,
#    PMID 39233219; de-Souza-Ferreira et al. 2023, doi 10.1007/s13402-023-00770-4, PMID 36689079); MGAT3 bisecting GlcNAc, negative for N-glycan maturation (Bao et al. 2026, doi 10.1016/j.jbc.2026.113604,
#    PMID 42778102; exploratory only); GnT-I (MGAT1) converts oligomannose into hybrid and complex N-glycans (Hall et al. 2023, doi 10.3390/cimb45110575, PMID 37998752); B4GALT1 elongation and galactosylation
#    (insect-cell study, Geisler et al. 2015, doi 10.1016/j.jbiotec.2014.11.013, PMID 25462875; weak support, exploratory). NOT verified, so exploratory and marked: Golgi mannosidases (MAN1A1, MAN1A2, MAN2A1),
#    FUT3/FUT4/FUT6 antenna fucosylation (no PubMed record found with two query forms).
# 4. Comparisons and labels (decision 3A). Tumour vs normal: pair difference of the trait score over complete pairs (101 pairs), Wilcoxon signed-rank (two-sided, normal approximation) and TOST with two
#    one-sided Wilcoxon tests at +-0.32 (script 14 type_test); Hodges-Lehmann estimate with 95% CI. Ten tumour-only comparisons (EGFR, KRAS, C1 to C4, STK11, KEAP1, stage I vs II+III, C1 without the
#    four 11LU tumours): unpaired Wilcoxon rank-sum, two-sample TOST at +-0.32, difference of locations (Hodges-Lehmann of all pairwise differences) with 95% CI. Holm over the traits inside each comparison
#    and model (script 14 type_label): Shift_up / Shift_down = Holm p < 0.05; Equivalent = Holm p_TOST < 0.05; both = Small_shift_up / Small_shift_down; else Inconclusive (no BH across the comparisons,
#    as for the site tables of scripts 05 and 08). Models: main (the labels above); main_lm = the same groups with a t-test of a linear model without covariates (reported, not judged); sens = linear model on the
#    complete cases with sex, smoking and TSNet purity (as script 05, judged by its own control); comp = tumour vs normal as intercept of  pair difference ~ d_stromal + d_immune  (ESTIMATE scores per 1,000
#    units, script 11; judged by its own control). Stage uses the same stage groups as scripts 05 and 11. Group sizes are recounted and compared with the analysis plan (stops if they differ).
# 5. Controls (decision 4A), all judged and all labels fixed before any real trait result is read (set A run1 decides; set A run2 must be byte-identical; set B differing -> "borderline", labels unchanged).
#    a. Score level (22 tests = tumour vs normal main and comp, ten comparisons in the main model, ten in the sens model; N_REP15 = 200 repeats each). Tumour vs normal: the sign of each pair difference
#       is flipped with probability 0.5; comparisons: the group labels are shuffled over the tumours (main: n1 + n2 drawn from all 110 tumours; sens: shuffled over the complete cases with their real
#       covariates). Then a shift of 0.10, 0.16, 0.32 or 0.58 log2 is added to one trait at a time (group 1 / all pair differences) and the full labelling (Holm over all traits) is repeated.
#       Per test x trait: power at delta (share Shift_up or Small_shift_up); minimum detected shift (smallest delta with power >= 80%); Equivalent at nothing planted; Equivalent at 0.58.
#       power_pass = power at 0.32 >= 80% (0.32 is the Equivalence margin); null_pass (per test) = share of null cells (nothing planted, all traits, all repeats) with any shift label <= 5%;
#       E1 = Equivalent at 0.58 <= 5%; E2 = Equivalent at nothing planted >= 80%.
#    b. Glycoform level (20 repeats): a random half of the 110 tumours gets  delta x (1 for the glycoforms that carry the trait)  added to every measured glycoform value; all traits are
#       recomputed from the matrix and the halves compared (delta 0.16 and 0.32; traits F, S, BR and, if testable, HM). The change of the planted trait score in the planted samples must equal delta
#       to < 1e-9 (the trait calculation itself), the number of sites behind each score must not change, the planted trait must be found as Shift_up or Small_shift_up at 0.32 in >= 80% of repeats, and
#       the share of shift labels with nothing planted must be <= 5%. Effects of one planted trait on the other traits are saved (cross-talk), not judged.
#    c. Enzyme: the positive control of point 3; the shuffled-enzyme false-positive rate (enzyme values shuffled inside the group, 1,000 shuffles per primary pair x group, one-sided p < 0.05) must be <= 7%.
#    Final labels: null_pass FALSE -> shift labels get "_null_failed"; E1 FALSE -> Equivalent "Equivalent_not_reported" and Small_shift becomes Shift; E2 not testable -> "Equivalent_untested";
#    power_pass FALSE or E2 FALSE -> Inconclusive becomes "Inconclusive_test_not_sensitive" (script 04 and 14 practice).
# 6. Seeds. Score level seed = base + 1000 x test number (1..22) + repeat; glycoform level seed = base + repeat; enzyme shuffle seed = base + 10 x pair + group. Set A: 23700000, 23800000, 23900000 (run twice);
#    set B: 24000000, 24100000, 24200000 (run once). Bases at least 100,000 apart and from all earlier bases (overlap check in the code). Next free base 24300000.
# 7. Checks before any value is read: md5 of SglyLUAD_14_helpers.R and the 02 inputs; synthetic checks (trait masks, contrast against a slow loop, protein and sample shift cancel, planted shift moves the contrast by
#    exactly delta, labels, lm_row against summary(lm), Hodges-Lehmann, partial Spearman, final labels, the control engine on made-up scores, seeds); identity guard on real data; reproduction of the F01
#    score of 14_sample_scores.tsv; group sizes; composition table (keys, no missing value); counts of glycoforms, sites and samples behind each trait; timing. No trait value, test result or correlation is printed in section 1.
#    Section 3 is computed twice in the same session and the tables compared by md5.
# 8. Scope. Per-sample trait scores, enzyme values and composition scores are saved (results\tables\15_sample_traits_run1.tsv) for later scripts. Figures are drawn in script 22.
#    Every trait result is relative within the site (a contrast of glycoforms of the same site); readings: F fucosylation, S sialylation, BR more antennae or extended antennae, HM high-mannose-like; compositional, not structural.
# PRESPEC-END

root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
ok1  <- file.path(root, "data/processed/15_section1_ok.txt")
fdec <- file.path(root, "results/tables/15_decisions.tsv")
fver <- file.path(root, "data/processed/15_controls_verdict.txt")
fres <- file.path(root, "data/processed/15_results_verdict.txt")

# ======================= SECTION 1: checks (no trait value, test result or correlation printed) =======================
if (file.exists(ok1)) invisible(file.remove(ok1))
sink(file.path(root, "results/logs/15_section1_checks.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  source(file.path(root, "scripts/SglyLUAD_15_helpers.R"))
  cat("SglyLUAD_15_traits_enzymes.R, section 1: checks\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\nR:", R.version.string, "\n")
  cat("md5 SglyLUAD_15_helpers.R:", unname(tools::md5sum(file.path(root, "scripts/SglyLUAD_15_helpers.R"))), "\n")
  cat("\n--- synthetic checks (no real values) ---\n"); synthetic15()
  cat("Guard passed: synthetic checks (a) to (j).\n")

  cat("\n--- inputs, traits, counts ---\n")
  P <- prep15(); S15 <- P$S15; st <- P$st; SC <- P$SC
  cat(sprintf("Glycoforms passing the saved tumour vs normal filter: %d at %d sites; F01 steps (F0 to F1): %d at %d sites\n",
              length(S15$rU), length(unique(S15$site_r)), nrow(S15$f01ST), length(unique(S15$f01ST$site_id))))
  cnt <- do.call(rbind, lapply(c("F", "S", "BR", "HM"), function(tn) {
    m <- S15$mask_r[[tn]]; h <- m$has & m$el; nt <- m$el & !h
    data.frame(trait = tn, glyco_with = sum(h), glyco_without = sum(nt), sites_with_both = length(intersect(unique(S15$site_r[h]), unique(S15$site_r[nt]))), stringsAsFactors = FALSE)
  }))
  print(cnt, row.names = FALSE)
  ns <- do.call(rbind, lapply(TR15, function(tn) { x <- SC[[paste0("nsite_", tn)]]
    data.frame(trait = tn, samples_scored_T = sum(x >= MIN_SITES_SCORE & st$type == "T"), samples_scored_N = sum(x >= MIN_SITES_SCORE & st$type == "N"),
               median_sites = stats::median(x), min_sites = min(x), max_sites = max(x), testable = tn %in% P$traits, stringsAsFactors = FALSE) }))
  cat("Sites behind each trait score (counts) and the testability rule (median >= 20 sites and >= 100 samples scored):\n"); print(ns, row.names = FALSE)
  cat("Traits tested:", paste(P$traits, collapse = ", "), "; primary enzyme pairs:", paste(P$pairs$id, collapse = ", "), "\n")

  cat("\n--- identity guard: contrasts from the protein-adjusted matrix = contrasts from the unadjusted matrix (only the largest difference is printed) ---\n")
  for (tn in c("F", "S", "BR", "HM")) {
    m <- S15$mask_r[[tn]]
    CU <- trait_contrast(S15$U[S15$rU, , drop = FALSE], S15$site_r, m$has, m$el); CA <- trait_contrast(S15$A[S15$rU, , drop = FALSE], S15$site_r, m$has, m$el)
    both <- !is.na(CU) & !is.na(CA); dmax <- max(abs(CU[both] - CA[both]))
    cat(sprintf("  trait %s: cells in both %d of %d; largest difference %.2e\n", tn, sum(both), sum(!is.na(CU)), dmax))
    stopifnot(dmax < TOL13)
  }
  cat("Guard passed (largest difference < 1e-9).\n")
  f14 <- file.path(TB14, "14_sample_scores.tsv"); s14 <- read.delim(f14, stringsAsFactors = FALSE)
  stopifnot(identical(s14$key, st$key), identical(is.na(s14$score_F01), is.na(SC$score_F01)), max(abs(s14$score_F01 - SC$score_F01), na.rm = TRUE) < TOL13,
            identical(as.integer(s14$nsites_F01), as.integer(SC$nsite_F01)))
  cat("Guard passed: F01 score and number of sites reproduce results/tables/14_sample_scores.tsv; md5 of that file:", unname(tools::md5sum(f14)), "\n")

  cat("\n--- composition scores and groups ---\n")
  cat("Composition table", basename(COMP_FILE15), "md5:", P$comp$md5, "(printed; no recorded value); keys identical to the sample table; no missing value.\n")
  sz <- t(sapply(CMP_MAIN, function(k) c(main = paste(length(P$G$cmp[[k]]$g1), length(P$G$cmp[[k]]$g2), sep = "/"), expected = paste(EXP_MAIN[k, ], collapse = "/"),
                                         complete_case = paste(length(P$G$cmp[[k]]$cg1), length(P$G$cmp[[k]]$cg2), sep = "/"), expected_cc = paste(EXP_CC[k, ], collapse = "/"))))
  print(sz, quote = FALSE)
  for (k in CMP_MAIN) stopifnot(identical(c(length(P$G$cmp[[k]]$g1), length(P$G$cmp[[k]]$g2)), as.integer(EXP_MAIN[k, ])),
                                identical(c(length(P$G$cmp[[k]]$cg1), length(P$G$cmp[[k]]$cg2)), as.integer(EXP_CC[k, ])))
  cat("Guard passed: all 20 group sizes equal the analysis plan.\n")

  cat("\n--- enzyme panel (by row name; counts only) ---\n")
  EZ <- enzyme_data15(S15)
  cat("Panel genes not in the protein file:", paste(EZ$prot_missing, collapse = ", "), "\nPanel genes not in the RNA file:", paste(EZ$rna_missing, collapse = ", "), "\n")
  cat("RNA file md5:", EZ$rna_md5, "; sample columns matched:", EZ$rna_cols, "of", nrow(st), "; 02_protein_centred.rds md5:", EZ$pmc_md5, "\n")
  pg <- intersect(unique(PAIRS15$gene), rownames(EZ$prot))
  print(data.frame(gene = pg, protein_T = sapply(pg, function(g) sum(!is.na(EZ$prot[g, st$type == "T"]))), protein_N = sapply(pg, function(g) sum(!is.na(EZ$prot[g, st$type == "N"]))),
                   row.names = NULL), row.names = FALSE)
  if (!all(c("FUT8", "ST6GAL1", "ST3GAL4", "MGAT5") %in% rownames(EZ$prot))) stop("A primary enzyme has no protein row. Stopping.")

  cat("\n--- seed check ---\n")
  cat("Guard passed:", check_seeds15(), "new seeds; no overlap with each other or with earlier bases; bases >= 100,000 apart.\n")

  cat("\n--- timing (seed 1 used only for timing) ---\n")
  invisible(gc(reset = TRUE))
  tS <- system.time(for (k in seq_along(P$specs)) invisible(rep15(P$specs[[k]], P$SCm, P$traits, 1L)))[["elapsed"]]
  tG <- system.time(invisible(trait_scores(S15$U, S15, S15$tum)))[["elapsed"]]
  tE <- system.time(invisible(enzyme_null15(P$SC, st, EZ, P$pairs[1, ], list(E = 1L))))[["elapsed"]]
  mem <- gc()
  nplant <- length(intersect(c("F", "S", "BR", "HM"), P$traits)); nG <- N_REP_G15 * (1 + nplant * length(GLY_DELTAS))
  est <- 3 * (N_REP15 * tS + nG * (tG + 0.05) + nrow(P$pairs) * 2 * tE / 2) / 60
  cat(sprintf("One repeat of all 22 tests: %.1f s; one trait calculation on the 110 tumours: %.2f s; shuffles of one pair x group: %.1f s. Measured estimate for section 2: about %.1f minutes (three runs).\n", tS, tG, tE, est))
  cat(sprintf("Peak memory (max used, Mb): %.0f\n", sum(mem[, 6])))
  writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ok1)
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})

# ======================= SECTION 2: controls (score level, glycoform level, enzyme), verdict =======================
sink(file.path(root, "results/logs/15_section2_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(ok1)) stop("Section 1 has not finished in this run. Section 2 does not start.")
  for (f in c(fdec, fver, fres)) if (file.exists(f)) invisible(file.remove(f))
  source(file.path(root, "scripts/SglyLUAD_15_helpers.R"))
  cat("SglyLUAD_15_traits_enzymes.R, section 2: controls\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  check_seeds15()
  P <- prep15(); S15 <- P$S15; st <- P$st; SC <- P$SC; EZ <- enzyme_data15(S15)
  runs <- list(list(set = SETS15$A, run = "run1"), list(set = SETS15$A, run = "run2"), list(set = SETS15$B, run = "run1"))
  cs <- list(); cg <- list(); cn <- list(); files <- list()
  for (i in seq_along(runs)) {
    set <- runs[[i]]$set; run <- runs[[i]]$run
    cat(sprintf("\n=== Controls, set %s %s (bases %d, %d, %d) ===\n", set$name, run, set$S, set$G, set$E))
    cs[[i]] <- run_score15(P$specs, P$SCm, P$traits, set, run)
    cg[[i]] <- run_gly15(S15, P$traits, set, run)
    cn[[i]] <- enzyme_null15(SC, st, EZ, P$pairs, set)
    fn <- file.path(TB14, sprintf("15_E_null_set%s_%s.tsv", set$name, run)); write.table(cn[[i]], fn, sep = "\t", quote = FALSE, row.names = FALSE)
    files[[i]] <- c(cs[[i]]$files, cg[[i]]$files, fn)
    cat("Glycoform level:\n"); print(format(cg[[i]]$v, digits = 3), row.names = FALSE)
    cat(sprintf("Enzyme shuffles: largest false-positive rate %.3f (rule <= %.2f): %s\n", max(cn[[i]]$false_pos), ENZ_NULL_MAX, ifelse(all(cn[[i]]$pass), "PASSED", "FAILED")))
    for (f in files[[i]]) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")
  }
  same <- sapply(seq_along(files[[1]]), function(j) unname(tools::md5sum(files[[1]][j])) == unname(tools::md5sum(files[[2]][j])))
  cat("\nSet A run1 and run2 byte-identical (score verdict, score repeats, glycoform verdict, glycoform repeats, enzyme shuffles):", same, "\n")
  D <- decide15(cs[[1]]$v, cs[[2]]$v, cs[[3]]$v)
  cat("\n--- Score-level control, set A run1: power at the Equivalence margin and smallest detected shift (rows = test x trait) ---\n")
  show <- D[, c("spec", "model", "trait", "pw_0.16", "pw_0.32", "min_detect", "eq0", "eq0.58", "null_spec", "power_pass", "null_pass", "E1", "E2", "borderline")]
  print(format(show, digits = 3), row.names = FALSE)
  cat(sprintf("\nTests x traits: %d; power rule passed %d; E2 passed %d; E1 passed %d; null rule passed in %d of %d tests; borderline %d\n",
              nrow(D), sum(D$power_pass), sum(D$E2), sum(D$E1), sum(tapply(D$null_pass, paste(D$spec, D$model), all)), length(unique(paste(D$spec, D$model))), sum(D$borderline)))
  write.table(D, fdec, sep = "\t", quote = FALSE, row.names = FALSE)

  cat("\n=== Enzyme positive control (S score against ST6GAL1 or ST3GAL4 protein; real values; only these rows are printed) ===\n")
  ec <- enzyme_control15(SC, st, EZ); print(format(ec$table, digits = 3), row.names = FALSE)
  cat(sprintf("Sialylation control (ST6GAL1 %s, ST3GAL4 %s): %s\n", ec$genes[["ST6GAL1"]], ec$genes[["ST3GAL4"]], ec$verdict))
  fc <- file.path(TB14, "15_enzyme_control.tsv"); write.table(ec$table, fc, sep = "\t", quote = FALSE, row.names = FALSE)
  gA <- cg[[1]]$v; gB <- cg[[3]]$v
  writeLines(c(paste0("setA_run1_run2_identical\t", all(same)), paste0("traits_tested\t", paste(P$traits, collapse = ",")),
               paste0("score_power_pass_all\t", all(D$power_pass)), paste0("score_null_pass_all\t", all(D$null_pass)), paste0("score_E1_pass_all\t", all(D$E1)),
               paste0("score_E2_pass_all\t", all(D$E2)), paste0("score_borderline_n\t", sum(D$borderline)),
               paste0("glyco_control\t", ifelse(gA$pass[1], "PASSED", "FAILED")), paste0("glyco_control_setB\t", ifelse(gB$pass[1], "PASSED", "FAILED")),
               paste0("enzyme_shuffle\t", ifelse(all(cn[[1]]$pass), "PASSED", "FAILED")), paste0("sialylation_control\t", ec$verdict)), fver)
  cat("md5 decisions:", unname(tools::md5sum(fdec)), "; md5 verdict:", unname(tools::md5sum(fver)), "; md5 enzyme control:", unname(tools::md5sum(fc)), "\n")
  if (!all(same)) cat("*** WARNING: set A run1 and run2 differ. Section 3 will refuse to start. ***\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})

# ======================= SECTION 3: real result (labels fixed by section 2) =======================
sink(file.path(root, "results/logs/15_section3_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1); t0 <- Sys.time()
  if (!file.exists(fdec) || !file.exists(fver)) stop("Section 2 has not finished. Section 3 does not start.")
  vv <- readLines(fver)
  if (!any(vv == "setA_run1_run2_identical\tTRUE")) stop("Set A run1 and run2 of the controls are not byte-identical. A decision is needed before results are read.")
  source(file.path(root, "scripts/SglyLUAD_15_helpers.R"))
  cat("SglyLUAD_15_traits_enzymes.R, section 3: real result (added after the primary analysis)\nRun:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  cat("Verdict applied:\n"); writeLines(paste0("  ", vv))
  d <- read.delim(fdec, stringsAsFactors = FALSE)
  for (cc in c("power_pass", "null_pass", "E1", "E2", "borderline")) d[[cc]] <- as.logical(d[[cc]])
  ctrl <- sub("^sialylation_control\t", "", grep("^sialylation_control", vv, value = TRUE))
  P <- prep15(); EZ <- enzyme_data15(P$S15)
  R <- real15(P, EZ, d, ctrl, "run1")
  R2 <- real15(P, EZ, d, ctrl, "check", dir = tempdir())
  same <- unname(tools::md5sum(R$files)) == unname(tools::md5sum(R2$files))
  cat("\nSection 3 computed twice in this session; tables byte-identical:", all(same), "\n")
  for (f in R$files) cat("md5", basename(f), unname(tools::md5sum(f)), "\n")

  TT <- R$trait_tests
  cat("\n--- Tumour vs normal: trait score difference (log2; positive = higher in tumours), 101 pairs; Holm over traits ---\n")
  for (mo in c("main", "comp")) { cat(sprintf("Model %s:\n", mo))
    print(format(TT[TT$comparison == "TvN" & TT$model == mo, c("trait", "n", "hl", "lo", "hi", "p_holm", "p_tost_holm", "label_final", "min_detect")], digits = 3), row.names = FALSE) }
  cat("\n--- Tumour comparisons, main model: final label per trait (group 1 minus group 2) ---\n")
  M <- TT[TT$model == "main" & TT$comparison != "TvN", ]
  print(reshape(M[, c("comparison", "trait", "label_final")], idvar = "comparison", timevar = "trait", direction = "wide"), row.names = FALSE)
  cat("\nEstimates (Hodges-Lehmann difference, log2) of the main model:\n")
  print(format(reshape(M[, c("comparison", "trait", "hl")], idvar = "comparison", timevar = "trait", direction = "wide"), digits = 2), row.names = FALSE)
  cat("\n--- Sensitivity model (sex, smoking, purity): final label per trait ---\n")
  Ms <- TT[TT$model == "sens", ]; print(reshape(Ms[, c("comparison", "trait", "label_final")], idvar = "comparison", timevar = "trait", direction = "wide"), row.names = FALSE)
  agree <- merge(M[, c("comparison", "trait", "hl")], Ms[, c("comparison", "trait", "hl")], by = c("comparison", "trait"), suffixes = c("_main", "_sens"))
  cat(sprintf("\nMain against sensitivity estimates: Spearman %.3f over %d comparison x trait cells; same sign in %d\n",
              stats::cor(agree$hl_main, agree$hl_sens, method = "spearman", use = "complete.obs"), nrow(agree), sum(sign(agree$hl_main) == sign(agree$hl_sens), na.rm = TRUE)))

  cat("\n--- Enzymes: primary pairs (protein judged; Holm over pairs inside each source x group) ---\n")
  E <- R$enzyme_primary
  print(format(E[E$source == "prot", c("pair", "group", "n", "rho", "p_dir", "p_holm", "rho_comp", "p_comp", "rho_purity", "p_purity")], digits = 3), row.names = FALSE)
  cat("\nRNA beside it:\n"); print(format(E[E$source == "rna", c("pair", "group", "n", "rho", "p_dir", "p_holm", "rho_comp")], digits = 3), row.names = FALSE)
  cat("\nPooled over tumours and normals (adjusted for tissue type):\n"); print(format(R$enzyme_pooled, digits = 3), row.names = FALSE)
  cat("\nRank of the enzyme among all protein rows (direction of the prediction):\n"); print(R$enzyme_rank, row.names = FALSE)
  cat("\nPair readings (sialylation control", ctrl, "):\n"); print(R$enzyme_reading, row.names = FALSE)
  Sc <- R$enzyme_screen
  cat(sprintf("\nExploratory screen: %d tests; BH < 0.05 in %d (protein) and %d (RNA)\n", nrow(Sc), sum(Sc$source == "prot" & Sc$p_bh < 0.05, na.rm = TRUE), sum(Sc$source == "rna" & Sc$p_bh < 0.05, na.rm = TRUE)))
  print(format(head(Sc[order(Sc$p_bh), c("trait", "gene", "source", "group", "n", "rho", "p_bh")], 12), digits = 3), row.names = FALSE)
  cat("\nEnzyme levels by group (descriptive; BH within source), rows with BH < 0.05:\n")
  L <- R$enzyme_levels; print(format(L[!is.na(L$p_bh) & L$p_bh < 0.05, c("comparison", "gene", "source", "n", "hl", "lo", "hi", "p_bh")], digits = 3), row.names = FALSE)

  tm <- TT[TT$comparison == "TvN" & TT$model == "main", ]
  writeLines(c(paste0("tables_identical_twice\t", all(same)), paste0("TvN_", tm$trait, "\t", tm$label_final), paste0("sialylation_control\t", ctrl),
               paste0("pair_", R$enzyme_reading$pair, "\t", R$enzyme_reading$reading_final)), fres)
  cat("md5 results verdict:", unname(tools::md5sum(fres)), "\n")
  cat(sprintf("\nSection time: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
