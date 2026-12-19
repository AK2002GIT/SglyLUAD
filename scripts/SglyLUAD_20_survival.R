# SglyLUAD_20_survival.R  (SglyLUAD, script 20: survival layer in TCGA LUAD)
# SglyLUAD. Written 2026-10-29. Functions are in SglyLUAD_20_helpers.R (same folder).
# One command runs everything:  source("scripts/SglyLUAD_20_survival.R")
# Logs:   results\logs\20_section1_checks_controls.txt, 20_section2_results.txt
# Tables: results\tables\20_*.tsv ; gate and verdicts: data\processed\20_section1_ok.txt, 20_controls_verdict.txt, 20_results_verdict.txt
#
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_20_survival.R (2026-10-29). Fixed 2026-10-29: all four decisions option A (exposures = five enzyme
# genes + tumour-up enzyme score + CPTAC-trained trait proxies + exploratory screen; OS with an adjusted Cox model; labels and controls as below; exploratory screen of the atlas genes).
# Analysis plan amendment 7 changes D4 "Survival: out of scope" for this script only.
# Written before any survival value of TCGA LUAD was computed or read; only file structures, label strings and counts (rows, patients, deaths in the file, missing covariates) were looked at
#. Added after the primary analysis; it changes no B or C label.
# 0. Inputs (md5 checked, the script stops on a mismatch): TCGA.LUAD.sampleMap_HiSeqV2.gz (Xena IlluminaHiSeq, RSEM log2(x+1), 20,530 genes x 576 samples), TCGA.LUAD.sampleMap_LUAD_clinicalMatrix
#    (706 rows), TCGA_LUAD_survival.tsv (Xena curated survival = TCGA-CDR, Liu et al. 2018, PMID 29625055; 641 rows), results\tables\15_sample_traits_run1.tsv (CPTAC per-sample trait scores
#    and RNA of the 21 panel genes, script 15). Package survival (ships with R; version and the arguments of coxph, survreg and cox.zph are printed).
# 1. Cohort: expression columns with sample type 01 (primary tumour), one per patient; joined by patient barcode to the survival file (values must agree across a patient's rows) and to the
#    clinical -01 row. Kept if OS is present and OS.time > 0 (the analysis cohort, A). Covariates: age (age_at_initial_pathologic_diagnosis), sex (gender), stage (pathologic_stage: I = Stage I,
#    IA, IB; II = Stage II, IIA, IIB; III_IV = Stage IIIA, IIIB, IV; blank and [Discrepancy] = missing), smoking (tobacco_smoking_history: 1 = never, 2 to 5 = ever [assumed: TCGA codes]),
#    purity (ABSOLUTE_Purity). Main cohort CC = A with age, sex and stage present. 5-year OS: time > 1826 days censored at 1826. PFI: PFI.time > 0.
# 2. Exposures: each gene z-scored over A (mean 0, SD 1); Cox HR per SD. Primary family (Holm over 6): FUT8, ST6GAL1, ST3GAL4, MGAT5, MGAT1 (enzymes of the six primary trait pairs of script 15)
#    and ENZ_UP_SCORE = z of the mean z of FUT8, ST6GAL1, MGAT5, B4GALT1 (the four enzymes whose protein is higher in CPTAC tumours, script 15).
#    Secondary family (Holm over the proxies that pass the gate): PROXY_F, PROXY_S, PROXY_BR, PROXY_HM, PROXY_F01. Trained in the 110 CPTAC tumours (15_sample_traits_run1.tsv): outcome =
#    trait score, predictors = RNA of the 21 panel genes z-scored over the 110 tumours; ridge regression (closed form, no package), lambda from a 5-fold CV over the grid 10^(-1 to 3.5 by 0.25).
#    Gate (fixed now): nested CV (outer 10-fold, inner 5-fold), 5 repeats; median Spearman rho >= 0.30 AND above the 95th percentile of 100 permuted-outcome nested CVs. A passing proxy is
#    refit on all 110 tumours and applied to the TCGA z-scores of the same genes, then z-scored over A. Limitation: the two cohorts use different RNA normalisations; z-scoring within each cohort
#    is the bridge; a proxy is a weighted mix of enzyme RNA, not a glycan measurement.
#    Exploratory (BH within each list, descriptive only, no labels): the 21 panel genes; the 9 genes of the 10 Re-Glyco picks (PECAM1, BCAM, CD55, ICAM1, CD44, ACE, DSG2, SUSD2, CD109;
#    mRNA of the carrier gene, which says nothing about the glycoform).
# 3. Models: main = Cox (Efron ties) OS ~ exposure + age + sex + stage on CC. Beside it (reported, not judged): unadjusted on CC; + smoking + purity (complete cases); OS censored at 5 years;
#    PFI as secondary endpoint (main covariates). PH check (cox.zph) for the exposure and globally, reported. No cut-point search; median-split Kaplan-Meier tables and log-rank p for figures only.
# 4. Labels (main model): Associated_worse / Associated_better if Holm p < 0.05 within the family (HR > 1 / < 1); else Equivalent if the TOST p for HR per SD inside 0.80 to 1.25 is < 0.05
#    after Holm; else Not_clear.
# 5. Controls (section 1, judged before any real exposure-survival association is computed):
#    PC positive control: PROLIF = z of the mean z of MKI67, TOP2A, CCNB1, BUB1, AURKA, CDK1, PLK1, TPX2, CENPF (a choice of canonical proliferation genes, not a published signature;
#       evidence that proliferation predicts LUAD outcome: Wistuba et al. 2013, PMID 24048333, CCP score). PASSED if HR > 1 with one-sided p < 0.025 in the main model. If FAILED, every label
#       carries _control_FAILED.
#    PW power: Weibull PH model of OS on age + sex + stage fitted to CC (no exposure) and Weibull censoring fitted to the reversed status; event times simulated with a planted HR per SD of the real
#       exposure (1, 1.15, 1.2, 1.3, 1.5), censoring simulated, main Cox model refit; 500 repeats per exposure x HR; set A decides, set B shows seed stability. Power = share with p < 0.05 / k and
#       HR > 1 (k = family size; Bonferroni is conservative for Holm). An exposure is sensitive if power >= 0.80 at HR 1.3; otherwise its Not_clear reads Not_clear_test_not_sensitive.
#       E1: share labelled Equivalent (TOST p < 0.05 / k) at HR 1.3 must be <= 0.05, otherwise Equivalent reads Equivalent_not_reported. Equivalent at HR 1 (E2) and the share of p < 0.05 at HR 1
#       are reported, not judged.
#    NL null: real outcome and covariates kept, all exposures permuted together across patients, main model refit; 500 permutations per set. Family-wise rate (any Holm p < 0.05 in the family)
#       <= 0.07 (set A decides); if a family fails, its Associated labels carry _null_check_FAILED. Per-exposure rate of p < 0.05 reported.
#    Determinism: 10 simulated repeats and the first proxy CV repeat are recomputed and must be identical. Section 2 computes all tables twice and requires identical content md5.
# 6. Real result (section 2): primary and secondary tables with labels, all models long table, exploratory screen, Kaplan-Meier tables; cohort table (patient, outcomes, covariates, exposures).
# 7. Seeds: power A 26100000 + 6000 x exposure + 1000 x HR index + repeat; null A 26200000 + permutation; proxy 26300000 + 1000 x trait + repeat (permutations + 100 + p, final lambda + 900);
#    power B 26400000; null B 26500000 (same patterns). Overlap check in the code; next free base 26600000.
# 8. Placement (analysis plan rule 8): a test that answered goes into Methods and Results; a test that could not answer gets one line in the main text, methods in the Supplement.
# PRESPEC-END

ROOT20 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
RAW20 <- file.path(ROOT20, "data/raw"); PROC20 <- file.path(ROOT20, "data/processed"); TBL20 <- file.path(ROOT20, "results/tables"); LOG20 <- file.path(ROOT20, "results/logs")
OK1_20 <- file.path(PROC20, "20_section1_ok.txt"); FVER20 <- file.path(PROC20, "20_controls_verdict.txt"); FRES20 <- file.path(PROC20, "20_results_verdict.txt")
F20 <- c(expr = file.path(RAW20, "TCGA.LUAD.sampleMap_HiSeqV2.gz"), clin = file.path(RAW20, "TCGA.LUAD.sampleMap_LUAD_clinicalMatrix"),
         surv = file.path(RAW20, "TCGA_LUAD_survival.tsv"), tr15 = file.path(TBL20, "15_sample_traits_run1.tsv"))
MD5_20 <- c(expr = "bcff7dfabf3da82ce215bd2649c4dd4a", clin = "78fa8a7c22a70f6d404f3d6ac6513a4a", surv = "fbcc4466d5284f9ebae0f3960d00b551", tr15 = "a692c2d792718f4f32c230a1f81634e8")
MD5_HELPERS20 <- "31ff418f28195489c50cc3686f3e58b7"

PANEL21 <- c("FUT8", "ST6GAL1", "ST3GAL1", "ST3GAL2", "ST3GAL4", "ST3GAL5", "ST3GAL6", "MGAT1", "MGAT2", "MGAT3", "MGAT4A", "MGAT4B", "MGAT5",
             "B4GALT1", "B4GALT2", "B4GALT3", "B4GALT4", "B4GALT5", "MAN1A1", "MAN1A2", "MAN2A1")
PRIM5 <- c("FUT8", "ST6GAL1", "ST3GAL4", "MGAT5", "MGAT1"); UP4 <- c("FUT8", "ST6GAL1", "MGAT5", "B4GALT1")
PROLIF9 <- c("MKI67", "TOP2A", "CCNB1", "BUB1", "AURKA", "CDK1", "PLK1", "TPX2", "CENPF")
ATLAS9 <- c("PECAM1", "BCAM", "CD55", "ICAM1", "CD44", "ACE", "DSG2", "SUSD2", "CD109")
GENES20 <- unique(c(PANEL21, PROLIF9, ATLAS9))
TRAITS20 <- c("F", "S", "BR", "HM", "F01")
COV_MAIN20 <- c("age", "sex", "stage3"); EQ_HR20 <- 1.25; DAYS5_20 <- 1826
LAMS20 <- 10^seq(-1, 3.5, by = 0.25); PROXY_GATE20 <- 0.30; NOUT20 <- 5L; NPERM20 <- 100L
HRS20 <- c(1, 1.15, 1.2, 1.3, 1.5); NREP20 <- 500L; NNULL20 <- 500L; POWER_MIN20 <- 0.80; E1_MAX20 <- 0.05; FWER_MAX20 <- 0.07; J_MAX20 <- 12L
SEED20 <- c(powA = 26100000, nullA = 26200000, proxy = 26300000, powB = 26400000, nullB = 26500000)

HP20 <- file.path(ROOT20, "scripts/SglyLUAD_20_helpers.R")
if (!identical(unname(tools::md5sum(HP20)), MD5_HELPERS20)) stop("SglyLUAD_20_helpers.R md5 differs from the one written in this script. Stopping.")
source(HP20)
suppressPackageStartupMessages(library(survival))

check_seeds20 <- function() {
  if (6000L <= 1000L * length(HRS20) + NREP20 || NOUT20 >= 100L || NPERM20 >= 800L) stop("Seed spacing inside a set is too small")
  rg <- rbind(powA = SEED20[["powA"]] + c(6000 + 1000 + 1, 6000 * J_MAX20 + 1000 * length(HRS20) + NREP20),
              nullA = SEED20[["nullA"]] + c(1, NNULL20),
              proxy = SEED20[["proxy"]] + c(1000 + 1, 1000 * length(TRAITS20) + 900),
              powB = SEED20[["powB"]] + c(6000 + 1000 + 1, 6000 * J_MAX20 + 1000 * length(HRS20) + NREP20),
              nullB = SEED20[["nullB"]] + c(1, NNULL20))
  s <- rg[order(rg[, 1]), ]; ov <- any(s[-1, 1] <= s[-nrow(s), 2])
  if (ov || any(rg < 26100000) || any(rg >= 26600000)) stop("Seed sets overlap or leave 26100000-26599999.")
  cat("Seed sets:", paste(sprintf("%s %d-%d", rownames(rg), rg[, 1], rg[, 2]), collapse = "; "), "; no overlap; next free base 26600000\n")
}
md5check20 <- function() {
  obs <- unname(tools::md5sum(F20)); ok <- !is.na(obs) & obs == unname(MD5_20[names(F20)])
  print(data.frame(file = basename(F20), md5 = obs, ok = ok), row.names = FALSE)
  if (!all(ok)) stop("An input md5 differs or is missing. Stopping before any analysis.")
}

# ======================= SECTION 1: cohort, exposures, proxies, controls (no real exposure-survival association is computed) =======================
if (file.exists(OK1_20)) file.remove(OK1_20)
sink(file.path(LOG20, "20_section1_checks_controls.txt"), split = TRUE)
s1 <- tryCatch({
  options(warn = 1, width = 220); t0 <- Sys.time()
  cat("Script 20, section 1 (cohort, exposures, proxies, controls). Started", format(t0), "\n", R.version.string, "\n")
  cat("survival", as.character(utils::packageVersion("survival")), "\n")
  cat("args(coxph):\n"); print(args(survival::coxph)); cat("args(survreg):\n"); print(args(survival::survreg)); cat("args(cox.zph):\n"); print(args(survival::cox.zph))
  check_seeds20()
  cat("\n--- inputs (md5) ---\n"); md5check20()

  cat("\n--- cohort ---\n")
  EXg <- read_expr20(F20[["expr"]], GENES20)
  clin <- rdchr20(F20[["clin"]]); surv <- rd20(F20[["surv"]])
  D <- build_cohort20(colnames(EXg), clin, surv)
  cat("Expression columns", ncol(EXg), "; primary tumour (-01) patients", nrow(D), "; with a survival row", sum(D$in_surv), "; with a clinical -01 row", sum(D$in_clin), "\n")
  cat("OS missing", sum(is.na(D$os) | is.na(D$os_time)), "; OS.time <= 0", sum(!is.na(D$os_time) & D$os_time <= 0), "\n")
  A <- D[!is.na(D$os) & is.finite(D$os_time) & D$os_time > 0, , drop = FALSE]
  A$time <- A$os_time; A$event <- A$os
  A$time5 <- pmin(A$time, DAYS5_20); A$event5 <- ifelse(A$time > DAYS5_20, 0L, A$event)
  A$pfi_t <- ifelse(is.finite(A$pfi_time) & A$pfi_time > 0, A$pfi_time, NA_real_); A$pfi_e <- ifelse(is.na(A$pfi_t), NA_integer_, A$pfi)
  stopifnot(all(A$event %in% c(0L, 1L)))
  cat("Analysis cohort A:", nrow(A), "patients,", sum(A$event), "deaths; 5-year deaths", sum(A$event5), "; PFI usable", sum(!is.na(A$pfi_t)), "with", sum(A$pfi_e, na.rm = TRUE), "events\n")
  cat("Missing in A: age", sum(is.na(A$age)), "; sex", sum(is.na(A$sex)), "; stage", sum(is.na(A$stage3)), "; smoking", sum(is.na(A$smoke)), "; purity", sum(is.na(A$purity)), "\n")
  cat("Stage labels (raw -> class):\n"); print(table(raw = A$stage_raw, class = addNA(A$stage3)))
  cat("Smoking codes (raw -> class) [assumed: 1 = lifelong non-smoker]:\n"); print(table(raw = A$smoke_raw, class = addNA(A$smoke)))
  ccidx <- stats::complete.cases(A[, COV_MAIN20]); CC <- A[ccidx, , drop = FALSE]
  cat("Main cohort CC (age, sex, stage present):", nrow(CC), "patients,", sum(CC$event), "deaths; with smoking and purity:",
      sum(stats::complete.cases(CC[, c("smoke", "purity")])), "patients; median follow-up of censored (days):", stats::median(CC$time[CC$event == 0]), "\n")

  cat("\n--- expression of the needed genes over A (log2 RSEM + 1) ---\n")
  E <- t(EXg[, A$col, drop = FALSE]); rownames(E) <- A$patient
  es <- data.frame(gene = colnames(E), median = apply(E, 2, stats::median), share_zero = colMeans(E == 0), sd = apply(E, 2, stats::sd))
  pr20(es)
  ZA <- apply(E, 2, zs20)

  cat("\n--- CPTAC trait proxies (ridge, nested CV; outcome = trait score, predictors = RNA of the 21 panel genes) ---\n")
  tr <- rd20(F20[["tr15"]]); need20(tr, c("type", paste0("score_", TRAITS20), paste0("rna_", PANEL21)), "15_sample_traits_run1.tsv")
  tr <- tr[tr$type == "T", , drop = FALSE]; if (nrow(tr) != 110L) stop("Expected 110 CPTAC tumours in table 15, found ", nrow(tr))
  RC <- as.matrix(tr[, paste0("rna_", PANEL21)]); colnames(RC) <- PANEL21; if (anyNA(RC)) stop("Missing CPTAC RNA values in the panel genes")
  ZC <- apply(RC, 2, zs20)
  tp <- Sys.time()
  PX <- run_proxy20(ZC, tr, TRAITS20, LAMS20, SEED20[["proxy"]], NOUT20, NPERM20, PROXY_GATE20)
  cat(sprintf("Proxies done in %.1f min\n", as.numeric(difftime(Sys.time(), tp, units = "mins")))); pr20(PX$cv)
  det_px <- identical(outer_cv20(ZC[is.finite(tr$score_F), ], tr$score_F[is.finite(tr$score_F)], LAMS20, SEED20[["proxy"]] + 1001L),
                      outer_cv20(ZC[is.finite(tr$score_F), ], tr$score_F[is.finite(tr$score_F)], LAMS20, SEED20[["proxy"]] + 1001L))
  cat("Determinism (proxy CV, trait F repeat 1 twice):", if (det_px) "identical" else "DIFFERENT", "\n"); if (!det_px) stop("Proxy CV is not deterministic")
  PASS_PX <- PX$cv$trait[PX$cv$gate_pass]
  cat("Proxies passing the gate:", if (length(PASS_PX)) paste(PASS_PX, collapse = ", ") else "none", "\n")
  cat("Weights of the passing proxies (per SD of each gene's RNA):\n"); if (length(PASS_PX)) pr20(PX$weights[PX$weights$trait %in% PASS_PX, ])

  cat("\n--- exposures ---\n")
  XA <- cbind(ZA[, PRIM5, drop = FALSE], ENZ_UP_SCORE = zs20(rowMeans(ZA[, UP4])))
  FAM <- rep("primary", ncol(XA))
  for (t in PASS_PX) { XA <- cbind(XA, zs20(ridge_pred20(PX$fits[[t]], ZA[, PANEL21]))); colnames(XA)[ncol(XA)] <- paste0("PROXY_", t); FAM <- c(FAM, "secondary") }
  XA <- cbind(XA, PROLIF = zs20(rowMeans(ZA[, PROLIF9]))); FAM <- c(FAM, "control")
  if (ncol(XA) > J_MAX20) stop("More exposures than the seed plan allows")
  KFAM <- c(primary = 6, secondary = max(1L, length(PASS_PX)), control = 1)
  cat("Exposures:", paste(sprintf("%s (%s)", colnames(XA), FAM), collapse = ", "), "\n")
  cat("Spearman correlation between exposures over A:\n"); print(round(stats::cor(XA, method = "spearman"), 2))
  XCC <- XA[ccidx, , drop = FALSE]

  cat("\n--- PC positive control: proliferation score, main model ---\n")
  pc <- cox20(CC, XCC[, "PROLIF"], COV_MAIN20)
  posok <- pc$b > 0 && pc$p / 2 < 0.025
  pr20(pc)
  dpc <- CC; dpc$x <- XCC[, "PROLIF"]; fpc <- survival::coxph(Surv(time, event) ~ x + age + sex + stage3, data = dpc, ties = "efron")
  cat("Full model (HR and 95% CI of every term):\n"); print(round(summary(fpc)$conf.int[, c(1, 3, 4)], 3))
  cat("PC verdict:", if (posok) "PASSED" else "FAILED", sprintf("(HR %.3f, one-sided p %.2e, rule HR > 1 and p < 0.025)", pc$HR, pc$p / 2), "\n")

  cat("\n--- PW power simulation (Weibull on CC) ---\n")
  SF <- sim_fit20(CC)
  cat(sprintf("Weibull event model scale %.3f (shape %.3f); censoring model scale %.3f, intercept %.3f; real deaths in CC %d of %d\n",
              SF$sigma, 1 / SF$sigma, SF$sc, SF$muc, sum(CC$event), nrow(CC)))
  tw <- Sys.time()
  PWA <- run_power20(CC, SF, XCC, FAM, KFAM, SEED20[["powA"]], NREP20, HRS20)
  cat(sprintf("Set A done in %.1f min\n", as.numeric(difftime(Sys.time(), tw, units = "mins"))))
  PWB <- run_power20(CC, SF, XCC, FAM, KFAM, SEED20[["powB"]], NREP20, HRS20)
  cat(sprintf("Set B done in %.1f min (total)\n", as.numeric(difftime(Sys.time(), tw, units = "mins"))))
  cat("Set A:\n"); pr20(PWA); cat("Set B:\n"); pr20(PWB)
  d1 <- vapply(1:10, function(i) sim_one20(CC, SF, XCC[, 1], log(1.3), SEED20[["powA"]] + 6000L + 4000L + i)$b, 0)
  d2 <- vapply(1:10, function(i) sim_one20(CC, SF, XCC[, 1], log(1.3), SEED20[["powA"]] + 6000L + 4000L + i)$b, 0)
  detok <- identical(d1, d2); cat("Determinism (10 simulated repeats twice):", if (detok) "identical" else "DIFFERENT", "\n"); if (!detok) stop("Simulation is not deterministic")

  cat("\n--- NL permutation null (real outcome, exposures permuted together) ---\n")
  tn <- Sys.time()
  NULA <- run_null20(CC, XCC, FAM, SEED20[["nullA"]], NNULL20); NULB <- run_null20(CC, XCC, FAM, SEED20[["nullB"]], NNULL20)
  cat(sprintf("Null sets A and B done in %.1f min\n", as.numeric(difftime(Sys.time(), tn, units = "mins"))))
  NSA <- null_summ20(NULA); NSB <- null_summ20(NULB)
  cat("Family-wise rate, set A:\n"); pr20(NSA$fwer); cat("set B:\n"); pr20(NSB$fwer)
  cat("Per-exposure rate of p < 0.05, set A:\n"); pr20(NSA$per); cat("set B:\n"); pr20(NSB$per)

  cat("\n--- decisions (set A decides; set B shown for stability) ---\n")
  dec <- function(PW, NS) {
    p13 <- PW[PW$HR_planted == 1.3, ]; p13 <- p13[match(colnames(XCC), p13$exposure), ]
    fw <- NS$fwer$fwer_holm[match(FAM, NS$fwer$family)]
    data.frame(exposure = colnames(XCC), family = FAM, power_HR1.3 = p13$power_bonf, sensitive = p13$power_bonf >= POWER_MIN20,
               equiv_at_HR1.3 = p13$equiv_bonf, e1ok = p13$equiv_bonf <= E1_MAX20, family_fwer = fw, nullok = fw <= FWER_MAX20, stringsAsFactors = FALSE)
  }
  DA <- dec(PWA, NSA); DB <- dec(PWB, NSB)
  DA$borderline <- DA$sensitive != DB$sensitive | DA$e1ok != DB$e1ok | DA$nullok != DB$nullok
  DA$posok <- posok
  pr20(DA)
  cat("Positive control:", if (posok) "PASSED" else "FAILED", "; families failing the null check (set A):",
      paste(unique(DA$family[!DA$nullok]), collapse = ", "), if (all(DA$nullok)) "none", "\n")

  invisible(wr20(PX$cv, file.path(TBL20, "20_proxy_cv_run1.tsv"))); invisible(wr20(PX$weights, file.path(TBL20, "20_proxy_weights_run1.tsv")))
  invisible(wr20(PWA, file.path(TBL20, "20_power_setA_run1.tsv"))); invisible(wr20(PWB, file.path(TBL20, "20_power_setB_run1.tsv")))
  invisible(wr20(merge(NSA$per, NSA$fwer, by = "family"), file.path(TBL20, "20_null_setA_run1.tsv")))
  invisible(wr20(merge(NSB$per, NSB$fwer, by = "family"), file.path(TBL20, "20_null_setB_run1.tsv")))
  invisible(wr20(cbind(exposure = "PROLIF", pc), file.path(TBL20, "20_posctrl_run1.tsv")))
  invisible(wr20(DA, file.path(TBL20, "20_decisions.tsv")))
  writeLines(c(paste("date", format(Sys.time())), paste("positive_control", if (posok) "PASSED" else "FAILED"),
               paste("proxies_passing", if (length(PASS_PX)) paste(PASS_PX, collapse = ",") else "none"),
               sprintf("%s sensitive=%s e1ok=%s nullok=%s borderline=%s", DA$exposure, DA$sensitive, DA$e1ok, DA$nullok, DA$borderline)), FVER20)
  writeLines(format(Sys.time()), OK1_20)
  cat(sprintf("\nSection 1 done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  TRUE
}, error = function(e) { cat("\nSTOPPED in section 1:", conditionMessage(e), "\n"); FALSE }, finally = sink())
if (!isTRUE(s1) || !file.exists(OK1_20)) stop("Section 1 did not finish; see results/logs/20_section1_checks_controls.txt")

# ======================= SECTION 2: real result (labels fixed above) =======================
sink(file.path(LOG20, "20_section2_results.txt"), split = TRUE)
s2 <- tryCatch({
  t2 <- Sys.time(); cat("Script 20, section 2 (real result). Started", format(t2), "\n")
  real20 <- function() {
    XR <- XCC[, colnames(XCC) != "PROLIF", drop = FALSE]; FR <- FAM[colnames(XCC) != "PROLIF"]
    LONG <- models20(CC, XR, FR)
    main <- LONG[LONG$model == "main", , drop = FALSE]
    fam_tab <- function(f) {
      m <- main[main$family == f, , drop = FALSE]; if (!nrow(m)) return(NULL)
      m$p_holm <- stats::p.adjust(m$p, "holm"); m$p_tost_holm <- stats::p.adjust(m$p_tost, "holm")
      m$label_raw <- label20(m$p_holm, m$p_tost_holm, m$HR)
      d <- DA[match(m$exposure, DA$exposure), ]
      m$label <- final20(m$label_raw, d$sensitive, d$e1ok, d$nullok, posok)
      m$power_HR1.3 <- d$power_HR1.3; m$borderline <- d$borderline
      m
    }
    PRIM <- fam_tab("primary"); SEC <- fam_tab("secondary")
    SG <- c(PANEL21, ATLAS9); lst <- c(rep("panel21", length(PANEL21)), rep("atlas9", length(ATLAS9)))
    SCR <- do.call(rbind, lapply(seq_along(SG), function(i) cbind(data.frame(gene = SG[i], list = lst[i], stringsAsFactors = FALSE),
                                                                   cox20(CC, ZA[ccidx, SG[i]], COV_MAIN20))))
    SCR$p_BH <- stats::ave(SCR$p, SCR$list, FUN = function(p) stats::p.adjust(p, "BH"))
    KM <- lapply(colnames(XR), function(e) km20(CC, XR[, e], e))
    KMT <- do.call(rbind, lapply(KM, `[[`, "tab")); KMP <- data.frame(exposure = colnames(XR), logrank_p = vapply(KM, `[[`, 0, "logrank_p"))
    XO <- as.data.frame(XA); names(XO) <- paste0("exp_", names(XO))
    ZO <- as.data.frame(ZA[, unique(c(PANEL21, ATLAS9, PROLIF9))]); names(ZO) <- paste0("z_", names(ZO))
    COH <- cbind(A[, c("patient", "time", "event", "time5", "event5", "pfi_t", "pfi_e", "age", "sex", "stage3", "smoke", "purity")], in_main = ccidx, XO, ZO)
    list(long = LONG, primary = PRIM, secondary = SEC, screen = SCR, km = KMT, km_p = KMP, cohort = COH)
  }
  R1 <- real20(); R2 <- real20()
  same <- vapply(names(R1), function(k) identical(cmd5_20(R1[[k]]), cmd5_20(R2[[k]])), TRUE)
  cat("Computed twice, content md5 identical:", paste(sprintf("%s %s", names(same), same), collapse = "; "), "\n"); if (!all(same)) stop("Section 2 is not reproducible")
  cols <- c("exposure", "n", "events", "HR", "HR_lo", "HR_hi", "p", "p_holm", "p_tost_holm", "zph_x", "power_HR1.3", "borderline", "label")
  cat("\n--- Primary family (main model: OS ~ exposure + age + sex + stage; HR per SD) ---\n"); pr20(R1$primary[, cols])
  if (!is.null(R1$secondary)) { cat("\n--- Secondary family (CPTAC-trained trait proxies) ---\n"); pr20(R1$secondary[, cols]) } else cat("\nNo secondary family (no proxy passed the gate).\n")
  cat("\n--- All models (reported beside the main model, not judged) ---\n"); pr20(R1$long[, c("exposure", "model", "n", "events", "HR", "HR_lo", "HR_hi", "p", "zph_x", "zph_global")])
  cat("\n--- Exploratory screen (main model; BH within each list; descriptive) ---\n"); pr20(R1$screen[order(R1$screen$list, R1$screen$p), c("list", "gene", "n", "events", "HR", "HR_lo", "HR_hi", "p", "p_BH")])
  cat("\n--- Median split, log-rank p (figure data only) ---\n"); pr20(R1$km_p)
  m <- c(primary = wr20(R1$primary, file.path(TBL20, "20_primary_run1.tsv")),
         long = wr20(R1$long, file.path(TBL20, "20_models_run1.tsv")),
         screen = wr20(R1$screen, file.path(TBL20, "20_screen_run1.tsv")),
         km = wr20(R1$km, file.path(TBL20, "20_km_run1.tsv")),
         km_p = wr20(R1$km_p, file.path(TBL20, "20_km_logrank_run1.tsv")),
         cohort = wr20(R1$cohort, file.path(TBL20, "20_cohort_run1.tsv")))
  if (!is.null(R1$secondary)) m <- c(m, secondary = wr20(R1$secondary, file.path(TBL20, "20_secondary_run1.tsv")))
  cat("\nTables written (md5):\n"); print(m)
  L <- rbind(R1$primary, R1$secondary)
  writeLines(c(paste("date", format(Sys.time())), sprintf("%s %s HR %.3f (%.3f-%.3f) p_holm %.3g", L$exposure, L$label, L$HR, L$HR_lo, L$HR_hi, L$p_holm)), FRES20)
  cat(sprintf("\nSection 2 done in %.1f min\n", as.numeric(difftime(Sys.time(), t2, units = "mins"))))
  TRUE
}, error = function(e) { cat("\nSTOPPED in section 2:", conditionMessage(e), "\n"); FALSE }, finally = sink())
if (!isTRUE(s2)) stop("Section 2 did not finish; see results/logs/20_section2_results.txt")
cat("Script 20 finished.\n")
