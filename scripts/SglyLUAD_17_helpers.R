# SglyLUAD_17_helpers.R  (part of script 17; sourced at the start of every section of SglyLUAD_17_structure_glycan.R)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_17_structure_glycan.R (fixed 2026-10-27, detection >= 1 sample).
# SglyLUAD_13_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_05_helpers.R, SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there). SglyLUAD_17_core.R holds the plain functions.
# Finished scripts are never modified. Added after the primary analysis: nothing here changes a B or C label.

ROOT17 <- if (exists("ROOT_TEST17")) ROOT_TEST17 else local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H13_MD5_17 <- "ca589b96646e8f53f98513dfd3d242fc"
if (!exists("MOCK17")) {                                                      # MOCK17 is set only in test runs
  if (unname(tools::md5sum(file.path(ROOT17, "scripts/SglyLUAD_13_helpers.R"))) != H13_MD5_17) stop("SglyLUAD_13_helpers.R md5 differs from the expected value. Stopping.")
  source(file.path(ROOT17, "scripts/SglyLUAD_13_helpers.R"))    # gives md5_check_02, fmt, PROC and, through 05/04/03, the project test functions
} else { PROC <- file.path(ROOT17, "data/processed"); fmt <- function(x) format(x, big.mark = ",", scientific = FALSE); md5_check_02 <- function() invisible(TRUE) }
CORE_FILE17 <- file.path(ROOT17, "scripts/SglyLUAD_17_core.R")
source(CORE_FILE17)
if (!requireNamespace("lme4", quietly = TRUE)) { cat("lme4 is not installed; installing it from CRAN (once).\n"); utils::install.packages("lme4", repos = "https://cloud.r-project.org") }
if (!requireNamespace("lme4", quietly = TRUE)) stop("lme4 is not available. Stopping.")
TB17 <- file.path(ROOT17, "results/tables")
F06_FILE <- file.path(PROC, "06_site_structure_features.tsv"); F06_MD5 <- "6d798c2226b94b2cd504d576c63c1155"
F16_FILE <- file.path(TB17, "16_site_parts_run1.tsv");         F16_MD5 <- "ebc44af10858c5b794f1e1d298d12892"

# ---- inputs: counts of detection per glycoform, the structure features and the script 16 site parts ----
load_raw17 <- function() {
  if (exists("MOCK17")) return(mock_raw17())
  md5_check_02()
  for (f in list(c(F06_FILE, F06_MD5), c(F16_FILE, F16_MD5))) {
    m <- unname(tools::md5sum(f[1])); cat(basename(f[1]), "md5:", m, ifelse(m == f[2], "(matches the recorded value)", "(DIFFERS)"), "\n")
    if (m != f[2]) stop(basename(f[1]), " md5 differs from the recorded value. Stopping.")
  }
  info <- readRDS(file.path(PROC, "02_glyco_info.rds")); U <- readRDS(file.path(PROC, "02_glyco_unadjusted.rds"))
  stopifnot(identical(rownames(U), info$id), all(c("id", "gene", "site_id", "glycan") %in% names(info)))
  nmeas <- rowSums(!is.na(U)); rm(U); invisible(gc())
  feat <- utils::read.delim(F06_FILE, stringsAsFactors = FALSE, na.strings = "NA")
  p16 <- utils::read.delim(F16_FILE, stringsAsFactors = FALSE)
  stopifnot(nrow(feat) == 11843L, nrow(p16) == 796L, all(c("site_id", "gene", "n_glycoforms", "blup_site", "mean_d_site", "sd_blup_glycoform") %in% names(p16)))
  list(info = info, nmeas = nmeas, feat = feat, p16 = p16)
}
# analysis tables for the three detection thresholds and the Part 2 table
setup17 <- function(raw) {
  tabs <- lapply(DET17, function(dm) prep_sites17(site_counts17(raw$info$site_id, raw$info$gene, raw$info$glycan, raw$nmeas, dm), raw$feat, MIN_GLY17))
  list(tabs = tabs, p2 = prep_part2_17(raw$p16, raw$feat))
}
prep_part2_17 <- function(p16, feat) {
  ft <- feat[feat$status == "mapped" & is.finite(feat$rsa) & is.finite(feat$plddt), c("site_id", "rsa", "plddt")]
  d <- merge(p16, ft, by = "site_id", suffixes = c("", ".f"))
  d <- d[is.finite(d$blup_site) & is.finite(d$sd_blup_glycoform) & is.finite(d$n_glycoforms), , drop = FALSE]
  d <- d[order(d$gene, d$site_id), , drop = FALSE]; rownames(d) <- NULL
  d$gene_idx <- match(d$gene, unique(d$gene))
  d$rsa_z <- zs17(d$rsa); d$plddt_z <- zs17(d$plddt); d$logn_g <- log(d$n_glycoforms)
  d$y_abs <- zs17(abs(d$blup_site)); d$y_sd <- zs17(d$sd_blup_glycoform); d$y_blup <- zs17(d$blup_site)
  d
}
counts17 <- function(S) {
  one <- function(d) c(sites = nrow(d), genes = length(unique(d$gene_idx)), genes_ge2_sites = sum(tabulate(d$gene_idx) >= 2L), sites_in_ge2 = sum(tabulate(d$gene_idx)[d$gene_idx] >= 2L),
                       sites_with_F = sum(d$k_F > 0), sites_with_S = sum(d$k_S > 0), sites_with_BR = sum(d$k_BR > 0), sites_with_HM = sum(d$k_HM > 0),
                       glycoforms = sum(d$n_det), n_det_median = stats::median(d$n_det), n_det_max = max(d$n_det), with_distance = sum(is.finite(d$dist_z)), fragment_model = sum(d$fragment_model == 1, na.rm = TRUE))
  m <- sapply(S$tabs, one)
  m <- cbind(m, part2 = c(nrow(S$p2), length(unique(S$p2$gene_idx)), sum(tabulate(S$p2$gene_idx) >= 2L), sum(tabulate(S$p2$gene_idx)[S$p2$gene_idx] >= 2L), rep(NA, 9)))
  data.frame(item = rownames(m), m, row.names = NULL, check.names = FALSE)
}

# ---- controls: simulation on the full design, permutation of the real outcomes ----
primary_vars17 <- c("rsa_z", "plddt_z", "logn")
run_sims17 <- function(D, params, st) {
  X1 <- make_X17(D, primary_vars17, TRUE); X0 <- make_X17(D, primary_vars17, FALSE)
  t0 <- Sys.time(); tab <- list()
  for (tri in seq_along(TR17)) for (j in SC17$idx) for (rep in seq_len(N_REP17)) {
    tab[[length(tab) + 1L]] <- one_sim17(TR17[tri], tri, D, X1, X0, params[[TR17[tri]]], SC17[j, ], rep, st$K)
  }
  tab <- do.call(rbind, tab); secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  # determinism: the first N_RECHECK repeats of every trait and scenario are run again and must be identical
  chk <- list()
  for (tri in seq_along(TR17)) for (j in SC17$idx) for (rep in seq_len(N_RECHECK17)) chk[[length(chk) + 1L]] <- one_sim17(TR17[tri], tri, D, X1, X0, params[[TR17[tri]]], SC17[j, ], rep, st$K)
  chk <- do.call(rbind, chk)
  key <- paste(tab$trait, tab$scenario, tab$rep); kc <- paste(chk$trait, chk$scenario, chk$rep)
  a <- tab[match(kc, key), ]; rownames(a) <- NULL; rownames(chk) <- NULL
  list(tab = tab, seconds = secs, deterministic = isTRUE(all.equal(a, chk, tolerance = 0)))
}
perm_real17 <- function(D, nperm = N_PERM17) {
  X0 <- NULL; out <- list()
  for (tri in seq_along(TR17)) {
    k <- D[[paste0("k_", TR17[tri])]]
    for (r in seq_len(nperm)) {
      set.seed(perm_seed17(tri, r)); idx <- perm_within17(D$gene_idx)
      d2 <- D; d2$rsa_z <- D$rsa_z[idx]; d2$plddt_z <- D$plddt_z[idx]
      f <- fit_site17(make_X17(d2, primary_vars17, TRUE), k, D$n_det, D$gene_idx)
      out[[length(out) + 1L]] <- data.frame(trait = TR17[tri], rep = r, ok = !is.null(f),
                                            rsa_p = if (is.null(f)) NA_real_ else f$p[f$term == "rsa_z_w"], plddt_p = if (is.null(f)) NA_real_ else f$p[f$term == "plddt_z_w"])
    }
  }
  do.call(rbind, out)
}
part2_terms17 <- c("rsa_z", "plddt_z")
part2_fit17 <- function(d, mundlak = FALSE) {
  X <- make_X17(d, c("rsa_z", "plddt_z", "logn_g"), mundlak); out <- list()
  oc <- c(abs_blup = "y_abs", sd_glyco = "y_sd", blup_signed = "y_blup")
  for (nm in names(oc)) {
    f <- fit_ols17(X, d[[oc[[nm]]]], d$gene_idx)
    if (!is.null(f)) { f$outcome <- nm; out[[length(out) + 1L]] <- f }
  }
  if (length(out)) do.call(rbind, out) else NULL
}
perm_part2_17 <- function(d, nperm = N_PERM2_17) {
  out <- list()
  for (r in seq_len(nperm)) {
    set.seed(perm2_seed17(r)); idx <- perm_blocks17(d$gene_idx)
    d2 <- d; d2$rsa_z <- d$rsa_z[idx]; d2$plddt_z <- d$plddt_z[idx]
    f <- part2_fit17(d2, FALSE)
    if (!is.null(f)) { f <- f[f$term %in% part2_terms17, ]; out[[length(out) + 1L]] <- data.frame(rep = r, outcome = f$outcome, term = f$term, p = f$p) }
  }
  do.call(rbind, out)
}

# ---- real results (labels use the controls verdict V) ----
SPECS17 <- list(
  prim       = list(vars = c("rsa_z", "plddt_z", "logn"), mundlak = TRUE,  tab = "primary", subset = "all"),
  pooled     = list(vars = c("rsa_z", "plddt_z", "logn"), mundlak = FALSE, tab = "primary", subset = "all"),
  rsa_only   = list(vars = c("rsa_z", "logn"),            mundlak = TRUE,  tab = "primary", subset = "all"),
  plddt_only = list(vars = c("plddt_z", "logn"),          mundlak = TRUE,  tab = "primary", subset = "all"),
  domain     = list(vars = c("rsa_z", "plddt_z", "dom", "logn"), mundlak = TRUE, tab = "primary", subset = "all"),
  distance   = list(vars = c("rsa_z", "plddt_z", "dist_z", "logn"), mundlak = TRUE, tab = "primary", subset = "dist"),
  ge5        = list(vars = c("rsa_z", "plddt_z", "logn"), mundlak = TRUE,  tab = "primary", subset = "ge5"),
  nofrag     = list(vars = c("rsa_z", "plddt_z", "logn"), mundlak = TRUE,  tab = "primary", subset = "nofrag"),
  det10      = list(vars = c("rsa_z", "plddt_z", "logn"), mundlak = TRUE,  tab = "det10",   subset = "all"),
  det22      = list(vars = c("rsa_z", "plddt_z", "logn"), mundlak = TRUE,  tab = "det22",   subset = "all"))
subset17 <- function(d, how) switch(how, all = d, dist = d[is.finite(d$dist_z), , drop = FALSE], ge5 = d[d$n_det >= 5L, , drop = FALSE],
                                    nofrag = d[!is.na(d$fragment_model) & d$fragment_model == 0, , drop = FALSE], stop("unknown subset"))
models17 <- function(S) {
  out <- list()
  for (sp in names(SPECS17)) {
    s <- SPECS17[[sp]]; d <- subset17(S$tabs[[s$tab]], s$subset)
    for (tr in TR17) {
      f <- fit_site17(make_X17(d, s$vars, s$mundlak), d[[paste0("k_", tr)]], d$n_det, d$gene_idx)
      if (is.null(f)) { out[[length(out) + 1L]] <- data.frame(trait = tr, model = sp, term = NA_character_, est = NA_real_, se = NA_real_, p = NA_real_, lo95 = NA_real_, hi95 = NA_real_, lo90 = NA_real_, hi90 = NA_real_,
                                                              OR = NA_real_, OR_lo95 = NA_real_, OR_hi95 = NA_real_, n_sites = nrow(d), n_genes = length(unique(d$gene_idx)), stringsAsFactors = FALSE); next }
      f <- f[f$term != "(Intercept)", ]
      out[[length(out) + 1L]] <- data.frame(trait = tr, model = sp, f[, c("term", "est", "se", "p", "lo95", "hi95", "lo90", "hi90")], OR = exp(f$est), OR_lo95 = exp(f$lo95), OR_hi95 = exp(f$hi95),
                                            n_sites = nrow(d), n_genes = length(unique(d$gene_idx)), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}
FAMILIES17 <- data.frame(model = c("prim", "prim", "prim", "prim", "pooled", "pooled"), term = c("rsa_z_w", "plddt_z_w", "rsa_z_b", "plddt_z_b", "rsa_z", "plddt_z"),
                         family = c("prim_within", "prim_within", "prim_between", "prim_between", "pooled", "pooled"), feature = c("rsa", "plddt", "rsa", "plddt", "rsa", "plddt"), stringsAsFactors = FALSE)
labels17 <- function(M, V, hm_testable) {
  L <- merge(M, FAMILIES17, by = c("model", "term"))
  L$p_holm <- NA_real_
  for (fam in unique(L$family)) { i <- L$family == fam; L$p_holm[i] <- stats::p.adjust(L$p[i], "holm") }
  L$raw_label <- raw_label17(L$est, L$lo90, L$hi90, L$p_holm)
  L$final_label <- final_label17(L$raw_label, L$trait, V)
  if (!hm_testable) L$final_label[L$trait == "HM"] <- "Not_tested_HM_rare"
  L$expected_sign <- ifelse(L$feature == "rsa", EXPECT17[L$trait], NA)
  L$reading <- ifelse(L$feature == "rsa", replication17(L$final_label, L$trait), NA)
  L <- L[order(L$family, match(L$trait, TR17), L$feature), c("family", "trait", "feature", "term", "est", "se", "OR", "OR_lo95", "OR_hi95", "lo90", "hi90", "p", "p_holm", "raw_label", "final_label", "expected_sign", "reading", "n_sites", "n_genes")]
  rownames(L) <- NULL
  L
}
part2_label17 <- function(f, perm_ok) {
  f <- f[f$term %in% part2_terms17, ]
  f$p_holm <- stats::p.adjust(f$p, "holm")
  raw <- ifelse(f$p_holm < ALPHA17, ifelse(f$est > 0, "Associated_up", "Associated_down"), "Not_associated")
  f$final_label <- ifelse(grepl("^Associated", raw), paste0(raw, "_descriptive_script16_site_control_FAILED", ifelse(perm_ok, "", "_null_check_FAILED")),
                          ifelse(perm_ok, "Not_associated", "Not_associated_null_check_FAILED"))
  f
}
real17 <- function(S, V, bin_main_which = 0L) {
  hm_ok <- sum(S$tabs$primary$k_HM > 0) >= HM_MIN_SITES17
  M <- models17(S); L <- labels17(M, V, hm_ok)
  B <- bin_table17(S$tabs$primary, bin_main_which)
  P2 <- part2_fit17(S$p2, FALSE); P2m <- part2_fit17(S$p2, TRUE)
  P2l <- part2_label17(P2, V$perm_part2)
  P2l$n_sites <- nrow(S$p2); P2l$n_genes <- length(unique(S$p2$gene_idx))
  if (!is.null(P2m)) { P2m$n_sites <- nrow(S$p2); P2m$n_genes <- length(unique(S$p2$gene_idx)) }
  list(models = M, labels = L, bins = B, part2 = P2l, part2_mundlak = P2m, hm_testable = hm_ok)
}
site_table17 <- function(S) {
  d <- S$tabs$primary
  d[, c("site_id", "gene", "n_det", "k_F", "k_S", "k_BR", "k_HM", "rsa", "plddt", "in_domain", "dist_nearest_site", "fragment_model", "rsa_z", "plddt_z", "logn", "gene_idx")]
}
wr17 <- function(x, f) { utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE); unname(tools::md5sum(f)) }
content_md5_17 <- function(x) { tf <- tempfile(); on.exit(unlink(tf)); utils::write.table(x, tf, sep = "\t", quote = FALSE, row.names = FALSE); unname(tools::md5sum(tf)) }

# ---- guards on made-up tables shaped like the real ones ----
synthetic17 <- function() {
  # (a) trait flags
  fl <- glycan_flags17(c("N2H5F0S0G0", "N2H12F0S0G0", "N2H13F0S0G0", "N2H5F1S0G0", "N4H5F1S2G0", "N5H6F0S0G0", "N3H5F0S0G0", "N4H5F0S0G0"))
  stopifnot(identical(unname(fl[, "HM"]), c(1L, 1L, 0L, 0L, 0L, 0L, 0L, 0L)), identical(unname(fl[, "F"]), c(0L, 0L, 0L, 1L, 1L, 0L, 0L, 0L)),
            identical(unname(fl[, "S"]), c(0L, 0L, 0L, 0L, 1L, 0L, 0L, 0L)), identical(unname(fl[, "BR"]), c(0L, 0L, 0L, 0L, 0L, 1L, 0L, 0L)))
  cat("Guard passed (a): trait flags on 8 made-up compositions.\n")
  # (b) site counts equal a slow loop; the detection threshold removes rarely measured glycoforms
  set.seed(11); nsite <- 40; ng <- sample(1:12, nsite, replace = TRUE)
  sid <- rep(sprintf("S%03d_G%02d_1", 1:nsite, rep(1:20, length.out = nsite)), ng); gene <- sub("^S[0-9]+_(G[0-9]+)_1$", "\\1", sid)
  gly <- paste0("N", sample(2:6, length(sid), TRUE), "H", sample(3:9, length(sid), TRUE), "F", sample(0:2, length(sid), TRUE), "S", sample(0:3, length(sid), TRUE), "G0")
  nm <- sample(0:30, length(sid), TRUE)
  cn <- site_counts17(sid, gene, gly, nm, 5L)
  for (s in cn$site_id) { i <- which(sid == s & nm >= 5L); f <- glycan_flags17(gly[i]); r <- cn[cn$site_id == s, ]
    stopifnot(r$n_det == length(i), r$k_F == sum(f[, "F"]), r$k_S == sum(f[, "S"]), r$k_BR == sum(f[, "BR"]), r$k_HM == sum(f[, "HM"])) }
  stopifnot(setequal(cn$site_id, unique(sid[nm >= 5L])))
  cat("Guard passed (b): site counts equal a loop over sites (", nrow(cn), "sites ).\n")
  # (c) Mundlak parts: within parts sum to zero in every gene and within + between = the covariate
  mk <- mock_sites17(200, 3); mk$k_F <- rbinom(nrow(mk), mk$n_det, 0.4)
  cn2 <- data.frame(site_id = mk$site_id, gene = mk$gene, n_det = mk$n_det, k_F = mk$k_F, k_S = 0L, k_BR = 0L, k_HM = 0L)
  d <- prep_sites17(cn2, mk, 3L); X <- make_X17(d, c("rsa_z", "plddt_z", "logn"), TRUE)
  stopifnot(max(abs(tapply(X[, "rsa_z_w"], d$gene_idx, sum))) < 1e-9, max(abs(X[, "rsa_z_w"] + X[, "rsa_z_b"] - d$rsa_z)) < 1e-12, all(X[tabulate(d$gene_idx)[d$gene_idx] == 1L, "rsa_z_w"] == 0))
  cat("Guard passed (c): Mundlak parts (within sums to zero, within + between = covariate, single-site genes have within = 0).\n")
  # (d) cluster-robust variance equals the explicit loop
  y <- d$k_F / d$n_det; f <- stats::glm.fit(X, y, weights = d$n_det, family = stats::binomial()); mu <- f$fitted.values
  V1 <- cl_vcov17(X, d$n_det * (y - mu), d$n_det * mu * (1 - mu), d$gene_idx); V2 <- slow_cl_vcov17(X, d$n_det * (y - mu), d$n_det * mu * (1 - mu), d$gene_idx)
  stopifnot(max(abs(V1 - V2)) < 1e-12)
  cat(sprintf("Guard passed (d): cluster-robust variance equals the explicit loop (largest difference %.1e).\n", max(abs(V1 - V2))))
  # (e) the model recovers a planted slope on a large made-up design, and the planted null gives no association
  big <- mock_sites17(2500, 5); cnb <- data.frame(site_id = big$site_id, gene = big$gene, n_det = big$n_det, k_F = 0L, k_S = 0L, k_BR = 0L, k_HM = 0L)
  db <- prep_sites17(cnb, big, 3L); Xb <- make_X17(db, primary_vars17, TRUE)
  kb <- sim_k17(db, list(a = -0.3, s_g = 0.5, s_s = 0.5), log(1.4), 0, 99L)
  fb <- fit_site17(Xb, kb, db$n_det, db$gene_idx); w <- fb[fb$term == "rsa_z_w", ]; bb <- fb[fb$term == "rsa_z_b", ]
  stopifnot(abs(w$est - log(1.4) * 0.9) < 0.2, w$p < 0.01, abs(bb$est - log(1.4) * 0.9) < 0.2)
  kn <- sim_k17(db, list(a = -0.3, s_g = 0.5, s_s = 0.5), 0, 0, 98L); fn <- fit_site17(Xb, kn, db$n_det, db$gene_idx)
  stopifnot(all(fn$p[fn$term %in% c("rsa_z_w", "plddt_z_w", "rsa_z_b")] > 0.001))
  cat(sprintf("Guard passed (e): planted slope log(1.4) = %.3f recovered within %.3f and between %.3f (marginal attenuation expected); null p values not tiny.\n", log(1.4), w$est, bb$est))
  # (f) permutations: within-gene keeps each gene's rows, block swap keeps block sizes
  gi <- d$gene_idx; set.seed(5); pw <- perm_within17(gi); stopifnot(identical(gi[pw], gi), identical(sort(pw), seq_along(gi)), identical(tapply(pw, gi, function(x) paste(sort(x), collapse = ",")), tapply(seq_along(gi), gi, function(x) paste(sort(x), collapse = ","))))
  pb <- perm_blocks17(gi); stopifnot(identical(sort(pb), seq_along(gi)), identical(tabulate(gi), tabulate(gi[pb])))
  blocks_a <- tapply(seq_along(gi), gi, paste, collapse = ","); blocks_b <- tapply(pb, gi, paste, collapse = ",")
  chk_block <- vapply(seq_along(blocks_b), function(g) { r <- as.integer(strsplit(blocks_b[g], ",")[[1]]); length(unique(gi[r])) == 1L && identical(r, which(gi == gi[r[1]])) }, TRUE)
  stopifnot(all(chk_block))
  cat("Guard passed (f): within-gene shuffle and whole-block swap keep gene sizes and rows together.\n")
  # (g) labels
  stopifnot(identical(raw_label17(c(0.5, -0.5, 0.01, 0.4), c(0.4, -0.6, -0.05, 0.3), c(0.6, -0.4, 0.05, 0.5), c(0.001, 0.001, 0.5, 0.5)), c("Associated_up", "Associated_down", "Equivalent", "Inconclusive")))
  Vt <- list(fp_ok = TRUE, power = c(F = TRUE, S = TRUE, BR = FALSE, HM = TRUE), e1 = c(F = TRUE, S = TRUE, BR = TRUE, HM = FALSE), e2 = c(F = TRUE, S = TRUE, BR = TRUE, HM = TRUE))
  stopifnot(identical(final_label17(c("Inconclusive", "Inconclusive", "Equivalent", "Associated_up"), c("F", "BR", "HM", "S"), Vt), c("Inconclusive", "Inconclusive_test_not_sensitive", "Equivalent_not_reported", "Associated_up")))
  Vf <- Vt; Vf$fp_ok <- FALSE; stopifnot(identical(final_label17("Associated_down", "F", Vf), "Associated_down_control_FAILED"))
  stopifnot(identical(replication17(c("Associated_up", "Associated_down", "Equivalent", "Inconclusive", "Associated_up_control_FAILED", "Associated_up"), c("F", "F", "BR", "HM", "F", "S")),
                      c("Replicated", "Opposite", "Not_replicated_equivalent", "Not_replicated_inconclusive", "Replicated_control_FAILED", "No_expectation")))
  cat("Guard passed (g): label rules, control suffixes and the replication reading.\n")
  # (h) seeds
  cat("Guard passed (h):", check_seeds17(), "seeds; no overlap with each other or with earlier bases; bases >= 100,000 apart.\n")
  # (i) bin table against a direct calculation
  bt <- bin_table17(d, 0L, B = 20L); bd <- bin_defs17(d); r <- which(bd$rsa_quartile == "Q2")
  stopifnot(abs(bt$share_pooled[bt$bin_type == "rsa_quartile" & bt$bin == "Q2" & bt$trait == "F"] - sum(d$k_F[r]) / sum(d$n_det[r])) < 1e-12, all(bt$lo95 <= bt$hi95, na.rm = TRUE))
  cat("Guard passed (i): bin shares equal a direct calculation.\n")
  # (j) one simulated repeat and the judge on a tiny made-up table
  par <- list(a = -0.5, s_g = 0.5, s_s = 0.5); X1 <- make_X17(d, primary_vars17, TRUE); X0 <- make_X17(d, primary_vars17, FALSE)
  tabs <- lapply(1:3, function(r) do.call(rbind, lapply(seq_len(nrow(SC17)), function(j) do.call(rbind, lapply(TR17, function(tr) one_sim17(tr, match(tr, TR17), d, X1, X0, par, SC17[j, ], r, 24700000L))))))
  tt <- do.call(rbind, tabs); jj <- judge17(tt)
  stopifnot(all(c("fp_null", "fp_conf", "power_or130", "e1_or130", "e2_null") %in% jj$measure), nrow(tt) == 3 * 5 * 4)
  vl <- verdict17(jj, 0.05, rep(0.05, 4), 0.05); pv <- parse_verdict17(vl); stopifnot(is.logical(pv$fp_ok), length(pv$power) == 4)
  cat("Guard passed (j): simulated repeats, judge and verdict lines on a made-up table.\n")
  invisible(TRUE)
}
