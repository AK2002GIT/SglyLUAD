# SglyLUAD_18_receptor_phospho.R  (SglyLUAD, script 18)
# SglyLUAD. Written 2026-10-29.
# One command runs everything:  source("scripts/SglyLUAD_18_receptor_phospho.R")
# Logs:   results\logs\18_section1_checks_controls.txt, 18_section2_results.txt
# Tables: results\tables\18_*.tsv ; gate and verdicts: data\processed\18_section1_ok.txt, 18_controls_verdict.txt, 18_results_verdict.txt
# Test hooks (test runs only; not used for the reported results): ROOT_TEST18, SKIP_MD5_18, TEST_N18.
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_18_receptor_phospho.R (2026-10-29). Fixed 2026-10-29: partial residual measure as primary,
# scope EGFR + receptor panel (no proteome-wide screen), directional hypothesis H85a kept as the primary test, everything else as drafted. Written before any
# glycoform-phosphosite association of the real data was computed or read; only file structure, missing-value counts and overlap counts were looked at.
# Added after the primary analysis; it changes no B or C label.
# 0. Structure check of the phosphosite file (script 18, read-only, Python on the laptop): md5 37f8b9a337c246c86f932250e91f0bc8; 61,618 rows x 211 samples (110 T, 101 N,
#    same keys as 02_sample_table); missing = empty cell; CRLF. Row ID = ENSG|ENSP|site|15-mer flank|number of sites|symbol (388 rows carry 2 sites). As in the protein file
#    (script 2, amendment 4) each row is a log2 ratio plus a fixed number (row medians 9.2 to 31.4); after centring each row on its median the per-sample medians are -0.030 to
#    +0.028, so rows are centred (amendment 4 analogue) and no per-sample step is needed. Site numbers are precursor numbers (UniProt style): EGFR Y1197 = mature Y1173
#    (flank STAENAEYLRVAPQS), Y1172 = Y1148, Y1092 = Y1068. Tumours with the site measured: Y1197 94, Y1172 44, Y1092 35; MET Y1234 18, ERBB3 Y1307 10, ERBB2 Y1248 5.
# 1. Question. Do N-glycoforms at receptor glycosites co-vary across tumours with the phosphorylation of the same receptor, beyond the receptor's protein amount?
#    N-glycans are outside the cell and the phosphosites inside, so a link runs through receptor activity, not closeness. Verified in PubMed (2026-10-29):
#    Liu et al. 2011 PNAS 108:11332 (PMID 21709263, doi 10.1073/pnas.1107385108): in lung cancer cells sialylation and alpha1,3-fucosylation of EGFR suppress its dimerisation
#    and phosphorylation, core fucose (FUT8) promotes them; Yen et al. 2015 PNAS 112:6955 (PMID 25971727, doi 10.1073/pnas.1507329112): sialylation lowers EGFR pY1068,
#    pY1086 and pY1173, most strongly Y1173; Wang et al. 2006 JBC 281:2572 (PMID 16316986, doi 10.1074/jbc.M510893200): EGF-induced EGFR phosphorylation is blocked in
#    Fut8-/- cells. These are cell experiments; co-variation across tumour tissues is a different and weaker test.
# 2. Data and measure (tumours, n = 110). Glycoform g = 02_glyco_unadjusted.rds; protein p = row of 02_protein_centred.rds with the same gene symbol; phosphosite ph = phosphosite
#    file, each row centred on its median over all 211 samples. Primary measure: partial Spearman correlation = Spearman correlation of the OLS residuals of g on p (over the
#    tumours with g and p) and of ph on p (over the tumours with ph and p), on the tumours where both residuals exist. A pair enters if n >= 30. 95% CI and p by Fisher z with
#    the Bonett-Wright variance (1 + r^2/2) / (n - 3 - k), k = number of covariates (1 in the primary model).
# 3. Part A (primary family). EGFR glycoforms x activating EGFR tyrosines pY1197 (Y1173), pY1172 (Y1148), pY1092 (Y1068) (single-site rows; residue and flank checked against
#    GENCODE v42), pairs with n >= 30 (about 17 by the overlap counts). BH within the family. Labels: Associated_up / Associated_down if BH < 0.05, else Not_clear. No Equivalent
#    label: the CI half-width is about 0.2 even at n = 81.
#    H85a (primary hypothesis): sialylated EGFR glycoforms (S >= 1) go down with pY1197. Statistic T = mean Fisher z of the partial Spearman correlations of the sialylated EGFR
#    glycoforms (n >= 30 with pY1197) with pY1197. Null: 10,000 permutations of the pY1197 residuals among the tumours that have one (one permutation shared by all glycoforms,
#    so their correlation is kept); p_down = (1 + #{T_perm <= T}) / 10,001, p_up = (1 + #{T_perm >= T}) / 10,001. Labels: Supported (T < 0 and p_down < 0.05), Opposite
#    (T > 0 and p_up < 0.05), otherwise Not_clear; Not_testable if fewer than 3 glycoforms. Fucose has no stated direction (core and antenna fucose cannot be told apart from
#    compositions).
#    Descriptive only (no labels): the family A pairs inside the EGFR-mutant tumours (38; residuals recomputed within the group) and in the normals (101; same rule), shown when
#    n >= 15, with sign agreement against the tumour estimate.
# 4. Part B (exploratory). Receptor panel EGFR, ERBB2, ERBB3, MET: every glycoform x every phosphosite row (single or double site) of the same receptor, n >= 30 in tumours; one BH
#    family over the panel; same labels. Table for a heatmap (glycoform x phosphosite) and one example scatter (figures made in script 22).
# 5. Controls (judged in section 1, before any real glycoform-phosphosite association is computed).
#    C1 positive control (real data): partial Spearman (EGFR protein as covariate) of pY1197 with pY1172 and of pY1197 with pY1092 (autophosphorylation sites; Yen 2015 measured
#       them together). PASSED if both rho > 0 with one-sided p < 0.025. If FAILED, every Part A label and H85a read Not_supported_control_FAILED (Part B is unaffected).
#    C2 planted power: for each family pair, on its real overlap tumours with the real glycoform residuals, the phosphosite residuals are permuted and rho = 0.4 is planted
#       (y = 0.4 x_std + sqrt(1 - 0.16) e_std) in that pair, while the other pairs of the family take one null permutation per repeat; recovery = BH < 0.05 with rho > 0;
#       200 repeats. A pair with recovery < 0.80 reads Not_clear_test_not_sensitive instead of Not_clear. Families A and B separately. Reported: smallest |rho| detectable with
#       80% power at two-sided 0.05 without multiplicity (Fisher z, Bonett-Wright).
#    C3 null: 200 repeats; each phosphosite residual row is permuted among its tumours (one permutation per row and repeat, shared by its pairs); share of repeats with >= 1 BH
#       call must be <= 0.07 (families A and B separately). If FAILED, Associated labels of that family carry the suffix _null_check_FAILED.
#    Reported, not judged: H85a power with a shared planted signal (pY1197* = sqrt(1 - 0.09) e_perm - 0.3 x standardised mean of the standardised sialylated EGFR glycoform
#       residuals at that tumour, 0 where none), 100 repeats x 500 permutations; the mean induced rho is printed.
# 6. Sensitivities (Parts A and B, tumours; sign agreement and rho difference reported; no relabelling): s1 covariates protein + stromal + immune ESTIMATE scores
#    (11_X_scores_per_sample_run1.tsv; k = 3); s2 covariates protein + RNA of the same gene (k = 2; addresses error in the protein measure); s3 glycoform measure =
#    02_glyco_adjusted.rds (glycoform minus protein, amendments 4 and 5) against the primary phosphosite residual (k = 1). For H85a the same T is shown for s1 to s3 (no permutation).
#    Caveat for the text: if the protein is measured with error, leftover true abundance can make same-protein pairs look positively linked; a negative link (H85a) cannot come from that.
# 7. Checks (section 1): md5 of all inputs; sample keys; 110 tumours, 101 normals, 38 EGFR-mutant; row IDs with 6 fields; row centring; each receptor phosphosite's residue and
#    15-mer flank against the GENCODE v42 translation of its ENSP (stop if one of the three pY sites fails); receptor glycosites carry N (with S/T/C at +2 reported; stop if < 90% N).
# 8. Reproducibility and seeds. Section 2 computes all results twice with the same seeds and requires identical content md5. Seeds: C2 family A 25100000 + r, C2 family B
#    25150000 + r, C3 family A 25200000 + r, H85a permutations 25300000, H85a power 25400000 + r, C3 family B 25500000 + r (r = repeat); overlap check in the code;
#    next free seed base 25600000.
# 9. Outputs: results\tables\18_A_EGFR_pairs_run1.tsv, 18_A_H85a_run1.tsv, 18_B_panel_pairs_run1.tsv, 18_controls_power_run1.tsv, 18_controls_summary_run1.tsv,
#    18_label_counts_run1.tsv.
# PRESPEC-END
# Note 2026-10-29 (the first run stopped in section 1 before any control or result): ERBB3 has no row in the protein file (02 site table n_with_protein_row = 0),
# so its glycoforms and phosphosites cannot be protein-adjusted; ERBB3 is left out of Part B. EGFR, ERBB2 and MET as pre-specified. No result was read.

ROOT18 <- if (exists("ROOT_TEST18")) ROOT_TEST18 else local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
PROC18 <- file.path(ROOT18, "data/processed"); TBL18 <- file.path(ROOT18, "results/tables"); LOG18 <- file.path(ROOT18, "results/logs")
RAW18 <- file.path(ROOT18, "data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149")
F_PH18 <- file.path(RAW18, "LUAD_P_phospho_site_abundance_log2_reference_intensity_normalized_GPNB_cleaned.tsv")
F_RNA18 <- file.path(RAW18, "LUAD_P_RNAseq_gene_RSEM_coding_UQ_1500_log2_GPNB_cleaned.tsv")
F_COMP18 <- file.path(TBL18, "11_X_scores_per_sample_run1.tsv")
F_FA18 <- file.path(ROOT18, "data/raw/gencode.v42.pc_translations.fa.gz")
OK1_18 <- file.path(PROC18, "18_section1_ok.txt"); FVER18 <- file.path(PROC18, "18_controls_verdict.txt"); FRES18 <- file.path(PROC18, "18_results_verdict.txt")
dir.create(LOG18, showWarnings = FALSE, recursive = TRUE); dir.create(TBL18, showWarnings = FALSE, recursive = TRUE)

MD5_18 <- c("02_sample_table.rds" = "771c1a5399c4b1aa2719ed434897947f", "02_glyco_info.rds" = "fec46ce9f0417ff380fbe9592e8501cb",
            "02_glyco_unadjusted.rds" = "30679483098f084655b6547e317d77b8", "02_glyco_adjusted.rds" = "c02cd5c6e91c64b4708c2cfc4e069e66",
            "02_protein_centred.rds" = "b1344c32cafd26abdde1131651b933a3")
MD5_18_OTHER <- c(phospho = "37f8b9a337c246c86f932250e91f0bc8", rna = "a7ed7c4a41de979ac43e5d56cb7e82a7", comp = "8de63f48312cf3802b970399808abc35",
                  fasta = "2b83b9c1751f60a7cc3ad499973a80af")
RECEPTORS18 <- c("EGFR", "ERBB2", "ERBB3", "MET")
PY18 <- c(Y1197 = "STAENAEYLRVAPQS", Y1172 = "ISLDNPDYQQDFFPK", Y1092 = "TFLPVPEYINQSVPK")
MIN_N18 <- 30L; MIN_DESC18 <- 15L; MIN_RES18 <- 10L
N_POW18 <- 200L; RHO_POW18 <- 0.4; N_NULL18 <- 200L; N_PERM18 <- 10000L; N_HPOW18 <- 100L; N_HPOW_PERM18 <- 500L; A_HPOW18 <- 0.3
if (exists("TEST_N18")) { N_POW18 <- 20L; N_NULL18 <- 20L; N_PERM18 <- 300L; N_HPOW18 <- 5L; N_HPOW_PERM18 <- 50L }
SEED18 <- c(c2A = 25100000, c2B = 25150000, c3A = 25200000, perm = 25300000, hpow = 25400000, c3B = 25500000)

# ----------------------------------------------------------------- helpers -----------------------------------------------------------------
fmt18 <- function(x) format(x, big.mark = ",", scientific = FALSE)
wr18 <- function(x, f) { utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); unname(tools::md5sum(f)) }
cmd5_18 <- function(x) { tf <- tempfile(); on.exit(unlink(tf)); utils::write.table(x, tf, sep = "\t", quote = FALSE, row.names = FALSE); unname(tools::md5sum(tf)) }

check_seeds18 <- function() {
  s <- list(c2A = SEED18[["c2A"]] + seq_len(N_POW18), c2B = SEED18[["c2B"]] + seq_len(N_POW18), c3A = SEED18[["c3A"]] + seq_len(N_NULL18),
            perm = SEED18[["perm"]], hpow = SEED18[["hpow"]] + seq_len(N_HPOW18), c3B = SEED18[["c3B"]] + seq_len(N_NULL18))
  u <- unlist(s); rg <- t(vapply(s, range, numeric(2)))
  ov <- FALSE
  for (i in seq_len(nrow(rg))) for (j in seq_len(nrow(rg))) if (i < j && rg[i, 1] <= rg[j, 2] && rg[j, 1] <= rg[i, 2]) ov <- TRUE
  if (anyDuplicated(u) || ov || any(u < 25100000) || any(u >= 25600000)) stop("Seed sets overlap or leave 25100000-25599999.")
  cat("Seed sets:", paste(sprintf("%s %d-%d", rownames(rg), rg[, 1], rg[, 2]), collapse = "; "),
      "\n  no overlap; all inside 25100000-25599999 (script 17 ended at 25050000 + its repeats); next free base 25600000\n")
}

res18 <- function(y, Z) {                       # OLS residuals of y on Z (+ intercept) over the samples where y and all of Z are finite
  Z <- as.matrix(Z); ok <- is.finite(y) & rowSums(!is.finite(Z)) == 0
  r <- rep(NA_real_, length(y))
  if (sum(ok) >= ncol(Z) + 1L + MIN_RES18) r[ok] <- stats::lm.fit(cbind(1, Z[ok, , drop = FALSE]), y[ok])$residuals
  r
}
cor18 <- function(x, y, k) {                    # Spearman of two residual vectors; Fisher z with the Bonett-Wright variance, k covariates
  ok <- is.finite(x) & is.finite(y); n <- sum(ok)
  if (n < 5L + k) return(c(n = n, rho = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  r <- suppressWarnings(stats::cor(x[ok], y[ok], method = "spearman"))
  if (!is.finite(r)) return(c(n = n, rho = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  rc <- max(min(r, 0.999999), -0.999999); se <- sqrt((1 + rc^2 / 2) / (n - 3 - k)); z <- atanh(rc)
  c(n = n, rho = r, lo = tanh(z - stats::qnorm(0.975) * se), hi = tanh(z + stats::qnorm(0.975) * se), p = 2 * stats::pnorm(-abs(z) / se))
}
rho80_18 <- function(n, k = 1) {                # smallest |rho| with 80% power, two-sided 0.05, no multiplicity
  if (!is.finite(n) || n - 3 - k < 2) return(NA_real_)
  f <- function(r) atanh(r) / sqrt((1 + r^2 / 2) / (n - 3 - k)) - (stats::qnorm(0.975) + stats::qnorm(0.80))
  stats::uniroot(f, c(1e-6, 0.999))$root
}
plant18 <- function(x, e, rho) { zs <- function(v) (v - mean(v)) / stats::sd(v); rho * zs(x) + sqrt(1 - rho^2) * zs(e) }

load18 <- function() {
  paths <- c(file.path(PROC18, names(MD5_18)), F_PH18, F_RNA18, F_COMP18, F_FA18); expd <- c(unname(MD5_18), unname(MD5_18_OTHER))
  obs <- unname(tools::md5sum(paths))
  print(data.frame(file = basename(paths), observed = obs, expected = expd, match = obs == expd), row.names = FALSE)
  if (!all(obs == expd, na.rm = FALSE) || anyNA(obs)) { if (exists("SKIP_MD5_18")) cat("[test] md5 differences ignored (SKIP_MD5_18)\n") else stop("An input md5 differs. Stopping before any analysis.") }
  st <- readRDS(file.path(PROC18, "02_sample_table.rds")); stopifnot(all(c("key", "type", "egfr") %in% names(st)))
  tum <- st$type == "T"; nor <- st$type == "N"; mut <- tum & st$egfr %in% 1L
  cat("Samples: tumours", sum(tum), "; normals", sum(nor), "; EGFR-mutant tumours", sum(mut), "\n")
  stopifnot(sum(tum) == 110L, sum(nor) == 101L, sum(mut) == 38L)
  info <- readRDS(file.path(PROC18, "02_glyco_info.rds")); U <- readRDS(file.path(PROC18, "02_glyco_unadjusted.rds"))
  stopifnot(identical(rownames(U), info$id), identical(colnames(U), st$key), all(c("id", "gene", "site", "glycan", "fuc", "sia") %in% names(info)))
  gi <- which(info$gene %in% RECEPTORS18)
  Ur <- U[gi, , drop = FALSE]; ginfo <- info[gi, c("id", "gene", "site", "glycan", "fuc", "sia")]; rownames(ginfo) <- NULL; rm(U); invisible(gc())
  Aadj <- readRDS(file.path(PROC18, "02_glyco_adjusted.rds")); stopifnot(identical(colnames(Aadj), st$key))
  cat("Receptor glycoforms:", nrow(ginfo), "(", paste(names(table(ginfo$gene)), table(ginfo$gene), collapse = ", "), "); with a row in 02_glyco_adjusted:",
      sum(ginfo$id %in% rownames(Aadj)), "\n")
  Ar <- Aadj[match(ginfo$id, rownames(Aadj)), , drop = FALSE]; rownames(Ar) <- ginfo$id; rm(Aadj)
  pmc <- readRDS(file.path(PROC18, "02_protein_centred.rds")); stopifnot(identical(colnames(pmc), st$key))
  recs <- intersect(RECEPTORS18, rownames(pmc)); if (!("EGFR" %in% recs)) stop("No protein row for EGFR")
  if (length(setdiff(RECEPTORS18, recs))) cat("No protein row (cannot be protein-adjusted; left out of Part B, note of 2026-10-29):", paste(setdiff(RECEPTORS18, recs), collapse = ", "), "\n")
  P <- pmc[recs, , drop = FALSE]; rm(pmc)
  keepg <- ginfo$gene %in% recs; Ur <- Ur[keepg, , drop = FALSE]; Ar <- Ar[keepg, , drop = FALSE]; ginfo <- ginfo[keepg, ]; rownames(ginfo) <- NULL
  cat("Receptor protein rows measured in tumours:", paste(recs, rowSums(is.finite(P[, tum, drop = FALSE])), collapse = ", "), "; glycoforms kept", nrow(ginfo), "\n")
  # phosphosites (missing = empty cell; any of LF, CRLF is accepted by read.delim)
  hdr <- sub("\r$", "", strsplit(readLines(F_PH18, n = 1L), "\t", fixed = TRUE)[[1]])
  stopifnot(hdr[1] == "Phosphosite", !anyDuplicated(hdr), setequal(hdr[-1], st$key))
  ph <- utils::read.delim(F_PH18, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "None", "NA"),
                          colClasses = c("character", rep("numeric", length(hdr) - 1L)))
  PH <- as.matrix(ph[, st$key]); rownames(PH) <- ph[[1]]; rm(ph); stopifnot(!anyDuplicated(rownames(PH)))
  if (!exists("ROOT_TEST18")) stopifnot(nrow(PH) == 61618L)
  pp <- strsplit(rownames(PH), "|", fixed = TRUE); stopifnot(all(lengths(pp) == 6L))
  pinfo <- data.frame(id = rownames(PH), ensp = vapply(pp, `[`, "", 2L), site = vapply(pp, `[`, "", 3L), flank = vapply(pp, `[`, "", 4L),
                      nsite = vapply(pp, `[`, "", 5L), gene = vapply(pp, `[`, "", 6L), stringsAsFactors = FALSE)
  cat("Phosphosite rows:", fmt18(nrow(PH)), "; samples", ncol(PH), "; rows with 2 sites", sum(pinfo$nsite == "2"), "; rows with no value", sum(rowSums(is.finite(PH)) == 0), "\n")
  med <- apply(PH, 1, stats::median, na.rm = TRUE)
  cat(sprintf("Row medians before centring: %.2f to %.2f\n", min(med, na.rm = TRUE), max(med, na.rm = TRUE)))
  PHc <- sweep(PH, 1, med); sm <- apply(PHc, 2, stats::median, na.rm = TRUE)
  cat(sprintf("Per-sample medians after row centring: %.3f to %.3f (structure check script 18: -0.030 to +0.028)\n", min(sm), max(sm)))
  if (!exists("ROOT_TEST18")) stopifnot(all(abs(sm) < 0.1))
  keep <- pinfo$gene %in% recs; PHr <- PHc[keep, , drop = FALSE]; pinfo <- pinfo[keep, ]; rownames(pinfo) <- NULL; rm(PH, PHc); invisible(gc())
  cat("Receptor phosphosite rows:", paste(names(table(pinfo$gene)), table(pinfo$gene), collapse = ", "), "\n")
  # RNA
  rh <- sub("\r$", "", strsplit(readLines(F_RNA18, n = 1L), "\t", fixed = TRUE)[[1]])
  rna <- utils::read.delim(F_RNA18, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "None", "NA"),
                           colClasses = c("character", rep("numeric", length(rh) - 1L)))
  stopifnot(names(rna)[1] == "Gene"); rr <- rna[rna$Gene %in% RECEPTORS18, , drop = FALSE]; rm(rna); stopifnot(!anyDuplicated(rr$Gene))
  RNA <- matrix(NA_real_, length(RECEPTORS18), nrow(st), dimnames = list(RECEPTORS18, st$key))
  cm <- intersect(st$key, names(rr)); RNA[rr$Gene, cm] <- as.matrix(rr[, cm, drop = FALSE])
  cat("RNA: samples matched", length(cm), "of", nrow(st), "; receptor rows", paste(rr$Gene, collapse = ", "), "\n")
  # composition scores (script 11)
  comp <- utils::read.delim(F_COMP18, stringsAsFactors = FALSE); stopifnot(all(c("key", "stromal", "immune") %in% names(comp)), !anyDuplicated(comp$key))
  CO <- cbind(stromal = comp$stromal[match(st$key, comp$key)], immune = comp$immune[match(st$key, comp$key)])
  cat("Composition scores present for tumours:", sum(tum & stats::complete.cases(CO)), "of", sum(tum), "\n")
  list(st = st, tum = tum, nor = nor, mut = mut, U = Ur, A = Ar, ginfo = ginfo, P = P, PH = PHr, pinfo = pinfo, RNA = RNA, CO = CO)
}

seq_check18 <- function(D) {
  L <- readLines(gzfile(F_FA18)); h <- grep("^>", L); id <- sub("^>([^|]+)\\|.*$", "\\1", L[h]); idu <- sub("\\..*$", "", id)
  need <- unique(c(sub("\\..*$", "", D$pinfo$ensp), sub("_.*$", "", D$ginfo$id)))
  en <- c(h[-1] - 1L, length(L)); idx <- which(idu %in% need)
  S <- vapply(idx, function(i) paste(L[(h[i] + 1L):en[i]], collapse = ""), ""); names(S) <- idu[idx]; vers <- setNames(id[idx], idu[idx]); rm(L)
  S <- S[!duplicated(names(S))]
  pc <- D$pinfo; pc$ensp_u <- sub("\\..*$", "", pc$ensp); pc$version_same <- vers[pc$ensp_u] == pc$ensp; pc$ok <- NA
  for (j in seq_len(nrow(pc))) {
    s <- S[pc$ensp_u[j]]; if (is.na(s) || pc$nsite[j] != "1") next
    pos <- suppressWarnings(as.integer(sub("^[STY]", "", pc$site[j]))); if (is.na(pos) || pos > nchar(s)) { pc$ok[j] <- FALSE; next }
    fl <- if (pos >= 8L && pos + 7L <= nchar(s)) substr(s, pos - 7L, pos + 7L) else NA_character_
    pc$ok[j] <- substr(s, pos, pos) == substr(pc$site[j], 1L, 1L) && (is.na(fl) || fl == pc$flank[j])
  }
  cat("Phosphosite residue and flank against GENCODE v42 (single-site receptor rows): checked", sum(!is.na(pc$ok)), "; match", sum(pc$ok %in% TRUE),
      "; ENSP version identical", sum(pc$version_same %in% TRUE), "of", nrow(pc), "\n")
  if (any(pc$ok %in% FALSE)) { cat("Rows that do not match:\n"); print(pc[pc$ok %in% FALSE, c("gene", "site", "ensp", "flank")], row.names = FALSE) }
  for (s in names(PY18)) { w <- which(pc$gene == "EGFR" & pc$site == s & pc$nsite == "1"); if (length(w) != 1L || !isTRUE(pc$ok[w])) stop("EGFR ", s, " fails the GENCODE check.") }
  gs <- unique(data.frame(ensp = sub("_.*$", "", D$ginfo$id), gene = D$ginfo$gene, site = D$ginfo$site, stringsAsFactors = FALSE))
  gs$N <- NA; gs$sequon <- NA
  for (i in seq_len(nrow(gs))) {
    s <- S[gs$ensp[i]]; if (is.na(s)) next
    gs$N[i] <- substr(s, gs$site[i], gs$site[i]) == "N"; gs$sequon[i] <- gs$N[i] && substr(s, gs$site[i] + 2L, gs$site[i] + 2L) %in% c("S", "T", "C")
  }
  cat("Receptor glycosites:", nrow(gs), "; with a GENCODE sequence", sum(!is.na(gs$N)), "; N at the site", sum(gs$N %in% TRUE), "; N-x-S/T/C", sum(gs$sequon %in% TRUE), "\n")
  if (mean(gs$N, na.rm = TRUE) < 0.9) stop("Fewer than 90% of receptor glycosites carry N in GENCODE v42.")
  invisible(TRUE)
}

py_rows18 <- function(D) vapply(names(PY18), function(s) {
  w <- which(D$pinfo$gene == "EGFR" & D$pinfo$site == s & D$pinfo$nsite == "1")
  if (length(w) != 1L) stop("EGFR ", s, ": ", length(w), " single-site rows (expected 1)")
  if (D$pinfo$flank[w] != PY18[[s]]) stop("Flank of EGFR ", s, " differs from the pre-specified one")
  w }, 1L)

resmat18 <- function(X, genes, cols, D, cov) {
  out <- matrix(NA_real_, nrow(X), sum(cols), dimnames = list(rownames(X), D$st$key[cols]))
  for (i in seq_len(nrow(X))) {
    g <- genes[i]; Z <- cbind(D$P[g, cols])
    if (cov == "s1") Z <- cbind(Z, D$CO[cols, , drop = FALSE])
    if (cov == "s2") Z <- cbind(Z, D$RNA[g, cols])
    out[i, ] <- res18(X[i, cols], Z)
  }
  out
}
res_all18 <- function(D, cols, cov) list(G = resmat18(D$U, D$ginfo$gene, cols, D, cov), R = resmat18(D$PH, D$pinfo$gene, cols, D, cov),
                                          k = c(prim = 1, s1 = 3, s2 = 2)[[cov]])

family18 <- function(D, RS, which) {
  P <- if (which == "A") expand.grid(gi = which(D$ginfo$gene == "EGFR"), pj = unname(D$py), KEEP.OUT.ATTRS = FALSE) else
    do.call(rbind, lapply(RECEPTORS18, function(g) { a <- which(D$ginfo$gene == g); b <- which(D$pinfo$gene == g)
      if (!length(a) || !length(b)) return(NULL); expand.grid(gi = a, pj = b, KEEP.OUT.ATTRS = FALSE) }))
  P$n <- vapply(seq_len(nrow(P)), function(q) sum(is.finite(RS$G[P$gi[q], ]) & is.finite(RS$R[P$pj[q], ])), 1L)
  P <- P[P$n >= MIN_N18, , drop = FALSE]; P <- P[order(P$pj, P$gi), , drop = FALSE]; rownames(P) <- NULL
  P$glyco_id <- D$ginfo$id[P$gi]; P$phospho_id <- D$pinfo$id[P$pj]; P$key <- paste(P$glyco_id, P$phospho_id, sep = "~")
  P
}
cors18 <- function(P, G, R, k) {
  if (!nrow(P)) return(data.frame(n = numeric(), rho = numeric(), lo = numeric(), hi = numeric(), p = numeric()))
  M <- t(vapply(seq_len(nrow(P)), function(q) as.numeric(cor18(G[P$gi[q], ], R[P$pj[q], ], k)), numeric(5)))
  colnames(M) <- c("n", "rho", "lo", "hi", "p"); as.data.frame(M)
}
pow18 <- function(P, G, R, k, base) {
  np <- nrow(P); if (!np) return(numeric())
  V <- lapply(seq_len(np), function(q) { ok <- is.finite(G[P$gi[q], ]) & is.finite(R[P$pj[q], ]); list(x = G[P$gi[q], ok], e = R[P$pj[q], ok]) })
  hit <- matrix(FALSE, N_POW18, np)
  for (r in seq_len(N_POW18)) {
    set.seed(base + r)
    E <- lapply(V, function(v) v$e[sample.int(length(v$e))])
    p0 <- vapply(seq_len(np), function(s) cor18(V[[s]]$x, E[[s]], k)[["p"]], 0)
    for (q in seq_len(np)) {
      cc <- cor18(V[[q]]$x, plant18(V[[q]]$x, E[[q]], RHO_POW18), k)
      p <- p0; p[q] <- cc[["p"]]; bh <- stats::p.adjust(p, "BH"); hit[r, q] <- isTRUE(bh[q] < 0.05 && cc[["rho"]] > 0)
    }
  }
  colMeans(hit)
}
null18 <- function(P, G, R, k, base) {
  if (!nrow(P)) return(NA_real_)
  rows <- sort(unique(P$pj)); hits <- logical(N_NULL18)
  for (r in seq_len(N_NULL18)) {
    set.seed(base + r); Rp <- R
    for (j in rows) { nm <- which(is.finite(R[j, ])); Rp[j, nm] <- R[j, nm][sample.int(length(nm))] }
    hits[r] <- any(stats::p.adjust(cors18(P, G, Rp, k)$p, "BH") < 0.05, na.rm = TRUE)
  }
  mean(hits)
}
h85_set18 <- function(D, PA) PA[PA$pj == D$py[["Y1197"]] & D$ginfo$sia[PA$gi] %in% seq_len(99), , drop = FALSE]
h85_T18 <- function(S, G, rv, k) {
  r <- vapply(seq_len(nrow(S)), function(q) cor18(G[S$gi[q], ], rv, k)[["rho"]], 0)
  mean(atanh(pmax(pmin(r, 0.999999), -0.999999)), na.rm = TRUE)
}
h85_18 <- function(D, PA, RS, nperm, seed) {
  S <- h85_set18(D, PA)
  if (nrow(S) < 3L) return(data.frame(n_glycoforms = nrow(S), glycoforms = paste(D$ginfo$id[S$gi], collapse = ";"), T = NA_real_, mean_rho = NA_real_,
                                      p_down = NA_real_, p_up = NA_real_, label = "Not_testable"))
  rv <- RS$R[D$py[["Y1197"]], ]; T0 <- h85_T18(S, RS$G, rv, RS$k); nm <- which(is.finite(rv))
  set.seed(seed); Tp <- numeric(nperm)
  for (b in seq_len(nperm)) { v <- rv; v[nm] <- rv[nm][sample.int(length(nm))]; Tp[b] <- h85_T18(S, RS$G, v, RS$k) }
  pd <- (1 + sum(Tp <= T0)) / (nperm + 1); pu <- (1 + sum(Tp >= T0)) / (nperm + 1)
  data.frame(n_glycoforms = nrow(S), glycoforms = paste(D$ginfo$id[S$gi], collapse = ";"), T = T0, mean_rho = tanh(T0), p_down = pd, p_up = pu,
             label = if (T0 < 0 && pd < 0.05) "Supported" else if (T0 > 0 && pu < 0.05) "Opposite" else "Not_clear", stringsAsFactors = FALSE)
}
h85pow18 <- function(D, PA, RS) {
  S <- h85_set18(D, PA); if (nrow(S) < 3L) return(c(detect = NA_real_, mean_rho = NA_real_))
  rv <- RS$R[D$py[["Y1197"]], ]; nm <- which(is.finite(rv))
  Zg <- t(apply(RS$G[S$gi, , drop = FALSE], 1, function(v) (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)))
  sb <- colMeans(Zg, na.rm = TRUE)[nm]; sb[!is.finite(sb)] <- NA
  sb <- (sb - mean(sb, na.rm = TRUE)) / stats::sd(sb, na.rm = TRUE); sb[!is.finite(sb)] <- 0
  det <- logical(N_HPOW18); mr <- numeric(N_HPOW18)
  for (r in seq_len(N_HPOW18)) {
    set.seed(SEED18[["hpow"]] + r)
    e <- rv[nm][sample.int(length(nm))]; e <- (e - mean(e)) / stats::sd(e)
    y <- rv; y[nm] <- sqrt(1 - A_HPOW18^2) * e - A_HPOW18 * sb
    T0 <- h85_T18(S, RS$G, y, RS$k); mr[r] <- tanh(T0)
    Tp <- vapply(seq_len(N_HPOW_PERM18), function(b) { v <- y; v[nm] <- y[nm][sample.int(length(nm))]; h85_T18(S, RS$G, v, RS$k) }, 0)
    det[r] <- (1 + sum(Tp <= T0)) / (N_HPOW_PERM18 + 1) < 0.05
  }
  c(detect = mean(det), mean_rho = mean(mr))
}
lab18 <- function(rho, bh, sens, null_ok) {
  l <- ifelse(is.na(bh) | is.na(rho), "No_test", ifelse(bh < 0.05, ifelse(rho > 0, "Associated_up", "Associated_down"),
              ifelse(sens %in% TRUE, "Not_clear", "Not_clear_test_not_sensitive")))
  if (!null_ok) l <- ifelse(grepl("^Associated", l), paste0(l, "_null_check_FAILED"), l)
  l
}
pair_info18 <- function(D, P) data.frame(key = P$key, glyco_id = P$glyco_id, gene = D$ginfo$gene[P$gi], glyco_site = D$ginfo$site[P$gi], glycan = D$ginfo$glycan[P$gi],
                                         fuc = D$ginfo$fuc[P$gi], sia = D$ginfo$sia[P$gi], phospho_site = D$pinfo$site[P$pj], phospho_nsite = D$pinfo$nsite[P$pj],
                                         phospho_id = P$phospho_id, stringsAsFactors = FALSE)

results18 <- function(D, RS, PA, PB, PT, C1, nullA, nullB) {
  out <- list()
  for (fam in c("A", "B")) {
    P <- if (fam == "A") PA else PB
    X <- cbind(pair_info18(D, P), cors18(P, RS$G, RS$R, RS$k)); X$bh <- stats::p.adjust(X$p, "BH")
    pt <- PT[PT$family == fam, ]; X$recovery <- pt$recovery[match(X$key, pt$key)]; X$rho80 <- pt$rho80[match(X$key, pt$key)]
    X$label <- lab18(X$rho, X$bh, X$recovery >= 0.80, if (fam == "A") nullA else nullB)
    if (fam == "A" && !C1) X$label <- "Not_supported_control_FAILED"
    for (cv in c("s1", "s2")) { R2 <- res_all18(D, D$tum, cv); cc <- cors18(P, R2$G, R2$R, R2$k); X[[paste0("rho_", cv)]] <- cc$rho; X[[paste0("n_", cv)]] <- cc$n }
    cc <- cors18(P, D$A[, D$tum, drop = FALSE], RS$R, 1); X$rho_s3 <- cc$rho; X$n_s3 <- cc$n
    if (fam == "A") {
      for (grp in c("mut", "nor")) {
        R2 <- res_all18(D, D[[grp]], "prim"); cc <- cors18(P, R2$G, R2$R, 1)
        cc$rho[cc$n < MIN_DESC18] <- NA_real_
        X[[paste0("rho_", grp)]] <- cc$rho; X[[paste0("n_", grp)]] <- cc$n
      }
    }
    out[[fam]] <- X
  }
  H <- h85_18(D, PA, RS, N_PERM18, SEED18[["perm"]]); if (!C1) H$label <- "Not_supported_control_FAILED"
  S <- h85_set18(D, PA)
  for (cv in c("s1", "s2")) { R2 <- res_all18(D, D$tum, cv); H[[paste0("mean_rho_", cv)]] <- if (nrow(S) >= 3L) tanh(h85_T18(S, R2$G, R2$R[D$py[["Y1197"]], ], R2$k)) else NA_real_ }
  H$mean_rho_s3 <- if (nrow(S) >= 3L) tanh(h85_T18(S, D$A[, D$tum, drop = FALSE], RS$R[D$py[["Y1197"]], ], 1)) else NA_real_
  out$H <- H
  out$counts <- rbind(data.frame(family = "A", as.data.frame(table(label = out$A$label), stringsAsFactors = FALSE)),
                      data.frame(family = "B", as.data.frame(table(label = out$B$label), stringsAsFactors = FALSE)))
  out
}

# ======================= SECTION 1: checks and controls (no glycoform-phosphosite association of the real data is computed) =======================
if (file.exists(OK1_18)) invisible(file.remove(OK1_18))
s1_ok18 <- FALSE
sink(file.path(LOG18, "18_section1_checks_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1, width = 220); t0 <- Sys.time()
  cat("Script 18, section 1 (checks and controls). Started", format(t0), "\n", R.version.string, "\n\n")
  check_seeds18()
  cat("\n--- inputs ---\n"); D <- load18()
  cat("\n--- sequence checks ---\n"); seq_check18(D); D$py <- py_rows18(D)
  RS <- res_all18(D, D$tum, "prim")
  PA <- family18(D, RS, "A"); PB <- family18(D, RS, "B")
  cat("\n--- families (tumours, n >= ", MIN_N18, "; counts only) ---\n", sep = "")
  cat("Family A pairs:", nrow(PA), "; by phosphosite:", paste(names(PY18), vapply(D$py, function(j) sum(PA$pj == j), 1L), collapse = ", "),
      "; n range", paste(range(PA$n), collapse = " to "), "\n")
  cat("H85a set (sialylated EGFR glycoforms with pY1197):", nrow(h85_set18(D, PA)), "\n")
  cat("Family B pairs:", nrow(PB), "; by receptor:", paste(RECEPTORS18, vapply(RECEPTORS18, function(g) sum(D$ginfo$gene[PB$gi] == g), 1L), collapse = ", "), "\n")
  print(data.frame(glycoform = PA$glyco_id, phosphosite = D$pinfo$site[PA$pj], n = PA$n), row.names = FALSE)

  cat("\n--- C1 positive control: pY1197 with pY1172 and pY1092 (EGFR protein as covariate) ---\n")
  c1 <- rbind(Y1172 = cor18(RS$R[D$py[["Y1197"]], ], RS$R[D$py[["Y1172"]], ], 1), Y1092 = cor18(RS$R[D$py[["Y1197"]], ], RS$R[D$py[["Y1092"]], ], 1))
  p1 <- ifelse(c1[, "rho"] > 0, c1[, "p"] / 2, 1 - c1[, "p"] / 2)
  C1 <- all(is.finite(c1[, "rho"])) && all(c1[, "rho"] > 0 & p1 < 0.025)
  print(data.frame(with = rownames(c1), n = c1[, "n"], rho = round(c1[, "rho"], 3), lo = round(c1[, "lo"], 3), hi = round(c1[, "hi"], 3), p_one_sided = signif(p1, 3)), row.names = FALSE)
  cat("C1:", if (C1) "PASSED" else "FAILED", "\n")

  cat("\n--- C2 planted power (rho = ", RHO_POW18, ", ", N_POW18, " repeats) ---\n", sep = "")
  powA <- pow18(PA, RS$G, RS$R, RS$k, SEED18[["c2A"]]); powB <- pow18(PB, RS$G, RS$R, RS$k, SEED18[["c2B"]])
  PT <- rbind(data.frame(family = rep("A", nrow(PA)), key = PA$key, n = PA$n, recovery = powA, stringsAsFactors = FALSE),
              data.frame(family = rep("B", nrow(PB)), key = PB$key, n = PB$n, recovery = powB, stringsAsFactors = FALSE))
  PT$rho80 <- vapply(PT$n, rho80_18, 0)
  for (fam in c("A", "B")) { x <- PT[PT$family == fam, ]
    cat("Family", fam, ": pairs", nrow(x), "; mean recovery", round(mean(x$recovery), 3), "; pairs with recovery >= 0.80", sum(x$recovery >= 0.8),
        "; smallest detectable |rho| (80%, no multiplicity)", paste(round(range(x$rho80), 2), collapse = " to "), "\n") }
  print(data.frame(glycoform = sub("^[^_]+_", "", PA$glyco_id), phosphosite = D$pinfo$site[PA$pj], n = PA$n, recovery = powA, rho80 = round(PT$rho80[PT$family == "A"], 2)), row.names = FALSE)

  cat("\n--- C3 null (", N_NULL18, " repeats; share of repeats with >= 1 BH call; rule <= 0.07) ---\n", sep = "")
  fpA <- null18(PA, RS$G, RS$R, RS$k, SEED18[["c3A"]]); fpB <- null18(PB, RS$G, RS$R, RS$k, SEED18[["c3B"]])
  nA <- is.finite(fpA) && fpA <= 0.07; nB <- is.finite(fpB) && fpB <= 0.07
  cat("Family A:", fpA, if (nA) "PASSED" else "FAILED", "; family B:", fpB, if (nB) "PASSED" else "FAILED", "\n")

  cat("\n--- H85a power (reported, not judged; shared planted signal a = ", A_HPOW18, ") ---\n", sep = "")
  hp <- h85pow18(D, PA, RS)
  cat("Detection (p_down < 0.05):", hp[["detect"]], "; mean induced rho", round(hp[["mean_rho"]], 3), "\n")

  CS <- data.frame(measure = c("C1_rho_Y1172", "C1_rho_Y1092", "C1_p1_Y1172", "C1_p1_Y1092", "C2_A_mean_recovery", "C2_A_pairs_ge_080", "C2_B_mean_recovery",
                               "C2_B_pairs_ge_080", "C3_A_fp", "C3_B_fp", "H85a_power_detect", "H85a_power_mean_rho", "pairs_A", "pairs_B"),
                   value = c(c1["Y1172", "rho"], c1["Y1092", "rho"], p1[["Y1172"]], p1[["Y1092"]], mean(powA), sum(powA >= 0.8), mean(powB), sum(powB >= 0.8),
                             fpA, fpB, hp[["detect"]], hp[["mean_rho"]], nrow(PA), nrow(PB)),
                   status = c(rep(if (C1) "PASSED" else "FAILED", 4), "reported", "reported", "reported", "reported",
                              if (nA) "PASSED" else "FAILED", if (nB) "PASSED" else "FAILED", "reported", "reported", "count", "count"), stringsAsFactors = FALSE)
  cat("\nmd5 18_controls_power_run1.tsv:", wr18(PT, file.path(TBL18, "18_controls_power_run1.tsv")), "\n")
  cat("md5 18_controls_summary_run1.tsv:", wr18(CS, file.path(TBL18, "18_controls_summary_run1.tsv")), "\n")
  writeLines(c(paste0("C1_status\t", if (C1) "PASSED" else "FAILED"), paste0("C3_A_status\t", if (nA) "PASSED" else "FAILED"),
               paste0("C3_B_status\t", if (nB) "PASSED" else "FAILED"), paste0("C2_A_mean_recovery\t", mean(powA)), paste0("C2_B_mean_recovery\t", mean(powB))), FVER18)
  writeLines(paste("section 1 finished", format(Sys.time())), OK1_18)
  s1_ok18 <- TRUE
  cat(sprintf("\nSection 1 finished in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}, error = function(e) cat("\nERROR in section 1:", conditionMessage(e), "\n"), finally = sink())
if (!s1_ok18) stop("Section 1 did not finish; section 2 not started. See results/logs/18_section1_checks_controls.txt")

# ======================= SECTION 2: real results (computed twice, identical content required) =======================
s2_ok18 <- FALSE
sink(file.path(LOG18, "18_section2_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1, width = 220); t0 <- Sys.time()
  cat("Script 18, section 2 (results). Started", format(t0), "\n")
  stopifnot(file.exists(OK1_18), file.exists(FVER18))
  V <- utils::read.delim(FVER18, header = FALSE, stringsAsFactors = FALSE, col.names = c("k", "v")); v <- stats::setNames(V$v, V$k)
  C1 <- v[["C1_status"]] == "PASSED"; nA <- v[["C3_A_status"]] == "PASSED"; nB <- v[["C3_B_status"]] == "PASSED"
  cat("Verdicts read: C1", v[["C1_status"]], "; C3 A", v[["C3_A_status"]], "; C3 B", v[["C3_B_status"]], "\n")
  PT <- utils::read.delim(file.path(TBL18, "18_controls_power_run1.tsv"), stringsAsFactors = FALSE)
  R1 <- results18(D, RS, PA, PB, PT, C1, nA, nB); R2 <- results18(D, RS, PA, PB, PT, C1, nA, nB)
  m1 <- vapply(R1, cmd5_18, ""); m2 <- vapply(R2, cmd5_18, "")
  cat("Two passes, content md5 identical:", identical(m1, m2), "\n"); stopifnot(identical(m1, m2))
  f <- c(A = "18_A_EGFR_pairs_run1.tsv", B = "18_B_panel_pairs_run1.tsv", H = "18_A_H85a_run1.tsv", counts = "18_label_counts_run1.tsv")
  for (nm in names(f)) cat("md5", f[[nm]], ":", wr18(R1[[nm]], file.path(TBL18, f[[nm]])), "\n")

  sh <- function(X, cols) { Y <- X[, cols]; for (c in intersect(c("rho", "lo", "hi", "rho_s1", "rho_s2", "rho_s3", "rho_mut", "rho_nor"), names(Y))) Y[[c]] <- round(Y[[c]], 3)
    for (c in intersect(c("p", "bh"), names(Y))) Y[[c]] <- signif(Y[[c]], 2); Y }
  A <- R1$A; A$glycoform <- paste0("N", A$glyco_site, "_", A$glycan)
  cat("\n--- Part A: EGFR glycoforms x activating tyrosines (tumours, protein as covariate) ---\n")
  print(sh(A, c("glycoform", "phospho_site", "n", "rho", "lo", "hi", "p", "bh", "label")), row.names = FALSE)
  cat("\n--- H85a ---\n"); print(R1$H[, setdiff(names(R1$H), "glycoforms")], row.names = FALSE); cat("Glycoforms:", R1$H$glycoforms, "\n")
  cat("\n--- Part A sensitivities and descriptive groups ---\n")
  print(sh(A, c("glycoform", "phospho_site", "rho", "rho_s1", "rho_s2", "rho_s3", "rho_mut", "n_mut", "rho_nor", "n_nor")), row.names = FALSE)
  agree <- function(X, c) { ok <- is.finite(X$rho) & is.finite(X[[c]]); sprintf("%s: same sign %d of %d, median |diff| %.3f", c, sum(sign(X$rho[ok]) == sign(X[[c]][ok])), sum(ok),
                                                                                  if (any(ok)) stats::median(abs(X$rho[ok] - X[[c]][ok])) else NA_real_) }
  for (c in c("rho_s1", "rho_s2", "rho_s3", "rho_mut", "rho_nor")) cat("A", agree(A, c), "\n")
  cat("\n--- Part B: receptor panel (exploratory) ---\n"); print(R1$counts, row.names = FALSE)
  B <- R1$B; B$glycoform <- paste0(B$gene, "_N", B$glyco_site, "_", B$glycan)
  cat("By receptor: pairs, BH < 0.05\n"); print(table(B$gene, B$bh < 0.05))
  hitB <- B[grepl("^Associated", B$label), ]
  if (nrow(hitB)) print(sh(hitB, c("glycoform", "phospho_site", "n", "rho", "lo", "hi", "bh", "label", "rho_s1", "rho_s2", "rho_s3")), row.names = FALSE) else cat("No Associated pair in family B\n")
  for (c in c("rho_s1", "rho_s2", "rho_s3")) cat("B", agree(B, c), "\n")
  writeLines(c(paste0("H85a\t", R1$H$label), paste0("A_labels\t", paste(names(table(A$label)), table(A$label), collapse = "; ")),
               paste0("B_labels\t", paste(names(table(B$label)), table(B$label), collapse = "; "))), FRES18)
  s2_ok18 <- TRUE
  cat(sprintf("\nSection 2 finished in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}, error = function(e) cat("\nERROR in section 2:", conditionMessage(e), "\n"), finally = sink())
if (!s2_ok18) stop("Section 2 did not finish. See results/logs/18_section2_results.txt") else cat("Script 18 finished. Logs in results/logs/18_*.txt\n")
