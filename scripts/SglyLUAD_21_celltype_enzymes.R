# SglyLUAD_21_celltype_enzymes.R  (SglyLUAD, script 21: which cells make the glycosylation enzymes)
# SglyLUAD. Written 2026-10-29. Functions are in SglyLUAD_21_helpers.R, the extraction from the h5ad file is in SglyLUAD_21_extract.py (same folder).
# One command runs everything:  source("scripts/SglyLUAD_21_celltype_enzymes.R")
# Logs:   results\logs\21_section1_checks.txt, 21_section1_extract_python.txt, 21_section2_controls.txt, 21_section3_results.txt
# Tables: results\tables\21_*.tsv ; gate and verdicts: data\processed\21_section1_ok.txt, 21_section2_ok.txt, 21_controls_verdict.txt, 21_results_verdict.txt ; extraction: data\processed\21_extract\
#
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_21_celltype_enzymes.R (2026-10-29). Fixed 2026-10-29: all four decisions option A
# (1A authors' labels for the LUAD cells; 2A Parts 1, 2 and 3; 3A raw counts only; 4A topology diagnostic not in this script).
# Written before any enzyme expression value of the single-cell file was read. Only file structures, label strings and counts of cells, donors and samples were looked at.
# Added after the primary analysis; it changes no B or C label.
# 0. Inputs: CELLxGENE_HLCA_full.h5ad (Sikkema et al. 2023 integrated Human Lung Cell Atlas, full; size and md5 recorded at download; size checked here, md5 af92edde70af8e18a4cd42649389946c
#    not recomputed to save time), results\tables\11_X_scores_per_sample_run1.tsv (ESTIMATE scores, script 11), data\processed\02_sample_table.tsv, 02_protein_centred.rds and the CPTAC RNA file
#    (md5 checked). SglyLUAD_21_extract.py streams raw/X once (no random numbers) and keeps the LUAD cells (disease == "lung adenocarcinoma", 62,807 cells, 20 samples, 11 donors) and the tumour-adjacent normal
#    cells (lung_condition == "Healthy (tumor adjacent)", 176,937 cells, 40 donors, 6 studies) for 38 genes: the 6 primary enzymes (FUT8, ST6GAL1, ST3GAL4, MGAT5, MGAT1, B4GALT1), the 15 other genes
#    of the 21-gene panel of script 15, the 9 atlas genes of script 19 (PECAM1, BCAM, CD55, ICAM1, CD44, ACE, DSG2, SUSD2, CD109) and 8 marker genes written without a cited source (PTPRC, CD3E, MS4A1, CD68,
#    TPSAB1, EPCAM, COL1A2, VWF; each found once in the file). CPM = counts / (sum of raw/X of the cell) x 1e6.
# 1. Compartments. LUAD cells: the study authors' labels (original_ann_nonharmonized) mapped to Tumour (Cancer; Thienpont only), Epithelial, Stroma, Endothelial, T_NK, B_plasma, Myeloid, Mast
#    (map in SglyLUAD_21_helpers.R, AUTH21; the mapping of PROLIFERATING MESENCHYMAL PROGENITOR, IG, MDSC, NEUTROPHIL and MICROGLIA/MACROPHAGE is a reading of the names [assumed]). Erythroblasts are dropped.
#    Tests use 7 compartments: Tumour and Epithelial are merged into EpiTum; Tumour alone is only shown (3 donors). Sensitivity model: the five ambiguous author labels dropped.
#    Normal cells: HLCA labels (ann_level_2 and ann_level_3) mapped to the same 7 compartments (adj_comp21; plasma cells under "B cell lineage" and pericytes under "Smooth muscle" are [assumed]);
#    other cells (Unknown, Rare, Mesothelium, ...) are dropped. Label sources differ between LUAD (authors) and normal (atlas); stated as a limit.
# 2. Unit: donor x compartment pseudobulk (raw counts summed over the donor's samples), kept if at least 30 cells; value = log2(CPM + 1). A compartment needs at least 3 donors.
# 3. PART 1 (primary), localisation in LUAD. Per gene: median over donors per compartment; top and second compartment; Localised_<X> if (top minus second) >= 1.0 log2 AND the top is higher
#    than the second in >= 80% of the donors that have both (at least 6 donors) AND the exact one-sided binomial p, Holm-adjusted within the gene family, is < 0.05. Families: primary (6), panel_other (15),
#    atlas (9), marker (8). Other labels: Low_expression (fewer than 5% of cells with a count in every compartment), Broad (highest minus lowest compartment median < 1.0 log2), Mixed, Not_testable.
#    Suffixes: Mixed and Broad carry _test_not_sensitive when the planted-fold power of the gene is < 0.80; every label carries _control_FAILED if the marker control fails; Localised labels carry
#    _null_check_FAILED if the null check fails.
# 4. PART 2 (descriptive, never a test of tumour vs normal), LUAD against the spread of the 6 normal studies. Per gene and compartment: LUAD median against the median of the study medians (studies with
#    >= 3 donors, at least 3 studies); label Outside_normal_range_up if the LUAD median is above the highest study median and >= 1.0 log2 above the normal median, _down likewise, else Within_normal_range,
#    else Not_testable. Suffixes: Within_normal_range_test_not_sensitive when the gene's planted power < 0.80; Outside labels carry _batch_control_FAILED if the leave-one-study-out control fails.
#    LUAD and normal cells come from different studies and chemistries; only 3 donors of one study have both tissues.
# 5. PART 3 (descriptive, existing CPTAC files), 101 tumour-normal pairs, the 6 primary enzymes, protein (02_protein_centred.rds) and RNA. Pair difference = intercept + b1 x d_stromal + b2 x d_immune (per 1,000 ESTIMATE
#    units, script 11 design), with the intercept-only model beside it. bulk label: No_change_unadjusted (95% CI of the unadjusted change includes 0), Kept_after_adjustment (adjusted CI excludes 0, same sign, adjusted/unadjusted >= 0.5),
#    else Shrinks_after_adjustment. Reading against Part 1: Consistent_epithelial_tumour (Localised_EpiTum and Kept), Consistent_stroma_immune (Localised to another compartment and Shrinks), Not_consistent (the reverse),
#    Not_informative (any other Part 1 label, or no unadjusted change). The adjusted intercept is an extrapolation.
# 6. Controls (section 2; judged before the real labels are read; set A decides, set B shows seed stability; set A is run twice and must give identical tables):
#    C1 marker positive control (real data): PTPRC = every immune compartment (T_NK, B_plasma, Myeloid, Mast) >= 1.0 log2 above every non-immune one; the other 7 markers Localised_<expected>
#       (CD3E T_NK, MS4A1 B_plasma, CD68 Myeloid, TPSAB1 Mast, EPCAM EpiTum, COL1A2 Stroma, VWF Endothelial). PASSED if at least 7 of 8.
#    C2 null: compartment labels shuffled among the cells of each donor (500 repeats); share of (repeat, gene) Localised calls (Bonferroni with the family size) <= 0.07.
#    C3 planted: after shuffling, one gene's counts in all other compartments thinned to 1/4 (binomial), so the target compartment is 4-fold higher (20 repeats x 7 compartments x 38 genes);
#       recovery = Localised_<target>. PASSED if the mean over the 6 primary genes >= 0.80; a gene is sensitive if its own power >= 0.80. 2-fold is not simulated.
#    C4 Part 2 batch control: each normal study treated in turn as the "LUAD" value against the band of the other studies (compartments with >= 4 studies); share of Outside labels <= 0.10.
#    C5 Part 2 planted: 4-fold down (thinning one LUAD compartment) and 4-fold up (thinning one normal compartment) for the 30 enzyme and atlas genes, 10 repeats x 7 compartments x 2 directions, only
#       where the real label is Within_normal_range; recovery must reach 0.80 pooled; a gene is sensitive if its own recovery >= 0.80.
#    C6 Part 3: positive: PTPRC RNA pair difference rises with d_immune and COL1A2 RNA pair difference with d_stromal (one-sided p < 0.025 each); null: scores permuted jointly across pairs (500 repeats),
#       share of slope tests with p < 0.05 <= 0.07.
#    Determinism: set A computed twice, all control tables identical (content md5); section 3 computed twice, all tables identical.
# 7. Seeds: set A base 26600000, set B 26700000; offsets null 0, planted Part 1 12000, planted Part 2 24000, Part 3 null 36000 (+ repeat number); overlap check in the code; next free base 26800000.
# 8. Placement (analysis plan rule 8): a test that answered goes into Methods and Results; a test that could not answer gets one line in the main text, methods in the Supplement.
# PRESPEC-END

ROOT21 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
RAW21 <- file.path(ROOT21, "data/raw"); PROC21 <- file.path(ROOT21, "data/processed"); TBL21 <- file.path(ROOT21, "results/tables"); LOG21 <- file.path(ROOT21, "results/logs")
EXD21 <- file.path(PROC21, "21_extract"); PREP21 <- file.path(PROC21, "21_prepared.rds")
OK1_21 <- file.path(PROC21, "21_section1_ok.txt"); OK2_21 <- file.path(PROC21, "21_section2_ok.txt"); FVER21 <- file.path(PROC21, "21_controls_verdict.txt"); FRES21 <- file.path(PROC21, "21_results_verdict.txt")
H5_21 <- file.path(RAW21, "CELLxGENE_HLCA_full.h5ad"); H5_SIZE21 <- 21860171922
PY21 <- file.path(ROOT21, "scripts/SglyLUAD_21_extract.py"); HP21 <- file.path(ROOT21, "scripts/SglyLUAD_21_helpers.R")
F21 <- c(st = file.path(PROC21, "02_sample_table.tsv"), prot = file.path(PROC21, "02_protein_centred.rds"), sc = file.path(TBL21, "11_X_scores_per_sample_run1.tsv"),
         rna = file.path(RAW21, "LUAD_P_PDC000149/LUAD_P_PDC000149/LUAD_P_RNAseq_gene_RSEM_coding_UQ_1500_log2_GPNB_cleaned.tsv"))
MD5_21 <- c(st = "be5ab6e8e8e215f965e11589024049ad", prot = "b1344c32cafd26abdde1131651b933a3", sc = "8de63f48312cf3802b970399808abc35", rna = "a7ed7c4a41de979ac43e5d56cb7e82a7")
MD5_HELPERS21 <- "c27bda576f1bc3d0af2a104faadd73fa"; MD5_PY21 <- "14ae8b11c6e98c0cd64e7df4ab9d25d7"
FORCE_EXTRACT21 <- FALSE      # TRUE repeats the extraction even when its outputs exist

SEED21 <- c(A = 26600000, B = 26700000)
SOFF21 <- c(null = 0L, pl1 = 12000L, pl2 = 24000L, null3 = 36000L)
NREP_NULL21 <- 500L; NREP_PL21 <- 20L; NREP_P2_21 <- 10L; NREP_P3_21 <- 500L

if (!identical(unname(tools::md5sum(HP21)), MD5_HELPERS21)) stop("SglyLUAD_21_helpers.R md5 differs from the one written in this script. Stopping.")
if (!identical(unname(tools::md5sum(PY21)), MD5_PY21)) stop("SglyLUAD_21_extract.py md5 differs from the one written in this script. Stopping.")
source(HP21)
dir.create(LOG21, showWarnings = FALSE, recursive = TRUE); dir.create(EXD21, showWarnings = FALSE, recursive = TRUE)

check_seeds21 <- function() {
  if (NREP_NULL21 >= 12000L || 7L * NREP_PL21 >= 12000L || 14L * NREP_P2_21 >= 12000L || NREP_P3_21 >= 12000L) stop("Seed spacing inside a set is too small")
  rg <- NULL
  for (s in names(SEED21)) rg <- rbind(rg,
    data.frame(set = s, stream = "null", lo = SEED21[[s]] + SOFF21[["null"]] + 1, hi = SEED21[[s]] + SOFF21[["null"]] + NREP_NULL21),
    data.frame(set = s, stream = "pl1", lo = SEED21[[s]] + SOFF21[["pl1"]] + 1, hi = SEED21[[s]] + SOFF21[["pl1"]] + 7L * NREP_PL21),
    data.frame(set = s, stream = "pl2", lo = SEED21[[s]] + SOFF21[["pl2"]] + 1, hi = SEED21[[s]] + SOFF21[["pl2"]] + 14L * NREP_P2_21),
    data.frame(set = s, stream = "null3", lo = SEED21[[s]] + SOFF21[["null3"]] + 1, hi = SEED21[[s]] + SOFF21[["null3"]] + NREP_P3_21))
  o <- rg[order(rg$lo), ]; ov <- any(o$lo[-1] <= o$hi[-nrow(o)])
  if (ov || any(rg$lo < 26600000) || any(rg$hi >= 26800000)) stop("Seed ranges overlap or leave 26600000-26799999.")
  cat("Seed ranges (no overlap):", paste(sprintf("%s/%s %d-%d", rg$set, rg$stream, rg$lo, rg$hi), collapse = "; "), "; next free base 26800000\n")
}
md5check21 <- function() {
  obs <- unname(tools::md5sum(F21)); ok <- !is.na(obs) & obs == unname(MD5_21[names(F21)])
  print(data.frame(file = basename(F21), md5 = obs, ok = ok), row.names = FALSE)
  if (!all(ok)) stop("An input md5 differs or is missing. Stopping before any analysis.")
  sz <- file.size(H5_21); cat("h5ad size", sz, "(recorded", H5_SIZE21, ")\n"); if (is.na(sz) || sz != H5_SIZE21) stop("The h5ad file is missing or its size differs from the recorded size.")
}
find_python21 <- function() {
  home <- Sys.getenv("USERPROFILE"); if (!nzchar(home)) home <- Sys.getenv("HOME")
  cand <- unique(c(Sys.getenv("PYTHON21"), "python", "py", file.path(home, c("mebocost_env", "perturbseq_env", "anaconda3", "miniconda3"), "python.exe")))
  cand <- cand[nzchar(cand)]
  for (p in cand) {
    if (!(p %in% c("python", "py")) && !file.exists(p)) next
    out <- suppressWarnings(tryCatch(system2(p, c(shQuote(PY21, type = "cmd"), "--check"), stdout = TRUE, stderr = TRUE), error = function(e) paste("ERR", conditionMessage(e))))
    if (any(grepl("^CHECK_OK", out))) { cat("Python used:", p, "->", grep("^CHECK_OK", out, value = TRUE)[1], "\n"); return(p) }
    cat("Python candidate", p, "did not pass the check:", paste(utils::head(out, 2), collapse = " | "), "\n")
  }
  stop("No Python with h5py, numpy and pandas was found. Open an Anaconda Prompt (or any terminal with Python), run:  pip install h5py numpy pandas  ",
       "then set  Sys.setenv(PYTHON21 = 'full path of python.exe')  in R and run this script again.")
}
extract_ok21 <- function() {
  f <- file.path(EXD21, "21_extract_ok.txt"); if (!file.exists(f)) return(FALSE)
  L <- readLines(f); fl <- c("21_cells.tsv", "21_counts_long.tsv.gz", "21_genes.tsv")
  for (x in fl) { l <- L[startsWith(L, paste0(x, " "))]; p <- file.path(EXD21, x)
    if (length(l) != 1L || !file.exists(p) || sub("^[^ ]+ ", "", l) != unname(tools::md5sum(p))) return(FALSE) }
  TRUE
}
run_extract21 <- function() {
  py <- find_python21(); lg <- file.path(LOG21, "21_section1_extract_python.txt")
  args <- c(shQuote(PY21, type = "cmd"), shQuote(H5_21, type = "cmd"), shQuote(EXD21, type = "cmd"), paste(G21, collapse = ","), shQuote(lg, type = "cmd"))
  cat("Starting the extraction (progress in", lg, "; the first speed estimate appears after a few blocks)\n")
  rc <- system2(py, args, stdout = "", stderr = "")
  if (!identical(as.integer(rc), 0L)) stop("The extraction stopped with status ", rc, ". See ", lg)
  if (!extract_ok21()) stop("Extraction outputs are not complete (md5 lines do not match). See ", lg)
  invisible(TRUE)
}
load_bulk21 <- function() {
  st <- rd21(F21[["st"]]); sc <- rd21(F21[["sc"]]); pr <- pairs21(st, sc)
  if (length(pr$participant) != 101L) stop("Expected 101 tumour-normal pairs, found ", length(pr$participant))
  pm <- readRDS(F21[["prot"]]); if (!is.matrix(pm) || is.null(rownames(pm))) stop("Protein file is not a matrix with row names")
  if (!all(c(pr$kT, pr$kN) %in% colnames(pm))) stop("Pair sample keys missing in the protein matrix")
  gp <- intersect(PRIM6, rownames(pm)); if (any(duplicated(rownames(pm)[rownames(pm) %in% gp]))) stop("A primary enzyme has more than one protein row")
  dP <- sapply(gp, function(g) unname(pm[g, pr$kT] - pm[g, pr$kN])); if (!is.matrix(dP)) dP <- matrix(dP, ncol = length(gp), dimnames = list(NULL, gp))
  rg <- c(PRIM6, "PTPRC", "COL1A2"); rn <- read_rna21(F21[["rna"]], rg, unique(c(pr$kT, pr$kN)))
  dR <- sapply(rg, function(g) unname(rn[g, pr$kT] - rn[g, pr$kN]))
  Dm <- cbind(dP, dR[, PRIM6, drop = FALSE]); colnames(Dm) <- c(paste0("prot_", gp), paste0("rna_", PRIM6))
  list(pairs = pr, dP = dP, dR = dR, Dm = Dm, prot_missing = setdiff(PRIM6, gp))
}
FITCOLS21 <- c("n", "change_unadj", "lo_unadj", "hi_unadj", "change_adj", "lo_adj", "hi_adj", "slope_stromal", "p_stromal", "slope_immune", "p_immune")
bulk21_table <- function(B, T1, pc3_verdict) {
  rows <- list()
  for (src in c("protein", "RNA")) for (g in PRIM6) {
    d <- if (src == "protein") { if (g %in% colnames(B$dP)) B$dP[, g] else NULL } else B$dR[, g]
    f <- if (is.null(d)) NULL else fit21(d, B$pairs$dS, B$pairs$dI)
    bl <- bulk_label21(f); ll <- T1$label[T1$gene == g]; rd <- reading21(ll, bl)
    if (identical(pc3_verdict, "FAILED")) rd <- paste0(rd, "_control_FAILED")
    ff <- if (is.null(f)) stats::setNames(as.data.frame(matrix(NA_real_, 1, length(FITCOLS21))), FITCOLS21) else f[, FITCOLS21]
    ff$ratio_adj_unadj <- ff$change_adj / ff$change_unadj
    rows[[length(rows) + 1L]] <- cbind(data.frame(gene = g, source = src, part1_label = ll, bulk_label = bl, reading = rd, stringsAsFactors = FALSE), ff)
  }
  do.call(rbind, rows)
}
pbtab21 <- function(O, group) {
  P <- pb21(O); G <- P$G; d <- rep(O$don_names, each = O$nC); cp <- rep(O$levels, times = O$nD)
  do.call(rbind, lapply(seq_len(G), function(g) data.frame(group = group, donor = d, compartment = cp, gene = O$genes[g], cells = P$N, counts = P$Cc[, g], total_counts = P$tot,
                                                              cpm = ifelse(P$tot > 0, P$Cc[, g] / P$tot * 1e6, NA_real_), log2cpm1_used = P$L[, g], stringsAsFactors = FALSE)))
}
dot21 <- function(O, group) {
  ln <- log1p(O$cnt / O$tot * 1e4)
  do.call(rbind, lapply(seq_along(O$levels), function(j) {
    i <- O$comp == j; if (!any(i)) return(NULL)
    data.frame(group = group, compartment = O$levels[j], gene = O$genes, n_cells = sum(i), n_donors = length(unique(O$don[i])),
               frac_expressing = colMeans(O$cnt[i, , drop = FALSE] > 0), mean_lognorm = colMeans(ln[i, , drop = FALSE]), stringsAsFactors = FALSE)
  }))
}

# ======================= SECTION 1: inputs, extraction from the h5ad, labels and counts (no enzyme result is computed) =======================
if (file.exists(OK1_21)) file.remove(OK1_21)
sink(file.path(LOG21, "21_section1_checks.txt"), split = TRUE)
s1 <- tryCatch({
  options(warn = 1, width = 220); t0 <- Sys.time()
  cat("Script 21, section 1 (inputs, extraction, labels, counts). Started", format(t0), "\n", R.version.string, "\n")
  check_seeds21()
  cat("\n--- inputs ---\n"); md5check21()
  stopifnot(length(G21) == 38L, !anyDuplicated(G21))
  if (!FORCE_EXTRACT21 && extract_ok21()) { cat("\nExtraction outputs exist and match their md5 lines; extraction skipped (set FORCE_EXTRACT21 <- TRUE to repeat it).\n") } else {
    te <- Sys.time(); run_extract21(); cat(sprintf("Extraction took %.1f min (measured)\n", as.numeric(difftime(Sys.time(), te, units = "mins"))))
  }
  cat("\n--- extraction record (21_extract_ok.txt) ---\n"); cat(readLines(file.path(EXD21, "21_extract_ok.txt")), sep = "\n")
  pl <- file.path(LOG21, "21_section1_extract_python.txt"); if (file.exists(pl)) { L <- readLines(pl); cat("Python log, last 6 lines:\n"); cat(utils::tail(L, 6), sep = "\n") }

  cat("\n--- load kept cells and counts ---\n")
  cells <- rdchr21(file.path(EXD21, "21_cells.tsv"))
  need21(cells, c("row", "cell_id", "donor_id", "sample", "study", "disease", "lung_condition", "author_label", "ann_level_1", "ann_level_2", "ann_level_3", "ann_finest_level", "raw_total", "obs_total_counts"), "21_cells.tsv")
  cells$row <- as.integer(cells$row); cells$raw_total <- as.numeric(cells$raw_total); cells$obs_total_counts <- as.numeric(cells$obs_total_counts)
  Ll <- utils::read.delim(gzfile(file.path(EXD21, "21_counts_long.tsv.gz")), quote = "", comment.char = "", stringsAsFactors = FALSE, colClasses = c("integer", "character", "integer"))
  gtab <- rd21(file.path(EXD21, "21_genes.tsv"))
  if (!identical(gtab$gene, G21)) stop("21_genes.tsv does not list the genes of the script in the same order")
  cnt <- matrix(0, nrow(cells), length(G21), dimnames = list(NULL, G21)); mi <- match(Ll$row, cells$row)
  if (anyNA(mi) || !all(Ll$gene %in% G21)) stop("Counts refer to cells or genes that are not in the cell table")
  cnt[cbind(mi, match(Ll$gene, G21))] <- Ll$count; rm(Ll)
  luad <- cells$disease == "lung adenocarcinoma"; adj <- cells$lung_condition == "Healthy (tumor adjacent)"
  cat("Cells kept", fmt21(nrow(cells)), "; LUAD", fmt21(sum(luad)), "; tumour-adjacent normal", fmt21(sum(adj)), "; both flags", sum(luad & adj), "; neither", sum(!luad & !adj), "\n")
  if (sum(luad) != 62807L || sum(adj) != 176937L || any(luad & adj) || any(!luad & !adj)) stop("Cell counts differ from the structure check.")
  if (any(!is.finite(cells$raw_total) | cells$raw_total <= 0)) stop("Cells with raw_total <= 0")
  if (any(rowSums(cnt) > cells$raw_total + 1e-6)) stop("Kept counts exceed the raw total of a cell")
  rel <- abs(cells$raw_total - cells$obs_total_counts) / pmax(cells$obs_total_counts, 1)
  cat(sprintf("raw_total (sum of raw/X) against obs total_counts: share equal within 1e-6 = %.4f; largest relative difference %.3g (CPM uses raw_total)\n", mean(rel < 1e-6), max(rel)))
  cat("Genes with a count in at least one cell:", sum(colSums(cnt) > 0), "of", length(G21), "; zero-count genes:", paste(G21[colSums(cnt) == 0], collapse = ", "), "\n")

  cat("\n--- LUAD compartments (authors' labels) ---\n")
  cl <- cells[luad, , drop = FALSE]; c8 <- comp8_21(cl$author_label); c7 <- comp7_21(c8)
  print(table(author_label = cl$author_label, compartment = ifelse(is.na(c8), "(dropped)", c8)))
  c7s <- ifelse(cl$author_label %in% AMBIG21, NA_character_, c7)
  cat("Cells per compartment (8 levels):\n"); print(table(factor(c8, levels = COMP8), cl$study))
  cat("Dropped: ", sum(is.na(c8)), " (main), ", sum(is.na(c7s)), " (sensitivity model)\n")
  cat("\n--- Normal compartments (atlas labels) ---\n")
  ca <- cells[adj, , drop = FALSE]; cA <- adj_comp21(ca$ann_level_2, ca$ann_level_3)
  print(table(ann_level_2 = ca$ann_level_2, compartment = ifelse(is.na(cA), "(dropped)", cA)))
  OL <- mkobj21(cl, cnt[luad, , drop = FALSE], c7, COMP7); OLs <- mkobj21(cl, cnt[luad, , drop = FALSE], c7s, COMP7)
  OL8 <- mkobj21(cl, cnt[luad, , drop = FALSE], c8, COMP8); OA <- mkobj21(ca, cnt[adj, , drop = FALSE], cA, COMP7)
  studA <- ca$study[match(OA$don_names, ca$donor_id)]
  cat("\nLUAD donors", OL$nD, "; samples", length(unique(cl$sample)), "; normal donors", OA$nD, "in", length(unique(studA)), "studies\n")
  nd <- function(O) { P <- pb21(O); colSums(matrix(P$N >= MINC21, O$nD, O$nC, byrow = TRUE)) }
  cat("Donors with >= ", MINC21, " cells per compartment, LUAD (8 levels):\n", sep = ""); print(stats::setNames(nd(OL8), COMP8))
  cat("Donors with >= ", MINC21, " cells per compartment, LUAD (7 levels, main / sensitivity):\n", sep = ""); print(rbind(main = stats::setNames(nd(OL), COMP7), sens = stats::setNames(nd(OLs), COMP7)))
  PAx <- pb21(OA); Na <- matrix(PAx$N >= MINC21, OA$nD, OA$nC, byrow = TRUE)
  cat("Normal donors with >= ", MINC21, " cells per compartment, by study:\n", sep = ""); print(t(sapply(split(seq_len(OA$nD), studA), function(i) colSums(Na[i, , drop = FALSE]))), quote = FALSE)
  cat("(colnames:", paste(COMP7, collapse = ", "), ")\n")
  saveRDS(list(OL = OL, OLs = OLs, OL8 = OL8, OA = OA, studA = studA), PREP21)
  cat("\nPrepared objects saved:", PREP21, "md5", unname(tools::md5sum(PREP21)), "\n")
  writeLines(c(paste("date", format(Sys.time())), paste("prepared md5", unname(tools::md5sum(PREP21)))), OK1_21)
  cat(sprintf("\nSection 1 done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  TRUE
}, error = function(e) { cat("\nSTOPPED in section 1:", conditionMessage(e), "\n"); FALSE }, finally = sink())
if (!isTRUE(s1)) stop("Section 1 did not finish; see results/logs/21_section1_checks.txt")

# ======================= SECTION 2: controls (judged before the real labels are read) =======================
if (file.exists(OK2_21)) file.remove(OK2_21)
sink(file.path(LOG21, "21_section2_controls.txt"), split = TRUE)
s2 <- tryCatch({
  options(warn = 1, width = 220); t0 <- Sys.time()
  cat("Script 21, section 2 (controls). Started", format(t0), "\n")
  if (!file.exists(OK1_21)) stop("Section 1 gate file missing")
  check_seeds21()
  prep <- readRDS(PREP21); OL <- prep$OL; OA <- prep$OA; studA <- prep$studA
  cat("\n--- C1 marker positive control (real data; only the marker rows are printed) ---\n")
  T1 <- holm_loc21(part1_21(OL)); MC <- marker_ctrl21(T1); pr21(MC$table)
  cat("Passed", MC$n_pass, "of", length(MARK8), "; need", MARK_MIN21, "->", MC$verdict, "\n")

  cat("\n--- C2 null and C3 planted (Part 1) ---\n")
  ctrl1 <- function(set) { sd <- SEED21[[set]]; list(null = null_p1_21(OL, sd + SOFF21[["null"]], NREP_NULL21), power = plant_p1_21(OL, sd + SOFF21[["pl1"]], NREP_PL21)) }
  tA <- Sys.time(); A1 <- ctrl1("A"); cat(sprintf("Set A run 1 took %.1f min (measured)\n", as.numeric(difftime(Sys.time(), tA, units = "mins"))))
  A2 <- ctrl1("A"); B1 <- ctrl1("B")
  same1 <- identical(cmd5_21(A1$null), cmd5_21(A2$null)) && identical(cmd5_21(A1$power), cmd5_21(A2$power))
  cat("Set A run 1 and run 2 identical:", same1, "\n"); if (!same1) stop("Part 1 controls are not reproducible")
  nullA <- mean(A1$null$false_rate); nullB <- mean(B1$null$false_rate)
  v_null <- if (nullA <= NULL_MAX21) "PASSED" else "FAILED"; v_nullB <- if (nullB <= NULL_MAX21) "PASSED" else "FAILED"
  pp <- function(R) mean(R$power$power[R$power$family == "primary"])
  v_pow <- if (pp(A1) >= POWER_MIN21) "PASSED" else "FAILED"; v_powB <- if (pp(B1) >= POWER_MIN21) "PASSED" else "FAILED"
  sA <- A1$power$power >= POWER_MIN21; sB <- B1$power$power >= POWER_MIN21
  cat(sprintf("C2 null false Localised rate: set A %.4f (largest gene %.3f), set B %.4f -> %s (rule <= %.2f)\n", nullA, max(A1$null$false_rate), nullB, v_null, NULL_MAX21))
  cat(sprintf("C3 planted 4-fold, mean power over the 6 primary genes: set A %.3f, set B %.3f -> %s (rule >= %.2f)\n", pp(A1), pp(B1), v_pow, POWER_MIN21))
  cat("Power per gene, set A / set B (sensitive = power >= 0.80); genes whose sensitivity differs between the sets:", sum(sA != sB), "\n")
  pr21(data.frame(gene = A1$power$gene, family = A1$power$family, powerA = A1$power$power, powerB = B1$power$power, min_compartment_A = A1$power$power_min_comp, sensitive_A = sA, sensitive_B = sB))

  cat("\n--- Part 2 controls: C4 batch (leave one normal study out) and C5 planted ---\n")
  PL <- pb21(OL); PA <- pb21(OA)
  T2 <- part2_21(PL, PA, studA, COMP7, GENES_P2, OL, OA)
  cat("Part 2 table:", nrow(T2), "gene x compartment cells;", sum(T2$label_raw != "Not_testable"), "testable (labels are not printed before the controls are judged)\n")
  LO <- loso21(PA, studA, COMP7, GENES_P2, OA); v_loso <- if (LO$false_rate <= LOSO_MAX21) "PASSED" else "FAILED"
  cat(sprintf("C4 leave-one-study-out: %d tests, share labelled Outside = %.4f -> %s (rule <= %.2f)\n", LO$n, LO$false_rate, v_loso, LOSO_MAX21))
  ctrl2 <- function(set) plant_p2_21(OL, OA, PL, PA, studA, T2, SEED21[[set]] + SOFF21[["pl2"]], NREP_P2_21)
  P2A1 <- ctrl2("A"); P2A2 <- ctrl2("A"); P2B <- ctrl2("B")
  same2 <- identical(cmd5_21(P2A1$power), cmd5_21(P2A2$power)); cat("Part 2 planted, set A run 1 and run 2 identical:", same2, "\n"); if (!same2) stop("Part 2 controls are not reproducible")
  v_p2 <- if (P2A1$pooled >= POWER_MIN21) "PASSED" else "FAILED"; v_p2B <- if (P2B$pooled >= POWER_MIN21) "PASSED" else "FAILED"
  cat(sprintf("C5 planted 4-fold up or down (%d simulated calls in set A): pooled recovery set A %.3f, set B %.3f -> %s (rule >= %.2f); genes with own recovery >= 0.80: A %d of %d, B %d of %d\n",
              P2A1$n, P2A1$pooled, P2B$pooled, v_p2, POWER_MIN21, sum(P2A1$power$power >= POWER_MIN21), nrow(P2A1$power), sum(P2B$power$power >= POWER_MIN21), nrow(P2B$power)))

  cat("\n--- Part 3 controls (C6) ---\n")
  B <- load_bulk21(); cat("Pairs:", length(B$pairs$participant), "; proteins without a row:", if (length(B$prot_missing)) paste(B$prot_missing, collapse = ", ") else "none", "; tests in the null:", ncol(B$Dm), "\n")
  PC <- pos_ctrl3_21(B$dR[, "PTPRC"], B$dR[, "COL1A2"], B$pairs$dS, B$pairs$dI); pr21(PC$table); cat("C6 positive control ->", PC$verdict, "\n")
  N3A1 <- null3_21(B$Dm, B$pairs$dS, B$pairs$dI, SEED21[["A"]] + SOFF21[["null3"]], NREP_P3_21); N3A2 <- null3_21(B$Dm, B$pairs$dS, B$pairs$dI, SEED21[["A"]] + SOFF21[["null3"]], NREP_P3_21)
  N3B <- null3_21(B$Dm, B$pairs$dS, B$pairs$dI, SEED21[["B"]] + SOFF21[["null3"]], NREP_P3_21)
  if (!identical(N3A1$rate, N3A2$rate)) stop("Part 3 null is not reproducible")
  v_n3 <- if (N3A1$rate <= NULL_MAX21) "PASSED" else "FAILED"
  cat(sprintf("C6 null (scores permuted): share of slope tests with p < 0.05: set A %.4f, set B %.4f -> %s (rule <= %.2f)\n", N3A1$rate, N3B$rate, v_n3, NULL_MAX21))
  v_pc3 <- if (PC$verdict == "PASSED" && v_n3 == "PASSED") "PASSED" else "FAILED"

  borderline <- c(null = v_null != v_nullB, power = v_pow != v_powB, p2 = v_p2 != v_p2B)
  SUM <- data.frame(item = c("C1_markers", "C2_null", "C3_power_primary", "C4_loso", "C5_p2_power", "C6_part3", "C6_pos", "C6_null", "nullA", "nullB", "powA_primary", "powB_primary", "loso_rate", "p2_pooledA", "p2_pooledB", "n3_rateA", "n3_rateB",
                              "borderline_null", "borderline_power", "borderline_p2", "genes_sens_differ_AB"),
                    value = c(MC$verdict, v_null, v_pow, v_loso, v_p2, v_pc3, PC$verdict, v_n3, nullA, nullB, pp(A1), pp(B1), LO$false_rate, P2A1$pooled, P2B$pooled, N3A1$rate, N3B$rate,
                              borderline[["null"]], borderline[["power"]], borderline[["p2"]], sum(sA != sB)), stringsAsFactors = FALSE)
  cat("\n--- Verdicts (set A decides) ---\n"); pr21(SUM)
  m <- c(sum = wr21(SUM, file.path(TBL21, "21_C_summary_run1.tsv")), marker = wr21(MC$table, file.path(TBL21, "21_C_marker_run1.tsv")),
         null_A = wr21(A1$null, file.path(TBL21, "21_C_null_p1_setA_run1.tsv")), null_B = wr21(B1$null, file.path(TBL21, "21_C_null_p1_setB_run1.tsv")),
         power_A = wr21(A1$power, file.path(TBL21, "21_C_power_p1_setA_run1.tsv")), power_B = wr21(B1$power, file.path(TBL21, "21_C_power_p1_setB_run1.tsv")),
         loso = wr21(LO$table, file.path(TBL21, "21_C_p2_loso_run1.tsv")), p2_power_A = wr21(P2A1$power, file.path(TBL21, "21_C_p2_power_setA_run1.tsv")), p2_power_B = wr21(P2B$power, file.path(TBL21, "21_C_p2_power_setB_run1.tsv")),
         p3_pos = wr21(PC$table, file.path(TBL21, "21_C_p3_positive_run1.tsv")))
  cat("\nTables written (md5):\n"); print(m)
  writeLines(c(paste("date", format(Sys.time())), paste(SUM$item, SUM$value)), FVER21)
  writeLines(paste("date", format(Sys.time())), OK2_21)
  cat(sprintf("\nSection 2 done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  TRUE
}, error = function(e) { cat("\nSTOPPED in section 2:", conditionMessage(e), "\n"); FALSE }, finally = sink())
if (!isTRUE(s2)) stop("Section 2 did not finish; see results/logs/21_section2_controls.txt")

# ======================= SECTION 3: real results (labels fixed in section 2 and in the pre-specification) =======================
sink(file.path(LOG21, "21_section3_results.txt"), split = TRUE)
s3 <- tryCatch({
  options(warn = 1, width = 220); t0 <- Sys.time()
  cat("Script 21, section 3 (real results). Started", format(t0), "\n")
  if (!file.exists(OK2_21)) stop("Section 2 gate file missing")
  prep <- readRDS(PREP21); OL <- prep$OL; OLs <- prep$OLs; OL8 <- prep$OL8; OA <- prep$OA; studA <- prep$studA
  SM <- rd21(file.path(TBL21, "21_C_summary_run1.tsv")); sv <- stats::setNames(SM$value, SM$item)
  pw1 <- rd21(file.path(TBL21, "21_C_power_p1_setA_run1.tsv")); pw2 <- rd21(file.path(TBL21, "21_C_p2_power_setA_run1.tsv"))
  cat("Control verdicts used:", paste(names(sv)[1:6], sv[1:6], sep = " ", collapse = "; "), "\n")
  fin_p1 <- function(T) {
    sens <- pw1$power[match(T$gene, pw1$gene)] >= POWER_MIN21; sens[is.na(sens)] <- FALSE
    lab <- ifelse(T$label %in% c("Mixed", "Broad") & !sens, paste0(T$label, "_test_not_sensitive"), T$label)
    if (identical(sv[["C2_null"]], "FAILED")) lab <- ifelse(grepl("^Localised_", lab), paste0(lab, "_null_check_FAILED"), lab)
    if (identical(sv[["C1_markers"]], "FAILED")) lab <- paste0(lab, "_control_FAILED")
    lab
  }
  fin_p2 <- function(R) {
    sens <- pw2$power[match(R$gene, pw2$gene)] >= POWER_MIN21; sens[is.na(sens)] <- FALSE
    lab <- ifelse(R$label_raw == "Within_normal_range" & !sens, "Within_normal_range_test_not_sensitive", R$label_raw)
    if (identical(sv[["C4_loso"]], "FAILED")) lab <- ifelse(grepl("^Outside", lab), paste0(lab, "_batch_control_FAILED"), lab)
    lab
  }
  keepc <- function(T) T[, c("gene", "family", grep("^(med|det|nd)_", names(T), value = TRUE))]
  real21 <- function() {
    T1 <- holm_loc21(part1_21(OL)); T1$label_final <- fin_p1(T1)
    T1s <- holm_loc21(part1_21(OLs, OLs$comp)); T1s$label_final <- fin_p1(T1s)
    cmp <- data.frame(gene = T1$gene, family = T1$family, label_main = T1$label, label_sens = T1s$label, top_main = T1$top, top_sens = T1s$top, stringsAsFactors = FALSE)
    cmp$changed <- cmp$label_main != cmp$label_sens
    PL <- pb21(OL); PA <- pb21(OA)
    R2 <- part2_21(PL, PA, studA, COMP7, GENES_P2, OL, OA); R2$label_final <- fin_p2(R2)
    B <- load_bulk21(); R3 <- bulk21_table(B, T1, sv[["C6_part3"]])
    cc <- function(O) { P <- pb21(O); data.frame(donor = rep(O$don_names, each = O$nC), compartment = rep(O$levels, times = O$nD), cells = P$N, stringsAsFactors = FALSE) }
    list(loc = T1, loc_sens = T1s, loc_cmp = cmp, loc8 = keepc(part1_21(OL8)), pb = rbind(pbtab21(OL8, "LUAD"), pbtab21(OA, "adjacent_normal")),
         dot = rbind(dot21(OL8, "LUAD"), dot21(OA, "adjacent_normal")), range = R2, bulk = R3, cells = rbind(cbind(group = "LUAD", cc(OL8)), cbind(group = "adjacent_normal", cc(OA))))
  }
  R1 <- real21(); R2 <- real21()
  same <- vapply(names(R1), function(k) identical(cmd5_21(R1[[k]]), cmd5_21(R2[[k]])), TRUE)
  cat("Computed twice, content md5 identical:", paste(sprintf("%s %s", names(same), same), collapse = "; "), "\n"); if (!all(same)) stop("Section 3 is not reproducible")

  show <- c("gene", "family", "label_final", "top", "second", "diff_log2", "n_both", "n_higher", "p_holm")
  cat("\n--- PART 1: localisation in LUAD (7 compartments, 11 donors; main model) ---\n"); pr21(R1$loc[, show])
  cat("\nMedian log2(CPM + 1) per compartment, primary genes:\n"); pr21(R1$loc[R1$loc$family == "primary", c("gene", paste0("med_", COMP7))], 2)
  cat("Share of cells with a count, primary genes:\n"); pr21(R1$loc[R1$loc$family == "primary", c("gene", paste0("det_", COMP7))], 2)
  cat("\nSensitivity model (five ambiguous author labels dropped): genes whose label changed:", sum(R1$loc_cmp$changed), "of", nrow(R1$loc_cmp), "\n"); if (any(R1$loc_cmp$changed)) pr21(R1$loc_cmp[R1$loc_cmp$changed, ])
  cat("\nTumour cells alone (author label Cancer) and epithelial cells, median log2(CPM + 1) and donors (descriptive; 8 compartments), primary genes:\n")
  pr21(R1$loc8[R1$loc8$family == "primary", c("gene", paste0("med_", c("Tumour", "Epithelial")), paste0("nd_", c("Tumour", "Epithelial")))], 2)
  cat("\n--- PART 2: LUAD against the spread of the normal studies (descriptive) ---\n")
  r2 <- R1$range[R1$range$gene %in% PRIM6, c("gene", "compartment", "n_donors_luad", "n_studies", "luad_median", "normal_median", "band_min", "band_max", "diff_log2", "label_final")]; pr21(r2, 2)
  cat("Label counts, all", length(GENES_P2), "genes:\n"); print(table(R1$range$label_final))
  cat("\n--- PART 3: CPTAC bulk tumour vs normal change, with and without stromal and immune score differences (descriptive) ---\n")
  pr21(R1$bulk[, c("gene", "source", "part1_label", "n", "change_unadj", "lo_unadj", "hi_unadj", "change_adj", "lo_adj", "hi_adj", "ratio_adj_unadj", "bulk_label", "reading")], 2)

  m <- c(loc = wr21(R1$loc, file.path(TBL21, "21_localisation_run1.tsv")), loc_sens = wr21(R1$loc_sens, file.path(TBL21, "21_localisation_sens_run1.tsv")),
         loc_cmp = wr21(R1$loc_cmp, file.path(TBL21, "21_localisation_main_vs_sens_run1.tsv")), loc8 = wr21(R1$loc8, file.path(TBL21, "21_localisation_8comp_run1.tsv")),
         pb = wr21(R1$pb, file.path(TBL21, "21_pseudobulk_run1.tsv")), dot = wr21(R1$dot, file.path(TBL21, "21_dotplot_run1.tsv")),
         range = wr21(R1$range, file.path(TBL21, "21_normal_range_run1.tsv")), bulk = wr21(R1$bulk, file.path(TBL21, "21_bulk_link_run1.tsv")), cells = wr21(R1$cells, file.path(TBL21, "21_cells_donor_compartment_run1.tsv")))
  cat("\nTables written (md5):\n"); print(m)
  L <- R1$loc
  writeLines(c(paste("date", format(Sys.time())), sprintf("%s %s %s", L$gene, L$family, L$label_final), sprintf("bulk %s %s %s %s", R1$bulk$gene, R1$bulk$source, R1$bulk$bulk_label, R1$bulk$reading)), FRES21)
  cat(sprintf("\nSection 3 done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  TRUE
}, error = function(e) { cat("\nSTOPPED in section 3:", conditionMessage(e), "\n"); FALSE }, finally = sink())
if (!isTRUE(s3)) stop("Section 3 did not finish; see results/logs/21_section3_results.txt")
cat("Script 21 finished.\n")
# ---- END OF SCRIPT 21 ----
