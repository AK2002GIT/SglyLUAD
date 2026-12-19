# SglyLUAD_02_preprocess.R
# SglyLUAD (CPTAC LUAD site-level N-glycoproteomics, B + C)
# Written 2026-10-21. Finished scripts are never modified; new work takes the next free number.
# Job: preprocessing only. No tests, no fold changes, no p-values, no group comparisons of values are made or printed.
#
# Decisions in force (analysis plan fixed 2026-10-21; amendments 1 to 3 the same day):
#   D1  glycoform level for B, site level for C. This script makes the glycoform to site map and the site table.
#   D2  protein adjustment: glycoform log ratio minus protein log ratio, same sample, joined by gene symbol.
#       Glycoforms with no protein row get the unadjusted result only, flagged "protein missing".
#   D3  missing-value filter, per comparison and per group: measured in >= 50% of the samples of the group
#       and >= 5 values in the group (MIN_FRAC and MIN_N below). Applied separately to the unadjusted and
#       the adjusted values, because the adjusted value is missing when either value is missing.
#   D4  comparisons and groups (tumour vs normal paired; EGFR, KRAS, STK11, KEAP1 mutant vs wild type; clusters C1 to C4 each
#       vs the rest; stage I vs II+III). Sensitivity model = complete case on sex, smoking status and purity ("_cc").
#   Amendment 1  purity = `TSNet Purity`.
#   Amendment 2  the four 11LU tumours are kept; extra comparison C1_vs_rest_no11LU (and its _cc version) leaves them out.
#   Amendment 3  replicate tumours (C3N-02587, C3N-02379) take labels from the original Table S1 row (Sample.ID without ".1").
#   Amendment 4  (option A, 2026-10-21) protein rows are centred on their own median over all 211 samples before the
#                adjustment, because the protein file is a log ratio plus a fixed per-gene number (found in the first run of this script).
#                Made before any tumour vs normal or subgroup result was read.
#   Amendment 5  (option A, 2026-10-21) after the subtraction, each sample's adjusted values are centred on that
#                sample's own median (the glycoform data were median-normalised per sample; the proteins that carry glycosites
#                have their own per-sample shift). The shifts removed are saved in 02_adjusted_sample_shifts.tsv. Made before
#                any tumour vs normal or subgroup result was read.
# Run history: v1 ran 2026-10-21 22:09 (adjusted values carried the per-gene number; archived in scripts/old and results/logs/old).
#   v2 ran 22:15 and stopped in section 2 at a check (adjusted sample medians -0.64 to 0.82). v3 = this file (amendments 4 and 5).
#
# Sections (each starts from saved files and can be run alone, in order 1, 2, 3):
#   1 inputs: md5 checks, read matrices, match protein columns to glycoform columns by NAME, sample table, glycoform table
#   2 adjustment and filters: protein adjustment (D2), comparison groups, missing-value flags (D3)
#   3 site table (D1), POSTN 599 feasibility count, output file list with md5
# Outputs (data/processed): 02_sample_table.tsv/.rds, 02_glyco_info.rds, 02_glyco_unadjusted.rds,
#   02_protein_aligned.rds, 02_glyco_adjusted.rds, 02_comparison_groups.tsv, 02_filter_flags.rds, 02_site_table.tsv/.rds
# Logs: results/logs/02_section<k>_<name>.txt
# Marked [assumed] = written without a cited source, guarded by a check in the code or listed as a limitation.

# ======================================================================================
# SECTION 1: inputs, name matching, sample table, glycoform table
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(root, "data/processed"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/02_section1_inputs_samples.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  cat("SglyLUAD_02_preprocess.R, section 1: inputs, name matching, sample table, glycoform table\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "\n\n")

  raw_dir <- file.path(root, "data/raw")
  proc    <- file.path(root, "data/processed")
  dd      <- file.path(raw_dir, "LUAD_P_PDC000149/LUAD_P_PDC000149")
  f_clean <- file.path(dd, "LUAD_P_nglycoform-glycosite_matrix-log2_ratios-MD_norm_GPNB_cleaned.tsv")
  f_prot  <- file.path(dd, "LUAD_P_proteomics_gene_abundance_log2_reference_intensity_normalized_GPNB_cleaned.tsv")
  f_s1    <- file.path(raw_dir, "Gillette2020_TableS1.xlsx")
  fmt     <- function(x) format(x, big.mark = ",", scientific = FALSE)
  hdr_of  <- function(p) gsub("\"", "", strsplit(readLines(p, n = 1L), "\t", fixed = TRUE)[[1]], fixed = TRUE)
  expect_eq <- function(obs, exp, what) {
    if (!isTRUE(all(as.integer(obs) == as.integer(exp)))) {
      stop("Count check failed for ", what, ": observed ", paste(obs, collapse = "/"), ", expected ", paste(exp, collapse = "/"))
    }
    cat("  check passed:", what, "=", paste(obs, collapse = "/"), "\n")
  }

  # ---- md5 of every input, expected values; stop if any differs ----
  cat("--- md5 of inputs (expected values) ---\n")
  md5_expected <- c(
    "LUAD_P_PDC000149.zip"        = "8d29ffce58d8dacd8307df31c931b61c",
    "pre-computed.zip"            = "cb3e599751b267cd4394e85f50e0d692",
    "Gillette2020_TableS1.xlsx"   = "1f09ac22b21744499749c768cc5f24e7")
  md5_unz <- c(
    "LUAD_P_nglycoform-glycosite_matrix-log2_ratios-MD_norm_GPNB_cleaned.tsv" = "8387762b4cc1f450d870f381523f3afb",
    "LUAD_P_proteomics_gene_abundance_log2_reference_intensity_normalized_GPNB_cleaned.tsv" = "0c9f189b054b31347ebf34c447c1a9c7")
  p_all   <- c(file.path(raw_dir, names(md5_expected)), file.path(dd, names(md5_unz)))
  e_all   <- c(unname(md5_expected), unname(md5_unz))
  o_all   <- unname(tools::md5sum(p_all))
  print(data.frame(file = basename(p_all), observed = o_all, expected = e_all, match = o_all == e_all), row.names = FALSE)
  if (!all(o_all == e_all)) stop("At least one md5 differs from the expected value. Stopping before any processing.")

  # ---- reader ----
  read_matrix <- function(path, n_key = 1L) {
    hdr <- hdr_of(path)
    x <- read.delim(path, check.names = FALSE, quote = "", comment.char = "", na.strings = c("", "NA", "NaN"),
                    colClasses = c(rep("character", n_key), rep("numeric", length(hdr) - n_key)),
                    stringsAsFactors = FALSE)
    stopifnot(identical(names(x), hdr))
    list(ids = x[[1]], m = data.matrix(x[, -seq_len(n_key), drop = FALSE]), hdr = hdr)
  }
  cat("\n--- reading cleaned glycoform matrix and protein matrix ---\n")
  g  <- read_matrix(f_clean)
  p  <- read_matrix(f_prot)
  m  <- g$m; ids <- g$ids; gs <- colnames(m)
  pm <- p$m; pg  <- p$ids; ps <- colnames(pm)
  rownames(m)  <- ids
  rownames(pm) <- pg
  cat("Glycoform matrix:", fmt(nrow(m)), "rows x", ncol(m), "samples; protein matrix:", fmt(nrow(pm)), "rows x", ncol(pm), "samples\n")
  stopifnot(nrow(m) == 97963L, ncol(m) == 211L, nrow(pm) == 12292L, ncol(pm) == 211L)
  stopifnot(!anyDuplicated(gs), !anyDuplicated(ps), !anyDuplicated(ids), !anyDuplicated(pg))
  stopifnot(all(grepl("^(C3[LN]-[0-9]{5}|11LU[0-9]{3})\\.[TN]$", gs)))

  # ---- match protein columns to glycoform columns by NAME ----
  cat("\n--- sample matching by name (protein columns are in a different order) ---\n")
  cat("Same set of names:", setequal(gs, ps), "; same order before matching:", identical(gs, ps), "\n")
  if (!setequal(gs, ps)) stop("Glycoform and protein sample names differ as sets. Stopping.")
  na_before <- colSums(is.na(pm))
  pm <- pm[, gs, drop = FALSE]
  cat("Same order after matching:", identical(colnames(pm), gs), "\n")
  stopifnot(identical(colnames(pm), gs))
  cat("Independent check (NA count per sample, looked up by name, equal before and after reordering):",
      identical(unname(colSums(is.na(pm))), unname(na_before[gs])), "\n")
  stopifnot(identical(unname(colSums(is.na(pm))), unname(na_before[gs])))

  # ---- scale guard: both matrices must be finite log ratios on a similar scale ----
  cat("\n--- scale guard (no group split; overall only) ---\n")
  cat("Infinite values: glycoform", sum(is.infinite(m)), "; protein", sum(is.infinite(pm)), "\n")
  smg <- apply(m, 2, median, na.rm = TRUE); smp <- apply(pm, 2, median, na.rm = TRUE)
  cat(sprintf("Per-sample median across the 211 samples: glycoform %.2f to %.2f; protein %.2f to %.2f\n",
              min(smg), max(smg), min(smp), max(smp)))
  cat("Largest absolute value: glycoform", sprintf("%.1f", max(abs(m), na.rm = TRUE)),
      "; protein", sprintf("%.1f", max(abs(pm), na.rm = TRUE)), "\n")
  # Found in the first run (2026-10-21 22:09): the protein file is a log ratio plus one fixed number per gene (that gene's
  # reference intensity), so raw protein medians are about 23.6. Amendment 4: each protein row is centred on its own median.
  smc <- apply(sweep(pm, 1, apply(pm, 1, median, na.rm = TRUE)), 2, median, na.rm = TRUE)
  cat(sprintf("Per-sample median of the protein matrix after centring each protein row on its median: %.3f to %.3f\n", min(smc), max(smc)))
  if (any(abs(c(smg, smc)) > 0.1)) stop("A per-sample median is beyond +-0.1 after centring: the matrices are not both median-centred log ratios. Stopping.")
  stopifnot(sum(is.infinite(m)) == 0, sum(is.infinite(pm)) == 0, max(abs(m), na.rm = TRUE) < 50, max(abs(pm), na.rm = TRUE) < 50)

  # ---- Table S1 ----
  cat("\n--- Table S1 (sheet Annotions_S1A) ---\n")
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Package readxl is not installed. In the R console run: install.packages(\"readxl\")")
  s1 <- as.data.frame(readxl::read_excel(f_s1, sheet = "Annotions_S1A", guess_max = 5000))
  need <- c("Sample.ID", "Participant", "Type", "QC.status", "Stage", "Gender", "Smoking.Status", "NMF.consensus",
            "TSNet Purity", paste0(c("EGFR", "KRAS", "STK11", "KEAP1"), ".mutation.status"))
  stopifnot(all(need %in% names(s1)))
  s1$key <- ifelse(s1$Type %in% c("Tumor", "NAT"), paste0(s1$Participant, ifelse(s1$Type %in% "Tumor", ".T", ".N")), NA_character_)
  sel <- integer(length(gs))
  for (i in seq_along(gs)) {
    r <- which(s1$key == gs[i])
    if (length(r) > 1L) r <- r[!grepl("\\.1$", s1$Sample.ID[r])]   # amendment 3: original row, never the ".1" row
    if (length(r) != 1L) stop("Sample ", gs[i], ": ", length(r), " Table S1 rows left after the replicate rule")
    sel[i] <- r
  }
  x <- s1[sel, , drop = FALSE]
  rep_keys <- unique(s1$key[!is.na(s1$key) & duplicated(s1$key)])
  cat("Keys with more than one Table S1 row:", paste(rep_keys, collapse = ", "), "\n")
  for (k in rep_keys) cat("  ", k, ": Table S1 rows", paste(s1$Sample.ID[which(s1$key == k)], collapse = " / "),
                          "; row used:", x$Sample.ID[match(k, gs)], "\n")
  stopifnot(setequal(rep_keys, c("C3N-02587.T", "C3N-02379.T")))
  stopifnot(all(x$Sample.ID[match(rep_keys, gs)] == gsub("-", ".", sub("\\.T$", "", rep_keys))))
  stopifnot(all(x$QC.status == "QC.pass"))

  st <- data.frame(key = gs, participant = sub("\\.[TN]$", "", gs), type = sub("^.*\\.", "", gs), stringsAsFactors = FALSE)
  st$s1_sample_id <- x$Sample.ID
  st$is_11LU <- grepl("^11LU", st$participant)
  st$has_pair <- st$participant %in% st$participant[st$type == "T"] & st$participant %in% st$participant[st$type == "N"]
  tm <- st$type == "T"
  st$sex      <- ifelse(tm, x$Gender, NA_character_)
  st$smoking  <- ifelse(tm, x$Smoking.Status, NA_character_)
  st$purity   <- ifelse(tm, x[["TSNet Purity"]], NA_real_)
  st$cluster  <- ifelse(tm, x$NMF.consensus, NA_character_)
  st$stage_raw <- ifelse(tm, x$Stage, NA_character_)
  sg <- sub("^([0-9]).*$", "\\1", x$Stage)
  if (any(tm & !is.na(x$Stage) & !(sg %in% c("1", "2", "3")))) stop("Unexpected Stage value (not starting with 1, 2 or 3)")
  st$stage_group <- ifelse(tm, unname(c("1" = "I", "2" = "II", "3" = "III")[sg]), NA_character_)
  for (gn in c("EGFR", "KRAS", "STK11", "KEAP1")) {
    v <- x[[paste0(gn, ".mutation.status")]]
    if (any(tm & !(v %in% c(0, 1)))) stop(gn, ".mutation.status has values other than 0 and 1 in a tumour")
    st[[tolower(gn)]] <- ifelse(tm, as.integer(v), NA_integer_)
  }
  st$cc <- tm & !is.na(st$sex) & !is.na(st$smoking) & !is.na(st$purity)   # complete case for the sensitivity model

  cat("\nChecks against the numbers fixed in script 1 (the script 1 log):\n")
  expect_eq(c(sum(st$type == "T"), sum(st$type == "N")), c(110, 101), "tumour / normal columns")
  expect_eq(c(length(unique(st$participant[st$has_pair])), sum(tm & !st$has_pair)), c(101, 9), "pairs / tumour-only")
  expect_eq(c(sum(st$egfr %in% 1), sum(st$egfr %in% 0)), c(38, 72), "EGFR mutant / wild type")
  expect_eq(c(sum(st$kras %in% 1), sum(st$kras %in% 0)), c(33, 77), "KRAS mutant / wild type")
  expect_eq(c(sum(st$stk11 %in% 1), sum(st$stk11 %in% 0)), c(20, 90), "STK11 mutant / wild type")
  expect_eq(c(sum(st$keap1 %in% 1), sum(st$keap1 %in% 0)), c(12, 98), "KEAP1 mutant / wild type")
  expect_eq(as.integer(table(factor(st$cluster, levels = c("C1", "C2", "C3", "C4")))), c(31, 13, 30, 36), "clusters C1/C2/C3/C4")
  expect_eq(c(sum(st$stage_group %in% "I"), sum(st$stage_group %in% "II"), sum(st$stage_group %in% "III"), sum(tm & is.na(st$stage_group))),
            c(46, 17, 13, 34), "stage I/II/III/missing")
  expect_eq(c(sum(tm & is.na(st$smoking)), sum(tm & !is.na(st$purity))), c(8, 110), "smoking missing / purity filled")
  expect_eq(c(sum(st$cc), sum(st$is_11LU)), c(102, 4), "complete-case tumours / 11LU tumours")
  cat("11LU tumours by cluster:\n"); print(table(st$cluster[st$is_11LU], useNA = "ifany"))

  # ---- glycoform table from the row IDs (protein_gene_site_glycan) ----
  cat("\n--- glycoform table ---\n")
  cat("[assumed] N, H, F, S, G in the glycan field: F = fucose and S = sialic acid are assumed; N, H, G are not interpreted here.\n")
  parts <- strsplit(ids, "_", fixed = TRUE)
  stopifnot(all(lengths(parts) == 4L))
  info <- data.frame(id = ids,
                     prot   = vapply(parts, `[`, character(1), 1L),
                     gene   = vapply(parts, `[`, character(1), 2L),
                     site   = as.integer(vapply(parts, `[`, character(1), 3L)),
                     glycan = vapply(parts, `[`, character(1), 4L), stringsAsFactors = FALSE)
  stopifnot(!anyNA(info$site))
  rx <- "^N([0-9]+)H([0-9]+)F([0-9]+)S([0-9]+)G([0-9]+)$"
  glyc_ok <- grepl(rx, info$glycan)
  info$fuc <- ifelse(glyc_ok, as.integer(sub(rx, "\\3", info$glycan)), NA_integer_)
  info$sia <- ifelse(glyc_ok, as.integer(sub(rx, "\\4", info$glycan)), NA_integer_)
  info$gclass <- ifelse(!glyc_ok, "unparsed",
                 ifelse(info$fuc > 0 & info$sia == 0, "fuc_only",
                 ifelse(info$fuc > 0 & info$sia > 0, "fuc_sia",
                 ifelse(info$fuc == 0 & info$sia > 0, "sia_only", "neither"))))
  cat("Glycan class counts (glycoform rows):\n"); print(table(info$gclass))
  info$site_id <- paste(info$prot, info$gene, info$site, sep = "_")
  info$prot_row <- match(info$gene, rownames(pm))
  info$has_protein <- !is.na(info$prot_row)
  info$prot_obs_frac <- ifelse(info$has_protein, rowMeans(!is.na(pm))[info$prot_row], NA_real_)
  cat("Glycoform rows with a protein row (join by gene symbol):", fmt(sum(info$has_protein)), "of", fmt(nrow(info)),
      sprintf("(%.1f%%)\n", 100 * mean(info$has_protein)))
  cat("Glycoform rows with a protein row measured in >= 50% of samples:", fmt(sum(info$prot_obs_frac >= 0.5, na.rm = TRUE)),
      sprintf("(%.1f%%)\n", 100 * mean(info$prot_obs_frac >= 0.5, na.rm = TRUE)), "\n")
  cat("Unique sites (protein + gene + site):", fmt(length(unique(info$site_id))),
      "; unique protein + site:", fmt(length(unique(paste(info$prot, info$site)))), "\n")
  stopifnot(length(unique(info$site_id)) == length(unique(paste(info$prot, info$site))))   # no protein + site with two gene symbols
  # independent join check: POSTN glycoforms must map to the protein row named POSTN
  po <- which(info$gene == "POSTN")
  cat("POSTN glycoforms:", length(po), "; all map to the protein row named POSTN:",
      all(rownames(pm)[info$prot_row[po]] == "POSTN"), "\n")
  stopifnot(length(po) == 121L, all(rownames(pm)[info$prot_row[po]] == "POSTN"))

  # ---- save ----
  proc_f <- function(f) file.path(proc, f)
  write.table(st, proc_f("02_sample_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  saveRDS(st,   proc_f("02_sample_table.rds"))
  saveRDS(info, proc_f("02_glyco_info.rds"))
  saveRDS(m,    proc_f("02_glyco_unadjusted.rds"))
  saveRDS(pm,   proc_f("02_protein_aligned.rds"))
  cat("\nSaved to", proc, ": 02_sample_table.tsv/.rds, 02_glyco_info.rds, 02_glyco_unadjusted.rds, 02_protein_aligned.rds\n")
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: protein adjustment (D2), comparison groups (D4), missing-value flags (D3)
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/02_section2_adjust_filter.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  cat("SglyLUAD_02_preprocess.R, section 2: protein adjustment, comparison groups, missing-value flags\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

  proc   <- file.path(root, "data/processed")
  fmt    <- function(x) format(x, big.mark = ",", scientific = FALSE)
  pc     <- function(a, b) sprintf("%.1f%%", 100 * a / b)
  MIN_N    <- 5L     # D3: at least 5 values per group
  MIN_FRAC <- 0.5    # D3: measured in at least 50% of the samples of the group
  st   <- readRDS(file.path(proc, "02_sample_table.rds"))
  info <- readRDS(file.path(proc, "02_glyco_info.rds"))
  m    <- readRDS(file.path(proc, "02_glyco_unadjusted.rds"))
  pm   <- readRDS(file.path(proc, "02_protein_aligned.rds"))
  stopifnot(identical(colnames(m), st$key), identical(colnames(pm), st$key), identical(rownames(m), info$id))

  # ---- D2 + amendment 4: adjusted = glycoform log ratio minus protein log ratio, same sample ----
  # The protein file is a log ratio plus a fixed per-gene number. Each protein row is centred on its own median over all
  # 211 samples (tumour and normal together, so no group is involved) to give a true log ratio.
  cat("--- protein adjustment (D2, with amendment 4: protein rows centred on their median) ---\n")
  pmed <- apply(pm, 1, median, na.rm = TRUE)
  cat("Protein rows with no value at all (median undefined):", sum(is.na(pmed)), "\n")
  pmc <- sweep(pm, 1, pmed)
  smc <- apply(pmc, 2, median, na.rm = TRUE)
  cat(sprintf("Per-sample median of the centred protein matrix: %.3f to %.3f\n", min(smc), max(smc)))
  stopifnot(all(abs(smc) < 0.1))
  saveRDS(pmc, file.path(proc, "02_protein_centred.rds"))
  has <- info$has_protein
  adj <- m
  adj[has, ] <- m[has, , drop = FALSE] - pmc[info$prot_row[has], , drop = FALSE]
  adj[!has, ] <- NA_real_
  # Amendment 5: the glycoform data were median-normalised per sample over all glycoforms, but the proteins that carry glycosites
  # have their own per-sample shift (found in the second run: about -0.9 to +0.6 on shared cells). After subtraction each
  # sample's adjusted values are therefore centred on that sample's own median, as the Notebook did for the glycoform data.
  sma0 <- apply(adj, 2, median, na.rm = TRUE)
  cat(sprintf("Per-sample median of the adjusted matrix BEFORE centring (overall, no group split): %.3f to %.3f (sd %.3f)\n",
              min(sma0), max(sma0), sd(sma0)))
  adj <- sweep(adj, 2, sma0)
  sma <- apply(adj, 2, median, na.rm = TRUE)
  cat(sprintf("Per-sample median of the adjusted matrix AFTER centring: %.3f to %.3f\n", min(sma), max(sma)))
  stopifnot(all(abs(sma) < 0.05))
  write.table(data.frame(key = st$key, adjusted_sample_shift_removed = sma0), file.path(proc, "02_adjusted_sample_shifts.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Glycoform rows with a protein row:", fmt(sum(has)), "; without (unadjusted result only, flagged protein missing):", fmt(sum(!has)), "\n")
  cat("Non-missing cells: unadjusted", fmt(sum(!is.na(m))), "; adjusted", fmt(sum(!is.na(adj))),
      "(", pc(sum(!is.na(adj)), sum(!is.na(m))), "of the unadjusted cells )\n")
  cat("Rows with at least one adjusted value:", fmt(sum(rowSums(!is.na(adj)) > 0)), "; with at least one unadjusted value:", fmt(sum(rowSums(!is.na(m)) > 0)), "\n")
  # independent recomputation by gene name for random rows and all POSTN rows
  set.seed(20261021)
  chk <- unique(c(sample(nrow(m), 300), which(info$gene == "POSTN")))
  ok <- vapply(chk, function(i) {
    pidx <- match(info$gene[i], rownames(pm))
    e <- if (is.na(pidx)) rep(NA_real_, ncol(m)) else (m[i, ] - (pm[pidx, ] - median(pm[pidx, ], na.rm = TRUE))) - sma0
    identical(unname(adj[i, ]), unname(e))
  }, logical(1))
  cat("Independent recomputation by gene name (seed 20261021):", length(chk), "rows checked; all identical:", all(ok), "\n")
  stopifnot(all(ok), sum(!is.na(adj)) <= sum(!is.na(m)))
  saveRDS(adj, file.path(proc, "02_glyco_adjusted.rds"))

  # ---- D4: comparison groups ----
  cat("\n--- comparison groups (D4 and amendment 2) ---\n")
  tm <- st$type == "T"
  base <- list(
    TvN                = list(tm & st$has_pair, st$type == "N" & st$has_pair),
    EGFR               = list(tm & st$egfr %in% 1, tm & st$egfr %in% 0),
    KRAS               = list(tm & st$kras %in% 1, tm & st$kras %in% 0),
    C1_vs_rest         = list(tm & st$cluster %in% "C1", tm & st$cluster %in% c("C2", "C3", "C4")),
    C2_vs_rest         = list(tm & st$cluster %in% "C2", tm & st$cluster %in% c("C1", "C3", "C4")),
    C3_vs_rest         = list(tm & st$cluster %in% "C3", tm & st$cluster %in% c("C1", "C2", "C4")),
    C4_vs_rest         = list(tm & st$cluster %in% "C4", tm & st$cluster %in% c("C1", "C2", "C3")),
    STK11              = list(tm & st$stk11 %in% 1, tm & st$stk11 %in% 0),
    KEAP1              = list(tm & st$keap1 %in% 1, tm & st$keap1 %in% 0),
    Stage_I_vs_IIIII   = list(tm & st$stage_group %in% "I", tm & st$stage_group %in% c("II", "III")),
    C1_vs_rest_no11LU  = list(tm & !st$is_11LU & st$cluster %in% "C1", tm & !st$is_11LU & st$cluster %in% c("C2", "C3", "C4")))
  cmp <- base
  for (nm in setdiff(names(base), "TvN")) {          # sensitivity model: complete case on sex, smoking, purity
    cmp[[paste0(nm, "_cc")]] <- list(base[[nm]][[1]] & st$cc, base[[nm]][[2]] & st$cc)
  }
  cmp <- lapply(cmp, function(z) list(g1 = which(z[[1]]), g2 = which(z[[2]])))
  stopifnot(all(vapply(cmp, function(z) length(intersect(z$g1, z$g2)) == 0L, logical(1))))
  n12 <- t(vapply(cmp, function(z) c(length(z$g1), length(z$g2)), numeric(2)))
  exp_n <- rbind(TvN = c(101, 101), EGFR = c(38, 72), KRAS = c(33, 77), C1_vs_rest = c(31, 79), C2_vs_rest = c(13, 97),
                 C3_vs_rest = c(30, 80), C4_vs_rest = c(36, 74), STK11 = c(20, 90), KEAP1 = c(12, 98),
                 Stage_I_vs_IIIII = c(46, 30), C1_vs_rest_no11LU = c(27, 79))
  stopifnot(all(n12[rownames(exp_n), ] == exp_n))
  cat("Group sizes match the script 1 counts for all non-_cc comparisons.\n")
  print(data.frame(comparison = rownames(n12), n_group1 = n12[, 1], n_group2 = n12[, 2]), row.names = FALSE)
  grp <- matrix(NA_integer_, nrow(st), length(cmp), dimnames = list(st$key, names(cmp)))
  for (k in names(cmp)) { grp[cmp[[k]]$g1, k] <- 1L; grp[cmp[[k]]$g2, k] <- 2L }
  write.table(data.frame(key = st$key, grp, check.names = FALSE), file.path(proc, "02_comparison_groups.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")

  # ---- D3: missing-value flags, per comparison, unadjusted and adjusted ----
  cat("\n--- missing-value filter (D3): >=", MIN_FRAC * 100, "% of the group measured and >=", MIN_N, "values per group ---\n", sep = "")
  obs_u <- !is.na(m); obs_a <- !is.na(adj)
  pass_fn <- function(obs, g) { n <- rowSums(obs[, g, drop = FALSE]); n >= MIN_N & n >= MIN_FRAC * length(g) }
  flags <- data.frame(id = info$id, stringsAsFactors = FALSE)
  for (k in names(cmp)) {
    g1 <- cmp[[k]]$g1; g2 <- cmp[[k]]$g2
    flags[[paste0(k, "__pass_unadj")]] <- pass_fn(obs_u, g1) & pass_fn(obs_u, g2)
    flags[[paste0(k, "__pass_adj")]]   <- pass_fn(obs_a, g1) & pass_fn(obs_a, g2)
  }
  # paired design: number of complete pairs (recorded, not filtered, because D3 does not filter on it)
  tc <- which(tm & st$has_pair); nc <- match(paste0(st$participant[tc], ".N"), st$key)
  stopifnot(!anyNA(nc), length(tc) == 101L)
  flags$TvN__pairs_both_unadj <- rowSums(obs_u[, tc, drop = FALSE] & obs_u[, nc, drop = FALSE])
  flags$TvN__pairs_both_adj   <- rowSums(obs_a[, tc, drop = FALSE] & obs_a[, nc, drop = FALSE])
  saveRDS(flags, file.path(proc, "02_filter_flags.rds"))

  res <- data.frame(comparison = names(cmp),
    pass_unadj = vapply(names(cmp), function(k) sum(flags[[paste0(k, "__pass_unadj")]]), 0L),
    pass_adj   = vapply(names(cmp), function(k) sum(flags[[paste0(k, "__pass_adj")]]), 0L),
    unadj_only_no_protein_row = vapply(names(cmp), function(k) sum(flags[[paste0(k, "__pass_unadj")]] & !has), 0L),
    unadj_only_protein_row_adj_fails = vapply(names(cmp), function(k) sum(flags[[paste0(k, "__pass_unadj")]] & has & !flags[[paste0(k, "__pass_adj")]]), 0L),
    stringsAsFactors = FALSE)
  res$pct_unadj <- pc(res$pass_unadj, nrow(info)); res$pct_adj <- pc(res$pass_adj, nrow(info))
  cat("Glycoforms passing the filter per comparison (of", fmt(nrow(info)), "):\n")
  print(res, row.names = FALSE)
  cat("\nTvN complete pairs among glycoforms passing the TvN filter (counts only):\n")
  pu <- flags$TvN__pass_unadj; pa <- flags$TvN__pass_adj
  cat(sprintf("  unadjusted: min %d, median %d, max %d; passing rows with fewer than 5 complete pairs: %d\n",
              min(flags$TvN__pairs_both_unadj[pu]), as.integer(median(flags$TvN__pairs_both_unadj[pu])),
              max(flags$TvN__pairs_both_unadj[pu]), sum(flags$TvN__pairs_both_unadj[pu] < 5)))
  cat(sprintf("  adjusted:   min %d, median %d, max %d; passing rows with fewer than 5 complete pairs: %d\n",
              min(flags$TvN__pairs_both_adj[pa]), as.integer(median(flags$TvN__pairs_both_adj[pa])),
              max(flags$TvN__pairs_both_adj[pa]), sum(flags$TvN__pairs_both_adj[pa] < 5)))
  cat("\nSaved to", proc, ": 02_glyco_adjusted.rds, 02_comparison_groups.tsv, 02_filter_flags.rds\n")
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----

# ======================================================================================
# SECTION 3: site table (D1), POSTN 599 feasibility count, output file list
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/02_section3_site_table.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  cat("SglyLUAD_02_preprocess.R, section 3: site table, POSTN 599 feasibility count, output files\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

  proc <- file.path(root, "data/processed")
  fmt  <- function(x) format(x, big.mark = ",", scientific = FALSE)
  info  <- readRDS(file.path(proc, "02_glyco_info.rds"))
  flags <- readRDS(file.path(proc, "02_filter_flags.rds"))
  stopifnot(identical(flags$id, info$id))

  # ---- D1: glycoform to site map. One site = protein + gene + site number ----
  sid <- info$site_id
  one <- rep(1L, nrow(info))
  cnt <- cbind(n_glycoform  = one,
               n_fuc        = as.integer(info$fuc %in% 1:100),
               n_sia        = as.integer(info$sia %in% 1:100),
               n_fuc_only   = as.integer(info$gclass == "fuc_only"),
               n_fuc_sia    = as.integer(info$gclass == "fuc_sia"),
               n_with_protein_row = as.integer(info$has_protein))
  pass_cols <- grep("__pass_", names(flags), value = TRUE)
  pm_ <- as.matrix(flags[, pass_cols, drop = FALSE]) * 1L
  colnames(pm_) <- paste0("n_", sub("__pass_", "_", pass_cols))      # e.g. n_TvN_unadj, n_EGFR_adj
  agg <- rowsum(cbind(cnt, pm_), group = sid, reorder = FALSE)
  first <- match(rownames(agg), sid)
  site_tab <- data.frame(site_id = rownames(agg), protein = info$prot[first], gene = info$gene[first],
                         site = info$site[first], agg, check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
  stopifnot(nrow(site_tab) == length(unique(sid)), sum(site_tab$n_glycoform) == nrow(info))
  write.table(site_tab, file.path(proc, "02_site_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  saveRDS(site_tab, file.path(proc, "02_site_table.rds"))

  cat("--- site table ---\n")
  cat("Sites:", fmt(nrow(site_tab)), "; proteins:", fmt(length(unique(site_tab$protein))), "; genes:", fmt(length(unique(site_tab$gene))), "\n")
  cat(sprintf("Glycoforms per site: min %d, median %d, max %d; sites with a single glycoform: %s\n",
              min(site_tab$n_glycoform), as.integer(median(site_tab$n_glycoform)), max(site_tab$n_glycoform),
              fmt(sum(site_tab$n_glycoform == 1L))))
  cat("Sites with a protein row for at least one glycoform:", fmt(sum(site_tab$n_with_protein_row > 0)), "\n")
  cat("\nSites with at least one glycoform passing the filter (testable sites), per comparison:\n")
  nc <- grep("^n_.*_(unadj|adj)$", names(site_tab), value = TRUE)
  nc <- setdiff(nc, c("n_with_protein_row"))
  tt <- data.frame(column = nc, sites_with_ge1_glycoform = vapply(nc, function(k) sum(site_tab[[k]] > 0), 0L), row.names = NULL)
  print(tt, row.names = FALSE)

  # ---- POSTN 599: can positive control P1 be run? counts only, no values ----
  cat("\n--- POSTN site 599 feasibility for positive control P1 (counts only) ---\n")
  pi_ <- which(info$gene == "POSTN" & info$site == 599L)
  need <- pi_[info$gclass[pi_] %in% c("fuc_only", "fuc_sia")]
  cat("[assumed] fucosylated-only / fucosylated + sialylated read from F and S counts.\n")
  cat("POSTN 599 glycoforms:", length(pi_), "; in the two classes P1 needs:", length(need), "\n")
  cat("Of those, passing the tumour vs normal filter: unadjusted", sum(flags$TvN__pass_unadj[need]),
      "; adjusted", sum(flags$TvN__pass_adj[need]), "\n")
  if (sum(flags$TvN__pass_unadj[need]) == 0L) cat("NO P1-class POSTN 599 glycoform passes the filter: control P1 cannot be run as written. Report it.\n")

  # ---- output files ----
  cat("\n--- files in data/processed written by this script ---\n")
  ff <- list.files(proc, pattern = "^02_", full.names = TRUE)
  print(data.frame(file = basename(ff), MB = round(file.size(ff) / 1e6, 1), md5 = unname(tools::md5sum(ff))), row.names = FALSE)
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----
