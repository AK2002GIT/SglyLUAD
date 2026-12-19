# SglyLUAD_01_structure_check.R
# SglyLUAD (CPTAC LUAD site-level N-glycoproteomics, B + C)
# Written 2026-10-21. Finished scripts are never modified; new work takes the next free number.
# Job: structure check only. Shapes, column names, classes, missing-value counts, sample matching,
#      POSTN row check, purity column check. No glycoform values, no fold changes, no p-values are printed.
# Sections (each starts from the saved files and can be run alone):
#   1 glycoform files (md5, shapes, row names, POSTN row check)
#   2 Table S1 (columns, purity, subgroup columns, sample key)
#   3 matching across files (samples, pairs, raw vs cleaned, glycoform genes vs protein matrix)
# Logs: results/logs/01_section<k>_<name>.txt
# Marked [assumed] = written without a cited source, guarded by a check in the code.

# ======================================================================================
# SECTION 1: glycoform files
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/01_section1_glycoform_files.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  cat("SglyLUAD_01_structure_check.R, section 1: glycoform files\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("R:", R.version.string, "\n\n")

  raw_dir <- file.path(root, "data/raw")
  dd      <- file.path(raw_dir, "LUAD_P_PDC000149/LUAD_P_PDC000149")
  f_clean <- file.path(dd, "LUAD_P_nglycoform-glycosite_matrix-log2_ratios-MD_norm_GPNB_cleaned.tsv")
  f_raw   <- file.path(dd, "nglycoform-glycosite_matrix-log2_ratios-MD_norm.tsv")
  f_prot  <- file.path(dd, "LUAD_P_proteomics_gene_abundance_log2_reference_intensity_normalized_GPNB_cleaned.tsv")
  fmt     <- function(x) format(x, big.mark = ",", scientific = FALSE)
  hdr_of  <- function(p) gsub("\"", "", strsplit(readLines(p, n = 1L), "\t", fixed = TRUE)[[1]], fixed = TRUE)

  # ---- md5 of hand-downloaded inputs, expected values ----
  cat("--- md5 of hand-downloaded inputs (expected values) ---\n")
  md5_expected <- c("LUAD_P_PDC000149.zip"       = "8d29ffce58d8dacd8307df31c931b61c",
                    "pre-computed.zip"            = "cb3e599751b267cd4394e85f50e0d692",
                    "Gillette2020_TableS1.xlsx"   = "1f09ac22b21744499749c768cc5f24e7")
  md5_obs <- unname(tools::md5sum(file.path(raw_dir, names(md5_expected))))
  print(data.frame(file = names(md5_expected), observed = md5_obs,
                   expected = unname(md5_expected), match = md5_obs == unname(md5_expected)),
        row.names = FALSE)
  if (!all(md5_obs == unname(md5_expected))) cat("WARNING: at least one md5 differs from the expected value\n")
  cat("\nmd5 of the unzipped tsv files used here (recorded now for later scripts):\n")
  tsv_files <- c(f_clean, f_raw, f_prot)
  print(data.frame(file = basename(tsv_files), md5 = unname(tools::md5sum(tsv_files))), row.names = FALSE)

  # ---- reader: pilot read of 1,000 rows to check classes, then full read ----
  read_matrix <- function(path, n_key) {
    hdr   <- hdr_of(path)
    nas   <- c("", "NA", "NaN")
    pilot <- read.delim(path, nrows = 1000, check.names = FALSE, quote = "", comment.char = "",
                        na.strings = nas, stringsAsFactors = FALSE)
    cls   <- vapply(pilot, function(z) class(z)[1], character(1))
    cat("  Pilot (first 1,000 rows) classes of key columns:", paste(cls[seq_len(n_key)], collapse = ", "), "\n")
    cat("  Pilot classes of sample columns:\n")
    print(table(cls[-seq_len(n_key)]))
    if (any(!(cls[-seq_len(n_key)] %in% c("numeric", "integer", "logical"))))
      stop("A sample column is not numeric in the pilot read: ", path)
    x <- read.delim(path, check.names = FALSE, quote = "", comment.char = "", na.strings = nas,
                    colClasses = c(rep("character", n_key), rep("numeric", length(hdr) - n_key)),
                    stringsAsFactors = FALSE)
    stopifnot(identical(names(x), hdr))
    x
  }

  # ---- cleaned glycoform matrix ----
  cat("\n--- cleaned glycoform matrix ---\n")
  g <- read_matrix(f_clean, 1L)
  cat("Rows:", fmt(nrow(g)), "; columns:", ncol(g), "(1 key +", ncol(g) - 1L, "sample columns)\n")
  cat("Key column name:", names(g)[1], "\n")
  cat("First 3 and last 3 column names:", paste(head(names(g), 3), collapse = " | "), " ... ",
      paste(tail(names(g), 3), collapse = " | "), "\n")
  ids <- g[[1]]
  gs  <- names(g)[-1]
  cat("Duplicated column names:", sum(duplicated(names(g))), "; duplicated row IDs:", sum(duplicated(ids)),
      "; empty row IDs:", sum(is.na(ids) | ids == ""), "\n")
  ok_name <- grepl("^C3[LN]-[0-9]{5}\\.[TN]$", gs)
  cat("Sample names matching C3x-nnnnn.T or .N:", sum(ok_name), "of", length(gs), "\n")
  if (any(!ok_name)) cat("  not matching:", paste(gs[!ok_name], collapse = ", "), "\n")
  st <- sub("^.*\\.", "", gs)
  cat("Tumour (.T) and normal (.N) sample columns:\n"); print(table(st))

  m <- data.matrix(g[, -1, drop = FALSE])
  rm(g); invisible(gc())
  na_cell <- is.na(m)
  cat("\nMissing values (NA or NaN in the file are both counted as NA)\n")
  cat("Cells:", fmt(length(m)), "; NA:", fmt(sum(na_cell)), sprintf("(%.1f%%)\n", 100 * mean(na_cell)))
  cat("Infinite values:", sum(is.infinite(m)), "\n")
  na_col <- colMeans(na_cell)
  for (grp in c("T", "N")) {
    v <- na_col[st == grp]
    cat(sprintf("NA fraction per %s sample column: min %.3f, median %.3f, max %.3f (n = %d)\n",
                grp, min(v), median(v), max(v), length(v)))
  }
  na_row <- rowSums(na_cell)
  cat("Rows entirely NA:", sum(na_row == ncol(m)), "; rows with no NA:", sum(na_row == 0), "\n")

  # ---- row IDs ----
  cat("\n--- row IDs (protein_gene_site_glycan) ---\n")
  parts <- strsplit(ids, "_", fixed = TRUE)
  np    <- lengths(parts)
  cat("Number of '_'-separated fields per row ID:\n"); print(table(np))
  if (any(np != 4L)) { cat("Examples with a different count:\n"); print(head(ids[np != 4L], 10)) }
  ok4  <- np == 4L
  px   <- data.frame(id = ids[ok4],
                     prot = vapply(parts[ok4], `[`, character(1), 1L),
                     gene = vapply(parts[ok4], `[`, character(1), 2L),
                     site = vapply(parts[ok4], `[`, character(1), 3L),
                     glyc = vapply(parts[ok4], `[`, character(1), 4L),
                     row  = which(ok4), stringsAsFactors = FALSE)
  px$site_int <- suppressWarnings(as.integer(px$site))
  rx <- "^N([0-9]+)H([0-9]+)F([0-9]+)S([0-9]+)G([0-9]+)$"
  glyc_ok <- grepl(rx, px$glyc)
  px$fuc <- ifelse(glyc_ok, as.integer(sub(rx, "\\3", px$glyc)), NA_integer_)
  px$sia <- ifelse(glyc_ok, as.integer(sub(rx, "\\4", px$glyc)), NA_integer_)
  cat("Unique protein IDs:", fmt(length(unique(px$prot))), "; unique genes:", fmt(length(unique(px$gene))),
      "; unique protein+site:", fmt(length(unique(paste(px$prot, px$site)))), "\n")
  cat("ENSP field matching ENSP + 11 digits:", sum(grepl("^ENSP[0-9]{11}$", px$prot)), "of", nrow(px), "\n")
  cat("Site field not an integer:", sum(is.na(px$site_int)), "\n")
  cat("Glycan field matching N#H#F#S#G#:", sum(glyc_ok), "of", nrow(px), "\n")
  if (any(!glyc_ok)) { cat("Examples that do not match:\n"); print(head(unique(px$glyc[!glyc_ok]), 10)) }

  # ---- raw glycoform matrix: first 3 columns only, sample columns from the header ----
  cat("\n--- raw glycoform matrix (first 3 columns read; sample columns from the header) ---\n")
  rh <- hdr_of(f_raw)
  cat("Columns:", length(rh), "; first 3 names:", paste(rh[1:3], collapse = " | "), "\n")
  r3 <- read.delim(f_raw, check.names = FALSE, quote = "", comment.char = "", na.strings = c("", "NA"),
                   colClasses = c(rep("character", 3), rep("NULL", length(rh) - 3)), stringsAsFactors = FALSE)
  stopifnot(identical(names(r3), rh[1:3]))
  cat("Rows:", fmt(nrow(r3)), "\n")
  cat("Raw row IDs identical to cleaned row IDs (same order):", identical(r3[[1]], ids),
      "; same set:", setequal(r3[[1]], ids), "\n")
  cat("Rows with empty", rh[2], ":", sum(is.na(r3[[2]])), "; with empty", rh[3], ":", sum(is.na(r3[[3]])), "\n")
  cat("Example", rh[2], "entries (peptide text, 3 rows):\n"); print(head(r3[[2]], 3))
  cat("Example", rh[3], "entries (3 rows):\n"); print(head(r3[[3]], 3))

  # ---- POSTN row check (positive control P1) ----
  cat("\n--- POSTN row check (positive control P1) ---\n")
  cat("[assumed] F = fucose count and S = sialic acid count in the glycan field; confirm in the Notebook paper.\n")
  po <- px[px$gene == "POSTN", ]
  cat("POSTN glycoform rows:", nrow(po), "; protein IDs:", paste(unique(po$prot), collapse = ", "), "\n")
  cat("POSTN sites present (site number: number of glycoform rows):\n"); print(table(po$site_int))
  p599 <- po[!is.na(po$site_int) & po$site_int == 599L, ]
  cat("POSTN rows at site 599:", nrow(p599), "\n")
  if (nrow(p599) > 0) {
    p599$class <- ifelse(p599$fuc > 0 & p599$sia == 0, "fucosylated-only",
                  ifelse(p599$fuc > 0 & p599$sia > 0, "fucosylated+sialylated", "other"))
    is_t <- st == "T"; is_n <- st == "N"
    p599$n_T_measured <- vapply(p599$row, function(i) sum(!na_cell[i, is_t]), 0L)
    p599$n_N_measured <- vapply(p599$row, function(i) sum(!na_cell[i, is_n]), 0L)
    j <- match(p599$id, r3[[1]])
    p599$raw_peptide <- r3[[2]][j]
    p599$raw_accession <- r3[[3]][j]
    print(p599[, c("id", "class", "n_T_measured", "n_N_measured", "raw_peptide", "raw_accession")], row.names = FALSE)
    cat("Rows at 599 in the two classes the control needs (fucosylated-only or fucosylated+sialylated):",
        sum(p599$class != "other"), "\n")
  } else {
    cat("No POSTN row at site 599: control P1 cannot be run as written. Report it.\n")
  }
  cat("\n# ---- END OF SECTION 1 ----\n")
}, error = function(e) {
  cat("\nERROR in section 1:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 1 ----

# ======================================================================================
# SECTION 2: Table S1 (Gillette et al. 2020), sheet Annotions_S1A
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/01_section2_tableS1.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  cat("SglyLUAD_01_structure_check.R, section 2: Table S1\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

  raw_dir <- file.path(root, "data/raw")
  dd      <- file.path(raw_dir, "LUAD_P_PDC000149/LUAD_P_PDC000149")
  f_clean <- file.path(dd, "LUAD_P_nglycoform-glycosite_matrix-log2_ratios-MD_norm_GPNB_cleaned.tsv")
  f_s1    <- file.path(raw_dir, "Gillette2020_TableS1.xlsx")
  hdr_of  <- function(p) gsub("\"", "", strsplit(readLines(p, n = 1L), "\t", fixed = TRUE)[[1]], fixed = TRUE)

  cat("md5 of Table S1:", unname(tools::md5sum(f_s1)), "(expected 1f09ac22b21744499749c768cc5f24e7)\n")
  if (!requireNamespace("readxl", quietly = TRUE))
    stop("Package readxl is not installed. In the R console run: install.packages(\"readxl\")")
  cat("readxl version:", as.character(packageVersion("readxl")), "\n")
  cat("read_excel arguments:", paste(names(formals(readxl::read_excel)), collapse = ", "), "\n")
  cat("Sheets:", paste(readxl::excel_sheets(f_s1), collapse = " | "), "\n\n")

  s1 <- as.data.frame(readxl::read_excel(f_s1, sheet = "Annotions_S1A", guess_max = 5000))
  cat("Rows:", nrow(s1), "; columns:", ncol(s1), "\n")
  nm <- names(s1)
  cat("Auto-named empty columns (names starting with ...):", sum(grepl("^\\.\\.\\.[0-9]+$", nm)), "\n")
  cat("\nColumn, class as read, number of NA:\n")
  print(data.frame(column = nm,
                   class = unname(vapply(s1, function(z) class(z)[1], character(1))),
                   n_NA  = unname(vapply(s1, function(z) sum(is.na(z)), 0L))), row.names = FALSE)

  genes <- c("EGFR", "KRAS", "STK11", "KEAP1")
  req <- c("Sample.ID", "Participant", "Type", "QC.status", "Stage", "Gender", "Smoking.Status",
           "NMF.consensus", "Tumor.Purity.byESTIMATE.RNAseq", "TSNet Purity",
           paste0(genes, ".mutation"), paste0(genes, ".mutation.status"))
  cat("\nColumns the analysis plan needs that are missing:", if (all(req %in% nm)) "none" else paste(setdiff(req, nm), collapse = ", "), "\n")
  stopifnot(all(req %in% nm))

  # ---- sample key: Participant + Type -> C3x-nnnnn.T / .N, the form used in the glycoform file ----
  cat("\nType values (all rows):\n"); print(table(s1$Type, useNA = "ifany"))
  cat("QC.status values (all rows):\n"); print(table(s1$QC.status, useNA = "ifany"))
  s1$key <- paste0(s1$Participant, ifelse(s1$Type == "Tumor", ".T", ifelse(s1$Type == "NAT", ".N", NA)))
  s1$key[grepl("NA$", s1$key)] <- NA
  cat("Rows without a usable key (Type not Tumor or NAT):", sum(is.na(s1$key)), "\n")
  if (any(is.na(s1$key))) { cat("  Sample.ID of those rows:", paste(head(s1$Sample.ID[is.na(s1$key)], 20), collapse = ", "), "\n") }
  dk <- unique(s1$key[!is.na(s1$key) & duplicated(s1$key)])
  cat("Keys occurring more than once in S1:", length(dk), "\n")
  for (k in head(dk, 10)) {
    r <- s1[which(s1$key == k), ]
    dif <- names(r)[vapply(r, function(z) length(unique(as.character(z))) > 1, logical(1))]
    cat("  ", k, ": Sample.ID =", paste(r$Sample.ID, collapse = " / "), "; columns that differ:", paste(dif, collapse = ", "), "\n")
  }

  # ---- match to the 211 samples of the cleaned glycoform file ----
  gs <- hdr_of(f_clean)[-1]
  mi <- match(gs, s1$key)
  cat("\nGlycoform samples:", length(gs), "; matched to an S1 row:", sum(!is.na(mi)), "; unmatched:", sum(is.na(mi)), "\n")
  if (any(is.na(mi))) cat("  unmatched:", paste(gs[is.na(mi)], collapse = ", "), "\n")
  in_g <- s1$key %in% gs
  cat("S1 rows by Type and whether the sample is in the glycoform file:\n"); print(table(Type = s1$Type, in_glyco_file = in_g, useNA = "ifany"))
  s1g <- s1[mi[!is.na(mi)], ]
  cat("QC.status of the matched samples:\n"); print(table(s1g$QC.status, useNA = "ifany"))

  tum <- s1g[s1g$Type == "Tumor", , drop = FALSE]
  nat <- s1g[s1g$Type == "NAT", , drop = FALSE]
  cat("\nMatched tumour rows:", nrow(tum), "; unique tumour participants:", length(unique(tum$Participant)), "\n")
  cat("Matched normal rows:", nrow(nat), "; unique normal participants:", length(unique(nat$Participant)), "\n")
  tum <- tum[!duplicated(tum$Participant), , drop = FALSE]
  cat("All counts below are per unique tumour (n =", nrow(tum), ")\n")

  cat("\n--- purity columns (the analysis plan marks the purity column [confirm]) ---\n")
  for (pc in c("Tumor.Purity.byESTIMATE.RNAseq", "TSNet Purity")) {
    cat(pc, ": class", class(tum[[pc]])[1],
        "; filled in tumours:", sum(!is.na(tum[[pc]])), "of", nrow(tum),
        "; numeric-readable in tumours:", sum(!is.na(suppressWarnings(as.numeric(tum[[pc]])))),
        "; filled in matched normals:", sum(!is.na(nat[[pc]])), "of", nrow(nat), "\n")
  }

  cat("\n--- subgroup columns, per unique tumour ---\n")
  for (gn in genes) {
    sc <- paste0(gn, ".mutation.status"); mc <- paste0(gn, ".mutation")
    filled <- !is.na(tum[[mc]]) & nzchar(trimws(as.character(tum[[mc]])))
    cat("\n", gn, ": ", sc, " values\n", sep = ""); print(table(status = tum[[sc]], useNA = "ifany"))
    cat(gn, ": status against whether ", mc, " is filled\n", sep = ""); print(table(status = tum[[sc]], mutation_filled = filled, useNA = "ifany"))
  }
  cat("\nNMF.consensus (clusters):\n"); print(table(tum$NMF.consensus, useNA = "ifany"))
  cat("Stage:\n"); print(table(tum$Stage, useNA = "ifany"))
  cat("Gender:\n"); print(table(tum$Gender, useNA = "ifany"))
  cat("Smoking.Status:\n"); print(table(tum$Smoking.Status, useNA = "ifany"))
  cat("\n# ---- END OF SECTION 2 ----\n")
}, error = function(e) {
  cat("\nERROR in section 2:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 2 ----

# ======================================================================================
# SECTION 3: matching across files
# ======================================================================================
root <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
dir.create(file.path(root, "results/logs"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(root, "results/logs/01_section3_matching.txt"), split = TRUE)
tryCatch({
  options(warn = 1)
  cat("SglyLUAD_01_structure_check.R, section 3: matching across files\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

  dd      <- file.path(root, "data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149")
  f_clean <- file.path(dd, "LUAD_P_nglycoform-glycosite_matrix-log2_ratios-MD_norm_GPNB_cleaned.tsv")
  f_raw   <- file.path(dd, "nglycoform-glycosite_matrix-log2_ratios-MD_norm.tsv")
  f_prot  <- file.path(dd, "LUAD_P_proteomics_gene_abundance_log2_reference_intensity_normalized_GPNB_cleaned.tsv")
  fmt     <- function(x) format(x, big.mark = ",", scientific = FALSE)
  hdr_of  <- function(p) gsub("\"", "", strsplit(readLines(p, n = 1L), "\t", fixed = TRUE)[[1]], fixed = TRUE)

  gs <- hdr_of(f_clean)[-1]
  ps <- hdr_of(f_prot)[-1]
  cat("--- samples: glycoform (cleaned) against protein matrix ---\n")
  cat("Glycoform sample columns:", length(gs), "; protein sample columns:", length(ps), "\n")
  cat("Same names in the same order:", identical(gs, ps), "; same set:", setequal(gs, ps), "\n")
  if (!setequal(gs, ps)) {
    cat("  only in glycoform:", paste(setdiff(gs, ps), collapse = ", "), "\n")
    cat("  only in protein:", paste(setdiff(ps, gs), collapse = ", "), "\n")
  }

  cat("\n--- tumour and normal pairs in the cleaned glycoform file ---\n")
  part <- sub("\\.[TN]$", "", gs); typ <- sub("^.*\\.", "", gs)
  tt <- table(factor(part, levels = unique(part)), factor(typ, levels = c("T", "N")))
  cat("Participants:", nrow(tt), "\n")
  cat("With tumour and normal (pairs for the paired test):", sum(tt[, "T"] > 0 & tt[, "N"] > 0), "\n")
  cat("Tumour only:", sum(tt[, "T"] > 0 & tt[, "N"] == 0), "; normal only:", sum(tt[, "T"] == 0 & tt[, "N"] > 0), "\n")
  cat("Tumour-only participants:", paste(rownames(tt)[tt[, "T"] > 0 & tt[, "N"] == 0], collapse = ", "), "\n")
  cat("Normal-only participants:", paste(rownames(tt)[tt[, "T"] == 0 & tt[, "N"] > 0], collapse = ", "), "\n")

  cat("\n--- raw file sample columns against the cleaned file ---\n")
  rs <- hdr_of(f_raw)[-(1:3)]
  rx_raw <- "^(C3[LN]-[0-9]{5})_([TN])_([0-9]+)$"
  is_s <- grepl(rx_raw, rs)
  cat("Raw columns after the 3 key columns:", length(rs), "; tumour/normal sample-like:", sum(is_s), "; others:", sum(!is_s), "\n")
  cat("Other columns grouped by name (plex number removed):\n"); print(table(sub("_?[0-9]+$", "", rs[!is_s])))
  rk    <- sub(rx_raw, "\\1.\\2", rs[is_s])
  rplex <- sub(rx_raw, "\\3", rs[is_s])
  cat("Raw tumour columns:", sum(grepl("\\.T$", rk)), "; raw normal columns:", sum(grepl("\\.N$", rk)), "\n")
  dupk <- unique(rk[duplicated(rk)])
  cat("Participant+type measured more than once in raw:", length(dupk), "\n")
  for (k in dupk) cat("  ", k, "in plexes", paste(rplex[rk == k], collapse = ", "), "; kept in cleaned file:", k %in% gs, "\n")
  cat("In raw but not in cleaned:", paste(setdiff(rk, gs), collapse = ", "), "\n")
  cat("In cleaned but not in raw:", paste(setdiff(gs, rk), collapse = ", "), "\n")

  cat("\n--- protein matrix ---\n")
  nas <- c("", "NA", "NaN")
  pilot <- read.delim(f_prot, nrows = 1000, check.names = FALSE, quote = "", comment.char = "", na.strings = nas, stringsAsFactors = FALSE)
  pcls <- vapply(pilot, function(z) class(z)[1], character(1))
  cat("Pilot classes of sample columns:\n"); print(table(pcls[-1]))
  if (any(!(pcls[-1] %in% c("numeric", "integer", "logical")))) stop("A protein sample column is not numeric in the pilot read")
  prot <- read.delim(f_prot, check.names = FALSE, quote = "", comment.char = "", na.strings = nas,
                     colClasses = c("character", rep("numeric", length(ps))), stringsAsFactors = FALSE)
  stopifnot(identical(names(prot), c(names(prot)[1], ps)))
  pg <- prot[[1]]
  pm <- data.matrix(prot[, -1, drop = FALSE])
  rm(prot); invisible(gc())
  cat("Rows:", fmt(nrow(pm)), "; sample columns:", ncol(pm), "; key column name:", hdr_of(f_prot)[1], "\n")
  cat("Duplicated gene names:", sum(duplicated(pg)), "; empty gene names:", sum(is.na(pg) | pg == ""), "\n")
  cat("Infinite values:", sum(is.infinite(pm)), "; NA fraction overall:", sprintf("%.3f", mean(is.na(pm))), "\n")
  meas <- rowMeans(!is.na(pm))
  cat("Rows measured in at least 50% of samples:", fmt(sum(meas >= 0.5)), "of", fmt(length(meas)), "\n")

  cat("\n--- glycoform genes against the protein matrix ---\n")
  ids <- read.delim(f_clean, check.names = FALSE, quote = "", comment.char = "",
                    colClasses = c("character", rep("NULL", length(gs))), stringsAsFactors = FALSE)[[1]]
  parts <- strsplit(ids, "_", fixed = TRUE)
  ok4 <- lengths(parts) == 4L
  gene <- vapply(parts[ok4], `[`, character(1), 2L)
  ug <- unique(gene)
  cat("Glycoform rows with a 4-field ID:", fmt(sum(ok4)), "of", fmt(length(ids)), "\n")
  cat("Glycoform genes:", fmt(length(ug)), "; found among protein row names:", fmt(sum(ug %in% pg)),
      "; not found:", fmt(sum(!(ug %in% pg))), "\n")
  cat("Glycoform rows whose gene is in the protein matrix:", fmt(sum(gene %in% pg)), "of", fmt(length(gene)),
      sprintf("(%.1f%%)\n", 100 * mean(gene %in% pg)))
  cat("Glycoform rows whose protein is measured in >= 50% of samples:", fmt(sum(gene %in% pg[meas >= 0.5])),
      sprintf("(%.1f%%)\n", 100 * mean(gene %in% pg[meas >= 0.5])))
  cat("Examples of glycoform genes not found (up to 15):", paste(head(ug[!(ug %in% pg)], 15), collapse = ", "), "\n")
  cat("\n# ---- END OF SECTION 3 ----\n")
}, error = function(e) {
  cat("\nERROR in section 3:", conditionMessage(e), "\n")
}, finally = {
  sink()
})
# ---- END OF SECTION 3 ----
