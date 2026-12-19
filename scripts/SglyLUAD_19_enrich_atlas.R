# SglyLUAD_19_enrich_atlas.R  (SglyLUAD, script 19)
# SglyLUAD. Written 2026-10-29. Functions are in SglyLUAD_19_helpers.R (same folder).
# One command runs everything:  source("scripts/SglyLUAD_19_enrich_atlas.R")
# Logs:   results\logs\19_section1_checks_controls.txt, 19_section2_results.txt
# Tables: results\tables\19_*.tsv ; gate and verdicts: data\processed\19_section1_ok.txt, 19_controls_verdict.txt, 19_results_verdict.txt
#
#
# PRESPEC-START
# PRE-SPECIFICATION for SglyLUAD_19_enrich_atlas.R (2026-10-29). Fixed 2026-10-29: all four decisions as listed (Fisher + size-adjusted test,
# shortlist RSA >= 0.25 and pLDDT >= 70, atlas = SURFY surface + extracellular Asn + up in protein-adjusted and unadjusted data, Re-Glyco by the web tool). Written before any enrichment,
# shortlist or atlas result was computed or read; only file structures, column names, label strings (no counts) and md5 values were looked at. Added after the primary
# analysis; it changes no B or C label.
# 0. Inputs (md5 checked, the script stops on a mismatch): 04_TvN_glycoform_run1.tsv (protein-adjusted and unadjusted tumour vs normal, label_adj/logFC_adj/logFC_unadj; labels
#    Changed_up, Changed_down, Equivalent, Inconclusive; tested = label and logFC present); 13_W_glyco_TvN_run1.tsv (within-site W, reference B, label_B/logFC_B); 05_SG_glyco_<EGFR, KRAS,
#    C1..C4>_run1.tsv (main models; label_adj); 06_site_structure_features.tsv (UniProt accession and position, RSA, pLDDT); SqnPAN UniProt streams (Glycosylation, Topological domain,
#    entry names, lengths); N-GlycositeAtlas HumanAll.xlsx; SURFY table_S3_surfaceome.xlsx and surfaceome_ids.txt (Bausch-Fluck 2018, PMID 30373828); goa_human.gaf.gz and go-basic.obo (GO);
#    UniProt2Reactome_All_Levels.txt (Reactome). The last three were downloaded on 2026-10-29 (md5 and release dates are recorded in the log).
# 1. Gene-level sets for part 1. A gene is flagged if it has at least one Changed glycoform in the comparison; the background of a set is every gene with at least one tested glycoform in
#    that comparison and an annotation (the tested glycoproteins, not the genome). Sets: TvN_adj_any (Changed_up or Changed_down, protein-adjusted), TvN_adj_up, TvN_adj_down, TvN_W_any
#    (within-site, reference B), and the six primary subgroup comparisons (EGFR, KRAS, C1 to C4; main model; Changed either direction), descriptive. A set is tested only if it has
#    >= 15 flagged genes with an accession. The unit is the gene because GO and Reactome annotate proteins; the site-level shortlist is separate (point 5).
#    Gene symbol -> UniProt accession: the single accession of the gene's mapped sites in table 06; else the single UniProt entry with that primary gene name; others are dropped and counted.
# 2. Annotation: GO from goa_human.gaf.gz (all evidence codes, qualifier NOT excluded) propagated up the is_a edges of go-basic.obo (obsolete terms dropped), split into BP, MF and CC;
#    Reactome from UniProt2Reactome_All_Levels.txt (Homo sapiens, pathways at all levels). Four families: GO_BP, GO_MF, GO_CC, Reactome. A term is tested if it has 10 to 500 genes in the
#    set's background (genes without any annotation in the family leave that family's background). BH inside each set x family.
# 3. Test. (a) Fisher: one-sided exact over-representation (hypergeometric). (b) Size-adjusted: one-sided Mantel-Haenszel test over five strata of the number of tested glycoforms of the
#    gene in that comparison (1 | 2-3 | 4-7 | 8-15 | >= 16; genes with many glycoforms are flagged more easily), normal approximation with continuity correction. Term labels:
#    Enriched = both BH < 0.05, both odds ratios > 1 and >= 3 flagged genes in the term; Fisher_only_size_not_supported = Fisher BH < 0.05 (OR > 1) without Enriched; otherwise
#    Not_enriched, which reads Not_enriched_test_not_sensitive when the planted-term recovery of that set and size class (control C2) is below 0.80. Size classes: small 10-30,
#    medium 31-100, large 101-500 genes. If the null control C1 fails, Enriched reads Enriched_null_check_FAILED. Odds ratios use +0.5 (Fisher) and the Mantel-Haenszel estimate.
# 4. Controls (section 1, before any real enrichment is computed; two seed sets, set A decides, set B shows seed stability).
#    C1 null: 200 repeats per set; flags drawn independently from the real per-stratum flag rates (no term effect); share of (set, repeat) units with >= 1 Enriched term, pooled over sets,
#       must be <= 0.07. The share with >= 1 Fisher-only call is reported. Limit: real flags are correlated within complexes and pathways, which this null does not model.
#    C2 planted power: in each repeat one random term of a size class gets its flag odds multiplied by 3, other genes keep the null rates; 50 repeats per set x family x size class (200 per
#       set x class); recovery = that term Enriched. Reported per set and class; recovery < 0.80 makes Not_enriched in that class "test_not_sensitive" (small terms will usually be).
#    Determinism: the first 5 null repeats of the first set are rerun and must be identical. Section 2 computes all results twice and requires identical content md5.
# 5. Shortlist (part 2; descriptive, no test). Universe = sites tested on the protein-adjusted matrix (table 04). Changed site = >= 1 Changed glycoform (direction up, down or mixed,
#    top glycoform = largest |log2FC|). Structurally accessible = mapped to UniProt, AlphaFold relative exposure >= 0.25 and pLDDT >= 70 (fragment models flagged). Known = UniProt CARBOHYD
#    "N-linked" at that accession and position (experimental if the evidence contains ECO:0000269) or N-GlycositeAtlas entry. Status: Known_UniProt_experimental; Known_atlas_not_UniProt_
#    experimental; Annotated_UniProt_not_experimental_only; New (none of them); Unmapped_to_UniProt. Shortlist = changed and accessible. Counts by status are reported.
# 6. Atlas (part 3; descriptive ranking). Candidate glycoforms: Changed_up after protein adjustment (04) AND logFC_unadj > 0. Protein is SURFY "surface" (2,886 proteins; the ids file
#    must agree); the Asn (UniProt position of table 06) lies in an NC (non-cytoplasmic) segment of the SURFY topology, used only if the SURFY length equals the UniProt length. UniProt
#    "Topological domain" is shown beside it (Cytoplasmic vs other). Tier 1 = also Changed_up within the site (13, reference B); Tier 2 = protein-adjusted only. Site rank = tier, then
#    protein-adjusted log2FC of the site's best glycoform (descending), then FDR, then gene. Re-Glyco picks = the first 10 ranked sites that are structurally accessible (point 5).
#    The Re-Glyco input sheet (UniProt ID, Asn position, observed composition, plain-language description, empty GlyTouCan column) is filled by hand in the browser: Re-Glyco takes a
#    GlyTouCan ID, and a composition does not fix a structure (isomers). Descriptive extra: is the surfaceome over-represented among the flagged genes (same Fisher + size-adjusted test)?
#    Controls: A1 known surface receptors (EGFR, MET, ERBB2, ITGB1, ITGA5, CD44, EPCAM, BSG, TFRC, ICAM1, CDH1; list from general knowledge, not from a cited source) that are among the tested genes must be
#    >= 80% labelled surface (needs >= 5 present, else UNTESTABLE); A2 among all mapped observed sites on surface proteins with a usable SURFY topology, >= 90% lie in NC segments (a site
#    mapping and topology consistency check); A3 agreement of SURFY and UniProt topology (reported). If A1 or A2 FAILS, atlas ranks carry the suffix _control_FAILED in the log and the
#    column atlas_control.
# 7. Seeds: null A 25600000 + 1000 x set + repeat, planted A 25700000 + 1000 x set + k, null B 25800000, planted B 25900000 (same pattern); overlap check in the code; next free base 26000000.
# 8. Outputs: results\tables\19_enrich_run1.tsv (all tested terms), 19_enrich_summary_run1.tsv, 19_flags_run1.tsv, 19_shortlist_run1.tsv, 19_atlas_glycoforms_run1.tsv,
#    19_atlas_sites_run1.tsv, 19_reglyco_input_run1.tsv, 19_surface_enrich_run1.tsv, 19_controls_null_run1.tsv, 19_controls_power_run1.tsv, 19_controls_atlas_run1.tsv.
# 9. Limits to state in the text: tumour vs normal lung only (no other normal tissues, so "tumour-specific" is not shown); SURFY is a prediction; phospho-enriched data; compositions do
#    not fix glycan structure; enrichment is gene-level and gene sets overlap (many terms report the same genes).
# PRESPEC-END

ROOT19 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e }); P2ROOT19 <- Sys.getenv("SQNPAN_ROOT", file.path(dirname(ROOT19), "SqnPAN"))
PROC19 <- file.path(ROOT19, "data/processed"); TBL19 <- file.path(ROOT19, "results/tables"); LOG19 <- file.path(ROOT19, "results/logs"); RAW19 <- file.path(ROOT19, "data/raw")
dir.create(LOG19, showWarnings = FALSE, recursive = TRUE); dir.create(TBL19, showWarnings = FALSE, recursive = TRUE)
OK1_19 <- file.path(PROC19, "19_section1_ok.txt"); FVER19 <- file.path(PROC19, "19_controls_verdict.txt"); FRES19 <- file.path(PROC19, "19_results_verdict.txt")

F19 <- c(t04 = file.path(TBL19, "04_TvN_glycoform_run1.tsv"), w13 = file.path(TBL19, "13_W_glyco_TvN_run1.tsv"), f06 = file.path(PROC19, "06_site_structure_features.tsv"),
         surfy = file.path(RAW19, "table_S3_surfaceome.xlsx"), surfy_ids = file.path(RAW19, "surfaceome_ids.txt"),
         gaf = file.path(RAW19, "goa_human.gaf.gz"), obo = file.path(RAW19, "go-basic.obo"), rx = file.path(RAW19, "UniProt2Reactome_All_Levels.txt"),
         up = file.path(P2ROOT19, "data/raw/Uniprot/stream.gz"), upf = file.path(P2ROOT19, "data/raw/Uniprot/uniprot_2026_03_features_stream.gz"),
         atlas = file.path(P2ROOT19, "data/raw/nglycositeatlas/HumanAll.xlsx"))
FSG19 <- c(EGFR = file.path(TBL19, "05_SG_glyco_EGFR_run1.tsv"), KRAS = file.path(TBL19, "05_SG_glyco_KRAS_run1.tsv"), C1 = file.path(TBL19, "05_SG_glyco_C1_vs_rest_run1.tsv"),
           C2 = file.path(TBL19, "05_SG_glyco_C2_vs_rest_run1.tsv"), C3 = file.path(TBL19, "05_SG_glyco_C3_vs_rest_run1.tsv"), C4 = file.path(TBL19, "05_SG_glyco_C4_vs_rest_run1.tsv"))
MD5_19 <- c(t04 = "81ff88308f9f7112725133ef401c2e5a", w13 = "6893e76a67524ec6462f2321f1a23237", f06 = "6d798c2226b94b2cd504d576c63c1155",
            surfy = "bf95ed25ffc933fbe0c0383ab19b8652", surfy_ids = "0203354b0a923fcb4158580c09e8598b",
            gaf = "3d16e91814f541afc3cdb03153ae0f55", obo = "26de643e50af9a1588f9a31062348cc4", rx = "02474d270915a4710a1086b4159988fe",
            up = "af9af22f1e6eea80e96751c93c9da2b3", upf = "bf26668a884779609e7c1fe46bb6aec4", atlas = "23d97d828400e59f1ca0837b5d59cf8a",
            EGFR = "781e555046aac27fc13e905fa1e03376", KRAS = "a6d50407614f2fce4705f815b9e95ce2", C1 = "57e38dc306da788e8685c1ac0059fa11",
            C2 = "3841f42055287686aa1bd46ccdfe0a1d", C3 = "868fe6a84e4c8f2eadf429509f33eee2", C4 = "1bb0b8c9ee484df287abe6d7dc184255")
MD5_HELPERS19 <- "665e930315b6f19822f9eb1969c22747"

RSA_MIN19 <- 0.25; PLDDT_MIN19 <- 70; MIN_FLAG19 <- 15L; OR_PLANT19 <- 3; N_NULL19 <- 200L; N_PLANT19 <- 50L; FP_MAX19 <- 0.07; REC_MIN19 <- 0.80; TOP_N19 <- 10L
A1_MIN19 <- 0.80; A2_MIN19 <- 0.90
KNOWN_SURFACE19 <- c("EGFR", "MET", "ERBB2", "ITGB1", "ITGA5", "CD44", "EPCAM", "BSG", "TFRC", "ICAM1", "CDH1")
SEED19 <- c(nullA = 25600000, plantA = 25700000, nullB = 25800000, plantB = 25900000)

HP19 <- file.path(ROOT19, "scripts/SglyLUAD_19_helpers.R")
if (!file.exists(HP19)) stop("SglyLUAD_19_helpers.R not found in scripts")
if (!identical(unname(tools::md5sum(HP19)), MD5_HELPERS19)) stop("SglyLUAD_19_helpers.R md5 differs from the one written in this script. Stopping.")
source(HP19)

check_seeds19 <- function(nsets = 10L) {
  rg <- list(nullA = SEED19[["nullA"]] + c(1001, 1000 * nsets + N_NULL19), plantA = SEED19[["plantA"]] + c(1001, 1000 * nsets + 12 * N_PLANT19),
             nullB = SEED19[["nullB"]] + c(1001, 1000 * nsets + N_NULL19), plantB = SEED19[["plantB"]] + c(1001, 1000 * nsets + 12 * N_PLANT19))
  ov <- FALSE; nm <- names(rg)
  for (i in seq_along(rg)) for (j in seq_along(rg)) if (i < j && rg[[i]][1] <= rg[[j]][2] && rg[[j]][1] <= rg[[i]][2]) ov <- TRUE
  if (ov || any(unlist(rg) < 25600000) || any(unlist(rg) >= 26000000)) stop("Seed sets overlap or leave 25600000-25999999.")
  cat("Seed sets:", paste(sprintf("%s %d-%d", nm, vapply(rg, `[`, 0, 1), vapply(rg, `[`, 0, 2)), collapse = "; "),
      "\n  no overlap; all inside 25600000-25999999 (script 18 ended below 25600000); next free base 26000000\n")
}
md5check19 <- function() {
  paths <- c(F19, FSG19); obs <- unname(tools::md5sum(paths)); expd <- unname(MD5_19[names(paths)])
  print(data.frame(file = basename(paths), observed = obs, expected = expd, match = obs == expd), row.names = FALSE)
  if (anyNA(obs) || anyNA(expd) || !all(obs == expd)) stop("An input md5 differs or is missing (placeholders must be filled). Stopping before any analysis.")
  invisible(TRUE)
}

# ======================= SECTION 1: checks and controls (no enrichment, shortlist or atlas result is computed) =======================
if (file.exists(OK1_19)) invisible(file.remove(OK1_19))
s1_ok19 <- FALSE
sink(file.path(LOG19, "19_section1_checks_controls.txt"), split = TRUE)
tryCatch({
  options(warn = 1, width = 220); t0 <- Sys.time()
  cat("Script 19, section 1 (checks and controls). Started", format(t0), "\n", R.version.string, "\n")
  for (p in c("Matrix", "readxl")) if (!requireNamespace(p, quietly = TRUE)) stop("Package ", p, " is not installed. In the R console run: install.packages(\"", p, "\")")
  cat("Matrix", as.character(utils::packageVersion("Matrix")), "; readxl", as.character(utils::packageVersion("readxl")), "\n\n")
  check_seeds19()
  cat("\n--- inputs (md5) ---\n"); md5check19()
  cat("GO annotation file:", format(file.info(F19[["gaf"]])$mtime), "(saved); first header lines of the GAF:\n")
  gh <- readLines(gzfile(F19[["gaf"]]), n = 40L, warn = FALSE); cat(paste(head(gh[startsWith(gh, "!")], 6L), collapse = "\n"), "\n")
  oh <- readLines(F19[["obo"]], n = 8L, warn = FALSE); cat(paste(oh, collapse = "\n"), "\n")

  cat("\n--- tables ---\n")
  t04 <- rd19(F19[["t04"]]); need19(t04, c("id", "site_id", "gene", "glycan", "logFC_unadj", "label_adj", "logFC_adj", "fdr_adj"), "table 04")
  w13 <- rd19(F19[["w13"]]); need19(w13, c("id", "site_id", "gene", "glycan", "logFC_B", "label_B"), "table 13")
  sgs <- lapply(FSG19, rd19); for (nm in names(sgs)) need19(sgs[[nm]], c("gene", "label_adj", "logFC_adj"), paste("table 05", nm))
  f06 <- rd19(F19[["f06"]]); need19(f06, c("site_id", "gene", "status", "uniprot", "uniprot_pos", "fragment_model", "plddt", "rsa"), "table 06")
  lv <- c("Changed_up", "Changed_down", "Equivalent", "Equivalent_untested", "Inconclusive")
  stopifnot(all(na.omit(unique(t04$label_adj)) %in% lv), all(na.omit(unique(w13$label_B)) %in% lv), all(unlist(lapply(sgs, function(x) na.omit(unique(x$label_adj)))) %in% lv))
  stopifnot(all(grepl("^N[0-9]+H[0-9]+F[0-9]+S[0-9]+G[0-9]+$", t04$glycan)), !anyDuplicated(t04$id), !anyDuplicated(f06$site_id))
  cat("Rows: 04", fmt19(nrow(t04)), "; 13", fmt19(nrow(w13)), "; 05 sets", paste(vapply(sgs, nrow, 0L), collapse = ", "), "; 06", fmt19(nrow(f06)), "\n")
  up <- rdgz19(F19[["up"]]); need19(up, c("Entry", "Entry Name", "Gene Names (primary)", "Length", "Glycosylation"), "UniProt stream")
  upf <- rdgz19(F19[["upf"]]); need19(upf, c("Entry", "Topological domain"), "UniProt features stream")
  cat("UniProt entries:", fmt19(nrow(up)), "; features stream rows:", fmt19(nrow(upf)), "\n")

  cat("\n--- gene sets ---\n")
  both <- c("Changed_up", "Changed_down")
  SETS <- list(make_set19("TvN_adj_any", t04, "label_adj", "logFC_adj", both, "tumour_vs_normal_protein_adjusted"),
                make_set19("TvN_adj_up", t04, "label_adj", "logFC_adj", "Changed_up", "tumour_vs_normal_protein_adjusted"),
                make_set19("TvN_adj_down", t04, "label_adj", "logFC_adj", "Changed_down", "tumour_vs_normal_protein_adjusted"),
                make_set19("TvN_W_any", w13, "label_B", "logFC_B", both, "tumour_vs_normal_within_site"))
  for (nm in names(sgs)) SETS[[length(SETS) + 1L]] <- make_set19(paste0("SG_", nm, "_adj_any"), sgs[[nm]], "label_adj", "logFC_adj", both, "subgroup_protein_adjusted")
  ALLG <- sort(unique(unlist(lapply(SETS, function(s) s$bg))))
  GM <- gene_to_acc19(ALLG, f06, up)
  U <- names(GM$map)
  cat("Genes in any background:", fmt19(length(ALLG)), "; with a UniProt accession:", fmt19(length(U)), "(from table 06 sites", GM$n_sites, "; from the UniProt stream", GM$n_stream, "); without:", GM$n_none, "\n")
  for (i in seq_along(SETS)) { g <- intersect(SETS[[i]]$bg, U); SETS[[i]]$n_bg_U <- length(g); SETS[[i]]$n_flag_U <- sum(SETS[[i]]$flag[g]) }
  cov_tab <- data.frame(set = vapply(SETS, function(s) s$name, ""), glycoforms_tested = vapply(SETS, function(s) s$n_glycoforms, 0L), genes_bg = vapply(SETS, function(s) length(s$bg), 0L),
                        genes_flagged = vapply(SETS, function(s) sum(s$flag), 0L), bg_with_accession = vapply(SETS, function(s) s$n_bg_U, 0L),
                        flagged_with_accession = vapply(SETS, function(s) s$n_flag_U, 0L), stringsAsFactors = FALSE)
  cov_tab$tested <- cov_tab$flagged_with_accession >= MIN_FLAG19
  print(cov_tab, row.names = FALSE)
  if (SETS[[1]]$n_bg_U / length(SETS[[1]]$bg) < 0.90) stop("Fewer than 90% of the tested genes have a UniProt accession")
  USE <- SETS[cov_tab$tested]; names(USE) <- cov_tab$set[cov_tab$tested]
  if (!length(USE) || !("TvN_adj_any" %in% names(USE))) stop("The main set TvN_adj_any is not testable")
  cat("Sets tested:", paste(names(USE), collapse = ", "), "\n")

  cat("\n--- annotation ---\n")
  gaf <- read_gaf19(F19[["gaf"]], unname(GM$map)); obo <- read_obo19(F19[["obo"]]); rx <- read_rx19(F19[["rx"]])
  cat("GAF lines for our proteins:", fmt19(nrow(gaf)), "; OBO terms:", fmt19(nrow(obo$term)), "(obsolete", sum(obo$term$obsolete), "); is_a edges:", fmt19(nrow(obo$edges)),
      "; Reactome human pairs:", fmt19(nrow(rx)), "\n")
  FAM <- build_fam19(GM$map, gaf, obo, rx); rm(gaf, obo, rx); invisible(gc())
  DES <- lapply(USE, function(s) lapply(FAM, function(f) design19(s, f$G)))
  fr <- do.call(rbind, lapply(names(FAM), function(fm) { d <- DES[["TvN_adj_any"]][[fm]]
    data.frame(family = fm, terms_all = ncol(FAM[[fm]]$G), genes_annotated = d$n, terms_tested = ncol(d$G), flagged = sum(d$flag), stringsAsFactors = FALSE) }))
  cat("Families (set TvN_adj_any):\n"); print(fr, row.names = FALSE)
  el <- do.call(rbind, lapply(names(USE), function(sn) do.call(rbind, lapply(names(FAM), function(fm) { d <- DES[[sn]][[fm]]
    data.frame(set = sn, family = fm, small = sum(d$nb <= 30), medium = sum(d$nb > 30 & d$nb <= 100), large = sum(d$nb > 100), stringsAsFactors = FALSE) }))))
  cat("Terms by size class (eligible for planting):\n"); print(el, row.names = FALSE)

  cat("\n--- C1 null and C2 planted-term controls (", N_NULL19, " null repeats per set; ", N_PLANT19, " planted repeats per set x family x size class; odds ratio ", OR_PLANT19, ") ---\n", sep = "")
  tc <- Sys.time()
  ctlA <- run_enrich_controls19(USE, DES, SEED19[["nullA"]], SEED19[["plantA"]], N_NULL19, N_PLANT19, OR_PLANT19)
  cat(sprintf("Set A done in %.1f min\n", as.numeric(difftime(Sys.time(), tc, units = "mins"))))
  ctlB <- run_enrich_controls19(USE, DES, SEED19[["nullB"]], SEED19[["plantB"]], N_NULL19, N_PLANT19, OR_PLANT19)
  cat(sprintf("Set B done in %.1f min (total)\n", as.numeric(difftime(Sys.time(), tc, units = "mins"))))
  detok <- TRUE
  for (r in 1:5) { v <- sim_null19(set_null19(USE[[1]], DES[[1]]), DES[[1]], SEED19[["nullA"]] + 1000L + r)
    detok <- detok && identical(c(any(v["enr", ]), any(v["fis", ])), c(ctlA$null$enr[r], ctlA$null$fis[r])) }
  cat("Determinism (first 5 null repeats of the first set rerun):", if (detok) "identical" else "DIFFERENT", "\n"); if (!detok) stop("Controls are not deterministic")
  sA <- summ_controls19(ctlA); sB <- summ_controls19(ctlB)
  C1A <- sA$fp_all <= FP_MAX19; C1B <- sB$fp_all <= FP_MAX19
  cat("C1 null: share of (set, repeat) units with >= 1 Enriched term: A", round(sA$fp_all, 4), if (C1A) "PASSED" else "FAILED", "; B", round(sB$fp_all, 4), if (C1B) "PASSED" else "FAILED",
      "(rule <=", FP_MAX19, "); Fisher-only any call: A", round(sA$fp_fisher_any, 4), ", B", round(sB$fp_fisher_any, 4), "\n")
  cat("Per set (A, Enriched):", paste(names(sA$fp_set), round(sA$fp_set, 3), collapse = "; "), "\n")
  PW <- rbind(data.frame(seedset = "A", sA$recovery, stringsAsFactors = FALSE), data.frame(seedset = "B", sB$recovery, stringsAsFactors = FALSE))
  cat("C2 planted recovery (Enriched; set A | set B):\n")
  wide <- merge(PW[PW$seedset == "A", c("set", "cls", "n", "recovery_enriched", "recovery_fisher_any")], PW[PW$seedset == "B", c("set", "cls", "recovery_enriched")], by = c("set", "cls"), suffixes = c("_A", "_B"))
  print(wide[order(wide$set, match(wide$cls, c("small", "medium", "large"))), ], row.names = FALSE)
  NL <- rbind(data.frame(seedset = "A", set = names(sA$fp_set), fp_enriched = as.numeric(sA$fp_set), stringsAsFactors = FALSE),
              data.frame(seedset = "B", set = names(sB$fp_set), fp_enriched = as.numeric(sB$fp_set), stringsAsFactors = FALSE))
  cat("md5 19_controls_null_run1.tsv:", wr19(NL, file.path(TBL19, "19_controls_null_run1.tsv")), "\n")
  cat("md5 19_controls_power_run1.tsv:", wr19(PW, file.path(TBL19, "19_controls_power_run1.tsv")), "\n")

  cat("\n--- atlas inputs and controls A1 to A3 ---\n")
  surf_all <- xl19(F19[["surfy"]], "SurfaceomeMasterTable", 1L)
  need19(surf_all, c("UniProt name", "UniProt gene", "Surfaceome Label", "length", "topology"), "SURFY")
  surf <- surf_all[surf_all[["Surfaceome Label"]] %in% "surface", , drop = FALSE]
  ids <- trimws(readLines(F19[["surfy_ids"]], warn = FALSE)); ids <- ids[nzchar(ids)]
  cat("SURFY rows", nrow(surf_all), "; surface", nrow(surf), "; ids file", length(ids), "; sets equal:", setequal(ids, surf[["UniProt name"]]), "\n")
  stopifnot(nrow(surf) == 2886L, setequal(ids, surf[["UniProt name"]]))
  acc2name <- stats::setNames(up[["Entry Name"]], up[["Entry"]])
  pt <- parse_topo_surfy19(surf[["UniProt name"]], surf[["topology"]]); tp_s <- split(pt, pt$name)
  tu <- parse_topo_up19(upf[["Entry"]], upf[["Topological domain"]]); tu_l <- split(tu, tu$acc)
  cb <- parse_carbo19(up[["Entry"]], up[["Glycosylation"]]); CB_KEYS <- unique(paste(cb$acc, cb$pos)); CB_EXP <- unique(paste(cb$acc[cb$exp], cb$pos[cb$exp]))
  at <- xl19(F19[["atlas"]], 1L, 1L); need19(at, c("Accession (UniProtKB)", "Glycosylation location"), "N-GlycositeAtlas")
  ap <- suppressWarnings(as.integer(at[["Glycosylation location"]])); aa <- sub("-[0-9]+$", "", at[["Accession (UniProtKB)"]]); AT_KEYS <- unique(paste(aa, ap)[!is.na(ap)])
  cat("UniProt N-linked CARBOHYD entries:", fmt19(nrow(cb)), "(experimental", fmt19(sum(cb$exp)), "); UniProt topological domains:", fmt19(nrow(tu)), "; N-GlycositeAtlas site keys:", fmt19(length(AT_KEYS)), "\n")
  S0 <- f06[f06$status == "mapped" & !is.na(f06$uniprot) & !is.na(f06$uniprot_pos), c("site_id", "gene", "uniprot", "uniprot_pos", "fragment_model", "plddt", "rsa"), drop = FALSE]
  S0$name <- unname(acc2name[S0$uniprot]); S0$surface <- S0$name %in% surf[["UniProt name"]]
  slen <- stats::setNames(as.integer(surf[["length"]]), surf[["UniProt name"]]); ulen <- stats::setNames(as.integer(up[["Length"]]), up[["Entry"]])
  S0$len_ok <- S0$surface & T19(slen[S0$name] == ulen[S0$uniprot])
  S0$surfy_call <- NA_character_; ii <- which(S0$surface)
  S0$surfy_call[ii] <- vapply(ii, function(i) call_at19(tp_s, S0$name[i], S0$uniprot_pos[i], "start", "end", "type"), "")
  S0$up_call <- vapply(seq_len(nrow(S0)), function(i) call_at19(tu_l, S0$uniprot[i], S0$uniprot_pos[i], "start", "end", "note"), "")
  SITE <- S0
  cat("Mapped sites", fmt19(nrow(SITE)), "; on SURFY surface proteins", fmt19(sum(SITE$surface)), "; with SURFY length = UniProt length", fmt19(sum(SITE$len_ok)), "\n")
  pres <- intersect(KNOWN_SURFACE19, SETS[[1]]$bg); a1_share <- mean(pres %in% surf[["UniProt gene"]])
  A1 <- if (length(pres) < 5L) "UNTESTABLE" else if (a1_share >= A1_MIN19) "PASSED" else "FAILED"
  cat("A1 known surface proteins among the tested genes:", length(pres), "of", length(KNOWN_SURFACE19), "; labelled surface:", sum(pres %in% surf[["UniProt gene"]]), "-> share", round(a1_share, 3), A1,
      "\n  not labelled surface:", paste(setdiff(pres, surf[["UniProt gene"]]), collapse = ", "), "\n")
  ok2 <- SITE$len_ok & !is.na(SITE$surfy_call); a2_share <- mean(SITE$surfy_call[ok2] == "NC")
  A2 <- if (sum(ok2) < 100L) "UNTESTABLE" else if (a2_share >= A2_MIN19) "PASSED" else "FAILED"
  cat("A2 observed sites on surface proteins with a usable SURFY topology:", fmt19(sum(ok2)), "; in NC segments:", round(a2_share, 4), A2, "; segment types:", paste(names(table(SITE$surfy_call[ok2])), table(SITE$surfy_call[ok2]), collapse = ", "), "\n")
  both_c <- ok2 & !is.na(SITE$up_call) & SITE$surfy_call %in% c("NC", "CY")
  a3 <- mean((SITE$surfy_call[both_c] == "NC") == (SITE$up_call[both_c] != "Cytoplasmic"))
  cat("A3 SURFY vs UniProt topology (NC vs Cytoplasmic) agreement on", fmt19(sum(both_c)), "sites:", round(a3, 4), "(reported)\n")
  CA <- data.frame(measure = c("C1_fp_A", "C1_fp_B", "A1_share", "A1_n_present", "A2_share", "A2_n_sites", "A3_agreement", "A3_n_sites"),
                   value = c(sA$fp_all, sB$fp_all, a1_share, length(pres), a2_share, sum(ok2), a3, sum(both_c)),
                   status = c(if (C1A) "PASSED" else "FAILED", if (C1B) "PASSED" else "FAILED", A1, "count", A2, "count", "reported", "count"), stringsAsFactors = FALSE)
  cat("md5 19_controls_atlas_run1.tsv:", wr19(CA, file.path(TBL19, "19_controls_atlas_run1.tsv")), "\n")
  writeLines(c(paste0("C1_status\t", if (C1A) "PASSED" else "FAILED"), paste0("C1_status_B\t", if (C1B) "PASSED" else "FAILED"), paste0("A1_status\t", A1), paste0("A2_status\t", A2),
               paste0("C1_fp_A\t", sA$fp_all), paste0("A1_share\t", a1_share), paste0("A2_share\t", a2_share)), FVER19)
  writeLines(paste("section 1 finished", format(Sys.time())), OK1_19)
  s1_ok19 <- TRUE
  cat(sprintf("\nSection 1 finished in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}, error = function(e) cat("\nERROR in section 1:", conditionMessage(e), "\n"), finally = sink())
if (!s1_ok19) stop("Section 1 did not finish; section 2 not started. See results/logs/19_section1_checks_controls.txt")

# ======================= SECTION 2: real results (computed twice, identical content required) =======================
results19 <- function(c1_ok, PWA, atlas_ok) {
  out <- list(); rows <- list(); sm <- list(); fl <- list()
  for (s in USE) {
    g <- unique(unlist(lapply(DES[[s$name]], function(d) d$genes)))
    fl[[s$name]] <- data.frame(set = s$name, gene = g, accession = unname(GM$map[g]), tested_glycoforms = unname(s$ntest[g]), stratum = findInterval(s$ntest[g], STRAT_EDGES19) + 1L,
                               flagged = unname(s$flag[g]), stringsAsFactors = FALSE)
    for (fm in names(FAM)) {
      d <- DES[[s$name]][[fm]]; r <- test19(d, d$flag); cl <- call19(r); cls <- size_class19(r$bg)
      rec <- PWA$recovery_enriched[match(paste(s$name, cls), paste(PWA$set, PWA$cls))]
      lab <- ifelse(cl$enr, "Enriched", ifelse(cl$fo, "Fisher_only_size_not_supported", "Not_enriched"))
      lab <- ifelse(lab == "Not_enriched" & !T19(rec >= REC_MIN19), "Not_enriched_test_not_sensitive", lab)
      if (!c1_ok) lab <- ifelse(lab == "Enriched", "Enriched_null_check_FAILED", lab)
      rows[[length(rows) + 1L]] <- data.frame(set = s$name, family = fm, term = r$term, term_name = unname(FAM[[fm]]$names[r$term]), size_class = cls, bg_genes_in_term = r$N1,
        flagged_in_term = r$a, set_bg = r$n, set_flagged = r$K, or_fisher = r$or_fisher, p_fisher = r$p_fisher, bh_fisher = cl$bh_fisher, or_mh = r$or_mh, p_mh = r$p_mh,
        bh_mh = cl$bh_mh, label = lab, stringsAsFactors = FALSE)
      sm[[length(sm) + 1L]] <- data.frame(set = s$name, family = fm, terms_tested = nrow(r), set_bg = r$n[1], set_flagged = r$K[1], enriched = sum(grepl("^Enriched", lab)),
        fisher_only = sum(lab == "Fisher_only_size_not_supported"), stringsAsFactors = FALSE)
    }
  }
  out$enrich <- do.call(rbind, rows); out$summary <- do.call(rbind, sm); out$flags <- do.call(rbind, fl)

  # surfaceome over-representation among flagged genes (descriptive)
  sg <- U[unname(acc2name[GM$map[U]]) %in% surf[["UniProt name"]]]
  Gs <- sparse19(data.frame(gene = sg, term = "SURFY_surface", stringsAsFactors = FALSE), U)
  se <- list()
  for (sn in intersect(c("TvN_adj_any", "TvN_adj_up", "TvN_adj_down", "TvN_W_any"), names(USE))) {
    d <- design19(USE[[sn]], Gs, c(1, Inf), annotated_only = FALSE); r <- test19(d, d$flag)
    se[[sn]] <- data.frame(set = sn, set_bg = r$n, set_flagged = r$K, surface_in_bg = r$N1, surface_in_flagged = r$a, share_bg = r$N1 / r$n, share_flagged = r$a / r$K,
                           or_fisher = r$or_fisher, p_fisher = r$p_fisher, or_mh = r$or_mh, p_mh = r$p_mh, stringsAsFactors = FALSE)
  }
  out$surface <- do.call(rbind, se)

  # shortlist
  ST <- site_table19(t04); m <- match(ST$site_id, f06$site_id); stopifnot(!anyNA(m))
  ST <- cbind(ST, f06[m, c("uniprot", "uniprot_pos", "status", "fragment_model", "plddt", "rsa", "in_domain", "dist_nearest_site")]); names(ST)[names(ST) == "status"] <- "map_status"
  ST$mapped <- ST$map_status == "mapped" & !is.na(ST$uniprot) & !is.na(ST$uniprot_pos)
  ST$accessible <- ST$mapped & T19(ST$rsa >= RSA_MIN19) & T19(ST$plddt >= PLDDT_MIN19)
  key <- paste(ST$uniprot, ST$uniprot_pos)
  ST$uniprot_annotated <- ST$mapped & key %in% CB_KEYS; ST$uniprot_experimental <- ST$mapped & key %in% CB_EXP; ST$in_atlas <- ST$mapped & key %in% AT_KEYS
  ST$known_status <- ifelse(ST$uniprot_experimental, "Known_UniProt_experimental", ifelse(ST$in_atlas, "Known_atlas_not_UniProt_experimental",
                     ifelse(ST$uniprot_annotated, "Annotated_UniProt_not_experimental_only", "New")))
  ST$known_status[!ST$mapped] <- "Unmapped_to_UniProt"
  sm2 <- match(ST$site_id, SITE$site_id)
  ST$surfy_surface <- T19(SITE$surface[sm2]); ST$surfy_topology <- SITE$surfy_call[sm2]; ST$uniprot_topology <- SITE$up_call[sm2]
  ST$changed <- ST$direction != "not_changed"; ST$shortlist <- ST$changed & ST$accessible
  ST <- ST[order(!ST$shortlist, !ST$changed, -abs(ifelse(is.na(ST$top_logFC_adj), 0, ST$top_logFC_adj)), ST$gene), ]; rownames(ST) <- NULL
  out$shortlist <- ST

  # atlas
  cand <- t04[!is.na(t04$label_adj) & t04$label_adj == "Changed_up" & is.finite(t04$logFC_adj) & is.finite(t04$logFC_unadj) & t04$logFC_unadj > 0, , drop = FALSE]
  wi <- match(cand$id, w13$id); cand$w_label <- w13$label_B[wi]; cand$w_logFC <- w13$logFC_B[wi]
  cand$tier <- ifelse(T19(cand$w_label == "Changed_up"), 1L, 2L)
  sm3 <- match(cand$site_id, SITE$site_id)
  cand$uniprot <- SITE$uniprot[sm3]; cand$uniprot_pos <- SITE$uniprot_pos[sm3]; cand$mapped <- !is.na(sm3)
  cand$surface <- T19(SITE$surface[sm3]); cand$len_ok <- T19(SITE$len_ok[sm3]); cand$topo_surfy <- SITE$surfy_call[sm3]; cand$topo_uniprot <- SITE$up_call[sm3]
  cand$rsa <- SITE$rsa[sm3]; cand$plddt <- SITE$plddt[sm3]; cand$fragment_model <- SITE$fragment_model[sm3]
  cand$accessible <- T19(cand$rsa >= RSA_MIN19) & T19(cand$plddt >= PLDDT_MIN19)
  cand$extracellular <- cand$surface & cand$len_ok & T19(cand$topo_surfy == "NC")
  out$funnel <- data.frame(step = c("glycoforms Changed_up after protein adjustment and up unadjusted", "on sites mapped to UniProt", "on SURFY surface proteins", "SURFY length = UniProt length",
                                    "Asn in an NC segment (atlas glycoforms)", "of these Tier 1 (also up within the site)"),
                           glycoforms = c(nrow(cand), sum(cand$mapped), sum(cand$mapped & cand$surface), sum(cand$surface & cand$len_ok), sum(cand$extracellular), sum(cand$extracellular & cand$tier == 1L)),
                           stringsAsFactors = FALSE)
  A <- cand[cand$extracellular, , drop = FALSE]; A <- A[order(A$tier, -A$logFC_adj, A$fdr_adj, A$gene, A$id), , drop = FALSE]; rownames(A) <- NULL
  A$atlas_control <- if (atlas_ok) "controls_PASSED" else "control_FAILED"
  out$atlas_glyco <- A[, c("id", "site_id", "gene", "uniprot", "uniprot_pos", "glycan", "tier", "logFC_adj", "fdr_adj", "logFC_unadj", "w_label", "w_logFC", "topo_surfy", "topo_uniprot", "rsa",
                           "plddt", "fragment_model", "accessible", "atlas_control")]
  AS <- A[!duplicated(A$site_id), , drop = FALSE]; AS$rank <- seq_len(nrow(AS))
  AS$n_glycoforms_up <- as.integer(table(A$site_id)[AS$site_id]); AS$n_tier1 <- as.integer(table(A$site_id[A$tier == 1L])[AS$site_id]); AS$n_tier1[is.na(AS$n_tier1)] <- 0L
  AS$reglyco_pick <- AS$accessible & cumsum(AS$accessible) <= TOP_N19
  out$atlas_sites <- AS[, c("rank", "gene", "uniprot", "uniprot_pos", "site_id", "glycan", "tier", "logFC_adj", "fdr_adj", "logFC_unadj", "w_logFC", "n_glycoforms_up", "n_tier1", "topo_surfy",
                            "topo_uniprot", "rsa", "plddt", "fragment_model", "accessible", "reglyco_pick", "atlas_control")]
  P <- AS[AS$reglyco_pick, , drop = FALSE]
  out$reglyco <- data.frame(rank = P$rank, gene = P$gene, uniprot_id = P$uniprot, asn_position = P$uniprot_pos, observed_composition = P$glycan, composition_description = regly_desc19(P$glycan),
                            tier = P$tier, logFC_adj = P$logFC_adj, logFC_unadj = P$logFC_unadj, logFC_within_site = P$w_logFC, rsa = P$rsa, plddt = P$plddt, fragment_model = P$fragment_model,
                            glytoucan_id = "", glycoshape_glycan_choice = "", notes = "", stringsAsFactors = FALSE)
  out
}

s2_ok19 <- FALSE
sink(file.path(LOG19, "19_section2_results.txt"), split = TRUE)
tryCatch({
  options(warn = 1, width = 220); t0 <- Sys.time()
  cat("Script 19, section 2 (results). Started", format(t0), "\n")
  stopifnot(file.exists(OK1_19), file.exists(FVER19))
  V <- utils::read.delim(FVER19, header = FALSE, stringsAsFactors = FALSE, col.names = c("k", "v")); v <- stats::setNames(V$v, V$k)
  c1_ok <- v[["C1_status"]] == "PASSED"; atlas_ok <- v[["A1_status"]] != "FAILED" && v[["A2_status"]] != "FAILED"
  cat("Verdicts read: C1", v[["C1_status"]], "(set B", v[["C1_status_B"]], "); A1", v[["A1_status"]], "; A2", v[["A2_status"]], "\n")
  PWall <- utils::read.delim(file.path(TBL19, "19_controls_power_run1.tsv"), stringsAsFactors = FALSE); PWA <- PWall[PWall$seedset == "A", ]
  R1 <- results19(c1_ok, PWA, atlas_ok); R2 <- results19(c1_ok, PWA, atlas_ok)
  m1 <- vapply(R1, cmd5_19, ""); m2 <- vapply(R2, cmd5_19, "")
  cat("Two passes, content md5 identical:", identical(m1, m2), "\n"); stopifnot(identical(m1, m2))
  f <- c(enrich = "19_enrich_run1.tsv", summary = "19_enrich_summary_run1.tsv", flags = "19_flags_run1.tsv", surface = "19_surface_enrich_run1.tsv", shortlist = "19_shortlist_run1.tsv",
         atlas_glyco = "19_atlas_glycoforms_run1.tsv", atlas_sites = "19_atlas_sites_run1.tsv", reglyco = "19_reglyco_input_run1.tsv")
  for (nm in names(f)) cat("md5", f[[nm]], ":", wr19(R1[[nm]], file.path(TBL19, f[[nm]])), "\n")

  cat("\n--- Part 1: enrichment (counts by set and family; Enriched needs Fisher and size-adjusted BH < 0.05) ---\n")
  print(R1$summary, row.names = FALSE)
  cat("\nLabel counts over all tested terms:\n"); print(table(R1$enrich$label))
  E <- R1$enrich
  for (sn in intersect(c("TvN_adj_any", "TvN_adj_up", "TvN_adj_down", "TvN_W_any"), names(USE))) for (fm in names(FAM)) {
    x <- E[E$set == sn & E$family == fm & E$label != "Not_enriched" & E$label != "Not_enriched_test_not_sensitive", ]
    if (nrow(x)) { x <- x[order(x$bh_mh, x$p_fisher), ]; x <- head(x, 8L)
      cat("\n[", sn, "/", fm, "] top terms (flagged in term / genes of term in the background; BH Fisher; BH size-adjusted)\n", sep = "")
      print(data.frame(term = x$term, name = substr(x$term_name, 1, 60), a_N1 = paste0(x$flagged_in_term, "/", x$bg_genes_in_term), or_F = round(x$or_fisher, 2), bhF = signif(x$bh_fisher, 2),
                       bhMH = signif(x$bh_mh, 2), label = x$label), row.names = FALSE) } }
  cat("\nDescriptive: other sets (subgroups) have their terms in 19_enrich_run1.tsv; flagged gene lists in 19_flags_run1.tsv\n")

  cat("\n--- Surfaceome among flagged genes (descriptive) ---\n"); print(data.frame(R1$surface[, 1:7], or_fisher = round(R1$surface$or_fisher, 2), p_fisher = signif(R1$surface$p_fisher, 2),
                                                                               or_mh = round(R1$surface$or_mh, 2), p_mh = signif(R1$surface$p_mh, 2)), row.names = FALSE)

  cat("\n--- Part 2: shortlist (changed sites, accessible = RSA >= ", RSA_MIN19, " and pLDDT >= ", PLDDT_MIN19, ") ---\n", sep = "")
  ST <- R1$shortlist
  cat("Sites tested (protein-adjusted):", fmt19(nrow(ST)), "; changed:", sum(ST$changed), "(up", sum(ST$direction == "up"), ", down", sum(ST$direction == "down"), ", mixed", sum(ST$direction == "mixed"),
      "); changed and mapped:", sum(ST$changed & ST$mapped), "; shortlist (changed and accessible):", sum(ST$shortlist), "\n")
  cat("Known status of shortlist sites:\n"); print(table(ST$known_status[ST$shortlist]))
  cat("Known status of all changed sites:\n"); print(table(ST$known_status[ST$changed]))
  cat("Shortlist, New sites (first 15 by |log2FC|):\n"); x <- head(ST[ST$shortlist & ST$known_status == "New", ], 15L)
  if (nrow(x)) print(data.frame(gene = x$gene, uniprot = x$uniprot, pos = x$uniprot_pos, dir = x$direction, top_glycan = x$top_glycan, logFC = round(x$top_logFC_adj, 2), rsa = round(x$rsa, 2),
                                plddt = round(x$plddt, 0), surface = x$surfy_surface), row.names = FALSE) else cat("none\n")

  cat("\n--- cell-surface glyco-target atlas ---\n"); print(R1$funnel, row.names = FALSE)
  AS <- R1$atlas_sites
  cat("Atlas sites:", nrow(AS), "; accessible:", sum(AS$accessible), "; Tier 1 sites:", sum(AS$tier == 1L), "; control status:", if (atlas_ok) "A1/A2 not failed" else "A1 or A2 FAILED", "\n")
  cat("Top 20 ranked sites (* = Re-Glyco pick):\n"); x <- head(AS, 20L)
  print(data.frame(rank = x$rank, pick = ifelse(x$reglyco_pick, "*", ""), gene = x$gene, uniprot = x$uniprot, pos = x$uniprot_pos, glycan = x$glycan, tier = x$tier, logFC_adj = round(x$logFC_adj, 2),
                   logFC_raw = round(x$logFC_unadj, 2), logFC_W = round(x$w_logFC, 2), n_up = x$n_glycoforms_up, rsa = round(x$rsa, 2), plddt = round(x$plddt, 0), frag = x$fragment_model), row.names = FALSE)
  cat("\nRe-Glyco input sheet (", nrow(R1$reglyco), " sites):\n", sep = ""); print(R1$reglyco[, c("rank", "gene", "uniprot_id", "asn_position", "observed_composition", "tier")], row.names = FALSE)
  writeLines(c(paste0("enrich_labels\t", paste(names(table(E$label)), table(E$label), collapse = "; ")), paste0("shortlist_sites\t", sum(ST$shortlist)), paste0("atlas_sites\t", nrow(AS)),
               paste0("reglyco_picks\t", nrow(R1$reglyco)), paste0("C1\t", v[["C1_status"]]), paste0("A1\t", v[["A1_status"]]), paste0("A2\t", v[["A2_status"]])), FRES19)
  s2_ok19 <- TRUE
  cat(sprintf("\nSection 2 finished in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}, error = function(e) cat("\nERROR in section 2:", conditionMessage(e), "\n"), finally = sink())
if (!s2_ok19) stop("Section 2 did not finish. See results/logs/19_section2_results.txt") else cat("Script 19 finished. Logs in results/logs/19_*.txt\n")
