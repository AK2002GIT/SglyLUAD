## SglyLUAD_25_figures.R  -  figures, Tables 1 and 2 and the supplementary tables of the first submission
## Part of the SglyLUAD analysis code (A. Balasundar, 2026; MIT licence). Run order, inputs and outputs: README.md
## History: the figure code was first written on 2026-10-30; on 2026-10-31 every working term was removed from the figures, Table 2 and
## the supplementary sheets; on 2026-11-01 the eight fixes listed below were made. Each step was a copy of the one before; only this final
## copy is published. No step runs a test, and no number or label of a result changes (added after the primary analysis).
## Terms: no script, item or amendment numbers, no control codes (P1 to P5, K100, K15, E1, E2, C1 to C6, A1, A2, Part 2, Part 3), no B1, B2,
## C or "test C" labels, no S3, S4 or A_adj codes and no "Tier" reach a figure or table (checked at the end of the run).
## Names used: four-feature structural score (was S4: mean percentile rank of pLDDT, RSA, location in a UniProt domain and nearness to
## an annotated functional site) and three-feature structural score (was S3: the same without the functional-site distance); abundance
## rankings protein-adjusted, unadjusted, composition-adjusted and uncentred (were A_adj, A_unadj, A_comp, A_unc); "Also up within site"
## (was Tier 1); Figure 1A "Added analyses" (was Extensions). Table 2 and Figure S1 give the Methods section in place of the script
## number, with rows in Methods order; Table 2 has a Type column (primary, added after the primary analysis, post hoc, data check).
## Supplementary sheets: code values and label suffixes in plain words. Figure and sheet numbers here are those of the first submission;
## README.md maps them to the numbers of the article.
## Fixes of 2026-11-01:
##  1 Figures 7A and S6: shaded band drawn at 1/1.15 to 1.15 (the Equivalent margin, 1.15 per SD), subtitle "shaded 0.87-1.15"
##  2 Figures 7A and S6: points labelled Equivalent_not_reported (Branched, high-mannose-like) are drawn as Inconclusive; "Not clear" renamed Inconclusive
##  3 Figure S7B: no change; the 105 pairs are every measured phosphosite of EGFR, ERBB2 and MET (62 S, 26 T, 17 Y), as pre-specified; the text is corrected instead
##  4 Figure 6B: colour legend in two rows (it ran about 2 pt past the right edge)
##  5 Figure S4: seed sets named Seed set 1 and Seed set 2
##  6 Figure 3A, Table 2 and sheet S15: "program" to "programme"
##  7 Figure S10: right-hand labels read "Not clear, test not sensitive" (other figures unchanged)
##  8 Figure S2D: counts with a thousands separator (1,235)
## Outputs: results/figures_submission/candidates (PDF), results/figures_submission/main (PDF + TIFF 600 dpi LZW),
##   results/figures_submission/supplement (PDF + PNG 300 dpi), results/tables_submission (Main_tables.xlsx, Table1_cohort.tsv,
##   Table2_analyses.tsv, Supplementary_Tables.xlsx and index), results/figures_submission/25_figure_placement.tsv and 25_outputs_md5.tsv;
##   log results/logs/25_figures_log.txt (with term checks). Script 28 reads the panel code of this file (everything above the line
##   that starts with "## ==== MAIN FIGURES"), so edit that part with care.
## One command:  source("scripts/SglyLUAD_25_figures.R")   (about 1 min)
##  Style for all figures: Times New Roman (cairo_pdf for PDF, ragg for TIFF/PNG), one theme, one palette,
##  180 mm width for main figures, 7 pt text, panel tags A, B, C ... 10 pt bold.
##  A failing candidate does not stop the run: it is listed at the end (fix list) and its place in a figure shows the error text.
##  Packages: ggplot2, patchwork, ggrepel, scales, ragg, writexl (installed from CRAN once if missing).
##  Seed 26800001 (ggrepel label placement only, as in script 22). Next free seed base 26900000. Next free script number 24.

t0_22 <- Sys.time()
ROOT <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
TAB <- file.path(ROOT, "results", "tables"); PRO <- file.path(ROOT, "data", "processed")
FIG <- file.path(ROOT, "results", "figures_submission"); DC <- file.path(FIG, "candidates")
DM <- file.path(FIG, "main"); DS <- file.path(FIG, "supplement")
TP <- file.path(ROOT, "results", "tables_submission"); RG <- file.path(ROOT, "results", "reglyco")
LOGF <- file.path(ROOT, "results", "logs", "25_figures_log.txt")
for (d in c(DC, DM, DS, TP)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

pk22 <- c("ggplot2", "patchwork", "ggrepel", "scales", "ragg", "writexl", "ggtext")
miss22 <- pk22[!vapply(pk22, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss22)) install.packages(miss22, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggrepel) })

logcon22 <- file(LOGF, open = "wt")
lg <- function(...) { s <- paste0(...); cat(s, "\n"); cat(s, "\n", file = logcon22); flush(logcon22) }
lg("25_figures_submission.R started ", format(t0_22), " | R ", R.version.string, " | ggplot2 ", as.character(packageVersion("ggplot2")),
   " | patchwork ", as.character(packageVersion("patchwork")), " | ragg ", as.character(packageVersion("ragg")))

## ---------------------------------------------------------------- style
FONT <- "Times New Roman"
fp22 <- tryCatch(systemfonts::match_fonts(FONT)$path, error = function(e) NA_character_)
lg("Font file used for '", FONT, "': ", fp22)
if (is.na(fp22) || !grepl("times", tolower(basename(fp22)))) lg("WARNING: Times New Roman was not found by systemfonts; check the PDFs")
SEED <- 26800001L
UP <- "#B2182B"; DOWN <- "#2166AC"; EQC <- "#8C8C8C"; INC <- "#D4D4D4"
COL_LAB <- c("Changed up" = UP, "Changed down" = DOWN, "Equivalent" = EQC, "Inconclusive" = INC, "Not tested" = "#EFEFEF")
COL_TN <- c(Tumour = "#D95F02", Normal = "#1B9E77")
COL_CLASS <- c(fuc_only = "#ED1C24", sia_only = "#A54399", fuc_sia = "#F7941D", neither = "#00A651")
LAB_CLASS <- c(fuc_only = "Fucosylated only", sia_only = "Sialylated only", fuc_sia = "Fucosylated and sialylated", neither = "Neither")
COL_ST <- c(PASSED = "#4D9221", FAILED = "#C51B7D", PARTLY = "#E6AB02", REPORTED = "#BDBDBD")
SNFG <- c(NAG = "#0072BC", MAN = "#00A651", BMA = "#00A651", GAL = "#FFD400", FUC = "#ED1C24", SIA = "#A54399")
SNFG_NAME <- c(GlcNAc = "#0072BC", Man = "#00A651", Gal = "#FFD400", Fuc = "#ED1C24", Neu5Ac = "#A54399")
EQ <- log2(1.25)
TR <- c(F = "Fucosylated (F)", S = "Sialylated (S)", BR = "Branched (BR)", HM = "High-mannose-like (HM)", F01 = "First fucose (F01)")
CMP <- c("EGFR", "KRAS", "STK11", "KEAP1", "Stage_I_vs_IIIII", "C1_vs_rest", "C2_vs_rest", "C3_vs_rest", "C4_vs_rest")
CMP_LAB <- c(EGFR = "EGFR mutant vs WT", KRAS = "KRAS mutant vs WT", STK11 = "STK11 mutant vs WT", KEAP1 = "KEAP1 mutant vs WT",
             Stage_I_vs_IIIII = "Stage I vs II\u2013III", C1_vs_rest = "Cluster C1 vs rest", C2_vs_rest = "Cluster C2 vs rest",
             C3_vs_rest = "Cluster C3 vs rest", C4_vs_rest = "Cluster C4 vs rest")

theme_p1 <- function(base = 7) {
  theme_classic(base_size = base, base_family = FONT) + theme(
    axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks.length = unit(1, "mm"), axis.text = element_text(size = base, colour = "black"),
    axis.title = element_text(size = base + 0.5), legend.text = element_text(size = base - 0.5),
    legend.title = element_text(size = base), legend.key.size = unit(3, "mm"), legend.background = element_blank(),
    strip.background = element_blank(), strip.text = element_text(size = base, face = "bold", margin = margin(1, 1, 2, 1)),
    plot.title = element_text(size = base + 1, face = "bold", family = FONT, hjust = 0, margin = margin(0, 0, 2, 0)),
    plot.subtitle = element_text(size = base - 0.5, family = FONT, colour = "grey25", hjust = 0, lineheight = 0.95, margin = margin(0, 0, 3, 0)),
    plot.title.position = "plot",
    plot.tag = element_text(size = 10, face = "bold", family = FONT), panel.grid = element_blank(),
    plot.margin = margin(3, 4, 3, 3))
}
TXT <- 2.2   # geom_text size in mm (about 6.2 pt)
gt22 <- function(..., size = TXT) geom_text(..., family = FONT, size = size)
pfmt22 <- function(p) vapply(p, function(z) format(signif(z, 2)), "")
XL_LFC <- expression(log[2]~fold~change~(tumour/normal))
YL_P <- expression(-log[10]~italic(P))
fmtn <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
cat22 <- function(l) ifelse(is.na(l), "Not tested", ifelse(grepl("^Changed_up", l), "Changed up",
                      ifelse(grepl("^Changed_down", l), "Changed down", ifelse(grepl("^Equivalent", l), "Equivalent", "Inconclusive"))))
shiftcol22 <- function(l) ifelse(grepl("up", l, ignore.case = TRUE) & !grepl("not", l), UP,
                         ifelse(grepl("down", l, ignore.case = TRUE), DOWN, ifelse(grepl("^Equivalent", l), EQC, "black")))
sym22 <- function(l) ifelse(is.na(l), "", ifelse(grepl("not_sensitive", l), "ns", ifelse(grepl("Equivalent", l), "=",
                     ifelse(grepl("up", l, ignore.case = TRUE), "\u2191", ifelse(grepl("down", l, ignore.case = TRUE), "\u2193", "?")))))
short22 <- function(x) { x <- sub("_control_FAILED$", "", x); x <- sub("_null_check_FAILED$", "", x)
  x <- sub("_test_not_sensitive", ", not sensitive", x); gsub("_", " ", x) }
gly22 <- function(g) sub("G0$", "", g)
rho22 <- function(x, y) { ok <- is.finite(x) & is.finite(y); suppressWarnings(cor(x[ok], y[ok], method = "spearman")) }
dodge22 <- function(y, g, ylev, glev, w = 0.7) { yi <- match(y, rev(ylev)); gi <- match(g, glev); k <- length(glev)
  if (k == 1) return(yi); yi - (gi - (k + 1) / 2) * w / k }
yaxis22 <- function(ylev) scale_y_continuous(breaks = seq_along(ylev), labels = rev(ylev), expand = expansion(add = 0.6))

## ---------------------------------------------------------------- input helpers
CACHE <- list()
rd22 <- function(f, dir = TAB) {
  p <- file.path(dir, f); key <- paste0(dir, "|", f)
  if (!is.null(CACHE[[key]])) return(CACHE[[key]])
  if (!file.exists(p)) stop("missing input file: ", p)
  x <- read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""), quote = "")
  CACHE[[key]] <<- x; x
}
R <- function(f) rd22(f, TAB); RP <- function(f) rd22(f, PRO)
need22 <- function(df, cols, what) { m <- setdiff(cols, names(df)); if (length(m)) stop(what, ": missing columns: ", paste(m, collapse = ", ")); invisible(TRUE) }

## ---------------------------------------------------------------- save helpers
save_pdf22 <- function(p, f, w, h) { grDevices::cairo_pdf(f, width = w / 25.4, height = h / 25.4, family = FONT)
  on.exit(grDevices::dev.off()); suppressMessages(suppressWarnings(print(p))) }
save_tiff22 <- function(p, f, w, h) { ragg::agg_tiff(f, width = w, height = h, units = "mm", res = 600, compression = "lzw")
  on.exit(grDevices::dev.off()); suppressMessages(suppressWarnings(print(p))) }
save_png22 <- function(p, f, w, h) { ragg::agg_png(f, width = w, height = h, units = "mm", res = 300)
  on.exit(grDevices::dev.off()); suppressMessages(suppressWarnings(print(p))) }
CAND <- list(); ERR <- character(0)
mk <- function(id, title, fun, w = 120, h = 90) {
  p <- tryCatch({ q <- fun(); save_pdf22(q, file.path(DC, paste0(id, ".pdf")), w, h); q },
                error = function(e) { ERR[id] <<- conditionMessage(e); NULL })
  if (is.null(p)) lg("candidate ", id, " FAILED: ", ERR[id]) else { CAND[[id]] <<- list(p = p, title = title, w = w, h = h); lg("candidate ", id, " ok") }
  invisible(NULL)
}
P <- function(id) {
  if (!is.null(CAND[[id]])) return(CAND[[id]]$p)
  ggplot() + annotate("text", x = 0, y = 0, label = paste0("Candidate ", id, " failed:\n", strwrap(ERR[id], 60), collapse = "\n"),
                      family = FONT, size = TXT, colour = "red") + theme_void()
}
W <- function(id) wrap_elements(full = P(id))
## alt: a second layout tried only if the first fails; the log says when it was used
fig22 <- function(name, p, w, h, main = TRUE, tags = TRUE, alt = NULL) {
  dir <- if (main) DM else DS
  draw <- function(q) { if (tags) q <- q + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = 10, face = "bold", family = FONT))
    save_pdf22(q, file.path(dir, paste0(name, ".pdf")), w, h)
    if (main) save_tiff22(q, file.path(dir, paste0(name, ".tiff")), w, h) else save_png22(q, file.path(dir, paste0(name, ".png")), w, h)
    TRUE }
  ok <- tryCatch(draw(p), error = function(e) { ERR[name] <<- conditionMessage(e); FALSE })
  if (!ok && !missing(alt)) { e1 <- ERR[[name]]
    ok <- tryCatch({ draw(alt); ERR <<- ERR[names(ERR) != name]; lg(name, ": first layout failed (", e1, "); fallback layout used"); TRUE },
                   error = function(e) { ERR[name] <<- paste0(e1, " | fallback: ", conditionMessage(e)); FALSE }) }
  lg(name, if (ok) paste0(" saved (", w, " x ", h, " mm)") else paste0(" FAILED: ", ERR[name]))
}

## ---------------------------------------------------------------- inputs (md5 to the log)
inputs22 <- c(file.path(PRO, c("02_sample_table.tsv", "02_site_table.tsv")),
  file.path(TAB, c("04_TvN_glycoform_run1.tsv", "04_TvN_site_unadj_run1.tsv", "04_TvN_site_adj_run1.tsv", "05_SG_summary_run1.tsv",
  paste0("05_SG_glyco_", CMP, "_run1.tsv"), "08_C_site_assoc.tsv", "08_C_results_seed21200000_run1.tsv", "09_X_glycoform_merged_run1.tsv",
  "09_X_protein_merged_run1.tsv", "10_X75_pair_shifts.tsv", "11_X_scores_per_sample_run1.tsv", "11_comp_vs_primary_run1.tsv",
  "12_R_results_seed22600000_run1.tsv", "12_R_lrt.tsv", "12_C_controls_summary.tsv", "13_W_glyco_TvN_run1.tsv", "13_W_summary_run1.tsv",
  "13_W_cross_run1.tsv", "14_types_run1.tsv", "14_nodes_run1.tsv", "14_edges_run1.tsv", "14_steps_run1.tsv", "14_sample_scores.tsv",
  "15_sample_traits_run1.tsv", "15_trait_tests_run1.tsv", "15_enzyme_primary_run1.tsv", "15_enzyme_levels_run1.tsv", "16_shares_run1.tsv",
  "17_labels_run1.tsv", "17_bins_run1.tsv", "18_A_EGFR_pairs_run1.tsv", "18_B_panel_pairs_run1.tsv", "19_enrich_run1.tsv",
  "19_surface_enrich_run1.tsv", "19_atlas_sites_run1.tsv", "19_shortlist_run1.tsv", "19b_reglyco_filled_run1.tsv", "20_primary_run1.tsv",
  "20_secondary_run1.tsv", "20_models_run1.tsv", "20_posctrl_run1.tsv", "20_km_run1.tsv", "20_km_logrank_run1.tsv", "20_screen_run1.tsv",
  "21_dotplot_run1.tsv", "21_localisation_run1.tsv", "21_bulk_link_run1.tsv", "21_C_summary_run1.tsv")))
md5in <- tools::md5sum(inputs22[file.exists(inputs22)])
for (i in seq_along(md5in)) lg("input md5 ", md5in[i], "  ", basename(names(md5in)[i]))
if (any(!file.exists(inputs22))) lg("MISSING inputs: ", paste(basename(inputs22[!file.exists(inputs22)]), collapse = ", "))

## ================================================================ CANDIDATES
lg("--- section 1: candidate figure units")

## c01 study design
mk("c01_design", "Study design and data layers", function() {
  st <- RP("02_sample_table.tsv"); g4 <- R("04_TvN_glycoform_run1.tsv"); su <- R("04_TvN_site_unadj_run1.tsv"); sv <- R("20_primary_run1.tsv")
  nT <- sum(st$type == "T"); nN <- sum(st$type == "N")
  b <- data.frame(x = c(1, 2, 3, 4, 1, 2, 3, 4, 2.5), y = c(3, 3, 3, 3, 2, 2, 2, 2, 1), w = c(rep(0.94, 8), 3.94),
    kind = c(rep("Data", 4), rep("Primary analysis", 3), rep("Added after the primary analysis", 2)),
    lab = c(sprintf("CPTAC LUAD site-level\nN-glycoproteomics\n%d tumours, %d normal tissues", nT, nN),
            "Protein, RNA and\nphosphosite levels of\nthe same samples", "AlphaFold models of\nthe glycoproteins\n(RSA, pLDDT, domains)",
            sprintf("TCGA LUAD (n = %d), Human\nLung Cell Atlas, SURFY,\nGlycoShape Re-Glyco", sv$n[1]),
            sprintf("Tumour vs normal\n%s glycoforms\nat %s sites", fmtn(nrow(g4)), fmtn(nrow(su))),
            "Molecular subgroups\nEGFR, KRAS, STK11, KEAP1,\nclusters C1\u2013C4, stage",
            "Structure vs abundance\nranking of glycosites", "Added analyses\n(own pre-specification\nand controls)",
            paste0("Within-site change \u00b7 glycan building steps and traits \u00b7 protein, site and glycan parts of the change \u00b7 structure and glycan type\n",
                   "receptor phosphorylation \u00b7 enrichment and cell-surface atlas \u00b7 TCGA survival \u00b7 single-cell localisation of the enzymes")))
  ar <- data.frame(x = c(1, 2, 3, 4, 4), xend = c(1, 2, 3, 4, 4), y = c(2.63, 2.63, 2.63, 2.63, 1.63), yend = c(2.37, 2.37, 2.37, 2.37, 1.37))
  ggplot(b) + geom_tile(aes(x, y, width = w, fill = kind), height = 0.74, colour = "grey35", linewidth = 0.25) +
    geom_text(aes(x, y, label = lab), family = FONT, size = 2.05, lineheight = 0.92) +
    geom_segment(data = ar, aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.3, arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    scale_fill_manual(values = c("Data" = "#EDEDED", "Primary analysis" = "#FCE4D6", "Added after the primary analysis" = "#DDEBF7"),
                      breaks = c("Data", "Primary analysis", "Added after the primary analysis"), name = NULL) +
    coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0.6, 3.4), expand = FALSE) + theme_void(base_family = FONT) +
    theme(legend.position = "bottom", legend.text = element_text(size = 6.5), legend.key.size = unit(3, "mm"), plot.margin = margin(12, 2, 2, 2))
}, 180, 75)

## c02 cohort
mk("c02_cohort", "Tumour cohort characteristics", function() {
  st <- RP("02_sample_table.tsv"); need22(st, c("type", "sex", "smoking", "stage_group", "cluster", "egfr", "kras", "stk11", "keap1"), "02_sample_table")
  T <- st[st$type == "T", ]
  vars <- c(Sex = "sex", Smoking = "smoking", Stage = "stage_group", Cluster = "cluster", EGFR = "egfr", KRAS = "kras", STK11 = "stk11", KEAP1 = "keap1")
  rows <- do.call(rbind, lapply(names(vars), function(v) {
    x <- T[[vars[[v]]]]
    x <- if (v %in% c("EGFR", "KRAS", "STK11", "KEAP1")) ifelse(is.na(x), "Not available", ifelse(as.character(x) %in% c("1", "TRUE"), "Mutant", "Wild type"))
         else ifelse(is.na(x) | x == "", "Not available", as.character(x))
    tb <- table(x); lv <- c(setdiff(sort(names(tb)), "Not available"), intersect("Not available", names(tb)))
    data.frame(var = v, level = factor(lv, levels = rev(lv)), n = as.integer(tb[lv]))
  }))
  rows$var <- factor(rows$var, levels = names(vars))
  ggplot(rows, aes(n, level)) + geom_col(fill = "#8C8C8C", width = 0.7) + gt22(aes(label = n), hjust = -0.2) +
    facet_grid(var ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = sprintf("Tumours (n = %d)", nrow(T)), y = NULL, title = "Tumour cohort") + theme_p1() +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"), panel.spacing = unit(0.8, "mm"))
}, 75, 110)

## c03 glycoforms per site
mk("c03_site_depth", "Glycoforms measured per site", function() {
  s <- RP("02_site_table.tsv"); need22(s, "n_glycoform", "02_site_table")
  ggplot(s, aes(n_glycoform)) + geom_histogram(bins = 40, fill = "#8C8C8C", colour = "white", linewidth = 0.1) +
    scale_x_log10() + labs(x = "Glycoforms measured per site (log scale)", y = "Sites",
    title = "Depth per glycosite", subtitle = sprintf("%s sites, median %s glycoforms per site", fmtn(nrow(s)), median(s$n_glycoform))) + theme_p1()
}, 80, 55)

## c04 glycan class of tested glycoforms
mk("c04_classes", "Glycan classes of tested glycoforms", function() {
  g <- R("04_TvN_glycoform_run1.tsv"); tb <- as.data.frame(table(g$gclass)); names(tb) <- c("cl", "n")
  tb$lab <- LAB_CLASS[as.character(tb$cl)]; tb$pc <- 100 * tb$n / sum(tb$n); tb <- tb[order(tb$n), ]; tb$lab <- factor(tb$lab, levels = tb$lab)
  ggplot(tb, aes(n, lab, fill = cl)) + geom_col(width = 0.7) + gt22(aes(label = sprintf("%s (%.0f%%)", fmtn(n), pc)), hjust = -0.1) +
    scale_fill_manual(values = COL_CLASS, guide = "none") + scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
    labs(x = "Glycoforms tested, tumour vs normal", y = NULL, title = "Glycan classes", subtitle = sprintf("%s glycoforms", fmtn(sum(tb$n)))) + theme_p1()
}, 80, 45)

## volcano helper
volc22 <- function(d, title, nlab = 8, pt = 0.4, narrow = FALSE) {
  need22(d, c("lfc", "p", "lab", "gene", "site", "glycan"), "volcano input")
  d <- d[is.finite(d$lfc) & is.finite(d$p), ]; d$cat <- cat22(d$lab); d$y <- -log10(pmax(d$p, 1e-300))
  d <- d[order(match(d$cat, c("Not tested", "Inconclusive", "Equivalent", "Changed down", "Changed up"))), ]
  cn <- table(factor(d$cat, levels = names(COL_LAB)))
  top <- d[d$cat %in% c("Changed up", "Changed down"), ]; top <- top[order(-abs(top$lfc)), ][seq_len(min(nlab, nrow(top))), ]
  top$tl <- paste0(top$gene, " N", top$site, "\n", gly22(top$glycan))
  stl <- sprintf(if (narrow) "Up %s, down %s\nequivalent %s, inconclusive %s" else "Up %s, down %s, equivalent %s, inconclusive %s",
                 fmtn(cn[["Changed up"]]), fmtn(cn[["Changed down"]]), fmtn(cn[["Equivalent"]]), fmtn(cn[["Inconclusive"]]))
  p <- ggplot(d, aes(lfc, y, colour = cat)) + geom_point(size = pt, stroke = 0) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = 2, linewidth = 0.25, colour = "grey40") +
    scale_colour_manual(values = COL_LAB, name = NULL, drop = TRUE) +
    scale_x_continuous(expand = expansion(mult = 0.12)) + scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +
    labs(x = XL_LFC, y = YL_P, title = title, subtitle = stl) +
    theme_p1() + theme(legend.position = "bottom") + guides(colour = guide_legend(override.aes = list(size = 1.8), nrow = if (narrow) 2 else 1))
  ## labels kept on their own side of the plot (up to the right of +0.75, down to the left of -0.75), white halo, more push
  rep22 <- function(dd, xl) geom_text_repel(data = dd, aes(label = tl), family = FONT, size = 1.8, colour = "black", lineheight = 0.85,
    segment.size = 0.2, segment.colour = "grey30", min.segment.length = 0.1, max.overlaps = Inf, seed = SEED, box.padding = 0.4,
    point.padding = 0.15, force = 3, force_pull = 0.5, max.iter = 20000, xlim = xl, bg.color = "white", bg.r = 0.12)
  if (nlab > 0 && nrow(top)) {
    if (any(top$lfc > 0)) p <- p + rep22(top[top$lfc > 0, ], c(0.75, NA))
    if (any(top$lfc < 0)) p <- p + rep22(top[top$lfc < 0, ], c(NA, -0.75))
  }
  p
}

## c05, c06 tumour vs normal volcanoes
mk("c05_volcano_unadj", "Tumour vs normal, unadjusted", function() {
  g <- R("04_TvN_glycoform_run1.tsv")
  volc22(data.frame(lfc = g$logFC_unadj, p = g$p_unadj, lab = g$label_unadj, gene = g$gene, site = g$site, glycan = g$glycan), "Glycoforms, unadjusted", 6)
}, 90, 80)
mk("c06_volcano_adj", "Tumour vs normal, protein-adjusted", function() {
  g <- R("04_TvN_glycoform_run1.tsv")
  volc22(data.frame(lfc = g$logFC_adj, p = g$p_adj, lab = g$label_adj, gene = g$gene, site = g$site, glycan = g$glycan), "Glycoforms, protein-adjusted", 8)
}, 90, 80)

## c07 adjusted vs unadjusted
mk("c07_adj_vs_unadj", "Protein adjustment", function() {
  g <- R("04_TvN_glycoform_run1.tsv"); d <- g[is.finite(g$logFC_adj) & is.finite(g$logFC_unadj), ]
  ggplot(d, aes(logFC_unadj, logFC_adj)) + geom_bin_2d(bins = 70) +
    scale_fill_gradient(low = "#DCE6F0", high = "#08306B", transform = "log10", name = "Glycoforms") +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.25, linetype = 2) + geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey50") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey50") +
    labs(x = "Unadjusted log2 fold change", y = "Protein-adjusted log2 fold change", title = "Effect of protein adjustment",
         subtitle = sprintf("%s glycoforms, Spearman rho %.2f", fmtn(nrow(d)), rho22(d$logFC_unadj, d$logFC_adj))) +
    coord_equal() + theme_p1() + theme(legend.position = "bottom", legend.key.width = unit(8, "mm"))
}, 80, 70)

## c08 class of changed glycoforms
mk("c08_class_changed", "Glycan class of changed glycoforms", function() {
  g <- R("04_TvN_glycoform_run1.tsv"); g <- g[!is.na(g$label_adj), ]
  d <- rbind(data.frame(grp = "All tested", cl = g$gclass), data.frame(grp = "Changed up", cl = g$gclass[g$label_adj == "Changed_up"]),
             data.frame(grp = "Changed down", cl = g$gclass[g$label_adj == "Changed_down"]))
  tb <- as.data.frame(table(d$grp, d$cl)); names(tb) <- c("grp", "cl", "n"); tb$grp <- factor(tb$grp, levels = c("All tested", "Changed up", "Changed down"))
  nn <- aggregate(n ~ grp, tb, sum)
  ggplot(tb, aes(grp, n, fill = cl)) + geom_col(position = "fill", width = 0.7) +
    geom_text(data = nn, aes(grp, 1.04, label = paste0("n = ", fmtn(n))), inherit.aes = FALSE, family = FONT, size = TXT) +
    scale_fill_manual(values = COL_CLASS, labels = LAB_CLASS, name = NULL) + scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) + scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25)) +
    labs(x = NULL, y = "Share of glycoforms", title = "Glycan class", subtitle = "Protein-adjusted labels") + theme_p1() +
    theme(legend.position = "bottom", legend.direction = "vertical") + guides(fill = guide_legend(ncol = 2))
}, 70, 80)

## c09 site-level direction
mk("c09_site_direction", "Sites with changed glycoforms", function() {
  g <- R("04_TvN_glycoform_run1.tsv")
  one <- function(lab, site, m) { ok <- !is.na(lab); lab <- lab[ok]; site <- site[ok]
    up <- tapply(lab == "Changed_up", site, any); dn <- tapply(lab == "Changed_down", site, any)
    k <- ifelse(up & dn, "Up and down", ifelse(up, "Up only", ifelse(dn, "Down only", "No changed glycoform")))
    data.frame(matrix = m, k = k) }
  d <- rbind(one(g$label_unadj, g$site_id, "Unadjusted"), one(g$label_adj, g$site_id, "Protein-adjusted"))
  tb <- as.data.frame(table(d$matrix, d$k)); names(tb) <- c("matrix", "k", "n")
  tb$k <- factor(tb$k, levels = c("No changed glycoform", "Up and down", "Down only", "Up only")); tb$matrix <- factor(tb$matrix, levels = c("Protein-adjusted", "Unadjusted"))
  ggplot(tb, aes(matrix, n, fill = k)) + geom_col(width = 0.65) + coord_flip() +
    geom_text(aes(label = ifelse(n > 150, fmtn(n), "")), position = position_stack(vjust = 0.5), family = FONT, size = 1.9) +
    scale_fill_manual(values = c("Up only" = UP, "Down only" = DOWN, "Up and down" = "#984EA3", "No changed glycoform" = "#E3E3E3"), name = NULL) +
    labs(y = "Glycosites", x = NULL, title = "Site level", subtitle = "Sites by direction of their changed glycoforms") + theme_p1() +
    theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2, reverse = TRUE))
}, 85, 50)

## c10 protein, site and glycan parts (script 16)
mk("c10_variance_parts", "Protein, site and glycan parts of the change", function() {
  s <- R("16_shares_run1.tsv"); need22(s, c("model", "part", "estimate", "lo", "hi", "label_final"), "16_shares")
  ex <- s[s$model == "U_vs_A", ]; s <- s[s$model %in% c("Ucomp", "A"), ]
  map <- c("gene (protein level)" = "Gene (protein level)", "site (beyond protein)" = "Site, beyond protein",
           "glycoform total (within site)" = "Glycoform within site", "glycoform shared program (all sites)" = "· shared programme (all sites)",
           "glycoform site-specific" = "· site-specific part")
  s$part2 <- map[s$part]; s$part2[is.na(s$part2)] <- s$part[is.na(s$part2)]
  s$model2 <- factor(ifelse(s$model == "Ucomp", "Unadjusted change", "Protein-adjusted change"), levels = c("Unadjusted change", "Protein-adjusted change"))
  s$ctrl <- ifelse(grepl("control_FAILED", s$label_final), "Site-dominated control failed", "Controls passed")
  s$grp <- ifelse(grepl("^Gene", s$part2), "gene", ifelse(grepl("^Site", s$part2), "site", "glyc"))
  lev <- unname(map)
  ggplot(s, aes(estimate, factor(part2, levels = rev(lev)))) +
    geom_col(aes(fill = grp, alpha = ctrl), width = 0.65) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.35) +
    geom_text(aes(x = hi, label = sprintf("%.2f", estimate)), hjust = -0.25, family = FONT, size = TXT) +
    facet_grid(. ~ model2) + scale_fill_manual(values = c(gene = "#7F7F7F", site = "#E08214", glyc = "#5E3C99"), guide = "none") +
    scale_alpha_manual(values = c("Controls passed" = 1, "Site-dominated control failed" = 0.45), name = NULL) +
    scale_x_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
    labs(x = "Share of variance of the tumour vs normal change (95% CI)", y = NULL, title = "Where the change sits",
         subtitle = if (nrow(ex)) sprintf("Measured protein change removes %.0f%% (%.0f\u2013%.0f%%) of the gene-level variance", 100 * ex$estimate[1], 100 * ex$lo[1], 100 * ex$hi[1]) else NULL) +
    theme_p1() + theme(legend.position = "bottom")
}, 180, 55)

## c11 within-site volcano (script 13)
mk("c11_within_volcano", "Within-site glycan change", function() {
  w <- R("13_W_glyco_TvN_run1.tsv")
  volc22(data.frame(lfc = w$logFC_B, p = w$p_B, lab = w$label_B, gene = w$gene, site = w$site, glycan = w$glycan), "Within-site change", 6, narrow = TRUE)
}, 90, 80)

## c12 within-site vs protein-adjusted
mk("c12_within_vs_adj", "Within-site vs protein-adjusted change", function() {
  w <- R("13_W_glyco_TvN_run1.tsv"); x <- R("13_W_cross_run1.tsv"); x <- x[x$test == "TvN", ][1, ]
  d <- w[is.finite(w$logFC_B) & is.finite(w$logFC_protadj), ]
  cw <- cat22(d$label_B); ca <- cat22(d$label_raw_protadj)
  chw <- cw %in% c("Changed up", "Changed down"); cha <- ca %in% c("Changed up", "Changed down")
  d$k <- ifelse(chw & cha, "Changed in both", ifelse(cha, "Protein-adjusted only", ifelse(chw, "Within-site only", "Neither")))
  d$k <- factor(d$k, levels = c("Neither", "Protein-adjusted only", "Within-site only", "Changed in both")); d <- d[order(d$k), ]
  ggplot(d, aes(logFC_protadj, logFC_B, colour = k)) + geom_point(size = 0.35, stroke = 0) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey50") + geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey50") +
    scale_colour_manual(values = c("Neither" = "#DADADA", "Protein-adjusted only" = "#F4A582", "Within-site only" = "#92C5DE", "Changed in both" = "#5E3C99"), name = NULL) +
    labs(x = "Protein-adjusted log2 fold change", y = "Within-site log2 fold change", title = "Within site vs protein-adjusted",
         subtitle = sprintf("Spearman rho %.2f; of %s protein-adjusted Changed,\n%s also within site, %s reversed",
                            x$spearman_log2FC, fmtn(x$X_changed_same_direction_in_Y + x$Y_changed_not_changed_in_X), fmtn(x$X_changed_same_direction_in_Y), x$X_changed_reversed_in_Y)) +
    theme_p1() + theme(legend.position = "bottom") + guides(colour = guide_legend(override.aes = list(size = 1.8), nrow = 2))
}, 85, 80)

## c13 within-site change by glycan class
mk("c13_within_by_class", "Within-site change by glycan class", function() {
  w <- R("13_W_glyco_TvN_run1.tsv"); d <- w[is.finite(w$logFC_B), ]
  d$cl <- factor(LAB_CLASS[d$gclass], levels = LAB_CLASS); cat <- cat22(d$label_B)
  s <- do.call(rbind, lapply(split(seq_len(nrow(d)), d$cl, drop = TRUE), function(i) data.frame(cl = d$cl[i[1]], n = length(i),
         up = sum(cat[i] == "Changed up"), dn = sum(cat[i] == "Changed down"))))
  lim <- quantile(d$logFC_B, c(0.01, 0.99))
  ggplot(d, aes(cl, logFC_B, fill = gclass)) + geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey50") +
    geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.25) +
    geom_text(data = s, aes(cl, lim[2] * 1.12, label = sprintf("n %s\n\u2191%d \u2193%d", fmtn(n), up, dn)), inherit.aes = FALSE, family = FONT, size = 1.9, lineheight = 0.85) +
    scale_fill_manual(values = COL_CLASS, guide = "none") + coord_cartesian(ylim = c(lim[1], lim[2] * 1.3)) +
    scale_x_discrete(labels = c("Fucosylated only" = "Fuc.\nonly", "Sialylated only" = "Sial.\nonly", "Fucosylated and sialylated" = "Fuc. and\nsial.", "Neither" = "Neither")) +
    labs(x = NULL, y = "Within-site log2 fold change", title = "By glycan class", subtitle = "Median and quartiles;\nChanged counts above") + theme_p1()
}, 85, 75)

## c14 glycan building-step types (script 14)
mk("c14_step_types", "Glycan building steps", function() {
  t <- R("14_types_run1.tsv"); need22(t, c("type", "hl", "lo", "hi", "label_final", "n_steps"), "14_types")
  nm <- c(F = "+ fucose (F)", S = "+ sialic acid (S)", H = "+ hexose (H)", N = "+ HexNAc (N)", HN = "+ LacNAc (HN)",
          F_from_F0 = "   F0 to F1 (first fucose)", F_from_F1 = "   F1 to F2", F_from_F2plus = "   from F2 or more",
          S_from_S0 = "   S0 to S1", S_from_S1 = "   S1 to S2", S_from_S2plus = "   from S2 or more")
  t$name <- nm[t$type]; t$name[is.na(t$name)] <- t$type[is.na(t$name)]
  lev <- c(nm[c("F", "F_from_F0", "F_from_F1", "F_from_F2plus", "S", "S_from_S0", "S_from_S1", "S_from_S2plus", "H", "N", "HN")])
  lev <- unname(lev[lev %in% t$name]); t$yy <- match(t$name, rev(lev))
  t$col <- ifelse(t$label_final == "descriptive", "Descriptive", short22(t$label_final))
  ggplot(t, aes(hl, yy)) + annotate("rect", xmin = -EQ, xmax = EQ, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4) +
    geom_point(aes(colour = col, shape = col), size = 1.6) + gt22(aes(x = 0.36, label = fmtn(n_steps)), hjust = 0, colour = "grey30") +
    yaxis22(lev) + scale_colour_manual(values = c("Small shift up" = UP, "Small shift down" = DOWN, "Equivalent" = EQC, "Descriptive" = "black"), name = NULL) +
    scale_shape_manual(values = c("Small shift up" = 16, "Small shift down" = 16, "Equivalent" = 16, "Descriptive" = 1), name = NULL) +
    coord_cartesian(xlim = c(-0.35, 0.42)) +
    labs(x = "Tumour minus normal, log2 (95% CI)", y = NULL, title = "One-sugar building steps",
         subtitle = "Shaded: equivalence margin \u00b1log2(1.25); right: steps per type") + theme_p1() + theme(legend.position = "bottom")
}, 90, 75)

## c15 glycan traits (script 15)
mk("c15_traits", "Glycan traits per sample", function() {
  t <- R("15_trait_tests_run1.tsv"); t <- t[t$comparison == "TvN", ]
  t$name <- TR[t$trait]; t$model2 <- ifelse(t$model == "main", "Main", "Adjusted for stromal and immune scores")
  lev <- unname(TR[c("F", "F01", "S", "BR", "HM")]); glev <- c("Main", "Adjusted for stromal and immune scores")
  t$yy <- dodge22(t$name, t$model2, lev, glev, 0.5)
  ggplot(t, aes(hl, yy)) + annotate("rect", xmin = -EQ, xmax = EQ, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") + geom_linerange(aes(xmin = lo, xmax = hi, colour = model2), linewidth = 0.4) +
    geom_point(aes(colour = model2), size = 1.5) + yaxis22(lev) +
    gt22(data = t[t$model == "main", ], aes(x = 0.36, y = match(name, rev(lev)), label = short22(label_final)), hjust = 0) +
    scale_colour_manual(values = c("Main" = "black", "Adjusted for stromal and immune scores" = "#E08214"), name = NULL) +
    coord_cartesian(xlim = c(-0.35, 0.62)) +
    labs(x = "Tumour minus normal, log2 (95% CI)", y = NULL, title = "Glycan traits (101 pairs)",
         subtitle = "Within-site contrasts per sample; shaded: \u00b1log2(1.25)") + theme_p1() + theme(legend.position = "bottom")
}, 90, 65)

## c16 paired trait scores
mk("c16_trait_pairs", "Paired trait scores", function() {
  s <- R("15_sample_traits_run1.tsv"); need22(s, c("participant", "type", "score_F01", "score_S"), "15_sample_traits")
  pp <- intersect(s$participant[s$type == "T"], s$participant[s$type == "N"]); s <- s[s$participant %in% pp, ]
  d <- rbind(data.frame(participant = s$participant, type = s$type, trait = TR[["F01"]], v = s$score_F01),
             data.frame(participant = s$participant, type = s$type, trait = TR[["S"]], v = s$score_S))
  d$type2 <- factor(ifelse(d$type == "T", "Tumour", "Normal"), levels = c("Normal", "Tumour")); d$trait <- factor(d$trait, levels = TR[c("F01", "S")])
  ggplot(d, aes(type2, v, group = participant)) + geom_line(linewidth = 0.15, colour = "grey60", alpha = 0.6) +
    geom_point(aes(colour = type2), size = 0.5) + geom_boxplot(aes(group = type2), fill = NA, width = 0.35, outlier.shape = NA, linewidth = 0.3) +
    facet_wrap(~trait, scales = "free_y") + scale_colour_manual(values = COL_TN, guide = "none") +
    labs(x = NULL, y = "Trait score (log2, within-site contrast)", title = "Per-sample traits", subtitle = sprintf("%d matched pairs", length(pp))) + theme_p1()
}, 80, 70)

## c17 enzyme change with and without composition adjustment (script 21 Part 3)
mk("c17_enzyme_bulk", "Enzyme change, composition-adjusted", function() {
  b <- R("21_bulk_link_run1.tsv"); need22(b, c("gene", "source", "change_unadj", "lo_unadj", "hi_unadj", "change_adj", "lo_adj", "hi_adj", "bulk_label"), "21_bulk_link")
  d <- rbind(data.frame(gene = b$gene, source = b$source, m = "Unadjusted", est = b$change_unadj, lo = b$lo_unadj, hi = b$hi_unadj, lab = b$bulk_label),
             data.frame(gene = b$gene, source = b$source, m = "Adjusted for stromal and immune scores", est = b$change_adj, lo = b$lo_adj, hi = b$hi_adj, lab = b$bulk_label))
  d$source <- factor(ifelse(d$source == "protein", "Protein", "RNA"), levels = c("Protein", "RNA"))
  lev <- c("FUT8", "ST6GAL1", "B4GALT1", "MGAT5", "MGAT1", "ST3GAL4"); glev <- c("Unadjusted", "Adjusted for stromal and immune scores")
  d$yy <- dodge22(d$gene, d$m, lev, glev, 0.5)
  lb <- unique(d[, c("gene", "source", "lab")]); lb$yy <- match(lb$gene, rev(lev))
  ggplot(d, aes(est, yy)) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = m), linewidth = 0.4) + geom_point(aes(colour = m), size = 1.4) +
    geom_text(data = lb, aes(x = Inf, y = yy, label = gsub("_", " ", sub("_after_adjustment", "", lab))), hjust = 1.02, family = FONT, size = 1.9, colour = "grey25") +
    facet_grid(. ~ source, scales = "free_x") + yaxis22(lev) +
    scale_colour_manual(values = c("Unadjusted" = "black", "Adjusted for stromal and immune scores" = "#E08214"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.45))) +
    labs(x = "Tumour minus normal, log2 (95% CI)", y = NULL, title = "Glycosylation enzymes in bulk tissue",
         subtitle = "CPTAC protein and RNA, with and without tissue-composition adjustment") + theme_p1() + theme(legend.position = "bottom")
}, 100, 70)

## c18 subgroup counts
mk("c18_subgroup_counts", "Subgroup changes", function() {
  s5 <- R("05_SG_summary_run1.tsv"); s5 <- s5[s5$model == "main" & s5$comparison %in% CMP, ]
  a <- data.frame(cmp = s5$comparison, measure = ifelse(s5$matrix == "unadjusted", "Unadjusted", "Protein-adjusted"),
                  up = s5$n_Changed_up, down = s5$n_Changed_down, kept = NA_real_, ns = s5$n_Inconclusive_test_not_sensitive > 0)
  w <- R("13_W_summary_run1.tsv"); w <- w[w$reference == "B" & w$test %in% CMP, ]
  a <- rbind(a, data.frame(cmp = w$test, measure = "Within site", up = w$n_Changed_up, down = w$n_Changed_down, kept = NA_real_, ns = FALSE))
  cp <- R("11_comp_vs_primary_run1.tsv"); cp <- cp[cp$matrix == "adjusted" & cp$test %in% CMP, ]
  a <- rbind(a, data.frame(cmp = cp$test, measure = "Kept after composition adjustment", up = NA_real_, down = NA_real_,
                           kept = cp$X_changed_same_direction_in_Y, ns = FALSE))
  ms <- c("Unadjusted", "Protein-adjusted", "Kept after composition adjustment", "Within site")
  full <- expand.grid(cmp = CMP, measure = ms, stringsAsFactors = FALSE); a <- merge(full, a, all.x = TRUE)
  a$measure <- factor(a$measure, levels = ms); a$cmp2 <- factor(CMP_LAB[a$cmp], levels = rev(CMP_LAB[CMP]))
  cpt <- cp$X_changed[match(a$cmp, cp$test)]
  a$note <- ifelse(a$ns %in% TRUE, "test not sensitive", ifelse(is.na(a$up) & is.na(a$kept), "not tested", ""))
  a$keptlab <- ifelse(!is.na(a$kept), paste0(a$kept, " of ", cpt), "")
  ## label positions: at least 6% of the panel's largest bar away from zero, so small counts (0 to 3) do not touch
  mx <- tapply(pmax(a$up, a$down, a$kept, na.rm = TRUE), a$measure, max, na.rm = TRUE); a$m6 <- 0.06 * mx[as.character(a$measure)]
  a$xu <- pmax(a$up, a$m6); a$xd <- -pmax(a$down, a$m6)
  a$xblank <- ifelse(!is.na(a$kept), a$kept * 1.75, NA_real_)
  ggplot(a, aes(y = cmp2)) + geom_vline(xintercept = 0, linewidth = 0.25) +
    geom_col(aes(x = up), fill = UP, width = 0.65, na.rm = TRUE) + geom_col(aes(x = -down), fill = DOWN, width = 0.65, na.rm = TRUE) +
    geom_col(aes(x = kept), fill = "#7F7F7F", width = 0.65, na.rm = TRUE) + geom_blank(aes(x = xblank), na.rm = TRUE) +
    geom_text(data = a[!is.na(a$up) & a$note == "", ], aes(x = xu, label = up), hjust = -0.2, family = FONT, size = 1.9) +
    geom_text(data = a[!is.na(a$down) & a$note == "", ], aes(x = xd, label = down), hjust = 1.2, family = FONT, size = 1.9) +
    geom_text(data = a[a$keptlab != "", ], aes(x = kept, label = keptlab), hjust = -0.1, family = FONT, size = 1.9) +
    geom_text(data = a[a$note != "", ], aes(x = 0, label = note), hjust = 0.5, family = FONT, size = 1.8, colour = "grey30", fontface = "italic") +
    facet_grid(. ~ measure, scales = "free_x", labeller = label_wrap_gen(24)) +
    scale_x_continuous(labels = function(x) abs(x), n.breaks = 3, expand = expansion(mult = 0.32)) +
    labs(x = "Changed glycoforms (left: down, right: up)", y = NULL, title = "Molecular subgroups",
         subtitle = "Main model; composition panel: protein-adjusted Changed calls kept after adjustment for stromal and immune scores") + theme_p1()
}, 180, 70)

## c19 trait shifts by subgroup
mk("c19_subgroup_traits", "Glycan traits by subgroup", function() {
  t <- R("15_trait_tests_run1.tsv"); t <- t[t$model == "main" & t$comparison %in% CMP, ]
  t$cmp2 <- factor(CMP_LAB[t$comparison], levels = rev(CMP_LAB[CMP])); t$tr <- factor(t$trait, levels = c("F", "F01", "S", "BR", "HM"))
  m <- max(abs(t$hl), na.rm = TRUE)
  ggplot(t, aes(tr, cmp2, fill = hl)) + geom_tile(colour = "white", linewidth = 0.4) + gt22(aes(label = sym22(label_final))) +
    scale_fill_gradient2(low = DOWN, mid = "#F7F7F7", high = UP, limits = c(-m, m), name = "Shift\n(log2)") +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Glycan traits by subgroup", subtitle = "= equivalent, \u2191\u2193 small shift, ns test not sensitive; traits as in Figure 4B") + theme_p1() +
    theme(axis.line = element_blank(), axis.ticks = element_blank())
}, 85, 70)

## c20 composition scores by group
mk("c20_composition_groups", "Tissue composition by cluster", function() {
  s <- R("11_X_scores_per_sample_run1.tsv"); need22(s, c("type", "cluster", "stromal", "immune"), "11_X_scores_per_sample")
  s$grp <- ifelse(s$type == "N", "Normal", ifelse(is.na(s$cluster), "Tumour, no cluster", paste0("Tumour ", s$cluster)))
  d <- rbind(data.frame(grp = s$grp, score = "Stromal score", v = s$stromal), data.frame(grp = s$grp, score = "Immune score", v = s$immune))
  d <- d[d$grp != "Tumour, no cluster", ]; d$grp <- factor(d$grp, levels = c("Normal", paste0("Tumour C", 1:4)))
  ggplot(d, aes(grp, v, fill = grp)) + geom_boxplot(outlier.size = 0.3, width = 0.6, linewidth = 0.25) + facet_wrap(~score, scales = "free_y") +
    scale_fill_manual(values = c(Normal = COL_TN[["Normal"]], "Tumour C1" = "#FDB863", "Tumour C2" = "#E08214", "Tumour C3" = "#B35806", "Tumour C4" = "#7F3B08"), guide = "none") +
    labs(x = NULL, y = "ESTIMATE score", title = "Tissue composition", subtitle = "Clusters C1 and C2 are stroma- and immune-rich") + theme_p1() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
}, 90, 70)

## c21 ROC curves (structural vs abundance ranking)
mk("c21_roc", "ROC of structure and abundance rankings", function() {
  a <- R("08_C_site_assoc.tsv"); need22(a, c("S4", "S3", "A_adj", "A_unadj", "assoc_primary"), "08_C_site_assoc")
  y <- as.logical(a$assoc_primary)
  rk <- c(S4 = "Structure, four features", S3 = "Structure, three features", A_adj = "Abundance, protein-adjusted", A_unadj = "Abundance, unadjusted")
  d <- do.call(rbind, lapply(names(rk), function(k) { s <- a[[k]]; ok <- is.finite(s) & !is.na(y); s <- s[ok]; yy <- y[ok]
    o <- order(s, decreasing = TRUE); yy2 <- yy[o]; rr <- rank(s); auc <- (sum(rr[yy]) - sum(yy) * (sum(yy) + 1) / 2) / (sum(yy) * sum(!yy))
    lg("  c21 AUROC ", k, " = ", sprintf("%.4f", auc))
    data.frame(k = sprintf("%s (AUROC %.3f)", rk[[k]], auc), fpr = c(0, cumsum(!yy2) / sum(!yy2)), tpr = c(0, cumsum(yy2) / sum(yy2))) }))
  ggplot(d, aes(fpr, tpr, colour = k, linetype = k)) + geom_abline(slope = 1, intercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_step(linewidth = 0.4) +
    scale_colour_manual(values = setNames(c("#5E3C99", "#B2ABD2", "#B35806", "#FDB863"), unique(d$k)), name = NULL) +
    scale_linetype_manual(values = setNames(c(1, 2, 1, 2), unique(d$k)), name = NULL) +
    labs(x = "False positive rate", y = "True positive rate", title = "Recovery of subgroup-associated sites",
         subtitle = sprintf("%s sites, %d associated (FDR below 0.10)", fmtn(sum(!is.na(y))), sum(y, na.rm = TRUE))) +
    theme_p1() + theme(legend.position = "bottom", legend.direction = "vertical")
}, 75, 85)

## c22 single rankings against chance
mk("c22_auroc_alone", "Single rankings against chance", function() {
  r <- R("12_R_results_seed22600000_run1.tsv"); r <- r[r$family == "a_c_alone", ]
  nm <- c(A_adj = "Abundance, adjusted", A_unadj = "Abundance, unadjusted", G = "Glycoform count (G)", G2 = "Glycoform count, variant",
          V = "Site variability (V)", V_med = "Variability, variant", S4 = "Structural score, four features", S3 = "Structural score, three features",
          u1_plddt = "pLDDT", u2_exposure = "Exposure (RSA)", u3_domain = "In a domain", u4_distance = "Distance to nearest site",
          n_func_annotated = "Annotation count")
  grp <- c(A_adj = "Abundance", A_unadj = "Abundance", G = "Nuisance", G2 = "Nuisance", V = "Nuisance", V_med = "Nuisance", S4 = "Structure", S3 = "Structure",
           u1_plddt = "Structure", u2_exposure = "Structure", u3_domain = "Structure", u4_distance = "Structure", n_func_annotated = "Annotation")
  r$name <- nm[r$ranking1]; r$grp <- grp[r$ranking1]; r$auc <- r$est1; r$alo <- 0.5 + r$lo; r$ahi <- 0.5 + r$hi
  r$kind <- factor(ifelse(r$kind == "pooled", "Pooled", "Stratified"), levels = c("Pooled", "Stratified"))
  lev <- unname(nm[nm %in% r$name])
  ggplot(r, aes(auc, factor(name, levels = rev(lev)))) + geom_vline(xintercept = 0.5, linewidth = 0.25, linetype = 2) +
    geom_linerange(aes(xmin = alo, xmax = ahi, colour = grp), linewidth = 0.4) + geom_point(aes(colour = grp), size = 1.4) +
    facet_grid(. ~ kind) + scale_x_continuous(n.breaks = 3) +
    scale_colour_manual(values = c(Abundance = "#B35806", Nuisance = "#4D4D4D", Structure = "#5E3C99", Annotation = "#1B9E77"), name = NULL) +
    labs(x = "AUROC (95% CI)", y = NULL, title = "Each ranking on its own", subtitle = "Fair re-test (post hoc)") + theme_p1() + theme(legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE))
}, 110, 85)

## c23 structure minus abundance across analyses
mk("c23_c_differences", "Structure minus abundance across analyses", function() {
  r <- R("12_R_results_seed22600000_run1.tsv"); r <- r[r$family != "a_c_alone" & r$ranking1 %in% c("S4", "S3"), ]
  ctx <- ifelse(r$family == "primary_fair", "Primary",
         ifelse(r$family == "reported", "Primary",
         ifelse(r$family == "d_leave_one_out", sub("without_", "Without ", sub("_vs_rest", "", r$assoc)),
         ifelse(r$family == "f_composition", "Composition-adj.",
         ifelse(r$assoc == "uncentred", "Uncentred", "Primary")))))
  ## script 23: row names without codes; the compared structural score is the four-feature score unless stated
  ab23 <- c(A_adj = "adjusted abundance", A_unadj = "unadjusted abundance", A_comp = "comp.-adjusted abundance", A_unc = "uncentred abundance", chance = "chance")
  r2 <- ifelse(r$ranking2 %in% names(ab23), ab23[r$ranking2], gsub("_", " ", r$ranking2))
  r$name <- paste0(ctx, ifelse(r$ranking1 == "S3", " (three-feature score)", ""), ", ", r2)
  r$kind <- factor(ifelse(r$kind == "pooled", "Pooled", "Stratified"), levels = c("Pooled", "Stratified"))
  r$fl <- ifelse(grepl("Abundance_better", r$final), "Abundance better", ifelse(grepl("Structure_better", r$final), "Structure better", "Inconclusive"))
  lev <- unique(r$name[order(r$family != "reported" & r$family != "primary_fair", r$family, r$name)])
  ggplot(r, aes(diff, factor(name, levels = rev(lev)))) + geom_vline(xintercept = 0, linewidth = 0.25) +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = fl), linewidth = 0.4) + geom_point(aes(colour = fl), size = 1.3) +
    facet_grid(. ~ kind) + scale_x_continuous(n.breaks = 3) + scale_colour_manual(values = c("Abundance better" = "#B35806", "Structure better" = "#5E3C99", "Inconclusive" = "#7F7F7F"), name = NULL) +
    labs(x = "AUROC difference, structure minus abundance (95% CI)", y = NULL, title = "Structure minus abundance across analyses",
         subtitle = "Primary pooled result and the post hoc fair re-test") + theme_p1() + theme(legend.position = "bottom")
}, 120, 95)

## c24 likelihood-ratio tests
mk("c24_c_lrt", "Does structure add to abundance?", function() {
  l <- R("12_R_lrt.tsv"); need22(l, c("nuisance", "test", "p", "label"), "12_R_lrt")
  tn <- c(S4_given_nuisance_and_A_adj = "Structure added to nuisance + abundance", A_adj_given_nuisance_and_S4 = "Abundance added to nuisance + structure",
          S4_given_nuisance_only = "Structure added to nuisance")
  nu <- c(main = "Nuisance: G + V", V_med = "Nuisance: G + variant V", G2 = "Nuisance: variant G + V")
  l$tn <- factor(tn[l$test], levels = rev(tn)); l$nu <- nu[l$nuisance]
  ggplot(l, aes(-log10(p), tn, fill = grepl("Abundance", tn))) + geom_col(width = 0.6) + geom_vline(xintercept = -log10(0.05), linetype = 2, linewidth = 0.25) +
    facet_wrap(~nu, ncol = 1) + scale_fill_manual(values = c(`TRUE` = "#B35806", `FALSE` = "#5E3C99"), guide = "none") +
    labs(x = expression(-log[10]~italic(P)~"(likelihood-ratio test)"), y = NULL, title = "Added value", subtitle = "Dashed line: P = 0.05") + theme_p1() +
    theme(strip.text = element_text(hjust = 0))
}, 100, 65)

## c25, c40 structure and glycan type (script 17)
or_plot22 <- function(fams, title) {
  l <- R("17_labels_run1.tsv"); l <- l[l$family %in% fams, ]
  fl <- c(prim_within = "Within protein", prim_between = "Between proteins", pooled = "Pooled")
  l$fam <- fl[l$family]; l$feat <- ifelse(l$feature == "rsa", "Relative solvent accessibility", "pLDDT")
  l$name <- TR[l$trait]; lev <- unname(TR[c("F", "S", "BR", "HM")]); glev <- unname(fl[fams])
  l$yy <- dodge22(l$name, l$fam, lev, glev, 0.6)
  l$lc <- ifelse(grepl("Associated_up", l$final_label), "Associated, higher", ifelse(grepl("Associated_down", l$final_label), "Associated, lower",
          ifelse(grepl("^Equivalent", l$final_label) & !grepl("not_reported", l$final_label), "Equivalent", "Inconclusive")))
  ggplot(l, aes(OR, yy)) + annotate("rect", xmin = 1 / 1.15, xmax = 1.15, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_vline(xintercept = 1, linewidth = 0.25) + geom_linerange(aes(xmin = OR_lo95, xmax = OR_hi95, colour = lc), linewidth = 0.4) +
    geom_point(aes(colour = lc, shape = fam), size = 1.5) + facet_grid(. ~ feat) + yaxis22(lev) + scale_x_log10(expand = expansion(mult = 0.08)) +
    scale_colour_manual(values = c("Associated, higher" = UP, "Associated, lower" = DOWN, "Equivalent" = EQC, "Inconclusive" = "black"), name = NULL) +
    scale_shape_manual(values = c("Within protein" = 16, "Between proteins" = 17, "Pooled" = 15), name = NULL) +
    labs(x = "Odds ratio per SD (95% CI, log scale)", y = NULL, title = title,
         subtitle = "Share of detected glycoforms of each type at 6,697 sites; shaded 0.87\u20131.15") + theme_p1() +
    theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm")) +
    guides(shape = if (length(fams) > 1) guide_legend(order = 1, nrow = 1) else "none", colour = guide_legend(order = 2, nrow = 1))
}
mk("c25_structure_within", "Structure and glycan type, within protein", function() or_plot22("prim_within", "Structure and glycan type (within protein)"), 110, 70)
mk("c40_structure_all", "Structure and glycan type, all models", function() or_plot22(c("prim_within", "prim_between", "pooled"), "Structure and glycan type: within, between, pooled"), 120, 85)

## c27 shares by structural bins
mk("c27_structure_bins", "Glycan type by exposure and confidence bins", function() {
  b <- R("17_bins_run1.tsv"); need22(b, c("bin_type", "bin", "trait", "share_pooled", "lo95", "hi95"), "17_bins")
  b$bt <- ifelse(grepl("rsa", b$bin_type), "RSA quartile", ifelse(grepl("plddt", b$bin_type), "pLDDT bin", b$bin_type))
  b$tr <- factor(TR[b$trait], levels = TR[c("F", "S", "BR", "HM")])
  ## bins in low-to-high order (script 22 drew pLDDT bins alphabetically: 70to90, ge90, lt70)
  bl <- c(lt70 = "<70", `70to90` = "70\u201390", ge90 = "\u226590", Q1 = "Q1", Q2 = "Q2", Q3 = "Q3", Q4 = "Q4")
  b$bin2 <- ifelse(b$bin %in% names(bl), bl[b$bin], b$bin); b$bin2 <- factor(b$bin2, levels = unique(c(unname(bl), sort(unique(b$bin2)))))
  ggplot(b, aes(bin2, share_pooled, group = 1)) + geom_line(linewidth = 0.3, colour = "grey50") +
    geom_linerange(aes(ymin = lo95, ymax = hi95), linewidth = 0.35) + geom_point(size = 1.2) +
    facet_grid(tr ~ bt, scales = "free", labeller = label_wrap_gen(14)) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1), breaks = scales::breaks_extended(3), expand = expansion(mult = 0.12)) +
    labs(x = "Low to high", y = "Share of detected glycoforms (95% CI)", title = "Glycan type across structural bins") + theme_p1() +
    theme(strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing.y = unit(2.5, "mm"), panel.spacing.x = unit(3, "mm"))
}, 80, 95)

## c28 surfaceome over-representation (script 19)
mk("c28_surfaceome", "Surface proteins among changed genes", function() {
  s <- R("19_surface_enrich_run1.tsv"); need22(s, c("set", "share_bg", "share_flagged", "or_mh", "p_mh", "set_flagged"), "19_surface_enrich")
  sn <- c(TvN_adj_any = "Any change", TvN_adj_up = "Up", TvN_adj_down = "Down", TvN_W_any = "Within site, any")
  s$name <- factor(sn[s$set], levels = sn)
  d <- rbind(data.frame(name = s$name, k = "Tested genes", v = s$share_bg), data.frame(name = s$name, k = "Genes with a change", v = s$share_flagged))
  d$k <- factor(d$k, levels = c("Tested genes", "Genes with a change"))
  ggplot(d, aes(name, v, fill = k)) + geom_col(position = position_dodge(0.75), width = 0.7) +
    geom_text(data = s, aes(name, pmax(share_bg, share_flagged) + 0.04, label = sprintf("OR %.2f\nP %s", or_mh, pfmt22(p_mh))),
              inherit.aes = FALSE, family = FONT, size = 1.9, lineheight = 0.85) +
    scale_fill_manual(values = c("Tested genes" = "#BDBDBD", "Genes with a change" = "#5E3C99"), name = NULL) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 0.6), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Predicted surface proteins (SURFY)", title = "Surfaceome", subtitle = "Size-adjusted (Mantel\u2013Haenszel) odds ratio; descriptive") +
    theme_p1() + theme(legend.position = "bottom")
}, 85, 70)

## c29 atlas lollipop
mk("c29_atlas", "Cell-surface glyco-target atlas", function() {
  a <- R("19_atlas_sites_run1.tsv"); need22(a, c("rank", "gene", "uniprot_pos", "glycan", "tier", "logFC_adj", "accessible", "reglyco_pick"), "19_atlas_sites")
  a <- a[order(a$rank), ][seq_len(min(25, nrow(a))), ]
  a$lab <- paste0(a$gene, " N", a$uniprot_pos, ifelse(a$reglyco_pick %in% TRUE, " *", ""))
  a$lab <- make.unique(a$lab, sep = " "); a$lab <- factor(a$lab, levels = rev(a$lab))
  a$tier2 <- ifelse(a$tier == 1, "Also up within site", "Not up within site"); a$acc <- ifelse(a$accessible %in% TRUE, "Accessible (RSA \u2265 0.25, pLDDT \u2265 70)", "Not accessible")
  ggplot(a, aes(logFC_adj, lab)) + geom_segment(aes(x = 0, xend = logFC_adj, yend = lab), linewidth = 0.3, colour = "grey60") +
    geom_point(aes(colour = tier2, shape = acc), size = 1.6) + gt22(aes(label = gly22(glycan)), hjust = -0.2, size = 1.8, colour = "grey30") +
    scale_colour_manual(values = c("Also up within site" = "#5E3C99", "Not up within site" = "#B2ABD2"), name = NULL) +
    scale_shape_manual(values = c(16, 1), name = NULL) + scale_x_continuous(expand = expansion(mult = c(0, 0.4))) +
    labs(x = "Protein-adjusted log2 fold change (top glycoform)", y = NULL, title = "Cell-surface atlas, top 25 sites",
         subtitle = "Asterisk: modelled with Re-Glyco; ranks carry the failed topology-control label") + theme_p1() +
    theme(legend.position = "bottom", legend.box = "vertical", legend.direction = "horizontal")
}, 85, 110)

## Re-Glyco renders (illustration; painter's algorithm on the AlphaFold + glycan model)
read_pdb22 <- function(f) {
  L <- readLines(f, warn = FALSE); L <- L[substr(L, 1, 6) %in% c("ATOM  ", "HETATM")]
  d <- data.frame(het = substr(L, 1, 6) == "HETATM", atom = trimws(substr(L, 13, 16)), res = trimws(substr(L, 18, 20)),
                  resno = as.integer(substr(L, 23, 26)), x = as.numeric(substr(L, 31, 38)), y = as.numeric(substr(L, 39, 46)),
                  z = as.numeric(substr(L, 47, 54)), b = suppressWarnings(as.numeric(substr(L, 61, 66))), el = trimws(substr(L, 77, 78)), stringsAsFactors = FALSE)
  d$el[d$el == ""] <- substr(gsub("[^A-Za-z]", "", d$atom[d$el == ""]), 1, 1); d[toupper(d$el) != "H", ]
}
rot22 <- function(v) { v <- v / sqrt(sum(v^2)); u <- c(0, 1, 0); ax <- c(v[2] * u[3] - v[3] * u[2], v[3] * u[1] - v[1] * u[3], v[1] * u[2] - v[2] * u[1])
  s <- sqrt(sum(ax^2)); cc <- sum(v * u); if (s < 1e-8) return(if (cc > 0) diag(3) else diag(c(1, -1, -1))); k <- ax / s
  K <- matrix(c(0, -k[3], k[2], k[3], 0, -k[1], -k[2], k[1], 0), 3, byrow = TRUE); diag(3) + s * K + (1 - cc) * (K %*% K) }
render22 <- function(gene, sites, gtc, comp, note = "", width_mm = 40, all_sites = sites, top = 1) {
  f <- list.files(file.path(RG, ifelse(gene == "ICAM1", "ICAM", gene)), pattern = "-output\\.pdb$", full.names = TRUE)[1]
  if (is.na(f)) stop("no Re-Glyco model for ", gene)
  d <- read_pdb22(f)
  ## script 22: a model with glycans at several sites is drawn one site per panel; each glycan atom goes to the nearest
  ## modelled Asn ND2, and only the glycan of the site in this panel is kept (PECAM1 N84 and N453 were too far apart for one frame)
  if (length(all_sites) > 1) {
    nd <- d[!d$het & d$res == "ASN" & d$resno %in% all_sites & d$atom == "ND2", ]
    if (nrow(nd) == length(all_sites) && all(sites %in% nd$resno)) {
      g0 <- which(d$res %in% names(SNFG)); Gx <- as.matrix(d[g0, c("x", "y", "z")]); Nx <- as.matrix(nd[, c("x", "y", "z")])
      dd <- outer(rowSums(Gx^2), rowSums(Nx^2), "+") - 2 * Gx %*% t(Nx); own <- nd$resno[apply(dd, 1, which.min)]
      drop <- g0[!own %in% sites]; if (length(drop)) d <- d[-drop, ]
    } else lg("  render ", gene, ": Asn ND2 of the modelled sites not all found; all glycans kept")
  }
  gl <- d$res %in% names(SNFG); pr <- !d$het; gc0 <- colMeans(as.matrix(d[gl, c("x", "y", "z")]))
  G <- as.matrix(d[gl, c("x", "y", "z")]); Pm <- as.matrix(d[pr, c("x", "y", "z")])
  d2 <- outer(rowSums(G^2), rowSums(Pm^2), "+") - 2 * G %*% t(Pm); free <- mean(sqrt(pmax(apply(d2, 1, min), 0)) > 4)
  core <- pr & !is.na(d$b) & d$b >= 50; cp <- colMeans(as.matrix(d[core, c("x", "y", "z")])); Rm <- rot22(colMeans(G) - cp)
  X <- sweep(as.matrix(d[, c("x", "y", "z")]), 2, cp) %*% t(Rm); d$X <- X[, 1]; d$Y <- X[, 2]; d$Z <- X[, 3]
  near <- sqrt(rowSums(sweep(as.matrix(d[, c("x", "y", "z")]), 2, gc0)^2)) <= 32
  v <- d[gl | (core & near), ]; v$isg <- v$res %in% names(SNFG); v <- v[order(v$isg, v$Z), ]; sh <- (v$Z - min(v$Z)) / diff(range(v$Z))
  v$fill <- ifelse(v$isg, SNFG[v$res], grDevices::grey(0.55 + 0.35 * sh))
  v$fill[!v$het & v$res == "ASN" & v$resno %in% sites] <- "#1A1A1A"
  rng <- max(diff(range(v$X)), diff(range(v$Y))); sz <- 2.4 * width_mm / rng; v$sz <- ifelse(v$isg, 1.9 * sz, sz)
  lg("  render ", gene, " N", paste(sites, collapse = ", N"), ": ", basename(f), ", ", sum(gl), " glycan atoms, ", sum(core), " protein atoms (pLDDT >= 50), glycan atoms > 4 A from protein ", sprintf("%.2f", free))
  ggplot(v, aes(X, Y)) + geom_point(aes(fill = fill, size = sz, colour = ifelse(isg, "grey15", fill), stroke = ifelse(isg, 0.12, 0)), shape = 21) + scale_fill_identity() + scale_colour_identity() + scale_size_identity() + scale_continuous_identity("stroke") +
    coord_fixed(clip = "off") + theme_void(base_family = FONT) +
    labs(title = paste0(gene, " N", paste(sites, collapse = ", N")),
         subtitle = paste0(comp, " \u00b7 ", gtc, "\n", sprintf("%.0f%% glycan atoms >4 \u00c5 from protein", 100 * free), if (nzchar(note)) paste0("\n", note) else "")) +
    theme(plot.title = element_text(size = 7, face = "bold", hjust = 0.5, family = FONT, margin = margin(0, 0, 1, 0)),
          plot.subtitle = element_text(size = 5.2, hjust = 0.5, family = FONT, lineheight = 0.9, colour = "grey20", margin = margin(0, 0, 2, 0)),
          plot.title.position = "plot", plot.margin = margin(top, 2, 1, 2))
}
snfg_leg22 <- function() {
  k <- names(SNFG_NAME); d <- data.frame(s = factor(k, levels = k), x = seq_along(k) * 1.4, y = 1)
  ggplot(d, aes(x, y)) + geom_point(aes(fill = s), shape = 21, size = 2.4, stroke = 0.2) + geom_text(aes(x = x + 0.18, label = s), hjust = 0, family = FONT, size = TXT) +
    annotate("point", x = max(d$x) + 1.6, y = 1, shape = 21, size = 2.4, fill = "grey70", stroke = 0.2) +
    annotate("text", x = max(d$x) + 1.78, y = 1, hjust = 0, family = FONT, size = TXT, label = "protein (pLDDT \u2265 50), shaded by depth; black: Asn") +
    scale_fill_manual(values = SNFG_NAME, guide = "none") + coord_cartesian(xlim = c(0.8, max(d$x) + 8)) + theme_void()
}
## one panel per modelled site (rows of 19b in rank order); first_only = TRUE keeps the best-ranked site of each gene
render_set22 <- function(genes, ncol, width_mm, first_only = FALSE, top = 1) {
  rg <- R("19b_reglyco_filled_run1.tsv"); need22(rg, c("rank", "gene", "asn_position", "observed_composition", "glytoucan_id"), "19b_reglyco_filled")
  rg <- rg[order(rg$rank), ]; rr <- rg[rg$gene %in% genes, ]; if (first_only) rr <- rr[!duplicated(rr$gene), ]
  rr <- rr[order(match(rr$gene, genes), rr$rank), ]
  pl <- lapply(seq_len(nrow(rr)), function(i) { r <- rr[i, ]; g <- r$gene
    note <- if (g == "CD109") "model glycan: one sialic acid fewer\n(closest available)" else if (g == "SUSD2") "GlycoShape ID link not confirmed" else ""
    tryCatch(render22(g, r$asn_position, r$glytoucan_id, gly22(r$observed_composition), note, width_mm, all_sites = rg$asn_position[rg$gene == g], top = top),
             error = function(e) ggplot() + annotate("text", x = 0, y = 0, label = paste(g, conditionMessage(e)), family = FONT, size = TXT, colour = "red") + theme_void()) })
  wrap_plots(pl, ncol = ncol) / snfg_leg22() + plot_layout(heights = c(ceiling(length(pl) / ncol), 0.09))
}
mk("c30_reglyco_main", "Re-Glyco models, four picks", function() render_set22(c("PECAM1", "CD55", "ICAM1", "CD44"), 4, 40, first_only = TRUE, top = 10), 180, 66)
mk("c31_reglyco_all", "Re-Glyco models, all ten sites (nine models)", function() {
  rg <- R("19b_reglyco_filled_run1.tsv"); g <- unique(rg$gene[order(rg$rank)]); render_set22(g, 5, 33) }, 180, 120)

## c32 controls overview (values from the verdict files and logs script 3 to script 21)
ctrl22 <- data.frame(stringsAsFactors = FALSE, matrix(ncol = 5, byrow = TRUE, dimnames = list(NULL, c("script", "analysis", "control", "value", "status")), c(
 "03", "B: tumour vs normal", "P1 positive control (POSTN N599, unadjusted)", "14 of 20 Changed up", "PASSED",
 "03", "B: tumour vs normal", "P2 natural null (label swap)", "0 Changed in 20 repeats", "PASSED",
 "03", "B: tumour vs normal", "P3 planted power", "rule met", "PASSED",
 "03", "B: subgroups", "P4 power at real subgroup sizes", "KEAP1 not sensitive", "PARTLY",
 "04", "B: tumour vs normal", "E: Equivalent label (E1, E2)", "both matrices, both seeds", "PASSED",
 "05", "B: subgroups", "F: subgroup power, E1, E2", "C2, KEAP1 sensitivity model not sensitive", "PARTLY",
 "06", "C: structure features", "Mapping checks (sequon, routes, recomputation)", "all checks", "PASSED",
 "07", "C: ranking test", "P5 planted control, K100", "rule met", "PASSED",
 "07", "C: ranking test", "P5 K15 fallback", "not needed (K100 used)", "FAILED",
 "09", "Cross-check", "Authors' tumour vs normal table", "Spearman 0.998 / 0.999", "PASSED",
 "10", "Data checks", "Controls 74 to 76 (replicates, shifts, plex)", "sets A and B", "PASSED",
 "11", "Tissue composition", "Score control, power, E1, E2", "ESTIMATE vs markers rho 0.47\u20130.67", "PASSED",
 "12", "C: fair re-test", "Fairness and power controls", "rule met", "PASSED",
 "12", "C: fair re-test", "Learned-model fairness control", "learned model not fair", "FAILED",
 "13", "Within-site change", "Power, null, E1 (main model)", "W0 identity guard 2.7e-15", "PASSED",
 "13", "Within-site change", "Power, C2 sensitivity model", "67.5%", "FAILED",
 "14", "Glycan steps", "Step and type power, null, E", "rule met", "PASSED",
 "14", "Glycan steps", "FUT8 enzyme control", "tumours rho 0.17, normals -0.12", "FAILED",
 "14", "Glycan steps", "Sialic acid enzyme control", "ST6GAL1 rho 0.42 / 0.37", "PASSED",
 "15", "Glycan traits", "Score power, null, E; glycoform control; enzyme shuffle", "rule met", "PASSED",
 "15", "Glycan traits", "Sialylation positive control", "normals p 0.037 vs 0.025", "FAILED",
 "16", "Variance parts", "Protein, glycan, composition, null, abundance scenarios", "both seed sets", "PASSED",
 "16", "Variance parts", "Site-dominated scenario", "shares off by 0.05\u20130.08", "FAILED",
 "17", "Structure and glycan type", "Planted, null, confounding, real permutation", "rule met", "PASSED",
 "17", "Structure and glycan type", "E2 for BR and HM", "Equivalent not reported", "FAILED",
 "17", "Structure and glycan type", "Part 2 null check", "0.096 vs 0.07", "FAILED",
 "18", "Receptor phosphorylation", "C1 positive control (pY1197 with pY1172, pY1092)", "rho 0.60, 0.69", "PASSED",
 "18", "Receptor phosphorylation", "C3 null", "0.04 / 0.035", "PASSED",
 "18", "Receptor phosphorylation", "C2 pair power (rho 0.4)", "no pair reached 0.80", "REPORTED",
 "19", "Enrichment", "C1 null (set A)", "0.0706 vs 0.07", "FAILED",
 "19", "Enrichment", "C2 planted-term recovery", "0.80 only for large terms", "REPORTED",
 "19", "Surface atlas", "A1 known surface receptors", "0.90", "PASSED",
 "19", "Surface atlas", "A2 topology", "0.864 vs 0.90", "FAILED",
 "20", "Survival", "Proliferation positive control", "HR 1.35 per SD", "PASSED",
 "20", "Survival", "Permutation null", "0.070 / 0.060", "PASSED",
 "20", "Survival", "Power at HR 1.3 per SD", "0.71\u20130.88", "REPORTED",
 "21", "Single-cell", "C1 marker genes", "3 of 8", "FAILED",
 "21", "Single-cell", "C2 label-shuffle null", "0.00005", "PASSED",
 "21", "Single-cell", "C3 planted power", "0.66", "FAILED",
 "21", "Single-cell", "C4 leave-one-study-out", "0.26 vs 0.10", "FAILED",
 "21", "Single-cell", "C5 Part 2 planted recovery", "0.58", "FAILED",
 "21", "Single-cell", "C6 Part 3 positive and null", "PTPRC, COL1A2; 0.050", "PASSED")))
stopifnot(nrow(ctrl22) == 42, all(ctrl22$status %in% names(COL_ST)), all(grepl("^[0-9]{2}$", ctrl22$script)))
## script 23: plain names for every control, the Methods section in place of the script number, rows in Methods order
## codes such as P1, K100, E1, C1 or Part 2 never reach a figure or table
TERMS23 <- "\\b(B1|B2|S3|S4|A_adj|A_unadj|A_comp|A_unc|K100|K15|P[1-5]|E[12]|Part [0-9]|[Ss]cripts?|[Aa]mendment|verdict|Tier|[Tt]est C|DC11|MAVISp)\\b"
term23 <- function(x) { x <- as.character(unlist(x)); x <- x[!is.na(x)]; sort(unique(regmatches(x, regexpr(TERMS23, x, perl = TRUE)))) }
sec23 <- c("03" = "2.2", "04" = "2.2", "05" = "2.5", "06" = "2.6", "07" = "2.6", "09" = "2.1", "10" = "2.1", "11" = "2.5", "12" = "2.6",
           "13" = "2.3", "14" = "2.4", "15" = "2.4", "16" = "2.3", "17" = "2.7", "18" = "2.9", "19" = "2.8", "20" = "2.9", "21" = "2.9")
ord23 <- c("09", "10", "03", "04", "16", "13", "14", "15", "05", "11", "06", "07", "12", "17", "19", "18", "20", "21")
an23 <- c("B: tumour vs normal" = "Tumour vs normal", "B: subgroups" = "Molecular subgroups", "C: structure features" = "Structural features",
          "C: ranking test" = "Structural ranking", "C: fair re-test" = "Fair re-test (post hoc)", "Cross-check" = "Cross-check with authors")
ct23 <- c("P1 positive control (POSTN N599, unadjusted)" = "Positive control, POSTN N599 (unadjusted)",
          "P2 natural null (label swap)" = "Natural null (tumour and normal labels swapped)",
          "P3 planted power" = "Planted change of known size (power)",
          "P4 power at real subgroup sizes" = "Power at the real subgroup sizes",
          "E: Equivalent label (E1, E2)" = "Equivalent label (wrong calls, recovery)",
          "F: subgroup power, E1, E2" = "Subgroup power and Equivalent label checks",
          "P5 planted control, K100" = "Planted association, 100 sites",
          "P5 K15 fallback" = "Planted association, 15 sites (fallback)",
          "Controls 74 to 76 (replicates, shifts, plex)" = "Replicates, sample shifts, plex balance",
          "Score control, power, E1, E2" = "Score check, power, Equivalent label checks",
          "Power, null, E1 (main model)" = "Power, null, Equivalent label (main model)",
          "Power, C2 sensitivity model" = "Power, cluster C2 complete-case model",
          "Step and type power, null, E" = "Step and type power, null, Equivalent label",
          "Score power, null, E; glycoform control; enzyme shuffle" = "Power, null, Equivalent, glycoform, enzyme shuffle",
          "E2 for BR and HM" = "Equivalent recovery, BR and HM",
          "Part 2 null check" = "Null check, structure and site-level change",
          "C1 positive control (pY1197 with pY1172, pY1092)" = "Positive control (pY1197 with pY1172, pY1092)",
          "C3 null" = "Null", "C2 pair power (rho 0.4)" = "Pair power (rho 0.4)",
          "C1 null (set A)" = "Null check (seed set A)", "C2 planted-term recovery" = "Planted-term recovery",
          "A1 known surface receptors" = "Known surface receptors", "A2 topology" = "Topology check",
          "C1 marker genes" = "Marker genes", "C2 label-shuffle null" = "Label-shuffle null", "C3 planted power" = "Planted power",
          "C4 leave-one-study-out" = "Leave-one-study-out", "C5 Part 2 planted recovery" = "Planted recovery, comparison with normal range",
          "C6 Part 3 positive and null" = "Positive and null, composition-adjusted bulk")
va23 <- c("C2, KEAP1 sensitivity model not sensitive" = "Cluster C2, KEAP1 not sensitive (complete-case)",
          "not needed (K100 used)" = "not needed (100-site version used)", "W0 identity guard 2.7e-15" = "identity check 2.7e-15",
          "sets A and B" = "both seed sets")
miss23 <- c(setdiff(names(ct23), ctrl22$control), setdiff(names(va23), ctrl22$value), setdiff(names(an23), ctrl22$analysis), setdiff(ctrl22$script, names(sec23)))
if (length(miss23)) { ERR["controls_names"] <- paste("not matched:", paste(miss23, collapse = " | ")); lg("CONTROLS MAP not matched: ", paste(miss23, collapse = " | ")) }
ctrl23 <- ctrl22
ctrl23$section <- unname(sec23[ctrl23$script]); ctrl23$section[ctrl23$analysis == "B: subgroups"] <- "2.5"
ctrl23$section <- sub("^2\\.", "4.", ctrl23$section)
ctrl23$control <- ifelse(ctrl23$control %in% names(ct23), unname(ct23[ctrl23$control]), ctrl23$control)
ctrl23$value <- ifelse(ctrl23$value %in% names(va23), unname(va23[ctrl23$value]), ctrl23$value)
ctrl23$analysis <- ifelse(ctrl23$analysis %in% names(an23), unname(an23[ctrl23$analysis]), ctrl23$analysis)
ctrl23 <- ctrl23[order(ctrl23$section, match(ctrl23$script, ord23), seq_len(nrow(ctrl23))), c("section", "analysis", "control", "value", "status")]
rownames(ctrl23) <- NULL
lg("Controls overview: ", nrow(ctrl23), " rows, sections ", paste(unique(ctrl23$section), collapse = " "), "; TERM CHECK: ", paste(c(term23(ctrl23), "none")[1], collapse = ", "))
if (length(term23(ctrl23))) lg("  TERM CHECK controls, left: ", paste(term23(ctrl23), collapse = ", "))

## script 23: plain words for code values left in the supplementary sheets; pre-specified labels keep their words, suffixes become words
rk23 <- c(S4 = "Structural score, four features", S3 = "Structural score, three features", A_adj = "Abundance, protein-adjusted",
          A_unadj = "Abundance, unadjusted", A_comp = "Abundance, composition-adjusted", A_unc = "Abundance, uncentred")
lrt23 <- c(S4_given_nuisance_and_A_adj = "Structure added to nuisance + abundance", A_adj_given_nuisance_and_S4 = "Abundance added to nuisance + structure",
           S4_given_nuisance_only = "Structure added to nuisance")
set23 <- function(s) { s <- sub("^TvN_adj_", "Tumour vs normal, protein-adjusted, ", s); s <- sub("^TvN_W_", "Within site, ", s)
  s <- sub("^SG_(C[1-4])_adj_", "Cluster \\1 vs rest, protein-adjusted, ", s); s <- sub("^SG_([A-Z0-9]+)_adj_", "\\1 mutant vs WT, protein-adjusted, ", s)
  s <- sub(", any$", ", any change", s); gsub("_", " ", s) }
lab23 <- function(x) { x <- gsub("shared program ", "shared programme ", x, fixed = TRUE); x <- sub("_control_FAILED$", " (descriptive, control failed)", x); x <- sub("_null_check_FAILED$", " (descriptive, null check failed)", x)
  x[x %in% "control_FAILED"] <- "Topology check failed (ranks descriptive)"; x }
map23 <- function(v, m) ifelse(v %in% names(m), unname(m[v]), v)
clean23 <- function(sh) {
  v <- sh$S3_subgroup_summary$label_source
  if (!is.null(v)) { lg("  S3 label_source values before: ", paste(sort(unique(v)), collapse = ", "))
    sh$S3_subgroup_summary$label_source <- map23(v, c(P4 = "Power control at the real subgroup sizes", F = "Power control, complete-case model")) }
  for (k in c("ranking1", "ranking2")) if (!is.null(sh$S6_structural_ranking[[k]])) sh$S6_structural_ranking[[k]] <- map23(sh$S6_structural_ranking[[k]], rk23)
  if (!is.null(sh$S7_ranking_lrt$test)) sh$S7_ranking_lrt$test <- map23(sh$S7_ranking_lrt$test, lrt23)
  nm9 <- names(sh$S9_within_site_summary); nm9[nm9 == "E1"] <- "equivalent_wrong_call_check"; nm9[nm9 == "E2"] <- "equivalent_recovery_check"
  names(sh$S9_within_site_summary) <- nm9
  for (s in c("S18_enrichment_terms", "S19_enrichment_summary")) if (!is.null(sh[[s]]$set)) sh[[s]]$set <- set23(sh[[s]]$set)
  for (s in names(sh)) for (k in names(sh[[s]])) if (is.character(sh[[s]][[k]])) sh[[s]][[k]] <- lab23(sh[[s]][[k]])
  st23 <- c(PASSED = "Passed", FAILED = "Failed", PARTLY = "Passed with labelled exceptions", REPORTED = "Reported, no rule")
  sh$S28_controls_overview$status <- map23(sh$S28_controls_overview$status, st23)
  for (s in names(sh)) { tt <- c(term23(sub("^S[0-9]+_", "", s)), term23(names(sh[[s]])), term23(sh[[s]][vapply(sh[[s]], is.character, TRUE)]))
    if (length(tt)) lg("  TERM CHECK sheet ", s, ", left: ", paste(unique(tt), collapse = ", ")) }
  sh }

mk("c32_controls", "Controls overview", function() {
  d <- ctrl23; n <- nrow(d); d$y <- rev(seq_len(n)); stt <- c(PASSED = "Passed", FAILED = "Failed", PARTLY = "Passed with labelled exceptions", REPORTED = "Reported, no rule")
  first <- !duplicated(paste(d$section, d$analysis)); firsts <- !duplicated(d$section)
  ## script 22: columns moved left so the longest value (about 42 characters) ends before the status tile
  ggplot(d) + geom_tile(aes(x = 4.55, y = y, fill = status), width = 0.4, height = 0.8) +
    geom_text(data = d[firsts, ], aes(x = 0.1, y = y, label = section), hjust = 0, family = FONT, size = TXT, fontface = "bold") +
    geom_text(data = d[first, ], aes(x = 0.33, y = y, label = analysis), hjust = 0, family = FONT, size = TXT) +
    geom_text(aes(x = 1.12, y = y, label = control), hjust = 0, family = FONT, size = TXT) +
    geom_text(aes(x = 2.70, y = y, label = value), hjust = 0, family = FONT, size = TXT, colour = "grey25") +
    annotate("text", x = c(0.1, 0.33, 1.12, 2.70, 4.55), y = n + 1.2, label = c("Methods", "Analysis", "Control", "Value", "Status"),
             hjust = c(0, 0, 0, 0, 0.5), family = FONT, size = TXT, fontface = "bold") +
    geom_hline(yintercept = d$y[first] + 0.5, linewidth = 0.15, colour = "grey75") +
    scale_fill_manual(values = COL_ST, labels = stt, name = NULL) + coord_cartesian(xlim = c(0.05, 4.85), ylim = c(0.4, n + 1.6), expand = FALSE) +
    theme_void(base_family = FONT) + theme(legend.position = "bottom", legend.text = element_text(size = 6.5), legend.key.size = unit(3, "mm"))
}, 180, 175)

## c33 cross-check with the authors (script 09)
mk("c33_crosscheck", "Cross-check with the published table", function() {
  g <- R("09_X_glycoform_merged_run1.tsv"); p <- R("09_X_protein_merged_run1.tsv")
  d <- rbind(data.frame(k = "Glycoforms", x = g$auth_lfc_mean, y = g$logFC_unadj), data.frame(k = "Proteins", x = p$auth_lfc_mean, y = p$ours_mean_diff))
  d <- d[is.finite(d$x) & is.finite(d$y), ]
  rr <- do.call(rbind, lapply(split(d, d$k), function(z) data.frame(k = z$k[1], lab = sprintf("n %s, Spearman %.3f", fmtn(nrow(z)), rho22(z$x, z$y)))))
  ggplot(d, aes(x, y)) + geom_bin_2d(bins = 70) + scale_fill_gradient(low = "#DCE6F0", high = "#08306B", transform = "log10", name = "Count") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.25) + facet_wrap(~k, scales = "free") +
    geom_text(data = rr, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.4, family = FONT, size = TXT) +
    labs(x = "Published tumour vs normal log2 fold change (mean)", y = "This study, log2 fold change (unadjusted)", title = "Cross-check with the Notebook authors' table") + theme_p1()
}, 140, 65)

## c34 sample shifts (script 10)
mk("c34_shifts", "Sample centring shift, tumour vs normal", function() {
  s <- R("10_X75_pair_shifts.tsv"); need22(s, c("d"), "10_X75_pair_shifts")
  ggplot(s, aes(d)) + geom_histogram(bins = 30, fill = "#8C8C8C", colour = "white", linewidth = 0.1) +
    geom_vline(xintercept = median(s$d), linetype = 2, linewidth = 0.3) +
    labs(x = "Shift, tumour minus normal (log2)", y = "Pairs", title = "Per-sample centring shift",
         subtitle = sprintf("%d pairs, median %.2f log2", nrow(s), median(s$d))) + theme_p1()
}, 70, 55)

## c35 changed calls kept after composition adjustment (script 11)
mk("c35_comp_kept", "Changed calls kept after composition adjustment", function() {
  c1 <- R("11_comp_vs_primary_run1.tsv"); c1 <- c1[c1$matrix == "adjusted", ]
  c1$name <- ifelse(c1$test == "TvN", "Tumour vs normal", CMP_LAB[c1$test]); c1$name <- factor(c1$name, levels = rev(c("Tumour vs normal", CMP_LAB[CMP])))
  d <- rbind(data.frame(name = c1$name, k = "Changed, primary", v = c1$X_changed), data.frame(name = c1$name, k = "Kept, same direction", v = c1$X_changed_same_direction_in_Y))
  ggplot(d, aes(name, v, fill = k)) + geom_col(position = position_dodge(0.75), width = 0.7) + coord_flip() +
    geom_text(aes(label = fmtn(v)), position = position_dodge(0.75), hjust = -0.15, family = FONT, size = 1.9) +
    scale_fill_manual(values = c("Changed, primary" = "#BDBDBD", "Kept, same direction" = "#4D4D4D"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(y = "Protein-adjusted Changed glycoforms", x = NULL, title = "Composition adjustment", subtitle = "No call reversed direction") + theme_p1() + theme(legend.position = "bottom")
}, 90, 65)

## c53 paired composition scores
mk("c53_composition_pairs", "Stromal and immune scores, paired", function() {
  s <- R("11_X_scores_per_sample_run1.tsv"); pp <- intersect(s$participant[s$type == "T"], s$participant[s$type == "N"]); s <- s[s$participant %in% pp, ]
  d <- rbind(data.frame(participant = s$participant, type = s$type, k = "Stromal score", v = s$stromal), data.frame(participant = s$participant, type = s$type, k = "Immune score", v = s$immune))
  d$type2 <- factor(ifelse(d$type == "T", "Tumour", "Normal"), levels = c("Normal", "Tumour"))
  ggplot(d, aes(type2, v, group = participant)) + geom_line(linewidth = 0.15, colour = "grey60", alpha = 0.6) + geom_point(aes(colour = type2), size = 0.5) +
    facet_wrap(~k, scales = "free_y") + scale_colour_manual(values = COL_TN, guide = "none") + scale_x_discrete(expand = expansion(add = 0.45)) +
    labs(x = NULL, y = "ESTIMATE score", title = "Tissue composition, paired", subtitle = sprintf("%d pairs; tumours lower\nin both scores", length(pp))) + theme_p1() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.spacing.x = unit(2, "mm"))
}, 75, 65)

## c36 nuisance-only simulation (script 12)
mk("c36_nuisance_sim", "False calls of the pooled metric", function() {
  s <- R("12_C_controls_summary.tsv"); need22(s, c("set", "arm", "pool_Abundance_better", "strat_Abundance_better", "pool_Structure_better", "strat_Structure_better"), "12_C_controls_summary")
  d <- rbind(data.frame(set = s$set, arm = s$arm, m = "Pooled AUROC", k = "Abundance better", v = s$pool_Abundance_better),
             data.frame(set = s$set, arm = s$arm, m = "Stratified AUROC", k = "Abundance better", v = s$strat_Abundance_better),
             data.frame(set = s$set, arm = s$arm, m = "Pooled AUROC", k = "Structure better", v = s$pool_Structure_better),
             data.frame(set = s$set, arm = s$arm, m = "Stratified AUROC", k = "Structure better", v = s$strat_Structure_better))
  d$set <- c(A_run1 = "Seed set 1", B_run1 = "Seed set 2")[as.character(d$set)]
  d$arm <- factor(sub("^N nuisance only$", "Nuisance only", gsub("_", " ", d$arm)), levels = c("A strong", "A weak", "Nuisance only", "S strong", "S weak"))
  ggplot(d, aes(arm, v, colour = m, shape = set)) + geom_point(size = 1.5, position = position_dodge(0.6)) + facet_grid(. ~ k) +
    scale_colour_manual(values = c("Pooled AUROC" = "#B35806", "Stratified AUROC" = "#4D4D4D"), name = NULL) + scale_y_continuous(labels = scales::percent) +
    labs(y = "Share of simulations with the call", x = NULL, shape = NULL, title = "Simulated data (post hoc)",
         subtitle = "Nuisance-only arms show false calls of the pooled metric") + theme_p1() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 35, hjust = 1))
}, 120, 70)

## c37 glycan step network (script 14)
mk("c37_step_network", "Composition network of one-sugar steps", function() {
  nd <- R("14_nodes_run1.tsv"); ed <- R("14_edges_run1.tsv"); need22(nd, c("glycan", "N", "H", "F", "S", "n_sites"), "14_nodes")
  nd <- nd[nd$n_sites >= 3, ]; nd$x <- nd$H + 0.16 * pmin(nd$F, 4) - 0.32; nd$y <- nd$N + 0.16 * pmin(nd$S, 4) - 0.32
  ed <- ed[ed$from %in% nd$glycan & ed$to %in% nd$glycan & ed$n_sites >= 3, ]
  ed$x <- nd$x[match(ed$from, nd$glycan)]; ed$y <- nd$y[match(ed$from, nd$glycan)]; ed$xend <- nd$x[match(ed$to, nd$glycan)]; ed$yend <- nd$y[match(ed$to, nd$glycan)]
  m <- 0.6
  ggplot() + geom_segment(data = ed[order(abs(ed$median_logFC)), ], aes(x, y, xend = xend, yend = yend, colour = median_logFC), linewidth = 0.35) +
    geom_point(data = nd, aes(x, y, size = n_sites), shape = 21, fill = "white", colour = "grey25", stroke = 0.2) +
    scale_colour_gradient2(low = DOWN, mid = "#E5E5E5", high = UP, limits = c(-m, m), oob = scales::squish, name = "Median step\nchange (log2)") +
    scale_size(range = c(0.4, 2.6), name = "Sites") + scale_x_continuous(breaks = 2:12) + scale_y_continuous(breaks = 2:8) +
    labs(x = "Hexose (H)", y = "HexNAc (N)", title = "One-sugar step network", subtitle = "Within each H \u00d7 N cell: fucose count to the right, sialic acid count upward; nodes and steps at \u2265 3 sites") +
    theme_p1() + theme(panel.grid.major = element_line(linewidth = 0.15, colour = "grey92"))
}, 140, 100)

## c38 first-fucose score against FUT8 protein (control failed)
mk("c38_f01_fut8", "First-fucose step and FUT8 protein", function() {
  s <- R("14_sample_scores.tsv"); need22(s, c("type", "score_F01", "prot_FUT8"), "14_sample_scores")
  s$type2 <- ifelse(s$type == "T", "Tumour", "Normal"); s <- s[is.finite(s$score_F01) & is.finite(s$prot_FUT8), ]
  rr <- do.call(rbind, lapply(split(s, s$type2), function(z) data.frame(type2 = z$type2[1], lab = sprintf("%s: rho %.2f (n %d)", z$type2[1], rho22(z$prot_FUT8, z$score_F01), nrow(z)))))
  rr$y <- c(Inf, Inf); rr$vj <- c(1.4, 2.8)[seq_len(nrow(rr))]
  ggplot(s, aes(prot_FUT8, score_F01, colour = type2)) + geom_point(size = 0.7) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4) +
    geom_text(data = rr, aes(x = -Inf, y = y, label = lab, vjust = vj), hjust = -0.05, family = FONT, size = TXT) +
    scale_colour_manual(values = COL_TN, name = NULL) +
    labs(x = "FUT8 protein (log2, centred)", y = "First-fucose step score (log2)", title = "Enzyme control", subtitle = "Pre-specified FUT8 control failed") +
    theme_p1() + theme(legend.position = "none")
}, 75, 65)

## c39 trait-enzyme correlations (script 15)
mk("c39_trait_enzyme", "Trait and enzyme correlations", function() {
  e <- R("15_enzyme_primary_run1.tsv"); need22(e, c("pair", "source", "group", "rho"), "15_enzyme_primary")
  e$col <- paste(ifelse(e$source == "prot", "Protein", "RNA"), ifelse(e$group == "T", "tumours", "normals"))
  m <- max(abs(e$rho), na.rm = TRUE)
  ggplot(e, aes(col, factor(pair, levels = rev(unique(pair))), fill = rho)) + geom_tile(colour = "white", linewidth = 0.4) + gt22(aes(label = sprintf("%.2f", rho))) +
    scale_fill_gradient2(low = DOWN, mid = "#F7F7F7", high = UP, limits = c(-m, m), name = "Spearman") + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Glycan traits and their enzymes", subtitle = "Sialylation positive control failed: readings descriptive") + theme_p1() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1))
}, 85, 70)

## c41, c42 receptor phosphorylation (script 18)
mk("c41_phospho_egfr", "EGFR glycoforms and tyrosine phosphorylation", function() {
  a <- R("18_A_EGFR_pairs_run1.tsv"); need22(a, c("glyco_site", "glycan", "phospho_site", "rho", "lo", "hi", "sia", "rho80", "n"), "18_A_EGFR_pairs")
  a$name <- paste0("N", a$glyco_site, " ", gly22(a$glycan), " \u00d7 p", a$phospho_site); a <- a[order(a$phospho_site, a$rho), ]
  a$name <- make.unique(a$name, sep = " "); a$name <- factor(a$name, levels = a$name); a$sia2 <- ifelse(a$sia > 0, "Sialylated glycoform", "Not sialylated")
  ggplot(a, aes(rho, name)) + geom_vline(xintercept = 0, linewidth = 0.25) +
    geom_point(aes(x = rho80), shape = "|", size = 2, colour = "grey55") + geom_point(aes(x = -rho80), shape = "|", size = 2, colour = "grey55") +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = sia2), linewidth = 0.4) + geom_point(aes(colour = sia2), size = 1.3) +
    gt22(aes(x = 1.02, label = n), hjust = 0, colour = "grey30", size = 1.8) +
    scale_colour_manual(values = c("Sialylated glycoform" = "#A54399", "Not sialylated" = "#4D4D4D"), name = NULL) + coord_cartesian(xlim = c(-1, 1.12)) +
    labs(x = "Partial Spearman rho, protein-adjusted (95% CI)", y = NULL, title = "EGFR glycoforms and pY sites",
         subtitle = "Grey ticks: smallest rho detectable with 80% power; right: tumours") + theme_p1() + theme(legend.position = "bottom")
}, 100, 80)
mk("c42_phospho_panel", "Receptor panel heatmap", function() {
  b <- R("18_B_panel_pairs_run1.tsv"); need22(b, c("gene", "glyco_site", "glycan", "phospho_site", "rho"), "18_B_panel_pairs")
  b$gly <- paste0("N", b$glyco_site, " ", gly22(b$glycan))
  ggplot(b, aes(phospho_site, gly, fill = rho)) + geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = DOWN, mid = "#F7F7F7", high = UP, limits = c(-0.6, 0.6), oob = scales::squish, name = "Partial\nrho") +
    facet_grid(. ~ gene, scales = "free", space = "free") + labs(x = "Phosphosite (precursor numbering)", y = NULL, title = "Receptor panel",
    subtitle = "No pair powered; all labels Not clear, test not sensitive") + theme_p1() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5), axis.text.y = element_text(size = 5.5))
}, 180, 120)

## c43 enrichment, c44 shortlist, c45 atlas funnel (script 19)
mk("c43_enrichment", "Terms passing at least one test", function() {
  e <- R("19_enrich_run1.tsv"); e <- e[e$label %in% c("Enriched_null_check_FAILED", "Fisher_only_size_not_supported"), ]
  e <- e[order(e$p_mh), ][seq_len(min(30, nrow(e))), ]; e$or_mh[!is.finite(e$or_mh)] <- NA
  e$term <- ifelse(nchar(e$term_name) > 50, paste0(substr(e$term_name, 1, 48), "..."), e$term_name)
  e$lab <- ifelse(e$label == "Enriched_null_check_FAILED", "Both tests (null check failed)", "Fisher only (size not supported)")
  ## readable gene-set names for the strips
  sl <- function(s) { s <- sub("^TvN_adj_", "Tumour vs normal, ", s); s <- sub("^TvN_W_", "Within site, ", s)
    s <- sub("^SG_(C[1-4])_adj_", "Cluster \\1 vs rest, ", s); s <- sub("^SG_([A-Z0-9]+)_adj_", "\\1 mutant vs WT, ", s)
    s <- sub(", any$", ", any change", s); gsub("_", " ", s) }
  e$set2 <- sl(e$set)
  ggplot(e, aes(or_mh, factor(term, levels = rev(unique(term))))) + geom_vline(xintercept = 1, linewidth = 0.25) +
    geom_point(aes(colour = lab, size = flagged_in_term)) + facet_grid(set2 ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(22)) + scale_x_log10() +
    scale_colour_manual(values = c("Both tests (null check failed)" = "#5E3C99", "Fisher only (size not supported)" = "#BDBDBD"), name = NULL) +
    scale_size(range = c(0.8, 3), name = "Genes") +
    labs(x = "Size-adjusted odds ratio (log scale)", y = NULL, title = "Gene-set over-representation", subtitle = "Top 30 terms by size-adjusted P; no robust term") +
    theme_p1() + theme(strip.text.y = element_text(angle = 0, hjust = 0, size = 5.5), strip.clip = "off", axis.text.y = element_text(size = 5.5), legend.position = "bottom")
}, 180, 130)
mk("c44_shortlist", "Shortlist of changed, accessible sites", function() {
  s <- R("19_shortlist_run1.tsv"); s <- s[s$shortlist %in% c(TRUE, "TRUE"), ]
  tb <- as.data.frame(table(s$known_status, s$direction)); names(tb) <- c("k", "dir", "n"); tb <- tb[tb$n > 0, ]
  tb$k <- gsub("_", " ", tb$k)
  ggplot(tb, aes(n, reorder(k, n, sum), fill = dir)) + geom_col(width = 0.65) +
    scale_fill_manual(values = c(up = UP, down = DOWN, mixed = "#984EA3"), name = NULL) +
    labs(x = "Sites", y = NULL, title = "Shortlist", subtitle = sprintf("%d changed sites with RSA \u2265 0.25 and pLDDT \u2265 70", nrow(s))) + theme_p1() + theme(legend.position = "bottom")
}, 90, 55)
mk("c45_atlas_funnel", "Atlas selection", function() {
  a <- R("19_atlas_sites_run1.tsv")
  f <- data.frame(step = c("Up, protein-adjusted and unadjusted (glycoforms)", "On a mapped site", "On a SURFY surface protein", "Asn in an extracellular segment",
                           "Also up within site", "Atlas sites", "Accessible atlas sites", "Atlas sites also up within site"),
                  n = c(439, 438, 140, 140, 50, nrow(a), sum(a$accessible %in% TRUE), length(unique(a$site_id[a$tier == 1]))),
                  unit = c(rep("Glycoforms", 5), rep("Sites", 3)))
  f$step <- factor(f$step, levels = rev(f$step))
  ggplot(f, aes(n, step, fill = unit)) + geom_col(width = 0.65) + gt22(aes(label = n), hjust = -0.2) +
    scale_fill_manual(values = c(Glycoforms = "#B2ABD2", Sites = "#5E3C99"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.22)), breaks = scales::breaks_pretty(3)) +
    labs(x = "Count", y = NULL, title = "Atlas funnel", subtitle = "Glycoforms and sites kept at each selection step") + theme_p1() + theme(legend.position = "bottom")
}, 100, 55)

## c46, c47, c48 survival (script 20)
EXP <- c(FUT8 = "FUT8", ST6GAL1 = "ST6GAL1", ST3GAL4 = "ST3GAL4", MGAT5 = "MGAT5", MGAT1 = "MGAT1", ENZ_UP_SCORE = "Tumour-up enzyme score",
         PROXY_F = "Fucosylation proxy", PROXY_S = "Sialylation proxy", PROXY_F01 = "First-fucose proxy", PROLIF = "Proliferation (positive control)")
mk("c46_survival_forest", "Overall survival, all models", function() {
  m <- R("20_models_run1.tsv"); pc <- R("20_posctrl_run1.tsv"); pc$family <- "control"; pc$model <- "main"
  cc <- c("exposure", "family", "model", "HR", "HR_lo", "HR_hi", "p"); d <- rbind(m[, cc], pc[, cc])
  lb <- rbind(R("20_primary_run1.tsv")[, c("exposure", "label")], R("20_secondary_run1.tsv")[, c("exposure", "label")])
  mm <- c(main = "Main: age, sex, stage", unadjusted = "Unadjusted", sens_smoke_purity = "+ smoking, purity (n 147)", os_5y = "OS censored at 5 years", pfi = "Progression-free interval")
  d$mod <- mm[d$model]; d$name <- EXP[d$exposure]; lev <- unname(EXP[EXP %in% d$name]); glev <- unname(mm)
  d$yy <- dodge22(d$name, d$mod, lev, glev, 0.75)
  lb$yy <- match(EXP[lb$exposure], rev(lev))
  ggplot(d, aes(HR, yy)) + annotate("rect", xmin = 0.8, xmax = 1.25, ymin = -Inf, ymax = Inf, fill = "grey93") + geom_vline(xintercept = 1, linewidth = 0.25) +
    geom_linerange(aes(xmin = HR_lo, xmax = HR_hi, colour = mod), linewidth = 0.35) + geom_point(aes(colour = mod), size = 1.1) +
    geom_text(data = lb, aes(x = 2.3, y = yy, label = sub(", not sensitive", ", test not sensitive", short22(label), fixed = TRUE)), hjust = 0, family = FONT, size = 1.9) +
    yaxis22(lev) + scale_x_log10(breaks = c(0.5, 0.8, 1, 1.25, 2), labels = c("0.5", "0.8", "1", "1.25", "2")) + coord_cartesian(xlim = c(0.45, 6.2), clip = "off") +
    scale_colour_manual(values = setNames(c("black", "#7F7F7F", "#1B9E77", "#E08214", "#7570B3"), glev), name = NULL) +
    labs(x = "Hazard ratio per SD (95% CI, log scale)", y = NULL, title = "TCGA LUAD survival (484 patients, 177 deaths)",
         subtitle = "Shaded: equivalence margin 0.8\u20131.25; right: pre-specified label of the main model") + theme_p1() +
    theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
}, 140, 100)
mk("c47_km", "Kaplan-Meier curves, median split", function() {
  k <- R("20_km_run1.tsv"); lr <- R("20_km_logrank_run1.tsv"); need22(k, c("exposure", "group", "time", "surv"), "20_km")
  k0 <- unique(k[, c("exposure", "group")]); k0$time <- 0; k0$surv <- 1; k <- rbind(k0, k[, c("exposure", "group", "time", "surv")])
  k$name <- factor(EXP[k$exposure], levels = EXP); lr$name <- factor(EXP[lr$exposure], levels = EXP)
  cols <- c(low = DOWN, high = UP); og <- setdiff(unique(k$group), names(cols)); if (length(og)) cols <- c(cols, setNames(rep("grey40", length(og)), og))
  ggplot(k, aes(time / 365.25, surv, colour = group)) + geom_step(linewidth = 0.35) + facet_wrap(~name, ncol = 3) +
    geom_text(data = lr, aes(x = Inf, y = Inf, label = sprintf("log-rank P %s", pfmt22(logrank_p))), inherit.aes = FALSE, hjust = 1.05, vjust = 1.5, family = FONT, size = 1.9) +
    scale_colour_manual(values = cols, labels = c(low = "Below median", high = "Above median"), name = NULL) + scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Years", y = "Overall survival", title = "Median split (descriptive)") + theme_p1() + theme(legend.position = "bottom")
}, 140, 120)
mk("c48_survival_screen", "Exploratory gene screens", function() {
  s <- R("20_screen_run1.tsv"); need22(s, c("gene", "list", "HR", "HR_lo", "HR_hi", "p_BH"), "20_screen")
  s$sig <- ifelse(s$p_BH < 0.05, "BH < 0.05", "BH \u2265 0.05"); s <- s[order(s$list, s$HR), ]; s$gl <- paste(s$list, s$gene); s$gl <- factor(s$gl, levels = s$gl)
  ll <- c(panel21 = "21-enzyme panel"); s$list2 <- ifelse(s$list %in% names(ll), ll[s$list], "Atlas genes (mRNA)")
  ggplot(s, aes(HR, gl)) + geom_vline(xintercept = 1, linewidth = 0.25) + geom_linerange(aes(xmin = HR_lo, xmax = HR_hi, colour = sig), linewidth = 0.35) +
    geom_point(aes(colour = sig), size = 1.1) + facet_grid(list2 ~ ., scales = "free_y", space = "free_y") + scale_y_discrete(labels = function(x) sub("^\\S+ ", "", x)) +
    scale_x_log10() + scale_colour_manual(values = c("BH < 0.05" = "#C51B7D", "BH \u2265 0.05" = "#7F7F7F"), name = NULL) +
    labs(x = "Hazard ratio per SD (95% CI)", y = NULL, title = "Exploratory screens", subtitle = "mRNA of the carrier gene, not the glycoform") + theme_p1() +
    theme(legend.position = "bottom", strip.text.y = element_text(angle = 0, hjust = 0))
}, 90, 120)

## c49, c50 single cell (script 21)
mk("c49_dotplot", "Single-cell dot plot", function() {
  dp <- R("21_dotplot_run1.tsv"); lo <- R("21_localisation_run1.tsv"); need22(dp, c("group", "compartment", "gene", "frac_expressing", "mean_lognorm"), "21_dotplot")
  fam <- setNames(lo$family, lo$gene); fl <- c(primary = "Primary enzymes", panel_other = "Other panel enzymes", atlas = "Atlas genes", marker = "Markers")
  dp$fam <- factor(fl[fam[dp$gene]], levels = fl); dp$gene <- factor(dp$gene, levels = rev(lo$gene))
  cl <- c(Tumour = "Tumour cells", Epithelial = "Epithelial", EpiTum = "Epithelial", Stroma = "Stroma", Endothelial = "Endothelial", T_NK = "T and NK",
          B_plasma = "B and plasma", Myeloid = "Myeloid", Mast = "Mast")
  dp$comp <- factor(cl[dp$compartment], levels = unique(cl))
  dp$grp <- factor(ifelse(dp$group == "LUAD", "LUAD\n(11 donors)", "Adjacent normal\n(40 donors)"), levels = c("LUAD\n(11 donors)", "Adjacent normal\n(40 donors)"))
  dp$z <- ave(dp$mean_lognorm, dp$gene, FUN = function(v) if (sd(v) > 0) (v - mean(v)) / sd(v) else 0)
  ggplot(dp, aes(comp, gene)) + geom_point(aes(size = frac_expressing, colour = z)) +
    facet_grid(fam ~ grp, scales = "free", space = "free", labeller = labeller(fam = label_wrap_gen(11), grp = label_value)) +
    scale_x_discrete(expand = expansion(add = 0.7)) +
    scale_size(range = c(0.1, 2.6), labels = scales::percent, name = "Cells expressing") +
    scale_colour_gradient2(low = DOWN, mid = "#EFEFEF", high = UP, name = "Mean (z by gene)") +
    labs(x = NULL, y = NULL, title = "Human Lung Cell Atlas", subtitle = "Descriptive; localisation controls failed") + theme_p1() +
    theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 6), axis.text.y = element_text(size = 5.5), strip.text.y = element_text(angle = 0, hjust = 0),
          panel.grid.major = element_line(linewidth = 0.1, colour = "grey92"), panel.spacing.x = unit(2, "mm"),
          legend.position = "bottom", legend.box = "horizontal", legend.title = element_text(size = 6.5), legend.key.width = unit(4, "mm"),
          legend.title.position = "top") +
    guides(size = guide_legend(nrow = 1))
}, 150, 175)
mk("c50_localisation", "Donor pseudobulk medians", function() {
  lo <- R("21_localisation_run1.tsv"); mc <- grep("^med_", names(lo), value = TRUE)
  d <- do.call(rbind, lapply(mc, function(m) data.frame(gene = lo$gene, family = lo$family, comp = sub("^med_", "", m), v = lo[[m]], lab = lo$label_final)))
  d$z <- ave(d$v, d$gene, FUN = function(v) if (isTRUE(sd(v, na.rm = TRUE) > 0)) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE) else 0)
  d$gl <- paste0(d$gene, "  [", short22(d$lab), "]"); d$gl <- factor(d$gl, levels = rev(unique(d$gl[order(match(d$gene, lo$gene))])))
  cl <- c(EpiTum = "Epithelial and tumour", Stroma = "Stroma", Endothelial = "Endothelial", T_NK = "T and NK", B_plasma = "B and plasma", Myeloid = "Myeloid", Mast = "Mast")
  d$comp <- factor(cl[d$comp], levels = cl)
  ggplot(d, aes(comp, gl, fill = z)) + geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = DOWN, mid = "#F7F7F7", high = UP, name = "Median (z by gene)", na.value = "grey90") + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "LUAD donor pseudobulk", subtitle = "Labels in brackets carry the failed-control suffix") + theme_p1() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6), axis.text.y = element_text(size = 5.3), axis.line = element_blank(), axis.ticks = element_blank(),
          legend.position = "bottom", legend.title = element_text(size = 6.5), legend.key.width = unit(5, "mm"), legend.title.position = "top")
}, 130, 175)

## c52 subgroup volcano grid
mk("c52_subgroup_volcanoes", "Subgroup volcanoes, protein-adjusted", function() {
  d <- do.call(rbind, lapply(CMP, function(cm) { g <- R(paste0("05_SG_glyco_", cm, "_run1.tsv"))
    data.frame(cmp = CMP_LAB[[cm]], lfc = g$logFC_adj, p = g$p_adj, cat = cat22(g$label_adj)) }))
  d <- d[is.finite(d$lfc) & is.finite(d$p), ]; d$y <- -log10(pmax(d$p, 1e-300)); d$cmp <- factor(d$cmp, levels = CMP_LAB[CMP])
  d <- d[order(match(d$cat, c("Not tested", "Inconclusive", "Equivalent", "Changed down", "Changed up"))), ]
  ggplot(d, aes(lfc, y, colour = cat)) + geom_point(size = 0.3, stroke = 0) + facet_wrap(~cmp, ncol = 3) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = 2, linewidth = 0.2, colour = "grey40") + scale_colour_manual(values = COL_LAB, name = NULL) +
    labs(x = "log2 fold change (group / rest), protein-adjusted", y = YL_P, title = "Subgroup comparisons, main model") + theme_p1() +
    theme(legend.position = "bottom", panel.spacing.x = unit(4, "mm"), panel.spacing.y = unit(3, "mm")) + guides(colour = guide_legend(override.aes = list(size = 1.8)))
}, 180, 170)

## ================================================================ MAIN FIGURES
lg("--- section 2: main figures")
## script 22: free() lets a lower-row panel keep its own axis column instead of the wide label column of the panel above
fig22("Figure1_design_data", W("c01_design") / (P("c02_cohort") | (free(P("c03_site_depth")) / P("c04_classes"))) + plot_layout(heights = c(0.75, 1.25)), 180, 190)
fig22("Figure2_tumour_vs_normal", (P("c05_volcano_unadj") | P("c06_volcano_adj")) / (P("c07_adj_vs_unadj") | P("c08_class_changed") | P("c09_site_direction")) +
        plot_layout(heights = c(1.15, 1)), 180, 170)
fig22("Figure3_where_change_sits", free(P("c10_variance_parts")) / (P("c11_within_volcano") | P("c12_within_vs_adj") | P("c13_within_by_class")) +
        plot_layout(heights = c(0.55, 1)), 180, 155,
      alt = P("c10_variance_parts") / (P("c11_within_volcano") | P("c12_within_vs_adj") | P("c13_within_by_class")) + plot_layout(heights = c(0.55, 1)))
fig22("Figure4_glycan_processing", (P("c14_step_types") | P("c15_traits")) / (free(P("c16_trait_pairs")) | P("c17_enzyme_bulk")) +
        plot_layout(heights = c(1, 1)), 180, 160)
fig22("Figure5_subgroups", P("c18_subgroup_counts") / (P("c19_subgroup_traits") | P("c20_composition_groups")) + plot_layout(heights = c(1, 1)), 180, 160)
fig22("Figure6_structure_vs_abundance", ((free(P("c21_roc")) | P("c22_auroc_alone")) + plot_layout(widths = c(0.8, 1.2))) / ((P("c23_c_differences") | P("c24_c_lrt")) + plot_layout(widths = c(1.3, 0.8))) +
        plot_layout(heights = c(1, 1.1)), 180, 200)
fig22("Figure7_structure_glycan_type", (P("c25_structure_within") | P("c27_structure_bins")) + plot_layout(widths = c(1.3, 1)), 180, 115)
fig22("Figure8_surface_atlas", (P("c28_surfaceome") | P("c29_atlas")) / W("c30_reglyco_main") + plot_layout(heights = c(1.5, 1)), 180, 205)

## ================================================================ SUPPLEMENTARY FIGURES
lg("--- section 3: supplementary figures")
fig22("FigureS1_controls_overview", P("c32_controls"), 180, 175, main = FALSE, tags = FALSE)
fig22("FigureS2_data_checks_composition", free(P("c33_crosscheck")) / ((P("c34_shifts") | P("c53_composition_pairs") | P("c35_comp_kept")) + plot_layout(widths = c(0.85, 1.05, 1.2))), 180, 145, main = FALSE,
      alt = P("c33_crosscheck") / ((P("c34_shifts") | P("c53_composition_pairs") | P("c35_comp_kept")) + plot_layout(widths = c(0.85, 1.05, 1.2))))
fig22("FigureS3_subgroup_volcanoes", P("c52_subgroup_volcanoes"), 180, 170, main = FALSE, tags = FALSE)
fig22("FigureS4_ranking_simulation", P("c36_nuisance_sim"), 150, 80, main = FALSE, tags = FALSE)
fig22("FigureS5_glycan_steps_enzymes", P("c37_step_network") / (P("c38_f01_fut8") | P("c39_trait_enzyme")) + plot_layout(heights = c(1.3, 1)), 180, 190, main = FALSE)
fig22("FigureS6_structure_all_models", P("c40_structure_all"), 150, 95, main = FALSE, tags = FALSE)
fig22("FigureS7_receptor_phosphorylation", P("c41_phospho_egfr") / P("c42_phospho_panel") + plot_layout(heights = c(0.8, 1.2)), 180, 210, main = FALSE)
fig22("FigureS8_enrichment_shortlist_atlas", P("c43_enrichment") / (P("c44_shortlist") | P("c45_atlas_funnel")) + plot_layout(heights = c(2.2, 1)), 180, 200, main = FALSE)
fig22("FigureS9_reglyco_models", P("c31_reglyco_all"), 180, 120, main = FALSE, tags = FALSE)
fig22("FigureS10_survival", ((P("c46_survival_forest") | P("c48_survival_screen")) + plot_layout(widths = c(1.5, 1))) / free(P("c47_km")) + plot_layout(heights = c(1, 1.1)), 180, 230, main = FALSE)
fig22("FigureS11_single_cell", (P("c49_dotplot") | P("c50_localisation")) + plot_layout(widths = c(1.3, 1)), 180, 185, main = FALSE)

## ================================================================ TABLES
lg("--- section 4: tables")
tryCatch({
  st <- RP("02_sample_table.tsv"); nT <- sum(st$type == "T"); nN <- sum(st$type == "N")
  fnp <- function(tb, n) sprintf("%d (%.0f%%)", as.integer(tb), 100 * as.integer(tb) / n)
  vars <- c(Sex = "sex", Smoking = "smoking", `Stage group` = "stage_group", `Proteogenomic cluster` = "cluster", EGFR = "egfr", KRAS = "kras", STK11 = "stk11", KEAP1 = "keap1")
  tumour_only <- c("Proteogenomic cluster", "EGFR", "KRAS", "STK11", "KEAP1")
  t1 <- do.call(rbind, lapply(names(vars), function(v) {
    f <- function(x) if (v %in% c("EGFR", "KRAS", "STK11", "KEAP1")) ifelse(is.na(x), "Not available", ifelse(as.character(x) %in% c("1", "TRUE"), "Mutant", "Wild type")) else ifelse(is.na(x) | x == "", "Not available", as.character(x))
    xT <- f(st[st$type == "T", vars[[v]]]); xN <- f(st[st$type == "N", vars[[v]]]); lv <- sort(unique(c(xT, if (!v %in% tumour_only) xN)))
    lv <- c(setdiff(lv, "Not available"), intersect(lv, "Not available"))
    data.frame(Characteristic = c(v, rep("", length(lv) - 1)), Level = lv, Tumour = fnp(table(factor(xT, lv)), length(xT)),
               Normal = if (v %in% tumour_only) rep("\u2014", length(lv)) else fnp(table(factor(xN, lv)), length(xN)), stringsAsFactors = FALSE) }))
  pq <- quantile(st$purity[st$type == "T"], c(0.5, 0.25, 0.75), na.rm = TRUE)
  t1 <- rbind(t1, data.frame(Characteristic = "Tumour purity (TSNet)", Level = "median (IQR)", Tumour = sprintf("%.2f (%.2f\u2013%.2f)", pq[1], pq[2], pq[3]), Normal = "\u2014"),
              data.frame(Characteristic = "Matched tumour-normal pairs", Level = "", Tumour = as.character(sum(st$type == "T" & st$has_pair %in% TRUE)), Normal = ""))
  names(t1)[3:4] <- c(sprintf("Tumours (n = %d)", nT), sprintf("Normal tissues (n = %d)", nN))
  g4 <- R("04_TvN_glycoform_run1.tsv")
  ## script 23: Methods section in place of the script number, plain names, a Type column, rows in Methods order (writing plan sections 1, 3 and 5)
  PRI <- "Primary"; ADD <- "Added after the primary analysis"; PH <- "Post hoc"; DCK <- "Data check"
  t2 <- data.frame(stringsAsFactors = FALSE, check.names = FALSE, matrix(ncol = 7, byrow = TRUE, dimnames = list(NULL, c("Methods", "Analysis", "Type", "Data", "Main result", "Label", "Controls")), c(
   "2.1", "Cross-check with the authors' table", DCK, "Authors' table", "Spearman 0.998 (glycoforms), 0.999 (proteins); all 658 authors' calls agree", "Consistent", "\u2014",
   "2.1", "Data checks", ADD, "211 samples", "Centring shift differs by 0.55 log2 between tumour and normal", "Stated in Methods", "Passed",
   "2.2", "Tumour vs normal", PRI, sprintf("101 pairs; %s glycoforms tested", fmtn(nrow(g4))),
     sprintf("Unadjusted: %s up, %s down; protein-adjusted: %s up, %s down", fmtn(sum(g4$label_unadj == "Changed_up", na.rm = TRUE)), fmtn(sum(g4$label_unadj == "Changed_down", na.rm = TRUE)),
             fmtn(sum(g4$label_adj == "Changed_up", na.rm = TRUE)), fmtn(sum(g4$label_adj == "Changed_down", na.rm = TRUE))), "Changed: FDR < 0.05 and |log2FC| \u2265 0.58",
     "Positive control, natural null, planted power and Equivalent label checks passed",
   "2.3", "Protein, site and glycan parts of the change", ADD, "7,477 glycoforms, 796 sites", "Gene 0.71, site 0.08, glycoform 0.21 (shared programme 0.005)", "Descriptive (control failed)", "Site-dominated control failed",
   "2.3", "Within-site change", ADD, "7,583 glycoforms", "278 up, 321 down; 384 of 1,090 protein-adjusted Changed also change within site", "Changed", "Passed (power in the cluster C2 complete-case model failed)",
   "2.4", "Glycan building steps", ADD, "7,096 steps, 590 sites", "+F +0.127 (first fucose +0.215), +S \u22120.031, +H +0.035, +N \u22120.091, +HN +0.098 log2", "Small shifts", "FUT8 control failed",
   "2.4", "Glycan traits", ADD, "101 pairs", "F +0.120, F01 +0.213, BR +0.031, HM +0.082 (small up); S equivalent", "Small shift / Equivalent", "Sialylation control failed",
   "2.5", "Molecular subgroups", PRI, "110 tumours, 9 comparisons", "Protein-adjusted Changed: cluster C4 285, C1 73, EGFR 69, C3 56, C2 47, STK11 39, KRAS 3, stage 0", "KEAP1 test not sensitive", "Power and Equivalent label checks passed with labelled exceptions",
   "2.5", "Tissue composition", ADD, "ESTIMATE scores", "Tumours lower stromal and immune scores; 955 of 1,235 Changed calls kept, none reversed", "Descriptive", "Passed",
   "2.6", "Structural vs abundance ranking", PRI, "1,159 sites, 477 associated", "AUROC four-feature structural score 0.543 vs protein-adjusted abundance 0.666; difference \u22120.123 (\u22120.167 to \u22120.075)", "Abundance better", "Planted association at 100 sites passed",
   "2.6", "Ranking comparison, fair re-test", PH, "1,159 sites", "Stratified AUROC four-feature structural score 0.528 vs protein-adjusted abundance 0.596, difference \u22120.068 (\u22120.123 to \u22120.015)", "Inconclusive", "Learned-model fairness failed",
   "2.7", "Structure and glycan type", ADD, "6,697 sites, 4,248 genes", "Within protein: RSA with F OR 1.18, with HM-like OR 0.84 per SD", "Associated", "Null check of structure against the site-level change failed",
   "2.8", "Enrichment, shortlist, atlas", ADD, "600 genes; 78 atlas sites", "No robust term; surface proteins over-represented among up genes (OR 2.29)", "Null check failed", "Enrichment null check and atlas topology check failed",
   "2.9", "Receptor phosphorylation", ADD, "110 tumours", "Sialylated EGFR glycoforms with pY1197: mean rho +0.03", "Not clear", "Positive control and null passed; pair power low",
   "2.9", "TCGA LUAD survival", ADD, "484 patients, 177 deaths", "No enzyme or proxy linked to OS; MGAT1 equivalent", "Not clear / Equivalent", "Passed",
   "2.9", "Single-cell localisation", ADD, "11 LUAD donors, 40 normal donors", "Not testable at the pre-specified strength; FUT8, ST6GAL1, B4GALT1 protein rises kept after composition adjustment", "Descriptive (controls failed)", "Marker, planted power, leave-one-study-out and planted recovery controls failed")))
  stopifnot(nrow(t2) == 16, all(grepl("^2\\.[1-9]$", t2$Methods)), !is.unsorted(t2$Methods))
  lg("Table 2 TERM CHECK: ", paste(c(term23(t2), term23(names(t2)), term23(t1)), collapse = ", "), " (empty = none)")
  writexl::write_xlsx(list(Table1_cohort = t1, Table2_analyses = t2), file.path(TP, "Main_tables.xlsx"))
  write.table(t1, file.path(TP, "Table1_cohort.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(t2, file.path(TP, "Table2_analyses.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  lg("Main tables written: Table 1 ", nrow(t1), " rows, Table 2 ", nrow(t2), " rows")
}, error = function(e) { ERR["main_tables"] <<- conditionMessage(e); lg("Main tables FAILED: ", conditionMessage(e)) })

tryCatch({
  bindfill <- function(a, b) { for (n in setdiff(names(b), names(a))) a[[n]] <- NA; for (n in setdiff(names(a), names(b))) b[[n]] <- NA; rbind(a, b[, names(a)]) }
  su <- R("04_TvN_site_unadj_run1.tsv"); sa <- R("04_TvN_site_adj_run1.tsv")
  site <- merge(su, sa[, setdiff(names(sa), c("gene", "site"))], by = "site_id", all = TRUE, suffixes = c("_unadj", "_adj"))
  c08 <- R("08_C_results_seed21200000_run1.tsv"); c08$source <- "Primary analysis"; c12 <- R("12_R_results_seed22600000_run1.tsv"); c12$source <- "Fair re-test (post hoc)"
  e19 <- R("19_enrich_run1.tsv"); e19 <- e19[e19$label %in% c("Enriched_null_check_FAILED", "Fisher_only_size_not_supported"), ]
  sl <- R("19_shortlist_run1.tsv"); sl <- sl[sl$shortlist %in% c(TRUE, "TRUE"), ]
  sv <- R("20_models_run1.tsv"); sv <- merge(sv, rbind(R("20_primary_run1.tsv")[, c("exposure", "label")], R("20_secondary_run1.tsv")[, c("exposure", "label")]), by = "exposure", all.x = TRUE)
  ph <- bindfill(cbind(part = "EGFR glycoforms and phosphotyrosines", R("18_A_EGFR_pairs_run1.tsv")), cbind(part = "EGFR, ERBB2 and MET panel", R("18_B_panel_pairs_run1.tsv")))
  sheets <- list(S1_TvN_glycoforms = R("04_TvN_glycoform_run1.tsv"), S2_TvN_sites = site, S3_subgroup_summary = R("05_SG_summary_run1.tsv"),
    S4_subgroup_sites_adj = R("05_SG_site_adj_run1.tsv"), S5_composition_vs_primary = R("11_comp_vs_primary_run1.tsv"),
    S6_structural_ranking = bindfill(c08, c12), S7_ranking_lrt = R("12_R_lrt.tsv"), S8_within_site_TvN = R("13_W_glyco_TvN_run1.tsv"), S9_within_site_summary = R("13_W_summary_run1.tsv"),
    S10_step_types = R("14_types_run1.tsv"), S11_steps = R("14_steps_run1.tsv"), S12_trait_tests = R("15_trait_tests_run1.tsv"),
    S13_enzyme_levels = R("15_enzyme_levels_run1.tsv"), S14_trait_enzyme = R("15_enzyme_primary_run1.tsv"), S15_variance_shares = R("16_shares_run1.tsv"),
    S16_structure_glycan = R("17_labels_run1.tsv"), S17_receptor_phospho = ph, S18_enrichment_terms = e19, S19_enrichment_summary = R("19_enrich_summary_run1.tsv"),
    S20_surfaceome = R("19_surface_enrich_run1.tsv"), S21_shortlist = sl, S22_atlas_sites = R("19_atlas_sites_run1.tsv"), S23_reglyco = R("19b_reglyco_filled_run1.tsv"),
    S24_survival_models = sv, S25_survival_screen = R("20_screen_run1.tsv"), S26_singlecell_localisation = R("21_localisation_run1.tsv"),
    S27_enzyme_bulk_composition = R("21_bulk_link_run1.tsv"), S28_controls_overview = ctrl23)
  sheets <- clean23(sheets)
  writexl::write_xlsx(sheets, file.path(TP, "Supplementary_Tables.xlsx"))
  idx <- data.frame(sheet = names(sheets), rows = vapply(sheets, nrow, 1L), cols = vapply(sheets, ncol, 1L))
  write.table(idx, file.path(TP, "Supplementary_Tables_index.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  lg("Supplementary_Tables.xlsx written: ", nrow(idx), " sheets, ", fmtn(sum(idx$rows)), " rows")
}, error = function(e) { ERR["supp_tables"] <<- conditionMessage(e); lg("Supplementary tables FAILED: ", conditionMessage(e)) })

## ================================================================ PLACEMENT TABLE
pl <- data.frame(stringsAsFactors = FALSE, matrix(ncol = 4, byrow = TRUE, dimnames = list(NULL, c("candidate", "placement", "source", "reason")), c(
 "c01_design", "Figure 1A", "02, 04, 20", "Study design: data layers, primary analyses, extensions",
 "c02_cohort", "Figure 1B", "02_sample_table", "Who the tumours are (stage, clusters, mutations)",
 "c03_site_depth", "Figure 1C", "02_site_table", "Depth of the site-level data",
 "c04_classes", "Figure 1D", "04", "Glycan classes tested",
 "c05_volcano_unadj", "Figure 2A", "04", "Main B result before protein adjustment",
 "c06_volcano_adj", "Figure 2B", "04", "Main B result after protein adjustment (primary)",
 "c07_adj_vs_unadj", "Figure 2C", "04", "Protein adjustment changes the picture",
 "c08_class_changed", "Figure 2D", "04", "Which glycan classes go up and down",
 "c09_site_direction", "Figure 2E", "04", "Site-level view",
 "c10_variance_parts", "Figure 3A", "16", "Gene, site and glycan parts (control-failed shares shown faded)",
 "c11_within_volcano", "Figure 3B", "13", "Glycan processing independent of protein and occupancy",
 "c12_within_vs_adj", "Figure 3C", "13", "Overlap of within-site and protein-adjusted changes",
 "c13_within_by_class", "Figure 3D", "13", "Sialylated glycoforms fall within their sites",
 "c14_step_types", "Figure 4A", "14", "One-sugar steps: small fucose gain",
 "c15_traits", "Figure 4B", "15", "Trait shifts, robust to composition",
 "c16_trait_pairs", "Figure 4C", "15", "Per-pair view of the traits",
 "c17_enzyme_bulk", "Figure 4D", "21 Part 3", "Enzyme rises not explained by tissue composition (usable part of script 21)",
 "c18_subgroup_counts", "Figure 5A", "05, 11, 13", "Subgroup changes across matrices",
 "c19_subgroup_traits", "Figure 5B", "15", "Trait shifts by subgroup (mostly equivalent)",
 "c20_composition_groups", "Figure 5C", "11", "Why C1 and C2 differ (stroma- and immune-rich)",
 "c21_roc", "Figure 6A", "08", "Main C result",
 "c22_auroc_alone", "Figure 6B", "12", "Nuisance features rank as well as abundance",
 "c23_c_differences", "Figure 6C", "12", "Pooled vs stratified: Abundance better becomes Inconclusive",
 "c24_c_lrt", "Figure 6D", "12", "Structure adds nothing; abundance holds",
 "c25_structure_within", "Figure 7A", "17", "Within-protein link of exposure and glycan type",
 "c27_structure_bins", "Figure 7B", "17", "Shares by exposure and confidence bins",
 "c28_surfaceome", "Figure 8A", "19", "Surface proteins among up genes",
 "c29_atlas", "Figure 8B", "19", "Ranked atlas (control-failed label stated)",
 "c30_reglyco_main", "Figure 8C", "19b, reglyco", "Glycan on the model for four picks (illustration)",
 "c32_controls", "Figure S1", "verdict files, logs", "Every control and its outcome",
 "c33_crosscheck", "Figure S2A", "09", "Agreement with the published table",
 "c34_shifts", "Figure S2B", "10", "Centring shift (Methods statement)",
 "c53_composition_pairs", "Figure S2C", "11", "Paired composition scores",
 "c35_comp_kept", "Figure S2D", "11", "Changed calls kept after composition adjustment",
 "c52_subgroup_volcanoes", "Figure S3", "05", "All subgroup volcanoes",
 "c36_nuisance_sim", "Figure S4", "12", "Why the pooled metric is not fair",
 "c37_step_network", "Figure S5A", "14", "Step network",
 "c38_f01_fut8", "Figure S5B", "14", "Failed FUT8 control, shown",
 "c39_trait_enzyme", "Figure S5C", "15", "Trait-enzyme correlations (control failed)",
 "c40_structure_all", "Figure S6", "17", "Within, between and pooled models",
 "c41_phospho_egfr", "Figure S7A", "18", "EGFR pairs, not powered",
 "c42_phospho_panel", "Figure S7B", "18", "Receptor panel heatmap",
 "c43_enrichment", "Figure S8A", "19", "No robust term",
 "c44_shortlist", "Figure S8B", "19", "Shortlist known status",
 "c45_atlas_funnel", "Figure S8C", "19", "Atlas selection funnel",
 "c31_reglyco_all", "Figure S9", "19b, reglyco", "All ten Re-Glyco sites from nine models, one panel per site (CD109, SUSD2 notes)",
 "c46_survival_forest", "Figure S10A", "20", "Survival: null result, all models",
 "c48_survival_screen", "Figure S10B", "20", "Exploratory screens",
 "c47_km", "Figure S10C", "20", "Kaplan-Meier, median split",
 "c49_dotplot", "Figure S11A", "21", "Single-cell dot plot (controls failed)",
 "c50_localisation", "Figure S11B", "21", "Pseudobulk medians with labels",
 "none: 03/07 control repeat tables", "Not for publication", "03, 07", "Summarised in Figure S1 and Supplementary Table S28",
 "none: 21 Part 2 normal range", "Not for publication", "21", "one supplementary sentence only",
 "none: Re-Glyco web-page graphs", "Not for publication", "reglyco", "diagnostics, not results",
 "none: 18 nominal pair scatter", "Not for publication", "18", "descriptive only; per-sample values not saved",
 "none: 16 bootstrap and K repeats", "Not for publication", "16", "Methods numbers only",
 "none: 10 X74 replicate patterns", "Not for publication", "10", "Methods text only")))
stopifnot(all(grepl("^(c[0-9]{2}_|none)", pl$candidate)), all(grepl("^(Figure|Not for)", pl$placement)))
write.table(pl, file.path(FIG, "25_figure_placement.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## ================================================================ CLOSE
outs <- c(list.files(DM, full.names = TRUE), list.files(DS, full.names = TRUE), list.files(TP, full.names = TRUE), file.path(FIG, "25_figure_placement.tsv"))
md5o <- tools::md5sum(outs)
write.table(data.frame(file = sub(paste0(ROOT, "/"), "", names(md5o)), md5 = unname(md5o), bytes = file.size(outs)),
            file.path(FIG, "25_outputs_md5.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
lg("--- summary")
lg("candidates built: ", length(CAND), " of 53; main figures: ", length(list.files(DM, "\\.pdf$")), " PDF; supplementary: ", length(list.files(DS, "\\.pdf$")), " PDF")
if (length(ERR)) { lg("FIX LIST (", length(ERR), "):"); for (n in names(ERR)) lg("  ", n, ": ", ERR[[n]]) } else lg("FIX LIST: none")
lg("Run time ", round(as.numeric(difftime(Sys.time(), t0_22, units = "mins")), 1), " min. Log: ", LOGF)
close(logcon22)
