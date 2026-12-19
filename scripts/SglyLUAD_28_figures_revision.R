# SglyLUAD_28_figures_revision.R  SglyLUAD, script 28: figures of the revised article (peer review)
# Written 2026-12-19. Run AFTER script 27 (it reads the 27_ tables).
# One command:  source("scripts/SglyLUAD_28_figures_revision.R")      (about 2 to 4 min)
#
# Why: a reviewer could not read the axis labels; four main figures of the first submission were 314-335 mm tall, so the journal PDF shrank them.
# Journal rules (checked 2026-12-19): at most 5 main figures; figure text "Helvetica 8pt" if possible.
# What this script does:
#  1. Runs the panel code of SglyLUAD_25_figures.R unchanged in content (read from the file, cut before its figure layout), with these
#     edits made in memory only: output folder results/figures_revision, font Arial (the Windows Helvetica), base text
#     8 pt, geom text 2.82 mm (8 pt), every smaller hard-coded text size raised to 8 pt. The edited copy is saved to the log folder.
#  2. Adds the revision panels from script 27: the uncentered volcano, the overlap of Changed sets (both asked for in Figure 2),
#     the discrimination panels and the location panel.
#  3. Lays out 5 main figures of at most about one page each (180 mm wide) and 13 supplementary figures, numbered by first citation.
#  4. Changes British spellings in every drawn text to US spelling at drawing time (data labels included), then checks every PDF
#     for British spellings and fonts.
# Main figures: results/revision/Figures/SglyLUAD_Figure1-5.jpg (600 dpi); supplementary: results/revision/Supplementary_Figures/SglyLUAD_FigureS01-S13.pdf.
# PDFs of the main figures and 110 dpi previews: results/figures_revision.
# The layout was settled in five rounds on 2026-12-19, each after the previews of the round before:
# Version 2 (2026-12-19, after the previews of version 1): clipped volcano labels, overlap-bar labels, panel widths and legends of
# Figures 2 to 5 and S3, S4, S9 fixed; multi-line geom_text sizes caught; Re-Glyco subtitles 6.5 pt so the four renders do not overlap.
# Version 3 (2026-12-19, after the v2 previews): Figure 3 panel widths, right margins and shorter subtitle; Figure 5B axis ticks and title.
# Version 4: Figure 3E right margin wide enough for its labels, Figure 3D legend in two rows, shorter Figure 3F subtitle and Figure 5B axis title.
# Version 5: Figure 3E x range widened so the trait labels fit inside the panel; Figure 3F label "No change unadjusted" written "Absent before" (legend wording) with more room.

t0_28 <- Sys.time()
ROOT28 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
SRC25 <- file.path(ROOT28, "scripts", "SglyLUAD_25_figures.R")
REV <- file.path(ROOT28, "results", "revision")
OUT_MAIN <- file.path(REV, "Figures"); OUT_SUPP <- file.path(REV, "Supplementary_Figures")
WORK <- file.path(ROOT28, "results", "figures_revision"); PREV <- file.path(WORK, "preview")
for (d in c(OUT_MAIN, OUT_SUPP, WORK, PREV)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(file.path(ROOT28, "results", "tables", "27_glycoform_revision.tsv"))) stop("Run script 27 first (27_glycoform_revision.tsv is missing).")

## ---------------------------------------------------------------- 1. panel code of script 25, edited in memory
src <- readLines(SRC25, encoding = "UTF-8", warn = FALSE)
cut25 <- grep("^## =+ MAIN FIGURES", src)[1]; if (is.na(cut25)) stop("Layout marker not found in script 25.")
body <- src[seq_len(cut25 - 1L)]
ed <- character(0)
rep1 <- function(old, new, all = FALSE) { i <- grep(old, body, fixed = TRUE)
  if (!length(i) || (!all && length(i) != 1L)) stop(sprintf("Edit target found %d times: %s", length(i), old))
  body[i] <<- gsub(old, new, body[i], fixed = TRUE); ed <<- c(ed, sprintf("%s -> %s (%d lines)", old, new, length(i))) }
rep1('FIG <- file.path(ROOT, "results", "figures_submission")', 'FIG <- file.path(ROOT, "results", "figures_revision")')
rep1('TP <- file.path(ROOT, "results", "tables_submission")', 'TP <- file.path(ROOT, "results", "tables_revision")')
rep1('"25_figures_log.txt"', '"28_figures_log.txt"')
rep1('FONT <- "Times New Roman"', 'FONT <- "Arial"')
rep1('grepl("times", tolower(basename(fp22)))', 'grepl("arial", tolower(basename(fp22)))')
rep1('theme_p1 <- function(base = 7)', 'theme_p1 <- function(base = 8)')
rep1('plot.tag = element_text(size = 10', 'plot.tag = element_text(size = 11', all = TRUE)
i_txt <- grep("^TXT <- 2\\.2\\b", body); if (length(i_txt) != 1L) stop("TXT line not found once."); body[i_txt] <- sub("TXT <- 2\\.2", "TXT <- 2.82", body[i_txt])
nrx <- function(rx) sum(vapply(gregexpr(rx, body, perl = TRUE), function(m) sum(m > 0), 0))
RX_GEOM <- "((?:geom_text|geom_text_repel|gt22|annotate)\\([^\\n]*?size = )(1\\.8|1\\.9|2\\.05)(?![0-9])"
RX_EL7  <- "(element_(?:text|markdown)\\([^()]*?size = )(7)(?![0-9.])"
RX_EL   <- "(element_(?:text|markdown)\\([^()]*?size = )(5\\.3|5\\.5|6|6\\.3|6\\.5)(?![0-9.])"
RX_EL52 <- "(element_(?:text|markdown)\\([^()]*?size = )(5\\.2)(?![0-9.])"
RX_FAM  <- "(family = FONT, size = )(1\\.5|1\\.6|1\\.7|1\\.8|1\\.9|2\\.05)(?![0-9])"
n_geom <- nrx(RX_GEOM); n_el7 <- nrx(RX_EL7); n_el <- nrx(RX_EL); n_el52 <- nrx(RX_EL52)
body <- gsub(RX_GEOM, "\\1TXT", body, perl = TRUE); n_fam <- nrx(RX_FAM); body <- gsub(RX_FAM, "\\1TXT", body, perl = TRUE)
body <- gsub(RX_EL7, "\\18.5", body, perl = TRUE); body <- gsub(RX_EL, "\\18", body, perl = TRUE); body <- gsub(RX_EL52, "\\16.5", body, perl = TRUE)
writeLines(body, file.path(ROOT28, "results", "logs", "28_source_25_as_run.R"), useBytes = TRUE)
eval(parse(text = body, encoding = "UTF-8"), envir = globalenv())      # defines lg, theme_p1, mk, P, W, all candidate panels c01 to c53
lg("28_figures_revisionision.R: script 25 panel code run with edits: ", paste(ed, collapse = " | "))
lg(sprintf("Small text raised: %d + %d geom text sizes -> TXT (8 pt), %d theme sizes 7 -> 8.5, %d theme sizes 5.3-6.5 -> 8, %d Re-Glyco subtitles 5.2 -> 6.5", n_geom, n_fam, n_el7, n_el, n_el52))

## ---------------------------------------------------------------- 2. revision panels (script 27)
lg("--- revision panels")
mk("c05n_volcano_unadj", "Unadjusted", function() { g <- R("04_TvN_glycoform_run1.tsv")
  volc22(data.frame(lfc = g$logFC_unadj, p = g$p_unadj, lab = g$label_unadj, gene = g$gene, site = g$site, glycan = g$glycan), "Unadjusted", 3, narrow = TRUE) + scale_x_continuous(expand = expansion(mult = 0.32)) }, 60, 80)
mk("c06n_volcano_adj", "Protein-adjusted", function() { g <- R("04_TvN_glycoform_run1.tsv")
  volc22(data.frame(lfc = g$logFC_adj, p = g$p_adj, lab = g$label_adj, gene = g$gene, site = g$site, glycan = g$glycan), "Protein-adjusted", 3, narrow = TRUE) + scale_x_continuous(expand = expansion(mult = 0.32)) }, 60, 80)
mk("c54_volcano_uncentered", "Protein-adjusted without centering", function() {
  g <- R("04_TvN_glycoform_run1.tsv"); r <- R("27_glycoform_revision.tsv"); m <- merge(r, g[, c("id", "gene", "site", "glycan")], by = "id")
  m <- m[!is.na(m$label_adj_uncentered), ]
  volc22(data.frame(lfc = m$logFC_adj_uncentered, p = m$p_adj_uncentered, lab = m$label_adj_uncentered, gene = m$gene, site = m$site, glycan = m$glycan),
         "Protein-adjusted, no centering", 3, narrow = TRUE) + scale_x_continuous(expand = expansion(mult = 0.32)) }, 60, 80)
mk("c11n_within_volcano", "Within-site change", function() { w <- R("13_W_glyco_TvN_run1.tsv")
  volc22(data.frame(lfc = w$logFC_B, p = w$p_B, lab = w$label_B, gene = w$gene, site = w$site, glycan = w$glycan), "Within-site change", 4, narrow = TRUE) +
    scale_x_continuous(expand = expansion(mult = 0.3)) }, 90, 80)
mk("c55_overlap", "Overlap of Changed glycoforms", function() {
  o <- R("27_overlap_bars.tsv"); need22(o, c("order", "n_set", "part", "n"), "27_overlap_bars")
  lab <- c(`1` = "Changed unadjusted:\nafter protein adjustment", `2` = "Changed after adjustment:\nunadjusted",
           `3` = "Changed only after adjustment:\nwithout centering", `4` = "Changed unadjusted:\nadjusted without centering",
           `5` = "Changed without centering:\nwith centering")
  o$y <- factor(lab[as.character(o$order)], levels = rev(lab)); pl <- c("Same direction", "Opposite direction", "Not Changed", "Not tested")
  o$part <- factor(o$part, levels = rev(pl)); tot <- o[!duplicated(o$order), ]
  ggplot(o, aes(n, y, fill = part)) + geom_col(width = 0.7, colour = "grey30", linewidth = 0.15) +
    geom_text(aes(label = ifelse(n >= 380, fmtn(n), ""), colour = part == "Same direction"), position = position_stack(vjust = 0.5), family = FONT, size = TXT, show.legend = FALSE) +
    geom_text(data = tot, aes(x = n_set, y = y, label = fmtn(n_set)), inherit.aes = FALSE, hjust = -0.25, family = FONT, size = TXT) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    scale_fill_manual(values = c("Same direction" = "#4D4D4D", "Opposite direction" = "#984EA3", "Not Changed" = "#D9D9D9", "Not tested" = "white"), breaks = pl, name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2)), labels = fmtn) +
    labs(x = "Changed glycoforms", y = NULL, title = "Overlap of Changed glycoforms", subtitle = "Each Changed set and its status in the other analysis") +
    theme_p1() + theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2))
}, 115, 80)
mk("c56_discrimination", "Single-feature discrimination", function() {
  r <- R("27_glycoform_revision.tsv"); g <- R("04_TvN_glycoform_run1.tsv"); m <- merge(r, g[, c("id", "label_unadj", "label_adj")], by = "id")
  m <- m[is.finite(m$auroc_unadj) & is.finite(m$auroc_protein), ]
  sets <- list(`Changed unadjusted` = grepl("^Changed", m$label_unadj), `Changed protein-adjusted` = grepl("^Changed", m$label_adj))
  meas <- c(auroc_unadj = "Glycoform\nunadjusted", auroc_adj = "Glycoform\nadjusted", auroc_adj_uncentered = "Glycoform\nadjusted,\nuncentered", auroc_protein = "Protein\nalone")
  d <- do.call(rbind, lapply(names(sets), function(s) do.call(rbind, lapply(names(meas), function(k) { v <- m[[k]][sets[[s]]]
    data.frame(set = sprintf("%s (n = %s)", s, fmtn(sum(sets[[s]]))), meas = meas[[k]], v = pmax(v, 1 - v)) }))))
  d$meas <- factor(d$meas, levels = meas); d$set <- factor(d$set, levels = unique(d$set))
  ggplot(d, aes(meas, v, fill = meas)) + geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.25) + facet_wrap(~set) +
    scale_fill_manual(values = c("#B2182B", "#2166AC", "#92C5DE", "#8C8C8C"), guide = "none") + coord_cartesian(ylim = c(0.5, 1)) +
    labs(x = NULL, y = "Discrimination, tumor vs normal\n(larger of AUROC and 1 \u2212 AUROC)", title = "Single-feature discrimination",
         subtitle = "101 matched pairs; in-sample; boxes show median and quartiles") + theme_p1()
}, 180, 80)
mk("c56b_cv_gain", "Added value of the glycoform", function() {
  r <- R("27_glycoform_revision.tsv"); r <- r[is.finite(r$cv_auroc_protein) & is.finite(r$cv_auroc_protein_plus_glycoform), ]
  d <- rbind(data.frame(k = "Glycoform", v = r$cv_auroc_protein_plus_glycoform - r$cv_auroc_protein),
             data.frame(k = "Permuted glycoform (null)", v = r$cv_auroc_protein_plus_permuted - r$cv_auroc_protein))
  sr <- mean(d$v[d$k == "Glycoform"] >= 0.02, na.rm = TRUE); sn <- mean(d$v[d$k != "Glycoform"] >= 0.02, na.rm = TRUE)
  ggplot(d, aes(v, colour = k)) + geom_freqpoly(binwidth = 0.01, linewidth = 0.45, na.rm = TRUE) + geom_vline(xintercept = 0.02, linetype = 2, linewidth = 0.25) +
    scale_colour_manual(values = c("Glycoform" = "#B2182B", "Permuted glycoform (null)" = "#8C8C8C"), name = NULL) + coord_cartesian(xlim = c(-0.15, 0.4)) +
    labs(x = "Cross-validated AUROC gain\nover the protein alone", y = "Glycoforms", title = "Added value of the glycoform",
         subtitle = sprintf("%s glycoforms; gain \u2265 0.02 in %.0f%% (null %.0f%%)", fmtn(nrow(r)), 100 * sr, 100 * sn)) +
    theme_p1() + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
}, 90, 75)
mk("c57_location", "Secretory-pathway evidence", function() {
  l <- R("27_location_summary.tsv"); l <- l[l$set != "Changed protein-adjusted without centering", ]; l$set <- factor(l$set, levels = rev(l$set))
  ggplot(l, aes(100 * share_no_secretory, set)) + geom_col(fill = "#8C8C8C", width = 0.65) +
    geom_text(aes(label = sprintf("%s of %s", fmtn(no_secretory), fmtn(n))), hjust = -0.1, family = FONT, size = TXT) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.6))) +
    labs(x = "Glycoforms on proteins without\nsecretory-pathway evidence (%)", y = NULL, title = "Location plausibility", subtitle = "UniProt 2026_03") + theme_p1()
}, 90, 75)

## ---------------------------------------------------------------- 3. US spelling at drawing time, savers, layout function
US28 <- c(Tumours = "Tumors", tumours = "tumors", Tumour = "Tumor", tumour = "tumor", Uncentred = "Uncentered", uncentred = "uncentered", Centred = "Centered",
          centred = "centered", Centring = "Centering", centring = "centering", Localisation = "Localization", localisation = "localization", Localised = "Localized",
          localised = "localized", Modelled = "Modeled", modelled = "modeled", Labelled = "Labeled", labelled = "labeled", fibres = "fibers", fibre = "fiber",
          Grey = "Gray", grey = "gray", programme = "program", Colour = "Color", colour = "color", Normalised = "Normalized", normalised = "normalized",
          behaviour = "behavior", favour = "favor", analysed = "analyzed", summarised = "summarized")
us_chr <- function(x) { for (k in names(US28)) x <- gsub(k, US28[[k]], x, fixed = TRUE); x }
us_lang <- function(e) { if (is.character(e)) return(us_chr(e)); if (!is.call(e) && !is.name(e)) return(e)
  s <- paste(deparse(e, width.cutoff = 500L), collapse = " "); s2 <- us_chr(s); if (identical(s, s2)) e else str2lang(s2) }
us_lab <- function(x) { if (is.null(x)) return(x); if (is.factor(x)) { levels(x) <- us_chr(levels(x)); return(x) }; if (is.character(x)) return(us_chr(x))
  if (is.expression(x)) return(as.expression(lapply(x, us_lang))); if (is.call(x) || is.name(x)) return(us_lang(x)); x }
us_grob <- function(g) {
  if (!is.list(g)) return(g)
  if (!is.null(g$label)) g$label <- us_lab(g$label); if (!is.null(g$lab)) g$lab <- us_lab(g$lab)
  if (!is.null(g$text) && is.character(g$text)) g$text <- us_chr(g$text)
  if (is.data.frame(g$data) && "label" %in% names(g$data)) g$data$label <- us_lab(g$data$label)
  if (length(g$children)) for (k in seq_along(g$children)) g$children[[k]] <- us_grob(g$children[[k]])
  if (is.list(g$grobs) && length(g$grobs)) for (k in seq_along(g$grobs)) g$grobs[[k]] <- us_grob(g$grobs[[k]])
  g }
to_grob28 <- function(p) us_grob(if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else if (inherits(p, "ggplot")) ggplot2::ggplotGrob(p) else p)
drw <- function(g) { grid::grid.newpage(); grid::grid.draw(g) }
sv_pdf <- function(g, f, w, h) { grDevices::cairo_pdf(f, width = w / 25.4, height = h / 25.4, family = FONT); on.exit(grDevices::dev.off()); drw(g) }
sv_jpg <- function(g, f, w, h) { ragg::agg_jpeg(f, width = w, height = h, units = "mm", res = 600, quality = 95); on.exit(grDevices::dev.off()); drw(g) }
sv_png <- function(g, f, w, h) { ragg::agg_png(f, width = w, height = h, units = "mm", res = 110); on.exit(grDevices::dev.off()); drw(g) }
ERR28 <- character(0); MADE <- character(0)
fig28 <- function(name, p, w, h, main = TRUE, tags = TRUE, alt = NULL) {
  one <- function(q) { if (tags) q <- q + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = 11, face = "bold", family = FONT))
    g <- to_grob28(q)
    if (main) { sv_jpg(g, file.path(OUT_MAIN, paste0(name, ".jpg")), w, h); sv_pdf(g, file.path(WORK, paste0(name, ".pdf")), w, h) }
    else sv_pdf(g, file.path(OUT_SUPP, paste0(name, ".pdf")), w, h)
    sv_png(g, file.path(PREV, paste0(name, ".png")), w, h); TRUE }
  ok <- tryCatch(one(p), error = function(e) { ERR28[name] <<- conditionMessage(e); FALSE })
  if (!ok && !is.null(alt)) ok <- tryCatch({ one(alt); lg(name, ": first layout failed (", ERR28[name], "); fallback used"); ERR28 <<- ERR28[names(ERR28) != name]; TRUE },
                                           error = function(e) { ERR28[name] <<- paste(ERR28[name], "| fallback:", conditionMessage(e)); FALSE })
  if (ok) MADE <<- c(MADE, name)
  lg(name, if (ok) sprintf(" saved (%d x %d mm)", w, h) else paste0(" FAILED: ", ERR28[name]))
}

## ---------------------------------------------------------------- 4. main figures (at most 5; about one page each)
lg("--- main figures")
C04 <- P("c04_classes") + scale_x_continuous(expand = expansion(mult = c(0, 0.4)))
fig28("SglyLUAD_Figure1", W("c01_design") / (P("c02_cohort") | (free(P("c03_site_depth")) / C04)) + plot_layout(heights = c(0.75, 1.25)), 180, 205,
      alt = W("c01_design") / (P("c02_cohort") | (P("c03_site_depth") / C04)) + plot_layout(heights = c(0.75, 1.25)))
fig28("SglyLUAD_Figure2", (P("c05n_volcano_unadj") | P("c06n_volcano_adj") | P("c54_volcano_uncentered")) /
        ((P("c07_adj_vs_unadj") | P("c55_overlap")) + plot_layout(widths = c(0.75, 1.25))) / free(P("c10_variance_parts")) + plot_layout(heights = c(1.1, 0.95, 0.95)), 180, 235,
      alt = (P("c05n_volcano_unadj") | P("c06n_volcano_adj") | P("c54_volcano_uncentered")) /
        ((P("c07_adj_vs_unadj") | P("c55_overlap")) + plot_layout(widths = c(0.75, 1.25))) / P("c10_variance_parts") + plot_layout(heights = c(1.1, 0.95, 0.95)))
C14 <- P("c14_step_types") + scale_x_continuous(expand = expansion(mult = c(0.04, 0.24))) + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
C15 <- P("c15_traits") + coord_cartesian(xlim = c(-0.35, 0.95)) + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
mk("c17n_enzyme_bulk", "Enzyme change, composition-adjusted", function() {
  b <- R("21_bulk_link_run1.tsv"); need22(b, c("gene", "source", "change_unadj", "lo_unadj", "hi_unadj", "change_adj", "lo_adj", "hi_adj", "bulk_label"), "21_bulk_link")
  d <- rbind(data.frame(gene = b$gene, source = b$source, m = "Unadjusted", est = b$change_unadj, lo = b$lo_unadj, hi = b$hi_unadj, lab = b$bulk_label),
             data.frame(gene = b$gene, source = b$source, m = "Adjusted for stromal and immune scores", est = b$change_adj, lo = b$lo_adj, hi = b$hi_adj, lab = b$bulk_label))
  d$source <- factor(ifelse(d$source == "protein", "Protein", "RNA"), levels = c("Protein", "RNA"))
  lev <- c("FUT8", "ST6GAL1", "B4GALT1", "MGAT5", "MGAT1", "ST3GAL4"); glev <- c("Unadjusted", "Adjusted for stromal and immune scores")
  d$yy <- dodge22(d$gene, d$m, lev, glev, 0.5)
  lb <- unique(d[, c("gene", "source", "lab")]); lb$yy <- match(lb$gene, rev(lev))
  lb$txt <- gsub("_", " ", sub("_after_adjustment", "", lb$lab)); lb$txt <- sub("^No change unadjusted$", "Absent before", lb$txt, ignore.case = TRUE)
  ggplot(d, aes(est, yy)) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = m), linewidth = 0.4) + geom_point(aes(colour = m), size = 1.4) +
    geom_text(data = lb, aes(x = Inf, y = yy, label = txt), hjust = 1.02, family = FONT, size = TXT, colour = "grey25") +
    facet_grid(. ~ source, scales = "free_x") + yaxis22(lev) +
    scale_colour_manual(values = c("Unadjusted" = "black", "Adjusted for stromal and immune scores" = "#E08214"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.8))) +
    labs(x = "Tumor minus normal, log2 (95% CI)", y = NULL, title = "Glycosylation enzymes in bulk tissue",
         subtitle = "CPTAC protein and RNA, with and without adjustment") + theme_p1() + theme(legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 2)) }, 100, 70)
C17 <- P("c17n_enzyme_bulk")
fig28("SglyLUAD_Figure3", (P("c11n_within_volcano") | P("c12_within_vs_adj")) / ((P("c13_within_by_class") | C14) + plot_layout(widths = c(1.05, 0.95))) /
        ((C15 | C17) + plot_layout(widths = c(0.95, 1.05))) + plot_layout(heights = c(1.1, 1, 1)), 180, 235)
C19 <- P("c19_subgroup_traits") + labs(subtitle = "= equivalent, \u2191\u2193 small shift, ns test not sensitive; traits as in Figure 3E")
C20 <- P("c20_composition_groups") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
C35 <- P("c35_comp_kept") + scale_y_continuous(expand = expansion(mult = c(0, 0.22)))
fig28("SglyLUAD_Figure4", P("c18_subgroup_counts") / (C19 | C20) / (P("c53_composition_pairs") | C35) +
        plot_layout(heights = c(1.05, 1, 0.95)), 180, 228)
C23 <- P("c23_c_differences") + guides(colour = guide_legend(nrow = 2)) + labs(x = "Structure \u2212 abundance (AUROC)") +
  scale_x_continuous(breaks = c(-0.1, 0, 0.1), labels = c("\u22120.1", "0", "0.1"))
fig28("SglyLUAD_Figure5", ((free(P("c21_roc")) | C23) + plot_layout(widths = c(0.62, 1.38))) / P("c24_c_lrt") / P("c25_structure_within") + plot_layout(heights = c(1.2, 0.8, 0.75)), 180, 235,
      alt = ((P("c21_roc") | C23) + plot_layout(widths = c(0.62, 1.38))) / P("c24_c_lrt") / P("c25_structure_within") + plot_layout(heights = c(1.2, 0.8, 0.75)))

## ---------------------------------------------------------------- 5. supplementary figures (numbered by first citation in the revised text)
lg("--- supplementary figures")
fig28("SglyLUAD_FigureS01", free(P("c33_crosscheck")) / (P("c34_shifts") | plot_spacer()) + plot_layout(heights = c(1.1, 1)), 180, 150, main = FALSE,
      alt = P("c33_crosscheck") / (P("c34_shifts") | plot_spacer()) + plot_layout(heights = c(1.1, 1)))
fig28("SglyLUAD_FigureS02", P("c32_controls"), 180, 215, main = FALSE, tags = FALSE)
fig28("SglyLUAD_FigureS03", (P("c08_class_changed") | P("c09_site_direction")) / P("c56_discrimination") / (P("c56b_cv_gain") | P("c57_location")) + plot_layout(heights = c(1, 1, 0.95)), 180, 240, main = FALSE)
C16 <- P("c16_trait_pairs") + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig28("SglyLUAD_FigureS04", P("c37_step_network") / ((C16 | P("c38_f01_fut8") | P("c39_trait_enzyme")) + plot_layout(widths = c(1.2, 0.9, 0.95))) + plot_layout(heights = c(1.25, 1)), 180, 235, main = FALSE)
fig28("SglyLUAD_FigureS05", P("c52_subgroup_volcanoes"), 180, 200, main = FALSE, tags = FALSE)
fig28("SglyLUAD_FigureS06", P("c22_auroc_alone") / P("c36_nuisance_sim") + plot_layout(heights = c(1.15, 0.9)), 180, 180, main = FALSE)
fig28("SglyLUAD_FigureS07", P("c40_structure_all") / P("c27_structure_bins") + plot_layout(heights = c(1, 1)), 180, 210, main = FALSE)
fig28("SglyLUAD_FigureS08", P("c43_enrichment") / (P("c44_shortlist") | P("c45_atlas_funnel")) + plot_layout(heights = c(2.2, 1)), 180, 235, main = FALSE)
fig28("SglyLUAD_FigureS09", (P("c28_surfaceome") | P("c29_atlas")) / W("c30_reglyco_main") + plot_layout(heights = c(1.5, 1)), 180, 225, main = FALSE)
fig28("SglyLUAD_FigureS10", P("c31_reglyco_all"), 180, 135, main = FALSE, tags = FALSE)
fig28("SglyLUAD_FigureS11", P("c41_phospho_egfr") / P("c42_phospho_panel") + plot_layout(heights = c(0.8, 1.2)), 180, 230, main = FALSE)
fig28("SglyLUAD_FigureS12", ((P("c46_survival_forest") | P("c48_survival_screen")) + plot_layout(widths = c(1.5, 1))) / free(P("c47_km")) + plot_layout(heights = c(1, 1.1)), 180, 240, main = FALSE,
      alt = ((P("c46_survival_forest") | P("c48_survival_screen")) + plot_layout(widths = c(1.5, 1))) / P("c47_km") + plot_layout(heights = c(1, 1.1)))
fig28("SglyLUAD_FigureS13", (P("c49_dotplot") | P("c50_localisation")) + plot_layout(widths = c(1.3, 1)), 180, 215, main = FALSE)

## ---------------------------------------------------------------- 6. placement table and checks
PL <- data.frame(new = c(paste0("Figure 1", LETTERS[1:4]), paste0("Figure 2", LETTERS[1:6]), paste0("Figure 3", LETTERS[1:6]), paste0("Figure 4", LETTERS[1:5]),
                         paste0("Figure 5", LETTERS[1:4]), "Figure S1A", "Figure S1B", "Figure S2", paste0("Figure S3", LETTERS[1:5]), paste0("Figure S4", LETTERS[1:4]),
                         "Figure S5", "Figure S6A", "Figure S6B", "Figure S7A", "Figure S7B", paste0("Figure S8", LETTERS[1:3]), paste0("Figure S9", LETTERS[1:3]),
                         "Figure S10", "Figure S11A", "Figure S11B", "Figure S12A-C", "Figure S13A-B"),
                 panel = c("c01", "c02", "c03", "c04", "c05n", "c06n", "c54 (new)", "c07", "c55 (new)", "c10", "c11n", "c12", "c13", "c14", "c15", "c17",
                           "c18", "c19", "c20", "c53", "c35", "c21", "c23", "c24", "c25", "c33", "c34", "c32", "c08", "c09", "c56 (new)", "c56b (new)", "c57 (new)",
                           "c37", "c16", "c38", "c39", "c52", "c22", "c36", "c40", "c27", "c43", "c44", "c45", "c28", "c29", "c30", "c31", "c41", "c42", "c46-c48", "c49-c50"))
write.table(PL, file.path(WORK, "28_figure_placement.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!requireNamespace("pdftools", quietly = TRUE)) try(install.packages("pdftools", repos = "https://cloud.r-project.org"), silent = TRUE)
pdfs <- c(file.path(WORK, paste0("SglyLUAD_Figure", 1:5, ".pdf")), list.files(OUT_SUPP, "\\.pdf$", full.names = TRUE)); pdfs <- pdfs[file.exists(pdfs)]
if (requireNamespace("pdftools", quietly = TRUE)) for (f in pdfs) {
  tx <- paste(pdftools::pdf_text(f), collapse = " ")
  hit <- unique(regmatches(tx, gregexpr("(?i)\\b(tumour\\w*|\\w*centr(ed|ing)|localis\\w*|modelled|labelled|fibres?|programme|colour\\w*|grey)\\b", tx, perl = TRUE))[[1]])
  fo <- unique(sub("^[A-Z]{6}\\+", "", pdftools::pdf_fonts(f)$name))
  lg(sprintf("check %s: British spellings %s; fonts %s", basename(f), if (length(hit)) paste(hit, collapse = ", ") else "none", paste(fo, collapse = ", ")))
} else lg("pdftools not available: spelling and font check skipped")
lg(sprintf("Figures made %d of 18; failed: %s; %.1f min", length(MADE), if (length(ERR28)) paste(names(ERR28), collapse = ", ") else "none",
           as.numeric(difftime(Sys.time(), t0_28, units = "mins"))))
if (length(ERR) ) lg("Candidate panels that failed in the script 25 code: ", paste(names(ERR), collapse = ", "))
close(logcon22)
