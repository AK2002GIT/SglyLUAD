# SglyLUAD_27_revision.R  SglyLUAD, script 27: analyses added at peer review (reviewer 2, points 1 to 4)
# Written 2026-12-19, before any result of this script was read.
# One command:  source("scripts/SglyLUAD_27_revision.R")      (about 3 to 6 min)
#
# PRE-SPECIFICATION (added after the primary analysis, at the request of reviewer 2; none of it changes a primary label)
# A. Uncentered protein-adjusted tumor vs normal (reviewer 2, point 2). Uncentered adjusted = 02_glyco_adjusted + the per-sample shift of
#    02_adjusted_sample_shifts.tsv (sign confirmed in script 12). Same glycoforms (TvN__pass_adj), same paired limma test, same labels:
#    Changed = FDR < 0.05 and |log2FC| >= 0.58; Equivalent = TOST within +-0.32 log2 at FDR < 0.05; else Inconclusive.
#    Guard: uncentered logFC = centered logFC + mean over observed pairs of (shift_T - shift_N), largest gap below 1e-8.
#    Readout: counts, and how many of the glycoforms Changed only after adjustment are also Changed (same direction) without centering.
# B. Overlap (point 4). Glycoform sets Changed on the unadjusted, the protein-adjusted (centered) and the uncentered matrix; for each set
#    the status in the other matrix: Same direction, Opposite direction, Not Changed, Not tested.
# C. Discrimination of tumor and adjacent normal lung (point 1). Glycoforms tested on both matrices; the 101 complete pairs (202 samples);
#    for each glycoform only the samples where the protein-adjusted value is measured. AUROC (tumor = positive class) of the unadjusted
#    glycoform, the protein-adjusted glycoform (centered and uncentered) and the protein alone (glycoform minus uncentered adjusted value,
#    that is the aligned protein). Discrimination = max(AUROC, 1 - AUROC); in-sample, no independent cohort. Added value: 10-fold
#    cross-validated AUROC (folds by participant, seed 26900001) of logistic models protein alone and protein + glycoform; gain = difference.
#    Null: the glycoform values permuted across samples (seed 26900001 + 1000 + row), same folds. Gains of 0.02 and 0.05 are reported; the
#    real share above each is read against the null share. Descriptive (no label).
# D. Location plausibility (point 3). UniProt 2026_03 (file already used for SqnPAN). A protein has secretory-pathway evidence when it has
#    a signal peptide, a transmembrane segment, an extracellular, lumenal or vesicular topological domain, or a subcellular location that
#    names the secretory route (secreted, cell membrane, endoplasmic reticulum, Golgi, lysosome, endosome, extracellular, cell surface,
#    vacuole, vesicle, melanosome, sarcolemma, acrosome). Sites map to UniProt through 06_site_structure_features.tsv. Glycoforms on
#    proteins without evidence are flagged; the tumor vs normal tests are refitted without them as a sensitivity count.
# E. Table S2 gets the new columns; Table S1 gets the new checks; the revised workbook 1 of 4 is written to
#    results\revision\SupplementaryTables (the first-submission workbook in supplementary\first_submission is not touched).
# Finished scripts are never modified; this script reads only saved files.

t0 <- Sys.time()
ROOT <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
PROC <- file.path(ROOT, "data", "processed"); TAB <- file.path(ROOT, "results", "tables"); LOGD <- file.path(ROOT, "results", "logs")
UNIPROT <- file.path(Sys.getenv("SQNPAN_ROOT", file.path(dirname(ROOT), "SqnPAN")), "data", "raw", "Uniprot", "uniprot_2026_03_features_stream.gz")
WB_IN <- file.path(ROOT, "supplementary", "first_submission", "SglyLUAD_SupplementaryTables_S01_S02.xlsx")
REV_T <- file.path(ROOT, "results", "revision", "SupplementaryTables")
for (d in c(LOGD, REV_T)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
SEED27 <- 26900001L
FDR_CUT <- 0.05; LFC_CUT <- 0.58; DELTA <- 0.32; MIN_N <- 5L; N_FOLD <- 10L
GAINS <- c(0.02, 0.05)
LOC_PAT <- "secreted|cell membrane|endoplasmic reticulum|golgi|lysosom|endosom|extracellular|cell surface|vacuol|vesicle|melanosome|sarcolemma|acrosom"

for (p in c("limma", "openxlsx")) if (!requireNamespace(p, quietly = TRUE)) {
  if (p == "limma") stop("limma is missing (it was used by every earlier script).") else install.packages(p, repos = "https://cloud.r-project.org") }
logcon <- file(file.path(LOGD, "27_revision_log.txt"), open = "wt")
lg <- function(...) { s <- paste0(...); cat(s, "\n"); cat(s, "\n", file = logcon); flush(logcon) }
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
wt <- function(x, f) { write.table(x, file.path(TAB, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); lg("saved ", f, " (", fmt(nrow(x)), " rows)") }
lg("SglyLUAD_27_revision.R started ", format(t0), " | ", R.version.string, " | limma ", as.character(packageVersion("limma")))

## ---------------------------------------------------------------- section 1: inputs and guards
fin <- c(file.path(PROC, c("02_sample_table.rds", "02_glyco_info.rds", "02_glyco_unadjusted.rds", "02_glyco_adjusted.rds", "02_filter_flags.rds",
                          "02_adjusted_sample_shifts.tsv", "06_site_structure_features.tsv")), file.path(TAB, "04_TvN_glycoform_run1.tsv"), UNIPROT, WB_IN)
if (any(!file.exists(fin))) stop("Missing input: ", paste(fin[!file.exists(fin)], collapse = ", "))
m5 <- tools::md5sum(fin); for (i in seq_along(m5)) lg("input md5 ", m5[i], "  ", basename(names(m5)[i]))

st <- readRDS(file.path(PROC, "02_sample_table.rds")); info <- readRDS(file.path(PROC, "02_glyco_info.rds"))
U <- readRDS(file.path(PROC, "02_glyco_unadjusted.rds")); A <- readRDS(file.path(PROC, "02_glyco_adjusted.rds"))
flags <- readRDS(file.path(PROC, "02_filter_flags.rds"))
stopifnot(identical(colnames(U), st$key), identical(colnames(A), st$key), identical(rownames(U), info$id), identical(rownames(A), info$id),
          identical(flags$id, info$id))
tc <- which(st$type == "T" & st$has_pair); nc <- match(paste0(st$participant[tc], ".N"), st$key)
stopifnot(!anyNA(nc), length(tc) == 101L)
rU <- which(flags$TvN__pass_unadj); rA <- which(flags$TvN__pass_adj)
lg(sprintf("Glycoforms tested: unadjusted %s, protein-adjusted %s, both %s", fmt(length(rU)), fmt(length(rA)), fmt(length(intersect(rU, rA)))))

sh <- read.delim(file.path(PROC, "02_adjusted_sample_shifts.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
if (!identical(names(sh), c("key", "adjusted_sample_shift_removed")) || !setequal(sh$key, st$key)) stop("02_adjusted_sample_shifts.tsv differs from script 12's reading.")
shift <- sh$adjusted_sample_shift_removed[match(st$key, sh$key)]; stopifnot(!anyNA(shift))
mT <- median(shift[st$type == "T"]); mN <- median(shift[st$type == "N"])
lg(sprintf("Shift medians: tumors %.4f, normals %.4f (script 12: +0.252 and -0.296)", mT, mN))
if (abs(mT - 0.252) > 0.0006 || abs(mN + 0.296) > 0.0006) stop("Shift medians differ from script 12.")
Au <- sweep(A, 2, shift, "+")

test_TOST <- function(D) {             # copy of SglyLUAD_04_helpers.R test_TOST (same guard)
  fit <- limma::lmFit(D); eb <- limma::eBayes(fit)
  b <- unname(fit$coefficients[, 1]); se <- unname(sqrt(eb$s2.post) * fit$stdev.unscaled[, 1]); df <- rep_len(unname(eb$df.total), nrow(D))
  tt <- unname(eb$t[, 1]); pp <- unname(eb$p.value[, 1])
  t_re <- b / se; p_re <- 2 * stats::pt(-abs(t_re), df)
  if (max(abs(t_re - tt) / pmax(1, abs(tt))) > 1e-8 || max(abs(p_re - pp)) > 1e-8) stop("TOST guard failed.")
  p_tost <- pmax(stats::pt((b + DELTA) / se, df, lower.tail = FALSE), stats::pt((b - DELTA) / se, df, lower.tail = TRUE))
  data.frame(logFC = b, se = se, df = df, p = pp, fdr = p.adjust(pp, "BH"), p_tost = p_tost, fdr_tost = p.adjust(p_tost, "BH"))
}
lab3 <- function(r) { ch <- r$fdr < FDR_CUT & abs(r$logFC) >= LFC_CUT; eq <- r$fdr_tost < FDR_CUT
  if (any(ch & eq)) stop("A glycoform is both Changed and Equivalent.")
  ifelse(ch, ifelse(r$logFC > 0, "Changed_up", "Changed_down"), ifelse(eq, "Equivalent", "Inconclusive")) }
pairdiff <- function(M, rows) M[rows, tc, drop = FALSE] - M[rows, nc, drop = FALSE]

resUn <- test_TOST(pairdiff(U, rU)); labUn <- lab3(resUn)
resC  <- test_TOST(pairdiff(A, rA)); labC  <- lab3(resC)
g4 <- read.delim(file.path(TAB, "04_TvN_glycoform_run1.tsv"), stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
iu <- match(info$id[rU], g4$id); ia <- match(info$id[rA], g4$id)
if (anyNA(iu) || anyNA(ia)) stop("Some tested glycoforms are not in 04_TvN_glycoform_run1.tsv.")
gap_rep <- max(abs(resUn$logFC - g4$logFC_unadj[iu]), abs(resUn$fdr - g4$fdr_unadj[iu]), abs(resC$logFC - g4$logFC_adj[ia]), abs(resC$fdr - g4$fdr_adj[ia]))
lab_ok <- identical(labUn, g4$label_unadj[iu]) && identical(labC, g4$label_adj[ia])
lg(sprintf("Reproduction of Table S2 (script 04): largest gap %.1e; labels identical: %s", gap_rep, lab_ok))
if (gap_rep > 1e-9 || !lab_ok) stop("The recomputed tumor vs normal results differ from script 04.")
cnt <- function(l) c(up = sum(l == "Changed_up"), down = sum(l == "Changed_down"), eq = sum(l == "Equivalent"), inc = sum(l == "Inconclusive"))
cU <- cnt(labUn); cC <- cnt(labC)
lg(sprintf("Unadjusted: %s up, %s down, %s Equivalent, %s Inconclusive | adjusted: %s up, %s down, %s Equivalent, %s Inconclusive",
           fmt(cU[1]), fmt(cU[2]), fmt(cU[3]), fmt(cU[4]), fmt(cC[1]), fmt(cC[2]), fmt(cC[3]), fmt(cC[4])))
if (!identical(unname(cU[1:2]), c(1446L, 1272L)) || !identical(unname(cC[1:2]), c(662L, 573L))) stop("Changed counts differ from the manuscript.")
CHK <- list(); addchk <- function(section, analysis, control, value, status) CHK[[length(CHK) + 1]] <<- data.frame(section = section, analysis = analysis,
  control = control, value = value, status = status, stringsAsFactors = FALSE)
addchk("2.2", "Revision: tumor vs normal reproduced", "Recomputed unadjusted and protein-adjusted results equal Table S2", sprintf("largest gap %.1e; labels identical", gap_rep), "Passed")

## ---------------------------------------------------------------- section 2: A, uncentered protein-adjusted
lg("--- section 2: uncentered protein-adjusted tumor vs normal (reviewer 2, point 2)")
DAu <- pairdiff(Au, rA); resN <- test_TOST(DAu); labN <- lab3(resN)
ob <- !is.na(pairdiff(A, rA)); dpair <- shift[tc] - shift[nc]
expect <- as.vector((ob %*% dpair) / rowSums(ob)); gapN <- max(abs(resN$logFC - resC$logFC - expect))
lg(sprintf("Guard uncentered logFC = centered logFC + mean pair shift difference: largest gap %.1e", gapN)); if (gapN > 1e-8) stop("Uncentered guard failed.")
addchk("2.2", "Revision: uncentered protein-adjusted", "Uncentered logFC = centered logFC + mean pair shift difference", sprintf("largest gap %.1e", gapN), "Passed")
cN <- cnt(labN)
lg(sprintf("Uncentered adjusted: %s up, %s down, %s Equivalent, %s Inconclusive (of %s); median logFC centered %.3f, uncentered %.3f; mean pair shift difference median %.3f",
           fmt(cN[1]), fmt(cN[2]), fmt(cN[3]), fmt(cN[4]), fmt(length(rA)), median(resC$logFC), median(resN$logFC), median(expect)))

## ---------------------------------------------------------------- section 3: B, overlap
lg("--- section 3: overlap of Changed sets (reviewer 2, point 4)")
ids <- info$id[sort(union(rU, rA))]
G <- data.frame(id = ids, stringsAsFactors = FALSE)
put <- function(rows, v) { x <- rep(NA, length(ids)); x[match(info$id[rows], ids)] <- v; x }
G$label_unadj <- put(rU, labUn); G$label_adj <- put(rA, labC); G$label_unc <- put(rA, labN)
G$logFC_unc <- put(rA, resN$logFC); G$se_unc <- put(rA, resN$se); G$p_unc <- put(rA, resN$p); G$fdr_unc <- put(rA, resN$fdr); G$fdr_tost_unc <- put(rA, resN$fdr_tost)
dirf <- function(l) ifelse(is.na(l), "nt", ifelse(l == "Changed_up", "up", ifelse(l == "Changed_down", "down", "none")))
dU <- dirf(G$label_unadj); dA <- dirf(G$label_adj); dN <- dirf(G$label_unc); ch <- function(d) d %in% c("up", "down")
cmp2 <- function(a, b) ifelse(b == "nt", "Not tested", ifelse(b == "none", "Not Changed", ifelse(b == a, "Same direction", "Opposite direction")))
PARTS <- c("Same direction", "Opposite direction", "Not Changed", "Not tested")
bar <- function(k, lab, sel, a, b) { t <- table(factor(cmp2(a[sel], b[sel]), levels = PARTS)); data.frame(order = k, bar = lab, n_set = sum(sel), part = PARTS, n = as.integer(t)) }
adj_only <- ch(dA) & !ch(dU)
OV <- rbind(bar(1, "Changed unadjusted; status after protein adjustment", ch(dU), dU, dA),
            bar(2, "Changed after protein adjustment; status unadjusted", ch(dA), dA, dU),
            bar(3, "Changed only after protein adjustment; status without centering", adj_only, dA, dN),
            bar(4, "Changed unadjusted; status after protein adjustment without centering", ch(dU), dU, dN),
            bar(5, "Changed after protein adjustment without centering; status with centering", ch(dN), dN, dA))
wt(OV, "27_overlap_bars.tsv")
for (k in 1:5) { o <- OV[OV$order == k, ]; lg(sprintf("  %s (n = %s): %s", o$bar[1], fmt(o$n_set[1]), paste(sprintf("%s %s", o$part, fmt(o$n)), collapse = "; "))) }
pat <- as.data.frame(table(unadjusted = dU, adjusted = dA, uncentered = dN)); pat <- pat[pat$Freq > 0, ]; wt(pat, "27_overlap_patterns.tsv")
ao_dir <- table(dA[adj_only]); lg(sprintf("Changed only after adjustment: %s (up %s, down %s)", fmt(sum(adj_only)), fmt(ao_dir["up"]), fmt(ao_dir["down"])))

## ---------------------------------------------------------------- section 4: D, location plausibility
lg("--- section 4: location plausibility (reviewer 2, point 3)")
up <- read.delim(gzfile(UNIPROT), quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = "")
need <- c("Entry", "Topological domain", "Transmembrane", "Signal peptide", "Subcellular location [CC]")
if (length(setdiff(need, names(up)))) stop("UniProt file lacks: ", paste(setdiff(need, names(up)), collapse = ", "))
for (k in need[-1]) up[[k]][is.na(up[[k]])] <- ""
ev_sp <- nzchar(up[["Signal peptide"]]); ev_tm <- nzchar(up[["Transmembrane"]])
ev_topo <- grepl("Extracellular|Lumenal|Vesicular|Intravesicular", up[["Topological domain"]])
ev_cc <- grepl(LOC_PAT, up[["Subcellular location [CC]"]], ignore.case = TRUE)
up$sec <- ev_sp | ev_tm | ev_topo | ev_cc
up$basis <- trimws(paste(ifelse(ev_sp, "signal peptide;", ""), ifelse(ev_tm, "transmembrane;", ""), ifelse(ev_topo, "topology;", ""), ifelse(ev_cc, "location;", "")))
lg(sprintf("UniProt entries %s; with secretory-pathway evidence %s (%.1f%%)", fmt(nrow(up)), fmt(sum(up$sec)), 100 * mean(up$sec)))
f6 <- read.delim(file.path(PROC, "06_site_structure_features.tsv"), stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
sid <- info$site_id[match(G$id, info$id)]; acc <- f6$uniprot[match(sid, f6$site_id)]; ev <- up$sec[match(acc, up$Entry)]
G$uniprot <- acc
G$location <- ifelse(is.na(acc) | is.na(ev), "Not_mapped", ifelse(ev, "Secretory_evidence", "No_secretory_evidence"))
G$location_basis <- up$basis[match(acc, up$Entry)]
loc_sum <- function(sel, nm) { t <- table(factor(G$location[sel], levels = c("Secretory_evidence", "No_secretory_evidence", "Not_mapped")))
  data.frame(set = nm, n = sum(sel), secretory = t[[1]], no_secretory = t[[2]], not_mapped = t[[3]], share_no_secretory = round(t[[2]] / sum(sel), 4)) }
LS <- rbind(loc_sum(!is.na(G$label_unadj) | !is.na(G$label_adj), "All tested"), loc_sum(ch(dU), "Changed unadjusted"), loc_sum(ch(dA), "Changed protein-adjusted"),
            loc_sum(adj_only, "Changed only after adjustment"), loc_sum(ch(dN), "Changed protein-adjusted without centering"),
            loc_sum(dA == "up", "Changed up protein-adjusted"), loc_sum(dA == "down", "Changed down protein-adjusted"))
wt(LS, "27_location_summary.tsv"); for (i in seq_len(nrow(LS))) lg(sprintf("  %s: %s of %s without secretory evidence (%.1f%%), %s not mapped", LS$set[i], fmt(LS$no_secretory[i]), fmt(LS$n[i]), 100 * LS$share_no_secretory[i], fmt(LS$not_mapped[i])))
gi <- match(G$id, g4$id); G$gene <- g4$gene[gi]; G$site <- g4$site[gi]; G$glycan <- g4$glycan[gi]
G$logFC_unadj <- g4$logFC_unadj[gi]; G$logFC_adj <- g4$logFC_adj[gi]
FL <- G[ch(dA) & G$location == "No_secretory_evidence", c("id", "gene", "site", "glycan", "uniprot", "label_unadj", "logFC_unadj", "label_adj", "logFC_adj", "label_unc", "logFC_unc")]
FL <- FL[order(FL$logFC_adj), ]; wt(FL, "27_location_flagged_changed.tsv")
for (gname in c("NOL8", "SAFB2")) { x <- G[G$gene %in% gname & ch(dA), ]
  lg(sprintf("  %s: %d protein-adjusted Changed glycoforms, location %s (%s); adjusted logFC %s", gname, nrow(x), paste(unique(x$location), collapse = "/"),
             paste(unique(x$uniprot), collapse = "/"), paste(sprintf("%.2f", x$logFC_adj), collapse = ", "))) }
top20 <- G[ch(dA) & dA == "down", ]; top20 <- top20[order(top20$logFC_adj), ][1:min(20, nrow(top20)), ]
lg(sprintf("  Of the 20 largest protein-adjusted decreases, %d are on proteins without secretory evidence (%s)", sum(top20$location == "No_secretory_evidence"),
           paste(unique(top20$gene[top20$location == "No_secretory_evidence"]), collapse = ", ")))
keepA <- rA[G$location[match(info$id[rA], G$id)] != "No_secretory_evidence"]; keepU <- rU[G$location[match(info$id[rU], G$id)] != "No_secretory_evidence"]
cK <- cnt(lab3(test_TOST(pairdiff(A, keepA)))); cKU <- cnt(lab3(test_TOST(pairdiff(U, keepU)))); cKN <- cnt(lab3(test_TOST(pairdiff(Au, keepA))))
lg(sprintf("Refit without flagged glycoforms: unadjusted %s up, %s down (of %s); adjusted %s up, %s down (of %s); uncentered %s up, %s down",
           fmt(cKU[1]), fmt(cKU[2]), fmt(length(keepU)), fmt(cK[1]), fmt(cK[2]), fmt(length(keepA)), fmt(cKN[1]), fmt(cKN[2])))
SENS <- data.frame(matrix = c("Unadjusted", "Protein-adjusted", "Protein-adjusted without centering"), tested = c(length(keepU), length(keepA), length(keepA)),
                   up = c(cKU[1], cK[1], cKN[1]), down = c(cKU[2], cK[2], cKN[2]), equivalent = c(cKU[3], cK[3], cKN[3]))
wt(SENS, "27_location_sensitivity.tsv")

## ---------------------------------------------------------------- section 5: C, discrimination
lg("--- section 5: discrimination of tumor and adjacent normal lung (reviewer 2, point 1)")
Rb <- sort(intersect(rU, rA)); cols <- c(tc, nc); y <- rep(c(1L, 0L), each = 101L)
set.seed(SEED27); foldp <- sample(rep_len(seq_len(N_FOLD), 101L)); fold <- c(foldp, foldp)
auc_vec <- function(x, yy) { n1 <- sum(yy == 1L); n0 <- sum(yy == 0L); if (n1 < MIN_N || n0 < MIN_N) return(NA_real_)
  r <- rank(x); (sum(r[yy == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
cv_auc <- function(yy, X, ff) { pr <- rep(NA_real_, length(yy))
  for (k in unique(ff)) { tr <- ff != k; te <- !tr; if (!any(te) || length(unique(yy[tr])) < 2L) next
    fit <- suppressWarnings(stats::glm.fit(cbind(1, X[tr, , drop = FALSE]), yy[tr], family = stats::binomial()))
    b <- fit$coefficients; b[is.na(b)] <- 0; pr[te] <- cbind(1, X[te, , drop = FALSE]) %*% b }
  ok <- !is.na(pr); auc_vec(pr[ok], yy[ok]) }
## guard: the aligned protein (glycoform minus uncentered adjusted value) is the same for all glycoforms of a gene in a sample
gg <- info$gene[Rb]; mult <- names(which(table(gg) >= 2)); set.seed(SEED27 + 999L); chk <- sample(mult, min(200L, length(mult)))
gapP <- max(vapply(chk, function(g) { r <- Rb[gg == g]; P <- U[r, cols, drop = FALSE] - Au[r, cols, drop = FALSE]
  s <- apply(P, 2, function(v) { v <- v[!is.na(v)]; if (length(v) > 1) diff(range(v)) else 0 }); max(s) }, 0))
lg(sprintf("Guard aligned protein identical within gene (200 genes): largest within-sample range %.1e", gapP)); if (gapP > 1e-8) stop("Protein guard failed.")
addchk("2.2", "Revision: discrimination", "Aligned protein identical for all glycoforms of a gene in a sample (200 genes)", sprintf("largest range %.1e", gapP), "Passed")
n <- length(Rb); out <- matrix(NA_real_, n, 8, dimnames = list(NULL, c("auc_unadj", "auc_adj", "auc_adj_unc", "auc_protein", "cv_protein", "cv_protein_glyco", "cv_protein_null", "n_samples")))
t5 <- Sys.time()
for (j in seq_len(n)) { i <- Rb[j]; a <- A[i, cols]; ok <- !is.na(a); yy <- y[ok]
  if (sum(yy == 1L) < MIN_N || sum(yy == 0L) < MIN_N) next
  u <- U[i, cols][ok]; au <- Au[i, cols][ok]; pr <- u - au; ff <- fold[ok]
  set.seed(SEED27 + 1000L + j); un <- sample(u)
  cvp <- cv_auc(yy, cbind(pr), ff)
  out[j, ] <- c(auc_vec(u, yy), auc_vec(a[ok], yy), auc_vec(au, yy), auc_vec(pr, yy), cvp, cv_auc(yy, cbind(pr, u), ff), cv_auc(yy, cbind(pr, un), ff), sum(ok))
  if (j %% 1000L == 0L) lg(sprintf("  discrimination %s of %s glycoforms, %.1f min", fmt(j), fmt(n), as.numeric(difftime(Sys.time(), t5, units = "mins")))) }
D <- data.frame(id = info$id[Rb], out, stringsAsFactors = FALSE)
disc <- function(a) pmax(a, 1 - a)
D$disc_unadj <- disc(D$auc_unadj); D$disc_adj <- disc(D$auc_adj); D$disc_adj_unc <- disc(D$auc_adj_unc); D$disc_protein <- disc(D$auc_protein)
D$cv_gain <- D$cv_protein_glyco - D$cv_protein; D$cv_gain_null <- D$cv_protein_null - D$cv_protein
## positive check: the sign of AUROC - 0.5 agrees with the sign of the paired log2FC for Changed glycoforms
k <- match(D$id, G$id); sgnU <- sign(G$logFC_unadj[k]); okc <- ch(dU)[k] & is.finite(D$auc_unadj)
agree <- mean(sign(D$auc_unadj[okc] - 0.5) == sgnU[okc]); lg(sprintf("Direction check (Changed unadjusted): AUROC side agrees with log2FC sign in %.1f%%", 100 * agree))
addchk("2.2", "Revision: discrimination", "AUROC direction agrees with paired log2FC sign (Changed unadjusted)", sprintf("%.1f%%", 100 * agree), if (agree >= 0.95) "Passed" else "FAILED")
q3 <- function(x) { x <- x[is.finite(x)]; sprintf("%.3f (%.3f-%.3f)", median(x), quantile(x, 0.25), quantile(x, 0.75)) }
shr <- function(x) round(mean(x, na.rm = TRUE), 4)
sets <- list("All tested in both" = rep(TRUE, nrow(D)), "Changed unadjusted" = ch(dU)[k], "Changed protein-adjusted" = ch(dA)[k],
             "Changed only after adjustment" = adj_only[k], "Changed protein-adjusted without centering" = ch(dN)[k])
DS <- do.call(rbind, lapply(names(sets), function(nm) { s <- sets[[nm]] & is.finite(D$auc_unadj); d <- D[s, ]
  data.frame(set = nm, n = nrow(d), disc_unadj = q3(d$disc_unadj), disc_adj = q3(d$disc_adj), disc_adj_unc = q3(d$disc_adj_unc), disc_protein = q3(d$disc_protein),
             share_unadj_gt_protein = shr(d$disc_unadj > d$disc_protein), share_adj_gt_protein = shr(d$disc_adj > d$disc_protein),
             share_adj_gt_unadj_002 = shr(d$disc_adj >= d$disc_unadj + 0.02), share_unadj_gt_adj_002 = shr(d$disc_unadj >= d$disc_adj + 0.02),
             cv_protein = q3(d$cv_protein), cv_protein_glyco = q3(d$cv_protein_glyco),
             share_gain_002 = shr(d$cv_gain >= GAINS[1]), share_gain_005 = shr(d$cv_gain >= GAINS[2]),
             null_share_gain_002 = shr(d$cv_gain_null >= GAINS[1]), null_share_gain_005 = shr(d$cv_gain_null >= GAINS[2]), stringsAsFactors = FALSE) }))
wt(DS, "27_discrimination_summary.tsv")
for (i in seq_len(nrow(DS))) lg(sprintf("  %s (n %s): discrimination unadj %s, adj %s, adj uncentered %s, protein %s | glyco > protein %.1f%%, adj > protein %.1f%%, adj >= unadj + 0.02 %.1f%%, unadj >= adj + 0.02 %.1f%% | CV protein %s, protein + glyco %s, gain >= 0.02 %.1f%% (null %.1f%%), >= 0.05 %.1f%% (null %.1f%%)",
  DS$set[i], fmt(DS$n[i]), DS$disc_unadj[i], DS$disc_adj[i], DS$disc_adj_unc[i], DS$disc_protein[i], 100 * DS$share_unadj_gt_protein[i], 100 * DS$share_adj_gt_protein[i],
  100 * DS$share_adj_gt_unadj_002[i], 100 * DS$share_unadj_gt_adj_002[i], DS$cv_protein[i], DS$cv_protein_glyco[i], 100 * DS$share_gain_002[i], 100 * DS$null_share_gain_002[i],
  100 * DS$share_gain_005[i], 100 * DS$null_share_gain_005[i]))
nullA <- DS$null_share_gain_002[1]; addchk("2.2", "Revision: discrimination", "Permuted-glycoform null of the cross-validated gain (all tested, gain >= 0.02)",
  sprintf("null %.1f%% vs real %.1f%%", 100 * nullA, 100 * DS$share_gain_002[1]), "Reported")
Dt <- merge(D, G[, c("id", "gene", "site", "glycan", "label_unadj", "label_adj", "location")], by = "id")
TOPa <- Dt[Dt$label_adj %in% c("Changed_up", "Changed_down"), ]; TOPa <- TOPa[order(-TOPa$cv_gain), ][1:min(20, nrow(TOPa)), ]
TOPd <- Dt[order(-Dt$disc_unadj), ][1:20, ]
wt(rbind(cbind(list = "Largest cross-validated gain, protein-adjusted Changed", TOPa), cbind(list = "Best single-glycoform discrimination (unadjusted)", TOPd)), "27_discrimination_top.tsv")
lg(sprintf("Best unadjusted glycoform: %s N%s %s, discrimination %.3f (protein %.3f)", TOPd$gene[1], TOPd$site[1], TOPd$glycan[1], TOPd$disc_unadj[1], TOPd$disc_protein[1]))
lg(sprintf("Section 5 took %.1f min", as.numeric(difftime(Sys.time(), t5, units = "mins"))))

## ---------------------------------------------------------------- section 6: per-glycoform table, Table S1/S2 workbook
lg("--- section 6: tables")
R27 <- merge(G[, c("id", "logFC_unc", "se_unc", "p_unc", "fdr_unc", "fdr_tost_unc", "label_unc", "uniprot", "location", "location_basis")],
             D[, c("id", "auc_unadj", "auc_adj", "auc_adj_unc", "auc_protein", "cv_protein", "cv_protein_glyco", "cv_protein_null", "n_samples")], by = "id", all.x = TRUE)
names(R27) <- c("id", "logFC_adj_uncentered", "se_adj_uncentered", "p_adj_uncentered", "fdr_adj_uncentered", "fdr_tost_adj_uncentered", "label_adj_uncentered",
                "uniprot", "location_uniprot", "location_basis", "auroc_unadj", "auroc_adj", "auroc_adj_uncentered", "auroc_protein", "cv_auroc_protein",
                "cv_auroc_protein_plus_glycoform", "cv_auroc_protein_plus_permuted", "auroc_samples")
wt(R27, "27_glycoform_revision.tsv")
DESC <- c(logFC_adj_uncentered = "Paired tumor minus normal log2 fold change of the protein-adjusted value without the per-sample median centering (revision; reviewer 2, point 2)",
  se_adj_uncentered = "Moderated standard error of that change", p_adj_uncentered = "Moderated paired t-test P value", fdr_adj_uncentered = "Benjamini-Hochberg FDR over the tested glycoforms",
  fdr_tost_adj_uncentered = "FDR of the two one-sided tests at +-0.32 log2", label_adj_uncentered = "Label without centering (Changed, Equivalent, Inconclusive; same rules as label_adj)",
  uniprot = "UniProt accession of the site (release 2026_03)", location_uniprot = "Secretory_evidence: signal peptide, transmembrane segment, extracellular, lumenal or vesicular topology, or a secretory-route subcellular location in UniProt; No_secretory_evidence: none of these; Not_mapped: no UniProt entry",
  location_basis = "Which UniProt evidence was found", auroc_unadj = "AUROC, tumor vs adjacent normal (101 pairs), unadjusted glycoform; above 0.5 means higher in tumors; in-sample",
  auroc_adj = "AUROC of the protein-adjusted glycoform (centered)", auroc_adj_uncentered = "AUROC of the protein-adjusted glycoform without centering",
  auroc_protein = "AUROC of the protein of the same gene, same samples", cv_auroc_protein = "10-fold cross-validated AUROC (folds by participant), logistic model with the protein alone",
  cv_auroc_protein_plus_glycoform = "Cross-validated AUROC, protein plus unadjusted glycoform", cv_auroc_protein_plus_permuted = "Cross-validated AUROC, protein plus the glycoform permuted across samples (null)",
  auroc_samples = "Samples with the protein-adjusted value measured (of 202)")
wb_ok <- tryCatch({
  rd <- openxlsx::read.xlsx(WB_IN, sheet = "README", colNames = FALSE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
  s1 <- openxlsx::read.xlsx(WB_IN, sheet = "S1_controls_overview", colNames = TRUE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
  s2 <- openxlsx::read.xlsx(WB_IN, sheet = "S2_TvN_glycoforms", colNames = TRUE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
  stopifnot(identical(names(s1)[1:5], c("section", "analysis", "control", "value", "status")), "id" %in% names(s2))
  s2n <- cbind(s2, R27[match(s2$id, R27$id), -1])
  lg(sprintf("Protein-adjusted glycoforms not in Table S2 (not tested unadjusted): %d", sum(!R27$id[!is.na(R27$label_adj_uncentered)] %in% s2$id)))
  add <- do.call(rbind, CHK); add2 <- s1[rep(1L, nrow(add)), , drop = FALSE]; add2[] <- NA; add2[, 1:5] <- add[, 1:5]; s1n <- rbind(s1, add2)
  rr <- matrix(NA_character_, length(DESC) + 2, ncol(rd)); rr[1, 1] <- "Columns added to Table S2 in the revision (19 December 2026)"
  rr[3:(length(DESC) + 2), 1] <- names(DESC); rr[3:(length(DESC) + 2), min(2, ncol(rd))] <- if (ncol(rd) >= 2) unname(DESC) else paste(names(DESC), unname(DESC))
  rdn <- rbind(rd, setNames(as.data.frame(rr, stringsAsFactors = FALSE), names(rd)))
  wb <- openxlsx::createWorkbook()
  for (nm in c("README", "S1_controls_overview", "S2_TvN_glycoforms")) openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, "README", rdn, colNames = FALSE); openxlsx::writeData(wb, "S1_controls_overview", s1n); openxlsx::writeData(wb, "S2_TvN_glycoforms", s2n)
  hs <- openxlsx::createStyle(textDecoration = "bold"); openxlsx::addStyle(wb, "S1_controls_overview", hs, rows = 1, cols = seq_len(ncol(s1n)))
  openxlsx::addStyle(wb, "S2_TvN_glycoforms", hs, rows = 1, cols = seq_len(ncol(s2n)))
  fo <- file.path(REV_T, "SglyLUAD_SupplementaryTables_S01_S02.xlsx"); openxlsx::saveWorkbook(wb, fo, overwrite = TRUE)
  back <- openxlsx::read.xlsx(fo, sheet = "S2_TvN_glycoforms", colNames = TRUE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
  same <- isTRUE(all.equal(back[, names(s2)], s2, check.attributes = FALSE))
  lg(sprintf("Workbook 1 of 4 written to Revision: S2 %s rows x %d columns (was %d); original columns identical after reading back: %s; S1 rows %d (was %d)",
             fmt(nrow(s2n)), ncol(s2n), ncol(s2), same, nrow(s1n), nrow(s1)))
  same }, error = function(e) { lg("WORKBOOK FAILED: ", conditionMessage(e)); FALSE })

## ---------------------------------------------------------------- verdict
vt <- c(sprintf("27 revision analyses, %s", format(Sys.time())),
  sprintf("A uncentered adjusted: %s up, %s down, %s Equivalent, %s Inconclusive of %s", cN[1], cN[2], cN[3], cN[4], length(rA)),
  sprintf("B overlap: %s", paste(sprintf("[%d] %s n=%d: %s", OV$order, OV$bar, OV$n_set, OV$n)[!duplicated(OV$order)], collapse = " | ")),
  paste(capture.output(print(OV[, c("order", "part", "n")], row.names = FALSE)), collapse = "\n"),
  sprintf("C discrimination: see 27_discrimination_summary.tsv (%d sets)", nrow(DS)),
  sprintf("D location: Changed adjusted without secretory evidence %d of %d", LS$no_secretory[3], LS$n[3]),
  sprintf("Workbook ok: %s", wb_ok))
writeLines(vt, file.path(PROC, "27_results_verdict.txt"))
lg(sprintf("SglyLUAD_27_revision.R finished in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
close(logcon)
