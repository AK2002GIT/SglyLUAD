# SglyLUAD_08_helpers.R  (part of script 08; sourced by both sections of SglyLUAD_08_ranking_test_C.R)
# SglyLUAD. Written 2026-10-25.
# Constants and functions fixed by the pre-specification block in SglyLUAD_08_ranking_test_C.R (fixed 2026-10-25; choices 1A, 2A, 3A).
# SglyLUAD_07_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_05_helpers.R, SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there).
# Reused unchanged from SglyLUAD_07_helpers.R: prank, label_ci, choose_metric, boot_weights, wauc, wmidrank, wspear_R, compare_pair, CMP_PRIMARY, ASSOC_FDR,
# MIN_ASSOC, MARGIN, MIN_BOOT_OK, N_BOOT, P5_EARLIER, P5_SEED_MAIN, P5_SEED_ALT, fmt. Finished scripts are never modified.

ROOT8  <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H7_MD5 <- "acb97dd1102e7b6df82c9133a180ffc2"
if (unname(tools::md5sum(file.path(ROOT8, "scripts/SglyLUAD_07_helpers.R"))) != H7_MD5) stop("SglyLUAD_07_helpers.R md5 differs from the expected value. Stopping.")
source(file.path(ROOT8, "scripts/SglyLUAD_07_helpers.R"))

# ---- constants (pre-specification points 1 and 6) ----
MD5_07_SCORES  <- "94f287953b05e98a2ab5a7330f9b362e"   # data/processed/07_site_scores.tsv
MD5_07_VERDICT <- "53fbcea3b94f05fbde931dea8e071a85"   # data/processed/07_P5_verdict.txt
MD5_05_ADJ     <- "e9e4c459d240e2c530b06ae2d2e549b5"   # results/tables/05_SG_site_adj_run1.tsv (analysis plan section 12)
MD5_05_UNADJ   <- "d52a437cddda5e1ddf37292f84c761ab"   # results/tables/05_SG_site_unadj_run1.tsv (analysis plan section 12)
N_SET8   <- 1159L
B8_MAIN  <- 21200000L      # run twice (run1, run2)
B8_ALT   <- 21300000L      # run once
B8_RUNS  <- list(list(base = B8_MAIN, run = "run1"), list(base = B8_MAIN, run = "run2"), list(base = B8_ALT, run = "run1"))
b8_tag   <- function(r) sprintf("seed%d_%s", r$base, r$run)
seed_boot8 <- function(B) as.integer(B + 1L)        # the one bootstrap of the run (all comparisons share these resamples)
seed_syn8  <- function(B) as.integer(B + 90001L)    # synthetic tests of section 1
B8_EARLIER <- c(P5_EARLIER, P5_SEED_MAIN, P5_SEED_ALT, 31800000L)   # every earlier base, SqnPAN included (31800000 = P2-R6)
check_b8_seeds <- function() {
  used <- c(seed_boot8(B8_MAIN), seed_boot8(B8_ALT), seed_syn8(B8_MAIN))
  earlier <- as.vector(outer(B8_EARLIER, 0:99999, "+"))
  stopifnot(!any(used %in% earlier), !anyDuplicated(used), abs(B8_MAIN - B8_ALT) >= 100000L,
            min(abs(outer(c(B8_MAIN, B8_ALT), B8_EARLIER, "-"))) >= 100000L)
  invisible(used)
}

# ---- 05 site tables ----
SG_COLS <- c("site_id", "gene", "site", "n_tested", "simes_p", "maxabs_logFC", "maxabs_glycoform", "n_changed", "simes_fdr", "comparison")
read_sg <- function(f) {
  x <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
  if (!identical(names(x), SG_COLS)) stop(sprintf("%s: columns differ from the expected 05 site table columns.", basename(f)))
  if (!setequal(unique(x$comparison), CMP_PRIMARY)) stop(sprintf("%s: comparisons differ from the six primary comparisons.", basename(f)))
  if (anyDuplicated(paste(x$site_id, x$comparison))) stop(sprintf("%s: a site appears twice in one comparison.", basename(f)))
  if (anyNA(x$simes_p) || anyNA(x$simes_fdr)) stop(sprintf("%s: missing Simes p or FDR.", basename(f)))
  if (any(x$simes_p < 0 | x$simes_p > 1 | x$simes_fdr < 0 | x$simes_fdr > 1)) stop(sprintf("%s: Simes p or FDR outside 0 to 1.", basename(f)))
  x
}
# largest gap between BH recomputed from simes_p within each comparison and the stored simes_fdr (a number only; no value printed)
bh_gap <- function(x) max(vapply(CMP_PRIMARY, function(k) { i <- x$comparison == k; max(abs(stats::p.adjust(x$simes_p[i], "BH") - x$simes_fdr[i])) }, numeric(1)))
# in how many of the six comparisons each site appears (presence only)
count_in <- function(x, ids) { n <- integer(length(ids)); for (k in CMP_PRIMARY) n <- n + (ids %in% x$site_id[x$comparison == k]); n }

# ---- association (pre-specification point 2): smallest FDR over the comparisons where the site appears; none = 1 ----
assoc_min <- function(x, ids, col = "simes_fdr") {
  fdr <- rep(1, length(ids)); cmp <- rep("none", length(ids)); n_in <- integer(length(ids))
  for (k in CMP_PRIMARY) {
    xk <- x[x$comparison == k, , drop = FALSE]
    m <- match(ids, xk$site_id); v <- ifelse(is.na(m), 1, xk[[col]][m])
    n_in <- n_in + !is.na(m)
    lower <- v < fdr
    cmp[lower] <- k; fdr <- pmin(fdr, v)
  }
  list(fdr = fdr, cmp = cmp, n_in = n_in)
}
make_assoc <- function(p) { y <- p$fdr < ASSOC_FDR; list(fdr = p$fdr, cmp = p$cmp, y = y, z = -log10(p$fdr), n = sum(y), metric = choose_metric(sum(y))) }

# ---- one ranking on its own (choice 1A): AUROC (chance 0.5) or Spearman with -log10 FDR (chance 0), same resamples ----
alone_metric <- function(x, y, z, W, metric) {
  na_out <- list(est = NA_real_, lo = NA_real_, hi = NA_real_, n_drop = NA_integer_)
  if (metric == "AUROC") { if (sum(y) < 1L || sum(!y) < 1L) return(na_out); a <- wauc(x, y, W) }
  else a <- wspear_R(wmidrank(x, W), wmidrank(z, W), W)
  ab <- a[-1]; ok <- !is.na(ab)
  ci <- if (sum(ok) >= MIN_BOOT_OK) stats::quantile(ab[ok], c(0.025, 0.975), names = FALSE) else c(NA_real_, NA_real_)
  list(est = a[1], lo = ci[1], hi = ci[2], n_drop = sum(!ok))
}

# ---- final label of the primary comparison (pre-specification point 3, = point 9 of the script 07 pre-specification) ----
final_label8 <- function(raw, verdict_pass) {
  if (verdict_pass) return(raw)
  if (raw %in% c("Equivalent", "Inconclusive")) return("Inconclusive, test not sensitive")
  if (raw %in% c("Structure_better", "Abundance_better")) return(paste0(raw, " (low-sensitivity)"))
  raw
}

# ---- all comparisons of one run (points 4 and 5); W = the run's bootstrap weights, shared by every row ----
pair_row <- function(family, assoc, r1, r2, a, x1, x2, W, keep = NULL, min_pos = 0L, metric = a$metric) {
  cp <- compare_pair(x1, x2, a$y, a$z, W, metric, keep = keep, min_pos = min_pos)
  data.frame(family = family, assoc = assoc, ranking1 = r1, ranking2 = r2, metric = metric, n_sites = if (is.null(keep)) length(x1) else sum(keep),
             n_assoc = cp$n_assoc, est1 = cp$e1, est2 = cp$e2, diff = cp$diff, lo = cp$lo, hi = cp$hi, n_boot_drop = cp$n_drop, label = cp$label,
             stringsAsFactors = FALSE)
}
alone_row <- function(assoc, r1, a, x, W) {
  am <- alone_metric(x, a$y, a$z, W, a$metric); ref <- if (a$metric == "AUROC") 0.5 else 0
  data.frame(family = "alone", assoc = assoc, ranking1 = r1, ranking2 = "chance", metric = a$metric, n_sites = length(x), n_assoc = a$n,
             est1 = am$est, est2 = ref, diff = am$est - ref, lo = am$lo - ref, hi = am$hi - ref, n_boot_drop = am$n_drop, label = "not_labelled",
             stringsAsFactors = FALSE)
}
run_all8 <- function(st, AS, W) {
  has_u <- !is.na(st$A_unadj); ku <- if (all(has_u)) NULL else has_u
  P <- AS$primary; S <- AS$strict_pooledBH; Rw <- AS$raw
  rows <- list(
    pair_row("primary",  "primary", "S4", "A_adj",   P, st$S4, st$A_adj,   W),
    pair_row("reported", "primary", "S3", "A_adj",   P, st$S3, st$A_adj,   W),
    pair_row("reported", "primary", "S4", "A_unadj", P, st$S4, st$A_unadj, W, keep = ku))
  for (b in 1:4) { r <- pair_row(paste0("bin", b), "primary", "S4", "A_adj", P, st$S4, st$A_adj, W, keep = st$bin == b, min_pos = 2L); rows[[length(rows) + 1L]] <- r }
  for (nm in c("S4", "S3", "A_adj", "A_unadj")) rows[[length(rows) + 1L]] <- alone_row("primary", nm, P, st[[nm]], W)
  rows[[length(rows) + 1L]] <- pair_row("reported", "strict_pooledBH", "S4", "A_adj",   S,  st$S4, st$A_adj,   W)
  rows[[length(rows) + 1L]] <- pair_row("reported", "raw",             "S4", "A_unadj", Rw, st$S4, st$A_unadj, W, keep = ku)
  rows[[length(rows) + 1L]] <- pair_row("reported", "raw",             "S4", "A_adj",   Rw, st$S4, st$A_adj,   W)
  out <- do.call(rbind, rows)
  out$row <- seq_len(nrow(out))
  out
}
content_md5 <- function(R) { tf <- tempfile(); write.table(R[, setdiff(names(R), "run")], tf, sep = "\t", quote = FALSE, row.names = FALSE); m <- unname(tools::md5sum(tf)); unlink(tf); m }
# ---- END OF SglyLUAD_08_helpers.R ----
