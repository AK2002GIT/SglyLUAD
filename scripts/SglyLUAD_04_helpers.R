# SglyLUAD_04_helpers.R  (part of script 04; sourced at the start of every section of SglyLUAD_04_tumour_vs_normal.R)
# SglyLUAD. Written 2026-10-22.
# Constants and functions fixed by the pre-specification block in SglyLUAD_04_tumour_vs_normal.R (fixed 2026-10-22).
# SglyLUAD_03_helpers.R is used as it is (md5 checked here). Finished scripts are never modified.

ROOT4 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H3_MD5 <- "563301968bc48dd0c2101e3c8a92a540"
if (unname(tools::md5sum(file.path(ROOT4, "scripts/SglyLUAD_03_helpers.R"))) != H3_MD5) stop("SglyLUAD_03_helpers.R md5 differs from the analysis plan (947c148b...). Stopping.")
source(file.path(ROOT4, "scripts/SglyLUAD_03_helpers.R"))     # ROOT, PROC, FDR_CUT, LFC_CUT, N_REP, fmt, load_inputs, test_T, call_label ...

DELTA        <- 0.32                    # Equivalent margin, log2 scale (1.25-fold), D3
SE_CAP       <- 0.08                    # capable set: moderated se of the real paired mean difference <= SE_CAP
N_E_GROUP    <- 100L                    # glycoforms per planted group in control E
E_SHIFTS     <- c(0.16, 0.32, 0.58, 1.0)   # planted log2 shifts (half up, half down); the shift-0 group has nothing added
MIN_CAPABLE  <- 50L                     # E2 is judged only if the capable set has at least this many glycoforms
E1_MAX       <- 0.05                     # E1: share Equivalent among glycoforms planted at 0.58 and 1.0, every repeat
E2_MIN       <- 0.80                     # E2: median share Equivalent in the shift-0 group
E_SEED_MAIN  <- 20400000L               # run twice (run1, run2)
E_SEED_ALT   <- 20500000L               # run once
EARLIER_BASES <- c(20261021L, 20261022L, 20300000L)
E_GROUP_NAMES <- c("s0.00", sprintf("s%.2f", E_SHIFTS))

# ---- test TOST: paired, complete pairs (D = pair differences, tumour minus normal). Two one-sided tests against +-DELTA. ----
# [assumed] limma object names s2.post, df.total, stdev.unscaled, t, p.value: guarded below by rebuilding limma's own t and p.
test_TOST <- function(D) {
  fit <- limma::lmFit(D)
  eb  <- limma::eBayes(fit)
  stopifnot(all(c("s2.post", "df.total", "t", "p.value") %in% names(eb)), !is.null(fit$stdev.unscaled))
  b   <- unname(fit$coefficients[, 1])
  se  <- unname(sqrt(eb$s2.post) * fit$stdev.unscaled[, 1])
  df  <- rep_len(unname(eb$df.total), nrow(D))
  tt  <- unname(eb$t[, 1]); pp <- unname(eb$p.value[, 1])
  stopifnot(all(is.finite(b)), all(is.finite(se)), all(se > 0), all(is.finite(df)), all(is.finite(tt)), all(is.finite(pp)))
  t_re <- b / se; p_re <- 2 * stats::pt(-abs(t_re), df)
  if (max(abs(t_re - tt) / pmax(1, abs(tt))) > 1e-8 || max(abs(p_re - pp)) > 1e-8)
    stop("TOST guard failed: b / se / df do not reproduce limma's own t and p.value.")
  p_lo   <- stats::pt((b + DELTA) / se, df, lower.tail = FALSE)     # H0: true difference <= -DELTA
  p_hi   <- stats::pt((b - DELTA) / se, df, lower.tail = TRUE)      # H0: true difference >= +DELTA
  p_tost <- pmax(p_lo, p_hi)
  data.frame(logFC = b, se = se, df = df, p = pp, fdr = p.adjust(pp, "BH"), p_tost = p_tost, fdr_tost = p.adjust(p_tost, "BH"))
}

# ---- labels (pre-specification point 3): Changed first, then Equivalent, else Inconclusive; stops if a glycoform is both ----
lab3 <- function(r) {
  ch <- r$fdr < FDR_CUT & abs(r$logFC) >= LFC_CUT
  eq <- r$fdr_tost < FDR_CUT
  if (any(ch & eq)) stop("A glycoform is both Changed and Equivalent. Stopping.")
  ifelse(ch, ifelse(r$logFC > 0, "Changed_up", "Changed_down"), ifelse(eq, "Equivalent", "Inconclusive"))
}

# ---- control E, one repeat: random label swap inside pairs, then planted shifts in disjoint random groups ----
# cap = row positions (in D) of the capable set. Group shift-0 is drawn from cap (nothing added); the other four from the rest.
one_E <- function(D, cap, seed) {
  set.seed(seed)
  s <- sample(c(-1, 1), ncol(D), replace = TRUE)
  D <- sweep(D, 2, s, "*")
  zero <- if (length(cap) > N_E_GROUP) cap[sample.int(length(cap), N_E_GROUP)] else cap
  pool <- setdiff(seq_len(nrow(D)), zero)
  pick <- pool[sample.int(length(pool), length(E_SHIFTS) * N_E_GROUP)]
  grp  <- split(pick, rep(seq_along(E_SHIFTS), each = N_E_GROUP))
  for (k in seq_along(E_SHIFTS)) {
    idx <- grp[[k]]
    dir <- sample(rep(c(1, -1), N_E_GROUP / 2))
    D[idx, ] <- D[idx, , drop = FALSE] + dir * E_SHIFTS[k]          # dir recycles down the columns: row i gets dir[i]
  }
  lab  <- lab3(test_TOST(D))
  grps <- c(list(zero), unname(grp))
  out  <- c(n_tested = nrow(D), n_zero = length(zero))
  for (k in seq_along(grps)) {
    l <- lab[grps[[k]]]
    out[paste0("eq_",  E_GROUP_NAMES[k])] <- mean(l == "Equivalent")
    out[paste0("chg_", E_GROUP_NAMES[k])] <- mean(l %in% c("Changed_up", "Changed_down"))
    out[paste0("inc_", E_GROUP_NAMES[k])] <- mean(l == "Inconclusive")
  }
  un <- setdiff(seq_len(nrow(D)), unlist(grps))
  out["eq_unplanted"]  <- mean(lab[un] == "Equivalent")
  out["chg_unplanted"] <- mean(lab[un] %in% c("Changed_up", "Changed_down"))
  out
}

# ---- judging rules (pre-specification point 6). tab = repeats x columns from one_E. ----
judge_E <- function(tab, n_cap) {
  e1 <- (tab[, "eq_s0.58"] + tab[, "eq_s1.00"]) / 2
  list(E1 = all(e1 <= E1_MAX), e1_max = max(e1),
       E2 = if (n_cap < MIN_CAPABLE) NA else median(tab[, "eq_s0.00"]) >= E2_MIN, e2_median = median(tab[, "eq_s0.00"]))
}
verdict_text <- function(j) {
  if (!j$E1) "E1 FAILED: Equivalent labels not reported"
  else if (is.na(j$E2)) "E1 passed; E2 untested (capable set too small): Equivalent labelled untested"
  else if (!j$E2) "E1 passed; E2 FAILED: Inconclusive labelled 'test not sensitive'"
  else "PASSED (E1 and E2)"
}

# ---- final label from the raw label and the verdict of the adjusted matrix (pre-specification point 9) ----
final_label <- function(raw, E1, E2) {
  out <- raw
  if (isFALSE(E1)) { out[raw == "Equivalent"] <- "Equivalent_not_reported"
  } else {
    if (is.na(E2))    out[raw == "Equivalent"]   <- "Equivalent_untested"
    if (isFALSE(E2))  out[raw == "Inconclusive"] <- "Inconclusive_test_not_sensitive"
  }
  out
}

# ---- site table (for C): Simes combination of the glycoform p-values, largest |log2FC| per site, BH over sites ----
site_table <- function(res, lab, rows, info) {
  sid <- info$site_id[rows]
  sp  <- split(seq_along(rows), sid)
  out <- do.call(rbind, lapply(names(sp), function(k) {
    i <- sp[[k]]; p <- sort(res$p[i]); j <- i[which.max(abs(res$logFC[i]))]
    data.frame(site_id = k, gene = info$gene[rows[i[1]]], site = info$site[rows[i[1]]], n_tested = length(i),
               simes_p = min(1, min(length(p) * p / seq_along(p))), maxabs_logFC = res$logFC[j],
               maxabs_glycoform = info$id[rows[j]], n_changed = sum(lab[i] %in% c("Changed_up", "Changed_down")),
               stringsAsFactors = FALSE)
  }))
  out$simes_fdr <- p.adjust(out$simes_p, "BH")
  out
}
# ---- END OF SglyLUAD_04_helpers.R ----
