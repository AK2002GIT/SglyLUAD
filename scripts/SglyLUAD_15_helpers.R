# SglyLUAD_15_helpers.R  (part of script 15; sourced at the start of every section of SglyLUAD_15_traits_enzymes.R)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_15_traits_enzymes.R (fixed 2026-10-27, decisions 1A, 2A, 3A, 4A).
# SglyLUAD_14_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_13_helpers.R, SglyLUAD_05_helpers.R, SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there).
# Finished scripts are never modified. Added after the primary analysis: nothing here changes a B or C label.

ROOT15 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H14_MD5_15 <- "ba551a354480a6717f00f92b636c7a39"
if (unname(tools::md5sum(file.path(ROOT15, "scripts/SglyLUAD_14_helpers.R"))) != H14_MD5_15) stop("SglyLUAD_14_helpers.R md5 differs from the expected value. Stopping.")
source(file.path(ROOT15, "scripts/SglyLUAD_14_helpers.R"))   # gives parse_comp, step_mat, sbal, hl_est, type_test, type_label, SHIFT_LAB, setup14, read_rna14, rank_all, pos_of, MIN_SITES_SCORE,
                                                    # HOLM_CUT, ENZ_MIN_N, TB14, DELTA, MIN_N, N_REP, EARLIER14, SETS14, CHG and, through 13/05/04/03: load_groups, cov_table,
                                                    # CMP_MAIN, CMP_SENS, EXP_MAIN, EXP_CC, PROC, fmt, md5_check_02

# ---- traits (pre-specification point 2, decision 1A) ----
TR15  <- c("F", "S", "BR", "HM", "F01")
TR_LAB <- c(F = "fucosylation (F>=1 vs F0)", S = "sialylation (S>=1 vs S0)", BR = "branching (HexNAc>=5 vs 4)",
            HM = "high-mannose-like (N2, H5-12, F0, S0 vs the rest)", F01 = "first fucose F0 to F1 (script 14 steps)")
HM_MIN_MEDIAN_SITES <- 20L          # a trait is testable if the median number of sites per sample is at least this ...
HM_MIN_SAMPLES      <- 100L         # ... and at least this many samples have a score (>= MIN_SITES_SCORE sites)
SCALE15 <- 1000                     # ESTIMATE units per 1 in the composition models (as script 11)
COMP_FILE15 <- file.path(TB14, "11_X_scores_per_sample_run1.tsv")

# ---- controls (pre-specification point 5) ----
N_REP15   <- 200L                   # repeats of the score-level control per test
N_REP_G15 <- 20L                    # repeats of the glycoform-level control
DGRID15   <- c(0.10, 0.16, 0.32, 0.58)   # planted trait shifts (log2)
GLY_DELTAS <- c(0.16, 0.32)
POWER_MIN <- 0.80                   # power rule at the Equivalence margin (0.32 log2): test can answer
NULL_RATE_MAX <- 0.05               # share of null cells with a shift label
E1_MAX15  <- 0.05                   # Equivalent among traits planted at 0.58
E2_MIN15  <- 0.80                   # Equivalent at nothing planted
ENZ_NULL_MAX <- 0.07                # shuffled-enzyme false-positive rate (one-sided p < 0.05)
N_PERM15  <- 1000L
UPLAB <- c("Shift_up", "Small_shift_up")

# ---- enzymes (pre-specification point 3, decision 2A) ----
ENZ_PANEL15 <- c("FUT8", "ST6GAL1", "ST3GAL1", "ST3GAL2", "ST3GAL4", "ST3GAL5", "ST3GAL6", "MGAT1", "MGAT2", "MGAT3", "MGAT4A", "MGAT4B", "MGAT5",
                 "B4GALT1", "B4GALT2", "B4GALT3", "B4GALT4", "B4GALT5", "MAN1A1", "MAN1A2", "MAN2A1")
PAIRS15 <- data.frame(trait = c("F", "F01", "S", "S", "BR", "HM"), gene = c("FUT8", "FUT8", "ST6GAL1", "ST3GAL4", "MGAT5", "MGAT1"),
                      dir = c(1, 1, 1, 1, 1, -1), stringsAsFactors = FALSE)
PAIRS15$id <- paste(PAIRS15$trait, PAIRS15$gene, sep = "~")
ENZ_CTRL_GENES <- c("ST6GAL1", "ST3GAL4"); ENZ_CTRL_P <- 0.025
ENZ_LEVELS15 <- c("FUT8", "ST6GAL1", "ST3GAL4", "MGAT5", "MGAT1")

# ---- seeds ----
SETS15 <- list(A = list(name = "A", S = 23700000L, G = 23800000L, E = 23900000L),   # set A run twice (run1, run2)
               B = list(name = "B", S = 24000000L, G = 24100000L, E = 24200000L))   # set B run once
EARLIER15 <- c(EARLIER14, SETS14$A$S, SETS14$A$T, SETS14$B$S, SETS14$B$T)
sc_seed <- function(base, k, r) as.integer(base + 1000L * k + r)     # k = test number 1..22, r = repeat 1..200
gl_seed <- function(base, r) as.integer(base + r)
en_seed <- function(base, i, g) as.integer(base + 10L * i + g)       # i = pair 1..6, g = group 1..2
NSPEC15 <- 22L
check_seeds15 <- function() {
  one <- function(s) c(as.vector(outer(seq_len(NSPEC15), seq_len(N_REP15), function(k, r) sc_seed(s$S, k, r))), gl_seed(s$G, seq_len(N_REP_G15)),
                       as.vector(outer(1:6, 1:2, function(i, g) en_seed(s$E, i, g))))
  a <- one(SETS15$A); b <- one(SETS15$B)
  earlier <- as.vector(outer(EARLIER15, 0:99999, "+"))
  bases <- unlist(lapply(SETS15, function(s) c(s$S, s$G, s$E)))
  dd <- abs(outer(bases, bases, "-")); diag(dd) <- Inf
  stopifnot(!anyDuplicated(a), !anyDuplicated(b), !any(a %in% b), !any(c(a, b) %in% earlier), !(1L %in% c(a, b)),
            min(dd) >= 100000L, min(bases) - max(EARLIER15) >= 100000L)
  length(a) + length(b)
}

# ---- trait masks from compositions: has = the trait, el = eligible glycoforms (the contrast is mean(has) minus mean(el and not has)) ----
trait_masks <- function(cm) {
  hm <- cm$N == 2L & cm$H >= 5L & cm$H <= 12L & cm$F == 0L & cm$S == 0L
  all <- rep(TRUE, nrow(cm))
  list(F  = list(has = cm$F >= 1L, el = all),
       S  = list(has = cm$S >= 1L, el = all),
       BR = list(has = cm$N >= 5L, el = cm$N >= 5L | cm$N == 4L),
       HM = list(has = hm, el = all))
}
# per site and column: mean of the measured "has" rows minus mean of the measured "not" rows; NA if either side has no measured row
trait_contrast <- function(X, site, has, el) {
  has <- has & el; not <- el & !has
  ok <- !is.na(X); Z <- X; Z[!ok] <- 0
  sid <- match(site, unique(site))
  sh <- rowsum(Z * has, sid, reorder = TRUE); nh <- rowsum((ok & has) + 0, sid, reorder = TRUE)
  sn <- rowsum(Z * not, sid, reorder = TRUE); nn <- rowsum((ok & not) + 0, sid, reorder = TRUE)
  C <- sh / nh - sn / nn
  C[nh == 0 | nn == 0] <- NA_real_
  C
}
slow_contrast <- function(X, site, has, el) {                    # synthetic check only
  has <- has & el; not <- el & !has; us <- unique(site)
  C <- matrix(NA_real_, length(us), ncol(X))
  for (a in seq_along(us)) for (j in seq_len(ncol(X))) {
    i <- which(site == us[a]); x <- X[i, j]; h <- has[i]; n <- not[i]
    if (any(!is.na(x[h])) && any(!is.na(x[n]))) C[a, j] <- mean(x[h], na.rm = TRUE) - mean(x[n], na.rm = TRUE)
  }
  C
}
contrast_score <- function(C) {
  nsite <- colSums(!is.na(C)); v <- colSums(C, na.rm = TRUE) / nsite
  v[is.nan(v) | nsite < MIN_SITES_SCORE] <- NA_real_
  list(v = unname(v), nsite = unname(as.integer(nsite)))
}
# all trait scores (and the number of sites behind each) for the given columns of a full glycoform matrix U
trait_scores <- function(U, S15, cols = seq_len(ncol(U))) {
  Xr <- U[S15$rU, cols, drop = FALSE]; out <- list()
  for (tn in c("F", "S", "BR", "HM")) {
    m <- S15$mask_r[[tn]]; r <- contrast_score(trait_contrast(Xr, S15$site_r, m$has, m$el))
    out[[paste0("score_", tn)]] <- r$v; out[[paste0("nsite_", tn)]] <- r$nsite
  }
  X1 <- step_mat(U[, cols, drop = FALSE], S15$f01ST, "prec", "prod"); r <- sbal(X1, S15$f01ST$site_id)
  out$score_F01 <- r$v; out$nsite_F01 <- r$nsite
  as.data.frame(out)
}

# ---- tests; every test returns c(n, n1, n2, hl, lo, hi, mean, p, p_tost) ----
ROW_NAMES <- c("n", "n1", "n2", "hl", "lo", "hi", "mean", "p", "p_tost")
na_row <- function(n = 0, n1 = NA_real_, n2 = NA_real_) setNames(c(n, n1, n2, rep(NA_real_, 6)), ROW_NAMES)
paired_row <- function(d, ci = FALSE) {
  r <- type_test(d, ci); n <- r[["n"]]
  setNames(c(n, n, NA_real_, r[["hl"]], r[["lo"]], r[["hi"]], r[["mean"]], r[["p"]], r[["p_tost"]]), ROW_NAMES)
}
grp_row <- function(x1, x2, ci = FALSE) {
  x1 <- x1[!is.na(x1)]; x2 <- x2[!is.na(x2)]; n1 <- length(x1); n2 <- length(x2)
  if (n1 < MIN_N || n2 < MIN_N) return(na_row(n1 + n2, n1, n2))
  w   <- suppressWarnings(stats::wilcox.test(x1, x2, exact = FALSE, conf.int = ci))
  plo <- suppressWarnings(stats::wilcox.test(x1, x2, mu = -DELTA, alternative = "greater", exact = FALSE))$p.value
  phi <- suppressWarnings(stats::wilcox.test(x1, x2, mu =  DELTA, alternative = "less",    exact = FALSE))$p.value
  setNames(c(n1 + n2, n1, n2, stats::median(outer(x1, x2, "-")), if (ci) w$conf.int[1] else NA_real_, if (ci) w$conf.int[2] else NA_real_,
             mean(x1) - mean(x2), w$p.value, max(plo, phi)), ROW_NAMES)
}
lm_row <- function(y, des, coef, n1 = NA_real_, n2 = NA_real_) {
  ok <- !is.na(y) & stats::complete.cases(des); X <- des[ok, , drop = FALSE]; yy <- y[ok]; n <- length(yy); k <- ncol(X)
  if (n - k < 3L || qr(X)$rank < k) return(na_row(n, n1, n2))
  fit <- stats::lm.fit(X, yy); df <- n - k; s2 <- sum(fit$residuals^2) / df
  se <- sqrt(s2 * chol2inv(chol(crossprod(X)))[coef, coef]); b <- unname(fit$coefficients[coef])
  if (!is.finite(se) || se <= 0) return(na_row(n, n1, n2))
  q <- stats::qt(0.975, df)
  setNames(c(n, n1, n2, b, b - q * se, b + q * se, b, 2 * stats::pt(-abs(b / se), df),
             max(stats::pt((b + DELTA) / se, df, lower.tail = FALSE), stats::pt((b - DELTA) / se, df))), ROW_NAMES)
}
# one table (a row per trait) -> Holm over the traits and the label of script 14
label_tab <- function(rows, traits) {
  tab <- data.frame(trait = traits, do.call(rbind, rows), row.names = NULL, check.names = FALSE)
  type_label(tab)
}

# ---- final label from the raw label and the control verdict of that test x trait (pre-specification point 5) ----
final15 <- function(lab, d) {
  out <- lab; sh <- lab %in% SHIFT_LAB; small <- lab %in% c("Small_shift_up", "Small_shift_down")
  eq_ok <- isTRUE(d$E1) && !is.na(d$E2)
  if (!eq_ok) out[small] <- sub("Small_shift", "Shift", lab[small])
  if (isFALSE(d$null_pass)) out[sh] <- paste0(out[sh], "_null_failed")
  if (!isTRUE(d$E1)) out[lab == "Equivalent"] <- "Equivalent_not_reported" else if (is.na(d$E2)) out[lab == "Equivalent"] <- "Equivalent_untested"
  if (isFALSE(d$power_pass) || isFALSE(d$E2)) out[lab == "Inconclusive"] <- "Inconclusive_test_not_sensitive"
  out
}

# ---- set-up: script 14 inputs, trait masks, composition scores, groups ----
setup15_from <- function(S) {
  info <- S$info; rU <- S$rU; ST <- S$ST
  cm_all <- parse_comp(info$glycan); mk_all <- trait_masks(cm_all)
  i <- which(ST$type == "F" & ST$from_F == 0L)
  list(S = S, st = S$inp$st, U = S$inp$U, A = S$inp$A, tc = S$inp$tc, nc = S$inp$nc, tum = S$inp$tum, rU = rU, site_r = info$site_id[rU],
       mask_all = mk_all, mask_r = lapply(mk_all, function(m) list(has = m$has[rU], el = m$el[rU])), f01ST = ST[i, , drop = FALSE], cm_all = cm_all)
}
setup15 <- function() setup15_from(setup14())
load_comp15 <- function(st, file = COMP_FILE15) {
  x <- read.delim(file, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(all(c("key", "stromal", "immune") %in% names(x)), identical(x$key, st$key), !anyNA(x$stromal), !anyNA(x$immune))
  list(stromal = as.numeric(x$stromal), immune = as.numeric(x$immune), md5 = unname(tools::md5sum(file)))
}
# groups: positions in the 211 samples; main model (tumours) and complete-case sensitivity model, with the covariate matrix
groups15 <- function(st, g, cov) {
  covm <- as.matrix(cov[, c("sex_male", "smoker", "purity")])
  out <- lapply(seq_along(CMP_MAIN), function(j) {
    k <- CMP_MAIN[j]; kc <- CMP_SENS[j]
    a1 <- which(g[[k]] %in% 1L); a2 <- which(g[[k]] %in% 2L); c1 <- which(g[[kc]] %in% 1L); c2 <- which(g[[kc]] %in% 2L)
    stopifnot(length(intersect(a1, a2)) == 0L, length(intersect(c1, c2)) == 0L, all(st$type[c(a1, a2, c1, c2)] == "T"), !anyNA(covm[c(c1, c2), ]))
    list(name = k, g1 = a1, g2 = a2, cg1 = c1, cg2 = c2)
  })
  names(out) <- CMP_MAIN
  list(cmp = out, covm = covm)
}
# traits that pass the testability rule (counts only)
traits_ok15 <- function(SC) {
  ok <- vapply(TR15, function(t) {
    ns <- SC[[paste0("nsite_", t)]]; sum(ns >= MIN_SITES_SCORE) >= HM_MIN_SAMPLES && stats::median(ns) >= HM_MIN_MEDIAN_SITES
  }, TRUE)
  TR15[ok]
}
# the 22 tests of the controls and of the real result: key = name + model
make_specs15 <- function(SC, traits, G, S15, comp) {
  tc <- S15$tc; nc <- S15$nc
  D <- vapply(traits, function(t) SC[[paste0("score_", t)]][tc] - SC[[paste0("score_", t)]][nc], numeric(length(tc)))
  dS <- (comp$stromal[tc] - comp$stromal[nc]) / SCALE15; dI <- (comp$immune[tc] - comp$immune[nc]) / SCALE15
  sp <- list(list(name = "TvN", model = "main", kind = "paired", D = D),
             list(name = "TvN", model = "comp", kind = "paired_comp", D = D, dS = dS, dI = dI))
  for (k in CMP_MAIN) {
    gg <- G$cmp[[k]]
    sp[[length(sp) + 1L]] <- list(name = k, model = "main", kind = "wil", n1 = length(gg$g1), n2 = length(gg$g2), pool = S15$tum)
  }
  for (k in CMP_MAIN) {
    gg <- G$cmp[[k]]
    sp[[length(sp) + 1L]] <- list(name = k, model = "sens", kind = "lm", n1 = length(gg$cg1), n2 = length(gg$cg2), pool = c(gg$cg1, gg$cg2), covm = G$covm)
  }
  stopifnot(length(sp) == NSPEC15)
  sp
}

# ---- score-level control (pre-specification point 5a): label shuffle, then a shift planted in one trait at a time ----
rep15 <- function(sp, SCm, traits, seed) {
  set.seed(seed)
  if (sp$kind %in% c("paired", "paired_comp")) {
    s <- sample(c(-1, 1), nrow(sp$D), replace = TRUE); Dm <- sp$D * s
    des <- if (sp$kind == "paired_comp") cbind(1, sp$dS * s, sp$dI * s) else NULL
    f <- if (sp$kind == "paired") function(t, d) paired_row(Dm[, t] + d, FALSE) else function(t, d) lm_row(Dm[, t] + d, des, 1L)
  } else {
    sel <- if (length(sp$pool) == sp$n1 + sp$n2) sample(sp$pool) else sample(sp$pool, sp$n1 + sp$n2)
    g1 <- sel[seq_len(sp$n1)]; g2 <- sel[sp$n1 + seq_len(sp$n2)]
    if (sp$kind == "wil") f <- function(t, d) grp_row(SCm[g1, t] + d, SCm[g2, t], FALSE)
    else { des <- cbind(1, c(rep(1, sp$n1), rep(0, sp$n2)), sp$covm[c(g1, g2), , drop = FALSE])
           f <- function(t, d) lm_row(c(SCm[g1, t] + d, SCm[g2, t]), des, 2L, sp$n1, sp$n2) }
  }
  B <- t(vapply(traits, function(t) f(t, 0), numeric(9)))
  tab0 <- data.frame(trait = traits, B, row.names = NULL, check.names = FALSE)
  out <- list(data.frame(trait = traits, delta = 0, label = type_label(tab0)$label, stringsAsFactors = FALSE))
  for (ti in seq_along(traits)) for (d in DGRID15) {
    tb <- tab0; tb[ti, 2:10] <- f(traits[ti], d)
    out[[length(out) + 1L]] <- data.frame(trait = traits[ti], delta = d, label = type_label(tb)$label[ti], stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
judge15 <- function(R, sp, traits) {
  v <- do.call(rbind, lapply(traits, function(t) {
    Rt <- R[R$trait == t, ]; l0 <- Rt$label[Rt$delta == 0]
    pw <- vapply(DGRID15, function(d) mean(Rt$label[Rt$delta == d] %in% UPLAB), 0)
    data.frame(spec = sp$name, model = sp$model, trait = t, pw_0.10 = pw[1], pw_0.16 = pw[2], pw_0.32 = pw[3], pw_0.58 = pw[4],
               min_detect = if (any(pw >= POWER_MIN)) DGRID15[which(pw >= POWER_MIN)[1]] else NA_real_,
               eq0 = mean(l0 == "Equivalent"), eq0.58 = mean(Rt$label[Rt$delta == 0.58] == "Equivalent"), null_trait = mean(l0 %in% SHIFT_LAB),
               stringsAsFactors = FALSE)
  }))
  nl <- mean(R$label[R$delta == 0] %in% SHIFT_LAB)
  v$null_spec <- nl; v$null_pass <- nl <= NULL_RATE_MAX; v$power_pass <- v$pw_0.32 >= POWER_MIN
  v$E1 <- v$eq0.58 <= E1_MAX15; v$E2 <- v$eq0 >= E2_MIN15
  v
}
run_score15 <- function(specs, SCm, traits, set, run, tag_dir = TB14) {
  t0 <- Sys.time(); V <- list(); RR <- list()
  for (k in seq_along(specs)) {
    sp <- specs[[k]]
    R <- do.call(rbind, lapply(seq_len(N_REP15), function(r) {
      x <- rep15(sp, SCm, traits, sc_seed(set$S, k, r)); data.frame(spec = paste(sp$name, sp$model, sep = "|"), rep_no = r, x, stringsAsFactors = FALSE)
    }))
    RR[[k]] <- R; V[[k]] <- judge15(R, sp, traits)
  }
  V <- do.call(rbind, V); RR <- do.call(rbind, RR)
  tag <- sprintf("set%s_%s", set$name, run)
  f <- file.path(tag_dir, sprintf(c("15_S_verdict_%s.tsv", "15_S_repeats_%s.tsv"), tag))
  write.table(V, f[1], sep = "\t", quote = FALSE, row.names = FALSE); write.table(RR, f[2], sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  [%s] score-level control done (%.1f min)\n", tag, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  list(v = V, files = f)
}

# ---- glycoform-level control (pre-specification point 5b): shift added to the glycoforms that carry the trait, traits recomputed ----
run_gly15 <- function(S15, traits, set, run, tag_dir = TB14) {
  t0 <- Sys.time(); tum <- S15$tum; Ut <- S15$U[, tum, drop = FALSE]; n <- length(tum); n1 <- floor(n / 2)
  base <- trait_scores(Ut, S15); plant <- intersect(c("F", "S", "BR", "HM"), traits); rows <- list(); dev <- 0
  tabf <- function(sc, i1, i2) label_tab(lapply(traits, function(t) grp_row(sc[[paste0("score_", t)]][i1], sc[[paste0("score_", t)]][i2], FALSE)), traits)
  for (r in seq_len(N_REP_G15)) {
    set.seed(gl_seed(set$G, r)); sel <- sample(n); i1 <- sel[seq_len(n1)]; i2 <- sel[(n1 + 1L):n]
    t0b <- tabf(base, i1, i2)
    rows[[length(rows) + 1L]] <- data.frame(rep_no = r, planted = "none", delta = 0, trait = traits, label = t0b$label, stringsAsFactors = FALSE)
    for (tn in plant) for (d in GLY_DELTAS) {
      Up <- Ut; Up[, i1] <- Up[, i1, drop = FALSE] + d * as.numeric(S15$mask_all[[tn]]$has)
      sc2 <- trait_scores(Up, S15)
      a <- sc2[[paste0("score_", tn)]][i1] - base[[paste0("score_", tn)]][i1] - d
      stopifnot(identical(sc2[[paste0("nsite_", tn)]], base[[paste0("nsite_", tn)]]))
      dev <- max(dev, abs(a), na.rm = TRUE)
      tb <- tabf(sc2, i1, i2)
      rows[[length(rows) + 1L]] <- data.frame(rep_no = r, planted = tn, delta = d, trait = traits, label = tb$label, stringsAsFactors = FALSE)
    }
  }
  R <- do.call(rbind, rows)
  V <- do.call(rbind, lapply(plant, function(tn) do.call(rbind, lapply(GLY_DELTAS, function(d) {
    x <- R[R$planted == tn & R$delta == d & R$trait == tn, ]
    data.frame(planted = tn, delta = d, recovery = mean(x$label %in% UPLAB), stringsAsFactors = FALSE)
  }))))
  null_rate <- mean(R$label[R$planted == "none"] %in% SHIFT_LAB)
  V$exact_max_dev <- dev; V$null_rate <- null_rate
  V$pass <- all(V$recovery[V$delta == 0.32] >= POWER_MIN) && dev < 1e-9 && null_rate <= NULL_RATE_MAX
  tag <- sprintf("set%s_%s", set$name, run)
  f <- file.path(tag_dir, sprintf(c("15_G_verdict_%s.tsv", "15_G_repeats_%s.tsv"), tag))
  write.table(V, f[1], sep = "\t", quote = FALSE, row.names = FALSE); write.table(R, f[2], sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  [%s] glycoform-level control done (%.1f min)\n", tag, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  list(v = V, files = f, crosstalk = R)
}

# ---- enzyme correlation tools ----
cor_dir <- function(x, y, dir, two_sided = FALSE) {
  ok <- !is.na(x) & !is.na(y); n <- sum(ok)
  if (n < ENZ_MIN_N || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) return(c(n = n, rho = NA_real_, p = NA_real_))
  ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE,
                                         alternative = if (two_sided) "two.sided" else if (dir > 0) "greater" else "less"))
  c(n = n, rho = unname(ct$estimate), p = ct$p.value)
}
# partial Spearman: ranks of x and y after removing the ranks of the columns of Z (and an intercept); p one-sided in the direction dir
pcor_dir <- function(x, y, Z, dir) {
  Z <- as.matrix(Z); ok <- !is.na(x) & !is.na(y) & stats::complete.cases(Z); n <- sum(ok); k <- ncol(Z)
  if (n < ENZ_MIN_N + k) return(c(n = n, rho = NA_real_, p = NA_real_))
  Q <- qr(cbind(1, apply(Z[ok, , drop = FALSE], 2, rank)))
  rx <- qr.resid(Q, rank(x[ok])); ry <- qr.resid(Q, rank(y[ok]))
  if (stats::sd(rx) == 0 || stats::sd(ry) == 0) return(c(n = n, rho = NA_real_, p = NA_real_))
  rho <- stats::cor(rx, ry); df <- n - 2 - k
  c(n = n, rho = rho, p = stats::pt(dir * rho * sqrt(df / (1 - rho^2)), df, lower.tail = FALSE))
}
enzyme_data15 <- function(S15, panel = ENZ_PANEL15) {
  st <- S15$st
  pmc <- readRDS(file.path(PROC, "02_protein_centred.rds"))
  stopifnot(is.matrix(pmc), !is.null(rownames(pmc)), identical(colnames(pmc), st$key))
  gp <- intersect(panel, rownames(pmc))
  if (any(duplicated(rownames(pmc)[rownames(pmc) %in% gp]))) stop("An enzyme gene has more than one protein row. Stopping.")
  rn <- read_rna14(panel, st$key)
  gr <- panel[rowSums(!is.na(rn$M)) > 0]
  list(pmc = pmc, prot = pmc[gp, , drop = FALSE], rna = rn$M[gr, , drop = FALSE], rna_md5 = rn$md5, rna_cols = rn$n_cols_matched,
       prot_missing = setdiff(panel, gp), rna_missing = setdiff(panel, gr), pmc_md5 = unname(tools::md5sum(file.path(PROC, "02_protein_centred.rds"))))
}
# the judged enzyme control (section 2): sialylation score against ST6GAL1 or ST3GAL4 protein, tumours and normals, one-sided p < 0.025 (script 14 rule)
enzyme_control15 <- function(SC, st, EZ) {
  rows <- list()
  for (g in ENZ_CTRL_GENES) for (grp in c("T", "N")) {
    k <- st$type == grp; r <- if (g %in% rownames(EZ$prot)) cor_dir(SC$score_S[k], EZ$prot[g, k], 1) else c(n = 0, rho = NA_real_, p = NA_real_)
    rows[[length(rows) + 1L]] <- data.frame(score = "S", gene = g, group = grp, n = r[["n"]], rho = r[["rho"]], p_greater = r[["p"]],
                                            pass = !is.na(r[["rho"]]) && r[["rho"]] > 0 && r[["p"]] < ENZ_CTRL_P, stringsAsFactors = FALSE)
  }
  C <- do.call(rbind, rows)
  st1 <- function(g) { x <- C[C$gene == g, ]; if (nrow(x) != 2L || any(x$n < ENZ_MIN_N)) "untested" else if (all(x$pass)) "PASSED" else "FAILED" }
  s1 <- st1("ST6GAL1"); s2 <- st1("ST3GAL4")
  list(table = C, verdict = if (s1 == "PASSED" || s2 == "PASSED") "PASSED" else if (s1 == "untested" && s2 == "untested") "untested" else "FAILED", genes = c(ST6GAL1 = s1, ST3GAL4 = s2))
}
# shuffled-enzyme false-positive rate for the primary pairs (one-sided p < 0.05 after shuffling the enzyme values within the group)
enzyme_null15 <- function(SC, st, EZ, pairs, set) {
  out <- list()
  for (i in seq_len(nrow(pairs))) for (gi in 1:2) {
    grp <- c("T", "N")[gi]; k <- st$type == grp; g <- pairs$gene[i]
    if (!g %in% rownames(EZ$prot)) next
    x <- SC[[paste0("score_", pairs$trait[i])]][k]; y <- EZ$prot[g, k]; ok <- !is.na(x) & !is.na(y)
    if (sum(ok) < ENZ_MIN_N) next
    set.seed(en_seed(set$E, i, gi))
    p <- vapply(seq_len(N_PERM15), function(b) cor_dir(x, sample(y), pairs$dir[i])[["p"]], 0)
    out[[length(out) + 1L]] <- data.frame(pair = pairs$id[i], group = grp, n = sum(ok), false_pos = mean(p < 0.05, na.rm = TRUE), stringsAsFactors = FALSE)
  }
  O <- do.call(rbind, out); O$pass <- O$false_pos <= ENZ_NULL_MAX; O
}

# ---- enzyme analysis of the real data (section 3) ----
enzyme_real15 <- function(SC, st, EZ, comp, pairs, traits) {
  pur <- suppressWarnings(as.numeric(st$purity)); Zc <- cbind(comp$stromal, comp$immune)
  get <- function(src, g) if (g %in% rownames(EZ[[src]])) EZ[[src]][g, ] else rep(NA_real_, nrow(st))
  rows <- list()
  for (src in c("prot", "rna")) for (i in seq_len(nrow(pairs))) for (grp in c("T", "N")) {
    k <- st$type == grp; x <- SC[[paste0("score_", pairs$trait[i])]]; y <- get(src, pairs$gene[i]); d <- pairs$dir[i]
    r <- cor_dir(x[k], y[k], d); pc <- pcor_dir(x[k], y[k], Zc[k, , drop = FALSE], d)
    pu <- if (grp == "T") pcor_dir(x[k], y[k], cbind(pur[k]), d) else c(n = NA_real_, rho = NA_real_, p = NA_real_)
    rows[[length(rows) + 1L]] <- data.frame(pair = pairs$id[i], trait = pairs$trait[i], gene = pairs$gene[i], dir = d, source = src, group = grp,
                                            n = r[["n"]], rho = r[["rho"]], p_dir = r[["p"]], n_comp = pc[["n"]], rho_comp = pc[["rho"]], p_comp = pc[["p"]],
                                            rho_purity = pu[["rho"]], p_purity = pu[["p"]], stringsAsFactors = FALSE)
  }
  P <- do.call(rbind, rows); P$p_holm <- NA_real_
  for (src in unique(P$source)) for (grp in c("T", "N")) { j <- which(P$source == src & P$group == grp); P$p_holm[j] <- stats::p.adjust(P$p_dir[j], "holm") }
  P$pass <- !is.na(P$rho) & P$rho * P$dir > 0 & !is.na(P$p_holm) & P$p_holm < 0.05
  pooled <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) do.call(rbind, lapply(c("prot", "rna"), function(src) {
    r <- pcor_dir(SC[[paste0("score_", pairs$trait[i])]], get(src, pairs$gene[i]), cbind(as.numeric(st$type == "T")), pairs$dir[i])
    data.frame(pair = pairs$id[i], source = src, n = r[["n"]], rho_pooled_adj_tissue = r[["rho"]], p_dir = r[["p"]], stringsAsFactors = FALSE)
  }))))
  # screen: every trait against every panel gene, two-sided, BH within source and group
  sr <- list()
  for (src in c("prot", "rna")) for (g in rownames(EZ[[src]])) for (t in traits) for (grp in c("T", "N")) {
    k <- st$type == grp; r <- cor_dir(SC[[paste0("score_", t)]][k], EZ[[src]][g, k], 1, two_sided = TRUE)
    sr[[length(sr) + 1L]] <- data.frame(trait = t, gene = g, source = src, group = grp, n = r[["n"]], rho = r[["rho"]], p = r[["p"]], stringsAsFactors = FALSE)
  }
  Sc <- do.call(rbind, sr); Sc$p_bh <- NA_real_
  for (src in unique(Sc$source)) for (grp in c("T", "N")) { j <- which(Sc$source == src & Sc$group == grp); Sc$p_bh[j] <- stats::p.adjust(Sc$p[j], "BH") }
  # reading per pair (protein judged, RNA beside it)
  rd <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    rr <- function(src) { x <- P[P$pair == pairs$id[i] & P$source == src, ]; list(T = x$pass[x$group == "T"], N = x$pass[x$group == "N"]) }
    pp <- rr("prot"); rn <- rr("rna")
    lab <- function(z) if (isTRUE(z$T) && isTRUE(z$N)) "Supported" else if (isTRUE(z$T) || isTRUE(z$N)) "Supported_one_group" else "Not_supported"
    data.frame(pair = pairs$id[i], reading_protein = lab(pp), reading_rna = lab(rn), stringsAsFactors = FALSE)
  }))
  # proteome-wide rank of the enzyme, in the direction of the prediction (protein rows measured in >= 50% and >= 20 samples)
  rk <- list(); tp <- list()
  for (i in seq_len(nrow(pairs))) for (grp in c("T", "N")) {
    k <- st$type == grp; R <- rank_all(SC[[paste0("score_", pairs$trait[i])]][k], EZ$pmc[, k, drop = FALSE]); R$rho <- pairs$dir[i] * R$rho
    rk[[length(rk) + 1L]] <- data.frame(pair = pairs$id[i], group = grp, t(pos_of(R, pairs$gene[i])), stringsAsFactors = FALSE)
    o <- order(-R$rho)[1:10]
    tp[[length(tp) + 1L]] <- data.frame(pair = pairs$id[i], group = grp, rank = 1:10, gene = R$gene[o], rho_dir = round(R$rho[o], 3), stringsAsFactors = FALSE)
  }
  list(primary = P, pooled = pooled, screen = Sc, reading = rd, rank = do.call(rbind, rk), top = do.call(rbind, tp))
}
# enzyme levels by group (descriptive): paired for tumour vs normal, unpaired for the tumour groups; BH within source
enzyme_levels15 <- function(EZ, st, tc, nc, G) {
  rows <- list()
  for (src in c("prot", "rna")) for (g in ENZ_LEVELS15) {
    if (!g %in% rownames(EZ[[src]])) next
    v <- EZ[[src]][g, ]
    r <- paired_row(v[tc] - v[nc], TRUE); rows[[length(rows) + 1L]] <- data.frame(comparison = "TvN", gene = g, source = src, t(r), stringsAsFactors = FALSE)
    for (k in CMP_MAIN) { r <- grp_row(v[G$cmp[[k]]$g1], v[G$cmp[[k]]$g2], TRUE); rows[[length(rows) + 1L]] <- data.frame(comparison = k, gene = g, source = src, t(r), stringsAsFactors = FALSE) }
  }
  L <- do.call(rbind, rows); L$p_bh <- NA_real_
  for (src in unique(L$source)) { j <- which(L$source == src); L$p_bh[j] <- stats::p.adjust(L$p[j], "BH") }
  L
}

# ---- the real result of the trait tests (section 3): one row per comparison x model x trait ----
trait_tests15 <- function(SC, traits, G, S15, comp, dec) {
  tc <- S15$tc; nc <- S15$nc; out <- list()
  scr <- function(t) SC[[paste0("score_", t)]]
  add <- function(name, model, rows, judged = TRUE) {
    tab <- label_tab(rows, traits); tab$comparison <- name; tab$model <- model
    tab$label_final <- tab$label; tab$power_pass <- NA; tab$min_detect <- NA_real_
    for (i in seq_len(nrow(tab))) {
      d <- dec[dec$spec == name & dec$model == model & dec$trait == tab$trait[i], ]
      tab$label_final[i] <- if (!judged) "not_judged" else if (nrow(d) == 1L) final15(tab$label[i], d) else "no_control"
      if (nrow(d) == 1L) { tab$power_pass[i] <- d$power_pass; tab$min_detect[i] <- d$min_detect } else { tab$power_pass[i] <- NA; tab$min_detect[i] <- NA }
    }
    out[[length(out) + 1L]] <<- tab
  }
  Dp <- lapply(traits, function(t) scr(t)[tc] - scr(t)[nc])
  add("TvN", "main", lapply(Dp, paired_row, ci = TRUE))
  dS <- (comp$stromal[tc] - comp$stromal[nc]) / SCALE15; dI <- (comp$immune[tc] - comp$immune[nc]) / SCALE15
  add("TvN", "comp", lapply(Dp, function(d) lm_row(d, cbind(1, dS, dI), 1L)))
  for (k in CMP_MAIN) {
    gg <- G$cmp[[k]]
    add(k, "main", lapply(traits, function(t) grp_row(scr(t)[gg$g1], scr(t)[gg$g2], TRUE)))
    add(k, "main_lm", lapply(traits, function(t) lm_row(c(scr(t)[gg$g1], scr(t)[gg$g2]), cbind(1, c(rep(1, length(gg$g1)), rep(0, length(gg$g2)))), 2L, length(gg$g1), length(gg$g2))), judged = FALSE)
    cs <- c(gg$cg1, gg$cg2); des <- cbind(1, c(rep(1, length(gg$cg1)), rep(0, length(gg$cg2))), G$covm[cs, , drop = FALSE])
    add(k, "sens", lapply(traits, function(t) lm_row(scr(t)[cs], des, 2L, length(gg$cg1), length(gg$cg2))))
  }
  do.call(rbind, out)
}

# ---- synthetic checks (no real values; no limma needed) ----
synthetic15 <- function() {
  set.seed(15L)
  ns <- 14L; sizes <- c(5, 6, 8, 5, 5, 7, 9, 5, 6, 8, 5, 7, 10, 6)
  site <- rep(paste0("s", seq_len(ns)), sizes)
  gly <- sprintf("N%dH%dF%dS%dG0", sample(4:6, length(site), TRUE), sample(3:7, length(site), TRUE), sample(0:2, length(site), TRUE), sample(0:2, length(site), TRUE))
  first <- !duplicated(site); gly[first] <- sprintf("N2H%dF0S0G0", sample(5:9, sum(first), TRUE))      # one high-mannose-like glycoform per site
  second <- which(first) + 1L; gly[second] <- sprintf("N3H%dF%dS0G0", sample(3:5, length(second), TRUE), sample(0:1, length(second), TRUE))
  keep <- !duplicated(paste(site, gly)); site <- site[keep]; gly <- gly[keep]; n <- length(gly)
  cm <- parse_comp(gly); mk <- trait_masks(cm)
  # (a) trait masks: hand-made glycans
  g <- c("N2H5F0S0G0", "N2H9F0S0G0", "N2H5F1S0G0", "N2H12F0S0G0", "N2H13F0S0G0", "N3H5F0S0G0", "N4H5F1S2G0", "N5H6F0S1G0", "N6H7F2S3G0")
  m <- trait_masks(parse_comp(g))
  if (!identical(m$HM$has, c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)) ||
      !identical(m$BR$has & m$BR$el, c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE)) ||
      !identical(m$BR$el, c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)) ||
      !identical(m$F$has, c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, TRUE)) ||
      !identical(m$S$has, c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE))) stop("Synthetic check (a) failed: trait masks.")
  # (b) contrast = slow loop (with missing values), all four traits
  X <- matrix(rnorm(n * 25), n); X[sample(length(X), round(0.2 * length(X)))] <- NA
  for (tn in names(mk)) {
    a <- trait_contrast(X, site, mk[[tn]]$has, mk[[tn]]$el); b <- slow_contrast(X, site, mk[[tn]]$has, mk[[tn]]$el)
    if (sum(!is.na(a)) < 20L) stop("Synthetic check (b): too few defined cells for trait ", tn)
    if (!all(is.na(a) == is.na(b)) || max(abs(a - b), na.rm = TRUE) > 1e-12) stop("Synthetic check (b) failed: contrast against the slow loop, trait ", tn)
  }
  # (c) a protein value per site and sample and a shift per sample cancel in every contrast
  prot <- matrix(rnorm(ns * 25), ns)[match(site, unique(site)), ]; X2 <- X + prot + rep(rnorm(25), each = n)
  for (tn in names(mk)) {
    a <- trait_contrast(X, site, mk[[tn]]$has, mk[[tn]]$el); b <- trait_contrast(X2, site, mk[[tn]]$has, mk[[tn]]$el)
    if (!identical(is.na(a), is.na(b)) || max(abs(a - b), na.rm = TRUE) > 1e-12) stop("Synthetic check (c) failed: protein and sample shift do not cancel, trait ", tn)
  }
  # (d) delta added to the glycoforms that carry the trait moves the contrast by exactly delta
  for (tn in names(mk)) {
    a <- trait_contrast(X, site, mk[[tn]]$has, mk[[tn]]$el); b <- trait_contrast(X + 0.32 * as.numeric(mk[[tn]]$has), site, mk[[tn]]$has, mk[[tn]]$el)
    if (!identical(is.na(a), is.na(b)) || max(abs(b - a - 0.32), na.rm = TRUE) > 1e-12) stop("Synthetic check (d) failed: planted shift, trait ", tn)
  }
  # (e) tests and labels: tight null -> Equivalent; +0.6 -> Shift_up; -0.6 -> Shift_down; wide -> Inconclusive; +0.12 tight -> Small_shift_up (unpaired and paired)
  z <- abs(rnorm(30, 0, 3))
  gx <- list(c(rnorm(40, 0, 0.1), rnorm(40, 0, 0.1)), c(rnorm(40, 0.6, 0.15), rnorm(40, 0, 0.15)), c(rnorm(40, 0, 3), rnorm(40, 0, 3)), c(rnorm(40, -0.6, 0.15), rnorm(40, 0, 0.15)), c(rnorm(40, 0.12, 0.05), rnorm(40, 0, 0.05)))
  rows <- lapply(gx, function(v) grp_row(v[1:40], v[41:80], TRUE))
  got <- label_tab(rows, c("a", "b", "c", "d", "e"))$label
  if (!identical(got, c("Equivalent", "Shift_up", "Inconclusive", "Shift_down", "Small_shift_up"))) stop("Synthetic check (e) failed (unpaired): ", paste(got, collapse = ", "))
  pr <- list(paired_row(rnorm(60, 0, 0.1)), paired_row(rnorm(60, 0.6, 0.15)), paired_row(c(z, -z)), paired_row(rnorm(60, -0.6, 0.15)), paired_row(rnorm(60, 0.12, 0.05)))
  got <- label_tab(pr, c("a", "b", "c", "d", "e"))$label
  if (!identical(got, c("Equivalent", "Shift_up", "Inconclusive", "Shift_down", "Small_shift_up"))) stop("Synthetic check (e) failed (paired): ", paste(got, collapse = ", "))
  # (f) lm_row reproduces summary(lm); the two-sample Hodges-Lehmann equals wilcox.test's estimate
  y <- rnorm(60); grp <- rep(0:1, 30); cv <- rnorm(60); des <- cbind(1, grp, cv); r <- lm_row(y, des, 2L)
  sm <- summary(stats::lm(y ~ grp + cv))$coefficients["grp", ]
  if (abs(r[["hl"]] - sm[1]) > 1e-10 || abs(r[["p"]] - sm[4]) > 1e-10) stop("Synthetic check (f) failed: lm_row.")
  se <- sm[2]; df <- 57; ptost <- max(pt((sm[1] + DELTA) / se, df, lower.tail = FALSE), pt((sm[1] - DELTA) / se, df))
  if (abs(r[["p_tost"]] - ptost) > 1e-10) stop("Synthetic check (f) failed: lm_row TOST.")
  x1 <- rnorm(30, 0.3); x2 <- rnorm(40)
  if (abs(grp_row(x1, x2, TRUE)[["hl"]] - unname(suppressWarnings(stats::wilcox.test(x1, x2, conf.int = TRUE, exact = TRUE))$estimate)) > 1e-8) stop("Synthetic check (f) failed: two-sample HL.")
  # (g) partial Spearman: no covariate effect leaves rho near the plain rho; direction handled; a covariate-driven link vanishes
  a <- rnorm(120); b <- a + rnorm(120, 0, 0.5); zc <- rnorm(120)
  p1 <- pcor_dir(a, b, cbind(zc), 1); p2 <- pcor_dir(a, b, cbind(zc), -1)
  if (abs(p1[["rho"]] - stats::cor(a, b, method = "spearman")) > 0.1 || !(p1[["p"]] < 0.001) || !(p2[["p"]] > 0.99)) stop("Synthetic check (g) failed: pcor_dir.")
  u <- rnorm(150); x <- u + rnorm(150, 0, 0.3); y2 <- u + rnorm(150, 0, 0.3)
  if (!(pcor_dir(x, y2, cbind(u), 1)[["p"]] > 0.01) || !(cor_dir(x, y2, 1)[["p"]] < 1e-6)) stop("Synthetic check (g) failed: confounding.")
  if (abs(cor_dir(a, b, -1)[["p"]] - (1 - cor_dir(a, b, 1)[["p"]])) > 0.01) stop("Synthetic check (g) failed: direction of cor_dir.")
  # (h) final labels
  d0 <- data.frame(power_pass = TRUE, null_pass = TRUE, E1 = TRUE, E2 = TRUE)
  chk <- function(lab, d, want) if (!identical(final15(lab, d), want)) stop("Synthetic check (h) failed for ", lab, " -> ", want)
  chk(c("Small_shift_up", "Inconclusive", "Equivalent"), d0, c("Small_shift_up", "Inconclusive", "Equivalent"))
  chk(c("Small_shift_up", "Inconclusive", "Equivalent"), transform(d0, power_pass = FALSE), c("Small_shift_up", "Inconclusive_test_not_sensitive", "Equivalent"))
  chk(c("Small_shift_up", "Shift_down", "Equivalent"), transform(d0, null_pass = FALSE), c("Small_shift_up_null_failed", "Shift_down_null_failed", "Equivalent"))
  chk(c("Small_shift_down", "Equivalent"), transform(d0, E1 = FALSE), c("Shift_down", "Equivalent_not_reported"))
  chk(c("Small_shift_up", "Equivalent", "Inconclusive"), transform(d0, E2 = NA), c("Shift_up", "Equivalent_untested", "Inconclusive"))
  chk("Inconclusive", transform(d0, E2 = FALSE), "Inconclusive_test_not_sensitive")
  # (i) the score-level control engine finds a planted 0.58 and keeps the null low (small, fast run on made-up scores)
  tc <- 1:40; nc <- 41:80; SCm <- matrix(rnorm(160 * 3, 0, 0.12), 160, 3, dimnames = list(NULL, c("a", "b", "c"))); Dp <- SCm[tc, ] - SCm[nc, ]
  sp1 <- list(name = "T", model = "main", kind = "paired", D = Dp)
  sp2 <- list(name = "G", model = "main", kind = "wil", n1 = 20, n2 = 60, pool = 81:160)
  covm <- cbind(sex_male = rbinom(160, 1, 0.5), smoker = rbinom(160, 1, 0.5), purity = runif(160))
  sp3 <- list(name = "G", model = "sens", kind = "lm", n1 = 20, n2 = 60, pool = 81:160, covm = covm)
  for (sp in list(sp1, sp2, sp3)) {
    R <- do.call(rbind, lapply(1:30, function(r) data.frame(rep_no = r, rep15(sp, SCm, c("a", "b", "c"), 15000L + r))))
    v <- judge15(R, sp, c("a", "b", "c"))
    if (any(v$pw_0.58 < 0.9) || v$null_spec[1] > 0.1) stop("Synthetic check (i) failed: control engine, ", sp$name, " ", sp$model)
  }
  # (j) seeds
  check_seeds15()
  invisible(TRUE)
}
# ---- one set-up for every section: sample trait table, traits that pass the rule, composition scores, groups, tests ----
sample_table15 <- function(S15) {
  st <- S15$st
  data.frame(key = st$key, type = st$type, participant = st$participant, trait_scores(S15$U, S15), stringsAsFactors = FALSE)
}
prep15_from <- function(S15, comp, g, cov) {
  st <- S15$st; SC <- sample_table15(S15); traits <- traits_ok15(SC)
  if (!all(c("F", "S", "BR", "F01") %in% traits)) stop("A main trait (F, S, BR or F01) fails the testability rule. A decision is needed before the controls.")
  G <- groups15(st, g, cov); specs <- make_specs15(SC, traits, G, S15, comp)
  SCm <- as.matrix(SC[paste0("score_", traits)]); colnames(SCm) <- traits
  list(S15 = S15, st = st, SC = SC, traits = traits, comp = comp, G = G, specs = specs, SCm = SCm, pairs = PAIRS15[PAIRS15$trait %in% traits, , drop = FALSE])
}
prep15 <- function() { S15 <- setup15(); st <- S15$st; prep15_from(S15, load_comp15(st), load_groups(st), cov_table(st)) }

# ---- decisions from the controls (set A run1 decides; run2 must be byte-identical; set A run2 or set B differing -> borderline, labels unchanged) ----
decide15 <- function(c1, c2, cB) {
  key <- function(v) paste(v$spec, v$model, v$trait)
  stopifnot(identical(key(c1), key(c2)), identical(key(c1), key(cB)))
  f <- c("power_pass", "null_pass", "E1", "E2")
  diff2 <- rowSums(sapply(f, function(x) c1[[x]] != c2[[x]])) > 0
  diffB <- rowSums(sapply(f, function(x) c1[[x]] != cB[[x]])) > 0
  c1$borderline <- diff2 | diffB
  c1
}
# ---- the real result: tables written with the tag; returns the tables and the file names ----
real15 <- function(P, EZ, dec, ctrl_verdict, tag, dir = TB14, write = TRUE) {
  st <- P$st; SC <- P$SC
  tests <- trait_tests15(SC, P$traits, P$G, P$S15, P$comp, dec)
  ez <- enzyme_real15(SC, st, EZ, P$comp, P$pairs, P$traits)
  ez$reading$reading_final <- if (identical(ctrl_verdict, "PASSED")) ez$reading$reading_protein else paste0("Not_supported_control_", ctrl_verdict)
  lev <- enzyme_levels15(EZ, st, P$S15$tc, P$S15$nc, P$G)
  samp <- cbind(SC, stromal = P$comp$stromal, immune = P$comp$immune, purity = suppressWarnings(as.numeric(st$purity)))
  for (g in rownames(EZ$prot)) samp[[paste0("prot_", g)]] <- unname(EZ$prot[g, ])
  for (g in rownames(EZ$rna)) samp[[paste0("rna_", g)]] <- unname(EZ$rna[g, ])
  out <- list(sample_traits = samp, trait_tests = tests, enzyme_primary = ez$primary, enzyme_pooled = ez$pooled, enzyme_screen = ez$screen,
              enzyme_reading = ez$reading, enzyme_rank = ez$rank, enzyme_top = ez$top, enzyme_levels = lev)
  files <- character(0)
  if (write) for (nm in names(out)) {
    f <- file.path(dir, sprintf("15_%s_%s.tsv", nm, tag)); write.table(out[[nm]], f, sep = "\t", quote = FALSE, row.names = FALSE); files <- c(files, f)
  }
  c(out, list(files = files))
}
# ---- END OF SglyLUAD_15_helpers.R ----
