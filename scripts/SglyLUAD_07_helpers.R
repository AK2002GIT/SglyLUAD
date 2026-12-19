# SglyLUAD_07_helpers.R  (part of script 07; sourced by every section of SglyLUAD_07_controls_C.R and by every parallel worker)
# SglyLUAD. Written 2026-10-25.
# Constants and functions fixed by the pre-specification block in SglyLUAD_07_controls_C.R (fixed 2026-10-25).
# SglyLUAD_05_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there). Finished scripts are never modified.

ROOT7  <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H5_MD5 <- "dd3c27d7e3148f343accb6c589898f1c"
if (unname(tools::md5sum(file.path(ROOT7, "scripts/SglyLUAD_05_helpers.R"))) != H5_MD5) stop("SglyLUAD_05_helpers.R md5 differs from the analysis plan (44eaf72e...). Stopping.")
source(file.path(ROOT7, "scripts/SglyLUAD_05_helpers.R"))   # gives ROOT, PROC, MIN_N, MIN_FRAC, fmt, load_inputs, pass_group, fit_unpaired, make_design, load_groups,
                                                   # md5_check_02, site_table, CMP_PRIMARY, EXP_MAIN

# ---- constants (pre-specification points 1 to 10) ----
MD5_04_ADJ   <- "346306982a5ad29d91047735626011e2"    # results/tables/04_TvN_site_adj_run1.tsv (analysis plan section 11)
MD5_04_UNADJ <- "b55c1316a30884edf987d7d7b5172464"    # results/tables/04_TvN_site_unadj_run1.tsv (analysis plan section 11)
MD5_06       <- "6d798c2226b94b2cd504d576c63c1155"    # data/processed/06_site_structure_features.tsv (the script 6 log)
N_REP7    <- 100L       # repeats per arm (analysis plan section 6, P5)
N_BOOT    <- 2000L      # paired bootstrap resamples over sites (D6)
ASSOC_FDR <- 0.10       # associated = smallest site FDR across the six primary comparisons < 0.10 (D6)
MIN_ASSOC <- 20L        # D6 fallback: fewer than 20 associated sites -> Spearman with -log10(site FDR)
MARGIN    <- 0.05       # D6 label margin
PASS_HIT  <- 0.80       # (a) and (b): share of repeats with the right Better label at least this
MAX_FALSE <- 0.05       # (c): share of repeats with a Better label (each direction) at most this
MIN_BOOT_OK <- 100L     # a CI is computed only if at least this many bootstrap resamples could be computed (detail fixed while writing)
P5_SEED_MAIN <- 21000000L   # run twice (run1, run2)
P5_SEED_ALT  <- 21100000L   # run once
P5_EARLIER   <- c(20261021L, 20261022L, 20300000L, 20400000L, 20500000L, 20600000L, 20700000L, 20800000L, 20900000L,
                  31000000L, 31100000L, 31200000L, 31300000L, 31400000L, 31500000L, 31600000L, 31700000L)
P5_RUNS <- list(list(base = P5_SEED_MAIN, run = "run1"), list(base = P5_SEED_MAIN, run = "run2"), list(base = P5_SEED_ALT, run = "run1"))
p5_tag  <- function(r) sprintf("seed%d_%s", r$base, r$run)

# arms (pre-specification point 7, decision 3A): sel = which half of the set the planted sites come from
ARMS <- data.frame(arm = 1:10,
                   K     = c(100L, 100L, 100L, 100L, 100L, 100L, 15L, 15L, 15L, 0L),
                   delta = c(1.0, 1.0, 1.0, 0.58, 0.58, 0.58, 1.0, 1.0, 1.0, 0),
                   sel   = c("S4", "A", "all", "S4", "A", "all", "S4", "A", "all", "none"),
                   stringsAsFactors = FALSE)
ARMS$name <- ifelse(ARMS$K == 0L, "null_noplant",
                    sprintf("K%d_d%.2f_%s", ARMS$K, ARMS$delta, c(S4 = "a_structure", A = "b_abundance", all = "c_random")[ARMS$sel]))

# ---- seeds (point 10): shuffle B + r; planting B + 1000 j + r; bootstrap B + 20000 + 1000 j + r; synthetic tests and tie-break B + 90000 + i ----
seed_shuffle <- function(B, r)    as.integer(B + r)
seed_plant   <- function(B, j, r) as.integer(B + 1000L * j + r)
seed_boot    <- function(B, j, r) as.integer(B + 20000L + 1000L * j + r)
seed_tie     <- function(B)       as.integer(B + 90000L)
all_p5_seeds <- function(B) {
  r <- seq_len(N_REP7); j <- ARMS$arm
  c(seed_shuffle(B, r), as.vector(outer(r, j, function(r, j) seed_plant(B, j, r))), as.vector(outer(r, j, function(r, j) seed_boot(B, j, r))),
    seed_tie(B), B + 90001:90010)
}
check_p5_seeds <- function() {
  a <- all_p5_seeds(P5_SEED_MAIN); b <- all_p5_seeds(P5_SEED_ALT)
  earlier <- as.vector(outer(P5_EARLIER, 0:99999, "+"))
  stopifnot(!any(a %in% earlier), !any(b %in% earlier), !any(a %in% b), !anyDuplicated(a), !anyDuplicated(b),
            abs(P5_SEED_MAIN - P5_SEED_ALT) >= 100000L, min(abs(outer(c(P5_SEED_MAIN, P5_SEED_ALT), P5_EARLIER, "-"))) >= 100000L)
  invisible(TRUE)
}

# ---- percentile rank: mean rank / n (ties averaged); higher value = higher rank ----
prank <- function(x) rank(x, ties.method = "average") / length(x)

# ---- fast Simes per site + BH over the sites (same arithmetic as site_table in SglyLUAD_04_helpers.R; checked against it in section 1) ----
# p = glycoform p-values, site = integer site code per glycoform. Returns site codes, Simes p and BH FDR over all sites given.
fast_simes <- function(p, site) {
  o <- order(site, p); s <- site[o]; q <- p[o]
  r <- rle(s); len <- r$lengths
  v <- rep(len, len) * q / sequence(len)
  grp <- rep(seq_along(len), len)
  m <- vapply(split(v, grp), min, numeric(1))
  sim <- pmin(1, unname(m))
  list(code = r$values, simes_p = sim, fdr = p.adjust(sim, "BH"))
}

# ---- label of a CI of (ranking 1 - ranking 2) (D6) ----
label_ci <- function(lo, hi) {
  if (is.na(lo) || is.na(hi)) return("NA")
  if (lo > MARGIN) return("Structure_better")
  if (hi < -MARGIN) return("Abundance_better")
  if (lo >= -MARGIN && hi <= MARGIN) return("Equivalent")
  "Inconclusive"
}
choose_metric <- function(n_assoc) if (n_assoc >= MIN_ASSOC) "AUROC" else "Spearman"

# ---- bootstrap weights: W[i, c] = how often site i is drawn in resample c; column 1 = the original sample (all ones) ----
boot_weights <- function(n, seed) {
  set.seed(seed)
  I <- sample.int(n, n * N_BOOT, replace = TRUE)
  W <- matrix(tabulate(I + rep((seq_len(N_BOOT) - 1L) * n, each = n), nbins = n * N_BOOT), n, N_BOOT)
  cbind(1L, W)
}

# ---- weighted AUROC (Mann-Whitney, ties count 1/2) of score x for labels y, one value per column of W ----
# cumulative sum down each column: one cumsum over the whole matrix minus the total of the columns before (exact, the weights are whole numbers)
colcum <- function(M) { G <- nrow(M); cs <- matrix(cumsum(as.vector(M)), G); if (ncol(M) > 1L) cs[, -1] <- cs[, -1] - rep(cs[G, -ncol(M)], each = G); cs }
wauc <- function(x, y, W) {
  g <- match(x, sort(unique(x)))
  P <- rowsum(W * y, g, reorder = TRUE)
  N <- rowsum(W * (!y), g, reorder = TRUE)
  below <- colcum(N) - N
  den <- colSums(P) * colSums(N)
  out <- colSums(P * (below + 0.5 * N)) / den
  out[den <= 0] <- NA_real_
  out
}
# ---- weighted Spearman: Pearson correlation of the within-resample mid-ranks (ties averaged), one value per column of W ----
wmidrank <- function(x, W) {
  g <- match(x, sort(unique(x)))
  Wg <- rowsum(W, g, reorder = TRUE)
  mr <- colcum(Wg) - Wg + (Wg + 1) / 2
  mr[g, , drop = FALSE]
}
wspear_R <- function(Rx, Rz, W) {
  sw <- colSums(W)
  dx <- sweep(Rx, 2, colSums(W * Rx) / sw); dz <- sweep(Rz, 2, colSums(W * Rz) / sw)
  vx <- colSums(W * dx^2); vz <- colSums(W * dz^2)
  out <- colSums(W * dx * dz) / sqrt(vx * vz)
  out[!(vx > 1e-12 & vz > 1e-12)] <- NA_real_
  out
}

# ---- one paired comparison: ranking x1 against ranking x2, metric chosen for the repeat; keep = subset of sites (bins, A_unadj present) ----
# min_pos: fewest associated sites needed (bins: 2); AUROC also needs at least one associated and one not associated site
compare_pair <- function(x1, x2, y, z, W, metric, keep = NULL, min_pos = 0L) {
  if (!is.null(keep)) { x1 <- x1[keep]; x2 <- x2[keep]; y <- y[keep]; z <- z[keep]; W <- W[keep, , drop = FALSE] }
  na_out <- list(n_assoc = sum(y), e1 = NA_real_, e2 = NA_real_, diff = NA_real_, lo = NA_real_, hi = NA_real_, n_drop = NA_integer_, label = "NA")
  if (sum(y) < min_pos) return(na_out)
  if (metric == "AUROC" && (sum(y) < 1L || sum(!y) < 1L)) return(na_out)
  if (metric == "AUROC") { a <- wauc(x1, y, W); b <- wauc(x2, y, W) }
  else { Rz <- wmidrank(z, W); a <- wspear_R(wmidrank(x1, W), Rz, W); b <- wspear_R(wmidrank(x2, W), Rz, W) }
  d <- a - b; db <- d[-1]; ok <- !is.na(db)
  ci <- if (sum(ok) >= MIN_BOOT_OK) stats::quantile(db[ok], c(0.025, 0.975), names = FALSE) else c(NA_real_, NA_real_)
  list(n_assoc = sum(y), e1 = a[1], e2 = b[1], diff = d[1], lo = ci[1], hi = ci[2], n_drop = sum(!ok), label = label_ci(ci[1], ci[2]))
}

# ---- data for the repeats (built in section 1, saved to the cache, read by every worker) ----
# D: A (candidate glycoform rows x 110 tumours, adjusted values), obs, cand (original row numbers), site_code (per candidate row), all_sites,
#    g1, g2 (real groups of the six primary comparisons as positions 1..110), set (data frame of the analysis set, in set order), set_code
top_half <- function(score, B) {
  n <- length(score)
  set.seed(seed_tie(B)); tb <- stats::runif(n)
  o <- order(-score, tb)
  sort(o[seq_len(floor(n / 2))])
}

shuffle_fits <- function(r, B, D) {
  set.seed(seed_shuffle(B, r))
  perm <- sample.int(ncol(D$A))                  # the tumour at position i takes position perm[i]: its real labels move with it
  fits <- vector("list", length(CMP_PRIMARY)); names(fits) <- CMP_PRIMARY
  for (k in seq_along(CMP_PRIMARY)) {
    g1 <- perm[D$g1[[k]]]; g2 <- perm[D$g2[[k]]]
    rows <- which(pass_group(D$obs, g1) & pass_group(D$obs, g2))            # D3 filter again on the shuffled groups
    res <- fit_unpaired(D$A[rows, c(g1, g2), drop = FALSE], make_design(NULL, g1, g2, "main"))
    ok <- !is.na(res$p)
    rows <- rows[ok]
    fits[[k]] <- list(rows = rows, g1 = g1, g2 = g2, b = res$logFC[ok], se = res$se[ok], df = res$df[ok], p = res$p[ok], site = D$site_code[rows],
                      n_dropped = attr(res, "n_dropped"))
  }
  fits
}

# association FDR of every set site after planting (plant = data frame site [set index], k [comparison], d [sign]; delta)
assoc_fdr <- function(fits, D, plant, delta) {
  fdr <- rep(1, nrow(D$set))
  for (k in seq_along(fits)) {
    f <- fits[[k]]; p <- f$p
    if (!is.null(plant) && nrow(plant) > 0L) {
      pk <- plant[plant$k == k, , drop = FALSE]
      if (nrow(pk) > 0L) {
        idx <- which(f$site %in% D$set_code[pk$site])
        sg <- pk$d[match(f$site[idx], D$set_code[pk$site])]
        p[idx] <- 2 * stats::pt(-abs((f$b[idx] + sg * delta) / f$se[idx]), f$df[idx])
      }
    }
    sf <- fast_simes(p, f$site)
    m <- match(D$set_code, sf$code)
    fdr <- pmin(fdr, ifelse(is.na(m), 1, sf$fdr[m]))
  }
  fdr
}

# ---- one repeat: one shuffle shared by the ten arms ----
one_repeat <- function(r, B, D, tops) {
  fits <- shuffle_fits(r, B, D)
  n <- nrow(D$set)
  Tt <- sapply(fits, function(f) D$set_code %in% f$site)          # set site tested in comparison k under this shuffle
  if (is.null(dim(Tt))) Tt <- matrix(Tt, nrow = n)
  elig <- rowSums(Tt) > 0
  st <- D$set
  out <- vector("list", nrow(ARMS))
  for (j in ARMS$arm) {
    a <- ARMS[j, ]
    plant <- NULL
    if (a$K > 0L) {
      set.seed(seed_plant(B, j, r))
      pool <- switch(a$sel, S4 = tops$S4, A = tops$A, all = seq_len(n))
      pool <- pool[elig[pool]]
      if (length(pool) < a$K) stop(sprintf("arm %s repeat %d: only %d eligible sites for %d planted", a$name, r, length(pool), a$K))
      ps <- pool[sample.int(length(pool), a$K)]
      kk <- integer(a$K); dd <- numeric(a$K)
      for (i in seq_len(a$K)) {
        ks <- which(Tt[ps[i], ])
        kk[i] <- if (length(ks) == 1L) ks else ks[sample.int(length(ks), 1L)]
        dd[i] <- if (sample.int(2L, 1L) == 1L) 1 else -1
      }
      plant <- data.frame(site = ps, k = kk, d = dd)
    }
    fdr <- assoc_fdr(fits, D, plant, a$delta)
    y <- fdr < ASSOC_FDR; z <- -log10(fdr)
    metric <- choose_metric(sum(y))
    W <- boot_weights(n, seed_boot(B, j, r))
    pr <- compare_pair(st$S4, st$A_adj, y, z, W, metric)
    s3 <- compare_pair(st$S3, st$A_adj, y, z, W, metric)
    has_u <- !is.na(st$A_unadj)
    un <- compare_pair(st$S4, st$A_unadj, y, z, W, metric, keep = if (all(has_u)) NULL else has_u)
    row <- data.frame(arm = a$name, K = a$K, delta = a$delta, sel = a$sel, rep = r, n_set = n, n_untested = sum(!elig),
                      n_assoc = sum(y), n_assoc_planted = if (is.null(plant)) 0L else sum(y[plant$site]), metric = metric,
                      e_S4 = pr$e1, e_Aadj = pr$e2, diff = pr$diff, lo = pr$lo, hi = pr$hi, n_boot_drop = pr$n_drop, label = pr$label,
                      e_S3 = s3$e1, diff_S3 = s3$diff, lo_S3 = s3$lo, hi_S3 = s3$hi, label_S3 = s3$label,
                      e_Aunadj = un$e2, diff_unadj = un$diff, lo_unadj = un$lo, hi_unadj = un$hi, label_unadj = un$label,
                      stringsAsFactors = FALSE)
    for (b in 1:4) {
      bb <- compare_pair(st$S4, st$A_adj, y, z, W, metric, keep = st$bin == b, min_pos = 2L)
      row[[paste0("bin", b, "_n_assoc")]] <- bb$n_assoc; row[[paste0("bin", b, "_diff")]] <- bb$diff
      row[[paste0("bin", b, "_lo")]] <- bb$lo; row[[paste0("bin", b, "_hi")]] <- bb$hi; row[[paste0("bin", b, "_label")]] <- bb$label
    }
    out[[j]] <- row
  }
  do.call(rbind, out)
}

# ---- judging (pre-specification point 8) on one run's repeats table ----
share <- function(lab, what) mean(lab == what)
judge_p5 <- function(R) {
  g <- function(nm) R[R$arm == nm, , drop = FALSE]
  rules <- data.frame(set = character(), arm = character(), rule = character(), observed = numeric(), threshold = numeric(), pass = logical(),
                      stringsAsFactors = FALSE)
  add <- function(set, nm, rule, obs, thr, pass) rules[nrow(rules) + 1L, ] <<- list(set, nm, rule, obs, thr, pass)
  for (K in c(100L, 15L)) {
    setn <- if (K == 100L) "K100" else "K15_fallback"
    a <- sprintf("K%d_d1.00_a_structure", K); b <- sprintf("K%d_d1.00_b_abundance", K); cc <- sprintf("K%d_d1.00_c_random", K)
    stopifnot(nrow(g(a)) == N_REP7, nrow(g(b)) == N_REP7, nrow(g(cc)) == N_REP7)
    o <- share(g(a)$label, "Structure_better"); add(setn, a, "Structure_better >= 0.80", o, PASS_HIT, o >= PASS_HIT)
    o <- share(g(b)$label, "Abundance_better"); add(setn, b, "Abundance_better >= 0.80", o, PASS_HIT, o >= PASS_HIT)
    o <- share(g(cc)$label, "Structure_better"); add(setn, cc, "Structure_better <= 0.05", o, MAX_FALSE, o <= MAX_FALSE)
    o <- share(g(cc)$label, "Abundance_better"); add(setn, cc, "Abundance_better <= 0.05", o, MAX_FALSE, o <= MAX_FALSE)
    if (K == 100L) {
      cw <- "K100_d0.58_c_random"; stopifnot(nrow(g(cw)) == N_REP7)
      o <- share(g(cw)$label, "Structure_better"); add(setn, cw, "Structure_better <= 0.05", o, MAX_FALSE, o <= MAX_FALSE)
      o <- share(g(cw)$label, "Abundance_better"); add(setn, cw, "Abundance_better <= 0.05", o, MAX_FALSE, o <= MAX_FALSE)
    }
  }
  rules
}
summarise_p5 <- function(R, tag) {
  labs <- c("Structure_better", "Abundance_better", "Equivalent", "Inconclusive", "NA")
  fam <- c(primary = "label", S3_vs_Aadj = "label_S3", S4_vs_Aunadj = "label_unadj", bin1 = "bin1_label", bin2 = "bin2_label", bin3 = "bin3_label", bin4 = "bin4_label")
  out <- list()
  for (nm in unique(R$arm)) {
    x <- R[R$arm == nm, , drop = FALSE]
    for (f in names(fam)) {
      cnt <- table(factor(x[[fam[f]]], levels = labs))
      out[[length(out) + 1L]] <- data.frame(run = tag, arm = nm, comparison = f, n = nrow(x), as.list(setNames(as.integer(cnt), paste0("n_", labs))),
                                            median_n_assoc = stats::median(x$n_assoc), n_AUROC = sum(x$metric == "AUROC"), n_Spearman = sum(x$metric == "Spearman"),
                                            mean_e_S4 = mean(x$e_S4, na.rm = TRUE), mean_e_Aadj = mean(x$e_Aadj, na.rm = TRUE),
                                            median_diff = stats::median(x[[if (f == "primary") "diff" else if (f == "S3_vs_Aadj") "diff_S3" else if (f == "S4_vs_Aunadj") "diff_unadj" else paste0(f, "_diff")]], na.rm = TRUE),
                                            check.names = FALSE, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}
# ---- END OF SglyLUAD_07_helpers.R ----
