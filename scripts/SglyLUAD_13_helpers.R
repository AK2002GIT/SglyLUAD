# SglyLUAD_13_helpers.R  (part of script 13; sourced at the start of every section of SglyLUAD_13_within_site.R)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_13_within_site.R (fixed 2026-10-27, decisions 1B, 2B, 3A, 4A, 5A).
# SglyLUAD_05_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there). Finished scripts are never modified.
# Added after the primary analysis: nothing here changes a B or C label.

ROOT13 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H5_MD5_13 <- "dd3c27d7e3148f343accb6c589898f1c"
if (unname(tools::md5sum(file.path(ROOT13, "scripts/SglyLUAD_05_helpers.R"))) != H5_MD5_13) stop("SglyLUAD_05_helpers.R md5 differs from the recorded value (44eaf72e...). Stopping.")
source(file.path(ROOT13, "scripts/SglyLUAD_05_helpers.R"))  # gives load_inputs, pass_group, test_TOST, lab3, fit_unpaired, label_all, final_label_F, judge_E, verdict_text,
                                                   # site_table, cross_summary, build_ctx, cov_table, load_groups, guard_inputs, md5_check_02, make_design,
                                                   # CMP_PRIMARY, N_REP, E_SHIFTS, E_GROUP_NAMES, SE_CAP, MIN_N, MIN_FRAC, P3_MIN_RECOVERY, P3_MAX_FDR, fmt

TB13 <- file.path(ROOT13, "results/tables")
TVN04_FILE <- file.path(TB13, "04_TvN_glycoform_run1.tsv"); TVN04_MD5 <- "81ff88308f9f7112725133ef401c2e5a"   # recorded value (analysis plan section 11)
SG05_FILE  <- function(nm) file.path(TB13, sprintf("05_SG_glyco_%s_run1.tsv", nm))                           # no recorded md5: md5 printed
REF_COLS   <- c("id", "logFC_adj", "p_adj", "label_raw_adj")                                                   # headers read 2026-10-27
CHG    <- c("Changed_up", "Changed_down")
CMP13  <- c(CMP_PRIMARY, paste0(CMP_PRIMARY, "_cc"))      # six primary comparisons, main model then sensitivity model
TESTS13 <- c("TvN", CMP13)
M_MAX  <- 100L                  # glycoforms per planted group (at most)
M_MIN  <- 40L                   # stop if fewer distinct sites allow less than this
N_W0   <- 5L                    # repeats of the site-wide shift check per test and run
W0_N_SITES <- 200L
TOL13  <- 1e-9                  # identity guards (adjusted = unadjusted; W0)
NULL_MAX <- 0.05                # null rule: Changed share at sites with nothing planted, every repeat
FIN13 <- c("Changed_up", "Changed_down", "Changed_up_null_failed", "Changed_down_null_failed", "Equivalent", "Inconclusive", "Inconclusive_test_not_sensitive",
           "Equivalent_untested", "Equivalent_not_reported", "Not_tested_design")

# ---- seeds (pre-specification point 6) ----
SETS13 <- list(A = list(name = "A", T = 22900000L, F = 23100000L),   # set A run twice (run1, run2)
               B = list(name = "B", T = 23000000L, F = 23200000L))   # set B run once
EARLIER13 <- c(20261021L, 20261022L, seq(20300000L, 22800000L, by = 100000L))
tw_seed  <- function(base, r)    as.integer(base + r)
w0t_seed <- function(base, r)    as.integer(base + 100L + r)
fw_seed  <- function(base, r, k) as.integer(base + r + 1000L * k)
w0f_seed <- function(base, r, k) as.integer(base + 100L + r + 1000L * k)
set_seeds13 <- function(st) c(tw_seed(st$T, seq_len(N_REP)), w0t_seed(st$T, seq_len(N_W0)),
                              as.vector(outer(seq_len(N_REP), seq_along(CMP13), function(r, k) fw_seed(st$F, r, k))),
                              as.vector(outer(seq_len(N_W0), seq_along(CMP13), function(r, k) w0f_seed(st$F, r, k))))
check_seeds13 <- function() {
  a <- set_seeds13(SETS13$A); b <- set_seeds13(SETS13$B)
  earlier <- as.vector(outer(EARLIER13, 0:99999, "+"))
  bases <- c(SETS13$A$T, SETS13$A$F, SETS13$B$T, SETS13$B$F)
  dd <- abs(outer(bases, bases, "-")); diag(dd) <- Inf
  stopifnot(!anyDuplicated(a), !anyDuplicated(b), !any(a %in% b), !any(a %in% earlier), !any(b %in% earlier), !(1L %in% c(a, b)),
            min(dd) >= 100000L, min(bases) - max(EARLIER13) >= 100000L)
  length(a) + length(b)
}

# ---- within-site value (pre-specification point 2, decisions 1B and 2B) ----
# X: rows = glycoforms, columns = samples (or pair differences); site: site of each row; ref: which rows may serve as reference.
# W[i, j] = X[i, j] - mean of X[o, j] over the other rows o of the same site with ref[o] and X[o, j] measured (leave-one-out).
# NA if X[i, j] is missing or no such o exists. n_ref = number of such o.
wcentre <- function(X, site, ref = rep(TRUE, nrow(X)), keep_n = FALSE) {
  stopifnot(is.matrix(X), length(site) == nrow(X), length(ref) == nrow(X), is.logical(ref), !anyNA(ref), !anyNA(site))
  obs <- !is.na(X)
  sid <- match(site, unique(site))
  Z <- X; Z[!obs] <- 0; Z[!ref, ] <- 0
  Nn <- obs; Nn[!ref, ] <- FALSE; storage.mode(Nn) <- "double"
  Ssum <- rowsum(Z, sid, reorder = TRUE); Sn <- rowsum(Nn, sid, reorder = TRUE)
  stopifnot(nrow(Ssum) == max(sid), identical(rownames(Ssum), as.character(seq_len(max(sid)))))
  no <- Sn[sid, , drop = FALSE] - Nn
  W  <- X - (Ssum[sid, , drop = FALSE] - Z) / pmax(no, 1)
  W[!obs | no < 0.5] <- NA
  dimnames(W) <- dimnames(X)
  if (keep_n) list(W = W, n_ref = no) else list(W = W)
}

# slow reference implementation (synthetic check only)
slow_w <- function(X, site, ref) {
  W <- matrix(NA_real_, nrow(X), ncol(X))
  for (i in seq_len(nrow(X))) for (j in seq_len(ncol(X))) {
    if (is.na(X[i, j])) next
    o <- which(site == site[i] & ref & seq_len(nrow(X)) != i & !is.na(X[, j]))
    if (length(o) > 0L) W[i, j] <- X[i, j] - mean(X[o, j])
  }
  W
}

# ---- glycan counts from the composition string (N#H#F#S#G#) ----
glycan_counts <- function(info) {
  rx <- "^N([0-9]+)H([0-9]+)F([0-9]+)S([0-9]+)G([0-9]+)$"
  stopifnot(all(grepl(rx, info$glycan)))
  info$n_hexnac <- as.integer(sub(rx, "\\1", info$glycan))
  info$n_fuc    <- as.integer(sub(rx, "\\3", info$glycan))
  info$n_sia    <- as.integer(sub(rx, "\\4", info$glycan))
  cls <- ifelse(info$n_fuc > 0 & info$n_sia == 0, "fuc_only", ifelse(info$n_fuc > 0 & info$n_sia > 0, "fuc_sia",
         ifelse(info$n_fuc == 0 & info$n_sia > 0, "sia_only", "neither")))
  stopifnot(identical(cls, info$gclass))       # same classes as script 02
  info$fuc_bin    <- ifelse(info$n_fuc >= 3, "3+", as.character(info$n_fuc))
  info$sia_bin    <- ifelse(info$n_sia >= 3, "3+", as.character(info$n_sia))
  info$hexnac_bin <- ifelse(info$n_hexnac <= 3, "<=3", ifelse(info$n_hexnac == 4, "4", ">=5"))
  info
}

# ---- setup: inputs, guards, within-site matrices for the 13 tests; counts only (no value printed) ----
setup13 <- function(keep_n = FALSE) {
  md5_check_02()
  m4 <- unname(tools::md5sum(TVN04_FILE))
  cat("04_TvN_glycoform_run1.tsv md5:", m4, ifelse(m4 == TVN04_MD5, "(matches the recorded value)", "(DIFFERS)"), "\n")
  if (m4 != TVN04_MD5) stop("04_TvN_glycoform_run1.tsv md5 differs from the recorded value. Stopping.")
  inp <- load_inputs(); g <- load_groups(inp$st); cov <- cov_table(inp$st)
  ctx <- build_ctx(inp, g, cov); guard_inputs(inp, ctx)
  ctx12 <- ctx[CMP13]; for (j in seq_along(CMP13)) ctx12[[j]]$k13 <- j
  info <- glycan_counts(inp$info)
  WU <- wcentre(inp$U, info$site_id, keep_n = keep_n)                    # reference A (all glycoforms measured at the site), every sample
  tests <- list(); cnt <- list()
  # tumour vs normal: reference B pair-matched; reference A = W tumour minus W normal
  ref  <- inp$rU
  Dref <- inp$U[ref, inp$tc, drop = FALSE] - inp$U[ref, inp$nc, drop = FALSE]
  sref <- info$site_id[ref]
  wb   <- wcentre(Dref, sref, keep_n = keep_n)
  minp <- max(MIN_N, ceiling(MIN_FRAC * ncol(Dref)))
  tlB  <- which(rowSums(!is.na(wb$W)) >= minp)
  DA   <- WU$W[ref, inp$tc, drop = FALSE] - WU$W[ref, inp$nc, drop = FALSE]
  tlA  <- which(rowSums(!is.na(DA)) >= minp)
  tests$TvN <- list(name = "TvN", kind = "paired", ref = ref, site_ref = sref, Dref = Dref, minp = minp,
                    tlB = tlB, WB = wb$W[tlB, , drop = FALSE], rowsB = ref[tlB], WA = DA[tlA, , drop = FALSE], rowsA = ref[tlA])
  if (keep_n) {
    nb <- wb$n_ref[tlB, , drop = FALSE][!is.na(wb$W[tlB, , drop = FALSE])]
    nT <- WU$n_ref[ref[tlA], inp$tc, drop = FALSE][!is.na(WU$W[ref[tlA], inp$tc, drop = FALSE])]
    nN <- WU$n_ref[ref[tlA], inp$nc, drop = FALSE][!is.na(WU$W[ref[tlA], inp$nc, drop = FALSE])]
    pr <- rowSums(!is.na(tests$TvN$WB))
    cnt$TvN <- data.frame(test = "TvN", n_saved_filter = length(ref), n_tested_B = length(tlB), sites_B = length(unique(sref[tlB])),
                          n_tested_A = length(tlA), sites_A = length(unique(sref[tlA])), lost_B = length(ref) - length(tlB),
                          nref_B_1_median = median(nb), nref_B_2_median = NA_real_, nref_A_1_median = median(nT), nref_A_2_median = median(nN),
                          pairs_B_min = min(pr), pairs_B_median = median(pr), pairs_B_max = max(pr), stringsAsFactors = FALSE)
  }
  for (nm in CMP13) {
    cx <- ctx12[[nm]]; ref <- cx$rows_U; cols <- c(cx$g1, cx$g2); i1 <- seq_len(cx$n1); i2 <- cx$n1 + seq_len(cx$n2); sref <- info$site_id[ref]
    wb <- wcentre(inp$U[ref, cols, drop = FALSE], sref, keep_n = keep_n)
    ob <- !is.na(wb$W)
    tlB <- which(pass_group(ob, i1) & pass_group(ob, i2))
    WAc <- WU$W[ref, cols, drop = FALSE]; oa <- !is.na(WAc)
    tlA <- which(pass_group(oa, i1) & pass_group(oa, i2))
    tests[[nm]] <- list(name = nm, kind = "unpaired", cx = cx, ref = ref, site_ref = sref, tlB = tlB, WB = wb$W[tlB, , drop = FALSE], rowsB = ref[tlB],
                        WA = WAc[tlA, , drop = FALSE], rowsA = ref[tlA])
    if (keep_n) {
      nr <- wb$n_ref[tlB, , drop = FALSE]; okb <- ob[tlB, , drop = FALSE]
      na_ <- WU$n_ref[ref[tlA], cols, drop = FALSE]; oka <- oa[tlA, , drop = FALSE]
      cnt[[nm]] <- data.frame(test = nm, n_saved_filter = length(ref), n_tested_B = length(tlB), sites_B = length(unique(sref[tlB])),
                              n_tested_A = length(tlA), sites_A = length(unique(sref[tlA])), lost_B = length(ref) - length(tlB),
                              nref_B_1_median = median(nr[, i1][okb[, i1]]), nref_B_2_median = median(nr[, i2][okb[, i2]]),
                              nref_A_1_median = median(na_[, i1][oka[, i1]]), nref_A_2_median = median(na_[, i2][oka[, i2]]),
                              pairs_B_min = NA_real_, pairs_B_median = NA_real_, pairs_B_max = NA_real_, stringsAsFactors = FALSE)
    }
  }
  # planted group size per test (pre-specification point 5)
  m <- vapply(tests, function(t) { ns <- length(unique(t$site_ref[t$tlB])); min(M_MAX, 2L * as.integer(floor(0.9 * ns / 10))) }, 0L)
  if (any(m < M_MIN)) stop(sprintf("Planted group size below %d for: %s. A decision is needed before the controls.", M_MIN, paste(names(m)[m < M_MIN], collapse = ", ")))
  list(inp = inp, info = info, ctx12 = ctx12, tests = tests, m = m, counts = if (keep_n) do.call(rbind, cnt) else NULL)
}

# ---- identity guard on real data: W from the protein-adjusted matrix equals W from the unadjusted matrix wherever it is defined ----
identity13 <- function(S) {
  A <- S$inp$A; info <- S$info; out <- list()
  t <- S$tests$TvN
  Da <- A[t$ref, S$inp$tc, drop = FALSE] - A[t$ref, S$inp$nc, drop = FALSE]
  wa <- wcentre(Da, t$site_ref)$W[t$tlB, , drop = FALSE]
  out[[1]] <- c(test = "TvN_B", cmp_identity(wa, t$WB))
  for (nm in c("EGFR", "C4_vs_rest_cc")) {
    t <- S$tests[[nm]]; cols <- c(t$cx$g1, t$cx$g2)
    wa <- wcentre(A[t$ref, cols, drop = FALSE], t$site_ref)$W[t$tlB, , drop = FALSE]
    out[[length(out) + 1L]] <- c(test = paste0(nm, "_B"), cmp_identity(wa, t$WB))
    waA <- wcentre(A[, cols, drop = FALSE], info$site_id)$W[t$rowsA, , drop = FALSE]
    out[[length(out) + 1L]] <- c(test = paste0(nm, "_A"), cmp_identity(waA, t$WA))
  }
  D <- as.data.frame(do.call(rbind, out), stringsAsFactors = FALSE)
  D
}
cmp_identity <- function(wa, wu) {
  da <- !is.na(wa)
  if (any(da & is.na(wu))) stop("Identity guard: a within-site value exists from the adjusted matrix but not from the unadjusted matrix.")
  if (sum(da) == 0L) stop("Identity guard: no cell to compare.")
  mx <- max(abs(wa[da] - wu[da]))
  if (mx > TOL13) stop(sprintf("Identity guard FAILED: largest difference %.3g (> %.0e).", mx, TOL13))
  c(cells_compared = sum(da), share_of_unadj_cells = round(sum(da) / sum(!is.na(wu)), 4), max_abs_diff = signif(mx, 3))
}

# ---- capable sets (moderated se of the real W test <= SE_CAP; only se is used). TvN: positions in the tested set; subgroups: global rows ----
caps13 <- function(S) {
  caps <- list(); tab <- list()
  for (nm in TESTS13) {
    t <- S$tests[[nm]]
    se <- if (t$kind == "paired") test_TOST(t$WB)$se else fit_unpaired(t$WB, t$cx$des)$se
    ok <- !is.na(se) & se <= SE_CAP
    caps[[nm]] <- if (t$kind == "paired") which(ok) else t$rowsB[ok]
    q <- quantile(se, c(0.05, 0.5, 0.95), na.rm = TRUE)
    tab[[nm]] <- data.frame(test = nm, n_tested_B = nrow(t$WB), se_q05 = q[[1]], se_median = q[[2]], se_q95 = q[[3]], n_capable = sum(ok),
                            capable_sites = length(unique(t$site_ref[t$tlB][ok])), m = S$m[[nm]], stringsAsFactors = FALSE)
  }
  list(caps = caps, table = do.call(rbind, tab))
}

# ---- planting: zero group from the capable set, four shift groups, every glycoform at a different site ----
plant_w <- function(site_t, cap_t, m) {
  cz <- cap_t[sample.int(length(cap_t))]
  cz <- cz[!duplicated(site_t[cz])]
  zero <- head(cz, m)
  pool <- which(!(site_t %in% site_t[zero]))
  pool <- pool[sample.int(length(pool))]
  pool <- pool[!duplicated(site_t[pool])]
  if (length(pool) < length(E_SHIFTS) * m) stop(sprintf("plant_w: %d distinct sites left, %d needed.", length(pool), length(E_SHIFTS) * m))
  pick <- pool[seq_len(length(E_SHIFTS) * m)]
  grp  <- unname(split(pick, rep(seq_along(E_SHIFTS), each = m)))
  dirs <- lapply(seq_along(E_SHIFTS), function(k) sample(rep(c(1, -1), m / 2)))
  list(zero = zero, grp = grp, dirs = dirs)
}

# ---- scoring of one repeat (pre-specification point 5) ----
score_w <- function(lab, site_t, pg) {
  grp <- pg$grp; dirs <- pg$dirs; zero <- pg$zero
  called <- lab %in% CHG
  out <- c(n_tested = length(lab), n_zero = length(zero), m = length(grp[[1]]))
  grps <- c(list(zero), grp)
  for (k in seq_along(grps)) {
    l <- lab[grps[[k]]]
    out[paste0("eq_",  E_GROUP_NAMES[k])] <- mean(l %in% "Equivalent")
    out[paste0("chg_", E_GROUP_NAMES[k])] <- mean(l %in% CHG)
    out[paste0("inc_", E_GROUP_NAMES[k])] <- mean(l %in% "Inconclusive")
  }
  k58 <- match(0.58, E_SHIFTS); k10 <- match(1.0, E_SHIFTS)
  for (k in c(k58, k10)) {
    want <- ifelse(dirs[[k]] > 0, "Changed_up", "Changed_down")
    out[paste0("rec_", E_GROUP_NAMES[k + 1L])] <- mean(lab[grp[[k]]] == want)
  }
  true_idx <- c(grp[[k58]], grp[[k10]])
  pdir  <- setNames(c(dirs[[k58]], dirs[[k10]]), site_t[true_idx])
  spill <- setdiff(which(site_t %in% site_t[true_idx]), true_idx)
  n_true <- sum(called[true_idx]); n_false <- sum(called[-c(true_idx, spill)])
  out["n_true_calls"] <- n_true; out["n_false_calls"] <- n_false
  out["obs_fdr"] <- if (n_true + n_false == 0) 0 else n_false / (n_true + n_false)
  out["n_spill_rows"] <- length(spill); out["n_spill_calls"] <- sum(called[spill])
  sc <- spill[called[spill]]
  out["spill_opposite_share"] <- if (length(sc) == 0L) NA_real_ else mean(ifelse(lab[sc] == "Changed_up", 1, -1) == -unname(pdir[site_t[sc]]))
  nullr <- which(!(site_t %in% site_t[unlist(grp)]))
  out["chg_null"] <- mean(called[nullr]); out["eq_null"] <- mean(lab[nullr] %in% "Equivalent")
  out
}

# ---- control T-W, one repeat: swap inside pairs (sign flip of the whole pair), plant on the raw pair differences, recompute W, test_TOST ----
one_TW <- function(t, cap_t, m, seed) {
  set.seed(seed)
  D <- sweep(t$Dref, 2, sample(c(-1, 1), ncol(t$Dref), replace = TRUE), "*")
  st <- t$site_ref[t$tlB]
  pg <- plant_w(st, cap_t, m)
  for (k in seq_along(E_SHIFTS)) { idx <- t$tlB[pg$grp[[k]]]; D[idx, ] <- D[idx, , drop = FALSE] + pg$dirs[[k]] * E_SHIFTS[k] }   # row i gets dirs[i]
  W <- wcentre(D, t$site_ref)$W[t$tlB, , drop = FALSE]
  stopifnot(identical(is.na(W), is.na(t$WB)))
  score_w(lab3(test_TOST(W)), st, pg)
}

# ---- control F-W, one repeat: tumour labels shuffled inside the real analysis set, D3 filter and reference re-applied, plant on raw group-1 values, recompute W ----
one_FW <- function(S, cx, cap_rows, m, seed) {
  set.seed(seed)
  perm <- sample(cx$set_idx)
  g1 <- perm[seq_len(cx$n1)]; g2 <- perm[cx$n1 + seq_len(cx$n2)]
  i1 <- seq_len(cx$n1); i2 <- cx$n1 + seq_len(cx$n2)
  ref <- which(pass_group(S$inp$obsU, g1) & pass_group(S$inp$obsU, g2))
  X <- S$inp$U[ref, c(g1, g2), drop = FALSE]
  sr <- S$info$site_id[ref]
  ow <- !is.na(wcentre(X, sr)$W)
  tl <- which(pass_group(ow, i1) & pass_group(ow, i2))
  st <- sr[tl]
  pg <- plant_w(st, which(ref[tl] %in% cap_rows), m)
  for (k in seq_along(E_SHIFTS)) { idx <- tl[pg$grp[[k]]]; X[idx, i1] <- X[idx, i1, drop = FALSE] + pg$dirs[[k]] * E_SHIFTS[k] }
  W <- wcentre(X, sr)$W[tl, , drop = FALSE]
  stopifnot(identical(!is.na(W), ow[tl, , drop = FALSE]))     # ow = value present (fixed 2026-10-27: first version compared is.na with !is.na)
  score_w(label_all(fit_unpaired(W, make_design(cx$cov, g1, g2, cx$model))), st, pg)
}

# ---- W0: a shift of +-1.0 added to every reference glycoform at 200 random tested sites must leave W unchanged ----
w0_sites <- function(sites) { p <- sites[sample.int(length(sites), min(W0_N_SITES, length(sites)))]; setNames(sample(rep(c(1, -1), length.out = length(p))), p) }
one_W0T <- function(t, seed) {
  set.seed(seed)
  D <- sweep(t$Dref, 2, sample(c(-1, 1), ncol(t$Dref), replace = TRUE), "*")
  dsh <- w0_sites(unique(t$site_ref[t$tlB]))
  hit <- which(t$site_ref %in% names(dsh))
  D2 <- D; D2[hit, ] <- D2[hit, , drop = FALSE] + unname(dsh[t$site_ref[hit]])
  w1 <- wcentre(D, t$site_ref)$W; w2 <- wcentre(D2, t$site_ref)$W
  stopifnot(identical(is.na(w1), is.na(w2)))
  max(abs(w1 - w2), na.rm = TRUE)
}
one_W0F <- function(S, cx, seed) {
  set.seed(seed)
  perm <- sample(cx$set_idx)
  g1 <- perm[seq_len(cx$n1)]; g2 <- perm[cx$n1 + seq_len(cx$n2)]; i1 <- seq_len(cx$n1)
  ref <- which(pass_group(S$inp$obsU, g1) & pass_group(S$inp$obsU, g2))
  X <- S$inp$U[ref, c(g1, g2), drop = FALSE]; sr <- S$info$site_id[ref]
  dsh <- w0_sites(unique(sr))
  hit <- which(sr %in% names(dsh))
  X2 <- X; X2[hit, i1] <- X2[hit, i1, drop = FALSE] + unname(dsh[sr[hit]])
  w1 <- wcentre(X, sr)$W; w2 <- wcentre(X2, sr)$W
  stopifnot(identical(is.na(w1), is.na(w2)))
  max(abs(w1 - w2), na.rm = TRUE)
}

judge13 <- function(tab, test, n_cap_real, w0max) {
  jE <- judge_E(tab, median(tab[, "n_zero"]))
  data.frame(test = test, m = median(tab[, "m"]), n_tested_median = median(tab[, "n_tested"]), n_capable_real = n_cap_real,
             n_zero_median = median(tab[, "n_zero"]), rec_s1.00 = median(tab[, "rec_s1.00"]), rec_s0.58 = median(tab[, "rec_s0.58"]),
             obs_fdr = median(tab[, "obs_fdr"]), power_pass = median(tab[, "rec_s1.00"]) >= P3_MIN_RECOVERY && median(tab[, "obs_fdr"]) <= P3_MAX_FDR,
             null_max = max(tab[, "chg_null"]), null_pass = all(tab[, "chg_null"] <= NULL_MAX),
             E1 = jE$E1, e1_max = jE$e1_max, E2 = jE$E2, e2_median = jE$e2_median,
             spill_calls_median = median(tab[, "n_spill_calls"]), spill_opposite_median = suppressWarnings(median(tab[, "spill_opposite_share"], na.rm = TRUE)),
             w0_max_diff = w0max, w0_pass = w0max < TOL13, verdict = verdict_text(jE), stringsAsFactors = FALSE)
}

run_controls13 <- function(S, caps, set, run) {
  tag <- sprintf("set%s_%s", set$name, run); V <- list(); R <- list(); t0 <- Sys.time()
  t <- S$tests$TvN
  tab <- do.call(rbind, lapply(seq_len(N_REP), function(r) one_TW(t, caps$TvN, S$m[["TvN"]], tw_seed(set$T, r))))
  w0 <- max(vapply(seq_len(N_W0), function(r) one_W0T(t, w0t_seed(set$T, r)), 0))
  V[[1]] <- judge13(tab, "TvN", length(caps$TvN), w0)
  R[[1]] <- data.frame(test = "TvN", rep_no = seq_len(N_REP), seed = tw_seed(set$T, seq_len(N_REP)), tab, check.names = FALSE)
  cat(sprintf("  [%s] TvN done (%.1f min)\n", tag, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  for (nm in CMP13) {
    cx <- S$tests[[nm]]$cx; k <- cx$k13
    tab <- do.call(rbind, lapply(seq_len(N_REP), function(r) one_FW(S, cx, caps[[nm]], S$m[[nm]], fw_seed(set$F, r, k))))
    w0 <- max(vapply(seq_len(N_W0), function(r) one_W0F(S, cx, w0f_seed(set$F, r, k)), 0))
    V[[length(V) + 1L]] <- judge13(tab, nm, length(caps[[nm]]), w0)
    R[[length(R) + 1L]] <- data.frame(test = nm, rep_no = seq_len(N_REP), seed = fw_seed(set$F, seq_len(N_REP), k), tab, check.names = FALSE)
    cat(sprintf("  [%s] %s done (%.1f min)\n", tag, nm, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  Vd <- do.call(rbind, V); Rd <- do.call(rbind, R); rownames(Vd) <- NULL; rownames(Rd) <- NULL
  vf <- file.path(TB13, sprintf("13_W_verdict_%s.tsv", tag)); rf <- file.path(TB13, sprintf("13_W_repeats_%s.tsv", tag))
  write.table(Vd, vf, sep = "\t", quote = FALSE, row.names = FALSE); write.table(Rd, rf, sep = "\t", quote = FALSE, row.names = FALSE)
  list(verdict = Vd, files = c(vf, rf))
}

# decisions: set A run1 decides power, null, E1, E2 (applied to references B and A); run2 or set B differing -> borderline, labels unchanged
decide13 <- function(V1, V2, VB) {
  same <- function(a, b) identical(as.logical(a), as.logical(b))
  D <- do.call(rbind, lapply(V1$test, function(t) {
    r1 <- V1[V1$test == t, ]; r2 <- V2[V2$test == t, ]; rB <- VB[VB$test == t, ]
    stopifnot(nrow(r1) == 1L, nrow(r2) == 1L, nrow(rB) == 1L)
    data.frame(test = t, power_pass = r1$power_pass, null_pass = r1$null_pass, E1 = r1$E1, E2 = r1$E2,
               w0_pass = r1$w0_pass && r2$w0_pass && rB$w0_pass, rec_s1.00_A = r1$rec_s1.00, rec_s1.00_B = rB$rec_s1.00, obs_fdr_A = r1$obs_fdr,
               null_max_A = r1$null_max, e2_median = r1$e2_median, n_zero_median = r1$n_zero_median, verdict_E = r1$verdict,
               borderline = !(same(r2$power_pass, r1$power_pass) && same(rB$power_pass, r1$power_pass) && same(r2$null_pass, r1$null_pass) &&
                              same(rB$null_pass, r1$null_pass) && same(rB$E1, r1$E1) && same(rB$E2, r1$E2)),
               stringsAsFactors = FALSE)
  }))
  rownames(D) <- NULL
  D
}

final13 <- function(raw, d) {
  out <- raw; ok <- raw != "Not_tested_design"
  if (any(ok)) out[ok] <- final_label_F(raw[ok], d$power_pass, d$E1, d$E2)
  if (isFALSE(d$null_pass)) { ch <- raw %in% CHG; out[ch] <- paste0(raw[ch], "_null_failed") }
  stopifnot(all(out %in% FIN13))
  out
}

# ---- synthetic checks (no real values) ----
synthetic13 <- function() {
  set.seed(13L)
  sizes <- c(1, 2, 2, 3, 3, 4, 5, 6, 8, 10, 1, 2, 3, 4, 6)
  site <- rep(paste0("s", seq_along(sizes)), sizes); n <- length(site); J <- 12L
  X <- matrix(rnorm(n * J), n) + rep(rnorm(length(sizes), 0, 2), sizes)
  X[sample(length(X), round(0.4 * length(X)))] <- NA
  ref <- runif(n) < 0.7
  w <- wcentre(X, site, ref, keep_n = TRUE); ws <- slow_w(X, site, ref)
  da <- max(abs(w$W - ws), na.rm = TRUE)
  cat(sprintf("(a) wcentre against a slow loop (60 rows, 15 sites, 40%% missing, 70%% reference): largest difference %.2e; same missing pattern %s; defined cells %d\n",
              da, identical(is.na(w$W), is.na(ws)), sum(!is.na(ws))))
  stopifnot(identical(is.na(w$W), is.na(ws)), da < 1e-12, sum(!is.na(ws)) > 100)
  C <- matrix(rnorm(length(sizes) * J, 0, 3), length(sizes))[match(site, unique(site)), ]
  w2 <- wcentre(X + C, site, ref)
  db <- max(abs(w2$W - w$W), na.rm = TRUE)
  cat(sprintf("(b) a different shift added to every glycoform of each site in each sample: largest change of W %.2e (must be < 1e-12)\n", db))
  stopifnot(identical(is.na(w2$W), is.na(w$W)), db < 1e-12)
  i <- which(site == "s10" & ref)[1]; stopifnot(!is.na(i)); X3 <- X; X3[i, ] <- X3[i, ] + 1
  dl <- wcentre(X3, site, ref)$W - w$W
  own <- dl[i, !is.na(w$W[i, ])]
  oth <- setdiff(which(site == "s10"), i); exp_o <- matrix(0, length(oth), J)
  for (a in seq_along(oth)) for (j in seq_len(J)) if (!is.na(X[i, j]) && !is.na(w$W[oth[a], j])) exp_o[a, j] <- -1 / w$n_ref[oth[a], j]
  got_o <- dl[oth, , drop = FALSE]; got_o[is.na(got_o)] <- 0
  rest <- dl[site != "s10", ]
  dc <- max(abs(own - 1), abs(got_o - exp_o), abs(rest[!is.na(rest)]))
  cat(sprintf("(c) +1.0 planted on one reference glycoform: own W +1, others at the site -1/n_ref, other sites 0; largest deviation %.2e\n", dc))
  stopifnot(length(own) > 0L, dc < 1e-12, any(exp_o != 0))
  cat(sprintf("(d) sites with one glycoform give no value: %s\n", all(is.na(w$W[site %in% c("s1", "s11"), ]))))
  stopifnot(all(is.na(w$W[site %in% c("s1", "s11"), ])))
  st <- sample(paste0("q", 1:300), 2000, replace = TRUE); cap <- sample(2000, 400)
  pg <- plant_w(st, cap, 50L); al <- c(pg$zero, unlist(pg$grp))
  ok_e <- !anyDuplicated(st[al]) && all(pg$zero %in% cap) && length(pg$zero) == 50L && all(lengths(pg$grp) == 50L) && all(vapply(pg$dirs, sum, 0) == 0)
  cat(sprintf("(e) planting: 250 glycoforms at 250 different sites, zero group from the capable set, half up and half down: %s\n", ok_e))
  stopifnot(ok_e)
  lab <- rep("Inconclusive", 2000); k10 <- match(1.0, E_SHIFTS)
  lab[pg$grp[[k10]]] <- ifelse(pg$dirs[[k10]] > 0, "Changed_up", "Changed_down")
  sp <- NA_integer_
  for (a in seq_along(pg$grp[[k10]])) { r <- pg$grp[[k10]][a]; f <- setdiff(which(st == st[r]), al)
    if (length(f)) { sp <- f[1]; lab[sp] <- ifelse(pg$dirs[[k10]][a] > 0, "Changed_down", "Changed_up"); break } }
  nul <- which(!(st %in% st[unlist(pg$grp)])); lab[nul[1:5]] <- "Changed_up"
  sc <- score_w(lab, st, pg)
  ok_f <- !is.na(sp) && sc[["rec_s1.00"]] == 1 && abs(sc[["obs_fdr"]] - 5 / 55) < 1e-12 && sc[["n_spill_calls"]] == 1 && sc[["spill_opposite_share"]] == 1 &&
          abs(sc[["chg_null"]] - 5 / length(nul)) < 1e-12 && sc[["rec_s0.58"]] == 0
  cat(sprintf("(f) scoring: recovery 1.0 = %.2f, observed FDR = %.4f (expected %.4f), spill-over calls %d (opposite share %.2f), null share %.4f: %s\n",
              sc[["rec_s1.00"]], sc[["obs_fdr"]], 5 / 55, as.integer(sc[["n_spill_calls"]]), sc[["spill_opposite_share"]], sc[["chg_null"]], ok_f))
  stopifnot(ok_f)
  invisible(TRUE)
}

# ---- protein-adjusted reference results (scripts 04 and 05), for the descriptive comparison ----
adj_reference <- function(S, verbose = TRUE) {
  out <- list()
  for (nm in TESTS13) {
    f <- if (nm == "TvN") TVN04_FILE else SG05_FILE(nm)
    x <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(REF_COLS %in% names(x))) stop("Header check failed for ", basename(f))
    row <- match(x$id, S$info$id); if (anyNA(row)) stop("Unknown glycoform id in ", basename(f))
    keep <- !is.na(x$p_adj)
    out[[nm]] <- list(res = data.frame(logFC = x$logFC_adj[keep], p = x$p_adj[keep]), raw = x$label_raw_adj[keep], rows = row[keep])
    if (verbose) cat("read", basename(f), "md5", unname(tools::md5sum(f)), "; rows with an adjusted test", sum(keep), "\n")
  }
  out
}

obsn <- function(W, t) {
  if (t$kind == "paired") list(n1 = rowSums(!is.na(W)), n2 = rep(NA_integer_, nrow(W)))
  else list(n1 = rowSums(!is.na(W[, seq_len(t$cx$n1), drop = FALSE])), n2 = rowSums(!is.na(W[, t$cx$n1 + seq_len(t$cx$n2), drop = FALSE])))
}

# ---- real results (pre-specification points 4 and 7); labels fixed by the decisions file ----
real13 <- function(S, dec, adj, tag, verbose = TRUE) {
  info <- S$info; files <- character(); summ <- list(); sites <- list(); cross <- list(); traits <- list(); store <- list()
  wf <- function(x, stem) { f <- file.path(TB13, sprintf("13_W_%s_%s.tsv", stem, tag)); write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE); f }
  for (nm in TESTS13) {
    t <- S$tests[[nm]]; d <- dec[dec$test == nm, ]; stopifnot(nrow(d) == 1L)
    if (t$kind == "paired") { rB <- test_TOST(t$WB); rA <- test_TOST(t$WA); rawB <- lab3(rB); rawA <- lab3(rA)
    } else { rB <- fit_unpaired(t$WB, t$cx$des); rA <- fit_unpaired(t$WA, t$cx$des); rawB <- label_all(rB); rawA <- label_all(rA) }
    finB <- final13(rawB, d); finA <- final13(rawA, d)
    store[[nm]] <- list(rB = rB, rawB = rawB, rowsB = t$rowsB, finB = finB)
    allr <- sort(union(t$rowsB, t$rowsA)); mB <- match(allr, t$rowsB); mA <- match(allr, t$rowsA)
    nb <- obsn(t$WB, t); na_ <- obsn(t$WA, t); ry <- adj[[nm]]; mY <- match(allr, ry$rows)
    gt <- data.frame(id = info$id[allr], site_id = info$site_id[allr], gene = info$gene[allr], site = info$site[allr], glycan = info$glycan[allr],
                     gclass = info$gclass[allr], n_hexnac = info$n_hexnac[allr], n_fuc = info$n_fuc[allr], n_sia = info$n_sia[allr], has_protein = info$has_protein[allr],
                     n1_B = nb$n1[mB], n2_B = nb$n2[mB], logFC_B = rB$logFC[mB], se_B = rB$se[mB], p_B = rB$p[mB], fdr_B = rB$fdr[mB], fdr_tost_B = rB$fdr_tost[mB],
                     label_raw_B = rawB[mB], label_B = finB[mB],
                     n1_A = na_$n1[mA], n2_A = na_$n2[mA], logFC_A = rA$logFC[mA], se_A = rA$se[mA], p_A = rA$p[mA], fdr_A = rA$fdr[mA], fdr_tost_A = rA$fdr_tost[mA],
                     label_raw_A = rawA[mA], label_A = finA[mA],
                     logFC_protadj = ry$res$logFC[mY], label_raw_protadj = ry$raw[mY], stringsAsFactors = FALSE)
    files <- c(files, wf(gt, paste0("glyco_", nm)))
    for (rf in c("B", "A")) {
      fin <- if (rf == "B") finB else finA
      cn <- table(factor(fin, levels = FIN13))
      summ[[length(summ) + 1L]] <- data.frame(test = nm, reference = rf, tested = length(fin), as.list(setNames(as.integer(cn), paste0("n_", names(cn)))),
                                              power_pass = d$power_pass, null_pass = d$null_pass, E1 = d$E1, E2 = d$E2, borderline = d$borderline,
                                              check.names = FALSE, stringsAsFactors = FALSE)
    }
    okB <- rawB != "Not_tested_design"
    if (nm %in% c("TvN", CMP_PRIMARY)) { s <- site_table(rB[okB, , drop = FALSE], rawB[okB], t$rowsB[okB], info); s$test <- nm; sites[[nm]] <- s }
    cross[[length(cross) + 1L]] <- data.frame(test = nm, X = "W_B", Y = "protein_adjusted", cross_summary(rB, rawB, t$rowsB, ry$res, ry$raw, ry$rows), stringsAsFactors = FALSE)
    cross[[length(cross) + 1L]] <- data.frame(test = nm, X = "W_A", Y = "protein_adjusted", cross_summary(rA, rawA, t$rowsA, ry$res, ry$raw, ry$rows), stringsAsFactors = FALSE)
    cross[[length(cross) + 1L]] <- data.frame(test = nm, X = "W_B", Y = "W_A", cross_summary(rB, rawB, t$rowsB, rA, rawA, t$rowsA), stringsAsFactors = FALSE)
    for (ft in c("gclass", "fuc_bin", "sia_bin", "hexnac_bin")) {
      tb <- as.data.frame(table(level = info[[ft]][t$rowsB][okB], label = finB[okB]), stringsAsFactors = FALSE)
      traits[[length(traits) + 1L]] <- data.frame(test = nm, feature = ft, tb, stringsAsFactors = FALSE)
    }
  }
  for (p in CMP_PRIMARY) {
    a <- store[[p]]; b <- store[[paste0(p, "_cc")]]
    cross[[length(cross) + 1L]] <- data.frame(test = p, X = "W_B_main", Y = "W_B_sens", cross_summary(a$rB, a$rawB, a$rowsB, b$rB, b$rawB, b$rowsB), stringsAsFactors = FALSE)
  }
  SU <- do.call(rbind, summ); CR <- do.call(rbind, cross); ST <- do.call(rbind, sites); TR <- do.call(rbind, traits)
  rownames(SU) <- rownames(CR) <- rownames(ST) <- rownames(TR) <- NULL
  files <- c(files, wf(SU, "summary"), wf(CR, "cross"), wf(ST, "site_B"), wf(TR, "traits_B"))
  if (verbose) {
    cat("\n--- Final label counts per test and reference (B = primary, A = looser) ---\n"); print(SU, row.names = FALSE)
    cat("\n--- Comparisons on glycoforms tested in both (raw labels): W against protein-adjusted (scripts 04 and 05), B against A, main against sensitivity ---\n")
    print(format(CR, digits = 3), row.names = FALSE)
    cat("\n--- Sites (reference B): tested, with a Changed glycoform, Simes FDR < 0.05 ---\n")
    print(do.call(rbind, lapply(split(ST, ST$test), function(s) data.frame(test = s$test[1], sites = nrow(s), with_changed = sum(s$n_changed > 0),
                                                                          simes_fdr_05 = sum(s$simes_fdr < 0.05)))), row.names = FALSE)
    cat("\n--- Tumour vs normal, reference B, final labels by glycan class and by HexNAc count ---\n")
    print(table(class = info$gclass[S$tests$TvN$rowsB], label = store$TvN$finB))
    print(table(hexnac = info$hexnac_bin[S$tests$TvN$rowsB], label = store$TvN$finB))
  }
  list(files = files, SU = SU)
}
# ---- END OF SglyLUAD_13_helpers.R ----
