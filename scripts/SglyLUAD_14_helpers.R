# SglyLUAD_14_helpers.R  (part of script 14; sourced at the start of every section of SglyLUAD_14_step_map.R)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_14_step_map.R (fixed 2026-10-27, decisions 1A to 5A).
# SglyLUAD_13_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_05_helpers.R, which sources SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there).
# Finished scripts are never modified. Added after the primary analysis: nothing here changes a B or C label.

ROOT14 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H13_MD5_14 <- "ca589b96646e8f53f98513dfd3d242fc"
if (unname(tools::md5sum(file.path(ROOT14, "scripts/SglyLUAD_13_helpers.R"))) != H13_MD5_14) stop("SglyLUAD_13_helpers.R md5 differs from the expected value. Stopping.")
source(file.path(ROOT14, "scripts/SglyLUAD_13_helpers.R"))   # gives wcentre, glycan_counts, cmp_identity, final13, CHG, FIN13, TOL13, M_MAX, M_MIN and, through 05/04/03:
                                                    # load_inputs, md5_check_02, test_TOST, lab3, judge_E, verdict_text, synthetic_checks, PROC, N_REP, E_SHIFTS,
                                                    # E_GROUP_NAMES, N_E_GROUP, SE_CAP, MIN_N, MIN_FRAC, DELTA, MIN_CAPABLE, P3_MIN_RECOVERY, P3_MAX_FDR, NULL_MAX

TB14 <- file.path(ROOT14, "results/tables")
RNA_FILE14 <- file.path(ROOT14, "data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149/LUAD_P_RNAseq_gene_RSEM_coding_UQ_1500_log2_GPNB_cleaned.tsv")

# ---- step types (pre-specification point 2, decision 1A): composition difference product minus precursor (dN, dH, dF, dS) ----
STEP_TYPES <- rbind(F  = c(0L, 0L, 1L, 0L),     # add one fucose
                    S  = c(0L, 0L, 0L, 1L),     # add one sialic acid
                    H  = c(0L, 1L, 0L, 0L),     # add one hexose
                    N  = c(1L, 0L, 0L, 0L),     # add one HexNAc
                    HN = c(1L, 1L, 0L, 0L))     # add one LacNAc unit (HexNAc + hexose): branching / antenna extension
colnames(STEP_TYPES) <- c("dN", "dH", "dF", "dS")
TYPES14 <- rownames(STEP_TYPES)

MIN_SITES_SCORE <- 5L                 # a site-balanced score needs at least this many sites in that pair or sample
HOLM_CUT   <- 0.05                    # type level: Holm over the five types
TT_CONDS   <- data.frame(cond = c("none", "F0.16", "F0.32", "S0.16", "S0.32"), planted = c("none", "F", "F", "S", "S"),
                         delta = c(0, 0.16, 0.32, 0.16, 0.32), stringsAsFactors = FALSE)
TT_REC_MIN   <- 0.80                  # type-level control: F and S found as shift up at delta 0.32 in >= 80% of repeats
TT_FALSE_MAX <- 0.05                  # type-level control: share of non-planted type x repeat cells with a shift label
ENZ_FUC <- "FUT8"; ENZ_SIA <- c("ST6GAL1", "ST3GAL4")
ENZ_P <- 0.05; ENZ_P_SIA <- 0.025; ENZ_MIN_N <- 20L
ENZ_REPORT <- list(F01 = c("ST6GAL1", "ST3GAL4"), F = "FUT8", S = c("FUT8", "ST3GAL6", "ST3GAL1", "ST3GAL2"), H = c("B4GALT1", "B4GALT2", "B4GALT3"),
                   N = c("MGAT1", "MGAT2", "MGAT3", "MGAT4A", "MGAT4B", "MGAT5"), HN = c("MGAT4A", "MGAT4B", "MGAT5", "B4GALT1"))
ENZ_TVN <- c("FUT8", "ST6GAL1", "ST3GAL4", "ST3GAL6", "MGAT5", "B4GALT1")

# ---- seeds (pre-specification point 7) ----
SETS14 <- list(A = list(name = "A", S = 23300000L, T = 23400000L),   # set A run twice (run1, run2)
               B = list(name = "B", S = 23500000L, T = 23600000L))   # set B run once
EARLIER14 <- c(20261021L, 20261022L, seq(20300000L, 23200000L, by = 100000L))
ss_seed <- function(base, r) as.integer(base + r)
check_seeds14 <- function() {
  a <- c(ss_seed(SETS14$A$S, seq_len(N_REP)), ss_seed(SETS14$A$T, seq_len(N_REP)))
  b <- c(ss_seed(SETS14$B$S, seq_len(N_REP)), ss_seed(SETS14$B$T, seq_len(N_REP)))
  earlier <- as.vector(outer(EARLIER14, 0:99999, "+"))
  bases <- c(SETS14$A$S, SETS14$A$T, SETS14$B$S, SETS14$B$T)
  dd <- abs(outer(bases, bases, "-")); diag(dd) <- Inf
  stopifnot(!anyDuplicated(a), !anyDuplicated(b), !any(a %in% b), !any(c(a, b) %in% earlier), !(1L %in% c(a, b)),
            min(dd) >= 100000L, min(bases) - max(EARLIER14) >= 100000L)
  length(a) + length(b)
}

# ---- compositions and steps ----
parse_comp <- function(glycan) {
  rx <- "^N([0-9]+)H([0-9]+)F([0-9]+)S([0-9]+)G([0-9]+)$"
  stopifnot(all(grepl(rx, glycan)))
  if (any(as.integer(sub(rx, "\\5", glycan)) != 0L)) stop("A glycan has G > 0; the step rule assumes G = 0 (fixed in script 4). Stopping.")
  data.frame(N = as.integer(sub(rx, "\\1", glycan)), H = as.integer(sub(rx, "\\2", glycan)),
             F = as.integer(sub(rx, "\\3", glycan)), S = as.integer(sub(rx, "\\4", glycan)))
}
# all steps among the given glycoforms: p, q = positions in the given vectors (precursor, product); prec, prod = idx of those positions
build_steps <- function(glycan, site, idx = seq_along(glycan)) {
  cm <- parse_comp(glycan)
  key <- paste(site, cm$N, cm$H, cm$F, cm$S, sep = "|")
  if (anyDuplicated(key)) stop("Two glycoforms share site and composition. Stopping.")
  out <- list()
  for (tp in TYPES14) {
    d <- STEP_TYPES[tp, ]
    j <- match(paste(site, cm$N + d[["dN"]], cm$H + d[["dH"]], cm$F + d[["dF"]], cm$S + d[["dS"]], sep = "|"), key)
    i <- which(!is.na(j))
    out[[tp]] <- data.frame(type = rep(tp, length(i)), p = i, q = j[i], prec = idx[i], prod = idx[j[i]], site_id = site[i],
                            from = glycan[i], to = glycan[j[i]], from_N = cm$N[i], from_F = cm$F[i], from_S = cm$S[i], stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, out); rownames(out) <- NULL
  out
}
slow_steps <- function(glycan, site) {                  # synthetic check only
  cm <- parse_comp(glycan); res <- character(0)
  for (i in seq_along(glycan)) for (j in seq_along(glycan)) if (i != j && site[i] == site[j]) {
    d <- c(cm$N[j] - cm$N[i], cm$H[j] - cm$H[i], cm$F[j] - cm$F[i], cm$S[j] - cm$S[i])
    for (tp in TYPES14) if (all(d == STEP_TYPES[tp, ])) res <- c(res, paste(tp, i, j))
  }
  sort(res)
}
# step values: product minus precursor, rows named by step id
step_mat <- function(X, ST, pcol = "p", qcol = "q") {
  M <- X[ST[[qcol]], , drop = FALSE] - X[ST[[pcol]], , drop = FALSE]
  rownames(M) <- ST$step_id
  M
}

# ---- site-balanced mean per column: mean over sites of the mean of that site's measured rows (pre-specification point 3) ----
sbal <- function(M, site, min_sites = MIN_SITES_SCORE) {
  if (nrow(M) == 0L) return(list(v = rep(NA_real_, ncol(M)), nsite = rep(0L, ncol(M))))
  ok <- !is.na(M); Z <- M; Z[!ok] <- 0
  sid <- match(site, unique(site))
  Ssum <- rowsum(Z, sid, reorder = TRUE); Sn <- rowsum(ok + 0, sid, reorder = TRUE)
  Sm <- Ssum / Sn; Sm[Sn == 0] <- NA
  nsite <- colSums(Sn > 0)
  v <- colMeans(Sm, na.rm = TRUE); v[is.nan(v) | nsite < min_sites] <- NA
  list(v = unname(v), nsite = unname(as.integer(nsite)))
}
slow_sbal <- function(M, site, min_sites = MIN_SITES_SCORE) {     # synthetic check only
  vapply(seq_len(ncol(M)), function(j) {
    m <- tapply(M[, j], site, function(z) if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE))
    if (sum(!is.na(m)) < min_sites) NA_real_ else mean(m, na.rm = TRUE)
  }, 0)
}
score_sets <- function(ST) setNames(lapply(TYPES14, function(tp) which(ST$type == tp)), TYPES14)
sub_sets <- function(ST) list(F_from_F0 = which(ST$type == "F" & ST$from_F == 0L), F_from_F1 = which(ST$type == "F" & ST$from_F == 1L),
                              F_from_F2plus = which(ST$type == "F" & ST$from_F >= 2L), S_from_S0 = which(ST$type == "S" & ST$from_S == 0L),
                              S_from_S1 = which(ST$type == "S" & ST$from_S == 1L), S_from_S2plus = which(ST$type == "S" & ST$from_S >= 2L))
pair_scores <- function(M, ST, sets) {
  out <- sapply(sets, function(i) sbal(M[i, , drop = FALSE], ST$site_id[i])$v)
  if (!is.matrix(out)) out <- matrix(out, nrow = ncol(M), dimnames = list(NULL, names(sets)))
  out
}

# ---- type-level test (pre-specification point 3, decision 2A) ----
hl_est <- function(x) { w <- outer(x, x, "+") / 2; stats::median(w[upper.tri(w, diag = TRUE)]) }   # Hodges-Lehmann pseudomedian
type_test <- function(x, ci = FALSE) {
  x <- x[!is.na(x)]
  if (length(x) < MIN_N) return(c(n = length(x), hl = NA_real_, lo = NA_real_, hi = NA_real_, mean = NA_real_, p = NA_real_, p_tost = NA_real_))
  w   <- suppressWarnings(stats::wilcox.test(x, mu = 0, exact = FALSE, conf.int = ci))
  plo <- suppressWarnings(stats::wilcox.test(x, mu = -DELTA, alternative = "greater", exact = FALSE))$p.value
  phi <- suppressWarnings(stats::wilcox.test(x, mu =  DELTA, alternative = "less",    exact = FALSE))$p.value
  c(n = length(x), hl = hl_est(x), lo = if (ci) w$conf.int[1] else NA_real_, hi = if (ci) w$conf.int[2] else NA_real_,
    mean = mean(x), p = w$p.value, p_tost = max(plo, phi))
}
type_label <- function(tab) {
  ph <- stats::p.adjust(tab$p, "holm"); th <- stats::p.adjust(tab$p_tost, "holm")
  sh <- !is.na(ph) & ph < HOLM_CUT; eq <- !is.na(th) & th < HOLM_CUT
  dir <- ifelse(!is.na(tab$hl) & tab$hl > 0, "up", "down")
  tab$p_holm <- ph; tab$p_tost_holm <- th
  tab$label <- ifelse(sh & eq, paste0("Small_shift_", dir), ifelse(sh, paste0("Shift_", dir), ifelse(eq, "Equivalent", "Inconclusive")))
  tab
}
type_table <- function(M, ST, ci = FALSE) {
  sc <- pair_scores(M, ST, score_sets(ST))
  tab <- as.data.frame(t(sapply(TYPES14, function(tp) type_test(sc[, tp], ci))))
  tab <- data.frame(type = TYPES14, tab, stringsAsFactors = FALSE, row.names = NULL)
  type_label(tab)
}
SHIFT_LAB <- c("Shift_up", "Shift_down", "Small_shift_up", "Small_shift_down")

# ---- setup: inputs, guards, steps among the glycoforms passing the saved tumour vs normal filter; counts only (no value printed) ----
setup14 <- function() {
  md5_check_02()
  inp <- load_inputs(); info <- inp$info
  stopifnot(all(c("id", "site_id", "glycan", "gene", "site", "gclass") %in% names(info)))
  rU <- inp$rU
  D <- inp$U[rU, inp$tc, drop = FALSE] - inp$U[rU, inp$nc, drop = FALSE]             # pair differences, tumour minus normal (unadjusted)
  siteD <- info$site_id[rU]
  cmpD <- parse_comp(info$glycan[rU])
  all_st <- build_steps(info$glycan[rU], siteD, rU)
  all_st$step_id <- paste0(info$id[all_st$prec], ">", all_st$to)
  stopifnot(!anyDuplicated(all_st$step_id))
  SDall <- step_mat(D, all_st)
  minp <- max(MIN_N, ceiling(MIN_FRAC * ncol(D)))
  all_st$n_pairs <- rowSums(!is.na(SDall))
  tl <- which(all_st$n_pairs >= minp)
  ST <- all_st[tl, ]; rownames(ST) <- NULL
  SD <- SDall[tl, , drop = FALSE]
  gpos <- sort(unique(c(ST$p, ST$q)))
  ns <- length(unique(siteD[gpos]))
  m <- min(M_MAX, 2L * as.integer(floor(0.9 * ns / 10)))
  if (m < M_MIN) stop(sprintf("Planted group size %d below %d. A decision is needed before the controls.", m, M_MIN))
  cnt <- do.call(rbind, lapply(TYPES14, function(tp) {
    a <- all_st$type == tp; b <- ST$type == tp
    data.frame(type = tp, steps_built = sum(a), sites_built = length(unique(all_st$site_id[a])), steps_tested = sum(b),
               sites_tested = length(unique(ST$site_id[b])), pairs_min = if (any(b)) min(ST$n_pairs[b]) else NA,
               pairs_median = if (any(b)) stats::median(ST$n_pairs[b]) else NA, stringsAsFactors = FALSE)
  }))
  sub <- sapply(sub_sets(ST), length)
  list(inp = inp, info = info, rU = rU, D = D, siteD = siteD, cmpD = cmpD, all_st = all_st, ST = ST, SD = SD, minp = minp, m = m,
       n_sites_steps = ns, n_glyco_steps = length(gpos), counts = cnt, sub_counts = sub)
}

# ---- identity guard on real data: steps from the protein-adjusted matrix equal steps from the unadjusted matrix wherever defined ----
identity14 <- function(S) {
  A <- S$inp$A
  DA <- A[S$rU, S$inp$tc, drop = FALSE] - A[S$rU, S$inp$nc, drop = FALSE]
  r1 <- cmp_identity(step_mat(DA, S$ST), S$SD)
  r2 <- cmp_identity(step_mat(A, S$ST, "prec", "prod"), step_mat(S$inp$U, S$ST, "prec", "prod"))
  data.frame(check = c("pair_steps", "sample_steps"), rbind(r1, r2), row.names = NULL)
}

# ---- capable set: moderated se of the real step test <= SE_CAP (only se is used) ----
caps14 <- function(S) {
  se <- test_TOST(S$SD)$se
  ok <- !is.na(se) & se <= SE_CAP
  q <- stats::quantile(se, c(0.05, 0.5, 0.95), na.rm = TRUE)
  list(cap = which(ok), table = data.frame(n_tested = nrow(S$SD), se_q05 = q[[1]], se_median = q[[2]], se_q95 = q[[3]], n_capable = sum(ok),
                                           capable_sites = length(unique(S$ST$site_id[ok])), m = S$m))
}

# ---- step-level control (pre-specification point 5a): swap inside pairs, plant on raw glycoform values, recompute steps ----
plant_s <- function(S, cap, m) {
  gpos <- sort(unique(c(S$ST$p, S$ST$q)))
  pool <- gpos[sample.int(length(gpos))]
  pool <- pool[!duplicated(S$siteD[pool])]                               # one planted glycoform per site
  need <- length(E_SHIFTS) * m
  if (length(pool) < need) stop(sprintf("plant_s: %d distinct sites, %d needed.", length(pool), need))
  pick <- pool[seq_len(need)]
  grp  <- unname(split(pick, rep(seq_along(E_SHIFTS), each = m)))
  dirs <- lapply(seq_along(E_SHIFTS), function(k) sample(rep(c(1, -1), m / 2)))
  tr <- numeric(nrow(S$ST)); gk <- integer(nrow(S$ST))
  for (k in seq_along(E_SHIFTS)) {
    sh <- dirs[[k]] * E_SHIFTS[k]
    iq <- match(S$ST$q, grp[[k]]); a <- !is.na(iq)
    ip <- match(S$ST$p, grp[[k]]); b <- !is.na(ip)
    stopifnot(!any(a & b), !any(gk[a | b] != 0L))
    tr[a] <- sh[iq[a]]; tr[b] <- -sh[ip[b]]; gk[a | b] <- k
  }
  psites <- unique(S$siteD[pick])
  zc <- cap[!(S$ST$site_id[cap] %in% psites)]
  zero <- if (length(zc) > N_E_GROUP) zc[sample.int(length(zc), N_E_GROUP)] else zc
  list(pick = pick, grp = grp, dirs = dirs, tr = tr, gk = gk, zero = zero)
}
score_s <- function(lab, pg) {
  called <- lab %in% CHG; gk <- pg$gk; tr <- pg$tr
  out <- c(n_tested = length(lab), n_zero = length(pg$zero), m = length(pg$grp[[1]]))
  out["eq_s0.00"] <- mean(lab[pg$zero] == "Equivalent"); out["chg_s0.00"] <- mean(lab[pg$zero] %in% CHG); out["inc_s0.00"] <- mean(lab[pg$zero] == "Inconclusive")
  for (k in seq_along(E_SHIFTS)) {
    i <- which(gk == k); nm <- E_GROUP_NAMES[k + 1L]
    out[paste0("nsteps_", nm)] <- length(i)
    out[paste0("eq_", nm)] <- mean(lab[i] == "Equivalent"); out[paste0("chg_", nm)] <- mean(lab[i] %in% CHG); out[paste0("inc_", nm)] <- mean(lab[i] == "Inconclusive")
  }
  kt <- match(c(0.58, 1.0), E_SHIFTS)
  for (k in kt) { i <- which(gk == k); out[paste0("rec_", E_GROUP_NAMES[k + 1L])] <- mean(lab[i] == ifelse(tr[i] > 0, "Changed_up", "Changed_down")) }
  true <- gk %in% kt
  n_true <- sum(called & true); n_false <- sum(called & !true)
  out["n_true_calls"] <- n_true; out["n_false_calls"] <- n_false
  out["obs_fdr"] <- if (n_true + n_false == 0) 0 else n_false / (n_true + n_false)
  out["wrong_dir_planted"] <- sum(lab[true] == ifelse(tr[true] > 0, "Changed_down", "Changed_up"))
  out["chg_null"] <- mean(called[gk == 0L]); out["eq_null"] <- mean(lab[gk == 0L] == "Equivalent")
  out
}
one_TS <- function(S, cap, m, seed) {
  set.seed(seed)
  D <- sweep(S$D, 2, sample(c(-1, 1), ncol(S$D), replace = TRUE), "*")
  pg <- plant_s(S, cap, m)
  for (k in seq_along(E_SHIFTS)) { g <- pg$grp[[k]]; D[g, ] <- D[g, , drop = FALSE] + pg$dirs[[k]] * E_SHIFTS[k] }   # row i of group k gets dirs[[k]][i]
  SDp <- step_mat(D, S$ST)
  stopifnot(identical(is.na(SDp), is.na(S$SD)))                           # both are missing-value matrices
  score_s(lab3(test_TOST(SDp)), pg)
}
judge_s <- function(tab, n_cap_real) {
  jE <- judge_E(tab, stats::median(tab[, "n_zero"]))
  data.frame(m = stats::median(tab[, "m"]), n_tested = stats::median(tab[, "n_tested"]), n_capable_real = n_cap_real, n_zero_median = stats::median(tab[, "n_zero"]),
             nsteps_s1.00 = stats::median(tab[, "nsteps_s1.00"]), rec_s1.00 = stats::median(tab[, "rec_s1.00"]), rec_s0.58 = stats::median(tab[, "rec_s0.58"]),
             obs_fdr = stats::median(tab[, "obs_fdr"]), power_pass = stats::median(tab[, "rec_s1.00"]) >= P3_MIN_RECOVERY && stats::median(tab[, "obs_fdr"]) <= P3_MAX_FDR,
             null_max = max(tab[, "chg_null"]), null_pass = all(tab[, "chg_null"] <= NULL_MAX), wrong_dir_max = max(tab[, "wrong_dir_planted"]),
             E1 = jE$E1, e1_max = jE$e1_max, E2 = jE$E2, e2_median = jE$e2_median, eq_s0.32 = stats::median(tab[, "eq_s0.32"]),
             verdict = verdict_text(jE), stringsAsFactors = FALSE)
}

# ---- type-level control (pre-specification point 5b): swap inside pairs, add delta x (fucose or sialic acid count) to every glycoform, recompute ----
one_TT <- function(S, seed) {
  set.seed(seed)
  D <- sweep(S$D, 2, sample(c(-1, 1), ncol(S$D), replace = TRUE), "*")
  out <- vector("list", nrow(TT_CONDS))
  for (i in seq_len(nrow(TT_CONDS))) {
    cnt <- switch(TT_CONDS$planted[i], none = 0, F = S$cmpD$F, S = S$cmpD$S)
    tb <- type_table(step_mat(D + cnt * TT_CONDS$delta[i], S$ST), S$ST, ci = FALSE)     # cnt has one value per row of D (recycled down each column)
    out[[i]] <- data.frame(cond = TT_CONDS$cond[i], planted = TT_CONDS$planted[i], type = tb$type, hl = tb$hl, p_holm = tb$p_holm,
                           p_tost_holm = tb$p_tost_holm, label = tb$label, stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
judge_tt <- function(R) {
  up <- c("Shift_up", "Small_shift_up")
  rec <- function(cn, tp) mean(R$label[R$cond == cn & R$type == tp] %in% up)
  nonp <- R$type != R$planted
  data.frame(rec_F0.32 = rec("F0.32", "F"), rec_S0.32 = rec("S0.32", "S"), rec_F0.16 = rec("F0.16", "F"), rec_S0.16 = rec("S0.16", "S"),
             false_shift = mean(R$label[nonp] %in% SHIFT_LAB), false_shift_none = mean(R$label[R$cond == "none"] %in% SHIFT_LAB),
             eq_none = mean(R$label[R$cond == "none"] == "Equivalent"),
             eq_planted_0.32 = mean(R$label[R$cond %in% c("F0.32", "S0.32") & R$type == R$planted] == "Equivalent"),
             tt_power_pass = rec("F0.32", "F") >= TT_REC_MIN && rec("S0.32", "S") >= TT_REC_MIN,
             tt_null_pass = mean(R$label[nonp] %in% SHIFT_LAB) <= TT_FALSE_MAX, stringsAsFactors = FALSE)
}

run_controls14 <- function(S, cap, set, run) {
  tag <- sprintf("set%s_%s", set$name, run); t0 <- Sys.time()
  tab <- do.call(rbind, lapply(seq_len(N_REP), function(r) one_TS(S, cap, S$m, ss_seed(set$S, r))))
  Vs <- judge_s(tab, length(cap))
  Rs <- data.frame(rep_no = seq_len(N_REP), seed = ss_seed(set$S, seq_len(N_REP)), tab, check.names = FALSE)
  cat(sprintf("  [%s] step-level control done (%.1f min)\n", tag, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  Rt <- do.call(rbind, lapply(seq_len(N_REP), function(r) data.frame(rep_no = r, seed = ss_seed(set$T, r), one_TT(S, ss_seed(set$T, r)), stringsAsFactors = FALSE)))
  Vt <- judge_tt(Rt)
  cat(sprintf("  [%s] type-level control done (%.1f min)\n", tag, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  f <- file.path(TB14, sprintf(c("14_S_verdict_%s.tsv", "14_S_repeats_%s.tsv", "14_T_verdict_%s.tsv", "14_T_repeats_%s.tsv"), tag))
  write.table(Vs, f[1], sep = "\t", quote = FALSE, row.names = FALSE); write.table(Rs, f[2], sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(Vt, f[3], sep = "\t", quote = FALSE, row.names = FALSE); write.table(Rt, f[4], sep = "\t", quote = FALSE, row.names = FALSE)
  list(vs = Vs, vt = Vt, files = f)
}
# set A run1 decides; run2 must be byte-identical; set B differing -> borderline (labels unchanged)
decide14 <- function(c1, c2, cB) {
  same <- function(a, b) identical(as.logical(a), as.logical(b))
  s1 <- c1$vs; s2 <- c2$vs; sB <- cB$vs; t1 <- c1$vt; t2 <- c2$vt; tB <- cB$vt
  data.frame(power_pass = s1$power_pass, null_pass = s1$null_pass, E1 = s1$E1, E2 = s1$E2, verdict_E = s1$verdict,
             rec_s1.00_A = s1$rec_s1.00, rec_s1.00_B = sB$rec_s1.00, obs_fdr_A = s1$obs_fdr, null_max_A = s1$null_max, e2_median_A = s1$e2_median,
             tt_power_pass = t1$tt_power_pass, tt_null_pass = t1$tt_null_pass, rec_F0.32_A = t1$rec_F0.32, rec_S0.32_A = t1$rec_S0.32,
             rec_F0.32_B = tB$rec_F0.32, rec_S0.32_B = tB$rec_S0.32, false_shift_A = t1$false_shift,
             borderline = !(same(s2$power_pass, s1$power_pass) && same(sB$power_pass, s1$power_pass) && same(sB$null_pass, s1$null_pass) &&
                            same(sB$E1, s1$E1) && same(sB$E2, s1$E2) && same(t2$tt_power_pass, t1$tt_power_pass) &&
                            same(tB$tt_power_pass, t1$tt_power_pass) && same(tB$tt_null_pass, t1$tt_null_pass)),
             stringsAsFactors = FALSE)
}
final_type <- function(lab, d) {
  out <- lab
  if (isFALSE(d$tt_power_pass)) out[lab == "Inconclusive"] <- "Inconclusive_test_not_sensitive"
  if (isFALSE(d$tt_null_pass)) { k <- lab %in% SHIFT_LAB; out[k] <- paste0(lab[k], "_null_failed") }
  out
}

# ---- enzyme positive control (pre-specification point 4, decision 3A) ----
sample_scores <- function(S) {
  st <- S$inp$st
  X <- step_mat(S$inp$U, S$ST, "prec", "prod")                          # step value in every sample (211 columns)
  sets <- c(score_sets(S$ST), list(F01 = which(S$ST$type == "F" & S$ST$from_F == 0L)))
  out <- data.frame(key = st$key, type = st$type, participant = st$participant, stringsAsFactors = FALSE)
  for (nm in names(sets)) {
    i <- sets[[nm]]; r <- sbal(X[i, , drop = FALSE], S$ST$site_id[i])
    out[[paste0("score_", nm)]] <- r$v; out[[paste0("nsites_", nm)]] <- r$nsite
  }
  out
}
read_rna14 <- function(genes, keys) {
  L <- sub("\r$", "", readLines(RNA_FILE14))
  hdr <- strsplit(L[1], "\t", fixed = TRUE)[[1]]
  g <- sub("\t.*$", "", L[-1])
  M <- matrix(NA_real_, length(genes), length(keys), dimnames = list(genes, keys))
  for (gg in genes) {
    w <- which(g == gg)
    if (length(w) > 1L) stop("RNA gene row repeated: ", gg)
    if (length(w) == 1L) {
      v <- strsplit(L[w + 1L], "\t", fixed = TRUE)[[1]]
      x <- suppressWarnings(as.numeric(v[-1])); names(x) <- hdr[-1]
      M[gg, ] <- x[keys]
    }
  }
  list(M = M, n_cols_matched = sum(keys %in% hdr[-1]), md5 = unname(tools::md5sum(RNA_FILE14)))
}
spear1 <- function(x, y) {
  ok <- !is.na(x) & !is.na(y); n <- sum(ok)
  if (n < ENZ_MIN_N) return(c(n = n, rho = NA_real_, p_greater = NA_real_))
  ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", alternative = "greater", exact = FALSE))
  c(n = n, rho = unname(ct$estimate), p_greater = ct$p.value)
}
rank_all <- function(x, P) {                                           # Spearman of one score with every protein row (rows measured in >= 50% and >= 20 samples)
  ok <- !is.na(x); x <- x[ok]; P <- P[, ok, drop = FALSE]
  keep <- which(rowSums(!is.na(P)) >= max(ENZ_MIN_N, ceiling(0.5 * length(x))))
  rho <- vapply(keep, function(i) { y <- P[i, ]; o <- !is.na(y); suppressWarnings(stats::cor(x[o], y[o], method = "spearman")) }, 0)
  data.frame(gene = rownames(P)[keep], rho = rho, stringsAsFactors = FALSE)
}
pos_of <- function(R, g) { r <- R$rho[R$gene == g]; if (length(r) != 1L || is.na(r)) return(c(rank = NA, n = sum(!is.na(R$rho)), pct = NA))
  k <- sum(R$rho > r, na.rm = TRUE) + 1; n <- sum(!is.na(R$rho)); c(rank = k, n = n, pct = round(100 * k / n, 2)) }
pcor_purity <- function(x, y, pur) {
  ok <- !is.na(x) & !is.na(y) & !is.na(pur)
  if (sum(ok) < ENZ_MIN_N) return(c(n = sum(ok), partial_rho = NA_real_))
  rp <- rank(pur[ok])
  c(n = sum(ok), partial_rho = stats::cor(stats::resid(stats::lm(rank(x[ok]) ~ rp)), stats::resid(stats::lm(rank(y[ok]) ~ rp))))
}
enzyme14 <- function(S) {
  st <- S$inp$st
  sc <- sample_scores(S)
  pf <- file.path(PROC, "02_protein_centred.rds")
  cat("02_protein_centred.rds md5:", unname(tools::md5sum(pf)), "(printed; no recorded value)\n")
  pmc <- readRDS(pf)
  stopifnot(is.matrix(pmc), !is.null(rownames(pmc)), identical(colnames(pmc), st$key))
  genes <- unique(c(ENZ_FUC, ENZ_SIA, unlist(ENZ_REPORT), ENZ_TVN))
  if (!all(c(ENZ_FUC, ENZ_SIA) %in% rownames(pmc))) stop("FUT8, ST6GAL1 or ST3GAL4 has no row in the protein file. Stopping.")
  gp <- intersect(genes, rownames(pmc))
  if (any(rownames(pmc) %in% gp & duplicated(rownames(pmc)))) stop("An enzyme gene has more than one protein row. Stopping.")
  cat("Enzyme genes not in the protein file (report rows skipped):", paste(setdiff(genes, gp), collapse = ", "), "\n")
  for (g in gp) sc[[paste0("prot_", g)]] <- unname(pmc[g, ])
  rn <- read_rna14(c(ENZ_FUC, ENZ_SIA), st$key)
  cat("RNA file md5:", rn$md5, "(printed; no recorded value); sample columns matched:", rn$n_cols_matched, "of", nrow(st), "\n")
  for (g in rownames(rn$M)) sc[[paste0("rna_", g)]] <- unname(rn$M[g, ])
  cat("Samples with a score (T / N): F01", sum(!is.na(sc$score_F01) & st$type == "T"), "/", sum(!is.na(sc$score_F01) & st$type == "N"),
      "; S", sum(!is.na(sc$score_S) & st$type == "T"), "/", sum(!is.na(sc$score_S) & st$type == "N"), "\n")
  rows <- list()
  add <- function(score, gene, src, judged, cut) {
    col <- paste0(src, "_", gene)
    if (!col %in% names(sc)) return(invisible(NULL))
    for (grp in c("T", "N")) {
      k <- st$type == grp; r <- spear1(sc[[paste0("score_", score)]][k], sc[[col]][k])
      rows[[length(rows) + 1L]] <<- data.frame(score = score, gene = gene, source = src, group = grp, n = r[["n"]], rho = r[["rho"]], p_greater = r[["p_greater"]],
                                               judged = judged, p_cut = cut, pass = !is.na(r[["rho"]]) && r[["rho"]] > 0 && r[["p_greater"]] < cut, stringsAsFactors = FALSE)
    }
  }
  add("F01", "FUT8", "prot", TRUE, ENZ_P); add("S", "ST6GAL1", "prot", TRUE, ENZ_P_SIA); add("S", "ST3GAL4", "prot", TRUE, ENZ_P_SIA)
  for (s in names(ENZ_REPORT)) for (g in ENZ_REPORT[[s]]) add(s, g, "prot", FALSE, ENZ_P)
  add("F01", "FUT8", "rna", FALSE, ENZ_P); add("S", "ST6GAL1", "rna", FALSE, ENZ_P); add("S", "ST3GAL4", "rna", FALSE, ENZ_P)
  C <- do.call(rbind, rows)
  jt <- function(sco, g) C[C$score == sco & C$gene == g & C$source == "prot", ]
  status <- function(x) if (nrow(x) != 2L || any(x$n < ENZ_MIN_N)) "untested" else if (all(x$pass)) "PASSED" else "FAILED"
  fut8 <- status(jt("F01", "FUT8"))
  s1 <- status(jt("S", "ST6GAL1")); s2 <- status(jt("S", "ST3GAL4"))
  sia <- if (s1 == "PASSED" || s2 == "PASSED") "PASSED" else if (s1 == "untested" && s2 == "untested") "untested" else "FAILED"
  # report only: partial correlation with purity (tumours), rank among all proteins, top 10 proteins, tumour vs normal of the enzyme proteins
  pur <- suppressWarnings(as.numeric(st$purity)); kT <- st$type == "T"
  Pp <- do.call(rbind, lapply(list(c("F01", "FUT8"), c("S", "ST6GAL1"), c("S", "ST3GAL4")), function(z)
    data.frame(score = z[1], gene = z[2], t(pcor_purity(sc[[paste0("score_", z[1])]][kT], sc[[paste0("prot_", z[2])]][kT], pur[kT])))))
  Rk <- list(); Tp <- list()
  for (s in c("F01", "S")) for (grp in c("T", "N")) {
    k <- st$type == grp
    R <- rank_all(sc[[paste0("score_", s)]][k], pmc[, k, drop = FALSE])
    for (g in if (s == "F01") c("FUT8", "ST6GAL1", "ST3GAL4") else c("ST6GAL1", "ST3GAL4", "FUT8"))
      Rk[[length(Rk) + 1L]] <- data.frame(score = s, group = grp, gene = g, t(pos_of(R, g)), stringsAsFactors = FALSE)
    o <- order(-R$rho)[1:10]
    Tp[[length(Tp) + 1L]] <- data.frame(score = s, group = grp, rank = 1:10, gene = R$gene[o], rho = round(R$rho[o], 3), stringsAsFactors = FALSE)
  }
  tc <- S$inp$tc; nc <- S$inp$nc
  Tv <- do.call(rbind, lapply(intersect(ENZ_TVN, rownames(pmc)), function(g) {
    x <- pmc[g, tc] - pmc[g, nc]; x <- x[!is.na(x)]
    if (length(x) < ENZ_MIN_N) return(data.frame(gene = g, n_pairs = length(x), hl = NA, p = NA))
    data.frame(gene = g, n_pairs = length(x), hl = hl_est(x), p = suppressWarnings(stats::wilcox.test(x, exact = FALSE))$p.value)
  }))
  list(scores = sc, cor = C, partial = Pp, rank = do.call(rbind, Rk), top = do.call(rbind, Tp), tvn = Tv, fut8 = fut8, sia = sia,
       sia_genes = c(ST6GAL1 = s1, ST3GAL4 = s2))
}

# ---- real result (section 3) ----
real14 <- function(S, d, tag, write = TRUE, dir = TB14) {
  ST <- S$ST; info <- S$info
  r <- test_TOST(S$SD); raw <- lab3(r); fin <- final13(raw, d)
  steps <- data.frame(step_id = ST$step_id, site_id = ST$site_id, gene = info$gene[ST$prec], site = info$site[ST$prec], type = ST$type,
                      from = ST$from, to = ST$to, from_id = info$id[ST$prec], to_id = info$id[ST$prod], n_pairs = ST$n_pairs,
                      logFC = r$logFC, se = r$se, p = r$p, fdr = r$fdr, p_tost = r$p_tost, fdr_tost = r$fdr_tost, label_raw = raw, label = fin,
                      stringsAsFactors = FALSE)
  cnt <- function(i) c(n_steps = length(i), n_sites = length(unique(ST$site_id[i])), Changed_up = sum(fin[i] == "Changed_up"),
                       Changed_down = sum(fin[i] == "Changed_down"), Equivalent = sum(fin[i] == "Equivalent"), Inconclusive = sum(grepl("^Inconclusive", fin[i])),
                       other = sum(!(fin[i] %in% c("Changed_up", "Changed_down", "Equivalent")) & !grepl("^Inconclusive", fin[i])))
  tt <- type_table(S$SD, ST, ci = TRUE)
  tt$label_final <- final_type(tt$label, d)
  tt <- data.frame(tt, t(sapply(score_sets(ST), cnt)), row_kind = "type (judged)", stringsAsFactors = FALSE)
  ss <- sub_sets(ST); sc <- pair_scores(S$SD, ST, ss)
  sb <- do.call(rbind, lapply(names(ss), function(nm) data.frame(type = nm, t(type_test(sc[, nm], ci = TRUE)), p_holm = NA, p_tost_holm = NA, label = "descriptive",
                                                                 label_final = "descriptive", t(cnt(ss[[nm]])), row_kind = "subset (descriptive)", stringsAsFactors = FALSE)))
  types <- rbind(tt, sb)
  ek <- paste(ST$type, ST$from, ST$to, sep = "|")
  edges <- do.call(rbind, lapply(split(seq_len(nrow(ST)), ek), function(i)
    data.frame(type = ST$type[i[1]], from = ST$from[i[1]], to = ST$to[i[1]], n_sites = length(i), median_logFC = stats::median(r$logFC[i]),
               Changed_up = sum(fin[i] == "Changed_up"), Changed_down = sum(fin[i] == "Changed_down"), Equivalent = sum(fin[i] == "Equivalent"), stringsAsFactors = FALSE)))
  rownames(edges) <- NULL; edges <- edges[order(edges$type, -edges$n_sites, edges$from), ]
  gl <- c(ST$from, ST$to); sg <- c(ST$site_id, ST$site_id); ug <- sort(unique(gl)); cm <- parse_comp(ug)
  nodes <- data.frame(glycan = ug, cm, n_sites = vapply(ug, function(g) length(unique(sg[gl == g])), 0L), stringsAsFactors = FALSE, row.names = NULL)
  sites <- do.call(rbind, lapply(split(seq_len(nrow(ST)), ST$site_id), function(i)
    data.frame(site_id = ST$site_id[i[1]], gene = info$gene[ST$prec[i[1]]], site = info$site[ST$prec[i[1]]], n_steps = length(i),
               Changed_up = sum(fin[i] == "Changed_up"), Changed_down = sum(fin[i] == "Changed_down"),
               types_changed = paste(sort(unique(ST$type[i][fin[i] %in% c("Changed_up", "Changed_down")])), collapse = ","), stringsAsFactors = FALSE)))
  rownames(sites) <- NULL
  out <- list(steps = steps, types = types, edges = edges, nodes = nodes, sites = sites)
  files <- character(0)
  if (write) for (nm in names(out)) {
    f <- file.path(dir, sprintf("14_%s_%s.tsv", nm, tag)); write.table(out[[nm]], f, sep = "\t", quote = FALSE, row.names = FALSE); files <- c(files, f)
  }
  c(out, list(files = files))
}

# ---- synthetic checks (no real values; no limma needed) ----
synthetic14 <- function() {
  set.seed(14L)
  ns <- 12L; sizes <- c(3, 5, 7, 9, 4, 6, 8, 2, 5, 7, 6, 9)
  site <- rep(paste0("s", seq_len(ns)), sizes)
  gly <- sprintf("N%dH%dF%dS%dG0", sample(4:5, length(site), TRUE), sample(5:6, length(site), TRUE), sample(0:2, length(site), TRUE), sample(0:1, length(site), TRUE))
  keep <- !duplicated(paste(site, gly)); site <- site[keep]; gly <- gly[keep]; n <- length(gly)
  st <- build_steps(gly, site); st$step_id <- paste0(st$p, ">", st$q)
  # (a) step builder = slow loop
  a <- sort(paste(st$type, st$p, st$q)); b <- slow_steps(gly, site)
  if (!identical(a, b) || nrow(st) < 20L) stop("Synthetic check (a) failed: step builder differs from the slow loop.")
  # (b) a protein value per site and sample and a shift per sample cancel in every step
  X <- matrix(rnorm(n * 30), n); X[sample(length(X), 150)] <- NA
  prot <- matrix(rnorm(ns * 30), ns)[match(site, unique(site)), ]
  X2 <- X + prot + rep(rnorm(30), each = n)
  s1 <- step_mat(X, st); s2 <- step_mat(X2, st)
  if (!identical(is.na(s1), is.na(s2)) || max(abs(s1 - s2), na.rm = TRUE) > 1e-12) stop("Synthetic check (b) failed.")
  # (c) delta x fucose count moves +F steps by delta and every other step by 0
  Xf <- matrix(rnorm(n * 5), n); cm <- parse_comp(gly)
  dd <- step_mat(Xf + cm$F * 0.32, st) - step_mat(Xf, st)
  if (max(abs(dd[st$type == "F", ] - 0.32)) > 1e-12 || max(abs(dd[st$type != "F", ])) > 1e-12) stop("Synthetic check (c) failed.")
  # (d) site-balanced mean = slow loop
  M <- s1; if (max(abs(sbal(M, st$site_id, 3L)$v - slow_sbal(M, st$site_id, 3L)), na.rm = TRUE) > 1e-12 ||
               !identical(is.na(sbal(M, st$site_id, 3L)$v), is.na(slow_sbal(M, st$site_id, 3L)))) stop("Synthetic check (d) failed.")
  # (e) type labels: true 0 tight -> Equivalent; +0.6 -> Shift_up; spread 4 symmetric -> Inconclusive; -0.6 -> Shift_down; +0.12 tight -> Small_shift_up
  z <- abs(rnorm(50, 0, 4))
  xs <- list(rnorm(101, 0, 0.1), rnorm(101, 0.6, 0.2), c(z, -z, 0), rnorm(101, -0.6, 0.2), rnorm(101, 0.12, 0.1))
  tab <- data.frame(type = TYPES14, t(sapply(xs, type_test)), stringsAsFactors = FALSE)
  got <- type_label(tab)$label
  want <- c("Equivalent", "Shift_up", "Inconclusive", "Shift_down", "Small_shift_up")
  if (!identical(got, want)) stop("Synthetic check (e) failed: ", paste(got, collapse = ", "))
  # (f) planting on a glycoform moves its steps by +shift (as product) and -shift (as precursor); truth vector matches
  Sx <- list(ST = st, siteD = site, D = Xf)
  pg <- plant_s(Sx, seq_len(nrow(st)), 2L)
  D2 <- Xf; for (k in seq_along(E_SHIFTS)) { g <- pg$grp[[k]]; D2[g, ] <- D2[g, , drop = FALSE] + pg$dirs[[k]] * E_SHIFTS[k] }
  dlt <- step_mat(D2, st) - step_mat(Xf, st)
  if (max(abs(dlt - pg$tr)) > 1e-12 || sum(pg$gk > 0L) == 0L || any(duplicated(site[pg$pick]))) stop("Synthetic check (f) failed.")
  # (g) Hodges-Lehmann estimate equals wilcox.test's estimate (exact = FALSE, conf.int = TRUE) to 1e-3
  x <- rnorm(60, 0.3, 0.5)
  if (abs(hl_est(x) - unname(suppressWarnings(stats::wilcox.test(x, conf.int = TRUE, exact = FALSE))$estimate)) > 1e-3) stop("Synthetic check (g) failed.")
  invisible(TRUE)
}
# ---- END OF SglyLUAD_14_helpers.R ----
