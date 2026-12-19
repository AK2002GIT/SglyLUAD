# SglyLUAD_03_helpers.R  (part of script 03; sourced at the start of every section of SglyLUAD_03_controls_B.R)
# SglyLUAD. Written 2026-10-21.
# Constants and test functions fixed by the pre-specification block in SglyLUAD_03_controls_B.R (fixed 2026-10-21).
# Finished scripts are never modified; a fix would be saved as a new version and the old one archived in scripts/old.

ROOT <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
PROC <- file.path(ROOT, "data/processed")
SEED_MAIN <- 20261021L          # seed of the main run (run twice); other seed (run once) = SEED_ALT
SEED_ALT  <- 20261022L
N_REP     <- 20L                # repeats per control (decision 3A)
N_PLANT   <- 200L               # planted glycoforms, half up and half down
SHIFTS    <- c(strong = 1.0, weak = 0.58)      # log2 shift planted
FDR_CUT   <- 0.05               # Changed = FDR < FDR_CUT and |log2FC| >= LFC_CUT (D3)
LFC_CUT   <- 0.58
MIN_FRAC  <- 0.5                # D3 missing-value filter (same values as script 02)
MIN_N     <- 5L
P2_MAX_CALL      <- 0.05        # P2: every repeat must have at most this share of calls
P3_MIN_RECOVERY  <- 0.80        # P3/P4 strong level: median recovery at least this
P3_MAX_FDR       <- 0.10        # P3/P4 strong level: median observed FDR at most this
P4_SIZES <- rbind(EGFR = c(38, 72), KRAS = c(33, 77), C1_vs_rest = c(31, 79), C2_vs_rest = c(13, 97),
                  C3_vs_rest = c(30, 80), C4_vs_rest = c(36, 74), STK11 = c(20, 90), KEAP1 = c(12, 98),
                  Stage_I_vs_IIIII = c(46, 30))
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE)

# ---- inputs: everything is read from the saved 02_ files ----
load_inputs <- function() {
  st    <- readRDS(file.path(PROC, "02_sample_table.rds"))
  info  <- readRDS(file.path(PROC, "02_glyco_info.rds"))
  U     <- readRDS(file.path(PROC, "02_glyco_unadjusted.rds"))
  A     <- readRDS(file.path(PROC, "02_glyco_adjusted.rds"))
  flags <- readRDS(file.path(PROC, "02_filter_flags.rds"))
  stopifnot(identical(colnames(U), st$key), identical(colnames(A), st$key),
            identical(rownames(U), info$id), identical(rownames(A), info$id), identical(flags$id, info$id))
  tc <- which(st$type == "T" & st$has_pair)
  nc <- match(paste0(st$participant[tc], ".N"), st$key)
  stopifnot(!anyNA(nc), length(tc) == 101L, setequal(nc, which(st$type == "N" & st$has_pair)))
  rU <- which(flags$TvN__pass_unadj); rA <- which(flags$TvN__pass_adj)     # glycoforms tested in tumour vs normal
  list(st = st, info = info, U = U, A = A, flags = flags, tc = tc, nc = nc, tum = which(st$type == "T"),
       obsU = !is.na(U), obsA = !is.na(A),
       rU = rU, rA = rA,
       DU = U[rU, tc, drop = FALSE] - U[rU, nc, drop = FALSE],               # pair differences, tumour minus normal
       DA = A[rA, tc, drop = FALSE] - A[rA, nc, drop = FALSE])
}

# ---- D3 filter for one group: measured in >= MIN_FRAC of the group and >= MIN_N values ----
pass_group <- function(obs, g) { n <- rowSums(obs[, g, drop = FALSE]); n >= MIN_N & n >= MIN_FRAC * length(g) }

# ---- test T: paired, complete pairs only (decision 1A). D = pair differences; every row of D is tested. ----
test_T <- function(D) {
  fit <- limma::lmFit(D)                       # design = NULL = intercept only
  eb  <- limma::eBayes(fit)                    # defaults (printed in section 1 and guarded)
  p   <- eb$p.value[, 1]
  data.frame(logFC = unname(fit$coefficients[, 1]), p = unname(p), fdr = p.adjust(p, "BH"))
}

# ---- test S: unpaired two groups; X columns = n1 group-1 samples then n2 group-2 samples; coefficient = group1 - group2 ----
test_S <- function(X, n1, n2) {
  des <- cbind(base = rep(1, n1 + n2), g1_minus_g2 = c(rep(1, n1), rep(0, n2)))
  fit <- limma::lmFit(X, des)
  eb  <- limma::eBayes(fit)
  p   <- eb$p.value[, 2]
  data.frame(logFC = unname(fit$coefficients[, 2]), p = unname(p), fdr = p.adjust(p, "BH"))
}

# ---- D3 label: up / down / none (none = not Changed) ----
call_label <- function(res) ifelse(res$fdr < FDR_CUT & abs(res$logFC) >= LFC_CUT, ifelse(res$logFC > 0, "up", "down"), "none")

# ---- planted-change scoring: idx = planted rows, dir = +1 or -1 ----
plant_score <- function(res, idx, dir) {
  lab <- call_label(res); called <- lab != "none"
  rec <- mean(lab[idx] == ifelse(dir > 0, "up", "down"))             # recovered in the planted direction
  nc  <- sum(called)
  c(recovery = rec, obs_fdr = if (nc == 0) 0 else sum(called[-idx]) / nc, n_calls = nc)
}

# ---- P2: random swap of tumour/normal label inside each pair (= sign flip of that pair's difference) ----
one_P2 <- function(D, seed) {
  set.seed(seed)
  s <- sample(c(-1, 1), ncol(D), replace = TRUE)
  res <- test_T(sweep(D, 2, s, "*"))
  c(n_tested = nrow(res), call_rate = mean(call_label(res) != "none"), p05_rate = mean(res$p < 0.05))
}

# ---- P3: P2 swap, then a shift planted into N_PLANT random glycoforms (half up, half down) ----
one_P3 <- function(D, seed, shift) {
  set.seed(seed)
  s <- sample(c(-1, 1), ncol(D), replace = TRUE)
  D <- sweep(D, 2, s, "*")
  idx <- sample(nrow(D), N_PLANT)
  dir <- sample(rep(c(1, -1), N_PLANT / 2))
  D[idx, ] <- D[idx, , drop = FALSE] + dir * shift                  # dir recycles down the columns: row i gets dir[i]
  c(n_tested = nrow(D), plant_score(test_T(D), idx, dir))
}

# ---- P4: random tumour groups of the real sizes n1 and n2 drawn from all tumours, D3 filter re-applied, shift planted in group 1 ----
one_P4 <- function(M, OBS, tum, n1, n2, seed, shift) {
  set.seed(seed)
  pick <- sample(tum, n1 + n2)
  g1 <- pick[seq_len(n1)]; g2 <- pick[n1 + seq_len(n2)]
  keep <- which(pass_group(OBS, g1) & pass_group(OBS, g2))
  X <- M[keep, c(g1, g2), drop = FALSE]
  idx <- sample(length(keep), N_PLANT)
  dir <- sample(rep(c(1, -1), N_PLANT / 2))
  X[idx, seq_len(n1)] <- X[idx, seq_len(n1), drop = FALSE] + dir * shift
  c(n_tested = length(keep), plant_score(test_S(X, n1, n2), idx, dir))
}

# ---- judging rules (pre-specification points 5 to 7) ----
judge_P2 <- function(call_rate) all(call_rate <= P2_MAX_CALL)
judge_P3 <- function(recovery, obs_fdr) median(recovery) >= P3_MIN_RECOVERY & median(obs_fdr) <= P3_MAX_FDR
# ---- END OF SglyLUAD_03_helpers.R ----
