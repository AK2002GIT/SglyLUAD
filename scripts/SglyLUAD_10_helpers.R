# SglyLUAD_10_helpers.R  (part of script 10; sourced at the start of every section of SglyLUAD_10_data_checks.R)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_10_data_checks.R (fixed 2026-10-27,.
# Finished scripts are never modified; a fix would be saved as a new version and the old one archived in scripts/old.
# Base R only (no limma, no extra packages).

ROOT <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
PROC <- file.path(ROOT, "data/processed")
RAWD <- file.path(ROOT, "data/raw/LUAD_P_PDC000149/LUAD_P_PDC000149")
TBL  <- file.path(ROOT, "results/tables")
F_RAW <- "nglycoform-glycosite_matrix-log2_ratios-MD_norm.tsv"
F_CLN <- "LUAD_P_nglycoform-glycosite_matrix-log2_ratios-MD_norm_GPNB_cleaned.tsv"

# md5 of the five inputs (recorded at download; the shifts file md5 was first computed in script 10)
EXPECT_MD5 <- c(raw    = "450fbb651271c91ccf1b76297d9df4fa",
                clean  = "8387762b4cc1f450d870f381523f3afb",
                sample = "be5ab6e8e8e215f965e11589024049ad",
                groups = "46fbeffe912179e487a1a7cbd5270ac6",
                shifts = "cf8e4dfb2bb46e3d7d06108d990e0717")
N_ROWS <- 97963L; N_SAMPLES <- 211L; N_RAWSAMPLE <- 213L; N_PLEX <- 25L; N_PAIRS <- 101L; N_TUMOUR <- 110L
REPLICATES <- c("C3N-02587", "C3N-02379")          # participants with two raw tumour columns

# data check 1
TOL74 <- 1e-9                                      # agreement tolerance (values are stored with 15 to 20 digits)
MIN_BOTH74 <- 100L                                 # rows with both raw columns measured needed to tell the rules apart
CAND74 <- c("A_only", "B_only", "A_else_B", "B_else_A", "mean_avail", "mean_both", "linmean_avail", "linsum_avail", "max_avail", "min_avail")

# data check 2
N_NULL75 <- 200L; DELTA75 <- c(strong = 0.15, weak = 0.10); ALPHA <- 0.05

# data check 3
B_PERM <- 10000L; B_CTRL <- 1000L; N_REP76 <- 500L; SIZES76 <- c(12L, 38L)
MAIN_SIZES <- list(EGFR = c(38, 72), KRAS = c(33, 77), C1_vs_rest = c(31, 79), C2_vs_rest = c(13, 97), C3_vs_rest = c(30, 80), C4_vs_rest = c(36, 74),
                   STK11 = c(20, 90), KEAP1 = c(12, 98), Stage_I_vs_IIIII = c(46, 30), C1_vs_rest_no11LU = c(27, 79))   # group 1 / group 2 among tumours (analysis plan, script 02)

# seeds: two sets; each set has one base per role; bases at least 100,000 apart; set A run twice, set B once
SEED_SETS <- list(A = c(c75 = 21400000, p76 = 21500000, c76 = 21600000),
                  B = c(c75 = 21700000, p76 = 21800000, c76 = 21900000))
USED_BASES <- c(20261021, 20261022, 20300000, 20400000, 20500000, 20600000, 20700000, 20800000, 20900000, 21000000, 21100000, 21200000, 21300000)   # scripts 03 to 08
seed_c75 <- function(base, sc, r) base + 1000 * sc + r        # sc 1..3, r 1..N_NULL75
seed_p76 <- function(base, k)     base + 1000 * k             # k 1..20 (comparison number)
seed_c76 <- function(base, sc, r) base + 1000 * sc + r        # sc 1..6, r 1..N_REP76
seeds_of <- function(base_c75, base_p76, base_c76) {
  s1 <- as.vector(outer(1:3, 1:N_NULL75, function(sc, r) seed_c75(base_c75, sc, r)))
  s2 <- seed_p76(base_p76, 1:20)
  s3 <- as.vector(outer(1:6, 1:N_REP76, function(sc, r) seed_c76(base_c76, sc, r)))
  list(c75 = s1, p76 = s2, c76 = s3)
}
seed_overlap_check <- function(sets = SEED_SETS, used = USED_BASES) {
  bases <- unlist(lapply(sets, function(s) as.numeric(s)))
  if (anyDuplicated(bases) > 0 || any(diff(sort(bases)) < 100000)) stop("Seed bases are less than 100,000 apart.")
  allseeds <- lapply(sets, function(s) unlist(seeds_of(s[["c75"]], s[["p76"]], s[["c76"]])))
  if (anyDuplicated(unlist(allseeds)) > 0) stop("Seed overlap inside or between the seed sets.")
  for (b in used) if (any(unlist(allseeds) >= b & unlist(allseeds) < b + 100000)) stop("A seed falls in the range of an earlier seed base: ", b)
  if (max(unlist(allseeds)) >= 2^31 - 1) stop("A seed is too large for set.seed.")
  invisible(TRUE)
}

# ---------------------------------------------------------------- reading
read_header <- function(path) {
  h <- readLines(path, n = 1, warn = FALSE)
  strsplit(sub("\r$", "", h), "\t", fixed = TRUE)[[1]]
}
# raw sample columns look like <id>_<T|N>_<plex>, e.g. C3N-02587_T_03; the QC-fail pair (C3N-00545_T_F_09) and TOIR/pool columns do not match
raw_columns <- function(h) {
  pat <- "^(.+)_([TN])_([0-9]{2})$"
  ok <- grepl(pat, h)
  d <- data.frame(col = h[ok], id = sub(pat, "\\1", h[ok]), type = sub(pat, "\\2", h[ok]), plex = as.integer(sub(pat, "\\3", h[ok])), stringsAsFactors = FALSE)
  d$key <- paste0(d$id, ".", d$type)
  d
}
# reads the id column and the named numeric columns only (None, empty, NA, NaN = missing); stops if a token is not numeric (scan error)
read_mat <- function(path, keep_cols) {
  h <- read_header(path)
  if (anyDuplicated(h) > 0) stop("Duplicated column names in ", basename(path))
  if (h[1] != "Glycosite") stop("First column of ", basename(path), " is not Glycosite")
  if (!all(keep_cols %in% h)) stop("Columns missing in ", basename(path), ": ", paste(setdiff(keep_cols, h), collapse = ", "))
  cc <- rep("NULL", length(h)); cc[1] <- "character"; cc[h %in% keep_cols] <- "numeric"
  df <- read.delim(path, header = TRUE, sep = "\t", quote = "", comment.char = "", check.names = FALSE, colClasses = cc,
                   na.strings = c("None", "", "NA", "NaN"), stringsAsFactors = FALSE)
  m <- as.matrix(df[, -1, drop = FALSE]); rownames(m) <- df[[1]]
  m
}
md5_check <- function(paths, expect) {
  obs <- unname(tools::md5sum(paths))
  d <- data.frame(file = basename(paths), observed = obs, expected = unname(expect), match = obs == unname(expect), stringsAsFactors = FALSE)
  d
}
write_tsv10 <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# ---------------------------------------------------------------- data check 1
# A and B are the two raw tumour columns (A = the one that comes first in the raw file); cl is the cleaned column
cand74 <- function(A, B) {
  na <- is.na(A); nb <- is.na(B); n <- (!na) + (!nb)
  a0 <- ifelse(na, 0, A); b0 <- ifelse(nb, 0, B)
  mean_avail <- (a0 + b0) / n; mean_avail[n == 0] <- NA_real_
  lin <- (ifelse(na, 0, 2^A) + ifelse(nb, 0, 2^B))
  linmean <- log2(lin / n); linmean[n == 0] <- NA_real_
  linsum <- log2(lin); linsum[n == 0] <- NA_real_
  mx <- pmax(A, B, na.rm = TRUE); mn <- pmin(A, B, na.rm = TRUE)
  mean_both <- ifelse(n == 2, (A + B) / 2, NA_real_)
  out <- list(A_only = A, B_only = B, A_else_B = ifelse(na, B, A), B_else_A = ifelse(nb, A, B), mean_avail = mean_avail, mean_both = mean_both,
              linmean_avail = linmean, linsum_avail = linsum, max_avail = mx, min_avail = mn)
  out <- lapply(out, function(x) { x[is.nan(x)] <- NA_real_; as.numeric(x) })
  out[CAND74]
}
agree74 <- function(cl, A, B, tol = TOL74) {
  cs <- cand74(A, B)
  ev <- !is.na(A) | !is.na(B) | !is.na(cl); bothm <- !is.na(A) & !is.na(B)
  do.call(rbind, lapply(names(cs), function(nm) {
    x <- cs[[nm]]
    ok <- (is.na(x) == is.na(cl)); both <- !is.na(x) & !is.na(cl)
    ok[both] <- abs(x[both] - cl[both]) <= tol
    data.frame(candidate = nm, rows_eval = sum(ev), rows_agree = sum(ok & ev), rate = sum(ok & ev) / sum(ev),
               both_rows = sum(bothm), both_agree = sum(ok & bothm), stringsAsFactors = FALSE)
  }))
}
verdict74 <- function(tab) {
  if (tab$both_rows[1] < MIN_BOTH74) return("Not testable (fewer than 100 rows with both columns measured)")
  w <- tab$candidate[tab$rows_agree == tab$rows_eval]
  if (length(w) == 0) "Not determined" else if (length(w) == 1) w else paste0("Ambiguous: ", paste(w, collapse = ", "))
}
# row pattern table: which raw columns are measured against what the cleaned value equals
pattern74 <- function(cl, A, B, tol = TOL74) {
  m <- cand74(A, B)$mean_avail
  pat <- ifelse(!is.na(A) & !is.na(B), "both_measured", ifelse(!is.na(A), "A_only_measured", ifelse(!is.na(B), "B_only_measured", "neither_measured")))
  what <- ifelse(is.na(cl), "cleaned_missing",
          ifelse(!is.na(A) & abs(cl - A) <= tol, "equals_A",
          ifelse(!is.na(B) & abs(cl - B) <= tol, "equals_B",
          ifelse(!is.na(m) & abs(cl - m) <= tol, "equals_mean", "other"))))
  t <- as.data.frame(table(raw_pattern = pat, cleaned_is = what), stringsAsFactors = FALSE)
  t[t$Freq > 0, ]
}
# the plant test: each candidate rule written out as a fake cleaned column must be named correctly, and a shifted fake must not match
planted74 <- function(A, B) {
  cs <- cand74(A, B)
  r <- do.call(rbind, lapply(CAND74, function(nm) {
    v <- verdict74(agree74(cs[[nm]], A, B))
    data.frame(planted = nm, named = v, ok = identical(v, nm), stringsAsFactors = FALSE)
  }))
  sh <- cs$mean_avail; sh[!is.na(sh)] <- sh[!is.na(sh)] + 1e-6
  v2 <- verdict74(agree74(sh, A, B))
  rbind(r, data.frame(planted = "mean_avail_plus_1e-6", named = v2, ok = !identical(v2, "mean_avail") && v2 == "Not determined", stringsAsFactors = FALSE))
}

# ---------------------------------------------------------------- data check 2
wil_p <- function(d) suppressWarnings(wilcox.test(d, mu = 0, exact = FALSE)$p.value)
pair_table <- function(st, shifts, plexmap) {
  tt <- st[st$type == "T", c("participant", "key")]; nn <- st[st$type == "N", c("participant", "key")]
  pr <- merge(tt, nn, by = "participant", suffixes = c("_T", "_N"))
  pr <- pr[order(pr$participant), ]
  pr$shift_T <- shifts$adjusted_sample_shift_removed[match(pr$key_T, shifts$key)]
  pr$shift_N <- shifts$adjusted_sample_shift_removed[match(pr$key_N, shifts$key)]
  pr$d <- pr$shift_T - pr$shift_N
  pr$plex_T <- unname(plexmap[pr$key_T]); pr$plex_N <- unname(plexmap[pr$key_N])
  pr
}
ctrl75 <- function(d, base) {
  n <- length(d); sc <- c(null = 0, strong = DELTA75[["strong"]], weak = DELTA75[["weak"]])
  do.call(rbind, lapply(seq_along(sc), function(i) {
    p <- vapply(seq_len(N_NULL75), function(r) {
      set.seed(seed_c75(base, i, r)); s <- sample(c(-1, 1), n, replace = TRUE); wil_p(s * d + sc[[i]])
    }, numeric(1))
    data.frame(scenario = names(sc)[i], delta = unname(sc[i]), rate_p_below_05 = mean(p < ALPHA), stringsAsFactors = FALSE)
  }))
}
judge75 <- function(tab) {
  nl <- tab$rate_p_below_05[tab$scenario == "null"]; st <- tab$rate_p_below_05[tab$scenario == "strong"]
  if (nl <= 0.10 && st >= 0.80) "PASSED" else "FAILED"
}

# ---------------------------------------------------------------- data check 3
# plex: integer 1..K per tumour; g: 1 (group 1) or 2. Statistic T = sum over plexes of (n1k - expected)^2 / nk (chi-square up to a constant that does not change under permutation)
perm_plex <- function(plex, g, B, K = N_PLEX) {
  n <- length(plex); k <- sum(g == 1); nk <- tabulate(plex, K); keep <- nk > 0; e <- k * nk / n
  Tf <- function(t1) sum(((t1 - e)^2 / nk)[keep])
  t1o <- tabulate(plex[g == 1], K); obs <- Tf(t1o)
  pm <- numeric(B); np <- integer(B)
  for (b in seq_len(B)) { t1 <- tabulate(plex[sample.int(n, k)], K); pm[b] <- Tf(t1); np[b] <- sum(t1 > 0L) }
  list(obs = obs, p = (1 + sum(pm >= obs - 1e-9)) / (B + 1), mean_perm_nplex1 = mean(np))
}
plant76 <- function(plex, k, mode) {
  n <- length(plex)
  if (mode == "null") return(sample.int(n, k))
  ord <- sample(unique(plex)); un <- integer(0)
  for (p in ord) { un <- c(un, which(plex == p)); if (length(un) >= k) break }
  if (mode == "strong") return(un[sample.int(length(un), k)])
  k1 <- ceiling(k / 2); a <- un[sample.int(length(un), k1)]; rest <- setdiff(seq_len(n), a)
  c(a, rest[sample.int(length(rest), k - k1)])
}
ctrl76 <- function(plex, base) {
  modes <- c("null", "strong", "weak"); out <- list(); s <- 0
  for (k in SIZES76) for (md in modes) {
    s <- s + 1
    fl <- vapply(seq_len(N_REP76), function(r) {
      set.seed(seed_c76(base, s, r)); idx <- plant76(plex, k, md); g <- rep(2L, length(plex)); g[idx] <- 1L
      perm_plex(plex, g, B_CTRL)$p < ALPHA
    }, logical(1))
    out[[s]] <- data.frame(size = k, scenario = md, rate_flagged = mean(fl), stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
judge76 <- function(tab) {
  ok <- vapply(SIZES76, function(k) {
    nl <- tab$rate_flagged[tab$size == k & tab$scenario == "null"]; st <- tab$rate_flagged[tab$size == k & tab$scenario == "strong"]
    nl <= 0.10 && st >= 0.80
  }, logical(1))
  if (all(ok)) "PASSED" else "FAILED"
}
# one comparison column of 02_comparison_groups.tsv; tumours only; plexmap is named by sample key (NA = no single plex)
run76_one <- function(gcol, keys, plexmap, seed, B, n_all) {
  has <- gcol %in% c("1", "2", 1, 2) & !is.na(gcol)
  ks <- keys[has]; g <- as.integer(gcol[has]); pl <- unname(plexmap[ks])
  use <- !is.na(pl); g <- g[use]; pl <- pl[use]
  n1 <- sum(g == 1); n2 <- sum(g == 2)
  t1 <- tabulate(pl[g == 1], N_PLEX); t2 <- tabulate(pl[g == 2], N_PLEX)
  set.seed(seed); pp <- perm_plex(pl, g, B)
  list(summary = data.frame(n1_all = n_all[1], n2_all = n_all[2], n1_used = n1, n2_used = n2, plexes_with_tumours = sum(t1 + t2 > 0),
                            plexes_with_g1 = sum(t1 > 0), plexes_with_g2 = sum(t2 > 0), mean_plexes_g1_if_random = pp$mean_perm_nplex1,
                            max_g1_in_one_plex = max(t1), max_g1_share = max(t1) / n1, plexes_with_both = sum(t1 > 0 & t2 > 0),
                            share_g1_in_plexes_with_both = sum(t1[t1 > 0 & t2 > 0]) / n1, chi_stat = pp$obs, perm_p = pp$p, stringsAsFactors = FALSE),
       counts = data.frame(plex = seq_len(N_PLEX), n_group1 = t1, n_group2 = t2))
}
run76_all <- function(groups, st, plexmap, base, B) {
  cn <- setdiff(colnames(groups), c("key", "TvN"))
  tum <- groups$key[match(st$key[st$type == "T"], groups$key)]
  sm <- list(); ct <- list()
  for (i in seq_along(cn)) {
    gc <- as.character(groups[[cn[i]]][match(tum, groups$key)])
    n_all <- c(sum(gc == "1", na.rm = TRUE), sum(gc == "2", na.rm = TRUE))
    r <- run76_one(gc, tum, plexmap, seed_p76(base, i), B, n_all)
    sm[[i]] <- cbind(comparison = cn[i], r$summary, stringsAsFactors = FALSE)
    ct[[i]] <- cbind(comparison = cn[i], r$counts, stringsAsFactors = FALSE)
  }
  s <- do.call(rbind, sm); s$perm_p_BH <- p.adjust(s$perm_p, "BH")
  list(summary = s, counts = do.call(rbind, ct))
}
