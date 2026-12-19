# SglyLUAD_09_helpers.R   SglyLUAD. Written 2026-10-25.
# Functions and constants of script SglyLUAD_09_crosscheck_diff.R (labelled cross-check with the Notebook authors' LUAD diff files).
# Uses FDR_CUT, LFC_CUT, MIN_N, ROOT, PROC from SglyLUAD_03_helpers.R (sourced by SglyLUAD_09_crosscheck_diff.R after an md5 check). Finished scripts are never modified.
# No random step anywhere in this file.

# ---- fixed by the pre-specification (header of SglyLUAD_09_crosscheck_diff.R) ----
R_CONS_RHO <- 0.90      # reading rule, point 4: Consistent needs Spearman >= 0.90 ...
R_CONS_MAD <- 0.10      # ... and median absolute difference <= 0.10
R_PART_RHO <- 0.70      # Partly consistent: Spearman >= 0.70 (otherwise Not consistent)
LFC_AUTH   <- 1.0       # authors' |log2FC| cut-off (Notebook paper; used only in the "beside" table, decision 3A)
LEV3       <- c("up", "down", "none")
AUTH_COLS  <- c("Feature", "Log2FC(median)", "Log2FC(mean)", "Wilcoxon(Unpaired)(Stats)", "Wilcoxon(Unpaired)(P-value)", "FDR", "-Log10(FDR)", "Significance")
AUTH_SIG   <- c("D", "NS", "S-D", "S-U", "U")      # distinct strings seen in the structure look
OURS_COLS  <- c("id", "site_id", "gene", "site", "glycan", "gclass", "has_protein", "pairs_unadj", "pairs_adj", "logFC_unadj", "se_unadj", "p_unadj",
                "fdr_unadj", "fdr_tost_unadj", "label_raw_unadj", "label_unadj", "logFC_adj", "se_adj", "p_adj", "fdr_adj", "fdr_tost_adj",
                "label_raw_adj", "label_adj", "note")
OURS_LAB   <- c("Changed_down", "Changed_up", "Equivalent", "Inconclusive")     # label_unadj strings seen in the structure look

# ---- read the authors' diff table: exact header guard, short names, numeric guard ----
read_auth <- function(f) {
  d <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, quote = "", na.strings = c("NA", ""))
  if (!identical(names(d), AUTH_COLS)) stop("Authors' diff file: header differs from the structure look. Stopping.")
  names(d) <- c("feature", "lfc_med", "lfc_mean", "w_stat", "w_p", "fdr", "mlog10fdr", "sig")
  if (anyNA(d) || anyDuplicated(d$feature)) stop("Authors' diff file: missing values or duplicated Feature. Stopping.")
  if (!all(vapply(d[2:7], is.numeric, logical(1)))) stop("Authors' diff file: a numeric column is not numeric. Stopping.")
  if (!all(d$sig %in% AUTH_SIG)) stop("Authors' diff file: a Significance string outside the five seen. Stopping.")
  d
}

# ---- read our 04 glycoform table: exact header guard, label guard ----
read_ours <- function(f) {
  d <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, quote = "", na.strings = "NA")
  if (!identical(names(d), OURS_COLS)) stop("04 glycoform table: header differs from the structure look. Stopping.")
  if (anyNA(d$id) || anyDuplicated(d$id) || anyNA(d$logFC_unadj) || anyNA(d$p_unadj) || anyNA(d$fdr_unadj) || anyNA(d$label_unadj)) stop("04 glycoform table: missing or duplicated values in the unadjusted columns. Stopping.")
  if (!all(d$label_unadj %in% OURS_LAB)) stop("04 glycoform table: a label_unadj string outside the four seen. Stopping.")
  d
}

# ---- site key and glycan parts from a glycoform key ENSP_GENE_SITE_N#H#F#S#G# ----
parse_key <- function(x) {
  p <- strsplit(x, "_", fixed = TRUE)
  if (!all(lengths(p) == 4L)) stop("A glycoform key does not have four parts. Stopping.")
  m <- do.call(rbind, p)
  data.frame(site_id = paste(m[, 1], m[, 2], m[, 3], sep = "_"), gene = m[, 2], site = m[, 3], glycan = m[, 4], stringsAsFactors = FALSE)
}
fuc_count <- function(glycan) {
  if (!all(grepl("^N[0-9]+H[0-9]+F[0-9]+S[0-9]+G[0-9]+$", glycan))) stop("A glycan string does not fit N#H#F#S#G#. Stopping.")
  as.integer(sub("^N[0-9]+H[0-9]+F([0-9]+)S.*$", "\\1", glycan))
}

# ---- agreement of two effect-size vectors (pairs with a finite value in both) ----
eff_metrics <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  nz <- x != 0 & y != 0
  c(n = length(x), spearman = unname(cor(x, y, method = "spearman")), pearson = unname(cor(x, y)),
    median_abs_diff = median(abs(x - y)), same_sign = mean(sign(x[nz]) == sign(y[nz])), n_sign = sum(nz))
}
# reading rule of point 4 (decision 2A); fixed before any real value was compared
reading_label <- function(rho, mad) {
  if (is.na(rho) || is.na(mad)) return("Not consistent")
  if (rho >= R_CONS_RHO && mad <= R_CONS_MAD) "Consistent" else if (rho >= R_PART_RHO) "Partly consistent" else "Not consistent"
}

# ---- three-class calls ----
call_from_label <- function(lab) ifelse(lab == "Changed_up", "up", ifelse(lab == "Changed_down", "down", "none"))
call_at <- function(lfc, fdr, lfc_cut, fdr_cut) ifelse(fdr < fdr_cut & abs(lfc) >= lfc_cut, ifelse(lfc > 0, "up", "down"), "none")
auth_call <- function(sig) ifelse(sig == "S-U", "up", ifelse(sig == "S-D", "down", "none"))
kappa3 <- function(a, b) {
  tab <- table(factor(a, LEV3), factor(b, LEV3)); n <- sum(tab)
  po <- sum(diag(tab)) / n; pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  if (pe >= 1) NA_real_ else unname((po - pe) / (1 - pe))
}
# a = authors' call, o = our call (same length). Returns a named vector of counts and shares.
call_summary <- function(a, o) {
  ac <- a != "none"; oc <- o != "none"
  same <- sum(ac & oc & a == o); rev <- sum(ac & oc & a != o)
  c(n = length(a), auth_changed = sum(ac), ours_changed = sum(oc), both_same_direction = same, both_opposite_direction = rev,
    ours_only = sum(oc & !ac), auth_only = sum(ac & !oc),
    share_ours_also_auth = if (sum(oc) > 0) same / sum(oc) else NA_real_,
    share_auth_also_ours = if (sum(ac) > 0) same / sum(ac) else NA_real_,
    kappa3 = kappa3(a, o))
}

# ---- sample pairs, same logic and guards as load_inputs() of SglyLUAD_03_helpers.R ----
pair_cols <- function(st) {
  tc <- which(st$type == "T" & st$has_pair)
  nc <- match(paste0(st$participant[tc], ".N"), st$key)
  stopifnot(!anyNA(nc), length(tc) == 101L, setequal(nc, which(st$type == "N" & st$has_pair)))
  list(tc = tc, nc = nc)
}

# ---- the whole comparison of one run: returns the tables (deterministic; no random step) ----
run_all9 <- function(ag, ap, ours, pc, tc, nc) {
  S <- list()
  add <- function(block, measure, value) S[[length(S) + 1L]] <<- data.frame(block = block, measure = measure, value = as.numeric(value), stringsAsFactors = FALSE)
  addv <- function(block, prefix, v) for (nm in names(v)) add(block, paste0(prefix, nm), v[[nm]])

  # ---- glycoform level: matching ----
  idx <- match(ours$id, ag$feature); keep <- !is.na(idx)
  add("match", "authors_rows", nrow(ag)); add("match", "ours_rows", nrow(ours)); add("match", "shared", sum(keep))
  add("match", "authors_only", nrow(ag) - sum(keep)); add("match", "ours_only", sum(!keep))
  M <- cbind(ours[keep, c("id", "site_id", "gene", "site", "glycan", "gclass", "pairs_unadj", "logFC_unadj", "p_unadj", "fdr_unadj", "label_unadj", "logFC_adj", "fdr_adj", "label_adj")],
             ag[idx[keep], c("lfc_med", "lfc_mean", "w_p", "fdr", "sig")])
  names(M)[names(M) == "fdr"] <- "auth_fdr"; names(M)[names(M) == "w_p"] <- "auth_p"; names(M)[names(M) == "sig"] <- "auth_sig"
  names(M)[names(M) == "lfc_med"] <- "auth_lfc_median"; names(M)[names(M) == "lfc_mean"] <- "auth_lfc_mean"
  rownames(M) <- NULL
  pk <- parse_key(M$id); stopifnot(identical(pk$site_id, M$site_id))
  # authors-only glycoforms: how the authors called them (counts)
  for (s in AUTH_SIG) add("match", paste0("authors_only_sig_", s), sum(!(ag$feature %in% ours$id) & ag$sig == s))

  # ---- effect size (point 3) ----
  em <- eff_metrics(M$logFC_unadj, M$auth_lfc_mean); addv("effect_primary", "", em)
  add("effect_primary", "reading_label_code", match(reading_label(em[["spearman"]], em[["median_abs_diff"]]), c("Consistent", "Partly consistent", "Not consistent")))
  addv("effect_beside_median", "", eff_metrics(M$logFC_unadj, M$auth_lfc_median))
  addv("effect_beside_adjusted_vs_mean", "", eff_metrics(M$logFC_adj, M$auth_lfc_mean))
  okp <- is.finite(M$p_unadj) & is.finite(M$auth_p)
  add("p_beside", "spearman_neglog10_p", cor(-log10(pmax(M$p_unadj[okp], 1e-300)), -log10(pmax(M$auth_p[okp], 1e-300)), method = "spearman"))
  add("p_beside", "n", sum(okp))

  # ---- calls (point 5) ----
  a <- auth_call(M$auth_sig); o <- call_from_label(M$label_unadj)
  addv("calls_main", "", call_summary(a, o))
  ct <- as.data.frame(table(auth_sig = M$auth_sig, our_label = M$label_unadj), stringsAsFactors = FALSE); ct$table <- "main"
  o1 <- call_at(M$logFC_unadj, M$fdr_unadj, LFC_AUTH, FDR_CUT)
  add("calls_at_authors_cutoff", "ours_fdr_lt_0.05_and_abslfc_ge_1_up_or_down", sum(o1 != "none"))
  add("calls_at_authors_cutoff", "ours_fdr_lt_0.05_any_lfc", sum(M$fdr_unadj < FDR_CUT))
  addv("calls_at_authors_cutoff", "", call_summary(a, o1))
  ct1 <- as.data.frame(table(auth_sig = M$auth_sig, our_call_at_authors_cutoff = o1), stringsAsFactors = FALSE)
  names(ct1)[2] <- "our_label"; ct1$table <- "authors_cutoff"
  CT <- rbind(ct, ct1)

  # ---- sites (point 6): sites with at least one Changed glycoform among the shared glycoforms ----
  so <- tapply(o != "none", M$site_id, any); sa <- tapply(a != "none", M$site_id, any)
  add("sites", "sites_shared", length(so)); add("sites", "ours_changed", sum(so)); add("sites", "auth_changed", sum(sa))
  add("sites", "both", sum(so & sa)); add("sites", "ours_only", sum(so & !sa)); add("sites", "auth_only", sum(!so & sa))

  # ---- POSTN N599, fucosylated classes (point 7; not blind) ----
  fm <- fuc_count(M$glycan); pm <- M$gene == "POSTN" & M$site == "599" & fm > 0
  add("POSTN_N599_fuc", "ours_tested_rows", sum(pm))
  for (cl in LEV3) add("POSTN_N599_fuc", paste0("ours_", cl), sum(pm & o == cl))
  for (cl in LEV3) add("POSTN_N599_fuc", paste0("authors_", cl, "_on_these_rows"), sum(pm & a == cl))
  pa <- parse_key(ag$feature); fa <- fuc_count(pa$glycan); pma <- pa$gene == "POSTN" & pa$site == "599" & fa > 0
  add("POSTN_N599_fuc", "authors_all_rows", sum(pma))
  add("POSTN_N599_fuc", "authors_all_rows_S-U", sum(pma & ag$sig == "S-U")); add("POSTN_N599_fuc", "authors_all_rows_S-D", sum(pma & ag$sig == "S-D"))

  # ---- protein (decision 1B): our centred protein change, tumour minus normal over complete pairs ----
  D <- pc[, tc, drop = FALSE] - pc[, nc, drop = FALSE]
  npair <- rowSums(!is.na(D)); md <- rowMeans(D, na.rm = TRUE)
  gk <- npair >= MIN_N & rownames(pc) %in% ap$feature
  P <- data.frame(gene = rownames(pc)[gk], n_pairs = npair[gk], ours_mean_diff = unname(md[gk]), stringsAsFactors = FALSE)
  ip <- match(P$gene, ap$feature); P$auth_lfc_mean <- ap$lfc_mean[ip]; P$auth_lfc_median <- ap$lfc_med[ip]
  P <- P[order(P$gene), ]; rownames(P) <- NULL
  add("protein_match", "authors_rows", nrow(ap)); add("protein_match", "ours_rows", nrow(pc)); add("protein_match", "authors_in_ours", sum(ap$feature %in% rownames(pc)))
  add("protein_match", "shared_with_5_or_more_pairs", nrow(P))
  ep <- eff_metrics(P$ours_mean_diff, P$auth_lfc_mean); addv("protein_primary", "", ep)
  add("protein_primary", "reading_label_code", match(reading_label(ep[["spearman"]], ep[["median_abs_diff"]]), c("Consistent", "Partly consistent", "Not consistent")))
  addv("protein_beside_median", "", eff_metrics(P$ours_mean_diff, P$auth_lfc_median))

  list(summary = do.call(rbind, S), crosstab = CT, merged = M, protein = P,
       label_glyco = reading_label(em[["spearman"]], em[["median_abs_diff"]]), label_protein = reading_label(ep[["spearman"]], ep[["median_abs_diff"]]))
}

# write a data frame the same way every time (so two runs can be compared by md5)
write_tsv9 <- function(x, f) write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
