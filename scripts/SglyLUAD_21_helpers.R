# SglyLUAD_21_helpers.R  (SglyLUAD, script 21)  -- functions and constants only, no side effects.
# Sourced by SglyLUAD_21_celltype_enzymes.R after an md5 check. Written 2026-10-29.
# Run with R 4.6.0, base R only; Python with h5py, numpy, pandas for SglyLUAD_21_extract.py.

fmt21 <- function(x) format(x, big.mark = ",", scientific = FALSE)
wr21 <- function(x, f) { utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); unname(tools::md5sum(f)) }
cmd5_21 <- function(x) { tf <- tempfile(); on.exit(unlink(tf)); utils::write.table(x, tf, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); unname(tools::md5sum(tf)) }
rd21 <- function(f) utils::read.delim(f, sep = "\t", header = TRUE, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
rdchr21 <- function(f) utils::read.delim(f, sep = "\t", header = TRUE, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE,
                                        colClasses = "character", na.strings = c("NA", ""))
need21 <- function(df, cols, what) { m <- setdiff(cols, names(df)); if (length(m)) stop(what, ": missing columns: ", paste(m, collapse = ", ")); invisible(TRUE) }
pr21 <- function(df, digits = 3) print(format(df, digits = digits), row.names = FALSE)

# ------------------------------------------------------------------ constants fixed in the pre-specification ------------------------------------------------------------------
COMP7 <- c("EpiTum", "Stroma", "Endothelial", "T_NK", "B_plasma", "Myeloid", "Mast")
COMP8 <- c("Tumour", "Epithelial", "Stroma", "Endothelial", "T_NK", "B_plasma", "Myeloid", "Mast")
IMMUNE4 <- c("T_NK", "B_plasma", "Myeloid", "Mast"); NONIMM3 <- c("EpiTum", "Stroma", "Endothelial")
MINC21 <- 30L          # minimum cells per donor x compartment
MIN_DON21 <- 3L        # minimum donors (or donors per study) for a compartment median
MIN_BOTH21 <- 6L       # minimum donors with both the top and the second compartment for a Localised call
LOC_LOG21 <- 1.0       # 2-fold in log2 (Localised: top minus second; Broad: spread below this)
LOC_FRAC21 <- 0.8      # top above second in at least 80% of the donors that have both
LOW_DET21 <- 0.05      # Low_expression: share of cells with a count in every compartment below this
RNG_LOG21 <- 1.0       # Part 2: distance from the normal median in log2
PLANT_FOLD21 <- 4      # planted fold change of the controls
POWER_MIN21 <- 0.80; NULL_MAX21 <- 0.07; LOSO_MAX21 <- 0.10; MARK_MIN21 <- 7L
PRIM6 <- c("FUT8", "ST6GAL1", "ST3GAL4", "MGAT5", "MGAT1", "B4GALT1")
PANEL21 <- c("FUT8", "ST6GAL1", "ST3GAL1", "ST3GAL2", "ST3GAL4", "ST3GAL5", "ST3GAL6", "MGAT1", "MGAT2", "MGAT3", "MGAT4A", "MGAT4B", "MGAT5",
             "B4GALT1", "B4GALT2", "B4GALT3", "B4GALT4", "B4GALT5", "MAN1A1", "MAN1A2", "MAN2A1")
PANEL_OTHER15 <- setdiff(PANEL21, PRIM6)
ATLAS9 <- c("PECAM1", "BCAM", "CD55", "ICAM1", "CD44", "ACE", "DSG2", "SUSD2", "CD109")
MARK8 <- c("PTPRC", "CD3E", "MS4A1", "CD68", "TPSAB1", "EPCAM", "COL1A2", "VWF")    # [assumed] canonical markers; present in the file (guarded)
EXP_MARK21 <- c(PTPRC = "immune", CD3E = "T_NK", MS4A1 = "B_plasma", CD68 = "Myeloid", TPSAB1 = "Mast", EPCAM = "EpiTum", COL1A2 = "Stroma", VWF = "Endothelial")
G21 <- c(PRIM6, PANEL_OTHER15, ATLAS9, MARK8)
FAM21 <- stats::setNames(c(rep("primary", length(PRIM6)), rep("panel_other", length(PANEL_OTHER15)), rep("atlas", length(ATLAS9)), rep("marker", length(MARK8))), G21)
FAMK21 <- stats::setNames(as.integer(table(FAM21)[FAM21]), G21)
GENES_P2 <- c(PRIM6, PANEL_OTHER15, ATLAS9)     # genes of Part 2 (markers excluded)

# Author labels of the LUAD cells (original_ann_nonharmonized; both studies) -> compartment. Assignments marked [assumed] are a reading of the label names.
AUTH21 <- c("Cancer" = "Tumour", "Alveolar" = "Epithelial", "Epithelial" = "Epithelial", "EPITHELIAL" = "Epithelial",
            "Fibroblast" = "Stroma", "FIBROBLAST" = "Stroma", "PERICYTE" = "Stroma", "PROLIFERATING MESENCHYMAL PROGENITOR" = "Stroma",
            "EC" = "Endothelial", "ENDOTHELIAL" = "Endothelial",
            "T_cell" = "T_NK", "Th" = "T_NK", "Tm" = "T_NK", "NKT" = "T_NK", "Treg" = "T_NK", "NK" = "T_NK",
            "B_cell" = "B_plasma", "Breg" = "B_plasma", "IG" = "B_plasma",
            "Myeloid" = "Myeloid", "MACROPHAGE" = "Myeloid", "MDSC" = "Myeloid", "DENDRITIC" = "Myeloid", "DENDRITIC (ACTIVATED)" = "Myeloid", "MONOCYTE" = "Myeloid",
            "NEUTROPHIL" = "Myeloid", "MICROGLIA/MACROPHAGE" = "Myeloid",
            "Mast_cell" = "Mast", "MAST" = "Mast", "Erythroblast" = NA_character_)
AMBIG21 <- c("PROLIFERATING MESENCHYMAL PROGENITOR", "IG", "MDSC", "NEUTROPHIL", "MICROGLIA/MACROPHAGE")   # sensitivity model drops these labels
comp8_21 <- function(a) { if (!all(a %in% names(AUTH21))) stop("Author labels without a compartment: ", paste(setdiff(unique(a), names(AUTH21)), collapse = "; ")); unname(AUTH21[a]) }
comp7_21 <- function(c8) ifelse(c8 %in% c("Tumour", "Epithelial"), "EpiTum", c8)
# Atlas (HLCA) labels of the tumour-adjacent normal cells -> compartment; [assumed]: plasma cells sit under "B cell lineage", pericytes under "Smooth muscle".
adj_comp21 <- function(l2, l3) {
  ifelse(l2 %in% c("Airway epithelium", "Alveolar epithelium", "Submucosal Gland"), "EpiTum",
  ifelse(l2 %in% c("Fibroblast lineage", "Smooth muscle"), "Stroma",
  ifelse(l2 %in% c("Blood vessels", "Lymphatic EC"), "Endothelial",
  ifelse(l3 %in% c("T cell lineage", "Innate lymphoid cell NK"), "T_NK",
  ifelse(l3 %in% "B cell lineage", "B_plasma",
  ifelse(l3 %in% c("Macrophages", "Monocytes", "Dendritic cells"), "Myeloid",
  ifelse(l3 %in% "Mast cells", "Mast", NA_character_)))))))
}

# ------------------------------------------------------------------ objects and pseudobulk ------------------------------------------------------------------
# cells: data frame of the kept cells (row order = row order of cnt); cnt: cells x genes raw counts; comp_chr: compartment per cell (NA = dropped); levels: compartment names.
mkobj21 <- function(cells, cnt, comp_chr, levels) {
  ok <- !is.na(comp_chr) & comp_chr %in% levels
  cl <- cells[ok, , drop = FALSE]; cn <- cnt[ok, , drop = FALSE]
  don_names <- sort(unique(cl$donor_id)); don <- match(cl$donor_id, don_names)
  comp <- match(comp_chr[ok], levels)
  W <- cbind(cl$raw_total, 1, cn, (cn > 0) * 1)
  colnames(W) <- c("tot", "ncell", paste0("c_", colnames(cn)), paste0("d_", colnames(cn)))
  list(cnt = cn, tot = cl$raw_total, don = don, comp = comp, nD = length(don_names), nC = length(levels), levels = levels, don_names = don_names, W = W,
       genes = colnames(cn), cells = cl)
}
# sums of the columns of W by an integer key 1..nkey (keys without cells give zeros)
agg21 <- function(W, key, nkey) {
  r <- rowsum(W, key, reorder = TRUE)
  out <- matrix(0, nkey, ncol(W), dimnames = list(NULL, colnames(W)))
  out[as.integer(rownames(r)), ] <- r
  out
}
# donor x compartment pseudobulk: log2(CPM + 1) of every gene (NA when the donor has fewer than MINC21 cells in the compartment), detection counts, cell numbers.
pb21 <- function(O, comp = O$comp) {
  G <- length(O$genes); key <- (O$don - 1L) * O$nC + comp
  A <- agg21(O$W, key, O$nD * O$nC)
  N <- A[, "ncell"]; tot <- A[, "tot"]
  Cc <- A[, 2L + seq_len(G), drop = FALSE]; Dc <- A[, 2L + G + seq_len(G), drop = FALSE]
  L <- log2(Cc / ifelse(tot > 0, tot, NA_real_) * 1e6 + 1)
  L[N < MINC21, ] <- NA_real_
  list(L = L, Dc = Dc, N = N, Cc = Cc, tot = tot, G = G, nD = O$nD, nC = O$nC, key = key)
}
gm21 <- function(v, nD, nC) matrix(v, nD, nC, byrow = TRUE)     # key order: compartment varies fastest within a donor
# shuffle the compartment labels among the cells of each donor (null world: no compartment structure, donors and depth kept)
shuffle21 <- function(don, comp) { n <- length(don); i0 <- order(don, seq_len(n)); i1 <- order(don, stats::runif(n)); out <- comp; out[i0] <- comp[i1]; out }

# ------------------------------------------------------------------ Part 1: localisation rule ------------------------------------------------------------------
# Lg, Dg, Ng: donor x compartment matrices (log2 CPM + 1, cells with a count, cells). Returns medians, detection, the top and second compartment, the donor sign test and the raw label.
loc_one21 <- function(Lg, Dg, Ng) {
  nC <- ncol(Lg); ok <- !is.na(Lg); nd <- colSums(ok); elig <- nd >= MIN_DON21
  med <- rep(NA_real_, nC); det <- rep(NA_real_, nC)
  for (j in which(elig)) { med[j] <- stats::median(Lg[ok[, j], j]); det[j] <- sum(Dg[ok[, j], j]) / sum(Ng[ok[, j], j]) }
  res <- list(med = med, det = det, nd = nd, label_pre = "Not_testable", top = NA_integer_, sec = NA_integer_, diff = NA_real_, spread = NA_real_,
              n_both = NA_integer_, n_high = NA_integer_, p = NA_real_)
  if (sum(elig) < 3L) return(res)
  o <- order(med, decreasing = TRUE, na.last = NA); top <- o[1L]; sec <- o[2L]
  both <- ok[, top] & ok[, sec]; nb <- sum(both); nh <- sum(Lg[both, top] > Lg[both, sec])
  p <- if (nb > 0L) stats::pbinom(nh - 1L, nb, 0.5, lower.tail = FALSE) else NA_real_
  df <- med[top] - med[sec]; sp <- med[top] - min(med, na.rm = TRUE)
  cand <- df >= LOC_LOG21 && nb >= MIN_BOTH21 && nh / nb >= LOC_FRAC21
  lab <- if (all(det[elig] < LOW_DET21)) "Low_expression" else if (cand) "Localised_cand" else if (sp < LOC_LOG21) "Broad" else "Mixed"
  res$label_pre <- lab; res$top <- top; res$sec <- sec; res$diff <- df; res$spread <- sp; res$n_both <- nb; res$n_high <- nh; res$p <- p
  res
}
# table for a set of genes (one row per gene); Holm is added afterwards by holm_loc21 (family by family)
part1_21 <- function(O, comp = O$comp, genes = G21) {
  P <- pb21(O, comp); Ng <- gm21(P$N, P$nD, P$nC)
  rows <- vector("list", length(genes))
  for (i in seq_along(genes)) {
    gi <- match(genes[i], O$genes)
    r <- loc_one21(gm21(P$L[, gi], P$nD, P$nC), gm21(P$Dc[, gi], P$nD, P$nC), Ng)
    rows[[i]] <- cbind(data.frame(gene = genes[i], family = unname(FAM21[genes[i]]), label_pre = r$label_pre,
                                  top = if (is.na(r$top)) NA_character_ else O$levels[r$top], second = if (is.na(r$sec)) NA_character_ else O$levels[r$sec],
                                  diff_log2 = r$diff, spread_log2 = r$spread, n_both = r$n_both, n_higher = r$n_high, p_binom = r$p, stringsAsFactors = FALSE),
                       stats::setNames(as.data.frame(t(r$med)), paste0("med_", O$levels)), stats::setNames(as.data.frame(t(r$det)), paste0("det_", O$levels)),
                       stats::setNames(as.data.frame(t(r$nd)), paste0("nd_", O$levels)))
  }
  do.call(rbind, rows)
}
holm_loc21 <- function(T) {
  T$p_holm <- NA_real_
  for (f in unique(T$family)) { i <- T$family == f; T$p_holm[i] <- stats::p.adjust(T$p_binom[i], method = "holm") }
  T$label <- ifelse(T$label_pre == "Localised_cand", ifelse(!is.na(T$p_holm) & T$p_holm < 0.05, paste0("Localised_", T$top), "Mixed"), T$label_pre)
  T
}
# marker control (real data): PTPRC = every immune compartment at least 1 log2 above every non-immune compartment; the others must be Localised_<expected>
marker_ctrl21 <- function(T) {
  rows <- lapply(MARK8, function(g) {
    r <- T[T$gene == g, ]; e <- EXP_MARK21[[g]]
    if (e == "immune") {
      mi <- unlist(r[1, paste0("med_", IMMUNE4)]); mn <- unlist(r[1, paste0("med_", NONIMM3)])
      pass <- !anyNA(c(mi, mn)) && (min(mi) - max(mn)) >= LOC_LOG21
      data.frame(gene = g, expected = "immune compartments", label = r$label, margin_log2 = min(mi) - max(mn), pass = pass, stringsAsFactors = FALSE)
    } else {
      data.frame(gene = g, expected = e, label = r$label, margin_log2 = r$diff_log2, pass = identical(r$label, paste0("Localised_", e)), stringsAsFactors = FALSE)
    }
  })
  D <- do.call(rbind, rows)
  list(table = D, n_pass = sum(D$pass), verdict = if (sum(D$pass) >= MARK_MIN21) "PASSED" else "FAILED")
}
sim_loc21 <- function(Lg, Dg, Ng, k) {      # Bonferroni with the family size k (conservative stand-in for Holm)
  r <- loc_one21(Lg, Dg, Ng); pb <- if (is.na(r$p)) NA_real_ else min(1, r$p * k)
  list(loc = identical(r$label_pre, "Localised_cand") && isTRUE(pb < 0.05), top = r$top)
}
# null: compartment labels shuffled within donor; share of (repeat, gene) with a Localised call
null_p1_21 <- function(O, seedbase, nrep) {
  genes <- G21; K <- FAMK21[genes]; gi <- match(genes, O$genes)
  hit <- matrix(FALSE, nrep, length(genes), dimnames = list(NULL, genes))
  for (r in seq_len(nrep)) {
    set.seed(seedbase + r)
    cs <- shuffle21(O$don, O$comp); P <- pb21(O, cs); Ng <- gm21(P$N, P$nD, P$nC)
    for (i in seq_along(genes)) hit[r, i] <- sim_loc21(gm21(P$L[, gi[i]], P$nD, P$nC), gm21(P$Dc[, gi[i]], P$nD, P$nC), Ng, K[i])$loc
  }
  data.frame(gene = genes, family = unname(FAM21[genes]), false_rate = colMeans(hit), stringsAsFactors = FALSE)
}
# planted: after shuffling, the counts of one gene in the cells of every other compartment are thinned to 1/fold (binomial), so compartment k is fold-times higher; recovery = Localised_k
plant_p1_21 <- function(O, seedbase, nrep, fold = PLANT_FOLD21) {
  genes <- G21; K <- FAMK21[genes]; gi <- match(genes, O$genes); nC <- O$nC; nD <- O$nD
  rec <- array(FALSE, c(length(genes), nC, nrep))
  for (k in seq_len(nC)) for (r in seq_len(nrep)) {
    set.seed(seedbase + (k - 1L) * nrep + r)
    cs <- shuffle21(O$don, O$comp); key <- (O$don - 1L) * nC + cs
    A0 <- agg21(O$W[, 1:2, drop = FALSE], key, nD * nC); tot <- A0[, 1]; N <- A0[, 2]
    oth <- cs != k; no <- sum(oth)
    for (i in seq_along(genes)) {
      cnt <- O$cnt[, gi[i]]; cnt[oth] <- stats::rbinom(no, cnt[oth], 1 / fold)
      A <- agg21(cbind(cnt, cnt > 0), key, nD * nC)
      L <- log2(A[, 1] / ifelse(tot > 0, tot, NA_real_) * 1e6 + 1); L[N < MINC21] <- NA_real_
      s <- sim_loc21(gm21(L, nD, nC), gm21(A[, 2], nD, nC), gm21(N, nD, nC), K[i])
      rec[i, k, r] <- s$loc && isTRUE(s$top == k)
    }
  }
  data.frame(gene = genes, family = unname(FAM21[genes]), power = apply(rec, 1, mean), power_min_comp = apply(apply(rec, c(1, 2), mean), 1, min), stringsAsFactors = FALSE)
}

# ------------------------------------------------------------------ Part 2: LUAD against the spread of the normal studies ------------------------------------------------------------------
# luad: LUAD median (log2 CPM + 1); sm: named vector of study medians of the tumour-adjacent normal lung (studies with >= MIN_DON21 donors)
rng_label21 <- function(luad, sm) {
  sm <- sm[!is.na(sm)]
  if (is.na(luad) || length(sm) < 3L) return("Not_testable")
  nm <- stats::median(sm)
  if (luad > max(sm) && luad - nm >= RNG_LOG21) "Outside_normal_range_up" else if (luad < min(sm) && luad - nm <= -RNG_LOG21) "Outside_normal_range_down" else "Within_normal_range"
}
studymed21 <- function(a, stud) {           # a: donor values of one compartment (NA allowed); stud: study per donor
  ok <- !is.na(a); if (!any(ok)) return(numeric(0))
  sm <- tapply(a[ok], stud[ok], function(v) if (length(v) >= MIN_DON21) stats::median(v) else NA_real_)
  keep <- !is.na(sm); stats::setNames(as.numeric(sm)[keep], names(sm)[keep])
}
lmed21 <- function(l) { l <- l[!is.na(l)]; if (length(l) >= MIN_DON21) stats::median(l) else NA_real_ }
rng_gene21 <- function(Ll, La, stud, levels) {
  do.call(rbind, lapply(seq_along(levels), function(j) {
    sm <- studymed21(La[, j], stud); lm <- lmed21(Ll[, j])
    data.frame(compartment = levels[j], n_donors_luad = sum(!is.na(Ll[, j])), luad_median = lm, n_studies = length(sm),
               normal_median = if (length(sm) >= 1L) stats::median(sm) else NA_real_, band_min = if (length(sm)) min(sm) else NA_real_, band_max = if (length(sm)) max(sm) else NA_real_,
               diff_log2 = if (length(sm)) lm - stats::median(sm) else NA_real_, label_raw = rng_label21(lm, sm), stringsAsFactors = FALSE)
  }))
}
part2_21 <- function(PL, PA, stud, levels, genes, OL, OA) {
  rows <- lapply(genes, function(g) {
    il <- match(g, OL$genes); ia <- match(g, OA$genes)
    cbind(gene = g, family = unname(FAM21[g]), rng_gene21(gm21(PL$L[, il], PL$nD, PL$nC), gm21(PA$L[, ia], PA$nD, PA$nC), stud, levels), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
# batch control: each normal study in turn is treated as the "LUAD" value against the band of the other studies (needs >= 4 studies in the compartment)
loso21 <- function(PA, stud, levels, genes, OA) {
  rows <- list()
  for (g in genes) { ia <- match(g, OA$genes); La <- gm21(PA$L[, ia], PA$nD, PA$nC)
    for (j in seq_along(levels)) {
      sm <- studymed21(La[, j], stud)
      if (length(sm) >= 4L) for (s in seq_along(sm)) rows[[length(rows) + 1L]] <- data.frame(gene = g, compartment = levels[j], study = names(sm)[s], label = rng_label21(sm[[s]], sm[-s]), stringsAsFactors = FALSE)
    } }
  if (!length(rows)) stop("No compartment has at least 4 normal studies with >= 3 donors: the leave-one-study-out control cannot be run")
  D <- do.call(rbind, rows)
  list(table = D, n = nrow(D), false_rate = mean(grepl("^Outside", D$label)))
}
# planted fold changes in the LUAD cells (down: thinning of one compartment of LUAD) or in the normal cells (up: thinning of one compartment of the normal cells makes LUAD relatively higher)
plant_p2_21 <- function(OL, OA, PL, PA, stud, base, seedbase, nrep, genes = GENES_P2, fold = PLANT_FOLD21) {
  nC <- OL$nC; keyL <- PL$key; keyA <- PA$key; nkL <- OL$nD * nC; nkA <- OA$nD * nC
  rows <- list(); i <- 0L
  for (dir in c("down", "up")) for (k in seq_len(nC)) for (r in seq_len(nrep)) {
    i <- i + 1L; set.seed(seedbase + i)
    for (g in genes) {
      b <- base[base$gene == g & base$compartment == OL$levels[k], "label_raw"]
      if (length(b) != 1L || b != "Within_normal_range") next
      il <- match(g, OL$genes); ia <- match(g, OA$genes)
      if (dir == "down") {
        cnt <- OL$cnt[, il]; t <- OL$comp == k; cnt[t] <- stats::rbinom(sum(t), cnt[t], 1 / fold)
        A <- agg21(cbind(cnt), keyL, nkL); L <- log2(A[, 1] / ifelse(PL$tot > 0, PL$tot, NA_real_) * 1e6 + 1); L[PL$N < MINC21] <- NA_real_
        Ll <- gm21(L, PL$nD, PL$nC); La <- gm21(PA$L[, ia], PA$nD, PA$nC); want <- "Outside_normal_range_down"
      } else {
        cnt <- OA$cnt[, ia]; t <- OA$comp == k; cnt[t] <- stats::rbinom(sum(t), cnt[t], 1 / fold)
        A <- agg21(cbind(cnt), keyA, nkA); L <- log2(A[, 1] / ifelse(PA$tot > 0, PA$tot, NA_real_) * 1e6 + 1); L[PA$N < MINC21] <- NA_real_
        La <- gm21(L, PA$nD, PA$nC); Ll <- gm21(PL$L[, il], PL$nD, PL$nC); want <- "Outside_normal_range_up"
      }
      lab <- rng_label21(lmed21(Ll[, k]), studymed21(La[, k], stud))
      rows[[length(rows) + 1L]] <- data.frame(gene = g, compartment = OL$levels[k], dir = dir, hit = identical(lab, want), stringsAsFactors = FALSE)
    }
  }
  D <- do.call(rbind, rows)
  agg <- stats::aggregate(hit ~ gene, data = D, FUN = mean); names(agg)[2] <- "power"
  agg$n_sims <- as.integer(table(D$gene)[agg$gene])
  list(power = agg, n = nrow(D), pooled = mean(D$hit))
}

# ------------------------------------------------------------------ Part 3: CPTAC bulk change with and without stromal and immune score differences ------------------------------------------------------------------
read_rna21 <- function(f, genes, keys) {
  L <- sub("\r$", "", readLines(f)); hdr <- strsplit(L[1], "\t", fixed = TRUE)[[1]]
  g <- sub("\t.*$", "", L[-1])
  M <- matrix(NA_real_, length(genes), length(keys), dimnames = list(genes, keys))
  for (gg in genes) {
    w <- which(g == gg)
    if (length(w) != 1L) stop("RNA gene row missing or repeated: ", gg, " (", length(w), ")")
    v <- strsplit(L[w + 1L], "\t", fixed = TRUE)[[1]]; x <- suppressWarnings(as.numeric(v[-1])); names(x) <- hdr[-1]
    if (!all(keys %in% names(x))) stop("RNA file lacks some sample keys")
    M[gg, ] <- x[keys]
  }
  M
}
# pair table: one row per participant with a tumour and a normal sample; differences of scores per 1,000 units (script 11 design)
pairs21 <- function(st, sc) {
  need21(st, c("key", "participant", "type"), "02_sample_table.tsv"); need21(sc, c("key", "stromal", "immune"), "11_X_scores_per_sample_run1.tsv")
  tt <- st[st$type == "T", ]; nn <- st[st$type == "N", ]; pt <- intersect(tt$participant, nn$participant)
  kT <- tt$key[match(pt, tt$participant)]; kN <- nn$key[match(pt, nn$participant)]
  if (anyNA(match(c(kT, kN), sc$key))) stop("Scores missing for some pair samples")
  dS <- (sc$stromal[match(kT, sc$key)] - sc$stromal[match(kN, sc$key)]) / 1000
  dI <- (sc$immune[match(kT, sc$key)] - sc$immune[match(kN, sc$key)]) / 1000
  list(participant = pt, kT = kT, kN = kN, dS = dS, dI = dI)
}
fit21 <- function(d, dS, dI) {        # d: pair differences (T - N); returns unadjusted and adjusted intercepts with 95% CI and the two slopes
  ok <- is.finite(d) & is.finite(dS) & is.finite(dI); n <- sum(ok)
  if (n < 20L) return(NULL)
  f0 <- stats::lm(d[ok] ~ 1); f1 <- stats::lm(d[ok] ~ dS[ok] + dI[ok])
  c0 <- stats::confint(f0)[1, ]; c1 <- stats::confint(f1)[1, ]; s1 <- summary(f1)$coefficients
  data.frame(n = n, change_unadj = unname(stats::coef(f0)[1]), lo_unadj = c0[[1]], hi_unadj = c0[[2]], change_adj = unname(stats::coef(f1)[1]), lo_adj = c1[[1]], hi_adj = c1[[2]],
             slope_stromal = s1[2, 1], p_stromal = s1[2, 4], slope_immune = s1[3, 1], p_immune = s1[3, 4], stringsAsFactors = FALSE)
}
bulk_label21 <- function(f) {
  if (is.null(f)) return("Not_testable")
  if (f$lo_unadj <= 0 && f$hi_unadj >= 0) return("No_change_unadjusted")
  r <- f$change_adj / f$change_unadj
  adj_ok <- (f$lo_adj > 0 || f$hi_adj < 0) && sign(f$change_adj) == sign(f$change_unadj)
  if (adj_ok && r >= 0.5) "Kept_after_adjustment" else "Shrinks_after_adjustment"
}
reading21 <- function(loc_label, bulk) {
  if (bulk %in% c("Not_testable", "No_change_unadjusted") || !grepl("^Localised_", loc_label)) return("Not_informative")
  cmp <- sub("^Localised_", "", loc_label)
  if (cmp == "EpiTum") { if (bulk == "Kept_after_adjustment") "Consistent_epithelial_tumour" else "Not_consistent" }
  else { if (bulk == "Shrinks_after_adjustment") "Consistent_stroma_immune" else "Not_consistent" }
}
# Part 3 controls: (a) positive: PTPRC RNA change follows the immune score difference and COL1A2 RNA change the stromal one (one-sided p < 0.025); (b) null: scores of the pairs permuted jointly
pos_ctrl3_21 <- function(dP, dC, dS, dI) {
  fp <- fit21(dP, dS, dI); fc <- fit21(dC, dS, dI)
  r <- data.frame(gene = c("PTPRC", "COL1A2"), score = c("immune", "stromal"), slope = c(fp$slope_immune, fc$slope_stromal), p_two = c(fp$p_immune, fc$p_stromal), stringsAsFactors = FALSE)
  r$p_one <- ifelse(r$slope > 0, r$p_two / 2, 1 - r$p_two / 2); r$pass <- r$slope > 0 & r$p_one < 0.025
  list(table = r, verdict = if (all(r$pass)) "PASSED" else "FAILED")
}
null3_21 <- function(Dm, dS, dI, seedbase, nrep) {      # Dm: pairs x tests matrix of differences; rate = share of slope tests (stromal and immune) with p < 0.05 after permuting the scores
  n <- length(dS); hs <- matrix(FALSE, nrep, ncol(Dm), dimnames = list(NULL, colnames(Dm))); hi <- hs
  for (r in seq_len(nrep)) {
    set.seed(seedbase + r); p <- sample.int(n)
    for (j in seq_len(ncol(Dm))) { f <- fit21(Dm[, j], dS[p], dI[p]); hs[r, j] <- !is.null(f) && f$p_stromal < 0.05; hi[r, j] <- !is.null(f) && f$p_immune < 0.05 }
  }
  list(rate = mean(c(hs, hi)), by_test = (colMeans(hs) + colMeans(hi)) / 2)
}
