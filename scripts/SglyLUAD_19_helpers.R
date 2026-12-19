# SglyLUAD_19_helpers.R  (SglyLUAD, script 19)  -- functions only, no side effects. Sourced by SglyLUAD_19_enrich_atlas.R after an md5 check.
# Written 2026-10-29. Run with R 4.6.0.

fmt19 <- function(x) format(x, big.mark = ",", scientific = FALSE)
T19 <- function(x) !is.na(x) & x                                   # NA counts as FALSE
wr19 <- function(x, f) { utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); unname(tools::md5sum(f)) }
cmd5_19 <- function(x) { tf <- tempfile(); on.exit(unlink(tf)); utils::write.table(x, tf, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); unname(tools::md5sum(tf)) }
rd19 <- function(f) utils::read.delim(f, sep = "\t", header = TRUE, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
rdgz19 <- function(f) utils::read.delim(gzfile(f), sep = "\t", header = TRUE, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE,
                                        colClasses = "character", fill = TRUE, na.strings = character(0))
xl19 <- function(f, sheet, skip) as.data.frame(readxl::read_excel(f, sheet = sheet, skip = skip, col_types = "text"), stringsAsFactors = FALSE)
need19 <- function(df, cols, what) { m <- setdiff(cols, names(df)); if (length(m)) stop(what, ": missing columns: ", paste(m, collapse = ", ")); invisible(TRUE) }

# ------------------------------------------------------------------ comparison tables and gene sets ------------------------------------------------------------------
# tab: data.frame with gene, a label column and a log2FC column. A glycoform is tested if both are present.
make_set19 <- function(name, tab, lab, fc, flag_labels, kind) {
  need19(tab, c("gene", lab, fc), name)
  ok <- !is.na(tab[[lab]]) & is.finite(tab[[fc]]) & !is.na(tab$gene) & nzchar(tab$gene)
  d <- tab[ok, , drop = FALSE]
  nt <- table(d$gene); bg <- names(nt)
  fl <- bg %in% unique(d$gene[d[[lab]] %in% flag_labels])
  list(name = name, kind = kind, bg = bg, flag = stats::setNames(fl, bg), ntest = stats::setNames(as.integer(nt[bg]), bg), n_glycoforms = sum(ok))
}

# gene symbol -> UniProt accession: first the single accession of the mapped sites in table 06; else the single UniProt entry with that primary gene name.
gene_to_acc19 <- function(genes, f06, up) {
  a06 <- unique(f06[f06$status == "mapped" & !is.na(f06$uniprot), c("gene", "uniprot")])
  n06 <- table(a06$gene); one <- names(n06)[n06 == 1L]
  m1 <- stats::setNames(a06$uniprot[match(one, a06$gene)], one)
  rest <- setdiff(genes, names(m1))
  ug <- data.frame(acc = up[["Entry"]], gene = up[["Gene Names (primary)"]], stringsAsFactors = FALSE)
  ug <- ug[ug$gene %in% rest & nzchar(ug$gene), , drop = FALSE]
  ng <- table(ug$gene); u1 <- names(ng)[ng == 1L]
  m2 <- stats::setNames(ug$acc[match(u1, ug$gene)], u1)
  out <- c(m1, m2)
  list(map = out[intersect(genes, names(out))], n_sites = sum(genes %in% names(m1)), n_stream = sum(genes %in% names(m2)), n_none = sum(!genes %in% names(out)))
}

# ------------------------------------------------------------------ annotation: GO (GAF + OBO, is_a propagation) and Reactome (All_Levels) ------------------------------------------------------------------
read_gaf19 <- function(f, accs) {
  L <- readLines(gzfile(f), warn = FALSE)
  L <- L[!startsWith(L, "!")]
  a <- sub("^[^\t]*\t([^\t]*)\t.*$", "\\1", L)
  L <- L[a %in% accs]
  sp <- strsplit(L, "\t", fixed = TRUE)
  if (!length(sp) || !all(lengths(sp) >= 15L)) stop("GAF: no usable lines or fewer than 15 columns")
  g <- function(k) vapply(sp, function(x) x[[k]], "")
  d <- data.frame(acc = g(2), qual = g(4), go = g(5), aspect = g(9), stringsAsFactors = FALSE)
  d[!grepl("NOT", d$qual, fixed = TRUE), c("acc", "go", "aspect"), drop = FALSE]
}
read_obo19 <- function(f) {
  L <- readLines(f, warn = FALSE)
  st <- grepl("^\\[", L); blk <- cumsum(st); stype <- L[which(st)]
  inT <- blk > 0L & (stype[pmax(blk, 1L)] == "[Term]")
  Lt <- L[inT]; bt <- blk[inT]
  isid <- grepl("^id: GO:", Lt); ids <- sub("^id: ", "", Lt[isid]); idb <- bt[isid]
  id_of <- stats::setNames(ids, as.character(idb))
  inm <- grepl("^name: ", Lt); ins <- grepl("^namespace: ", Lt)
  ob <- unique(bt[grepl("^is_obsolete: true", Lt)])
  ia <- grepl("^is_a: GO:", Lt)
  edges <- data.frame(child = unname(id_of[as.character(bt[ia])]), parent = sub("^is_a: (GO:[0-9]+).*$", "\\1", Lt[ia]), stringsAsFactors = FALSE)
  term <- data.frame(id = ids, name = sub("^name: ", "", Lt[inm])[match(idb, bt[inm])], ns = sub("^namespace: ", "", Lt[ins])[match(idb, bt[ins])],
                     obsolete = idb %in% ob, stringsAsFactors = FALSE)
  list(term = term, edges = edges[!is.na(edges$child), , drop = FALSE])
}
read_rx19 <- function(f) {
  d <- utils::read.delim(f, header = FALSE, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE, col.names = c("acc", "id", "url", "name", "evidence", "species"))
  d <- d[d$species == "Homo sapiens" & grepl("^R-HSA-", d$id), , drop = FALSE]
  d$acc <- sub("-[0-9]+$", "", d$acc)
  unique(d[, c("acc", "id", "name")])
}
sparse19 <- function(pairs, U) {                                  # pairs: gene, term -> sparse gene x term incidence over the universe U
  pairs <- unique(pairs[pairs$gene %in% U, c("gene", "term"), drop = FALSE])
  terms <- sort(unique(pairs$term))
  Matrix::sparseMatrix(i = match(pairs$gene, U), j = match(pairs$term, terms), x = 1, dims = c(length(U), length(terms)), dimnames = list(U, terms))
}
build_fam19 <- function(acc_map, gaf, obo, rx) {
  a2g <- data.frame(gene = names(acc_map), acc = unname(acc_map), stringsAsFactors = FALSE); U <- a2g$gene
  tid <- obo$term$id[!obo$term$obsolete]
  go <- unique(gaf[gaf$go %in% tid, c("acc", "go")])
  par <- split(obo$edges$parent, obo$edges$child)
  memo <- new.env(hash = TRUE)
  anc <- function(t) { r <- memo[[t]]; if (!is.null(r)) return(r)
    r <- unique(c(t, unlist(lapply(par[[t]], anc), use.names = FALSE))); memo[[t]] <- r; r }
  ut <- unique(go$go); al <- stats::setNames(lapply(ut, anc), ut)
  pr <- unique(data.frame(acc = rep(go$acc, lengths(al[go$go])), term = unlist(al[go$go], use.names = FALSE), stringsAsFactors = FALSE))
  pr <- merge(pr, a2g, by = "acc")
  nsm <- stats::setNames(obo$term$ns, obo$term$id); nmm <- stats::setNames(obo$term$name, obo$term$id)
  fam <- list(); fam_ns <- c(GO_BP = "biological_process", GO_MF = "molecular_function", GO_CC = "cellular_component")
  for (nm in names(fam_ns)) {
    p <- pr[nsm[pr$term] %in% fam_ns[[nm]], c("gene", "term"), drop = FALSE]
    G <- sparse19(p, U); fam[[nm]] <- list(G = G, names = nmm[colnames(G)])
  }
  rp <- merge(rx, a2g, by = "acc"); rp <- data.frame(gene = rp$gene, term = rp$id, stringsAsFactors = FALSE)
  G <- sparse19(rp, U); rn <- unique(rx[, c("id", "name")])
  fam[["Reactome"]] <- list(G = G, names = stats::setNames(rn$name, rn$id)[colnames(G)])
  fam
}

# ------------------------------------------------------------------ enrichment engine ------------------------------------------------------------------
STRAT_EDGES19 <- c(2, 4, 8, 16)            # strata of tested glycoforms per gene: 1 | 2-3 | 4-7 | 8-15 | >= 16
design19 <- function(set, Gf, size_range = c(10, 500), annotated_only = TRUE) {
  U <- rownames(Gf); g <- intersect(set$bg, U)
  if (annotated_only) { ann <- Matrix::rowSums(Gf) > 0; names(ann) <- U; g <- g[ann[g]] }
  G <- Gf[match(g, U), , drop = FALSE]
  nb <- Matrix::colSums(G); keep <- nb >= size_range[1] & nb <= size_range[2]
  if (!any(keep)) stop("design19: no term with a background size inside the range for set ", set$name)
  G <- G[, keep, drop = FALSE]; nb <- nb[keep]
  strat <- findInterval(set$ntest[g], STRAT_EDGES19) + 1L
  S <- matrix(0, length(g), 5L); S[cbind(seq_along(g), strat)] <- 1
  list(genes = g, G = G, nb = as.numeric(nb), S = S, strat = strat, terms = colnames(G), N1s = as.matrix(Matrix::crossprod(G, S)),
       ns = colSums(S), n = length(g), flag = unname(set$flag[g]))
}
test19 <- function(des, fl) {              # one-sided Fisher (greater) and one-sided Mantel-Haenszel over the 5 strata; fl = logical flags aligned with des$genes
  fl <- as.numeric(fl); n <- des$n; K <- sum(fl)
  Ks <- as.numeric(crossprod(des$S, fl))
  As <- as.matrix(Matrix::crossprod(des$G, des$S * fl))
  N1s <- des$N1s; ns <- des$ns; nT <- nrow(As); nS <- length(ns)
  a <- rowSums(As); N1 <- rowSums(N1s)
  pF <- stats::phyper(a - 1, K, n - K, N1, lower.tail = FALSE)
  orF <- ((a + 0.5) * (n - N1 - K + a + 0.5)) / ((N1 - a + 0.5) * (K - a + 0.5))
  use <- which(ns > 1)
  nsM <- matrix(ns, nT, nS, byrow = TRUE); KsM <- matrix(Ks, nT, nS, byrow = TRUE); den <- pmax(nsM, 1)
  E <- N1s * KsM / den
  V <- N1s * (nsM - N1s) * KsM * (nsM - KsM) / pmax(nsM^2 * (nsM - 1), 1)
  num <- rowSums((As - E)[, use, drop = FALSE]); v <- rowSums(V[, use, drop = FALSE])
  cc <- sign(num) * pmin(abs(num), 0.5)
  z <- ifelse(v > 0, (num - cc) / sqrt(v), 0)
  pM <- stats::pnorm(z, lower.tail = FALSE)
  Rm <- rowSums((As * (nsM - N1s - KsM + As) / den)[, use, drop = FALSE])
  Qm <- rowSums(((N1s - As) * (KsM - As) / den)[, use, drop = FALSE])
  orM <- ifelse(Qm > 0, Rm / Qm, ifelse(Rm > 0, Inf, NA_real_))
  data.frame(term = des$terms, bg = des$nb, N1 = N1, a = a, K = K, n = n, p_fisher = pF, or_fisher = orF, z_mh = z, p_mh = pM, or_mh = orM, stringsAsFactors = FALSE)
}
call19 <- function(r) {                    # BH inside the family; Enriched needs both tests, OR > 1 in both and >= 3 flagged genes in the term
  bhf <- stats::p.adjust(r$p_fisher, "BH"); bhm <- stats::p.adjust(r$p_mh, "BH")
  enr <- T19(bhf < 0.05) & T19(bhm < 0.05) & r$a >= 3 & T19(r$or_fisher > 1) & T19(r$or_mh > 1)
  fo <- T19(bhf < 0.05) & !enr & T19(r$or_fisher > 1)
  list(bh_fisher = bhf, bh_mh = bhm, enr = enr, fo = fo)
}
size_class19 <- function(bg) as.character(cut(bg, c(9, 30, 100, 500), labels = c("small", "medium", "large")))
CLASS_RANGE19 <- list(small = c(10, 30), medium = c(31, 100), large = c(101, 500))

# ------------------------------------------------------------------ controls (each analysis has its own control) ------------------------------------------------------------------
set_null19 <- function(set, desl) {        # per-stratum flag probabilities of the real set (genes that have any annotation in at least one family)
  g <- unique(unlist(lapply(desl, function(d) d$genes)))
  strat <- findInterval(set$ntest[g], STRAT_EDGES19) + 1L
  p <- vapply(1:5, function(s) if (any(strat == s)) mean(set$flag[g][strat == s]) else 0, 0)
  list(genes = g, strat = stats::setNames(strat, g), p = p)
}
sim_null19 <- function(nul, desl, seed) {  # one null repeat: flags drawn from the stratum rates only; returns per family Enriched-any and Fisher-any
  set.seed(seed)
  fl <- stats::rbinom(length(nul$genes), 1L, nul$p[nul$strat]) == 1L; names(fl) <- nul$genes
  vapply(desl, function(d) { cl <- call19(test19(d, fl[d$genes])); c(enr = any(cl$enr), fis = any(T19(cl$bh_fisher < 0.05))) }, c(enr = FALSE, fis = FALSE))
}
sim_plant19 <- function(nul, des, cls, OR, seed) {   # one planted repeat: a random term of the size class gets odds x OR; returns recovery by the pre-specified rule
  set.seed(seed)
  rg <- CLASS_RANGE19[[cls]]; elig <- which(des$nb >= rg[1] & des$nb <= rg[2])
  if (!length(elig)) return(c(enr = NA, fis = NA))
  j <- elig[sample.int(length(elig), 1L)]
  inT <- as.vector(des$G[, j]) > 0
  p0 <- pmin(pmax(nul$p[nul$strat[des$genes]], 0.001), 0.999)
  p1 <- ifelse(inT, OR * p0 / (1 - p0 + OR * p0), p0)
  fl <- stats::rbinom(length(p1), 1L, p1) == 1L
  cl <- call19(test19(des, fl))
  c(enr = cl$enr[j], fis = cl$enr[j] || cl$fo[j])
}
run_enrich_controls19 <- function(sets, des, seed_null, seed_plant, n_null, n_plant, OR) {
  fams <- names(des[[1]]); nul_l <- list(); out_n <- list(); out_p <- list(); ix <- 0L
  for (si in seq_along(sets)) {
    s <- sets[[si]]; desl <- des[[s$name]]; nul <- set_null19(s, desl); nul_l[[s$name]] <- nul
    for (r in seq_len(n_null)) { v <- sim_null19(nul, desl, seed_null + 1000L * si + r)
      out_n[[length(out_n) + 1L]] <- data.frame(set = s$name, rep = r, enr = any(v["enr", ]), fis = any(v["fis", ])) }
    for (fi in seq_along(fams)) for (ci in seq_along(CLASS_RANGE19)) for (k in seq_len(n_plant)) {
      sd <- seed_plant + 1000L * si + ((fi - 1L) * length(CLASS_RANGE19) + (ci - 1L)) * n_plant + k
      v <- sim_plant19(nul, desl[[fams[fi]]], names(CLASS_RANGE19)[ci], OR, sd)
      out_p[[length(out_p) + 1L]] <- data.frame(set = s$name, family = fams[fi], cls = names(CLASS_RANGE19)[ci], rep = k, enr = v[["enr"]], fis = v[["fis"]], stringsAsFactors = FALSE) }
  }
  list(null = do.call(rbind, out_n), plant = do.call(rbind, out_p))
}
summ_controls19 <- function(cr) {
  nl <- cr$null; pl <- cr$plant
  fp_all <- mean(nl$enr); fp_fis <- mean(nl$fis)
  fp_set <- tapply(nl$enr, nl$set, mean)
  rec <- do.call(rbind, lapply(split(pl, list(pl$set, pl$cls), drop = TRUE), function(d)
    data.frame(set = d$set[1], cls = d$cls[1], n = sum(!is.na(d$enr)), recovery_enriched = mean(as.numeric(d$enr), na.rm = TRUE),
               recovery_fisher_any = mean(as.numeric(d$fis), na.rm = TRUE), stringsAsFactors = FALSE)))
  rownames(rec) <- NULL
  list(fp_all = fp_all, fp_fisher_any = fp_fis, fp_set = fp_set, recovery = rec)
}

# ------------------------------------------------------------------ UniProt / SURFY / N-GlycositeAtlas parsers ------------------------------------------------------------------
parse_carbo19 <- function(acc, txt) {      # N-linked CARBOHYD entries of the UniProt "Glycosylation" column -> acc, pos, exp (ECO:0000269 = experimental)
  ok <- !is.na(txt) & nzchar(txt)
  parts <- strsplit(txt[ok], "; CARBOHYD ", fixed = TRUE); n <- lengths(parts)
  p <- sub("^CARBOHYD ", "", unlist(parts, use.names = FALSE)); a <- rep(acc[ok], n)
  pos <- suppressWarnings(as.integer(sub(";.*$", "", p)))
  keep <- !is.na(pos) & grepl("N-linked", p, fixed = TRUE)
  data.frame(acc = a[keep], pos = pos[keep], exp = grepl("ECO:0000269", p[keep], fixed = TRUE), stringsAsFactors = FALSE)
}
parse_topo_up19 <- function(acc, txt) {    # UniProt "Topological domain" -> acc, start, end, note
  ok <- !is.na(txt) & nzchar(txt)
  parts <- strsplit(txt[ok], "; TOPO_DOM ", fixed = TRUE); n <- lengths(parts)
  p <- sub("^TOPO_DOM ", "", unlist(parts, use.names = FALSE)); a <- rep(acc[ok], n)
  rng <- sub(";.*$", "", p)
  st <- suppressWarnings(as.integer(sub("\\..*$", "", rng))); en <- suppressWarnings(as.integer(sub("^.*\\.\\.", "", rng)))
  note <- ifelse(grepl("/note=\"", p, fixed = TRUE), sub("^.*/note=\"([^\"]*)\".*$", "\\1", p), NA_character_)
  keep <- !is.na(st) & !is.na(en)
  data.frame(acc = a[keep], start = st[keep], end = en[keep], note = note[keep], stringsAsFactors = FALSE)
}
parse_topo_surfy19 <- function(name, topo) {   # SURFY topology "NC:1-145;TM:146-171;CY:172-178" -> name, type, start, end
  parts <- strsplit(topo, ";", fixed = TRUE); n <- lengths(parts); p <- unlist(parts, use.names = FALSE)
  r <- sub("^[A-Z]+:", "", p)
  data.frame(name = rep(name, n), type = sub(":.*$", "", p), start = suppressWarnings(as.integer(sub("-.*$", "", r))),
             end = suppressWarnings(as.integer(sub("^.*-", "", r))), stringsAsFactors = FALSE)
}
call_at19 <- function(lst, key, pos, f_lo, f_hi, f_val) {   # value of the segment that covers pos for one protein key (NA if none)
  if (is.na(key) || is.na(pos)) return(NA_character_)
  d <- lst[[key]]; if (is.null(d)) return(NA_character_)
  h <- which(d[[f_lo]] <= pos & pos <= d[[f_hi]]); if (!length(h)) NA_character_ else as.character(d[[f_val]][h[1]])
}

# ------------------------------------------------------------------ part 2 shortlist and part 3 atlas ------------------------------------------------------------------
site_table19 <- function(t04) {           # one row per site tested on the protein-adjusted matrix
  d <- t04[!is.na(t04$label_adj) & is.finite(t04$logFC_adj), , drop = FALSE]
  sid <- sort(unique(d$site_id))
  ag <- data.frame(site_id = sid, gene = d$gene[match(sid, d$site_id)], stringsAsFactors = FALSE)
  ag$n_tested <- as.integer(table(factor(d$site_id, levels = sid)))
  ag$n_up <- as.integer(table(factor(d$site_id[d$label_adj == "Changed_up"], levels = sid)))
  ag$n_down <- as.integer(table(factor(d$site_id[d$label_adj == "Changed_down"], levels = sid)))
  ag$direction <- ifelse(ag$n_up + ag$n_down == 0L, "not_changed", ifelse(ag$n_down == 0L, "up", ifelse(ag$n_up == 0L, "down", "mixed")))
  ch <- d[d$label_adj %in% c("Changed_up", "Changed_down"), , drop = FALSE]; ch <- ch[order(ch$site_id, -abs(ch$logFC_adj)), , drop = FALSE]
  b <- ch[!duplicated(ch$site_id), , drop = FALSE]; m <- match(ag$site_id, b$site_id)
  ag$top_glycan <- b$glycan[m]; ag$top_logFC_adj <- b$logFC_adj[m]; ag$top_fdr_adj <- b$fdr_adj[m]
  ag
}
regly_desc19 <- function(g) {              # plain-language description of a composition N#H#F#S#G# (isomers cannot be told from a composition)
  rx <- "^N([0-9]+)H([0-9]+)F([0-9]+)S([0-9]+)G([0-9]+)$"
  stopifnot(all(grepl(rx, g)))
  nN <- as.integer(sub(rx, "\\1", g)); nH <- as.integer(sub(rx, "\\2", g)); nF <- as.integer(sub(rx, "\\3", g)); nS <- as.integer(sub(rx, "\\4", g)); nG <- as.integer(sub(rx, "\\5", g))
  type <- ifelse(nN == 2L & nH >= 5L & nF == 0L & nS == 0L, "oligomannose-like",
          ifelse(nN == 2L, "paucimannose-like or truncated core",
          ifelse(nN == 3L, "hybrid-type or mono-antennary complex (composition cannot tell)",
                 sprintf("complex-type, %d HexNAc (bi- to %d-antennary or bisected; composition cannot tell)", nN, nN - 1L))))
  sprintf("%d HexNAc, %d Hex, %d fucose, %d sialic acid (NeuAc), %d NeuGc: %s", nN, nH, nF, nS, nG, type)
}
