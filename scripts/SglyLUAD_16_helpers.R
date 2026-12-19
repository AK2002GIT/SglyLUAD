# SglyLUAD_16_helpers.R  (part of script 16; sourced at the start of every section of SglyLUAD_16_decompose.R)
# SglyLUAD. Written 2026-10-27.
# Constants and functions fixed by the pre-specification block in SglyLUAD_16_decompose.R (fixed 2026-10-27, decisions 1A, 2A, 3A).
# SglyLUAD_13_helpers.R is used as it is (md5 checked here); it sources SglyLUAD_05_helpers.R, SglyLUAD_04_helpers.R and SglyLUAD_03_helpers.R (md5 checked there). SglyLUAD_16_vc.R holds the plain model functions.
# Finished scripts are never modified. Added after the primary analysis: nothing here changes a B or C label.

ROOT16 <- local({ e <- Sys.getenv("SGLYLUAD_ROOT"); if (!nzchar(e)) { a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); w <- normalizePath(getwd(), "/"); e <- if (length(a)) dirname(dirname(normalizePath(a[1], "/"))) else if (basename(w) == "scripts") dirname(w) else w; if (!dir.exists(file.path(e, "scripts"))) stop("Set the working directory to the Codework_SglyLUAD folder (or set SGLYLUAD_ROOT)."); Sys.setenv(SGLYLUAD_ROOT = e) }; e })
H13_MD5_16 <- "ca589b96646e8f53f98513dfd3d242fc"
if (unname(tools::md5sum(file.path(ROOT16, "scripts/SglyLUAD_13_helpers.R"))) != H13_MD5_16) stop("SglyLUAD_13_helpers.R md5 differs from the expected value. Stopping.")
source(file.path(ROOT16, "scripts/SglyLUAD_13_helpers.R"))    # gives glycan_counts, load_inputs, md5_check_02, MIN_N, MIN_FRAC, fmt, PROC and, through 05/04/03, the project test functions
VC_FILE16 <- file.path(ROOT16, "scripts/SglyLUAD_16_vc.R")
source(VC_FILE16)
if (!requireNamespace("lme4", quietly = TRUE)) { cat("lme4 is not installed; installing it from CRAN (once).\n"); utils::install.packages("lme4", repos = "https://cloud.r-project.org") }
if (!requireNamespace("lme4", quietly = TRUE)) stop("lme4 is not available. Stopping.")
TB16 <- file.path(ROOT16, "results/tables")

# ---- model and design constants (pre-specification points 2 to 4) ----
MIN_SITE_GLY   <- 2L        # a site enters if >= 2 of its glycoforms are tested (the site and glycoform levels are not separable otherwise)
MIN_CELLS_DET  <- 20L       # exact split: a glycoform needs >= 20 pairs in which its site has >= 2 measured glycoforms
S1_MIN_GLY     <- 4L        # sensitivity 1: sites with >= 4 tested glycoforms
S3_CAP_GLY     <- 20L       # sensitivity 3: at most 20 randomly chosen glycoforms per site
S2_FRAC        <- 0.25      # sensitivity 2: a random quarter of the genes, with and without the pair interaction terms
READ_THR       <- 0.10      # reading rule: a part is Substantial if its 95% CI lower bound >= 0.10, Small if its upper bound < 0.10
# ---- controls (point 5) ----
NOISE16 <- 0.6; PAIR16 <- 0.3; ABN16 <- 0.3     # planted cell noise sd (from the reported moderated se 0.07 x sqrt(78 pairs)), pair shift sd, gene-by-pair noise of the abundance part
N_REP_K <- 5L; K_FRAC <- 0.25; K_TOL <- 0.05; K_NULL_SD <- 0.05
SCEN16 <- data.frame(name = c("prot", "site", "glyc", "comp", "null", "abund"),
                     sd_gene = c(0.8, 0.3, 0.3, 0.4, 0, 0.3), sd_site = c(0.4, 0.8, 0.3, 0.4, 0, 0.3), sd_gly = c(0.3, 0.3, 0.8, 0.4, 0, 0.3),
                     comp_var = c(0, 0, 0, 0.16, 0, 0), abund_sd = c(0, 0, 0, 0, 0, 0.6), stringsAsFactors = FALSE)
# ---- bootstrap (point 6) ----
BOOT_MAX <- 100L; BOOT_MIN <- 42L; BOOT_BUDGET_S <- 1800
NC16 <- suppressWarnings(parallel::detectCores()); if (is.na(NC16)) NC16 <- 2L
NW16 <- max(1L, min(4L, NC16 - 1L))

# ---- seeds (point 7) ----
SETS16 <- list(A = list(name = "A", K = 24300000L), B = list(name = "B", K = 24400000L))
BOOT_BASE16 <- 24500000L; SUB_SEED16 <- 24600000L
EARLIER16 <- c(20261021L, 20261022L, seq(20300000L, 24200000L, by = 100000L))
all_seeds16 <- function(st) c(st$K + 1000L * rep(seq_len(nrow(SCEN16)), each = N_REP_K) + rep(seq_len(N_REP_K), nrow(SCEN16)), st$K + 90000L)
check_seeds16 <- function() {
  a <- all_seeds16(SETS16$A); b <- all_seeds16(SETS16$B); bt <- BOOT_BASE16 + seq_len(BOOT_MAX); sb <- SUB_SEED16 + 1:2
  earlier <- as.vector(outer(EARLIER16, 0:99999, "+"))
  bases <- c(SETS16$A$K, SETS16$B$K, BOOT_BASE16, SUB_SEED16)
  dd <- abs(outer(bases, bases, "-")); diag(dd) <- Inf
  stopifnot(!anyDuplicated(c(a, b, bt, sb)), !any(c(a, b, bt, sb) %in% earlier), !(1L %in% c(a, b, bt, sb)), min(dd) >= 100000L, min(bases) - max(EARLIER16) >= 100000L)
  length(c(a, b, bt, sb))
}

# ---- set-up: analysis set, pair differences, centring ----
setup16 <- function() {
  md5_check_02()
  inp <- load_inputs(); info <- glycan_counts(inp$info)
  stopifnot(all(c("id", "gene", "site_id", "fuc_bin", "sia_bin", "hexnac_bin") %in% names(info)))
  rows0 <- inp$rA                                                        # glycoforms tested in tumour vs normal on the protein-adjusted matrix (has a protein value)
  ns <- table(info$site_id[rows0])
  rows <- rows0[info$site_id[rows0] %in% names(ns)[ns >= MIN_SITE_GLY]]
  U <- inp$U[rows, inp$tc, drop = FALSE] - inp$U[rows, inp$nc, drop = FALSE]
  A <- inp$A[rows, inp$tc, drop = FALSE] - inp$A[rows, inp$nc, drop = FALSE]
  valid <- !is.na(A)
  if (any(valid & is.na(U))) stop("A pair difference exists on the adjusted matrix but not on the unadjusted matrix. Stopping.")
  U[!valid] <- NA; A[!valid] <- NA
  mU <- apply(U, 2, stats::median, na.rm = TRUE); mA <- apply(A, 2, stats::median, na.rm = TRUE)
  Uc <- sweep(U, 2, mU); Ac <- sweep(A, 2, mA)
  ir <- info[rows, , drop = FALSE]
  if (anyNA(ir$gene) || anyNA(ir$site_id) || anyDuplicated(ir$id)) stop("Missing gene or site, or a repeated glycoform id, in the analysis set. Stopping.")
  list(inp = inp, info = info, rows0 = rows0, rows = rows, ir = ir, gene = ir$gene, site = ir$site_id, gid = ir$id, Uc = Uc, Ac = Ac, mU = mU, mA = mA, valid = valid)
}
# cell table for a subset of the analysis set (sel = positions in S$rows); covariates are centred again inside the subset
make_cells16 <- function(S, sel = seq_len(length(S$rows))) {
  ir <- S$ir[sel, , drop = FALSE]
  Xc <- comp_matrix(ir)
  cells <- build_cells(S$Uc[sel, , drop = FALSE], S$Ac[sel, , drop = FALSE], ir$gene, ir$site_id, ir$id, Xc)
  list(cells = cells, ccols = colnames(Xc), clabels = attr(Xc, "labels"), sel = sel)
}
counts16 <- function(S, cm) {
  c(glycoforms_rA = length(S$rows0), glycoforms_in_sites_ge2 = length(S$rows), sites = length(unique(S$site)), genes = length(unique(S$gene)), cells = nrow(cm$cells),
    pairs_min = min(rowSums(S$valid)), pairs_median = stats::median(rowSums(S$valid)), pairs_max = max(rowSums(S$valid)),
    glyco_per_site_median = stats::median(as.numeric(table(S$site))), glyco_per_site_max = max(table(S$site)), sites_per_gene_median = stats::median(tapply(S$site, S$gene, function(x) length(unique(x)))))
}

# ---- the four models of one cell table; U = unadjusted, A = protein-adjusted; comp = with the composition covariates ----
fit_models16 <- function(cm) {
  M <- list()
  M$U     <- fit_vc(cm$cells, "y",  character(0))
  M$Ucomp <- fit_vc(cm$cells, "y",  cm$ccols, theta0 = M$U$theta)
  M$A     <- fit_vc(cm$cells, "yA", character(0), theta0 = M$U$theta)
  M$Acomp <- fit_vc(cm$cells, "yA", cm$ccols, theta0 = M$A$theta)
  M
}
vc_row <- function(model, f, cells, ccols, label = "") {
  v <- vc_vars(f$fit); fx <- fixed_var(cells, f$fit, ccols); s <- shares16(v, fx$v)
  data.frame(model = model, subset = label, n_cells = nrow(cells), n_glycoforms = nlevels(cells$gly), n_sites = nlevels(cells$site), n_genes = nlevels(cells$gene),
             var_gene = s[["var_gene"]], var_site = s[["var_site"]], var_gly = s[["var_gly"]], var_shared = s[["var_shared"]], var_resid = s[["var_resid"]],
             share_gene = s[["share_gene"]], share_site = s[["share_site"]], share_gly_total = s[["share_gly_total"]], share_gly_shared = s[["share_gly_shared"]],
             share_gly_specific = s[["share_gly_specific"]], singular = f$singular, conv_opt = f$conv_opt, seconds = round(f$seconds, 1), stringsAsFactors = FALSE)
}

# ---- cluster ----
start_cluster16 <- function(globals, nw = NW16) {
  cl <- parallel::makeCluster(nw)
  parallel::clusterCall(cl, function(f) { source(f); NULL }, VC_FILE16)
  parallel::clusterCall(cl, worker_init, globals)
  cl
}

# ---- controls: planted shares on a random quarter of the real design ----
run_controls16 <- function(cm, set, nw = NW16) {
  set.seed(set$K + 90000L)
  gq <- sample(levels(cm$cells$gene), ceiling(K_FRAC * nlevels(cm$cells$gene)))
  cq <- droplevels(cm$cells[cm$cells$gene %in% gq, ])
  jobs <- unlist(lapply(seq_len(nrow(SCEN16)), function(s) lapply(seq_len(N_REP_K), function(r) list(s, r))), recursive = FALSE)
  cl <- start_cluster16(list(cq_W = cq, scen_W = SCEN16, ccols_W = cm$ccols, NOISE_W = NOISE16, PAIR_W = PAIR16, ABN_W = ABN16, KSEED_W = set$K), nw)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE))
  t0 <- Sys.time()
  res <- do.call(rbind, parallel::parLapply(cl, jobs, ctl_task16))
  # determinism check: the first repeat of every scenario again
  jobs1 <- Filter(function(j) j[[2]] == 1L, jobs)
  res2 <- do.call(rbind, parallel::parLapply(cl, jobs1, ctl_task16))
  a1 <- res[res$rep == 1L, ]; rownames(a1) <- NULL; rownames(res2) <- NULL
  det <- identical(a1, res2)
  list(tab = res, deterministic = det, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")), n_cells = nrow(cq), n_genes = nlevels(cq$gene), n_sites = nlevels(cq$site), n_gly = nlevels(cq$gly))
}
judge_K <- function(tab) {
  rows <- list()
  add <- function(sc, measure, err, rule) rows[[length(rows) + 1L]] <<- data.frame(scenario = sc, measure = measure, median_value = err, rule = rule, pass = !is.na(err) && err <= (if (rule == "null_sd") K_NULL_SD else K_TOL), stringsAsFactors = FALSE)
  me <- function(d, a, b) stats::median(abs(d[[a]] - d[[b]]))
  for (sc in c("prot", "site", "glyc")) { d <- tab[tab$scenario == sc, ]
    add(sc, "share_gene", me(d, "es_gene", "pl_gene"), "abs_error"); add(sc, "share_site", me(d, "es_site", "pl_site"), "abs_error"); add(sc, "share_gly_total", me(d, "es_gly_total", "pl_gly_total"), "abs_error") }
  d <- tab[tab$scenario == "comp", ]
  add("comp", "share_gene", me(d, "es_gene", "pl_gene"), "abs_error"); add("comp", "share_site", me(d, "es_site", "pl_site"), "abs_error")
  add("comp", "share_gly_specific", me(d, "es_gly_specific", "pl_gly_specific"), "abs_error"); add("comp", "share_gly_shared", me(d, "es_gly_shared", "pl_gly_shared"), "abs_error")
  d <- tab[tab$scenario == "null", ]
  add("null", "sd_gene", stats::median(d$sd_gene), "null_sd"); add("null", "sd_site", stats::median(d$sd_site), "null_sd"); add("null", "sd_gly_all", stats::median(d$sd_gly_all), "null_sd")
  d <- tab[tab$scenario == "abund", ]
  add("abund", "explained_gene", me(d, "expl_est", "expl_planted"), "abs_error")
  do.call(rbind, rows)
}

# ---- bootstrap ----
run_boot16 <- function(cm, th_U, th_A, nw = NW16, interim = NULL) {
  cl <- start_cluster16(list(cells_W = cm$cells, gidx_W = gene_index(cm$cells), ccols_W = cm$ccols, th_U_W = th_U, th_A_W = th_A, BOOT_BASE_W = BOOT_BASE16), nw)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE))
  t1 <- system.time(r1 <- parallel::parLapply(cl, seq_len(nw), boot_task16))[["elapsed"]]
  n_use <- min(BOOT_MAX, max(BOOT_MIN, nw * as.integer(floor(BOOT_BUDGET_S / t1))))
  cat(sprintf("Bootstrap: first batch of %d resamples took %.0f s; resamples used: %d (rule: at most %d, at least %d, about %d s budget).\n", nw, t1, n_use, BOOT_MAX, BOOT_MIN, BOOT_BUDGET_S))
  if (!is.null(interim)) write.table(do.call(rbind, r1), interim, sep = "\t", quote = FALSE, row.names = FALSE)
  r2 <- if (n_use > nw) parallel::parLapplyLB(cl, (nw + 1L):n_use, boot_task16, chunk.size = 1L) else list()
  out <- do.call(rbind, c(r1, r2)); out <- out[order(out$b), ]
  list(draws = out, n_use = n_use, seconds_first_batch = t1)
}
ci95 <- function(x) { x <- x[is.finite(x)]; if (length(x) < 20L) c(NA_real_, NA_real_) else as.numeric(stats::quantile(x, c(0.025, 0.975), names = FALSE)) }
lab16 <- function(lo, hi) ifelse(is.na(lo) | is.na(hi), "No_CI", ifelse(lo >= READ_THR, "Substantial", ifelse(hi < READ_THR, "Small", "Unclear")))

# ---- synthetic checks (no real values) ----
synthetic16 <- function() {
  set.seed(1)
  G <- 40L; npair <- 30L
  gene <- character(0); site <- character(0); gid <- character(0)
  for (g in seq_len(G)) for (s in seq_len(sample(1:3, 1))) for (k in seq_len(sample(2:5, 1))) {
    gene <- c(gene, paste0("G", g)); site <- c(site, paste0("G", g, "_s", s)); gid <- c(gid, paste0("G", g, "_s", s, "_g", k)) }
  n <- length(gid)
  ir <- data.frame(id = gid, gene = gene, site_id = site, fuc_bin = sample(c("0", "1", "2", "3+"), n, TRUE), sia_bin = sample(c("0", "1", "2", "3+"), n, TRUE),
                   hexnac_bin = sample(c("<=3", "4", ">=5"), n, TRUE), stringsAsFactors = FALSE)
  Xc <- comp_matrix(ir)
  chk_cen <- max(abs(rowsum(Xc, match(ir$site_id, unique(ir$site_id)))))
  stopifnot(chk_cen < 1e-12)                                                                                       # (a) covariates centred within site
  ag <- rnorm(G, 0, 0.7); bs <- rnorm(length(unique(site)), 0, 0.5); pg <- rnorm(G, 0, 0.5)
  a <- ag[match(gene, paste0("G", seq_len(G)))]; b <- bs[match(site, unique(site))]; cc <- rnorm(n, 0, 0.3)
  beta <- rnorm(ncol(Xc), 0, 0.3); xb <- as.numeric(Xc %*% beta)
  Ac <- matrix(a + b + cc + xb, n, npair) + matrix(rnorm(n * npair, 0, 0.6), n, npair)
  p <- pg[match(gene, paste0("G", seq_len(G)))]
  Uc <- Ac + matrix(p, n, npair) + matrix(rnorm(npair, 0, 0.2), n, npair, byrow = TRUE)
  miss <- matrix(runif(n * npair) < 0.2, n, npair); Uc[miss] <- NA; Ac[miss] <- NA
  Uc <- sweep(Uc, 2, apply(Uc, 2, stats::median, na.rm = TRUE)); Ac <- sweep(Ac, 2, apply(Ac, 2, stats::median, na.rm = TRUE))
  cells <- build_cells(Uc, Ac, gene, site, gid, Xc)
  stopifnot(nrow(cells) == sum(!is.na(Uc)))                                                                          # (b) cell table size
  f <- fit_vc(cells, "y", colnames(Xc)); v <- vc_vars(f$fit); fx <- fixed_var(cells, f$fit, colnames(Xc)); s <- shares16(v, fx$v)
  stopifnot(abs(sum(s[c("share_gene", "share_site", "share_gly_specific", "share_gly_shared")]) - 1) < 1e-9, s[["var_gene"]] > 0, s[["var_site"]] > 0)  # (c) shares sum to 1
  f2 <- fit_vc(cells, "y", colnames(Xc), theta0 = f$theta); v2 <- vc_vars(f2$fit)
  stopifnot(max(abs(v2 - v)) < 1e-3 * max(v))                                                                         # (d) warm start gives the same fit
  gi <- gene_index(cells); pick <- c(1L, 1L, 2L, 5L)
  rc <- resample_cells(cells, gi, pick)
  stopifnot(nrow(rc) == 2 * length(gi[[1]]) + length(gi[[2]]) + length(gi[[5]]), nlevels(rc$gene) == 4L, nlevels(rc$site) >= 4L,
            length(unique(rc$gly)) == length(unique(paste(rc$gene, as.integer(cells$gly)[unlist(gi[pick])]))))      # (e) duplicated genes get their own labels
  ds <- det_split(Uc, Ac, gene, site, min_cells = 5L)
  sh <- det_shares(ds$d, site)
  stopifnot(all(abs(rowSums(sh[, c("share_protein", "share_site", "share_glycan")]) - 1) < 1e-9))                  # (f) exact split: guards passed inside, shares sum to 1
  Uc_bad <- Uc; Uc_bad[which(!is.na(Uc_bad))[1]] <- Uc_bad[which(!is.na(Uc_bad))[1]] + 1
  er <- tryCatch({ det_split(Uc_bad, Ac, gene, site, min_cells = 5L); "no error" }, error = function(e) "error")
  stopifnot(er == "error")                                                                                           # (g) the protein-join guard catches a broken join
  sim <- simulate_cells(cells, c(0.7, 0.5, 0.3), 0.1, 0.6, 0.3, 0.6, 0.3, colnames(Xc), 7L)
  stopifnot(length(sim$y) == nrow(cells), all(is.finite(sim$real[c("gene", "site", "gly", "comp")])))
  g <- list(cq_W = cells, scen_W = SCEN16, ccols_W = colnames(Xc), NOISE_W = NOISE16, PAIR_W = PAIR16, ABN_W = ABN16, KSEED_W = 1L)
  fn <- ctl_task16; environment(fn) <- list2env(g, parent = globalenv())
  r <- fn(list(6L, 1L)); stopifnot(nrow(r) == 1L, is.finite(r$expl_est), r$scenario == "abund")                      # (h) control task runs (abundance scenario)
  fb <- boot_task16; gg <- list(cells_W = cells, gidx_W = gi, ccols_W = colnames(Xc), th_U_W = f$theta, th_A_W = f$theta, BOOT_BASE_W = 1L)
  environment(fb) <- list2env(gg, parent = globalenv())
  rb <- fb(1L); stopifnot(nrow(rb) == 1L, is.finite(rb$share_gene), is.finite(rb$explained_gene))                  # (i) bootstrap task runs
  # (j) the model recovers the planted shares on this small design (loose: 0.2 absolute)
  vg <- stats::var(ag + pg); vs <- stats::var(bs); vl <- 0.3^2; vc_ <- mean(xb^2); tt <- vg + vs + vl + vc_
  stopifnot(abs(s[["share_gene"]] - vg / tt) < 0.2, abs(s[["share_site"]] - vs / tt) < 0.2, abs(s[["share_gly_total"]] - (vl + vc_) / tt) < 0.2)
  invisible(TRUE)
}
# ---- END OF SglyLUAD_16_helpers.R ----
