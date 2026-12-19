# SglyLUAD_20_helpers.R  (SglyLUAD, script 20)  -- functions only, no side effects.
# Sourced by SglyLUAD_20_survival.R after an md5 check. Written 2026-10-29.
# Run with R 4.6.0, package survival.
# Globals used at call time (defined in SglyLUAD_20_survival.R before this file is sourced): COV_MAIN20, EQ_HR20.

fmt20 <- function(x) format(x, big.mark = ",", scientific = FALSE)
wr20 <- function(x, f) { utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); unname(tools::md5sum(f)) }
cmd5_20 <- function(x) { tf <- tempfile(); on.exit(unlink(tf)); utils::write.table(x, tf, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); unname(tools::md5sum(tf)) }
rd20 <- function(f) utils::read.delim(f, sep = "\t", header = TRUE, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
rdchr20 <- function(f) utils::read.delim(f, sep = "\t", header = TRUE, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE,
                                        colClasses = "character", na.strings = c("NA", ""))
need20 <- function(df, cols, what) { m <- setdiff(cols, names(df)); if (length(m)) stop(what, ": missing columns: ", paste(m, collapse = ", ")); invisible(TRUE) }
zs20 <- function(v) { s <- stats::sd(v); if (anyNA(v) || !is.finite(s) || s == 0) stop("z-score: missing values or zero SD"); (v - mean(v)) / s }
pr20 <- function(df, digits = 3) print(format(df, digits = digits), row.names = FALSE)

# ------------------------------------------------------------------ inputs ------------------------------------------------------------------
# Xena HiSeqV2: genes in rows, first header field "sample", samples in columns. Only the needed genes are parsed (each must occur exactly once).
read_expr20 <- function(f, genes) {
  L <- readLines(gzfile(f), warn = FALSE)
  hd <- strsplit(L[1], "\t", fixed = TRUE)[[1]]
  if (hd[1] != "sample") stop("Expression file: first header field is not 'sample'")
  body <- L[-1]; rm(L)
  g <- sub("\t.*$", "", body)
  cnt <- table(factor(g[g %in% genes], levels = genes))
  if (any(cnt != 1L)) stop("Genes missing or duplicated in the expression file: ", paste(names(cnt)[cnt != 1L], collapse = ", "))
  sp <- strsplit(body[match(genes, g)], "\t", fixed = TRUE)
  if (any(lengths(sp) != length(hd))) stop("Expression rows have a different length from the header (empty trailing cell?)")
  m <- t(vapply(sp, function(s) suppressWarnings(as.numeric(s[-1])), numeric(length(hd) - 1L)))
  dimnames(m) <- list(genes, hd[-1])
  if (anyNA(m)) stop("Missing or non-numeric expression values in the needed genes")
  m
}

# One row per patient with a primary tumour (-01) expression column; survival (TCGA-CDR via Xena) and clinical (-01 row) joined by patient barcode.
build_cohort20 <- function(cols, clin, surv) {
  if (!all(nchar(cols) == 15L)) stop("Expression sample ids are not 15 characters")
  tum <- cols[substr(cols, 14, 15) == "01"]; pat <- substr(tum, 1, 12)
  if (anyDuplicated(pat)) stop("A patient has two primary-tumour expression columns")
  need20(surv, c("sample", "_PATIENT", "OS", "OS.time", "PFI", "PFI.time"), "survival file")
  s <- surv[surv[["_PATIENT"]] %in% pat, , drop = FALSE]
  key <- paste(s$OS, s[["OS.time"]], s$PFI, s[["PFI.time"]])
  if (any(tapply(key, s[["_PATIENT"]], function(v) length(unique(v))) > 1L)) stop("Survival values differ between rows of one patient")
  s <- s[!duplicated(s[["_PATIENT"]]), , drop = FALSE]
  need20(clin, c("sampleID", "age_at_initial_pathologic_diagnosis", "gender", "pathologic_stage", "tobacco_smoking_history", "ABSOLUTE_Purity"), "clinical file")
  c1 <- clin[!is.na(clin$sampleID) & nchar(clin$sampleID) == 15L & substr(clin$sampleID, 14, 15) == "01", , drop = FALSE]
  c1$patient <- substr(c1$sampleID, 1, 12)
  if (anyDuplicated(c1$patient)) stop("A patient has two clinical -01 rows")
  d <- data.frame(patient = pat, col = tum, stringsAsFactors = FALSE)
  i <- match(d$patient, s[["_PATIENT"]]); j <- match(d$patient, c1$patient)
  d$in_surv <- !is.na(i); d$in_clin <- !is.na(j)
  d$os <- suppressWarnings(as.integer(s$OS[i])); d$os_time <- suppressWarnings(as.numeric(s[["OS.time"]][i]))
  d$pfi <- suppressWarnings(as.integer(s$PFI[i])); d$pfi_time <- suppressWarnings(as.numeric(s[["PFI.time"]][i]))
  d$age <- suppressWarnings(as.numeric(c1$age_at_initial_pathologic_diagnosis[j]))
  sx <- c1$gender[j]; d$sex <- factor(ifelse(sx %in% c("FEMALE", "MALE"), sx, NA), levels = c("FEMALE", "MALE"))
  st <- c1$pathologic_stage[j]; d$stage_raw <- ifelse(is.na(st), "(blank)", st)
  d$stage3 <- factor(ifelse(st %in% c("Stage I", "Stage IA", "Stage IB"), "I",
                     ifelse(st %in% c("Stage II", "Stage IIA", "Stage IIB"), "II",
                     ifelse(st %in% c("Stage IIIA", "Stage IIIB", "Stage IV"), "III_IV", NA))), levels = c("I", "II", "III_IV"))
  tb <- c1$tobacco_smoking_history[j]; d$smoke_raw <- ifelse(is.na(tb), "(blank)", tb)
  d$smoke <- factor(ifelse(tb %in% "1", "never", ifelse(tb %in% c("2", "3", "4", "5"), "ever", NA)), levels = c("never", "ever"))   # [assumed] TCGA code 1 = lifelong non-smoker
  d$purity <- suppressWarnings(as.numeric(c1$ABSOLUTE_Purity[j]))
  d
}

# ------------------------------------------------------------------ Cox model for one exposure ------------------------------------------------------------------
# HR per unit of x (x is a z-score, so per SD); Wald p; TOST p for HR inside [1/EQ_HR20, EQ_HR20]; complete cases on the columns used.
cox20 <- function(d, x, covs, tcol = "time", ecol = "event", zph = FALSE) {
  dd <- d; dd$x <- x
  dd <- dd[stats::complete.cases(dd[, c(tcol, ecol, "x", covs), drop = FALSE]), , drop = FALSE]
  f <- stats::as.formula(paste0("Surv(", tcol, ", ", ecol, ") ~ ", paste(c("x", covs), collapse = " + ")))
  fit <- survival::coxph(f, data = dd, ties = "efron")
  cf <- summary(fit)$coefficients
  b <- cf["x", "coef"]; se <- cf["x", "se(coef)"]; p <- cf["x", "Pr(>|z|)"]; m <- log(EQ_HR20)
  p_tost <- max(stats::pnorm((b + m) / se, lower.tail = FALSE), stats::pnorm((b - m) / se))
  zx <- NA_real_; zg <- NA_real_
  if (zph) { zt <- survival::cox.zph(fit)$table; zx <- unname(zt["x", "p"]); zg <- unname(zt["GLOBAL", "p"]) }
  data.frame(n = nrow(dd), events = sum(dd[[ecol]]), b = b, se = se, HR = exp(b), HR_lo = exp(b - stats::qnorm(0.975) * se),
             HR_hi = exp(b + stats::qnorm(0.975) * se), p = p, p_tost = p_tost, zph_x = zx, zph_global = zg)
}

# ------------------------------------------------------------------ power simulation (Weibull on the real covariates and follow-up) ------------------------------------------------------------------
# Event times: Weibull PH fitted to the real OS with age + sex + stage (no exposure); censoring: Weibull fitted to the reversed status.
# survreg is an AFT model: log T = mu + sigma * W. A planted hazard ratio exp(beta) per unit x means mu shifted by -sigma * beta * x.
sim_fit20 <- function(cc) {
  bf <- survival::survreg(Surv(time, event) ~ age + sex + stage3, data = cc, dist = "weibull")
  cf <- survival::survreg(Surv(time, 1 - event) ~ 1, data = cc, dist = "weibull")
  list(mu = unname(stats::predict(bf, type = "lp")), sigma = bf$scale, muc = unname(stats::coef(cf)[1]), sc = cf$scale, base = bf, cens = cf)
}
sim_one20 <- function(cc, sf, x, beta, seed) {
  set.seed(seed); n <- nrow(cc)
  u1 <- stats::runif(n); u2 <- stats::runif(n)
  Tt <- exp(sf$mu - sf$sigma * beta * x) * (-log(u1))^sf$sigma
  Cc <- exp(sf$muc) * (-log(u2))^sf$sc
  d <- cc; d$time <- pmin(Tt, Cc); d$event <- as.integer(Tt <= Cc)
  cox20(d, x, COV_MAIN20)
}
run_power20 <- function(cc, sf, X, fam, kfam, base, nrep, hrs) {
  res <- list()
  for (j in seq_len(ncol(X))) for (h in seq_along(hrs)) {
    k <- unname(kfam[fam[j]])
    r <- do.call(rbind, lapply(seq_len(nrep), function(i) sim_one20(cc, sf, X[, j], log(hrs[h]), base + 6000L * j + 1000L * h + i)))
    res[[length(res) + 1L]] <- data.frame(exposure = colnames(X)[j], family = fam[j], k = k, HR_planted = hrs[h], nrep = nrep,
      power_bonf = mean(r$p < 0.05 / k & r$b > 0), power_05 = mean(r$p < 0.05 & r$b > 0), any_p05 = mean(r$p < 0.05),
      equiv_bonf = mean(r$p_tost < 0.05 / k), median_events = stats::median(r$events), median_HR = stats::median(r$HR), stringsAsFactors = FALSE)
  }
  do.call(rbind, res)
}

# ------------------------------------------------------------------ permutation null (real outcome, exposures permuted jointly across patients) ------------------------------------------------------------------
run_null20 <- function(cc, X, fam, base, nrep) {
  out <- vector("list", nrep)
  for (r in seq_len(nrep)) {
    set.seed(base + r); o <- sample.int(nrow(cc))
    rr <- do.call(rbind, lapply(seq_len(ncol(X)), function(j) cox20(cc, X[o, j], COV_MAIN20)[, c("b", "p")]))
    rr$exposure <- colnames(X); rr$family <- fam; rr$rep <- r; out[[r]] <- rr
  }
  do.call(rbind, out)
}
null_summ20 <- function(nr) {
  fams <- unique(nr$family)
  fw <- vapply(fams, function(f) { s <- nr[nr$family == f, ]; mean(tapply(s$p, s$rep, function(p) any(stats::p.adjust(p, "holm") < 0.05))) }, 0)
  per <- stats::aggregate(p ~ exposure + family, data = nr, FUN = function(p) mean(p < 0.05))
  names(per)[names(per) == "p"] <- "false_rate_p05"
  list(fwer = data.frame(family = fams, fwer_holm = unname(fw), stringsAsFactors = FALSE), per = per)
}

# ------------------------------------------------------------------ CPTAC-trained ridge proxies of the glycan traits ------------------------------------------------------------------
ridge_fit20 <- function(X, y, lam) {
  xm <- colMeans(X); ym <- mean(y); Xc <- sweep(X, 2L, xm)
  b <- drop(solve(crossprod(Xc) + lam * diag(ncol(X)), crossprod(Xc, y - ym))); names(b) <- colnames(X)
  list(b = b, a = ym - sum(xm * b), lambda = lam)
}
ridge_pred20 <- function(f, X) drop(X[, names(f$b), drop = FALSE] %*% f$b) + f$a
folds20 <- function(n, k) sample(rep_len(seq_len(k), n))
cv_lambda20 <- function(X, y, lams, k = 5L) {             # uses the current random stream
  fo <- folds20(nrow(X), k)
  mse <- vapply(lams, function(l) { e <- 0
    for (i in seq_len(k)) { tr <- fo != i; f <- ridge_fit20(X[tr, , drop = FALSE], y[tr], l); e <- e + sum((y[!tr] - ridge_pred20(f, X[!tr, , drop = FALSE]))^2) }
    e / nrow(X) }, 0)
  lams[which.min(mse)]
}
outer_cv20 <- function(X, y, lams, seed = NULL, kout = 10L, kin = 5L) {   # nested CV: lambda chosen inside each outer training fold
  if (!is.null(seed)) set.seed(seed)
  fo <- folds20(nrow(X), kout); pr <- numeric(nrow(X))
  for (i in seq_len(kout)) { tr <- fo != i; l <- cv_lambda20(X[tr, , drop = FALSE], y[tr], lams, kin)
    f <- ridge_fit20(X[tr, , drop = FALSE], y[tr], l); pr[!tr] <- ridge_pred20(f, X[!tr, , drop = FALSE]) }
  stats::cor(pr, y, method = "spearman")
}
run_proxy20 <- function(ZC, tr, traits, lams, base, nout, nperm, gate) {
  cvt <- list(); wts <- list(); fits <- list()
  for (ti in seq_along(traits)) {
    t <- traits[ti]; y <- tr[[paste0("score_", t)]]; ok <- is.finite(y); X <- ZC[ok, , drop = FALSE]; y <- y[ok]
    cvs <- vapply(seq_len(nout), function(r) outer_cv20(X, y, lams, base + 1000L * ti + r), 0)
    prm <- vapply(seq_len(nperm), function(p) { set.seed(base + 1000L * ti + 100L + p); yp <- sample(y); outer_cv20(X, yp, lams, NULL) }, 0)
    set.seed(base + 1000L * ti + 900L); l <- cv_lambda20(X, y, lams, 5L); f <- ridge_fit20(X, y, l); fits[[t]] <- f
    q95 <- unname(stats::quantile(prm, 0.95)); med <- stats::median(cvs)
    cvt[[t]] <- data.frame(trait = t, n_cptac = length(y), cv_rho_median = med, cv_rho_min = min(cvs), cv_rho_max = max(cvs), perm_rho_q95 = q95,
                           perm_rho_median = stats::median(prm), lambda_final = l, gate_pass = (med >= gate && med > q95), stringsAsFactors = FALSE)
    wts[[t]] <- data.frame(trait = t, gene = names(f$b), weight = unname(f$b), stringsAsFactors = FALSE)
  }
  list(cv = do.call(rbind, cvt), weights = do.call(rbind, wts), fits = fits)
}

# ------------------------------------------------------------------ labels ------------------------------------------------------------------
label20 <- function(holm_p, holm_tost, HR) ifelse(holm_p < 0.05, ifelse(HR > 1, "Associated_worse", "Associated_better"), ifelse(holm_tost < 0.05, "Equivalent", "Not_clear"))
final20 <- function(lab, sensitive, e1ok, nullok, posok) {
  lab <- ifelse(lab == "Equivalent" & !e1ok, "Equivalent_not_reported", lab)
  lab <- ifelse(lab == "Not_clear" & !sensitive, "Not_clear_test_not_sensitive", lab)
  lab <- ifelse(grepl("^Associated", lab) & !nullok, paste0(lab, "_null_check_FAILED"), lab)
  if (!posok) lab <- paste0(lab, "_control_FAILED")
  lab
}

# ------------------------------------------------------------------ real models and figure data ------------------------------------------------------------------
# All models on the main complete-case cohort (age, sex, stage present); each model drops its own further missing values.
models20 <- function(cc, X, fam) {
  out <- list()
  for (j in seq_len(ncol(X))) {
    x <- X[, j]
    m <- list(main = cox20(cc, x, COV_MAIN20, zph = TRUE), unadjusted = cox20(cc, x, character(0)),
              sens_smoke_purity = cox20(cc, x, c(COV_MAIN20, "smoke", "purity")),
              os_5y = cox20(cc, x, COV_MAIN20, tcol = "time5", ecol = "event5"),
              pfi = cox20(cc, x, COV_MAIN20, tcol = "pfi_t", ecol = "pfi_e"))
    for (k in names(m)) out[[length(out) + 1L]] <- cbind(data.frame(exposure = colnames(X)[j], family = fam[j], model = k, stringsAsFactors = FALSE), m[[k]])
  }
  do.call(rbind, out)
}
km20 <- function(cc, x, name) {
  d <- cc; d$g <- factor(ifelse(x > stats::median(x), "high", "low"), levels = c("low", "high"))
  sf <- survival::survfit(Surv(time, event) ~ g, data = d); s <- summary(sf, censored = TRUE)
  tab <- data.frame(exposure = name, group = sub("^g=", "", as.character(s$strata)), time = s$time, n_risk = s$n.risk, n_event = s$n.event,
                    surv = s$surv, lower = s$lower, upper = s$upper, stringsAsFactors = FALSE)
  lr <- survival::survdiff(Surv(time, event) ~ g, data = d)
  list(tab = tab, logrank_p = stats::pchisq(lr$chisq, df = 1, lower.tail = FALSE))
}
