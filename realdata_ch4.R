# Data examples of the paper (Section 8): PBC data (p < n) and VDX breast cancer data (p > n).
# Important: vdx.rds must be in the folder code (see data/README.md).

if (!file.exists("functions_ch4.R"))
  stop("functions_ch4.R not found. Set the working directory to the folder code ",
       "(RStudio: Session > Set Working Directory > To Source File Location) and run again.")

# 1. Libraries
library(survival)  # data pbc and Kaplan-Meier curves
library(parallel)

# 2. Functions
source("functions_ch4.R")
if (!exists("lasso_path_sets")) stop("functions_ch4.R of this repository is needed")

# Weighted ridge estimates (28) through an SVD (faster for large p, same estimates as functions_ch4.R)
# Important: these two definitions replace the ones of functions_ch4.R in this script
ridge_path <- function(z, X, SA, w, S1, cs) {
  Ah <- A_half(SA, w)
  Z <- Ah %*% X
  zs <- drop(Ah %*% z)
  o <- setdiff(seq_len(ncol(X)), S1)
  Z1 <- Z[, S1, drop = FALSE]
  Q1 <- qr.Q(qr(Z1))
  Zt2 <- Z[, o, drop = FALSE] - Q1 %*% crossprod(Q1, Z[, o, drop = FALSE])
  zt <- zs - drop(Q1 %*% crossprod(Q1, zs))
  sv <- svd(Zt2)
  uz <- drop(crossprod(sv$u, zt))
  sapply(cs, function(cc) {
    bt <- numeric(ncol(X))
    bt[o] <- drop(sv$v %*% (sv$d / (sv$d^2 + cc) * uz))
    bt[S1] <- solve(crossprod(Z1), crossprod(Z1, zs - Z[, o, drop = FALSE] %*% bt[o]))
    bt
  })
}
# Post-selection weighted ridge (28) and threshold (29)
weighted_ridge <- function(z, X, SA, w, S1, kappa1, kappa2, nu = 1/8) {
  n <- length(z); p <- ncol(X)
  an <- kappa1 * n^(-nu)
  rn <- kappa2 * an^(-2) * (log(log(n)))^3 * log(max(n, p))
  bt <- drop(ridge_path(z, X, SA, w, S1, rn / n))
  bh <- bt
  out <- setdiff(1:p, S1)
  bh[out] <- bt[out] * (abs(bt[out]) > an)
  list(beta_tilde = bt, beta = bh, S2 = out[bh[out] != 0], an = an, rn = rn)
}

# Ties: an uncensored case before a censored case with the same time (Section 2.2), by a shift of 1e-8
tie_break <- function(z, delta, key) {
  o <- order(z, 1 - delta, key)
  pos <- ave(seq_along(o), z[o], FUN = seq_along) - 1
  zt <- z
  zt[o] <- z[o] + 1e-8 * pos
  zt
}

# Standardize X and rescale tm to [0, 1] with the rows ref
# Important: in the prediction comparison ref = training rows only
scale_by <- function(X, ref) {
  X <- sweep(X, 2, colMeans(ref))
  sweep(X, 2, apply(ref, 2, sd), "/")
}
rescale01_by <- function(tm, ref) {
  lo <- apply(ref, 2, min)
  hi <- apply(ref, 2, max)
  sweep(sweep(tm, 2, lo), 2, hi - lo, "/")
}

# PBC coding: 15 linear covariates (logs of the laboratory values when log_labs = TRUE); additive part log chol and platelet
pbc_raw <- function(d, log_labs) {
  X <- cbind(trt = as.numeric(d$trt == 2), age = d$age, sex = as.numeric(d$sex == "f"), ascites = d$ascites,
             hepato = d$hepato, spiders = d$spiders, edema = d$edema, bili = d$bili, albumin = d$albumin,
             copper = d$copper, alk.phos = d$alk.phos, ast = d$ast, trig = d$trig, protime = d$protime, stage = d$stage)
  labs <- c("bili", "copper", "alk.phos", "ast", "trig", "protime")
  if (log_labs) {
    X[, labs] <- log(X[, labs])
    colnames(X)[match(labs, colnames(X))] <- paste("log", labs)
  }
  traw <- cbind(chol = d$chol, platelet = d$platelet)
  if (log_labs) {
    traw[, "chol"] <- log(traw[, "chol"])
    colnames(traw)[1] <- "log chol"
  }
  list(z = log(d$time), delta = as.numeric(d$status == 2), X = X, traw = traw, time = d$time)
}

# VDX: additive part age; linear part ER status and the probes with the largest variance (p = 2n)
# Important: filter and scaling from the rows 'rows' only (training rows in the prediction comparison)
vdx_prepare <- function(G0, C0, tr0, rows, n_genes) {
  v <- apply(G0[rows, , drop = FALSE], 2, var)
  genes <- order(-v)[1:n_genes]
  X0 <- cbind(C0, G0[, genes])
  list(genes = genes, X = scale_by(X0, X0[rows, , drop = FALSE]), tmat = rescale01_by(tr0, tr0[rows, , drop = FALSE]))
}

# Fitted functions at new t values (natural spline interpolation)
spline_funs <- function(fit, tmat) {
  lapply(seq_len(ncol(tmat)), function(k) {
    v <- sort(unique(tmat[, k]))
    splinefun(v, fit$f[match(v, tmat[, k]), k], method = "natural")
  })
}
curve_values <- function(fit, tmat, tgrid) {
  sf <- spline_funs(fit, tmat)
  sapply(sf, function(f) f(tgrid))
}

# Prediction: z_hat = beta0_hat + x'beta_hat + sum_k f_hat_k(t_k)
predict_plam <- function(fit, tmat, Xnew, tnew) {
  sf <- spline_funs(fit, tmat)
  fk <- matrix(sapply(seq_along(sf), function(k) sf[[k]](tnew[, k])), nrow = nrow(tnew))
  drop(fit$beta0 + Xnew %*% fit$beta + rowSums(fk))
}

# Fitted functions for a given beta (weighted ridge FM fit)
additive_given_beta <- function(z, delta, X, beta, tmat, lambda, w, basis) {
  r <- z - drop(X %*% beta)
  fa <- fit_plam(r, delta, matrix(0, length(z), 0), tmat, lambda, w = w, basis = basis, full = FALSE)
  list(beta = beta, beta0 = fa$beta0, f = fa$f, eps = fa$eps)
}

# Partial residuals of the uncensored cases (dots in the figures)
partial_res <- function(fit, delta) (fit$f + fit$eps)[delta == 1, , drop = FALSE]

# Weight pi(*) of the FM estimator in each estimator, eqs. (22) to (24)
pi_factors <- function(Tn, p2, alpha) {
  c(FM = 1, SM = 0, PT = as.numeric(Tn > qchisq(1 - alpha, p2)), S = 1 - (p2 - 2) / Tn, PS = max(0, 1 - (p2 - 2) / Tn))
}

# Degrees of freedom of each additive function, tr(S) of eq. (8)
comp_df <- function(tmat, w, lambda) {
  u <- w > 0
  sapply(seq_len(ncol(tmat)), function(k) tryCatch(smoother_chol(additive_basis(tmat[u, k, drop = FALSE]), w[u], lambda[k])$trSA,
                                                        error = function(e) NA))
}

# Condition (R2)
r2_holds <- function(X, tmat, delta) {
  D <- cbind(1, X, tmat)[delta == 1, , drop = FALSE]
  qr(D)$rank == ncol(D)
}

# KM weighted prediction error on the test cases
pe_km <- function(z, delta, zhat) {
  w <- km_weights(z, delta)
  colSums(w * (z - as.matrix(zhat))^2)
}

# One fit of the p < n procedure (Section 4)
pbc_fit <- function(z, delta, X, tmat, set, idx1 = NULL, lambda_fix = NULL) {
  r <- lowdim_estimators(z, delta, X, tmat, set$lambda_grid, idx1 = idx1, alpha = set$alpha, refine = set$refine,
                         gam = set$gam, lambda_fix = lambda_fix)
  r$fit_sm <- fit_plam(z, delta, X[, r$idx1, drop = FALSE], tmat, r$lambda_sm, full = FALSE)
  r$p2 <- length(r$idx2)
  r$est <- rbind(FM = r$FM, SM = r$SM, PT = r$PT, S = r$S, PS = r$PS)
  colnames(r$est) <- colnames(X)[r$idx1]
  r$pi <- pi_factors(r$Tn, r$p2, set$alpha)
  r$curves <- list(FM = curve_values(r$fit_fm, tmat, set$tgrid), SM = curve_values(r$fit_sm, tmat, set$tgrid))
  r
}

# PBC analysis: data fit, diagnostics and the bootstrap check of (21)
pbc_analysis <- function(d, log_labs, set) {
  raw <- pbc_raw(d, log_labs)
  n <- length(raw$z)
  delta <- raw$delta
  X <- scale_by(raw$X, raw$X)
  tmat <- rescale01_by(raw$traw, raw$traw)
  z <- tie_break(raw$z, delta, seq_len(n))
  u <- which(delta == 1)
  r <- pbc_fit(z, delta, X, tmat, set)
  w <- r$fit_fm$w
  p1 <- length(r$idx1)
  i2 <- p1 + seq_len(r$p2)
  Sig <- sigma_hat(r$fit_fm, z, delta)
  b2 <- r$fit_fm$beta[i2]
  set.seed(set$seed_cov)
  bc <- boot_cov(z, delta, X[, c(r$idx1, r$idx2)], tmat, r$lambda_fm, B = set$B_cov)
  Tn_boot <- drop(n * t(b2) %*% solve(bc$S[i2, i2], b2))
  # Small checks of the fit
  sf <- curve_values(r$fit_fm, tmat, tmat[, 1])[, 1]
  checks <- c(Tn = abs(drop(n * t(b2) %*% solve(Sig[i2, i2], b2)) - r$Tn),
              spline = max(abs(sapply(1:2, function(k) curve_values(r$fit_fm, tmat, tmat[, k])[, k]) - r$fit_fm$f)),
              predict = max(abs(predict_plam(r$fit_fm, tmat, X[, c(r$idx1, r$idx2)], tmat) - r$fit_fm$yhat)),
              shrink = max(abs(r$est - (rep(1, 5) %o% r$SM + r$pi %o% (r$FM - r$SM)))))
  list(log_labs = log_labs, n = n, n1 = length(u), time = raw$time, z = raw$z, delta = delta, xnames = colnames(X),
       idx1 = r$idx1, idx2 = r$idx2, names1 = colnames(X)[r$idx1], names2 = colnames(X)[r$idx2], p1 = p1, p2 = r$p2,
       est = r$est, Tn = r$Tn, pval = 1 - pchisq(r$Tn, r$p2), crit = qchisq(1 - set$alpha, r$p2), pi = r$pi,
       Tn_boot = Tn_boot, pval_boot = 1 - pchisq(Tn_boot, r$p2), bootcov_failed = bc$failed, Sig = Sig,
       se_plugin = sqrt(diag(Sig)[1:p1] / n), se_bootcov = sqrt(diag(bc$S)[1:p1] / n),
       lambda_fm = r$lambda_fm, lambda_sm = r$lambda_sm, edge = r$edge,
       df_fm = comp_df(tmat, w, r$lambda_fm), df_sm = comp_df(tmat, w, r$lambda_sm),
       trH_fm = r$fit_fm$trH, trH_sm = r$fit_sm$trH, h_fm = r$fit_fm$h, h_sm = r$fit_sm$h,
       max_lev = c(FM = max(r$fit_fm$h[u]), SM = max(r$fit_sm$h[u])),
       n_lev05 = c(FM = sum(r$fit_fm$h[u] > 0.5), SM = sum(r$fit_sm$h[u] > 0.5)),
       curves = r$curves, pres = list(FM = partial_res(r$fit_fm, delta), SM = partial_res(r$fit_sm, delta)),
       traw = raw$traw, sum_w = sum(w), R2 = r2_holds(X, tmat, delta), checks = checks,
       dat = list(n = n, z = raw$z, delta = delta, X = X, tmat = tmat, Xraw = raw$X, traw = raw$traw, idx1 = r$idx1,
                  lambda_fm = r$lambda_fm, lambda_sm = r$lambda_sm,
                  b2hat = b2))
}

# Bootstrap of the whole PBC fit (KM weights recomputed; partition and lambda of the data fit kept)
# Important: lambda is not chosen again in the resamples (repeated cases)
pbc_boot_job <- function(b, dat, set) {
  set.seed(set$seed_pbc_boot + b)
  i <- sample.int(dat$n, dat$n, replace = TRUE)
  tryCatch({
    zb <- tie_break(dat$z[i], dat$delta[i], seq_len(dat$n))
    db <- dat$delta[i]
    r <- pbc_fit(zb, db, dat$X[i, ], dat$tmat[i, ], set, idx1 = dat$idx1, lambda_fix = list(fm = dat$lambda_fm, sm = dat$lambda_sm))
    i2 <- length(dat$idx1) + seq_len(r$p2)
    Sb <- sigma_hat(r$fit_fm, zb, db)
    e2 <- r$fit_fm$beta[i2] - dat$b2hat
    list(ok = TRUE, est = r$est, Tn = r$Tn, Tn_c = drop(dat$n * t(e2) %*% solve(Sb[i2, i2], e2)),
         lambda = c(r$lambda_fm, r$lambda_sm), edge = r$edge, max_lev = r$max_lev, curves = r$curves)
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
}

# Prediction comparison, PBC: 70% training, 30% test; everything is done again on the training rows
pbc_split_job <- function(s, dat, set) {
  set.seed(set$seed_pbc_split + s)
  tr <- sort(sample.int(dat$n, round(set$train_frac * dat$n)))
  te <- setdiff(seq_len(dat$n), tr)
  tryCatch({
    Xtr <- scale_by(dat$Xraw[tr, ], dat$Xraw[tr, ])
    Xte <- scale_by(dat$Xraw[te, ], dat$Xraw[tr, ])
    ttr <- rescale01_by(dat$traw[tr, ], dat$traw[tr, ])
    tte <- rescale01_by(dat$traw[te, ], dat$traw[tr, ])
    ztr <- tie_break(dat$z[tr], dat$delta[tr], seq_along(tr))
    r <- pbc_fit(ztr, dat$delta[tr], Xtr, ttr, set)
    zfm <- predict_plam(r$fit_fm, ttr, Xte[, c(r$idx1, r$idx2), drop = FALSE], tte)
    zsm <- predict_plam(r$fit_sm, ttr, Xte[, r$idx1, drop = FALSE], tte)
    zhat <- sapply(r$pi, function(a) zsm + a * (zfm - zsm))
    list(ok = TRUE, pe = pe_km(dat$z[te], dat$delta[te], zhat), idx1 = r$idx1, p2 = r$p2, Tn = r$Tn,
         lambda = c(r$lambda_fm, r$lambda_sm), edge = r$edge, max_lev = r$max_lev, n1_test = sum(dat$delta[te]))
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
}

# One fit of the p > n procedure (Section 5)
vdx_fit <- function(z, delta, X, tmat, set) {
  n <- length(z)
  r <- suppressMessages(highdim_estimators(z, delta, X, tmat, set$lambda_grid_hd, set$kappa1_grid, set$kappa2_grid,
                                           seed = set$seed_cv, refine = set$refine_hd, gam = set$gam))
  basis <- additive_basis(tmat)
  w <- km_weights(z, delta)
  SA <- apply_SA(smoother_chol(basis, w, r$lambda_fm), diag(n))
  wr <- weighted_ridge(z, X, SA, w, r$S1, r$kappa[1], r$kappa[2])
  r$beta_wr <- wr$beta
  r$fit_fm <- additive_given_beta(z, delta, X, wr$beta, tmat, r$lambda_fm, w, basis)
  r$fit_sm <- fit_plam(z, delta, X[, r$S1, drop = FALSE], tmat, r$lambda_sm, basis = basis, full = FALSE)
  r$pi <- c(FM = 1, SM = 0, S = NA, PS = NA)
  if (r$s2 >= 3) r$pi[c("S", "PS")] <- c(1 - (r$s2 - 2) / r$Tn_HD, max(0, 1 - (r$s2 - 2) / r$Tn_HD))
  r$curves <- list(FM = curve_values(r$fit_fm, tmat, set$tgrid), SM = curve_values(r$fit_sm, tmat, set$tgrid))
  r
}

# VDX analysis: variance filter, data fit, diagnostics
vdx_analysis <- function(G0, C0, tr0, time, status, set) {
  n <- length(time)
  delta <- status
  z_raw <- log(time)
  pr <- vdx_prepare(G0, C0, tr0, seq_len(n), set$n_genes)
  X <- pr$X
  tmat <- pr$tmat
  z <- tie_break(z_raw, delta, seq_len(n))
  u <- which(delta == 1)
  r <- vdx_fit(z, delta, X, tmat, set)
  basis <- additive_basis(tmat)
  basis_u <- additive_basis(tmat[u, , drop = FALSE])
  ch0 <- choose_lambda(z, delta, matrix(0, n, 0), tmat, set$lambda_grid_hd, set$refine_hd, basis_u, set$gam)
  S1_0 <- select_S1(z, delta, X, tmat, ch0$lambda, basis)$S1
  ch1 <- choose_lambda(z, delta, X[, S1_0, drop = FALSE], tmat, set$lambda_grid_hd, set$refine_hd, basis_u, set$gam)
  ch2 <- choose_lambda(z, delta, X[, r$S1, drop = FALSE], tmat, set$lambda_grid_hd, set$refine_hd, basis_u, set$gam)
  w <- km_weights(z, delta)
  fit3 <- fit_plam(z, delta, X[, c(r$S1, r$S2), drop = FALSE], tmat, r$lambda_fm, basis = basis, full = FALSE)
  n1 <- length(u)
  p <- ncol(X)
  list(n = n, n1 = n1, p = p, time = time, z = z_raw, delta = delta, gene_names = colnames(X), genes = pr$genes, n_clin = ncol(C0),
       S1 = r$S1, S1_genes = r$S1, S2 = r$S2, S2_genes = r$S2, s2 = r$s2, S1_pilot_genes = S1_0, lambda_pilot = ch0$lambda,
       lambda_fm = r$lambda_fm, lambda_sm = r$lambda_sm, edge = c(pilot = ch0$edge, FM = ch1$edge, SM = ch2$edge),
       lambda_check = max(abs(c(ch1$lambda - r$lambda_fm, ch2$lambda - r$lambda_sm))),
       kappa = r$kappa, Tn = r$Tn_HD, pval = if (r$s2 >= 3) 1 - pchisq(r$Tn_HD, r$s2) else NA,
       est = rbind(FM = r$FM, SM = r$SM, S = if (is.null(r$S)) NA else r$S, PS = if (is.null(r$PS)) NA else r$PS),
       pi = r$pi, beta_wr_check = max(abs(r$beta_wr[r$S1] - r$FM)),
       df_fm = comp_df(tmat, w, r$lambda_fm), df_sm = comp_df(tmat, w, r$lambda_sm),
       trH_fm = fit3$trH, trH_sm = r$fit_sm$trH, h_fm = fit3$h, h_sm = r$fit_sm$h,
       max_lev = c(FM = max(fit3$h[u]), SM = max(r$fit_sm$h[u])),
       n_lev05 = c(FM = sum(fit3$h[u] > 0.5), SM = sum(r$fit_sm$h[u] > 0.5)),
       R2_S1 = r2_holds(X[, r$S1, drop = FALSE], tmat, delta), R2_S3c = r2_holds(X[, c(r$S1, r$S2), drop = FALSE], tmat, delta),
       bound = floor(n1 / log(n1)), xi = 1 - log(n1) / (4 * log(p)), sum_w = sum(w), curves = r$curves,
       pres = list(FM = partial_res(r$fit_fm, delta), SM = partial_res(r$fit_sm, delta)),
       traw = tr0,
       dat = list(n = n, z = z_raw, delta = delta, G0 = G0, C0 = C0, tr0 = tr0, X = X, tmat = tmat, S1 = r$S1, S2 = r$S2,
                  kappa = r$kappa,
                  lambda = r$lambda_fm, lambda_sm = r$lambda_sm),
       sel = r$sel)
}

# Bootstrap of the VDX fit (S1hat, S2hat, kappa and lambda of the data fit kept)
vdx_boot_job <- function(b, dat, set) {
  set.seed(set$seed_vdx_boot + b)
  n <- dat$n
  i <- sample.int(n, n, replace = TRUE)
  tryCatch({
    zb <- tie_break(dat$z[i], dat$delta[i], seq_len(n))
    db <- dat$delta[i]
    Xb <- dat$X[i, ]
    tb <- dat$tmat[i, , drop = FALSE]
    S1 <- dat$S1
    basis <- additive_basis(tb)
    lam <- dat$lambda
    w <- km_weights(zb, db)
    SA <- apply_SA(smoother_chol(basis, w, lam), diag(n))
    wr <- weighted_ridge(zb, Xb, SA, w, S1, dat$kappa[1], dat$kappa[2])
    fit_sm <- fit_plam(zb, db, Xb[, S1, drop = FALSE], tb, dat$lambda_sm, basis = basis, full = FALSE)
    est <- rbind(FM = wr$beta[S1], SM = fit_sm$beta, S = NA, PS = NA)
    S2 <- dat$S2
    s2 <- length(S2)
    Tn <- NA
    if (s2 >= 3) {
      Tn <- tryCatch({
        f3 <- fit_plam(zb, db, Xb[, c(S1, S2), drop = FALSE], tb, lam, basis = basis, full = FALSE)
        test_Tn(f3, zb, db, length(S1) + 1:s2)
      }, error = function(e) NA)
      if (!is.na(Tn)) {
        est["S", ] <- est["FM", ] - (s2 - 2) / Tn * (est["FM", ] - est["SM", ])
        est["PS", ] <- est["SM", ] + max(1 - (s2 - 2) / Tn, 0) * (est["FM", ] - est["SM", ])
      }
    }
    fit_fm <- additive_given_beta(zb, db, Xb, wr$beta, tb, lam, w, basis)
    list(ok = TRUE, est = est, s2 = s2, Tn = Tn, lambda = lam,
         curves = list(FM = curve_values(fit_fm, tb, set$tgrid), SM = curve_values(fit_sm, tb, set$tgrid)))
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
}

# Prediction comparison, VDX: filter, scaling and selection on the training rows
vdx_split_job <- function(s, dat, set) {
  set.seed(set$seed_vdx_split + s)
  n <- dat$n
  tr <- sort(sample.int(n, round(set$train_frac * n)))
  te <- setdiff(seq_len(n), tr)
  tryCatch({
    pr <- vdx_prepare(dat$G0, dat$C0, dat$tr0, tr, set$n_genes)
    ttr <- pr$tmat[tr, , drop = FALSE]
    tte <- pr$tmat[te, , drop = FALSE]
    ztr <- tie_break(dat$z[tr], dat$delta[tr], seq_along(tr))
    r <- vdx_fit(ztr, dat$delta[tr], pr$X[tr, ], ttr, set)
    zfm <- predict_plam(r$fit_fm, ttr, pr$X[te, ], tte)
    zsm <- predict_plam(r$fit_sm, ttr, pr$X[te, r$S1, drop = FALSE], tte)
    zhat <- sapply(r$pi, function(a) zsm + a * (zfm - zsm))
    list(ok = TRUE, pe = pe_km(dat$z[te], dat$delta[te], zhat), genes = pr$genes, S1_names = colnames(pr$X)[r$S1],
         s2 = r$s2, Tn = r$Tn_HD, lambda = c(r$lambda_fm, r$lambda_sm), kappa = r$kappa, sel = r$sel,
         n1_train = sum(dat$delta[tr]), n1_test = sum(dat$delta[te]))
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
}

# Runs the jobs, in parallel when n_cores > 1
# Important: the seed is set inside each job, so the results do not depend on the number of cores
helper_names <- c("tie_break", "scale_by", "rescale01_by", "vdx_prepare", "spline_funs", "curve_values",
                  "predict_plam", "additive_given_beta", "partial_res", "pi_factors", "pe_km", "pbc_fit", "vdx_fit",
                  "ridge_path", "weighted_ridge")
run_jobs <- function(ids, job, dat, set, n_cores) {
  if (n_cores <= 1) return(lapply(ids, job, dat = dat, set = set))
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl))
  clusterCall(cl, function(wd) { setwd(wd); source("functions_ch4.R"); NULL }, getwd())
  clusterExport(cl, helper_names)
  parLapply(cl, ids, job, dat = dat, set = set)
}

# Summaries of the bootstrap and split results
boot_mat <- function(res, row) t(matrix(sapply(res, function(o) o$est[row, ]), ncol = length(res)))
boot_summary <- function(boot, rows) {
  ok <- sapply(boot, function(o) o$ok)
  res <- boot[ok]
  se <- t(matrix(sapply(rows, function(e) apply(boot_mat(res, e), 2, sd, na.rm = TRUE)), ncol = length(rows)))
  nv <- t(matrix(sapply(rows, function(e) colSums(!is.na(boot_mat(res, e)))), ncol = length(rows)))
  dimnames(se) <- dimnames(nv) <- list(rows, colnames(res[[1]]$est))
  list(se = se, n_used = nv, n_ok = sum(ok), n_failed = sum(!ok),
       msgs = unique(unlist(lapply(boot[!ok], function(o) o$msg))), res = res)
}
split_summary <- function(split, ests) {
  ok <- sapply(split, function(o) o$ok)
  pe <- matrix(t(sapply(split[ok], function(o) o$pe[ests])), ncol = length(ests), dimnames = list(NULL, ests))
  rpe <- pe[, "FM"] / pe
  tab <- data.frame(mean_pe = colMeans(pe, na.rm = TRUE), rpe_mean = colMeans(rpe, na.rm = TRUE),
                    rpe_median = apply(rpe, 2, median, na.rm = TRUE), rpe_sd = apply(rpe, 2, sd, na.rm = TRUE),
                    n_valid = colSums(!is.na(rpe)), row.names = ests)
  list(tab = tab, pe = pe, rpe = rpe, n_ok = sum(ok), n_failed = sum(!ok),
       msgs = table(unlist(lapply(split[!ok], function(o) o$msg))), res = split[ok])
}

# Table and figure helpers
fmt <- function(x, d = 3) ifelse(is.na(x), "--", formatC(x, format = "f", digits = d))
fmt_lam <- function(x) {
  e <- floor(log10(x))
  m <- round(x / 10^e, 1)
  e <- ifelse(m >= 10, e + 1, e)
  m <- ifelse(m >= 10, m / 10, m)
  sprintf("$%.1f\\times10^{%d}$", m, e)
}
row_tex <- function(...) paste(paste(c(...), collapse = " & "), "\\\\")
write_tab <- function(file, caption, label, align, header, body, note = NULL) {
  out <- c("\\begin{table}[htbp]", "\\centering", "\\small", paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
           paste0("\\begin{tabular}{", align, "}"), "\\toprule", row_tex(header), "\\midrule", body, "\\bottomrule",
           "\\end{tabular}")
  if (!is.null(note)) out <- c(out, "\\par\\vspace{3pt}", paste0("\\parbox{0.95\\linewidth}{\\footnotesize ", note, "}"))
  writeLines(c(out, "\\end{table}"), file.path(tab_dir, file))
}
est_names <- c("FM", "SM", "PT", "S", "PS")
est_col <- c(FM = "black", SM = "#0072B2", PT = "#009E73", S = "#CC79A7", PS = "#D55E00")
est_lty <- c(FM = 1, SM = 2, PT = 3, S = 4, PS = 5)
est_pch <- c(FM = 16, SM = 17, PT = 15, S = 18, PS = 1)
open_pdf <- function(name, w = 7, h = 5, ps = 12) cairo_pdf(file.path(fig_dir, paste0(name, ".pdf")), width = w, height = h,
                                                       pointsize = ps)
km_plot <- function(time, delta, xlab, main) {
  plot(survfit(Surv(time, delta) ~ 1), conf.int = TRUE, mark.time = TRUE, mark = 3, cex = 0.5, xlab = xlab,
       ylab = "Survival probability", main = main, las = 1)
}
# Fitted function panel: fit, 95% bootstrap band, partial residuals
fhat_panel <- function(x, boot_curves, est_curve, px, py, col, xlab, main, cex_pts = 0.35) {
  band <- apply(boot_curves, 2, quantile, c(0.025, 0.975), na.rm = TRUE)
  yl <- range(c(est_curve, band, py), na.rm = TRUE)
  plot(x, est_curve, type = "n", ylim = yl, xlab = xlab, ylab = "Fitted function (centered)", main = main, las = 1)
  polygon(c(x, rev(x)), c(band[1, ], rev(band[2, ])), col = gray(0.85), border = NA)
  points(px, py, pch = 16, cex = cex_pts)
  lines(x, est_curve, col = col, lwd = 2)
}
t_lab <- c(chol = "Serum cholesterol (mg/dl)", "log chol" = "log serum cholesterol (mg/dl)", platelet = "Platelet count",
           age = "Age (years)", size = "Tumour size (cm)")
coef_plot <- function(est, se, ests, main) {
  p1 <- ncol(est)
  off <- seq(-0.3, 0.3, length.out = length(ests))
  lo <- est - 2 * se
  hi <- est + 2 * se
  plot(NA, xlim = c(0.5, p1 + 0.5), ylim = range(c(lo[ests, ], hi[ests, ], 0), na.rm = TRUE), xaxt = "n", xlab = "",
       ylab = "Estimate with +/- 2 bootstrap SE", main = main, las = 1)
  axis(1, 1:p1, colnames(est))
  abline(h = 0, col = "gray")
  for (j in seq_along(ests)) {
    e <- ests[j]
    x <- 1:p1 + off[j]
    segments(x, lo[e, ], x, hi[e, ], col = est_col[e], lty = est_lty[e])
    points(x, est[e, ], pch = est_pch[e], col = est_col[e])
  }
  legend("top", ests, col = est_col[ests], pch = est_pch[ests], lty = est_lty[ests], horiz = TRUE, bty = "n",
         inset = c(0, -0.1), xpd = TRUE)
}
rpe_box <- function(rpe, ests, main) {
  boxplot(rpe[, ests, drop = FALSE], border = est_col[ests], names = ests, ylab = "RPE = PE(FM) / PE(estimator)",
          main = main, las = 1)
  abline(h = 1, lty = 2, col = "gray40")
}

# 3. Parameters
quick_test <- FALSE  # TRUE: small B and few splits (code check)
n_cores <- 4  # number of cores
run_part <- "both"  # "pbc", "vdx" or "both"
run_analysis <- TRUE  # FALSE: only tables and figures from the saved results
make_outputs <- TRUE
run_sensitivity <- TRUE  # PBC again with the other coding of the laboratory values
log_labs <- TRUE  # TRUE: logs of the skewed laboratory values (main coding)
alpha <- 0.05
gam <- 1.4  # GCV factor (Kim and Gu 2004)
lambda_log10 <- seq(-8, 2, by = 0.5)  # log10 grid for each lambda_k
refine <- TRUE
B_pbc <- 500  # bootstrap resamples, PBC
B_cov <- 500  # bootstrap check of (21)
B_vdx <- 200  # bootstrap resamples, VDX
n_split <- 100  # random training/test splits
train_frac <- 0.7
kappa1_grid <- 0.0125 * 2^((0:20) / 4)  # a_n = kappa1 n^(-1/8)
kappa2_grid <- c(1e-4, 0.001, 0.01, 0.1)  # r_n = kappa2 a_n^(-2) (log log n)^3 log(max(n, p))
n_tgrid <- 101
# Seeds: job b (or split s) uses seed + b (or seed + s)
seed_pbc_boot <- 41000
seed_pbc_split <- 42000
seed_vdx_boot <- 43000
seed_vdx_split <- 44000
seed_cov <- 45000
seed_cv <- 1  # folds of the CV for kappa1, kappa2
pbc_rows <- 1:312
vdx_file <- "vdx.rds"  # see data/README.md
if (quick_test) {
  B_pbc <- 20
  B_cov <- 50
  B_vdx <- 10
  n_split <- 6
}
out_dir <- if (quick_test) file.path("results", "realdata_quick") else file.path("results", "realdata")
raw_dir <- file.path(out_dir, "raw")
tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
for (dd in c(raw_dir, tab_dir, fig_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)
lambda_grid <- as.matrix(expand.grid(10^lambda_log10, 10^lambda_log10))
set <- list(lambda_grid = lambda_grid, alpha = alpha, gam = gam, refine = refine, kappa1_grid = kappa1_grid,
            kappa2_grid = kappa2_grid, seed_cv = seed_cv, train_frac = train_frac,
            tgrid = seq(0, 1, length.out = n_tgrid), B_cov = B_cov, seed_cov = seed_cov, seed_pbc_boot = seed_pbc_boot,
            seed_pbc_split = seed_pbc_split, seed_vdx_boot = seed_vdx_boot, seed_vdx_split = seed_vdx_split)
info_common <- list(date = format(Sys.time(), "%Y-%m-%d %H:%M"), R = R.version.string,
                    survival = as.character(packageVersion("survival")), platform = R.version$platform,
                    quick_test = quick_test, n_cores = n_cores, gam = gam, alpha = alpha, refine = refine,
                    grid = sprintf("log10 lambda from %g to %g by %g for each component (%d x %d values)",
                                   min(lambda_log10), max(lambda_log10), diff(lambda_log10)[1], length(lambda_log10),
                                   length(lambda_log10)))

# 4. Load data
# PBC: data pbc of the R package survival, 312 randomized patients, complete cases; event = death
data(pbc, package = "survival")
covs <- c("trt", "age", "sex", "ascites", "hepato", "spiders", "edema", "bili", "chol", "albumin", "copper",
          "alk.phos", "ast", "trig", "platelet", "protime", "stage")
dpbc <- pbc[pbc_rows, ]
cc <- complete.cases(dpbc[, covs])
dpbc <- dpbc[cc, ]
cat(sprintf("PBC: %d randomized patients, %d complete cases (removed %d); deaths %d, transplant %d, alive %d\n",
            length(pbc_rows), nrow(dpbc), sum(!cc), sum(dpbc$status == 2), sum(dpbc$status == 1), sum(dpbc$status == 0)))
# VDX: Bioconductor package breastCancerVDX, 286 patients with age; event = distant metastasis
vdx <- readRDS(vdx_file)
cl_vdx <- vdx$clin
keep <- complete.cases(cl_vdx[, c("t.dmfs", "e.dmfs", "age", "er")])
cl_vdx <- cl_vdx[keep, ]
G_vdx <- t(vdx$X[, keep])
C_vdx <- cbind(er = cl_vdx$er)
T_vdx <- cbind(age = cl_vdx$age)
vdx_time <- cl_vdx$t.dmfs
vdx_status <- cl_vdx$e.dmfs
if (nrow(cl_vdx) != 286 || anyNA(G_vdx) || any(vdx_time <= 0) || !all(vdx_status %in% c(0, 1)) || any(cl_vdx$node != 0) ||
    any(cl_vdx$treatment != 0))
  stop("VDX data: expected 286 node negative untreated patients with age, positive times and no missing expression values")
set$n_genes <- 2 * nrow(cl_vdx) - ncol(C_vdx)
set$lambda_grid_hd <- matrix(10^seq(-6.4, -5.2, by = 0.1), ncol = 1)  # VDX grid for age (no refinement)
set$refine_hd <- FALSE
cat(sprintf("VDX (breastCancerVDX %s): n = %d of %d, distant metastases %d, censored %d; probes %d; genes kept %d, p = %d\n",
            vdx$version, nrow(cl_vdx), length(keep), sum(vdx_status), sum(1 - vdx_status), nrow(vdx$X), set$n_genes,
            set$n_genes + ncol(C_vdx)))
rm(vdx)

# 5. Run the methods
if (run_analysis && run_part %in% c("pbc", "both")) {
  times <- c()
  t0 <- proc.time()[3]
  pbc_main <- pbc_analysis(dpbc, log_labs, set)
  times["data fit and boot_cov"] <- proc.time()[3] - t0
  cat(sprintf("PBC data fit: lambda_FM = (%.2e, %.2e), lambda_SM = (%.2e, %.2e), X1 = {%s}, p2 = %d, T_n = %.3f\n",
              pbc_main$lambda_fm[1], pbc_main$lambda_fm[2], pbc_main$lambda_sm[1], pbc_main$lambda_sm[2],
              paste(pbc_main$names1, collapse = ", "), pbc_main$p2, pbc_main$Tn))
  t0 <- proc.time()[3]
  pbc_boot <- run_jobs(1:B_pbc, pbc_boot_job, pbc_main$dat, set, n_cores)
  times["bootstrap of the whole fit"] <- proc.time()[3] - t0
  t0 <- proc.time()[3]
  pbc_split <- run_jobs(1:n_split, pbc_split_job, pbc_main$dat, set, n_cores)
  times["prediction splits"] <- proc.time()[3] - t0
  pbc_sens <- NULL
  if (run_sensitivity) {
    t0 <- proc.time()[3]
    pbc_sens <- pbc_analysis(dpbc, !log_labs, set)
    times["sensitivity (other coding)"] <- proc.time()[3] - t0
  }
  pbc_main$dat <- NULL
  if (!is.null(pbc_sens)) pbc_sens$dat <- NULL
  info <- c(info_common, list(B = B_pbc, B_cov = B_cov, n_split = n_split, train_frac = train_frac, log_labs = log_labs,
                              seeds = c(boot = seed_pbc_boot, split = seed_pbc_split, cov = seed_cov), times = times))
  saveRDS(list(main = pbc_main, boot = pbc_boot, split = pbc_split, sens = pbc_sens, info = info),
          file.path(raw_dir, "pbc.rds"))
  cat("PBC times (s):", paste(names(times), round(times), sep = " ", collapse = "; "), "\n")
}

if (run_analysis && run_part %in% c("vdx", "both")) {
  times <- c()
  t0 <- proc.time()[3]
  vdx_main <- vdx_analysis(G_vdx, C_vdx, T_vdx, vdx_time, vdx_status, set)
  times["data fit"] <- proc.time()[3] - t0
  cat(sprintf("VDX data fit: S1hat = {%s}, s2_hat = %d, lambda_FM = %s\n",
              paste(vdx_main$gene_names[vdx_main$S1_genes], collapse = ", "), vdx_main$s2,
              paste(signif(vdx_main$lambda_fm, 3), collapse = ", ")))
  if (vdx_main$s2 < 3) cat("s2_hat < 3: S and PS are not computed for the data fit (Section 5.3)\n")
  t0 <- proc.time()[3]
  vdx_boot <- run_jobs(1:B_vdx, vdx_boot_job, vdx_main$dat, set, n_cores)
  times["bootstrap (S1hat and S2hat fixed)"] <- proc.time()[3] - t0
  t0 <- proc.time()[3]
  vdx_split <- run_jobs(1:n_split, vdx_split_job, vdx_main$dat, set, n_cores)
  times["prediction splits"] <- proc.time()[3] - t0
  vdx_main$dat <- NULL
  info <- c(info_common, list(B = B_vdx, n_split = n_split, train_frac = train_frac, kappa1_grid = kappa1_grid,
                              grid_hd = sprintf("log10 lambda from %.1f to %.1f (%d values, no refinement)",
                                                min(log10(set$lambda_grid_hd)), max(log10(set$lambda_grid_hd)),
                                                nrow(set$lambda_grid_hd)),
                              kappa2_grid = kappa2_grid, seeds = c(boot = seed_vdx_boot, split = seed_vdx_split,
                                                                   cv = seed_cv), times = times))
  saveRDS(list(main = vdx_main, boot = vdx_boot, split = vdx_split, info = info), file.path(raw_dir, "vdx.rds"))
  cat("VDX times (s):", paste(names(times), round(times), sep = " ", collapse = "; "), "\n")
}

# 6. Metrics
pbc_res <- vdx_res <- NULL
if (make_outputs && file.exists(file.path(raw_dir, "pbc.rds"))) {
  pbc_res <- readRDS(file.path(raw_dir, "pbc.rds"))
  pm <- pbc_res$main
  pb <- boot_summary(pbc_res$boot, est_names)
  ps <- split_summary(pbc_res$split, est_names)
  pb_Tc <- sapply(pb$res, function(o) o$Tn_c)
  pb_lam <- t(sapply(pb$res, function(o) o$lambda))
  pb_edge <- t(sapply(pb$res, function(o) o$edge))
  ps_edge <- t(sapply(ps$res, function(o) o$edge))
  ps_sel <- table(factor(unlist(lapply(ps$res, function(o) pm$xnames[o$idx1])), levels = pm$xnames))
  ps_p2 <- sapply(ps$res, function(o) o$p2)
  p_boot_c <- mean(pb_Tc >= pm$Tn)
}
if (make_outputs && file.exists(file.path(raw_dir, "vdx.rds"))) {
  vdx_res <- readRDS(file.path(raw_dir, "vdx.rds"))
  cm <- vdx_res$main
  cb <- boot_summary(vdx_res$boot, c("FM", "SM", "S", "PS"))
  cs <- split_summary(vdx_res$split, c("FM", "SM", "S", "PS"))
  cb_s2 <- sapply(cb$res, function(o) o$s2)
  cs_s2 <- sapply(cs$res, function(o) o$s2)
  cs_p1 <- sapply(cs$res, function(o) length(o$S1_names))
  cs_S1 <- table(unlist(lapply(cs$res, function(o) o$S1_names)))
  gn <- function(idx) if (length(idx) == 0) "none" else paste(cm$gene_names[idx], collapse = ", ")
  gnt <- function(idx) gsub("_", "\\\\_", gn(idx))
}

# 7. Summaries
if (!is.null(pbc_res)) {
  cat("\nPart A: PBC data (p < n), log_labs =", pm$log_labs, "\n")
  cat(sprintf("n = %d, n1 = %d, censoring %.1f%%, sum of KM weights %.3f, (R2) holds: %s\n", pm$n, pm$n1,
              100 * (1 - pm$n1 / pm$n), pm$sum_w, pm$R2))
  cat(sprintf("lambda_FM = (%.3e, %.3e), lambda_SM = (%.3e, %.3e); minimizer on the edge of the first grid (FM, SM): %s\n",
              pm$lambda_fm[1], pm$lambda_fm[2], pm$lambda_sm[1], pm$lambda_sm[2], paste(pm$edge, collapse = ", ")))
  cat(sprintf("df FM (%s) = (%.2f, %.2f), df SM = (%.2f, %.2f); tr(H_W) FM %.2f, SM %.2f\n",
              paste(colnames(pm$traw), collapse = ", "), pm$df_fm[1], pm$df_fm[2], pm$df_sm[1], pm$df_sm[2], pm$trH_fm,
              pm$trH_sm))
  cat(sprintf("largest uncensored leverage FM %.3f (above 0.5: %d), SM %.3f (above 0.5: %d)\n", pm$max_lev["FM"],
              pm$n_lev05["FM"], pm$max_lev["SM"], pm$n_lev05["SM"]))
  cat(sprintf("X1 (BIC): %s (p1 = %d); X2: %s (p2 = %d)\n", paste(pm$names1, collapse = ", "), pm$p1,
              paste(pm$names2, collapse = ", "), pm$p2))
  cat(sprintf("T_n (plug-in (18)-(21)) = %.3f, p-value %.4f; chi2 critical value %.3f; T_n with boot_cov (B = %d, failed %d) = %.3f, p-value %.4f\n",
              pm$Tn, pm$pval, pm$crit, pbc_res$info$B_cov, pm$bootcov_failed, pm$Tn_boot, pm$pval_boot))
  cat(sprintf("recentered bootstrap T_n: bootstrap p-value %.3f (%d resamples); weights pi: %s\n", p_boot_c, length(pb_Tc),
              paste(names(pm$pi), round(pm$pi, 3), sep = " = ", collapse = ", ")))
  cat("checks (should be about 0):", paste(names(pm$checks), signif(pm$checks, 2), sep = " ", collapse = ", "), "\n")
  cat(sprintf("Bootstrap of the whole fit: requested %d, valid %d, failed %d (discarded, not replaced)%s\n",
              length(pbc_res$boot), pb$n_ok, pb$n_failed,
              if (pb$n_failed > 0) paste0("; messages: ", paste(pb$msgs, collapse = " | ")) else ""))
  cat(sprintf("   lambda on the edge of the first grid: FM %d, SM %d of %d; median lambda_FM (%.2e, %.2e)\n",
              sum(pb_edge[, 1]), sum(pb_edge[, 2]), pb$n_ok, median(pb_lam[, 1]), median(pb_lam[, 2])))
  cat("Estimates of beta1 (rows) with bootstrap SE in parentheses:\n")
  print(noquote(matrix(paste0(fmt(t(pm$est)), " (", fmt(t(pb$se)), ")"), pm$p1,
                       dimnames = list(pm$names1, est_names))))
  cat(sprintf("Prediction splits: requested %d, valid %d, failed %d (discarded, not replaced)\n", length(pbc_res$split),
              ps$n_ok, ps$n_failed))
  if (ps$n_failed > 0) print(ps$msgs)
  cat(sprintf("   p2 in the training sets: %s; lambda on the edge (FM, SM): %d, %d\n",
              paste(names(table(ps_p2)), table(ps_p2), sep = ": ", collapse = ", "), sum(ps_edge[, 1]), sum(ps_edge[, 2])))
  print(round(ps$tab, 4))
  if (!is.null(pbc_res$sens)) {
    pse <- pbc_res$sens
    cat(sprintf("Sensitivity, log_labs = %s: lambda_FM = (%.2e, %.2e), X1 = {%s}, p2 = %d, T_n = %.3f (p %.4f), T_n boot_cov = %.3f (p %.4f), largest leverage %.3f\n",
                pse$log_labs, pse$lambda_fm[1], pse$lambda_fm[2], paste(pse$names1, collapse = ", "), pse$p2, pse$Tn,
                pse$pval, pse$Tn_boot, pse$pval_boot, pse$max_lev["FM"]))
  }
}
if (!is.null(vdx_res)) {
  cat("\nPart B: VDX data (p > n)\n")
  cat(sprintf("n = %d, n1 = %d, p = %d, bound floor(n1/log n1) = %d, xi = %.3f, sum of KM weights %.3f\n", cm$n, cm$n1,
              cm$p, cm$bound, cm$xi, cm$sum_w))
  cat(sprintf("additive part: %s; linear part: %d clinical covariates and %d probes (variance filter)\n",
              paste(colnames(cm$traw), collapse = ", "), cm$n_clin, cm$p - cm$n_clin))
  cat(sprintf("pilot lambda %s, S1 at the pilot: {%s}; lambda_FM %s, lambda_SM %s; edges: %s\n",
              paste(signif(cm$lambda_pilot, 3), collapse = ", "), gn(cm$S1_pilot_genes), paste(signif(cm$lambda_fm, 3), collapse = ", "),
              paste(signif(cm$lambda_sm, 3), collapse = ", "), paste(names(cm$edge), cm$edge, collapse = ", ")))
  cat(sprintf("S1hat: {%s} (|S1hat| = %d); kappa = (%g, %g); s2_hat = %d {%s}; T_n^HD = %s\n",
              gn(cm$S1_genes), length(cm$S1), cm$kappa[1], cm$kappa[2], cm$s2, gn(cm$S2_genes), fmt(cm$Tn)))
  cat(sprintf("Lasso path: %d candidate sets compared, EBIC of S1hat %.3f, EBIC without covariates %.3f, error of the optimality conditions %.1e\n",
              cm$sel$n_sets, cm$sel$ebic, cm$sel$ebic0, cm$sel$kkt))
  cat(sprintf("(R2) with X_S1hat: %s, with X_S3hat^c: %s; df FM %s, df SM %s; largest leverage FM %.3f, SM %.3f\n",
              cm$R2_S1, cm$R2_S3c, paste(round(cm$df_fm, 2), collapse = ", "), paste(round(cm$df_sm, 2), collapse = ", "),
              cm$max_lev["FM"], cm$max_lev["SM"]))
  cat(sprintf("checks: lambda again %.1e, weighted ridge again %.1e\n", cm$lambda_check, cm$beta_wr_check))
  est_p <- cm$est
  colnames(est_p) <- cm$gene_names[cm$S1_genes]
  print(round(est_p, 4))
  cat(sprintf("Bootstrap (S1hat and S2hat fixed): requested %d, valid %d, failed %d; resamples with s2_hat >= 3: %d\n",
              length(vdx_res$boot), cb$n_ok, cb$n_failed, sum(cb_s2 >= 3)))
  print(round(cb$se, 4))
  cat(sprintf("Prediction splits: requested %d, valid %d, failed %d (discarded, not replaced); splits with s2_hat >= 3: %d; |S1hat| in the training sets: %s\n",
              length(vdx_res$split), cs$n_ok, cs$n_failed, sum(cs_s2 >= 3),
              paste(names(table(cs_p1)), table(cs_p1), sep = ": ", collapse = ", ")))
  if (cs$n_failed > 0) print(cs$msgs)
  print(round(cs$tab, 4))
  cat("columns in S1hat in the training sets:\n")
  print(sort(cs_S1, decreasing = TRUE))
}

# 8. Tables and figures
if (make_outputs && !is.null(pbc_res)) {
  body <- c()
  for (j in seq_len(pm$p1)) {
    body <- c(body, row_tex(pm$names1[j], fmt(pm$est[, j]), fmt(pm$se_plugin[j])),
              row_tex("", paste0("(", fmt(pb$se[, j]), ")"), ""))
  }
  write_tab("tab_pbc_estimates.tex",
            sprintf("PBC data: estimates of $\\beta_1$ for the covariates kept by the BIC (15); bootstrap standard errors in parentheses (%d valid of %d resamples of the whole fit).",
                    pb$n_ok, length(pbc_res$boot)),
            "tab:pbc-est", "lrrrrrr", c("Covariate", est_names, "SE (21), FM"), body,
            sprintf("Linear covariates standardized; log\\_labs = %s. Bootstrap: cases resampled, KM weights recomputed, $\\lambda^{\\mathrm{FM}}$, $\\lambda^{\\mathrm{SM}}$ (GCV (14) on the data) and the partition kept from the data fit. Last column: plug-in standard error of the FM estimate from (21).",
                    pm$log_labs))
  body <- c(row_tex("$p_1$, $p_2$", paste(pm$p1, pm$p2, sep = ", ")),
            row_tex("$\\chi^2_{p_2,\\alpha}$ ($\\alpha = 0.05$)", fmt(pm$crit)),
            row_tex("$\\mathcal T_n$ with the plug-in covariance (18)--(21)", fmt(pm$Tn)),
            row_tex("\\quad $p$-value ($\\chi^2_{p_2}$)", fmt(pm$pval)),
            row_tex(sprintf("$\\mathcal T_n$ with the bootstrap covariance (B = %d)", pbc_res$info$B_cov), fmt(pm$Tn_boot)),
            row_tex("\\quad $p$-value ($\\chi^2_{p_2}$)", fmt(pm$pval_boot)),
            row_tex(sprintf("Bootstrap $p$-value of $\\mathcal T_n$ (recentered, %d resamples)", length(pb_Tc)), fmt(p_boot_c)),
            row_tex("PT estimator uses", ifelse(pm$pi["PT"] == 1, "FM", "SM")),
            row_tex("Shrinkage factor $1 - (p_2-2)/\\mathcal T_n$", fmt(pm$pi["S"])))
  write_tab("tab_pbc_test.tex", "PBC data: test of $H_0: \\beta_2 = 0$ for the covariates set aside by the BIC (15).",
            "tab:pbc-test", "lr", c("", "Value"), body,
            "Bootstrap covariance: boot\\_cov, cases resampled, KM weights recomputed, $\\lambda^{\\mathrm{FM}}$ of the data fit. Recentered statistic: $n(\\widehat\\beta_2^{*}-\\widehat\\beta_2)^{\\top}\\widehat\\Sigma_{22}^{*-1}(\\widehat\\beta_2^{*}-\\widehat\\beta_2)$ from the bootstrap of the whole fit.")
  rpe_rows <- function(tab, ests) {
    best <- ests[which.max(ifelse(ests == "FM", 1, tab[ests, "rpe_mean"]))]
    sapply(ests, function(e) {
      if (tab[e, "n_valid"] == 0) return(row_tex(e, "--", "--", "--", "--", 0))
      m <- if (e == "FM") "1" else fmt(tab[e, "rpe_mean"])
      if (e == best) m <- paste0("\\textbf{", m, "}")
      row_tex(e, fmt(tab[e, "mean_pe"], 4), m, if (e == "FM") "1" else fmt(tab[e, "rpe_median"]),
              if (e == "FM") "0" else fmt(tab[e, "rpe_sd"]), tab[e, "n_valid"])
    })
  }
}
if (make_outputs && (!is.null(pbc_res) || !is.null(vdx_res))) {
  body <- c()
  note <- "RPE = PE(FM)/PE(estimator) in each split (above 1: smaller prediction error than FM), PE = $\\sum_{\\mathrm{test}} w_i(z_i-\\widehat z_i)^2$ with the KM weights of the test sample. PT, S and PS predicted as $\\widehat z_{\\mathrm{SM}}+\\pi(\\widehat z_{\\mathrm{FM}}-\\widehat z_{\\mathrm{SM}})$ with the weight $\\pi$ of the estimator. Failed splits are discarded, not replaced. Largest mean RPE in bold."
  if (!is.null(pbc_res)) {
    body <- c(body, sprintf("\\multicolumn{6}{l}{\\emph{PBC data ($p<n$): %d valid splits, %d failed}} \\\\", ps$n_ok, ps$n_failed),
              rpe_rows(ps$tab, est_names))
  }
  if (!is.null(vdx_res)) {
    if (length(body) > 0) body <- c(body, "\\midrule")
    rpe_rows_s <- function(tab, ests) {
      best <- ests[which.max(ifelse(ests == "FM", 1, ifelse(is.na(tab[ests, "rpe_mean"]), -Inf, tab[ests, "rpe_mean"])))]
      sapply(ests, function(e) {
        if (tab[e, "n_valid"] == 0) return(row_tex(e, "--", "--", "--", "--", 0))
        m <- if (e == "FM") "1" else fmt(tab[e, "rpe_mean"])
        if (e == best) m <- paste0("\\textbf{", m, "}")
        row_tex(e, fmt(tab[e, "mean_pe"], 4), m, if (e == "FM") "1" else fmt(tab[e, "rpe_median"]),
                if (e == "FM") "0" else fmt(tab[e, "rpe_sd"]), tab[e, "n_valid"])
      })
    }
    body <- c(body, sprintf("\\multicolumn{6}{l}{\\emph{VDX data ($p>n$): %d valid splits, %d failed; S and PS only in the %d splits with $\\widehat s_2\\ge3$}} \\\\",
                            cs$n_ok, cs$n_failed, sum(cs_s2 >= 3)), rpe_rows_s(cs$tab, c("FM", "SM", "S", "PS")))
  }
  write_tab("tab_rpe.tex", sprintf("Prediction comparison over %d random splits (70\\%% training, 30\\%% test).",
                                   max(length(pbc_res$split), length(vdx_res$split))),
            "tab:rpe", "lrrrrr", c("Estimator", "mean PE", "mean RPE", "median RPE", "sd RPE", "splits"), body, note)
  col_p <- if (!is.null(pbc_res)) {
    c("R package survival, data pbc, randomized patients", sprintf("%d (of 312; %d with missing covariates)", pm$n, 312 - pm$n),
      sprintf("%d deaths", pm$n1), sprintf("%d (%.1f\\%%; transplant and alive)", pm$n - pm$n1, 100 * (1 - pm$n1 / pm$n)),
      sprintf("log(days), %d to %d days", min(pm$time), max(pm$time)),
      sprintf("%d values (%d cases)", sum(table(pm$z) > 1), sum(duplicated(pm$z) | duplicated(pm$z, fromLast = TRUE))),
      "15 (standardized)", sprintf("%s (rescaled to $[0,1]$)", paste(colnames(pm$traw), collapse = ", ")), fmt(pm$sum_w))
  } else rep("", 9)
  col_s <- if (!is.null(vdx_res)) {
    c("Bioconductor package breastCancerVDX, series of Wang et al.\\ (2005)", sprintf("%d (of 344; 58 without age)", cm$n),
      sprintf("%d distant metastases", cm$n1), sprintf("%d (%.1f\\%%)", cm$n - cm$n1, 100 * (1 - cm$n1 / cm$n)),
      sprintf("log(days), %d to %d days", min(cm$time), max(cm$time)),
      sprintf("%d values (%d cases)", sum(table(cm$z) > 1), sum(duplicated(cm$z) | duplicated(cm$z, fromLast = TRUE))),
      sprintf("%d: %d clinical and %d probes, standardized", cm$p, cm$n_clin, cm$p - cm$n_clin),
      sprintf("%s (rescaled to $[0,1]$)", paste(colnames(cm$traw), collapse = ", ")),
      fmt(cm$sum_w))
  } else rep("", 9)
  items <- c("Source", "$n$", "Uncensored $n_1$", "Censored", "Response $z$", "Tied observed times", "Linear part ($p$)",
             "Additive part", "Sum of KM weights")
  write_tab("tab_data.tex", "Summaries of the two data sets.", "tab:data", "lp{5.6cm}p{5.6cm}",
            c("", "PBC ($p<n$)", "VDX ($p>n$)"), mapply(row_tex, items, col_p, col_s),
            "The KM weights add to less than one when the largest observed time is censored.")
  dcols <- list()
  if (!is.null(pbc_res)) {
    dcols[["PBC FM"]] <- c(fmt_lam(pm$lambda_fm), as.character(pm$edge[1]), fmt(pm$df_fm, 2), fmt(pm$trH_fm, 2),
                           fmt(pm$max_lev["FM"]), pm$n_lev05["FM"])
    dcols[["PBC SM"]] <- c(fmt_lam(pm$lambda_sm), as.character(pm$edge[2]), fmt(pm$df_sm, 2), fmt(pm$trH_sm, 2),
                           fmt(pm$max_lev["SM"]), pm$n_lev05["SM"])
  }
  if (!is.null(vdx_res)) {
    pad2 <- function(x) c(x, rep("--", 2 - length(x)))
    dcols[["VDX FM"]] <- c(pad2(fmt_lam(cm$lambda_fm)), as.character(cm$edge["FM"]), pad2(fmt(cm$df_fm, 2)), fmt(cm$trH_fm, 2),
                              fmt(cm$max_lev["FM"]), cm$n_lev05["FM"])
    dcols[["VDX SM"]] <- c(pad2(fmt_lam(cm$lambda_sm)), as.character(cm$edge["SM"]), pad2(fmt(cm$df_sm, 2)), fmt(cm$trH_sm, 2),
                              fmt(cm$max_lev["SM"]), cm$n_lev05["SM"])
  }
  ditems <- c("$\\lambda_1$", "$\\lambda_2$", "Minimizer on the grid edge", "df of $\\widehat f_1$", "df of $\\widehat f_2$",
              "$\\mathrm{tr}(\\mathbf H_W)$", "Largest uncensored leverage", "Uncensored cases with leverage $>0.5$")
  dm <- do.call(cbind, dcols)
  write_tab("tab_diagnostics.tex", "Diagnostics of the fits (GCV (14)).", "tab:diag",
            paste0("l", strrep("r", ncol(dm))), c("", colnames(dm)),
            sapply(seq_along(ditems), function(k) row_tex(ditems[k], dm[k, ])),
            paste0(if (!is.null(pbc_res)) sprintf("$f_1, f_2$: %s (PBC)", paste(colnames(pm$traw), collapse = " and ")) else "",
                   if (!is.null(vdx_res)) sprintf("; %s (VDX)", paste(colnames(cm$traw), collapse = " and ")) else "",
                   ". df: trace of the one-function smoother (8) at its $\\lambda_k$. Leverage: $(\\mathbf H_W)_{ii}$ of (13); for VDX FM the fit with $\\mathbf X_{\\widehat{\\mathcal S}_3^c}$ and $\\lambda^{\\mathrm{FM}}$ (the fit of (30)). Edge: GCV minimizer of the first grid on its boundary."))
}
if (make_outputs && !is.null(pbc_res) && !is.null(pbc_res$sens)) {
  pse <- pbc_res$sens
  sitems <- function(a) c(sprintf("%s, %s", fmt_lam(a$lambda_fm[1]), fmt_lam(a$lambda_fm[2])),
                          sprintf("%s, %s", fmt_lam(a$lambda_sm[1]), fmt_lam(a$lambda_sm[2])),
                          sprintf("%s, %s", fmt(a$df_fm[1], 2), fmt(a$df_fm[2], 2)), fmt(a$trH_fm, 2),
                          sprintf("%s (%d)", fmt(a$max_lev["FM"]), a$n_lev05["FM"]), paste(a$names1, collapse = ", "),
                          a$p2, fmt(a$Tn), fmt(a$pval), fmt(a$Tn_boot), fmt(a$pval_boot))
  sl <- c("$\\lambda^{\\mathrm{FM}}$ ($f_1$, $f_2$)", "$\\lambda^{\\mathrm{SM}}$", "df of $\\widehat f_1$, $\\widehat f_2$ (FM)",
          "$\\mathrm{tr}(\\mathbf H_W)$ (FM)", "Largest uncensored leverage (cases $>0.5$)", "Kept by the BIC (15)", "$p_2$",
          "$\\mathcal T_n$, plug-in (21)", "\\quad $p$-value", "$\\mathcal T_n$, bootstrap covariance", "\\quad $p$-value")
  a1 <- sitems(pm)
  a2 <- sitems(pse)
  write_tab("tab_pbc_sensitivity.tex", "PBC data: main coding and the sensitivity run with the other coding of the laboratory values.",
            "tab:pbc-sens", "lp{4.6cm}p{4.6cm}",
            c("", sprintf("log\\_labs = %s", pm$log_labs), sprintf("log\\_labs = %s", pse$log_labs)),
            sapply(seq_along(sl), function(k) row_tex(sl[k], a1[k], a2[k])),
            "log\\_labs = TRUE: log of bili, copper, alk.phos, ast, trig and protime, and $f_1$ of log chol; FALSE: covariates as given (as Liu, Yang and Xia 2017), $f_1$ of chol. $f_2$: platelet.")
  write_tab("tab_pbc_sensitivity_estimates.tex",
            sprintf("PBC data, sensitivity run (log\\_labs = %s): estimates of $\\beta_1$ (plug-in standard error of FM from (21)).", pse$log_labs),
            "tab:pbc-sens-est", "lrrrrrr", c("Covariate", est_names, "SE (21), FM"),
            sapply(seq_len(pse$p1), function(j) row_tex(pse$names1[j], fmt(pse$est[, j]), fmt(pse$se_plugin[j]))))
}
if (make_outputs && !is.null(vdx_res)) {
  body <- c(row_tex("$n$, $n_1$, $p$", sprintf("%d, %d, %d", cm$n, cm$n1, cm$p)),
            row_tex("Bound $\\lfloor n_1/\\log n_1\\rfloor$; $\\xi$ of the EBIC (26)", sprintf("%d; %s", cm$bound, fmt(cm$xi))),
            row_tex("Linear part: clinical covariates, probes", sprintf("%d, %d (largest variance)", cm$n_clin, cm$p - cm$n_clin)),
            row_tex("Pilot $\\lambda$ (additive part only)", paste(fmt_lam(cm$lambda_pilot), collapse = ", ")),
            row_tex("Set selected with the pilot $\\lambda$", gnt(cm$S1_pilot_genes)),
            row_tex("$\\lambda^{\\mathrm{FM}}$; $\\lambda^{\\mathrm{SM}}$", paste(paste(fmt_lam(cm$lambda_fm), collapse = ", "), paste(fmt_lam(cm$lambda_sm), collapse = ", "), sep = "; ")),
            row_tex("$\\widehat{\\mathcal S}_1$ (genes)", gnt(cm$S1_genes)),
            row_tex("$\\kappa_1$, $\\kappa_2$ (5-fold CV)", sprintf("%g, %g", cm$kappa[1], cm$kappa[2])),
            row_tex("$\\widehat{\\mathcal S}_2$ (genes); $\\widehat s_2$", sprintf("%s; %d", gnt(cm$S2_genes), cm$s2)),
            row_tex("$\\mathcal T_n^{\\mathrm{HD}}$ (30)", if (cm$s2 >= 3) sprintf("%s ($p$-value %s)", fmt(cm$Tn), fmt(cm$pval)) else "not computed ($\\widehat s_2<3$)"),
            row_tex("S and PS computed", if (cm$s2 >= 3) "yes" else "no ($\\widehat s_2<3$)"),
            row_tex("(R2) with $\\mathbf X_{\\widehat{\\mathcal S}_1}$; with $\\mathbf X_{\\widehat{\\mathcal S}_3^c}$", paste(cm$R2_S1, cm$R2_S3c, sep = "; ")))
  write_tab("tab_vdx_selection.tex", "VDX data: selection and tuning of the $p>n$ procedure (Section 5).", "tab:vdx-sel",
            "lp{6.5cm}", c("", "Value"), body,
            "Genes are given by their Affymetrix probe names. Additive part: age. $\\kappa_1$ on a grid with quarter steps on the $\\log_2$ scale from 0.0125 to 0.4.")
  ests_s <- c("FM", "SM", "S", "PS")
  body <- c()
  for (j in seq_along(cm$S1)) {
    body <- c(body, row_tex(gnt(cm$S1_genes[j]), fmt(cm$est[ests_s, j])),
              row_tex("", ifelse(is.na(cm$est[ests_s, j]), "--", paste0("(", fmt(cb$se[ests_s, j]), ")"))))
  }
  write_tab("tab_vdx_estimates.tex",
            sprintf("VDX data: estimates of $\\beta_1$ on $\\widehat{\\mathcal S}_1$; bootstrap standard errors in parentheses (%d valid of %d resamples, $\\widehat{\\mathcal S}_1$ fixed).",
                    cb$n_ok, length(vdx_res$boot)),
            "tab:vdx-est", "lrrrr", c("Covariate", ests_s), body,
            paste0("FM: post-selection weighted ridge (28)--(29); SM: (16) on $\\mathbf X_{\\widehat{\\mathcal S}_1}$. ",
                   if (cm$s2 < 3) sprintf("S and PS are not computed because $\\widehat s_2 = %d < 3$ (Section 5.3). ", cm$s2) else "",
                   "Bootstrap: cases resampled, KM weights recomputed; $\\lambda^{\\mathrm{FM}}$, $\\widehat{\\mathcal S}_1$, $\\widehat{\\mathcal S}_2$, the filtered probes and $\\kappa_1$, $\\kappa_2$ kept from the data fit."))
}
if (make_outputs && (!is.null(pbc_res) || !is.null(vdx_res))) {
  tabs <- sort(list.files(tab_dir, pattern = "^tab_.*\\.tex$"))
  writeLines(c("\\documentclass[11pt]{article}", "\\usepackage{booktabs}", "\\usepackage{amsmath,amssymb}",
               "\\usepackage[margin=2cm]{geometry}", "\\begin{document}", paste0("\\input{", tabs, "}"), "\\end{document}"),
             file.path(tab_dir, "all_tables.tex"))
  if (nzchar(Sys.which("pdflatex"))) {
    owd <- setwd(tab_dir)
    res_tex <- tryCatch(system2("pdflatex", c("-interaction=nonstopmode", "all_tables.tex"), stdout = FALSE, stderr = FALSE),
                        error = function(e) 1)
    setwd(owd)
    cat("all_tables.tex compiled:", res_tex == 0, "\n")
  } else cat("pdflatex not found: compile results/.../tables/all_tables.tex by hand\n")
}

if (make_outputs && !is.null(pbc_res)) {
  open_pdf("fig_km_pbc", 6, 4.5)
  km_plot(pm$time / 365.25, pm$delta, "Years", "PBC data")
  dev.off()
  open_pdf("fig_pbc_fhat", 8, 7)
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 2.5, 1))
  for (k in 1:2) for (e in c("FM", "SM")) {
    rng <- range(pm$traw[, k])
    x <- rng[1] + set$tgrid * diff(rng)
    bc <- t(sapply(pb$res, function(o) o$curves[[e]][, k]))
    fhat_panel(x, bc, pm$curves[[e]][, k], pm$traw[pm$delta == 1, k], pm$pres[[e]][, k], est_col[e],
               t_lab[colnames(pm$traw)[k]], paste(e, "fit"))
  }
  dev.off()
  open_pdf("fig_pbc_coef", 8, 5)
  par(mar = c(4, 4.5, 3, 1))
  coef_plot(pm$est, pb$se, est_names, "")
  dev.off()
  u <- pm$delta == 1
  open_pdf("fig_pbc_leverage", 9, 4.5)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
  plot(pm$z[u], pm$h_fm[u], ylim = c(0, 1), pch = 16, cex = 0.7, xlab = "log time (days), uncensored cases",
       ylab = "Leverage (H_W)_ii", main = "FM fit", las = 1)
  abline(h = 0.5, lty = 2, col = "gray40")
  plot(pm$traw[u, 1], pm$h_fm[u], ylim = c(0, 1), pch = 16, cex = 0.7, xlab = t_lab[colnames(pm$traw)[1]],
       ylab = "Leverage (H_W)_ii", main = "FM fit", las = 1)
  abline(h = 0.5, lty = 2, col = "gray40")
  dev.off()
  open_pdf("fig_pbc_tn_boot", 9, 4.5)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
  xmax <- max(c(pb_Tc, qchisq(0.999, pm$p2), pm$Tn))
  hist(pb_Tc, breaks = 30, freq = FALSE, xlim = c(0, xmax), col = gray(0.88), border = "white",
       xlab = "Recentered bootstrap T_n", main = sprintf("Bootstrap T_n and chi-square(%d) density", pm$p2), las = 1)
  curve(dchisq(x, pm$p2), add = TRUE, lwd = 2)
  abline(v = pm$Tn, lty = 2)
  abline(v = pm$crit, lty = 3)
  legend("topright", c("chi-square density", "observed T_n", "critical value"), lty = c(1, 2, 3), lwd = c(2, 1, 1), bty = "n")
  qqplot(qchisq(ppoints(length(pb_Tc)), pm$p2), pb_Tc, pch = 16, cex = 0.5, xlab = sprintf("chi-square(%d) quantiles", pm$p2),
         ylab = "Recentered bootstrap T_n", main = "Q-Q plot", las = 1)
  abline(0, 1, lty = 2)
  dev.off()
  open_pdf("fig_pbc_rpe", 6, 4.5)
  rpe_box(ps$rpe, c("SM", "PT", "S", "PS"), "PBC data")
  dev.off()
  open_pdf("fig_pbc_selection", 8, 4.5)
  par(mar = c(6.5, 4.5, 2, 1))
  barplot(ps_sel / ps$n_ok, las = 2, ylim = c(0, 1), col = gray(0.6), border = NA,
          ylab = "Share of training sets", main = "Covariates kept by the BIC (15)")
  dev.off()
}
if (make_outputs && !is.null(vdx_res)) {
  open_pdf("fig_km_vdx", 6, 4.5)
  km_plot(cm$time / 365.25, cm$delta, "Years", "VDX data")
  dev.off()
  open_pdf("fig_vdx_fhat", 8, 3.8 * ncol(cm$traw))
  par(mfrow = c(ncol(cm$traw), 2), mar = c(4.5, 4.5, 2.5, 1))
  for (k in seq_len(ncol(cm$traw))) for (e in c("FM", "SM")) {
    rng <- range(cm$traw[, k])
    x <- rng[1] + set$tgrid * diff(rng)
    bc <- t(sapply(cb$res, function(o) o$curves[[e]][, k]))
    fhat_panel(x, bc, cm$curves[[e]][, k], cm$traw[cm$delta == 1, k], cm$pres[[e]][, k], est_col[e],
               t_lab[colnames(cm$traw)[k]], paste(e, "fit"))
  }
  dev.off()
  ests_s <- c("FM", "SM", "S", "PS")[c(TRUE, TRUE, cm$s2 >= 3, cm$s2 >= 3)]
  open_pdf("fig_vdx_coef", 6, 4.5)
  par(mar = c(4, 4.5, 3, 1))
  est_s <- cm$est
  colnames(est_s) <- cm$gene_names[cm$S1_genes]
  coef_plot(est_s, cb$se, ests_s, "")
  dev.off()
  u <- cm$delta == 1
  open_pdf("fig_vdx_leverage", 6, 4.5)
  plot(cm$z[u], cm$h_fm[u], ylim = c(0, 1), pch = 16, cex = 0.7, xlab = "log time (days), uncensored cases",
       ylab = "Leverage (H_W)_ii", main = "Fit with the selected genes, lambda FM", las = 1)
  abline(h = 0.5, lty = 2, col = "gray40")
  dev.off()
  ests_r <- c("SM", "S", "PS")[colSums(!is.na(cs$rpe[, c("SM", "S", "PS"), drop = FALSE])) > 0]
  open_pdf("fig_vdx_rpe", 6, 4.5)
  rpe_box(cs$rpe, ests_r, "VDX data")
  dev.off()
}
if (make_outputs && !is.null(pbc_res) && !is.null(vdx_res)) {
  open_pdf("fig_km_both", 9, 4.5)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
  km_plot(pm$time / 365.25, pm$delta, "Years", "PBC data")
  km_plot(cm$time / 365.25, cm$delta, "Years", "VDX data")
  dev.off()
  open_pdf("fig_rpe_both", 9, 4.5)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
  rpe_box(ps$rpe, c("SM", "PT", "S", "PS"), "PBC data")
  rpe_box(cs$rpe, ests_r, "VDX data")
  dev.off()
  # Figure 2 of the paper
  open_pdf("fig_fhat_fm_both", 6.6, 2.9, ps = 9.5)
  par(mfrow = c(1, ncol(pm$traw) + ncol(cm$traw)), mar = c(3.4, 3.6, 1.8, 0.6), mgp = c(2.2, 0.6, 0), tcl = -0.3, cex = 1)
  pan <- 0
  for (a in list(list(m = pm, b = pb, name = "PBC"), list(m = cm, b = cb, name = "VDX"))) for (k in seq_len(ncol(a$m$traw))) {
    rng <- range(a$m$traw[, k])
    x <- rng[1] + set$tgrid * diff(rng)
    bc <- t(sapply(a$b$res, function(o) o$curves$FM[, k]))
    fhat_panel(x, bc, a$m$curves$FM[, k], a$m$traw[a$m$delta == 1, k], a$m$pres$FM[, k], est_col["FM"],
               t_lab[colnames(a$m$traw)[k]], "", cex_pts = 0.5)
    pan <- pan + 1
    mtext(paste0("(", letters[pan], ")"), side = 3, line = 0.4, adj = 0, cex = 1)
  }
  dev.off()
}

# run_info.txt
if (make_outputs && (!is.null(pbc_res) || !is.null(vdx_res))) {
  inf <- if (!is.null(pbc_res)) pbc_res$info else vdx_res$info
  lines <- c("Run information of realdata_ch4.R", paste("Date of the analysis run:", inf$date), paste("R:", inf$R),
             paste("Platform:", inf$platform), paste("survival package:", inf$survival),
             paste("quick_test:", inf$quick_test, "; n_cores:", inf$n_cores),
             sprintf("GCV (14) with the factor gam = %.1f; %s; local refinement: %s; alpha = %.2f", inf$gam, inf$grid, inf$refine, inf$alpha))
  if (!is.null(pbc_res)) {
    pi_ <- pbc_res$info
    lines <- c(lines, "", sprintf("PBC (log_labs = %s): B = %d (seeds %d + b), boot_cov B = %d (seed %d), %d splits (seeds %d + s), training share %.2f",
                                  pi_$log_labs, pi_$B, pi_$seeds["boot"], pi_$B_cov, pi_$seeds["cov"], pi_$n_split, pi_$seeds["split"], pi_$train_frac),
               sprintf("  times (s): %s", paste(names(pi_$times), round(pi_$times), sep = " ", collapse = "; ")),
               sprintf("  bootstrap of the whole fit: requested %d, valid %d, failed %d (discarded, not replaced)%s",
                       length(pbc_res$boot), pb$n_ok, pb$n_failed, if (pb$n_failed > 0) paste0(": ", paste(pb$msgs, collapse = " | ")) else ""),
               sprintf("  boot_cov: failed resamples %d", pm$bootcov_failed),
               sprintf("  prediction splits: requested %d, valid %d, failed %d (discarded, not replaced)", length(pbc_res$split), ps$n_ok, ps$n_failed),
               if (ps$n_failed > 0) paste("  failure messages:", paste(names(ps$msgs), ps$msgs, sep = " x", collapse = " | ")) else NULL,
               sprintf("  GCV minimizer on the edge of the first grid: data fit (FM, SM) %s; bootstrap FM %d, SM %d of %d; splits FM %d, SM %d of %d",
                       paste(pm$edge, collapse = ", "), sum(pb_edge[, 1]), sum(pb_edge[, 2]), pb$n_ok, sum(ps_edge[, 1]), sum(ps_edge[, 2]), ps$n_ok),
               if (!is.null(pbc_res$sens)) sprintf("  sensitivity run (log_labs = %s): edge %s, boot_cov failed %d", pbc_res$sens$log_labs,
                                                   paste(pbc_res$sens$edge, collapse = ", "), pbc_res$sens$bootcov_failed) else NULL)
  }
  if (!is.null(vdx_res)) {
    si <- vdx_res$info
    lines <- c(lines, "", sprintf("VDX: B = %d (seeds %d + b), %d splits (seeds %d + s), CV fold seed %d, kappa1 grid %s, kappa2 grid %s",
                                  si$B, si$seeds["boot"], si$n_split, si$seeds["split"], si$seeds["cv"],
                                  paste(si$kappa1_grid, collapse = ", "), paste(si$kappa2_grid, collapse = ", ")),
               sprintf("  smoothing parameter grid of the VDX data: %s", si$grid_hd),
               sprintf("  times (s): %s", paste(names(si$times), round(si$times), sep = " ", collapse = "; ")),
               sprintf("  bootstrap (S1hat and S2hat fixed): requested %d, valid %d, failed %d; resamples with s2_hat >= 3: %d",
                       length(vdx_res$boot), cb$n_ok, cb$n_failed, sum(cb_s2 >= 3)),
               sprintf("  prediction splits: requested %d, valid %d, failed %d (discarded, not replaced); splits with s2_hat >= 3: %d",
                       length(vdx_res$split), cs$n_ok, cs$n_failed, sum(cs_s2 >= 3)),
               if (cs$n_failed > 0) paste("  failure messages:", paste(names(cs$msgs), cs$msgs, sep = " x", collapse = " | ")) else NULL,
               sprintf("  GCV minimizer on the edge of the first grid, data fit (pilot, FM, SM): %s", paste(cm$edge, collapse = ", ")),
               sprintf("  Lasso path, data fit: %d candidate sets compared, EBIC of S1hat %.3f, without covariates %.3f; splits where the fit without covariates has a smaller EBIC: %d of %d",
                       cm$sel$n_sets, cm$sel$ebic, cm$sel$ebic0, sum(sapply(cs$res, function(o) o$sel$ebic0 < o$sel$ebic)), cs$n_ok),
               sprintf("  data fit: s2_hat = %d, so S and PS %s", cm$s2, if (cm$s2 >= 3) "computed" else "not computed (Section 5.3)"))
  }
  writeLines(lines, file.path(out_dir, "run_info.txt"))
}
