# Small checks of functions_ch4.R on toy data. Run from the folder code: Rscript test_functions_ch4.R
source("functions_ch4.R")

# Toy data: p = 6 (p1 = p2 = 3), q = 2, normal censoring
gen_data <- function(n, beta, cens_loc, rho = 0.5) {
  p <- length(beta)
  Cx <- rho^abs(outer(1:p, 1:p, "-"))
  X <- matrix(rnorm(n * p), n, p) %*% chol(Cx)
  tmat <- cbind(round(runif(n), 3), round(runif(n), 3))
  f <- sin(2 * pi * tmat[, 1]) + 4 * (tmat[, 2] - 0.5)^2 - 1 / 3
  y <- 0.8 + drop(X %*% beta) + f + rnorm(n, sd = 0.5)
  cc <- rnorm(n, cens_loc, 1.5)
  z <- pmin(y, cc) + rnorm(n, sd = 1e-9)  # tiny jitter: no ties among z
  list(z = z, delta = as.numeric(y <= cc), X = X, tmat = tmat)
}

set.seed(20261130)
beta <- c(1, -0.5, 0.7, 0, 0, 0)
lam <- c(2e-4, 5e-4)
dat <- gen_data(150, beta, 2)
z <- dat$z; delta <- dat$delta; X <- dat$X; tmat <- dat$tmat
n <- length(z)
cat(sprintf("Data: n = %d, censoring = %.3f\n", n, 1 - mean(delta)))

# 1. KM weights: sum, no censoring, IPCW form (6)
w <- km_weights(z, delta)
o <- order(z)
Gm <- c(1, cumprod(((n - 1:n) / (n - 1:n + 1))^(1 - delta[o])))[1:n]
w_ipcw <- numeric(n); w_ipcw[o] <- delta[o] / (n * Gm)
cat(sprintf("1. sum of weights = %.6f (largest z censored: %s); no censoring gives 1/n: %s; max|eq.(5) - eq.(6)| = %.1e\n",
            sum(w), delta[o][n] == 0, isTRUE(all.equal(km_weights(z, rep(1, n)), rep(1 / n, n))), max(abs(w - w_ipcw))))

# 2. Closed form (12), (13) against the backfitting of Algorithm 2
fit <- fit_plam(z, delta, X, tmat, lam)
bf <- kmw_backfit(z, delta, X, tmat, lam)
yhat_bf <- bf$theta[1] + drop(X %*% bf$theta[-1]) + rowSums(bf$f)
cat(sprintf("2. backfitting: %d iterations; max|beta closed - backfit| = %.1e; max|fitted| diff = %.1e; |beta0| diff = %.1e\n",
            bf$iterations, max(abs(fit$beta - bf$theta[-1])), max(abs(fit$yhat - yhat_bf)), abs(fit$beta0 - bf$theta[1])))

# 3. Leverages and leave-one-out identity (18)
unc <- which(delta == 1)
ids <- unc[seq(1, length(unc), length.out = 8)]
dif <- sapply(ids, function(i) {
  wi <- w; wi[i] <- 0
  fi <- fit_plam(z, delta, X, tmat, lam, w = wi)
  abs((z[i] - fi$yhat[i]) - fit$eps[i] / (1 - fit$h[i]))
})
cat(sprintf("3. leverages: censored max = %.1e, uncensored in [%.3f, %.3f], tr(H_W) = %.2f <= n1 = %d; loo identity max diff = %.1e\n",
            max(abs(fit$h[delta == 0])), min(fit$h[unc]), max(fit$h[unc]), fit$trH, fit$n1, max(dif)))

# 4. No censoring: psi_hat_i = phi_hat_i
phi <- fit$Xt * fit$eps_loo
cat(sprintf("4. no censoring: max|psi_hat - phi| = %.1e\n", max(abs(psi_hat(z, rep(1, n), phi) - phi))))

# 5. Whole p < n procedure
grid <- as.matrix(expand.grid(10^seq(-7, -2, by = 0.5), 10^seq(-7, -2, by = 0.5)))
t0 <- proc.time()[3]
r_true <- lowdim_estimators(z, delta, X, tmat, grid, idx1 = 1:3)
r_bic <- lowdim_estimators(z, delta, X, tmat, grid)
cat(sprintf("5. p < n (%.1f s): lambda_FM = (%.1e, %.1e), lambda_SM = (%.1e, %.1e), T_n = %.2f, largest uncensored leverage = %.3f\n",
            proc.time()[3] - t0, r_true$lambda_fm[1], r_true$lambda_fm[2], r_true$lambda_sm[1], r_true$lambda_sm[2], r_true$Tn, r_true$max_lev))
print(round(rbind(true = beta[1:3], FM = r_true$FM, SM = r_true$SM, PT = r_true$PT, S = r_true$S, PS = r_true$PS), 3))
cat(sprintf("   BIC partition: X1 = {%s}, T_n = %.2f\n", paste(r_bic$idx1, collapse = ", "), r_bic$Tn))
res <- try(shrink_lowdim(1, 1, 2, p2 = 2), silent = TRUE)
cat(sprintf("   p2 = 2 stops with: %s", attr(res, "condition")$message), "\n")

# 6. Whole p > n procedure (toy data, n = 150, p = 200)
set.seed(20261131)
n <- 150; p <- 200
bh <- c(rep(1.5, 4), rep(0.25, 10), rep(0, p - 14))
dh <- gen_data(n, bh, 2, rho = 0.3)
grid_h <- as.matrix(expand.grid(10^seq(-7, -2, by = 1), 10^seq(-7, -2, by = 1)))
t0 <- proc.time()[3]
rh <- highdim_estimators(dh$z, dh$delta, dh$X, dh$tmat, grid_h, kappa1_grid = c(0.05, 0.1, 0.2), kappa2_grid = c(0.01, 0.1, 1))
cat(sprintf("6. p > n (%.1f s): censoring = %.3f, n1 = %d, |S1hat| = %d (true strong found: %d of 4), s2_hat = %d (weak found: %d of 10),",
            proc.time()[3] - t0, 1 - mean(dh$delta), sum(dh$delta), length(rh$S1), sum(rh$S1 <= 4), rh$s2, sum(rh$S2 > 4 & rh$S2 <= 14)))
cat(sprintf(" kappa = (%.2f, %.2f), T_n^HD = %.2f\n", rh$kappa[1], rh$kappa[2], rh$Tn_HD))
k <- intersect(rh$S1, 1:4)
if (!is.null(rh$S)) print(round(rbind(true = bh[k], FM = rh$FM[match(k, rh$S1)], SM = rh$SM[match(k, rh$S1)],
                                      S = rh$S[match(k, rh$S1)], PS = rh$PS[match(k, rh$S1)]), 3))

# 7. Fast computation against the direct n x n form
fit_ref <- function(z, delta, X, tmat, lambda) {
  w <- km_weights(z, delta)
  sm <- smoother_sum(additive_setup(tmat, lambda), w)
  Xt <- X - sm$SA %*% X
  XAX <- t(Xt) %*% (w * X)
  beta <- drop(solve(XAX, t(Xt) %*% (w * z)))
  H <- sm$SA + Xt %*% solve(XAX, t(Xt * w))
  yhat <- drop(H %*% z)
  list(beta = beta, yhat = yhat, h = diag(H), trH = sum(diag(H)), H = H,
       gcv = sum(w * (z - yhat)^2) / (1 - sum(diag(H)) / sum(delta))^2)
}
set.seed(20261130)
grid6 <- as.matrix(expand.grid(10^seq(-7, -2, by = 1), 10^seq(-7, -2, by = 1)))
grid11 <- as.matrix(expand.grid(10^seq(-7, -2, by = 0.5), 10^seq(-7, -2, by = 0.5)))
for (n7 in c(150, 300)) {
  d7 <- gen_data(n7, beta, 2)
  f_new <- fit_plam(d7$z, d7$delta, d7$X, d7$tmat, lam)
  f_ref <- fit_ref(d7$z, d7$delta, d7$X, d7$tmat, lam)
  cat(sprintf("7a. n = %d: fast vs direct form: max|beta| diff %.1e, max|y_hat| diff %.1e, max|h| diff %.1e, tr(H_W) diff %.1e, max|H| diff %.1e\n",
              n7, max(abs(f_new$beta - f_ref$beta)), max(abs(f_new$yhat - f_ref$yhat)), max(abs(f_new$h - f_ref$h)),
              abs(f_new$trH - f_ref$trH), max(abs(f_new$H - f_ref$H))))
  t0 <- proc.time()[3]
  g_ref <- apply(grid6, 1, function(l) fit_ref(d7$z, d7$delta, d7$X, d7$tmat, l)$gcv)
  t1 <- proc.time()[3]
  ch <- choose_lambda(d7$z, d7$delta, d7$X, d7$tmat, grid6, gam = 1)  # gam = 1: plain GCV
  t2 <- proc.time()[3]
  cat(sprintf("7b. GCV (14) on the 6 x 6 grid: max relative diff %.1e, same minimizer: %s; time direct %.2f s, fast %.2f s\n",
              max(abs(ch$gcv - g_ref) / g_ref), identical(which.min(g_ref), which.min(ch$gcv)), t1 - t0, t2 - t1))
  c11 <- choose_lambda(d7$z, d7$delta, d7$X, d7$tmat, grid11, gam = 1)
  c6r <- choose_lambda(d7$z, d7$delta, d7$X, d7$tmat, grid6, refine = TRUE, gam = 1)
  cat(sprintf("7c. 11 x 11 grid (121 values): lambda = (%.1e, %.1e), GCV %.6f; 6 x 6 grid + refinement (60 values): lambda = (%.1e, %.1e), GCV %.6f\n",
              c11$lambda[1], c11$lambda[2], min(c11$gcv), c6r$lambda[1], c6r$lambda[2], min(c6r$gcv)))
}
w7 <- km_weights(dh$z, dh$delta)
sc7 <- smoother_chol(additive_basis(dh$tmat), w7, rh$lambda_fm)
Ah7 <- A_half(apply_SA(sc7, diag(length(dh$z))), w7)
bound7 <- floor(sum(dh$delta) / log(sum(dh$delta)))
pa <- lasso_path(drop(Ah7 %*% dh$z), Ah7 %*% dh$X)
pb <- lasso_path(drop(Ah7 %*% dh$z), Ah7 %*% dh$X, max_size = 2 * bound7)
sets_a <- unique(Filter(function(M) length(M) <= bound7, lapply(1:ncol(pa$beta), function(m) which(pa$beta[, m] != 0))))
sets_b <- unique(Filter(function(M) length(M) <= bound7, lapply(1:ncol(pb$beta), function(m) which(pb$beta[, m] != 0))))
cat(sprintf("7d. Lasso path: %d of 60 values of mu computed with the stop; candidate sets of size <= %d identical: %s\n",
            ncol(pb$beta), bound7, identical(sets_a, sets_b)))
bc <- boot_cov(z, delta, X, tmat, r_true$lambda_fm, B = 50)
cat(sprintf("7e. boot_cov (B = 50, n = 150): failed %d; bootstrap variances of sqrt(n) beta_hat: %s\n", bc$failed,
            paste(sprintf("%.2f", diag(bc$S)), collapse = ", ")))
# ridge_path against weighted_ridge
SA7 <- apply_SA(sc7, diag(length(dh$z)))
wr7 <- weighted_ridge(dh$z, dh$X, SA7, w7, rh$S1, rh$kappa[1], rh$kappa[2])
bt7 <- ridge_path(dh$z, dh$X, SA7, w7, rh$S1, wr7$rn / length(dh$z))
cat(sprintf("7f. ridge_path vs weighted_ridge: max|beta_tilde| diff %.1e\n", max(abs(bt7 - wr7$beta_tilde))))

# 8. Spline basis, kernel form of the fit and the sets of the Lasso path
v8 <- sort(unique(tmat[, 1]))
Z8 <- spline_basis(v8)
s8 <- rnorm(ncol(Z8))
cat(sprintf("8a. spline_basis: relative difference of g'K g and s's %.1e\n",
            abs(drop(t(Z8 %*% s8) %*% spline_penalty(v8) %*% (Z8 %*% s8)) / sum(s8^2) - 1)))
# 8b. FM fit against the kernel form of the smoothing spline
fit_kernel <- function(z, w, X, tmat, lambda) {
  u <- w > 0
  V <- diag(1 / w[u])
  for (k in 1:ncol(tmat)) {
    m <- outer(tmat[u, k], tmat[u, k], pmin); M <- outer(tmat[u, k], tmat[u, k], pmax)
    V <- V + m^2 * (3 * M - m) / 6 / lambda[k]
  }
  D <- cbind(1, tmat[u, ], X[u, ])
  solve(t(D) %*% solve(V, D), t(D) %*% solve(V, z[u]))[-(1:(1 + ncol(tmat)))]
}
for (l8 in c(1e-6, 1e-3, 1, 100)) {
  f8 <- fit_plam(z, delta, X, tmat, c(l8, l8), full = FALSE)
  cat(sprintf("8b. lambda = %g: max|beta_hat - kernel form| = %.1e\n", l8, max(abs(f8$beta - fit_kernel(z, w, X, tmat, c(l8, l8))))))
}
# 8c. Sets of the Lasso path of (25): optimality conditions
Xt8 <- dh$X - apply_SA(sc7, dh$X)
pa8 <- lasso_path_sets(crossprod(Xt8, w7 * dh$X), drop(crossprod(Xt8, w7 * dh$z)), max_size = 2 * bound7)
k8 <- length(pa8$mu)
zs8 <- drop(Ah7 %*% dh$z); Xs8 <- Ah7 %*% dh$X
same8 <- sapply(1:(k8 - 1), function(i) {
  b <- lasso_path(zs8, Xs8, nmu = 2, ratio = sqrt(pa8$mu[i] * pa8$mu[i + 1]) / (2 * max(abs(crossprod(Xs8, zs8)))), tol = 1e-10)$beta[, 2]
  identical(which(b != 0), sort(pa8$sets[[i]]))
})
cat(sprintf("8c. Lasso path: %d changes, largest error of the optimality conditions %.1e; same set as coordinate descent in %d of %d intervals\n",
            k8, pa8$kkt, sum(same8), length(same8)))
sel8 <- select_S1(dh$z, dh$delta, dh$X, dh$tmat, rh$lambda_fm)
cat(sprintf("    sets compared by the EBIC (26): %d (on a grid of 60 values of mu: %d); EBIC %.2f, without covariates %.2f\n",
            sel8$n_sets, length(sets_a), sel8$ebic, sel8$ebic0))
