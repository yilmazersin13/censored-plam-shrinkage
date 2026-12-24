# Functions of the paper: right-censored partially linear additive model with Kaplan-Meier weights and smoothing
# splines. Equation numbers refer to the paper. Base R.
# Important: rows of z, delta, X and tmat must be in the same order; X has no intercept column.

# Kaplan-Meier (Stute) weights, eq. (5): w_(i) = delta_(i)/(n - i + 1) prod_{r < i} ((n - r)/(n - r + 1))^delta_(r)
km_weights <- function(z, delta) {
  z <- as.numeric(z); delta <- as.numeric(delta)
  n <- length(z)
  o <- order(z, 1 - delta)
  ds <- delta[o]
  w_sorted <- numeric(n)
  P <- 1
  for (i in 1:n) {
    w_sorted[i] <- ds[i] * P / (n - i + 1)
    P <- P * ((n - i) / (n - i + 1))^ds[i]
  }
  w <- numeric(n)
  w[o] <- w_sorted
  w
}

# Penalty matrix K = Q R^{-1} Q' of the natural cubic spline (Green and Silverman 1994)
spline_penalty <- function(v) {
  d <- length(v)
  h <- diff(v)
  Q <- matrix(0, d, d - 2)
  R <- matrix(0, d - 2, d - 2)
  for (l in 1:(d - 2)) {
    Q[l, l] <- 1 / h[l]
    Q[l + 1, l] <- -(1 / h[l] + 1 / h[l + 1])
    Q[l + 2, l] <- 1 / h[l + 1]
    R[l, l] <- (h[l] + h[l + 1]) / 3
    if (l < d - 2) {
      R[l, l + 1] <- h[l + 1] / 6
      R[l + 1, l] <- h[l + 1] / 6
    }
  }
  Q %*% solve(R, t(Q))
}

# The same spline through its second derivatives, so that g'K g = s's (accurate for large lambda)
spline_basis <- function(v) {
  d <- length(v)
  h <- diff(v)
  E <- rbind(0, diag(d - 2), 0)
  M <- matrix(0, d, d - 2)
  f1 <- numeric(d - 2)
  for (l in 1:(d - 1)) {
    M[l + 1, ] <- M[l, ] + h[l] * f1 + h[l]^2 * (2 * E[l, ] + E[l + 1, ]) / 6
    f1 <- f1 + h[l] * (E[l, ] + E[l + 1, ]) / 2
  }
  R <- diag((h[-(d - 1)] + h[-1]) / 3, d - 2)
  if (d > 3) {
    l <- 1:(d - 3)
    R[cbind(l, l + 1)] <- R[cbind(l + 1, l)] <- h[2:(d - 2)] / 6
  }
  t(backsolve(chol(R), t(M), transpose = TRUE))
}

incidence <- function(tk) {
  v <- sort(unique(tk))
  N <- outer(tk, v, "==") * 1
  list(v = v, N = N)
}

# Weighted smoother of one function, eq. (8): S = N (N'WN + lambda K)^{-1} N'W
smoother_one <- function(tk, w, lambda_k) {
  inc <- incidence(tk)
  K <- spline_penalty(inc$v)
  NtW <- t(inc$N * w)
  inc$N %*% solve(NtW %*% inc$N + lambda_k * K, NtW)
}

# Basis of the additive part: sum_k N_k g_k = B theta
additive_basis <- function(tmat) {
  tmat <- as.matrix(tmat)
  n <- nrow(tmat); q <- ncol(tmat)
  Zs <- lapply(1:q, function(k) {
    v <- sort(unique(tmat[, k]))
    spline_basis(v)[match(tmat[, k], v), , drop = FALSE]
  })
  mk <- sapply(Zs, ncol)
  B <- cbind(1, tmat, do.call(cbind, Zs))
  dimnames(B) <- NULL
  list(B = B, comp = c(0, 1:q, rep(1:q, mk)), pen = c(rep(0, q + 1), rep(1:q, mk)), q = q)
}

weight_parts <- function(basis, w) {
  u <- which(w > 0)
  Bu <- t(basis$B[u, , drop = FALSE] * sqrt(w[u]))
  list(w = w, u = u, Bu = Bu, BWB = tcrossprod(Bu))
}

# Reference form of the smoother of the sum (used only in the checks)
additive_setup <- function(tmat, lambda) {
  tmat <- as.matrix(tmat)
  q <- ncol(tmat)
  incs <- lapply(1:q, function(k) incidence(tmat[, k]))
  dks <- sapply(incs, function(a) length(a$v))
  start <- cumsum(c(0, dks))
  Klam <- matrix(0, sum(dks), sum(dks))
  U <- if (q >= 2) matrix(0, sum(dks), q - 1) else NULL
  for (k in 1:q) {
    ix <- (start[k] + 1):start[k + 1]
    Klam[ix, ix] <- lambda[k] * spline_penalty(incs[[k]]$v)
    if (k >= 2) { U[1:dks[1], k - 1] <- 1; U[ix, k - 1] <- -1 }
  }
  list(B = do.call(cbind, lapply(incs, function(a) a$N)), Klam = Klam, U = U)
}

# Smoother of the sum S^A_W = B J^{-1} B'W (reference form)
smoother_sum <- function(setup, w) {
  BtW <- t(setup$B * w)
  J <- BtW %*% setup$B + setup$Klam
  if (!is.null(setup$U)) J <- J + setup$U %*% t(setup$U)
  G <- solve(J, BtW)
  list(SA = setup$B %*% G, G = G)
}

# Smoother of the sum through the Cholesky factor of J = B'WB + D_lambda (NULL if (R1) fails)
smoother_chol <- function(basis, w, lambda, wp = NULL) {
  if (is.null(wp)) wp <- weight_parts(basis, w)
  J <- wp$BWB
  diag(J) <- diag(J) + c(0, lambda)[basis$pen + 1]
  R <- tryCatch(chol(J), error = function(e) NULL)
  if (is.null(R)) return(NULL)
  V <- backsolve(R, wp$Bu, transpose = TRUE)
  dS <- numeric(length(w)); dS[wp$u] <- colSums(V^2)
  list(R = R, B = basis$B, w = w, dS = dS, trSA = sum(dS), basis = basis, lambda = lambda)
}

spline_coef <- function(sc, Y) {
  backsolve(sc$R, backsolve(sc$R, crossprod(sc$B, sc$w * as.matrix(Y)), transpose = TRUE))
}
apply_SA <- function(sc, Y) sc$B %*% spline_coef(sc, Y)

# beta_hat = (X'AX)^{-1} X_tilde'W z, eq. (12), and y_hat = H_W z, eq. (13)
plam_core <- function(z, X, sc) {
  w <- sc$w
  p <- ncol(X)
  SzX <- apply_SA(sc, cbind(z, X))
  Xt <- X - SzX[, -1, drop = FALSE]
  if (p > 0) {
    XAX <- crossprod(Xt, w * X)
    beta <- drop(solve(XAX, crossprod(Xt, w * z)))
    trH <- sc$trSA + sum(diag(solve(XAX, crossprod(Xt, w * Xt))))
    lin <- drop(Xt %*% beta)
  } else {
    XAX <- matrix(0, 0, 0); beta <- numeric(0); trH <- sc$trSA; lin <- rep(0, length(z))
  }
  list(beta = beta, yhat = SzX[, 1] + lin, Xt = Xt, XAX = XAX, trH = trH)
}

# FM (or any column set) estimator, eqs. (12) and (13), and leave-one-out residuals, eq. (18)
fit_plam <- function(z, delta, X, tmat, lambda, w = NULL, basis = NULL, full = TRUE) {
  z <- as.numeric(z); delta <- as.numeric(delta)  # Important: vectors, not n x 1 matrices
  n <- length(z)
  if (is.null(w)) w <- km_weights(z, delta)
  if (is.null(basis)) basis <- additive_basis(tmat)
  X <- matrix(X, nrow = n)
  p <- ncol(X)
  sc <- smoother_chol(basis, w, lambda)
  if (is.null(sc)) stop("J is not positive definite: (R1) fails")
  cf <- plam_core(z, X, sc)
  Xt <- cf$Xt; XAX <- cf$XAX; beta <- cf$beta
  lin <- if (p > 0) drop(X %*% beta) else rep(0, n)
  r <- z - lin
  theta <- drop(spline_coef(sc, r))
  fk <- sapply(1:basis$q, function(k) drop(basis$B[, basis$comp == k] %*% theta[basis$comp == k]))
  fk <- matrix(fk, nrow = n)
  beta0 <- theta[1] + sum(colMeans(fk))
  fk_c <- sweep(fk, 2, colMeans(fk))
  yhat <- cf$yhat
  hii <- sc$dS
  if (p > 0) hii <- hii + w * rowSums((Xt %*% solve(XAX)) * Xt)
  eps <- z - yhat
  eps_loo <- eps / (1 - hii)
  eps_loo[delta == 0] <- eps[delta == 0]
  H <- SA <- NULL
  if (full) {
    SA <- apply_SA(sc, diag(n))
    H <- if (p > 0) SA + Xt %*% solve(XAX, t(Xt * w)) else SA
  }
  list(beta = beta, beta0 = beta0, f = fk_c, yhat = yhat, eps = eps, eps_loo = eps_loo, h = hii,
       Xt = Xt, XAX = XAX, H = H, SA = SA, w = w, trH = cf$trH, n1 = sum(delta), lambda = lambda)
}

# Kaplan-Meier weighted backfitting, Algorithm 2 (used to check the closed form)
kmw_backfit <- function(z, delta, X, tmat, lambda, tol = 1e-10, maxit = 500) {
  n <- length(z)
  tmat <- as.matrix(tmat)
  q <- ncol(tmat)
  w <- km_weights(z, delta)
  S <- lapply(1:q, function(k) smoother_one(tmat[, k], w, lambda[k]))
  X0 <- cbind(1, X)
  M0 <- t(X0 * w) %*% X0
  theta <- drop(solve(M0, t(X0 * w) %*% z))
  f <- matrix(0, n, q)
  for (it in 1:maxit) {
    theta_old <- theta; f_old <- f
    r <- z - drop(X0 %*% theta)
    for (k in 1:q) {
      f[, k] <- drop(S[[k]] %*% (r - rowSums(f[, -k, drop = FALSE])))
      f[, k] <- f[, k] - mean(f[, k])
    }
    theta <- drop(solve(M0, t(X0 * w) %*% (z - rowSums(f))))
    if (max(abs(theta - theta_old), abs(f - f_old)) < tol) break
  }
  list(theta = theta, f = f, iterations = it)
}

# GCV, eq. (14): sum_i w_i (z_i - y_hat_i)^2 / {1 - gam tr(H_W)/n1}^2, gam = 1.4 (Kim and Gu 2004)
gcv_value <- function(fit, gam = 1.4) {
  sum(fit$w * fit$eps^2) / (1 - gam * fit$trH / fit$n1)^2
}

# Smoothing parameters by the GCV (14) over a grid
choose_lambda <- function(z, delta, X, tmat, grid, refine = FALSE, basis = NULL, gam = 1.4) {
  z <- as.numeric(z); delta <- as.numeric(delta)
  n <- length(z); n1 <- sum(delta)
  X <- matrix(X, nrow = n)
  w <- km_weights(z, delta)
  u <- which(w > 0)
  if (is.null(basis)) basis <- additive_basis(as.matrix(tmat)[u, , drop = FALSE])
  zu <- z[u]; wu <- w[u]; Xu <- X[u, , drop = FALSE]
  wp <- weight_parts(basis, wu)
  gcv_at <- function(lam) {
    sc <- smoother_chol(basis, wu, lam, wp)
    if (is.null(sc)) return(Inf)
    cf <- tryCatch(plam_core(zu, Xu, sc), error = function(e) NULL)
    if (is.null(cf) || gam * cf$trH >= n1) return(Inf)
    sum(wu * (zu - cf$yhat)^2) / (1 - gam * cf$trH / n1)^2
  }
  grid <- as.matrix(grid)
  vals <- apply(grid, 1, gcv_at)
  best <- grid[which.min(vals), ]
  lg <- log10(grid)
  edge <- any(log10(best) <= apply(lg, 2, min) | log10(best) >= apply(lg, 2, max))
  if (refine) {
    step <- apply(lg, 2, function(a) { v <- sort(unique(a)); if (length(v) > 1) min(diff(v)) else 1 })
    offs <- as.matrix(expand.grid(rep(list(-2:2), length(best))))
    offs <- offs[rowSums(abs(offs)) > 0, , drop = FALSE]
    loc <- matrix(apply(offs, 1, function(o) best * 10^(step / 4 * o)), ncol = length(best), byrow = TRUE)
    grid <- rbind(grid, loc)
    vals <- c(vals, apply(loc, 1, gcv_at))
    best <- grid[which.min(vals), ]
  }
  list(lambda = best, gcv = vals, grid = grid, edge = edge)
}

# BIC, eq. (15)
bic_value <- function(z, delta, X, tmat, lambda, M, sc = NULL) {
  z <- as.numeric(z); n1 <- sum(delta)
  if (is.null(sc)) sc <- smoother_chol(additive_basis(tmat), km_weights(z, delta), lambda)
  cf <- plam_core(z, X[, M, drop = FALSE], sc)
  log(sum(sc$w * (z - cf$yhat)^2)) + log(n1) / n1 * cf$trH
}

# Backward elimination with the BIC (Section 3.4), lambda fixed at lambda^FM
backward_bic <- function(z, delta, X, tmat, lambda_fm, basis = NULL) {
  if (is.null(basis)) basis <- additive_basis(tmat)
  sc <- smoother_chol(basis, km_weights(z, delta), lambda_fm)
  M <- 1:ncol(X)
  cur <- bic_value(z, delta, X, tmat, lambda_fm, M, sc)
  repeat {
    if (length(M) == 0) break
    cand <- sapply(seq_along(M), function(j) bic_value(z, delta, X, tmat, lambda_fm, M[-j], sc))
    if (min(cand) >= cur) break
    cur <- min(cand)
    M <- M[-which.min(cand)]
  }
  list(S1 = M, bic = cur)
}

# Terms psi_i of Stute (1996), eqs. (19) and (20)
psi_hat <- function(z, delta, phi) {
  z <- as.numeric(z); delta <- as.numeric(delta)
  if (any(duplicated(z))) warning("ties among z: the sums of eq. (19) assume no ties")
  n <- length(z)
  phi <- matrix(phi, nrow = n)
  Nz <- sapply(z, function(zj) sum(z > zj))
  less <- outer(z, z, ">")
  a0 <- ifelse(Nz > 0, (1 - delta) / pmax(Nz, 1), 0)
  g0 <- exp(drop(less %*% a0))
  g1 <- t(less) %*% ((delta * g0) * phi)
  g1 <- g1 / pmax(Nz, 1)
  g1[Nz == 0, ] <- 0
  g2 <- less %*% (a0 * g1)
  phi * (g0 * delta) + g1 * (1 - delta) - g2
}

# Plug-in covariance with leave-one-out residuals and T_n = n beta2' Sigma22^{-1} beta2, eq. (21)
sigma_hat <- function(fit, z, delta) {
  psi <- psi_hat(z, delta, fit$Xt * fit$eps_loo)
  Pi <- cov(psi)
  XAXi <- solve(fit$XAX)
  XAXi %*% Pi %*% t(XAXi)
}

test_Tn <- function(fit, z, delta, idx2) {
  n <- length(z)
  Sig <- sigma_hat(fit, z, delta)
  b2 <- fit$beta[idx2]
  drop(n * t(b2) %*% solve(Sig[idx2, idx2, drop = FALSE], b2))
}

# PT, S and PS estimators, eqs. (22) to (24)
# Important: S and PS need p2 >= 3
shrink_lowdim <- function(b1_fm, b1_sm, Tn, p2, alpha = 0.05) {
  if (p2 < 3) stop("p2 < 3: S and PS are not used (Section 4.2); change the design or the data")
  crit <- qchisq(1 - alpha, p2)
  d <- b1_fm - b1_sm
  list(FM = b1_fm, SM = b1_sm,
       PT = b1_fm - d * (Tn <= crit),
       S = b1_fm - (p2 - 2) / Tn * d,
       PS = b1_sm + max(1 - (p2 - 2) / Tn, 0) * d)
}

# Whole p < n procedure (Section 4); idx1 = columns of X1, or NULL for the backward BIC
lowdim_estimators <- function(z, delta, X, tmat, lambda_grid, idx1 = NULL, alpha = 0.05, refine = FALSE, gam = 1.4,
                              lambda_fix = NULL) {
  basis <- additive_basis(tmat)
  basis_u <- additive_basis(as.matrix(tmat)[delta == 1, , drop = FALSE])
  ch_fm <- if (is.null(lambda_fix)) choose_lambda(z, delta, X, tmat, lambda_grid, refine, basis_u, gam) else
    list(lambda = lambda_fix$fm, edge = FALSE)
  lam_fm <- ch_fm$lambda
  if (is.null(idx1)) idx1 <- backward_bic(z, delta, X, tmat, lam_fm, basis)$S1
  idx2 <- setdiff(1:ncol(X), idx1)
  ch_sm <- if (is.null(lambda_fix)) choose_lambda(z, delta, X[, idx1, drop = FALSE], tmat, lambda_grid, refine, basis_u, gam) else
    list(lambda = lambda_fix$sm, edge = FALSE)
  lam_sm <- ch_sm$lambda
  fit_sm <- fit_plam(z, delta, X[, idx1, drop = FALSE], tmat, lam_sm, basis = basis, full = FALSE)
  Xo <- X[, c(idx1, idx2), drop = FALSE]
  fit_o <- fit_plam(z, delta, Xo, tmat, lam_fm, basis = basis, full = FALSE)
  Tn <- test_Tn(fit_o, z, delta, length(idx1) + seq_along(idx2))
  est <- shrink_lowdim(fit_o$beta[seq_along(idx1)], fit_sm$beta, Tn, length(idx2), alpha)
  c(est, list(Tn = Tn, idx1 = idx1, idx2 = idx2, lambda_fm = lam_fm, lambda_sm = lam_sm,
              max_lev = max(fit_o$h[delta == 1]), edge = c(ch_fm$edge, ch_sm$edge), fit_fm = fit_o))
}

# Bootstrap of the whole fit (KM weights recomputed, lambda fixed), a check of (21)
boot_cov <- function(z, delta, X, tmat, lambda, B = 200) {
  n <- length(z)
  X <- matrix(X, nrow = n); tmat <- as.matrix(tmat)
  bb <- matrix(NA, B, ncol(X))
  for (b in 1:B) {
    i <- sample.int(n, n, replace = TRUE)
    wb <- km_weights(z[i], delta[i])
    u <- i[wb > 0]
    bb[b, ] <- tryCatch({
      sc <- smoother_chol(additive_basis(tmat[u, , drop = FALSE]), wb[wb > 0], lambda)
      plam_core(z[u], X[u, , drop = FALSE], sc)$beta
    }, error = function(e) NA)
  }
  ok <- complete.cases(bb)
  list(S = n * cov(bb[ok, , drop = FALSE]), failed = sum(!ok))
}

# Symmetric square root of A = W (I - S^A_W)
A_half <- function(SA, w) {
  A <- w * (diag(length(w)) - SA)
  A <- (A + t(A)) / 2
  e <- eigen(A, symmetric = TRUE)
  e$vectors %*% (pmax(e$values, 0)^0.5 * t(e$vectors))
}

# Lasso path of (25) by coordinate descent (used to check lasso_path_sets)
lasso_path <- function(zs, Xs, nmu = 60, ratio = 1e-3, tol = 1e-7, maxit = 1000, max_size = Inf) {
  p <- ncol(Xs)
  xx <- colSums(Xs^2)
  xr <- drop(crossprod(Xs, zs))
  mu_max <- 2 * max(abs(xr))
  mus <- mu_max * exp(seq(0, log(ratio), length.out = nmu))
  G <- crossprod(Xs)
  beta <- numeric(p)
  path <- matrix(0, p, nmu)
  cols <- which(xx > 0)
  for (m in seq_along(mus)) {
    for (it in 1:maxit) {
      maxch <- 0
      for (j in cols) {
        cj <- xr[j] + xx[j] * beta[j]
        bj <- sign(cj) * max(abs(cj) - mus[m] / 2, 0) / xx[j]
        if (bj != beta[j]) {
          xr <- xr - G[, j] * (bj - beta[j])
          maxch <- max(maxch, abs(bj - beta[j]))
          beta[j] <- bj
        }
      }
      if (maxch < tol) break
      act <- cols[beta[cols] != 0]
      for (it2 in 1:maxit) {
        maxch <- 0
        for (j in act) {
          cj <- xr[j] + xx[j] * beta[j]
          bj <- sign(cj) * max(abs(cj) - mus[m] / 2, 0) / xx[j]
          if (bj != beta[j]) {
            xr <- xr - G[, j] * (bj - beta[j])
            maxch <- max(maxch, abs(bj - beta[j]))
            beta[j] <- bj
          }
        }
        if (maxch < tol) break
      }
    }
    path[, m] <- beta
    if (sum(beta != 0) > max_size) break
  }
  list(mu = mus[1:m], beta = path[, 1:m, drop = FALSE])
}

# All sets of nonzero coefficients on the Lasso path of (25) (Osborne et al. 2000; Efron et al. 2004)
lasso_path_sets <- function(G, cc, max_size = Inf) {
  cc <- unname(cc); dimnames(G) <- NULL
  p <- length(cc)
  E <- which.max(abs(cc))
  s <- sign(cc[E])
  mu <- 2 * abs(cc[E])
  sets <- list(E); mus <- mu; kkt <- 0
  out <- 0
  while (length(E) <= max_size) {
    b0 <- solve(G[E, E, drop = FALSE], cc[E])
    b1 <- solve(G[E, E, drop = FALSE], s) / 2
    N <- setdiff(1:p, c(E, out))
    r0 <- cc[N] - drop(G[N, E, drop = FALSE] %*% b0)
    r1 <- drop(G[N, E, drop = FALSE] %*% b1)
    cand_in <- cbind(r0 / (0.5 - r1), -r0 / (0.5 + r1))
    cand_out <- b0 / b1
    top <- mu * (1 - 1e-10)
    cand_in[!is.finite(cand_in) | cand_in <= 0 | cand_in >= top] <- 0
    cand_out[!is.finite(cand_out) | cand_out <= 0 | cand_out >= top] <- 0
    mu_in <- max(0, cand_in); mu_out <- max(cand_out)
    if (max(mu_in, mu_out) == 0) break
    mu <- max(mu_in, mu_out)
    r <- cc - drop(G[, E, drop = FALSE] %*% (b0 - mu * b1))
    kkt <- max(kkt, abs(r) - mu / 2, abs(r[E] - mu / 2 * s))
    if (mu_out > mu_in) {
      l <- which.max(cand_out)
      out <- E[l]; E <- E[-l]; s <- s[-l]
    } else {
      j <- N[which.max(pmax(cand_in[, 1], cand_in[, 2]))]
      E <- c(E, j); s <- c(s, sign(r[j])); out <- 0
    }
    sets <- c(sets, list(E)); mus <- c(mus, mu)
  }
  list(sets = sets, mu = mus, kkt = kkt)
}

# S1hat by the EBIC (26) over the nonempty sets of the Lasso path with |M| <= floor(n1/log n1)
select_S1 <- function(z, delta, X, tmat, lambda, basis = NULL) {
  z <- as.numeric(z)
  n <- length(z); p <- ncol(X)
  n1 <- sum(delta)
  w <- km_weights(z, delta)
  if (is.null(basis)) basis <- additive_basis(tmat)
  sc <- smoother_chol(basis, w, lambda)
  bound <- floor(n1 / log(n1))
  Xt <- X - apply_SA(sc, X)
  G <- crossprod(Xt, w * X); G <- (G + t(G)) / 2
  path <- lasso_path_sets(G, drop(crossprod(Xt, w * z)), max_size = 2 * bound)
  sets <- unique(lapply(path$sets, sort))
  sets <- sets[lengths(sets) <= bound]
  xi <- 1 - log(n1) / (4 * log(p))
  cf0 <- plam_core(z, matrix(0, n, 0), sc)
  best <- list(ebic = Inf, S1 = integer(0), ebic0 = n1 * log(sum(w * (z - cf0$yhat)^2)) + cf0$trH * log(n1),
               n_sets = length(sets), kkt = path$kkt)
  for (M in sets) {
    D <- cbind(1, X[delta == 1, M, drop = FALSE], as.matrix(tmat)[delta == 1, , drop = FALSE])
    if (qr(D)$rank < ncol(D)) next
    cf <- plam_core(z, X[, M, drop = FALSE], sc)
    e <- n1 * log(sum(w * (z - cf$yhat)^2)) + cf$trH * log(n1) + 2 * xi * lchoose(p, length(M))
    if (e < best$ebic) { best$ebic <- e; best$S1 <- M }
  }
  best
}

# Weighted ridge (28) and threshold (29); a_n = kappa1 n^(-1/8), r_n as in Gao et al. (2017)
weighted_ridge <- function(z, X, SA, w, S1, kappa1, kappa2, nu = 1/8) {
  n <- length(z); p <- ncol(X)
  an <- kappa1 * n^(-nu)
  rn <- kappa2 * an^(-2) * (log(log(n)))^3 * log(max(n, p))
  Xt <- X - SA %*% X
  XAX <- t(Xt) %*% (w * X)
  XAX <- (XAX + t(XAX)) / 2
  b <- rep(1, p); b[S1] <- 0
  bt <- drop(solve(XAX + rn / n * diag(b), t(Xt) %*% (w * z)))
  bh <- bt
  out <- setdiff(1:p, S1)
  bh[out] <- bt[out] * (abs(bt[out]) > an)
  list(beta_tilde = bt, beta = bh, S2 = out[bh[out] != 0], an = an, rn = rn)
}

# Weighted ridge estimates (28) for several ridge values at once
ridge_path <- function(z, X, SA, w, S1, cs) {
  p <- ncol(X)
  Xt <- X - SA %*% X
  M <- crossprod(Xt, w * X); M <- (M + t(M)) / 2
  b <- drop(crossprod(Xt, w * z))
  o <- setdiff(1:p, S1)
  M11i_M12 <- solve(M[S1, S1, drop = FALSE], M[S1, o, drop = FALSE])
  M11i_b1 <- solve(M[S1, S1, drop = FALSE], b[S1])
  M221 <- M[o, o] - M[o, S1, drop = FALSE] %*% M11i_M12
  e <- eigen((M221 + t(M221)) / 2, symmetric = TRUE)
  b2 <- drop(crossprod(e$vectors, b[o] - M[o, S1, drop = FALSE] %*% M11i_b1))
  sapply(cs, function(cc) {
    bt <- numeric(p)
    bt[o] <- drop(e$vectors %*% (b2 / (e$values + cc)))
    bt[S1] <- M11i_b1 - drop(M11i_M12 %*% bt[o])
    bt
  })
}

# kappa1 and kappa2 by 5-fold cross-validation (Section 5.2)
# Important: S1hat is selected on all data before the cross-validation, as in Section 5.2
cv_kappa <- function(z, delta, X, tmat, lambda, S1, kappa1_grid, kappa2_grid, nfold = 5, seed = 1, basis = NULL, nu = 1/8,
                     min_s2 = 3) {
  n <- length(z); n1 <- sum(delta); p <- ncol(X)
  w <- km_weights(z, delta)
  if (is.null(basis)) basis <- additive_basis(tmat)
  set.seed(seed)
  fold <- sample(rep(1:nfold, length.out = n))
  grid <- expand.grid(k1 = kappa1_grid, k2 = kappa2_grid)
  an <- grid$k1 * n^(-nu)
  cs <- grid$k2 * an^(-2) * (log(log(n)))^3 * log(max(n, p)) / n
  out <- setdiff(1:p, S1)
  thr <- function(bt, a) { bh <- bt; bh[out] <- bt[out] * (abs(bt[out]) > a); bh }
  SA_all <- apply_SA(smoother_chol(basis, w, lambda), diag(n))
  BT <- ridge_path(z, X, SA_all, w, S1, cs)
  s2g <- sapply(seq_along(cs), function(g) sum(thr(BT[, g], an[g])[out] != 0))
  size <- length(S1) + s2g
  err <- ifelse(size > floor(n1 / log(n1)), Inf, 0)
  restricted <- any(is.finite(err) & s2g >= min_s2)
  if (restricted) err[s2g < min_s2] <- Inf  # Important: keep only grid values with s2_hat >= min_s2
  for (f in 1:nfold) {
    wf <- w; wf[fold == f] <- 0
    SAf <- apply_SA(smoother_chol(basis, wf, lambda), diag(n))
    BTf <- ridge_path(z, X, SAf, wf, S1, cs)
    i <- fold == f
    for (g in which(is.finite(err))) {
      bh <- thr(BTf[, g], an[g])
      lin <- drop(X %*% bh)
      yhat <- lin + drop(SAf %*% (z - lin))
      err[g] <- err[g] + sum(w[i] * (z[i] - yhat[i])^2)
    }
  }
  list(kappa1 = grid$k1[which.min(err)], kappa2 = grid$k2[which.min(err)], cv = cbind(grid, s2 = s2g, err),
       s2_restricted = restricted)
}

# Whole p > n procedure (Section 5)
highdim_estimators <- function(z, delta, X, tmat, lambda_grid, kappa1_grid, kappa2_grid, seed = 1, refine = FALSE, gam = 1.4,
                               min_s2 = 3) {
  z <- as.numeric(z)
  n <- length(z)
  basis <- additive_basis(tmat)
  basis_u <- additive_basis(as.matrix(tmat)[delta == 1, , drop = FALSE])
  lam0 <- choose_lambda(z, delta, matrix(0, n, 0), tmat, lambda_grid, refine, basis_u, gam)$lambda
  S1 <- select_S1(z, delta, X, tmat, lam0, basis)$S1
  lam_fm <- choose_lambda(z, delta, X[, S1, drop = FALSE], tmat, lambda_grid, refine, basis_u, gam)$lambda
  sel <- select_S1(z, delta, X, tmat, lam_fm, basis)
  S1 <- sel$S1
  w <- km_weights(z, delta)
  SA <- apply_SA(smoother_chol(basis, w, lam_fm), diag(n))
  kap <- cv_kappa(z, delta, X, tmat, lam_fm, S1, kappa1_grid, kappa2_grid, seed = seed, basis = basis, min_s2 = min_s2)
  wr <- weighted_ridge(z, X, SA, w, S1, kap$kappa1, kap$kappa2)
  b1_fm <- wr$beta[S1]
  lam_sm <- choose_lambda(z, delta, X[, S1, drop = FALSE], tmat, lambda_grid, refine, basis_u, gam)$lambda
  b1_sm <- fit_plam(z, delta, X[, S1, drop = FALSE], tmat, lam_sm, basis = basis, full = FALSE)$beta
  s2 <- length(wr$S2)
  out <- list(FM = b1_fm, SM = b1_sm, S1 = S1, S2 = wr$S2, s2 = s2, lambda_fm = lam_fm, lambda_sm = lam_sm,
              kappa = c(kap$kappa1, kap$kappa2), s2_restricted = kap$s2_restricted, S = NULL, PS = NULL, Tn_HD = NA,
              sel = sel[c("ebic", "ebic0", "n_sets", "kkt")])
  if (s2 < 3) {
    message("s2_hat = ", s2, " < 3: S and PS not computed (the design should give s2_hat >= 3, Section 5.3)")
    return(out)
  }
  fit3 <- fit_plam(z, delta, X[, c(S1, wr$S2), drop = FALSE], tmat, lam_fm, basis = basis, full = FALSE)
  Tn <- test_Tn(fit3, z, delta, length(S1) + 1:s2)
  d <- b1_fm - b1_sm
  out$Tn_HD <- Tn
  out$S <- b1_fm - (s2 - 2) / Tn * d
  out$PS <- b1_sm + max(1 - (s2 - 2) / Tn, 0) * d
  out
}
