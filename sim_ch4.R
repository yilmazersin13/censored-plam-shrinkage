# Simulation study of the paper (Section 7): p < n (settings 1 to 60) and p > n (settings 61 to 68).
# Important: keep the computer awake during the full run (about 4 hours on 4 cores).

# Switches
run_part <- "both"  # "lowdim", "highdim" or "both"
quick_test <- FALSE  # TRUE: 5 replications per setting (code check)
n_cores <- 4  # number of cores
run_simulation <- TRUE  # FALSE: only tables and figures from the saved results
make_outputs <- TRUE
overwrite <- FALSE  # TRUE: run finished settings again

if (!file.exists("functions_ch4.R")) {
  stop("functions_ch4.R not found. Set the working directory to the folder code ",
       "(Session > Set Working Directory > To Source File Location) and run again.")
}

# 1. Libraries
library(parallel)

# 2. Functions
source("functions_ch4.R")
if (!exists("lasso_path_sets")) stop("functions_ch4.R of this repository is needed")

# Data, p < n: y = x'beta + f1(t1) + f2(t2) + eps, x ~ N(0, Sx), t uniform (two decimals), normal censoring
f1 <- function(t) sin(2 * pi * t)
f2 <- function(t) 4 * (t - 0.5)^2 - 1 / 3
gen_lowdim <- function(n, beta, rho, mu_c, sd_c, sig = 0.5, Cx = NULL, dig = 2) {
  p <- length(beta)
  if (is.null(Cx)) Cx <- rho^abs(outer(1:p, 1:p, "-"))
  X <- matrix(rnorm(n * p), n, p) %*% chol(Cx)
  tmat <- matrix(round(runif(2 * n), dig), n, 2)
  eps <- rnorm(n, sd = sig)
  y <- drop(X %*% beta) + f1(tmat[, 1]) + f2(tmat[, 2]) + eps
  cc <- rnorm(n, mu_c, sd_c)
  list(z = pmin(y, cc), delta = as.numeric(y <= cc), X = X, tmat = tmat, eps = eps, y = y)
}

# Data, p > n: as above with x ~ N(0, I)
gen_highdim <- function(n, beta, mu_c, sd_c, sig = 0.5) {
  p <- length(beta)
  X <- matrix(rnorm(n * p), n, p)
  tmat <- matrix(round(runif(2 * n), 2), n, 2)
  y <- drop(X %*% beta) + f1(tmat[, 1]) + f2(tmat[, 2]) + rnorm(n, sd = sig)
  cc <- rnorm(n, mu_c, sd_c)
  list(z = pmin(y, cc), delta = as.numeric(y <= cc), X = X, tmat = tmat, y = y)
}

# Censoring: sd_c = 2 sd(y), mu_c such that P(c < y) = CL
calib_censoring <- function(beta, rho, CL, N = 2e5, Cx = NULL) {
  yv <- gen_lowdim(N, beta, rho, Inf, 1, Cx = Cx)$y
  sd_c <- 2 * sd(yv)
  mu_c <- uniroot(function(m) mean(pnorm(yv, m, sd_c)) - CL, c(-100, 100))$root
  c(mu_c = mu_c, sd_c = sd_c)
}

calib_censoring_hd <- function(beta, CL, N = 2e5, sig = 0.5) {
  tmat <- matrix(round(runif(2 * N), 2), N, 2)
  yv <- rnorm(N, sd = sqrt(sum(beta^2))) + f1(tmat[, 1]) + f2(tmat[, 2]) + rnorm(N, sd = sig)
  sd_c <- 2 * sd(yv)
  mu_c <- uniroot(function(m) mean(pnorm(yv, m, sd_c)) - CL, c(-100, 100))$root
  c(mu_c = mu_c, sd_c = sd_c)
}

# Sigma = P^{-1} Pi P^{-1} of Theorem 1, Monte Carlo estimate
pop_sigma <- function(beta, rho, cal, N = 4000, nsam = 6, Cx = NULL) {
  p <- length(beta)
  Sx <- if (is.null(Cx)) rho^abs(outer(1:p, 1:p, "-")) else Cx
  Pi <- Reduce("+", lapply(1:nsam, function(s) {
    d <- gen_lowdim(N, beta, rho, cal["mu_c"], cal["sd_c"], Cx = Sx)
    cov(psi_hat(d$z + rnorm(N, sd = 1e-9), d$delta, d$X * d$eps))
  })) / nsam
  Si <- solve(Sx)
  Si %*% Pi %*% Si
}

# Theorem 4, eqs. (35) and (36), with V = I
e_rm <- function(type, r, m, p2, Delta, alpha = 0.05) {
  df <- p2 + m
  crit <- qchisq(1 - alpha, p2)
  if (type == "FM") return(0)
  if (type == "SM") return(1)
  if (type == "PT") return(pchisq(crit, df, ncp = Delta))
  g <- if (type == "S") function(x) (p2 - 2) / x else function(x) pmin(1, (p2 - 2) / x)
  integrate(function(x) g(x)^r * dchisq(x, df, ncp = Delta), 0, Inf, rel.tol = 1e-8)$value
}
adr <- function(type, Sig, L, p1, p2, Delta, om, alpha = 0.05) {
  i1 <- 1:p1; i2 <- p1 + 1:p2
  S11 <- Sig[i1, i1]; S12 <- Sig[i1, i2]; S22 <- Sig[i2, i2]
  e12 <- e_rm(type, 1, 2, p2, Delta, alpha); e22 <- e_rm(type, 2, 2, p2, Delta, alpha)
  e14 <- e_rm(type, 1, 4, p2, Delta, alpha); e24 <- e_rm(type, 2, 4, p2, Delta, alpha)
  a <- solve(S22, om)
  G <- S11 + (S12 %*% t(L) + L %*% t(S12)) * e12 + L %*% S22 %*% t(L) * e22 + L %*% om %*% t(om) %*% t(L) * e24 +
    (S12 %*% a %*% t(om) %*% t(L) + L %*% om %*% t(a) %*% t(S12)) * (e14 - e12)
  sum(diag(G))
}

# Fitted functions on the grid t = 0, 0.01, ..., 1
fun_on_grid <- function(fit, tmat, tgrid) {
  sapply(1:ncol(tmat), function(k) {
    v <- sort(unique(tmat[, k]))
    splinefun(v, fit$f[match(v, tmat[, k]), k], method = "natural")(tgrid)
  })
}

# MSE of the fitted functions
mse_f <- function(fit, tmat) {
  ft <- cbind(f1(tmat[, 1]), f2(tmat[, 2]))
  ft <- sweep(ft, 2, colMeans(ft))
  sum((ft - fit$f)^2) / nrow(tmat)
}

# One replication, p < n
# Important: seed = 1e5 * setting + replication, so the results do not depend on the number of cores
one_rep_lowdim <- function(r, s) {
  t0 <- proc.time()[3]
  set.seed(1e5 * s$id + r)
  d <- gen_lowdim(s$n, s$beta, s$rho, s$mu_c, s$sd_c)
  p1 <- s$p1; p2 <- s$p2; idx2 <- p1 + 1:p2
  out <- tryCatch({
    o <- lowdim_estimators(d$z, d$delta, d$X, d$tmat, s$grid, idx1 = 1:p1, alpha = s$alpha, refine = TRUE, gam = s$gam)
    fit <- o$fit_fm
    Sig <- sigma_hat(fit, d$z, d$delta)
    b2 <- fit$beta[idx2]
    Tn_chk <- drop(s$n * t(b2) %*% solve(Sig[idx2, idx2], b2))
    fit_sm <- fit_plam(d$z, d$delta, d$X[, 1:p1, drop = FALSE], d$tmat, o$lambda_sm, full = FALSE)
    tb <- proc.time()[3]
    vb <- rep(NA, p2); bfail <- NA
    if (s$Delta == 0 && r <= s$n_boot) {
      bc <- boot_cov(d$z, d$delta, d$X, d$tmat, o$lambda_fm, B = s$B)
      vb <- diag(bc$S)[idx2]; bfail <- bc$failed
    }
    tb <- unname(proc.time()[3] - tb)
    b1 <- rbind(o$FM, o$SM, o$PT, o$S, o$PS)
    v <- c(as.vector(t(b1)), b2, o$Tn, abs(Tn_chk - o$Tn) / o$Tn, max(abs(fit_sm$beta - o$SM)),
           log10(o$lambda_fm), log10(o$lambda_sm), o$edge, o$max_lev, 1 - mean(d$delta), sum(d$delta),
           diag(Sig)[idx2], vb, bfail, mse_f(fit, d$tmat), mse_f(fit_sm, d$tmat), tb)
    names(v) <- c(paste0(rep(c("FM", "SM", "PT", "S", "PS"), each = p1), "_", 1:p1), paste0("b2_", 1:p2), "Tn",
                  "Tn_check", "SM_check", "llam_fm1", "llam_fm2", "llam_sm1", "llam_sm2", "edge_fm", "edge_sm",
                  "max_lev", "cens", "n1", paste0("vp_", 1:p2), paste0("vb_", 1:p2), "boot_failed", "msef_FM",
                  "msef_SM", "time_boot")
    fg <- NULL
    if (s$Delta == 0) {
      fg <- array(c(fun_on_grid(fit, d$tmat, s$tgrid), fun_on_grid(fit_sm, d$tmat, s$tgrid)),
                  c(length(s$tgrid), 2, 2), dimnames = list(NULL, c("f1", "f2"), c("FM", "SM")))
    }
    ok <- isTRUE(all(is.finite(b1)) && is.finite(o$Tn) && o$Tn > 0)
    list(ok = ok, reason = if (ok) "" else "non-finite estimate or T_n <= 0", v = v, fgrid = fg)
  }, error = function(e) list(ok = FALSE, reason = paste("error:", conditionMessage(e)), v = NULL, fgrid = NULL))
  c(list(r = r), out, list(time = unname(proc.time()[3] - t0)))
}

# One replication, p > n; s2_hat < 3 counts as a failed replication
one_rep_highdim <- function(r, s) {
  t0 <- proc.time()[3]
  seed <- 1e5 * s$id + r
  set.seed(seed)
  d <- gen_highdim(s$n, s$beta, s$mu_c, s$sd_c)
  i_str <- 1:s$n_strong; i_weak <- s$n_strong + 1:s$n_weak
  out <- tryCatch({
    o <- suppressMessages(highdim_estimators(d$z, d$delta, d$X, d$tmat, s$grid, s$k1_grid, s$k2_grid, seed = seed,
                                             refine = TRUE, gam = s$gam))
    b <- s$beta[o$S1]
    se <- function(e) if (is.null(e)) NA else sum((e - b)^2)
    v <- c(se_FM = se(o$FM), se_SM = se(o$SM), se_S = se(o$S), se_PS = se(o$PS), size_S1 = length(o$S1),
           strong_in_S1 = sum(i_str %in% o$S1), weak_in_S1 = sum(i_weak %in% o$S1), s2 = o$s2,
           weak_in_S2 = sum(i_weak %in% o$S2), Tn_HD = o$Tn_HD, kappa1 = o$kappa[1], kappa2 = o$kappa[2],
           llam_fm1 = log10(unname(o$lambda_fm[1])), llam_fm2 = log10(unname(o$lambda_fm[2])),
           llam_sm1 = log10(unname(o$lambda_sm[1])), llam_sm2 = log10(unname(o$lambda_sm[2])),
           cens = 1 - mean(d$delta), n1 = sum(d$delta), n_sets = o$sel$n_sets, ebic_gain = o$sel$ebic0 - o$sel$ebic,
           kkt = o$sel$kkt)
    ok <- isTRUE(o$s2 >= 3 && all(is.finite(v[c("se_FM", "se_SM", "se_S", "se_PS", "Tn_HD")])))
    reason <- if (ok) "" else if (o$s2 < 3) "s2_hat < 3" else "non-finite estimate"
    list(ok = ok, reason = reason, v = v)
  }, error = function(e) list(ok = FALSE, reason = paste("error:", conditionMessage(e)), v = NULL))
  c(list(r = r), out, list(time = unname(proc.time()[3] - t0)))
}

# One setting: failed replications are replaced until n_target valid ones (at most 2 n_target attempts)
run_setting <- function(s, cl, fun) {
  t0 <- proc.time()[3]
  res <- list(); nxt <- 1; max_att <- 2 * s$n_target
  repeat {
    nv <- sum(vapply(res, function(a) a$ok, logical(1)))
    if (nv >= s$n_target || nxt > max_att) break
    share <- if (length(res) == 0) 1 else max(nv / length(res), 0.5)
    size <- min(ceiling((s$n_target - nv) / share), max_att - nxt + 1)
    att <- nxt:(nxt + size - 1)
    res <- c(res, if (is.null(cl)) lapply(att, fun, s = s) else parLapplyLB(cl, att, fun, s = s))
    nxt <- nxt + size
  }
  ok <- vapply(res, function(a) a$ok, logical(1))
  if (sum(ok) >= s$n_target) res <- res[1:which(cumsum(ok) == s$n_target)[1]]
  list(setting = s, res = res, wall = unname(proc.time()[3] - t0), date = date(), quick_test = quick_test,
       n_cores = n_cores)
}

get_design <- function(p2, CL) design_low[[which(sapply(design_low, function(a) a$p2 == p2 && a$CL == CL))]]
make_s_low <- function(i) {
  st <- set_low[i, ]
  dz <- get_design(st$p2, st$CL)
  beta <- c(rep(b_strong, p1), rep(sqrt(st$Delta / dz$q1 / st$n), st$p2))
  list(id = st$id, part = "lowdim", n = st$n, CL = st$CL, p2 = st$p2, Delta = st$Delta, p1 = p1, rho = rho, beta = beta,
       mu_c = dz$cal[["mu_c"]], sd_c = dz$cal[["sd_c"]], grid = lambda_grid, alpha = alpha, gam = gam,
       n_target = n_rep_low, n_boot = n_boot, B = B_boot, tgrid = tgrid)
}
make_s_high <- function(i) {
  st <- set_high[i, ]
  dz <- design_high[[i]]
  list(id = st$id, part = "highdim", n = n_hd, p = p_hd, CL = st$CL, weak = st$weak, beta = dz$beta,
       mu_c = dz$cal[["mu_c"]], sd_c = dz$cal[["sd_c"]], n_strong = n_strong, n_weak = n_weak, grid = lambda_grid,
       k1_grid = k1_grid, k2_grid = k2_grid, gam = gam, n_target = n_rep_high)
}

raw_file <- function(id) file.path(out_dir, "raw", sprintf("setting_%03d.rds", id))

# Save through a temporary file, up to 5 tries
save_rds_safe <- function(obj, file) {
  for (k in 1:5) {
    tmp <- paste0(file, ".tmp")
    ok <- tryCatch({ saveRDS(obj, tmp); file.rename(tmp, file) }, error = function(e) FALSE, warning = function(w) FALSE)
    if (isTRUE(ok) && file.exists(file)) return(invisible(TRUE))
    Sys.sleep(10)
  }
  stop("could not save ", file, " after 5 tries. Source the script again: finished settings are kept.")
}
load_raw <- function(ids) lapply(ids, function(id) if (file.exists(raw_file(id))) readRDS(raw_file(id)) else NULL)
valid_V <- function(obj) {
  ok <- vapply(obj$res, function(a) a$ok, logical(1))
  if (!any(ok)) return(NULL)
  do.call(rbind, lapply(obj$res[ok], function(a) a$v))
}
fail_reasons <- function(obj) {
  rs <- vapply(obj$res, function(a) a$reason, character(1))
  rs <- rs[rs != ""]
  if (length(rs) == 0) "none" else paste(names(table(rs)), table(rs), sep = ": ", collapse = "; ")
}

# run_info.txt: R version, times, failed replications by reason
write_run_info <- function() {
  L <- c(paste("Simulation study (sim_ch4.R).", if (quick_test) "QUICK TEST: code check, not results." else "Full design."),
         paste("Written:", date()), paste("R:", R.version.string, "on", R.version$platform), paste("Cores:", n_cores),
         paste0("GCV (14) with gam = ", gam, " (Kim and Gu 2004); grid log10 lambda_k in {", paste(range(log10(lambda_grid)), collapse = ", ... , "),
                "} (", length(unique(lambda_grid[, 1])), " x ", length(unique(lambda_grid[, 2])), " values), local refinement with a quarter step; alpha = ", alpha),
         sprintf("Replications: p < n target %d per setting, bootstrap check (B = %d) in replications 1 to %d of the Delta = 0 settings; p > n target %d valid per setting",
                 n_rep_low, B_boot, n_boot, n_rep_high),
         "Seeds: 1e5 * setting + replication number (replacement attempts use the next replication numbers); failed replications are replaced, at most 2 x target attempts.",
         "Fitted functions: each fitted curve is centered over its n cases (Section 3.2); the true curves f1, f2 have mean zero over the design distribution of t, so they are plotted without centering.",
         "", "Design constants (p < n): censoring location mu_c and scale sd_c (2e5 draws, beta2 = 0), 1'Sigma22^{-1}1, realized censoring of 2e5 draws:")
  for (dz in design_low) L <- c(L, sprintf("  p2 = %2d, CL = %.2f: mu_c = %.3f, sd_c = %.3f, 1'Sigma22^-1 1 = %.1f, realized censoring %.4f",
                                           dz$p2, dz$CL, dz$cal[["mu_c"]], dz$cal[["sd_c"]], dz$q1, dz$cens_check))
  L <- c(L, "Design constants (p > n):")
  for (i in seq_along(design_high)) L <- c(L, sprintf("  CL = %.2f, weak = %.2f: mu_c = %.3f, sd_c = %.3f", set_high$CL[i],
                                                      set_high$weak[i], design_high[[i]]$cal[["mu_c"]], design_high[[i]]$cal[["sd_c"]]))
  L <- c(L, "", "Per setting: id, design, target, attempts (= requested), failed by reason, valid, wall time on the cores (s), mean time per attempt on one core (s)")
  est_low <- est_high <- 0; n_found <- 0
  path_info <- NULL
  edges <- c(fm = 0, sm = 0, up = 0, low = 0, searches = 0)
  for (id in c(set_low$id, set_high$id)) {
    if (!file.exists(raw_file(id))) next
    obj <- readRDS(raw_file(id)); s <- obj$setting; n_found <- n_found + 1
    ok <- vapply(obj$res, function(a) a$ok, logical(1))
    tt <- vapply(obj$res, function(a) a$time, numeric(1))
    lab <- if (s$part == "lowdim") sprintf("p<n: n = %3d, CL = %.2f, p2 = %2d, Delta = %2g", s$n, s$CL, s$p2, s$Delta) else
      sprintf("p>n: n = %d, p = %d, CL = %.2f, weak = %.2f", s$n, s$p, s$CL, s$weak)
    L <- c(L, sprintf("  %3d  %s: target %d, attempts %d, failed %d (%s), valid %d, wall %.0f s, %.2f s per attempt", id, lab,
                      s$n_target, length(ok), sum(!ok), fail_reasons(obj), sum(ok), obj$wall, mean(tt)))
    V <- valid_V(obj)
    if (s$part == "lowdim" && !is.null(V)) {
      up <- function(a, b) sum(V[, a] == 1 & (V[, b[1]] >= lg_up | V[, b[2]] >= lg_up))
      lo <- function(a, b) sum(V[, a] == 1 & (V[, b[1]] <= lg_lo | V[, b[2]] <= lg_lo))
      edges <- edges + c(sum(V[, "edge_fm"]), sum(V[, "edge_sm"]), up("edge_fm", c("llam_fm1", "llam_fm2")) + up("edge_sm", c("llam_sm1", "llam_sm2")),
                         lo("edge_fm", c("llam_fm1", "llam_fm2")) + lo("edge_sm", c("llam_sm1", "llam_sm2")), 2 * nrow(V))
      tb <- V[, "time_boot"]
      est_low <- est_low + n_rep_low_full * length(ok) / sum(ok) * mean(tt[ok] - tb) +
        (s$Delta == 0) * n_boot_full * mean(tb[!is.na(V[, "vb_1"])]) * B_boot_full / s$B
    }
    if (s$part == "highdim" && !is.null(V)) path_info <- rbind(path_info, V[, c("n_sets", "ebic_gain", "kkt"), drop = FALSE])
    if (s$part == "highdim") est_high <- est_high + n_rep_high_full * length(ok) / max(sum(ok), 1) * mean(tt)
  }
  L <- c(L, "", sprintf("Lambda searches (p < n, valid replications): %d; minimizer of the first grid on its edge: FM %d, SM %d; of these at the upper end (final log10 lambda >= %.1f) %d, at the lower end (<= %.1f) %d",
                        edges[["searches"]], edges[["fm"]], edges[["sm"]], lg_up, edges[["up"]], lg_lo, edges[["low"]]))
  if (!is.null(path_info)) {
    L <- c(L, sprintf("Lasso path (p > n, %d valid replications): sets compared by the EBIC %d to %d (median %g); fit without covariates with a smaller EBIC than S1hat in %d; largest error of the optimality conditions %.1e",
                      nrow(path_info), min(path_info[, "n_sets"]), max(path_info[, "n_sets"]), median(path_info[, "n_sets"]),
                      sum(path_info[, "ebic_gain"] < 0), max(path_info[, "kkt"])))
  }
  if (quick_test && n_found > 0) {
    L <- c(L, sprintf("Estimated time of the full study from these times: p < n %.1f h, p > n %.1f h on one core; about %.1f h on %d cores (settings found: %d of %d).",
                      est_low / 3600, est_high / 3600, (est_low + est_high) / 3600 / n_cores, n_cores, n_found, nrow(set_low) + nrow(set_high)))
  }
  writeLines(L, file.path(out_dir, "run_info.txt"))
}

# Monte Carlo standard error of mean(a) / mean(b) (delta method)
ratio_se <- function(a, b) {
  ma <- mean(a); mb <- mean(b)
  sqrt(max(var(a) / mb^2 - 2 * ma * cov(a, b) / mb^3 + ma^2 * var(b) / mb^4, 0) / length(a))
}

se_lowdim <- function(V, beta1) {
  p1 <- length(beta1)
  sapply(est_names, function(e) rowSums((V[, paste0(e, "_", 1:p1), drop = FALSE] - matrix(beta1, nrow(V), p1, byrow = TRUE))^2))
}

# Variance ratios at Delta = 0: plug-in (or bootstrap) variance over the Monte Carlo variance
var_ratios <- function(V, n, p2) {
  mc <- n * apply(V[, paste0("b2_", 1:p2), drop = FALSE], 2, var)
  vb <- V[, paste0("vb_", 1:p2), drop = FALSE]
  list(plugin = rowMeans(sweep(V[, paste0("vp_", 1:p2), drop = FALSE], 2, mc, "/")),
       boot = rowMeans(sweep(vb[complete.cases(vb), , drop = FALSE], 2, mc, "/")))
}

# Metrics of one p < n setting
metrics_lowdim <- function(obj) {
  s <- obj$setting
  V <- valid_V(obj)
  if (is.null(V)) return(NULL)
  ok <- vapply(obj$res, function(a) a$ok, logical(1))
  se <- se_lowdim(V, s$beta[1:s$p1])
  mse <- colMeans(se)
  bias <- sapply(est_names, function(e) sqrt(sum((colMeans(V[, paste0(e, "_", 1:s$p1), drop = FALSE]) - s$beta[1:s$p1])^2)))
  rej <- mean(V[, "Tn"] > qchisq(1 - s$alpha, s$p2))
  dz <- get_design(s$p2, s$CL)
  j <- which(abs(dz$Delta_fine - s$Delta) < 1e-9)
  vr <- var_ratios(V, s$n, s$p2)
  up <- function(a, b) sum(V[, a] == 1 & (V[, b[1]] >= lg_up | V[, b[2]] >= lg_up))
  data.frame(id = s$id, n = s$n, CL = s$CL, p2 = s$p2, Delta = s$Delta, attempts = length(ok), failed = sum(!ok),
             valid = nrow(V), cens = mean(V[, "cens"]), n1 = mean(V[, "n1"]),
             t(setNames(mse, paste0("MSE_", est_names))), t(setNames(mse["FM"] / mse, paste0("ReMSE_", est_names))),
             t(setNames(sapply(est_names, function(e) ratio_se(se[, "FM"], se[, e])), paste0("seReMSE_", est_names))),
             t(setNames(bias, paste0("bias_", est_names))), rej = rej, se_rej = sqrt(rej * (1 - rej) / nrow(V)),
             t(setNames(dz$adr_ratio[, j], paste0("asym_", est_names))), power_asym = dz$power_asym[j],
             vr_plugin = median(vr$plugin), vr_boot = if (length(vr$boot) > 1) median(vr$boot) else NA, n_boot = length(vr$boot),
             vr_plugin_mean = mean(vr$plugin), vr_boot_mean = if (length(vr$boot) > 1) mean(vr$boot) else NA,
             max_lev = mean(V[, "max_lev"]), msef_FM = mean(V[, "msef_FM"]), msef_SM = mean(V[, "msef_SM"]),
             llam_fm1 = median(V[, "llam_fm1"]), llam_fm2 = median(V[, "llam_fm2"]), llam_sm1 = median(V[, "llam_sm1"]),
             llam_sm2 = median(V[, "llam_sm2"]), edge_fm = sum(V[, "edge_fm"]), edge_sm = sum(V[, "edge_sm"]),
             edge_up = up("edge_fm", c("llam_fm1", "llam_fm2")) + up("edge_sm", c("llam_sm1", "llam_sm2")),
             Tn_check = max(V[, "Tn_check"]), SM_check = max(V[, "SM_check"]),
             time_rep = mean(vapply(obj$res, function(a) a$time, numeric(1))), wall = obj$wall)
}

# Metrics of one p > n setting
metrics_highdim <- function(obj) {
  s <- obj$setting
  V <- valid_V(obj)
  if (is.null(V)) return(NULL)
  rs <- vapply(obj$res, function(a) a$reason, character(1))
  se <- V[, paste0("se_", est_names_hd), drop = FALSE]
  mse <- setNames(colMeans(se), est_names_hd)
  ne <- function(a) sum(V[, a] >= lg_up | V[, a] <= lg_lo)
  data.frame(id = s$id, CL = s$CL, weak = s$weak, attempts = length(rs), failed_s2 = sum(rs == "s2_hat < 3"),
             failed_other = sum(rs != "" & rs != "s2_hat < 3"), valid = nrow(V), cens = mean(V[, "cens"]),
             t(setNames(mse, paste0("MSE_", est_names_hd))), t(setNames(mse["FM"] / mse, paste0("ReMSE_", est_names_hd))),
             t(setNames(sapply(est_names_hd, function(e) ratio_se(se[, "se_FM"], se[, paste0("se_", e)])), paste0("seReMSE_", est_names_hd))),
             t(setNames(mse["SM"] / mse, paste0("ReSM_", est_names_hd))),
             t(setNames(sapply(est_names_hd, function(e) ratio_se(se[, "se_SM"], se[, paste0("se_", e)])), paste0("seReSM_", est_names_hd))),
             size_S1 = mean(V[, "size_S1"]), S1_in = mean(V[, "strong_in_S1"] == s$n_strong),
             weak_in_S1 = if (s$weak == 0) NA else mean(V[, "weak_in_S1"]),
             s2 = mean(V[, "s2"]), weak_in_S2 = if (s$weak == 0) NA else mean(V[, "weak_in_S2"]), Tn_HD = mean(V[, "Tn_HD"]),
             k1_low = sum(V[, "kappa1"] == min(k1_grid)), k1_up = sum(V[, "kappa1"] == max(k1_grid)),
             k2_low = sum(V[, "kappa2"] == min(k2_grid)), k2_up = sum(V[, "kappa2"] == max(k2_grid)),
             llam_fm1 = median(V[, "llam_fm1"]), llam_fm2 = median(V[, "llam_fm2"]), llam_sm1 = median(V[, "llam_sm1"]),
             llam_sm2 = median(V[, "llam_sm2"]), near_edge = ne("llam_fm1") + ne("llam_fm2") + ne("llam_sm1") + ne("llam_sm2"),
             time_rep = mean(vapply(obj$res, function(a) a$time, numeric(1))), wall = obj$wall)
}

# Table and figure helpers
fmt <- function(x, d) ifelse(is.na(x), "--", formatC(as.numeric(x), format = "f", digits = d))
tex_row <- function(cells) paste0(paste(cells, collapse = " & "), " \\\\")
tex_table <- function(file, caption, label, align, head, body, size = "\\small") {
  if (quick_test) caption <- paste("Quick test (code check with", n_rep_low, "and", n_rep_high, "replications per setting; not results).", caption)
  writeLines(c("\\begin{table}[htbp]", "\\centering", size, paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
               paste0("\\begin{tabular}{", align, "}"), "\\toprule", head, "\\midrule", body, "\\bottomrule", "\\end{tabular}",
               "\\end{table}"), file.path(tab_dir, file))
  tab_files <<- c(tab_files, file)
}
cl_lab <- function(CL) sprintf("%d\\%%", round(100 * CL))

legend_below <- function(...) {
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  legend("bottom", horiz = TRUE, bty = "n", xpd = TRUE, ...)
}
row_low <- function(p2, CL, n, D) sum_low[sum_low$p2 == p2 & sum_low$CL == CL & sum_low$n == n & sum_low$Delta == D, ]
id_low <- function(p2, CL, n, D) set_low$id[set_low$p2 == p2 & set_low$CL == CL & set_low$n == n & set_low$Delta == D]

fig_remse <- function(p2v, file) {
  sl <- sum_low[sum_low$p2 == p2v, ]
  dzs <- design_low[sapply(design_low, function(a) a$p2 == p2v)]
  yl <- range(1, unlist(sl[paste0("ReMSE_", est_names[-1])]), unlist(lapply(dzs, function(a) a$adr_ratio[-1, ])), na.rm = TRUE)
  cairo_pdf(file, width = 7, height = 8.5)
  par(mfrow = c(3, 2), mar = c(4, 4.2, 2.2, 0.8), oma = c(2.5, 0, 1.5, 0))
  for (n in n_set) for (CL in CL_set) {
    dz <- get_design(p2v, CL)
    plot(NA, xlim = range(Delta_set), ylim = yl, xlab = expression(Delta), ylab = "ReMSE",
         main = sprintf("n = %d, CL = %d%%", n, round(100 * CL)))
    abline(h = 1, col = "gray60", lty = 3)
    m <- sl[sl$n == n & sl$CL == CL, ]
    m <- m[order(m$Delta), ]
    for (e in est_names[-1]) {
      lines(dz$Delta_fine, dz$adr_ratio[e, ], col = est_col[e], lty = 2)
      if (nrow(m) > 0) lines(m$Delta, m[[paste0("ReMSE_", e)]], col = est_col[e], type = "o", pch = est_pch[e])
    }
  }
  mtext(bquote("ReMSE = MSE(FM)/MSE(*) of " * hat(beta)[1] * ", " * p[2] == .(p2v)), outer = TRUE, line = 0.2)
  legend_below(legend = c(est_names[-1], "simulation", "Theorem 4"), col = c(est_col[-1], "gray30", "gray30"),
               lty = c(1, 1, 1, 1, 1, 2), pch = c(est_pch[-1], NA, NA), cex = 0.9)
  dev.off()
}

fig_box_se <- function(p2v, D, file) {
  cairo_pdf(file, width = 7, height = 6.5)
  par(mfrow = c(2, 2), mar = c(3, 4.5, 2.2, 0.8), oma = c(0, 0, 1.5, 0))
  for (n in c(min(n_set), max(n_set))) for (CL in CL_set) {
    V <- rep_low[[id_low(p2v, CL, n, D)]]$V
    if (is.null(V)) { plot.new(); next }
    se <- se_lowdim(V, rep(b_strong, p1))
    boxplot(as.data.frame(se), col = adjustcolor(est_col, 0.35), border = est_col, pch = 20, cex = 0.4, las = 1,
            ylab = expression("||" * hat(beta)[1] - beta[1] * "||"^2), main = sprintf("n = %d, CL = %d%%", n, round(100 * CL)))
  }
  mtext(bquote(list("Squared error of " * hat(beta)[1], p[2] == .(p2v), Delta == .(D))), outer = TRUE, line = 0.2)
  dev.off()
}

plot_f_panel <- function(Fk, k, est, main, m = 200) {
  true <- if (k == 1) f1(tgrid) else f2(tgrid)
  yl <- range(apply(Fk, 2, quantile, c(0.01, 0.99)), true)
  yl <- yl + c(-0.08, 0.08) * diff(yl)
  plot(NA, xlim = c(0, 1), ylim = yl, xlab = "t", ylab = bquote(hat(f)[.(k)](t)), main = main, las = 1)
  matlines(tgrid, t(Fk[1:min(m, nrow(Fk)), , drop = FALSE]), col = adjustcolor("gray40", 0.15), lty = 1)
  lines(tgrid, colMeans(Fk), col = est_col[est], lwd = 2)
  lines(tgrid, true, col = ref_col, lwd = 2, lty = 2)
}
legend_f <- function(est, m = 200) legend_below(legend = c(sprintf("replications (first %d)", m), "average over replications", "true function"),
                                                col = c("gray60", est_col[est], ref_col), lty = c(1, 1, 2), lwd = c(1, 2, 2), cex = 0.9)
get_F <- function(id) rep_low[[id]]$F

# 3. Parameters
# Important: design of the paper (Section 7.1)
p1 <- 5; b_strong <- 1.5; rho <- 0.8
p2_set <- c(5, 15)
CL_set <- c(0.05, 0.30)
n_set <- c(75, 150, 300)
Delta_set <- c(0, 2, 5, 10, 20)  # beta2 = omega / sqrt(n), omega'Sigma22^{-1}omega = Delta
alpha <- 0.05
lambda_grid <- as.matrix(expand.grid(10^(-8:0), 10^(-8:0)))  # GCV grid, then local refinement
lg_up <- max(log10(lambda_grid)) - 0.5; lg_lo <- min(log10(lambda_grid)) + 0.5
gam <- 1.4  # GCV factor (Kim and Gu 2004)
n_rep_low_full <- 1000
n_boot_full <- 200; B_boot_full <- 200  # bootstrap check: first 200 replications at Delta = 0, B = 200
n_hd <- 300; p_hd <- 600; n_strong <- 5; n_weak <- 40  # p > n: 5 strong and 40 weak signals
weak_set <- c(0.10, 0.15)
weak_set_add <- c(0, 0.05)
weak_all <- sort(c(weak_set, weak_set_add))
k1_grid <- c(0.0125, 0.025, 0.05, 0.1, 0.2, 0.4); k2_grid <- c(1e-4, 0.001, 0.01, 0.1)
n_rep_high_full <- 500
seed_design <- 20261130; seed_design_hd <- 20261202
tgrid <- seq(0, 1, by = 0.01)

# Quick test sizes
n_rep_low <- if (quick_test) 5 else n_rep_low_full
n_rep_high <- if (quick_test) 5 else n_rep_high_full
n_boot <- if (quick_test) 5 else n_boot_full
B_boot <- if (quick_test) 20 else B_boot_full

# Settings (the setting number enters the seed)
set_low <- expand.grid(Delta = Delta_set, n = n_set, CL = CL_set, p2 = p2_set)
set_low$id <- 1:nrow(set_low)
set_high <- rbind(expand.grid(CL = CL_set, weak = weak_set), expand.grid(CL = CL_set, weak = weak_set_add))  # Important: keep this order
n_high_first <- length(CL_set) * length(weak_set)
set_high$id <- nrow(set_low) + 1:nrow(set_high)

est_names <- c("FM", "SM", "PT", "S", "PS"); est_names_hd <- c("FM", "SM", "S", "PS")
est_col <- c(FM = "black", SM = "#0072B2", PT = "#E69F00", S = "#009E73", PS = "#CC79A7")
est_pch <- c(FM = 15, SM = 16, PT = 17, S = 18, PS = 4)
ref_col <- "#D55E00"

out_dir <- file.path("results", if (quick_test) "simulation_quick" else "simulation")
raw_dir <- file.path(out_dir, "raw"); tab_dir <- file.path(out_dir, "tables"); fig_dir <- file.path(out_dir, "figures")
for (dd in c(raw_dir, tab_dir, fig_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)

# 4. Design constants (computed once and saved)
design_file <- file.path(out_dir, "design_lowdim.rds")
if (file.exists(design_file)) design_low <- readRDS(design_file) else {
  cat("Design constants (p < n): censoring, population Sigma (about 1 minute) ...\n")
  set.seed(seed_design)
  design_low <- list()
  Delta_fine <- seq(0, max(Delta_set), by = 0.25)
  for (p2 in p2_set) for (CL in CL_set) {
    beta0 <- c(rep(b_strong, p1), rep(0, p2)); p <- p1 + p2
    cal <- calib_censoring(beta0, rho, CL)
    chk <- gen_lowdim(2e5, beta0, rho, cal["mu_c"], cal["sd_c"])
    Sig <- pop_sigma(beta0, rho, cal)
    Sx <- rho^abs(outer(1:p, 1:p, "-"))
    L <- solve(Sx[1:p1, 1:p1], Sx[1:p1, p1 + 1:p2])
    q1 <- sum(solve(Sig[p1 + 1:p2, p1 + 1:p2], rep(1, p2)))
    rel <- sapply(Delta_fine, function(D) {
      om <- sqrt(D / q1) * rep(1, p2)
      a <- sapply(est_names, function(ty) adr(ty, Sig, L, p1, p2, D, om, alpha))
      a["FM"] / a
    })
    design_low[[length(design_low) + 1]] <- list(p2 = p2, CL = CL, cal = cal, cens_check = 1 - mean(chk$delta), Sig = Sig,
                                                 L = L, q1 = q1, Delta_fine = Delta_fine, adr_ratio = rel,
                                                 power_asym = 1 - pchisq(qchisq(1 - alpha, p2), p2, ncp = Delta_fine))
  }
  saveRDS(design_low, design_file)
}
design_file_hd <- file.path(out_dir, "design_highdim.rds")
design_hd_one <- function(i) {
  beta <- c(rep(b_strong, n_strong), set_high$weak[i] * rep(c(1, -1), length.out = n_weak), rep(0, p_hd - n_strong - n_weak))
  list(beta = beta, cal = calib_censoring_hd(beta, set_high$CL[i]))
}
design_high <- if (file.exists(design_file_hd)) readRDS(design_file_hd) else list()
n_design_old <- length(design_high)
if (n_design_old == 0) {
  set.seed(seed_design_hd)
  design_high <- lapply(1:n_high_first, design_hd_one)
}
for (i in seq_len(nrow(set_high))) if (i > length(design_high)) {
  set.seed(seed_design_hd + i)
  design_high[[i]] <- design_hd_one(i)
}
if (length(design_high) != n_design_old) saveRDS(design_high, design_file_hd)
for (dz in design_low) cat(sprintf("p2 = %2d, CL = %.2f: mu_c = %.2f, sd_c = %.2f, realized censoring %.4f, 1'Sigma22^-1 1 = %.1f\n",
                                   dz$p2, dz$CL, dz$cal[["mu_c"]], dz$cal[["sd_c"]], dz$cens_check, dz$q1))

# 5. Simulation (parallel over replications)
if (run_simulation) {
  todo <- list()
  if (run_part %in% c("lowdim", "both")) todo <- c(todo, lapply(1:nrow(set_low), make_s_low))
  if (run_part %in% c("highdim", "both")) todo <- c(todo, lapply(1:nrow(set_high), make_s_high))
  if (!overwrite) todo <- todo[!sapply(todo, function(s) file.exists(raw_file(s$id)))]
  cat(length(todo), "settings to run; results in", raw_dir, "\n")
  if (length(todo) > 0) {
    cl <- NULL
    if (n_cores > 1) {
      cl <- makeCluster(n_cores)
      wd <- getwd()
      clusterExport(cl, "wd")
      clusterEvalQ(cl, { setwd(wd); source("functions_ch4.R"); NULL })
      clusterExport(cl, c("f1", "f2", "gen_lowdim", "gen_highdim", "fun_on_grid", "mse_f", "one_rep_lowdim", "one_rep_highdim"))
    }
    t_all <- proc.time()[3]
    tryCatch({
      for (s in todo) {
        fun <- if (s$part == "lowdim") one_rep_lowdim else one_rep_highdim
        obj <- run_setting(s, cl, fun)
        save_rds_safe(obj, raw_file(s$id))
        ok <- vapply(obj$res, function(a) a$ok, logical(1))
        cat(sprintf("setting %3d (%s) done: %d valid of %d attempts, %.0f s (total %.1f min)\n", s$id, s$part, sum(ok),
                    length(ok), obj$wall, (proc.time()[3] - t_all) / 60))
      }
    }, error = function(e) {
      stop("the run stopped at setting ", if (exists("s")) s$id else NA, ": ", conditionMessage(e),
           "\nIf this is a connection error, the cluster was broken (often by sleep mode). Finished settings are saved; ",
           "Source the script again to continue.", call. = FALSE)
    }, finally = if (!is.null(cl)) try(stopCluster(cl), silent = TRUE))
  }
  write_run_info()
}

# 6. Metrics
if (make_outputs) {
  objs_low <- load_raw(set_low$id); objs_high <- load_raw(set_high$id)
  sum_low <- do.call(rbind, lapply(objs_low[!sapply(objs_low, is.null)], metrics_lowdim))
  sum_high <- do.call(rbind, lapply(objs_high[!sapply(objs_high, is.null)], metrics_highdim))
  if (is.null(sum_low)) sum_low <- data.frame()
  if (is.null(sum_high)) sum_high <- data.frame()
  rep_low <- vector("list", max(set_high$id))
  for (obj in objs_low[!sapply(objs_low, is.null)]) {
    ok <- vapply(obj$res, function(a) a$ok, logical(1))
    F <- NULL
    if (obj$setting$Delta == 0 && any(ok)) F <- aperm(simplify2array(lapply(obj$res[ok], function(a) a$fgrid)), c(4, 1, 2, 3))
    rep_low[[obj$setting$id]] <- list(V = valid_V(obj), F = F)
  }

  # 7. Summaries
  if (nrow(sum_low) > 0) {
    write.csv(sum_low, file.path(out_dir, "summary_lowdim.csv"), row.names = FALSE)
    cat("\np < n: ReMSE = MSE(FM)/MSE(*) (above 1 favours *), rejection rate of T_n, valid replications\n")
    print(cbind(sum_low[c("n", "CL", "p2", "Delta", "valid")], round(sum_low[c(paste0("ReMSE_", est_names[-1]), "rej")], 3)), row.names = FALSE)
    cat("\np < n, Delta = 0: size, variance ratios, leverage, MSE(f), ReMSE next to ADR(FM)/ADR(*) of Theorem 4\n")
    d0 <- sum_low[sum_low$Delta == 0, ]
    print(cbind(d0[c("n", "CL", "p2")], round(d0[c("rej", "vr_plugin", "vr_boot", "max_lev", "msef_FM", "msef_SM",
                                                  "ReMSE_SM", "asym_SM", "ReMSE_PS", "asym_PS")], 3)), row.names = FALSE)
    cat(sprintf("Checks: max relative difference of T_n recomputed from Sigma_hat %.1e; max |beta_SM refit - beta_SM| %.1e\n",
                max(sum_low$Tn_check), max(sum_low$SM_check)))
  }
  if (nrow(sum_high) > 0) {
    write.csv(sum_high, file.path(out_dir, "summary_highdim.csv"), row.names = FALSE)
    cat("\np > n: ReMSE on beta_S1hat, selection, attempts and failures\n")
    print(cbind(sum_high[c("CL", "weak", "attempts", "failed_s2", "failed_other", "valid")],
                round(sum_high[c("ReMSE_SM", "ReMSE_S", "ReMSE_PS", "ReSM_FM", "ReSM_S", "ReSM_PS", "size_S1", "S1_in", "s2",
                                 "weak_in_S2", "Tn_HD")], 3)), row.names = FALSE)
  }

  # 8. Tables and figures
  tab_files <- character(0)
  nv_txt <- function(x) if (length(unique(x)) == 1) unique(x) else paste(range(x), collapse = " to ")
  if (nrow(sum_low) > 0) {
    for (p2v in p2_set) {
      body <- character(0)
      for (n in n_set) {
        for (D in Delta_set) {
          cells <- c(if (D == Delta_set[1]) n else "", D)
          for (CL in CL_set) {
            m <- row_low(p2v, CL, n, D)
            cells <- c(cells, if (nrow(m) == 1) c(fmt(unlist(m[paste0("ReMSE_", est_names[-1])]), 3), fmt(m$rej, 3)) else rep("--", 5))
            if (CL != tail(CL_set, 1)) cells <- c(cells, "")
          }
          body <- c(body, tex_row(cells))
        }
        if (n != tail(n_set, 1)) body <- c(body, "\\addlinespace")
      }
      head <- c(paste0(" & & \\multicolumn{5}{c}{CL $=", cl_lab(CL_set[1]), "$} & & \\multicolumn{5}{c}{CL $=", cl_lab(CL_set[2]), "$}\\\\"),
                "\\cmidrule{3-7}\\cmidrule{9-13}", "$n$ & $\\Delta$ & SM & PT & S & PS & Rej. & & SM & PT & S & PS & Rej.\\\\")
      tex_table(sprintf("tab_remse_p2_%d.tex", p2v),
                sprintf(paste("Relative MSE of the estimators of $\\boldsymbol\\beta_1$, $\\mathrm{ReMSE}=\\mathrm{MSE}(\\mathrm{FM})/\\mathrm{MSE}(\\ast)$",
                              "(above 1: smaller MSE than FM), and rejection rate of $\\mathcal T_n$ at the 5\\%% level (Rej.; size at $\\Delta=0$, power",
                              "otherwise); $p<n$, $p_1=5$, $p_2=%d$, %s valid replications per setting."), p2v, nv_txt(sum_low$valid[sum_low$p2 == p2v])),
                sprintf("tab:sim-remse-p2-%d", p2v), "@{}rr*{5}{r}c*{5}{r}@{}", head, body)
    }

    body <- character(0)
    for (p2v in p2_set) {
      for (CL in CL_set) for (n in n_set) {
        m <- row_low(p2v, CL, n, 0)
        lead <- c(if (CL == CL_set[1] && n == n_set[1]) p2v else "", if (n == n_set[1]) cl_lab(CL) else "", n)
        if (nrow(m) == 0) { body <- c(body, tex_row(c(lead, rep("--", 10)))); next }
        rem <- paste0(fmt(unlist(m[paste0("ReMSE_", est_names[-1])]), 3), " (", fmt(unlist(m[paste0("asym_", est_names[-1])]), 3), ")")
        body <- c(body, tex_row(c(lead, fmt(m$rej, 3), fmt(m$vr_plugin, 2), fmt(m$vr_boot, 2), fmt(m$max_lev, 2), rem,
                                  fmt(m$msef_FM, 4), fmt(m$msef_SM, 4))))
      }
      if (p2v != tail(p2_set, 1)) body <- c(body, "\\addlinespace")
    }
    head <- c(" & & & & \\multicolumn{2}{c}{Variance ratio} & & \\multicolumn{4}{c}{ReMSE (Theorem 4)} & \\multicolumn{2}{c}{$\\mathrm{MSE}(\\widehat{\\mathbf f})$}\\\\",
              "\\cmidrule{5-6}\\cmidrule{8-11}\\cmidrule{12-13}",
              "$p_2$ & CL & $n$ & Size & Plug-in & Boot. & Lev. & SM & PT & S & PS & FM & SM\\\\")
    tex_table("tab_delta0.tex",
              sprintf(paste("Results at $\\Delta=0$ ($p<n$): size of $\\mathcal T_n$ at the 5\\%% level; median over replications of the plug-in (21) and bootstrap variance of",
                            "$\\sqrt n\\,\\widehat{\\boldsymbol\\beta}_2^{\\mathrm{FM}}$ divided by the Monte Carlo variance (average over the $p_2$ entries;",
                            "bootstrap with $B=%d$ in the first %d replications); mean largest leverage $(\\mathbf H_W)_{ii}$ among the uncensored cases (Lev.);",
                            "ReMSE with the asymptotic ratio $\\mathrm{ADR}(\\mathrm{FM})/\\mathrm{ADR}(\\ast)$ of Theorem~4 in parentheses; mean",
                            "$\\mathrm{MSE}(\\widehat{\\mathbf f})$ of the FM and SM fits. %s valid replications per setting."),
                      B_boot, n_boot, nv_txt(sum_low$valid[sum_low$Delta == 0])),
              "tab:sim-delta0", "@{}lll*{4}{r}*{4}{c}rr@{}", head, body, size = "\\footnotesize\\setlength{\\tabcolsep}{3.5pt}")

    for (p2v in p2_set) {
      body <- character(0)
      for (what in c("MSE", "bias")) {
        body <- c(body, paste0("\\multicolumn{13}{@{}l}{\\textit{", if (what == "MSE") "(a) MSE" else "(b) Norm of the bias", "}}\\\\"))
        for (n in n_set) for (D in Delta_set) {
          cells <- c(if (D == Delta_set[1]) n else "", D)
          for (CL in CL_set) {
            m <- row_low(p2v, CL, n, D)
            cells <- c(cells, if (nrow(m) == 1) fmt(unlist(m[paste0(what, "_", est_names)]), 4) else rep("--", 5))
            if (CL != tail(CL_set, 1)) cells <- c(cells, "")
          }
          body <- c(body, tex_row(cells))
        }
        if (what == "MSE") body <- c(body, "\\midrule")
      }
      head <- c(paste0(" & & \\multicolumn{5}{c}{CL $=", cl_lab(CL_set[1]), "$} & & \\multicolumn{5}{c}{CL $=", cl_lab(CL_set[2]), "$}\\\\"),
                "\\cmidrule{3-7}\\cmidrule{9-13}", "$n$ & $\\Delta$ & FM & SM & PT & S & PS & & FM & SM & PT & S & PS\\\\")
      tex_table(sprintf("tab_mse_bias_p2_%d.tex", p2v),
                sprintf(paste("MSE, the average of $\\|\\widehat{\\boldsymbol\\beta}_1^{\\ast}-\\boldsymbol\\beta_1\\|^2$, and Euclidean norm of the bias",
                              "$\\|\\overline{\\widehat{\\boldsymbol\\beta}_1^{\\ast}}-\\boldsymbol\\beta_1\\|$ over the replications; $p<n$, $p_1=5$, $p_2=%d$,",
                              "%s valid replications per setting."), p2v, nv_txt(sum_low$valid[sum_low$p2 == p2v])),
                sprintf("tab:sim-mse-bias-p2-%d", p2v), "@{}rr*{5}{r}c*{5}{r}@{}", head, body, size = "\\footnotesize")
    }

    body <- character(0)
    for (p2v in p2_set) {
      for (CL in CL_set) for (n in n_set) {
        m <- sum_low[sum_low$p2 == p2v & sum_low$CL == CL & sum_low$n == n, ]
        lead <- c(if (CL == CL_set[1] && n == n_set[1]) p2v else "", if (n == n_set[1]) cl_lab(CL) else "", n)
        if (nrow(m) == 0) { body <- c(body, tex_row(c(lead, rep("--", 7)))); next }
        body <- c(body, tex_row(c(lead, fmt(median(m$llam_fm1), 2), fmt(median(m$llam_fm2), 2), fmt(median(m$llam_sm1), 2),
                                  fmt(median(m$llam_sm2), 2), paste0(sum(m$edge_fm), "/", sum(m$valid)), paste0(sum(m$edge_sm), "/", sum(m$valid)),
                                  sum(m$edge_up))))
      }
      if (p2v != tail(p2_set, 1)) body <- c(body, "\\addlinespace")
    }
    head <- c(" & & & \\multicolumn{4}{c}{Median $\\log_{10}\\lambda_k$} & \\multicolumn{3}{c}{Edge of the first grid}\\\\",
              "\\cmidrule{4-7}\\cmidrule{8-10}",
              "$p_2$ & CL & $n$ & $\\lambda_1^{\\mathrm{FM}}$ & $\\lambda_2^{\\mathrm{FM}}$ & $\\lambda_1^{\\mathrm{SM}}$ & $\\lambda_2^{\\mathrm{SM}}$ & FM & SM & Upper\\\\")
    tex_table("tab_lambda_lowdim.tex",
              paste("Smoothing parameters chosen by the GCV (14) with $\\gamma=1.4$ ($p<n$, all five values of $\\Delta$ together): median of",
                    "$\\log_{10}\\lambda_k$ after the local refinement ($k=1$: $f_1$, $k=2$: $f_2$), and the number of searches whose minimizer",
                    "on the first grid ($\\log_{10}\\lambda_k\\in\\{-8,\\ldots,0\\}$) lies on its edge, for the FM and SM fits (out of the",
                    "valid replications), with the number of these at the upper end $10^{0}$."),
              "tab:sim-lambda-lowdim", "@{}lll*{4}{r}rrr@{}", head, body)
  }

  if (nrow(sum_high) > 0) {
    body <- character(0)
    for (i in order(sum_high$CL, sum_high$weak)) {
      m <- sum_high[i, ]
      body <- c(body, tex_row(c(cl_lab(m$CL), fmt(m$weak, 2), fmt(unlist(m[paste0("ReMSE_", est_names_hd[-1])]), 3),
                                fmt(unlist(m[paste0("ReSM_", c("FM", "S", "PS"))]), 3),
                                fmt(m$size_S1, 1), fmt(m$S1_in, 2), fmt(m$s2, 1), fmt(m$weak_in_S2, 1), fmt(m$Tn_HD, 1))))
    }
    head <- c(" & & \\multicolumn{3}{c}{MSE(FM)/MSE($\\ast$)} & \\multicolumn{3}{c}{MSE(SM)/MSE($\\ast$)} & \\multicolumn{5}{c}{Selection}\\\\",
              "\\cmidrule{3-5}\\cmidrule{6-8}\\cmidrule{9-13}",
              paste("CL & Weak & SM & S & PS & FM & S & PS & $|\\widehat{\\mathcal S}_1|$ & $\\mathcal S_1\\subseteq\\widehat{\\mathcal S}_1$ & $\\widehat s_2$ &",
                    "Weak in $\\widehat{\\mathcal S}_2$ & $\\mathcal T_n^{\\mathrm{HD}}$\\\\"))
    tex_table("tab_highdim.tex",
              sprintf(paste("Results for $p>n$ ($n=%d$, $p=%d$, 5 strong signals of size 1.5 and 40 weak signals of the given size with alternating signs):",
                            "relative MSE on $\\boldsymbol\\beta_{\\widehat{\\mathcal S}_1}$ with respect to FM and to SM (above 1 favours the estimator; weak $=0$: no weak",
                            "signals), and means over the valid replications of $|\\widehat{\\mathcal S}_1|$,",
                            "of the indicator $\\mathcal S_1\\subseteq\\widehat{\\mathcal S}_1$, of $\\widehat s_2$, of the number of true weak signals in",
                            "$\\widehat{\\mathcal S}_2$ and of $\\mathcal T_n^{\\mathrm{HD}}$ (30). %s valid replications per setting (replications with",
                            "$\\widehat s_2<3$ replaced, Table~\\ref{tab:sim-failed})."), n_hd, p_hd, nv_txt(sum_high$valid)),
              "tab:sim-highdim", "@{}ll*{3}{r}*{3}{r}*{5}{r}@{}", head, body)

    body <- sapply(1:nrow(sum_high), function(i) tex_row(c(cl_lab(sum_high$CL[i]), fmt(sum_high$weak[i], 2),
                                                           fmt(unlist(sum_high[i, paste0("MSE_", est_names_hd)]), 4))))
    tex_table("tab_mse_highdim.tex",
              sprintf(paste("MSE on $\\boldsymbol\\beta_{\\widehat{\\mathcal S}_1}$, the average of",
                            "$\\|\\widehat{\\boldsymbol\\beta}_1^{\\ast}-\\boldsymbol\\beta_{\\widehat{\\mathcal S}_1}\\|^2$ ($p>n$, $n=%d$, $p=%d$);",
                            "%s valid replications per setting. The bias is not given because the target changes with $\\widehat{\\mathcal S}_1$."),
                      n_hd, p_hd, nv_txt(sum_high$valid)),
              "tab:sim-mse-highdim", "@{}ll*{4}{r}@{}", "CL & Weak & FM & SM & S & PS\\\\", body)

    body <- sapply(1:nrow(sum_high), function(i) {
      m <- sum_high[i, ]
      tex_row(c(cl_lab(m$CL), fmt(m$weak, 2), fmt(unlist(m[c("llam_fm1", "llam_fm2", "llam_sm1", "llam_sm2")]), 2), m$near_edge,
                m$k1_low, m$k1_up, m$k2_low, m$k2_up))
    })
    head <- c(" & & \\multicolumn{4}{c}{Median $\\log_{10}\\lambda_k$} & & \\multicolumn{2}{c}{$\\kappa_1$ edge} & \\multicolumn{2}{c}{$\\kappa_2$ edge}\\\\",
              "\\cmidrule{3-6}\\cmidrule{8-9}\\cmidrule{10-11}",
              "CL & Weak & $\\lambda_1^{\\mathrm{FM}}$ & $\\lambda_2^{\\mathrm{FM}}$ & $\\lambda_1^{\\mathrm{SM}}$ & $\\lambda_2^{\\mathrm{SM}}$ & Near edge & Low & High & Low & High\\\\")
    tex_table("tab_lambda_highdim.tex",
              sprintf(paste("Tuning parameters for $p>n$: median $\\log_{10}\\lambda_k$ (GCV (14), $\\gamma=1.4$) of the FM and SM fits; number of these",
                            "values within half a decade of the grid ends ($\\log_{10}\\lambda_k$ within 0.5 of the grid ends; Near edge, out of 4 per replication);",
                            "number of replications with $\\kappa_1$ and $\\kappa_2$ on the lower or upper end of their grids",
                            "$\\{%s\\}$ and $\\{%s\\}$; %s valid replications per setting."),
                      paste(k1_grid, collapse = ", "), paste(k2_grid, collapse = ", "), nv_txt(sum_high$valid)),
              "tab:sim-lambda-highdim", "@{}ll*{4}{r}r*{4}{r}@{}", head, body)
  }

  body <- character(0)
  if (nrow(sum_low) > 0) {
    body <- c(body, "\\multicolumn{7}{@{}l}{\\textit{$p<n$ (five values of $\\Delta$ together)}}\\\\")
    for (p2v in p2_set) for (CL in CL_set) for (n in n_set) {
      m <- sum_low[sum_low$p2 == p2v & sum_low$CL == CL & sum_low$n == n, ]
      if (nrow(m) == 0) next
      body <- c(body, tex_row(c(sprintf("$p_2=%d$, CL $=%s$, $n=%d$", p2v, cl_lab(CL), n), nrow(m) * n_rep_low, sum(m$attempts),
                                sum(m$failed), "--", sum(m$valid))))
    }
  }
  if (nrow(sum_high) > 0) {
    body <- c(body, "\\addlinespace", sprintf("\\multicolumn{7}{@{}l}{\\textit{$p>n$ ($n=%d$, $p=%d$)}}\\\\", n_hd, p_hd))
    for (i in 1:nrow(sum_high)) {
      m <- sum_high[i, ]
      body <- c(body, tex_row(c(sprintf("CL $=%s$, weak $=%s$", cl_lab(m$CL), fmt(m$weak, 2)), n_rep_high, m$attempts, m$failed_other,
                                m$failed_s2, m$valid)))
    }
  }
  if (length(body) > 0) {
    tex_table("tab_failed.tex",
              paste("Replications: target number of valid replications, attempts (requested replications), failed replications by reason",
                    "(an error in a fit, for example (R1) or (R2) failing, or a non-finite estimate; for $p>n$ also $\\widehat s_2<3$) and valid",
                    "replications. Failed replications were discarded and replaced by new data sets (next replication numbers) until the target",
                    "was reached, with at most twice the target number of attempts."),
              "tab:sim-failed", "@{}lrrrrr@{}", "Setting & Target & Attempts & Failed: error & Failed: $\\widehat s_2<3$ & Valid\\\\", body)
  }

  writeLines(c("\\documentclass[11pt]{article}", "\\usepackage[margin=2cm]{geometry}", "\\usepackage{amsmath,amssymb,booktabs}",
               "\\begin{document}", paste0("\\input{", tab_files, "}"), "\\end{document}"), file.path(tab_dir, "all_tables.tex"))

  if (nrow(sum_low) > 0) {
    for (p2v in p2_set) {
      fig_remse(p2v, file.path(fig_dir, sprintf("fig_remse_p2_%d.pdf", p2v)))
      for (D in c(0, 5)) fig_box_se(p2v, D, file.path(fig_dir, sprintf("fig_box_se_p2_%d_Delta_%d.pdf", p2v, D)))
    }

    cairo_pdf(file.path(fig_dir, "fig_power.pdf"), width = 7, height = 6.5)
    par(mfrow = c(2, 2), mar = c(4, 4.2, 2.2, 0.8), oma = c(2.5, 0, 0, 0))
    for (p2v in p2_set) for (CL in CL_set) {
      dz <- get_design(p2v, CL)
      plot(dz$Delta_fine, dz$power_asym, type = "l", lty = 2, lwd = 2, col = ref_col, ylim = c(0, 1), las = 1,
           xlab = expression(Delta), ylab = "Rejection rate", main = bquote(p[2] == .(p2v) * ", CL = " * .(round(100 * CL)) * "%"))
      abline(h = alpha, col = "gray60", lty = 3)
      for (k in seq_along(n_set)) {
        m <- sum_low[sum_low$p2 == p2v & sum_low$CL == CL & sum_low$n == n_set[k], ]
        m <- m[order(m$Delta), ]
        if (nrow(m) > 0) lines(m$Delta, m$rej, type = "o", pch = c(1, 2, 0)[k], col = c("black", "gray35", "gray60")[k])
      }
    }
    legend_below(legend = c(paste("n =", n_set), "asymptotic"), col = c("black", "gray35", "gray60", ref_col),
                 pch = c(1, 2, 0, NA), lty = c(1, 1, 1, 2), lwd = c(1, 1, 1, 2), cex = 0.9)
    dev.off()

    for (p2v in p2_set) {
      cairo_pdf(file.path(fig_dir, sprintf("fig_qq_Tn_p2_%d.pdf", p2v)), width = 7, height = 6.5)
      par(mfrow = c(2, 2), mar = c(4, 4.2, 2.2, 0.8), oma = c(0, 0, 1.5, 0))
      for (n in c(min(n_set), max(n_set))) for (CL in CL_set) {
        V <- rep_low[[id_low(p2v, CL, n, 0)]]$V
        if (is.null(V)) { plot.new(); next }
        x <- qchisq(ppoints(nrow(V)), p2v); y <- sort(V[, "Tn"])
        plot(x, y, pch = 20, cex = 0.5, xlim = range(x, y), ylim = range(x, y), las = 1,
             xlab = bquote(chi[.(p2v)]^2 ~ "quantiles"), ylab = expression(T[n] ~ "quantiles"), main = sprintf("n = %d, CL = %d%%", n, round(100 * CL)))
        abline(0, 1, col = ref_col, lty = 2, lwd = 2)
        abline(v = qchisq(1 - alpha, p2v), col = "gray60", lty = 3)
      }
      mtext(bquote(list("QQ plot of " * T[n] * " at " * Delta == 0, p[2] == .(p2v) * " (dotted: 5% critical value)")), outer = TRUE, line = 0.2)
      dev.off()
    }

    cairo_pdf(file.path(fig_dir, "fig_varratio_delta0.pdf"), width = 8, height = 4.6)
    par(mfrow = c(1, 2), mar = c(5, 4.2, 2.2, 0.8), oma = c(1.5, 0, 0, 0))
    for (p2v in p2_set) {
      dat <- list(); at <- c(); k <- 0
      for (CL in CL_set) for (n in n_set) {
        k <- k + 1
        V <- rep_low[[id_low(p2v, CL, n, 0)]]$V
        vr <- if (is.null(V)) list(plugin = NA, boot = NA) else var_ratios(V, n, p2v)
        dat <- c(dat, list(vr$plugin, vr$boot)); at <- c(at, 3 * k - 2, 3 * k - 1)
      }
      boxplot(dat, at = at, col = rep(c("gray75", "white"), 6), xaxt = "n", pch = 20, cex = 0.4, las = 1, xlim = c(0, 18),
              ylab = "Variance ratio", main = bquote(p[2] == .(p2v)))
      abline(h = 1, col = ref_col, lty = 2)
      axis(1, at = 3 * (1:6) - 1.5, labels = rep(n_set, 2))
      mtext(paste("CL =", round(100 * CL_set), "%"), side = 1, line = 2.6, at = c(5, 14), cex = 0.9)
    }
    legend_below(legend = c("plug-in (21) / Monte Carlo", "bootstrap / Monte Carlo"), fill = c("gray75", "white"), cex = 0.9)
    dev.off()

    cairo_pdf(file.path(fig_dir, "fig_leverage.pdf"), width = 8, height = 4.4)
    par(mfrow = c(1, 2), mar = c(5, 4.2, 2.2, 0.8))
    for (p2v in p2_set) {
      dat <- lapply(1:6, function(k) {
        V <- rep_low[[id_low(p2v, rep(CL_set, each = 3)[k], rep(n_set, 2)[k], 0)]]$V
        if (is.null(V)) NA else V[, "max_lev"]
      })
      boxplot(dat, at = c(1:3, 5:7), col = "gray85", xaxt = "n", pch = 20, cex = 0.4, las = 1, ylim = c(0, 1),
              ylab = expression("largest uncensored " * (H[W])[ii]), main = bquote(list(p[2] == .(p2v), Delta == 0)))
      axis(1, at = c(1:3, 5:7), labels = rep(n_set, 2))
      mtext(paste("CL =", round(100 * CL_set), "%"), side = 1, line = 2.6, at = c(2, 6), cex = 0.9)
    }
    dev.off()

    cairo_pdf(file.path(fig_dir, "fig_lambda_fm.pdf"), width = 8, height = 4.4)
    par(mfrow = c(1, 2), mar = c(5, 4.2, 2.2, 0.8))
    for (k in 1:2) {
      dat <- lapply(1:6, function(j) {
        ids <- set_low$id[set_low$CL == rep(CL_set, each = 3)[j] & set_low$n == rep(n_set, 2)[j]]
        unlist(lapply(rep_low[ids], function(a) a$V[, paste0("llam_fm", k)]))
      })
      boxplot(dat, at = c(1:3, 5:7), col = "gray85", xaxt = "n", pch = 20, cex = 0.4, las = 1, ylim = c(-8.5, -1.5),
              ylab = bquote(log[10] ~ lambda[.(k)]^FM), main = bquote("GCV (14), " * gamma == .(gam) * ", " * f[.(k)]))
      abline(h = range(log10(lambda_grid)), col = ref_col, lty = 2)
      axis(1, at = c(1:3, 5:7), labels = rep(n_set, 2))
      mtext(paste("CL =", round(100 * CL_set), "%"), side = 1, line = 2.6, at = c(2, 6), cex = 0.9)
    }
    dev.off()

    p2f <- p2_set[1]
    for (n in n_set) {
      cairo_pdf(file.path(fig_dir, sprintf("fig_f_FM_n%d.pdf", n)), width = 7, height = 6.5)
      par(mfrow = c(2, 2), mar = c(4, 4.2, 2.2, 0.8), oma = c(2.5, 0, 1.5, 0))
      for (k in 1:2) for (CL in CL_set) {
        F <- get_F(id_low(p2f, CL, n, 0))
        if (is.null(F)) { plot.new(); next }
        plot_f_panel(F[, , k, "FM"], k, "FM", sprintf("CL = %d%%", round(100 * CL)))
      }
      mtext(bquote(list("FM fits, n = " * .(n), p[2] == .(p2f), Delta == 0)), outer = TRUE, line = 0.2)
      legend_f("FM")
      dev.off()
    }
    for (CL in CL_set) {
      cairo_pdf(file.path(fig_dir, sprintf("fig_f_FM_n%d_vs_n%d_CL%02d.pdf", min(n_set), max(n_set), round(100 * CL))), width = 7, height = 6.5)
      par(mfrow = c(2, 2), mar = c(4, 4.2, 2.2, 0.8), oma = c(2.5, 0, 1.5, 0))
      for (k in 1:2) for (n in c(min(n_set), max(n_set))) {
        F <- get_F(id_low(p2f, CL, n, 0))
        if (is.null(F)) { plot.new(); next }
        plot_f_panel(F[, , k, "FM"], k, "FM", sprintf("n = %d", n))
      }
      mtext(bquote(list("FM fits, CL = " * .(round(100 * CL)) * "%", p[2] == .(p2f), Delta == 0)), outer = TRUE, line = 0.2)
      legend_f("FM")
      dev.off()
    }
    for (n in c(min(n_set), max(n_set))) {
      cairo_pdf(file.path(fig_dir, sprintf("fig_f_FM_vs_SM_n%d.pdf", n)), width = 7, height = 6.5)
      par(mfrow = c(2, 2), mar = c(4, 4.2, 2.2, 0.8), oma = c(2.5, 0, 1.5, 0))
      for (k in 1:2) for (CL in CL_set) {
        F <- get_F(id_low(p2f, CL, n, 0))
        if (is.null(F)) { plot.new(); next }
        true <- if (k == 1) f1(tgrid) else f2(tgrid)
        qs <- lapply(c("FM", "SM"), function(e) apply(F[, , k, e], 2, quantile, c(0.025, 0.975)))
        yl <- range(unlist(qs), true)
        plot(NA, xlim = c(0, 1), ylim = yl, xlab = "t", ylab = bquote(hat(f)[.(k)](t)), las = 1, main = sprintf("CL = %d%%", round(100 * CL)))
        for (j in 1:2) polygon(c(tgrid, rev(tgrid)), c(qs[[j]][1, ], rev(qs[[j]][2, ])), border = NA,
                               col = adjustcolor(est_col[c("FM", "SM")[j]], 0.15))
        for (e in c("FM", "SM")) lines(tgrid, colMeans(F[, , k, e]), col = est_col[e], lwd = 2)
        lines(tgrid, true, col = ref_col, lwd = 2, lty = 2)
      }
      mtext(bquote(list("FM and SM fits, n = " * .(n), p[2] == .(p2f), Delta == 0 * " (shaded: pointwise 2.5% to 97.5%)")), outer = TRUE, line = 0.2)
      legend_below(legend = c("FM average", "SM average", "true function"), col = c(est_col[c("FM", "SM")], ref_col),
                   lty = c(1, 1, 2), lwd = 2, cex = 0.9)
      dev.off()
    }
    cairo_pdf(file.path(fig_dir, "fig_mse_f.pdf"), width = 8, height = 4.4)
    par(mfrow = c(1, 2), mar = c(4.5, 4.2, 2.2, 0.8), oma = c(1.5, 0, 0, 0))
    for (CL in CL_set) {
      dat <- list(); at <- c()
      for (j in seq_along(n_set)) {
        V <- rep_low[[id_low(p2f, CL, n_set[j], 0)]]$V
        dat <- c(dat, if (is.null(V)) list(NA, NA) else list(V[, "msef_FM"], V[, "msef_SM"])); at <- c(at, 3 * j - 2, 3 * j - 1)
      }
      boxplot(dat, at = at, col = adjustcolor(est_col[c("FM", "SM")], 0.35), border = est_col[c("FM", "SM")], xaxt = "n",
              pch = 20, cex = 0.4, las = 1, ylab = expression(MSE(hat(f))), xlab = "n",
              main = bquote(list("CL = " * .(round(100 * CL)) * "%", p[2] == .(p2f), Delta == 0)))
      axis(1, at = 3 * seq_along(n_set) - 1.5, labels = n_set)
    }
    legend_below(legend = c("FM", "SM"), fill = adjustcolor(est_col[c("FM", "SM")], 0.35), border = est_col[c("FM", "SM")], cex = 0.9)
    dev.off()
  }

  if (nrow(sum_high) > 0) {
    cairo_pdf(file.path(fig_dir, "fig_highdim_box_se.pdf"), width = 3.2 * length(weak_all), height = 6.5)
    par(mfrow = c(2, length(weak_all)), mar = c(3, 4.5, 2.2, 0.8))
    for (CL in CL_set) for (wk in weak_all) {
      i <- which(set_high$CL == CL & set_high$weak == wk)
      if (is.null(objs_high[[i]])) { plot.new(); next }
      V <- valid_V(objs_high[[i]])
      boxplot(as.data.frame(V[, paste0("se_", est_names_hd)]), names = est_names_hd, col = adjustcolor(est_col[est_names_hd], 0.35),
              border = est_col[est_names_hd], pch = 20, cex = 0.4, las = 1,
              ylab = expression("||" * hat(beta)[1] - beta[hat(S)[1]] * "||"^2), main = sprintf("CL = %d%%, weak = %.2f", round(100 * CL), wk))
    }
    dev.off()
    cairo_pdf(file.path(fig_dir, "fig_highdim_s2hat.pdf"), width = 3.2 * length(weak_all), height = 6.5)
    par(mfrow = c(2, length(weak_all)), mar = c(4, 4.2, 2.2, 0.8), oma = c(2.5, 0, 0, 0))
    for (CL in CL_set) for (wk in weak_all) {
      i <- which(set_high$CL == CL & set_high$weak == wk)
      if (is.null(objs_high[[i]])) { plot.new(); next }
      s2 <- unlist(lapply(objs_high[[i]]$res, function(a) if (is.null(a$v)) NULL else a$v[["s2"]]))
      br <- seq(-0.5, max(s2, 3) + 0.5, by = 1)
      hist(s2, breaks = br, col = ifelse(br[-1] < 3, ref_col, "gray80"), border = "gray40", las = 1, xlab = expression(hat(s)[2]),
           main = sprintf("CL = %d%%, weak = %.2f (%d attempts)", round(100 * CL), wk, length(s2)))
    }
    legend_below(legend = c(expression(hat(s)[2] < 3 ~ "(failed, replaced)"), expression(hat(s)[2] >= 3)), fill = c(ref_col, "gray80"), cex = 0.9)
    dev.off()
    cairo_pdf(file.path(fig_dir, "fig_highdim_remse_weak.pdf"), width = 7, height = 6.5)
    par(mfrow = c(2, 2), mar = c(4, 4.5, 2.2, 0.8), oma = c(2.5, 0, 0, 0))
    for (ref in c("FM", "SM")) for (CL in CL_set) {
      m <- sum_high[sum_high$CL == CL, ]; m <- m[order(m$weak), ]
      others <- setdiff(est_names_hd, ref)
      cols <- paste0(if (ref == "FM") "ReMSE_" else "ReSM_", others)
      yl <- range(1, unlist(m[cols]), na.rm = TRUE)
      plot(NA, xlim = range(weak_all), ylim = yl, xlab = "size of the weak signals", ylab = sprintf("MSE(%s)/MSE(*)", ref), las = 1,
           main = sprintf("CL = %d%%, relative to %s", round(100 * CL), ref))
      abline(h = 1, col = "gray60", lty = 3)
      for (e in others) lines(m$weak, m[[paste0(if (ref == "FM") "ReMSE_" else "ReSM_", e)]], type = "o", col = est_col[e], pch = est_pch[e])
    }
    legend_below(legend = est_names_hd, col = est_col[est_names_hd], pch = est_pch[est_names_hd], lty = 1, cex = 0.9)
    dev.off()
  }
  cat("\nTables in", tab_dir, "and figures in", fig_dir, "\n")
}
