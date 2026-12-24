# The two checks of Section 3.3 for the factor 1.4 in the GCV (14): PBC leverages and MSE(f) in six designs.
# Run after sim_ch4.R (its quick test is enough), about 5 minutes.

library(survival)
library(parallel)
source("functions_ch4.R")

pbc_data <- function() {
  d <- survival::pbc[1:312, ]
  covs <- c("trt", "age", "sex", "ascites", "hepato", "spiders", "edema", "bili", "chol", "albumin", "copper",
            "alk.phos", "ast", "trig", "platelet", "protime", "stage")
  d <- d[complete.cases(d[, covs]), ]
  X <- cbind(trt = as.numeric(d$trt == 2), age = d$age, sex = as.numeric(d$sex == "f"), ascites = d$ascites,
             hepato = d$hepato, spiders = d$spiders, edema = d$edema, bili = log(d$bili), albumin = d$albumin,
             copper = log(d$copper), alk.phos = log(d$alk.phos), ast = log(d$ast), trig = log(d$trig),
             protime = log(d$protime), stage = d$stage)
  tmat <- cbind(log(d$chol), d$platelet)
  tmat <- apply(tmat, 2, function(v) (v - min(v)) / (max(v) - min(v)))
  delta <- as.numeric(d$status == 2)
  z <- log(d$time)
  o <- order(z, 1 - delta)
  z[o] <- z[o] + 1e-8 * (ave(seq_along(o), z[o], FUN = seq_along) - 1)
  list(z = z, delta = delta, X = scale(X), tmat = tmat)
}

f1 <- function(t) sin(2 * pi * t)
f2 <- function(t) 4 * (t - 0.5)^2 - 1 / 3
gen_lowdim <- function(n, beta, rho, mu_c, sd_c, sig = 0.5) {
  p <- length(beta)
  X <- matrix(rnorm(n * p), n, p) %*% chol(rho^abs(outer(1:p, 1:p, "-")))
  tmat <- matrix(round(runif(2 * n), 2), n, 2)
  y <- drop(X %*% beta) + f1(tmat[, 1]) + f2(tmat[, 2]) + rnorm(n, sd = sig)
  cc <- rnorm(n, mu_c, sd_c)
  list(z = pmin(y, cc), delta = as.numeric(y <= cc), X = X, tmat = tmat)
}
mse_f <- function(fit, tmat) {
  ft <- cbind(f1(tmat[, 1]), f2(tmat[, 2]))
  ft <- sweep(ft, 2, colMeans(ft))
  sum((ft - fit$f)^2) / nrow(tmat)
}
one_data_set <- function(r, cell, s) {
  set.seed(700000 + 1000 * cell + r)  # Important: seed per data set, independent of the cores
  d <- gen_lowdim(s$n, s$beta, 0.8, s$mu_c, s$sd_c)
  sapply(c(1, 1.4), function(g) {
    o <- tryCatch(lowdim_estimators(d$z, d$delta, d$X, d$tmat, s$grid, idx1 = 1:5, refine = TRUE, gam = g), error = function(e) NULL)
    if (is.null(o)) NA else mse_f(o$fit_fm, d$tmat)
  })
}

n_cores <- 4
n_rep <- 100
cells <- expand.grid(n = c(75, 150, 300), CL = c(0.05, 0.30))
beta <- c(rep(1.5, 5), rep(0, 5))
grid_pbc <- as.matrix(expand.grid(10^seq(-8, 2, by = 0.5), 10^seq(-8, 2, by = 0.5)))
grid_sim <- as.matrix(expand.grid(10^(-8:0), 10^(-8:0)))
design_file <- c("results/simulation/design_lowdim.rds", "results/simulation_quick/design_lowdim.rds")
design_file <- design_file[file.exists(design_file)][1]
if (is.na(design_file)) stop("run sim_ch4.R first (its quick test is enough)")
design <- readRDS(design_file)

d <- pbc_data()
u <- d$delta == 1
for (g in c(1, 1.4)) {
  fit <- lowdim_estimators(d$z, d$delta, d$X, d$tmat, grid_pbc, alpha = 0.05, refine = TRUE, gam = g)$fit_fm
  cat(sprintf("PBC data, factor %.1f: largest leverage of an uncensored case %.3f (FM fit)\n", g, max(fit$h[u])))
}

cl <- makeCluster(n_cores)
wd <- getwd()
clusterExport(cl, "wd")
invisible(clusterEvalQ(cl, { setwd(wd); source("functions_ch4.R"); NULL }))
clusterExport(cl, c("f1", "f2", "gen_lowdim", "mse_f"))
tab <- NULL
for (cell in 1:nrow(cells)) {
  cal <- design[[which(sapply(design, function(a) a$p2 == 5 && a$CL == cells$CL[cell]))]]$cal
  s <- list(n = cells$n[cell], beta = beta, mu_c = cal[["mu_c"]], sd_c = cal[["sd_c"]], grid = grid_sim)
  m <- t(simplify2array(parLapply(cl, 1:n_rep, one_data_set, cell = cell, s = s)))
  ok <- rowSums(is.na(m)) == 0
  tab <- rbind(tab, data.frame(n = s$n, CL = cells$CL[cell], requested = n_rep, failed = sum(!ok),
                               MSEf_factor_1 = mean(m[ok, 1]), MSEf_factor_1.4 = mean(m[ok, 2])))
}
stopCluster(cl)
cat("\nMean MSE(f) of the FM fit, p2 = 5, Delta = 0 (same data sets for both factors):\n")
print(tab, digits = 4, row.names = FALSE)
cat(sprintf("Larger mean with the factor 1 in %d of %d designs\n", sum(tab$MSEf_factor_1 > tab$MSEf_factor_1.4), nrow(tab)))
