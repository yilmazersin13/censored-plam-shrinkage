# Theorem 4 ratios ADR(FM)/ADR(*) (V = I) with the exact Sigma of the p < n designs (Appendix E.6 of Online Resource 1):
# values in parentheses in Table 2 and dashed lines of Figure 1. Run after sim_ch4.R (about 5 minutes).
# Sigma = upsilon2 Sx^{-1} + beta beta' (upsilon1 - upsilon3 - upsilon0 upsilon2) / upsilon0^2 (Appendix E.6)
f1 <- function(t) sin(2 * pi * t)
f2 <- function(t) 4 * (t - 0.5)^2 - 1 / 3
# t_k uniform, rounded to two decimals
tv <- (0:100) / 100; pt <- c(0.005, rep(0.01, 99), 0.005)
s_val <- as.vector(outer(f1(tv), f2(tv), "+")); s_pr <- as.vector(outer(pt, pt))

# Exact Sigma of one design (tau2 = upsilon0, E1 = upsilon1, E2 = upsilon2, A1 = upsilon3)
exact_sigma <- function(p1, p2, mu_c, sd_c, rho = 0.8, b1 = 1.5, sig2 = 0.25, nv = 801, na = 2001) {
  p <- p1 + p2
  Sx <- rho^abs(outer(1:p, 1:p, "-")); beta <- c(rep(b1, p1), rep(0, p2))
  tau2 <- drop(beta %*% Sx %*% beta); om2 <- tau2 + sig2; om <- sqrt(om2)
  v <- seq(-9 * om, 9 * om, length.out = nv); dv <- v[2] - v[1]
  ig <- sapply(v, function(a) sum(s_pr / pnorm(a + s_val, mu_c, sd_c, lower.tail = FALSE)))
  vu <- tau2 * sig2 / om2; m <- tau2 * v / om2; k <- sig2 * v / om2
  E2 <- sum(dnorm(v, 0, om) * (k^2 + vu) * ig) * dv
  E1 <- sum(dnorm(v, 0, om) * (m^2 * k^2 + vu * (k - m)^2 + 3 * vu^2 - 2 * m * k * vu) * ig) * dv
  a <- seq(-9 * om, 10 * om, length.out = na); da <- a[2] - a[1]
  h <- tau2 * sig2 / om2 * sapply(a, function(q) { r <- (q - s_val) / om; sum(s_pr * r * dnorm(r)) })
  SF <- sapply(a, function(q) sum(s_pr * pnorm((q - s_val) / om, lower.tail = FALSE)))
  SG <- pnorm(a, mu_c, sd_c, lower.tail = FALSE)
  A1 <- sum(h^2 / (SF * SG^2) * dnorm(a, mu_c, sd_c)) * da
  bb <- beta %*% t(beta)
  Sig <- bb * (E1 - A1) / tau2^2 + E2 * (solve(Sx) - bb / tau2)
  list(Sx = Sx, Sig = Sig)
}

# ADR of Theorem 4 computed from the limit of Theorem 3 (integrals by the midpoint rule on quantiles)
adr_polar <- function(Sig, L, p1, p2, omega, g, nq = 1500) {
  i1 <- 1:p1; i2 <- p1 + 1:p2
  S11 <- Sig[i1, i1]; S12 <- Sig[i1, i2]; S22 <- Sig[i2, i2]
  C <- t(chol(S22)); D <- S12 %*% solve(S22) %*% C; M <- L %*% C
  d <- drop(solve(C, omega)); Del <- sum(d^2)
  e <- if (Del > 0) d / sqrt(Del) else c(1, rep(0, p2 - 1))
  q <- (seq_len(nq) - 0.5) / nq
  y1 <- sqrt(Del) + qnorm(q); r2 <- qchisq(q, p2 - 1)
  G <- outer(y1, r2, function(a, b) g(a^2 + b))
  De <- drop(D %*% e); Me <- drop(M %*% e)
  QD <- sum(D^2) - sum(De^2); QM <- sum(M^2) - sum(Me^2); QDM <- sum(D * M) - sum(De * Me)
  w1 <- y1 - sqrt(Del)
  part1 <- sum(De^2) * w1^2 + 2 * sum(De * Me) * w1 * y1 * G + sum(Me^2) * y1^2 * G^2
  part2 <- sweep(QD + 2 * QDM * G + QM * G^2, 2, r2 / (p2 - 1), "*")
  sum(diag(S11 - S12 %*% solve(S22, t(S12)))) + mean(part1 + part2)
}
# 1 - pi*(T) of the five estimators
g_fun <- function(type, p2, alpha = 0.05) switch(type,
  FM = function(T) 0 * T, SM = function(T) 0 * T + 1, PT = function(T) 1 * (T <= qchisq(1 - alpha, p2)),
  S = function(T) (p2 - 2) / T, PS = function(T) pmin(1, (p2 - 2) / T))
ratios <- function(Sig, L, p1, p2, omega) {
  a <- sapply(c("FM", "SM", "PT", "S", "PS"), function(ty) adr_polar(Sig, L, p1, p2, omega, g_fun(ty, p2)))
  a[["FM"]] / a
}

res_dir <- "results/simulation"
if (!file.exists(file.path(res_dir, "design_lowdim.rds"))) stop("run sim_ch4.R first (results/simulation/design_lowdim.rds not found)")
des <- readRDS(file.path(res_dir, "design_lowdim.rds"))
p1 <- 5
cat("R:", R.version.string, "\n")

out <- list()
for (k in seq_along(des)) {
  dz <- des[[k]]; p2 <- dz$p2; i1 <- 1:p1; i2 <- p1 + 1:p2
  ex <- exact_sigma(p1, p2, dz$cal[["mu_c"]], dz$cal[["sd_c"]])
  L <- solve(ex$Sx[i1, i1], ex$Sx[i1, i2])
  q1x <- sum(solve(ex$Sig[i2, i2], rep(1, p2)))
  rat <- sapply(dz$Delta_fine, function(D) ratios(ex$Sig, L, p1, p2, sqrt(D / dz$q1) * rep(1, p2)))
  out[[k]] <- list(p2 = p2, CL = dz$CL, Delta_fine = dz$Delta_fine, adr_ratio = rat, Sig = ex$Sig, L = L,
                   delta_factor = q1x / dz$q1)
  cat(sprintf("p2 = %2d, CL %2d%%: omega' Sigma22^{-1} omega / Delta = %.4f; largest change of the ratios against sim_ch4.R %.4f\n",
              p2, round(100 * dz$CL), q1x / dz$q1, max(abs(rat - dz$adr_ratio))))
}
saveRDS(out, file.path(res_dir, "theorem4_exact_ratios.rds"))

# Table 2, values in parentheses (Delta = 0)
cat("\nTable 2, Theorem 4 at Delta = 0 (SM, PT, S, PS):\n")
for (o in out) cat(sprintf("  p2 = %2d, CL %2d%%: %s\n", o$p2, round(100 * o$CL),
                           paste(sprintf("%.3f", o$adr_ratio[c("SM", "PT", "S", "PS"), 1]), collapse = " ")))

# Numbers of Section 7.2
sm <- read.csv(file.path(res_dir, "summary_lowdim.csv"))
est <- c("SM", "PT", "S", "PS")
m <- do.call(rbind, lapply(out, function(o) do.call(rbind, lapply(est, function(e) {
  r <- sm[sm$p2 == o$p2 & abs(sm$CL - o$CL) < 1e-9, ]
  j <- match(r$Delta, o$Delta_fine)
  data.frame(p2 = o$p2, CL = o$CL, n = r$n, Delta = r$Delta, est = e, sim = r[[paste0("ReMSE_", e)]], asym = o$adr_ratio[e, j])
}))))
m$d <- m$sim - m$asym
f3 <- function(x) sprintf("%.3f", x)
k <- m$Delta == 20 & m$est == "SM" & m$p2 == 5 & m$n == 300
cat("\nDelta = 20, SM, p2 = 5 (CL 5%, 30%):", f3(m$asym[k]), "\n")
k <- m$Delta >= 10 & m$est %in% c("S", "PS") & m$p2 == 5 & m$n == 300
cat("Delta = 10 and 20, S and PS, p2 = 5:", f3(min(m$asym[k])), "to", f3(max(m$asym[k])), "\n")
k <- m$Delta == 0 & m$est == "SM" & m$p2 == 5 & m$CL == 0.05
cat("Delta = 0, SM, p2 = 5, CL 5%: simulated", paste(f3(m$sim[k][order(m$n[k])]), collapse = ", "), "against", f3(unique(m$asym[k])), "\n")
k <- m$Delta == 0 & m$est != "S"
cat("Delta = 0, SM, PT, PS: simulated above the ratio in", sum(m$d[k] > 0), "of", sum(k), "cells\n")
dd <- with(m[k, ], tapply(d, list(paste(p2, CL, est), n), function(x) x))
cat("Delta = 0, SM, PT, PS: difference at n = 75 >= 150 >= 300 in", sum(dd[, "75"] >= dd[, "150"] & dd[, "150"] >= dd[, "300"]), "of", nrow(dd),
    "; at n = 300 below n = 75 in", sum(dd[, "300"] < dd[, "75"]), "of", nrow(dd), "; increase from 150 to 300 in", sum(dd[, "300"] > dd[, "150"]), "\n")
print(round(dd, 3))
k <- m$Delta == 0 & m$est == "S" & m$p2 == 5
cat("Delta = 0, S, p2 = 5: largest |difference|", f3(max(abs(m$d[k]))), "\n")
k <- m$p2 == 5 & m$n == 300
cat("p2 = 5, n = 300, all Delta: largest |difference|", f3(max(abs(m$d[k]))), "\n")
i <- which.max(abs(m$d))
cat("All settings: largest |difference|", f3(abs(m$d[i])), "at p2 =", m$p2[i], "n =", m$n[i], "CL =", m$CL[i], "Delta =", m$Delta[i], m$est[i], "\n")
