# Figure 1 of the paper: ReMSE against Delta, simulation (solid) and Theorem 4 (dashed).
# Run after sim_ch4.R and theorem4_exact_ratios.R.
lo <- read.csv("results/simulation/summary_lowdim.csv")
des <- readRDS("results/simulation/theorem4_exact_ratios.rds")
est <- c("SM", "PT", "S", "PS")
est_col <- c(SM = "#0072B2", PT = "#E69F00", S = "#009E73", PS = "#CC79A7")
est_pch <- c(SM = 16, PT = 17, S = 18, PS = 4)
get_des <- function(p2, CL) des[[which(sapply(des, function(a) a$p2 == p2 && abs(a$CL - CL) < 1e-9))]]
cols <- list(c(75, 0.05), c(75, 0.30), c(300, 0.05), c(300, 0.30))
dev_fun <- if (capabilities("cairo")) cairo_pdf else pdf
dev_fun("results/simulation/figures/fig_sim_remse.pdf", width = 7.2, height = 5.2)
par(mfrow = c(2, 4), mar = c(2.8, 2.6, 1.7, 0.3), oma = c(2.4, 1.0, 0, 0), mgp = c(1.7, 0.5, 0), tcl = -0.25, cex = 0.8)
for (p2 in c(5, 15)) {
  rows <- lo[lo$p2 == p2, ]
  dzs <- lapply(c(0.05, 0.30), function(cl) get_des(p2, cl))
  yl <- range(1, unlist(rows[paste0("ReMSE_", est)]), unlist(lapply(dzs, function(a) a$adr_ratio[est, ])))
  for (cc in cols) {
    n <- cc[1]; CL <- cc[2]
    dz <- get_des(p2, CL)
    m <- rows[rows$n == n & abs(rows$CL - CL) < 1e-9, ]
    m <- m[order(m$Delta), ]
    plot(NA, xlim = c(0, 20), ylim = yl, xlab = expression(Delta), ylab = if (cc[1] == 75 && CL == 0.05) "ReMSE" else "",
         main = bquote(p[2] * "=" * .(p2) * ", n=" * .(n) * ", CL " * .(paste0(round(100 * CL), "%"))), las = 1,
         font.main = 1, cex.main = 1)
    abline(h = 1, col = "gray55", lty = 3)
    for (e in est) {
      lines(dz$Delta_fine, dz$adr_ratio[e, ], col = est_col[e], lty = 2, lwd = 1)
      lines(m$Delta, m[[paste0("ReMSE_", e)]], col = est_col[e], type = "o", pch = est_pch[e], lwd = 1.2, cex = 0.9)
    }
  }
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
legend("bottom", horiz = TRUE, bty = "n", xpd = TRUE, cex = 1, legend = c(est, "simulation   ", "Theorem 4"),
       col = c(est_col, "gray30", "gray30"), lty = c(1, 1, 1, 1, 1, 2), pch = c(est_pch, NA, NA), lwd = 1.2)
dev.off()
cat("written results/simulation/figures/fig_sim_remse.pdf\n")
print(lo[lo$n %in% c(75, 300), c("p2", "n", "CL", "Delta", paste0("ReMSE_", est))], digits = 3, row.names = FALSE)
