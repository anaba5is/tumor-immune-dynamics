# Run from the repository root after simulate.wls has generated the tables.
trajectory <- read.csv(file.path("results", "trajectory.csv"))
endpoints <- read.csv(file.path("results", "endpoint-sweep.csv"))
conditions <- c("full", "cd8_loss_disabled")
colors <- c(full = "#086A67", cd8_loss_disabled = "#A04E24")
line_types <- c(full = 1, cd8_loss_disabled = 2)
ink <- "#25313B"
muted <- "#52616B"
grid <- "#DFE5E8"

png(file.path("results", "tumor-burden-sweep.png"), width = 1320, height = 670,
    res = 135, type = "cairo")
layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE), heights = c(0.25, 0.75))
par(mar = rep(0, 4), family = "sans", fg = ink)
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
text(0.067, 0.74, "Initial burden shapes the simulated CD8 response", adj = 0,
     font = 2, cex = 1.65, col = ink)
text(0.067, 0.48, "Illustrative scenarios with the same starting NK and CD8 activity", adj = 0,
     cex = 1.02, col = muted)
legend(0.063, 0.30, legend = c("Full model", "CD8 loss disabled"), col = colors[conditions],
       lty = line_types[conditions], lwd = 2.8, bty = "n", horiz = TRUE, seg.len = 2.2,
       cex = 0.98, text.col = ink, x.intersp = 0.9)

par(mar = c(4.4, 5.0, 2.6, 1.25), mgp = c(2.7, 0.65, 0), tcl = -0.24,
    las = 1, col.axis = ink, col.lab = ink)
plot(NA_real_, NA_real_, xlim = c(0, 30), ylim = c(0, 0.42), axes = FALSE,
     xlab = "Time (model units)", ylab = "Tumor burden")
abline(h = seq(0, 0.4, by = 0.1), col = grid)
axis(1, at = seq(0, 30, 5))
axis(2, at = seq(0, 0.4, by = 0.1))
box(bty = "l")
title("A   Trajectory from 0.08", adj = 0, line = 0.8, cex.main = 1.08, col.main = ink)
for (condition in conditions) {
  data <- trajectory[trajectory$condition == condition, ]
  lines(data$time, data$tumor, col = colors[[condition]], lty = line_types[[condition]], lwd = 2.8)
}

par(mar = c(4.4, 4.6, 2.6, 1.6))
ratio_ticks <- c(-8, -6, -4, -2, 0, 1)
plot(NA_real_, NA_real_, xlim = c(0, 0.8), ylim = c(2e-9, 21), log = "y", axes = FALSE,
     xlab = "Initial tumor burden", ylab = "Final / initial burden (log scale)")
abline(h = 10^ratio_ticks, col = grid)
abline(h = 1, col = muted, lty = 3)
axis(1, at = seq(0, 0.8, 0.2))
axis(2, at = 10^ratio_ticks, labels = expression(10^-8, 10^-6, 10^-4, 10^-2, 1, 10))
box(bty = "l")
title("B   Sweep at time 30", adj = 0, line = 0.8, cex.main = 1.08, col.main = ink)
for (condition in conditions) {
  data <- endpoints[endpoints$condition == condition, ]
  lines(data$initial_tumor, data$final_to_initial, col = colors[[condition]],
        lty = line_types[[condition]], lwd = 2.5)
  points(data$initial_tumor, data$final_to_initial, col = colors[[condition]], pch = 16, cex = 0.53)
}
invisible(dev.off())
