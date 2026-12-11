# ------------------------------------------------------------------
# Paper Figures 6-8 (fig6/fig7/fig8 .eps files), rebuilt from the data (not the thesis)
#   fig6_miss_count_by_group.eps     - miss count, baseline vs follow-up
#   fig7_rt_during_vcs.eps           - RT during VCS, baseline vs follow-up
#   fig8_miss_count_distribution.eps - baseline miss-count distribution
# Needs `dat` and `num()` from cell 1. Writes .eps (for LaTeX) and .png (preview).
# ------------------------------------------------------------------
col  <- c(Control = "#257de0", Concussed = "#f47230")  # categorical slots 1-2
ink  <- "#191919"; ink2 <- "#666666"; grid <- "#e7e7e7"; axisc <- "#c2c2c2"

fd <- data.frame(ID = num(dat$ID), case = num(dat$case),
                 miss0 = num(dat$tdtmiss0), miss1 = num(dat$tdtmiss1),
                 vcs0  = num(dat$tdtvcs0),  vcs1  = num(dat$tdtvcs1))
fd <- subset(fd, ID != 1004)                     # SDLP-artefact exclusion, as in the paper

# Group means and SEs for participants with data at both visits
paired <- function(y0, y1, g) {
  ok <- !is.na(y0) & !is.na(y1)
  do.call(rbind, lapply(c(0, 1), function(k) {
    a <- y0[ok & g == k]; b <- y1[ok & g == k]
    data.frame(lab = c("Control", "Concussed")[k + 1], n = length(a),
               m0 = mean(a), m1 = mean(b),
               s0 = sd(a) / sqrt(length(a)), s1 = sd(b) / sqrt(length(b)),
               lty = c(1, 2)[k + 1], pch = c(16, 17)[k + 1])
  }))
}

base_par <- function() par(mar = c(4.2, 4.8, 3, 1), las = 1, mgp = c(3.2, 0.7, 0),
                           tcl = 0, col.lab = ink, cex.lab = 1.05)

draw_traj <- function(s, ylab) {
  base_par()
  ylim <- c(0, max(c(s$m0 + s$s0, s$m1 + s$s1)) * 1.08)
  yt <- pretty(ylim)
  plot(NA, xlim = c(0.7, 2.3), ylim = range(yt), xaxt = "n", yaxt = "n",
       xlab = "", ylab = ylab, bty = "n")
  abline(h = yt, col = grid, lwd = 0.8)
  abline(h = 0, col = axisc, lwd = 1)
  axis(2, at = yt, col = NA, col.axis = ink2)
  axis(1, at = 1:2, labels = c("Baseline", "Follow-up"), col = NA, col.axis = ink2)
  for (i in 1:2) {
    r <- s[i, ]; cc <- col[[r$lab]]; x <- 1:2 + c(-0.03, 0.03)[i]   # dodge error bars
    arrows(x, c(r$m0 - r$s0, r$m1 - r$s1), x, c(r$m0 + r$s0, r$m1 + r$s1),
           angle = 90, code = 3, length = 0.04, col = cc, lwd = 1.5)
    lines(x, c(r$m0, r$m1), col = cc, lwd = 2, lty = r$lty)
    points(x, c(r$m0, r$m1), pch = r$pch, col = cc, cex = 1.5)
  }
  legend("top", inset = c(0, -0.14), xpd = TRUE, horiz = TRUE, bty = "n",
         legend = sprintf("%s (n = %d)", s$lab, s$n), col = col[s$lab],
         lty = s$lty, pch = s$pch, lwd = 2, pt.cex = 1.3, text.col = ink2, seg.len = 2.5)
}

draw_dist <- function(x) {
  base_par()
  p  <- table(factor(x, levels = 0:max(x))) / length(x)
  yt <- pretty(c(0, max(p)))
  b  <- barplot(p, space = 0.25, plot = FALSE)
  plot(NA, xlim = range(b) + c(-0.8, 0.8), ylim = range(yt), xaxt = "n", yaxt = "n",
       xlab = "Missed TDRT stimuli per drive", ylab = "Proportion of participants", bty = "n")
  abline(h = yt, col = grid, lwd = 0.8)
  barplot(p, space = 0.25, col = col[["Control"]], border = NA, add = TRUE,
          axes = FALSE, names.arg = rep("", length(p)))
  abline(h = 0, col = axisc, lwd = 1)
  axis(2, at = yt, col = NA, col.axis = ink2)
  lab <- as.integer(names(p)); keep <- lab %% 5 == 0
  axis(1, at = b[keep], labels = lab[keep], col = NA, col.axis = ink2)
  mtext(sprintf("n = %d   mean = %.2f   variance = %.2f", length(x), mean(x), var(x)),
        side = 3, adj = 1, line = 0.8, col = ink2, cex = 0.9)
}

save_fig <- function(stem, draw) {
  setEPS(); postscript(paste0(stem, ".eps"), width = 6, height = 4.5); draw(); dev.off()
  png(paste0(stem, ".png"), width = 6, height = 4.5, units = "in", res = 200); draw(); dev.off()
}

s_miss <- paired(fd$miss0, fd$miss1, fd$case)
s_vcs  <- paired(fd$vcs0,  fd$vcs1,  fd$case)
cat("Paired sample checks (compare with Table 5 and the Results text):\n")
print(cbind(s_miss[, 1:2], round(s_miss[, 3:6], 2)))
print(cbind(s_vcs[, 1:2],  round(s_vcs[, 3:6], 1)))
x48 <- fd$miss0[!is.na(fd$miss0)]
cat("Baseline miss counts: n =", length(x48), " mean =", round(mean(x48), 2),
    " variance =", round(var(x48), 2), "\n")

save_fig("fig6_miss_count_by_group",     function() draw_traj(s_miss, "TDRT miss count (mean ± 1 SE)"))
save_fig("fig7_rt_during_vcs",           function() draw_traj(s_vcs,  "TDRT RT during VCS (ms, mean ± 1 SE)"))
save_fig("fig8_miss_count_distribution", function() draw_dist(x48))
cat("Saved:", list.files(pattern = "^fig[678]_.*\\.(eps|png)$"), sep = "\n  ")
