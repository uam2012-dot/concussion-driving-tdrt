# ------------------------------------------------------------------
# Paper Figure 2 (fig2_tdt_response_time_trace.eps): single-participant
# TDRT response-time trace across the baseline rural drive, rebuilt from the
# trial-level file All_TDRT_Measures_061617_BaselineSurvey_2017-05-01_1110_combined.dta
#
# The trial file has no VCS marker, so the shaded VCS blocks follow the
# nominal drive schedule (TDRT only 0-3 min, VCS 3-6 min, TDRT only 6-7 min,
# VCS 7-8 min, TDRT only from 8 min). For the participant shown, these windows
# reproduce the stored VCS / TDRT-only means (tdtvcs0 / tdttime0) closely.
# Misses = stimuli with no button press (pressCount == 0); this reproduces tdtmiss0.
# Responses slower than 2,500 ms are kept as responses, as in the paper.
# ------------------------------------------------------------------
library(readstata13)
f  <- c(list.files("/", pattern = "^All_TDRT_Measures.*\\.dta$", full.names = TRUE),
        list.files("/content", pattern = "^All_TDRT_Measures.*\\.dta$", full.names = TRUE),
        list.files(".", pattern = "^All_TDRT_Measures.*\\.dta$", full.names = TRUE))
tr <- read.dta13(f[1], convert.factors = FALSE)[, c("ID", "ResponseTimeAdj", "pressCount", "PCStartTime", "FollowUp")]
tr <- subset(tr, FollowUp == 0)

PID <- 2027                                   # participant shown (control); change here
x <- subset(tr, ID == PID)
x <- x[order(x$PCStartTime), ]
x$min  <- (as.numeric(x$PCStartTime) - as.numeric(x$PCStartTime[1])) / 60
x$miss <- x$pressCount == 0
vcs <- rbind(c(3, 6), c(7, 8))                # nominal VCS blocks, minutes
in_vcs <- (x$min >= 3 & x$min < 6) | (x$min >= 7 & x$min < 8)
cat("Participant", PID, ": trials", nrow(x), " misses", sum(x$miss),
    " mean RT VCS", round(mean(x$ResponseTimeAdj[!x$miss & in_vcs])),
    " mean RT TDRT-only", round(mean(x$ResponseTimeAdj[!x$miss & !in_vcs])), "\n")

ink <- "#191919"; ink2 <- "#666666"; grid <- "#e7e7e7"; axisc <- "#c2c2c2"
blue <- "#257de0"; shade <- "#eef4fc"
rmax <- max(x$ResponseTimeAdj[!x$miss])
ymiss <- max(3000, ceiling(rmax / 500) * 500 + 250)   # miss row sits above every plotted response
ymax  <- ymiss + 200

draw_trace <- function() {
  par(mar = c(4.2, 4.8, 2.2, 1), las = 1, mgp = c(3.2, 0.7, 0), tcl = 0, col.lab = ink)
  xt <- 0:ceiling(max(x$min)); yt <- seq(0, ymiss - 250, 500)
  plot(NA, xlim = c(0, max(xt)), ylim = c(0, ymax), xaxt = "n", yaxt = "n", bty = "n",
       xlab = "Time into rural drive (min)", ylab = "TDRT response time (ms)")
  for (i in seq_len(nrow(vcs))) rect(vcs[i, 1], 0, vcs[i, 2], ymax, col = shade, border = NA)
  abline(h = yt, col = grid, lwd = 0.8)
  abline(h = 0, col = axisc, lwd = 1)
  axis(2, at = yt, col = NA, col.axis = ink2)
  axis(1, at = xt, col = NA, col.axis = ink2)
  r <- x[!x$miss, ]
  lines(r$min, r$ResponseTimeAdj, col = blue, lwd = 1)
  points(r$min, r$ResponseTimeAdj, pch = 16, col = blue, cex = 0.6)
  points(x$min[x$miss], rep(ymiss, sum(x$miss)), pch = 4, col = ink, cex = 0.9, lwd = 1.5)
  text(0, ymiss, "Miss", pos = 4, col = ink2, cex = 0.8, offset = 0)
  mid <- rowMeans(vcs)
  mtext(c("VCS task", "VCS task"), side = 3, at = mid, line = 0.2, col = ink2, cex = 0.85)
}

save_fig <- function(stem, draw) {
  setEPS(); postscript(paste0(stem, ".eps"), width = 7, height = 3.9); draw(); dev.off()
  png(paste0(stem, ".png"), width = 7, height = 3.9, units = "in", res = 200); draw(); dev.off()
}
save_fig("fig2_tdt_response_time_trace", draw_trace)
