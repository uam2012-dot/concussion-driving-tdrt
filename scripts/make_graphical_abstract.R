# ------------------------------------------------------------------
# Graphical abstract, rebuilt from the data (replaces the earlier version
# that said "<= 2 weeks post-injury" and led with the change-score ANOVA).
# Chart: mean TDRT misses (+/- 1 SE) for participants with both visits,
# n = 48 analytic sample (ID 1004 excluded), same as Figure 6.
# Text numbers are the paper's primary estimates (notebook output).
# ------------------------------------------------------------------
library(readstata13)
args <- commandArgs(TRUE)
dat <- read.dta13(args[1], convert.factors = FALSE)
num <- function(x) as.numeric(as.character(x))
fd <- data.frame(ID = num(dat$ID), case = num(dat$case),
                 m0 = num(dat$tdtmiss0), m1 = num(dat$tdtmiss1))
fd <- subset(fd, ID != 1004 & !is.na(m0) & !is.na(m1))
s <- do.call(rbind, lapply(c(0, 1), function(k) {
  a <- fd$m0[fd$case == k]; b <- fd$m1[fd$case == k]
  data.frame(k = k, n = length(a), m0 = mean(a), m1 = mean(b),
             s0 = sd(a) / sqrt(length(a)), s1 = sd(b) / sqrt(length(b)))
}))
print(s)

col  <- c("#257de0", "#f47230")            # control, concussed (as Figures 6-7)
ink  <- "#191919"; ink2 <- "#555555"; grid <- "#e7e7e7"; axisc <- "#c2c2c2"
band <- "#f3f5f8"

draw <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new(); plot.window(xlim = c(0, 100), ylim = c(0, 40), xaxs = "i", yaxs = "i")
  # title
  text(50, 37.2, "Does concussion impair young drivers' attention in the weeks after injury?",
       font = 2, cex = 1.25, col = ink)

  # left panel: design
  rect(1, 7.5, 31, 34, col = band, border = NA)
  text(2.5, 32, "Driving simulator study", adj = c(0, 0.5), font = 2, cex = 0.95, col = ink)
  txt <- c("19 recently concussed drivers",
           "30 non-concussed controls",
           "Ages 16–25",
           "",
           "Rural drive with a voice-control",
           "navigation task plus the Tactile",
           "Detection Response Task (TDRT)",
           "",
           "Visit 1: median 12 days after",
           "injury (range 6–31)",
           "Visit 2: 4–6 weeks after Visit 1")
  text(2.5, 29.3 - 2.0 * (seq_along(txt) - 1), txt, adj = c(0, 0.5), cex = 0.82, col = ink)

  # middle panel: chart (own plotting region)
  op <- par(fig = c(0.33, 0.64, 0.17, 0.86), new = TRUE,
            mar = c(2.2, 3.6, 2.2, 0.5), las = 1, mgp = c(2.4, 0.5, 0), tcl = 0)
  yt <- seq(0, 12, 2)
  plot(NA, xlim = c(0.7, 2.3), ylim = c(0, 12), xaxt = "n", yaxt = "n", bty = "n",
       xlab = "", ylab = "Mean TDRT misses (±1 SE)", col.lab = ink2, cex.lab = 0.85)
  abline(h = yt, col = grid, lwd = 0.8); abline(h = 0, col = axisc)
  axis(2, at = yt, col = NA, col.axis = ink2, cex.axis = 0.8)
  axis(1, at = 1:2, labels = c("Visit 1", "Visit 2"), col = NA, col.axis = ink2, cex.axis = 0.85)
  for (i in 1:2) {
    r <- s[i, ]; cc <- col[i]; x <- 1:2 + c(-0.03, 0.03)[i]
    arrows(x, c(r$m0 - r$s0, r$m1 - r$s1), x, c(r$m0 + r$s0, r$m1 + r$s1),
           angle = 90, code = 3, length = 0.03, col = cc, lwd = 1.4)
    lines(x, c(r$m0, r$m1), col = cc, lwd = 2, lty = c(1, 2)[i])
    points(x, c(r$m0, r$m1), pch = c(16, 17)[i], col = cc, cex = 1.3)
  }
  legend("topright", inset = c(0, 0), bty = "n", cex = 0.8, bg = "white",
         legend = c(sprintf("Controls (n = %d)", s$n[1]), sprintf("Concussed (n = %d)", s$n[2])),
         col = col, lty = c(1, 2), pch = c(16, 17), lwd = 2, text.col = ink2, seg.len = 2)
  mtext("Participants with data at both visits", side = 3, line = 0.8, cex = 0.75, col = ink2)
  par(op)
  par(mar = c(0, 0, 0, 0)); plot.window(xlim = c(0, 100), ylim = c(0, 40), xaxs = "i", yaxs = "i")

  # right panel: results
  rect(66, 7.5, 99, 34, col = band, border = NA)
  text(67.5, 32, "Key estimates (rate ratios, 95% CI)", adj = c(0, 0.5), font = 2, cex = 0.95, col = ink)
  res <- c("Visit 1, concussed vs controls:",
           "  1.81 (1.01–3.25) unadjusted",
           "  1.53 (0.79–2.94) age-adjusted",
           "",
           "Change between visits (mixed model):",
           "  −56% concussed, −29% controls",
           "  ratio 0.62 (0.36–1.07), p = 0.085",
           "",
           "Visit 2, concussed vs controls:",
           "  1.17 (0.52–2.61)")
  text(67.5, 29.3 - 2.0 * (seq_along(res) - 1), res, adj = c(0, 0.5), cex = 0.82, col = ink)

  # conclusion
  text(50, 4.6, "CONCLUSION: Concussed drivers missed more stimuli at Visit 1, but the estimate was imprecise and",
       cex = 0.85, col = ink)
  text(50, 2.2, "could not be separated from their younger age. Estimates are for planning a larger, age-matched study.",
       cex = 0.85, col = ink)
}

stem <- "graphical_abstract"
setEPS(); postscript(paste0(stem, ".eps"), width = 10, height = 4, encoding = "WinAnsi"); draw(); dev.off()
png(paste0(stem, ".png"), width = 10, height = 4, units = "in", res = 200); draw(); dev.off()
