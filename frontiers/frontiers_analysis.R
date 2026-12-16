# ==================================================================
# Frontiers perspective: "Beyond Clinical Clearance"
# Spearman associations of clinical / behavioural measures with
# baseline simulator outcomes, plus the group comparisons in Section 3.
# Data: simulation_Wide_061617_BaselineSurvey_2017-05-01_1110_combined.dta
#
# Definitions follow the companion paper (Accident Analysis & Prevention):
#  - TDRT miss = stimulus with no response (stored tdtmiss0)
#  - Symptom severity recomputed from the 21 items sc1a-sc1u (0-126);
#    the stored total sc1y is wrong for ID 1005
#  - TTC = mean of the two pull-out events (ttc1, ttc2)
#  - Max acceleration = mean over the two four-way stops (accel1, accel2)
#  - SDLP (city): ID 1004 excluded (lane-recording artefact)
#  - CPTM: all 24 items cptm1-cptm24 (0-5 each, 0-120); the previous draft used 18 (cptm1, cptm3-19)
#  - Aggression: bl19a ("never a good reason for hitting anyone") reverse-scored
#  - Missing single items count as 0 (as in the companion notebook)
# 95% CIs for Spearman's rho via Fisher's z.
# ==================================================================
if (!requireNamespace("readstata13", quietly = TRUE)) install.packages("readstata13")
library(readstata13)
options(width = 200)

f <- c(list.files("/content", pattern = "^simulation_Wide.*\\.dta$", full.names = TRUE),
       list.files(".",        pattern = "^simulation_Wide.*\\.dta$", full.names = TRUE),
       list.files("/",        pattern = "^simulation_Wide.*\\.dta$", full.names = TRUE))
if (length(f) == 0) stop("Upload simulation_Wide_...dta to /content (folder icon on the left).")
dat <- read.dta13(f[1], convert.factors = FALSE)
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
rs  <- function(items, offset) rowSums(sapply(dat[, items], num) - offset, na.rm = TRUE)

d <- data.frame(ID = num(dat$ID), case = num(dat$case), age = num(dat$bl1h))
d$symptom <- rs(paste0("sc1", letters[1:21]), 1)           # 0-126
d$memory  <- num(dat$sc2); d$concentration <- num(dat$sc3)
d$balance <- num(dat$sc4); d$recall <- num(dat$sc5)
d$tmta <- num(dat$tmta);   d$tmtb <- num(dat$tmtb)
d$phq9 <- rs(paste0("phq9", letters[1:9]), 1)              # 0-27
d$cptm <- rs(paste0("cptm", 1:24), 1)                      # 24 items, 0-120
d$cptm18 <- rs(paste0("cptm", c(1, 3:19)), 1)              # sensitivity: previous 18-item score
agg <- sapply(dat[, paste0("bl19", letters[1:7])], num)    # 1-3 each
agg_rev <- agg; agg_rev[, "bl19a"] <- 4 - agg_rev[, "bl19a"]
d$aggr        <- rowSums(agg_rev)                          # primary: bl19a reversed
d$aggr_scored <- rowSums(agg)                              # sensitivity: as stored
d$yrbs <- rs(paste0("bl29", letters[1:7]), 1)              # 7 items, 0-42
d$race_ever <- as.integer(num(dat$bl29c) > 1)

d$miss  <- num(dat$tdtmiss0)
d$ttc   <- rowMeans(cbind(num(dat$ttc10),   num(dat$ttc20)),   na.rm = TRUE)
d$accel <- rowMeans(cbind(num(dat$accel10), num(dat$accel20)), na.rm = TRUE)
d$ttc_e1 <- num(dat$ttc10); d$accel_e1 <- num(dat$accel10)  # sensitivity: event 1 only
d$sdlp  <- ifelse(d$ID == 1004, NA, num(dat$SDLPcity0))
d$sdlp_all <- num(dat$SDLPcity0)

conc <- subset(d, case == 1); ctrl <- subset(d, case == 0)
cat("N =", nrow(d), "| concussed =", nrow(conc), "| controls =", nrow(ctrl), "\n")
cat(sprintf("Age: concussed %.1f vs controls %.1f (range %d-%d)\n",
            mean(conc$age), mean(ctrl$age), min(d$age), max(d$age)))

# ---------------- helpers ----------------
sp <- function(x, y) {
  ok <- complete.cases(x, y); n <- sum(ok)
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  r <- unname(ct$estimate); z <- atanh(r); se <- 1 / sqrt(n - 3)
  c(rho = r, lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se), p = ct$p.value, n = n)
}
grp <- function(v) {
  a <- conc[[v]]; b <- ctrl[[v]]
  w <- suppressWarnings(wilcox.test(a, b, exact = FALSE))
  data.frame(measure = v, conc_M = mean(a), conc_SD = sd(a), ctrl_M = mean(b), ctrl_SD = sd(b),
             t_p = t.test(a, b, var.equal = TRUE)$p.value, MW_p = w$p.value,
             r_rb = abs(1 - 2 * unname(w$statistic) / (length(a) * length(b))))
}
show <- function(x, k = 3) { i <- sapply(x, is.numeric); x[i] <- lapply(x[i], round, k); print(x, row.names = FALSE) }

# ---------------- Section 3: group comparisons ----------------
cat("\n===== Group comparisons (t-test p as in companion Table 3; Mann-Whitney p and rank-biserial r) =====\n")
show(do.call(rbind, lapply(c("symptom", "tmta", "tmtb", "memory", "concentration", "balance",
                             "recall", "cptm", "aggr", "aggr_scored", "phq9", "yrbs"), grp)), 3)
tab <- table(d$case, d$race_ever)
cat(sprintf("\nEver raced (bl29c): concussed %.1f%% vs controls %.1f%%, Fisher's exact p = %.3f\n",
            100 * mean(conc$race_ever), 100 * mean(ctrl$race_ever), fisher.test(tab)$p.value))

# ---------------- Sections 3-4 and Table S1: the 15 Spearman tests ----------------
tests <- list(
  list("SCAT-3 immediate memory", "TDRT miss", "memory",  "miss",  "conc"),
  list("SCAT-3 concentration",    "TDRT miss", "concentration", "miss", "conc"),
  list("SCAT-3 balance errors",   "TDRT miss", "balance", "miss",  "conc"),
  list("SCAT-3 delayed recall",   "TDRT miss", "recall",  "miss",  "conc"),
  list("SCAT-3 symptom severity", "TDRT miss", "symptom", "miss",  "conc"),
  list("TMT-A",                   "TDRT miss", "tmta",    "miss",  "conc"),
  list("TMT-B",                   "TDRT miss", "tmtb",    "miss",  "conc"),
  list("TMT-A",                   "TTC",       "tmta",    "ttc",   "conc"),
  list("CPTM",                    "TDRT miss", "cptm",    "miss",  "conc"),
  list("CPTM",                    "TDRT miss", "cptm",    "miss",  "full"),
  list("Aggression/hostility",    "TTC",       "aggr",    "ttc",   "conc"),
  list("YRBS risky driving",      "SDLP city", "yrbs",    "sdlp",  "conc"),
  list("SCAT-3 symptom severity", "Max accel", "symptom", "accel", "conc"),
  list("PHQ-9",                   "TDRT miss", "phq9",    "miss",  "conc"),
  list("PHQ-9",                   "TDRT miss", "phq9",    "miss",  "full"))
S1 <- do.call(rbind, lapply(tests, function(t) {
  dd <- if (t[[5]] == "conc") conc else d
  r <- sp(dd[[t[[3]]]], dd[[t[[4]]]])
  data.frame(predictor = t[[1]], outcome = t[[2]], sample = t[[5]], n = r[["n"]],
             rho = r[["rho"]], lo = r[["lo"]], hi = r[["hi"]], p = r[["p"]])
}))
S1$p_bonf <- p.adjust(S1$p, "bonferroni"); S1$p_holm <- p.adjust(S1$p, "holm")
cat("\n===== Table S1: 15 Spearman correlations (Bonferroni alpha = .05/15 = .0033) =====\n")
show(S1, 3)
surv <- function(k) { i <- k < .05; if (any(i)) paste(S1$predictor[i], "x", S1$outcome[i], collapse = "; ") else "none" }
cat("Survive Bonferroni:", surv(S1$p_bonf), "\n")
cat("Survive Holm:      ", surv(S1$p_holm), "\n")
cat("CI widths: CPTM x miss (conc) =", round(S1$hi[9] - S1$lo[9], 2),
    "| aggression x TTC =", round(S1$hi[11] - S1$lo[11], 2), "\n")

# ---------------- Sensitivity analyses ----------------
sens <- list(
  list("TMT-A x TTC, event 1 only (previous draft)",          conc$tmta,        conc$ttc_e1),
  list("Aggression (as stored) x TTC mean",                   conc$aggr_scored, conc$ttc),
  list("Aggression (bl19a dropped) x TTC mean",               rowSums(agg[d$case == 1, -1]), conc$ttc),
  list("Aggression (as stored) x TTC event 1 (previous draft)", conc$aggr_scored, conc$ttc_e1),
  list("Symptoms x accel stop 1 only (previous draft)",       conc$symptom,     conc$accel_e1),
  list("YRBS x SDLP city incl. ID 1004 (previous draft)",     conc$yrbs,        conc$sdlp_all),
  list("CPTM 18 items x TDRT miss (previous draft)",          conc$cptm18,      conc$miss),
  list("CPTM 18 items x TDRT miss, full sample (prev. draft)", d$cptm18,        d$miss),
  list("CPTM x TDRT miss, controls only",                    ctrl$cptm,        ctrl$miss),
  list("Aggression x symptom severity (concussed)",          conc$aggr,        conc$symptom),
  list("Other TDRT/TTC outcomes: TMT-A x TDRT RT",            conc$tmta,        num(dat$tdtavgtime0)[d$case == 1]),
  list("TMT-B x TDRT RT",                                     conc$tmtb,        num(dat$tdtavgtime0)[d$case == 1]))
cat("\n===== Sensitivity and supporting analyses (concussion group unless labelled) =====\n")
show(do.call(rbind, lapply(sens, function(s) { r <- sp(s[[2]], s[[3]])
  data.frame(analysis = s[[1]], n = r[["n"]], rho = r[["rho"]], lo = r[["lo"]], hi = r[["hi"]], p = r[["p"]]) })), 3)
