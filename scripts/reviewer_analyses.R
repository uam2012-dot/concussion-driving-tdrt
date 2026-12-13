# ==================================================================
# REVIEWER-REQUESTED ANALYSES (paste as a new cell after cell 1 has run)
# Needs from cell 1: dat, num(), baseline.model
# R4 also needs the trial-level file All_TDRT_Measures_...dta in /content
# ==================================================================
suppressPackageStartupMessages({ library(MASS); library(glmmTMB); library(readstata13) })

# ---- helpers -------------------------------------------------------
irr_row <- function(est, se, label, n = NA) {
  data.frame(term = label, n = n, IRR = exp(est), lo = exp(est - 1.96 * se),
             hi = exp(est + 1.96 * se), p = 2 * pnorm(-abs(est / se)))
}
nb_group <- function(f, d, label) {               # NB model, IRR for Concussion
  m <- glm.nb(f, data = d)
  s <- summary(m)$coefficients["Concussion", ]
  cbind(irr_row(s["Estimate"], s["Std. Error"], label, nrow(d)),
        n_conc = sum(d$Concussion == 1), n_ctrl = sum(d$Concussion == 0))
}
show <- function(x) { x[sapply(x, is.numeric)] <- lapply(x[sapply(x, is.numeric)], round, 3); print(x, row.names = FALSE) }

bm   <- baseline.model
bm$Prior <- num(dat$bl1f)[match(bm$ID, num(dat$ID))]       # prior concussion (0/1)
n48  <- subset(bm, ID != 1004)

# ==================================================================
# R1. Negative binomial mixed model as the primary longitudinal analysis
# ==================================================================
cat("\n######## R1. NB mixed model: group x visit ########\n")
fu <- data.frame(ID = num(dat$ID), Miss1 = num(dat$tdtmiss1), ltime1 = log(num(dat$DriveTime1)))
mk_long <- function(b) {
  w <- merge(b, fu, by = "ID")
  l <- rbind(data.frame(ID = w$ID, Concussion = w$Concussion, Age = w$Age, Prior = w$Prior,
                        Visit = 0, Miss = w$Miss,  ltime = w$ltime),
             data.frame(ID = w$ID, Concussion = w$Concussion, Age = w$Age, Prior = w$Prior,
                        Visit = 1, Miss = w$Miss1, ltime = w$ltime1))
  l[!is.na(l$Miss) & !is.na(l$ltime), ]
}
mm_summary <- function(l, extra = "", label) {
  f <- as.formula(paste("Miss ~ Concussion * Visit", extra, "+ offset(ltime) + (1 | ID)"))
  m <- glmmTMB(f, family = nbinom2, data = l)
  b <- fixef(m)$cond; V <- vcov(m)$cond
  se <- function(v) sqrt(drop(t(v) %*% V %*% v))
  e  <- function(nm) { v <- setNames(rep(0, length(b)), names(b)); v[nm] <- 1; v }
  cat("\n---", label, "| obs", nrow(l), "| participants", length(unique(l$ID)), "\n")
  out <- rbind(
    irr_row(b["Concussion"], se(e("Concussion")), "Group IRR at baseline"),
    irr_row(sum(b[c("Concussion", "Concussion:Visit")]), se(e(c("Concussion", "Concussion:Visit"))), "Group IRR at follow-up"),
    irr_row(b["Visit"], se(e("Visit")), "Change IRR, controls (FU/BL)"),
    irr_row(sum(b[c("Visit", "Concussion:Visit")]), se(e(c("Visit", "Concussion:Visit"))), "Change IRR, concussed (FU/BL)"),
    irr_row(b["Concussion:Visit"], se(e("Concussion:Visit")), "Group x visit (ratio of changes)"))
  show(out); invisible(m)
}
L48 <- mk_long(n48); L49 <- mk_long(bm)
mm_summary(L48, "", "PRIMARY n = 48")
mm_summary(L48, "+ Age", "n = 48, age-adjusted")
mm_summary(L49, "", "Sensitivity n = 49 (ID 1004 retained)")

# ==================================================================
# R2. Age-overlap sensitivity (baseline NB Model A)
# ==================================================================
cat("\n######## R2. Age-restricted samples (baseline NB, unadjusted and age-adjusted) ########\n")
print(table(Group = ifelse(n48$Concussion == 1, "Concussed", "Control"), Age = n48$Age))
show(rbind(
  nb_group(Miss ~ Concussion + offset(ltime),       n48,                    "All ages (n = 48)"),
  nb_group(Miss ~ Concussion + offset(ltime),       subset(n48, Age >= 18), "Age >= 18"),
  nb_group(Miss ~ Concussion + Age + offset(ltime), subset(n48, Age >= 18), "Age >= 18, + age"),
  nb_group(Miss ~ Concussion + offset(ltime),       subset(n48, Age <= 22), "Age <= 22"),
  nb_group(Miss ~ Concussion + Age + offset(ltime), subset(n48, Age <= 22), "Age <= 22, + age")))

# ==================================================================
# R3. Adjustment for prior concussion
# ==================================================================
cat("\n######## R3. Prior concussion ########\n")
print(table(Group = n48$Concussion, Prior = n48$Prior, useNA = "ifany"))
show(rbind(
  nb_group(Miss ~ Concussion + offset(ltime),               n48, "Unadjusted"),
  nb_group(Miss ~ Concussion + Prior + offset(ltime),       n48, "+ prior concussion"),
  nb_group(Miss ~ Concussion + Prior + Age + offset(ltime), n48, "+ prior concussion + age"),
  nb_group(Miss ~ Concussion + offset(ltime), subset(n48, Prior == 0), "No prior concussion only")))
mm_summary(L48, "+ Prior", "Mixed model, n = 48, + prior concussion")

# ==================================================================
# R4. ISO 17488 scoring of the baseline TDRT (trial-level file)
#     Hit = response 100-2500 ms; miss = no response OR > 2500 ms; < 100 ms = invalid (excluded)
# ==================================================================
cat("\n######## R4. ISO 17488 scoring (baseline) ########\n")
ft <- c(list.files("/", pattern = "^All_TDRT_Measures.*\\.dta$", full.names = TRUE),
        list.files("/content", pattern = "^All_TDRT_Measures.*\\.dta$", full.names = TRUE),
        list.files(".", pattern = "^All_TDRT_Measures.*\\.dta$", full.names = TRUE))
tr <- read.dta13(ft[1], convert.factors = FALSE)[, c("ID", "ResponseTimeAdj", "pressCount", "FollowUp")]
tr <- subset(tr, FollowUp == 0)
tr$resp  <- tr$pressCount > 0
tr$early <- tr$resp & tr$ResponseTimeAdj < 100
tr$late  <- tr$resp & tr$ResponseTimeAdj > 2500
iso <- do.call(rbind, lapply(split(tr, tr$ID), function(x) data.frame(
  ID = x$ID[1], stimuli = nrow(x), miss_noresp = sum(!x$resp), late = sum(x$late), early = sum(x$early),
  Miss_iso = sum(!x$resp | x$late),
  RT_iso = mean(x$ResponseTimeAdj[x$resp & !x$late & !x$early]))))
cat("Totals: stimuli", sum(iso$stimuli), "| no response", sum(iso$miss_noresp),
    "| late (>2500 ms)", sum(iso$late), "| early (<100 ms)", sum(iso$early), "\n")
b4 <- merge(bm, iso, by = "ID")
cat("No-response misses reproduce the stored miss count for", sum(b4$miss_noresp == b4$Miss), "of", nrow(b4), "participants\n")
b4_48 <- subset(b4, ID != 1004)
cat("\nMean misses (n = 48): paper scoring vs ISO scoring\n")
print(round(aggregate(cbind(Miss, Miss_iso, RT_iso) ~ Concussion, b4_48, mean), 2))
a <- anova(lm(Miss_iso ~ Concussion, b4_48))
cat(sprintf("ANOVA, ISO misses (n = 48): F(1,%d) = %.2f, p = %.3f\n", a$Df[2], a$`F value`[1], a$`Pr(>F)`[1]))
a <- anova(lm(RT_iso ~ Concussion, b4_48))
cat(sprintf("ANOVA, ISO mean RT (n = 48): F(1,%d) = %.2f, p = %.3f\n", a$Df[2], a$`F value`[1], a$`Pr(>F)`[1]))
show(rbind(
  nb_group(Miss     ~ Concussion + offset(ltime),       b4_48, "Paper scoring, n = 48"),
  nb_group(Miss_iso ~ Concussion + offset(ltime),       b4_48, "ISO scoring, n = 48"),
  nb_group(Miss_iso ~ Concussion + Age + offset(ltime), b4_48, "ISO scoring, n = 48, + age"),
  nb_group(Miss_iso ~ Concussion + offset(ltime), subset(b4_48, ID != 1010), "ISO scoring, n = 47"),
  nb_group(Miss_iso ~ Concussion + offset(ltime),       b4,    "ISO scoring, n = 49")))

# ==================================================================
# R5. Time since injury (follow-up SCAT/TMT are NOT in this dataset)
# ==================================================================
cat("\n######## R5. Days from injury to baseline visit (concussed) ########\n")
pdate <- function(x) { x <- trimws(as.character(x)); x[x == ""] <- NA
  d <- as.Date(x, "%m/%d/%Y"); y <- as.Date(x, "%m/%d/%y")
  d[is.na(d) | format(d, "%Y") < "2000"] <- y[is.na(d) | format(d, "%Y") < "2000"]; d }
inj   <- pdate(dat$rcon2)
visit <- pdate(dat$sca); ts <- as.Date(substr(as.character(dat$scat_3_timestamp), 1, 10))
visit[is.na(visit)] <- ts[is.na(visit)]
dsi <- data.frame(ID = num(dat$ID), days = as.numeric(visit - inj))
c5 <- merge(subset(n48, Concussion == 1), dsi, by = "ID")
print(summary(c5$days))
ct <- cor.test(c5$days, c5$Miss / exp(c5$ltime), method = "spearman", exact = FALSE)
cat(sprintf("Spearman rho (days since injury vs misses per minute), n = %d: %.2f, p = %.3f\n",
            sum(!is.na(c5$days)), ct$estimate, ct$p.value))
s <- summary(glm.nb(Miss ~ days + offset(ltime), data = c5))$coefficients["days", ]
cat(sprintf("NB among concussed: IRR per additional day = %.3f (p = %.3f)\n", exp(s["Estimate"]), s["Pr(>|z|)"]))
cat("Follow-up SCAT-3 / TMT scores: not in this dataset (baseline surveys only).\n")

# ==================================================================
# R6. TDRT ANOVAs with all 49 participants (no SDLP exclusion)
# ==================================================================
cat("\n######## R6. TDRT outcomes, ID 1004 retained ########\n")
tv <- c(miss = "tdtmiss", RT_full = "tdtavgtime", RT_vcs = "tdtvcs", RT_novcs = "tdttime")
d6 <- data.frame(ID = num(dat$ID), case = num(dat$case), Age = num(dat$bl1h))
for (k in names(tv)) for (s in 0:1) d6[[paste0(k, s)]] <- num(dat[[paste0(tv[k], s)]])
for (s in 0:1) d6[[paste0("RT_diff", s)]] <- d6[[paste0("RT_vcs", s)]] - d6[[paste0("RT_novcs", s)]]
one <- function(y, lab, d) {
  ok <- !is.na(y) & !is.na(d$Age); y <- y[ok]; d <- d[ok, ]
  a0 <- anova(lm(y ~ case, d)); a1 <- anova(lm(y ~ Age + case, d))
  data.frame(outcome = lab, n = length(y), conc = mean(y[d$case == 1]), ctrl = mean(y[d$case == 0]),
             F = a0["case", "F value"], df = a0["Residuals", "Df"], p = a0["case", "Pr(>F)"],
             p_adj = a1["case", "Pr(>F)"], eta2 = a0["case", "Sum Sq"] / sum(a0[, "Sum Sq"]))
}
k5 <- c(names(tv), "RT_diff")
cat("Baseline:\n");  show(do.call(rbind, lapply(k5, function(k) one(d6[[paste0(k, 0)]], k, d6))))
cat("Follow-up:\n"); show(do.call(rbind, lapply(k5, function(k) one(d6[[paste0(k, 1)]], k, d6))))
cat("Change (FU - BL):\n")
show(do.call(rbind, lapply(k5, function(k) one(d6[[paste0(k, 1)]] - d6[[paste0(k, 0)]], k, d6))))

# ==================================================================
# R7. Driving exposure (no licence date in the data; use self-reported exposure)
#     bl35___1..7 = days driven in a normal week; bl36 = miles driven past week
# ==================================================================
cat("\n######## R7. Driving exposure ########\n")
# bl36 is free text ("~30", "50-75", "more than 100"): take the number, or the midpoint of a range
parse_miles <- function(x) sapply(as.character(x), function(s) {
  v <- as.numeric(regmatches(s, gregexpr("[0-9]+\\.?[0-9]*", s))[[1]])
  if (length(v) == 0) NA else mean(v[1:min(2, length(v))]) }, USE.NAMES = FALSE)
ex <- data.frame(ID = num(dat$ID),
                 days_wk  = rowSums(sapply(paste0("bl35___", 1:7), function(v) num(dat[[v]])), na.rm = TRUE),
                 miles_wk = parse_miles(dat$bl36))
b7 <- merge(n48, ex, by = "ID")
cat("Days driven per week (min, median by group):\n")
print(aggregate(days_wk ~ Concussion, b7, function(x) c(min = min(x), median = median(x), mean = round(mean(x), 1))))
cat("Participants driving < 2 days/week:", sum(b7$days_wk < 2), "\n")
cat("Miles driven in past week (median, IQR by group):\n")
print(aggregate(miles_wk ~ Concussion, b7, function(x) quantile(x, c(.25, .5, .75), na.rm = TRUE)))
w1 <- wilcox.test(miles_wk ~ Concussion, b7, exact = FALSE); w2 <- wilcox.test(days_wk ~ Concussion, b7, exact = FALSE)
cat(sprintf("Group difference: miles p = %.3f, days p = %.3f (Mann-Whitney)\n", w1$p.value, w2$p.value))
b7$lmiles <- log1p(b7$miles_wk)
b7c <- subset(b7, !is.na(lmiles))                      # same participants in every model
cat("Participants with usable miles data:", nrow(b7c), "of", nrow(b7), "\n")
show(rbind(
  nb_group(Miss ~ Concussion + offset(ltime),                          b7c, "Unadjusted (same sample)"),
  nb_group(Miss ~ Concussion + lmiles + days_wk + offset(ltime),       b7c, "+ miles (log) + days/week"),
  nb_group(Miss ~ Concussion + lmiles + days_wk + Age + offset(ltime), b7c, "+ exposure + age")))

# ==================================================================
# R8. Excluding concussed participants seen > 14 days after injury
# ==================================================================
cat("\n######## R8. Within-window sensitivity (concussed seen <= 14 days after injury) ########\n")
late_ids <- dsi$ID[!is.na(dsi$days) & dsi$days > 14 & dsi$ID %in% bm$ID[bm$Concussion == 1]]
cat("Concussed seen > 14 days after injury:", length(late_ids), "\n")
n48w <- subset(n48, !(ID %in% late_ids))
show(rbind(
  nb_group(Miss ~ Concussion + offset(ltime),       n48w, "Baseline NB, <= 14 days"),
  nb_group(Miss ~ Concussion + Age + offset(ltime), n48w, "Baseline NB, <= 14 days, + age")))
mm_summary(subset(L48, !(ID %in% late_ids)), "", "Mixed model, <= 14 days")

# ==================================================================
# R9. Holm / BH with the primary (mixed-model) p-value for change in misses
# ==================================================================
cat("\n######## R9. Multiplicity with the mixed-model p for change in misses ########\n")
# accel_*, decel_*, ttc_f: from the event-outcomes cell of the notebook (repeated-measures ANOVA)
pv <- c(miss_b = .048, rt_full_b = .189, rt_vcs_b = .117, rt_novcs_b = .215, rt_diff_b = .241,
        maxspd_rural_b = .100, meanspd_rural_b = .116, spdsd_rural_b = .512, meancity_b = .064,
        maxcity_b = .428, accel_b = .049432, decel_b = .290716, ttc_b = .696, sdlp_rural_b = .192, sdlp_city_b = .468,
        miss_f = .700, rt_full_f = .201, rt_vcs_f = .363, rt_novcs_f = .146, maxspd_rural_f = .194,
        meanspd_rural_f = .155, spdsd_rural_f = .271, meancity_f = .377, maxcity_f = .369,
        accel_f = .021142, decel_f = .260111, ttc_f = .099814, sdlp_rural_f = .465,
        miss_change_mixed = .085, rt_vcs_change = .038, rt_diff_change = .093)
stopifnot(length(pv) == 31)
r9 <- data.frame(p = pv, holm = p.adjust(pv, "holm"), fdr = p.adjust(pv, "BH"))
print(round(head(r9[order(r9$p), ], 6), 3))
