# =============================================================================
# Trajectory analysis – dolphin cylinder wall-thickness discrimination
# Achille and Clara, 2022 and 2024
#
# Input : trajectory_data.xlsx  (sheets "Trials" and "Distance_bins")
# Output: folder "results/" with model summaries, estimates, model checks and model predictions
#
# R 4.3.3; packages: readxl, glmmTMB, mgcv, emmeans, writexl
# =============================================================================

suppressPackageStartupMessages({
  library(readxl); library(glmmTMB); library(mgcv); library(emmeans); library(writexl)
})
dir.create("results", showWarnings = FALSE)
data_file <- "trajectory_data.xlsx"

# ---------------------------------------------------------------- data
prep <- function(x) {
  x$dolphin    <- factor(x$dolphin)
  x$year       <- factor(x$year, levels = c(2024, 2022))     # 2024 = reference
  x$session_id <- factor(x$session_id)
  x$trial_id   <- factor(x$trial_id)
  x$comparison <- factor(x$comparison)                       # thicker / thinner
  x$correct_target_side <- factor(x$correct_target_side)     # left / right
  x$outcome    <- factor(ifelse(x$correct == 1, "correct", "error"), levels = c("correct", "error"))
  x$log_diff   <- log(x$abs_thickness_diff_mm)               # larger = easier
  x
}
tr <- prep(as.data.frame(read_excel(data_file, sheet = "Trials")))
bn <- prep(as.data.frame(read_excel(data_file, sheet = "Distance_bins")))

# ---------------------------------------------------------------- sample sizes
n_tab <- as.data.frame(table(dolphin = tr$dolphin, year = tr$year, outcome = tr$outcome))
write_xlsx(n_tab, "results/sample_sizes.xlsx")

# ---------------------------------------------------------------- descriptive: speed and head angular velocity in 2-m bands
bn$band <- cut(bn$distance_bin_centre_m, breaks = c(0, 1, 2, 4, 6, 8),
               labels = c("0-1 m", "1-2 m", "2-4 m", "4-6 m", "6-8 m"))
per_trial <- aggregate(cbind(speed_m_s, head_angular_velocity_deg_s) ~ dolphin + trial_id + band,
                       data = bn, FUN = mean, na.action = na.pass)
desc <- do.call(rbind, lapply(split(per_trial, list(per_trial$dolphin, per_trial$band), drop = TRUE), function(d)
  data.frame(dolphin = d$dolphin[1], band = d$band[1], n_trials = sum(!is.na(d$speed_m_s)),
             speed_mean = mean(d$speed_m_s, na.rm = TRUE), speed_sd = sd(d$speed_m_s, na.rm = TRUE),
             angvel_mean = mean(d$head_angular_velocity_deg_s, na.rm = TRUE),
             angvel_sd = sd(d$head_angular_velocity_deg_s, na.rm = TRUE))))
write_xlsx(desc, "results/descriptive_by_distance_band.xlsx")

# ---------------------------------------------------------------- trial-level GLMMs
# response ~ dolphin * log|diff| + dolphin * outcome + dolphin * year + comparison + correct-target side + (1 | session)
# Area, mean speed and duration: Gamma distribution, log link.
# Path length and tortuosity - 1: a few very curved trials give heavy right tails, which a Gamma model does not
# fit (see results/model_checks.xlsx); they are modelled on the log scale with a Student-t distribution,
# which down-weights those trials instead of letting them drive the estimates. All tortuosity values are > 1.
rhs <- "~ dolphin*log_diff + dolphin*outcome + dolphin*year + comparison + correct_target_side + (1|session_id)"
models <- list(
  path_length_m  = list(lhs = "log(path_length_m)",  family = t_family(),      label = "Path length (m)"),
  tortuosity     = list(lhs = "log(tortuosity - 1)", family = t_family(),      label = "Tortuosity - 1"),
  area_m2        = list(lhs = "area_m2",             family = Gamma("log"),    label = "Area covered (m2)"),
  mean_speed_m_s = list(lhs = "mean_speed_m_s",      family = Gamma("log"),    label = "Mean speed (m/s)"),
  duration_s     = list(lhs = "duration_s",          family = Gamma("log"),    label = "Duration (s)"))

# model check: simulation-based (randomised quantile) residuals, as in the DHARMa package; new session effects
# are drawn in every simulation. KS test of uniformity (p > 0.05 = no detectable misfit), number of trials outside
# all simulations, and convergence. (simulate() in glmmTMB 1.1.8 does not simulate Student-t models, so these
# are simulated here directly from the fitted values, session SD, residual scale and degrees of freedom.)
check_model <- function(m, nsim = 1000) {
  set.seed(1)
  y <- model.response(model.frame(m))
  if (family(m)$family == "t") {
    eta <- predict(m, re.form = NA); g <- as.integer(model.frame(m)$session_id)
    sd_session <- sqrt(VarCorr(m)$cond$session_id[1]); df <- family_params(m)
    sims <- replicate(nsim, eta + rnorm(max(g), 0, sd_session)[g] + sigma(m) * rt(length(y), df))
  } else sims <- as.matrix(simulate(m, nsim = nsim))
  u <- (rowSums(sims < y) + runif(length(y)) * (rowSums(sims == y) + 1)) / (nsim + 1)
  c(KS_p = ks.test(u, "punif")$p.value, n_outside_simulations = sum(rowSums(sims < y) %in% c(0, nsim)),
    converged = m$fit$convergence == 0, positive_definite_hessian = m$sdr$pdHess)
}

pct_per_doubling <- function(b) 100 * (2^b - 1)     # slope on log|diff| -> % change per doubling of |diff|
coefs <- list(); slopes <- list(); ratios <- list(); checks <- list(); slopes24 <- list()
tr24 <- droplevels(tr[tr$year == "2024", ])
for (r in names(models)) {
  M <- models[[r]]
  m <- glmmTMB(as.formula(paste(M$lhs, rhs)), data = tr, family = M$family)
  cf <- as.data.frame(summary(m)$coefficients$cond); cf$term <- rownames(cf); cf$response <- M$label
  coefs[[r]] <- cf
  checks[[r]] <- data.frame(response = M$label, family = M$family$family, t(check_model(m)))
  # dolphin-specific effect of difficulty (slope on log|diff|, log scale; >0 = larger value in easier trials)
  st <- as.data.frame(summary(emtrends(m, ~ dolphin, var = "log_diff"), infer = TRUE))
  st$pct_change_per_doubling <- pct_per_doubling(st$log_diff.trend); st$response <- M$label
  slopes[[r]] <- st
  # dolphin-specific error / correct ratio (response scale)
  rt <- as.data.frame(summary(contrast(emmeans(m, ~ outcome | dolphin, type = "response"), "revpairwise"), infer = TRUE))
  rt$response <- M$label; ratios[[r]] <- rt
  # sensitivity check: 2024 only (difficulty levels differ between years: 2022 = 0.1-0.9 mm, 2024 = 0.05-0.6 mm)
  m24 <- glmmTMB(as.formula(paste(M$lhs, sub("dolphin\\*year \\+ ", "", rhs))), data = tr24, family = M$family)
  s24 <- as.data.frame(summary(emtrends(m24, ~ dolphin, var = "log_diff"), infer = TRUE))
  s24$pct_change_per_doubling <- pct_per_doubling(s24$log_diff.trend); s24$response <- M$label
  slopes24[[r]] <- s24
}
slopes <- do.call(rbind, slopes); ratios <- do.call(rbind, ratios)
# Holm correction within each family of 10 tests (5 measures x 2 dolphins)
slopes$p_holm <- p.adjust(slopes$p.value, "holm")
ratios$p_holm <- p.adjust(ratios$p.value, "holm")
write_xlsx(list(coefficients = do.call(rbind, coefs),
                difficulty_slopes = slopes,
                error_vs_correct = ratios,
                difficulty_slopes_2024_only = do.call(rbind, slopes24)), "results/trial_level_models.xlsx")
checks <- do.call(rbind, checks)

# ---------------------------------------------------------------- GAMMs along the approach (0.5 m bins)
fit_gamm <- function(resp) {
  d <- bn[!is.na(bn[[resp]]) & bn[[resp]] > 0, ]
  d <- d[order(d$trial_id, -d$distance_bin_centre_m), ]
  # AR1 runs over successive 0.5 m bins of the same trial; it restarts at each trial and after a missing bin
  consecutive <- c(FALSE, d$trial_id[-1] == d$trial_id[-nrow(d)] &
                          abs(diff(d$distance_bin_centre_m) + 0.5) < 1e-6)
  d$ar_start <- !consecutive
  d$y <- log(d[[resp]])
  f <- y ~ dolphin*log_diff + dolphin*outcome + dolphin*year + comparison + correct_target_side +
       s(distance_bin_centre_m, by = dolphin, k = 10) +
       ti(distance_bin_centre_m, log_diff, by = dolphin, k = c(6, 4)) +
       s(session_id, bs = "re") + s(trial_id, bs = "re")
  m0  <- bam(f, data = d, method = "fREML", discrete = TRUE)
  e   <- resid(m0)
  rho <- cor(e[consecutive], e[which(consecutive) - 1])          # lag-1 autocorrelation within trials
  m   <- bam(f, data = d, method = "fREML", discrete = TRUE, rho = rho, AR.start = d$ar_start)
  list(model = m, rho = rho, data = d)
}
g_speed  <- fit_gamm("speed_m_s")
g_angvel <- fit_gamm("head_angular_velocity_deg_s")
sink("results/gamm_summaries.txt")
cat("GAMM 1: log(speed, m/s), AR1 rho =", round(g_speed$rho, 3), "\n");  print(summary(g_speed$model))
cat("\n\nGAMM 2: log(head angular velocity, deg/s), AR1 rho =", round(g_angvel$rho, 3), "\n"); print(summary(g_angvel$model))
cat("\n\nBasis dimension checks (k-index < 1 with low p-value would suggest too few basis functions)\n")
cat("\nSpeed\n");  print(k.check(g_speed$model))
cat("\nHead angular velocity\n"); print(k.check(g_angvel$model))
sink()
# residual shape of the GAMMs (log scale); a robustness check with a scaled-t distribution
# (family = scat()) gave the same predictions for speed
gres <- function(g, lab) { r <- residuals(g$model, type = "scaled.pearson")
  data.frame(response = lab, family = "gaussian (log response), AR1", KS_p = NA,
             n_outside_simulations = NA, converged = g$model$converged, positive_definite_hessian = NA, residual_skewness = mean(r^3) / sd(r)^3, residual_kurtosis = mean(r^4) / sd(r)^4) }
checks$residual_skewness <- NA; checks$residual_kurtosis <- NA
write_xlsx(rbind(checks, gres(g_speed, "GAMM log speed"), gres(g_angvel, "GAMM log head angular velocity")),
           "results/model_checks.xlsx")

# predictions (correct trials, thicker comparison, left target; random effects excluded)
# each difference is predicted for a year in which both dolphins were tested with it:
# 0.05 and 0.3 mm in 2024, 0.9 mm in 2022 (0.9 mm was not tested in 2024)
levels_tested <- data.frame(abs_thickness_diff_mm = c(0.05, 0.3, 0.9), year = c("2024", "2024", "2022"))
nd <- merge(expand.grid(distance_bin_centre_m = seq(0.25, 7.75, 0.1), dolphin = levels(bn$dolphin),
                        abs_thickness_diff_mm = levels_tested$abs_thickness_diff_mm), levels_tested)
nd$log_diff <- log(nd$abs_thickness_diff_mm)
nd$year <- factor(nd$year, levels = c("2024", "2022"))
nd$outcome <- factor("correct", levels = c("correct", "error"))
nd$comparison <- factor("thicker", levels = levels(bn$comparison))
nd$correct_target_side <- factor("left", levels = levels(bn$correct_target_side))
nd$session_id <- bn$session_id[1]; nd$trial_id <- bn$trial_id[1]
nd <- nd[order(nd$dolphin, nd$abs_thickness_diff_mm, nd$distance_bin_centre_m), ]
pred <- nd[, c("dolphin", "year", "distance_bin_centre_m", "abs_thickness_diff_mm")]
for (nm in c("speed", "angvel")) {
  g <- if (nm == "speed") g_speed$model else g_angvel$model
  p <- predict(g, nd, exclude = c("s(session_id)", "s(trial_id)"), se.fit = TRUE, discrete = FALSE)
  pred[[paste0(nm, "_fit")]]   <- exp(p$fit)
  pred[[paste0(nm, "_lower")]] <- exp(p$fit - 1.96 * p$se.fit)
  pred[[paste0(nm, "_upper")]] <- exp(p$fit + 1.96 * p$se.fit)
}
write_xlsx(pred, "results/gamm_predictions.xlsx")

writeLines(capture.output(sessionInfo()), "results/session_info.txt")
cat("Done. Results written to results/\n")
