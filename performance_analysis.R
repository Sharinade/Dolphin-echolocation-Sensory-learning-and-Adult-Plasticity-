# ============================================================
# Discrimination performance – dolphin cylinder wall-thickness discrimination
# Achille and Clara, 2022 and 2024; comparison with Au and Pawloski (1992)
# ============================================================
# Input : Data cylinders STO_Analysis25trials.xlsx
# Output: folder "results/" with Table 2, binomial tests, mixed models, 70%-correct thresholds,
#         Table 3 (Fisher's exact tests) and Figure 3
#
# Packages: readxl, dplyr, lme4, ggplot2, writexl

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(lme4); library(ggplot2); library(writexl)
})
dir.create("results", showWarnings = FALSE)

# -----------------------------
# 1. Load data
# -----------------------------
df <- read_excel("Data cylinders STO_Analysis25trials.xlsx") %>%
 
  mutate(
    Animal        = factor(Animal, levels = c("Achille", "Clara")),
    Year          = factor(Year),
    Abs_thickness = abs(Thickness),
    log10_abs     = log10(Abs_thickness),
    Direction     = factor(ifelse(Thickness < 0, "thinner", "thicker"), levels = c("thicker", "thinner")),
    Session_id    = factor(paste(Animal, Year, Session))   # session numbers repeat across animals and years
  )
nrow(df)   # 498 trials (Achille 300, Clara 198)

# -----------------------------
# 2. Table 2 and binomial tests per dolphin and condition
# -----------------------------
# Exact binomial tests against 50% correct, one-sided (performance above chance)
binom_p <- function(k, n) binom.test(k, n, p = 0.5, alternative = "greater")$p.value

table2 <- df %>%
  group_by(Animal, Thickness) %>%
  summarise(n_trials = n(), n_correct = sum(Success), .groups = "drop") %>%
  mutate(percent_correct = 100 * n_correct / n_trials,
         p_binomial = mapply(binom_p, n_correct, n_trials))
print(table2, n = Inf)

# -----------------------------
# 3. Pooled data of both dolphins
# -----------------------------
pooled <- df %>%
  group_by(Thickness) %>%
  summarise(n_trials = n(), n_correct = sum(Success), .groups = "drop") %>%
  mutate(percent_correct = 100 * n_correct / n_trials,
         p_binomial = mapply(binom_p, n_correct, n_trials))
print(pooled, n = Inf)

# Smallest percentage correct that is significant (one-sided p < 0.05) with 50 trials
k_crit <- min(which(sapply(0:50, function(k) binom_p(k, 50)) < 0.05)) - 1
100 * k_crit / 50   # 64%

# Largest (|difference| 0.7-0.9 mm) versus smallest (0.05-0.1 mm) differences
df %>%
  mutate(Group = case_when(Abs_thickness >= 0.7 ~ "largest (0.7-0.9 mm)",
                           Abs_thickness <= 0.1 ~ "smallest (0.05-0.1 mm)")) %>%
  filter(!is.na(Group)) %>%
  group_by(Group) %>%
  summarise(n_trials = n(), n_correct = sum(Success), percent_correct = 100 * mean(Success))

# -----------------------------
# 4. Binomial generalized linear mixed model of performance
# -----------------------------
# Success ~ log10 |difference| + direction + animal + year, session as random intercept;
# each fixed effect tested with a likelihood-ratio test (1 df)
m_perf <- glmer(Success ~ log10_abs + Direction + Animal + Year + (1 | Session_id),
                data = df, family = binomial, control = glmerControl(optimizer = "bobyqa"))
summary(m_perf)
lrt_perf <- drop1(m_perf, test = "Chisq")
lrt_perf

# Did performance change within conditions? Trial number within each condition (1-25),
# z-standardized across all trials, added to the model
df$Trial_z <- as.numeric(scale(df$Trial))
m_learn <- update(m_perf, . ~ . + Trial_z)
lrt_learn <- anova(m_perf, m_learn)
lrt_learn

# Percentage correct in the first five and last five trials of each condition
df %>%
  group_by(Animal, Cylinder) %>%
  mutate(Position_in_block = case_when(Trial <= 5 ~ "first five",
                                       Trial > max(Trial) - 5 ~ "last five")) %>%
  ungroup() %>%
  filter(!is.na(Position_in_block)) %>%
  group_by(Position_in_block) %>%
  summarise(n_trials = n(), percent_correct = 100 * mean(Success))

# -----------------------------
# 5. 70%-correct thresholds from psychometric functions
# -----------------------------
# Cumulative Gaussian of log10 |difference|, guess rate 0.5, lapse rate 0-0.1 (Wichmann and Hill, 2001):
#   P(correct) = 0.5 + (0.5 - lapse) * pnorm((log10|difference| - mu) / sigma)
# fitted by maximum likelihood to the pooled data, separately for thinner and thicker cylinders.
fit_psychometric <- function(diff_mm, k, n) {
  x <- log10(diff_mm)
  nll <- function(p) {
    P <- 0.5 + (0.5 - p[3]) * pnorm((x - p[1]) / exp(p[2]))
    P <- pmin(pmax(P, 1e-9), 1 - 1e-9)
    -sum(dbinom(k, n, P, log = TRUE))
  }
  best <- NULL
  for (mu0 in seq(-1.5, 0, length.out = 7)) for (ls0 in c(-2, -1, 0)) {
    r <- optim(c(mu0, ls0, 0.05), nll, method = "L-BFGS-B", lower = c(-3, -5, 0), upper = c(1, 2, 0.1))
    if (is.null(best) || r$value < best$value) best <- r
  }
  mu <- best$par[1]; sigma <- exp(best$par[2]); lapse <- best$par[3]
  threshold70 <- 10^(mu + sigma * qnorm((0.7 - 0.5) / (0.5 - lapse)))
  c(threshold70_mm = threshold70, mu = mu, sigma = sigma, lapse = lapse)
}

# 95% CI from 1000 non-parametric bootstrap samples: trials resampled with replacement
# within each wall-thickness difference (equivalent to drawing k* ~ Binomial(n, k/n))
bootstrap_threshold <- function(diff_mm, k, n, B = 1000) {
  boot <- replicate(B, fit_psychometric(diff_mm, rbinom(length(n), n, k / n), n)["threshold70_mm"])
  quantile(boot, c(0.025, 0.975))
}

# Present study, pooled across dolphins
pooled_dir <- df %>%
  group_by(Direction, Abs_thickness) %>%
  summarise(k = sum(Success), n = n(), .groups = "drop")

# Au and Pawloski (1992), 200 trials per difference
# (+-0.4 mm read from their Fig. 2; the other values are given in their text and Table 1)
au_pawloski <- data.frame(
  Direction     = rep(c("thinner", "thicker"), each = 4),
  Abs_thickness = c(0.8, 0.4, 0.3, 0.2, 0.2, 0.3, 0.4, 0.8),
  k             = c(190, 166, 173, 139, 132, 158, 182, 192),
  n             = 200)

set.seed(1)
thresholds <- bind_rows(lapply(list(list("Present study", pooled_dir), list("Au and Pawloski (1992)", au_pawloski)), function(s) {
  bind_rows(lapply(c("thinner", "thicker"), function(dirn) {
    d <- filter(s[[2]], Direction == dirn)
    f <- fit_psychometric(d$Abs_thickness, d$k, d$n)
    ci <- bootstrap_threshold(d$Abs_thickness, d$k, d$n)
    data.frame(Study = s[[1]], Direction = dirn, threshold70_mm = f["threshold70_mm"],
               CI_lower = ci[1], CI_upper = ci[2], lapse = f["lapse"], row.names = NULL)
  }))
}))
thresholds

# -----------------------------
# 6. Table 3: Fisher's exact tests, present study versus Au and Pawloski (1992)
# -----------------------------
present_counts <- function(thick) {
  d <- filter(df, Thickness == thick); c(k = sum(d$Success), n = nrow(d))
}
comparisons <- data.frame(
  Comparison = c("-0.9 vs -0.8 (approximate)", "-0.4 (Achille only)", "-0.3", "+0.3",
                 "+0.4 (Achille only)", "+0.7 vs +0.8 (approximate)"),
  Present_thickness = c(-0.9, -0.4, -0.3, 0.3, 0.4, 0.7),
  AP_correct = c(190, 166, 173, 158, 182, 192),
  AP_trials  = 200)
table3 <- bind_rows(lapply(seq_len(nrow(comparisons)), function(i) {
  cmp <- comparisons[i, ]; pc <- present_counts(cmp$Present_thickness)
  tab <- matrix(c(pc["k"], pc["n"] - pc["k"], cmp$AP_correct, cmp$AP_trials - cmp$AP_correct),
                nrow = 2, byrow = TRUE, dimnames = list(c("Present", "Au_Pawloski"), c("correct", "incorrect")))
  ft <- fisher.test(tab)
  data.frame(Comparison = cmp$Comparison,
             Present = sprintf("%d/%d (%.0f)", pc["k"], pc["n"], 100 * pc["k"] / pc["n"]),
             Au_Pawloski = sprintf("%d/%d (%.1f)", cmp$AP_correct, cmp$AP_trials, 100 * cmp$AP_correct / cmp$AP_trials),
             odds_ratio = unname(ft$estimate), CI_lower = ft$conf.int[1], CI_upper = ft$conf.int[2], p = ft$p.value)
}))
table3

write_xlsx(list(Table2_per_dolphin = table2, Pooled = pooled,
                GLMM_LRT = data.frame(term = rownames(lrt_perf), lrt_perf, row.names = NULL),
                Trial_within_condition = data.frame(chisq = lrt_learn$Chisq[2], p = lrt_learn$`Pr(>Chisq)`[2]),
                Thresholds_70pct = thresholds, Table3_Fisher = table3),
           "results/performance_results.xlsx")

# -----------------------------
# 7. Figure 3: percentage correct versus wall-thickness difference
# -----------------------------
FONT <- Sys.getenv("FIG_FONT", "sans")
fig3_data <- bind_rows(
  table2 %>% transmute(Source = as.character(Animal), Thickness, percent_correct),
  au_pawloski %>% transmute(Source = "Au and Pawloski (1992)",
                            Thickness = ifelse(Direction == "thinner", -Abs_thickness, Abs_thickness),
                            percent_correct = 100 * k / n)) %>%
  mutate(Source = factor(Source, levels = c("Achille", "Clara", "Au and Pawloski (1992)"))) %>%
  arrange(Source, Thickness)

fig3 <- ggplot(fig3_data, aes(Thickness, percent_correct, colour = Source, shape = Source)) +
  geom_hline(yintercept = 70, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.6, stroke = 1) +
  scale_colour_manual(values = c(Achille = "#1f6fd1", Clara = "#d1553a", "Au and Pawloski (1992)" = "black"), name = NULL) +
  scale_shape_manual(values = c(Achille = 16, Clara = 16, "Au and Pawloski (1992)" = 1), name = NULL) +
  scale_x_continuous(breaks = seq(-1, 1, 0.2), limits = c(-1, 1)) +
  scale_y_continuous(breaks = seq(40, 100, 10), limits = c(40, 100)) +
  labs(x = "Wall thickness difference between cylinders (mm)", y = "Percentage of correct trials") +
  theme_classic(base_size = 11, base_family = FONT) +
  theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.3), legend.position = "right")

ggsave("results/Figure3_performance.png", fig3, width = 7.5, height = 4.2, dpi = 300, bg = "white")
ggsave("results/Figure3_performance.pdf", fig3, width = 7.5, height = 4.2, device = cairo_pdf)
ggsave("results/Figure3_performance.tiff", fig3, width = 7.5, height = 4.2, dpi = 300, compression = "lzw", bg = "white")
cat("Done. Results written to results/\n")
