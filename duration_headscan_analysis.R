# ============================================================
# Trial duration and head scans – dolphin cylinder discrimination
# Achille and Clara, 2022 and 2024
# ============================================================
# Input : Data cylinders STO_Analysis25trials.xlsx
# Output: folder "results/" with model summaries, a table of means per condition,
#         and the combined figure (A trial duration, B head scans)
#
# Packages: readxl, dplyr, lme4, lmerTest, ggplot2, patchwork, writexl

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(lme4); library(lmerTest)
  library(ggplot2); library(patchwork); library(writexl)
})
dir.create("results", showWarnings = FALSE)

# -----------------------------
# 1. Load data
# -----------------------------
df <- read_excel("Data cylinders STO_Analysis25trials.xlsx") %>%

 
  mutate(
    Animal     = factor(Animal, levels = c("Achille", "Clara")),
    Year       = factor(Year),
    Abs_thickness = abs(Thickness),                       # |difference|; larger = easier
    Direction  = factor(ifelse(Thickness < 0, "thinner", "thicker"), levels = c("thicker", "thinner")),
    Session_id = factor(paste(Animal, Year, Session))      # session numbers repeat across animals and years
  )
nrow(df)   # 498 trials

# Global trial number: running count of each dolphin's trials in the order they were run
# (year, session, then trial). In the eight sessions that contained two conditions, the trials
# finishing the previous condition come before the first trials of the new one.
df <- df %>%
  group_by(Animal, Year, Session, Cylinder) %>% mutate(cond_first_trial = min(Trial)) %>% ungroup() %>%
  arrange(Animal, Year, Session, desc(cond_first_trial), Trial) %>%
  group_by(Animal) %>% mutate(Global_trial = row_number()) %>% ungroup() %>%
  select(-cond_first_trial)

# -----------------------------
# 2. Descriptive statistics
# -----------------------------
dur <- df %>% filter(!is.na(Time))
hs  <- df %>% filter(!is.na(Headscans))
c(n_trials_with_duration = nrow(dur), n_trials_with_headscans = nrow(hs))
quantile(dur$Time, c(0, 0.05, 0.5, 0.95, 1))
dur %>% group_by(Animal, Year) %>% summarise(n = n(), mean_s = mean(Time), min_s = min(Time), max_s = max(Time), .groups = "drop")
c(median = median(hs$Headscans), min = min(hs$Headscans), max = max(hs$Headscans))
mean(hs$Headscans >= 4 & hs$Headscans <= 9)              # proportion of trials with 4-9 head scans

# Means and 95% confidence intervals per animal and signed wall-thickness difference
ci95 <- function(x) qt(0.975, length(x) - 1) * sd(x) / sqrt(length(x))
summ <- function(data, var) data %>%
  group_by(Animal, Thickness) %>%
  summarise(n = n(), mean = mean(.data[[var]]), ci = ci95(.data[[var]]), .groups = "drop") %>%
  mutate(lower = mean - ci, upper = mean + ci, variable = var)
means <- bind_rows(summ(dur, "Time"), summ(hs, "Headscans"))
write_xlsx(means, "results/duration_headscans_means_per_condition.xlsx")

# -----------------------------
# 3. Trial duration: effect of difficulty
# -----------------------------
# log(duration) ~ z(|difference|) + animal + year, session as random intercept (REML, Satterthwaite df)
dur$Abs_z <- as.numeric(scale(dur$Abs_thickness))
m_dur <- lmer(log(Time) ~ Abs_z + Animal + Year + (1 | Session_id), data = dur)
summary(m_dur)
100 * (exp(fixef(m_dur)["Abs_z"]) - 1)       # % change in duration per SD increase in |difference|

# -----------------------------
# 4. Trial duration: Clara versus Achille, controlling for difficulty, year and trial number
# -----------------------------
dur$Global_trial_z <- as.numeric(scale(dur$Global_trial))
m_dur_id <- lmer(log(Time) ~ Animal + Abs_z + Year + Global_trial_z + (1 | Session_id), data = dur)
summary(m_dur_id)
exp(fixef(m_dur_id)["AnimalClara"])           # ratio Clara / Achille

# -----------------------------
# 5. Head scans: Clara versus Achille, and thinner versus thicker comparison cylinders
# -----------------------------
hs$Abs_z <- as.numeric(scale(hs$Abs_thickness))
hs$Global_trial_z <- as.numeric(scale(hs$Global_trial))
m_hs <- lmer(log(Headscans) ~ Animal + Abs_z + Year + Global_trial_z + (1 | Session_id), data = hs)
summary(m_hs)
exp(fixef(m_hs)["AnimalClara"])               # ratio Clara / Achille

m_hs_dir <- lmer(log(Headscans) ~ Animal + Abs_z + Year + Global_trial_z + Direction + (1 | Session_id), data = hs)
summary(m_hs_dir)                             # Directionthinner: thinner versus thicker comparison cylinder

# -----------------------------
# 6. Head scans and difficulty within each dolphin
# -----------------------------
# Pearson correlation between |difference| and the mean number of head scans per |difference|
hs_abs <- hs %>% group_by(Animal, Abs_thickness) %>% summarise(mean_headscans = mean(Headscans), n = n(), .groups = "drop")
hs_abs
for (a in levels(hs$Animal)) {
  x <- hs_abs %>% filter(Animal == a)
  print(a); print(cor.test(x$Abs_thickness, x$mean_headscans, method = "pearson"))
}

sink("results/duration_headscans_models.txt")
cat("TRIAL DURATION: difficulty\n"); print(summary(m_dur))
cat("\n\nTRIAL DURATION: Clara versus Achille\n"); print(summary(m_dur_id))
cat("\n\nHEAD SCANS: Clara versus Achille\n"); print(summary(m_hs))
cat("\n\nHEAD SCANS: direction of the difference\n"); print(summary(m_hs_dir))
sink()

# -----------------------------
# 7. Figure: A trial duration, B head scans
# -----------------------------
# Thickness is shown as a categorical axis (equal spacing between tested differences); thinner (negative)
# and thicker (positive) comparison cylinders are drawn as separate lines. Small dots = individual trials,
# large circles = means, bars = 95% confidence intervals. Filled circles = 2024, open circles = 2022.
animal_col <- c(Achille = "#1f6fd1", Clara = "#d1553a")      # same colours as the other figures
FONT <- Sys.getenv("FIG_FONT", "sans")
lev <- sort(unique(df$Thickness))
lab <- sapply(lev, function(v) if (v > 0) paste0("+", format(v, drop0trailing = TRUE)) else paste0("\u2212", format(abs(v), drop0trailing = TRUE)))
xpos <- setNames(seq_along(lev) + ifelse(lev > 0, 0.6, 0), lev)   # extra space between thinner and thicker
dodge <- c(Achille = -0.17, Clara = 0.17)

cond_year <- df %>% distinct(Animal, Thickness, Year)
means_fig <- means %>%
  left_join(cond_year, by = c("Animal", "Thickness")) %>%
  mutate(x = xpos[as.character(Thickness)] + dodge[as.character(Animal)],
         side = ifelse(Thickness < 0, "thinner", "thicker"),
         grp = interaction(Animal, side))
raw_fig <- bind_rows(dur %>% transmute(Animal, Thickness, value = Time, variable = "Time"),
                     hs  %>% transmute(Animal, Thickness, value = Headscans, variable = "Headscans")) %>%
  mutate(x = xpos[as.character(Thickness)] + dodge[as.character(Animal)])
gap <- mean(xpos[c(as.character(max(lev[lev < 0])), as.character(min(lev[lev > 0])))])

panel <- function(var, ylab, ylim) {
  m <- filter(means_fig, variable == var); r <- filter(raw_fig, variable == var)
  set.seed(1)
  ggplot() +
    geom_vline(xintercept = gap, colour = "grey60", linewidth = 0.4, linetype = "22") +
    annotate("text", x = mean(range(xpos[lev < 0])), y = ylim[2], label = "thinner than standard", vjust = 1, size = 2.9, colour = "grey35", family = FONT) +
    annotate("text", x = mean(range(xpos[lev > 0])), y = ylim[2], label = "thicker than standard", vjust = 1, size = 2.9, colour = "grey35", family = FONT) +
    geom_jitter(data = r, aes(x, value, colour = Animal), width = 0.07, height = 0.12, size = 0.6, alpha = 0.25, show.legend = FALSE) +
    geom_line(data = m, aes(x, mean, colour = Animal, group = grp), linewidth = 0.7) +
    geom_errorbar(data = m, aes(x, ymin = lower, ymax = upper, colour = Animal), width = 0, linewidth = 0.6) +
    geom_point(data = m, aes(x, mean, colour = Animal, shape = Year), fill = "white", size = 2.4, stroke = 0.9) +
    scale_colour_manual(values = animal_col, name = NULL) +
    scale_shape_manual(values = c("2022" = 21, "2024" = 16), name = NULL) +
    scale_x_continuous(breaks = xpos, labels = lab, expand = expansion(add = 0.5)) +
    coord_cartesian(ylim = ylim) +
    labs(x = "Wall-thickness difference (mm)", y = ylab) +
    theme_classic(base_size = 10, base_family = FONT) +
    theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
          legend.position = "top", legend.text = element_text(size = 9),
          plot.tag = element_text(face = "bold", size = 13))
}
fig <- panel("Time", "Trial duration (s)", c(5.5, 18.5)) +
       panel("Headscans", "Head scans per trial", c(1.5, 13.5)) +
  plot_layout(ncol = 2, guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "top")
fig <- fig & guides(colour = guide_legend(order = 1, override.aes = list(shape = 16, size = 2.4)),
                    shape = guide_legend(order = 2, override.aes = list(colour = "grey30")))

ggsave("results/Figure_duration_headscans.png", fig, width = 10, height = 4.3, dpi = 300, bg = "white")
ggsave("results/Figure_duration_headscans.pdf", fig, width = 10, height = 4.3, device = cairo_pdf)
ggsave("results/Figure_duration_headscans.tiff", fig, width = 10, height = 4.3, dpi = 300, compression = "lzw", bg = "white")
cat("Done. Results written to results/\n")
