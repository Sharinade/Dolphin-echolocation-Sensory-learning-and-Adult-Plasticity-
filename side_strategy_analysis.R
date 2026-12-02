# ============================================================
# Side-strategy analysis for dolphin cylinder discrimination
# ============================================================
# Each condition (animal x comparison cylinder, 25 trials; 23 for Clara +0.7 mm)
# is treated as one block: the trial sequence of a condition continues across
# sessions, and the trials are numbered 1-25 in the order they were run.

library(readxl)
library(dplyr)
library(stringr)
library(purrr)
library(tidyr)
library(lme4)

# -----------------------------
# 1. Load data
# -----------------------------

file_path <- "Data cylinders STO_Analysis25trials.xlsx"

df <- read_excel(file_path, sheet = "Data cylinders STO_Analysis") %>%
  mutate(
    Animal = as.factor(Animal),
    Cylinder = as.factor(Cylinder),
    Position = as.character(Position),
    Success = as.numeric(Success),
    Session = as.factor(Session),
    Trial = as.numeric(Trial)
  ) %>%
  arrange(Animal, Cylinder, Trial)

# Check side labels
unique(df$Position)

# -----------------------------
# 2. Reconstruct chosen side
# -----------------------------
# Assumption:
# If Success == 1, the dolphin chose the target side.
# If Success == 0, the dolphin chose the opposite side.
#
# This assumes a two-choice task with only two possible target positions.

side_levels <- sort(unique(df$Position))

if(length(side_levels) != 2) {
  stop("This analysis assumes exactly two target positions.")
}

opposite_side <- function(side) {
  ifelse(side == side_levels[1], side_levels[2], side_levels[1])
}

df <- df %>%
  mutate(
    Choice = ifelse(Success == 1, Position, opposite_side(Position))
  )

# -----------------------------
# 3. Analyse target-side transitions
# -----------------------------
# Transitions are calculated within Animal x Cylinder (one block per condition).
# The first trial of each block has no previous trial, so it is excluded
# from transition analyses.

transition_df <- df %>%
  group_by(Animal, Cylinder) %>%
  arrange(Trial, .by_group = TRUE) %>%
  mutate(
    Previous_position = lag(Position),
    Target_changed_side = Position != Previous_position
  ) %>%
  ungroup() %>%
  filter(!is.na(Previous_position))

transition_summary <- transition_df %>%
  summarise(
    n_transitions = n(),
    n_changed = sum(Target_changed_side),
    n_stayed = sum(!Target_changed_side),
    prop_changed = mean(Target_changed_side),
    prop_stayed = mean(!Target_changed_side)
  )

transition_by_animal <- transition_df %>%
  group_by(Animal) %>%
  summarise(
    n_transitions = n(),
    n_changed = sum(Target_changed_side),
    n_stayed = sum(!Target_changed_side),
    prop_changed = mean(Target_changed_side),
    prop_stayed = mean(!Target_changed_side),
    .groups = "drop"
  )

transition_by_condition <- transition_df %>%
  group_by(Animal, Cylinder) %>%
  summarise(
    n_transitions = n(),
    n_changed = sum(Target_changed_side),
    n_stayed = sum(!Target_changed_side),
    prop_changed = mean(Target_changed_side),
    prop_stayed = mean(!Target_changed_side),
    .groups = "drop"
  )

transition_summary
transition_by_animal
transition_by_condition

# -----------------------------
# 4. Simulate the proposed deterministic side strategy
# -----------------------------
# Strategy:
# - After a correct response, switch selection to the other side.
# - After an incorrect response, repeat the same side.
#
# Because the first choice is undefined by the rule, we simulate:
# A) first choice = side_levels[1]
# B) first choice = side_levels[2]
# C) first choice = dolphin's actual first choice in each block
# D) best possible first choice per block

simulate_strategy <- function(data_block, first_choice) {
  
  data_block <- data_block %>%
    arrange(Trial)
  
  n_trials <- nrow(data_block)
  predicted_choice <- character(n_trials)
  predicted_success <- numeric(n_trials)
  
  predicted_choice[1] <- first_choice
  predicted_success[1] <- as.numeric(predicted_choice[1] == data_block$Position[1])
  
  if(n_trials > 1) {
    for(i in 2:n_trials) {
      
      previous_choice <- predicted_choice[i - 1]
      previous_success <- predicted_success[i - 1]
      
      if(previous_success == 1) {
        predicted_choice[i] <- opposite_side(previous_choice)
      } else {
        predicted_choice[i] <- previous_choice
      }
      
      predicted_success[i] <- as.numeric(predicted_choice[i] == data_block$Position[i])
    }
  }
  
  data_block %>%
    mutate(
      Predicted_choice = predicted_choice,
      Predicted_success = predicted_success
    )
}

simulate_all_blocks <- function(data, start_rule = c("side1", "side2", "actual_first", "best")) {
  
  start_rule <- match.arg(start_rule)
  
  data %>%
    group_by(Animal, Cylinder) %>%
    group_split() %>%
    map_dfr(function(block) {
      
      block <- block %>% arrange(Trial)
      
      if(start_rule == "side1") {
        sim <- simulate_strategy(block, first_choice = side_levels[1]) %>%
          mutate(Start_rule = paste0("Start_", side_levels[1]))
      }
      
      if(start_rule == "side2") {
        sim <- simulate_strategy(block, first_choice = side_levels[2]) %>%
          mutate(Start_rule = paste0("Start_", side_levels[2]))
      }
      
      if(start_rule == "actual_first") {
        sim <- simulate_strategy(block, first_choice = block$Choice[1]) %>%
          mutate(Start_rule = "Start_actual_first_choice")
      }
      
      if(start_rule == "best") {
        sim1 <- simulate_strategy(block, first_choice = side_levels[1])
        sim2 <- simulate_strategy(block, first_choice = side_levels[2])
        
        if(sum(sim1$Predicted_success) >= sum(sim2$Predicted_success)) {
          sim <- sim1 %>%
            mutate(Start_rule = paste0("Best_start_", side_levels[1]))
        } else {
          sim <- sim2 %>%
            mutate(Start_rule = paste0("Best_start_", side_levels[2]))
        }
      }
      
      sim
    })
}

sim_side1 <- simulate_all_blocks(df, "side1")
sim_side2 <- simulate_all_blocks(df, "side2")
sim_actual_first <- simulate_all_blocks(df, "actual_first")
sim_best <- simulate_all_blocks(df, "best")

# -----------------------------
# 5. Summarise simulated strategy performance
# -----------------------------

summarise_strategy <- function(sim_data, label) {
  sim_data %>%
    summarise(
      Strategy = label,
      n_trials = n(),
      n_correct = sum(Predicted_success),
      prop_correct = mean(Predicted_success)
    )
}

strategy_summary <- bind_rows(
  summarise_strategy(sim_side1, paste0("Start ", side_levels[1])),
  summarise_strategy(sim_side2, paste0("Start ", side_levels[2])),
  summarise_strategy(sim_actual_first, "Start actual first choice"),
  summarise_strategy(sim_best, "Best possible starting side")
)

strategy_summary

strategy_by_animal <- sim_best %>%
  group_by(Animal) %>%
  summarise(
    n_trials = n(),
    n_correct_strategy = sum(Predicted_success),
    prop_correct_strategy = mean(Predicted_success),
    .groups = "drop"
  )

strategy_by_condition <- sim_best %>%
  group_by(Animal, Cylinder) %>%
  summarise(
    n_trials = n(),
    n_correct_strategy = sum(Predicted_success),
    prop_correct_strategy = mean(Predicted_success),
    .groups = "drop"
  )

strategy_by_animal
strategy_by_condition

# -----------------------------
# 6. Actual performance
# -----------------------------

actual_summary <- df %>%
  summarise(
    n_trials = n(),
    n_correct_actual = sum(Success),
    prop_correct_actual = mean(Success)
  )

actual_by_animal <- df %>%
  group_by(Animal) %>%
  summarise(
    n_trials = n(),
    n_correct_actual = sum(Success),
    prop_correct_actual = mean(Success),
    .groups = "drop"
  )

actual_by_condition <- df %>%
  group_by(Animal, Cylinder) %>%
  summarise(
    n_trials = n(),
    n_correct_actual = sum(Success),
    prop_correct_actual = mean(Success),
    .groups = "drop"
  )

actual_summary
actual_by_animal
actual_by_condition

# -----------------------------
# 7. Compare actual performance with strategy performance
# -----------------------------

comparison_overall <- actual_summary %>%
  mutate(
    n_correct_strategy = sum(sim_best$Predicted_success),
    prop_correct_strategy = mean(sim_best$Predicted_success),
    difference_actual_minus_strategy = prop_correct_actual - prop_correct_strategy
  )

comparison_by_animal <- actual_by_animal %>%
  left_join(strategy_by_animal, by = c("Animal", "n_trials")) %>%
  mutate(
    difference_actual_minus_strategy = prop_correct_actual - prop_correct_strategy
  )

comparison_by_condition <- actual_by_condition %>%
  left_join(strategy_by_condition, by = c("Animal", "Cylinder", "n_trials")) %>%
  mutate(
    difference_actual_minus_strategy = prop_correct_actual - prop_correct_strategy
  )

comparison_overall
comparison_by_animal
comparison_by_condition

# -----------------------------
# 8. Test whether actual choices followed the proposed rule
# -----------------------------
# The rule predicts:
# - after a correct response, the dolphin should switch side;
# - after an incorrect response, the dolphin should stay on the same side.

choice_rule_df <- df %>%
  group_by(Animal, Cylinder) %>%
  arrange(Trial, .by_group = TRUE) %>%
  mutate(
    Previous_choice = lag(Choice),
    Previous_success = lag(Success),
    Choice_changed_side = Choice != Previous_choice,
    Rule_followed = case_when(
      Previous_success == 1 & Choice_changed_side ~ TRUE,
      Previous_success == 0 & !Choice_changed_side ~ TRUE,
      TRUE ~ FALSE
    )
  ) %>%
  ungroup() %>%
  filter(!is.na(Previous_choice))

rule_adherence_summary <- choice_rule_df %>%
  summarise(
    n_transitions = n(),
    n_rule_followed = sum(Rule_followed),
    prop_rule_followed = mean(Rule_followed),
    n_after_correct = sum(Previous_success == 1),
    n_switch_after_correct = sum(Previous_success == 1 & Choice_changed_side),
    prop_switch_after_correct = n_switch_after_correct / n_after_correct,
    n_after_miss = sum(Previous_success == 0),
    n_stay_after_miss = sum(Previous_success == 0 & !Choice_changed_side),
    prop_stay_after_miss = n_stay_after_miss / n_after_miss
  )

rule_adherence_by_animal <- choice_rule_df %>%
  group_by(Animal) %>%
  summarise(
    n_transitions = n(),
    n_rule_followed = sum(Rule_followed),
    prop_rule_followed = mean(Rule_followed),
    n_after_correct = sum(Previous_success == 1),
    n_switch_after_correct = sum(Previous_success == 1 & Choice_changed_side),
    prop_switch_after_correct = n_switch_after_correct / n_after_correct,
    n_after_miss = sum(Previous_success == 0),
    n_stay_after_miss = sum(Previous_success == 0 & !Choice_changed_side),
    prop_stay_after_miss = n_stay_after_miss / n_after_miss,
    .groups = "drop"
  )

rule_adherence_summary
rule_adherence_by_animal

# -----------------------------
# 9. Statistical tests
# -----------------------------

# 1. Was the target more likely to change side than stay?
binom.test(
  x = transition_summary$n_changed,
  n = transition_summary$n_transitions,
  p = 0.5,
  alternative = "greater"
)

# 2. Was actual dolphin performance above 50%?
binom.test(
  x = actual_summary$n_correct_actual,
  n = actual_summary$n_trials,
  p = 0.5,
  alternative = "greater"
)

# 3. Was the best simulated strategy above 50%?
binom.test(
  x = sum(sim_best$Predicted_success),
  n = nrow(sim_best),
  p = 0.5,
  alternative = "greater"
)

# 4. Did observed choices follow the proposed rule more often than 50%?
binom.test(
  x = rule_adherence_summary$n_rule_followed,
  n = rule_adherence_summary$n_transitions,
  p = 0.5,
  alternative = "greater"
)

# 5. Did dolphins switch side after correct trials more often than 50%? (two-sided)
binom.test(
  x = rule_adherence_summary$n_switch_after_correct,
  n = rule_adherence_summary$n_after_correct,
  p = 0.5,
  alternative = "two.sided"
)

# 6. Actual performance compared with the best simulated strategy
# (two-sample proportion test; descriptive, the two proportions are not independent)
prop.test(
  x = c(actual_summary$n_correct_actual, sum(sim_best$Predicted_success)),
  n = c(actual_summary$n_trials, nrow(sim_best))
)

# 7. Did dolphins stay on the same side after incorrect trials more often than 50%?
binom.test(
  x = rule_adherence_summary$n_stay_after_miss,
  n = rule_adherence_summary$n_after_miss,
  p = 0.5,
  alternative = "greater"
)
# -----------------------------
# 10. Performance when the rule pointed to the wrong cylinder
# -----------------------------
# For each trial after the first in a block, the rule is applied to the
# dolphin's own previous choice and outcome: switch side after a correct
# choice, stay after an error.

rule_df <- choice_rule_df %>%
  mutate(
    Rule_side = ifelse(Previous_success == 1, opposite_side(Previous_choice), Previous_choice),
    Rule_correct = as.numeric(Rule_side == Position),
    Abs_thickness = abs(Thickness)
  )

rule_df %>%
  group_by(Rule_correct) %>%
  summarise(n_trials = n(), n_correct = sum(Success), prop_correct = mean(Success))

# Trials where the rule pointed to the wrong cylinder, wall-thickness differences >= 0.3 mm
rule_wrong_large <- rule_df %>% filter(Rule_correct == 0, Abs_thickness >= 0.3)
rule_wrong_large %>%
  group_by(Animal) %>%
  summarise(n_trials = n(), n_correct = sum(Success))
binom.test(sum(rule_wrong_large$Success), nrow(rule_wrong_large), p = 0.5)

# Performance after an error and after a correct choice
rule_df %>%
  group_by(Previous_success) %>%
  summarise(n_trials = n(), n_correct = sum(Success), prop_correct = mean(Success))

# Binomial mixed model: does it matter whether the rule pointed to the correct side?
# Same fixed effects as the performance model (log10 |difference|, direction,
# animal, year) plus Rule_correct; session as random intercept.
rule_df <- rule_df %>%
  mutate(
    log10_abs = log10(Abs_thickness),
    Direction = factor(ifelse(Thickness < 0, "thinner", "thicker")),
    Year = factor(Year),
    Session_id = factor(paste(Animal, Year, Session))   # session numbers repeat across animals and years
  )
rule_model <- glmer(Success ~ Rule_correct + log10_abs + Direction + Animal + Year + (1 | Session_id),
                    data = rule_df, family = binomial)
summary(rule_model)
exp(fixef(rule_model)["Rule_correct"])                                    # odds ratio
exp(confint(rule_model, parm = "Rule_correct", method = "Wald"))          # 95% CI

# -----------------------------
# 11. Switch after two consecutive same-side targets
# -----------------------------
# The randomisation did not allow the target on the same side more than twice
# in a row (broken eight times). A dolphin that learned this could choose the
# other side after two consecutive same-side targets. If the dolphins used this,
# they should be more often correct on those trials.

two_same_df <- df %>%
  group_by(Animal, Cylinder) %>%
  arrange(Trial, .by_group = TRUE) %>%
  mutate(
    Position_1back = lag(Position),
    Position_2back = lag(Position, 2),
    After_two_same = as.numeric(Position_1back == Position_2back),
    Target_switched = Position != Position_1back
  ) %>%
  ungroup() %>%
  filter(!is.na(Position_2back)) %>%          # first two trials of each block have no history
  mutate(
    Abs_thickness = abs(Thickness),
    log10_abs = log10(Abs_thickness),
    Direction = factor(ifelse(Thickness < 0, "thinner", "thicker")),
    Year = factor(Year),
    Session_id = factor(paste(Animal, Year, Session))
  )

# How often did the target switch after two same-side targets?
two_same_df %>%
  filter(After_two_same == 1) %>%
  summarise(n_trials = n(), n_switched = sum(Target_switched), prop_switched = mean(Target_switched))

# Performance after two same-side targets versus other trials
two_same_df %>%
  group_by(After_two_same) %>%
  summarise(n_trials = n(), n_correct = sum(Success), prop_correct = mean(Success))

two_same_df %>%
  group_by(Large_difference = Abs_thickness >= 0.3, After_two_same) %>%
  summarise(n_trials = n(), n_correct = sum(Success), prop_correct = mean(Success), .groups = "drop")

# Expected performance of a dolphin using only this strategy
# (switch after two same-side targets, guess on all other trials, including the first two of each block)
n_correct_expected <- sum(two_same_df$Target_switched[two_same_df$After_two_same == 1]) +
  0.5 * (nrow(df) - sum(two_same_df$After_two_same))
n_correct_expected / nrow(df)

# Binomial mixed model, same fixed effects as the performance model plus After_two_same
# (a "boundary (singular) fit" message means the session variance is estimated as zero here;
#  the estimates are then the same as an ordinary logistic regression)
two_same_model <- glmer(Success ~ After_two_same + log10_abs + Direction + Animal + Year + (1 | Session_id),
                        data = two_same_df, family = binomial)
summary(two_same_model)
exp(fixef(two_same_model)["After_two_same"])                               # odds ratio
exp(confint(two_same_model, parm = "After_two_same", method = "Wald"))     # 95% CI
