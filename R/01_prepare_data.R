# Prepare the Experiment 2 data of Robison et al. (2021) for the models.
# Run from the repository root: source("R/01_prepare_data.R")

library(readr)
library(dplyr)

# Read the four groups; one file writes missing values as "NULL"
read_group <- function(file) {
  read_csv(file.path("data/Data/Experiment 2", file), na = c("", "NA", "NULL"),
           show_col_types = FALSE)
}

# Feedback and goal coded as -0.5 / 0.5 (F_n and G_n in the model)
df_rt <- bind_rows(
  read_group("nogoal_nofeedback.csv") |> mutate(goal = -0.5, feedback = -0.5),
  read_group("nogoal_feedback.csv")   |> mutate(goal = -0.5, feedback =  0.5),
  read_group("goal_nofeedback.csv")   |> mutate(goal =  0.5, feedback = -0.5),
  read_group("goal_feedback.csv")     |> mutate(goal =  0.5, feedback =  0.5)
)

# Exclusions of the authors: did not understand the instructions (967, 1011,
# 1026) or fell asleep (1044)
df_rt <- df_rt |>
  filter(!subject %in% c(967, 1011, 1026, 1044))

# Remove participants with more than 10 RTs outside 200-3000 ms, then those RTs
df_rt <- df_rt |>
  group_by(subject) |>
  mutate(n_out_of_range = sum(rt < 200 | rt > 3000)) |>
  ungroup() |>
  filter(n_out_of_range <= 10, rt >= 200, rt <= 3000) |>
  select(-n_out_of_range)

# Block centered around the midpoint of the task (B_n in the model)
df_rt <- df_rt |>
  mutate(c_block = block - 3)

# Should match the approved document: 139 participants, 19411 trials
n_distinct(df_rt$subject)
nrow(df_rt)
