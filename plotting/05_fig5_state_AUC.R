# =============================================================================
# 05_fig5_state_AUC.R
#
# Figure 5: state-level AUC comparison: each state's observed cumulative haplotype
# coverage AUC vs. the mean AUC from Michigan-sized random replicates, with
# 95% CIs. Also produces a simple faceted AUC vs nSeq scatter.
#
# Reads CSVs produced by script8_stateAUC_analysis.R:
#   - plot_state_AUCs.csv
#   - plot_state_AUCs_CIs.csv
#
# M Ragonnet-Cronin, 2024
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("05_fig5_state_AUC")

source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/state_analysis_functions.R")

rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/stateProxyAnalysis/reps")
setwd(rootDir)
dir.create("../../figures/")

auc_df  <- read.csv("plot_state_AUCs.csv")
ci_df   <- read.csv("plot_state_AUCs_CIs.csv")

# ---- Plot 1: Faceted AUC vs number of sequences ----

p1 <- ggplot(auc_df, aes(x = nSeq, y = auc_norm_365)) +
  geom_point(size = 2, alpha = 0.8) +
  facet_grid(rows = vars(season), cols = vars(subtype), scales = "free_x") +
  labs(
    x = "Number of sequences",
    y = "Estimated AUC"
  ) +
  theme_minimal(base_size = 12)+
  scale_y_continuous(limits = c(0, 1), labels = scales::percent)

p1

# ---- Plot 2: State AUC vs Michigan replicate AUC with CIs ----

plot_long <- auc_df %>%
  select(state, season, subtype, threshold, nSeq,
         auc_norm_365, auc365_mean_MichReps, auc365_CI_lower_MichReps, auc365_CI_upper_MichReps) %>%
  pivot_longer(
    cols = c(auc_norm_365, auc365_mean_MichReps),
    names_to = "metric", values_to = "value"
  ) %>%
  mutate(
    metric = dplyr::case_when(
      metric == "auc_norm_365" ~ "State AUC",
      metric == "auc365_mean_MichReps" ~ "Michigan replicate AUC",
      TRUE ~ metric
    ),
    state = factor(state, levels = state_levels)
  )

ci_df <- ci_df %>%
  mutate(state = factor(state, levels = state_levels))

p <- ggplot() +
  geom_errorbar(
    data = ci_df,
    aes(x = state, ymin = ymin, ymax = ymax),
    width = 0.3, color = "#d95f02", alpha = 0.6
  ) +
  geom_point(
    data = plot_long,
    aes(x = state, y = value, color = metric, shape = metric),
    size = 2.8, alpha = 0.9
  ) +
  facet_grid(rows = vars(season),
             cols = vars(subtype))+
  scale_color_manual(values = c("State AUC" = "#1b9e77",
                                "Michigan replicate AUC" = "#d95f02")) +
  scale_shape_manual(values = c("State AUC" = 16,
                                "Michigan replicate AUC" = 17)) +
  labs(x = "State", y = "AUC", color = NULL, shape = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        legend.position = "bottom")

p

save_fig("../../figures/Fig5_AUCperState.jpg", p, width = 13, height=8)

fig_finish()
