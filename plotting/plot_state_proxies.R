# ============================================================================
# plot_state_proxies.R
# Plots state-level proxy analysis: scatter/bar plots of state AUC vs
# number of sequences, heatmaps, and Michigan-replicate comparison plots.
#
# Inputs: haploStats_stateProxyAnalysis_*.csv, state_metrics.csv
# Outputs: figures/state_*.jpg
# Dependencies: state_analysis_functions.R
# ============================================================================

library(dplyr)
library(purrr)
library(ggplot2)
library(viridisLite)  # for a nice continuous palette
library(scales)

source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/state_analysis_functions.R")



rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/stateProxyAnalysis/")
setwd(rootDir)
dir.create("../figures/")

all_data<- dir()[grep("haploStats_stateProxyAnalysis", dir())]
all_data <- read.csv(paste0(all_data[which.max(as.Date(sub("haploStats_stateProxyAnalysis_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(all_data))))]))


# ----------------------------
# 1) Prep cumulative data
# ----------------------------
df_prepped <- all_data %>%
  filter(!is.na(delay), !is.na(haplo_prop),
         thisState %in% state_levels) %>%             # drop states <20
  mutate(thisState = factor(thisState, levels = state_levels)) %>%
  arrange(subtype, threshold, season, thisState, delay) %>%
  group_by(subtype, threshold, season, thisState) %>%
  mutate(cum_prop = cumsum(haplo_prop)) %>%
  ungroup()

# Fix facet orders (adjust if you want a specific order)
th_levels <- sort(unique(df_prepped$threshold))
se_levels <- c("2021", "2022", "2023", "2024", "2021.2022.2023.2024")

df_prepped <- df_prepped %>%
  mutate(threshold = factor(threshold, levels = th_levels),
         season    = factor(season,    levels = se_levels))


# ---------------------------------------
# 3) Build one plot per subtype and save
# ---------------------------------------
subtypes <- unique(df_prepped$subtype)

plots_by_subtype <- map(subtypes, ~ {
  dat_st <- df_prepped %>% filter(subtype == .x)
  plot_panel_for_subtype(dat_st, .x, state_levels, state_colors)
})

plots_by_subtype[[1]]

pdf("../figures/cum_haploprop_by_delay_panelled_by_subtype.pdf", width = 16, height = 12)
walk(plots_by_subtype, print)
dev.off()
