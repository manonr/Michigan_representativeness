# ============================================================================
# 12_state_cumulative_haplotype_proportion.R
# Cumulative haplotype proportion against detection delay for every state,
# one panel per season, one page per subtype.
#
# Inputs: haploStats_stateProxyAnalysis_*.csv
# Outputs: figures/Extra_cumHaploProp_byDelay_bySubtype.pdf
# Dependencies: state_analysis_functions.R
# ============================================================================

library(dplyr)
library(purrr)
library(ggplot2)
library(viridisLite)  # for a nice continuous palette
library(scales)

source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/state_analysis_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("12_state_cumulative_haplotype_proportion")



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

for(i in seq_along(subtypes)){
  save_fig(paste0("Extra_cumHaploProp_byDelay_", subtypes[i], ".jpg"), plots_by_subtype[[i]], width = 16, height = 12)
}

fig_finish()
