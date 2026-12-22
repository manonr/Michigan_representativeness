# ============================================================================
# 11_state_delays_comparison.R
# Plots cumulative haplotype coverage curves for each US state vs Michigan,
# faceted by season and subtype.
#
# Inputs: haploStats_stateProxyAnalysis_*.csv
# Outputs: figures/Extra_delays_byState.pdf
# Dependencies: state_analysis_functions.R
#
# KNOWN ISSUES:
#   - AUC results (df_auc) are computed but never saved or plotted in this script
# ============================================================================

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)


source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/state_analysis_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("11_state_delays_comparison")



rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/stateProxyAnalysis/")
setwd(rootDir)
dir.create("../figures/")



all_data<- dir()[grep("haploStats_stateProxyAnalysis", dir())]
all_data <- read.csv(paste0(all_data[which.max(as.Date(sub("haploStats_stateProxyAnalysis_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(all_data))))]))





# ---- 1) Prep: remove NAs in delay, compute cumulative per state within each combo ----
df_prepped <-all_data %>%
  filter(!is.na(delay), !is.na(haplo_prop),
         thisState %in% state_levels) %>%      # drop states <20
  mutate(thisState = factor(thisState, levels = state_levels)) %>%
  arrange(subtype, threshold, season, thisState, delay) %>%
  group_by(subtype, threshold, season, thisState) %>%
  mutate(cum_prop = cumsum(haplo_prop)) %>%
  ungroup()


# ---- 2) A plotting function for one combo (subtype, threshold, season) ----
plot_cum_by_state <- function(dat, st, th, se, state_levels, state_colors) {
  # Only show states present in this facet, but keep the global order
  present_levels <- intersect(state_levels, unique(dat$thisState))
  
  ggplot(dat, aes(x = delay, y = cum_prop, color = thisState, group = thisState)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.6) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.01, 0.05))) +
    scale_color_manual(
      values = state_colors, 
      breaks = present_levels,   # legend order by counts
      guide  = guide_legend(override.aes = list(linewidth = 1.2, alpha = 1))
    ) +
    labs(
      title = paste0("Cumulative haplo_prop vs delay — subtype=", st,
                     ", threshold=", th, ", season=", se),
      x = "Delay (days)",
      y = "Cumulative haplo_prop",
      color = "State (by sequence count)"
    ) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "right")
}

# --- 3) Generate plots for every (subtype, threshold, season) ---
plots_tbl <- df_prepped %>%
  group_by(subtype, threshold, season) %>%
  group_nest() %>%
  mutate(plot = pmap(list(data, subtype, threshold, season),
                     ~ plot_cum_by_state(..1, ..2, ..3, ..4, 
                                         state_levels = state_levels, 
                                         state_colors = state_colors)))

# Example: print first plot
print(plots_tbl$plot[[1]])

# Optional: save all to a PDF
for(i in 1:nrow(plots_tbl)){
  save_fig(paste0("Extra_delays_byState_", plots_tbl$subtype[i], "_t", plots_tbl$threshold[i], "_", plots_tbl$season[i], ".jpg"),
           plots_tbl$plot[[i]], width = 10, height = 6)
}

#---4) AUC comparison analysis
df_prepped <-df_prepped %>%
  arrange(subtype, threshold, season, thisState, delay, cum_prop) %>%
  group_by(subtype, threshold, season, thisState) 

library(pracma)  # for trapz()

df_auc <- df_prepped %>%
  # 1️⃣ Keep only rows up to 365 days
  filter(delay <= 365) %>%
  
  # 2️⃣ Within each group, keep only the max cum_prop per delay
  group_by(thisState, subtype, threshold, season, delay) %>%
  summarise(cum_prop = max(cum_prop, na.rm = TRUE), .groups = "drop") %>%
  
  # 3️⃣ Sort properly for integration
  arrange(thisState, subtype, threshold, season, delay) %>%
  
  # 4️⃣ Compute AUC per group
  group_by(thisState, subtype, threshold, season) %>%
  summarise(
    n_points      = n(),
    x_min         = min(delay),
    x_max         = max(delay),
    auc           = if (n() >= 2) trapz(delay, cum_prop) else NA_real_,
    max_cum_prop  = max(cum_prop, na.rm = TRUE),
    auc_norm_0_1  = ifelse(
      (x_max > x_min) && is.finite(max_cum_prop) && max_cum_prop > 0,
      auc / ((x_max - x_min) * max_cum_prop),
      NA_real_
    ),
    .groups = "drop"
  )

df_auc$auc_norm_365 <- df_auc$auc / 365
names(df_auc)[1] <- "state"

df_auc <-  merge(df_auc, state_season_counts, by=c("state", "season", "subtype"))

fig_finish()
