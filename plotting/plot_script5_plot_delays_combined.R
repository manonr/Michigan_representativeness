# =============================================================================
# plot_script5_plot_delays_combined.R
#
# Plots detection delay statistics for haplotype analysis.
#
# This script merges the former plot_script5_plot_delays.R (main analysis) and
# plot_script5_plot_delays_epitopes.R (epitope analysis) into a single
# parameterized script.
#
# Usage:
#   Set `analysis_type` to "main" or "epitope" before running.
# =============================================================================

# --- Configuration -----------------------------------------------------------
# Set to "main" for the standard haplotype analysis, or "epitope" for the
# epitope-based analysis.
analysis_type <- "main"
# -----------------------------------------------------------------------------

source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")

library(ggplot2)

# Select root directory and input file based on analysis type
if (analysis_type == "main") {
  rootDir <- "/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/"
  input_file <- "all_delays.csv"
  fig_prefix <- "figures/"
} else if (analysis_type == "epitope") {
  rootDir <- "/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/epitopeAnalysis/"
  input_file <- "haploStats_wEpitopes_2"   # latest file starting with this is used
  fig_prefix <- "../figures/"
} else {
  stop("analysis_type must be 'main' or 'epitope'")
}

setwd(rootDir)
dir.create(fig_prefix)
if(analysis_type == "epitope"){input_file <- dir()[grep(paste0("^", input_file), dir())]; input_file <- input_file[which.max(as.Date(sub(".*_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", input_file)))]}

delays <- read.csv(input_file)

# Replace NA delays with a dummy high value and create a label flag
df <- delays %>%
  mutate(
    delay_num = as.numeric(delay),
    delay_plot = ifelse(is.na(delay_num), 1000, delay_num),
    label = ifelse(is.na(delay_num), "Never observed in UOM", "Observed in UOM, same season")
  )
df$label[which(!is.na(df$firstMichSeason) & df$firstMichSeason != df$firstUS_season)] <- "Observed in UOM, next season"

# Drop rows where first state is Michigan or delay <= 0; also drop H1 2021
df <- df %>%
  filter(
    is.na(firstState) | firstState != "Michigan",
    is.na(delay) | delay > 0
  ) %>%
  filter(!(subtype == "H1" & season == "2021"))

# --- Plots -------------------------------------------------------------------

g2 <- plot_delay_vs_x(df, x_var = "haplo_prop", x_label = "Proportion of records in US dataset", ylim = 1000)
g2
ggsave(paste0(fig_prefix, "detectionDelay_byHaploProp.jpg"), g2, width = 6, height = 4)

g3 <- plot_delay_vs_x(df, x_var = "EPIDEMIC_PROP", x_label = "Proportion of the epidemic that has happened", ylim = 1000)
g3
ggsave(paste0(fig_prefix, "detectionDelay_byEpidemicProp.jpg"), g3, width = 4, height = 4)

g4 <- plot_delay_vs_x(df, x_var = "FLUWEEK", x_label = "Flu week")
g4
ggsave(paste0(fig_prefix, "detectionDelay_byFluWeek.jpg"), g4, width = 4, height = 4)

# --- Summary statistics ------------------------------------------------------

cor.test(
  df$haplo_prop[!is.na(as.numeric(df$delay))],
  as.numeric(df$delay[!is.na(as.numeric(df$delay))])
)
hist(as.numeric(df$delay))

mean(as.Date(df$firstMichDate) - as.Date(df$firstUSDate), na.rm = TRUE)
sd(as.Date(df$firstMichDate) - as.Date(df$firstUSDate), na.rm = TRUE)
