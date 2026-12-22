# ============================================================================
# 07_supTables.R
# Supplementary Table: Delay summary statistics. Mean, SD, SE, and 95% CI
# of detection delays grouped by subtype, season, and threshold.
#
# Inputs: all_delays.csv
# Outputs: figures/TableSx_delaySummaryStats.csv
#
# KNOWN ISSUES:
#   - [FIXED] Output filename was SupTable2tst.csv → renamed (now TableSx_delaySummaryStats.csv)
# ============================================================================

# supplementary tables

## All delays per seaosn and subtype

rootDir <- "/Users/manonragonnet/Library/CloudStorage/OneDrive-Personal/Projects/LauringLab/Representativeness/haplo_stats4"
setwd(rootDir)
dir.create("figures/")
csv <- read.csv("all_delays.csv")


stats_table <- csv %>%
  group_by(subtype, season, threshold) %>%
  summarise(
    n_total = n(),
    n_NA = sum(is.na(delay)),
    n_used = sum(!is.na(delay)),
    
    mean_delay = round(mean(delay, na.rm = TRUE),2),
    sd_delay = round(sd(delay, na.rm = TRUE),2),
    
    # 95% CI for the mean (normal approximation)
    se_delay = round(sd_delay / sqrt(n_used),2),
    ci_lower = round(mean_delay - 1.96 * se_delay,2),
    ci_upper = round(mean_delay + 1.96 * se_delay,2),
    
    .groups = "drop"
  )



write.csv(stats_table,"figures/TableSx_delaySummaryStats.csv", row.names = F) #claude-fixed-error: was SupTable2tst.csv (test name)