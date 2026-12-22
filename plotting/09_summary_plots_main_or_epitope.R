##############################################################################
# 09_summary_plots_main_or_epitope.R
#
# Combined plotting script for representativeness analysis.
# Merges the former plot_script2_representativeness_plots.R (main analysis)
# and plot_script2_Epitope_representativeness_plots.R (epitope analysis).
#
# Set `analysis_type` below to control which analysis is run:
#   "main"    - standard haplotype representativeness analysis
#   "epitope" - epitope-based representativeness analysis
#
# Key differences controlled by analysis_type:
#   - Input CSV filename (bigHaploStatsDF vs bigHaploStatsDF_wEpitopes)
#   - Working directory (haplo_stats4/ vs haplo_stats4/epitopeAnalysis/)
#   - Output figure paths and filename prefixes
#   - source() paths differ between the two analyses
#   - The main analysis includes a threshold filter (>= 0.05) and an
#     additional haplotype-length-per-threshold plot at the end
##############################################################################

# ---- SET ANALYSIS TYPE HERE ----
# Options: "main" or "epitope"
analysis_type <- "main"

# ---- Source function files ----
if (analysis_type == "main") {
  source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")
  source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
} else if (analysis_type == "epitope") {
  source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")
  source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
} else {
  stop("analysis_type must be 'main' or 'epitope'")
}

# ---- Set working directory and file parameters ----
if (analysis_type == "main") {
  rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/")
  input_csv_name <- "bigHaploStatsDF_2"   # latest file starting with this is used
  fig_prefix <- "figures/"
  fig_file_prefix <- ""
} else {
  rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/epitopeAnalysis/")
  input_csv_name <- "bigHaploStatsDF_wEpitopes_2"   # latest file starting with this is used
  fig_prefix <- "../figures/"
  fig_file_prefix <- "epitope_"
}

setwd(rootDir)
dir.create(fig_prefix)
fig_start(paste0("09_summary_plots_", analysis_type))   # separate subfolder and pdf for main and epitope

# ---- Read input data ----
statsDFs <- dir()[grep(paste0("^", input_csv_name), dir())]
csv1 <- read.csv(statsDFs[which.max(as.Date(sub(".*_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(statsDFs))))])

# main: bigResultsDF_<date> from script1, epitope: bigResultsDF_wEpitopes_<date> from script6
resultPattern <- if(analysis_type == "main"){"^bigResultsDF_2"} else {"^bigResultsDF_wEpitopes_"}
resultDFs <- dir()[grep(resultPattern, dir())]
bigResults <- read.csv(paste0(resultDFs[which.max(as.Date(sub(".*_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(resultDFs))))]))
bigResults <- bigResults[!is.na(bigResults$subtype),]
csv2 <- bigResults %>% dplyr::rename(season=mySeasons)

# ---- Merge and filter ----
df <- merge(csv1, csv2, by=c("subtype", "threshold", "season"))

# Main analysis applies an additional threshold filter
if (analysis_type == "main") {
  df <- df %>% filter(as.numeric(threshold)>=0.05)
}

season_order <- c("2021", "2022", "2023", "2024", "2021.2022.2023.2024")

# Ensure 'season' is a factor with the desired order
df <- df %>%
  mutate(
    season = factor(season, levels = season_order),
    threshold = factor(threshold)  # Make threshold categorical
  )

df <- df[-which(df$season==2021 & df$subtype=="H1"),]

# ---- Generate plots ----
g1 <- plotFunction_1Y(df, df$season, df$sumPropStrains_inMich_noMich, "Proportion of records with \na haplotype match in Michigan")
g2 <- plotFunction_1Y(df, df$season, df$p90noMich, "Number of haplotypes \naccounting for 90% of strains")
g3 <- plotFunction_1Y(df, df$season, df$p50noMich, "Number of haplotypes \naccounting for 50% of strains")
g4 <- plotFunction_1Y(df, df$season, df$nhighFreqSites, "Number of highly variable sites \n(included in haplotype)")

names(df)[names(df)=="UMichEntropy"] <- "UOM Entropy"
names(df)[names(df)=="nonMichEntropy"] <- "Entropy outside UOM"

g5 <- plotFunction_2Y(df,  xVar = "season",  yVar1 = "UOM Entropy",
                      yVar2 = "Entropy outside UOM", yAxisLabel = "Entropy")
g6 <- plotFunction_2Y(df,  xVar = "season",  yVar1 = "ofTop50_nMissingInMich_noMich",
                      yVar2 = "ofTop90_nMissingInMich_noMich", yAxisLabel = "Top X missing in Mich")
g7 <- plotFunction_2Y(df, xVar = "season",  yVar1 = "p90noMich",
                      yVar2 = "p50noMich",
                      yAxisLabel = "Number of haplotypes \naccounting for X% of strains")

# ---- Save figures ----
save_fig(paste0(fig_prefix, "Extra_", fig_file_prefix, "PropOfStrains_wMichMatch.jpg"), g1, width=8)
save_fig(paste0(fig_prefix, "Extra_", fig_file_prefix, "NumberOfHaplo_p90.jpg"), g2, width=7 )
save_fig(paste0(fig_prefix, "Extra_", fig_file_prefix, "NumberOfHaplo_p50.jpg"), g3, width=7)
save_fig(paste0(fig_prefix, "Extra_", fig_file_prefix, "haplotype_length.jpg"), g4)
save_fig(paste0(fig_prefix, "Extra_", fig_file_prefix, "Entropy.jpg"), g5, width=7)
save_fig(paste0(fig_prefix, "Extra_", fig_file_prefix, "nMissingHaplo_inMich.jpg"), g6)
save_fig(paste0(fig_prefix, "Extra_", fig_file_prefix, "NumberofHaplo_p50_p90.jpg"), g7)

# ---- Additional haplotype length per threshold plot (main analysis only) ----
if (analysis_type == "main") {
  df <- read.csv("all_delays.csv")

  df2 <- df%>% select(firstUS_season, subtype, threshold, haplo_length) %>%
    distinct()

  library(ggplot2)

  p1 <- ggplot(df, aes(x = factor(threshold), y = haplo_length,
                       color = factor(firstUS_season),
                       shape = subtype)) +
    geom_point(size = 3) +
    labs(x = "Threshold",
         y = "Haplotype length",
         color = "Season",
         shape = "Subtype") +
    theme_minimal(base_size = 25)

  save_fig(paste0(fig_prefix, "Extra_haploLength_perThreshold.jpg"), p1)
}

fig_finish()
