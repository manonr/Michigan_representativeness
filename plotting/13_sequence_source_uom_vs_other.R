# ============================================================================
# 13_sequence_source_uom_vs_other.R
# Supplementary plot: stacked bar chart of UOM vs non-UOM sequences by
# subtype and season.
#
# Inputs: bigResultsDF_*.csv
# Outputs: figures/Extra_seq_bySub_bySeason_bySource.jpg
#
# KNOWN ISSUES:
#   - [FIXED] the pooled season label did not match, so the pooled bars were dropped
# ============================================================================

# plot sequences from mich non Mich by subype by year and overall
library(ggplot2)
library(dplyr)
library(tidyr)



# detecting delays requires runnign all sequenecs with all haplotype definitions, then updatign the delay table
rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/")
setwd(rootDir)
dir.create("haplo_stats4/figures/")


source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("13_sequence_source_uom_vs_other")



resultDFs <- dir("haplo_stats4")[grep("^bigResultsDF_2", dir("haplo_stats4"))]
bigResults <- read.csv(paste0("haplo_stats4/",resultDFs[which.max(as.Date(sub("bigResultsDF_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(resultDFs))))]))
bigResults <- bigResults[!is.na(bigResults$subtype),]


df <- bigResults %>% select(subtype,mySeasons, nSeq, nMichSeq) %>%unique()%>%mutate(nonMichSeq = nSeq-nMichSeq)


# Custom order and relabel
season_order <- c("2021", "2022", "2023", "2024", "2021.2022.2023.2024")   # [FIXED] was 2021-2022-2023-2024, which dropped the pooled bars
season_labels <- c("2021", "2022", "2023", "2024", "All seasons")
df$mySeasons <- factor(df$mySeasons, levels = season_order)

# Long format
df_long <- df %>%
  pivot_longer(cols = c(nMichSeq, nonMichSeq),
               names_to = "group",
               values_to = "count")

# Plot: clustered by subtype within each season, stacked by group
g1 <- ggplot(df_long, aes(x = mySeasons, y = count, fill = group)) +
  geom_bar(stat = "identity", position = position_stack(), width = 0.6) +
  facet_wrap(~subtype, nrow = 1) +  # Optional: remove if you want true side-by-side
  scale_x_discrete(labels = season_labels) +
  scale_fill_manual(values = c("nMichSeq" = "steelblue", "nonMichSeq" = "gray70"),
                    labels = c("UOM", "Non-UOM")) +
  labs(x = "Season", y = "Number of Sequences", fill = "") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_fig("haplo_stats4/figures/Extra_seq_bySub_bySeason_bySource.jpg" ,g1)

fig_finish()
