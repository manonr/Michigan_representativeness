# ============================================================================
# additional_plots.R
# Additional plots that are not (yet) part of the manuscript figures.
#
# Plots:
#   1. haplotype frequency distribution at every mutation threshold (rank vs frequency, one line per threshold)
#   2. frequency distribution of unique sequences (all sites), whole dataset
#
# Inputs: haploDF_noMich_<subtype>_<threshold>_<season>.csv (from script1, Michigan excluded from the comparator)
#         thresholds that script1 did not run (0.001) are computed here with the same functions and saved in extra_thresholds/
#         (this needs the ALLmuts.rds files in haplo_stats3)
# Outputs: figures/Extra_haplotypeDistribution_thresholds.jpg/pdf, figures/Extra_uniqueSequenceDistribution.jpg/pdf
# ============================================================================

library(ggplot2)
library(dplyr)

source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("additional_plots")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")

setwd("/Users/manonragonnet/Library/CloudStorage/OneDrive-Personal/Projects/LauringLab/Representativeness/haplo_stats4")
dir.create("figures/")


##################
# 1. haplotype distribution at all thresholds
##################

subtypes <- c("H1", "H3")
thresholds <- c(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.15, 0.2)
mySeasons <- c("2021", "2022", "2023", "2024", "2021.2022.2023.2024")   # last = pooled (H1 pooled excludes 2021)
rankLog <- T   # T = log10 x axis (haplotype rank). y is not logged

# thresholds that were not run in script1: compute the haplotypes here (same steps as script1) and save them in extra_thresholds/
dir.create("extra_thresholds/")
for(subtype in subtypes){
  bigMutDF <- NULL
  for(threshold in thresholds){
    for(mySeason in mySeasons){
      runName <- paste(subtype, threshold, mySeason, sep = "_")
      f <- paste0("haploDF_noMich_", runName, ".csv")
      f2 <- paste0("extra_thresholds/haploDF_noMich_", runName, ".csv")
      if(!file.exists(f) & !file.exists(f2)){
        if(is.null(bigMutDF)){   # read once per subtype
          bigMutDF <- readRDS(paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats3/", subtype, "_ALLmuts.rds"))
          siteFreqs <- compute_siteFreqs(bigMutDF)
        }
        seasonsUsed <- strsplit(mySeason, "\\.")[[1]]
        # H1 2021 only has 82 sequences, so it is left out of the pooled H1 seasons (as in script1)
        if(subtype == "H1" & length(seasonsUsed) > 1){seasonsUsed <- seasonsUsed[seasonsUsed != "2021"]}
        seasonMutDF <- bigMutDF %>% filter(season %in% seasonsUsed)
        seasonMutDF2 <- create_mut_df(seasonMutDF, threshold = threshold, mySeason = seasonsUsed, siteFreqs = siteFreqs)
        if(!is.null(seasonMutDF2)){
          write.csv(haploOrder(seasonMutDF2, inclMich = F), f2, row.names = F)
        }
      }
    }
  }
}

distDF <- data.frame()
for(subtype in subtypes){
  for(threshold in thresholds){
    for(mySeason in mySeasons){
      f <- paste0("haploDF_noMich_", subtype, "_", threshold, "_", mySeason, ".csv")
      if(!file.exists(f)){f <- paste0("extra_thresholds/", f)}   # thresholds computed above
      if(file.exists(f)){
        d <- read.csv(f)
        distDF <- rbind(distDF, data.frame(subtype = subtype, threshold = threshold, season = mySeason,
                                           rank = d$frequency_order, haplo_prop = d$haplo_prop))
      }
    }
  }
}

# labels
distDF$season <- factor(distDF$season, levels = mySeasons,
                        labels = c("2021", "2022", "2023", "2024", "2021/2-2024*"))
distDF$threshold <- factor(distDF$threshold, levels = thresholds)

g1 <- ggplot(distDF, aes(x = rank, y = haplo_prop, colour = threshold)) +
  geom_line(linewidth = 0.8) +
  facet_grid(rows = vars(subtype), cols = vars(season), scales = "free_y") +
  scale_colour_viridis_d(name = "Mutation\nthreshold") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Haplotype rank (most common = 1)", y = "Haplotype frequency") +
  theme_minimal(base_size = 14) +
  theme(strip.text = element_text(face = "bold"))

if(rankLog){
  g1 <- g1 + scale_x_log10()
}
g1

save_fig("figures/Extra_haplotypeDistribution_thresholds.jpg", g1, width = 14, height = 6)


##################
# 2. frequency distribution of unique sequences (all sites), full dataset in one go
##################

comparatorOnly <- T   # T = drop UOM and Michigan sequences (national comparator), F = all sequences

uniqDF <- data.frame()
for(subtype in subtypes){
  bigMutDF <- readRDS(paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats3/", subtype, "_ALLmuts.rds"))
  if(comparatorOnly){
    bigMutDF <- bigMutDF[is_comparator(bigMutDF),]
  }
  # unique sequences = unique full amino acid sequences (aa column), so all sites are used
  seqCounts <- sort(table(bigMutDF$aa), decreasing = T)
  cat("[additional_plots] ", subtype, " | sequences:", nrow(bigMutDF), "| unique sequences:", length(seqCounts),
      "| seen once:", sum(seqCounts == 1), "| most common:", round(max(seqCounts)/sum(seqCounts), 3), "\n")
  uniqDF <- rbind(uniqDF, data.frame(subtype = subtype, rank = 1:length(seqCounts),
                                     freq = as.numeric(seqCounts) / sum(seqCounts)))
}

g2 <- ggplot(uniqDF, aes(x = rank, y = freq, colour = subtype)) +
  geom_line(linewidth = 0.8) +
  scale_colour_brewer(palette = "Set2", name = "Subtype") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Unique sequence rank (most common = 1)", y = "Frequency of the unique sequence") +
  theme_minimal(base_size = 14)

if(rankLog){
  g2 <- g2 + scale_x_log10()
}
g2

save_fig("figures/Extra_uniqueSequenceDistribution.jpg", g2, width = 8, height = 5)

fig_finish()
