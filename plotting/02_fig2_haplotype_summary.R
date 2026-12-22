# ============================================================================
# 02_fig2_haplotype_summary.R
# Figure 2: Haplotype summary composite. 4-panel figure: haplotype length
# vs threshold, example cumulative proportion curve, p50 and p90 haplotype
# counts by season.
#
# Inputs: bigHaploStatsDF_*.csv, bigResultsDF_*.csv, all_delays.csv (all in haplo_stats4)
# Outputs: haplo_stats4/figures/Fig2_haplotypeSummary.jpg
#
# ============================================================================

# Figure 2 manuscript. compositve figure.


# read files and edit 


rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/")
setwd(rootDir)
dir.create("figures/")

source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("02_fig2_haplotype_summary")

# latest bigHaploStatsDF
statsDFs <- dir()[grep("bigHaploStatsDF_2", dir())]
csv1 <- read.csv(paste0(statsDFs[which.max(as.Date(sub("bigHaploStatsDF_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(statsDFs))))]))


resultDFs <- dir()[grep("bigResultsDF_", dir())]
bigResults <- read.csv(paste0(resultDFs[which.max(as.Date(sub("bigResultsDF_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(resultDFs))))]))
bigResults <- bigResults[!is.na(bigResults$subtype),]
csv2 <- bigResults %>% dplyr::rename(season=mySeasons)


df <- merge(csv1, csv2, by=c("subtype", "threshold", "season"))%>%
  filter(as.numeric(threshold)>=0.05)
df$season[df$season=="2021.2022.2023.2024"] <- "2021/2-2024*"
season_order <- c("2021", "2022", "2023", "2024", "2021/2-2024*")

# Ensure 'season' is a factor with the desired order
df <- df %>%
  mutate(
    season = factor(season, levels = season_order),
    threshold = factor(threshold)  # Make threshold categorical
  ) 


df <- df[-which(df$season==2021 & df$subtype=="H1"),]



df2 <- read.csv("all_delays.csv")   # was bigTable_forStatAnalysis.csv, now written by script4



#2A

epitope_points <- data.frame(
  threshold = "epitopes",   # new x-label
  haplo_length = c(121, 25), # y values
  firstUS_season = NA,       # optional (keeps color neutral)
  subtype = c("H3", "H1")    # for shape mapping
)

p1 <- ggplot(df2, aes(x = factor(threshold), y = haplo_length,
                     color = factor(firstUS_season),
                     shape = subtype)) +
  geom_point(size = 3) +
  labs(x = "Mutation threshold",  y = "Haplotype length",color = "Season",shape = "Subtype") +
 theme_minimal(base_size = 12)+
  scale_y_log10(breaks = c(1, 5, 10, 20, 50, 100, 200))+
  theme(legend.position = "bottom")+
  guides(color = guide_legend(nrow = 2, ncol=2))+
  theme(    axis.text.x = element_text(angle = 45, hjust = 1)  )
p1 <- p1 + geom_point(data = epitope_points, size = 2, color = "black") +
  # ensure the new label appears to the right of the others
  scale_x_discrete(limits = c(sort(unique(df2$threshold)), "epitopes"))
p1<- p1+ guides(
    color = guide_legend(
      nrow = 2,        # 4 seasons → 2 rows, 2 per row
      byrow = TRUE
    ),
    shape = guide_legend(
      ncol = 1         # 2 subtypes → 1 column → 1 per row
      # or nrow = 2 would also work
    )
  )
p1
#2B

exampleThreshold <- 0.05   # main threshold (was 0.1)
data <- df2%>%filter(subtype=="H3", USseason_dominant==2024, threshold==exampleThreshold) %>%
  distinct()
data$order <- 1:nrow(data)
# number of haplotypes needed to reach 50% and 90% of isolates (were typed in by hand)
x50 <- which(data$Cumulative_proportion>=0.5)[1]
x90 <- which(data$Cumulative_proportion>=0.9)[1]
p2<- ggplot(data, aes(x = order, y = Cumulative_proportion)) +
  geom_line() +
  labs(x = "Unique haplotypes \n(in order of frequency)",
       y = "Proportion of isolates \nrepresented by each haplotype")+
  geom_segment(aes(x = 0, y = 0.5, xend = x50, yend = 0.5),
               linetype = "dashed", color = "darkred") +
  geom_segment(aes(x = x50, y = 0.5, xend = x50, yend = 0),
               arrow = arrow(length = unit(0.15, "cm")),
               color = "darkred") +
  
  # For y = 0.9, x = 10
  geom_segment(aes(x = 0, y = 0.9, xend = x90, yend = 0.9),
               linetype = "dashed", color = "darkred") +
  geom_segment(aes(x = x90, y = 0.9, xend = x90, yend = 0),
               arrow = arrow(length = unit(0.15, "cm")),
               color = "darkred") +
 theme_minimal(base_size = 12)+
  annotate("text",   x = max(data$order) * 0.95,   # near right edge
           y = min(data$Cumulative_proportion) * 1.05,   # near bottom edge
                 label = paste0("Subtype: H3\nSeason: 2024\nMutation threshold: ", exampleThreshold),
               hjust = 1, vjust = 0,   # align to bottom-right
              size = 3, color = "gray20")
p2
#2C

df
g1 <- plotFunction_1Y(df, season, p50noMich, "Number of haplotypes accounting for 50% of isolates") +
 theme_minimal(base_size = 12)+
  theme(    axis.text.x = element_text(angle = 45, hjust = 1)  )

#2D
g2 <- plotFunction_1Y(df, season, p90noMich, "Number of haplotypes accounting for 90% of isolates")+
 theme_minimal(base_size = 12)+
  theme(    axis.text.x = element_text(angle = 45, hjust = 1)  )

g1_nolegend <- g1 + theme(legend.position = "none")
g2_nolegend <- g2 + theme(legend.position = "none")

# Extract legend from one of them
shared_legend <- cowplot::get_legend(
  g1 + theme(legend.position = "bottom",
             legend.justification = "center",
             legend.text = element_text(size = 13))
)

# --- arrange plots in 2 columns, legend below ---
g12<- cowplot::plot_grid(
  cowplot::plot_grid(g1_nolegend, g2_nolegend, ncol = 2, align = "v"),
  shared_legend,
  ncol = 1,
  rel_heights = c(1, 0.1)  # adjust spacing between plots and legend
)


library("cowplot") 


Fig2 <- ggdraw() +
  draw_plot(p1, x = 0, y = .42, width = .40, height = .56) +  # Increased width from .35 to .40
  draw_plot(p2, x = 0, y = 0, width = .40, height = .4) +     # Increased width from .35 to .40
  draw_plot(g12, x = 0.40, y = 0, width = 0.60, height = 1) + # Adjusted x and width accordingly
  draw_plot_label(label = c("A", "B", "C", "D"), size = 15,
                  x = c(0, 0, 0.42, 0.71), y = c(1, 0.45, 1, 1))


save_fig("figures/Fig2_haplotypeSummary.jpg", Fig2, width = 11, height=6)   # a little wider than before so the legend is not cut off


# poster version
df2 <- df%>%filter(subtype=="H3")
g3 <- plotFunction_1Y(df2, season, p50noMich,
                      "Number of haplotypes \naccounting for 50% of isolates") +
  theme_minimal(base_size = 12) +
  theme(   axis.text.x = element_text(angle = 45, hjust = 1 )) +
  scale_shape_manual(values = 17) +  # all mapped shapes → triangles
  guides(shape = "none", colour = guide_legend(ncol = 2))  
        
g3

Fig2p <- ggdraw() +
  draw_plot(p1, x = 0, y = 0, width = .35, height = 1) +
  draw_plot(p2, x = 0.37, y = 0, width = .35, height = 1) +
  draw_plot(g3, x = 0.68, y = 0, width = .35, height = 1) +
  draw_plot_label(label = c("A", "B", "C"), size = 15,
                  x = c(0, 0.37, 0.68), y = c(1,1,  1))
Fig2p

library(patchwork)

Fig2p <- (p1 + p2 + g3) +
  plot_layout(ncol = 3, widths = c(0.35, 0.35, 0.35), guides = "collect") &
  theme(legend.position = "right")

Fig2p

save_fig("figures/Fig2_haplotypeSummary_poster.jpg", Fig2p, width = 13, height=4.5)

fig_finish()
