# ============================================================================
# 03_fig3_michigan_delays_entropy.R
# Figure 3: Detection delays and entropy. Panel A: cumulative detection
# delay curves, Panel B: entropy comparison Michigan vs non-Michigan.
# Also produces supplementary delay figure.
#
# Inputs: all_delays.csv, bigResultsDF_*.csv
# Outputs: figures/Fig3_MichDelays_entropy.jpg, figures/FigSx_delayToMich.jpg
# ============================================================================

# Figure for Michigan delays
# main threshold 0.05

library(dplyr)
library(ggplot2)
library(ggpubr)
library(cowplot)

rootDir <- "/Users/manonragonnet/Library/CloudStorage/OneDrive-Personal/Projects/LauringLab/Representativeness/haplo_stats4"
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("03_fig3_michigan_delays_entropy")

setwd(rootDir)
dir.create("figures/")
csv <- read.csv("all_delays.csv")

############ Figure 3



cum_df <- csv %>%
  filter(threshold == 0.05) %>%        # focus on threshold 0.05 (main)
  filter(!is.na(delay)) %>%           # ignore rows with missing delay
  group_by(season, subtype) %>%
  arrange(delay, .by_group = TRUE) %>% 
  mutate(
    cum_haplo_prop = cumsum(haplo_prop)  # cumulative haplotype proportion
  ) %>%
  ungroup()


g1 <- ggplot(
  cum_df,
  aes(x = delay,
      y = cum_haplo_prop,
      colour = factor(season),
      linetype = subtype,
      group = interaction(season, subtype))
) +
  geom_line(linewidth = 1) +          # or use geom_step() if you prefer steps
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = "Delay to detection in Michigan (days)",
    y = "Cumulative proportion of \nisolates covered",
    colour = "Season",
    linetype = "Subtype"
  ) +
  # ---- Reference lines ----
geom_hline(yintercept = 0.9,
           linetype = "dashed",
           colour = "grey50",
           linewidth = 0.6,
           alpha = 0.6) +
  geom_vline(xintercept = 365,
             linetype = "dashed",
             colour = "grey50",
             linewidth = 0.6,
             alpha = 0.6) +
  geom_vline(xintercept = 0,           # negative delays: Michigan detected the haplotype first
             linetype = "dotted",
             colour = "grey50",
             linewidth = 0.6) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    panel.grid.minor = element_blank()
  )
g1

#save_fig("figures/Fig3.jpg", g1,width = 5, height=4)



### Part B of Fig 3

rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/")
setwd(rootDir)

#csv1 <- read.csv("bigHaploStatsDF_wEpitopes_2025-10-02.csv")
resultDFs <- dir()[grep("bigResultsDF", dir())]
bigResults <- read.csv(paste0(resultDFs[which.max(as.Date(sub("bigResultsDF_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(resultDFs))))]))
bigResults <- bigResults[!is.na(bigResults$subtype),]
csv2 <- bigResults %>% dplyr::rename(season=mySeasons)

df <- csv2[csv2$threshold>0.01,]#merge(csv1, csv2, by=c("subtype", "threshold", "season"))
df <- df[-which(df$season==2021 & df$subtype=="H1"),]
season_order <- c("2021", "2022", "2023", "2024", "2021.2022.2023.2024")

# Ensure 'season' is a factor with the desired order
df <- df %>%
  mutate(
    season = factor(season, levels = season_order),
    threshold = factor(threshold)  # Make threshold categorical
  )






names(df)[names(df)=="UMichEntropy"] <- "Michigan"
names(df)[names(df)=="nonMichEntropy"] <- "Not Michigan"

g5 <- plotFunction_2Y(df,  xVar = "season",  yVar1 = "Michigan",
                      yVar2 = "Not Michigan", yAxisLabel = "Entropy")+ theme_bw()
g5 <- g5+  guides(
  color = guide_legend(title = "Mutation threshold"),
  shape = guide_legend(title = "Sequences used"))
# the pooled season is labelled 2021-2024 by plotFunction_2Y, relabel to match figure 2
g5 <- g5 + scale_x_discrete(labels = c("2021-2024" = "2021/2-2024*"))
g5





shared_theme <- theme(
  axis.title.x = element_text(size = 18),
  axis.title.y = element_text(size = 18),
  axis.text.x  = element_text(size = 14),
  axis.text.y  = element_text(size = 14),
  strip.text   = element_text(size = 18),   # facet strip titles
  legend.position = "top",
  legend.title.position = "top"  
)
legend_text_size <- 18
legend_rows <- 3


p1 <- g1+ shared_theme
p2 <- g5+ shared_theme

### 1. Format legends before extraction
p1_leg <- p1 +
  theme(
    legend.position = "top",
    legend.text = element_text(size = legend_text_size),
    legend.title = element_text(size = legend_text_size)
  ) +
  guides(
    color = guide_legend(nrow = legend_rows, byrow = TRUE),
    shape = guide_legend(nrow = legend_rows, byrow = TRUE)
  )

p2_leg <- p2 +
  theme(
    legend.position = "top",
    legend.text = element_text(size = legend_text_size),
    legend.title = element_text(size = legend_text_size)
  ) +
  guides(
    color = guide_legend(title = "Mutation threshold", nrow = legend_rows, byrow = TRUE),
    shape = guide_legend(title = "Sequences used", nrow = legend_rows, byrow = TRUE))
    #color = guide_legend(nrow = legend_rows, byrow = TRUE),
    #shape = guide_legend(nrow = legend_rows, byrow = TRUE)


### 2. Extract legends
leg1 <- cowplot::get_legend(p1_leg)
leg2 <- cowplot::get_legend(p2_leg)

### 3. Remove legends from plots
p1_noleg <- p1 + theme(legend.position = "none")
p2_noleg <- p2 + theme(legend.position = "none")

### 4. Legend row
legend_row_labeled <- ggarrange(
  as_ggplot(leg1),
  as_ggplot(leg2),
  ncol = 2,
  widths = c(1, 1),
  labels = c("A", "B"),
  label.x = 0,
  label.y = 1,
  hjust = -0.2,
  vjust = 1.2,
  font.label = list(size = 18, face = "bold")
)

### 5. Plots in 2 columns
plot_grid_2col <- ggarrange(
  p1_noleg,
  p2_noleg,
  ncol = 2,
  widths = c(1, 0.9)  # Equal widths with automatic spacing
)


### 6. Final figure
final_fig <- ggarrange(
  legend_row_labeled,
  plot_grid_2col,
  ncol = 1,
  heights = c(1.4, 5),
  align = "hv"
)

print(final_fig)

save_fig("figures/Fig3_MichDelays_entropy.jpg", final_fig, width = 10, height=6)

## poster




#### Supl Fig - Fig 3A extended to all thresholds


cum_df_all <- csv %>%
  filter(!is.na(delay)) %>%
  group_by(threshold, season, subtype) %>%
  arrange(delay, .by_group = TRUE) %>%
  mutate(cum_haplo_prop = cumsum(haplo_prop)) %>%
  ungroup()

g2 <- ggplot(
  cum_df_all,
  aes(x = delay,
      y = cum_haplo_prop,
      colour = factor(season),
      linetype = subtype,
      group = interaction(season, subtype))
) +
  geom_line(linewidth = 1) +
  
  # Reference lines
  geom_hline(yintercept = 0.9,
             linetype = "dashed",
             colour = "grey50",
             linewidth = 0.6,
             alpha = 0.6) +
  geom_vline(xintercept = 365,
             linetype = "dashed",
             colour = "grey50",
             linewidth = 0.6,
             alpha = 0.6) +
  
  # Ensure consistent axes across all facets
  scale_y_continuous(
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_x_continuous(
    limits = c(min(0, floor(min(cum_df_all$delay)/100)*100), 1000),   # negative delays are shown
    expand = expansion(mult = 0)
  ) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50", linewidth = 0.6) +
  
  facet_wrap(~ threshold, ncol = 3, scales = "fixed") +
  
  labs(
    x = "Delay to detection in Michigan (days)",
    y = "Cumulative proportion of isolates covered",
    colour = "Season",
    linetype = "Subtype"
  ) +
  
  theme_bw() +
  theme(
    text = element_text(size = 14),
    panel.grid.minor = element_blank()
  )

g2

save_fig("figures/FigSx_delayToMich.jpg", g2,width = 10, height=6)


# poster
gp <- g1 + theme_minimal(base_size = 18)
gp
save_fig("figures/Fig3_MichDelays_entropy_poster.jpg", gp, width = 7, height=5)

fig_finish()
