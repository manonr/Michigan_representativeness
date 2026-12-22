# ============================================================================
# 06_figS1_detection_delay_michigan.R
# Supplementary Figure S1: Detection delay scatter plot. Delay vs haplotype
# proportion at threshold 0.05, colored by season.
#
# Inputs: all_delays.csv
# Outputs: figures/FigS1_delayToMich.jpg
# ============================================================================
library(ggplot2)
library(dplyr)
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("06_figS1_detection_delay_michigan")

rootDir <- "/Users/manonragonnet/Library/CloudStorage/OneDrive-Personal/Projects/LauringLab/Representativeness/haplo_stats4"
setwd(rootDir)
dir.create("figures/")
csv <- read.csv("all_delays.csv")

######## Delay to detection in Michigan based on haplo prop
csv2 <- csv %>% filter(threshold==0.05)%>%
  dplyr::mutate(Season=season, Subtype=subtype)


csv2 <- csv2 %>%
  mutate(delay_plot = ifelse(is.na(delay), 1500, delay))
csv2$Season <- as.factor(csv2$Season)

g1 <- ggplot(csv2, aes(x = haplo_prop,
                       y = delay_plot,
                       colour = Season,
                       shape = Subtype)) +
  geom_point(size = 2) +
  
  scale_y_continuous(
    breaks = c(-500, 0, 500, 1000, 1500),
    labels = c("-500", "0", "500", "1000", "Not detected")
  ) +
  xlim(0, 0.6)+
  
  # Expand limits so the label fits
  expand_limits(x = max(csv$haplo_prop, na.rm = TRUE) * 1.05) +
  
  theme_bw() +
  theme(
    text = element_text(size = 14),
    panel.grid.minor = element_blank()
  ) +
  labs(y = "Delay to detection in Michigan", 
       x= "Haplotype proportion")+
  geom_hline(yintercept = 365, linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey60")

g1 

save_fig("figures/FigS1_delayToMich.jpg", g1, width = 6, height = 4)

fig_finish()
