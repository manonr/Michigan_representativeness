# ============================================================================
# plot_script4_plot_effects_downsampling.R
# Supplementary plots: downsampling effects. Bar plots and violin plots
# showing how downsampling Michigan sequences affects detection delay and
# haplotype coverage.
#
# Inputs: downsampled_haploStats_wReps_*.csv, all_delays.csv
# Outputs: figures/downsampling_*.jpg
#
# KNOWN ISSUES:
#   - Writes debug CSVs (test.csv, test2.csv, test3.csv) -- should be removed
#   - Plot p1 is created twice (first version overwritten by second)
#   - Commented-out code blocks (lines ~56-68)
# ============================================================================

#plot effect of downsampling

library(tidyverse)

#read original


rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/reps")
setwd(rootDir)
dir.create("../figures/")

nReps <- 10


resultDFs <- dir()[grep("downsampled_haploStats_wReps_", dir())]
ds_data <- read.csv(paste0(resultDFs[which.max(as.Date(sub("downsampled_haploStats_wReps_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(resultDFs))))]))
ds_data <- ds_data[!is.na(ds_data$subtype),]

delays <- read.csv(paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/all_delays.csv"))
delays <- delays %>% 
  select( -names(delays)[!names(delays) %in% names(ds_data)]  ) %>%
  filter(threshold %in% unique(ds_data$threshold))%>%   # atj have only run downsample reps at one threshold
  mutate(downsample=1, rep=1)

#names(all_data)[!names(all_data) %in% names(delays)]  

df <- rbind(ds_data, delays)

ds_order <- rev(unique(as.numeric(df$downsample)))





############################
# 1 plot the number/ prop of NAs per downsample
###########################

# Replace NA delays with a dummy high value, say 500, and create a flag
df <- df %>%
  mutate(
    delay_num = as.numeric(delay),
    delay_plot = ifelse(is.na(delay_num), 5000, delay_num),  # dummy y-value
    label = ifelse(is.na(delay_num), "Never observed in UOM", "Observed in UOM, same season")
  )
df$label[which(!is.na(df$firstMichSeason) & df$firstMichSeason != df$firstUS_season)] <- "Observed in UOM, next season"

# drop those where first state is michigan or delay <0
# drop H1 2021
df <- df %>%
  #filter(
  #  is.na(firstState) | firstState != "Michigan",
  #  is.na(delay) | delay > 0
  #) %>%
  filter( !(subtype=="H1" & season=="2021"))

# g2 <- plot_delay_vs_x(df, x_var = "downsample", x_label = "Downsample proportion", ylim=2000)
# g2
# ggsave(paste0("../figures/detectionDelay_byHaploProp.jpg"),g2, width = 4, height=4)


#ds_haploPropsMissing<- c()

#for(ds in ds_order){
# for each subtype, seaosn
#  print(ds)
#  for (rep in nReps)
#  ds_haploPropsMissing<- c(ds_haploPropsMissing, sum(df$haplo_prop[df$downsample==ds & df$detected==0])/sum(df$haplo_prop[df$downsample==ds])/nReps)
#}  



# If downsample should have a specific order (optional)
df <- df %>% mutate(downsample = factor(downsample, levels = ds_order))

prop_by_group <- df %>%
  filter(!is.na(haplo_prop), !is.na(detected)) %>%   # keep valid rows
 group_by(subtype, season, rep,downsample) %>%
  summarise(
    prop_detected = {
      num <- sum(haplo_prop * (detected == 1), na.rm = TRUE)
      den <- sum(haplo_prop, na.rm = TRUE)
      ifelse(den > 0, num / den, NA_real_)
    },
    total_haplo_prop = sum(haplo_prop, na.rm = TRUE),
    n_rows = dplyr::n(),
    .groups = "drop"
  )

prop_by_group

prop_by_ds <- df %>%
  filter(!is.na(haplo_prop), !is.na(detected)) %>%   # keep valid rows
  group_by(downsample) %>% #group_by(subtype, season, rep,downsample) %>%
  summarise(
    prop_detected = {
      num <- sum(haplo_prop * (detected == 1), na.rm = TRUE)
      den <- sum(haplo_prop, na.rm = TRUE)
      ifelse(den > 0, num / den, NA_real_)
    },
    total_haplo_prop = sum(haplo_prop, na.rm = TRUE),
    n_rows = dplyr::n(),
    .groups = "drop"
  )

prop_by_ds

write.csv(prop_by_group, "test.csv")
write.csv(prop_by_ds, "test2.csv")
write.csv(df, "test3.csv")

prop_by_ds_CI <- prop_by_group %>%
  group_by(downsample) %>%
  summarise(
    mean_prop_detected = mean(prop_detected, na.rm = TRUE),
    sd_prop_detected   = sd(prop_detected,   na.rm = TRUE),
    n                  = dplyr::n(),
    se                 = sd_prop_detected / sqrt(n),
    # 95% t-based CI
    ci_lower           = mean_prop_detected - qt(0.975, df = n - 1) * se,
    ci_upper           = mean_prop_detected + qt(0.975, df = n - 1) * se,
    .groups = "drop"
  )

prop_by_ds <- prop_by_ds %>%
  left_join(
    prop_by_ds_CI %>%
      select(downsample, ci_lower, ci_upper),
    by = "downsample"
  )

p1 <- ggplot(prop_by_ds, aes(downsample, prop_detected, fill = downsample)) +
  geom_col() +
  #facet_grid(subtype ~ season, scales = "free_x") +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = "Downsample", y = "Proportion of US records with a haplotype detected in Michigan") +
  theme_minimal() + theme(legend.position = "none")+
  scale_fill_brewer(palette = "Set2")
p1

ggsave("../figures/downsampling_propHaplosDeteted.jpg", p1, width=8, height=6)


library(ggplot2)
library(scales)

p1 <- ggplot() +
  # bar: mean per downsample (your original table)
  geom_col(
    data = prop_by_ds,
    aes(x = factor(downsample),
        y = prop_detected,   # or mean_prop_detected, depending on your column name
        fill = factor(downsample)),
    width = 0.7
  ) +
  # error bars: 95% CI from full table
  geom_errorbar(
    data = prop_by_ds,
    aes(x = factor(downsample),
        ymin = ci_lower,
        ymax = ci_upper),
    width = 0.2,
    linewidth = 0.4
  ) +
  # OPTIONAL: show the underlying season/subtype/rep values
  geom_point(
    data = prop_by_group,
    aes(x = factor(downsample),
        y = prop_detected),
    position = position_jitter(width = 0.05, height = 0),
    alpha = 0.3,
    size = 1
  ) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    x = "Downsample proportion",
    y = "Proportion of US isolates with a \nhaplotype detected in Michigan"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none"
  ) +
  scale_fill_brewer(palette = "Set2")+ 
  theme(text = element_text(size = 16))

p1

ggsave("../figures/downsampling_propHaplosDeteted.jpg", p1, width=8, height=6)


########
#2 mean delays
########





# Explicitly set factor levels in reverse order (so 1 → 0.05)
df <- df %>%
  mutate(downsample = factor(downsample, levels = ds_order))

# Compute means (ignore NAs)
means <- df %>%
  group_by(downsample) %>%
  summarise(mean_delay = mean(delay, na.rm = TRUE), .groups = "drop")

p2 <- ggplot(df, aes(x = downsample, y = delay, fill = downsample)) +
  geom_violin(trim = FALSE, color = "black", na.rm = TRUE) +
  geom_boxplot(width = 0.1, outlier.shape = NA, na.rm = TRUE, color = "black") +
  geom_text(
    data = means,
    aes(x = downsample, y = 1000, label = round(mean_delay, 1)),
    vjust = -0.8, size = 4, fontface = "bold", color = "black", inherit.aes = FALSE
  ) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    x = "Downsample proportion",
    y = "Delay to detection in Michigan",
    title = ""
  ) +
  theme_minimal(base_size = 16) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )

p2


ggsave("../figures/downsampling_meanDelays.jpg", p2, width=8, height=6)




p3 <- ggarrange(
  p1, p2,
  ncol = 1, nrow = 2,           # make sure it's explicitly 2 panels
  labels = c("A", "B"),
  font.label = list(size = 18,  # << bigger labels
                    face = "bold"),
  label.x = 0.02,
  label.y = 1
)
p3

ggsave("../figures/downsampling_figures.jpg", p3, width=7, height=11)

           
            
            
