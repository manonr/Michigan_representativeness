# ============================================================================
# 08_forest_plots_regression.R
# Forest plots (not one of the numbered manuscript figures). 2-panel forest plot of regression coefficients:
# odds ratios (logistic) and beta estimates (linear).
#
# Inputs: final_model*.rds
# Outputs: figures/Extra_forestPlots_regression.jpg
# Dependencies: plot_functions.R
# ============================================================================

library(broom)
library(dplyr)
library(ggplot2)

setwd("/Users/manonragonnet/Library/CloudStorage/OneDrive-Personal/Projects/LauringLab/Representativeness/haplo_stats4/detectionDelay_regModels/")   # models saved by script4
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("08_forest_plots_regression")


#panel A
final_modelB1 <- readRDS("final_modelB1_t0.05.rds")

x_min_main <- 0.1
x_max_main <- 10

coef_df <- final_modelB1 %>%
  tidy(conf.int = TRUE, exponentiate = TRUE) %>%   # ORs + 95% CI
  filter(
    term != "(Intercept)",
    p.value < 0.05,                     # only significant
    abs(estimate - 1) > 0.01            # drop OR in (0.99, 1.01)
  ) %>%
  mutate(
    # values used for plotting (truncate to [x_min_main, x_max_main])
    estimate_plot  = pmin(pmax(estimate,  x_min_main), x_max_main),
    conf.low_plot  = pmax(conf.low,  x_min_main),
    conf.high_plot = pmin(conf.high, x_max_main),
    is_truncated   = estimate > x_max_main
  )



coef_df$term <- c("Season", "Epidemic \nproportion", "Haplotype \npropotion", "Distance to \nMichigan")

# position for the axis break symbol: at OR = 10, slightly below the lowest term
break_pos <- data.frame(
  x = x_max_main-3,
  y = coef_df$term[4]  # bottom term on the plot
)

FP1 <- ggplot(coef_df, aes(x = estimate_plot, y = term)) +
  # CI bars (clipped to plotting range)
  geom_pointrange(aes(xmin = conf.low_plot, xmax = conf.high_plot)) +
  
  # reference line at OR = 1
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey60") +
  
  # log scale on x
  scale_x_log10(
    limits = c(x_min_main, x_max_main),
    breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10),
    labels = c("0.1", "0.2", "0.5", "1", "2", "5", "")
  ) +
  
  # triangle marker at the right edge for truncated predictors
  geom_point(
    data = subset(coef_df, is_truncated),
    aes(x = x_max_main, y = term),
    shape = 62,     # triangle pointing right
    size  = 3,
    inherit.aes = FALSE
  ) +
  
  # text label at the right edge, using the *true* OR
  geom_text(
    data = subset(coef_df, is_truncated),
    aes(
      x = x_max_main,
      y = term,
      label = paste0("OR ≈ ", format(estimate, digits = 2, scientific = TRUE))
    ),
    hjust = 0.9,   # push text a bit to the right of x_max_main
    vjust = -1,
    size = 3,
    inherit.aes = FALSE
  ) +
  
  # allow text to extend beyond panel on the right
  coord_cartesian(xlim = c(x_min_main, x_max_main), clip = "off") +
  
  theme_bw() +
  theme(
    text = element_text(size = 13),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 50, 5.5, 5.5, "pt"),  # extra right margin for labels
    panel.border      = element_blank(),
    panel.background   = element_blank(),
    plot.background    = element_blank()
  ) +
  labs(
    x = "Odds Ratio",
    y = NULL
  )+geom_text(    data = break_pos,    aes(x = x, y = y),   label = "//",   vjust = 4,   # push it down towards the x-axis
    size = 3.5,
    inherit.aes = FALSE
  )

FP1

############
#fig 1B
final_model1C <- readRDS("final_model1C_t0.05.rds")
coef_df <- make_lm_coef_df(final_model1C)

# 3. Make forest plot, dropping CIs that cross 0
p <- forest_plot_signedlog(
  coef_df,
  drop_small   = T,      # or TRUE if you want
  small_thresh = 0.5,
  drop_nonsig  = TRUE,
  title = NULL
)
p

pretty_labs <- c(
  "EPIDEMIC_PROP"    = "Epidemic \nproportion",
  "haplo_prop"       = "Haplotype \nproportion",
  "seasonal_entropy" = "Seasonal \nentropy"
)

p_pretty <- p + scale_y_discrete(labels = pretty_labs)

p_pretty

###### final fig

library(ggpubr)

# ---- 1. Make both plots have identical theme settings ----
base_font_size <- 12

p1_aligned <- FP1 +
  theme(
    plot.title    = element_text(size = base_font_size + 2),
    axis.title.x  = element_text(size = base_font_size),
    axis.title.y  = element_text(size = base_font_size),
    axis.text.x   = element_text(size = base_font_size-4),
    axis.text.y   = element_text(size = base_font_size),
    legend.text   = element_text(size = base_font_size),
    legend.title  = element_text(size = base_font_size)
  )

p2_aligned <- p_pretty +
  theme(
    plot.title    = element_text(size = base_font_size + 2),
    axis.title.x  = element_text(size = base_font_size),
    axis.title.y  = element_text(size = base_font_size),
    axis.text.x   = element_text(size = base_font_size-4),
    axis.text.y   = element_text(size = base_font_size),
    legend.text   = element_text(size = base_font_size),
    legend.title  = element_text(size = base_font_size)
  )

# ---- 2. Arrange with labels A, B above the plots ----

final_fig <- ggarrange(
  p1_aligned, p2_aligned,
  ncol = 2,
  labels = c("A", "B"),
  label.x = 0,       # left align labels
  label.y = 1,       # top align labels
  hjust = -0.1,      # small horizontal jiggle left
  vjust = 1.5,       # push labels up above the plot area
  font.label = list(size = base_font_size + 4, face = "bold")
)

final_fig



save_fig("../figures/Extra_forestPlots_regression.jpg", final_fig, width = 7, height = 3)

fig_finish()
