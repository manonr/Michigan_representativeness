# ============================================================================
# plot_fig1_script1_general_plots.R
# Figure 1: Sequence overview plots. Bar charts of UOM vs non-UOM sequence
# counts and nested pie charts of state-level distributions per
# subtype/season.
#
# Inputs: HA.*_nextstrain.epi.tsv
# Outputs: figures/fig1_*.jpg
#
# KNOWN ISSUES:
#   - Lines ~24-60: large blocks of commented-out code (old approaches)
#   - Duplicate library() calls for dplyr, ggplot2, ggforce, scales
# ============================================================================

# looking at US data

library(lubridate)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(ggforce)
library(scales)
library(dplyr)
library(ggplot2)
library(ggforce)
library(scales)
library(ggpattern)
library(ggnewscale)


setwd("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/")
dir.create("haplo_stats4/figures/")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")

h1csv <- read.csv("raw_data_Oct1/HA.H1_nextstrain.epi.tsv", sep="\t")

h3csv <- read.csv("raw_data_Oct1/HA.H3_nextstrain.epi.tsv", sep="\t")

#state <- unlist(lapply(h1csv$Isolate_Name, function(x) {
#  strsplit(x, "/")[[1]][2]}))
#state[which(state=="Los Angeles County")] <- "California"
#state[which(state=="Hawaii-TAMC")] <- "Hawaii"
#state[which(state=="DE")] <- "Delaware"
#state[which(state=="New York City")] <- "New York"
#state[which(state=="USA")] <- NA
#state[which(state=="Human")] <- NA


#
#df <- as.data.frame(table(state)[table(state)>200])
#df
#pie(df$Freq, labels = df$state)


#h1table <- as.data.frame(table(h1csv$season, h1csv$location))
#h3table <- as.data.frame(table(h3csv$season, h3csv$location))
#names(h1table) <- names(h3table) <- c("season","state","Freq")
#h1table$subtype <- "H1"; h3table$subtype <- "H3"
#df <- rbind(h1table, h3table)



# g1 <- ggplot(df, aes(x = season, y = Freq, fill = subtype)) +
#   geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.6) +
#   scale_fill_manual(values = c("H1" = "steelblue", "H3" = "darkorange")) +
#   labs(
#     x = "Season",
#     y = "Subtyped cases (fluview)",
#     fill = "Virus"
#   ) +
#   theme_minimal()
# 
# g1
# 
# ggsave("H3_H1_cases_US_2021-2024.jpg", g1)



h1csv$subtype <- "H1"; h3csv$subtype <- "H3"
flu_us <- rbind(h1csv, h3csv)

flu_us$season <- unlist(lapply(as.Date(flu_us$date), function(x) {season_from_single_date(x)}))
flu_us$UMich <- gsub("notUOM", "Not UOM", flu_us$UMich)
flu_us$UMich <- gsub("UMich", "UOM", flu_us$UMich)

# Ensure columns are factors for proper ordering
df <- flu_us %>%
  mutate(
    season = factor(season, levels = 2021:2024),
    subtype = factor(subtype, levels = c("H1", "H3")),
    UMich = factor(UMich, levels = c("UOM", "Not UOM"))
  )

# Count combinations
df_counts <- df %>%
  dplyr::count(season, subtype, UMich)

df_counts$n <- as.numeric(df_counts$n)

df_counts$season <- as.character(df_counts$season)

df_counts[nrow(df_counts)+1,] <- c("2021-2024", "H1", "UOM", sum(as.numeric(df_counts$n)[df_counts$subtype=="H1" & df_counts$UMich=="UOM"]))
df_counts[nrow(df_counts)+1,] <- c("2021-2024", "H1", "Not UOM", sum(as.numeric(df_counts$n)[df_counts$subtype=="H1" & df_counts$UMich=="Not UOM"]))
df_counts[nrow(df_counts)+1,] <- c("2021-2024", "H3", "UOM", sum(as.numeric(df_counts$n)[df_counts$subtype=="H3" & df_counts$UMich=="UOM"]))
df_counts[nrow(df_counts)+1,] <- c("2021-2024", "H3", "Not UOM", sum(as.numeric(df_counts$n)[df_counts$subtype=="H3" & df_counts$UMich=="Not UOM"]))

df_counts$season <- factor(
  df_counts$season,
  levels = c("2021", "2022", "2023", "2024", "2021-2024")  # desired order
)

g1 <-  
  ggplot(df_counts, aes(x = subtype, y = as.numeric(n), fill = UMich)) +
  geom_col(width = 0.7) +
  facet_wrap(~season, nrow = 1) +
  labs(x = "Subtype", y = "Count", fill = "") +
  scale_fill_manual(values = c("UOM" = "steelblue", "Not UOM" = "grey")) +
  theme_bw(base_size = 18)
g1

df_counts2 <- df %>%
  dplyr::count(season, UMich)

write.csv(df_counts2[df_counts2$UMich=="UOM",], 
          "/Users/manonragonnet/Library/CloudStorage/OneDrive-Personal/Projects/LauringLab/Michigan_data/Mich_counts.csv", row.names = F)

ggsave("haplo_stats4/figures/nSeq_UOM_nonUOM.jpg", g1, width=12)



# another plot of sequence counts per state per season
# and one just of sequence counts per state



# Plot
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/state_analysis_functions.R")

min_count <- 20   # exclude states with < 20 sequences

# --- 1) Count by state & subtype (H1/H3 only) ---
counts <- stateCounts1 %>%
  count(location, subtype, name = "n") %>%
  filter(subtype %in% c("H1","H3")) %>%
  mutate(subtype = factor(subtype, levels = c("H1","H3")))  # H1 first (solid), H3 second (shaded)
counts <- counts[complete.cases(counts),]
state_totals <- counts %>%
  group_by(location) %>%
  summarise(total = sum(n), .groups = "drop") %>%
  filter(total >= min_count) %>%
  arrange(desc(total)) %>%
  mutate(share = total / sum(total),
         end_state   = 2*pi*cumsum(share),
         start_state = lag(end_state, default = 0))

stopifnot(nrow(state_totals) > 0)


# 4) Compute H1 share per state (s), then radii so AREA is proportional:
#    For full radius R=1, H1 inner wedge uses r = sqrt(s).
#    H3 ring uses r0 = sqrt(s), r = 1. (Handles s=0 or s=1 cleanly.)
hshare <- counts %>%
  group_by(location) %>%
  mutate(total = sum(n)) %>%
  ungroup() %>%
  filter(subtype == "H1") %>%
  transmute(location, s_H1 = n / total)

# Some states may have no H1 rows; fill with 0
hshare <- state_totals %>%
  select(location) %>%
  left_join(hshare, by = "location") %>%
  mutate(s_H1 = tidyr::replace_na(s_H1, 0))

# Merge angles + shares
plot_df <- state_totals %>%
  left_join(hshare, by = "location") %>%
  mutate(location = factor(location, levels = state_levels),
         r_H1 = sqrt(s_H1),        # inner radius for H1 wedge
         r0_H3 = r_H1,             # H3 ring starts where H1 ends
         r_H3 = 1)                 # H3 ring outer radius

# 5) Build a tiny helper df for a clean subtype legend (not tied to fill)
leg_df <- tibble(
  subtype = c("H1","H3"),
  x0 = c(Inf, Inf), y0 = c(Inf, Inf)  # off-plot; purely for legend keys
)

# 6) Plot: one pie; color = state; H1 inner wedge; H3 outer ring
g2 <- ggplot() +
  # H3 (outer ring)
  geom_arc_bar(
    data = plot_df,
    aes(x0 = 0, y0 = 0, r0 = r0_H3, r = r_H3,
        start = start_state, end = end_state,
        fill = location),
    color = "white", size = 0.3, alpha = 0.85
  ) +
  # H1 (inner wedge)
  geom_arc_bar(
    data = plot_df %>% filter(r_H1 > 0),
    aes(x0 = 0, y0 = 0, r0 = 0, r = r_H1,
        start = start_state, end = end_state,
        fill = location),
    color = "white", size = 0.3, alpha = 1
  ) +
  # Create subtype legend using dummy mapping (just for legend, not plotted)
  geom_rect(
    aes(xmin = Inf, xmax = Inf, ymin = Inf, ymax = Inf, fill = subtype),
    data = data.frame(subtype = c("H1", "H3")),
    show.legend = TRUE
  ) +
  scale_fill_manual(
    name = "State",
    values = state_colors,
    guide = guide_legend(order = 2, title = "State")
  ) +
  new_scale_fill() +  # start a new fill scale for subtype legend
  scale_fill_manual(
    name = "Subtype",
    values = c("H1" = "grey40", "H3" = "grey60"),
    guide = guide_legend(order = 1, title = "Subtype",
                         override.aes = list(alpha = c(1, 0.6)))
  ) +
  coord_fixed() +
  theme_void() +
  labs(
    title = sprintf(
      "Strain counts per state (n ≥ %d)\nH1 = inner wedge, H3 = outer ring",
      min_count
    )
  ) +
  theme(
    legend.position = "right",
    legend.box = "vertical",      # Subtype above State
    legend.title = element_text(size = 11),
    legend.text  = element_text(size = 9)
  )
g2

ggsave("haplo_stats4/figures/stateCounts.jpg", g2, width = 8, height=6)



###########
# and another figre

# install.packages(c("dplyr","ggplot2","ggforce","scales"))
library(dplyr)
library(ggplot2)
library(ggforce)
library(scales)
library(tidyr)

# -------------------------
# PARAMETERS
# -------------------------
seasons_keep <- 2021:2024
subtypes_keep <- c("H1","H3")
r_min <- 0.25       # minimum radius so tiny facets remain visible
r_max <- 1.00       # maximum radius for the largest facet

# -------------------------
# PREP
# df must have: location, subtype, season (integer or factor)
# -------------------------
df2 <- stateCounts1 %>%
  filter(season %in% seasons_keep, subtype %in% subtypes_keep,!is.na(location))



# -------------------------
# FACET COUNTS & ANGLES
# -------------------------
# counts per facet (subtype, season) and state
facet_counts <- df2 %>%
  count(subtype, season, location, name = "n") %>%
  mutate(
    season   = factor(season),
    location = factor(location, levels = state_levels)
  )

# total per facet and max across facets (for radius scaling)
facet_totals <- facet_counts %>%
  group_by(subtype, season) %>%
  summarise(total = sum(n), .groups = "drop")

max_total <- max(facet_totals$total)

# radius scaling: area ∝ total  -> r ∝ sqrt(total)
facet_totals <- facet_totals %>%
  mutate(
    r_scale = sqrt(total / max_total),
    r = r_min + (r_max - r_min) * r_scale
  )

# build start/end angles per facet (consistent state order)
pie_df <- facet_counts %>%
  left_join(facet_totals, by = c("subtype","season")) %>%
  group_by(subtype, season) %>%
  arrange(location, .by_group = TRUE) %>%
  mutate(
    prop  = n / sum(n),
    end   = 2*pi*cumsum(prop),
    start = lag(end, default = 0)
  ) %>%
  ungroup()%>%
  mutate(season = recode(season,
                         "2021" = "2021/22",
                         "2022" = "2022/23",
                         "2023" = "2023/24",
                         "2024" = "2024/25"
  ))


# -------------------------
# PLOT
# -------------------------
pie_df$season[pie_df$season=="2021"] <- "2021/22"
g3 <- ggplot(pie_df) +
  geom_arc_bar(
    aes(x0 = 0, y0 = 0, r0 = 0, r = r,
        start = start, end = end,
        fill = location),
    color = "white", size = 0.25
  ) +
  scale_fill_manual(values = state_colors, 
                    name = NULL) +
  coord_fixed(xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1), clip = "off") +
  facet_grid(rows = vars(subtype), cols = vars(season), switch = "y") +
  theme_void() +
  theme(
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text  = element_text(size = 9),
    panel.spacing = unit(1.2, "lines")
  ) +
  labs(
    title = "",
    subtitle = ""
  )
g3


ggsave("haplo_stats4/figures/fig1_piCharts_stateCounts_perSubtypeSeason.jpg", g3, width = 10, height=6)


g4 <- g3 +
  guides(fill = guide_legend(ncol = 4)) +
  theme(
    legend.key.size = unit(0.4, "lines"),   # smaller boxes
    legend.text = element_text(size = 14)   # smaller text
     )
g4

ggsave("haplo_stats4/figures/poster_piCharts_stateCounts_perSubtypeSeason.jpg", g4, width = 14, height=6)
  
