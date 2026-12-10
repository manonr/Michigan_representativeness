# ============================================================================
# script0_empirical_mut_freq.R
# Reviewer response: quantify and plot EMPIRICAL mutation frequencies, to show
# where the predetermined thresholds (script1) fall in the real distribution.
#
# For each subtype x season, at every variable HA amino-acid position:
#   (a) sequence-weighted non-dominant frequency  = 1 - freq(most common AA)
#       (all sequences counted; the empirical frequency of variation)
#   (b) unique-haplotype-weighted non-dominant frequency = what getMutList()
#       in script1 actually thresholds (computed on !duplicated(aa) sequences,
#       positions with any NA dropped, seasons with <20 sequences skipped)
#   (c) frequency of every residue (dominant and non-dominant) at each site
#
# REVISION: frequencies are computed on the national COMPARATOR only (all Michigan
# sequences excluded via is_comparator()), matching site selection in create_mut_df().
# Note: script1's getMutList() thresholds the unique-sequence measure (b), not (a).
#
# Inputs : haplo_stats3/H1_ALLmuts.rds, H3_ALLmuts.rds  (from script1)
# Outputs: haplo_stats4/empirical_mut_freq/
#            site_freqs_*.csv, mutation_freqs_*.csv, sites_above_threshold_*.csv,
#            fig1-4_*.pdf
# ============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)

# is_comparator(): excludes UOM + all Michigan-state sequences (defined in functions file)
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")

dataDir <- "/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats3/"
outDir  <- "/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/empirical_mut_freq/"
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

subtypes   <- c("H1", "H3")
seasons    <- 2021:2024
thresholds <- c(0.2, 0.15, 0.1, 0.05, 0.01, 0.005)   # same as script1
badAA      <- c("X", "*", "-", "")                     # ambiguous / stop / gap

# ---- helpers ---------------------------------------------------------------

# Site-level table for one season's sequences
site_freqs_one <- function(df) {
  aaposCols <- grep("^aapos", names(df), value = TRUE)
  uniqDF    <- df[!duplicated(df$aa), ]   # unique sequences, as in getMutList()

  site_rows <- lapply(aaposCols, function(col) {
    x <- df[[col]]
    x <- x[!is.na(x) & !x %in% badAA]
    if (length(x) == 0) return(NULL)
    tb <- table(x)
    # unique-haplotype measure, replicating getMutList()
    u <- uniqDF[[col]]
    nondom_unique <- if (nrow(df) >= 20 && !any(is.na(u))) {
      tu <- table(u)
      1 - max(tu) / sum(tu)
    } else NA_real_
    # frequency of the SECOND most common amino acid (0 if the site is invariant)
    second_seq <- if (length(tb) > 1) sort(as.numeric(tb), decreasing = TRUE)[2] / length(x) else 0
    second_unique <- if (nrow(df) >= 20 && !any(is.na(u))) {
      tu2 <- sort(as.numeric(table(u)), decreasing = TRUE)
      if (length(tu2) > 1) tu2[2] / sum(tu2) else 0
    } else NA_real_
    tibble(site = as.integer(sub("aapos", "", col)),
           n_seq = length(x),
           n_aa = length(tb),
           dominant_aa = names(tb)[which.max(tb)],
           nondom_freq_seq = 1 - max(tb) / length(x),
           nondom_freq_unique = nondom_unique,
           second_freq_seq = second_seq,
           second_freq_unique = second_unique)
  })
  bind_rows(site_rows)
}

# Residue-level table: every residue (dominant and non-dominant) at each site
mutation_freqs_one <- function(df) {
  aaposCols <- grep("^aapos", names(df), value = TRUE)
  rows <- lapply(aaposCols, function(col) {
    x <- df[[col]]
    x <- x[!is.na(x) & !x %in% badAA]
    if (length(x) == 0) return(NULL)
    tb <- sort(table(x), decreasing = TRUE)
    site <- as.integer(sub("aapos", "", col))
    tibble(site = site,
           aa = names(tb),
           is_dominant = seq_along(tb) == 1,
           count = as.integer(tb),
           n_seq = length(x),
           freq = as.integer(tb) / length(x),
           residue = paste0(site, names(tb)))
  })
  bind_rows(rows)
}

# ---- compute ---------------------------------------------------------------

siteList <- list(); mutList <- list()
for (subtype in subtypes) {
  bigMutDF <- readRDS(paste0(dataDir, subtype, "_ALLmuts.rds"))
  for (s in seasons) {
    d_all <- bigMutDF %>% filter(season == s)
    d <- d_all[is_comparator(d_all), ]   # drop all Michigan sequences
    if (nrow(d) == 0) next
    cat("[script0]", subtype, s, "| n comparator =", nrow(d),
        "| Michigan excluded =", nrow(d_all) - nrow(d), "\n")
    siteList[[paste(subtype, s)]] <- site_freqs_one(d) %>%
      mutate(subtype = subtype, season = s, n_total_seq = nrow(d))
    mutList[[paste(subtype, s)]] <- mutation_freqs_one(d) %>%
      mutate(subtype = subtype, season = s)
  }
}
# pooled across all seasons, per subtype (comparator only)
pooledList <- list()
for (subtype in subtypes) {
  bigMutDF <- readRDS(paste0(dataDir, subtype, "_ALLmuts.rds"))
  dp <- bigMutDF %>% filter(season %in% seasons)
  dp <- dp[is_comparator(dp), ]
  pooledList[[subtype]] <- site_freqs_one(dp) %>%
    mutate(subtype = subtype, season = "All seasons", n_total_seq = nrow(dp))
}
pooledDF <- bind_rows(pooledList)
siteDF <- bind_rows(siteList)
mutDF  <- bind_rows(mutList)
write.csv(siteDF, paste0(outDir, "site_freqs_", Sys.Date(), ".csv"), row.names = FALSE)
write.csv(mutDF,  paste0(outDir, "mutation_freqs_", Sys.Date(), ".csv"), row.names = FALSE)

# ---- how many sites does each threshold capture? ---------------------------
# per season, and the union across seasons (script1's "2021-2024" definition)
count_above <- function(measure) {
  per_season <- bind_rows(lapply(thresholds, function(th) {
    siteDF %>%
      filter(!is.na(.data[[measure]])) %>%
      group_by(subtype, season) %>%
      summarise(n_sites = sum(.data[[measure]] > th), .groups = "drop") %>%
      mutate(threshold = th, season = as.character(season))
  }))
  union_df <- bind_rows(lapply(thresholds, function(th) {
    siteDF %>%
      filter(!is.na(.data[[measure]]), .data[[measure]] > th) %>%
      group_by(subtype) %>%
      summarise(n_sites = n_distinct(site), .groups = "drop") %>%
      mutate(threshold = th, season = "2021-2024 (union)")
  }))
  bind_rows(per_season, union_df) %>% mutate(measure = measure)
}
aboveDF <- bind_rows(count_above("nondom_freq_seq"), count_above("nondom_freq_unique")) %>%
  arrange(measure, subtype, season, desc(threshold))
write.csv(aboveDF, paste0(outDir, "sites_above_threshold_", Sys.Date(), ".csv"), row.names = FALSE)
print(aboveDF %>% pivot_wider(names_from = threshold, values_from = n_sites), n = Inf)

# ---- plots -----------------------------------------------------------------
measure_labels <- c(nondom_freq_seq    = "Sequence-weighted",
                    nondom_freq_unique = "Unique-haplotype-weighted (used in script1)")
siteLong <- siteDF %>%
  select(subtype, season, site, nondom_freq_seq, nondom_freq_unique) %>%
  pivot_longer(starts_with("nondom"), names_to = "measure", values_to = "freq") %>%
  filter(!is.na(freq), freq > 0) %>%
  mutate(measure = factor(measure_labels[measure], levels = measure_labels),
         season = factor(season))

# Set TRUE to draw threshold lines on Figures 2, 2b, 2c (set FALSE to hide)
show_thr_lines <- TRUE
thr_layer <- if (show_thr_lines) geom_vline(xintercept = thresholds, linetype = "dotted",
                                            colour = "grey40", linewidth = 0.3) else NULL

thr_lines <- geom_vline(xintercept = thresholds, linetype = "dashed",
                        colour = "grey40", linewidth = 0.3)

# Residue-level data (all residues at variable sites), linear scale plots
mutPlot <- mutDF %>%
  group_by(subtype, season, site) %>%
  filter(n() > 1) %>%    # drop invariant sites (a single residue at frequency 1)
  ungroup() %>%
  mutate(season = factor(season),
         residue_type = ifelse(is_dominant, "Dominant", "Non-dominant"))

# 1. Distribution of residue frequencies (linear scale, to see any discontinuity)
p1 <- ggplot(filter(mutPlot, !is_dominant), aes(freq)) +
  geom_histogram(binwidth = 0.005, boundary = 0, fill = "firebrick",
                 colour = "white", linewidth = 0.1) +
  coord_cartesian(xlim = c(0, max(mutPlot$freq[!mutPlot$is_dominant]))) +  # x ends at max observed frequency
  facet_grid(subtype ~ season) +   # fixed axes: same y range in every panel, ending at the max bin count
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Non-dominant residue frequency", y = "Number of residues (site x amino acid)",
       title = "Figure 1. Empirical distribution of non-dominant residue frequencies",
       subtitle = "Variable sites only (sites with a single residue excluded); bin width 0.005") +
  theme_bw()
ggsave(paste0(outDir, "fig1_residue_freq_distribution.pdf"), p1, width = 11, height = 6)

# 1b. Table behind Figure 1: number of non-dominant residues per 0.005 frequency bin
#     (empty bins included, so gaps in the distribution are visible)
binBreaks <- round(seq(0, 1, by = 0.005), 3)   # all thresholds fall on bin edges
nondomDF <- filter(mutPlot, !is_dominant)
binTable <- nondomDF %>%
  mutate(bin = cut(freq, breaks = binBreaks, include.lowest = TRUE)) %>%   # (lower, upper]
  count(subtype, season, bin, .drop = FALSE) %>%
  mutate(bin_idx = as.integer(bin),
         bin_lower = binBreaks[bin_idx], bin_upper = binBreaks[bin_idx + 1]) %>%
  rename(n_residues = n) %>%
  group_by(subtype, season) %>%
  mutate(cum_n_residues_from_top = rev(cumsum(rev(n_residues)))) %>%   # residues with freq > bin_lower
  ungroup() %>%
  left_join(distinct(siteDF, subtype, season, n_total_seq) %>% mutate(season = factor(season)),
            by = c("subtype", "season")) %>%
  select(subtype, season, n_total_seq, bin_lower, bin_upper, n_residues, cum_n_residues_from_top)
write.csv(binTable, paste0(outDir, "fig1_binned_counts_", Sys.Date(), ".csv"), row.names = FALSE)
print(binTable %>% filter(n_residues > 0), n = 60)

# 1c. Same data, log y-axis, so the sparse higher-frequency bins are visible
p1b <- binTable %>%
  filter(n_residues > 0) %>%
  ggplot(aes(xmin = bin_lower, xmax = bin_upper, ymin = 0.5, ymax = n_residues)) +
  geom_rect(fill = "firebrick", colour = "white", linewidth = 0.1) +
  thr_lines +   # grey dashed lines at the script1 thresholds
  coord_cartesian(xlim = c(0, max(nondomDF$freq))) +
  scale_y_log10() +
  facet_grid(subtype ~ season) +
  labs(x = "Non-dominant residue frequency (bin midpoint)",
       y = "Number of residues (log scale)",
       title = "Figure 1b. As Figure 1, log y-axis; empty bins not shown",
       subtitle = "Variable sites only; bin width 0.005") +
  theme_bw()
ggsave(paste0(outDir, "fig1b_residue_freq_distribution_logy.pdf"), p1b, width = 11, height = 6)

# 2. Number of sites exceeding each frequency (reverse cumulative)
revcum <- siteLong %>%
  group_by(subtype, season, measure) %>%
  arrange(desc(freq)) %>%
  mutate(n_sites_ge = rank(-freq, ties.method = "max")) %>%   # ties share one count: n sites with freq >= x
  ungroup()
p2 <- ggplot(revcum, aes(freq, n_sites_ge, colour = season, linetype = measure)) +
  geom_step(direction = "vh") +
  thr_layer +
  scale_linetype_manual(values = c("solid", "dashed")) +   # solid = all sequences; dashed = unique sequences
  facet_wrap(~ subtype, scales = "free_y") +
  labs(x = "Non-dominant amino acid frequency",
       y = "Number of sites with frequency \u2265 x",
       linetype = NULL,
       title = "Figure 2. Sites captured as a function of threshold",
       subtitle = "Solid = counted across all sequences; dashed = across unique sequences (used in script1). Dotted verticals = thresholds") +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave(paste0(outDir, "fig2_sites_vs_threshold.pdf"), p2, width = 10, height = 5.5)

# 2b. Side-by-side H1 / H3: positions whose SECOND most common amino acid has frequency >= x
#     Season curves in colour, thick black line = all seasons pooled.
#     Solid = counted across all sequences; dashed = across unique sequences (as thresholded in script1).
#     H1 2021 (n = 82) is left out of the season curves but is in the pooled line.
nPos <- 566
second_labels <- c(second_freq_seq    = "All sequences",
                   second_freq_unique = "Unique sequences (used in script1)")
revcum_second <- bind_rows(
    siteDF %>% filter(!(subtype == "H1" & season == 2021)) %>% mutate(season = as.character(season)),
    pooledDF) %>%
  select(subtype, season, site, second_freq_seq, second_freq_unique) %>%
  pivot_longer(starts_with("second"), names_to = "measure", values_to = "freq") %>%
  filter(!is.na(freq), freq > 0) %>%
  mutate(measure = factor(second_labels[measure], levels = second_labels)) %>%
  group_by(subtype, season, measure) %>%
  arrange(desc(freq)) %>%
  mutate(n_positions = rank(-freq, ties.method = "max"), prop_positions = n_positions / nPos) %>%
  ungroup()
write.csv(revcum_second, paste0(outDir, "fig2b_second_aa_curves_", Sys.Date(), ".csv"), row.names = FALSE)

# table of pooled counts at each threshold, both measures
pooledAtThr <- bind_rows(lapply(thresholds, function(th) {
  pooledDF %>% group_by(subtype) %>%
    summarise(`All sequences` = sum(second_freq_seq >= th, na.rm = TRUE),
              `Unique sequences` = sum(second_freq_unique >= th, na.rm = TRUE), .groups = "drop") %>%
    mutate(threshold = th)
}))
print(pooledAtThr %>% arrange(subtype, desc(threshold)))
write.csv(pooledAtThr, paste0(outDir, "fig2b_pooled_at_thresholds_", Sys.Date(), ".csv"), row.names = FALSE)

plot_second <- function(ycol, ylab, ttl) {
  d <- revcum_second %>% mutate(is_pooled = season == "All seasons")
  ggplot(d, aes(freq, .data[[ycol]], colour = season, linetype = measure,
                group = interaction(season, measure))) +
    thr_layer +
    geom_step(data = filter(d, !is_pooled), linewidth = 0.6, direction = "vh") +
    geom_step(data = filter(d, is_pooled), linewidth = 1.3, direction = "vh") +
    scale_colour_manual(values = c(`2021` = "#E69F00", `2022` = "#56B4E9", `2023` = "#009E73",
                                   `2024` = "#CC79A7", `All seasons` = "black")) +
    scale_linetype_manual(values = c("solid", "dashed")) +
    scale_y_log10() +
    facet_wrap(~ subtype) +
    labs(x = "Frequency of second most common amino acid", y = ylab,
         colour = NULL, linetype = NULL, title = ttl,
         subtitle = "Coloured = seasons; thick black = pooled. Solid = all sequences; dashed = unique sequences. Dotted verticals = thresholds. H1 2021 omitted from season curves.") +
    theme_bw() + theme(legend.position = "bottom", legend.box = "vertical") +
    guides(linetype = guide_legend(override.aes = list(colour = "black")))
}
p2b <- plot_second("prop_positions",
                   paste0("Proportion of the ", nPos, " positions with second amino acid \u2265 x (log scale)"),
                   "Figure 2b. Proportion of HA positions with a second amino acid at frequency \u2265 x")
p2c <- plot_second("n_positions",
                   "Number of positions with second amino acid \u2265 x (log scale)",
                   "Figure 2c. Number of HA positions with a second amino acid at frequency \u2265 x")
ggsave(paste0(outDir, "fig2b_prop_positions_second_aa.pdf"), p2b, width = 11, height = 5.5)
ggsave(paste0(outDir, "fig2c_n_positions_second_aa.pdf"),    p2c, width = 11, height = 5.5)

# 2c (slide version): bigger text, no title/subtitle, one-line legend with clear solid/dashed keys
p2c_ppt <- p2c +
  labs(title = NULL, subtitle = NULL,
       y = "Number of positions with\nsecond amino acid \u2265 x (log scale)") +   # two-line y label
  scale_linetype_manual(values = c("solid", "dashed"),
                        labels = c("All sequences", "Unique sequences")) +
  theme_bw(base_size = 22) +
  theme(legend.position = "bottom",
        legend.box = "vertical",              # seasons on one line, line types on the next
        legend.box.just = "center",
        legend.key.width = unit(2.2, "cm"),   # long keys so the dashes are clearly visible
        legend.text = element_text(size = 18),
        legend.spacing.x = unit(0.8, "cm"),
        strip.text = element_text(size = 22, face = "bold"),
        panel.grid.minor = element_blank()) +
  guides(colour   = guide_legend(order = 1, nrow = 1, override.aes = list(linewidth = 1.5, linetype = "solid")),
         linetype = guide_legend(order = 2, nrow = 1, override.aes = list(colour = "black", linewidth = 1.5)))
ggsave(paste0(outDir, "fig2c_n_positions_second_aa_ppt.pdf"), p2c_ppt, width = 13.33, height = 7.5)
ggsave(paste0(outDir, "fig2c_n_positions_second_aa_ppt.png"), p2c_ppt, width = 13.33, height = 7.5, dpi = 300)

# 3. Residue frequencies along HA (all residues at variable sites)
p3 <-ggplot(mutPlot, aes(site, freq, colour = residue_type)) +
  geom_hline(yintercept = thresholds, linetype = "dashed",
             colour = "grey60", linewidth = 0.3) +
  geom_point(alpha = 0.6, size = 1) +
  geom_text(data = filter(mutPlot, !is_dominant, freq >= 0.1), aes(label = residue),
            size = 2, vjust = -0.6, check_overlap = TRUE, show.legend = FALSE) +
  scale_colour_manual(values = c(Dominant = "grey40", `Non-dominant` = "firebrick")) +
  facet_grid(season ~ subtype) +
  labs(x = "HA amino acid position", y = "Residue frequency",
       colour = NULL,
       title = "Figure 3. Empirical frequency of every residue at variable sites",
       subtitle = "Dashed lines = thresholds used in script1; non-dominant residues labelled if ≥ 10%") +
  theme_bw()
ggsave(paste0(outDir, "fig3_residue_freq_by_position.pdf"), p3, width = 12, height = 10)

# 4. Sequence-weighted vs unique-haplotype-weighted (what script1 thresholds)
p4 <- siteDF %>%
  filter(!is.na(nondom_freq_unique)) %>%
  ggplot(aes(nondom_freq_seq, nondom_freq_unique, colour = factor(season))) +
  geom_abline(linetype = "dotted") +
  geom_point(alpha = 0.6, size = 1) +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~subtype) +
  labs(x = "Sequence-weighted non-dominant frequency",
       y = "Unique-haplotype-weighted non-dominant frequency",
       colour = "Season",
       title = "Figure 4. Sequence- vs unique-haplotype-weighted site frequency") +
  theme_bw()
ggsave(paste0(outDir, "fig4_seq_vs_unique_freq.pdf"), p4, width = 9, height = 4.5)

# ---- all figures in one PDF (one per page) ---------------------------------
pdf(paste0(outDir, "all_figures_", Sys.Date(), ".pdf"), width = 12, height = 8, onefile = TRUE)
for (p in list(p1, p1b, p2, p2b, p2c, p3, p4)) print(p)
dev.off()

cat("[script0] done. Outputs in", outDir, "\n")
