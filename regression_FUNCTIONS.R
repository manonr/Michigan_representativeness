# ============================================================================
# script4_bigRegression_FUNCTIONS.R
# Helper functions for the regression pipeline (Step 4). Provides data
# preparation, column derivation, external predictor joining, and model
# fitting routines for both logistic and linear models.
#
# Inputs: haploDF data frames (passed by caller)
# Outputs: prepared data frames, fitted model objects
# Dependencies: functions_pick_strains_functions.R, plot_functions.R
#               (sourced by caller)
# ============================================================================

############################################################
# Regression pipeline: detected (binomial) + delay (lm)
# Tidied + streamlined
############################################################

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(purrr)
  library(stringr)
  library(MMWRweek)
  library(car)
  library(broom)
  library(ggplot2)
  library(patchwork)
})

# ---- user-supplied helper functions ----
# must provide these:
# - summarise_entropy_by_group()
# - assert_cumcount_matches()
# - summarise_detection_delay()
# - scale_columns()  (ensure it does NOT scale detected; best to only scale vars you pass)
# - log_reg_summary_table()
# - glm_summary_table()
# - forestPlot()          (for logistic)
# - forest_plot_lm()      (for linear)

# source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
# source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")


# -----------------------------
# Helpers
# -----------------------------

ensure_dirs <- function(paths) {
  walk(paths, ~ if (!dir.exists(.x)) dir.create(.x, recursive = TRUE))
  invisible(TRUE)
}

parse_subtype_from_filename <- function(x) {
  # returns H1 / H3
  str_match(x, "_(H\\d)_")[,2]
}

parse_threshold_from_filename <- function(x) {
  # matches: haploDF_noMich_H1_0.005_2021_v2.csv
  # returns: 0.005
  str_match(x, "^haploDF_noMich_H\\d_([^_]+)_\\d{4}")[,2]
}

add_derived_columns <- function(df) {
  df %>%
    mutate(
      season    = USseason_dominant,
      SEASON    = USseason_dominant,
      source_file = as.character(source_file),
      subtype   = parse_subtype_from_filename(source_file),
      threshold = parse_threshold_from_filename(source_file),
      haplo_length = nchar(Haplotype),
      haplo_days_to_extinction = as.numeric(last_haplo - firstUSDate),
      detected = if_else(!is.na(delay), 1L, 0L),
      WEEK = MMWRweek(firstUSDate)$MMWRweek
    )
}

drop_problem_rows <- function(df) {
  # you explicitly dropped H1 2021 + rows where firstUSDate is NA
  df %>%
    filter(!(subtype == "H1" & season == "2021")) %>%
    filter(!is.na(firstUSDate))
}

join_entropy <- function(df) {
  res <- summarise_entropy_by_group(df)
  
  # sanity checks you already do
  if (any(!res$cumcount_equals_sumcount, na.rm = TRUE)) {
    message("WARNING: cumcount_equals_sumcount has FALSE rows. Printing a few:")
    print(res %>% filter(!cumcount_equals_sumcount) %>% head(20))
  }
  assert_cumcount_matches(res)
  
  df %>%
    left_join(res %>% select(season, subtype, threshold, entropy),
              by = c("season", "subtype", "threshold"))
}

join_external_predictors <- function(df,
                                     episize_path = "../episize_stats.csv",
                                     state_metrics_path = "../state_metrics.csv",
                                     state_seq_path = "../state_seq_numbers.csv") {
  
  episize_stats <- read.csv(episize_path)
  state_metrics <- read.csv(state_metrics_path)
  state_seq     <- read.csv(state_seq_path)
  
  df %>%
    left_join(episize_stats,  by = c("SEASON", "WEEK")) %>%
    left_join(state_metrics,  by = c("firstState" = "state")) %>%
    left_join(state_seq,      by = c("season", "firstState")) %>%
    mutate(
      pop_size = pop_size / 100000,
      dist_to_Mich = dist_to_Mich / 1000
    )
}

fit_detected_models <- function(df_scaled, threshold,
                                out_dir_models, out_dir_figs,
                                predictors,
                                ref_state = "Illinois") {
  
  # Drop lines where first detection is Michigan (your intent)
  df_scaled <- df_scaled %>% filter(firstState != "Michigan")
  
  # keep only modeled columns + complete cases
  model_df <- df_scaled %>%
    select(all_of(c("detected", predictors))) %>%
    filter(complete.cases(.))
  
  # Base “check” model for alias/vif (optional)
  check_model <- glm(detected ~ ., data = model_df, family = binomial())
  # alias(check_model); vif(check_model)  # keep if you want console output
  
  # Example rule you used: drop FLUWEEK due to correlation with EPIDEMIC_PROP
  if ("FLUWEEK" %in% colnames(model_df)) {
    model_df <- model_df %>% select(-FLUWEEK)
  }
  
  final_modelB1 <- glm(detected ~ ., data = model_df, family = binomial())
  
  tab_B1 <- log_reg_summary_table(final_modelB1, value = "z") %>%
    mutate(threshold = threshold, model = "DETECTED_final_modelB1")
  
  write.csv(
    tab_B1,
    file = file.path(out_dir_models, paste0("detected_TF_modelB1_threshold_", threshold, ".csv")),
    row.names = FALSE
  )
  saveRDS(final_modelB1, file = file.path(out_dir_models, paste0("final_modelB1_t", threshold, ".rds")))
  
  gB1 <- forestPlot(final_modelB1)
  save_fig(paste0("Extra_forest_detected_modelB1_t", threshold, ".jpg"), gB1, width = 10, height = 6)
  
  # State-only model (effect of state)
  state_df <- df_scaled %>%
    select(detected, firstState) %>%
    mutate(firstState = relevel(factor(firstState), ref = ref_state)) %>%
    filter(complete.cases(.))
  
  final_modelB4 <- glm(detected ~ firstState, data = state_df, family = binomial())
  
  tab_B4 <- log_reg_summary_table(final_modelB4, value = "z") %>%
    mutate(threshold = threshold, model = "DETECTED_state_only")
  
  write.csv(
    tab_B4,
    file = file.path(out_dir_models, paste0("detected_TF_stateOnly_threshold_", threshold, ".csv")),
    row.names = FALSE
  )
  saveRDS(final_modelB4, file = file.path(out_dir_models, paste0("final_modelB4_stateOnly_t", threshold, ".rds")))
  
  gB4 <- forestPlot(final_modelB4)
  save_fig(paste0("Extra_forest_detected_stateOnly_t", threshold, ".jpg"), gB4, width = 10, height = 6)
  
  list(
    modelB1 = final_modelB1,
    modelB4 = final_modelB4,
    plotB1 = gB1,
    plotB4 = gB4,
    tabB1 = tab_B1,
    tabB4 = tab_B4
  )
}

fit_delay_models <- function(df_scaled, threshold,
                             out_dir_models, out_dir_figs,
                             predictors) {
  
  # haplo_days_to_extinction is not used in the delay models: the diagnostics flagged it as the predictor driving
  # the heteroscedastic residuals and the difference with the robust fit (it is still used in the detected models)
  predictors <- setdiff(predictors, "haplo_days_to_extinction")

  # Only those with observed delay (negative delays, where Michigan detected the haplotype first, are kept)
  model_df <- df_scaled %>%
    filter(!is.na(delay)) %>%
    select(all_of(c("delay", predictors))) %>%
    filter(complete.cases(.))
  
  if (nrow(model_df) < 10) {
    message("WARNING: very few rows for delay model at threshold=", threshold,
            " (n=", nrow(model_df), "). Skipping.")
    return(NULL)
  }
  
  # Optional collinearity checks
  check_model <- glm(delay ~ ., data = model_df)
  # alias(check_model); vif(check_model)
  
  # Your earlier logic: remove frequency_order + FLUWEEK if present
  drop_vars <- intersect(c("frequency_order", "FLUWEEK"), colnames(model_df))
  if (length(drop_vars) > 0) model_df2 <- model_df %>% select(-all_of(drop_vars)) else model_df2 <- model_df
  
  final_model1C <- glm(delay ~ ., data = model_df2)
  
  tab_1C <- glm_summary_table(final_model1C) %>%
    mutate(threshold = threshold, model = "DELAY_final_model1C")
  
  write.csv(
    tab_1C,
    file = file.path(out_dir_models, paste0("delay_model1C_threshold_", threshold, ".csv")),
    row.names = FALSE
  )
  saveRDS(final_model1C, file = file.path(out_dir_models, paste0("final_model1C_t", threshold, ".rds")))
  
  gC1 <- forest_plot_lm(final_model1C)
  save_fig(paste0("Extra_forest_delay_model1C_t", threshold, ".jpg"), gC1, width = 10, height = 6)
  
  # State-only delay model
  state_df <- df_scaled %>%
    filter(!is.na(delay)) %>%
    select(delay, firstState) %>%
    filter(complete.cases(.))
  
  final_model3C <- glm(delay ~ firstState, data = state_df)
  
  tab_3C <- glm_summary_table(final_model3C) %>%
    mutate(threshold = threshold, model = "DELAY_state_only")
  
  write.csv(
    tab_3C,
    file = file.path(out_dir_models, paste0("delay_stateOnly_threshold_", threshold, ".csv")),
    row.names = FALSE
  )
  saveRDS(final_model3C, file = file.path(out_dir_models, paste0("final_model3C_stateOnly_t", threshold, ".rds")))
  
  gC3 <- forest_plot_lm(final_model3C)
  save_fig(paste0("Extra_forest_delay_stateOnly_t", threshold, ".jpg"), gC3, width = 10, height = 6)
  
  list(
    model1C = final_model1C,
    model3C = final_model3C,
    plot1C = gC1,
    plot3C = gC3,
    tab1C = tab_1C,
    tab3C = tab_3C
  )
}



########################################################################
# Model diagnostics: one row per model, with a "flags" column listing the problems
# needs the packages: car, logistf, lmtest, MASS (detectseparation is optional)
########################################################################

safe_max <- function(x){
  if(length(x) == 0 || all(is.na(x))){return(NA_real_)}
  max(x, na.rm = TRUE)
}

# largest variance inflation factor (GVIF^(1/(2*Df)) squared, so it is comparable to a normal VIF)
get_max_vif <- function(model){
  tryCatch({
    v <- car::vif(model)
    if(is.matrix(v)){v <- v[, "GVIF^(1/(2*Df))"]^2}
    max(v)
  }, error = function(e){NA_real_})   # error when the model has a single predictor
}

# binomial models (detected / not detected)
diagnose_binomial <- function(model, threshold, label){
  mf <- model.frame(model)
  y <- model.response(mf)
  n <- length(y)
  nEvents <- sum(y == 1)
  nNonEvents <- sum(y == 0)
  nPred <- length(coef(model)) - 1             # coefficients, without the intercept
  epv <- min(nEvents, nNonEvents) / max(nPred, 1)   # events per variable
  coefs <- summary(model)$coefficients[-1, , drop = FALSE]
  maxCoef <- safe_max(abs(coefs[, "Estimate"]))
  maxSE <- safe_max(coefs[, "Std. Error"])
  fittedExtreme <- any(fitted(model) < 1e-8 | fitted(model) > 1 - 1e-8)

  # complete or quasi-complete separation
  # (optional: needs the detectseparation package, which needs lpSolveAPI; NA if it is not installed)
  separation <- NA
  if(requireNamespace("detectseparation", quietly = TRUE)){
    separation <- tryCatch({
      sep <- glm(formula(model), data = mf, family = binomial(), method = detectseparation::detect_separation)
      isTRUE(sep$outcome)
    }, error = function(e){NA})
  }

  # Firth penalised regression: how different are the coefficients?
  firthDiff <- tryCatch({
    fFit <- logistf::logistf(formula(model), data = mf)
    common <- intersect(names(coef(model)), names(coef(fFit)))
    common <- common[common != "(Intercept)"]
    safe_max(abs(coef(model)[common] - coef(fFit)[common]))
  }, error = function(e){NA_real_})

  maxVIF <- get_max_vif(model)

  flags <- c(
    if(epv < 10) "low events per variable",
    if(!model$converged) "not converged",
    if(fittedExtreme) "fitted probabilities 0 or 1",
    if(isTRUE(separation)) "separation",
    if(!is.na(maxCoef) && maxCoef > 10) "very large coefficient",
    if(!is.na(maxSE) && maxSE > 10) "very large standard error",
    if(!is.na(maxVIF) && maxVIF > 5) "high VIF",
    if(!is.na(firthDiff) && firthDiff > 1) "Firth estimates differ")

  data.frame(threshold = threshold, model = label, type = "binomial", n = n,
             n_events = nEvents, n_non_events = nNonEvents, n_predictors = nPred, events_per_variable = round(epv, 1),
             converged = model$converged, fitted_probs_extreme = fittedExtreme, separation = separation,
             max_abs_coef = round(maxCoef, 2), max_se = round(maxSE, 2), max_vif = round(maxVIF, 2),
             firth_max_coef_diff = round(firthDiff, 2),
             n_influential = NA, max_cooks = NA, shapiro_p = NA, skew_resid = NA, bp_p = NA, robust_max_diff = NA, robust_diff_predictor = NA,
             predictors = paste(attr(terms(model), "term.labels"), collapse = ", "),
             flags = paste(flags, collapse = "; "), row.names = NULL)
}

# gaussian models (delay)
diagnose_gaussian <- function(model, threshold, label){
  mf <- model.frame(model)
  n <- nrow(mf)
  nPred <- length(coef(model)) - 1
  lmFit <- lm(formula(model), data = mf)      # lm version, for the lm-only tests
  r <- residuals(lmFit)
  skew <- mean((r - mean(r))^3) / sd(r)^3
  shapiroP <- tryCatch(shapiro.test(if(length(r) > 5000){sample(r, 5000)} else {r})$p.value, error = function(e){NA_real_})
  bpP <- tryCatch(lmtest::bptest(lmFit)$p.value, error = function(e){NA_real_})
  cooks <- cooks.distance(lmFit)
  nInfluential <- sum(cooks > 4 / n, na.rm = TRUE)
  maxCooks <- safe_max(cooks)
  maxVIF <- get_max_vif(lmFit)

  # robust regression: how far do the coefficients move, in standard errors of the lm fit?
  robustDiffs <- tryCatch({
    rFit <- MASS::rlm(formula(lmFit), data = mf)
    se <- summary(lmFit)$coefficients[, "Std. Error"]
    common <- setdiff(intersect(names(coef(lmFit)), names(coef(rFit))), "(Intercept)")
    abs(coef(lmFit)[common] - coef(rFit)[common]) / se[common]
  }, error = function(e){NULL})
  robustDiff <- if(is.null(robustDiffs)){NA_real_} else {safe_max(robustDiffs)}
  robustPredictor <- if(is.null(robustDiffs)){NA} else {names(robustDiffs)[which.max(robustDiffs)]}   # coefficient that moves most

  flags <- c(
    if(n / max(nPred, 1) < 10) "fewer than 10 observations per predictor",
    if(!is.na(shapiroP) && shapiroP < 0.001 && abs(skew) > 1) "skewed non-normal residuals",
    if(!is.na(bpP) && bpP < 0.01) "heteroscedastic residuals",
    if(!is.na(maxCooks) && maxCooks > 1) "influential point (Cook's distance > 1)",
    if(!is.na(maxVIF) && maxVIF > 5) "high VIF",
    if(!is.na(robustDiff) && robustDiff > 1) "robust regression differs")

  data.frame(threshold = threshold, model = label, type = "gaussian", n = n,
             n_events = NA, n_non_events = NA, n_predictors = nPred, events_per_variable = NA,
             converged = model$converged, fitted_probs_extreme = NA, separation = NA,
             max_abs_coef = round(safe_max(abs(coef(model)[-1])), 2), max_se = NA, max_vif = round(maxVIF, 2),
             firth_max_coef_diff = NA,
             n_influential = nInfluential, max_cooks = round(maxCooks, 3), shapiro_p = signif(shapiroP, 3),
             skew_resid = round(skew, 2), bp_p = signif(bpP, 3), robust_max_diff = round(robustDiff, 2),
             robust_diff_predictor = robustPredictor,
             predictors = paste(attr(terms(model), "term.labels"), collapse = ", "),
             flags = paste(flags, collapse = "; "), row.names = NULL)
}

# residuals vs fitted and normal Q-Q plot of a gaussian model (saved for flagged models)
plot_gaussian_diagnostics <- function(model, title){
  mf <- model.frame(model)
  r <- residuals(model)
  f <- fitted(model)
  qq <- qqnorm(r, plot.it = FALSE)
  plotDF <- rbind(
    data.frame(panel = "Residuals vs fitted", x = f, y = r),
    data.frame(panel = "Normal Q-Q", x = qq$x, y = qq$y))
  # residuals against each numeric predictor (a funnel or a few extreme points shows which predictor is the problem)
  for(v in setdiff(names(mf)[-1], "(weights)")){
    if(is.numeric(mf[[v]])){
      plotDF <- rbind(plotDF, data.frame(panel = paste("Residuals vs", v), x = mf[[v]], y = r))
    }
  }
  plotDF$panel <- factor(plotDF$panel, levels = unique(plotDF$panel))
  ggplot(plotDF, aes(x = x, y = y)) +
    geom_point(alpha = 0.5) +
    geom_smooth(data = plotDF[plotDF$panel != "Normal Q-Q",], method = "loess", se = FALSE, colour = "firebrick") +
    facet_wrap(~panel, scales = "free") +
    labs(x = NULL, y = "Residual", title = title) +
    theme_minimal(base_size = 12) +
    theme(strip.text = element_text(size = 8))
}
