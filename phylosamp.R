# ============================================================================
# phylosamp.R
# Validation of detection estimates with the phylosamp framework (Reviewer 3, point 3)
# Built step by step.
#
# Sections:
#   1. logistic growth rates of each haplotype, fitted only over its growth phase
#      (fitFrom = first sequence of the haplotype, fitUntil = end of its peak week),
#      and probability of detection by the time it reaches pDetect (periodic sampling)
#   2. cross-sectional detection: probability that UOM detects each haplotype in a season,
#      given its prevalence in the comparator and the number of UOM sequences
#
#   3. simulation: resample the comparator to mimic UOM's sampling (same weekly numbers of sequences) and
#      count how often each haplotype is detected, as an assumption-light check of the phylosamp probabilities
#
# Inputs: haplos_perSeason/<subtype>_<threshold>_<season>_haplos.csv
#         (each file has all seasons, with haplotypes defined using the sites of the season in the file name,
#          so for each season we only use its own file and its own sequences)
#          phylosamp/xsectDetection_<subtype>_t<threshold>.csv
#          phylosamp/droppedHaplotypes_<subtype>_t<threshold>.csv (haplotypes not fitted, with the reason)
# Outputs: figures/Extra_phylosamp_*.jpg (one per figure), figures/Extra_phylosamp_allFigures_<subtype>.pdf (all figures)
#          phylosamp/logisticGrowth_<subtype>_t<threshold>.csv
#
# phylosamp inputs from this table:
#   r_v1 = growth_per_day, p0_v1 = start_prev_fitted, n = mich_n_per_day_window,
#   p_v1 = pDetect, omega = omega (both set at the top of this script, c_ratio = 1)
# ============================================================================

library(dplyr)
library(ggplot2)
library(lubridate)
library(phylosamp)

source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
fig_start("phylosamp")

setwd("/Users/manonragonnet/Library/CloudStorage/OneDrive-Personal/Projects/LauringLab/Representativeness/haplo_stats4")
dir.create("figures/")
dir.create("phylosamp/")


##################
# 1. logistic growth rates
##################

# settings
mySubtype <- "H3"
mySeasons <- 2021:2024
thresholds <- c(0.05, 0.025, 0.01, 0.1, 0.15, 0.2)   # 0.05 is the main threshold, the rest are sensitivity analyses
comparatorOnly <- T   # T = drop UOM/Michigan sequences, so growth reflects the national comparator
minSeqs <- 30         # only fit haplotypes with at least this many sequences in the season (and in the growth window)
binDays <- 7          # bin sequences by week
lookBackDays <- Inf   # how far before the start of the season (Oct 1) to look for the first appearance of a haplotype (Inf = all earlier seasons)
smoothWeeks <- 3      # weeks used to smooth the frequency when finding the peak
minPeakSeqs <- 30     # a smoothed week needs at least this many sequences to be a candidate peak
minWindowDays <- 21   # growth window must be at least this long
dropPeakedBeforeSeason <- T   # T = haplotypes whose growth phase ended before the season are not used downstream (they stay tagged in peak_before_season)
pDetect <- 0.05       # phylosamp: detect the haplotype by the time it reaches this prevalence (p_v1)
omega <- 1            # phylosamp: sequencing success rate. 1 because we only have sequences that worked
# results depend on n * omega, the number of usable sequences. our counts are already usable sequences,
# so omega = 1 with n = sequences per day. if omega = 0.7 is used, n must be sequences / 0.7 (same result)

nSim <- 1000          # simulations per season (section 3)
set.seed(2026)

for(threshold in thresholds){
  cat("[phylosamp] threshold", threshold, "\n")

  growthAll <- data.frame()
  xsectAll <- data.frame()
  droppedAll <- data.frame()   # haplotypes that are not fitted, with the reason
  
  for(mySeason in mySeasons){
    cat("[phylosamp] ", mySubtype, mySeason, "\n")

    # read haplotypes (the file has all seasons, haplotypes defined with this season's sites)
    haplosFile <- paste0("haplos_perSeason/", mySubtype, "_", threshold, "_", mySeason, "_haplos.csv")
    if(!file.exists(haplosFile)){ next }   # no sites at this threshold in this season
    haplos <- read.csv(haplosFile)
    haplos$date <- as.Date(haplos$date)

    # keep sequences from the season and from earlier seasons (same haplotype definition, this season's sites), but nothing after the season
    seasonStart <- as.Date(paste0(mySeason, "-10-01"))
    seasonEnd <- as.Date(paste0(mySeason + 1, "-09-30"))
    haplos <- haplos[haplos$date >= seasonStart - lookBackDays & haplos$date <= seasonEnd,]
    haplos$inSeason <- haplos$season == mySeason

    # UOM sequence dates, used for the per-day sampling rate in phylosamp
    michDates <- haplos$date[haplos$UMich == "UMich"]
    michHaplos <- haplos[haplos$UMich == "UMich", c("date", "HAH3muts")]   # to find when UOM first detected each haplotype

    if(comparatorOnly){
      haplos <- haplos[is_comparator(haplos),]
    }

    # drop haplotypes with ambiguous residues
    haplos <- haplos[!grepl("[*X]", haplos$HAH3muts),]

    # time since the first sequence in the data (earliest season included)
    t0 <- min(haplos$date)
    haplos$day <- as.numeric(haplos$date - t0)
    haplos$bin <- floor(haplos$day / binDays) * binDays
    allBins <- seq(0, max(haplos$bin), by = binDays)
    totalPerBin <- as.numeric(table(factor(haplos$bin, levels = allBins)))


    # weekly counts per haplotype and weekly totals
    weekly <- haplos %>%
      group_by(bin, HAH3muts) %>%
      summarise(n = n(), .groups = "drop") %>%
      group_by(bin) %>%
      mutate(total = sum(n), prop = n / total) %>%
      ungroup()

    # candidate haplotypes (at least minSeqs sequences in this season)
    haploCounts <- table(haplos$HAH3muts[haplos$inSeason])
    candHaplos <- names(haploCounts)[haploCounts >= minSeqs]

    # haplotype ids: <subtype>-<yy>-<rank>, rank = by number of sequences in the season (comparator), e.g. H3-24-01 = most common haplotype of 2024
    # the id is only for matching haplotypes across figures and tables, it is not comparable between seasons
    idOrder <- order(-as.numeric(haploCounts), names(haploCounts))
    haploIDs <- setNames(paste0(mySubtype, "-", substr(mySeason, 3, 4), "-", sprintf("%02d", seq_along(idOrder))), names(haploCounts)[idOrder])

    ##################
    # 2. cross-sectional detection, per haplotype, whole season
    # p_v1 = share of the haplotype among comparator sequences in the season
    # n = number of UOM sequences in the season, omega = omega, c_ratio = 1
    # observed = at least one UOM sequence of the haplotype in the season
    ##################
    michSeason <- michHaplos[michHaplos$date >= seasonStart & !grepl("[*X]", michHaplos$HAH3muts),]
    nCompSeason <- sum(haploCounts)
    nMichSeason <- nrow(michSeason)
    xsect <- data.frame(
      season = mySeason, haplo_id = unname(haploIDs[names(haploCounts)]), HAH3muts = names(haploCounts),
      n_comp = as.numeric(haploCounts), n_comp_total = nCompSeason, p_comp = as.numeric(haploCounts) / nCompSeason,
      n_mich_total = nMichSeason,
      n_mich = as.numeric(table(factor(michSeason$HAH3muts, levels = names(haploCounts)))),
      row.names = NULL)
    xsect$prob_detect_xsect <- sapply(xsect$p_comp, function(p){
      tryCatch(suppressMessages(vartrack_prob_detect(p_v1 = p, n = nMichSeason, omega = omega, c_ratio = 1, sampling_freq = "xsect")),
               error = function(e){ NA })})
    xsect$observed_detected <- xsect$n_mich > 0

    ##################
    # 3. simulation: for every week, UOM's number of sequences is drawn at random (multinomial) from the haplotype
    # frequencies of the comparator in that same week. nSim repeats. no growth model, no constant n.
    ##################
    hapNames <- sort(unique(haplos$HAH3muts))
    Pm <- matrix(0, nrow = length(allBins), ncol = length(hapNames), dimnames = list(NULL, hapNames))
    Pm[cbind(match(weekly$bin, allBins), match(weekly$HAH3muts, hapNames))] <- weekly$prop   # weekly comparator frequencies
    michOK <- michHaplos[!grepl("[*X]", michHaplos$HAH3muts),]
    michPerBin <- as.numeric(table(factor(floor(as.numeric(michOK$date - t0) / binDays) * binDays, levels = allBins)))   # UOM sequences per week

    firstBin <- matrix(Inf, nrow = length(hapNames), ncol = nSim)   # week (days since t0) of the first simulated detection
    seenSeason <- matrix(F, nrow = length(hapNames), ncol = nSim)   # detected at least once in the season
    for(b in seq_along(allBins)){
      if(michPerBin[b] == 0 | totalPerBin[b] == 0){ next }
      seen <- rmultinom(nSim, michPerBin[b], Pm[b,]) > 0
      firstBin[seen & is.infinite(firstBin)] <- allBins[b]
      if(t0 + allBins[b] >= seasonStart){
        seenSeason <- seenSeason | seen
      }
    }
    xsect$prob_detect_sim <- rowMeans(seenSeason)[match(xsect$HAH3muts, hapNames)]
    xsectAll <- rbind(xsectAll, xsect)

    # haplotypes not fitted, case 1: fewer than minSeqs comparator sequences in the season
    nonCand <- names(haploCounts)[haploCounts < minSeqs]
    if(length(nonCand) > 0){
      droppedAll <- rbind(droppedAll, data.frame(
        season = mySeason, haplo_id = unname(haploIDs[nonCand]), HAH3muts = nonCand,
        nSeq = as.numeric(haploCounts[nonCand]), n_mich = xsect$n_mich[match(nonCand, xsect$HAH3muts)],
        fitFrom_date = as.Date(NA), fitUntil_date = as.Date(NA), window_days = NA, nSeq_window = NA,
        reason = paste0("fewer than ", minSeqs, " sequences in the season"), row.names = NULL))
    }


    # fit a binomial glm per haplotype, only over its growth window:
    #   fitFrom = day of the second sequence of the haplotype (so a lone early sequence does not start the window)
    #   fitUntil = last day of its peak week (peak = max of the smoothed weekly frequency)
    # logit(freq) ~ dayW, where dayW = days since fitFrom, so the intercept is the prevalence at fitFrom (p0)
    # slope = logistic growth rate (per day)
    growthDF <- data.frame()
    predDF <- data.frame()
    weeklyWin <- data.frame()
    k <- rep(1, smoothWeeks)
    for(h in candHaplos){
      isH <- haplos$HAH3muts == h
      nPerBin <- as.numeric(table(factor(haplos$bin[isH], levels = allBins)))
      smoothN <- as.numeric(stats::filter(nPerBin, k, sides = 2))
      smoothTot <- as.numeric(stats::filter(totalPerBin, k, sides = 2))
      smoothProp <- smoothN / smoothTot
      smoothProp[is.na(smoothTot) | smoothTot < minPeakSeqs] <- NA
      if(all(is.na(smoothProp))){
        # haplotypes not fitted, case 2a: no peak can be defined
        droppedAll <- rbind(droppedAll, data.frame(
          season = mySeason, haplo_id = unname(haploIDs[h]), HAH3muts = h,
          nSeq = as.numeric(haploCounts[h]), n_mich = xsect$n_mich[match(h, xsect$HAH3muts)],
          fitFrom_date = as.Date(NA), fitUntil_date = as.Date(NA), window_days = NA, nSeq_window = NA,
          reason = paste0("no ", smoothWeeks, "-week period with at least ", minPeakSeqs, " comparator sequences, so no peak can be defined"), row.names = NULL))
        next
      }
      peakBin <- allBins[which.max(smoothProp)]
      fitFromDay <- sort(haplos$day[isH])[2]
      fitUntilDay <- peakBin + binDays - 1
      windowDays <- fitUntilDay - fitFromDay + 1

      # window data
      wd <- haplos[haplos$day >= fitFromDay & haplos$day <= fitUntilDay,]
      nWin <- sum(wd$HAH3muts == h)
      if(windowDays < minWindowDays | nWin < minSeqs){
        cat("[phylosamp]   skipped (no growth phase):", h, "| window days:", windowDays, "| seqs in window:", nWin, "\n")
        # haplotypes not fitted, case 2b: window too short and/or too few sequences in it
        reasonWin <- c(
          if(windowDays < minWindowDays) paste0("growth window too short (", windowDays, " days, minimum ", minWindowDays, ")"),
          if(nWin < minSeqs) paste0("fewer than ", minSeqs, " sequences in the growth window (", nWin, ")"))
        droppedAll <- rbind(droppedAll, data.frame(
          season = mySeason, haplo_id = unname(haploIDs[h]), HAH3muts = h,
          nSeq = as.numeric(haploCounts[h]), n_mich = xsect$n_mich[match(h, xsect$HAH3muts)],
          fitFrom_date = t0 + fitFromDay, fitUntil_date = t0 + fitUntilDay, window_days = windowDays, nSeq_window = nWin,
          reason = paste(reasonWin, collapse = "; "), row.names = NULL))
        next
      }
      wd$dayW <- wd$day - fitFromDay
      hd <- wd %>% group_by(dayW) %>%
        summarise(total = n(), n = sum(HAH3muts == h), .groups = "drop")
      fit <- glm(cbind(n, total - n) ~ dayW, family = binomial, data = hd)
      ci <- suppressMessages(confint.default(fit))["dayW",]

      # starting prevalence = proportion of the haplotype in the first week of its window
      firstWeek <- wd$dayW < binDays
      startTotal <- sum(firstWeek)
      startN <- sum(firstWeek & wd$HAH3muts == h)

      # UOM sequences over the haplotype's window
      michWin <- sum(michDates >= t0 + fitFromDay & michDates <= t0 + fitUntilDay)

      # day (since fitFrom) when the fitted curve reaches pDetect, and the UOM sampling rate up to that point
      # this is the n phylosamp needs: detection "by the time the haplotype reaches pDetect"
      b0 <- coef(fit)["(Intercept)"]
      b1 <- coef(fit)["dayW"]
      if(b1 > 0){
        t5 <- (qlogis(pDetect) - b0) / b1
      } else {
        t5 <- NA
      }
      if(!is.na(t5) & t5 > 0){
        michTo5 <- sum(michDates >= t0 + fitFromDay & michDates <= t0 + fitFromDay + t5) / max(t5, 1)
        fit5Date <- t0 + fitFromDay + round(t5)
      } else {
        michTo5 <- NA
        fit5Date <- as.Date(NA)
      }

      # observed: first UOM sequence of this haplotype (any time up to the end of the season)
      michDatesH <- michHaplos$date[michHaplos$HAH3muts == h]
      if(length(michDatesH) > 0){
        michFirst <- min(michDatesH)
      } else {
        michFirst <- as.Date(NA)
      }

      growthDF <- rbind(growthDF, data.frame(
        season = mySeason, haplo_id = unname(haploIDs[h]), HAH3muts = h, nSeq = as.numeric(haploCounts[h]), nSeq_window = nWin,
        fitFrom_date = t0 + fitFromDay, fitUntil_date = t0 + fitUntilDay, window_days = windowDays,
        fitFrom_before_season = (t0 + fitFromDay) < seasonStart,   # tag: haplotype already circulating before the season
        peak_before_season = (t0 + fitUntilDay) < seasonStart,     # tag: haplotype peaked before the season
        peak_prop = max(smoothProp, na.rm = T), reaches_pDetect = max(smoothProp, na.rm = T) >= pDetect,
        growth_per_day = coef(fit)["dayW"], lower = ci[1], upper = ci[2],
        growth_per_week = coef(fit)["dayW"] * 7,
        start_prev = startN / startTotal,        # observed, first week of the window
        start_n = startN, start_total = startTotal,
        start_prev_fitted = plogis(coef(fit)["(Intercept)"]),   # from the logistic fit, at fitFrom (p0 for phylosamp)
        mich_n_per_day_window = michWin / windowDays,
        t_pDetect_days = t5,                    # days from fitFrom until the fitted curve reaches pDetect
        fit_pDetect_date = fit5Date,
        mich_n_per_day_to_pDetect = michTo5,    # n for phylosamp
        mich_first_date = michFirst,            # observed first UOM sequence of the haplotype
        row.names = NULL))

      newd <- data.frame(dayW = seq(0, fitUntilDay - fitFromDay))
      newd$pred <- predict(fit, newd, type = "response")
      newd$HAH3muts <- h
      newd$date <- t0 + fitFromDay + newd$dayW
      predDF <- rbind(predDF, newd)

      # weekly points inside the window, for the window plot
      ww <- wd %>% group_by(binW = floor(dayW / binDays) * binDays) %>%
        summarise(total = n(), n = sum(HAH3muts == h), .groups = "drop")
      ww$prop <- ww$n / ww$total
      ww$HAH3muts <- h
      weeklyWin <- rbind(weeklyWin, ww)
    }

    if(nrow(growthDF) == 0){
      cat("[phylosamp]   no haplotypes with a growth phase\n")
      next
    }
    growthDF <- growthDF[order(-growthDF$nSeq),]

    # use_downstream: haplotypes kept for the phylosamp step (last column)
    # (optionally) not peaked before the season, positive growth, reaches p_detect, starts below p_detect, UOM sampled in its window
    growthDF$use_downstream <- !(dropPeakedBeforeSeason & growthDF$peak_before_season) &
      growthDF$growth_per_day > 0 &
      growthDF$reaches_pDetect &
      growthDF$start_prev_fitted < pDetect &
      growthDF$mich_n_per_day_window > 0 &
      !is.na(growthDF$t_pDetect_days) & growthDF$t_pDetect_days <= growthDF$window_days   # fitted curve reaches pDetect inside the window

    # why a haplotype is dropped (shown on the plots)
    dropReason <- paste0(
      ifelse(dropPeakedBeforeSeason & growthDF$peak_before_season, "peaked before season; ", ""),
      ifelse(growthDF$growth_per_day <= 0, "negative growth; ", ""),
      ifelse(!growthDF$reaches_pDetect, "observed frequency never reaches p_detect; ", ""),
      ifelse(growthDF$start_prev_fitted >= pDetect, "starts above p_detect; ", ""),
      ifelse(growthDF$mich_n_per_day_window <= 0, "no UOM sequences in window; ", ""),
      # only when growth is positive and the haplotype starts below p_detect (otherwise the reasons above already explain it)
      ifelse(growthDF$growth_per_day > 0 & growthDF$start_prev_fitted < pDetect &
               (is.na(growthDF$t_pDetect_days) | growthDF$t_pDetect_days > growthDF$window_days), "fitted curve reaches p_detect only after the window; ", ""))
    growthDF$drop_reason <- sub("; $", "", dropReason)

    # phylosamp: probability of detecting the haplotype (periodic/continuous sampling) by the time it reaches pDetect
    # n = UOM sequences per day, c_ratio = 1 (no difference in detectability between the haplotype and the rest)
    growthDF$prob_detect <- NA
    for(i in which(growthDF$use_downstream)){
      growthDF$prob_detect[i] <- tryCatch(
        suppressMessages(vartrack_prob_detect(n = growthDF$mich_n_per_day_to_pDetect[i], p_v1 = pDetect, omega = omega,
                             p0_v1 = growthDF$start_prev_fitted[i], r_v1 = growthDF$growth_per_day[i],
                             c_ratio = 1, sampling_freq = "cont")),
        error = function(e){ NA })
    }
    # observed: was the haplotype seen in UOM by the time the fitted curve reached pDetect?
    growthDF$observed_detected <- !is.na(growthDF$mich_first_date) & !is.na(growthDF$fit_pDetect_date) & growthDF$mich_first_date <= growthDF$fit_pDetect_date
    growthDF$observed_detected[is.na(growthDF$fit_pDetect_date)] <- NA

    # simulation (section 3): probability that the simulated UOM sampling detects the haplotype by the week the fitted curve reaches pDetect,
    # and the median simulated detection time relative to that week (days, negative = before)
    growthDF$sim_prob_detect <- NA
    growthDF$sim_median_delay_days <- NA
    for(i in which(growthDF$use_downstream)){
      hi <- match(growthDF$HAH3muts[i], hapNames)
      fit5bin <- floor(as.numeric(growthDF$fit_pDetect_date[i] - t0) / binDays) * binDays
      growthDF$sim_prob_detect[i] <- mean(firstBin[hi,] <= fit5bin)
      growthDF$sim_median_delay_days[i] <- median(firstBin[hi,] - fit5bin)
    }
    print(growthDF[,c("haplo_id", "HAH3muts", "nSeq_window", "fitFrom_date", "fitUntil_date", "growth_per_day", "start_prev", "start_prev_fitted", "peak_prop", "mich_n_per_day_window")])
    growthAll <- rbind(growthAll, growthDF)

    # plots show all fitted haplotypes, with the reason on the plot if a haplotype is dropped downstream
    growthPlot <- growthDF
    # the season plots start shortly before the earliest window of a haplotype that did not peak in an earlier season
    if(any(!growthPlot$peak_before_season)){
      plotStart <- min(growthPlot$fitFrom_date[!growthPlot$peak_before_season]) - 14
    } else {
      plotStart <- min(growthPlot$fitFrom_date) - 14
    }

    # legend/panel labels: id + haplotype
    labelMap <- setNames(paste0(growthPlot$haplo_id, "  ", growthPlot$HAH3muts,
                                ifelse(growthPlot$use_downstream, "", paste0("  [dropped: ", growthPlot$drop_reason, "]"))), growthPlot$HAH3muts)
    # short version for the shared season plots: just [dropped] (reasons are in the panel titles of the window plot),
    # and a note if the fit starts before the left edge of the season plot (the curve is then cut at the edge)
    labelMapShort <- setNames(paste0(growthPlot$haplo_id, "  ", growthPlot$HAH3muts,
                                     ifelse(growthPlot$use_downstream, "", "  [dropped]"),
                                     ifelse(growthPlot$fitFrom_date < plotStart, paste0("  [fit starts ", format(growthPlot$fitFrom_date), "]"), "")), growthPlot$HAH3muts)
    # wrapped version for the panel titles
    # first line = id + haplotype, then the reasons for dropping (wrapped) on the following lines
    labelMapWrap <- setNames(sapply(1:nrow(growthPlot), function(i){
      first <- paste0(growthPlot$haplo_id[i], "  ", growthPlot$HAH3muts[i])
      if(growthPlot$use_downstream[i]){
        first
      } else {
        paste0(first, "\n", paste(strwrap(paste0("[dropped: ", growthPlot$drop_reason[i], "]"), 45), collapse = "\n"))
      }
    }), growthPlot$HAH3muts)

    # order haplotypes by size, so the legend reads from most to least common
    haploLevels <- growthPlot$HAH3muts
    weekly_plot <- weekly[weekly$HAH3muts %in% haploLevels,]
    weekly_plot$date <- t0 + weekly_plot$bin
    weekly_plot <- weekly_plot[weekly_plot$date >= plotStart,]
    predDF <- predDF[predDF$HAH3muts %in% haploLevels,]
    weeklyWin <- weeklyWin[weeklyWin$HAH3muts %in% haploLevels,]
    weekly_plot$HAH3muts <- factor(weekly_plot$HAH3muts, levels = haploLevels)
    predDF$used <- as.character(growthPlot$use_downstream[match(predDF$HAH3muts, growthPlot$HAH3muts)])   # dropped haplotypes get dashed curves
    predDF$HAH3muts <- factor(predDF$HAH3muts, levels = haploLevels)
    predPlot <- predDF[predDF$date >= plotStart,]   # the season plots start at plotStart; the window plot uses the full curves
    weeklyWin$HAH3muts <- factor(weeklyWin$HAH3muts, levels = haploLevels)

    # starting prevalences to mark on the plots
    startDF <- growthPlot
    startDF$HAH3muts <- factor(startDF$HAH3muts, levels = haploLevels)
    startDF$date <- startDF$fitFrom_date
    startPlot <- startDF[startDF$date >= plotStart,]   # markers for the season plot (fits starting before the plot edge are not marked)

    plotTitle <- paste(mySubtype, mySeason)

    # plot 1: weekly proportion of each haplotype over the season, fitted curve only over its growth window
    p1 <- ggplot() +
      geom_point(data = weekly_plot, aes(x = date, y = prop, colour = HAH3muts, size = total), alpha = 0.6) +
      geom_line(data = predPlot, aes(x = date, y = pred, colour = HAH3muts, linetype = used), linewidth = 1) +
      geom_vline(xintercept = seasonStart, linetype = "dashed", colour = "grey40") +   # start of the season
      # start_prev: observed prevalence in the first week of the window (diamond); start_prev_fitted: fitted at fitFrom (open circle)
      geom_point(data = startPlot, aes(x = date, y = start_prev, fill = HAH3muts, shape = "Observed, first week"), size = 4, colour = "black") +
      geom_point(data = startPlot, aes(x = date, y = start_prev_fitted, colour = HAH3muts, shape = "Fitted, at fitFrom"), size = 4, stroke = 1.2, fill = NA) +
      scale_shape_manual(name = "Starting prevalence", values = c("Observed, first week" = 23, "Fitted, at fitFrom" = 21),
                         guide = guide_legend(order = 2, override.aes = list(colour = "black", fill = c("grey", NA)))) +
      scale_fill_discrete(guide = "none") +
      scale_size_continuous(range = c(0.5, 3), name = "Sequences\nper week") +
      scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "dashed"), guide = "none") +   # dashed = dropped downstream
      scale_colour_discrete(name = "Haplotype", labels = labelMapShort, guide = guide_legend(order = 1, ncol = 1)) +
      scale_y_continuous(labels = scales::percent) +
      labs(x = "Date", y = "Haplotype frequency", title = plotTitle) +
      theme_minimal(base_size = 14) +
      theme(legend.box = "vertical", legend.key.height = unit(0.5, "cm"), legend.text = element_text(size = 9))
    print(p1)

    save_fig(paste0("figures/Extra_phylosamp_haplotypeGrowth_", mySubtype, "_t", threshold, "_", mySeason, ".jpg"), p1, width = 12, height = 8)

    # plot 2: one panel per haplotype, days since fitFrom (growth window only)
    p2 <- ggplot() +
      geom_point(data = weeklyWin, aes(x = binW, y = prop, size = total), alpha = 0.6) +
      geom_line(data = predDF, aes(x = dayW, y = pred, linetype = used), colour = "firebrick", linewidth = 1) +
      geom_point(data = startDF, aes(x = 0, y = start_prev, shape = "Observed, first week"), size = 3, fill = "grey", colour = "black") +
      geom_point(data = startDF, aes(x = 0, y = start_prev_fitted, shape = "Fitted, at fitFrom"), size = 3, stroke = 1.2, colour = "firebrick", fill = NA) +
      scale_shape_manual(name = "Starting prevalence", values = c("Observed, first week" = 23, "Fitted, at fitFrom" = 21)) +
      scale_size_continuous(range = c(0.5, 3), name = "Sequences\nper week") +
      scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "dashed"), guide = "none") +   # dashed = dropped downstream
      scale_y_continuous(labels = scales::percent) +
      facet_wrap(~HAH3muts, scales = "free", labeller = labeller(HAH3muts = labelMapWrap)) +
      labs(x = "Days since 2nd sequence of the haplotype (fitFrom)", y = "Haplotype frequency", title = plotTitle) +
      theme_minimal(base_size = 12) +
      theme(strip.text = element_text(size = 8))
    print(p2)

    save_fig(paste0("figures/Extra_phylosamp_haplotypeGrowth_window_", mySubtype, "_t", threshold, "_", mySeason, ".jpg"), p2, width = 13, height = 9)

    # plot 3: same as plot 1 on the logit scale, where logistic growth is a straight line
    p3 <- ggplot(weekly_plot, aes(x = date, y = qlogis(pmin(pmax(prop, 0.001), 0.999)), colour = HAH3muts)) +
      geom_point(aes(size = total), alpha = 0.6) +
      geom_line(data = predPlot, aes(x = date, y = qlogis(pred), colour = HAH3muts, linetype = used), linewidth = 1) +
      geom_vline(xintercept = seasonStart, linetype = "dashed", colour = "grey40") +
      scale_size_continuous(range = c(0.5, 3), name = "Sequences\nper week") +
      scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "dashed"), guide = "none") +   # dashed = dropped downstream
      scale_colour_discrete(name = "Haplotype", labels = labelMapShort) +
      labs(x = "Date", y = "logit(haplotype frequency)", title = plotTitle) +
      theme_minimal(base_size = 14)
    print(p3)

    save_fig(paste0("figures/Extra_phylosamp_haplotypeGrowth_logit_", mySubtype, "_t", threshold, "_", mySeason, ".jpg"), p3, width = 11, height = 6)
  }

  droppedAll <- droppedAll[order(droppedAll$season, droppedAll$haplo_id),]
  write.csv(droppedAll, paste0("phylosamp/droppedHaplotypes_", mySubtype, "_t", threshold, ".csv"), row.names = F)
  write.csv(xsectAll, paste0("phylosamp/xsectDetection_", mySubtype, "_t", threshold, ".csv"), row.names = F)

  if(nrow(xsectAll) > 0 & nrow(growthAll) > 0){
    # calibration: predicted probability of detection (binned) vs the share of haplotypes actually detected in UOM
    calib_plot <- function(prob, obs, xlabel){
      d <- data.frame(prob = prob, obs = obs)
      d <- d[!is.na(d$prob),]
      d$bin <- cut(d$prob, breaks = seq(0, 1, 0.1), include.lowest = T)
      calib <- d %>% group_by(bin) %>%
        summarise(n_haplos = n(), predicted = mean(prob), observed = mean(obs), .groups = "drop")
      calib$lower <- sapply(1:nrow(calib), function(i) binom.test(round(calib$observed[i] * calib$n_haplos[i]), calib$n_haplos[i])$conf.int[1])
      calib$upper <- sapply(1:nrow(calib), function(i) binom.test(round(calib$observed[i] * calib$n_haplos[i]), calib$n_haplos[i])$conf.int[2])
      print(calib)
      cat("[phylosamp] Brier score:", mean((d$prob - d$obs)^2), "|", xlabel, "\n")
      ggplot(calib, aes(x = predicted, y = observed)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
        geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.01, colour = "grey50") +
        geom_point(aes(size = n_haplos), colour = "firebrick") +
        scale_size_continuous(name = "Haplotypes\nper bin") +
        scale_x_continuous(limits = c(0, 1), labels = scales::percent) +
        scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
        coord_fixed(ratio = 1) +   # same scale on both axes, so 25% is the same length on x and y
        labs(x = xlabel, y = "Observed share of haplotypes detected in UOM", title = paste(mySubtype, "all seasons")) +
        theme_minimal(base_size = 14)
    }

    pX <- calib_plot(xsectAll$prob_detect_xsect, xsectAll$observed_detected, "Predicted probability of detection in UOM (phylosamp, cross-sectional)")
    print(pX)
    save_fig(paste0("figures/Extra_phylosamp_xsectCalibration_", mySubtype, "_t", threshold, ".jpg"), pX, width = 8, height = 8)

    pS <- calib_plot(xsectAll$prob_detect_sim, xsectAll$observed_detected, "Simulated probability of detection in UOM (resampling the comparator)")
    print(pS)
    save_fig(paste0("figures/Extra_phylosamp_simCalibration_", mySubtype, "_t", threshold, ".jpg"), pS, width = 8, height = 8)

    # phylosamp (analytical) vs simulation
    cmp <- rbind(
      data.frame(scenario = "Cross-sectional (detected in the season)", phylosamp = xsectAll$prob_detect_xsect, simulation = xsectAll$prob_detect_sim),
      data.frame(scenario = "Periodic (detected by the time the haplotype reaches pDetect)",
                 phylosamp = growthAll$prob_detect[growthAll$use_downstream], simulation = growthAll$sim_prob_detect[growthAll$use_downstream]))
    pC <- ggplot(cmp, aes(x = phylosamp, y = simulation)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
      geom_point(alpha = 0.5, colour = "firebrick") +
      scale_x_continuous(limits = c(0, 1), labels = scales::percent) +
      scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
      coord_fixed(ratio = 1) +
      facet_wrap(~scenario, ncol = 2, labeller = label_wrap_gen(35)) +
      labs(x = "phylosamp (analytical)", y = "Simulation (resampling the comparator)", title = paste(mySubtype, "all seasons")) +
      theme_minimal(base_size = 14)
    print(pC)
    save_fig(paste0("figures/Extra_phylosamp_vs_simulation_", mySubtype, "_t", threshold, ".jpg"), pC, width = 11, height = 6)

    # periodic: expected number detected under phylosamp and simulation vs observed
    u <- growthAll[growthAll$use_downstream,]
    cat("[phylosamp] periodic, haplotypes used:", nrow(u), "| observed detected:", sum(u$observed_detected, na.rm = T),
        "| phylosamp expected:", round(sum(u$prob_detect, na.rm = T), 1), "| simulation expected:", round(sum(u$sim_prob_detect, na.rm = T), 1), "\n")
  }

  write.csv(growthAll, paste0("phylosamp/logisticGrowth_", mySubtype, "_t", threshold, ".csv"), row.names = F)
}

fig_finish()   # one pdf (figures/phylosamp.pdf) with the figures of all thresholds
