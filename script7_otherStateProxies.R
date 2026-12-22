# ============================================================================
# script7_otherStateProxies.R
# State-level proxy analysis. Extends the haplotype representativeness
# analysis to all US states and compares each state's detection performance
# against Michigan.
#
# Inputs: *_ALLmuts.rds
# Outputs: bigResultsDF_stateProxyAnalysis_*.csv,
#          haploStats_stateProxyAnalysis_*.csv
# Dependencies: functions_pick_strains_functions.R, state_analysis_functions.R
#
# KNOWN ISSUES:
#   - read_one() function is defined twice (identical copies)
#   - plot_functions.R is sourced but no plot functions are called
#   - Commented-out entropy code blocks (lines ~82-96)
# ============================================================================

# version of script 1,  with state analysis

library(tidyr)
library(dplyr)
require(ggplot2)
require(ggseqlogo)
library(bioseq)
library(ape)
library(stringr)
library(ggpubr)
library(readr)
library(lubridate)
library(reshape2)
library(lubridate)
library(tibble)
library(readr)
library(purrr)
library(pracma) 


rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/")
setwd(rootDir)

source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/functions_pick_strains_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/plot_functions.R")
source("/Users/manonragonnet/Documents/GitHub/Michigan_representativeness/state_analysis_functions.R")



subtypes <- c("H1", "H3")
thresholds <- c(0.2, 0.15, 0.1, 0.05, 0.025, 0.01)   # 0.05 is the main threshold, the rest are sensitivity analyses (this multiplies the run time, use c(0.05) for the main analysis only)
mySeasons <- c(2021, 2022, 2023, 2024, paste(2021:2024, collapse="-"))

writeDir <- paste0(rootDir, "stateProxyAnalysis/")
if(!dir.exists(writeDir)){
  dir.create(writeDir)
}




resultsDF_epi <- data.frame(subtype = "H1", threshold = 0.05, mySeasons = 2021,state = "US",
                            nSeq = 0, nStateSeq= 0,nVarSites= 0, nhighFreqSites= 0, 
                            nHaplo_noState = 0, highfreqMutSites="none")
# UMichEntropy=0, nonMichEntropy = 0, allEntropy=0)
i <- 0


for (subtype in subtypes){
  #read once
  bigMutDF <- readRDS(paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats3/", subtype,"_ALLmuts.rds"))
  cat("[script7] ", subtype, " | loaded RDS | total:", nrow(bigMutDF),
      "| UMich:", sum(bigMutDF$UMich == "UMich"), "| notUOM:", sum(bigMutDF$UMich == "notUOM"), "\n")

  setwd(writeDir)
  
  siteFreqs <- compute_siteFreqs(bigMutDF, excludeMichigan = FALSE)   # site frequencies once per season, reused for every threshold
  
  for (threshold in thresholds){
    for (mySeason in mySeasons){
      if(length(strsplit(as.character(mySeason), "-")[[1]])>1){
        mySeason <- base::strsplit(as.character(mySeason), "-")[[1]]
      }
      
      
      # H1 2021 only has 82 sequences, so it is left out of the pooled H1 seasons (the label stays 2021.2022.2023.2024)
      seasonsUsed <- mySeason
      if(subtype=="H1" & length(mySeason)>1){seasonsUsed <- seasonsUsed[seasonsUsed!="2021"]}
      seasonMutDF <- bigMutDF %>% filter(season %in% seasonsUsed) %>% dplyr::rename(state=location)
      allMutatingSites <- length((getMutList(seasonMutDF, "aapos", myCutoff=1/nrow(seasonMutDF))))
      seasonMutDF2 <- create_mut_df(seasonMutDF,threshold=threshold, mySeason = seasonsUsed, excludeMichigan = FALSE, siteFreqs = siteFreqs) # only sites with some variatiojn are in seaosnMutDF, so need to subset to waht is available there
      
      if(!is.null(seasonMutDF2)){
        cat("[script7] ", subtype, " | threshold", threshold, "| season", paste(mySeason, collapse="."),
            "| total:", nrow(seasonMutDF2),
            "| UMich:", sum(seasonMutDF2$UMich == "UMich"),
            "| notUOM:", sum(seasonMutDF2$UMich == "notUOM"),
            "| nStates:", length(unique(seasonMutDF2$state)), "\n")

        bigStates <- unique(seasonMutDF2$state) #names(table(seasonMutDF2$state)[which(table(seasonMutDF2$state)>=20)])
        
        for (state in bigStates){
          
          runName <- paste0(subtype,"_", state, "_stateProxyAnalysis_t", threshold, "_", paste0(mySeason, collapse="."))
          print(runName)
          
          i<- i+1
          haploDF_state <- haploOrder_pickState(seasonMutDF2, state = state)
          write.csv(haploDF_state, paste0(writeDir, "haploDF_",  runName,".csv"), row.names = F)
          
          ##entropy
          #if(length(seasonMutDF2$HAH3muts[seasonMutDF2$UMich=="UMich"])>0){
          # UMichHaplos <- do.call(rbind, strsplit(seasonMutDF2$HAH3muts[seasonMutDF2$UMich=="UMich"], ""))
          #  UMichEntropy <- round(mean(apply(UMichHaplos, 2, entropyFct)),3)
          #} else {
          #  UMichHaplos <- 0
          #  UMichEntropy <- 0
          #}
          
          
          #otherHaplos <- do.call(rbind, strsplit(seasonMutDF2$HAH3muts[seasonMutDF2$UMich=="notUOM"], ""))
          #nonMichEntropy <- round(mean(apply(otherHaplos, 2, entropyFct)),3)
          #allEntropy <- round(mean(apply(allHaplos, 2, entropyFct)),3)
          
          # stats and results table
          resultsDF_epi[i,] <- c(subtype, threshold, paste(mySeason, collapse = "."),state,
                                 nrow(seasonMutDF2), nrow(seasonMutDF2[seasonMutDF2$state==state,]),
                                 allMutatingSites,nchar(seasonMutDF2$HAH3muts[1]),
                                 nrow(haploDF_state),
                                 paste(seasonMutDF2$highfreqMut[1], collapse= ","))
          #UMichEntropy, nonMichEntropy, allEntropy)
        }
      }
    }
  }
}

write.csv(resultsDF_epi, paste0(writeDir, "bigResultsDF_stateProxyAnalysis_", Sys.Date(), ".csv"), row.names = F)





###############
# 2. detect haplos later -  from script 2
##############


rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/stateProxyAnalysis/")
setwd(rootDir)


resultDFs <- dir()[grep("bigResultsDF_stateProxyAnalysis", dir())]
bigResults <- read.csv(paste0(resultDFs[which.max(as.Date(sub("bigResultsDF_stateProxyAnalysis_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(resultDFs))))]))
bigResults <- bigResults[!is.na(bigResults$subtype),]

subtypes <- unique(bigResults$subtype)
thresholds <- unique(bigResults$threshold)
mySeasons <- unique(bigResults$mySeasons)#2021:2024


for (subtype in subtypes){
  bigMutDF <- readRDS(paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats3/", subtype,"_ALLmuts.rds"))
  setwd(paste0(rootDir))
  dir.create("haplos_perSeason/")
  #grab the correct down samples data
  
  for (threshold in thresholds){
    for (mySeason in mySeasons){
      runName_short <- paste0(subtype,"_stateProxyAnalysis_t", threshold, "_", paste0(mySeason, collapse="."))
      print(runName_short)
      
      highFreqSites <- bigResults$highfreqMutSites[bigResults$subtype==subtype & 
                                                     bigResults$threshold==threshold & bigResults$mySeasons==mySeason]
      if(length(highFreqSites)>0){
        highFreqSites <- as.numeric(strsplit(highFreqSites, " ")[[1]])
        mutDF <- create_mut_df_fromList(bigMutDF, listMut = highFreqSites) # subset every sequence to the set of hgih freq sites
        haplos <- mutDF[,c("label","date", "season", "UMich", "HAH3muts", "location", "highfreqMut" )]
        write.csv(haplos, paste0("haplos_perSeason/",runName_short,"_haplos.csv"), row.names = F)
      }
    }
  }
}




###############
# 3. Haplotype stats - from script 3
##############



rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/stateProxyAnalysis/")

setwd(rootDir)

mySeasons <- unique(bigResults$mySeasons)


haploStatsDF <- data.frame(subtype =NA, threshold=0, season = NA, state=NA,
                           p90=0,p50=0,topXinState = 0,ofTop50_nMissingInState = 0,ofTop90_nMissingInState = 0,
                           sumPropStrains_inState = 0,sumPropStrains_missingState = 0)
i <- 0
for (thisSubtype in subtypes){
  
  setwd(rootDir)
  
  for (thisThreshold in thresholds){
    for (thisSeason in mySeasons){
      
      runName_short <- paste0(thisSubtype,"_stateProxyAnalysis_t", thisThreshold, "_", paste0(thisSeason, collapse="."))
      print(runName_short)
      #subset df to see which states were processed
      states <- bigResults %>%  dplyr::filter(subtype == thisSubtype, threshold == thisThreshold, mySeasons == thisSeason) %>%pull(state)
      states <- unique(states)
      
      # same file for every state, so read once here
      fullHaploinfo_fileName <- paste0("haplos_perSeason/",runName_short , "_haplos.csv")
      fullHaploinfo <- read.csv(fullHaploinfo_fileName)
      names(fullHaploinfo)[ names(fullHaploinfo)=="location"] <- "state"
      
      for (state in states){
        
        
        i <- i+1
        runName <- paste0(thisSubtype,"_", state, "_stateProxyAnalysis_t", thisThreshold, "_", paste0(thisSeason, collapse="."))
        print(runName)
        
        haploDF <- read.csv(paste0("haploDF_", runName,".csv"))
        
        
        #update with haplos that were detected at a later date
        # identify the correct file
        # if(mySeason != "2021.2022.2023.2024"){
        
        haploDF_v2 <- fill_in_earlierHaplos_allStates(haploDF, fullHaploinfo, mySeason=thisSeason, mystate = state)
        
        
        write.csv(haploDF_v2, paste0(rootDir,  "/haploDF_", runName,"_v2.csv"), row.names = F)
        
        # what would be more informative, below, than the number of syrains not in michigan, is the proportion that they represent
        # X% of strains have a Michigan haplo match, X% f srains do not
        
        haploStatsDF[i,] <-  c(thisSubtype, thisThreshold, paste(thisSeason, collapse = "."),state,
                               unlist(haplotype_stats_otherStates(haploDF_v2)))      }
    }
  }
}

write.csv(haploStatsDF, paste0(rootDir, "bigHaploStatsDF_stateProxyAnalysis_", Sys.Date(), ".csv"), row.names = F)



############
# change in delays and prop detected
###########

#want to show X axis : proportion sampled
#y axis : number of NAs, delay in detection



rootDir <- "/Users/manonragonnet/Library/CloudStorage/OneDrive-Personal/Projects/LauringLab/Representativeness/haplo_stats4/stateProxyAnalysis/"
setwd(rootDir)

myFiles <- list.files(pattern = "haploDF.*_v2", recursive = TRUE)
#myFiles <- myFiles[grep("Michigan", myFiles)]

read_one <- function(p) {
  read_csv(p, col_types = cols(USseason_dominant = col_character())) |>
    mutate(source_file = basename(p))
}

all_data <- map_dfr(myFiles, read_one)


all_data$season <- all_data$USseason_dominant
all_data$subtype <- unlist(lapply(all_data$source_file, function(x) {paste0("H", strsplit(strsplit(x, "_H")[[1]][2], "_")[[1]][1])}))
all_data$threshold <- sub(".*t([0-9.]+).*", "\\1", all_data$source_file)



all_data <- all_data %>% mutate(detected  = ifelse(!is.na(delay),1,0))

# drop h1 2021 and weird
table(all_data$USseason_dominant, all_data$subtype, all_data$threshold)
dropLines1 <- which(all_data$subtype=="H1" & all_data$USseason_dominant=="2021")
dropLines2 <- which(is.na(all_data$firstUSDate))  # weird result here with H1 2021 0.005 to check # fixed, should be empty

all_data <- all_data[- c(dropLines1, dropLines2),]
all_data$WEEK <- MMWRweek(all_data$firstUSDate)$MMWRweek
table(all_data$firstUS_season, all_data$subtype, all_data$threshold)

write.csv(all_data, paste0(rootDir, "/haploStats_stateProxyAnalysis_", Sys.Date(), ".csv"), row.names = F)



# stat comparison btw each state and michigan

reps <- 10

rootDir <- paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats4/stateProxyAnalysis/")
setwd(rootDir)

writeDir <- paste0(rootDir, "reps")
if(!dir.exists(writeDir)){
  dir.create(writeDir)
}


resultDFs <- dir()[grep("bigResultsDF_stateProxyAnalysis", dir())]
bigResults <- read.csv(paste0(resultDFs[which.max(as.Date(sub("bigResultsDF_stateProxyAnalysis_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(resultDFs))))]))
bigResults
bigResults <- bigResults[complete.cases(bigResults),]#bigResults[!is.na(bigResults$subtype),]


resultsDF_reps <- data.frame(subtype = "H1", state = "Alabama", threshold = 0.05, mySeasons = 2021, rep=1, nStateSeq=0,
                             nSeq = 0, nMichSeq= 0,nVarSites= 0, nhighFreqSites= 0, 
                             nHaplo_noMich = 0, highfreqMutSites="none")

library(parallel)
nCores <- max(1, detectCores()-1)
RNGkind("L'Ecuyer-CMRG")   # so that the parallel replicates get different random numbers
set.seed(2026)

dir.create(paste0(writeDir, "/haplos_perSeason/"))
resultsList <- list()
for (subtype in unique(bigResults$subtype)){
  
  bigMutDF <- readRDS(paste0("/Users/manonragonnet/OneDrive/Projects/LauringLab/Representativeness/haplo_stats3/",  subtype,"_ALLmuts.rds"))
  
  for (threshold in unique(bigResults$threshold)){
    
    # one task = one state and one replicate. Tasks run in parallel
    tasks <- expand.grid(state = unique(bigResults$state), rep = 1:reps, stringsAsFactors = F)
    
    runStateRep <- function(taskNumber){
      state <- tasks$state[taskNumber]
      rep <- tasks$rep[taskNumber]
      
      # have to sample across all seasons, with numbers that match each season independently
      samplingFreq <- bigResults[bigResults$subtype==subtype & bigResults$threshold==threshold & bigResults$state==state,c("mySeasons", "nStateSeq")]
      samplingFreq <- samplingFreq[samplingFreq$mySeasons %in% 2021:2024,]
      bigMutDF_ds <- keepMich_n(mutDF=bigMutDF, mySamplingFreq=samplingFreq)
      cat("[script7-reps] ", subtype, " | state", state, "| rep", rep,
          "| after downsample | total:", nrow(bigMutDF_ds),
          "| UMich:", sum(bigMutDF_ds$UMich == "UMich"),
          "| notUOM:", sum(bigMutDF_ds$UMich == "notUOM"), "\n")
      
      repRows <- list()
      for (mySeason in unique(bigResults$mySeasons)){
        
        if(length(strsplit(as.character(mySeason), "\\.")[[1]])>1){
          mySeason <- base::strsplit(as.character(mySeason), "\\.")[[1]]
        }
        
        runName <- paste0(subtype,"_", state,
                          "_rep", rep, "_t", threshold ,"_", paste0(mySeason, collapse="."))
        
        stateSeq <- samplingFreq$nStateSeq[samplingFreq$mySeasons==paste0(mySeason, collapse=".")]
        # note in current form, I am not running stats on multi season data, only season by season
        
        if(length(stateSeq)>0){
          
          # H1 2021 only has 82 sequences, so it is left out of the pooled H1 seasons (the label stays 2021.2022.2023.2024)
          seasonsUsed <- mySeason
          if(subtype=="H1" & length(mySeason)>1){seasonsUsed <- seasonsUsed[seasonsUsed!="2021"]}
          seasonMutDF <- bigMutDF_ds %>% filter(season %in% seasonsUsed)
          allMutatingSites <- length((getMutList(seasonMutDF, "aapos", myCutoff=1/nrow(seasonMutDF))))
          seasonMutDF2 <- create_mut_df(seasonMutDF,threshold = threshold, mySeason = seasonsUsed, excludeMichigan = FALSE)
          
          if(!is.null(seasonMutDF2)){
            haploDF_noMich <- haploOrder(seasonMutDF2, inclMich = F)
            write.csv(haploDF_noMich, paste0(writeDir, "/haploDF_noMich_", runName,".csv"), row.names = F)
            
            # haplotypes of every sequence (all seasons) at this season's sites, for detecting haplotypes in other seasons later
            # done here so the big downsampled table does not have to be written to disk and read back
            if(length(mySeason)==1){
              highFreqSites <- as.numeric(strsplit(seasonMutDF2$highfreqMut[1], " ")[[1]])
              mutDF <- create_mut_df_fromList(bigMutDF_ds, listMut = highFreqSites) # subset every sequence to the set of hgih freq sites
              haplos <- mutDF[,c("label","date", "season", "UMich", "HAH3muts", "location", "highfreqMut" )]
              write.csv(haplos, paste0(writeDir, "/haplos_perSeason/",runName,"_haplos.csv"), row.names = F)
            }
            
            repRows[[length(repRows)+1]] <- data.frame(subtype = subtype, state = state, threshold = threshold, mySeasons = paste(mySeason, collapse = "."),
                                                       rep = rep,
                                                       nStateSeq = stateSeq, nSeq = nrow(seasonMutDF2), nMichSeq = nrow(seasonMutDF2[seasonMutDF2$UMich=="UMich",]),
                                                       nVarSites = allMutatingSites, nhighFreqSites = nchar(seasonMutDF2$HAH3muts[1]),
                                                       nHaplo_noMich = nrow(haploDF_noMich),
                                                       highfreqMutSites = paste(seasonMutDF2$highfreqMut[1], collapse= ","))
          }
        }
      }
      do.call(rbind, repRows)
    }
    resultsList[[length(resultsList)+1]] <- do.call(rbind, mclapply(seq_len(nrow(tasks)), runStateRep, mc.cores = nCores))
  }
}
resultsDF_reps <- do.call(rbind, resultsList)
write.csv(resultsDF_reps, paste0(rootDir, "/reps/bigResultsDF_wReps_", Sys.Date(), ".csv"), row.names = F)



###############
# 2. detect haplos later -  from script 2
##############

setwd(paste0(rootDir, "/reps"))


resultDFs <- dir()[grep("bigResultsDF_wReps", dir())]
bigResults <- read.csv(paste0(resultDFs[which.max(as.Date(sub("bigResultsDF_wReps_(\\d{4}-\\d{2}-\\d{2})\\.csv", "\\1", basename(resultDFs))))]))
bigResults <- bigResults[!is.na(bigResults$subtype),]

subtypes <- unique(bigResults$subtype)
thresholds <- unique(bigResults$threshold)
states <- unique(bigResults$state)   # was "Michigan" only, but the AUC comparison in script8 needs the replicates for every state
reps <- max(bigResults$rep)
mySeasons <- 2021:2024


# the haplos_perSeason files for the replicates are now written in the loop above, so the downsampled tables
# do not have to be saved and read back in



setwd(paste0(rootDir, "/reps/"))

mySeasons <- unique(bigResults$mySeasons)


haploStatsDF <- data.frame(subtype =NA, threshold=0, season = NA, state = NA, rep=1,
                           p90noMich=0,p50noMich=0,topXinMich_noMich = 0,ofTop50_nMissingInMich_noMich = 0,ofTop90_nMissingInMich_noMich = 0,
                           sumPropStrains_inMich_noMich = 0,sumPropStrains_missingMich_noMich = 0)
i <- 0
for (subtype in subtypes){
  for (state in states){
    for (threshold in thresholds){
      for (rep in 1:reps){
        
        for (mySeason in mySeasons){
          
          i <- i+1
          runName <- paste0(subtype,"_", state, "_rep", rep, "_t", threshold, "_", paste0(mySeason, collapse="."))
          print(runName)
          
          if(file.exists(paste0("haploDF_noMich_", runName,".csv"))){
            
            
            haploDF_noMich <- read.csv(paste0("haploDF_noMich_", runName,".csv"))
            
            
            #update with haplos that were detected at a later date
            # identify the correct file
            if(mySeason != "2021.2022.2023.2024"){
              
              fullHaploinfo_fileName <- paste0("haplos_perSeason/",runName , "_haplos.csv")
              fullHaploinfo <- read.csv(fullHaploinfo_fileName)
              
              haploDF_noMich2 <- fill_in_earlierHaplos(haploDF_noMich, fullHaploinfo, mySeason = mySeason)
              
            } else {
              haploDF_noMich2 <- haploDF_noMich
            }
            
            write.csv(haploDF_noMich2, paste0(rootDir, "/reps/haploDF_noMich_", runName,"_v2.csv"), row.names = F)
            
            
            # what would be more informative, below, than the number of syrains not in michigan, is the proportion that they represent
            # X% of strains have a Michigan haplo match, X% f srains do not
            
            haploStatsDF[i,] <-  c(subtype, threshold, paste(mySeason, collapse = "."),state, rep,
                                   unlist(haplotype_stats(haploDF_noMich2)))
          }
        }
      }
    }
  }
}
write.csv(haploStatsDF, paste0(rootDir, "/reps/bigHaploStatsDF_wReps_", Sys.Date(), ".csv"))

# combine all data for the reps analysis

setwd(paste0(rootDir, "reps/"))

myFiles <- list.files(pattern = "haploDF.*_v2", recursive = TRUE)
#myFiles <-myFiles[grep("Michigan", myFiles)]

read_one <- function(p) {
  read_csv(p, col_types = cols(USseason_dominant = col_character())) |>
    mutate(source_file = basename(p))
}

all_data2 <- map_dfr(myFiles, read_one)


all_data2$season <- all_data2$USseason_dominant
all_data2$subtype <- unlist(lapply(all_data2$source_file, function(x) {paste0("H", strsplit(strsplit(x, "_H")[[1]][2], "_")[[1]][1])}))
all_data2$threshold <- sub(".*t([0-9.]+).*", "\\1", all_data2$source_file)
all_data2$rep <- sub(".*rep([0-9.]+).*", "\\1", all_data2$source_file)
all_data2$thisState <- unlist(lapply(all_data2$source_file, function(x) {strsplit(x, "_")[[1]][4]}))
all_data2 <- all_data2 %>% mutate(detected  = ifelse(!is.na(delay),1,0))

write.csv(all_data2, paste0(rootDir, "/reps/haploStats_stateProxyAnalysis_MichReps_", Sys.Date(), ".csv"), row.names = F)


