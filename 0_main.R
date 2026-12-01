## new script ##################################################################
cat("\014")      # clear the console
rm(list = ls())  # remove all variables
graphics.off()   # close all plots
set.seed(2025)   # fix randomness
t0 <- Sys.time() # start time
library(tidyverse)

## new folder ##################################################################
unlink(    paste0("figure-temp/"), recursive = TRUE) # Delete the folder and its contents
dir.create(paste0("figure-temp/"), recursive = TRUE) # Create the new folder
savefile <- TRUE                                     # whether to save figures

## source scripts ##############################################################

# load data
source("1-load_data-nssp.R")
source("1-load_data-nrevss.R")
df_data <- rbind(df_nssp, df_nrevss)

# plot data
source("1-plot_data.R")

# correlation analysis
source("2-correlation_analysis.R")

# GLMM
source("3-glmm-univariate.R")
