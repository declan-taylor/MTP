# This script runs all of the other scripts needed to replicate my analysis.
# I use relative file paths so be sure to set your working directory to the top
# of this repository's tree if you haven't already!

# 1. clear the environment
rm(list=ls())

# 2.set up the veg dataframes
source("./scripts/vegData.R")
