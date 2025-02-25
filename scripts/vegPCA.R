# Learning PCA off the `iris` dataset.-------
## Tutorial: https://tgmstat.wordpress.com/2013/11/28/computing-and-visualizing-pca-in-r/#ref1

library(tidyverse)
library(stats)
library(devtools)

conflicted::conflict_prefer("filter", "stats")
conflicted::conflict_prefer("lag", "stats")

library(ggfortify)
library(ggplot2)
install.packages("PCAtools")
library(PCAtools)


# Perform PCA with base R and ggFortify
pca_result <- prcomp(iris[,1:4], center = TRUE, scale. = TRUE)
autoplot(pca_result, data = iris, colour = 'Species', frame = TRUE, frame.type = 'norm') # Plot PCA with species grouping

library(PCAtools)

# Run PCA 
p <- pca(iris[,1:4], metadata = NULL, center = FALSE, scale = TRUE)

# Plot with variable grouping
PCAtools::biplot(p, showLoadings = TRUE, ellipse = TRUE)
# Standardize the data: 
## center = subtract mean
## scale = divide by standard deviation

# Remove preference for {stats} functions over {dplyr}:
conflicted::conflict_prefer("filter", "dplyr")
conflicted::conflict_prefer("lag", "dplyr")

#veg_all <- left_join(veg,
#                     climateNFI,
#                     by = c("NFI_id", "treatment"))

veg_shannon %>%
  filter(is.na(MAT ))

veg_shannon <- groupShannon %>%
  mutate(retention = as.numeric(case_when(
    treatment == "30% retention" ~ 0.3,
    treatment == "60% retention" ~ 0.6,
    treatment == "clearcut" ~ 0,
    treatment == "control" ~ 1,
    treatment == "seed tree" ~ 0.1,
  ))) %>%
  select(richness, shannon, retention, MAT, MAP)

# ALL VEG PCA
vegPCA <- prcomp(groupShannon %>%
                      mutate(retention = as.numeric(case_when(
                        treatment == "30% retention" ~ 0.3,
                        treatment == "60% retention" ~ 0.6,
                        treatment == "clearcut" ~ 0,
                        treatment == "control" ~ 1,
                        treatment == "seed tree" ~ 0.1,
                      ))) %>%
                      filter(vegGroup != "CONIFER GERMINANT") %>%
                      select(richness, shannon, retention, MAT, MAP), 
                    center = TRUE, 
                    scale. = TRUE)

autoplot(vegPCA, data = groupShannon %>%
           filter(vegGroup != "CONIFER GERMINANT"), 
         colour = 'vegGroup', shape = 'treatment',
         loadings = TRUE, #loadings.colour = 'blue',
         loadings.label = TRUE, loadings.label.size = 3,
         frame = TRUE, 
         frame.type = 'norm') +
  theme_bw()# Plot PCA with species grouping

# BRYOID
bryoidPCA <- prcomp(groupShannon %>%
                   mutate(retention = as.numeric(case_when(
                     treatment == "30% retention" ~ 0.3,
                     treatment == "60% retention" ~ 0.6,
                     treatment == "clearcut" ~ 0,
                     treatment == "control" ~ 1,
                     treatment == "seed tree" ~ 0.1,
                   ))) %>%
                   filter(vegGroup != "CONIFER GERMINANT",
                          vegGroup == "BRYOID") %>%
                   select(richness, shannon, MAT, MAP), 
                 center = FALSE, 
                 scale. = TRUE)

autoplot(bryoidPCA, data = groupShannon %>%
           filter(vegGroup != "CONIFER GERMINANT",
                  vegGroup == "BRYOID"), 
         colour = 'treatment', shape = 'treatment',
         loadings = TRUE, #loadings.colour = 'blue',
         loadings.label = TRUE, loadings.label.size = 3,
         frame = TRUE, 
         frame.type = 'norm') +
  theme_bw()# Plot PCA with species grouping

