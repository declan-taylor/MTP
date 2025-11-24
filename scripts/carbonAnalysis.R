# CARBON DATA ANALYSIS -----------------------------------------------------------
#' @Description: The code and notes involved in analyzing the carbon data. If 
#' you haven't already, open the sidebar to navigate this script. It is 
#' reasonably laid out, but very long.
#' One notable difference from the vegetation data is that I left the carbon data
#' in long form, so each model involves an initial filtering step on the 
#' dataframe before variables are selected.
#' 
#' 
#' PRAGMATIC WORKFLOW
#' 1. There is a well defined idea in the literature that if a candidate model has an AIC that is at least two smaller than another, it is a clear winner and should be used. *What about AICc???*
#' 2. If there is not a clear winner, but top contenders are nested, and LRT may be able to decide a winner from the candidates.
#' 3. If an LRT is not viable, and AIC are super similar, you just gotta pick.

#' @Author Declan Taylor
#' @Date 02 April 2024


# 1. Load packages -------------------------------------------------------------

library(lattice)
library(glmmTMB)
library(performance)
library(DHARMa)
library(emmeans)

## 1.1 Load function  ----
## From Zuur 2016 to make a plot for examining covariates
explore_variables <- function(data, response_var_as_string, var_list){
  Z <- as.vector(as.matrix(data[, var_list]))
  
  MyNames <- names(data[, var_list])
  
  Y10 <- rep(data[[response_var_as_string]],
             length(MyNames)) #Setup the data in vector format for the xyplot
  
  ID10 <- rep(MyNames, each = length(data[[response_var_as_string]]))
  
  xyplot(Y10 ~ Z | ID10, col = 1,
         strip = function(bg='white',...) strip.default(bg='white',...),
         scales = list(alternating = T,
                       x = list(relation = "free"),
                       y = list(relation = "same")),
         xlab = "Covariates, RF rep 4 removed",
         par.strip.text = list(cex = 0.8),
         ylab = paste(response_var_as_string),
         panel=function(x, y, subscripts,...){
           panel.grid(h =- 1, v = 2)
           panel.points(x, y, col = 1, pch = 16)
           panel.loess(x, y, span = 0.7, col=1, lwd=2)
         })
}

## 1.2 Load data ----
source("./scripts/carbonData.R")

#  ——————————————---------------------------------------------------------------
# 2. Carbon tables  -----------------------------------------------------------


## 2.1 total table ----

totalC_table <- 

# Make the dataframe
  carbon %>%
  
  # sum C reservoirs and average across replicates
  summarise(C = mean(
    rowSums(across(liveRoot_lrg:deadTree_sm), na.rm = TRUE)),
            .by = c(location, treatment,year, meas_seq)) %>%
  
  # change names and spread the years to columns
  mutate(year = gsub(" post", "", year),
         year = gsub("-logging", "", year)) %>%
  
  # wider so years are horizontal
  pivot_wider(names_from = year,
              names_glue = "{.value}_{year}",
              values_from = C,
              id_cols = c(location, treatment)) %>%
  mutate(total_change = C_3yr - C_pre,
         succession = C_3yr - C_1yr,
         `pre / 3yr_ratio` = C_3yr / C_pre) %>%
  
  # Wider again so treatments are beside each other
  pivot_wider(names_from = treatment,
              names_glue = "{treatment}_{.value}",
              values_from = C_pre:`pre / 3yr_ratio`)

# Make the table
totalC_gt <- totalC_table %>% gt(rowname_col = "location")

# More table formatting: add spanning headers
totalC_gt <- reduce(
    c("clearcut", "seed tree", "30% retention", "60% retention", "control"),
    .init = totalC_gt,
    .f = function(tbl, trt) {
      tbl %>%
        tab_spanner(
          label   = trt,
          id = paste0("sp_", trt),
          columns = starts_with(paste0(trt, "_"))
        )
    }
  ) %>%
  # Strip the treatment from label names
  cols_label(.list = setNames(
    nm = names(totalC_table)[names(totalC_table) != "location"],                  # original names
    object = names(totalC_table)[names(totalC_table) != "location"] %>%          # cleaned names
      str_replace("^[^_]+_", "")                                 # remove "<trt>_"
  )
  ) %>%
  # reduce the number of decimal points
  fmt_number(
    columns = everything(),
    decimals = 1)

gtsave(totalC_gt, "totalC_table.html", path = "./tables")

## 2.2 above ground and component tables ----



## 2.3 below ground and component tables ----


#  ——————————————---------------------------------------------------------------
# 3. Carbon models  -----------------------------------------------------------

## Prep data for models ----
# Separate the pre-treatment values to their own-columns.

C <- left_join(
  
  # Post-logging data
  filter(groupedC, meas_seq != 0),
  
  # Pre-logging data
  groupedC %>%
    filter(meas_seq == 0) %>%
    rename_with(~ paste0("pre_", .x), roots:dead_trees) %>% # Add a "pre-" prefix to each of the response variables
    select(-c(meas_seq, harvest, canopy)), # Drop redundant ID columns
  by = c("location", "rep", "treatment", "retention", "NFI_id", "AHM")
)


## 3.1 Live Trees  -------------------------------------------------------------

### 3.1.1 visualization ----
boxplot(C$live_trees) # 4 highest-C readings are beyond the whiskers; fit within range of what the MK data should be.

hist(C$live_trees, breaks=30) # very zero inflated
ggplot(C, aes(x = live_trees)) + 
  geom_density() + 
  theme_classic() # response variable is slightly left skewed & bimodal
shapiro.test(C$live_trees) # p = 2.3e-15
summary(C$live_trees) # mean = 41.4
qqnorm(C$live_trees)
qqline(C$live_trees) # Totally whack.

explore_variables(C, "live_trees", c("AHM","canopy", "retention", "pre_live_trees", "roots", "ff", "dead_trees", "understory", "debris"))
# Appears to correlate positively with canopy cover, negatively with AHM, positivley with retention.
# Raises some flags about outliers in dead trees and roots.

ggplot(aes(x = treatment,
           y = live_trees,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE)

# Colinearity
# If you have categorical predictions, you will get generalized VIFs (GVIFs).
car::vif(lm(live_trees ~ scale(AHM) * treatment + pre_live_trees, data = C), type = 'predictor') # nothing >= 5.

### 3.1.2 candidate models -----------------------------------------------------

# live trees model. distr: zi-gamma, inv gaussian, tweedie, skew normal, 
live.trees.ziG <- glmmTMB(live_trees ~ scale(AHM) * treatment + pre_live_trees + meas_seq + (1|location/rep),
                         data = C,
                         family = ziGamma(link = "inverse"),
                         ziformula = ~ treatment,
                         REML = FALSE,
                         na.action = "na.fail")

rm(live.trees.ziG)


live.trees.twee <- glmmTMB(live_trees ~ scale(AHM) * treatment + pre_live_trees + meas_seq + (1|location/rep),
                           data = C,
                           family = tweedie(),
                           ziformula = ~ AHM,
                           REML = FALSE,
                           na.action = "na.fail")

summary(live.trees.twee)

hist(resid(live.trees_trim), breaks = 30, main = "Residual Distribution", col = "lightblue")

sim <- simulateResiduals(live.trees.twee)
plot(sim)

live.trees_trim <- glmmTMB(live_trees ~ scale(AHM) * treatment + pre_live_trees + meas_seq + (1|location/rep),
                           data = C %>%
                             filter(!NFI_id %in% c(2507001, 2509014)),
                           family = tweedie(),
                           ziformula = ~ AHM * treatment,
                           REML = FALSE,
                           na.action = "na.fail")

summary(live.trees_trim)

live.trees.skN <- glmmTMB(live_trees ~ scale(AHM) * treatment + pre_live_trees + meas_seq + (1|location/rep),
                          data = C,
                          family = skewnormal(link = "identity"),
                          ziformula = ~ treatment,
                          REML = FALSE)


### 3.1.3 validation ----

check_model(live.trees.twee)
check_model(total.shannon.2) # worse linearity

anova(live.trees.twee, total.shannon, test = "Chisq") # p-value = 0.7279, AIC of total.shannon is much lower.

# linear residuals examination:
hist(resid(live.trees.twee), breaks = 30, main = "Residual Distribution", col = "lightblue")
hist(resid(total.shannon.2), breaks = 30, main = "Residual Distribution", col = "lightblue")

sim <- simulateResiduals(live.trees.twee)
sim.2 <- simulateResiduals(total.shannon.2)
plot(sim)
plot(sim.2)

plotResiduals(sim, form = C$live_trees)

testCategorical(sim, catPred = shannon$AHM)
testCategorical(sim.2, catPred = shannon$treatment)

testDispersion(sim)
testOutliers(sim)

# Q-Q plot
qqnorm(resid(total.shannon))
qqline(resid(total.shannon), col = "red")
shapiro.test(resid(total.shannon)) # p = 0.1. Residuals are normal
check_model(total.shannon) 


### 3.1.4 model selection ----
# Models appear heteroscedastic. total.shannon has by far the lowest AIC. 
compare_performance(total.shannon, total.shannon.2, total.shannon.3, total.shannon.4) # Keep total.shannon or .2.

MuMIn::dredge(total.shannon) # Full model looking good, second best, includes AHM, insignificant difference to AIC.
MuMIn::dredge(total.shannon.2) # Interaction term indicates lower AICc (299 vs 292). 

summary(total.shannon.2) # AHM/treatment interactions are insignificant (p > 0.3).
rm(list = ls(pattern = "total.shannon."))


### 3.1.5 final model ----------------------------------------------------------

# Using total.shannon as the final model:

summary(total.shannon)

# Results table for stimates and standard error in the model.
broom.mixed::tidy(
  total.shannon, effects = "fixed") %>%  # conflict between broom and MuMIn??
  mutate(std_est = estimate / std.error) # Standardization: β / SE(β)

car::Anova(total.shannon)

shannon.tot.emm <- emmeans(total.shannon, ~ treatment)
pairs(shannon.tot.emm)

#' Significant pairwise comparisons: 30 with control, seed tree with control 
#' (both are higher). Control-clearcut is almost significant with clearcut 
#' having higher shannon

# Significance matrix (p-values in upper triangle, differences in lower):
pwpm(shannon.tot.emm)

# Effect sizes, maybe lets not go this route.
eff_size(shannon.tot.emm)