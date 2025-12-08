#' HYPOTHESIS: The recovery of above and belowground carbon stocks will increase 
#' with the proportion of forest retained and preharvest carbon stocks, particularly
#' in more humid climates.
#'
#' How do we assess the **recovery** of carbon?
    #' Initial idea was modelling meas_seq, but lack of interactions mean that 
    #' we're not seeing the slope of meas_seq vary.
#' 
#' MODEL an ADDITIONAL INTERACTION
#' The model becomes rank-deficcient because there are no controls in year 1. We need to drop the controls in this scenario.
above.total <- glmmTMB(above_total ~ scale(AHM) * treatment * meas_seq + scale(pre_above_total) + (1 | location/rep),
                       family = tweedie(link="log"),
                       data = filter(C, treatment != "control"))
#'The model's won't converge on a three-way interaction very easily. Thomson and
#'I talked about going this route and came to the "+" fixed effect as a result.
#'

# 1. Calculate Recovery -------------------------------------------------------------
    #' as an annualized subtraction, resistant to small changes in small pools yr 3 - yr 1. Divided by Δy.
    #' In these scenarios, we will need to again drop the controls because there is no year 1.

deltaC <- 
  groupedC %>%
  
  left_join(veg %>%
              mutate(yyyy = as.numeric(substr(date, 1, 4))) %>%
              distinct(NFI_id, meas_seq, yyyy),
            by = c("NFI_id", "meas_seq")) %>%
  
  # Paste in a value for the missing 2502002 in veg.  
  mutate(yyyy = case_when(NFI_id == 2502002 & meas_seq == 1 ~ 2019,
              .default = yyyy)) %>%
  
  # Pull out the pre-logging data and create the subtraction
  filter(meas_seq != 0 & treatment != "control") %>%
  filter(NFI_id != 2504001) %>%
  
  ungroup() %>%
  
  # subtract 3 (or 4)y-after by 1y-post.
  summarise(
    across(roots:yyyy,
           ~ .[meas_seq == 2] - .[meas_seq == 1]),
    .by = c(location, rep, treatment, retention, NFI_id, AHM))%>%
    
  # annualize the carbon deltas
  mutate(across(roots:total,
                ~ . / yyyy)) %>%
  select(-c(yyyy)) %>%
  
  # Join the pre-logging data  
  left_join(groupedC %>%
      filter(meas_seq == 0) %>%
      rename_with(~ paste0("pre_", .x), roots:total), # Add a "pre-" prefix to each of the response variables
    by = c("location", "rep", "treatment", "retention", "NFI_id", "AHM")
  ) 



# 2. Recovery C models by pool  -----------------------------------------------------------
## 2.1 Total Carbon -------------------------------------------------------------

### 2.1.1 visualization ----
boxplot(deltaC$total) # some outliers, one particularly high, but real, matches across years.

hist(deltaC$total, breaks=30) # strong right skew
summary(deltaC$total) # no 0s! min = 18.6

explore_variables(deltaC, "total", c("AHM","canopy", "retention", "pre_total", "roots", "ff", "dead_trees", "understory", "debris"))
# Lowers with AHM, increases with retention slightly, no discernible canopy trend.

ggplot(aes(x = AHM,
           y = total,
           colour = meas_seq,
           group = meas_seq),
       data = deltaC)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # more carbon year 2 than 1, decreases with AHM.

car::vif(lm(total ~ scale(AHM) * treatment + pre_total, data = deltaC), type = 'predictor') # nothing > 2.1

### 2.1.2 candidate models -----------------------------------------------------

# Gamma, pretty good shape match?
m.Gam <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq + 
                   (1|location/rep),
                 family = Gamma(link="log"),
                 data = deltaC,
                 REML = FALSE)

# log-normalized gaussian to address right-skew 
m.logN <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq +
                    (1 | location/rep),
                  data = deltaC,
                  family = lognormal(link = "log"),
                  REML = FALSE)
# non-log normalized for comparison
m.N <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq +
                 (1 | location/rep),
               data = deltaC,
               family = gaussian(),
               REML = FALSE)

# Tweedie, just spinning it's wheels / timing out.
m.twee <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq + 
                    (1 | location/rep),
                  family = tweedie(),
                  data = deltaC,
                  REML = FALSE)

### 2.1.3 validation ----
# m.logN, m.N, m.Gam

performance::check_collinearity(m.logN, interaction = FALSE)

# linear residuals examination:
hist(resid(m.Gam), breaks = 30, main = "Residual Distribution", col = "lightblue") # logN looks the best, the other two are outlier-affected.

sim.Gam <- simulateResiduals(m.Gam)
sim.N <- simulateResiduals(m.N)
sim.logN <- simulateResiduals(m.logN)

plot(sim.Gam) # mGam the best

testCategorical(sim.logN, catPred = m.logN$frame$treatment) #all pass
testDispersion(m.logN) # std normal is worst
testOutliers(sim.logN) # Gam & logN are the best

# Go with gamma as it better suits glmm philosophy.

### 2.1.4 model reduction ----

attr(terms(m.Gam), "term.labels")
#View(
candidate_models_table(m.Gam,
                       "scale(AHM):treatment", "scale(pre_total)", "meas_seq") #drop_interaction is best as long as sensitivity checks are done.
#)
total <- glmmTMB(total ~ scale(AHM) + treatment + scale(pre_total) + meas_seq + 
                   (1|location/rep),
                 family = Gamma(link="log"),
                 data = deltaC)
summary(total)

### 2.1.5 total carbon analysis ----

# Marginal means averaged over distribution of AHM
total.emm <- emmeans(total, ~ treatment)
pairs(total.emm)

pwpp(total.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)


## 2.2 Aboveground total  -------------------------------------------------------------

### 2.2.1 visualization ----
boxplot(deltaC$above_total) # some outliers, one particularly low, but real.

hist(log(deltaC$above_total), breaks=30) # very left skewed.
summary(deltaC$above_total) #no-zeroes, large negative numbers

explore_variables(deltaC, "above_total", c("AHM","canopy", "retention", "pre_above_total", "live_trees", "ff", "dead_trees", "understory", "debris"))
# Likely in large part driven by the live trees.

ggplot(aes(x = AHM,
           y = above_total,
           colour = meas_seq,
           group = meas_seq),
       data = deltaC)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE)

performance::check_collinearity(lm(above_total ~ scale(AHM) * treatment + pre_above_total, data = deltaC), type = 'predictor') # nothing > 2.

### 2.2.2 candidate models -----------------------------------------------------

m.Gam <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) + 
                   meas_seq + (1|location/rep),
                 family = Gamma(link="log"),
                 dispformula = ~ treatment,
                 data = deltaC,
                 REML = FALSE)

# Log normal (gaussian w log-link)
deltaC$above_total_shift <- deltaC$above_total + 0.001

m.logN <- glmmTMB(above_total_shift ~ scale(AHM) * treatment + scale(pre_above_total) +
                    meas_seq + (1 | location/rep),
                  family = gaussian(link="log"),
                  data = deltaC,
                  REML = FALSE)

# Tweedie
m.twee <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) 
                  + meas_seq + (1 | location/rep),
                  family = tweedie(link="log"),
                  dispformula = ~ treatment,
                  data = deltaC,
                  REML = FALSE)

### 2.2.3 validation ----
#m.twee, m.logN, m.Gam

performance::check_collinearity(m.twee, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee has very thin tails

sim.twee <- simulateResiduals(m.twee)
sim.Gam <- simulateResiduals(m.Gam)
sim.logN <- simulateResiduals(m.logN)

plot(sim.twee) # tweedie is best of the three

testCategorical(sim.twee, catPred = m.twee$frame$treatment) #logN fails
testDispersion(sim.Gam) # logN best, ziG worst
testOutliers(sim.twee)

### 2.2.4 model reduction ----

attr(terms(m.Gam), "term.labels")

View(
  candidate_models_table(m.Gam,
                         "scale(AHM):treatment", "scale(pre_above_total)", "meas_seq")
) #full and drop.meas are indistinguishable.

above.total <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) 
                       #+ meas_seq 
                       + (1 | location/rep),
                       family = Gamma(link="log"),
                       dispformula = ~ treatment,
                       data = deltaC)

anova(above.total, m.Gam, test = "LRT") # p-value = 0.1689; no support for meas_seq.

summary(above.total)

### 2.2.5 above_total analysis ----

# Marginal means averaged over distribution of AHM
above.total.emm <- emmeans(above.total, ~ treatment)
pairs(above.total.emm)

pwpm(above.total.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)



(filter(deltaC, above_total < -100))$NFI_id



# 3. Raw data recovery figures (exploratory) -----------------------------------

## 3.1 -----------

ggplot(deltaC %>%
         select(location:total) %>%
         pivot_longer(cols = roots:dead_trees,
                      names_to = "c_pool",
                      values_to = "carbon") %>%
         # Assign indices to the carbon pools
         mutate(pool_pos = c("total" = 1,
                             "above_total" = 2,
                             "below_total" = 3,
                             "soil_min" = 4,
                             "ff" = 5,
                             "roots" = 6,
                             "debris" = 7,
                             "understory" = 8,
                             "live_trees" = 9,
                             "dead_trees" = 10)[c_pool],
                # Reorder the locations by aridity.
                location = fct_reorder(location, AHM, .desc = TRUE)) %>%
         # Order sites by AHM
         mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE)) %>%
         summarise(carbon = mean(carbon),
                   AHM = mean(AHM),
                   .by = c(location, treatment, c_pool, pool_pos)),
       aes(location, carbon,
           fill = c_pool)) +
  geom_col() +
  geom_hline(yintercept = 0) +
  scale_fill_viridis_d(option = "cividis") +
  labs(#x = "Location\n\u2192 Increasing site-averaged annual heat-moisture index (AHM) \u2192",
    x = "Location<br><span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
    y = "Carbon (Mg/ha)",
    fill = "Carbon Pool") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = ggtext::element_markdown()
  ) + 
  facet_grid(~ treatment)



ggplot(deltaC %>%
         select(location:total) %>%
         pivot_longer(cols = debris:deadTree_sm,
                      names_to = "c_pool",
                      values_to = "carbon") %>%
                # Reorder the locations by aridity.
                mutate(location = fct_reorder(location, AHM, .desc = TRUE)) %>%
         # Order sites by AHM
         mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE)) %>%
         summarise(carbon = mean(carbon),
                   AHM = mean(AHM),
                   .by = c(location, treatment, c_pool, pool_pos)),
       aes(location, carbon,
           fill = c_pool)) +
  geom_col() +
  geom_hline(yintercept = 0) +
  scale_fill_viridis_d(option = "cividis") +
  labs(#x = "Location\n\u2192 Increasing site-averaged annual heat-moisture index (AHM) \u2192",
    x = "Location<br><span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
    y = "Carbon (Mg/ha)",
    fill = "Carbon Pool") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = ggtext::element_markdown()
  ) + 
  facet_grid(~ treatment)
