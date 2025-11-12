# Comparing the use of treatment, retention, and canopy on the shannon data.

# 1. data prep -----------------------------------------------------------------

can_ret <- shannon%>%
  mutate(treatment_ratio = canopy/(retention*100)) 

can_time <- group_calcs %>%
  ungroup() %>%
  # Add total, note that TOTAL != the sum of the veg groups; rather it is the plot-level Shannon calculations.
  bind_rows(total_calcs%>%
              mutate(vegGroup = "TOTAL")) %>%
  # Transform data to make each veg Group it's own column.
  pivot_wider(id_cols = c("location", "treatment", "NFI_id", "meas_seq"),
              names_from = vegGroup,
              #names_prefix = "shannon",
              values_from = shannon) %>%
  # Add a canopy percent cover value in place of the treatment value.
  left_join(veg %>%
              filter(EC_id == "A" | EC_id == "B1") %>% # Do we want shrubs to be part of the canopy calculation or only trees?
              reframe(canopy = sum(ec_spp_pct),
                      .by = c(NFI_id, meas_seq)), # Creating canopy dataframe with join keys.
            by = c("NFI_id", "meas_seq")) %>%
  replace(is.na(.), 0) %>% # All NAs are true 0s.
  # Add climate data
  left_join(climateNFI %>%
              select(NFI_id, treatment, AHM, replicate),
            by = c("NFI_id", "treatment")) %>%
  # Create a numeric retention variable
  mutate(retention = case_when(
    treatment == "clearcut" ~ 0,
    treatment == "seed tree" ~ 0.1,
    treatment == "30% retention" ~ 0.3,
    treatment == "60% retention" ~ 0.6,
    treatment == "control" ~ 1
    ),
    treatment = factor(treatment, levels=c('clearcut',
                                                'seed tree',
                                                '30% retention',
                                                '60% retention', 
                                                'control'))) %>%
  mutate(treatment_ratio = canopy/(retention*100),
         group = row_number())

# 2. plots ---------------------------------------------------------------------
## 2.1 violin plot of canopy vs retention ----
ggplot(data = can_ret,
       aes(treatment, canopy,
           colour = treatment)) +
    geom_point(position = "jitter",
               alpha = 0.4) +
  geom_violin(aes(y = treatment_ratio*100,
                  fill = treatment),
              colour = NA,
              show.legend = FALSE,
              alpha = 0.1)+
    geom_violin() +
    scale_y_continuous(limits = c(0, max(can_ret$canopy))) + 
  theme_bw() +
  theme(panel.grid = element_blank()) +
  stat_summary(fun = mean,
               geom = "point",
               shape=8,
               size = 3,
               alpha = 1) +
  facet_wrap(~ meas_seq)

## 2.2 boxplot retention ratio ----
ggplot(data = can_ret,
       aes(retention, treatment_ratio,
           colour = treatment,
           fill = treatment)) + 
  geom_point(position = "jitter",
             alpha = 0.7) +
  geom_boxplot(draw_quantiles = c(0.25, 0.5, 0.75),
              alpha = 0.08)+
  geom_hline(yintercept = 1,
             colour = "grey60") +
  scale_y_continuous(limits = c(0,4))+
  theme_bw() +
  theme(panel.grid = element_blank())
             
# Explore the data

shannon %>%
  filter(
    # retention == 0.1 & canopy > 50) # redfish seed trees, 2505003 dropped from 71 to 24 between year 1 and 3
    # retention == 0.3 & canopy > 50) # all meas_seq == 1; AF, JP, PH. All dropped to below 50% year 3. Many to below 30%.
    retention == 1.0 & canopy < 38)

## 2.3 canopy over time----
ggplot(data = can_time,
       aes(meas_seq, canopy,
           group = NFI_id,
           colour = treatment)) +
  geom_line(size = 0.6,
            show.legend = FALSE)+
  scale_colour_manual(values = c("#D0F0B5", "#a5d6a7", "#4caf50", "#2e7d32", "#00441b")) +
  scale_x_discrete(expand = c(0, 0.1)) +
  geom_hline(data = can_time %>%
               reframe(retention = mean(retention)*100,
                       .by = treatment),
             aes(yintercept = retention),
             linetype = 3) +
  facet_wrap(~ treatment)







# 3. STATS ------------------------------------------------------------------------

## 3.1 SHANNON BY CANOPY----

### 3.1.1 TOTAL ----

ggplot(data = shannon, 
       aes(canopy, TOTAL))+
  geom_jitter() +
  geom_boxplot(aes(retention*100, TOTAL, group = treatment))+
  geom_smooth() 

total.shannon.canopy <- update(total.shannon, . ~ . - treatment + canopy)

#### 3.1.1.1 comparison ----

sim <- simulateResiduals(total.shannon.canopy)
plot(sim)
check_model(sim)
check_collinearity(total.shannon.canopy)

car::Anova(total.shannon.canopy)

summary(total.shannon.canopy)
summary(total.shannon)


shannon.totCan.emm <- emmeans(total.shannon.canopy, ~ canopy)

#### 3.1.1.2 plotted estimates ----

# canopy - shannon data
ggsave("total-shannon-canopy.png",
       ggplot(data = shannon, 
              aes(canopy, TOTAL))+
         geom_jitter() +
         geom_smooth() + 
         labs(x = "Total shannon",
              y = "Percent cover above 8m") +
         geom_boxplot(aes(retention*100, TOTAL, group = treatment),
                      alpha = 0.92),   
       device = "png",
       "./figures")

ggsave("total-richness-canopy.png",
       ggplot(data = richness, 
              aes(canopy, TOTAL))+
         geom_jitter() +
         geom_smooth() + 
         labs(x = "Total shannon",
              y = "Percent cover above 8m") +
         geom_boxplot(aes(retention*100, TOTAL, group = treatment),
                      alpha = 0.92) +
         theme_bw(),   
       device = "png",
       "./figures")

ggsave("tree-richness-canopy.png",
       ggplot(data = richness, 
              aes(canopy, TREE))+
         geom_jitter() +
         geom_smooth() + 
         geom_boxplot(aes(retention*100, TREE, group = treatment),
                      alpha = 0.92),   
       device = "png",
       "./figures")

ggsave("bryoid-richness-canopy.png",
       ggplot(data = richness, 
              aes(canopy, BRYOID))+
         geom_jitter() +
         geom_smooth() + 
         geom_boxplot(aes(retention*100, BRYOID, group = treatment),
                      alpha = 0.92),   
       device = "png",
       "./figures")

# canopy
plot_model(total.shannon.canopy,
           show.values = TRUE, value.offset = .3) +
  labs(title = "All-species Shannon (H) Index",
       y = "Estimate")

# by treatment
plot_model(total.shannon,
           show.values = TRUE, value.offset = .3) +
  labs(title = "All-species Shannon (H) Index",
       y = "Estimate")

#### 3.1.1.3 summary for TOTAL----

#' For total, it appears that canopy has a tiny negative effect, where when split
#' by treatment we notice that the estimates are larger and either side of clearcut.
#' More value in splitting by traetment.

### 3.1.2 TREE ----

#### 3.1.2.1 data and model ----

tree.shannon.twee

tree.shannon.canopy <- glmmTMB(TREE ~ scale(AHM) * canopy + preTREE + meas_seq + (1|location/replicate), 
                             data = shannon,
                             family = tweedie(link = "log"),
                             ziformula = ~ 1,
                             na.action = "na.fail")

#### 3.1.2.2 comparison ----

sim.treat <- simulateResiduals(tree.shannon.twee)
sim.canopy <- simulateResiduals(tree.shannon.canopy)

plot(sim.treat)
plot(sim.canopy)

check_model(sim.treat)
check_model(sim.canopy) # better on zeros

summary(tree.shannon.canopy)

#### 3.1.2.3 plotting it out ----

ggsave("tree-canopy.png",
       ggplot(data = shannon, 
       aes(canopy, TREE))+
  geom_smooth() +
  geom_boxplot(aes(retention*100, TREE, group = treatment),
               alpha = 0.9)+
  geom_point(),
  device = "png",
  "./figures")

# canopy
plot_model(tree.shannon.canopy,
           show.values = TRUE, value.offset = .3) +
  labs(title = "TREE CANOPY Shannon (H) Index",
       y = "Estimate")

# by treatment
plot_model(tree.shannon.twee,
           show.values = TRUE, value.offset = .3) +
  labs(title = "TREE Shannon (H) Index",
       y = "Estimate")

#### 3.1.2.4 summary for TREE ----
#' The zero values are essentially a dogged issue for this data. I don't think
#' it matters here;the big spread of data maybe means canopy is a little better.
#' However the canopy estimate is insignificant where the treatments demonstrate 
#' lower diversity.


### 3.1.3 BRYOID -----

ggplot(data = shannon, 
       aes(canopy, BRYOID))+
  geom_jitter() +
  geom_boxplot(aes(retention*100, BRYOID, group = treatment))+
  geom_smooth() 

bryoid.shannon.canopy <- glmmTMB(BRYOID ~ scale(AHM) + canopy + preBRYOID + meas_seq + (1|location/replicate), 
                                data = shannon,
                                family = tweedie(link = "log"),
                                ziformula = ~ canopy,
                                na.action = "na.fail")

sim <- simulateResiduals(bryoid.shannon.canopy)
plot(sim)
check_model(sim)
check_collinearity(bryoid.shannon.canopy)

plot_model(bryoid.shannon.canopy,
           type = "std",
           show.values = TRUE, value.offset = .3) +
  labs(title = "Bryoid Shannon (H) Index")






# 4. Canopy-retention Fall 2025 ------------------------------------------------

ggplot(data = C,
       aes(retention, canopy,
           colour = retention)) +
  geom_point(position = "jitter",
             alpha = 0.4) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  stat_summary(fun = mean,
               geom = "point",
               shape=8,
               size = 3,
               alpha = 1) +
  facet_wrap(~ meas_seq)

