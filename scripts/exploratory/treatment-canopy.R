# Comparing the use of treatment, retention, and canopy on the shannon data.

# data prep----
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

# plots ----
## violin plot of canopy vs retention ----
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
  theme(panel.grid = element_blank()) +
  stat_summary(fun = mean,
               geom = "point",
               shape=8,
               size = 3,
               alpha = 1) +
  facet_wrap(~ meas_seq)

## boxplot retention ratio ----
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
  theme(panel.grid = element_blank())
             
# Explore the data

shannon %>%
  filter(
    # retention == 0.1 & canopy > 50) # redfish seed trees, 2505003 dropped from 71 to 24 between year 1 and 3
    # retention == 0.3 & canopy > 50) # all meas_seq == 1; AF, JP, PH. All dropped to below 50% year 3. Many to below 30%.
    retention == 1.0 & canopy < 38)

## canopy over time----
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







# STATS ---------
## BY CANOPY----
### Total by canopy ----
ggplot(data = shannon, 
       aes(canopy, TOTAL))+
  geom_jitter() +
  geom_boxplot(aes(retention*100, TOTAL, group = treatment))+
  geom_smooth() 

total.shannon.canopy <- update(total.shannon, . ~ . - treatment + canopy)

sim <- simulateResiduals(total.shannon.canopy)
plot(sim)
check_model(sim)
check_collinearity(total.shannon.canopy)

car::Anova(total.shannon.canopy)

shannon.totCan.emm <- emmeans(total.shannon.canopy, ~ canopy)

plot_model(total.shannon.canopy,
           show.values = TRUE, value.offset = .3) +
  labs(title = "All-species Shannon (H) Index",
       y = "Estimate")



### Tree by canopy ----

ggplot(data = shannon, 
       aes(canopy, TOTAL))+
  geom_jitter() +
  geom_boxplot(aes(retention*100, TOTAL, group = treatment))+
  geom_smooth() 

### Bryoid by canopy -----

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







