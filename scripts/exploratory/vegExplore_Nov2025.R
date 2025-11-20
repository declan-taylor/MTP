#' Applying the technique of following a particular variable in one group 
#' through time at every plot, as we did to determine what was wrong at PH.

groupedVeg.Nov12 <- veg %>%
  
  left_join(climateNFI %>%
              select(c("NFI_id", "replicate", "AHM")),
            by = "NFI_id") %>%
  
  mutate(rep = replicate) %>%
  # Sum the reservoirs
  summarise(spp_pct = sum(ec_spp_pct),
            .by = c("location", "treatment", "rep", "NFI_id", "AHM", "meas_seq", "vegGroup")) %>%
  
  mutate(
    # Add a relevel for the treatments and locations
    location = fct_reorder(location, AHM, .desc = TRUE),
    treatment = fct_relevel(treatment,
                            "clearcut", "seed tree", "30% retention", 
                            "60% retention", "control"),
    
    # Create a numeric retention variable
    retention = case_when(
      treatment == "clearcut" ~ 0,
      treatment == "seed tree" ~ 0.1,
      treatment == "30% retention" ~ 0.3,
      treatment == "60% retention" ~ 0.6,
      treatment == "control" ~ 1)) %>%
  
  # order the plots
  arrange(NFI_id, treatment, meas_seq) %>%
  
  select(-c(retention))


# For export one can see the years side-by-side:
#pivot_wider(names_from = year,
#            names_prefix = "live_tree ",
#            values_from = live_trees)



## 5.3 overview live_tree figure
ggplot(data = groupedVeg.Nov12 %>% filter(vegGroup == "SHRUB"),
       aes(x = meas_seq,
           y = spp_pct,
           colour = treatment))+
  geom_point()+
  geom_line(aes(group = NFI_id)) +
  scale_colour_viridis_d(option = "cividis") +
  theme_bw() +
  facet_grid(rep ~ location)


#' Something I'm seeing at this point is that TB is missing A layer data some 
#' times. Is there other missing data thru a whole layer?
#' 
write_csv(
veg %>%
  summarise(has_A = any(EC_id == "A"),
            .by = c(location, treatment, NFI_id, meas_seq)) %>%
  filter(!has_A, treatment != "clearcut", !grepl("burn", treatment)),

file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/veg/spring2025_stuff/missing_A_layer.csv")
#' There's a whack with no A-layer




#' Also interesing that most of the controls loose significant percent cover 
#' in the trees over time.

write_csv(
  
groupedVeg.Nov12 %>%
  filter(vegGroup == "TREE",
         treatment == "control") %>%
  #summarise(spp_pct = mean(spp_pct),
  #          .by = c(location, treatment, meas_seq)) %>%
  pivot_wider(names_from = meas_seq, 
              names_prefix = "tree_pctCov_",
              values_from = spp_pct) %>%
  mutate(canopy_loss = tree_pctCov_2 - tree_pctCov_0,
         canopy_loss_ratio = tree_pctCov_2 / tree_pctCov_0) %>%
  arrange(canopy_loss_ratio),

file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/veg/spring2025_stuff/crown_loss.csv")

ggplot(data = groupedVeg.Nov12 %>%
         filter(treatment == "control", vegGroup != "GERMINANT"),
       aes(x = meas_seq,
           y = spp_pct))+
  facet_grid(~ vegGroup)+
  geom_point()+
  geom_line(aes(group = NFI_id),
            alpha = 0.6,
            linewidth = 1)+
  labs(x = "year",
       y = "percent cover of trees (control plots only)") +
  scale_x_discrete(breaks = c("0", "2"), labels = c("pre-logging", "3y-post-logging"))+
  theme_bw()
