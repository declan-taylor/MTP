#' Applying the technique of following a particular variable in one group 
#' through time at every plot, as we did to determine what was wrong at PH.

# 1. Create dataframe ----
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



# 2. Investigations ----

## 2.1 Main ggplot ----
ggplot(data = groupedVeg.Nov12 %>% filter(vegGroup == "BRYOID"),
       aes(x = meas_seq,
           y = spp_pct,
           colour = treatment))+
  geom_point()+
  geom_line(aes(group = NFI_id)) +
  scale_colour_viridis_d(option = "cividis") +
  theme_bw() +
  facet_grid(rep ~ location)

## 2.2 Missing A-layer ----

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



## 2.3 Crown loss in controls ----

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

## 2.4 Crown loss ggplot ---------------------------------------------------------------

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



# 3. Oddities ------------------------------------------------------------------

#' Cover >100% for bryoids, herbs, or shrubs is unusual but possible, >5% cover 
#' of bryoids after clearcutting (yr 1 or yr 3) is suspicious.

groupedVeg.Nov12 %>%
  filter(vegGroup == "BRYOID", spp_pct > 5, treatment == "clearcut", meas_seq != 0)

#' Shannon’s diversity index >3.0 for bryoids, herbs or shrubs in any year may be an error

group_calcs %>%
  filter(shannon >= 3,
         vegGroup != "TREE")

#' Smaller Shannon’s value for Total than any of the individual plant groups.
#' Declan doesn't understand why this is a problem.

write_csv(
  group_calcs %>%
    ungroup() %>%
    # Add total, note that TOTAL != the sum of the veg groups; rather it is the plot-level Shannon calculations.
    bind_rows(total_calcs%>%
                mutate(vegGroup = "TOTAL")) %>%
    pivot_wider(id_cols = c("location", "treatment", "retention", "NFI_id", "meas_seq"),
                names_from = vegGroup,
                #names_prefix = "shannon",
                values_from = shannon) %>%
    select(-c(GERMINANT)) %>%
    filter(BRYOID > TOTAL |
             HERB > TOTAL |
             SHRUB > TOTAL |
             TREE > TOTAL),
  
  file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/oddities/shannon.csv")


#' Total richness needs to be the sum of bryoid, herb, shrub, and tree richness 
#' for a given location and year.

group_calcs %>%
  ungroup() %>%
  # Add total, note that TOTAL != the sum of the veg groups; rather it is the plot-level Shannon calculations.
  bind_rows(total_calcs%>%
              mutate(vegGroup = "TOTAL")) %>%
  pivot_wider(id_cols = c("location", "treatment", "retention", "NFI_id", "meas_seq"),
              names_from = vegGroup,
              #names_prefix = "shannon",
              values_from = richness) %>%
  #select(-c(GERMINANT)) %>%
  filter(TOTAL < (BRYOID+HERB+SHRUB+TREE)) 

#' This does appear to be an error: 2501006, 2501015, 2505010, 2509004.

double_tagged_veg <- veg %>%
  filter(vegGroup != "GERMINANT") %>%
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, NFI_id, meas_seq, vegGroup, spp)) %>%
  group_by(spp) %>%
  summarise(n_groups = n_distinct(vegGroup), .groups = "drop") %>%
  filter(n_groups > 1)

#' All appearing in 2 veg groups:
#' "ABIE GRA"     "CAMP ROT"     "JUNI SCO"     "LARI OCC"     "LYCO ANN"     
#' "ORTH SEC"     "PICE ENG GLA" "PINU CON LAT" "PSEU MEN GLA" "PSEU MEN MEN" 
#' "PTIL CRI"     "RUBU URS"     "SANG CAN"     "TORT RUR"     "VACC CAE"     
#' "VACC SCO"
#' Redoing in a cleaner way:

#write_csv(
  veg %>%
    filter(!grepl("GERMINANT", veg$vegGroup)) %>%
    summarise(veg_groups = paste(unique(vegGroup), collapse = ", "),
              n_groups = n_distinct(vegGroup),
              .by = c("location", "NFI_id", "spp")) %>%
    filter(n_groups > 1) %>%
    select(-c(n_groups))
  
#  , file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/oddities/multiple_vegGroups.csv"
#)

#' Looking for a change of > 50% in any group in the controls
#' 
write_csv(  
  groupedVeg.Nov12 %>%
    filter(vegGroup != "GERMINANT", treatment == "control") %>%
    pivot_wider(names_from = meas_seq,
                names_prefix = "pctCov_",
                values_from = spp_pct) %>%
    mutate(ratio = 1 - pmin(pctCov_0, pctCov_2) / pmax(pctCov_0, pctCov_2)) %>%
    filter(ratio > 0.5),
  
  file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/oddities/vegControls.csv"
)
    #pivot_wider(names_from = vegGroup, values_from = c(pctCov_0, pctCov_2, ratio)) %>%
    #filter(ratio_SHRUB >= 0.5 |
    #         ratio_HERB >= 0.5 |
    #         ratio_BRYOID >= 0.5 |
    #         ratio_TREE >= 0.5)



# 4. Treatment mixup double-check ---------------

veg %>%
  select(location, treatment, NFI_id, meas_seq) %>%
  group_by(NFI_id) %>%
  summarise(
    n_treatment = n_distinct(treatment),
    n_location = n_distinct(location)
  ) %>%
  filter(n_treatment > 1| n_location > 1) # all good.


veg %>% 
  select(location, treatment, NFI_id, meas_seq) %>%
  filter(NFI_id == 2508001) %>%
  distinct(treatment)
