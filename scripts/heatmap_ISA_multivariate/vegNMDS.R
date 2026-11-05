library(vegan)


# 1. Species based NMDS ----

# community matrix
veg_matrix <- veg %>%
  filter(!grepl("UNKN|LICHEN|MOSS|SHRUB|BRYOID|HERB|1|2|3|4", spp)) %>%
  filter(meas_seq == 2 & treatment != "control" & vegGroup != "GERMINANT") %>%
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, retention, NFI_id, vegGroup, spp)) %>%
  select(-c(location, treatment, retention, vegGroup)) %>%
  pivot_wider(names_from = spp,
              values_from = ec_spp_pct,
              values_fill = 0,
              id_cols = NFI_id) %>%
  column_to_rownames("NFI_id") %>%
  as.data.frame()

# the nmds
nmds <- metaMDS(veg_matrix, distance = "bray", k = 2, trymax = 1000)


# environmental data
env_data <- scores(nmds, display = "sites") %>%
  as.data.frame() %>%
  rownames_to_column("NFI_id") %>%
  mutate(NFI_id = as.numeric(NFI_id)) %>%
  left_join(veg %>%
              select(c(location, treatment, NFI_id)) %>%
              distinct(),
                 by = "NFI_id") %>%
  left_join(total_calcs %>%
              filter(meas_seq == 2) %>%
              select(c(NFI_id, total_pct, richness, shannon)),
            by = "NFI_id"
            ) %>%
  left_join(C %>%
              filter(meas_seq == 2) %>%
              select(above_total, below_total, NFI_id),
            by = "NFI_id")

en <- envfit(nmds, env_data %>%
               distinct(NFI_id, .keep_all = TRUE) %>%
               column_to_rownames("NFI_id") %>%
               select(-NMDS1, -NMDS2), 
             permutations = 999, na.rm = TRUE)

# Continuous vectors 
vec_df <- as.data.frame(scores(en, display = "vectors"))
vec_df$var <- rownames(vec_df)
vec_df <- vec_df[en$vectors$pvals < 0.05, ]

# Factor centroids
fac_df <- as.data.frame(scores(en, display = "factors"))
fac_df$var <- rownames(fac_df)

# Filter to significant factors only
sig_factors <- en$factors$pvals[en$factors$pvals < 0.05] # location is the only significant factor, treatment p = 0.99
fac_df <- fac_df[grepl(paste(names(sig_factors), collapse = "|"), rownames(fac_df)), ]

# Site scores
site_df <- as.data.frame(scores(nmds, display = "sites"))
site_df$treatment <- env_data$treatment  # or whatever grouping you want

# NMDS plot
spp_by_location <-  ggplot(env_data, aes(x = NMDS1, 
                                         y = NMDS2, 
                                         colour = location)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "t", level = 0.68, linewidth = 0.6) +
  # Continuous variable arrows
  geom_segment(data = vec_df,
               aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.2, "cm")),
               linewidth = 1,
               colour = "grey25") +
  geom_text(data = vec_df,
            aes(x = NMDS1, y = NMDS2, label = var),
            nudge_y = 0.05, colour = "black") +
  coord_equal() +
  theme_bw(base_family = "Helvetica")
  #theme(legend.title = element_blank())


spp_by_trt <-  ggplot(env_data, aes(x = NMDS1, 
                                    y = NMDS2, 
                                    colour = treatment)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "t", level = 0.68, linewidth = 0.6) +
  # Continuous variable arrows
  #geom_segment(data = vec_df,
  #             aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
  #             arrow = arrow(length = unit(0.2, "cm")),
  #             linewidth = 1,
  #             colour = "grey25") +
  #geom_text(data = vec_df,
  #          aes(x = NMDS1, y = NMDS2, label = var),
  #          nudge_y = 0.05, colour = "black") +
  coord_equal() +
  theme_bw(base_family = "Helvetica")



spp_by_location + spp_by_trt

ggsave("NMDS_spp.tif", path = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/veg_c_corr", device = ragg::agg_tiff, dpi = 600, compression = "lzw", bg = "white")









# 2. vegGroup-based NMDS ----

# community matrix
veg_matrix <- veg %>%
  filter(meas_seq == 2 & treatment != "control" & vegGroup != "GERMINANT") %>%
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, retention, NFI_id, vegGroup)) %>%
  select(-c(location, treatment, retention)) %>%
  pivot_wider(names_from = vegGroup,
              values_from = ec_spp_pct,
              values_fill = 0,
              id_cols = NFI_id) %>%
  column_to_rownames("NFI_id") %>%
  as.data.frame()

# the nmds
nmds <- metaMDS(veg_matrix, distance = "bray", k = 2, trymax = 1000)


# environmental data
env_data <- scores(nmds, display = "sites") %>%
  as.data.frame() %>%
  rownames_to_column("NFI_id") %>%
  mutate(NFI_id = as.numeric(NFI_id)) %>%
  left_join(veg %>%
              select(c(location, treatment, NFI_id)) %>%
              distinct(),
            by = "NFI_id") %>%
  left_join(total_calcs %>%
              filter(meas_seq == 2) %>%
              select(c(NFI_id, total_pct, richness, shannon)),
            by = "NFI_id"
  ) %>%
  left_join(C %>%
              filter(meas_seq == 2) %>%
              select(above_total, below_total, NFI_id),
            by = "NFI_id")

en <- envfit(nmds, env_data %>%
               distinct(NFI_id, .keep_all = TRUE) %>%
               column_to_rownames("NFI_id") %>%
               select(-NMDS1, -NMDS2), permutations = 999, na.rm = TRUE)

# Continuous vectors 
vec_df <- as.data.frame(scores(en, display = "vectors"))
vec_df$var <- rownames(vec_df)
vec_df <- vec_df[en$vectors$pvals < 0.05, ]

# Factor centroids
fac_df <- as.data.frame(scores(en, display = "factors"))
fac_df$var <- rownames(fac_df)

# Filter to significant factors only
sig_factors <- en$factors$pvals[en$factors$pvals < 0.05] # location is the only significant factor, treatment p = 0.99
fac_df <- fac_df[grepl(paste(names(sig_factors), collapse = "|"), rownames(fac_df)), ]

# Site scores
site_df <- as.data.frame(scores(nmds, display = "sites"))
site_df$treatment <- env_data$treatment  # or whatever grouping you want

# NMDS plot
vegGroup_by_location <- ggplot(env_data, aes(x = NMDS1, 
                                             y = NMDS2, 
                                             colour = location)) +
  geom_point(size = 2, alpha = 0.8) +
  stat_ellipse(type = "t", level = 0.68, linewidth = 0.6) +
  # Continuous variable arrows
  #geom_segment(data = vec_df,
  #             aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
  #             arrow = arrow(length = unit(0.2, "cm")),
  #             linewidth = 1,
  #             colour = "grey25") +
  #geom_text(data = vec_df,
  #          aes(x = NMDS1, y = NMDS2, label = var),
  #          nudge_y = 0.05, colour = "black") +
  coord_equal() +
  theme_bw(base_family = "Helvetica") +
  theme(legend.title = element_blank())

  
vegGroup_by_treatment <- ggplot(env_data, aes(x = NMDS1, 
                                               y = NMDS2, 
                                               colour = treatment)) +
    geom_point(size = 2, alpha = 0.8) +
    stat_ellipse(type = "t", level = 0.68, linewidth = 0.6) +
    # Continuous variable arrows
    #geom_segment(data = vec_df,
    #             aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
    #             arrow = arrow(length = unit(0.2, "cm")),
    #             linewidth = 1,
    #             colour = "grey25") +
    #geom_text(data = vec_df,
    #          aes(x = NMDS1, y = NMDS2, label = var),
    #          nudge_y = 0.05, colour = "black") +
    coord_equal() +
    theme_bw(base_family = "Helvetica") +
  theme(legend.title = element_blank())  


vegGroup_by_location + vegGroup_by_treatment
  
  
ggsave("NMDS_vegGroup.tif", path = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/veg_c_corr", device = ragg::agg_tiff, dpi = 600, compression = "lzw", bg = "white")



