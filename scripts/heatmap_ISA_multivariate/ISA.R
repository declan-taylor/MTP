library(indicspecies)


veg_matrix <- as.matrix(
  veg %>%
  filter(!grepl("SPP|UNKN|LICHEN|MOSS|SHRUB|BRYOID|HERB|1|2|3|4", spp)) %>%
  filter(meas_seq == 2 & treatment != "control" & vegGroup != "GERMINANT") %>%
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, retention, NFI_id, vegGroup, spp)) %>%
  select(-c(location, treatment, retention, vegGroup)) %>%
  pivot_wider(names_from = spp,
              values_from = ec_spp_pct,
              values_fill = 0,
              id_cols = NFI_id) %>%
  column_to_rownames("NFI_id")
)

# Many latin names are missing.
latin_spp <- read_csv("./data/vegetation/spp_code_lookup.csv") %>%
  mutate(spp = as.factor(
    case_when(
      grepl("POA.*", `Species Code`) ~ sub("^(.{3})(.*)$", "\\1 \\2", `Species Code`),
      .default = sub("^(.{4})(.*)$", "\\1 \\2", `Species Code`))
  )) %>%
  select(spp, latin = `Latin Name`)

spp_habitat <- read_csv("./data/vegetation/veg_characteristics.csv") |>
  mutate(spp = case_when(
    grepl("POA.*", spp) ~ sub("^(.{3})(.*)$", "\\1 \\2", spp),
    .default = sub("^(.{4})(.*)$", "\\1 \\2", spp)
  )) %>%
  mutate(characteristic = case_when(
    invasive == 1 ~ "invasive",
    disturbance_preferred == 1 ~ "disturbance_preferred",
    disturbance == 1 ~ "disturbance",
    shade == 1 ~ "shade_pref",
    .default = "none")) %>%
  select(spp, vegGroup, characteristic)

plot_matrix <- shannon %>%
  filter(meas_seq == 2 & treatment != "control") %>%
  select(NFI_id, location, treatment, AHM) %>%
  distinct()

grouping_vector <- factor(plot_matrix$treatment)

# Core function
indval_result <- multipatt(
  veg_matrix,   # sites × species data frame or matrix
  grouping_vector,    # group membership per site
  func = "IndVal.g", # recommended: corrected IndVal
  duleg = TRUE,    
  control = how(nperm = 999)  # permutation settings via 'permute' package
)

summary(indval_result, indvalcomp = TRUE, alpha = 0.05)  # show A and B components
names(indval_result)

isa_df <- data.frame(indval_result$sign) %>%
  rownames_to_column(var = "spp") %>%
  rowwise() %>%
  mutate(
    A = indval_result$A[spp, index],
    B = indval_result$B[spp, index]
  ) %>%
  ungroup() %>%
  left_join(latin_spp,
            by = "spp")
  

isa_results <- isa_df %>%
  filter(p.value <= 0.05) %>%
  arrange(stat, desc = TRUE) %>%
  pivot_longer(
    cols = starts_with("s."),
    names_to = "group",
    values_to = "member"
  ) %>%
  filter(member == 1) %>%
  # clean up the column names into readable labels
  mutate(group = group %>%
           str_remove("^s\\.") %>%
           str_replace_all("\\.+", " ") %>%
           str_squish() %>%
           str_to_title()) %>%
  # collapse multi-group species into one row with a combo label
  group_by(spp, stat, p.value, A, B) %>%
  summarise(group = paste(group, collapse = " + "), .groups = "drop") %>%
  left_join(spp_habitat, by = "spp") %>%
  select(spp, vegGroup, characteristic, group, A, B, stat, p.value)



# Scatterplot: fig for diagnosing indicator quality
ggplot(isa_results, aes(x = A, y = B, label = spp, colour = group)) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.02, size = 2.5, check_overlap = TRUE) +
  geom_hline(yintercept = 0.5, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0.5, linetype = "dashed", alpha = 0.4) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Specificity (A)", 
       y = "Fidelity (B)",
       colour = "Indicated treatment") +
  theme_MTPemm(10) +
  theme(panel.grid.minor = element_line(color = "grey90", linewidth= 0.1, linetype = "solid"))


