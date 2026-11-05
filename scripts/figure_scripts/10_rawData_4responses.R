# Figures to produce a 4-panel figure of the basic response by retention for H1.


## Raw data --------------------------------------------------------------------
## Options for both boxplot and column

raw_fourPanel_box <- function(facet_yrs = c("combine", "split"),
                          C_response, veg_response,
                          panel_labels = c(
                            "Carbon~(Mg~ha^{-1})",
                            "Plant~abundance~(cumulative~'%'~cover)",
                            "Shannon~diversity~(H)",
                            "Species~richness~(n[spp])"
                          ),
                          y_caps = c(NA, NA, NA, NA),  # one per panel, NA = no cap
                          fig_letter = NULL) {
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }
  
  
  id_cols <- c("location", "treatment", "replicate", "NFI_id", "year", "meas_seq", "AHM")
  
  response_df <- bind_rows(
  C %>% mutate(replicate = as.numeric(rep)) %>%
    select(all_of(id_cols), value = {{C_response}}) %>% # could be C_pool, veg_pool
    mutate(panel = panel_labels[1]),
  pctCov %>% select(all_of(id_cols), value = {{veg_response}}) %>%
    mutate(panel = panel_labels[2]),
  shannon %>% select(all_of(id_cols), value = {{veg_response}}) %>%
    mutate(panel = panel_labels[3]),
  richness %>% select(all_of(id_cols), value = {{veg_response}}) %>%
    mutate(panel = panel_labels[4])
  )

  
  p <- ggplot() +
    geom_boxplot(data = response_df,
                 aes(x = treatment, y = value, colour = treatment, fill = treatment),
                 notch = FALSE, alpha = 0.5, outlier.color=NA, width=0.8, size=0.6)+
    geom_jitter(data = response_df,
                aes(x = treatment, y = value, colour = treatment),
                width = 0.1,
                height = 0,
                alpha = 0.5,
                size = 1.2) +
    scale_trt(c("colour", "fill")) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    facet_wrap(~ panel, scales = "free_y", ncol = 2,
               labeller = label_parsed) +
    # In case any y-axes need to be clipped.
    ggh4x::facetted_pos_scales(
      y = list(
        scale_y_continuous(limits = c(0, y_caps[1])),
        scale_y_continuous(limits = c(0, y_caps[2])),
        scale_y_continuous(limits = c(0, y_caps[3])),
        scale_y_continuous(limits = c(0, y_caps[4]))
      )
    ) +
    labs(#y = "Mean \u00b1 SD",
         x = "Treatment") +
    theme_MTPemm(10) +
    theme(axis.text.x   = element_text(colour = "black", angle = 30, hjust = 1),
          axis.title.y = element_blank(),
          plot.title    = element_text(face = "bold"),
          strip.text    = element_text(face = "bold"),
          legend.position = "none")

  if (facet_yrs == "split") {
    p <- p + facet_wrap(~ panel + year, scales = "free_y",
                        labeller = label_parsed)
  }
  
  p
}

raw_fourPanel_box(C_response = total,
              veg_response = TOTAL,
              facet_yrs = "combine",
              y_caps = c(400, NA, NA, NA))

 
raw_fourPanel_col <- function(facet_yrs = c("combine", "split"),
                              C_response, veg_response,
                              panel_labels = c(
                                "Carbon~(Mg~ha^{-1})",
                                "Plant~abundance~(cumulative~'%'~cover)",
                                "Shannon~diversity~(H)",
                                "Species~richness~(n[spp])"
                              ),
                              y_caps = c(NA, NA, NA, NA),  # one per panel, NA = no cap
                              fig_letter = NULL) {
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }
  
  
  id_cols <- c("location", "treatment", "replicate", "NFI_id", "year", "meas_seq", "AHM")
  
  response_df <- bind_rows(
    C %>% mutate(replicate = as.numeric(rep)) %>%
      select(all_of(id_cols), value = {{C_response}}) %>% # could be C_pool, veg_pool
      mutate(panel = panel_labels[1]),
    pctCov %>% select(all_of(id_cols), value = {{veg_response}}) %>%
      mutate(panel = panel_labels[2]),
    shannon %>% select(all_of(id_cols), value = {{veg_response}}) %>%
      mutate(panel = panel_labels[3]),
    richness %>% select(all_of(id_cols), value = {{veg_response}}) %>%
      mutate(panel = panel_labels[4])
  )

  response_df_avgs <- response_df %>%
    group_by(treatment, panel) %>%
    summarise(mean_val = mean(value))
  
  p <- ggplot() +
    geom_col(data = response_df_avgs,
                 aes(x = treatment, y = mean_val, colour = treatment, fill = treatment),
                 alpha = 0.6, width=0.8)+
    geom_jitter(data = response_df,
                aes(x = treatment, y = value, colour = treatment),
                width = 0.1,
                height = 0,
                alpha = 0.5,
                size = 1.2) +
    scale_trt(c("colour", "fill")) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    facet_wrap(~ panel, scales = "free_y", ncol = 2,
               labeller = label_parsed) +
    # In case any y-axes need to be clipped.
    ggh4x::facetted_pos_scales(
      y = list(
        scale_y_continuous(limits = c(0, y_caps[1])),
        scale_y_continuous(limits = c(0, y_caps[2])),
        scale_y_continuous(limits = c(0, y_caps[3])),
        scale_y_continuous(limits = c(0, y_caps[4]))
      )
    ) +
    labs(#y = "Mean \u00b1 SD",
      x = "Treatment") +
    theme_MTPemm(10) +
    theme(axis.text.x   = element_text(colour = "black", angle = 30, hjust = 1),
          axis.title.y = element_blank(),
          plot.title    = element_text(face = "bold"),
          strip.text    = element_text(face = "bold"),
          legend.position = "none")
  
  if (facet_yrs == "split") {
    p <- p + facet_wrap(~ panel + year, scales = "free_y",
                        labeller = label_parsed)
  }
  
  p
}

raw_fourPanel_col(C_response = total,
              veg_response = TOTAL,
              facet_yrs = "combine",
              y_caps = c(400, NA, NA, NA))


custom_ggsave("raw_data/fourResponses",
              aspect_ratio = 1 / 1.3, scale = 0.9)

## Models ----------------------------------------------------------------------


mod_means_fourPanel <- function(model_carbon, model_shannon, model_richness, model_abundance,
                                facet_yrs = c("combine", "split"),
                                panel_labels = c(
                                  "Carbon~(Mg~ha^{-1})",
                                  "Plant~abundance~(cumulative~'%'~cover)",
                                  "Shannon~diversity~(H)",
                                  "Species~richness~(n[spp])"
                                ),
                                fig_letter = NULL) {
  
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }
  
  if (facet_yrs == "split")   { rhs = "treatment * year" }
  if (facet_yrs == "combine") { rhs = "treatment" }
  
  # Helper to extract emmeans from one model
  extract_emm <- function(model, label) {
    as.data.frame(
      emmeans(model, as.formula(paste("~", rhs)),
              type = "response")
    ) %>%
      rename_with(~ "lower.CL", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
      rename_with(~ "upper.CL", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
      rename_with(~ "emmean",   .cols = dplyr::any_of(c("emmean", "response"))) %>%
      mutate(panel = label)
  }
  
  # Bind emmeans from all 4 models
  emm_df <- bind_rows(
    extract_emm(model_carbon,    panel_labels[1]),
    extract_emm(model_abundance, panel_labels[2]),
    extract_emm(model_shannon,   panel_labels[3]),
    extract_emm(model_richness,  panel_labels[4])
  ) %>%
    mutate(panel = factor(panel, levels = panel_labels))
  
  p <- ggplot(emm_df, aes(x = treatment, y = emmean, colour = treatment, fill = treatment)) +
    geom_col(width = 0.8, alpha = 0.85) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                  width = 0.1,
                  colour = "grey30",
                  linewidth = 0.4) +
    scale_trt(c("colour", "fill")) +
    facet_wrap(~ panel, scales = "free_y", ncol = 2,
               labeller = label_parsed) +
    labs(y = "Marginal mean",
         x = "Treatment") +
    theme_MTPemm(10) +
    theme(axis.title.x  = element_blank(),
          axis.text.x   = element_text(colour = "black",
                                       angle = 30,
                                       hjust = 1),
          plot.title    = element_text(face = "bold"),
          strip.text    = element_text(face = "bold"),
          legend.position = "none")
  
  if (facet_yrs == "split") {
    p <- p + facet_wrap(~ panel + year, scales = "free_y",
                        labeller = label_parsed)
  }
  
  p
}


mod_means_fourPanel(totalC, total.shannon, total.richness, total.pctCov,
                    facet_yrs = "combine")


mod_means_fourPanel_violin <- function(model_carbon, model_shannon, model_richness, model_abundance,
                                C_response = total, # can supply other options if needed
                                veg_response = TOTAL,
                                facet_yrs = c("combine", "split"),
                                panel_labels = c(
                                  "Carbon~(Mg~ha^{-1})",
                                  "Plant~abundance~(cumulative~'%'~cover)",
                                  "Shannon~diversity~(H)",
                                  "Species~richness~(n[spp])"
                                ),
                                fig_letter = NULL) {
  
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }
  
  if (facet_yrs == "split")   { rhs = "treatment * year" }
  if (facet_yrs == "combine") { rhs = "treatment" }
  
  
  # Raw data for the jitter and violin plots
  id_cols <- c("location", "treatment", "replicate", "NFI_id", "year", "meas_seq", "AHM")
  
  response_df <- bind_rows(
    C %>% mutate(replicate = as.numeric(rep)) %>%
      select(all_of(id_cols), value = {{C_response}}) %>% # could be C_pool, veg_pool
      mutate(panel = panel_labels[1]),
    pctCov %>% select(all_of(id_cols), value = {{veg_response}}) %>%
      mutate(panel = panel_labels[2]),
    shannon %>% select(all_of(id_cols), value = {{veg_response}}) %>%
      mutate(panel = panel_labels[3]),
    richness %>% select(all_of(id_cols), value = {{veg_response}}) %>%
      mutate(panel = panel_labels[4])
  )
  
  # Helper to extract emmeans from one model
  extract_emm <- function(model, label) {
    as.data.frame(
      emmeans(model, as.formula(paste("~", rhs)),
              type = "response")
    ) %>%
      rename_with(~ "lower.CL", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
      rename_with(~ "upper.CL", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
      rename_with(~ "emmean",   .cols = dplyr::any_of(c("emmean", "response"))) %>%
      mutate(panel = label)
  }
  
  # Bind emmeans from all 4 models
  emm_df <- bind_rows(
    extract_emm(model_carbon,    panel_labels[1]),
    extract_emm(model_abundance, panel_labels[2]),
    extract_emm(model_shannon,   panel_labels[3]),
    extract_emm(model_richness,  panel_labels[4])
  ) %>%
    mutate(panel = factor(panel, levels = panel_labels))
  
  p <- ggplot(emm_df, aes(x = treatment, y = emmean, colour = treatment, fill = treatment)) +
    geom_violin(data = response_df,
                aes(x = treatment, y = value, colour = treatment),
                alpha = 0.2, linewidth = 0.4) +
    geom_jitter(data = response_df,
                aes(x = treatment, y = value, colour = treatment),
                width = 0.1,
                height = 0,
                alpha = 0.5,
                size = 1.2) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                  width = 0.1,
                  colour = "grey30",
                  linewidth = 0.6) +
    geom_point(colour = "grey15") +
    scale_trt(c("colour", "fill")) +
    facet_wrap(~ panel, scales = "free_y", ncol = 2,
               labeller = label_parsed) +
    labs(y = "Marginal mean",
         x = "Treatment") +
    theme_MTPemm(10) +
    theme(axis.title.x  = element_blank(),
          axis.text.x   = element_text(colour = "black",
                                       angle = 30,
                                       hjust = 1),
          plot.title    = element_text(face = "bold"),
          strip.text    = element_text(face = "bold"),
          legend.position = "none")
  
  if (facet_yrs == "split") {
    p <- p + facet_wrap(~ panel + year, scales = "free_y",
                        labeller = label_parsed)
  }
  
  p
}


mod_means_fourPanel_violin(totalC, total.shannon, total.richness, total.pctCov,
                    facet_yrs = "combine")


