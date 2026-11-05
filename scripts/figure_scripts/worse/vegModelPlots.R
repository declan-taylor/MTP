# VEGETATION MODEL PLOTS -----------------------------------------------------------
#' @Description: Functions to plot the model outputs from vegetation GLMMs.

#' @Author Declan Taylor
#' @Date 08 April 2024



# 1. Setup -------------------------------------------------------------
library(tidyverse)
library(broom.mixed)
library(patchwork)
library(emmeans)
library(dotwhisker)

## 1.1 Universal serif font theme
theme_MTPemm <- function(base_size = 13, base_family = "Times") {
  theme(
    panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.75),
    panel.grid.major = element_line(colour = "gray60", linewidth = 0.05),
    panel.grid.minor = element_blank(),
    axis.text  = element_text(size = base_size - 2, family = base_family),
    axis.title = element_text(size = base_size, family = base_family),
    text       = element_text(family = base_family)
  )
}

## 1.2 Colours for the 4 treatments
scale_trt <- function(scale = c("colour", "fill")) {
  
  values <- c("#00C48A","#0057FF","#FF8C00","#9C27B0")
  #values <- c("lightgreen", "#5DA5DA", "#C98C1D", "#4B1D5A", "#1B7F5A")
  
  out <- list()
  
  if ("colour" %in% scale) {out <- c(out, scale_color_manual(name = "treatment",
                                                             values = values))}
  if ("fill" %in% scale) {out <- c(out, scale_fill_manual(name = "treatment",
                                                          values = values))}
  
  out
}

## 1.3 Load data ----

# rm(list = ls()) # optionallly, clear global environment.
# source("./scripts/vegModels.R")

#shannonModels <- mget(modelList)


# 2. Veg model figs ------------------------------------------------------
#'  Something along the lines of: 
#'  
#'  `plot_means_bars(tree.richness) + 
#'  plot_estimates(tree.richness, TRUE) + 
#'  plot_layout(widths = c(1, 1.2))`
#'  
#'  will work well for laying out this plot as it is intended.

## 2.1 veg plot funtions  ----------

plot_means <- function(model, fig_letter = NULL){
  
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }
  
  vegGroup <- toupper(sub("^([a-zA-Z]+)\\..*", "\\1", model))
  
  responseVar <- sub("(.*\\.)", "", model)
  
  emm <- emmeans(get(model), ~ treatment,
                 type = "response",
                 mode = "latent")
  
  # Universalizing CI nomenclature across model types
  emm_df <- as.data.frame(emm) %>% 
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
    rename_with(~ "emmean", .cols = dplyr::any_of(c("emmean", "response", "rate")))
  
  # Get em_pairs for computing p-values - WOULD CONTRASTS OR SOME OTHER INTERACTION-ROBUST TOOL BE BETTER?
  emm_pairs <- pairs(emm) %>% 
    as.data.frame() %>%
    separate(contrast, into = c("group1", "group2"), sep = c(" - | \\/ ")) |>
    mutate(y.position = seq(max(as.numeric(factor(emm_df$treatment))) + 0.5, 
                            length.out = n(), 
                            by = 0.3),
           p.value = round(p.value, 3)) # adjust spacing as needed
  
  
  ggplot() +
    # Plot modelled means with CIs
    geom_pointrange(data = emm_df,
                    aes(x = emmean, 
                        y = treatment, 
                        xmin = lower, 
                        xmax = upper,
                        colour = treatment),
                    position = position_dodge(width = 0.5),
                    size = 1.2) +
    
    # Add raw data points
    geom_jitter(data = get(responseVar), 
                aes(x = get(vegGroup), 
                    y = treatment,
                    colour = treatment),
                width = 0,
                height = 0.1,
                alpha = 0.5) +
    
    # Annotate p-values
    #stat_pvalue_manual(emm_pairs,
    #                  label = "p.value",
    #                   xmin = "group1",
    #                   xmax = "group2",
    #                   y.position = "y.position",
    #                   tip.length = 0.01) +
    
    scale_trt("colour") +
    
    # Flip coordinates for vertical layout
    coord_flip() +
    
    # Labels
    labs(x = paste(tools::toTitleCase(responseVar)), y = "Treatment") +
    scale_y_discrete(guide = guide_axis(angle = 30)) +
    ggtitle(paste0(fig_letter, vegGroup, " ", toupper(responseVar))) +
    
    theme_MTPemm()
}


plot_estimates <- function(model){

  expon <- family(get(model))$link != "identity"
  
  xint <- if (expon) 1 else 0
  
  vegGroup <- toupper(sub("^([a-zA-Z]+)\\..*", "\\1", model))
  
  responseVar <- sub("(.*\\.)", "", model)
  
  tidy_mod <- tidy(get(model), effects = "fixed",
                   conf.int = TRUE, 
                   exponentiate = expon) |>
    filter(term != "(Intercept)") |>
    mutate(model = paste(vegGroup),
           sig = case_when(
             p.value < 0.001 ~ "***",
             p.value < 0.01  ~ "**",
             p.value < 0.05  ~ "*",
             TRUE            ~ ""
           ),
           estimate_label = paste(round(estimate, 2), sig))
  
  if ("component" %in% colnames(tidy_mod)) {
    tidy_mod <- tidy_mod %>% filter(component == "cond")
  }
  
  dwplot(tidy_mod,
         dot_args = list(size = 3)) +  # makes the CI lines thicker 
    # Add estimate labels beside the dots
    geom_text(data = tidy_mod,
              aes(x = estimate, y = term, label = estimate_label),
              vjust = ifelse(tidy_mod$estimate > 0, 
                             -1.3, 1.3),  # adjust based on sign
              size = 3.5) +
    geom_vline(aes(xintercept = xint),
               linetype = 3,
               width = 0.8) +
    scale_y_discrete(position = "right",
                     expand = expansion(add = c(0.5, 1.1))) +
    theme_MTPemm() +
    labs(y = "Model Term") +
    (if (expon) labs(x = "standardized β coefficient") else labs(x = "standardized β coefficient"))
}


## 2.2 figure assembly ----

means_coeffs_compound <- function(veg.group){
  
  plot_means(paste0(veg.group, ".shannon"), "A") + theme(axis.title.x = element_blank(),
                                                         legend.position = "none") +
    plot_estimates(paste0(veg.group, ".shannon")) + theme(axis.title.x = element_blank()) + 
    plot_means(paste0(veg.group, ".richness"), "B") + theme(axis.title.x = element_blank(),
                                                            legend.position = "left") +  
    plot_estimates(paste0(veg.group, ".richness")) + theme(axis.title.x = element_blank()) + 
    plot_means(paste0(veg.group, ".pctCov"), "C") + labs(x = "Percent Cover") + theme(legend.position = "none") +
    plot_estimates(paste0(veg.group, ".pctCov")) +
    plot_layout(ncol = 2)
  
  ggsave(paste0(veg.group, "_coeffs", ".jpg"), 
         height = 3000, width = 2300, unit = "px", scale = 1.8,
         path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/veg/model_coefficients"
         )
}  
  
means_coeffs_compound("total")
means_coeffs_compound("tree")
means_coeffs_compound("herb")
means_coeffs_compound("shrub")
means_coeffs_compound("bryoid")


# 3. Pairwise p-value plot -----
#' Currently designed for all veg models, with shannon on the left and richness
#' on the right. WIll requrie substantive change to do other ways.
#' 
#' In the future I would love to add little box plots at the end of each graph 
#' with the model means and confidence intervals. It would be hard, not quite 
#' what ggMarginal is designed for.

plot_pwpp <- function(model, x_lab = NULL){
  
  if (!is.null(x_lab)) {x_lab <- "Pairwise Tukey adjusted P-value"}
  
  vegGroup <- sub("^([a-zA-Z]+)\\..*", "\\1", deparse(substitute(model)))
  responseVar <- sub("(.*\\.)", "", deparse(substitute(model)))
  
  emm <- emmeans(model, ~ treatment,
                 type = "response",
                 mode = "latent")
  
  emm_df <- as.data.frame(emm) %>% # Convert emmeans to a data frame for plotting
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
    rename_with(~ "emmean", .cols = dplyr::any_of(c("emmean", "response")))
  
  pwpp(emm,
       sort = FALSE,
       plim = c(0.001, 1),
       xlab = x_lab,
       ylab = NULL) +
    
    geom_vline (aes(xintercept = 0.05)) + 
    
    scale_color_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20")) +
    theme_bw() + 
    
    # The following only if shannon and richness together:
    
    (if (responseVar == "shannon") ggtitle(vegGroup, responseVar) else ggtitle("", responseVar)) + # richness doesn't also need vegGroup
    
    if (responseVar == "richness") theme(axis.text.y = element_blank()) else theme()
}



# 4. Interaction plots ---------------------------------------------------------

plot_interaction <- function(model, meas_seq = FALSE){
  
  if (meas_seq) {
    emmip_formula <- as.formula("treatment ~ AHM | meas_seq")
  } else {
    emmip_formula <- as.formula("treatment ~ AHM")
  }
  
  emmip(model, emmip_formula, 
        cov.reduce = range, 
        ggplot = TRUE) +
    
    geom_line(aes(linetype = treatment), linewidth = 1.2) +    
    
    scale_color_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20")) +
    
    ggtitle(paste(toupper(sub("^([a-zA-Z]+)\\..*", "\\1", # pull the title from the model name.
                              deparse(substitute(model)))), 
                  toupper(sub("(.*\\.)", "", deparse(substitute(model))))
    )) +
    
    
    labs(
      color = "Treatment",
      fill = "Treatment",
      linetype = "Treatment"
    ) +
    
    theme_bw() +                        
    theme(strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          panel.grid = element_blank())  # bold facet labels
}

## 4.2 (NEW) interaction plots, C-style ----

### 4.2.1 sjPlot response v AHM ----
AHM_treatment_figure <- function(model, vegGroup, plot_letter = "", y_cap = NULL){
  
  sjPlot::plot_model(model, 
                     type = "pred", bias_correction = TRUE,
                     terms = c("AHM [all]", "treatment", "year"),
                     legend.title = "",
                     show.data = TRUE,
                     alpha = 0.1) +
    scale_trt("colour") +
    labs(x = "Annual Heat Moisture Index", 
         y = vegGroup,
         title = NULL,
         tag = plot_letter) +
    theme_MTPemm() +
    theme(legend.position = "top",
          legend.title = element_blank(),
          legend.key = element_rect(fill = NA, color = NA))  +
    { if (!is.null(y_cap)) coord_cartesian(ylim = c(NA, y_cap)) }
}

### 4.2.2 interaction slopes boxplot ----

AHM_ret_interaction <- function(model, plot_letter){
  
  # Create a dataframe with paired emtrends
  emtrends_df <- as.data.frame(
    emtrends(model,
             specs = ~ year * treatment,
             var = "AHM")) %>%
    mutate(
      treatment_f = factor(treatment,
                           levels = unique(treatment)),
      # small horizontal offset for pairing
      x = as.numeric(treatment_f) +
        ifelse(year == 1, -0.15, +0.15)
    ) %>%
    # Universalizing CI nomenclature across model types
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) # asymp because intervals are back-transformed via link
  
  
  ggplot(emtrends_df, aes(x = x, y = AHM.trend,
                          colour = year)) +
    
    # Linerange for errorbars
    geom_linerange(
      aes(ymin = lower, ymax = upper),
      linewidth = 2.5,
      colour = "#9EC5FF",
      alpha = 0.45
    ) +
    # AHM trend values
    geom_point(aes(shape = factor(year)),
               colour = "black",
               size = 2) +
    # value labels
    geom_text(
      aes(label = sprintf("%.3f", AHM.trend)),
      hjust = -0.3,          # push rightwards after coord_flip()
      size = 3,
      colour = "black"
    ) +
    
    geom_hline(yintercept = 0,
               linetype = "dashed",
               linewidth = 0.3) +
    
    scale_x_continuous(
      breaks = 1:length(unique(emtrends_df$treatment)),
      labels = unique(emtrends_df$treatment)
    ) +
    
    #coord_flip() +
    labs(x = "Retention treatment",
         y = "AHM – Retention Interaction Slope",
         tag = plot_letter,
         colour = "year") +
    #scale_shape_manual(
    #  name = "Post-harvest\ninterval",
    #  values = c("1" = 16, "2" = 17),   # shapes for each level
    #  labels = c("1 year", "3 years")   # what appears in the legend
    #) + 
    theme_MTPemm()
  
}

### 4.2.3 emmeans between years ----
model_mean_recovery <- function(model, vegGroup, plot_letter){
  emm_df <- as.data.frame(
    emmeans(model, ~ year * treatment,
            type = "response",
            mode = "latent")
  ) %>%
    # Universalizing CI nomenclature across model types
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>% # asymp because intervals are back-transformed via link
    rename_with(~ "emmean", .cols = dplyr::any_of(c("emmean", "response", "rate"))) # response because the marginal mean gets back-transformed through the link function
  
  p <- ggplot(data = emm_df, # replace with emmip(above.total, treatment ~ year)
              aes(x = year, 
                  y = emmean)) +
    # Plot modelled means with CIs
    geom_linerange(
      aes(ymin = lower, ymax = upper,
          colour = treatment),
      linewidth = 2.5,
      alpha = 0.45
    ) +
    geom_point(aes(shape = treatment),
               colour = "black") +
    
    geom_line(aes(group = treatment, 
                  colour = treatment),
              linetype = "dashed",
              alpha = 0.5)+
    
    #ggtitle(paste0(fig_letter, vegGroup, " ", toupper(responseVar))) +
    
    scale_trt("colour") +
    scale_shape_manual(
      name   = "treatment",
      values = c(
        "clearcut"       = 16,
        "seed tree"      = 17,
        "30% retention"  = 15,
        "60% retention"  = 4)) +
    labs(x = "Interval since harvest",
         y = vegGroup,
         tag = plot_letter,
         colour = "Treatment",
         shape = "Treatment") +
    theme_MTPemm(12)
  
  p
}

#emmip(total.shannon, " ~ year | treatment", 
#      cov.reduce = range, 
#      ggplot = TRUE)


### 4.2.4 interaction compound fig ----
interaction_compound <- function(model, y_axis_lab, y_cap = NULL){
  
  # "vegGroup" really is just the y-axis title.
  a <- AHM_treatment_figure(model, y_axis_lab, "(a)", y_cap) + theme(aspect.ratio = 2) 
  b <- AHM_ret_interaction(model, "(b)") + theme(aspect.ratio = 0.3)
  c <- model_mean_recovery(model, y_axis_lab, "(c)") + theme(#legend.position = "none",
    aspect.ratio = 0.4)
  a + b + c + patchwork::plot_layout(ncol = 1)
  
  ggsave(paste0(gsub("\\.", "_", substitute(model)), "_interactions.jpeg"), 
         height = 2000, width = 1300, units = "px", scale = 1.8,
         path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/veg/interaction_plots")
}

interaction_compound(total.shannon, "Predicted shannon diversity (H)")
interaction_compound(total.richness, "Predicted species richness (n)")

interaction_compound(tree.shannon, "Predicted shannon diversity (H)") # problems
interaction_compound(tree.richness, "Predicted species richness (n)")

interaction_compound(shrub.shannon, "Predicted shannon diversity (H)")
interaction_compound(shrub.richness, "Predicted species richness (n)")

interaction_compound(herb.shannon, "Predicted shannon diversity (H)")
interaction_compound(herb.richness, "Predicted species richness (n)")

interaction_compound(bryoid.shannon, "Predicted shannon diversity (H)")
interaction_compound(bryoid.richness, "Predicted species richness (n)")





### 4.2.5 Double model boxplot between treatments with AHM slopes underneath





### 4.2.6 Model predicted richness/shannon/etc over AHM by treatment (line) and year (facet) ====

# ── Helpers ───────────────────────────────────────────────────────────────────

parse_model_meta <- function(model_name) {
  veg_responses <- c("shannon", "richness", "pctCov", "cover", "evenness")
  parts    <- strsplit(model_name, "\\.")[[1]]
  suffix   <- parts[length(parts)]
  is_veg   <- suffix %in% veg_responses
  
  if (is_veg) {
    reservoir <- paste(parts[-length(parts)], collapse = ".")
    response  <- suffix
  } else {
    reservoir <- model_name
    response  <- "carbon"
  }
  
  list(is_veg = is_veg, reservoir = reservoir, response = response,
       model_name = model_name)
}

make_y_label <- function(meta) {
  reservoir_str <- tools::toTitleCase(gsub("\\.", " ", meta$reservoir))
  switch(meta$response,
         carbon   = bquote(.(reservoir_str) ~ "carbon (Mg ha"^{-1} * ")"),
         shannon  = bquote(.(reservoir_str) ~ "Shannon diversity (H')"),
         richness = bquote(.(reservoir_str) ~ "species richness"),
         pctCov   = bquote(.(reservoir_str) ~ "percent cover (%)"),
         cover    = bquote(.(reservoir_str) ~ "percent cover (%)"),
         bquote(.(reservoir_str) ~ .(meta$response))
  )
}

# ── Core plot function ────────────────────────────────────────────────────────
plot_recovery <- function(model,
                          model_name   = NULL,
                          data         = C,
                          show_ci      = FALSE,
                          strip_legend = FALSE,
                          title        = NULL,
                          y_label      = NULL) {
  
  if (!is.null(model_name)) {
    meta    <- parse_model_meta(model_name)
    .title  <- if (!is.null(title))   title   else make_title(meta)
    .ylabel <- if (!is.null(y_label)) y_label else make_y_label(meta)
  } else {
    .title  <- title
    .ylabel <- y_label
  }
  
  emm <- emmeans(
    model,
    ~ year | treatment * AHM,
    at   = list(AHM = sort(unique(data$AHM))),
    type = "response"
  ) |>
    as.data.frame() |>
    rename(
      est = any_of(c("response", "emmean")),
      lwr = any_of(c("asymp.LCL", "lower.CL")),
      upr = any_of(c("asymp.UCL", "upper.CL"))
    )
  
  p <- ggplot(emm, aes(AHM, est, group = year)) +
    geom_line(aes(linetype = year, colour = year), linewidth = 0.5) +
    geom_point(aes(colour = year, shape = year), size = 2) +
    facet_wrap(~ treatment, nrow = 1) +
    scale_linetype_manual(values = c("dotdash", "solid")) +
    scale_shape_manual(values = c(16, 17)) +
    labs(
      x     = "Site aridity (increasing annual heat moisture index)",
      y     = .ylabel,
      colour = NULL, fill = NULL, linetype = NULL, shape = NULL,
      title = .title
    ) +
    theme_MTPemm()
  
  if (show_ci) {
    p <- p +
      geom_ribbon(
        aes(ymin = lwr, ymax = upr, fill = year),
        alpha  = 0.15,
        colour = NA
      )
  }
  
  if (strip_legend) p <- p + theme(legend.position = "none")
  
  p
}

# ── Combine two models into a 2 × 4 panel figure ─────────────────────────────
combine_recovery <- function(model1, model2,
                             title1,   title2,
                             y_label1, y_label2,
                             ...) {
  
  p1 <- plot_recovery(model1, title = title1, y_label = y_label1,
                      strip_legend = TRUE,  ...)
  p2 <- plot_recovery(model2, title = title2, y_label = y_label2,
                      strip_legend = FALSE, ...)
  
  (p1 / p2 + plot_layout(guides = "collect")) &
    theme(legend.position = "bottom",
          legend.text = element_text(size = 11),
          plot.title = element_text(face = "bold"),
          legend.background = element_rect(colour = "black", linewidth = 0.2))
}


plot_recovery(ff,
              y_label = "Forest Floor C",
              show_ci = TRUE)

combine_recovery(
  model1 = under.shannon,
  model2 = under.richness,
  title1   = "A. Understory Shannon diversity",
  title2   = "B. Understory species richness",
  y_label1 = "Shannon diversity (H)",
  y_label2 = "Species richness (n)",
  show_ci  = TRUE
)

combine_recovery(
  model1 = above.total,
  model2 = below.total,
  title1   = "A. Aboveground carbon",
  title2   = "B. Belowground carbon",
  y_label1 = bquote("Predicted carbon (Mg ha"^-1 * ")"),
  y_label2 = bquote("Predicted carbon (Mg ha"^-1 * ")"),
  show_ci  = TRUE
)