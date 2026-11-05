# 1. Setup ---------------------------------------------------------------------

## 1.1 Universal serif font theme
theme_MTPemm <- function(base_size = 15, base_family = "Times") {
  theme(
    panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.75),
    panel.grid.major = element_line(colour = "gray60", linewidth = 0.05),
    panel.grid.minor = element_blank(),
    axis.text  = element_text(size = base_size, family = base_family),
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


# 2. AHM x C by treatment & interaction plots ------------------------------------------------------

## 2.1 sjPlot: C-AHM slopes by treatment -----------------------------------------------

AHM_treatment_figure <- function(model, C_pool_name, plot_letter = "", y_cap = NULL){
  
  response_pool <- gsub("\\.", "_",
                        deparse(substitute(model)))
  
  C <- filter(C, treatment != "control")
  C$year <- droplevels(C$year)
  
  sjPlot::plot_model(model, 
                     type = "pred", bias_correction = TRUE,
                   terms = c("AHM [all]", "treatment", "year"),
                   legend.title = "",
                   show.data = TRUE,
                   alpha = 0.1) +
  scale_trt("colour") +
  labs(x = "Annual Heat Moisture Index", 
       y = bquote("Predicted " * .(C_pool_name) * " (Mg ha"^-1 * ")"),
       title = NULL,
       tag = plot_letter) +
  theme_MTPemm() +
  theme(legend.position = "top",
        legend.title = element_blank(),
        legend.key = element_rect(fill = NA, color = NA))  +
    { if (!is.null(y_cap)) coord_cartesian(ylim = c(NA, y_cap)) }
}

## 2.3 emtrends: AHM slopes by trt level ---------------------------------------
AHM_ret_interaction <- function(model, plot_letter){
  
  # Create a dataframe with paired emtrends
  emtrends_df <- as.data.frame(
    emtrends(model,
             specs = ~ year * treatment,
             var = "AHM",
             adjust = "bonferroni")) %>%
    mutate(
      treatment_f = factor(treatment,
                           levels = unique(treatment)),
      # small horizontal offset for pairing
      x = as.numeric(treatment_f) +
        ifelse(year == 1, -0.15, +0.15)
    )
  
  ggplot(emtrends_df, aes(x = x, y = AHM.trend,
                     colour = year)) +
    
    # Linerange for errorbars
    geom_linerange(
      aes(ymin = asymp.LCL, ymax = asymp.UCL),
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
      breaks = 1:length(unique(emtrends_df$treatment_f)),
      labels = unique(emtrends_df$treatment_f)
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


 # 3. Model means and β-coefficients ------------------------------------------------------------------

## 3.1 model means plot  ----------

model_means <- function(model, response_pool, facet_yrs = c("split", "combine"), C_pool_name, y_cap = NULL, fig_letter = NULL){
  
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }
  
  C <- C
  
  ### If we are faceting by year
  if (facet_yrs == "split") {rhs = "treatment * year"}
  if (facet_yrs == "combine") {rhs = "treatment"}
  
  emm_df <- as.data.frame(
    emmeans(model, as.formula(paste("~", rhs)),
                 type = "response",
                 mode = "latent")
    ) %>%
    # Universalizing CI nomenclature across model types
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>% # asymp because intervals are back-transformed via link
    rename_with(~ "emmean", .cols = dplyr::any_of(c("emmean", "response"))) # response because the marginal mean gets back-transformed through the link function
  
  # Get em_pairs for computing p-values
  emm_pairs <- as.data.frame(pairs(
    emmeans(model, as.formula(paste("~", rhs)),
            type = "response",
            mode = "latent"))) %>%
    separate(contrast, into = c("group1", "group2"), sep = c(" - | \\/ ")) |>
    mutate(y.position = seq(max(as.numeric(factor(emm_df$treatment))) + 0.5, 
                            length.out = n(), 
                            by = 0.3),
           p.value = round(p.value, 3)) # adjust spacing as needed
  
  p <- ggplot() +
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
    geom_jitter(data = filter(C, treatment != "control"), 
                aes(x = get(response_pool), 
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
    
    # Labels
    labs(x = bquote(.(C_pool_name) ~ "(marginal mean; Mg ha"^-1*")")) +
    scale_y_discrete(guide = guide_axis(angle = 30)) +
    #ggtitle(paste0(fig_letter, vegGroup, " ", toupper(responseVar))) +
    theme_MTPemm(12) +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_text(colour = "black"),
          plot.title = element_text(face = "bold"),
          legend.position = "none") +
    if (!is.null(y_cap)) {
      coord_flip(xlim = c(NA, y_cap))
    } else { coord_flip() }
  
  if (facet_yrs == "split") {p <- p + 
    facet_wrap(~ year) +
               #labeller = labeller(
              #   meas_seq = c(
              #     "1" = "1 year post-harvest",
              #     "2" = "3 years post-harvest"))) +
    theme(strip.text = element_text(face = "bold"))
  }
    
  
  p
}

## 3.2 model means boxplot  -------------------------------------------------------

mod_means_simpleBox <- function(model, facet_yrs = c("split", "combine"), C_pool_name, y_cap = NULL, fig_letter = NULL){  
  
  response_pool <- gsub("\\.", "_", deparse(substitute(model)))
  
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }
  
  ### If we are faceting by year
  if (facet_yrs == "split") {rhs = "treatment * year"}
  if (facet_yrs == "combine") {rhs = "treatment"}
  
  ##### Data prep
  emm_df <- as.data.frame(
    emmeans(model, as.formula(paste("~", rhs)),
            type = "response",
            mode = "latent")
  ) %>%
    rename_with(~ "lower.CL", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper.CL", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
    rename_with(~ "emmean",   .cols = dplyr::any_of(c("emmean", "response")))
  
  emm_pairs <- as.data.frame(pairs(
    emmeans(model, as.formula(paste("~", rhs)),
            type = "response",
            mode = "latent"))) %>%
    separate(contrast, into = c("group1", "group2"), sep = c(" - | \\/ ")) |>
    mutate(y.position = seq(max(as.numeric(factor(emm_df$treatment))) + 0.5,
                            length.out = n(),
                            by = 0.3),
           p.value = round(p.value, 3))
  
  ##### The plot
  p <- ggplot() +
    # Raw data points
    geom_jitter(data = dplyr::filter(C, treatment != "control"),
                aes(x = treatment,
                    y = get(response_pool),
                    colour = treatment),
                width = 0.1,
                height = 0,
                alpha = 0.7) +
    # Boxplot of modelled means with CIs
    geom_boxplot(data = emm_df,
                 aes(x = treatment,
                     ymin = lower.CL,
                     lower = emmean - SE,
                     middle = emmean,
                     upper = emmean + SE,
                     ymax = upper.CL,
                     #colour = treatment,
                     fill = treatment),
                 stat = "identity",
                 width = 0.4,
                 alpha = 0.9
    ) +
    
    scale_trt(c("colour", "fill")) +
    
    labs(y = bquote(.(C_pool_name) ~ "(marginal mean; Mg ha"^-1*")"),
         x = "Treatment") +
    scale_x_discrete(guide = guide_axis(angle = 30)) +
    theme_MTPemm(12) +
    theme(#axis.title.y = element_blank(),
          axis.text.x  = element_text(colour = "black"),
          plot.title   = element_text(face = "bold"),
          legend.position = "none")
  
  if (!is.null(y_cap)) {
    p <- p + ylim(NA, y_cap)
  } else {
    p
  }
  
  if (facet_yrs == "split") {
    p <- p +
      facet_wrap(~ year) +
      theme(strip.text = element_text(face = "bold"))
  }
  
  p
}

## 3.3 model coefficients plot  -------------------------------------------------------

model_coeffs <- function(model){
  
  expon <- family(model)$link != "identity"
  
  xint <- if (expon) 1 else 0
  
  #responseVar <- sub("(.*\\.)", "", deparse(substitute(model)))
  
  tidy_mod <- broom.mixed::tidy(model, effects = "fixed",
                   conf.int = TRUE, 
                   exponentiate = expon) |>
    filter(term != "(Intercept)") |>
    mutate(model = paste(deparse(substitute(model))),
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
  
  dotwhisker::dwplot(tidy_mod,
         dot_args = list(size = 3)) +  # makes the CI lines thicker 
    # Add estimate labels beside the dots
    geom_text(data = tidy_mod,
              aes(x = estimate, y = term, label = estimate_label),
              vjust = ifelse(tidy_mod$estimate > 0, 
                             -1.3, 1.3),  # adjust based on sign
              family = "Times", size = 3.5) +
    geom_vline(aes(xintercept = xint),
               linetype = 3) +
    scale_y_discrete(position = "right") +
    theme_MTPemm(base_size = 10) +
    theme(legend.position = "none") +
    labs(y = "Model Term") +
    (if (expon) labs(x = "Incident Response Ratio") else labs(x = "β coefficient"))
}




# 4. Between years plot ------------

model_mean_recovery <- function(model, C_pool_name, plot_letter){
  emm_df <- as.data.frame(
    emmeans(model, ~ year * treatment,
            type = "response",
            mode = "latent")
  ) %>%
    # Universalizing CI nomenclature across model types
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>% # asymp because intervals are back-transformed via link
    rename_with(~ "emmean", .cols = dplyr::any_of(c("emmean", "response"))) # response because the marginal mean gets back-transformed through the link function
  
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
           y = paste(C_pool_name, "marginal mean"),
           tag = plot_letter,
           colour = "Treatment",
           shape = "Treatment") +
      theme_MTPemm(12)
  
  p
}



# 5. Model mean - recovery figures --------------------------------------------

## 5.1 year-contrasts over ahm ----
recovery <- emmeans(above.total, ~ year | treatment * AHM,
                    at = list(AHM = sort(unique(C$AHM)))) |>
  contrast("revpairwise", by = c("treatment","AHM")
           #, infer = c(TRUE, TRUE)
           ) |>
  as.data.frame() 

ggplot(recovery,
       aes(AHM, estimate)) +
  geom_line(aes(linetype = treatment),
            linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  
  scale_linetype_manual(values = c("solid",
                                   "dotdash",
                                   "dotted",
                                   "longdash"))+
  
  labs(x = "Aridity (annual heat moisture index)",
       y = "Δ Predicted aboveground carbon (3yr - 1yr)") +
  
  theme_MTPemm()
  #geom_ribbon(aes(ymin = asymp.LCL,
  #                ymax = asymp.UCL,
  #                fill = treatment),
  #            alpha = 0.2,
  #            colour = NA)





recovery <- emmeans(above.total, ~ year | treatment * AHM,
                    at = list(AHM = sort(unique(C$AHM)))) |>
  as.data.frame() |>
  mutate(
    emmean_r    = exp(emmean),
    asymp.LCL_r = exp(asymp.LCL),
    asymp.UCL_r = exp(asymp.UCL)
  )

ggplot(recovery, aes(AHM, emmean_r)) +
  geom_line(aes(linetype = year,
                colour = treatment,
                group = interaction(year, treatment)),
            linewidth = 0.5) +
  geom_point(aes(colour = treatment, shape = treatment), size = 2) +
  scale_linetype_manual(values = c("dotdash", "solid")) +
  scale_shape_manual(values = c(15, 16, 17, 8)) +
  scale_trt("colour") +
  labs(x = "Site aridity (increasing annual heat moisture index)",
       y = bquote("Model-estimated total ecosystem carbon (Mg ha"^-1 * ")")) +
  theme_MTPemm()


## 5.2 year contrasts by treatment barplot -------------------------------------

# Batch-generate em contrasts based on the model list
models <- list(
  "live trees"  = live.trees,
  "dead trees"  = dead.trees,
  "understory"  = understory,
  "debris"        = debris,
  "roots"     = roots,
  "forest floor"     = ff,
  "mineral soil"     = soil.min
)

# Extract recovery contrasts for every reservoir
get_recovery <- function(model, reservoir_name) {
  emmeans(model, ~ year | treatment) |>
    regrid("response") |>  
    contrast("revpairwise", by = "treatment") |>
    as.data.frame() |>
    mutate(reservoir = reservoir_name)
}

recovery_all <- purrr::imap_dfr(models, get_recovery) %>%
  mutate(reservoir = factor(reservoir,
                            levels = c("live trees", "dead trees", "understory", "debris", "roots", "forest floor", "mineral soil"), ordered = TRUE)) 
# imap passes both the model (x) and its name (y) to the function

# Compute seg_end to have a 'height' for the error bar
recovery_plot <- recovery_all %>%
  group_by(treatment) %>%
  arrange(treatment, reservoir) %>%
  mutate(
    seg_end = if_else(
      estimate >= 0,
      cumsum(pmax(estimate, 0)),
      cumsum(pmin(estimate, 0))
    )) %>%
  ungroup()                          

error_bars <- recovery_plot %>%
  group_by(treatment) %>%
  summarise(
    top_y  = max(seg_end, na.rm = TRUE),
    top_se = sqrt(sum(SE[estimate > 0]^2, na.rm = TRUE)),
    bot_y  = min(seg_end, na.rm = TRUE),
    bot_se = sqrt(sum(SE[estimate < 0]^2, na.rm = TRUE)),
    .groups = "drop"
  )

# Stack carbon bars and added cumulative +ve and -ve error bars
ggplot(recovery_plot, aes(x = treatment, y = estimate, fill = reservoir)) +
  geom_col() +
  geom_errorbar(
    data = error_bars,
    aes(x = treatment, y = top_y, ymin = top_y - top_se, ymax = top_y + top_se),
    inherit.aes = FALSE,
    width = 0.08, linewidth = 0.35, colour = "grey30"
  ) +
  geom_errorbar(
    data = error_bars,
    aes(x = treatment, y = bot_y, ymin = bot_y - bot_se, ymax = bot_y + bot_se),
    inherit.aes = FALSE,
    width = 0.08, linewidth = 0.35, colour = "grey30"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  scale_C_distinct(scale = c("colour", "fill")) +
  labs(
    x    = "Treatment",
    y    = bquote("Relative model-estimated recovery by reservoir (Mg ha"^-1 * ")"),
    fill = "Reservoir"
  ) +
  theme_MTPemm()


ggsave("recovery_mod.jpeg", 
       height = 2000, width = 1600, unit = "px",
       path = "/Users/declantaylor/Downloads")

# Reviewers may hate the standard error propagation I did, so here is a backup table 
# of contrasts and their errors
library(dplyr)
library(tidyr)
library(knitr)  # or gt, flextable, etc.

recovery_table <- recovery_all %>%
  select(reservoir, treatment, estimate, SE, z.ratio, p.value) %>%
  mutate(
    across(c(estimate, SE), ~ round(.x, 2)),
    z.ratio = round(z.ratio, 2),
    p.value = round(p.value, 3)
  ) %>%
  mutate(
    stars = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""
    )) %>%
  mutate(
    cell = paste0(round(estimate, 2), " (", round(SE, 2), ")", stars)
  ) %>%
  select(reservoir, treatment, cell) %>%
  arrange(treatment, reservoir) %>%
  pivot_wider(names_from = treatment, values_from = cell) %>%
  rename(
    `seed tree`   = `seed tree`,
    `small patch` = `30% retention`,
    `large patch` = `60% retention`)

kable(recovery_table)
#caption = "Model-estimated recovery (Mg ha⁻¹) by carbon reservoir and treatment. Values show emmeans pairwise contrast estimates (SE). Contrasts are 3yr post − 1yr post harvest on the response scale."
# ——————————————————————--------------------------------------------------------
# Compound figure arrangements -------------------------------------------------



## 1. emtrends with interaction ------------------------------------------------
emm_compound <- function(model, c_pool, y_cap = NULL){
  
  a <- AHM_treatment_figure(model, c_pool, "(a)", y_cap) + theme(aspect.ratio = 2) 
  b <- AHM_ret_interaction(model, "(b)") + theme(aspect.ratio = 0.3)
  c <- model_mean_recovery(model, c_pool, "(c)") + theme(#legend.position = "none",
                                                       aspect.ratio = 0.4)
  a + b + c + patchwork::plot_layout(ncol = 1)
  
  ggsave(paste(gsub(" ", "_", c_pool), "_interactions.jpeg"), 
         height = 2000, width = 1300, units = "px", scale = 1.8,
         path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon/interaction_plots")
}

# y-caps: dead_trees = 85 crops outlier point, live.trees = 350, above.total = 220 caps error bar, roots = 80

emm_compound(above.total, "Aboveground C", y_cap = 220)

## 2. emmeans with coeffs ------------------------------------------------------
means_coeffs_compound <- function(model, c_pool, y_cap = NULL){
  
  responsePool <-  gsub("\\.", "_", (substitute(model)))

  a <- model_means(model, responsePool, facet_yrs = "combine", c_pool, y_cap) + theme(aspect.ratio = 1)
  b <- model_coeffs(model) + theme(aspect.ratio = 2) 
  
  a + b + patchwork::plot_layout(ncol = 2)
  
  ggsave(paste0(gsub(" ", "_", c_pool), "_coeffs.jpeg"), 
         height = 1500, width = 2300, unit = "px", scale = 1.8,
         path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon/model_coefficients")
}

means_coeffs_compound(above.total, "Aboveground Ecosystem C", y_cap = 200)

