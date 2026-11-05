
# Data preparation and exploration --------------------------------------------

# NA management: when grouping C data, it is only situations where there are 
# numbers involved should NA be treated as 0. Helper function to define this:
sum_or_na <- function(...) {
  x <- c(...)
  if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
}


## Function from Zuur 2016 to make a plot for examining covariates
explore_variables <- function(data, response_var_as_string, var_list){
  Z <- as.vector(as.matrix(data[, var_list]))
  
  MyNames <- names(data[, var_list])
  
  Y10 <- rep(data[[response_var_as_string]],
             length(MyNames)) #Setup the data in vector format for the xyplot
  
  ID10 <- rep(MyNames, each = length(data[[response_var_as_string]]))
  
  xyplot(Y10 ~ Z | ID10, col = 1,
         strip = function(bg='white',...) strip.default(bg='white',...),
         scales = list(alternating = T,
                       x = list(relation = "free"),
                       y = list(relation = "same")),
         xlab = "Covariates, RF rep 4 removed",
         par.strip.text = list(cex = 0.8),
         ylab = paste(response_var_as_string),
         panel=function(x, y, subscripts,...){
           panel.grid(h =- 1, v = 2)
           panel.points(x, y, col = 1, pch = 16)
           panel.loess(x, y, span = 0.7, col=1, lwd=2)
         })
}



# Figure helpers ---------------------------------------------------------------

scale_trt <- function(scale = c("colour", "fill")) {
  
  values <- c("#D4A373","#A5D6A7","#2E7D32","#7A6F55")
  # values <- c("#00C48A","#0057FF","#FF8C00","#9C27B0")
  
  out <- list()
  
  if ("colour" %in% scale) {out <- c(out, scale_color_manual(name = "treatment",
                                                             values = values))}
  if ("fill" %in% scale) {out <- c(out, scale_fill_manual(name = "treatment",
                                                          values = values))}
  
  out
}

theme_MTPemm <- function(base_size = 10) {
  theme_bw(base_size = base_size,
           base_family = "Times") +
    theme(
      panel.grid.minor  = element_blank(),
      strip.background  = element_rect(fill = "grey92", colour = NA),
      strip.text        = element_text(face = "bold"),
      legend.key.size   = unit(0.4, "cm")
    )
}



custom_ggsave <- function(filename, device = "jpeg",
                          scale = 1, aspect_ratio = 1){
  ggsave(
    filename = paste0("./figures/", filename, ".", device),
    scale = scale,
    width = 9 * aspect_ratio, height = 9, units = "in",
    dpi = 650 
  )
}
 

# EMM Tables ----------------------------------------------------------------
library(gt)

# Label the spanning header in the table with the appropriate response variable
spanner_label <- function(name) {
  case_when(
    grepl("shannon",         name, ignore.case = TRUE) ~ "Mean Shannon diversity (H), (95% CI)",
    grepl("richness",        name, ignore.case = TRUE) ~ "Mean species richness (count), (95% CI)",
    grepl("abundance", name, ignore.case = TRUE) ~ "Mean abundance (percent cover %), (95% CI)",
    # carbon subs out generic fallback since it's not in the model names
    .default = "Mean carbon (Mg ha⁻¹), (95% CI)"
  )
}

# Extract the test emm uses from the dataframe of the emm pairs object
test_name <- function(pairs_df) {
  test_name <- intersect(c("z.ratio", "t.ratio"), names(pairs_df))
  if (length(test_name) != 1) stop("Can't identify test: expected exactly one of z.ratio / t.ratio")
  c(z.ratio = "z-test", t.ratio = "t-test")[[test_name]]
}

# Unicode characters to explain significance
sig_legend <- "\u2020p\u202f<\u202f0.10, *p\u202f<\u202f0.05, **p\u202f<\u202f0.01, ***p\u202f<\u202f0.001."

emmtable_yr.trt <- function(model, spanner){
  
  emm <- emmeans(model, ~ year | treatment, type = "response", mode = "latent") 
  
  pairs <- as.data.frame(pairs(emm,
                               reverse = TRUE,
                               adjust = "bonferroni"))
  
  
  test <- test_name(pairs)
  
  pairs <- pairs %>%
    rename(estimate_ratio = any_of(c("estimate", "ratio"))) %>%
    mutate(stars = case_when(p.value < 0.001 ~ "***",
                             between(p.value, 0.001, 0.01) ~ "**",
                             between(p.value, 0.01, 0.05) ~ "*",
                             between(p.value, 0.05, 0.1) ~ "\u2020",
                             .default = ""),
           p.value = ifelse(p.value < 0.001, paste("p < 0.001", stars), 
                            paste(round(p.value, 3), stars)),
           contrast = round(estimate_ratio, 2)) %>%
    select(treatment, contrast, p.value)
  
  if(family(model)$link == "identity"){
    table <- gt(as.data.frame(emm) %>%
                  rename(lower.CL = any_of(c("lower.CL", "asymp.LCL")),
                         upper.CL = any_of(c("upper.CL", "asymp.UCL"))) %>%
                  mutate(across(where(is.numeric), ~round(., 2)),
                         mean.95 = paste0(emmean, " (", lower.CL, " — ", upper.CL, ")")) %>%
                  pivot_wider(names_from = year,
                              values_from = mean.95,
                              names_glue = "{year} mean",
                              id_cols = treatment) %>%
                  left_join(pairs)) |>
      tab_spanner(label = paste("Difference (3yr − 1yr)"),
                  columns = c(contrast, p.value)) |>
      tab_source_note(source_note = paste0(
        "Means and 95% CIs estimated on the link (identity) scale. ",
        "Differences from emmeans pairwise contrasts (", test, "). ", sig_legend))
    } 
  
  if(family(model)$link == "log"){
    table <- gt(as.data.frame(emm) %>%
                  rename(response = any_of(c("response", "rate"))) %>%
                  mutate(across(where(is.numeric), ~round(., 2)),
                         mean.95 = paste0(response, " (", asymp.LCL, " — ", asymp.UCL, ")")) %>%
                  pivot_wider(names_from = year,
                              values_from = mean.95,
                              names_glue = "{year} mean",
                              id_cols = treatment) %>%
                  left_join(pairs)) |>
      tab_spanner(label = paste("Ratio (3yr / 1yr)"),
                  columns = c(contrast, p.value)) |> 
      tab_source_note(source_note = paste0(
        "Means and 95% CIs back-transformed from the link scale. ",
        "Ratios from emmeans pairwise contrasts (", test, "). ", sig_legend))
  } 
  
  table <- table |>
    opt_stylize(style = 1) |>
    tab_spanner(label = spanner,
                columns = c(`1yr post mean`, `3yr post mean`)) |>
    tab_options(table.font.size = px(13),
                column_labels.font.weight = "bold") |>
    cols_align(align = "center", columns = everything())
  
  table
  
}

emmtable_trt.yr <- function(model){
  
  emm <- emmeans(model, ~ treatment | year, type = "response", mode = "latent") 
  
  pairs <- as.data.frame(pairs(emm,
                               adjust = "bonferroni"))
  
  test <- test_name(pairs)
  
  pairs <- pairs %>%
    mutate(stars = case_when(p.value < 0.001 ~ "***",
                             between(p.value, 0.001, 0.01) ~ "**",
                             between(p.value, 0.01, 0.05) ~ "*",
                             between(p.value, 0.05, 0.1) ~ "\u2020",
                             .default = ""),
           p.value = ifelse(p.value < 0.001, paste("p < 0.001", stars), 
                            paste(round(p.value, 3), stars)))
  
  if(family(model)$link == "identity"){
    
    pairs <- pairs %>%
      mutate(estimate = round(estimate, 2)) %>%
      select(year, contrast, estimate, p.value) %>%
      pivot_wider(values_from = c(estimate, p.value),
                  names_from = year,
                  names_glue = "{.value}, {year}")
    
    table <- gt(pairs) |>
      cols_label(
        `estimate, 1yr post` = "difference", 
        `p.value, 1yr post` = "p.value", 
        `estimate, 3yr post` = "difference ", 
        `p.value, 3yr post` = "p.value"
      ) |>
      tab_spanner(label = "1yr post-harvest",
                  columns = c(`estimate, 1yr post`, `p.value, 1yr post`)) |> 
      tab_spanner(label = "3yr post-harvest",
                  columns = c(`estimate, 3yr post`, `p.value, 3yr post`)) |>
      tab_source_note(source_note = paste0(
        "Differences of modelled treatment means from emmeans pairwise contrasts, ",
        "Bonferroni-adjusted within year (", test, "). ", sig_legend))
  } 
  
  if(family(model)$link == "log"){
    
    pairs <- pairs %>%
      mutate(ratio = round(ratio, 2)) %>%
      select(year, contrast, ratio, p.value) %>%
      pivot_wider(values_from = c(ratio, p.value),
                  names_from = year,
                  names_glue = "{.value}, {year}")
    
    table <- gt(pairs) |>
      cols_label(
        `ratio, 1yr post` = "ratio", 
        `p.value, 1yr post` = "p.value", 
        `ratio, 3yr post` = "ratio ", 
        `p.value, 3yr post` = "p.value"
      ) |>
      tab_spanner(label = "1yr post-harvest",
                  columns = c(`ratio, 1yr post`, `p.value, 1yr post`)) |> 
      tab_spanner(label = "3yr post-harvest",
                  columns = c(`ratio, 3yr post`, `p.value, 3yr post`)) |>
      tab_source_note(source_note = paste0(
        "Ratios of back-transformed model means (first / second treatment) from emmeans pairwise contrasts, ",
        "Bonferroni-adjusted within year (", test, "). ", sig_legend))
  } 
  
  table <- table |>      
    opt_stylize(style = 1) |>
    tab_options(table.font.size = px(13),
                column_labels.font.weight = "bold") |>
    cols_align(align = "center", columns = everything())
  
  table
  
}

emmtable_yr.trt.ahm <- function(model){
  
  emm <- emtrends(model, ~ year | treatment, var = "AHM", 
                 type = "response", mode = "latent") 
  
  pairs <- as.data.frame(pairs(emm,
                               reverse = TRUE,
                               adjust = "bonferroni"))
  
  test <- test_name(pairs)
  
  pairs <- pairs %>%
    #rename(estimate_ratio = any_of(c("estimate", "ratio"))) %>%
    mutate(stars = case_when(p.value < 0.001 ~ "***",
                             between(p.value, 0.001, 0.01) ~ "**",
                             between(p.value, 0.01, 0.05) ~ "*",
                             between(p.value, 0.05, 0.1) ~ "\u2020",
                             .default = ""),
           p.value = ifelse(p.value < 0.001, paste("p < 0.001", stars), 
                            paste(round(p.value, 3), stars)),
           contrast = signif(estimate, 2)) %>%
    select(treatment, contrast, p.value)
  
  # Stopper function because my labelling would not address ratios or other contrasts.
  # stopifnot("estimate" %in% names(pairs))
  
  if(family(model)$link == "identity"){
    table <- gt(as.data.frame(emm) %>%
                  rename(lower.CL = any_of(c("lower.CL", "asymp.LCL")),
                         upper.CL = any_of(c("upper.CL", "asymp.UCL"))) %>%
           mutate(across(where(is.numeric), ~signif(., 2)),
                  mean.95 = paste0(AHM.trend, " (", lower.CL, " — ", upper.CL, ")")) %>%
           pivot_wider(names_from = year,
                       values_from = mean.95,
                       id_cols = treatment) %>%
           left_join(pairs)) |>
      tab_spanner(label = paste("Difference in slope (3yr − 1yr)"),
                  columns = c(contrast, p.value)) |> 
      tab_source_note(source_note = paste0(
        "Slopes and 95% CIs are on the link (identity) scale. ",
        "Slope differences are from emmeans pairwise contrasts per unit AHM (", test, "). ", sig_legend))
  } 
  
  if(family(model)$link == "log"){
    table <- gt(as.data.frame(emm) %>%
                  rename(response = any_of(c("response", "rate"))) %>%
                  rename(response = any_of(c("response", "rate"))) %>%
                  mutate(across(where(is.numeric), ~signif(., 2)),
                         mean.95 = paste0(AHM.trend, " (", asymp.LCL, " — ", asymp.UCL, ")")) %>%
                  pivot_wider(names_from = year,
                              values_from = mean.95,
                              id_cols = treatment) %>%
                  left_join(pairs)) |>
      # log branch of emmtable_yr.trt.ahm
      tab_spanner(label = "Difference in log-slope (3yr − 1yr)",
                  columns = c(contrast, p.value)) |>
      tab_source_note(source_note = paste0(
        "Slopes and 95% CIs are on the link (log) scale. ",
        "Slope differences are from emmeans pairwise contrasts on the log(response) scale per unit AHM (", test, "). ", sig_legend))
      } 
  
  
  table <- table |>
    opt_stylize(style = 1) |>
    tab_spanner(label = paste("AHM trendline, (95% CI)"),
                columns = c(`1yr post`, `3yr post`)) |>
    tab_options(table.font.size = px(13),
                column_labels.font.weight = "bold") |>
    cols_align(align = "center", columns = everything())

  
  table
}



