# =============================================================================
# Multi-panel figure: Marginal means (col) + AHM interaction slopes
# Models follow naming convention: <reservoir>.<response>
#   e.g.  under.shannon, under.richness, under.cover
#
# Dependencies:
#   emmeans, ggplot2, ggsignif, patchwork, dplyr
# =============================================================================

library(emmeans)
library(ggplot2)
library(ggsignif)
library(patchwork)
library(dplyr)


# -----------------------------------------------------------------------------
# 0.  Shared helpers
# -----------------------------------------------------------------------------

# Treatment colour / fill scale — swap out hex codes to match your palette
TREATMENT_COLOURS <- c(
  "clearcut"       = "#D55E00",
  "seed tree"      = "#E69F00",
  "30% retention"  = "#009E73",
  "60% retention"  = "#0072B2"
)

scale_trt <- function(aesthetics = c("colour", "fill")) {
  # Build one explicit scale per requested aesthetic.
  # Returning a list is safe — ggplot2 flattens list()s passed to `+`.
  scale_fns <- list(
    colour = scale_colour_manual,
    fill   = scale_fill_manual
  )
  lapply(
    intersect(aesthetics, names(scale_fns)),
    function(aes) scale_fns[[aes]](values = TREATMENT_COLOURS, name = "Treatment")
  )
}

# Minimal theme shared by both panels
theme_MTPemm <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor  = element_blank(),
      strip.background  = element_rect(fill = "grey92", colour = NA),
      strip.text        = element_text(face = "bold"),
      legend.key.size   = unit(0.4, "cm")
    )
}

# Treatment factor order (edit to match your data)
TRT_LEVELS <- c("clearcut", "seed tree", "30% retention", "60% retention")


# -----------------------------------------------------------------------------
# 1.  Panel A — Marginal-mean column plot with significance brackets
# -----------------------------------------------------------------------------
#
# Arguments
#   model        : fitted model object accepted by emmeans()
#   response_lab : y-axis label string, e.g. "Shannon diversity"
#   plot_letter  : panel tag, e.g. "A"
#   alpha        : significance threshold for brackets (default 0.05)
#
# Significance brackets
#   ggsignif::geom_signif() draws brackets from pairwise contrasts.
#   We extract all pairs with p < alpha and pass them as a list.
#   Stars follow conventional cutoffs: * <.05  ** <.01  *** <.001
# -----------------------------------------------------------------------------

plot_emmeans_col <- function(model,
                             response_lab  = "Marginal mean",
                             plot_letter   = "A",
                             alpha         = 0.05) {
  
  # --- 1a. Extract marginal means -----------------------------------------
  emm <- emmeans(model, specs = ~ treatment * year)
  
  emm_df <- as.data.frame(emm) %>%
    rename_with(~ "lower", .cols = any_of(c("lower.CL", "asymp.LCL"))) %>%
    rename_with(~ "upper", .cols = any_of(c("upper.CL", "asymp.UCL"))) %>%
    mutate(
      treatment = factor(treatment, levels = TRT_LEVELS)
    )
  
  # --- 1b. Pairwise contrasts per year for brackets -----------------------
  # Returns a nested list: list(year_val = list of significant pairs)
  pairs_by_year <- lapply(
    split(emm_df, emm_df$year),
    function(sub) {
      yr_val  <- unique(sub$year)
      pw      <- as.data.frame(pairs(emmeans(model,
                                             specs = ~ treatment,
                                             by    = "year",
                                             at    = list(year = yr_val))))
      sig     <- pw[pw$p.value < alpha, , drop = FALSE]
      
      if (nrow(sig) == 0) return(NULL)
      
      # Build ggsignif annotation list
      # Each element: list(comparisons, annotations, y_position)
      sig_pairs <- strsplit(as.character(sig$contrast), " - ")
      sig_stars <- ifelse(sig$p.value < 0.001, "***",
                          ifelse(sig$p.value < 0.01,  "**", "*"))
      
      list(pairs = sig_pairs, stars = sig_stars, pvals = sig$p.value)
    }
  )
  
  # --- 1c. Build the base plot --------------------------------------------
  p <- ggplot(emm_df,
              aes(x = treatment, y = emmean,
                  colour = treatment, fill = treatment)) +
    geom_col(width = 0.75, alpha = 0.7) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      width     = 0.15,
      colour    = "grey30",
      linewidth = 0.4
    ) +
    scale_trt(c("colour", "fill")) +
    facet_wrap(
      ~ year,
      scales = "free_y",
      ncol   = 2
    ) +
    labs(
      y   = response_lab,
      x   = NULL,
      tag = plot_letter
    ) +
    theme_MTPemm() +
    theme(
      axis.text.x     = element_text(angle = 30, hjust = 1, colour = "black"),
      legend.position = "none",
      plot.tag        = element_text(face = "bold", size = 12)
    )
  
  # --- 1d. Add significance brackets per facet ----------------------------
  # ggsignif works within facets when the facet variable is mapped and the
  # comparisons / y_position vectors are supplied directly.
  #
  # Strategy: loop over years, compute staggered y_positions, add layers.
  
  for (yr in names(pairs_by_year)) {
    info <- pairs_by_year[[yr]]
    if (is.null(info)) next
    
    sub     <- emm_df[emm_df$year == yr, ]
    y_max   <- max(sub$upper, na.rm = TRUE)
    y_step  <- (max(emm_df$upper, na.rm = TRUE) - min(emm_df$emmean, na.rm = TRUE)) * 0.10
    
    y_positions <- y_max + y_step * seq_along(info$pairs)
    
    p <- p +
      ggsignif::geom_signif(
        data        = data.frame(year = yr),             # tie to correct facet
        comparisons = info$pairs,
        annotations = info$stars,
        y_position  = y_positions,
        tip_length  = 0.01,
        textsize    = 3.2,
        colour      = "grey20",
        inherit.aes = FALSE,
        aes(x = treatment, y = emmean)
      )
  }
  
  p
}


# -----------------------------------------------------------------------------
# 2.  Panel B — AHM × Retention interaction slopes
# -----------------------------------------------------------------------------
#
# Arguments
#   model       : fitted model object accepted by emtrends()
#   plot_letter : panel tag, e.g. "B"
# -----------------------------------------------------------------------------

plot_AHM_slopes <- function(model, plot_letter = "B") {
  
  emtrends_df <- as.data.frame(
    emtrends(model,
             specs = ~ year * treatment,
             var   = "AHM")
  ) %>%
    rename_with(~ "lower", .cols = any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = any_of(c("asymp.UCL", "upper.CL"))) %>%
    mutate(
      treatment_f = factor(treatment, levels = TRT_LEVELS),
      x_jit       = as.numeric(treatment_f) + ifelse(year == "1yr post", -0.15, +0.15)
    )
  
  ggplot(emtrends_df,
         aes(x = x_jit, y = AHM.trend)) +
    
    # Wide CI ribbon (linerange)
    geom_linerange(
      aes(ymin = lower, ymax = upper),
      linewidth = 2.5,
      colour    = "#9EC5FF",
      alpha     = 0.45
    ) +
    
    # Point estimates — shape distinguishes year
    geom_point(
      aes(shape = year),
      colour = "black",
      size   = 2.2
    ) +
    
    # Value labels
    geom_text(
      aes(label = sprintf("%.3f", AHM.trend)),
      hjust    = -0.35,
      size     = 2.9,
      colour   = "black"
    ) +
    
    # Reference line at zero
    geom_hline(yintercept = 0,
               linetype   = "dashed",
               linewidth  = 0.35,
               colour     = "grey40") +
    
    scale_x_continuous(
      breaks = seq_along(TRT_LEVELS),
      labels = TRT_LEVELS,
      expand = expansion(mult = c(0.08, 0.18))   # room for labels on right
    ) +
    
    scale_shape_manual(
      name   = "Post-harvest\ninterval",
      values = c("1yr post" = 16, "3yr post" = 17)
    ) +
    
    labs(
      x   = "Retention treatment",
      y   = "AHM \u2013 Retention Interaction Slope",
      tag = plot_letter
    ) +
    
    theme_MTPemm() +
    theme(
      plot.tag = element_text(face = "bold", size = 12)
    )
}


# -----------------------------------------------------------------------------
# 3.  Combine panels with patchwork
# -----------------------------------------------------------------------------
#
# Usage:
#   fig <- make_multipanel(under.shannon,
#                          response_lab = "Shannon diversity (H')")
#   ggsave("fig_under_shannon.pdf", fig, width = 9, height = 7)
# -----------------------------------------------------------------------------

make_multipanel <- function(model,
                            response_lab  = "Marginal mean",
                            width_ratio   = c(1.4, 1),   # col plot wider
                            heights       = NULL) {
  
  pA <- plot_emmeans_col(model,
                         response_lab = response_lab,
                         plot_letter  = "A")
  
  pB <- plot_AHM_slopes(model,
                        plot_letter = "B")
  
  # Stack vertically; tweak layout as needed
  pA / pB +
    plot_layout(
      heights = heights %||% c(1.1, 1)
    )
}


# =============================================================================
# Example calls (uncomment and adapt)
# =============================================================================

# fig_shannon <- make_multipanel(under.shannon,
#                                response_lab = "Shannon diversity (H')")
# ggsave("fig_shannon.pdf", fig_shannon, width = 8, height = 8, dpi = 300)

# fig_richness <- make_multipanel(under.richness,
#                                 response_lab = "Species richness")
# ggsave("fig_richness.pdf", fig_richness, width = 8, height = 8, dpi = 300)

# fig_cover <- make_multipanel(under.cover,
#                              response_lab = "Percent cover (%)")
# ggsave("fig_cover.pdf", fig_cover, width = 8, height = 8, dpi = 300)