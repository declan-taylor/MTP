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
library(patchwork)
library(dplyr)


# -----------------------------------------------------------------------------
# 0.  Shared helpers
# -----------------------------------------------------------------------------

# Treatment colour / fill scale — swap out hex codes to match your palette
TREATMENT_COLOURS <- c(
  "clearcut"       =  "#D4A373",
  "seed tree"      ="#A5D6A7",
  "30% retention"  = "#2E7D32",
  "60% retention"  = "#7A6F55"
)

# TREATMENT_COLOURS <- c(
#  "clearcut"       = "#D55E00",
#  "seed tree"      = "#E69F00",
#  "30% retention"  = "#009E73",
#  "60% retention"  = "#0072B2"
#)


scale_trt <- function(aesthetics = c("colour", "fill")) {
  # Build one explicit scale per requested aesthetic.
  # Returning a list is safe — ggplot2 flattens list()s passed to `+`.
  scale_fns <- list(
    colour = scale_colour_manual,
    fill   = scale_fill_manual
  )
  lapply(
    intersect(aesthetics, names(scale_fns)),
    function(aes) scale_fns[[aes]](values = c(
      "clearcut"       =  "#D4A373",
      "seed tree"      ="#A5D6A7",
      "30% retention"  = "#2E7D32",
      "60% retention"  = "#7A6F55"), 
      name = "Treatment")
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
# Significance brackets are drawn with geom_segment + geom_text rather than
# ggsignif, which is unreliable in free_y facets. The bracket data frame
# carries the `year` column so ggplot2 routes each bracket to the correct
# facet automatically.
# Stars: * p<.05  ** p<.01  *** p<.001
# -----------------------------------------------------------------------------

plot_emmeans_col <- function(model,
                             response_lab = "Marginal mean",
                             plot_letter  = "A",
                             alpha        = 0.05) {

  # --- 1a. Marginal means --------------------------------------------------
  emm_df <- as.data.frame(emmeans(model, specs = ~ treatment * year)) %>%
    rename_with(~ "lower", .cols = any_of(c("lower.CL", "asymp.LCL"))) %>%
    rename_with(~ "upper", .cols = any_of(c("upper.CL", "asymp.UCL"))) %>%
    mutate(treatment = factor(treatment, levels = TRT_LEVELS))

  # --- 1b. Pairwise contrasts (Tukey) across all years in one call ---------
  pw_df <- as.data.frame(
    pairs(emmeans(model, specs = ~ treatment | year), adjust = "tukey")
  ) %>%
    filter(p.value < alpha) %>%
    mutate(
      stars = ifelse(p.value < 0.001, "***",
              ifelse(p.value < 0.01,  "**", "*"))
    )

  # --- 1c. Build bracket coordinate data frame ----------------------------
  # x positions are the integer codes of the treatment factor (1–4).
  # Brackets are staggered vertically within each facet.
  brackets <- if (nrow(pw_df) > 0) {
    pw_df %>%
      mutate(
        trt1 = trimws(sub(" - .*", "", contrast)),
        trt2 = trimws(sub(".* - ", "", contrast)),
        x1   = as.integer(factor(trt1, levels = TRT_LEVELS)),
        x2   = as.integer(factor(trt2, levels = TRT_LEVELS))
      ) %>%
      # per-facet y stagger: rank brackets by span width (widest on top)
      group_by(year) %>%
      arrange(year, desc(abs(x2 - x1))) %>%
      mutate(
        rank  = row_number(),
        y_max = max(emm_df$upper[emm_df$year == first(year)], na.rm = TRUE),
        y_rng = max(emm_df$upper, na.rm = TRUE) -
                min(emm_df$emmean, na.rm = TRUE),
        y_pos = y_max + y_rng * 0.08 * rank
      ) %>%
      ungroup()
  } else {
    NULL
  }

  # Tick drop length (2 % of overall range)
  tick_drop <- (max(emm_df$upper, na.rm = TRUE) -
                min(emm_df$emmean, na.rm = TRUE)) * 0.02

  # --- 1d. Base plot -------------------------------------------------------
  p <- ggplot(emm_df,
              aes(x = treatment, y = emmean,
                  colour = treatment, fill = treatment)) +
    geom_col(width = 0.75, alpha = 0.85) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      width     = 0.15,
      colour    = "grey30",
      linewidth = 0.4
    ) +
    scale_trt(c("colour", "fill")) +
    facet_wrap(~ year, scales = "free_y", ncol = 2) +
    labs(y = response_lab, x = NULL, tag = plot_letter) +
    theme_MTPemm() +
    theme(
      axis.text.x     = element_text(angle = 30, hjust = 1, colour = "black"),
      legend.position = "none",
      plot.tag        = element_text(face = "bold", size = 12)
    )

  # --- 1e. Add brackets if any significant pairs exist --------------------
  if (!is.null(brackets)) {
    p <- p +
      # Horizontal bar
      geom_segment(
        data        = brackets,
        aes(x = x1, xend = x2, y = y_pos, yend = y_pos),
        inherit.aes = FALSE,
        colour      = "grey20",
        linewidth   = 0.4
      ) +
      # Left tick
      geom_segment(
        data        = brackets,
        aes(x = x1, xend = x1, y = y_pos, yend = y_pos - tick_drop),
        inherit.aes = FALSE,
        colour      = "grey20",
        linewidth   = 0.4
      ) +
      # Right tick
      geom_segment(
        data        = brackets,
        aes(x = x2, xend = x2, y = y_pos, yend = y_pos - tick_drop),
        inherit.aes = FALSE,
        colour      = "grey20",
        linewidth   = 0.4
      ) +
      # Star label
      geom_text(
        data        = brackets,
        aes(x = (x1 + x2) / 2, y = y_pos, label = stars),
        inherit.aes = FALSE,
        vjust       = -0.2,
        size        = 3.2,
        colour      = "grey20"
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

plot_AHM_slopes <- function(model, response_lab, plot_letter = "B") {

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
      y = paste0("AHM effect on ", response_lab),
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
                        response_lab = response_lab,
                        plot_letter = "B")

  # Stack vertically; tweak layout as needed
  pA / pB +
    plot_layout(
      heights = heights %||% c(1.6, 1)
    )
}


# Veg calls ===================================================================
fig_shannon <- make_multipanel(under.shannon,
                              response_lab = "Shannon diversity (H')")
ggsave("./figures/veg/multipanel/fig_shannon.jpeg", fig_shannon, width = 8, height = 8, dpi = 300)

fig_richness <- make_multipanel(under.richness,
                               response_lab = "Species richness")
ggsave("./figures/veg/multipanel/fig_richness.jpeg", fig_richness, width = 8, height = 8, dpi = 300)

fig_pctCov <- make_multipanel(under.pctCov,
                            response_lab = "Percent cover (%)")
ggsave("./figures/veg/multipanel/fig_pctCov.jpeg", fig_pctCov, width = 8, height = 8, dpi = 300)



# C calls ===================================================================
make_multipanel(totalC,
                response_lab = "total ecosystem carbon (Mg ha⁻¹)")
