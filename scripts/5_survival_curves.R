### visualization (survival curves) ###
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(ggplot2)

#========================================#
# Configurations                         #
#========================================#
data_dir   <- './data/'
output_dir <- './output/'
date       <- '20261018'
time_window_width <- 6
cov_order_label <- "fwd"
dpi_out <- 600

sg_to_plot <- c(
  all                       = "All patients",
  age_70_or_older           = "Age ≥ 70",
  age_under_70              = "Age < 70",
  age_65_or_older           = "Age ≥ 65",
  age_under_65              = "Age < 65",
  high_base_mbp             = "Initial MAP ≥ 65",
  low_base_mbp              = "Initial MAP < 65",
  acute_coronary_syndrome   = "ACS",
  septic_shock              = "Septic shock",
  admission_2019_or_earlier = "ICU admission ≤ 2019",
  admission_2020_or_later   = "ICU admission ≥ 2020"
)

# Expanded y-limits and figure sizes by subgroup
expanded_cfg <- list(
  all                       = list(ylim = 0.80, yby = 0.05, w = 7, h = 4.0),
  age_70_or_older           = list(ylim = 0.80, yby = 0.05, w = 7, h = 3.5),
  age_under_70              = list(ylim = 0.80, yby = 0.05, w = 7, h = 3.5),
  age_65_or_older           = list(ylim = 0.80, yby = 0.05, w = 7, h = 3.5),
  age_under_65              = list(ylim = 0.80, yby = 0.05, w = 7, h = 3.5),
  high_base_mbp             = list(ylim = 0.85, yby = 0.05, w = 7, h = 3.5),
  low_base_mbp              = list(ylim = 0.60, yby = 0.10, w = 7, h = 3.5),
  acute_coronary_syndrome   = list(ylim = 0.75, yby = 0.05, w = 7, h = 3.5),
  septic_shock              = list(ylim = 0.40, yby = 0.10, w = 7, h = 3.5),
  admission_2019_or_earlier = list(ylim = 0.80, yby = 0.05, w = 7, h = 3.5),
  admission_2020_or_later   = list(ylim = 0.80, yby = 0.05, w = 7, h = 3.5)
)

pal_col <- c(
  "7 g/dL" = "#A6CEE3",
  "8 g/dL" = "#1F78B4",
  "9 g/dL" = "#08306B"
)

make_surv_plot <- function(dfc, followup_length, title, ylim, y_breaks_by) {
  ggplot(dfc, aes(x = time_points)) +
    geom_line(aes(y = surv7_mean, colour = "7 g/dL"), linewidth = 0.8) +
    geom_line(aes(y = surv8_mean, colour = "8 g/dL"), linewidth = 0.8) +
    geom_line(aes(y = surv9_mean, colour = "9 g/dL"), linewidth = 0.8) +
    scale_x_continuous(
      limits = c(0, followup_length),
      breaks = seq(0, followup_length, by = 7)
    ) +
    scale_y_continuous(
      limits = c(ylim, 1.00),
      breaks = seq(ylim, 1.00, by = y_breaks_by)
    ) +
    scale_colour_manual(values = pal_col) +
    labs(
      x      = "Days Since First Hb < 9 g/dL in ICU",
      y      = "Survival Proportion",
      colour = "Hb Threshold",
      title  = title
    ) +
    theme_classic() +
    theme(
      text            = element_text(family = "Arial"),
      axis.text       = element_text(size = 16),
      axis.title      = element_text(size = 16),
      legend.text     = element_text(size = 18),
      legend.title    = element_text(size = 18),
      legend.position = "right",
      plot.title      = element_text(size = 18)
    )
}

saved <- character()

for (sg in names(sg_to_plot)) {
  load_path <- paste0(
    output_dir, date, "_gformula_ci_",
    time_window_width, "hr_", cov_order_label, "_", sg, ".RData"
  )
  if (!file.exists(load_path)) {
    warning("Missing: ", load_path)
    next
  }
  e <- new.env()
  load(load_path, envir = e)
  dfc <- e$results[[paste0("combined_", sg)]]
  followup_length <- e$followup_length

  # Full y-axis (0-1)
  p_full <- make_surv_plot(
    dfc, followup_length, sg_to_plot[[sg]],
    ylim = 0.00, y_breaks_by = 0.20
  )
  f_full <- file.path(
    output_dir,
    sprintf(
      "%s_g_surv_combined_%shr_%s_%s_full.png",
      date, time_window_width, cov_order_label, sg
    )
  )
  ggsave(f_full, p_full, width = 8, height = 6, dpi = dpi_out)
  message("Saved: ", f_full)
  saved <- c(saved, f_full)

  # Expanded view
  cfg <- expanded_cfg[[sg]]
  p_exp <- make_surv_plot(
    dfc, followup_length, sg_to_plot[[sg]],
    ylim = cfg$ylim, y_breaks_by = cfg$yby
  )
  f_exp <- file.path(
    output_dir,
    sprintf(
      "%s_g_surv_combined_%shr_%s_%s_expanded.png",
      date, time_window_width, cov_order_label, sg
    )
  )
  ggsave(f_exp, p_exp, width = cfg$w, height = cfg$h, dpi = dpi_out)
  message("Saved: ", f_exp)
  saved <- c(saved, f_exp)
}

print(saved)
