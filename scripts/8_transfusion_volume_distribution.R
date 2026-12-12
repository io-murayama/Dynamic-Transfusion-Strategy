### visualization (transfusion volume distribution) ###
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(ggplot2)
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")
library(dplyr)

#========================================#
# Configurations                         #
#========================================#
data_dir   <- "./data"
output_dir <- "./output"
date       <- "20261018"
time_window_width <- 6

dpi_out   <- 600
fill_col  <- "#1F78B4"
xlim_max  <- 1500
binwidth  <- 50
font_family <- if (isTRUE(capabilities("aqua"))) "Arial" else "sans"

#========================================#
# 1. Load data                           #
#========================================#
rdata_path <- file.path(data_dir, paste0("df_", date, "_", time_window_width, "hr.RData"))
raw_dir    <- file.path(data_dir, paste0(date, "_", time_window_width, "hr"))
needed_cols <- c(
  "icu_stay_id", "label_blood_transfusion",
  "transfusion_rbc_ml", "transfusion_whole_blood_ml"
)

df <- NULL
if (file.exists(rdata_path)) {
  e <- new.env()
  load(rdata_path, envir = e)
  if (all(needed_cols %in% names(e$df))) df <- e$df
}

if (is.null(df)) {
  file_list <- list.files(raw_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(file_list) == 0) stop("Neither RData nor raw CSV found for date=", date)
  df <- bind_rows(lapply(
    sort(file_list),
    function(f) read.csv(f, colClasses = c(icu_stay_id = "character"))
  ))
}

#========================================#
# 2. Total transfusion volume (mL)       #
#========================================#
df_window <- df %>%
  mutate(
    total_transfusion_ml =
      coalesce(as.numeric(transfusion_rbc_ml), 0) +
      coalesce(as.numeric(transfusion_whole_blood_ml), 0)
  ) %>%
  filter(label_blood_transfusion == 1, total_transfusion_ml > 0)

message(sprintf("Transfusion windows: n=%d", nrow(df_window)))

#========================================#
# 3. Figure                              #
#========================================#
p <- ggplot(df_window, aes(x = total_transfusion_ml)) +
  geom_histogram(
    binwidth = binwidth,
    fill = fill_col,
    color = "white",
    linewidth = 0.2,
    boundary = 0
  ) +
  scale_x_continuous(
    breaks = seq(0, xlim_max, by = 250),
    expand = expansion(mult = c(0, 0.04))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  coord_cartesian(xlim = c(0, xlim_max), clip = "off") +
  labs(
    x = "Total transfusion volume (mL)",
    y = "Count"
  ) +
  theme_classic() +
  theme(
    text        = element_text(family = font_family),
    axis.text   = element_text(size = 16),
    axis.title  = element_text(size = 16),
    plot.margin = margin(5.5, 18, 5.5, 5.5)
  )

print(p)

f_out <- file.path(
  output_dir,
  paste0(date, "_transfusion_volume_ml_per_episode_", time_window_width, "hr.png")
)
ggsave(f_out, p, width = 12, height = 5, dpi = dpi_out)
message("Saved: ", f_out)
