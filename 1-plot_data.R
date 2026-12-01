## smoothing ###################################################################

# smoothing by 5-week moving average (before filtering to the study period)
df_data_plot <- df_data |>
  group_by(category, age_group, location, level, dataset) |>
  arrange(mmwr_week_end, .by_group = TRUE) |>
  # mutate(pct_main_smoothed = zoo::rollmean(pct_main, k = 5, fill = NA, align = "center")) |>
  mutate(pct_main_smoothed = pct_main) |> # no smoothing
  ungroup()

## filter to study period ######################################################

# filter to seasons (2022-2023, 2023-2024, 2024-2025, 2025-2026)
df_data_plot <- df_data_plot |>
  filter((year == 2022 & week >= 40) | (year >= 2023)) |>
  filter((year == 2026 & week <= 20) | (year <= 2025))
# filter((year == 2025 & week <= 39) | (year <= 2024))

# # filter to winter period (week 40 to week 20)
# df_data_plot <- df_data_plot |>
#   filter(winter)

## peak timing #################################################################

# peak timing
df_data_plot <- df_data_plot |>
  group_by(category, age_group, location, level, winter, season, dataset) |>
  arrange(mmwr_week_end, .by_group = TRUE) |>
  mutate(pct_main_peak = {
    if (all(is.na(pct_main_smoothed))) {
      rep(FALSE, length(pct_main_smoothed))
    } else {
      (row_number() == which.max(pct_main_smoothed))
    }
  }) |>
  ungroup()

# all combinations
categories <- sort(unique(df_data_plot$category))
locations  <- sort(unique(df_data_plot$location))
levels     <- sort(unique(df_data_plot$level))
winters    <- sort(unique(df_data_plot$winter))
seasons    <- sort(unique(df_data_plot$season))
datasets   <- sort(unique(df_data_plot$dataset))

# pairs of viruses
pairs <- expand.grid(cat1      = categories,
                     cat2      = categories,
                     # location1 = locations,
                     # level1    = levels,
                     winter1   = winters,
                     season1   = seasons,
                     dataset1  = datasets, stringsAsFactors = FALSE) |>
  filter(cat1 < cat2) |>
  tidyr::crossing(df_data_plot |> distinct(level1 = level, location1 = location)) |>
  mutate(pairname = paste0(cat1, "/", cat2))

# peak timing difference
table_peak <- pairs |>
  rowwise() |>
  mutate(peak1 = (df_data_plot |> filter(category == cat1 & location == location1 & level == level1 & winter == winter1 & season == season1 & dataset == dataset1 & pct_main_peak) |> pull(mmwr_week_end))[1],
         peak2 = (df_data_plot |> filter(category == cat2 & location == location1 & level == level1 & winter == winter1 & season == season1 & dataset == dataset1 & pct_main_peak) |> pull(mmwr_week_end))[1],
         diff = as.numeric(peak1 - peak2) / 7) |>
  ungroup() |>
  filter(!is.na(peak1), !is.na(peak2))

# save csv
if (savefile) write.csv(table_peak,
                        file = paste0("figure-temp/", "1-pct_main-peak", ".csv"),
                        row.names = FALSE)

## plotting ####################################################################

# plot zero values
plot_pct_main_zero  <- function(level_choice = "National", dataset_choice = "NSSP") {
  
  p <- df_data_plot |>
    filter(prp_main == 0) |>
    # filter(winter) |>
    filter(level == level_choice) |>
    filter(dataset == dataset_choice) |>
    ggplot(aes(x = mmwr_week_end, y = location, color = category, shape = category)) +
    geom_blank(
      data = df_data_plot |>
        filter(level == level_choice) |>
        filter(dataset == dataset_choice),
      aes(x = mmwr_week_end, y = location),
      inherit.aes = FALSE
    ) +
    geom_rect(
      data = df_data_plot |>
        filter(!winter) |>
        filter(level == level_choice) |>
        filter(dataset == dataset_choice) |>
        group_by(season) |>
        summarise(
          xmin = min(mmwr_week_end),
          xmax = max(mmwr_week_end),
          .groups = "drop"
        ),
      inherit.aes = FALSE,
      aes(xmin = xmin, xmax = xmax,
          ymin = -Inf, ymax = Inf),
      fill = "darkgray",
      alpha = 0.5
    ) +
    geom_point(size = 3, stroke = 1, alpha = 0.7) +
    facet_grid(~ season, scales = "free_x", space = "free_x") +
    scale_x_date(date_breaks = "2 month", date_labels = "%b", expand = expansion(add = 7/2)) +
    labs(
      # title = "Weekly % of ED Visits",
      x = NULL,
      y = NULL,
      color = case_when(
        dataset_choice == "NSSP"   ~ "ED Visit Diagnosis",
        dataset_choice == "NREVSS" ~ "Laboratory Test",
        TRUE ~ "Category"
      ),
      shape = case_when(
        dataset_choice == "NSSP"   ~ "ED Visit Diagnosis",
        dataset_choice == "NREVSS" ~ "Laboratory Test",
        TRUE ~ "Category"
      )
    ) +
    theme_bw(base_size = 16) +
    theme(legend.position = "bottom",
          panel.spacing.x = unit(0, "lines"),
          # axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text.y = element_text(angle = 0))
  
  # figure height
  height_level <- c("State"    = 9,
                    "HHS"      = 9/3,
                    "National" = 9/5)
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "1-pct_main-zero-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = height_level[level_choice], device = ragg::agg_png)
  
  return(p)
}

# plot for three levels and two datasets
plot_pct_main_zero (level_choice = "National", dataset_choice = "NSSP")
# plot_pct_main_zero (level_choice = "HHS",      dataset_choice = "NSSP")
plot_pct_main_zero (level_choice = "State",    dataset_choice = "NSSP")
plot_pct_main_zero (level_choice = "National", dataset_choice = "NREVSS")
plot_pct_main_zero (level_choice = "HHS",      dataset_choice = "NREVSS")

# plot peak timing
plot_pct_main_peak <- function(level_choice = "National", dataset_choice = "NSSP") {
  
  p <- df_data_plot |>
    filter(pct_main_peak) |>
    filter(winter) |>
    filter(level == level_choice) |>
    filter(dataset == dataset_choice) |>
    ggplot(aes(x = mmwr_week_end, y = location, color = category, shape = category)) +
    geom_blank(
      data = df_data_plot |>
        filter(level == level_choice) |>
        filter(dataset == dataset_choice),
      aes(x = mmwr_week_end, y = location),
      inherit.aes = FALSE
    ) +
    geom_rect(
      data = df_data_plot |>
        filter(!winter) |>
        filter(level == level_choice) |>
        filter(dataset == dataset_choice) |>
        group_by(season) |>
        summarise(
          xmin = min(mmwr_week_end),
          xmax = max(mmwr_week_end),
          .groups = "drop"
        ),
      inherit.aes = FALSE,
      aes(xmin = xmin, xmax = xmax,
          ymin = -Inf, ymax = Inf),
      fill = "darkgray",
      alpha = 0.5
    ) +
    geom_point(size = 3, stroke = 1, alpha = 0.7) +
    facet_grid(~ season, scales = "free_x", space = "free_x") +
    scale_x_date(date_breaks = "2 month", date_labels = "%b", expand = expansion(add = 7/2)) +
    labs(
      # title = "Weekly % of ED Visits",
      x = NULL,
      y = NULL,
      color = case_when(
        dataset_choice == "NSSP"   ~ "ED Visit Diagnosis",
        dataset_choice == "NREVSS" ~ "Laboratory Test",
        TRUE ~ "Category"
      ),
      shape = case_when(
        dataset_choice == "NSSP"   ~ "ED Visit Diagnosis",
        dataset_choice == "NREVSS" ~ "Laboratory Test",
        TRUE ~ "Category"
      )
    ) +
    theme_bw(base_size = 16) +
    theme(legend.position = "bottom",
          panel.spacing.x = unit(0, "lines"),
          # axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text.y = element_text(angle = 0))
  
  # figure height
  height_level <- c("State"    = 9,
                    "HHS"      = 9/3,
                    "National" = 9/5)
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "1-pct_main-peak-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = height_level[level_choice], device = ragg::agg_png)
  
  return(p)
}

# plot for three levels and two datasets
plot_pct_main_peak(level_choice = "National", dataset_choice = "NSSP")
# plot_pct_main_peak(level_choice = "HHS",      dataset_choice = "NSSP")
plot_pct_main_peak(level_choice = "State",    dataset_choice = "NSSP")
plot_pct_main_peak(level_choice = "National", dataset_choice = "NREVSS")
plot_pct_main_peak(level_choice = "HHS",      dataset_choice = "NREVSS")

# plot peak timing difference
plot_pct_main_peak_diff <- function(level_choice = "National", dataset_choice = "NSSP") {
  
  p <- table_peak |>
    filter(winter1) |>
    filter(level1 == level_choice) |>
    filter(dataset1 == dataset_choice) |>
    ggplot(aes(x = diff, y = location1)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_point(shape = 1, size = 2, stroke = 1) +
    facet_grid(season1 ~ pairname, scales = "free_y", space = "free_y") +
    scale_x_continuous(expand = expansion(add = 1)) +
    labs(
      title = case_when(
        dataset_choice == "NSSP"   ~ "Peak timing difference in weekly % of ED visits",
        dataset_choice == "NREVSS" ~ "Peak timing difference in weekly % of test positivity",
        TRUE ~ "Peak timing difference"
      ),
      subtitle = case_when(
        dataset_choice == "NSSP"   ~ "Positive difference = first diagnosis peaked later; negative difference = first diagnosis peaked earlier",
        dataset_choice == "NREVSS" ~ "Positive difference = first test peaked later; negative difference = first test peaked earlier",
        TRUE ~ "Positive difference = first category peaked later; negative difference = first category peaked earlier"
      ),
      x = "Peak timing difference (weeks)",
      y = NULL
    ) +
    theme_bw(base_size = 20) +
    theme(#panel.grid = element_blank(),
      # panel.spacing = unit(0, "lines"),
      strip.text.y = element_text(angle = 0))
  
  # styling
  if (level_choice == "State")
    p <- p +
      # guides(fill = guide_colorbar(barwidth = 1, barheight = 55)) +
      theme(axis.text.y = element_text(size = 9))
  if (level_choice == "HHS")
    p <- p +
      # guides(fill = guide_colorbar(barwidth = 1, barheight = 35)) +
      theme(strip.text.y = element_text(angle = 0))
  if (level_choice == "National")
    p <- p +
      # guides(fill = guide_colorbar(barwidth = 1, barheight = 15)) +
      theme(strip.text.y = element_text(angle = 0))
  
  # figure height
  height_level <- c("State"    = 9*2.2,
                    "HHS"      = 9*1.2,
                    "National" = 9/2)
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "1-pct_main-peak_diff-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = height_level[level_choice], device = "png")
  
  return(p)
}

# plot for three levels and two datasets
plot_pct_main_peak_diff(level_choice = "National", dataset_choice = "NSSP")
# plot_pct_main_peak_diff(level_choice = "HHS",      dataset_choice = "NSSP")
plot_pct_main_peak_diff(level_choice = "State",    dataset_choice = "NSSP")
plot_pct_main_peak_diff(level_choice = "National", dataset_choice = "NREVSS")
plot_pct_main_peak_diff(level_choice = "HHS",      dataset_choice = "NREVSS")

# plot smoothed pct_main with peak timing
plot_pct_main <- function(level_choice = "National", dataset_choice = "NSSP", hhs_choice = NULL) {
  
  # filter
  df_data_plot <- df_data_plot |>
    filter(!is.na(pct_main)) |>
    filter(level == level_choice) |>
    filter(dataset == dataset_choice)
  
  # optional filter
  if (!is.null(hhs_choice))
    df_data_plot <- df_data_plot |>
      filter(hhs_region == hhs_choice)
  
  # ggplot
  p <- df_data_plot |>
    ggplot(aes(x = mmwr_week_end, color = category)) +
    geom_rect(
      data = df_data_plot |>
        filter(!winter) |>
        filter(level == level_choice) |>
        filter(dataset == dataset_choice) |>
        group_by(location, season) |>
        summarise(
          xmin = min(mmwr_week_end),
          xmax = max(mmwr_week_end),
          .groups = "drop"
        ),
      inherit.aes = FALSE,
      aes(xmin = xmin, xmax = xmax,
          ymin = -Inf, ymax = Inf),
      fill = "darkgray",
      alpha = 0.5
    ) +
    # geom_line(aes(y = pct_main), linewidth = 0.5, linetype = "dotted") +
    # geom_point(aes(y = pct_main), size = 1) +
    geom_line(aes(y = pct_main_smoothed), linewidth = 1) +
    # geom_point(aes(x = if_else(pct_main_peak, mmwr_week_end, as.Date(NA)), y = pct_main_smoothed),
    #            shape = 5, size = 3, stroke = 1,
    #            na.rm = TRUE) +
    facet_grid(location ~ season, scales = "free", space = "free_x") +
    scale_x_date(date_breaks = "2 month", date_labels = "%b", expand = expansion(add = 7/2)) +
    labs(
      # title = "Weekly % of ED Visits",
      x = NULL,
      y = case_when(
        dataset_choice == "NSSP"   ~ "Weekly % of ED Visits",
        dataset_choice == "NREVSS" ~ "Weekly % of Test Positivity",
        TRUE ~ "pct_main"
      ),
      color = case_when(
        dataset_choice == "NSSP"   ~ "ED Visit Diagnosis",
        dataset_choice == "NREVSS" ~ "Laboratory Test",
        TRUE ~ "Category"
      )
    ) +
    theme_bw(base_size = 20) +
    theme(panel.spacing.x = unit(0, "lines"),
          # axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text.y = element_text(angle = 0))
  
  if (!is.null(hhs_choice))
    p <- p +
    labs(title = paste0("HHS ", hhs_choice))
  
  # figure height
  height_level <- c("State"    = 9*5,
                    "HHS"      = 9*2,
                    "National" = 9/2)
  
  if (!is.null(hhs_choice))
    height_level["State"] <- 9/4*length(unique(df_data_plot$location))
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "1-pct_main-", level_choice, "-", hhs_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = height_level[level_choice], device = ragg::agg_png)
  
  return(p)
}

# plot for three levels and two datasets
plot_pct_main(level_choice = "National", dataset_choice = "NSSP")
# plot_pct_main(level_choice = "HHS",      dataset_choice = "NSSP")
plot_pct_main(level_choice = "State",    dataset_choice = "NSSP")
plot_pct_main(level_choice = "National", dataset_choice = "NREVSS")
plot_pct_main(level_choice = "HHS",      dataset_choice = "NREVSS")
# plot state level for each HHS region
purrr::walk(paste0("Region ", 1:10), \(hhs_choice) {
  plot_pct_main(level_choice = "State",    dataset_choice = "NSSP", hhs_choice)
})
