## lagged correlation functions ################################################

# lag < 0: first leads second
# lag > 0: first lags second

# shift time series by lag weeks
shift_vec <- function(x, lag_week) {
  if (lag_week > 0) dplyr::lag(x, lag_week) else if (lag_week < 0) dplyr::lead(x, -lag_week) else x
}

# grid of lagged correlations
cor_by_lag <- function(a, b, lag_max) {
  tibble(lag_week = -lag_max:lag_max,
         corr     = sapply(lag_week, function(l) cor(a, shift_vec(b, l), use = "pairwise.complete.obs")))
}

# bootstrap for correlation at a given lag
boot_corr_ci <- function(a, b, lag_week = 0) {
  # block bootstrap over time
  fit <- boot::tsboot(
    tseries   = na.omit(cbind(a, shift_vec(b, lag_week))),
    statistic = function(tseries) cor(tseries[,1], tseries[,2], use = "pairwise.complete.obs"),
    R         = 1000, # bootstrap replicates for CI
    l         = round((length(a) - abs(lag_week))^(1/3)), # block length
    sim       = "fixed"
  )
  # 95% percentile CI
  stats::quantile(fit$t, c(0.025, 0.975), na.rm = TRUE)
}

## correlation analysis ########################################################

# filter to seasons (2022-2023, 2023-2024, 2024-2025, 2025-2026)
df_data_3 <- df_data |>
  filter(season %in% c("2022-2023", "2023-2024", "2024-2025", "2025-2026"))
# filter(season %in% c("2022-2023", "2023-2024", "2024-2025"))

# filter to all seasons (2018-2019 to 2024-2025)
# df_data_3 <- df_data |>
#   filter(dataset == "NSSP") |>
#   filter(season %in% paste0(2018:2024, "-", 2019:2025))

# filter to two pre-covid seasons (2018-2019, 2019-2020)
# df_data_3 <- df_data |>
#   filter(dataset == "NSSP") |>
#   filter(category != "COVID-19") |>
#   filter(season %in% c("2018-2019", "2019-2020"))

# filter to non-covid seasons (exclude 2020-2021 to 2021-2022)
# df_data_3 <- df_data |>
#   filter(dataset == "NSSP") |>
#   filter(category != "COVID-19") |>
#   filter(season %in% c("2018-2019", "2019-2020",
#                        "2022-2023", "2023-2024", "2024-2025"))

# all viruses
categories <- sort(unique(df_data_3$category))

# pairs of viruses
pairs <- expand.grid(cat1 = categories, cat2 = categories, stringsAsFactors = FALSE) |>
  filter(cat1 < cat2) |>
  mutate(pairname = paste0(cat1, "/", cat2))

# periods to consider
seasons <- sort(unique(df_data_3$season))
periods <- c("All",                      # full time series
             paste0("Full season ", seasons), # three seasons
             paste0("Season ", seasons)) # three winters
periods <-   paste0("Season ", seasons)  # three winters

list_cor <- list() # to store results

system.time({ # start timing
  for (period in periods) {
    
    # subset by period
    if (period == "All") {
      df_data_period <- df_data_3
    } else if (startsWith(period, "Full season")) {
      season1 <- sub("Full season ", "", period)
      df_data_period <- df_data_3 |> filter(season == season1)
    } else if (startsWith(period, "Season")) {
      season1 <- sub("Season ", "", period)
      df_data_period <- df_data_3 |> filter(season == season1 & winter)
    }
    
    # store results for this period
    list_cor[[period]] <- vector("list", nrow(pairs))
    names(list_cor[[period]]) <- pairs$pairname
    
    for (i in seq_len(nrow(pairs))) {
      pairname  <- pairs$pairname[i]
      cat1      <- pairs$cat1[i]
      cat2      <- pairs$cat2[i]
      
      # subset to the two categories and pivot wide to two columns (cat1, cat2)
      df_data_pair <- df_data_period |>
        filter(category %in% c(cat1, cat2)) |>
        select(category, level, location, dataset, year, week, mmwr_week_end, pct_main) |>
        pivot_wider(
          names_from  = category,
          values_from = pct_main
        ) |>
        arrange(level, location, mmwr_week_end)
      
      # compute correlations by location
      df_cor_ci <- df_data_pair |>
        group_by(level, location, dataset) |>
        summarise(
          {
            # get the two series
            a <- .data[[cat1]]
            b <- .data[[cat2]]
            
            # lagged correlations
            corr_by_lag <- cor_by_lag(a, b, lag_max = 12) # max 12 weeks
            
            # drop NA
            corr_lag_non_na <- corr_by_lag |>
              filter(!is.na(corr))
            
            if (nrow(corr_lag_non_na) == 0) { # if all NA
              
              # best lag
              corr_best_lag <- tibble(lag_best = NA, corr_best_mean = NA)
              
              # bootstrap CI at best lag
              corr_ci <- c(NA, NA)
              
            } else { # if some non-NA
              
              # best lag
              corr_best_lag <- corr_by_lag |>
                slice_max(order_by = corr, n = 1, with_ties = FALSE) |>
                rename(lag_best = lag_week, corr_best_mean = corr)
              
              # bootstrap CI at best lag
              corr_ci <- boot_corr_ci(a, b, lag_week = corr_best_lag$lag_best)
              
            }
            
            # combine results
            tibble(corr_best_lag,
                   corr_best_low  = corr_ci[1],
                   corr_best_high = corr_ci[2],
                   corr_by_lag  = list(corr_by_lag))
          },
          .groups = "drop"
        ) |>
        mutate(pairname = pairname,
               period = period)
      
      list_cor[[period]][[pairname]] <- df_cor_ci
    }
  }
}) # end timing in system.time

# turn the list into a data frame
df_cor <- list_cor |>
  map(bind_rows) |>              # bind pairs within each period
  bind_rows(.id = "period") |>   # bind all periods
  arrange(pairname, level, location, period, dataset)

## correlation by lag ####################################################################

# table of correlation by lag
table_cor <- df_cor |>
  unnest(corr_by_lag) |>
  mutate(across(starts_with("corr"), ~ round(.x, 2))) |>
  select(pairname, level, location, period, dataset, lag_week, corr, lag_best) |>
  transmute(Virus             = pairname,
            Geography         = level,
            `Region/State`    = location,
            Season            = period,
            Dataset           = dataset,
            Lag               = lag_week,
            r                 = corr,
            `Lag (max r)`     = lag_best
  )
# save csv
if (savefile) write.csv(table_cor,
                        file = paste0("figure-temp/", "2-corr_by_lag", ".csv"),
                        row.names = FALSE)

# plot correlation by lag
plot_corr_by_lag <- function(level_choice = "National", dataset_choice = "NSSP") {
  
  # ggplot
  p <-
    df_cor |>
    filter(level == level_choice) |>
    filter(dataset == dataset_choice) |>
    unnest(corr_by_lag) |>
    ggplot() +
    geom_tile(aes(x = lag_week, y = location, fill = corr), color = "gray") +
    scale_fill_gradient2("Correlation", low = "blue", mid = "white", high = "red", limits = c(-1, 1)) +
    geom_point(data = df_cor |>
                 filter(level == level_choice) |>
                 filter(dataset == dataset_choice),
               aes(x = lag_best, y = location),
               shape = 1, size = 2, stroke = 1, color = "black",
               inherit.aes = FALSE
    ) +
    facet_grid(period ~ pairname, scales = "free_y", space = "free_y") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(
      title = case_when(
        dataset_choice == "NSSP"   ~ "Lagged cross-correlation between ED visit diagnoses",
        dataset_choice == "NREVSS" ~ "Lagged cross-correlation between laboratory test positivity",
        TRUE ~ "Lagged cross-correlation between categories"
      ),
      subtitle = case_when(
        dataset_choice == "NSSP"   ~ "Positive lag = first diagnosis lagged; Negative lag = first diagnosis led",
        dataset_choice == "NREVSS" ~ "Positive lag = first test lagged; Negative lag = first test led",
        TRUE ~ "Positive lag = first category lagged; Negative lag = first category led"
      ),
      x = "Lag (weeks)",
      y = NULL
    ) +
    theme_bw(base_size = 20) +
    theme(#panel.spacing = unit(0, "lines"),
      # strip.text.y = element_text(angle = 0),
      panel.grid = element_blank())
  
  # styling
  if (level_choice == "State")
    p <- p +
      guides(fill = guide_colorbar(barwidth = 1, barheight = 55)) +
      theme(axis.text.y = element_text(size = 8))
  if (level_choice == "HHS")
    p <- p +
      guides(fill = guide_colorbar(barwidth = 1, barheight = 35)) +
      theme(strip.text.y = element_text(angle = 0))
  if (level_choice == "National")
    p <- p +
      guides(fill = guide_colorbar(barwidth = 1, barheight = 15)) +
      theme(strip.text.y = element_text(angle = 0))
  
  # figure height
  height_level <- c("State"    = 9*2.2,
                    "HHS"      = 9*1.2,
                    "National" = 9/2)
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "2-corr_by_lag-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = height_level[level_choice], device = "png")
  
  return(p)
}

# plot for three levels and two datasets
plot_corr_by_lag(level_choice = "National", dataset_choice = "NSSP")
# plot_corr_by_lag(level_choice = "HHS",      dataset_choice = "NSSP")
plot_corr_by_lag(level_choice = "State",    dataset_choice = "NSSP")
plot_corr_by_lag(level_choice = "National", dataset_choice = "NREVSS")
plot_corr_by_lag(level_choice = "HHS",      dataset_choice = "NREVSS")

## the highest correlation with 95% CI #########################################

# table of the highest correlation with 95% CI
table_cor_ci <- df_cor |>
  select(-corr_by_lag) |>
  mutate(across(starts_with("corr_"), ~ round(.x, 2))) |>
  select(pairname, level, location, period, dataset, corr_best_mean, corr_best_low, corr_best_high, lag_best) |>
  transmute(Virus             = pairname,
            Geography         = level,
            `Region/State`    = location,
            Season            = period,
            Dataset           = dataset,
            `r (mean)`        = corr_best_mean,
            `r (95% CI low)`  = corr_best_low,
            `r (95% CI high)` = corr_best_high,
            `Lag (max r)`     = lag_best
  )

# save csv
if (savefile) write.csv(table_cor_ci,
                        file = paste0("figure-temp/", "2-corr_best", ".csv"),
                        row.names = FALSE)

# plot the highest correlation with 95% CI
plot_corr_best <- function(level_choice = "National", dataset_choice = "NSSP") {
  
  # figure font
  lag_font <- c("State"    = 3,
                "HHS"      = 5,
                "National" = 7)
  
  # ggplot
  p <-
    df_cor |>
    filter(level == level_choice) |>
    filter(dataset == dataset_choice) |>
    ggplot(aes(x = corr_best_mean, y = location)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
    geom_errorbar(aes(xmin = corr_best_low, xmax = corr_best_high), width = 0.5, orientation = "y") +
    geom_point(size = 2) +
    geom_text(aes(x = corr_best_low, y = location,
                  label = paste0("Lag: ", lag_best)),
              hjust = 1.1, vjust = 0.5, size = lag_font[level_choice], color = "black",
              inherit.aes = FALSE) +
    scale_x_continuous(limits = c(-1, 1)) +
    labs(
      title = case_when(
        dataset_choice == "NSSP"   ~ "Lagged cross-correlation between ED visit diagnoses",
        dataset_choice == "NREVSS" ~ "Lagged cross-correlation between laboratory test positivity",
        TRUE ~ "Lagged cross-correlation between categories"
      ),
      subtitle = case_when(
        dataset_choice == "NSSP"   ~ "Positive lag = first diagnosis lagged; Negative lag = first diagnosis led",
        dataset_choice == "NREVSS" ~ "Positive lag = first test lagged; Negative lag = first test led",
        TRUE ~ "Positive lag = first category lagged; Negative lag = first category led"
      ),
      x = "Mean correlation and 95% confidence interval",
      y = NULL
    ) +
    facet_grid(period ~ pairname, scales = "free_y", space = "free_y") +
    theme_bw(base_size = 20) +
    theme(#panel.spacing = unit(0, "lines"),
      # strip.text.y = element_text(angle = 0),
      panel.grid = element_blank())
  
  # styling
  if (level_choice == "State")
    p <- p +
    theme(axis.text.y = element_text(size = 8))
  if (level_choice == "HHS")
    p <- p +
    theme(strip.text.y = element_text(angle = 0))
  if (level_choice == "National")
    p <- p +
    theme(strip.text.y = element_text(angle = 0))
  
  # figure height
  height_level <- c("State"    = 9*2.2,
                    "HHS"      = 9*1.2,
                    "National" = 9/2)
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "2-corr_best-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = height_level[level_choice], device = "png")
  
  return(p)
}

# plot for three levels and two datasets
plot_corr_best(level_choice = "National", dataset_choice = "NSSP")
# plot_corr_best(level_choice = "HHS",      dataset_choice = "NSSP")
plot_corr_best(level_choice = "State",    dataset_choice = "NSSP")
plot_corr_best(level_choice = "National", dataset_choice = "NREVSS")
plot_corr_best(level_choice = "HHS",      dataset_choice = "NREVSS")

## exclude those 95% CI cross zero (not statistically distinguishable) #########

# dropping results
df_cor <- df_cor |>
  mutate(
    lag_status = case_when(
      is.na(lag_best)     ~ "Data unavailable",
      corr_best_low < 0   ~ "Not statistically positive",
      TRUE                ~ "Estimated lag"
    ),
    
    lag_best       = if_else(lag_status == "Estimated lag", lag_best,       NA_real_),
    corr_best_mean = if_else(lag_status == "Estimated lag", corr_best_mean, NA_real_),
    corr_best_low  = if_else(lag_status == "Estimated lag", corr_best_low,  NA_real_),
    corr_best_high = if_else(lag_status == "Estimated lag", corr_best_high, NA_real_)
  )

# 80% quantile range of best lags
df_cor |>
  filter(level == "State") |>
  filter(dataset == "NSSP") |>
  group_by(pairname, period) |>
  summarise(
    n = sum(!is.na(lag_best)),
    lag_med = quantile(lag_best, 0.5, na.rm = TRUE, type = 1),
    lag_q1  = quantile(lag_best, 0.1, na.rm = TRUE, type = 1),
    lag_q9  = quantile(lag_best, 0.9, na.rm = TRUE, type = 1),
  )

## compare the lag during pre-COVID-19 vs post-COVID-19 ########################

# only when pre-COVID-19 and post-COVID-19 winters included
if (all(c("Season 2018-2019", "Season 2019-2020",
          "Season 2022-2023", "Season 2023-2024", "Season 2024-2025") %in% df_cor$period)) {
  
  # pre-COVID-19 vs post-COVID-19
  p <- df_cor |>
    filter(level == "State") |>
    filter(pairname == "Influenza/RSV") |>
    filter(str_starts(period, "Season")) |>
    filter(period %in% c("Season 2018-2019", "Season 2019-2020",
                         "Season 2022-2023", "Season 2023-2024", "Season 2024-2025")) |>
    mutate(era = if_else(period %in% c("Season 2018-2019", "Season 2019-2020"), "preCOVID19", "postCOVID19")) |>
    group_by(location, era) |>
    summarise(
      lag_med = if (all(is.na(lag_best))) NA_real_ else median(lag_best, na.rm = TRUE),
      lag_min = if (all(is.na(lag_best))) NA_real_ else min(lag_best, na.rm = TRUE),
      lag_max = if (all(is.na(lag_best))) NA_real_ else max(lag_best, na.rm = TRUE),
      .groups = "drop"
    ) |>
    pivot_wider(names_from = era,
                values_from = c(lag_med, lag_min, lag_max),
                names_sep = "_") |>
    filter(!is.na(lag_med_preCOVID19) & !is.na(lag_med_postCOVID19)) |>
    mutate(
      lag_shift = lag_med_postCOVID19 - lag_med_preCOVID19,
      direction = case_when(
        lag_shift > 0 ~ "RSV earlier",
        lag_shift < 0 ~ "Influenza earlier",
        TRUE          ~ "No change"
      )
    ) |>
    mutate(state_abbr = str_extract(location, "\\b[A-Z]{2}\\b")) |>
    ggplot(aes(x = lag_med_preCOVID19,
               y = lag_med_postCOVID19,
               color = direction)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "darkgray") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "darkgray") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "darkgray") +
    geom_errorbar(aes(xmin = lag_min_preCOVID19, xmax = lag_max_preCOVID19),
                  width = 0, orientation = "y", alpha = 0.5) +
    geom_errorbar(aes(ymin = lag_min_postCOVID19, ymax = lag_max_postCOVID19),
                  width = 0, orientation = "x", alpha = 0.5) +
    geom_point(shape = 21, fill = "white", stroke = 1, size = 8) +
    geom_text(aes(label = state_abbr), color = "black", size = 3) +
    scale_x_continuous(breaks = scales::breaks_width(2)) +
    scale_y_continuous(breaks = scales::breaks_width(2)) +
    coord_equal() +
    theme_bw(base_size = 20) +
    theme(legend.position = "top") +
    guides(color = guide_legend(ncol = 1)) +
    labs(
      x = "Pre-COVID-19 lag (weeks)",
      y = "Post-COVID-19 lag (weeks)",
      color = "Relative timing shifted toward"
    )
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "2-corr_lag_best_preCOVID19", ".png") )
  if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 9, height = 9, device = "png")
}

## load map data ###############################################################

# load shapefiles for map
source("fig_shapefiles.R")
shapefile_FULL <- fig_shapefiles(savefile)

# add state and HHS info
df_cor_state <-
  df_cor |>
  left_join(
    df_data_3 |>
      select(location, state, state_abbr, state_fips, hhs_region) |>
      distinct(location, .keep_all = TRUE),
    by = "location"
  )

# HHS boundary overlay
hhs_border <- shapefile_FULL |>
  left_join(df_cor_state |> select(state_abbr, hhs_region) |> distinct(state_abbr, .keep_all = TRUE),
            by = c("STUSPS" = "state_abbr"), relationship = "many-to-many") |>
  distinct(hhs_region, geometry) |>
  group_by(hhs_region) |>
  summarise(geometry = sf::st_union(geometry), .groups = "drop") |>
  mutate(hhs_num = readr::parse_number(hhs_region))

## plot correlation in map #####################################################

plot_corr_map <- function(level_choice = "State", dataset_choice = "NSSP") {
  
  if (level_choice == "State") {
    
    # add correlations to shapefiles for plotting map
    df_cor_geo <- shapefile_FULL |>
      left_join(df_cor_state |>
                  filter(level == level_choice) |>
                  filter(dataset == dataset_choice),
                by = c("STUSPS" = "state_abbr"), relationship = "many-to-many")
    
  } else if (level_choice == "HHS") {
    
    # add correlations to shapefiles for plotting map
    df_cor_geo <- shapefile_FULL |>
      left_join(df_cor_state %>% { # within this pipe: replace state results by HHS results
        # state
        state_part <- (.) %>%
          filter(level == "State") %>%
          filter(dataset == "NSSP") %>% # borrow state info from NSSP as state not available in NREVSS
          select(-level, -location, -lag_status, -lag_best, -corr_best_mean, -corr_best_low, -corr_best_high, -corr_by_lag)
        # HHS
        hhs_part <- (.) %>%
          filter(level == "HHS") %>%
          filter(dataset == dataset_choice) %>%
          select(-state, -state_abbr, -state_fips)
        # join them
        left_join(
          state_part, hhs_part, by = c("hhs_region", "pairname", "period")
        )
      },
      by = c("STUSPS" = "state_abbr"), relationship = "many-to-many"
      )
    
  }
  
  # plot the non-lagged correlation (lag = 0) in map
  p <- df_cor_geo |>
    unnest(corr_by_lag) |>
    filter(lag_week == 0) |>
    ggplot() +
    # geom_sf(aes(fill = corr)) +
    # geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
    scale_fill_gradient2("Correlation", low = "blue", mid = "white", high = "red", limits = c(-1, 1)) +
    # coord_sf(expand = FALSE) +
    theme_void(base_size = 20) +
    facet_grid(period ~ pairname) +
    guides(fill = guide_colorbar(barwidth = 1, barheight = 35)) +
    theme(panel.spacing    = unit(0, "lines"),
          panel.border     = element_rect(colour = "black", fill = NA,     linewidth = 0.5),
          strip.background = element_rect(colour = "black", fill = "gray", linewidth = 0.5),
          # plot.title       = element_text(size = rel(3)),
          # legend.title     = element_text(size = rel(1.5)),
          # legend.text      = element_text(size = rel(2)),
          # strip.text       = element_text(size = rel(1.8)),
          strip.text.y     = element_text(angle = -90))
  
  if (level_choice == "State") {
    p <- p +
      geom_sf(aes(fill = corr)) +
      # geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
      coord_sf(expand = FALSE)
  } else if (level_choice == "HHS") {
    p <- p +
      geom_sf(aes(fill = corr), color = "darkgray", linewidth = 0.5) + # thin state borders
      geom_sf(data = hhs_border, fill = NA, color = "black", linewidth = 1) + # thick HHS borders
      # geom_sf_text(data = hhs_border, aes(label = hhs_num), color = "black", size = rel(6), fontface = "bold") +
      coord_sf(expand = FALSE)
  }
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "2-corr_0_map-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(file = name_plot, plot = p, width = 16, height = 12, device = ragg::agg_png)
  
  # plot the highest correlation in map
  p <- df_cor_geo |>
    ggplot() +
    # geom_sf(aes(fill = corr_best_mean)) +
    # geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
    scale_fill_gradient2("Correlation", low = "blue", mid = "white", high = "red", limits = c(-1, 1)) +
    # coord_sf(expand = FALSE) +
    theme_void(base_size = 20) +
    facet_grid(period ~ pairname) +
    guides(fill = guide_colorbar(barwidth = 1, barheight = 35)) +
    theme(panel.spacing    = unit(0, "lines"),
          panel.border     = element_rect(colour = "black", fill = NA,     linewidth = 0.5),
          strip.background = element_rect(colour = "black", fill = "gray", linewidth = 0.5),
          # plot.title       = element_text(size = rel(3)),
          # legend.title     = element_text(size = rel(1.5)),
          # legend.text      = element_text(size = rel(2)),
          # strip.text       = element_text(size = rel(1.8)),
          strip.text.y     = element_text(angle = -90))
  
  if (level_choice == "State") {
    p <- p +
      geom_sf(aes(fill = corr_best_mean)) +
      # geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
      coord_sf(expand = FALSE)
  } else if (level_choice == "HHS") {
    p <- p +
      geom_sf(aes(fill = corr_best_mean), color = "darkgray", linewidth = 0.5) + # thin state borders
      geom_sf(data = hhs_border, fill = NA, color = "black", linewidth = 1) + # thick HHS borders
      # geom_sf_text(data = hhs_border, aes(label = hhs_num), color = "black", size = rel(6), fontface = "bold") +
      coord_sf(expand = FALSE)
  }
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "2-corr_best_map-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(file = name_plot, plot = p, width = 16, height = 12, device = ragg::agg_png)
  
  # plot the lag in map
  p <- df_cor_geo |>
    ggplot() +
    # geom_sf(aes(fill = lag_best)) +
    # geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
    scale_fill_gradient2("Lag (weeks)", low = "darkorange", mid = "khaki", high = "darkgreen", breaks = scales::breaks_width(4), limits = c(-12, 12)) +
    # coord_sf(expand = FALSE) +
    theme_void(base_size = 20) +
    labs(
      title = case_when(
        dataset_choice == "NSSP"   ~ "Lag corresponding to the strongest cross-correlation between ED visit diagnoses",
        dataset_choice == "NREVSS" ~ "Lag corresponding to the strongest cross-correlation between laboratory test positivity",
        TRUE ~ "Lag corresponding to the strongest cross-correlation between categories"
      ),
      subtitle = case_when(
        dataset_choice == "NSSP"   ~ "Positive lag = first diagnosis lagged; Negative lag = first diagnosis led",
        dataset_choice == "NREVSS" ~ "Positive lag = first test lagged; Negative lag = first test led",
        TRUE ~ "Positive lag = first category lagged; Negative lag = first category led"
      ),
      x = NULL,
      y = NULL
    ) +
    facet_grid(period ~ pairname) +
    guides(fill = guide_colorbar(barwidth = 1, barheight = 35)) +
    theme(panel.spacing    = unit(0, "lines"),
          panel.border     = element_rect(colour = "black", fill = NA,     linewidth = 0.5),
          strip.background = element_rect(colour = "black", fill = "gray", linewidth = 0.5),
          # plot.title       = element_text(size = rel(3)),
          # legend.title     = element_text(size = rel(1.5)),
          # legend.text      = element_text(size = rel(2)),
          # strip.text       = element_text(size = rel(1.8)),
          strip.text.y     = element_text(angle = -90))
  
  if (level_choice == "State") {
    p <- p +
      geom_sf(aes(fill = lag_best)) +
      geom_sf(data = df_cor_geo |> filter(lag_status == "Not statistically positive"),
              fill = "gray30") +
      geom_sf(data = df_cor_geo |> filter(lag_status == "Data unavailable"),
              fill = "white") +
      # geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
      coord_sf(expand = FALSE)
  } else if (level_choice == "HHS") {
    p <- p +
      geom_sf(aes(fill = lag_best), color = "darkgray", linewidth = 0.5) + # thin state borders
      geom_sf(data = df_cor_geo |> filter(lag_status == "Not statistically positive"),
              fill = "gray30") +
      geom_sf(data = df_cor_geo |> filter(lag_status == "Data unavailable"),
              fill = "white") +
      geom_sf(data = hhs_border, fill = NA, color = "black", linewidth = 1) + # thick HHS borders
      # geom_sf_text(data = hhs_border, aes(label = hhs_num), color = "black", size = rel(6), fontface = "bold") +
      coord_sf(expand = FALSE)
  }
  
  # save figure
  print( name_plot <- paste0("figure-temp/", "2-corr_lag_map-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(file = name_plot, plot = p, width = 16, height = 12, device = ragg::agg_png)
  
}

# plot for state and hhs levels and two datasets
# plot_corr_map(level_choice = "HHS",      dataset_choice = "NSSP")
plot_corr_map(level_choice = "State",    dataset_choice = "NSSP")
plot_corr_map(level_choice = "HHS",      dataset_choice = "NREVSS")

## Moran's I function ##########################################################
calculate_moran <- function(df_cor_geo, MAIN_COL = "lag_best", savefile = TRUE) {

  ## define spatial neighborhood ###############################################
  # define spatial neighborhood and exclude those without data
  source("fig_nb.R")
  spatial_nb_list <- fig_nb(df_cor_geo, "lag_best", savefile)
  #
  nb_list   = spatial_nb_list$nb_list
  nb_list_W = spatial_nb_list$nb_list_W
  nb_mat_W  = spatial_nb_list$nb_mat_W
  nb_list_B = spatial_nb_list$nb_list_B
  nb_mat_B  = spatial_nb_list$nb_mat_B
  Y         = spatial_nb_list$Y

  ## Moran's I (global dependence) #############################################
  # Moran's plot: against their spatially lagged values
  if (FALSE) spdep::moran.plot(Y, nb_list_W)

  # Compute the deviation from the mean for each value
  r <- Y - mean(Y)
  # Calculate Moran's I statistic = (r' * W * r) / (sum(r^2) * n / sum(W))
  moran_I_formula <- sum(r %*% t(r) * nb_mat_W) / (sum(r^2) * nrow(nb_mat_W) / sum(nb_mat_W))

  # equivalent to the slope of the regression model
  moran_I_regression <- coef(lm(nb_mat_W %*% Y ~ Y))[2]

  # Moran's I test with Gaussian assumptions (default)
  moran_I_norm <- spdep::moran.test(Y, nb_list_W, randomisation = FALSE)
  # Moran's I test under non-Gaussian assumptions with randomization
  moran_I_random <- spdep::moran.test(Y, nb_list_W, randomisation = TRUE)

  # number of permutations
  N <- 10000
  # Moran's I permutation test
  moran_I_perm <- spdep::moran.mc(Y, nb_list_W, nsim = N)

  # Plot the histogram of Moran's I under the null hypothesis
  if (FALSE)
    ggplot(data.frame(res = moran_I_perm$res), aes(x = res)) +
    geom_histogram() +
    geom_vline(aes(xintercept = moran_I_formula)) +
    theme_bw()

  # Create a data frame with all the methods
  df_moran_global <- data.frame(
    METHOD = c("Formula",
               "Regression Model",
               "Gaussian Test",
               "Non-Gaussian Test",
               "Permutation Test"),
    MORAN_I_GLOBAL = c(moran_I_formula,
                       moran_I_regression,
                       moran_I_norm$estimate[1],
                       moran_I_random$estimate[1],
                       moran_I_perm$statistic),
    MORAN_I_GLOBAL_p = c(NA,
                         NA,
                         moran_I_norm$p.value,
                         moran_I_random$p.value,
                         moran_I_perm$p.value) # NA for methods that do not provide a p-value
  )

  return(df_moran_global)
}

## Moran's I each map ##########################################################
correlation_moran <- function(level_choice = "State", dataset_choice = "NSSP") {

  # subsets
  moran_grid <- df_cor_state |>
    filter(level == level_choice) |>
    filter(dataset == dataset_choice) |>
    distinct(level, dataset, pairname, period)

  list_moran <- vector("list", nrow(moran_grid))
  for (i in seq_len(nrow(moran_grid))) {

    # each subset
    level_choice    <- moran_grid$level[i]
    dataset_choice  <- moran_grid$dataset[i]
    pairname_choice <- moran_grid$pairname[i]
    period_choice   <- moran_grid$period[i]
    message(sprintf("Running: %s | %s | %s | %s", level_choice, dataset_choice, pairname_choice, period_choice))

    if (level_choice == "State") {

      # add correlations to shapefiles for plotting map
      df_cor_geo <- shapefile_FULL |>
        left_join(df_cor_state |>
                    filter(level == level_choice) |>
                    filter(dataset == dataset_choice) |>
                    filter(pairname == pairname_choice) |>
                    filter(period == period_choice),
                  by = c("STUSPS" = "state_abbr"), relationship = "many-to-many")

    }

    # exclude states
    df_cor_geo <- df_cor_geo |>
      filter(!STUSPS %in% c("AK", "HI", "PR", "VI", "GU", "MP", "AS")) |>
      filter(!is.na(lag_best))

    # compute Moran's I
    df_moran_global <- calculate_moran(df_cor_geo, "lag_best", savefile = FALSE)

    # save results
    list_moran[[i]] <-
      data.frame(level    = level_choice,
                 dataset  = dataset_choice,
                 pairname = pairname_choice,
                 period   = period_choice) |>
      cbind(df_moran_global)
  }

  # merge into data frame
  df_moran <- list_moran |>
    bind_rows() |>
    filter(METHOD == "Permutation Test")

  # save csv
  if (savefile) write.csv(df_moran,
                          file = paste0("figure-temp/", "2-corr_moran-", level_choice, "-", dataset_choice, ".csv"),
                          row.names = FALSE)

  # plot Moran's I
  p <- df_moran |>
    ggplot(aes(x = period, y = MORAN_I_GLOBAL, color = pairname, group = pairname)) +
    geom_line(linewidth = 1) +
    geom_point(size = 3) +
    scale_color_brewer(palette = "Dark2") +
    labs(
      x = NULL,
      y = "Moran's I",
      color = "Pair",
    ) +
    theme_bw(base_size = 20)

  # save figure
  print( name_plot <- paste0("figure-temp/", "2-corr_moran-", level_choice, "-", dataset_choice, ".png") )
  if (savefile) ggplot2::ggsave(file = name_plot, plot = p, width = 16, height = 9, device = ragg::agg_png)

  return(df_moran)
}

# only state level
correlation_moran(level_choice = "State",    dataset_choice = "NSSP")

## time taken ##################################################################
print(difftime(Sys.time(), t0)) # print time taken
