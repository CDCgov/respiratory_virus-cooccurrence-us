## univariate GLMM #############################################################

# data
df_data_3 <- df_data |>
  # exclude some locations temporarily
  filter(!state_abbr %in% c("VT", "MO", "WY", "GU")) |>
  # rename viruses
  mutate(
    category = case_when(
      category == "COVID-19"  ~ "cov",
      category == "Influenza" ~ "flu",
      category == "RSV"       ~ "rsv",
      TRUE ~ category
    )
  ) |>
  # logit transform
  mutate(
    prp_main = pmin(pmax(prp_main, 1e-5), 1 - 1e-5), # convert to [0,1] but avoid 0/1
    prp_main = qlogis(prp_main)
  )

# "cov" "flu" "rsv"
viruses <- unique(df_data_3$category)

# NSSP and NREVSS
datasets <- unique(df_data_3$dataset)
datasets <- datasets[1] # NSSP only

# 3 levels: national, HHS, state level
locations <- unique(df_data_3$location)
locations <- locations[1] # state level only

# periods to consider
seasons <- sort(unique(df_data_3$season))
# seasons <- c("2022-2023", "2023-2024", "2024-2025")
seasons <- c("2022-2023", "2023-2024", "2024-2025", "2025-2026")

periods <- c("All",                      # full time series
             paste0("Full season ", seasons), # three seasons
             paste0("Season ", seasons)) # three winters
periods <-   paste0("Season ", seasons)  # three winters

# formula (prp_main for gaussian)
formula_base <- "prp_main ~ 1"

# formula (cnt_main for betabinomialna)
# formula_base <- "cnt_main ~ 1"

# all terms
terms_all <- c(
  "sIID" = "+ f(ID_s1, model = 'iid')",
  "gRW2" = "+ f(ID_t1, model = 'rw2')",
  "L1c"  = "+ cov_lag1",
  "L1f"  = "+ flu_lag1",
  "L1r"  = "+ rsv_lag1"
)

# all combinations of fixed terms
combos_all <-
  c(
    list(integer(0)),
    seq_along(terms_all) |>
      map(\(k) combn(seq_along(terms_all), k, simplify = FALSE)) |>
      flatten()
  )

# whether to include optional random-slope versions
use_matching_RE <- FALSE

# create model structures separately for each target virus
df_model_structure <-
  tibble(virus = viruses) |>
  mutate(
    terms_re = map(virus, \(virus1) {
      case_when(
        virus1 == "cov" ~ list(c("L1c" = "+ f(ID_s2, cov_lag1, model = 'iid')")),
        virus1 == "flu" ~ list(c("L1f" = "+ f(ID_s2, flu_lag1, model = 'iid')")),
        virus1 == "rsv" ~ list(c("L1r" = "+ f(ID_s2, rsv_lag1, model = 'iid')"))
      )[[1]]
    }),
    
    list_structure = map(terms_re, \(terms_re1) {
      
      combos_all |>
        map(\(all_name) {
          
          # matching FE and RE terms
          eligible_re <-
            if (length(all_name) == 0) {
              character(0)
            } else {
              intersect(names(terms_all[all_name]), names(terms_re1))
            }
          
          # without and optionally with one matching RE
          variants <-
            if (use_matching_RE) {
              c(list(character(0)), as.list(eligible_re))
            } else {
              list(character(0))
            }
          
          # output terms and names
          set_names(
            map_chr(variants, \(re_name) {
              paste(c(terms_all[all_name], terms_re1[re_name]), collapse = " ")
            }),
            map_chr(variants, \(re_name) {
              output_name <- paste(
                c(
                  names(terms_all[all_name]),
                  if (length(re_name)) paste0(re_name, "_RE")
                ),
                collapse = "+"
              )
              
              if (output_name == "") {
                "base"
              } else {
                output_name
              }
            })
          )
        }) |>
        flatten()
    })
  ) |>
  select(virus, list_structure) |>
  unnest_longer(list_structure, values_to = "formula_extra", indices_to = "model")

# maximum week
lag_max <- 12

# all scenario runs
df_scenarios <- expand_grid(
  dataset  = datasets,
  location = locations,
  period   = periods
) |>
  crossing(df_model_structure) |>
  mutate(
    uses_c = grepl("L1c", model),
    uses_f = grepl("L1f", model),
    uses_r = grepl("L1r", model),
    
    lag_c = map2(virus, uses_c, \(v, use) if (!use) NA_integer_ else if (v == "cov") 1L else 1:lag_max),
    lag_f = map2(virus, uses_f, \(v, use) if (!use) NA_integer_ else if (v == "flu") 1L else 1:lag_max),
    lag_r = map2(virus, uses_r, \(v, use) if (!use) NA_integer_ else if (v == "rsv") 1L else 1:lag_max)
  ) |>
  unnest(lag_c) |>
  unnest(lag_f) |>
  unnest(lag_r) |>
  mutate(
    index = row_number(),
    .before = 1
  )

# check if results exist
df_scenarios <- df_scenarios |>
  mutate(
    filename_summary_fixed     = paste0("figure-temp/", "4-df_summary_fixed-",     virus, "-", dataset, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".csv"),
    filename_marginals_fixed   = paste0("figure-temp/", "4-df_marginals_fixed-",   virus, "-", dataset, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".csv"),
    filename_summary_random_s1 = paste0("figure-temp/", "4-df_summary_random_s1-", virus, "-", dataset, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".csv"),
    filename_compare           = paste0("figure-temp/", "4-df_compare-",           virus, "-", dataset, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".csv"),
    file_exists = file.exists(filename_compare)
  )

# index of scenarios to run (those without existing results)
run_i <- df_scenarios |>
  filter(!file_exists) |>
  pull(index)

# check: number of scenarios
df_scenarios |>
  count(virus, period, name = "n_models") |>
  print(n = Inf)
# check: total number of scenarios
nrow(df_scenarios)

glmm <- function(i) {
  
  # reload libraries for parallel processing
  library(tidyverse)
  
  # subset
  virus1    <- df_scenarios$virus[i]
  dataset1  <- df_scenarios$dataset[i]
  location1 <- df_scenarios$location[i]
  period    <- df_scenarios$period[i]
  
  lag_c     <- df_scenarios$lag_c[i]
  lag_f     <- df_scenarios$lag_f[i]
  lag_r     <- df_scenarios$lag_r[i]
  
  model     <- df_scenarios$model[i]
  formula_extra <- df_scenarios$formula_extra[i]
  
  # lagged terms
  df_data_subset <- df_data_3 |>
    tidyr::pivot_wider(names_from = category, values_from = c(pct_main, prp_main, cnt_main, all_main)) |>
    group_by(dataset, location) |>
    arrange(mmwr_week_end, .by_group = TRUE) |>
    mutate(
      cov_lag1 = dplyr::lag(prp_main_cov, if_else(is.na(lag_c), 1L, lag_c)),
      flu_lag1 = dplyr::lag(prp_main_flu, if_else(is.na(lag_f), 1L, lag_f)),
      rsv_lag1 = dplyr::lag(prp_main_rsv, if_else(is.na(lag_r), 1L, lag_r))
    ) |>
    tidyr::pivot_longer(
      cols = matches("^(pct_main|prp_main|cnt_main|all_main)_(cov|flu|rsv)$"),
      names_to = c(".value", "category"),
      names_pattern = "(pct_main|prp_main|cnt_main|all_main)_(.*)"
    ) |>
    ungroup()
  
  # subset by dataset
  df_data_subset <- df_data_subset |>
    filter(category == virus1)
  
  # subset by dataset
  df_data_subset <- df_data_subset |>
    filter(dataset == dataset1)
  
  # subset by location
  df_data_subset <- df_data_subset |>
    filter(level %in% "State")
  
  # subset by period
  if (period == "All") {
    df_data_subset <- df_data_subset |> filter(season %in% seasons)
  } else if (startsWith(period, "Full season")) {
    season1 <- sub("Full season ", "", period)
    df_data_subset <- df_data_subset |> filter(season == season1)
  } else if (startsWith(period, "Season")) {
    season1 <- sub("Season ", "", period)
    df_data_subset <- df_data_subset |> filter(season == season1 & winter)
  }
  
  # ID for random effects
  df_data_subset <- df_data_subset |>
    mutate(
      ID_d1 = as.integer(factor(dataset)),
      ID_d2 = ID_d1,
      ID_s1 = as.integer(factor(location)),
      ID_s2 = ID_s1,
      ID_t1 = as.integer(factor(mmwr_week_end)),
      ID_t2 = ID_t1,
      ID_t3 = ID_t1,
    )
  
  ## inla ######################################################################
  
  list_inla <- list() # to store results
  
  system.time({ # start timing
    
    message(paste(virus1, dataset1, period, model, lag_c, lag_f, lag_r, sep = " | "))
    
    fit_seed <- INLA::inla(
      as.formula(paste(formula_base, formula_extra)),
      data = df_data_subset,
      family = "gaussian",
      # family = "betabinomialna",
      # Ntrials = df_data_subset$all_main,
      control.compute = list(waic = TRUE, dic = TRUE, config = FALSE, return.marginals.predictor = TRUE),
      control.predictor = list(compute = TRUE)
    )
    
    list_inla[[model]] <- INLA::inla(
      as.formula(paste(formula_base, formula_extra)),
      data = df_data_subset,
      family = "gaussian",
      # family = "betabinomialna",
      # Ntrials = df_data_subset$all_main,
      control.compute = list(waic = TRUE, dic = TRUE, config = FALSE, return.marginals.predictor = TRUE),
      control.predictor = list(compute = TRUE),
      control.mode = list(result = fit_seed, restart = TRUE),
      control.inla = list(restart = 5)
    )
    
  }) # end timing in system.time
  
  # save estimates
  df_summary_fixed <-
    imap_dfr(list_inla, ~{
      .x$summary.fixed |>
        as_tibble(rownames = "term") |>
        mutate(
          virus = virus1,
          dataset = dataset1,
          location = location1,
          period = period,
          lag_c = lag_c,
          lag_f = lag_f,
          lag_r = lag_r,
          model = .y,
          .before = 1
        )
    }) |>
    mutate(
      virus  = case_when(
        virus  == "cov" ~ "COVID-19",
        virus  == "flu" ~ "Influenza",
        virus  == "rsv" ~ "RSV",
        TRUE ~ virus
      )
    ) |>
    mutate(
      term  = case_when(
        term  == "(Intercept)" ~ "Intercept",
        term  == "cov_lag1" ~ "COVID-19",
        term  == "flu_lag1" ~ "Influenza",
        term  == "rsv_lag1" ~ "RSV",
        TRUE ~ term
      )
    )
  # save csv
  if (savefile) write.csv(df_summary_fixed,
                          file = df_scenarios$filename_summary_fixed[i],
                          row.names = FALSE)
  
  # save estimates
  df_marginals_fixed <-
    imap_dfr(list_inla, ~{
      .x$marginals.fixed |>
        imap_dfr(function(marginal, term_name) {
          marginal |>
            as_tibble(.name_repair = "unique") |>
            setNames(c("x", "y")) |>
            mutate(term = term_name, .before = 1)
        }) |>
        mutate(
          virus = virus1,
          dataset = dataset1,
          location = location1,
          period = period,
          lag_c = lag_c,
          lag_f = lag_f,
          lag_r = lag_r,
          model = .y,
          .before = 1
        )
    }) |>
    mutate(
      virus  = case_when(
        virus  == "cov" ~ "COVID-19",
        virus  == "flu" ~ "Influenza",
        virus  == "rsv" ~ "RSV",
        TRUE ~ virus
      )
    ) |>
    mutate(
      term  = case_when(
        term  == "(Intercept)" ~ "Intercept",
        term  == "cov_lag1" ~ "COVID-19",
        term  == "flu_lag1" ~ "Influenza",
        term  == "rsv_lag1" ~ "RSV",
        TRUE ~ term
      )
    )
  # save csv
  if (savefile) write.csv(df_marginals_fixed,
                          file = df_scenarios$filename_marginals_fixed[i],
                          row.names = FALSE)
  
  # save estimates
  if (any(grepl("sIID", names(list_inla)))) {
    
    df_summary_random_s1 <-
      list_inla |>
      (\(x) x[grep("sIID", names(x))])() |>
      imap_dfr(~{
        .x$summary.random$ID_s1 |>
          as_tibble() |>
          left_join(df_data_subset |>
                      select(level, location, state, state_abbr, state_fips, hhs_region, ID_s1, ID_s2) |>
                      distinct(),
                    by = c("ID" = "ID_s1")) |>
          mutate(
            virus = virus1,
            dataset = dataset1,
            # location = location1,
            period = period,
            lag_c = lag_c,
            lag_f = lag_f,
            lag_r = lag_r,
            model = .y,
            .before = 1
          )
      }) |>
      mutate(
        virus  = case_when(
          virus  == "cov" ~ "COVID-19",
          virus  == "flu" ~ "Influenza",
          virus  == "rsv" ~ "RSV",
          TRUE ~ virus
        )
      )
    # save csv
    if (savefile) write.csv(df_summary_random_s1,
                            file = df_scenarios$filename_summary_random_s1[i],
                            row.names = FALSE)
    
  }
  
  ## model comparison ##########################################################
  
  # WAIC
  df_compare <-
    imap_dfr(list_inla, ~{
      tibble(
        virus = virus1,
        dataset = dataset1,
        location = location1,
        period = period,
        lag_c = lag_c,
        lag_f = lag_f,
        lag_r = lag_r,
        model = .y,
        DIC   = .x$dic$dic,
        WAIC  = .x$waic$waic,
        p_eff_dic  = .x$dic$p.eff,
        p_eff_waic = .x$waic$p.eff
      )
    }) |>
    mutate(
      virus  = case_when(
        virus  == "cov" ~ "COVID-19",
        virus  == "flu" ~ "Influenza",
        virus  == "rsv" ~ "RSV",
        TRUE ~ virus
      )
    )
  
  # save csv
  if (savefile) write.csv(df_compare,
                          file = df_scenarios$filename_compare[i],
                          row.names = FALSE)
  
  ## plot fitted vs modeled ####################################################
  
  if (0) {
    # plot fitted vs modeled time series
    list_ts <- list_inla |>
      (\(x) x[df_compare$model[1]])() |> # only the best model
      imap(\(list_inla, model) {
        
        # fitted values and 95% credible intervals
        df_pred <- tibble(
          row_id   = seq_len(nrow(df_data_subset)),
          mu_hat = list_inla$summary.fitted.values[, "0.5quant"],
          lo_mu  = list_inla$summary.fitted.values[, "0.025quant"],
          hi_mu  = list_inla$summary.fitted.values[, "0.975quant"]
        )
        
        # join back to original data
        df_data_subset |>
          mutate(row_id = row_number()) |>
          left_join(df_pred, by = "row_id")
      })
    
    # plot all locations
    list_ts |>
      iwalk(\(df_ts, model) {
        
        p <- df_ts |>
          ggplot(aes(x = mmwr_week_end, color = category, fill = category)) +
          geom_point(aes(y = plogis(prp_main)), size = 1, alpha = 0.8) +
          geom_line(aes(y = plogis(mu_hat)), linewidth = 0.5) +
          geom_ribbon(aes(ymin = plogis(lo_mu), ymax = plogis(hi_mu)), alpha = 0.25, color = NA) +
          facet_grid(location ~ season, scales = "free", space = "free_x") +
          scale_x_date(date_breaks = "2 month", date_labels = "%b-%d\n%Y", expand = expansion(add = 7/2)) +
          labs(
            x = "mmwr_week_end",
            y = case_when(
              dataset1 == "NSSP"   ~ "Weekly Percentage of ED Visits",
              dataset1 == "NREVSS" ~ "Weekly Percentage of Test Positivity",
              TRUE ~ "prp_main"
            ),
            color = "ED Visit Diagnosis",
            fill = "ED Visit Diagnosis"
          ) +
          theme_bw(base_size = 20) +
          theme(panel.spacing = unit(0, "lines"),
                strip.text.y = element_text(angle = 0),
                axis.text.x = element_text(angle = 45, hjust = 1))
        # save figure
        print( name_plot <- paste0("figure-temp/", "4-summary_fitted_values-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, "-", model, ".png") )
        if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = 9*5, device = ragg::agg_png)
        
      })
    
    # plot by location
    list_ts |>
      iwalk(\(df_ts, model) {
        
        df_ts |>
          split(~ location) |>
          purrr::iwalk(~ {
            
            p <- .x |>
              ggplot(aes(x = mmwr_week_end, color = category, fill = category)) +
              geom_point(aes(y = plogis(prp_main)), size = 2, alpha = 0.8) +
              geom_line(aes(y = plogis(mu_hat)), linewidth = 1) +
              geom_ribbon(aes(ymin = plogis(lo_mu), ymax = plogis(hi_mu)), alpha = 0.25, color = NA) +
              facet_grid(location ~ season, scales = "free", space = "free_x") +
              scale_x_date(date_breaks = "2 month", date_labels = "%b-%d\n%Y", expand = expansion(add = 7/2)) +
              labs(
                x = "mmwr_week_end",
                y = case_when(
                  dataset1 == "NSSP"   ~ "Weekly Percentage of ED Visits",
                  dataset1 == "NREVSS" ~ "Weekly Percentage of Test Positivity",
                  TRUE ~ "prp_main"
                ),
                color = "ED Visit Diagnosis",
                fill = "ED Visit Diagnosis"
              ) +
              theme_bw(base_size = 20) +
              theme(panel.spacing = unit(0, "lines"),
                    strip.text.y = element_text(angle = 0),
                    axis.text.x = element_text(angle = 45, hjust = 1))
            # save figure
            print( name_plot <- paste0("figure-temp/", "4-summary_fitted_values-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, "-", .y, "-", model, ".png") )
            if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = 9, device = ragg::agg_png)
          })
      })
    
    ## plot fixed and random effects ###############################################
    
    # plot marginal distribution of fixed effect
    if (any(grepl("L1", names(list_inla)))) {
      
      p <- list_inla |>
        (\(x) x[grepl("L1", names(x)) & !grepl("RE", names(x))])() |>
        imap_dfr(\(list_inla, model) {
          list_inla$marginals.fixed |>
            (\(x) x[grep("lag", names(x))])() |>
            imap_dfr(\(marg, term) {
              marg |>
                as_tibble() |>
                mutate(term = term,
                       model = model)
            })
        }) |>
        ggplot(aes(x = x, y = y, col = term)) +
        geom_line() +
        geom_vline(xintercept = 0) +
        facet_grid(model ~ .) +
        theme_bw(base_size = 20) +
        theme(strip.text.y = element_text(angle = 0),
              legend.position = "bottom") +
        guides(col = guide_legend(ncol = 3))
      # save figure
      print( name_plot <- paste0("figure-temp/", "4-marginals_fixed-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".png") )
      if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = 9, device = "png")
      
    }
    
    # plot national shared temporal forcing
    if (any(grepl("gRW2", names(list_inla)))) {
      
      p <- list_inla |>
        (\(x) x[grepl("gRW2", names(x)) & !grepl("RE", names(x))])() |>
        imap_dfr(\(list_inla, model) {
          list_inla$summary.random$ID_t1 |>
            as_tibble() |>
            mutate(model = model) |>
            bind_cols(df_data_subset |>
                        select(mmwr_week_end, ID_t1) |>
                        distinct()
            )
        }) |>
        ggplot(aes(x = mmwr_week_end, y = mean)) +
        facet_wrap(model ~ ., scales = "free") +
        geom_line() +
        theme_bw(base_size = 20) +
        theme(legend.position = "none")
      # save figure
      print( name_plot <- paste0("figure-temp/", "4-summary_random-temporal-national-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".png") )
      if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")
      
    }
    
    # plot state-specific shared temporal forcing
    if (any(grepl("sRW2", names(list_inla)))) {
      
      p <- list_inla |>
        (\(x) x[grepl("sRW2", names(x)) & !grepl("RE", names(x))])() |>
        imap_dfr(\(list_inla, model) {
          list_inla$summary.random$ID_t2 |>
            as_tibble() |>
            mutate(model = model) |>
            bind_cols(df_data_subset |>
                        select(level, location, state, state_abbr, state_fips, hhs_region, mmwr_week_end, ID_t1) |>
                        distinct()
            )
        }) |>
        ggplot(aes(x = mmwr_week_end, y = mean, col = location)) +
        facet_wrap(model ~ ., scales = "free") +
        geom_line() +
        theme_bw(base_size = 20) +
        theme(legend.position = "none")
      # save figure
      print( name_plot <- paste0("figure-temp/", "4-summary_random-temporal-state-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".png") )
      if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")
      
    }
    
    # plot virus-specific shared temporal forcing
    if (any(grepl("vRW2", names(list_inla)))) {
      
      p <- list_inla |>
        (\(x) x[grepl("vRW2", names(x)) & !grepl("RE", names(x))])() |>
        imap_dfr(\(list_inla, model) {
          list_inla$summary.random$ID_t3 |>
            as_tibble() |>
            mutate(model = model) |>
            bind_cols(df_data_subset |>
                        select(category, mmwr_week_end, ID_t1) |>
                        arrange(category)|>
                        distinct()
            )
        }) |>
        ggplot(aes(x = mmwr_week_end, y = mean, col = category)) +
        facet_wrap(model ~ ., scales = "free") +
        geom_line() +
        theme_bw(base_size = 20) +
        theme(legend.position = "right")
      # save figure
      print( name_plot <- paste0("figure-temp/", "4-summary_random-temporal-virus-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".png") )
      if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")
      
    }
    
    # plot state-specific association
    if (any(grepl("sIID", names(list_inla)))) {
      
      fig <- list_inla |>
        # (\(x) x[df_compare$model])() |>
        (\(x) x[grep("sIID", names(x))])() |>
        imap(\(list_inla, model) {
          list_inla$summary.random$ID_s1 |>
            mutate(model = model) |>
            left_join(df_data_subset |>
                        select(level, location, state, state_abbr, state_fips, hhs_region, ID_s1, ID_s2) |>
                        distinct(),
                      by = c("ID" = "ID_s1")) |>
            mutate(location = reorder(factor(location), mean)) |>
            ggplot(aes(x = location, y = mean)) +
            geom_col() +
            geom_errorbar(aes(ymin = `0.025quant`, ymax = `0.975quant`)) +
            coord_flip() +
            facet_wrap(model ~ .) +
            theme_bw()
        })
      
      p <- patchwork::wrap_plots(fig, ncol = 4)
      # save figure
      print( name_plot <- paste0("figure-temp/", "4-summary_random_s1-95CrI-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".png") )
      if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")
      
      # load shapefiles for map
      source("fig_shapefiles.R")
      shapefile_FULL <- fig_shapefiles(savefile = FALSE)
      
      # add results to shapefiles for plotting map
      fig_map <- list_inla |>
        # (\(x) x[df_compare$model])() |>
        (\(x) x[grep("sIID", names(x))])() |>
        imap(\(list_inla, model) {
          shapefile_FULL |>
            left_join(list_inla$summary.random$ID_s1 |>
                        left_join(df_data_subset |>
                                    select(level, location, state, state_abbr, state_fips, hhs_region, ID_s1, ID_s2) |>
                                    distinct(),
                                  by = c("ID" = "ID_s1")),
                      by = c("STUSPS" = "state_abbr")) |>
            
            ggplot() +
            geom_sf(aes(fill = mean)) +
            geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
            scale_fill_gradient2("random", low = "blue", mid = "white", high = "red") +
            coord_sf(expand = FALSE) +
            theme_void() +
            labs(title = model)
        })
      
      p <- patchwork::wrap_plots(fig_map, ncol = 4)
      # save figure
      print( name_plot <- paste0("figure-temp/", "4-summary_random_s1-map-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".png") )
      if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")
      
    }
    
    # plot state-specific association
    if (any(grepl("RE", names(list_inla)))) {
      
      fig <- list_inla |>
        # (\(x) x[df_compare$model])() |>
        (\(x) x[grep("RE", names(x))])() |>
        imap(\(list_inla, model) {
          list_inla$summary.random$ID_s2 |>
            mutate(model = model) |>
            left_join(df_data_subset |>
                        select(level, location, state, state_abbr, state_fips, hhs_region, ID_s1, ID_s2) |>
                        distinct(),
                      by = c("ID" = "ID_s2")) |>
            mutate(location = reorder(factor(location), mean)) |>
            ggplot(aes(x = location, y = mean)) +
            geom_col() +
            geom_errorbar(aes(ymin = `0.025quant`, ymax = `0.975quant`)) +
            coord_flip() +
            facet_wrap(model ~ .) +
            theme_bw()
        })
      
      p <- patchwork::wrap_plots(fig, nrow = 3)
      p <- patchwork::wrap_plots(fig, ncol = 6)
      # save figure
      print( name_plot <- paste0("figure-temp/", "4-summary_random_s2-95CrI-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".png") )
      if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")
      
      # load shapefiles for map
      source("fig_shapefiles.R")
      shapefile_FULL <- fig_shapefiles(savefile = FALSE)
      
      # add results to shapefiles for plotting map
      fig_map <- list_inla |>
        # (\(x) x[df_compare$model])() |>
        (\(x) x[grep("RE", names(x))])() |>
        imap(\(list_inla, model) {
          shapefile_FULL |>
            left_join(list_inla$summary.random$ID_s2 |>
                        left_join(df_data_subset |>
                                    select(level, location, state, state_abbr, state_fips, hhs_region, ID_s1, ID_s2) |>
                                    distinct(),
                                  by = c("ID" = "ID_s2")),
                      by = c("STUSPS" = "state_abbr")) |>
            
            ggplot() +
            geom_sf(aes(fill = mean)) +
            geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
            scale_fill_gradient2("random", low = "blue", mid = "white", high = "red") +
            coord_sf(expand = FALSE) +
            theme_void() +
            labs(title = model)
        })
      
      p <- patchwork::wrap_plots(fig_map, nrow = 3)
      p <- patchwork::wrap_plots(fig_map, ncol = 6)
      # save figure
      print( name_plot <- paste0("figure-temp/", "4-summary_random_s2-map-", virus1, "-", dataset1, "-", period, "-", model, "-c", lag_c, "-f", lag_f, "-r", lag_r, ".png") )
      if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")
      
    }
  }
  
  return()
}

## run #########################################################################

# Running one scenario
# glmm(i = 1)

# Running scenarios in loop
# for (i in 1:nrow(df_scenarios)) glmm(i)

# Running scenarios in parallel
tic <- Sys.time()
cl <- parallel::makeCluster(parallel::detectCores() - 2)                        # Create a cluster with the detected number of CPU cores
parallel::clusterExport(cl, c(ls(), lsf.str()))                                 # Export the all variables and functions to the cluster
parallel::parSapply(cl, run_i, glmm)                                            # Use parSapply to apply the function in parallel
parallel::stopCluster(cl)                                                       # Stop the cluster when done
print(toc <- Sys.time() - tic)

## merge results ###############################################################

# file names
files_summary_fixed <- #list.files("figure-temp/", pattern = "^4-df_summary_fixed-.*\\.csv$", full.names = TRUE)
  df_scenarios |>
  filter(file.exists(filename_summary_fixed)) |>
  pull(filename_summary_fixed)
# estimated parameters
df_summary_fixed_all <- map(files_summary_fixed, ~ read.csv(.x, stringsAsFactors = FALSE)) |>
  bind_rows() |>
  as_tibble()
# save csv
if (savefile) write.csv(df_summary_fixed_all,
                        file = paste0("figure-temp/", "4-df_summary_fixed_all", ".csv"),
                        row.names = FALSE)
# delete files after saving
if (length(files_summary_fixed) == nrow(df_scenarios)) file.remove(files_summary_fixed)

# file names
files_marginals_fixed <- #list.files("figure-temp/", pattern = "^4-df_marginals_fixed-.*\\.csv$", full.names = TRUE)
  df_scenarios |>
  filter(file.exists(filename_marginals_fixed)) |>
  pull(filename_marginals_fixed)
# estimated parameters
df_marginals_fixed_all <- map(files_marginals_fixed, ~ read.csv(.x, stringsAsFactors = FALSE)) |>
  bind_rows() |>
  as_tibble()
# save csv
if (savefile) write.csv(df_marginals_fixed_all,
                        file = paste0("figure-temp/", "4-df_marginals_fixed_all", ".csv"),
                        row.names = FALSE)
# delete files after saving
if (length(files_marginals_fixed) == nrow(df_scenarios)) file.remove(files_marginals_fixed)

# file names
files_summary_random_s1 <- #list.files("figure-temp/", pattern = "^4-df_summary_random_s1-.*\\.csv$", full.names = TRUE)
  df_scenarios |>
  filter(file.exists(filename_summary_random_s1)) |>
  pull(filename_summary_random_s1)
# estimated parameters
df_summary_random_s1_all <- map(files_summary_random_s1, ~ read.csv(.x, stringsAsFactors = FALSE)) |>
  bind_rows() |>
  as_tibble()
# save csv
if (savefile) write.csv(df_summary_random_s1_all,
                        file = paste0("figure-temp/", "4-df_summary_random_s1_all", ".csv"),
                        row.names = FALSE)
# delete files after saving
if (length(files_summary_random_s1) == nrow(df_scenarios |> filter(grepl("sIID", model)))) file.remove(files_summary_random_s1)

# file names
files_compare <- #list.files("figure-temp/", pattern = "^4-df_compare-.*\\.csv$", full.names = TRUE)
  df_scenarios |>
  filter(file.exists(filename_compare)) |>
  pull(filename_compare)
# model comparison
df_compare_all <- map(files_compare, ~ read.csv(.x, stringsAsFactors = FALSE)) |>
  bind_rows() |>
  as_tibble() |>
  group_by(virus, dataset, location, period) |>
  mutate(
    delta_DIC = DIC - min(DIC, na.rm = TRUE),
    delta_WAIC = WAIC - min(WAIC, na.rm = TRUE)
  ) |>
  arrange(virus, dataset, location, period, delta_WAIC) |>
  ungroup()
# save csv
if (savefile) write.csv(df_compare_all,
                        file = paste0("figure-temp/", "4-df_compare_all", ".csv"),
                        row.names = FALSE)
# delete files after saving
if (length(files_compare) == nrow(df_scenarios)) file.remove(files_compare)

## model selection #############################################################

# select one best model based on delta_WAIC < 2 and lowest p_eff_waic
df_select_all <- df_compare_all |>
  group_by(virus, dataset, location, period) |>
  filter(delta_WAIC < 2) |>
  arrange(virus, dataset, location, period, p_eff_waic, delta_WAIC) |>
  slice(1) |>
  ungroup()
# save csv
if (savefile) write.csv(df_select_all,
                        file = paste0("figure-temp/", "4-df_select_all", ".csv"),
                        row.names = FALSE)

## Shapley value for selected model ############################################

# Baseline model used for the decomposition
baseline <- "base"

# Compute Shapley values only for the final selected model
df_Shapley_all <- df_select_all |>
  group_by(virus, dataset, location, period) |>
  group_modify(\(.best, .group) {
    
    # Selected model
    # Example: "gRW2+L1c+L1f"
    selected_model <- .best$model[1]
    
    # Split the selected model into its component terms
    # Example: "gRW2+L1c+L1f" -> c("gRW2", "L1c", "L1f")
    components <- if (selected_model == baseline) {
      character(0)
    } else {
      strsplit(selected_model, "\\+")[[1]]
    }
    
    # If the selected model is the baseline model, there is nothing to decompose
    if (length(components) == 0) {
      return(tibble())
    }
    
    # Number of components in the selected model
    n <- length(components)
    
    # Store the selected lag values
    lag_c <- .best$lag_c[1]
    lag_f <- .best$lag_f[1]
    lag_r <- .best$lag_r[1]
    
    # Generate all subset models required for the Shapley decomposition
    required_models <- c(
      baseline,
      unlist(
        lapply(seq_len(n), function(k) {
          combn(
            components,
            k,
            FUN = \(z) paste(z, collapse = "+")
          )
        })
      )
    )
    
    # Pull the required subset models from the full model-comparison table
    df_sub <- df_compare_all |>
      filter(
        virus == .group$virus,
        dataset == .group$dataset,
        location == .group$location,
        period == .group$period,
        model %in% required_models
      ) |>
      mutate(
        # Identify which lagged-virus terms are active in each subset model
        uses_c = grepl("L1c", model),
        uses_f = grepl("L1f", model),
        uses_r = grepl("L1r", model)
      ) |>
      filter(
        # Match lag values only when the subset model actually uses that lag term
        # If a model does not use a lag term, its lag value is irrelevant
        !uses_c | lag_c == .best$lag_c[1],
        !uses_f | lag_f == .best$lag_f[1],
        !uses_r | lag_r == .best$lag_r[1]
      )
    
    # WAIC vector
    waic <- setNames(df_sub$WAIC, df_sub$model)
    
    # Safety check: Shapley requires every subset model to be present
    if (!all(required_models %in% names(waic))) {
      warning(
        "Missing subset model(s) for Shapley: ",
        .group$virus, " | ", .group$period, " | ", selected_model
      )
      return(tibble())
    }
    
    # Compute Shapley contribution for each component
    shapley <- sapply(seq_len(n), function(j) {
      
      # Component j is the focal component
      # 'others' are all components except j
      others <- setdiff(seq_len(n), j)
      
      # Generate all subsets S of the other components
      # For each subset S, we compare:
      #   model S
      # versus
      #   model S + component j
      subsets <- c(
        list(integer(0)),
        unlist(
          lapply(seq_along(others), function(k) {
            combn(as.list(others), k, simplify = FALSE)
          }),
          recursive = FALSE
        )
      )
      
      subsets <- lapply(subsets, unlist)
      
      # Average the marginal WAIC improvement from adding component j
      # across all possible subsets S, using Shapley weights
      sum(sapply(subsets, function(s_idx) {
        
        # Sort indices so model names match the model naming convention
        s_idx  <- sort(s_idx)
        sj_idx <- sort(c(s_idx, j))
        
        # Model without component j
        model_s <- if (length(s_idx) == 0) {
          baseline
        } else {
          paste(components[s_idx], collapse = "+")
        }
        
        # Model with component j added
        model_sj <- paste(components[sj_idx], collapse = "+")
        
        # Shapley weight:
        # |S|! * (n - |S| - 1)! / n!
        k <- length(s_idx)
        weight <- factorial(k) * factorial(n - k - 1) / factorial(n)
        
        # WAIC improvement from adding component j
        # Positive contribution means the component lowers WAIC
        weight * (waic[model_s] - waic[model_sj])
      }))
    })
    
    # Return Shapley results for this selected model
    tibble(
      selected_model = selected_model,
      lag_c = lag_c,
      lag_f = lag_f,
      lag_r = lag_r,
      component = components,
      contribution = as.numeric(shapley),
      percent = 100 * contribution / sum(contribution)
    )
  }) |>
  ungroup() |>
  mutate(
    # Text labels for plotting
    # Lagged terms include the selected lag value in weeks
    text_label = case_when(
      component == "L1c" ~ paste0(sprintf("%.1f", percent), " (", lag_c, " wk)"),
      component == "L1f" ~ paste0(sprintf("%.1f", percent), " (", lag_f, " wk)"),
      component == "L1r" ~ paste0(sprintf("%.1f", percent), " (", lag_r, " wk)"),
      TRUE ~ paste0(sprintf("%.1f", percent))
    ),
    
    # Component labels
    component = case_when(
      component == "sIID" ~ "Spatial",
      component == "gRW2" ~ "Temporal",
      component == "L1c"  ~ "Lagged COVID-19",
      component == "L1f"  ~ "Lagged Influenza",
      component == "L1r"  ~ "Lagged RSV",
      TRUE ~ component
    )
  )

# save csv
if (savefile) write.csv(df_Shapley_all,
                        file = paste0("figure-temp/", "4-df_Shapley_all", ".csv"),
                        row.names = FALSE)

## load combined results if not already in environment #########################

if (!exists("df_summary_fixed_all") &&
    file.exists("figure-temp/4-df_summary_fixed_all.csv")) {
  df_summary_fixed_all <- read.csv("figure-temp/4-df_summary_fixed_all.csv",
                                   stringsAsFactors = FALSE) |>
    as_tibble()
}

if (!exists("df_marginals_fixed_all") &&
    file.exists("figure-temp/4-df_marginals_fixed_all.csv")) {
  df_marginals_fixed_all <- read.csv("figure-temp/4-df_marginals_fixed_all.csv",
                                     stringsAsFactors = FALSE) |>
    as_tibble()
}

if (!exists("df_summary_random_s1_all") &&
    file.exists("figure-temp/4-df_summary_random_s1_all.csv")) {
  df_summary_random_s1_all <- read.csv("figure-temp/4-df_summary_random_s1_all.csv",
                                       stringsAsFactors = FALSE) |>
    as_tibble()
}

if (!exists("df_compare_all") &&
    file.exists("figure-temp/4-df_compare_all.csv")) {
  df_compare_all <- read.csv("figure-temp/4-df_compare_all.csv",
                             stringsAsFactors = FALSE) |>
    as_tibble()
}

if (!exists("df_select_all") &&
    file.exists("figure-temp/4-df_select_all.csv")) {
  df_select_all <- read.csv("figure-temp/4-df_select_all.csv",
                            stringsAsFactors = FALSE) |>
    as_tibble()
}

if (!exists("df_Shapley_all") &&
    file.exists("figure-temp/4-df_Shapley_all.csv")) {
  df_Shapley_all <- read.csv("figure-temp/4-df_Shapley_all.csv",
                             stringsAsFactors = FALSE) |>
    as_tibble()
}

## plot results ################################################################

# plot estimated parameters (selected model only)
p <- df_summary_fixed_all |>
  inner_join(
    df_select_all,
    by = c("virus", "dataset", "location", "period", "model", "lag_c", "lag_f", "lag_r")
  ) |>
  filter(term != "Intercept") |>
  ggplot(aes(x = term, y = mean, ymin = `X0.025quant`, ymax = `X0.975quant`, col = term)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkgray") +
  geom_pointrange(shape = 21, size = 1, position = position_dodge(width = 0.5)) +
  coord_flip() +
  facet_grid(period ~ virus, scales = "free") +
  # facet_grid(virus ~ dataset + period, scales = "free") +
  labs(
    x = "Parameter",
    y = "Posterior mean and 95% credible interval",
    col = "Lagged ED Visit Diagnosis"
  ) +
  theme_bw(base_size = 20) +
  theme(strip.text.y = element_text(angle = 0),
        legend.position = "bottom") +
  guides(col = guide_legend(ncol = 3))
# save figure
print( name_plot <- paste0("figure-temp/", "4-df_summary_fixed_all-lag", ".png") )
if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = 9, device = "png")

# plot estimated parameters (selected model only)
p <- df_marginals_fixed_all |>
  inner_join(
    df_select_all,
    by = c("virus", "dataset", "location", "period", "model", "lag_c", "lag_f", "lag_r")
  ) |>
  filter(term != "Intercept") |>
  ggplot(aes(x = x, y = y, col = term)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "darkgray") +
  geom_line(linewidth = 1) +
  facet_grid(period ~ virus, scales = "free") +
  # facet_grid(virus ~ dataset + period, scales = "free") +
  labs(
    x = "Parameter",
    y = "Posterior density",
    col = "Lagged ED Visit Diagnosis"
  ) +
  theme_bw(base_size = 20) +
  theme(strip.text.y = element_text(angle = 0),
        legend.position = "bottom") +
  guides(col = guide_legend(ncol = 3))
# save figure
print( name_plot <- paste0("figure-temp/", "4-df_marginals_fixed_all-lag", ".png") )
if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = 9, device = "png")

# plot state-specific random effect (selected model only)
p <- df_summary_random_s1_all |>
  inner_join(
    df_select_all |>
      select(-location),
    by = c("virus", "dataset", "period", "model", "lag_c", "lag_f", "lag_r")
  ) |>
  mutate(location = reorder(factor(location), mean)) |>
  ggplot(aes(x = location, y = mean)) +
  geom_col(aes(fill = virus)) +
  geom_errorbar(aes(ymin = `X0.025quant`, ymax = `X0.975quant`)) +
  coord_flip() +
  facet_grid(period ~ virus, scales = "free_y") +
  # facet_grid(virus ~ dataset + period + model, scales = "free_y") +
  labs(
    x = "State",
    y = "State-specific random intercept and 95% credible interval",
    fill = "ED Visit Diagnosis"
  ) +
  theme_bw(base_size = 20) +
  theme(strip.text.y = element_text(angle = 0),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 3))
# save figure
print( name_plot <- paste0("figure-temp/", "4-df_summary_random_s1_all-95CrI", ".png") )
if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")

# load shapefiles for map
source("fig_shapefiles.R")
shapefile_FULL <- fig_shapefiles(savefile = FALSE)
# plot state-specific random effect (selected model only)
fig_map <- df_summary_random_s1_all |>
  inner_join(
    df_select_all |>
      select(-location),
    by = c("virus", "dataset", "period", "model", "lag_c", "lag_f", "lag_r")
  ) |>
  group_by(virus, dataset, period, model) |>
  group_split() |>
  map(\(df_summary_random_s1) {
    shapefile_FULL |>
      left_join(df_summary_random_s1,
                by = c("STUSPS" = "state_abbr")) |>
      ggplot() +
      geom_sf(aes(fill = mean)) +
      geom_sf_text(aes(label = STUSPS), color = "black", size = rel(2)) +
      scale_fill_gradient2("random", low = "blue", mid = "white", high = "red", guide = guide_colorbar(barheight = 10)) +
      coord_sf(expand = FALSE) +
      labs(title = paste(unique(df_summary_random_s1$virus), unique(df_summary_random_s1$dataset), unique(df_summary_random_s1$period), sep = " | ")) +
      theme_void(base_size = 10)
  })
p <- patchwork::wrap_plots(fig_map, nrow = 1)
# save figure
print( name_plot <- paste0("figure-temp/", "4-df_summary_random_s1_all-map", ".png") )
if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16*2, height = 9*2, device = "png")

# plot selected model
p <- df_select_all |>
  ggplot(aes(x = period, y = virus, fill = model)) +
  geom_tile(color = "white") +
  geom_text(aes(label = model), size = 5) +
  # facet_wrap(~ dataset) +
  # scale_fill_brewer(palette = "Set1") +
  labs(
    x = NULL,
    y = "ED Visit Diagnosis",
    fill = "Best model"
  ) +
  theme_bw(base_size = 20) +
  theme(#axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 3))
# save figure
print( name_plot <- paste0("figure-temp/", "4-df_compare_all-best_model", ".png") )
if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = 9, device = "png")

# plot best lag
p <- df_select_all |>
  mutate(
    lag_c = if_else(grepl("L1c", model), lag_c, NA_integer_),
    lag_f = if_else(grepl("L1f", model), lag_f, NA_integer_),
    lag_r = if_else(grepl("L1r", model), lag_r, NA_integer_)
  ) |>
  pivot_longer(
    cols = c(lag_c, lag_f, lag_r),
    names_to = "virus_lag",
    values_to = "best_lag"
  ) |>
  mutate(virus_lag = recode(virus_lag, lag_c = "COVID-19", lag_f = "Influenza", lag_r = "RSV")) |>
  mutate(best_lag = as.integer(best_lag)) |>
  filter(virus != virus_lag) |>
  ggplot(aes(x = period, y = virus_lag, fill = best_lag)) +
  geom_tile(color = "black") +
  geom_text(aes(label = best_lag), size = 8) +
  facet_grid(virus ~ ., scales = "free") +
  scale_fill_gradient(
    low = "white",
    high = "steelblue",
    breaks = scales::breaks_width(1),
    guide = guide_colorbar(barheight = 30),
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    x = NULL,
    y = "Lagged ED Visit Diagnosis",
    fill = "Best lag"
  ) +
  theme_bw(base_size = 20) +
  theme(strip.text.y = element_text(angle = 0),
        # axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")
# save figure
print( name_plot <- paste0("figure-temp/", "4-df_compare_all-best_lag", ".png") )
if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = 9, device = "png")

# plot Shapley values
p <- df_Shapley_all |>
  mutate(component = factor(component, levels = sort(unique(df_Shapley_all$component)))) |>
  ggplot(aes(x = component, y = percent, fill = virus)) +
  geom_rect(
    data = df_Shapley_all |>
      distinct(virus, period) |>
      tidyr::crossing(component = sort(unique(df_Shapley_all$component))) |>
      anti_join(df_Shapley_all |> distinct(virus, period, component),
                by = c("virus", "period", "component")) |>
      mutate(component = factor(component, levels = sort(unique(df_Shapley_all$component)))),
    aes(xmin = as.numeric(component) - 0.5,
        xmax = as.numeric(component) + 0.5,
        ymin = -Inf,
        ymax = Inf),
    inherit.aes = FALSE,
    fill = "gray"
  ) +
  geom_col() +
  geom_text(aes(label = text_label, hjust = if_else(percent > 50, 1.1, -0.1)), size = 5) +
  scale_y_continuous(limits = c(0, 100)) +
  coord_flip() +
  # facet_wrap(period ~ virus, scales = "free_y", nrow = 3) +
  facet_grid(period ~ virus, scales = "fixed") +
  # facet_grid(virus + lag_c + lag_f + lag_r ~ dataset + period, scales = "fixed") +
  labs(
    x = "Component",
    y = "Contribution (%)",
    fill = "ED Visit Diagnosis"
  ) +
  theme_bw(base_size = 20) +
  theme(panel.grid = element_blank(),
        strip.text.y = element_text(angle = 0),
        legend.position = "bottom") +
  guides(fill = guide_legend(ncol = 3))
# save figure
print( name_plot <- paste0("figure-temp/", "4-df_Shapley_all-percent", ".png") )
if (savefile) ggplot2::ggsave(filename = name_plot, plot = p, width = 16, height = 9, device = "png")

## time taken ##################################################################
print(difftime(Sys.time(), t0)) # print time taken
