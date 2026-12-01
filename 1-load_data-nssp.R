## load raw data ###############################################################

# load NSSP data (national-level and state-level)
df_csv <- jsonlite::fromJSON("https://data.cdc.gov/resource/rdmq-nq56.json?$limit=100000&$where=trend_source%20in%20('State','United%20States')") |>
  mutate(MMWRweek::MMWRweek(week_end)) |>
  transmute(mmwr_week_start = as.Date(week_end) - 6,
            mmwr_week_end = as.Date(week_end),
            year = as.integer(MMWRyear),
            week = as.integer(MMWRweek),
            day = as.integer(MMWRday),
            geography,
            percent_visits_covid = as.numeric(percent_visits_covid),
            percent_visits_influenza = as.numeric(percent_visits_influenza),
            percent_visits_rsv = as.numeric(percent_visits_rsv),
            trend_source) |>
  mutate(season = if_else(week < 40, paste0(year - 1, "-", year), paste0(year, "-", year + 1)),
         winter = week >= 40 | week <= 20)

# reshape
df_csv <- df_csv |>
  pivot_longer(
    cols = c(
      percent_visits_covid,
      percent_visits_influenza,
      percent_visits_rsv
    ),
    names_to = "category",
    values_to = "pct_visits",
    names_prefix = "percent_visits_"
  ) |>
  mutate(
    category = recode(
      category,
      "covid"     = "COVID-19",
      "influenza" = "Influenza",
      "rsv"       = "RSV"
    ),
    prop_visits = pct_visits / 100
  )

## multiple levels #######################################################

# add two columns: FIPS codes and location names (state-level)
df_state <- df_csv |>
  filter(trend_source == "State") |>
  mutate(state = geography) |>
  left_join(
    tidycensus::fips_codes |>
      distinct(state_name, state, state_code) |>
      rename(state      = state_name,
             state_abbr = state,
             state_fips = state_code),
    by = c("state")
  ) |>
  mutate(location = paste0("(", state_fips, ") ", state_abbr, "-", state)) |>
  mutate(
    hhs_region = case_when(
      state_abbr %in% c("CT", "ME", "MA", "NH", "RI", "VT") ~ "Region 1",
      state_abbr %in% c("NJ", "NY", "PR", "VI") ~ "Region 2",
      state_abbr %in% c("DE", "DC", "MD", "PA", "VA", "WV") ~ "Region 3",
      state_abbr %in% c("AL", "FL", "GA", "KY", "MS", "NC", "SC", "TN") ~ "Region 4",
      state_abbr %in% c("IL", "IN", "MI", "MN", "OH", "WI") ~ "Region 5",
      state_abbr %in% c("AR", "LA", "NM", "OK", "TX") ~ "Region 6",
      state_abbr %in% c("IA", "KS", "MO", "NE") ~ "Region 7",
      state_abbr %in% c("CO", "MT", "ND", "SD", "UT", "WY") ~ "Region 8",
      state_abbr %in% c("AZ", "CA", "HI", "NV", "GU", "AS", "MP") ~ "Region 9",
      state_abbr %in% c("AK", "ID", "OR", "WA") ~ "Region 10",
      TRUE ~ NA_character_
    )) |>
  transmute(
    category,
    age_group = "All",
    # level = "State",
    location,
    state = geography,
    state_abbr,
    state_fips,
    hhs_region,
    year,
    week,
    mmwr_week_end,
    season,
    winter,
    pct_main = pct_visits,
    prp_main = prop_visits,
    cnt_main = NA_real_,
    all_main = NA_real_,
    dataset = "NSSP"
  )

# add Guam with NA values
df_gu <- df_state |>
  distinct(
    category, age_group,
    year, week, mmwr_week_end, season, winter,
    dataset
  ) |>
  mutate(
    location   = "(66) GU-Guam",
    state      = "Guam",
    state_abbr = "GU",
    state_fips = "66",
    hhs_region = "Region 9",
    pct_main   = NA_real_,
    prp_main   = NA_real_,
    cnt_main   = NA_real_,
    all_main   = NA_real_
  ) |>
  select(names(df_state))

# add Guam
df_state <- bind_rows(df_state, df_gu)

# aggregate to national-level
df_national <- df_csv |>
  filter(trend_source == "United States") |>
  transmute(
    category,
    age_group = "All",
    # level = "National",
    location = geography,
    state = NA_character_,
    state_abbr = NA_character_,
    state_fips = NA_character_,
    hhs_region = NA_character_,
    year,
    week,
    mmwr_week_end,
    season,
    winter,
    pct_main = pct_visits,
    prp_main = prop_visits,
    cnt_main = NA_real_,
    all_main = NA_real_,
    dataset = "NSSP"
  )

## standardize #################################################################

# merge all levels
df_nssp <- bind_rows(
  df_state    |> mutate(level = "State"),
  df_national |> mutate(level = "National")) |>
  mutate(level = factor(level, levels = c("National", "HHS", "State"))) |>
  arrange(category, level, location, mmwr_week_end)

## remove ######################################################################

# replace values with NA to remove all seasons in GU
df_nssp <- df_nssp |>
  mutate(across(
    all_of(c("prp_main", "pct_main")),
    ~ if_else(!is.na(state_abbr) & state_abbr == "GU", NA, .)
  ))

# replace values with NA to remove 1 season (2024-2025) in VT
df_nssp <- df_nssp |>
  mutate(across(
    all_of(c("prp_main", "pct_main")),
    ~ if_else(!is.na(state_abbr) & state_abbr == "VT" & season %in% c("2024-2025"), NA, .)
  ))

# replace values with NA to remove all seasons in MO
df_nssp <- df_nssp |>
  mutate(across(
    all_of(c("prp_main", "pct_main")),
    ~ if_else(!is.na(state_abbr) & state_abbr == "MO", NA, .)
  ))

# replace values with NA remove 1 season (2024-2025) in WY
df_nssp <- df_nssp |>
  mutate(across(
    all_of(c("prp_main", "pct_main")),
    ~ if_else(!is.na(state_abbr) & state_abbr == "WY" & season %in% c("2024-2025"), NA, .)
  ))
