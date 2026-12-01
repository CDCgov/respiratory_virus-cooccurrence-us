## load raw data (Influenza) ###################################################

# load NREVSS data (hhs-level)
meta <- jsonlite::fromJSON("https://gis.cdc.gov/flu2/GetPhase02InitApp?appVersion=Public")
entries <- function(x) lapply(x, function(i) list(ID = i, Name = as.character(i)))
zip_file <- tempfile(fileext = ".zip")

res <- httr::POST(
  "https://gis.cdc.gov/flu2/PostPhase02DataDownload",
  body = list(
    AppVersion = "Public",
    DatasourceDT = list(list(ID = 0, Name = "WHO_NREVSS")),
    RegionTypeId = 1, # HHS regions
    SubRegionsDT = entries(1:10),
    # Season 55 = 2015-16, when clinical labs began reporting separately
    SeasonsDT = entries(meta$seasons$seasonid[meta$seasons$seasonid >= 55])
  ),
  encode = "json",
  httr::write_disk(zip_file),
  httr::timeout(60)
)
httr::stop_for_status(res)

df_nrevss_flu <- read.csv(unz(zip_file, "ICL_NREVSS_Clinical_Labs.csv"), skip = 1)
unlink(zip_file)

# aggregate to national-level
df_nrevss_flu_national <- df_nrevss_flu |>
  group_by(YEAR, WEEK) |>
  summarize(TOTAL.SPECIMENS = sum(TOTAL.SPECIMENS, na.rm = TRUE),
            TOTAL.A         = sum(TOTAL.A, na.rm = TRUE),
            TOTAL.B         = sum(TOTAL.B, na.rm = TRUE),
            .groups = "drop") |>
  mutate(PERCENT.POSITIVE = 100 * (TOTAL.A + TOTAL.B) / TOTAL.SPECIMENS,
         PERCENT.A        = 100 * TOTAL.A / TOTAL.SPECIMENS,
         PERCENT.B        = 100 * TOTAL.B / TOTAL.SPECIMENS,
         REGION.TYPE = "National",
         REGION      = "National")

# standardize
df_nrevss_flu <- rbind(df_nrevss_flu, df_nrevss_flu_national) |>
  mutate(category = "Influenza") |>
  mutate(dataset = "NREVSS") |>
  mutate(mmwr_week_end = MMWRweek::MMWRweek2Date(MMWRyear = YEAR, MMWRweek = WEEK, MMWRday = 7)) |>
  rename(year = YEAR,
         week = WEEK) |>
  mutate(season = if_else(week < 40, paste0(year - 1, "-", year), paste0(year, "-", year + 1)),
         winter = week >= 40 | week <= 20) |>
  mutate(age_group = "All ") |>
  mutate(state      = NA_character_,
         state_abbr = NA_character_,
         state_fips = NA_character_) |>
  mutate(hhs_region = REGION) |>
  mutate(location = factor(REGION,
                           levels = c("National", paste("Region", 1:10)),
                           labels = c("United States", paste("HHS Region", sprintf("%02d", 1:10))))) |>
  mutate(level = factor(REGION.TYPE,
                        levels = c("National", "HHS Regions"),
                        labels = c("National", "HHS"))) |>
  rename(pct_main = PERCENT.POSITIVE) |>
  select(category, age_group, level, location,
         state, state_abbr, state_fips, hhs_region,
         year, week, mmwr_week_end, season, winter,
         pct_main, dataset)

## load raw data (RSV & COVID-19) ##############################################

# load NREVSS data (hhs-level)
df_nrevss_rsv <- jsonlite::fromJSON("https://data.cdc.gov/resource/3cxc-4k8q.json?$limit=100000") |>
  mutate(posted = as.POSIXct(posted, format = "%Y-%m-%dT%H:%M:%OS")) |>
  mutate(mmwrweek_end = as.Date(mmwrweek_end)) |>
  mutate(pcr_percent_positive = as.numeric(pcr_percent_positive)) |>
  group_by(level, mmwrweek_end) |>
  slice_max(posted, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(level, pcr_percent_positive, mmwrweek_end) |>
  rename(pct_main = pcr_percent_positive) |>
  mutate(category = "RSV")

# load NREVSS data (hhs-level)
df_nrevss_cov <- jsonlite::fromJSON("https://data.cdc.gov/resource/gvsb-yw6g.json?$limit=100000") |>
  mutate(posted = as.POSIXct(posted, format = "%Y-%m-%dT%H:%M:%OS")) |>
  mutate(mmwrweek_end = as.Date(mmwrweek_end)) |>
  mutate(percent_pos = as.numeric(percent_pos)) |>
  group_by(level, mmwrweek_end) |>
  slice_max(posted, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(level, percent_pos, mmwrweek_end) |>
  rename(pct_main = percent_pos) |>
  mutate(category = "COVID-19")

# standardize
df_nrevss_rsv_cov <- rbind(df_nrevss_cov, df_nrevss_rsv) |>
  mutate(dataset = "NREVSS") |>
  mutate(MMWRweek::MMWRweek(mmwrweek_end)) |>
  rename(mmwr_week_end = mmwrweek_end,
         year = MMWRyear,
         week = MMWRweek,
         day = MMWRday) |>
  mutate(season = if_else(week < 40, paste0(year - 1, "-", year), paste0(year, "-", year + 1)),
         winter = week >= 40 | week <= 20) |>
  mutate(age_group = "All ") |>
  mutate(state      = NA_character_,
         state_abbr = NA_character_,
         state_fips = NA_character_) |>
  mutate(hhs_region = level) |>
  mutate(location = factor(level,
                           levels = c("National", paste("Region", 1:10)),
                           labels = c("United States", paste("HHS Region", sprintf("%02d", 1:10))))) |>
  mutate(level = factor(level,
                        levels = c("National", paste("Region", 1:10)),
                        labels = c("National", rep("HHS", 10)))) |>
  select(category, age_group, level, location,
         state, state_abbr, state_fips, hhs_region,
         year, week, mmwr_week_end, season, winter,
         pct_main, dataset)


## combine all (Influenza & RSV & COVID-19) ####################################

# final product
df_nrevss <- rbind(df_nrevss_flu, df_nrevss_rsv_cov) |>
  mutate(cnt_main = NA) |>
  mutate(all_main = NA) |>
  mutate(prp_main = pct_main / 100) |>
  select(category, age_group, level, location,
         state, state_abbr, state_fips, hhs_region,
         year, week, mmwr_week_end, season, winter,
         pct_main, prp_main, cnt_main, all_main, dataset)

## load raw data (national for comparison) #####################################

# load NREVSS data (national-level)
df_nrevss_national <- jsonlite::fromJSON("https://data.cdc.gov/resource/seuz-s2cv.json?$limit=100000") |>
  mutate(percent_test_positivity = as.numeric(percent_test_positivity)) |>
  mutate(dataset = "NREVSS") |>
  mutate(week_end = as.Date(week_end)) |>
  mutate(MMWRweek::MMWRweek(week_end)) |>
  rename(mmwr_week_end = week_end,
         year = MMWRyear,
         week = MMWRweek,
         day = MMWRday) |>
  mutate(season = if_else(week < 40, paste0(year - 1, "-", year), paste0(year, "-", year + 1)),
         winter = week >= 40 | week <= 20) |>
  mutate(age_group = "All ",
         location = "United States",
         level = "National") |>
  mutate(state      = NA_character_,
         state_abbr = NA_character_,
         state_fips = NA_character_) |>
  mutate(hhs_region = NA_character_) |>
  rename(category = pathogen,
         pct_main = percent_test_positivity) |>
  select(category, age_group, level, location,
         state, state_abbr, state_fips, hhs_region,
         year, week, mmwr_week_end, season, winter,
         pct_main, dataset)

# validation: compare national rows (national vs merged from hhs-level)
df_diff <- bind_rows(
  N = df_nrevss_national,
  H = df_nrevss |> filter(level == "National"),
  .id = "source"
) |>
  select(source, category, mmwr_week_end, pct_main) |>
  tidyr::pivot_wider(names_from = source, values_from = pct_main) |>
  mutate(diff = abs(N - H)) |>
  filter(diff > 0.1) |>
  arrange(mmwr_week_end, category)

# check any mismatched weeks
if (nrow(df_diff) > 0) {
  print(df_diff)
  stop(paste0("Found ", nrow(df_diff), " mismatched weeks (diff > 0.1)."))
}
