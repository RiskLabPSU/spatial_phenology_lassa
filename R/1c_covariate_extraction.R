# 1c_covariate_extraction.R
source(here::here("R", "0_setup.R"))
pacman::p_load(terra, tidyterra, chirps, MODISTools, sf, lubridate)

nga_states <- geodata::gadm(country = "NGA", level = 1, path = here::here("data", "spatial"))

centroids_df <- centroids(nga_states) |> 
  geom() |> 
  as_tibble() |> 
  select(lon = x, lat = y) |> 
  mutate(state = nga_states$NAME_1)

rain_raw <- get_chirps(centroids_df[, c("lon", "lat")],
                       dates = c("2019-06-01", "2026-02-28"),
                       server = "ClimateSERV") |> 
  left_join(mutate(centroids_df, id = row_number()), by = "id") |> 
  select(state, date, precip = chirps)

rain_weekly <- rain_raw |> 
  mutate(epi_year = isoyear(date),
         epi_week = isoweek(date)) |> 
  group_by(state, epi_year, epi_week) |> 
  summarise(weekly_precip = sum(precip, na.rm = TRUE), .groups = "drop") |>
  group_by(state, epi_year, epi_week) |>
  slice(1) |>
  ungroup()

evi_raw <- map_dfr(1:nrow(centroids_df), \(x) mt_subset(product = "MOD13Q1",
                                                        lat = centroids_df$lat[x],
                                                        lon = centroids_df$lon[x],
                                                        band = "250m_16_days_EVI",
                                                        start = "2019-06-01",
                                                        end = "2026-02-28",
                                                        site_name = centroids_df$state[x]))

evi_weekly <- evi_raw |> 
  mutate(date = ymd(calendar_date),
         evi = value * as.numeric(scale)) |> 
  select(state = site, date, evi) |> 
  complete(state, date = seq.Date(min(date), max(date), by = "week")) |> 
  group_by(state) |> 
  mutate(evi_interpolated = approx(date, evi, xout = date, rule = 2)$y,
         epi_year = isoyear(date),
         epi_week = isoweek(date)) |> 
  ungroup() |> 
  select(state, epi_year, epi_week, evi = evi_interpolated) |>
  group_by(state, epi_year, epi_week) |>
  slice(1) |>
  ungroup()

df_clean <- read_rds(here::here("data", "df_clean.rds"))

df_master <- df_clean |> 
  left_join(rain_weekly, by = c("state", "year" = "epi_year", "week" = "epi_week")) |> 
  left_join(evi_weekly, by = c("state", "year" = "epi_year", "week" = "epi_week")) |> 
  left_join(select(centroids_df, state, lat), by = "state")

saveRDS(df_master, here::here("data", "df_master.rds"))