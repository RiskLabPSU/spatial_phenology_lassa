# 2_data_descriptives.R
source(here::here("R", "0_setup.R"))

df_master <- read_rds(here::here("data", "df_master.rds"))

nadir_analysis <- df_master |>
  group_by(week) |>
  summarise(mean_cases = mean(confirmed, na.rm = TRUE)) |>
  arrange(mean_cases)

nadir_week <- nadir_analysis |>
  slice_head(n = 1) |>
  pull(week)

df_shifted <- df_master |>
  mutate(epi_year_shifted = if_else(week >= nadir_week, year, year - 1),
         epi_week_shifted = if_else(week >= nadir_week, 
                                    week - nadir_week + 1, 
                                    week + (52 - nadir_week) + 1)) |>
  arrange(state, epi_year_shifted, epi_week_shifted)

write_rds(df_shifted, here::here("data", "df_shifted.rds"))
