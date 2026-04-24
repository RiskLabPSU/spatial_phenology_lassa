# 1_data_processing.R
source(here::here("R", "0_setup.R"))
pacman::p_load(slider, patchwork)

# Demographic data
if(!file.exists(here("data", "NGA_pop_data_2020.rds"))){
  source(here::here("R", "1b_population_extraction.R"))
  pop_data <- vect(here("data", "NGA_pop_data_2020.rds"))
} else {
  pop_data <- vect(here("data", "NGA_pop_data_2020.rds"))
}

df_raw_clean <- read_csv(here::here("data", "lassa_data_2026_04.csv")) |>
  rename(state = states) |>
  filter(state != "Total") |>
  mutate(year = 2000 + year,
         state = case_match(state,
                            "FCT" ~ "Federal Capital Territory",
                            .default = state))

skeleton <- expand_grid(state = pop_data$state,
                        year = 2020:2026,
                        week = 1:53) |>
  filter(!(year == 2026 & week > 16),
         !(year %in% 2021:2025 & week == 53))

df_clean <- skeleton |>
  left_join(df_raw_clean, by = c("state", "year", "week")) |>
  left_join(as_tibble(pop_data), by = "state") |>
  select(-month) |>
  mutate(across(c(suspected, confirmed, probable, hcw, deaths), \(x) replace_na(x, 0)),
         inc_confirmed = (confirmed / pop) * 1e5,
         inc_suspected = (suspected / pop) * 1e5) |>
  arrange(state, year, week) |>
  group_by(state) |>
  mutate(death_inf_time = lead(deaths, n = 2),
         # Centred 3-week rolling sums to neutralise administrative against reporting volatility
         suspected_roll = slide_dbl(suspected, sum, .before = 1, .after = 1),
         confirmed_roll = slide_dbl(confirmed, sum, .before = 1, .after = 1),
         hcw_roll = slide_dbl(hcw, sum, .before = 1, .after = 1),
         # Calculate community metrics on the smoothed volumes
         community_confirmed_roll = pmax(0, confirmed_roll - hcw_roll),
         non_cases_roll = pmax(0, suspected_roll - community_confirmed_roll)) |>
  ungroup()

saveRDS(df_clean, here::here("data", "df_clean.rds"))

# --- Visual Check: Validating the Rolling Sum Assumption ---
# Isolate Benue to verify the smoothing handles the stochastic reporting spikes
benue_check <- df_clean |> filter(state == "Benue")

p_raw <- ggplot(benue_check, aes(x = week)) +
  geom_col(aes(y = suspected), fill = "grey70") +
  geom_col(aes(y = confirmed), fill = "firebrick") +
  facet_wrap(~ year, ncol = 7) +
  labs(title = "Raw Weekly Reporting (Benue)", 
       subtitle = "Note the erratic week-to-week variance and zero-count dropouts.",
       x = "Epidemiological Week", 
       y = "Raw Cases") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 6, angle = 90))

p_roll <- ggplot(benue_check, aes(x = week)) +
  geom_col(aes(y = suspected_roll), fill = "grey70") +
  geom_col(aes(y = confirmed_roll), fill = "firebrick") +
  facet_wrap(~ year, ncol = 7) +
  labs(title = "Centred 3-Week Rolling Sum", 
       subtitle = "Administrative noise is neutralised, preserving the true contiguous transmission season.",
       x = "Epidemiological Week", 
       y = "Cumulative Cases (3-Week Window)") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 6, angle = 90))

plot_check <- p_raw / p_roll
print(plot_check)
