source(here::here("R", "0_setup.R"))
pacman::p_load(patchwork)

df_shifted <- read_rds(here::here("data", "df_master.rds")) |> 
  mutate(community_confirmed_roll = pmax(0, confirmed_roll - hcw_roll),
         non_cases_roll = pmax(0, suspected_roll - community_confirmed_roll),
         state = as.factor(state),
         cluster = case_when(
           state == "Benue" ~ "Cluster 3 (Benue Agricultural Transition)",
           state %in% c("Enugu", "Ondo") ~ "Cluster 2 (Aseasonal Forest/Mosaic)",
           .default = "Cluster 1 (Unimodal Seasonal Savanna)"
         )) |> 
  drop_na(weekly_precip, evi) |> 
  arrange(cluster, state, epi_year_shifted, epi_week_shifted)

df_shifted <- df_shifted |> 
  group_by(state) |> 
  mutate(precip_z = as.numeric(scale(weekly_precip)),
         evi_z = as.numeric(scale(evi))) |> 
  ungroup() |> 
  arrange(cluster, state, epi_year_shifted, epi_week_shifted) |>
  mutate(epi_year_name = paste0(epi_year_shifted, "/", substr(epi_year_shifted + 1, 3, 4)))

peak_weeks <- df_shifted |> 
  group_by(epi_year_name, epi_week_shifted) |> 
  summarise(total_confirmed = sum(confirmed, na.rm = TRUE), .groups = "drop") |> 
  group_by(epi_year_name) |> 
  slice_max(total_confirmed, n = 1, with_ties = FALSE) |> 
  ungroup()

# Cases and suspected by epi week
descriptive_epi <- ggplot(data = df_shifted, aes(x = epi_week_shifted)) +
  geom_col(aes(y = suspected, fill = state), alpha = 0.2) +
  geom_col(aes(y = confirmed, fill = state), alpha = 1, colour = "black") +
  geom_vline(data = peak_weeks, aes(xintercept = epi_week_shifted), linetype = "dashed", colour = "firebrick", linewidth = 1) +
  geom_label(data = peak_weeks, aes(x = epi_week_shifted, y = total_confirmed + 100, label = epi_week_shifted)) +
  facet_wrap(~ epi_year_name, ncol = 3) +
  theme_bw() +
  labs(x = "Epidemiological Week (Shifted)",
       y = "Confirmed and Suspected Cases") +
  theme(legend.position = "none")

ggsave(plot = descriptive_epi, filename = here("presentation_figures", "descriptive_epi_figure.png"), height = 8, width = 10)

# Aggregate national trends by shifted week to expose the testing volume relationship
national_trend <- df_shifted |> 
  group_by(epi_week_shifted) |> 
  summarise(total_susp = sum(suspected, na.rm = TRUE),
            total_conf = sum(confirmed, na.rm = TRUE),
            .groups = "drop") |> 
  mutate(tpr = if_else(total_susp > 0, total_conf / total_susp, 0))

# Calculate dual-axis scaling factor aligning the maximum TPR with the maximum suspected volume
scale_factor <- max(national_trend$total_susp, na.rm = TRUE) / max(national_trend$tpr, na.rm = TRUE)

p_denominator <- ggplot(national_trend, aes(x = epi_week_shifted)) +
  geom_col(aes(y = total_susp), fill = "grey85", colour = NA) +
  geom_col(aes(y = total_conf), fill = "steelblue", colour = NA) +
  geom_line(aes(y = tpr * scale_factor), colour = "firebrick", linewidth = 1.2) +
  scale_y_continuous(name = "Total Weekly Volume (Grey = Suspected, Blue = Confirmed)",
                     sec.axis = sec_axis(~ . / scale_factor, name = "Test Positivity Rate", labels = scales::percent)) +
  labs(title = "The Denominator Problem: Surveillance Effort Drives Case Counts",
       subtitle = "National aggregate. The red line (TPR) standardises risk against fluctuating testing volumes.",
       x = "Epidemiological Week (Shifted)") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"),
        axis.title.y.right = element_text(colour = "firebrick", face = "bold"),
        axis.text.y.right = element_text(colour = "firebrick"))

ggsave(plot = p_denominator, filename = here::here("presentation_figures", "denominator_problem.png"), height = 6, width = 10)
