# 4_time_series_clustering.R
source(here::here("R", "0_setup.R"))
pacman::p_load(dtwclust, terra, tidyterra, patchwork)

preds <- read_rds(here::here("data", "gamm_binomial_roll_predictions.rds"))
df_smooths_state <- preds$state
df_smooths_year_spatial <- preds$year_spatial
df_shifted <- read_rds(here::here("data", "df_shifted.rds"))

# 1. Filter Endemic States and Calculate the Surveillance Mask
endemic_states <- df_shifted |>
  group_by(state) |>
  summarise(total_cases = sum(confirmed_roll, na.rm = TRUE)) |>
  filter(total_cases > 150) |>
  pull(state)

# 1b. Define Dynamic Triage Thresholds
df_volume <- df_shifted |>
  group_by(state, epi_week_shifted) |>
  summarise(mean_susp = mean(suspected_roll, na.rm = TRUE), .groups = "drop") |>
  group_by(state) |>
  mutate(peak_susp = max(mean_susp, na.rm = TRUE),
         # Calculate a smooth weight (0 to 1) instead of a hard cut-off. 
         # Reaches 100% confidence when testing is at least 15% of peak capacity.
         confidence = pmin(1, mean_susp / (0.15 * peak_susp))) |>
  ungroup()

# 1c. Apply Mask and Safely Standardise Phenology
df_positivity <- df_smooths_state |>
  left_join(df_volume, by = c("state", "epi_week_shifted")) |>
  group_by(state) |>
  # Smoothly deflate the risk towards the baseline as surveillance confidence drops
  mutate(baseline = min(positivity),
         masked_positivity = baseline + ((positivity - baseline) * confidence),
         range_pos = max(masked_positivity) - min(masked_positivity),
         shape_pos = if_else(range_pos == 0, 0, (masked_positivity - min(masked_positivity)) / range_pos)) |>
  ungroup()

# 2. DTW Clustering on Masked Positivity Risk
ts_list_pos <- df_positivity |>
  filter(state %in% endemic_states) |>
  select(state, epi_week_shifted, shape_pos) |>
  pivot_wider(names_from = state, values_from = shape_pos) |>
  select(-epi_week_shifted) |>
  as.list()

k_range <- 2:6
dtw_eval <- tsclust(series = ts_list_pos, type = "h", k = k_range, 
                    distance = "dtw", control = hierarchical_control(method = "ward.D2"))

# Analytical k-selection
cvi_selection <- map_dfr(dtw_eval, ~ cvi(.x, type = c("Sil", "DB"))) |>
  mutate(k = k_range,
         sil_scaled = (Sil - min(Sil)) / (max(Sil) - min(Sil)),
         db_scaled = (DB - min(DB)) / (max(DB) - min(DB)),
         composite_score = sil_scaled - db_scaled)

opt_k <- cvi_selection |> slice_max(composite_score, n = 1) |> pull(k)

df_clusters <- tibble(state = names(ts_list_pos),
                      cluster = as.factor(cutree(dtw_eval[[opt_k - 1]], k = opt_k)))

# 3. Spatial Visualisation
nga_states <- geodata::gadm(country = "NGA", level = 1, path = here::here("data", "spatial"))
nga_clusters <- merge(nga_states, df_clusters, by.x = "NAME_1", by.y = "state", all.x = TRUE)

map_plot <- ggplot() +
  geom_spatvector(data = nga_clusters, aes(fill = cluster), colour = "white", linewidth = 0.4) +
  scale_fill_viridis_d(option = "plasma", name = "Risk Phenology", na.value = "grey90") +
  labs(title = paste("Spatial Distribution of Biological Risk (k =", opt_k, ")")) +
  theme_minimal()

# 4. Phenology Archetype Visualisation
cluster_archetypes <- df_positivity |>
  inner_join(df_clusters, by = "state") |>
  group_by(cluster, epi_week_shifted) |>
  summarise(mean_shape_pos = mean(shape_pos), .groups = "drop")

curve_plot <- ggplot() +
  geom_line(data = df_positivity |> inner_join(df_clusters, by = "state"),
            aes(x = epi_week_shifted, y = shape_pos, group = state),
            colour = "firebrick", alpha = 0.45, linewidth = 0.5) +
  geom_line(data = cluster_archetypes,
            aes(x = epi_week_shifted, y = mean_shape_pos, colour = "Test Positivity"), 
            linewidth = 1.2) +
  facet_wrap(~ cluster, ncol = 1) +
  scale_colour_manual(values = c("Test Positivity" = "firebrick")) +
  labs(title = "Phenology Archetypes (Masked)",
       subtitle = "Solid lines = Cluster Mean. Faint red lines = Individual State Phenology.",
       x = "Shifted Epi Week (Week 1 = June)", 
       y = "Standardised Shape",
       colour = "") +
  theme_minimal()

# 5. Inter-annual Stability Visualisation (Hovmöller Heatmap)
# Applying the continuous confidence mask logic to the spatio-temporal model outputs
df_annual_positivity <- df_smooths_year_spatial |>
  filter(state %in% endemic_states) |>
  left_join(df_volume, by = c("state", "epi_week_shifted")) |>
  group_by(state_year) |>
  mutate(baseline = min(positivity),
         masked_positivity = baseline + ((positivity - baseline) * confidence),
         range_pos = max(masked_positivity) - min(masked_positivity),
         shape_pos = if_else(range_pos == 0, 0, (masked_positivity - min(masked_positivity)) / range_pos)) |>
  ungroup() |>
  left_join(df_clusters, by = "state")

annual_heatmap <- ggplot(df_annual_positivity, 
                         aes(x = epi_week_shifted, y = year, fill = shape_pos)) +
  geom_tile(colour = "white", linewidth = 0.1) +
  facet_wrap(~ cluster + state, scales = "free_x", ncol = 4) +
  scale_fill_viridis_c(option = "magma", name = "Risk\nIntensity") +
  labs(title = "Inter-annual Stability of Soft-Masked Phenology",
       x = "Shifted Epi Week (Week 1 = June)", 
       y = "Epidemiological Year") +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 8),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))

# --- 6. Presentation Assumption Check: Deconstructing the Mask ---
benue_mask_data <- df_positivity |>
  filter(state == "Benue") |>
  mutate(Original_Risk = (positivity - min(positivity)) / (max(positivity) - min(positivity))) |>
  pivot_longer(cols = c(Original_Risk, shape_pos), names_to = "Metric", values_to = "Risk")

# Calculate the threshold locally for the plot line
benue_vol_plot <- df_volume |> 
  filter(state == "Benue") |> 
  mutate(mask_threshold = 0.15 * peak_susp)

p_vol <- ggplot(benue_vol_plot, aes(x = epi_week_shifted)) +
  geom_col(aes(y = mean_susp, fill = confidence)) +
  geom_hline(aes(yintercept = mask_threshold), linetype = "dashed", colour = "black", linewidth = 0.8) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "Surveillance\nConfidence", limits = c(0, 1)) +
  labs(title = "Benue: Continuous Surveillance Confidence Mask",
       subtitle = "Dashed line = 15% peak capacity. Colour indicates confidence weight applied.",
       x = NULL, y = "Mean Suspected Cases") +
  theme_minimal() +
  theme(axis.text.x = element_blank(), legend.position = "right")

p_mask <- ggplot(benue_mask_data, aes(x = epi_week_shifted, y = Risk, colour = Metric, linetype = Metric)) +
  geom_line(linewidth = 1.2) +
  scale_colour_manual(values = c("Original_Risk" = "grey60", "shape_pos" = "firebrick"),
                      labels = c("Unmasked (Contains Triage Artefact)", "Soft-Masked (True Biological Peak)")) +
  scale_linetype_manual(values = c("Original_Risk" = "dashed", "shape_pos" = "solid"), guide = "none") +
  labs(x = "Shifted Epi Week (Week 1 = June)", y = "Standardised Risk") +
  theme_minimal() +
  theme(legend.position = "bottom")

mask_check_plot <- p_vol / p_mask
print(mask_check_plot)

# Print final cluster outputs
print(map_plot)
ggsave(plot = map_plot, filename = here::here("presentation_figures", "risk_phenology_map.png"), height = 8, width = 9)
print(curve_plot)
ggsave(plot = curve_plot, filename = here::here("presentation_figures", "risk_phenology_archetypes.png"), height = 9, width = 6)
print(annual_heatmap)
ggsave(plot = annual_heatmap, filename = here::here("presentation_figures", "annual_heatmap.png"), height = 9, width = 9)
