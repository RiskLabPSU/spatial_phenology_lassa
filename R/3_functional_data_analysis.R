# 3_functional_data_analysis.R
source(here::here("R", "0_setup.R"))

df_shifted <- read_rds(here::here("data", "df_shifted.rds"))

# Prepare data for Binomial modelling
df_gamm <- df_shifted |>
  filter(epi_week_shifted <= 52) |>
  mutate(community_confirmed = confirmed - hcw,
         community_confirmed = pmax(0, community_confirmed),
         non_cases = suspected - community_confirmed,
         non_cases = pmax(0, non_cases),
         state = as.factor(state),
         epi_year_shifted = as.factor(epi_year_shifted),
         state_year = interaction(state, epi_year_shifted))

model_cache <- here::here("data", "fitted_gamms_binomial_roll_cache.rds")

# Conditional execution to save compute time
if (!file.exists(model_cache)) {
  
  # 1. Model: State-Level Community Risk (Positivity)
  m_pos_state <- gam(cbind(community_confirmed_roll, non_cases_roll) ~ 
                       s(epi_week_shifted, bs = "cc", k = 12) + 
                       s(epi_week_shifted, state, bs = "fs", k = 10, m = 1),
                     family = binomial(link = "logit"), 
                     data = df_gamm, 
                     method = "REML",
                     knots = list(epi_week_shifted = c(1, 52)))
  
  # 2. Model: Inter-annual Stability of Community Risk
  m_pos_year_spatial <- gam(cbind(community_confirmed_roll, non_cases_roll) ~ 
                              s(epi_week_shifted, bs = "cc", k = 12) + 
                              s(epi_week_shifted, state_year, bs = "fs", k = 8, m = 1),
                            family = binomial(link = "logit"), 
                            data = df_gamm, 
                            method = "REML",
                            knots = list(epi_week_shifted = c(1, 52)))
  
  fitted_models <- list(m_pos_state = m_pos_state,
                        m_pos_year_spatial = m_pos_year_spatial)
  
  saveRDS(fitted_models, model_cache)
} else {
  fitted_models <- readRDS(model_cache)
  list2env(fitted_models, envir = .GlobalEnv)
}

# Extract and standardise state-level risk archetypes
df_smooths_state <- expand_grid(epi_week_shifted = 1:52,
                                state = unique(df_gamm$state)) |>
  mutate(positivity = predict(m_pos_state, newdata = cur_data(), type = "response")) |>
  group_by(state) |>
  mutate(shape_pos = (positivity - min(positivity)) / (max(positivity) - min(positivity))) |>
  ungroup()

# Extract and standardise state-year risk for the Hovmöller stability heatmap
df_smooths_year_spatial <- expand_grid(epi_week_shifted = 1:52,
                                       state_year = unique(df_gamm$state_year)) |>
  separate(state_year, into = c("state", "year"), sep = "\\.", remove = FALSE) |>
  mutate(positivity = predict(m_pos_year_spatial, newdata = cur_data(), type = "response")) |>
  group_by(state_year) |>
  mutate(shape_pos = (positivity - min(positivity)) / (max(positivity) - min(positivity))) |>
  ungroup()

saveRDS(list(state = df_smooths_state, year_spatial = df_smooths_year_spatial), 
        here::here("data", "gamm_binomial_roll_predictions.rds"))

# --- Visual Check: The 12-Week Sustained Risk Window ---
pacman::p_load(patchwork)

plot_state_risk <- function(target_state, df_g, df_s) {
  
  df_compare <- df_g |>
    filter(state == target_state) |>
    mutate(raw_roll_positivity = if_else(suspected_roll > 0, community_confirmed_roll / suspected_roll, 0)) |>
    left_join(select(df_s, epi_week_shifted, state, smooth_prob = positivity), 
              by = c("state", "epi_week_shifted"))
  
  # Aggregate and scale both suspected and confirmed to the maximum suspected volume
  plot_data <- df_compare |>
    group_by(epi_week_shifted) |>
    summarise(mean_raw_roll = mean(raw_roll_positivity, na.rm = TRUE),
              smooth_prob = first(smooth_prob),
              mean_confirmed = mean(community_confirmed_roll, na.rm = TRUE),
              mean_suspected = mean(suspected_roll, na.rm = TRUE),
              .groups = "drop") |>
    mutate(max_suspected = max(mean_suspected, na.rm = TRUE),
           scaled_confirmed = mean_confirmed / max_suspected,
           scaled_suspected = mean_suspected / max_suspected,
           Rolling_Unweighted = (mean_raw_roll - min(mean_raw_roll)) / (max(mean_raw_roll) - min(mean_raw_roll)),
           Rolling_Binomial_Weighted = (smooth_prob - min(smooth_prob)) / (max(smooth_prob) - min(smooth_prob)))
  
  # The secondary axis scale factor is the absolute maximum of the mean suspected cases
  scale_factor <- max(plot_data$mean_suspected, na.rm = TRUE)
  
  plot_data_long <- plot_data |>
    pivot_longer(cols = c(Rolling_Unweighted, Rolling_Binomial_Weighted), 
                 names_to = "Method", values_to = "Standardised_Risk")
  
  ggplot() +
    # Background bars: Total Suspected Testing Volume
    geom_col(data = plot_data, aes(x = epi_week_shifted, y = scaled_suspected), 
             fill = "grey85", colour = NA) +
    # Foreground bars: Confirmed Cases Volume
    geom_col(data = plot_data, aes(x = epi_week_shifted, y = scaled_confirmed), 
             fill = "steelblue", alpha = 0.8, colour = NA) +
    # Phenology Curves
    geom_line(data = plot_data_long, aes(x = epi_week_shifted, y = Standardised_Risk, colour = Method), 
              linewidth = 1.2) +
    scale_colour_manual(values = c("Rolling_Unweighted" = "grey50", "Rolling_Binomial_Weighted" = "firebrick"),
                        labels = c("Binomial Weighted (GAM)", "Raw Unweighted Ratio")) +
    scale_y_continuous(name = "Standardised Risk Phenology",
                       sec.axis = sec_axis(~ . * scale_factor, name = "Mean Weekly Volume (Suspected & Confirmed)")) +
    labs(title = target_state,
         x = "Shifted Epi Week (Week 1 = June)") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold"),
          axis.title.y.right = element_text(colour = "grey40", face = "bold"),
          axis.text.y.right = element_text(colour = "grey40"))
}

# Generate plots for the specified subset
states_to_plot <- c("Ondo", "Edo", "Ebonyi", "Benue")
plot_list <- map(states_to_plot, \(s) plot_state_risk(s, df_gamm, df_smooths_state))

# Assemble into a presentation-ready 2x2 grid
final_comparative_grid <- wrap_plots(plot_list, ncol = 2) + 
  plot_layout(guides = "collect") +
  plot_annotation(title = "Evaluating Surveillance Bias Across Lassa Endemicities",
                  subtitle = "Grey Bars = Mean Suspected Cases. Blue Bars = Mean Confirmed Cases.\nLines indicate computed risk metrics.") &
  theme(legend.position = "bottom")

print(final_comparative_grid)
ggsave(plot = final_comparative_grid, filename = here::here("presentation_figures", "comparative_grid.png"), height = 9, width = 7)
