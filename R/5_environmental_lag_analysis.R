# 5_environmental_lag_analysis.R
source(here::here("R", "0_setup.R"))
pacman::p_load(dlnm, splines, purrr, patchwork)

# Helper function explicitly defined
extract_dlnm_plot_data <- function(pred, lag_max, trigger_name, cluster_name) { tibble(lag = 0:12, rr = pred$allRRfit, rr_low = pred$allRRlow, rr_high = pred$allRRhigh, trigger = trigger_name, cluster = cluster_name) }

build_panel_cb <- function(df, var_col, argvar) {
  cb_list <- lapply(split(df, df$state, drop = TRUE), \(sub) crossbasis(sub[[var_col]], lag = 12, argvar = argvar, arglag = list(fun = "ns", knots = c(3, 7))))
  cb_bound <- do.call(rbind, cb_list)
  attrs <- setdiff(names(attributes(cb_list[[1]])), c("dim", "dimnames"))
  for (a in attrs) attr(cb_bound, a) <- attr(cb_list[[1]], a)
  return(cb_bound)
}

df_shifted <- read_rds(here::here("data", "df_shifted.rds")) |> 
  filter(state %in% c("Bauchi", "Benue", "Ebonyi", "Edo", "Gombe", 
                      "Kogi", "Nasarawa", "Plateau", "Taraba", "Enugu", "Ondo")) |> 
  mutate(community_confirmed_roll = pmax(0, confirmed_roll - hcw_roll),
         non_cases_roll = pmax(0, suspected_roll - community_confirmed_roll),
         state = as.factor(state),
         cluster = case_when(
           state == "Benue" ~ "Cluster 3 (Benue Agricultural Transition)",
           state %in% c("Enugu", "Ondo") ~ "Cluster 2 (Aseasonal Forest/Mosaic)",
           .default = "Cluster 1 (Unimodal Seasonal Savanna)"
         )) |> 
  drop_na(weekly_precip, evi) |> 
  arrange(cluster, state, epi_year_shifted, epi_week_shifted) |> 
  group_by(state) |> 
  mutate(precip_z = as.numeric(scale(weekly_precip)),
         evi_z = as.numeric(scale(evi))) |> 
  ungroup() |> 
  arrange(cluster, state, epi_year_shifted, epi_week_shifted)

cluster_results <- map(unique(df_shifted$cluster), \(clust) {
  df_sub <- filter(df_shifted, cluster == clust) |> droplevels()
  
  cb_evi <- build_panel_cb(df_sub, "evi_z", list(fun = "ns", df = 3))
  cb_precip <- build_panel_cb(df_sub, "precip_z", list(fun = "ns", df = 3))
  
  gam_form <- if(length(unique(df_sub$state)) > 1) {
    cbind(community_confirmed_roll, non_cases_roll) ~ cb_evi + cb_precip + s(state, bs = "re")
  } else {
    cbind(community_confirmed_roll, non_cases_roll) ~ cb_evi + cb_precip
  }
  
  m_gam <- gam(gam_form, family = binomial(link = "logit"), data = df_sub, method = "REML")
  
  pred_evi <- crosspred(cb_evi, m_gam, cen = 0.67, at = c(-0.67, 0))
  pred_precip <- crosspred(cb_precip, m_gam, cen = 0.67, at = c(-0.67, 0))
  
  # FIX: Static string labels to reflect the Z-score thresholds
  list(cluster = clust, 
       model = m_gam, 
       p_evi = pred_evi, 
       p_precip = pred_precip,
       evi_label = "Vegetation (EVI): Drop to 25th Percentile",
       precip_label = "Precipitation: Drop to 25th Percentile")
})

plot_data <- map_dfr(cluster_results, \(res) {
  bind_rows(
    extract_dlnm_plot_data(res$p_evi, 1, res$evi_label, res$cluster),
    extract_dlnm_plot_data(res$p_precip, 1, res$precip_label, res$cluster)
  )
}) |> 
  mutate(covariate = if_else(grepl("EVI", trigger), "Vegetation (EVI)", "Precipitation"))

final_lag_plot <- ggplot(plot_data, aes(x = lag, y = rr)) +
  geom_hline(yintercept = 1, colour = "black", linewidth = 0.8) +
  geom_vline(xintercept = 7, colour = "grey50", linetype = "dashed", linewidth = 1) +
  geom_ribbon(aes(ymin = rr_low, ymax = rr_high, fill = covariate), alpha = 0.2) +
  geom_line(aes(colour = covariate), linewidth = 1.2) +
  facet_wrap(~ cluster + trigger, scales = "free_y", ncol = 2) +
  scale_colour_manual(values = c("Precipitation" = "steelblue", "Vegetation (EVI)" = "forestgreen")) +
  scale_fill_manual(values = c("Precipitation" = "steelblue", "Vegetation (EVI)" = "forestgreen")) +
  labs(title = "Empirical Environmental Forcing Lags by Biome", 
       subtitle = "Predicting the 3-week rolling community test positivity. Dashed line = 7 week hypothesis.", 
       x = "Lag (Weeks)", 
       y = "Relative Risk (Odds Ratio)") +
  theme_minimal() +
  theme(legend.position = "none", 
        strip.background = element_rect(fill = "grey95", colour = NA), 
        strip.text = element_text(face = "bold", size = 9), 
        plot.title = element_text(face = "bold"))

print(final_lag_plot)
ggsave(plot = final_lag_plot, filename = here::here("presentation_figures", "dlnm_lag_plot.png"), height = 9, width = 12)
