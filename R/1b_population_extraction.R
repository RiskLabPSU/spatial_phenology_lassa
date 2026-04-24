# 1b_population_extraction.R
source(here::here("R", "0_setup.R"))

pacman::p_load(geodata,
               sf,
               exactextractr)

wp_url <- "https://data.worldpop.org/GIS/Population/Global_2000_2020_Constrained/2020/maxar_v1/NGA/nga_ppp_2020_UNadj_constrained.tif"
dest_file <- here::here("data", "spatial", "nga_ppp_2020_UNadj_constrained.tif")

dir.create(path = here("data", "spatial"), 
           showWarnings = FALSE, 
           recursive = TRUE)

if (!file.exists(dest_file)) {
  download.file(url = wp_url, 
                destfile = dest_file, 
                mode = "wb")
}

# Retrieve Nigeria state-level boundaries (Level 1)
nga_states <- gadm(country = "NGA", 
                   level = 1, 
                   path = here("data", "spatial"))

nga_pop_raster <- rast(dest_file)

# Extract population sums per state
pop_extracted <- exact_extract(x = nga_pop_raster, 
                               y = st_as_sf(nga_states), 
                               fun = "sum")

# Bind extracted sums to the state names
pop_data <- nga_states |>
  select(state = NAME_1) |>
  mutate(pop = pop_extracted)

# Save pop data
writeVector(pop_data, here("data", "NGA_pop_data_2020.rds"))
