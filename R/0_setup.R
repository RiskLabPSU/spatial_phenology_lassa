# 0_setup.R

if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")

pacman::p_load(here,
               tidyverse,
               mgcv,
               dtwclust,
               terra,
               tidyterra,
               lubridate)
