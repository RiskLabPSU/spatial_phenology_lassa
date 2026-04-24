# SCAPES: Spatial Phenology of Lassa Fever Outbreaks in Nigeria

Objective: To disaggregate national Lassa fever epidemic curves into state-level temporal risk profiles, characterising the distinct spatial phenology of outbreaks and isolating true ecological drivers from surveillance artefacts.

Motivation: National aggregation of Lassa fever case counts masks distinct transmission dynamics across Nigeria's highly variable ecozones. Furthermore, raw incidence is fundamentally confounded by seasonal surges in clinical suspicion and laboratory testing. By deriving underlying biological risk phenotypes, we aim to refine mechanistic models of rodent population dynamics and pathogen prevalence, improving future epidemic forecasting, public health planning, and clinical trial site selection.

## 1. Data Sources
### Epidemiological Data
+  Source: Nigeria Centre for Disease Control (NCDC).  
    +  Resolution: Weekly counts by state, spanning 2020–2026.
    +  Variables:
        +  Confirmed Cases: Primary signal of human spillover.
        +  Suspected Cases: Proxy for testing volume and clinical surveillance bias.
        +  Test Positivity (Derived): The primary analytical endpoint, calculated as the ratio of fitted confirmed to suspected cases, utilised to strip away testing bias and isolate true temporal spillover risk.
        +  Lassa-associated Deaths: Secondary endpoint for sensitivity analysis, shifted backwards by a standard clinical progression interval (e.g., 2 weeks) to approximate infection timing.

### Ecological and Environmental Covariates

*Note: Extracted at the state level to match the resolution of the epidemiological surveillance.*   

+  Vegetation/Harvest Phenology: Moderate Resolution Imaging Spectroradiometer (MODIS) Enhanced Vegetation Index (EVI) or crop calendars to proxy the resource availability driving rodent movement.
+  Climate: Climate Hazards Group InfraRed Precipitation with Station data (CHIRPS) for high-resolution rainfall estimates.

##  2. Analytical Pipeline  

###  Phase A: Data Standardisation and Temporal Shift
+  The annual calendar arbitrarily cleaves the primary Lassa fever peak. To preserve the contiguous epidemic curve, the epidemiological year is shifted to begin at Week 23 (early June), determined empirically as the nadir of national transmission.
+  To neutralise stochastic batch-reporting artefacts and bureaucratic delays, weekly case volumes are smoothed using a centred 3-week rolling window.

###  Phase B: Functional Data Analysis and Bias Mitigation
+  We model the underlying continuous risk of transmission using Generalised Additive Mixed Models (GAMMs) with a binomial distribution, fitting cyclic cubic regression splines to the shifted rolling TPR.
+  Observational testing data exhibits significant off-season clinical triage bias (artificially high TPR due to solely testing moribund patients). We engineered a dynamic mathematical weight that penalises risk estimates during periods where local testing volume drops below 15% of peak capacity. This scrubs administrative panic from the data, isolating the biological peak.

###  Phase C: Time Series Clustering
+  Min-max standardise the masked, fitted smooths (scaling from 0 to 1) to isolate the shape and timing (phenology) of the risk curve independently of absolute demographic magnitude.
+  Utilise Dynamic Time Warping (DTW) to compute the distance matrix, accounting for phase shifts and varying speeds of epidemic progression.
+  Execute hierarchical clustering to group states with similar outbreak phenologies. The algorithm independently isolates three functional eco-epidemiological archetypes: Unimodal Seasonal Savanna, Aseasonal Forest/Mosaic, and Benue Agricultural Transition.

###  Phase D: Environmental Forcing and Distributed Lag Modelling
+  To avoid the ecological fallacy of applying absolute thresholds across diverse biomes, environmental covariates (Precipitation, EVI) are standard-normalised into Z-scores at the state level. This ensures the models evaluate relative, localised ecological anomalies (e.g., local dry spells).
+  We construct bi-dimensional cross-basis matrices (DLNM) using natural cubic splines to capture the non-linear temporal decay of ecological shocks over a 12-week lag.
+  We explicitly validate the hypothesised 7-to-8-week lag between environmental stress and human spillover, whilst decoupling meteorological drivers (northern savanna) from anthropogenic/agricultural drivers (Middle Belt harvest).

## 3. Expected Outputs

A brief report/dispatch targeted at an epidemiological journal.
This pipeline yields the following visualisations for a short manuscript:
+  A dual-axis plot demonstrating how raw case counts are driven by surveillance effort, necessitating the use of TPR.
+  A map of Nigeria partitioned by DTW-derived epidemic timing clusters, alongside the standardised biological risk curves for each biome.
+  A faceted Hovmöller heatmap demonstrating the temporal shifting of risk peaks across epidemiological years.
+  Faceted relative risk plots (from the DLNM) validating the biome-specific 7-to-8-week lags driven by precipitation and vegetation drops.