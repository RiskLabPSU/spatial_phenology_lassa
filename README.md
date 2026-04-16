# SCAPES: Spatial Phenology of Lassa Fever Outbreaks in Nigeria

Objective: To disaggregate national Lassa fever epidemic curves into state-level temporal profiles, characterising the distinct spatial phenology of outbreaks and their ecological drivers.

Motivation: National aggregation of Lassa fever case counts potentially masks distinct transmission dynamics across Nigeria's highly variable ecozones. By identifying whether multiple temporally distinct peaks exist, we aim to refine mechanistic models of rodent population dynamics and pathogen prevalence, improving future epidemic forecasting, public health planning, and clinical trial site selection.

## 1. Data Sources
### Epidemiological Data
+  Source: Nigeria Centre for Disease Control (NCDC).  
    +  Resolution: Weekly counts by state, spanning 2020–2026.
    +  Variables:
        +  Confirmed Cases: Primary analytical endpoint.
        +  Suspected Cases: Secondary endpoint for sensitivity analysis to account for variable testing capacity.
        +  Lassa-associated Deaths: Secondary endpoint for sensitivity analysis, shifted backwards by a standard clinical progression interval (e.g., 2 weeks) to approximate infection timing.

### Ecological and Environmental Covariates
+  Vegetation/Harvest Phenology: Moderate Resolution Imaging Spectroradiometer (MODIS) Enhanced Vegetation Index (EVI) or crop calendars to proxy the resource availability driving rodent movement.
+  Climate: Climate Hazards Group InfraRed Precipitation with Station data (CHIRPS) for high-resolution rainfall estimates.
+  Ecozone Classification: Gridded spatial delineations of Nigerian ecological zones (e.g., Guinean Forest-Savanna Mosaic, Sudanian Savanna).

##  2. Analytical Pipeline
###  Phase A: Data Standardisation and Temporal Shift
+  The annual calendar arbitrarily cleaves the Lassa fever peak. To preserve the epidemic curve, the epidemiological year will be shifted to begin during the nadir of transmission.
+  Define Week 1 as standard epidemiological week X.
+  Standardise all case counts to incidence rates using state-level population denominators to account for demographic variance across Nigeria.
+  Apply a negative temporal shift to mortality data to align the curve with the estimated time of infection rather than the time of death.

###  Phase B: Denoising via Functional Data Analysis
+  Surveillance data is subject to stochasticity, batch-reporting artefacts, and weekend effects. We will bypass raw differencing by modelling the underlying continuous function of the epidemic.
+  Apply cyclic cubic regression models to state-level incidence data, forcing the curve to wrap at the annual boundary.
+  Extract the fitted smooth functions for each state-year, isolating the true epidemiological signal from the surveillance noise.
+  Min-max standardise the fitted smooths (scaling from 0 to 1) to isolate the shape and timing of the epidemic curve, rendering it independent of absolute incidence.

###  Phase C: Time Series Clustering
+  To test the hypothesis that multiple transmission archetypes exist, we will cluster the standardised state-level epidemic curves.
+  Utilise Dynamic Time Warping (DTW) to compute the distance matrix between all state-level smoothed curves, accounting for phase shifts and varying speeds of epidemic progression.
+  Execute hierarchical clustering to group states with similar outbreak phenologies.

###  Phase D: Ecological Correlation and Lag Integration
+  The final phase links the human epidemiological clusters back to the environmental drivers and the mechanistic rodent models.
    +  Map the derived temporal clusters geographically against latitudinal gradients and ecozones.
    +  Employ distributed lag models to correlate the timing of the human incidence peaks with environmental covariates.
    +  Explicitly test for the hypothesised 7-week lag between maximum resource availability (or household rodent peaks) and human spillover events.

## 3. Expected Outputs

A brief report/dispatch targeted at an epidemiological journal.
Figures:
+  A map of Nigeria partitioned by epidemic timing clusters.
+  Fitted cyclic epidemic curves demonstrating the temporal shift across ecozones.
+  Cross-correlation plots validating the mechanistic lag between environmental proxies and human cases.
