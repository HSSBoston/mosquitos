<!--
## Scoping and Integrating Public Datasets for Mosquito-Borne Disease Surveillance
-->

<p align="center">
  <img src="./images/logo.jpg" width="650" />
</p>

## Short Project Summary

Effective mosquito-borne disease surveillance requires integrating diverse information on mosquito activity, environmental conditions, habitat, and potential hosts. However, public datasets vary in collection methods, coverage, resolution, and data quality. This work presents a PRISMA-ScR-aligned scoping review of public quantitative data sources and a pilot integration of selected datasets. The review screens 578 records from Google Dataset Search, Data.gov, and UNICEF Data Warehouse and identifies six eligible data sources. Screening prioritizes geographic relevance to the United States and Massachusetts. The 24 datasets from these six sources cover mosquito activity and pathogens, meteorological conditions, terrestrial and habitat characteristics, and bird ecology. A pilot study integrates mosquito abundance, temperature, relative humidity, and precipitation data from the National Ecological Observatory Network (2017–2024). The integrated data support time-series visualization and preliminary regression analysis to explore associations between mosquito abundance and meteorological conditions through in-sample and out-of-sample evaluation. The pilot demonstrates the feasibility of integrating public datasets and highlights practical challenges in standardizing sampling effort, aligning data temporally, interpreting quality control indicators, and handling missing observations.

## Project Summary

Mosquitoes are more than a nuisance. They can transmit serious diseases such as West Nile virus (WNV) disease, eastern equine encephalitis (EEE), malaria, dengue, Zika, and chikungunya. WNV is the leading cause of mosquito-borne disease in the contiguous United States. From 1999 to 2024, it caused more than 31,800 cases of neurologic illness and 2,900 deaths (CDC, 2025a). In Massachusetts, WNV and EEE are major public health concerns. From 2000 to 2025, there were 275 WNV cases among Massachusetts residents, including at least 17 deaths (6.2%), and 47 EEE cases, including at least 23 deaths (48.9%) (MA DPH, 2026a). Although EEE was less common than WNV, nearly half of the reported EEE cases were fatal. EEE virus is endemic in Massachusetts and naturally found in some passerine bird species living in and around freshwater swamp habitats (MA DPH, 2026a). Currently, no licensed vaccines or specific antiviral treatments are available for humans against WNV or EEE (CDC, 2025b, 2026). As a result, prevention depends on mosquito-bite avoidance, mosquito control, and proactive surveillance.

Effective mosquito-borne disease surveillance requires the integration of diverse data on mosquito activity and factors that influence mosquito populations and pathogen transmission. These factors include meteorological conditions (e.g., temperature, humidity, and precipitation), habitat characteristics (e.g., vegetation and surface water), and ecological factors (e.g., bird abundance and species composition). Although these data are available from multiple public sources, the datasets vary in collection methods, coverage, resolution, accessibility, and data quality. This variation can complicate data integration and joint analysis. Therefore, this paper conducts a scoping review aligned with the PRISMA Extension for Scoping Reviews (PRISMA-ScR; Tricco et al., 2018) to identify and characterize relevant public data sources and examine how quantitative datasets from these sources can support mosquito-borne disease surveillance.

This scoping review evaluates the identified data sources based on variables and measurement types, collection methods, accessibility, geographic and temporal coverage, spatial and temporal resolution, update frequency, data quality, and potential sources of bias and uncertainty. To assess dataset integration feasibility, a pilot analysis is conducted using mosquito and meteorological datasets. The pilot examines data processing procedures to normalize mosquito counts for sampling effort, standardize meteorological variables, and temporally align the datasets for joint analysis. The integrated data support time-series visualization and preliminary regression analysis to explore associations between mosquito abundance and meteorological conditions through in-sample and out-of-sample eval-uation. The scoping review and pilot analysis identify practical challenges in integrating public datasets and provide a foundation for larger-scale studies of mosquito-borne disease surveillance.

## Datasets
-  [National Ecological Observatory Network (NEON)](https://data.neonscience.org/)
    - Mosquitoes sampled from CO2 traps ([DP1.10043.001](https://data.neonscience.org/data-products/DP1.10043.001/))
    - Temperature and relative humidity ([DP1.00098.001](https://data.neonscience.org/data-products/DP1.00098.001))
    - Precipitation - weighing gauge ([DP1.00044.001](https://data.neonscience.org/data-products/DP1.00044.001))
    - 2D windspeed (DP1.00001.001)
    - Vegetation indices (DP3.30026.001)
- [Massachusetts Department of Public Heath](https://www.mass.gov/mosquito-borne-diseases)
    - [WNV/EEE-positive mosquito data](https://www.mass.gov/lists/arbovirus-surveillance-plan-and-historical-data)
- [Google Earth Engine](https://earthengine.google.com/)
    - NLCD land cover and imperviousness
    - MODIS Vegetation indices
    - Sentinel-1 SAR
- [NASA POWER](https://power.larc.nasa.gov/)
    - Temperature (T2M)
    - Daily mininum and maximum temp (T2M_MIN, T2M_MAX)
    - Relative humidity (RH2M)
    - Specific humidify (QV2M)
    - Wind speed (WS2M)
    - Precipitation corrected (PRECTOTCORR)
    - Surface soil moisture (SFMC)
    - Evaporation land (EVLAND)
- [Cornell eBird](https://ebird.org/)
    - eBird Basic Dataset 
- [GLOBE Observer](https://observer.globe.gov/)
    - Mosquito Habitat Mapper
    - Land Cover


## Publications


## Presentations
- Presented at [AnimalHack 2026](https://animalhack2026.devpost.com/) and won the Excellence in Research Award, September 2026. 

