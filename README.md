# Puestos as Livestock Proxy

Repository for the spatial modeling of extensive livestock distribution in the Argentine Puna highlands, using temporary pastoral settlements (*puestos*) as a key spatial proxy.

## Overview

This project analyzes the relationship between livestock settlements (*puestos* and *corrales*) and livestock distribution and population in the Argentine Puna. The analysis combines spatial data, environmental variables, and census information to model livestock distribution patterns and validate the use of *puestos* as reliable indicators of livestock presence.

## Article Reference

**Title:** High-altitude pastoralism in the Argentine Puna: mapping livestock settlements as spatial proxies for extensive livestock use  

**Year:** 2025

## Project Structure

### Main Scripts

The analysis workflow is organized in three sequential R scripts and one Google Earth Engine (GEE) script for data extraction:

#### 1) Puestos_Livestock_Relationship.R

**Purpose:** Analyzes the statistical relationship between *puestos* locations and livestock and population.

**Key analyses:**
- Linear regression between number of *puestos* and livestock census data at departmental level
- Relationship between *puestos* and population data at sub-watershed level
- Summary statistics and descriptive analysis of livestock distribution
- Diagnostic tests for model validation (normality, homoscedasticity, independence)

**Main findings:** Demonstrates significant positive correlation between *puestos* density and livestock counts (sheep, goats, llamas).

---

#### 2) Livestock Model_Maps.R

**Purpose:** Creates spatial maps and visualizations of the study area and predicted livestock distribution.

**Key features:**
- Study area map with *puestos* and *corrales* locations
- Spatial distribution map of estimated livestock based on linear models
- Inset maps showing regional context (provinces, Argentina)

---

#### 3) Environmental_variables_graphs.R

**Purpose:** Analyzes environmental predictors of *puestos* occurrence using correlation analysis and Random Forest models.

**Key analyses:**
- Pearson correlation matrix among environmental variables
- Random Forest classification model (presence/absence of *puestos*)
- Variable importance ranking based on Mean Decrease Gini
- Combined visualization of correlation and variable importance

**Environmental variables analyzed:**
- NDVI (Normalized Difference Vegetation Index)
- Precipitation (Derived from TerraClimate)
- Cost distance (to roads/settlements)
- DEM (Digital Elevation Model)
- Slope (Based on DEM)
- LST (Land Surface Temperature derived from Landsat)
- NBR (Normalized Burn Ratio derived from Landsat)
- NDSI (Normalized Difference Snow Index derived from Landsat)
- NDWI (Normalized Difference Water Index derived from Landsat)

**Main findings:** The most important variables that area correlated with *puestos* presence are vegetation indices (NDVI), precipitation, and cost distance.

---

#### GEE extract environmental variables data/Extract values.js

**Purpose:** Google Earth Engine script to extract environmental variable values at *puestos* locations and pseudo-absence points.

**Key processes:**
- Imports satellite imagery and environmental layers from Google Earth Engine
- Filters *puestos* database to include only corrales and puestos (categories 1-4)
- Generates 15,780 pseudo-absence points randomly within the study area
- Samples environmental covariates at both presence (puestos) and pseudo-absence locations
- Exports data as CSV for Random Forest analysis in R


## Workflow

1. **Data Extraction (GEE):** Run `Extract values.js` in Google Earth Engine to extract environmental variables
2. **Statistical Analysis:** Execute `1) Puestos_Livestock_Relationship.R` to validate the puestos-livestock relationship
3. **Visualization:** Run `2) Livestock Model_Maps.R` to create spatial maps
4. **Environmental Analysis:** Execute `3) Environmental_variables_graphs.R` to analyze environmental predictors

## Key Findings

- Strong positive correlation between *puestos* density and livestock counts at departmental level (p < 0.0001)
- Environmental variables, particularly vegetation indices (NDVI), precipitation, and cost distance, are key predictors of *puestos* occurrence
- *Puestos* can be used as reliable spatial proxies for mapping extensive livestock distribution in the Puna highlands

## Citation

If you use this code or data, please cite:

```
Casagranda et al. (2025). High-altitude pastoralism in the Argentine Puna: mapping livestock settlements as spatial proxies for extensive livestock use. In preparation.
```


