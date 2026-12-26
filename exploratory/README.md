# Exploratory analyses

- `population_departments.py` and `population_departments_figure.py`: rural population (census radios with ≤ 500 inhabitants) against mapped features by department, for several sets of departments.
- `llamas_excluded_departments.R`: do the mapped features predict llama numbers in the departments left out of the calibration? The census only publishes provincial totals for them.
- `gpw_comparison.R`: comparison with Global Pasture Watch GLD-1km by department and on the 5 × 5 km grid. `gpw_prepare.R` rebuilds the clipped rasters.
- `figures/SENASA_proximity_scale.png`: distance of SENASA–RENSPA sites to mapped features and effect of cell size (from `scripts/07_senasa_validation.py`).
