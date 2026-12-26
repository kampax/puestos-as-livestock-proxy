# ============================================================================
# LIVESTOCK AND PUESTOS RELATIONSHIP ANALYSIS IN THE ARGENTINE PUNA
# ============================================================================
#
# Article: Mapping livestock settlements in the Argentine Puna: a way to obtain quality spatialized data on livestock use
# Author: Carlos Javier Navarro
# Created: 2025
# Last Modified: 2025-12-03
#
# DESCRIPTION:
# This script analyzes:
# 1) Relationship between puestos and livestock counts at departmental level
# 2) Relationship between puestos and population at sub-watershed level  
# 3) Summary statistics and visualization of livestock census data
#
# INPUTS:
# - departamentos_puna_32719.shp: Department boundaries shapefile
# - join_todos.shp: Population census data at census tract level
# - censos ganaderos-PUNA.csv: Livestock census data by department
# - Maps_of_corrals_and_cattlepuestos_in_the_ArgentinePuna_REVISADO_EPSG32719.shp: Puestos (cattle puestos) locations
# - Subcuencas_Puna_Argentina_32719.shp: Sub-watershed boundaries
#
# OUTPUTS:
# - Linear regression models and diagnostic tests
# - Visualization plots showing relationships
# - Summary tables of livestock distribution
# - figures/Linear_Regression_livestock_livestock_shelter.png
# - figures/regression_plot_population.png


# ==============================================================================

# Load required libraries
library(tidyverse)  # Data manipulation and visualization
library(sf)         # Spatial data handling
library(ggpmisc)    # Statistical annotations for ggplot
library(lmtest)     # Regression diagnostic tests
library(car)        # Additional regression tests
library(knitr)      # Table formatting
library(DT)         # Interactive data tables
library(gridExtra)
library(cowplot)

#########################
# 1) DATA LOADING #######
#########################

## Read department layer
departments <- st_read("Departaments/departamentos_puna_32719.shp")

# Census population data at census tract level
census_radios <- st_read('Census radios/join_todos.shp')

# Livestock census data in the Puna by department
census <- read.delim("Livestock Census/censos ganaderos-PUNA.csv", sep = ";")

# Filter census data for 2018 only
census_2018 <- census %>% filter(censos == 2018)

# Create sum of sheep, goats and llamas
census_2018$sheep_goat_llama <- rowSums(census_2018[, c("ovinos", "caprinos", "llamas")], na.rm = TRUE)

# Create sum for livestock equivalents
census_2018$sheep_goat_llama_eq <- rowSums(census_2018[, c("ovino.eq.vaca..0.16.", "caprino.eq.vaca..0.16.", "llamas.eq.vaca.0.3.")], na.rm = TRUE)

# Join department layer with census data
livestock <- departments %>% left_join(census_2018, by = c("FNA" = "FNA"))

# Keep only records with census data
livestock <- livestock %>% filter(!is.na(censos))

## Read puestos
puestos <- st_read("Puestos Database/Maps_of_corrals_and_cattleRanches_in_the_ArgentinePuna_REVISADO_EPSG32719.shp")

# Filter only puestos and corrals (active and inactive)
puestos_filtered <- puestos %>% filter(category < 5)

## Read sub-watershed data
sub_watersheds <- st_read("Subwatersheds/Subcuencas_Puna_Argentina_32719.shp")



##########################################
## 1) PUESTOS AND LIVESTOCK RELATIONSHIP ##
##########################################

# Ensure CRS compatibility
points <- st_transform(puestos_filtered, st_crs(livestock))

# Count points per department
point_count <- points %>%
  st_join(livestock, join = st_within) %>%
  group_by(FNA) %>%  # Group by department identifier
  summarise(num_points = n())

# Extract livestock census data
department_data <- livestock %>%
  select(FNA, sheep_goat_llama, pop_2022, sheep_goat_llama_eq)

# Join with point count
analysis_data <- point_count %>%
  st_join(department_data, join = st_intersects) 

# Select columns of interest
analysis_data <- analysis_data %>% 
  select(FNA.x, num_points, sheep_goat_llama, pop_2022, sheep_goat_llama_eq) %>% 
  rename(FNA = FNA.x)

# Remove NA values
analysis_data <- na.omit(analysis_data)

### ANALYSIS
# Calculate relationship between number of points and livestock census using linear model
model <- lm(sheep_goat_llama ~ num_points, data = analysis_data)

# Model summary
summary(model)

model_summary <- summary(model)
r2 <- round(model_summary$r.squared, 3)
p_value <- round(coef(model_summary)[2, 4], 5) # p-value of predictor

# Create plot


g1<- ggplot(analysis_data, aes(x = num_points, y = sheep_goat_llama)) +
  geom_point(color = "gray30", alpha = 0.7, size = 2.5) +  # Points
  geom_smooth(method = "lm", formula = y ~ x, color = "black", se = FALSE) +  # Regression line
  stat_poly_eq(
    aes(label = paste(
      after_stat(eq.label), "\n",  # Equation (y = a + bx)
      after_stat(rr.label), "\n",  # R²
      "p-value:", format.pval(p_value, digits = 3)
    )),
    formula = y ~ x, 
    parse = TRUE,
    size = 4,
    label.x = "left",
    label.y = "top"
  ) +
  annotate("text", x = 1420, y = 105000, label = paste0("R² ", r2), hjust = 1.1, vjust = 2, size = 4) +
  annotate("text", x = 1680, y = 103000, label = "p < 0.0001", hjust = 1.1, vjust = 3.5, size = 4 , fontface = "italic")+
  labs(
    title = "",
    x = expression("Number of " * italic("puestos")),
    y = "Total livestock \n(sheep, goats, llamas)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "bold", size = 18),
    axis.text = element_text(color = "black",size = 14),
    # plot.margin = margin(10, 10, 10, 10)
  )

g1

# Check normality of residuals
residuals_data <- residuals(model)
shapiro.test(residuals_data) # Shapiro-Wilk test for normality

# Check homoscedasticity
bptest(model) # Breusch-Pagan test for homoscedasticity

# Check independence of residuals
durbinWatsonTest(model) # Durbin-Watson test for residual independence

##########################################
## 2) PUESTOS AND POPULATION RELATIONSHIP #
##########################################

# Ranch and population relationship at sub-watershed level
census_radio_centroids <- st_centroid(census_radios)

# Ensure CRS compatibility
census_radio_centroids <- st_transform(census_radio_centroids, st_crs(sub_watersheds))

# Count puestos per sub-watershed
puestos_sub_watersheds <- st_join(puestos_filtered, sub_watersheds, join = st_within) %>% 
  group_by(Subcca) %>% 
  summarise(n_puestos = n())

# Select only Subcca and n_puestos
puestos_sub_watersheds <- puestos_sub_watersheds %>% select(Subcca, n_puestos)

# Join sub-watershed data with ranch counts
sub_watersheds <- st_join(sub_watersheds, puestos_sub_watersheds, by = "Subcca")

# Perform spatial intersection to find which census tract points are in each polygon
points_in_polygons <- st_join(census_radio_centroids, sub_watersheds, join = st_within)

# Calculate sum of P_TOTAL per polygon
sum_per_polygon <- aggregate(
  x = points_in_polygons["P_TOTAL"], 
  by = sub_watersheds, 
  FUN = sum,
  na.rm = TRUE
)

# Join result to original sub-watershed layer
sub_watersheds$SUM_P_TOTAL <- sum_per_polygon$P_TOTAL

# Calculate area in hectares
sub_watersheds <- sub_watersheds %>%
  mutate(area_ha = st_area(.) / 10000)  # Convert from m² to ha

# Prepare summary table
sub_watersheds_table <- sub_watersheds %>%
  select(Subcca.x, n_puestos, SUM_P_TOTAL, area_ha) %>%
  mutate(across(where(is.numeric), ~ round(., 1))) %>%  # Round to 1 decimal
  rename(
    "Sub_watershed" = Subcca.x,
    "Number_of_puestos" = n_puestos,
    "Number_of_inhabitants" = SUM_P_TOTAL,
    "Area_hectares" = area_ha
  )

# Convert to data frame
sub_watersheds_table <- as.data.frame(sub_watersheds_table)

# Remove geometry column
sub_watersheds_table <- sub_watersheds_table %>% select(-geometry)

# Relationship between number of people and number of puestos
population_model <- lm(SUM_P_TOTAL ~ n_puestos, data = sub_watersheds)

population_model_summary <- summary(population_model)
population_model_summary

# Excluding LA QUIACA (outlier analysis)
sub_watersheds2 <- sub_watersheds %>% 
  filter(Subcca.x != "YAVI-LA QUIACA")

population_model2 <- lm(SUM_P_TOTAL ~ n_puestos, data = sub_watersheds2)
summary(population_model2)

population_model_summary2 <- summary(population_model2)
r2_pop <- round(population_model_summary2$r.squared, 3)
p_value_pop <- 0.001#round(coef(population_model_summary2)[2, 4], 5)


# Regression plot (excluding outlier)
g2 <- sub_watersheds %>%
  filter(Subcca.x != "YAVI-LA QUIACA") %>%
  ggplot(sub_watersheds, mapping=aes(x = n_puestos, y = SUM_P_TOTAL)) +
  geom_point(color = "gray30", alpha = 0.7, size = 2.5) +
  geom_smooth(method = "lm", formula = y ~ x, color = "black", se = FALSE) +
  stat_poly_eq(
    aes(label = paste(
      after_stat(eq.label), "\n",
      after_stat(rr.label), "\n",
      "p-value:", format.pval(p_value_pop, digits = 3)
    )),
    formula = y ~ x, 
    parse = TRUE,
    size = 4,
    label.x = "left",
    label.y = "top"
  ) +
  annotate("text", x = 1280, y = 14500, label = paste0("R² ", r2_pop), hjust = 1.1, vjust = 2, size = 4) +
  annotate("text", x = 1690, y = 14300, label = "p < 0.0001", hjust = 1.1, vjust = 3.5, size = 4 , fontface = "italic")+
  labs(
    title = "",
    x = expression("Number of " * italic("puestos")),
    y = "Rural population\n at sub-watershed level"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "bold", size = 18),
    axis.text = element_text(color = "black", size = 14),
    plot.margin = unit(c(0.5, 0.5, 0.5, 2.5), "cm")
    # plot.margin = margin(10, 10, 10, 10)
  )

g2

# Join the plots
plot_grid(g1, g2, labels = c("a)", "b)"), ncol = 2, align = 'hv')

# Save the combined plot
ggsave("figures/Figure_4_regression_plots_livestock_population.png", width = 10, height = 4, dpi = 300)

##########################################
## 3) CENSUS DATA SUMMARY ###############
##########################################

# Stacked bar chart to show percentages of sheep, goats and llamas
census_values <- census_2018 %>% 
  select(ovinos, caprinos, llamas) %>% 
  pivot_longer(cols = everything(), names_to = "species", values_to = "count") %>% 
  group_by(species) %>% 
  summarise(count = sum(count, na.rm = TRUE)) %>% 
  mutate(percentage = count / sum(count) * 100)


census_values <- census_values %>% 
  rename()

census_values <- census_values %>%
  mutate(species = dplyr::recode(species,
                          "llamas" = "llamas",
                          "caprinos" = "goats",
                          "ovinos" = "sheep"))

# Create bar chart
ggplot(census_values, aes(x = species, y = percentage, fill = species)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = paste0(round(percentage, 1), "%"), vjust = -0.5)) +
  labs(title = "Percentage of species in livestock census",
       x = "Species",
       y = "Percentage (%)") +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.margin = margin(10, 10, 10, 10)
  )+
  scale_fill_manual(values = c("#D2B48C", "#A0522D", "#F0F0F0"))

ggsave("figures/FigureS1_Livestock_census.png", width = 8, height = 6, dpi = 300)


# Create stacked bar chart to show percentages of sheep, goats and llamas by department
census_data <- census_2018 %>%
  mutate(
    # Sum sheep, goats and llamas (if not pre-calculated)
    sheep_goat_llama = ovinos + caprinos + llamas,
    
    # Calculate percentages
    pct_sheep = (ovinos / sheep_goat_llama) * 100,
    pct_goats = (caprinos / sheep_goat_llama) * 100,
    pct_llamas = (llamas / sheep_goat_llama) * 100
  )

# Transform to long format for ggplot
census_long <- census_data %>%
  select(dpto, pct_sheep, pct_goats, pct_llamas) %>%
  pivot_longer(
    cols = -dpto,
    names_to = "livestock",
    values_to = "percentage"
  )

# Stacked bar chart
ggplot(census_long, aes(x = dpto, y = percentage, fill = livestock)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(
    values = c("pct_sheep" = "gray80", "pct_goats" = "tan", "pct_llamas" = "sienna"),
    labels = c("Sheep", "Goats", "Llamas")
  ) +
  labs(
    title = "Percentage distribution of sheep, goats and llamas by department",
    x = "Department",
    y = "Percentage (%)",
    fill = "Livestock"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Step 1: Group by province and sum sheep, goats and llamas
census_by_province <- census_data %>%
  group_by(provincia) %>%
  summarise(
    total_sheep = sum(ovinos, na.rm = TRUE),
    total_goats = sum(caprinos, na.rm = TRUE),
    total_llamas = sum(llamas, na.rm = TRUE),
    total_livestock = total_sheep + total_goats + total_llamas
  ) %>%
  mutate(
    pct_sheep = (total_sheep / total_livestock) * 100,
    pct_goats = (total_goats / total_livestock) * 100,
    pct_llamas = (total_llamas / total_livestock) * 100
  )

# View results
print(census_by_province)

# Transform to long format for ggplot
census_province_long <- census_by_province %>%
  select(provincia, pct_sheep, pct_goats, pct_llamas) %>%
  pivot_longer(
    cols = -provincia,
    names_to = "livestock",
    values_to = "percentage"
  )

# Stacked bar chart by province
ggplot(census_province_long, aes(x = provincia, y = percentage, fill = livestock)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(
    values = c("pct_sheep" = "gray80", "pct_goats" = "tan", "pct_llamas" = "sienna"),
    labels = c("Llamas", "Goats", "Sheep")
  ) +
  labs(
    title = "Percentage distribution of livestock by province",
    x = "Province",
    y = "Percentage (%)",
    fill = "Livestock type"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Create summary table
census_by_province %>%
  select(provincia, pct_sheep, pct_goats, pct_llamas) %>%
  mutate(across(where(is.numeric), ~ round(., 1))) %>%  # Round to 1 decimal
  kable(format = "pipe", align = "c", caption = "Percentages by province")

# Interactive data table
census_by_province %>%
  select(Province = provincia, 
         `Sheep (%)` = pct_sheep, 
         `Goats (%)` = pct_goats, 
         `Llamas (%)` = pct_llamas) %>%
  mutate(across(where(is.numeric), ~ round(., 1))) %>%
  datatable(rownames = FALSE,
            caption = htmltools::tags$caption(
              style = 'caption-side: top; text-align: center; color: #333; font-size: 16px;',
              'Percentage distribution of livestock species by province'),
            options = list(
              dom = 't',
              pageLength = nrow(.),
              initComplete = JS(
                "function(settings, json) {",
                "$(this.api().table().header()).css({'background-color': '#4F81BD', 'color': '#fff'});",
                "}")
            )) %>%
  formatStyle(columns = 1, fontWeight = 'bold') %>%
  formatStyle(columns = 2:4, textAlign = 'center')


##########################################
## 4) LIVESTOCK SHELTER DATA SUMMARY #####
##########################################
provincial_boundaries <- st_read("Provinces/provincia.shp")
# Fix invalid geometries
provincial_boundaries <- st_make_valid(provincial_boundaries)

# Ensure CRS compatibility
provincial_boundaries <- st_transform(provincial_boundaries, st_crs(puestos_filtered))

shelters_provinces <- st_join(puestos_filtered, provincial_boundaries, join = st_within) %>% 
  group_by(fna) %>% 
  summarise(n_shelter = n())

datatable(shelters_provinces)


# ===========================================================================
# END OF SCRIPT
# ============================================================================


