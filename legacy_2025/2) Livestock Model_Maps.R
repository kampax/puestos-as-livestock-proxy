# ==============================================================================
# SPATIAL MAPPING AND VISUALIZATION OF LIVESTOCK DATA IN THE ARGENTINE PUNA
# ==============================================================================
#
# Article: Mapping livestock settlements in the Argentine Puna: a way to obtain quality spatialized data on livestock use
# Author: Carlos Javier Navarro
# Created: 2024
# Last Modified: 2025-12-03
#
# DESCRIPTION:
# This script creates spatial maps and visualizations for the Argentine Puna
# livestock analysis. It generates:
# 1) Study area map with livestock shelter locations
# 2) Spatial distribution map of estimated livestock based on linear models
# 3) Inset maps showing regional context
#
# INPUTS:
# - provincia.shp: Provincial boundary shapefile
# - StudyArea_edited.shp: Study area boundaries
# - Maps_of_corrals_and_cattlepuestos_in_the_ArgentinePuna_EPSG32719.shp: Livestock shelter locations
# - Ganado_estimado_5km.tif: Raster of estimated livestock distribution
# - Subcuencas_Puna_Argentina_32719.shp: Sub-watershed boundaries
# - Argentina.shp: Country boundaries
# - PROVINCIAS.shp: Province boundaries
#
# OUTPUTS:
# - figures/Study_Area.jpg: Study area map with ranch locations
# - figures/Spatial_lineal_model: Spatial distribution of estimated livestock
# ==============================================================================

# Load required libraries
library(sf)             # Spatial data handling
library(ggplot2)        # Data visualization
library(ggspatial)      # Cartographic elements (scale bars, north arrows)
library(terra)          # Raster data handling
library(cowplot)        # Plot composition and layout
library(rnaturalearth)  # Base map data
library(tidyverse)      # Data manipulation
library(tidyterra)      # Integrate terra with tidyverse
library(stars)          # Handling raster data in ggplot2
#########################
## STUDY AREA MAPS
#########################

# Read provincial boundary layers
provincial_boundaries <- st_read("Provinces/provincia.shp")

# Read departmental boundary layers
departments <- st_read("Departaments/departamentos_puna_32719.shp")

# Create mapping table for department codes
mapa_departamentos <- data.frame(
  FNA = c("ANTOFAGASTA DE LA SIERRA", "COCHINOCA", "HUMAHUACA", "RINCONADA",
          "SANTA CATALINA", "SUSQUES", "TUMBAYA", "YAVI", "LA POMA",
          "LOS ANDES", "ROSARIO DE LERMA", "SANTA MARIA", "BELEN", "TINOGASTA", "IRUYA", "TILCARA",
          "SAN CARLOS", "CACHI", "MOLINOS", "ORAN", "CAFAYATE"),
  ValorNumerico = 1:21 # Asigna los valores del 1 al 11 en este orden
)

# Add number to the remaining departments
todos_los_fna <- c(
  "CACHI", "MOLINOS", "SAN CARLOS", "SANTA MARIA", "GENERAL LAMADRID",
  "VINCHINA", "BELEN", "ANTOFAGASTA DE LA SIERRA", "IGLESIA",
  "CORONEL FELIPE VARELA", "CAFAYATE", "CHILECITO", "FAMATINA",
  "TINOGASTA", "SANTA VICTORIA", "ROSARIO DE LERMA", "HUMAHUACA",
  "YAVI", "SANTA CATALINA", "SUSQUES", "IRUYA", "LOS ANDES",
  "ORAN", "TILCARA", "COCHINOCA", "TUMBAYA", "RINCONADA",
  "LA POMA", "TAFI DEL VALLE"
)

# identify missing departments in the mapping table
departamentos_faltantes <- setdiff(todos_los_fna, mapa_departamentos$FNA)

# Order the missing departments as per 'todos_los_fna'
faltantes_ordenados <- todos_los_fna[todos_los_fna %in% departamentos_faltantes]

# Create a data frame for the missing departments with sequential numbers
df_faltantes <- data.frame(
  FNA = faltantes_ordenados,
  ValorNumerico = 22:(21 + length(faltantes_ordenados))
)

# Join the original and missing departments mapping tables
mapa_final <- bind_rows(mapa_departamentos, df_faltantes)

# Join the mapping table with the departments spatial data
departments <- departments %>%
  left_join(mapa_final, by = "FNA")

# Calculate centroids for department labels
departments_centroids <- departments %>%
  st_centroid() %>%
  mutate(
    ValorNumerico = ifelse(is.na(ValorNumerico), "", as.character(ValorNumerico)) 
  )

# Load study area layers
study_area <- st_read("Study area/StudyArea_edited.shp")

## Read ranch data
puestos <- st_read("Puestos Database/Maps_of_corrals_and_cattleRanches_in_the_ArgentinePuna_REVISADO_EPSG32719.shp")

# Filter only puestos and corrals (active and inactive)
puestos_filtered <- puestos %>% filter(category < 5)

# Download base map (optional)
world <- ne_countries(scale = "medium", returnclass = "sf")

# Convert provincial_boundaries to data.frame
provincial_boundaries_df <- as.data.frame(provincial_boundaries)

# Fix invalid geometries
provincial_boundaries <- st_make_valid(provincial_boundaries)

# Calculate centroids
provincial_centroids <- st_centroid(provincial_boundaries)

# Extract centroid coordinates and create data.frame
provincial_boundaries_df <- as.data.frame(st_coordinates(provincial_centroids))
provincial_boundaries_df$nam <- provincial_boundaries$nam  # Change 'nam' to the column containing names

## Label positions adjustment
provincial_boundaries_df2 <- provincial_boundaries_df %>%
  mutate(
    # Adjust Jujuy
    X = ifelse(nam == "Jujuy", X + 0.6, X),   # Move Jujuy east
    Y = ifelse(nam == "Jujuy", Y - 0.4, Y),   # Move Jujuy south
    
    # Adjust Salta
    Y = ifelse(nam == "Salta", Y - 0.7, Y),   # Move Salta south
    
    # Adjust Catamarca
    X = ifelse(nam == "Catamarca", X + 0.45, X),  # Move Catamarca east
    Y = ifelse(nam == "Catamarca", Y - 0.2, Y),   # Move Catamarca south
    
    # Adjust Santiago del Estero
    X = ifelse(nam == "Santiago del Estero", X + 0.8, X)  # Move Santiago del Estero east
  )

# Create the main map
main_map <- 
  ggplot() +
  geom_sf(data = provincial_boundaries, fill = NA, color = "gray10") +
  # Study area
  geom_sf(data = study_area, fill = NA, color = "black", linewidth = 1.1) +
  
  # Specific layers
  geom_sf(data = puestos, fill = "grey10", color = "grey10", alpha = 0.9) +
  
  # Province names
  # Province labels
  geom_text(data = provincial_boundaries_df2, aes(x = X, y = Y, label = nam), 
            size = 3, color = "black", fontface = "bold") +
  # Country names
  geom_sf_text(data = world, aes(label = admin), 
               size = 3, color = "darkred", fontface = "italic") +
  # Scale and north arrow
  annotation_scale(location = "br", width_hint = 0.3) +
  annotation_north_arrow(location = "br", which_north = "true", 
                         style = north_arrow_fancy_orienteering) +
  
  # Map configuration
  # coord_sf(expand = FALSE) +  # Avoid unnecessary spaces
  coord_sf(xlim = c(-70, -64), ylim = c(-30, -20)) +
  
  labs(title = "Study area",
       subtitle = expression("Location of " * italic("puestos") * " in the Argentine Puna"),
       x = "Longitude", y = "Latitude") +
  theme_minimal() +
  theme(
    axis.title = element_blank(), # No axis titles
    panel.border = element_rect(color = "black", fill = NA, size = 1), # Black border
    # panel.grid = element_line(color = "gray80", linetype = "dashed"),  # Optional: grid lines
    axis.ticks = element_line(color = "black", size = 0.5), # Axis ticks
    axis.ticks.length = unit(0.2, "cm"), # Tick length
    axis.text = element_text(size = 8), # Coordinate text size
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 12), # X-axis label size
    axis.text.y = element_text(size = 12)  # Y-axis label size
  )

# print(main_map)

# Read additional data for inset map
study_area_inset <- st_read("Study area/StudyArea_edited.shp")
provinces_inset <- st_read("Provinces/PROVINCIAS.shp")

# Create the inset map
inset_map <- ggplot() +
  geom_sf(data = world, fill = "white", color = "black", linewidth = 0.5) +       # Country map in gray
  geom_sf(data = study_area_inset, fill = "grey50", color = "grey10", size = 0.5) + 
  coord_sf(
    xlim = c(-77, -43), # Adjust longitude limits (west to east)
    ylim = c(-58, -13)  # Adjust latitude limits (south to north)
  ) +
  theme_void() +                                                # Empty theme to show only the map
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 0.9) # Border around inset
  )

# print(inset_map)

# Combine plots with cowplot
final_map <- ggdraw() +
  draw_plot(main_map) +
  draw_plot(inset_map, x = 0.109, y = 0.678, width = 0.50, height = 0.25) # Adjust inset position and size original  x = 0.143, y = 0.678,

# print(final_map)
# ggsave("figures/Study_Area.jpg", dpi = 300, width = 10, height = 8)

# Create the main map
main_map2 <- 
  ggplot() +
  #departments
  geom_sf(data = departments, fill= NA, color = "darkgreen", alpha = 0.9, linewidth = 1.1) +
  
  geom_sf(data = provincial_boundaries, fill = NA, color = "gray10") +
  # Study area
  geom_sf(data = study_area, fill = NA, color = "black", linewidth = 1.1) +
  # Country names
  geom_sf_text(data = world, aes(label = admin), 
               size = 3, color = "darkred", fontface = "italic") +
  # Etiquetas de departamentos con buffer/fondo suave (geom_label)
  geom_label(data = departments_centroids,
             aes(label = ValorNumerico, geometry = geometry),
             stat = "sf_coordinates", # Necesario para usar geom_label con datos sf
             color = "black", # Color del texto
             size = 3.5,
             fontface = "bold",
             fill = "white", 
             label.size = 0.2, 
             label.padding = unit(0.1, "lines"), 
             label.r = unit(0.15, "lines") 
  ) +
  # Scale and north arrow
  annotation_scale(location = "br", width_hint = 0.3) +
  annotation_north_arrow(location = "br", which_north = "true", 
                         style = north_arrow_fancy_orienteering) +
  
  # Map configuration
  # coord_sf(expand = FALSE) +  # Avoid unnecessary spaces
  coord_sf(xlim = c(-70, -64), ylim = c(-30, -20)) +
  
  labs(title = "",
       subtitle = "Puna administrative units",
       x = "Longitude", y = "Latitude") +
  theme_minimal() +
  theme(
    axis.title = element_blank(), # No axis titles
    panel.border = element_rect(color = "black", fill = NA, size = 1), # Black border
    axis.ticks = element_line(color = "black", size = 0.5), # Axis ticks
    axis.ticks.length = unit(0.2, "cm"), # Tick length
    axis.text = element_text(size = 8), # Coordinate text size
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 12), # X-axis label size
    axis.text.y = element_text(size = 12)  # Y-axis label size
  )

print(main_map2)

# Combine both maps side by side
plot_grid( final_map, main_map2, labels = c("a)", "b)", ncol = 2))

# Save the combined figure
ggsave("figures/Figure_3_Puestos_and_Departments.jpg", width = 15, height = 8, dpi = 300)

##=============================================================================
# DIGITAL ELEVATION MODEL (DEM) MAP
#==============================================================================

# Load DEM raster and sub-watershed shapefile
sub_watersheds <- st_read("Subwatersheds/Subcuencas_Puna_Argentina_32719.shp")
DEM_raster <- rast("DEM/DEM_30m.tif")

# Filter provincial boundaries for relevant provinces 
provincial_boundaries_v2 <- provincial_boundaries %>%
  filter(nam %in% c("Jujuy", "Salta", "Catamarca", "Santiago del Estero", 
                     "La Rioja", "San Juan"
                    ))

# Verify and match CRS
crs(provincial_boundaries)

# Reproject layers to match CRS
DEM_raster <- project(DEM_raster, crs(sub_watersheds))
provincial_boundaries_v2 <- st_transform(provincial_boundaries_v2, crs = st_crs(sub_watersheds))

# Clip and mask DEM to sub-watersheds
DEM_raster <- crop(DEM_raster, sub_watersheds)
DEM_raster <- mask(DEM_raster, sub_watersheds)
# Convert DEM raster to stars object for ggplot2
DEM_stars <- st_as_stars(DEM_raster)

# Create inset map
main_map <- ggplot() +
  geom_stars(data = DEM_stars, alpha = 0.7) +
scale_fill_gradientn(colours = terrain.colors(100), name = "Elevation\n (msnm)", , limits = c(3000, 5300), oob = scales::squish, na.value = "white") +
  # Provincias
  geom_sf(data = provincial_boundaries_v2, fill = NA, color = "darkblue", linewidth =1.01)+
  geom_sf(data = sub_watersheds, fill = NA, aes(color = "Sub-watersheds boundaries"), linewidth = 1.05) +
  # Scale and narrow
  annotation_scale(location = "br", width_hint = 0.3) +
  annotation_north_arrow(location = "br", which_north = "true", 
                         style = north_arrow_fancy_orienteering) +
  labs(title = "Study area",
       x = "Longitude", y = "Latitude") +
  theme_minimal()+
  theme(
    axis.title = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_line(color = "black", size = 0.5),
    axis.ticks.length = unit(0.2, "cm"),
    axis.text = element_text(size = 8),
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )+
  theme(
    # legend.position = c(0.75, 0.35),
        legend.background = element_rect(fill = alpha("white", 1), color = "black"),
        legend.key.height = unit(0.8, "cm"),
        legend.key.width = unit(0.4, "cm"),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12, face = "bold"))+
  scale_color_manual(name = NULL, values = c("Sub-watersheds boundaries" = "black"))+
  guides(fill = guide_colorbar(order = 1), 
         color = guide_legend(
           title.position = "top", 
           override.aes = list(linewidth = 1.05, color = "black", fill = NA)
         )
  )


print(main_map)

final_map <- ggdraw() +
  draw_plot(main_map) +
  draw_plot(inset_map, x = 0.0258, y = 0.695, width = 0.50, height = 0.25) # Adjust inset position and size

# Show the map
print(final_map)

# Save the map
ggsave("figures/Figure_1_Study_Area_DEM.jpg", dpi = 300, width = 8, height = 6)


#########################
## LINEAR MODEL MAPS 
#########################

# Create map of calculated linear models

linear_model_raster <- rast('Livestock estimated/Ganado_estimado_5km.tif')
argentina <- st_read("Study area/Argentina.shp")

crs(linear_model_raster)
crs(linear_model_raster) <- "+proj=utm +zone=19 +south +datum=WGS84"


# Convertir el raster a un formato compatible con ggplot2
model_df <- as.data.frame(linear_model_raster, xy = TRUE)  # Convertir a dataframe
names(model_df)[3] <- "value"  # Renombrar la columna con valores

model_df$value[model_df$value == 0] <- NA  # Evitar problemas con log(0)


map <- ggplot() +
  geom_raster(data = model_df, aes(x = x, y = y, fill = value)) +  # Cargar raster
  geom_sf(data = sub_watersheds, fill = NA, color = NA, linewidth = 1.1) +
  # geom_sf(data = Argentina, fill = NA, color = black, linewidth = 1.1) +
  scale_fill_viridis_c(option = "viridis", name = "Estimated livestock", 
                       limits = c(0, 1000), oob = scales::squish ) +  
  annotation_scale(location = "br", width_hint = 0.5) +  # Scale bar
  annotation_north_arrow(location = "br", which_north = "true", 
                         style = north_arrow_fancy_orienteering(),
                         pad_y = unit(0.5, "cm")) +  # North arrow
  theme_minimal() +  
  theme(
    axis.title = element_blank(), 
    panel.border = element_rect(color = "black", fill = NA, size = 1), 
    axis.ticks = element_line(color = "black", size = 0.5),
    axis.ticks.length = unit(0.2, "cm"), 
    axis.text = element_text(size = 8), 
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 12), 
    axis.text.y = element_text(size = 12),  
    legend.title = element_text(size = 14, face = "bold"), 
    legend.text = element_text(size = 12) 
  )+

  labs(title = "Map of estimated livestock", 
       subtitle = expression("Based on the lineal model between " * italic("puestos") * " and livestock census data"),
       x = "Longitude", y = "Latitude")  # Títulos

# Show the map
print(map)

# Save the map
ggsave("figures/Figure_5_Spatial_lineal_model.png", dpi = 300, width = 10, height = 8)

# ==============================================================================
# END OF SCRIPT
# ==============================================================================
