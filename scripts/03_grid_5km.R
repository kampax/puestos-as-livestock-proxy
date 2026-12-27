# =============================================================================
# 03_grid_5km.R — Agregación a grilla de 5 × 5 km y Figura 5
#   Grilla regular de 5 km en WGS 84 / UTM 19S anclada en 400 000 m E y
#   7 590 000 m N (misma grilla que el ráster histórico Ganado_estimado_5km.tif).
#   Salidas (Grid_5km):
#     features_count_5km.tif      estructuras (cat. 1–4) por celda de 25 km²
#     features_active_5km.tif     estructuras con indicios de uso por celda
#     features_density_5km.tif    estructuras activas km⁻² (recuento / 25)
#     livestock_heads_km2_5km.tif aproximación de ganado menor (cabezas km⁻²)
#     livestock_heads_cell_5km.tif idem, cabezas por celda de 25 km²
#   La aproximación aplica el modelo departamental de densidades (Tabla S6,
#   Density | All | Active: cabezas km⁻² = a + b · estructuras activas km⁻²) a cada
#   celda con ≥ 1 estructura activa; celdas sin estructuras activas = 0.
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
mods <- readRDS(file.path(CACHE, "livestock_models.rds"))
s3 <- mods$s3; dept <- mods$dept
md <- s3[s3$Model == "Density | All | Active", ]
mc <- s3[s3$Model == "Counts | All | Active", ]
a <- md$Intercept; b <- md$Slope

OUT <- file.path(CAPAS, "Grid_5km"); dir.create(OUT, FALSE)
tmpl <- rast(xmin = 400000, xmax = 910000, ymin = 6690000, ymax = 7590000, res = 5000,
             crs = paste0("EPSG:", TARGET_CRS))
mask5 <- rasterize(vect(study_area), tmpl, field = 1, touches = TRUE)
r_cnt <- rasterize(vect(puestos), tmpl, fun = "count", background = 0) |> mask(mask5)
r_act <- rasterize(vect(puestos |> filter(status == "Active")), tmpl, fun = "count", background = 0) |> mask(mask5)
r_den <- r_act / 25
r_heads_km2 <- ifel(r_act > 0, a + b * r_den, 0)
r_heads_cell <- r_heads_km2 * 25
# Variante histórica (solo pendiente de conteos, sin intercepto en celdas) para comparación
r_heads_hist <- r_act * mc$Slope

names(r_cnt) <- "features_per_cell"; names(r_act) <- "active_features_per_cell"
names(r_den) <- "active_features_km2"; names(r_heads_km2) <- "heads_km2"; names(r_heads_cell) <- "heads_cell"
writeRaster(r_cnt, file.path(OUT, "features_count_5km.tif"), overwrite = TRUE, datatype = "INT4S")
writeRaster(r_act, file.path(OUT, "features_active_5km.tif"), overwrite = TRUE, datatype = "INT4S")
writeRaster(r_den, file.path(OUT, "features_density_5km.tif"), overwrite = TRUE)
writeRaster(r_heads_km2, file.path(OUT, "livestock_heads_km2_5km.tif"), overwrite = TRUE)
writeRaster(r_heads_cell, file.path(OUT, "livestock_heads_cell_5km.tif"), overwrite = TRUE)

# --- Estadísticas de la grilla y conservación de totales -------------------------
v <- values(r_act, na.rm = TRUE)
d11 <- departments |> filter(FNA %in% dept$FNA)
z <- exact_extract(c(r_heads_cell, r_heads_hist, r_act), d11, "sum", progress = FALSE)
names(z) <- c("heads_density_model", "heads_count_slope_only", "active_features")
mass <- bind_cols(FNA = d11$FNA, z) |>
  left_join(dept |> select(FNA, sheep_goat_llama, area_km2, pct_in_puna), by = "FNA")
grid_stats <- tibble(
  metric = c("cells inside study area", "cells with >= 1 active feature", "pct cells empty",
             "median active features per occupied cell", "max active features per cell",
             "p95 heads km-2 (occupied)", "max heads km-2",
             "sum heads, 11 census depts (density model)", "sum heads, 11 depts (count slope only)",
             "census 2018 small livestock, 11 depts", "sum heads whole Puna (density model)",
             "density model intercept a", "density model slope b"),
  value = c(length(v), sum(v > 0), 100 * mean(v == 0), median(v[v > 0]), max(v),
            quantile(values(r_heads_km2, na.rm = TRUE)[v > 0], .95), max(values(r_heads_km2, na.rm = TRUE)),
            sum(mass$heads_density_model), sum(mass$heads_count_slope_only), sum(mass$sheep_goat_llama),
            global(r_heads_cell, "sum", na.rm = TRUE)[[1]], a, b))
write.csv(grid_stats, file.path(TAB_SUP, "grid_5km_summary.csv"), row.names = FALSE)
write.csv(mass, file.path(TAB_SUP, "grid_5km_mass_check_11depts.csv"), row.names = FALSE)
print(grid_stats, n = 30); print(mass)

# --- Figura 5 ---------------------------------------------------------------------
prov_crop <- st_crop(provinces, st_bbox(study_area) + c(-60000, -60000, 60000, 60000))
dep_lines <- st_intersection(st_boundary(departments), study_union)
bb <- st_bbox(study_area)
df <- as.data.frame(c(r_act, r_heads_km2), xy = TRUE) |> filter(active_features_per_cell > 0)
br_cnt <- c(0, 1, 5, 10, 25, 50, 100, Inf)
df$cnt_cl <- cut(df$active_features_per_cell, br_cnt, right = TRUE,
                 labels = c("1", "2–5", "6–10", "11–25", "26–50", "51–100", "> 100"))
br_h <- c(0, 2.5, 5, 10, 20, 40, 80, Inf)
df$h_cl <- cut(df$heads_km2, br_h, labels = c("< 2.5", "2.5–5", "5–10", "10–20", "20–40", "40–80", "> 80"))

base_map <- function(title) {
  list(geom_sf(data = prov_crop, fill = "grey97", colour = "grey70", linewidth = .3),
       geom_sf(data = study_area, fill = "white", colour = NA),
       geom_sf_text(data = st_point_on_surface(prov_crop), aes(label = nam), size = 2.6,
                    colour = "grey45", fontface = "italic", check_overlap = TRUE),
       labs(title = title, x = NULL, y = NULL))
}
finish <- function(p) p +
  geom_sf(data = dep_lines, colour = "grey55", linewidth = .2) +
  geom_sf(data = study_area, fill = NA, colour = "black", linewidth = .5) +
  annotation_scale(location = "bl", width_hint = .3, text_cex = .7, pad_y = unit(.3, "cm")) +
  annotation_north_arrow(location = "tr", height = unit(.9, "cm"), width = unit(.7, "cm"),
                         style = north_arrow_orienteering(text_size = 7)) +
  coord_sf(xlim = c(bb["xmin"] - 20000, bb["xmax"] + 20000), ylim = c(bb["ymin"] - 15000, bb["ymax"] + 15000),
           expand = FALSE, crs = TARGET_CRS, datum = 4326) +
  theme_bw(10) + theme(panel.grid = element_line(colour = "grey92", linewidth = .2),
                       legend.position = "inside", legend.position.inside = c(.98, .02),
                       legend.justification = c(1, 0), legend.background = element_rect(fill = alpha("white", .85)),
                       legend.key.size = unit(.38, "cm"), plot.title = element_text(face = "bold", size = 10.5),
                       axis.text = element_text(size = 7))

p_a <- finish(ggplot() + base_map("a) Active mapped infrastructure features") +
  geom_tile(data = df, aes(x, y, fill = cnt_cl), width = 5000, height = 5000) +
  scale_fill_viridis_d(option = "mako", direction = -1, name = expression("Active features per 25 km"^2*" cell")))
p_b <- finish(ggplot() + base_map("b) Estimated small-livestock density") +
  geom_tile(data = df, aes(x, y, fill = h_cl), width = 5000, height = 5000) +
  scale_fill_brewer(palette = "YlOrRd", name = expression("Heads km"^-2)))
fig5 <- p_a + p_b
save_fig(fig5, file.path(FIG_MAIN, "Figure_5_livestock_5km"), 10.5, 8.2)
message("Figura 5 guardada")
