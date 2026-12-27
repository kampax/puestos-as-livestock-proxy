# =============================================================================
# 08_main_figures.R — Figuras 1, 3 y 4 del manuscrito principal (versión revisada)
#   Figura 1: área de estudio con gradiente altitudinal, provincias, subcuencas, mapa (Cono Sur) de ubicación,
#             barra de escala y norte (Specific Issue 4).
#   Figura 3: a) infraestructura pastoril mapeada (activa / inactiva; viviendas / corrales);
#             b) departamentos con el código de la Tabla 1.
#   Figura 4: a) densidad de infraestructura ACTIVA vs. densidad de ganado menor (CNA 2018, n = 11)
#             con IC 95 %, ecuación, R² y Q² LOOCV; b) densidad de infraestructura ACTIVA vs.
#             población rural (radios ≤ 500 hab., ponderación areal) por departamento recortado a la Puna (n = 11).
# Terminología: "mapped pastoral infrastructure" / "mapped infrastructure features".
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
dept <- readRDS(file.path(CACHE, "livestock_models.rds"))$dept
dep11 <- readRDS(file.path(CACHE, "population_models.rds"))$dep_main
t1 <- read.csv(file.path(TAB_MAIN, "Table_1_features_by_department.csv"), check.names = FALSE)

bb <- st_bbox(study_area); pad <- 15000
lims <- coord_sf(xlim = c(bb["xmin"] - pad, bb["xmax"] + pad), ylim = c(bb["ymin"] - pad, bb["ymax"] + pad),
                 expand = FALSE, datum = st_crs(4326))
prov_lab <- provinces |> st_make_valid() |> st_crop(st_bbox(study_area) + c(-pad, -pad, pad, pad))
scale_north <- list(annotation_scale(location = "bl", width_hint = .25, text_cex = .7),
                    annotation_north_arrow(location = "tr", height = unit(.9, "cm"), width = unit(.9, "cm"),
                                           style = north_arrow_fancy_orienteering(text_size = 7)))

# --- Figura 1 -------------------------------------------------------------------------
dem <- rast(file.path(CAPAS, "DEM", "DEM_30m.tif")) |> mask(vect(study_union))
dem_df <- as.data.frame(dem, xy = TRUE); names(dem_df)[3] <- "elev"
dem_df <- dem_df[dem_df$elev > 1000, ]   # descarta celdas de borde sin dato (0)
cat("Rango altitudinal:", range(dem_df$elev), "\n")
puna_prov <- st_intersection(prov_lab, study_union) |> st_point_on_surface()
arg <- provinces |> st_transform(4326) |> st_crop(xmin = -74, xmax = -53, ymin = -56, ymax = -21.7)
sa_ll <- st_transform(study_union, 4326)
cone <- rnaturalearth::ne_countries(scale = 50, continent = "South America", returnclass = "sf") |>
  filter(admin %in% c("Chile", "Bolivia", "Paraguay", "Uruguay", "Brazil", "Peru")) |> st_make_valid() |>
  st_crop(xmin = -76.5, xmax = -47, ymin = -56, ymax = -16)
cl <- data.frame(x = c(-64.5, -73.6, -64.5, -58.3, -55.8, -51), y = c(-37, -31, -18.2, -23, -32.8, -23),
                 l = c("Argentina", "Chile", "Bolivia", "Paraguay", "Uruguay", "Brazil"), a = c(0, 90, 0, 0, 0, 0))
inset <- ggplot() + geom_sf(data = cone, fill = "grey97", colour = "grey45", linewidth = .2) +
  geom_sf(data = arg, fill = "grey85", colour = "grey65", linewidth = .1) +
  geom_text(data = cl, aes(x, y, label = l, angle = a), size = 1.7) +
  coord_sf(xlim = c(-76.5, -47), ylim = c(-56, -16), expand = FALSE) +
  geom_sf(data = sa_ll, fill = "#d7301f", colour = NA) + theme_void() +
  theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = .6, linetype = 1), panel.background = element_rect(fill = "aliceblue", colour = NA), plot.background = element_rect(fill = "white", colour = NA))
f1 <- ggplot() +
  geom_sf(data = prov_lab, fill = "grey97", colour = "grey55", linewidth = .3) +
  geom_raster(data = dem_df, aes(x, y, fill = elev)) +
  geom_sf(data = subwatersheds, aes(colour = "Sub-watersheds (n = 32)"), fill = NA, linewidth = .3, key_glyph = "path") +
  geom_sf(data = prov_lab, fill = NA, colour = "grey20", linewidth = .35, linetype = "22") +
  geom_sf(data = study_area, fill = NA, colour = "black", linewidth = .5) +
  scale_colour_manual(values = "#08519c", name = NULL) +
  geom_sf_label(data = puna_prov, aes(label = nam), size = 2.8, fontface = "italic", label.size = 0, fill = alpha("white", .7)) +
  scale_fill_gradientn(colours = hcl.colors(12, "Terrain 2"), name = "Elevation\n(m a.s.l.)") +
  scale_north + lims + labs(x = NULL, y = NULL) + theme_bw(9)
f1 <- f1 + inset_element(inset, left = .0, bottom = .62, right = .3, top = 1, align_to = "panel")
save_fig(f1, file.path(FIG_MAIN, "Figure_1_study_area"), 6.5, 9)

# --- Figura 3 -------------------------------------------------------------------------
pz <- puestos |> mutate(cls = factor(paste(status, tolower(structure_type)),
  levels = c("Active corral", "Inactive corral", "Active dwelling", "Inactive dwelling")))
f3a <- ggplot() + geom_sf(data = prov_lab, fill = "grey97", colour = "grey55", linewidth = .3) +
  geom_sf(data = study_area, fill = "white", colour = "black", linewidth = .4) +
  geom_sf(data = pz |> arrange(desc(structure_type)), aes(colour = cls, shape = cls, size = cls), alpha = .7) +
  scale_colour_manual(values = c("#1b7837", "#bf812d", "#08306b", "#b2182b"), name = NULL) +
  scale_shape_manual(values = c(16, 16, 17, 17), name = NULL) + scale_size_manual(values = c(.25, .25, .7, .7), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  scale_north + lims + labs(title = sprintf("a) Mapped pastoral infrastructure (n = %s)", fmt_n(nrow(pz))), x = NULL, y = NULL) +
  theme_bw(9) + theme(legend.position = c(.2, .12), legend.background = element_rect(fill = alpha("white", .8)))
# Códigos: emparejar sin asterisco ni tildes
norm <- function(x) toupper(iconv(gsub("\\*", "", x), to = "ASCII//TRANSLIT"))
dcode <- departments |> mutate(key = norm(FNA)) |>
  left_join(t1 |> transmute(key = norm(Department), Code), by = "key") |> filter(!is.na(Code))
cent <- suppressWarnings(st_point_on_surface(st_intersection(dcode, study_union)))
f3b <- ggplot() + geom_sf(data = prov_lab, fill = "grey97", colour = "grey55", linewidth = .3) +
  geom_sf(data = st_intersection(dcode, study_union), aes(fill = Code <= 11), colour = "grey30", linewidth = .25) +
  geom_sf(data = study_area, fill = NA, colour = "black", linewidth = .4) +
  geom_sf_label(data = cent, aes(label = Code), size = 2.6, label.padding = unit(.1, "lines")) +
  scale_fill_manual(values = c(`TRUE` = "#c6dbef", `FALSE` = "grey85"),
                    labels = c(`TRUE` = "Used in census analysis (n = 11)", `FALSE` = "Partially in Puna (excluded)"), name = NULL) +
  scale_north + lims + labs(title = "b) Departments (codes as in Table 1)", x = NULL, y = NULL) +
  theme_bw(9) + theme(legend.position = c(.25, .08), legend.background = element_rect(fill = alpha("white", .8)))
save_fig(f3a + f3b, file.path(FIG_MAIN, "Figure_3_mapped_infrastructure_departments"), 11, 8.5)

# --- Figura 4 -------------------------------------------------------------------------
q2 <- function(d, f) { m <- lm(f, d); y <- model.response(model.frame(f, d))
  pr <- sapply(seq_len(nrow(d)), function(i) predict(lm(f, d[-i, ]), d[i, , drop = FALSE]))
  1 - sum((y - pr)^2) / sum((y - mean(y))^2) }
dept <- dept |> mutate(feat_km2 = n_active / area_km2)
ma <- lm(livestock_km2 ~ feat_km2, dept)
lab_a <- sprintf("y = %.2f + %.2f x\nR² = %.3f, p < 0.0001\nQ² (LOOCV) = %.3f\nn = 11 departments",
                 coef(ma)[1], coef(ma)[2], summary(ma)$r.squared, q2(dept, livestock_km2 ~ feat_km2))
f4a <- ggplot(dept, aes(feat_km2, livestock_km2)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey80") +
  geom_point(size = 2.5, colour = "#1d3557") +
  ggrepel::geom_text_repel(aes(label = tools::toTitleCase(tolower(FNA))), size = 2.6, min.segment.length = 0, seed = 1, box.padding = .4) +
  annotate("text", x = -Inf, y = Inf, hjust = -.05, vjust = 1.15, size = 3, label = lab_a) +
  labs(title = "a) Small livestock (CNA 2018)", x = expression("Active mapped infrastructure features km"^-2),
       y = expression("Sheep + goats + llamas (heads km"^-2*")")) + theme_classic(10)
mb <- lm(pop_km2 ~ feat_km2, dep11); mbc <- lm(pop ~ n_all, dep11)
lab_b <- sprintf("y = %.2f + %.2f x\nR² = %.3f, p = %.4f\nQ² (LOOCV) = %.3f\nn = 11 departments",
                 coef(mb)[1], coef(mb)[2], summary(mb)$r.squared, coef(summary(mb))[2, 4], q2(dep11, pop_km2 ~ feat_km2))
f4b <- ggplot(dep11, aes(feat_km2, pop_km2)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey80") +
  geom_point(size = 2.5, colour = "#6a51a3") +
  ggrepel::geom_text_repel(aes(label = tools::toTitleCase(tolower(FNA))), size = 2.6, min.segment.length = 0, seed = 1, box.padding = .4) +
  annotate("text", x = -Inf, y = Inf, hjust = -.05, vjust = 1.15, size = 3, label = lab_b) +
  labs(title = "b) Rural population (Census 2022, radios ≤ 500 inh.)", x = expression("Active mapped infrastructure features km"^-2),
       y = expression("Rural inhabitants km"^-2)) + theme_classic(10)
save_fig(f4a + f4b, file.path(FIG_MAIN, "Figure_4_regressions"), 11, 4.8)
cat("Fig 4 a:", lab_a, "\nFig 4 b:", lab_b, "\n")
