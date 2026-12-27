# =============================================================================
# 04_population.R — Infraestructura mapeada y población rural (Censo 2022)
#   Tabla S4 : subcuencas (n = 32) y departamentos; centroide vs. intersección
#              ponderada por área; umbrales ≤ 500 / 1000 / 2000 hab.; conteos y
#              densidades; control por superficie; diagnósticos.
#   Figura S4: población total vs. estructuras a escala departamental (n = 11).
#   Figura S3: radios censales usados (≤ 500 hab.) y su agregación a subcuencas.
#   Panel c: regresión por subcuenca. Datos del panel b de la Figura 4 (cache).
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
dept <- readRDS(file.path(CACHE, "livestock_models.rds"))$dept

radios <- census_radios |> mutate(rid = row_number(), r_area = as.numeric(st_area(geometry)))
cent <- st_centroid(radios)

pop_units <- function(units, id, thr, method) {
  r <- if (is.finite(thr)) radios |> filter(P_TOTAL <= thr) else radios
  if (method == "Centroid") {
    st_join(cent |> filter(rid %in% r$rid), units |> select(all_of(id)), join = st_within) |>
      st_drop_geometry() |> filter(!is.na(.data[[id]])) |>
      group_by(.data[[id]]) |> summarise(pop = sum(P_TOTAL), .groups = "drop")
  } else {
    st_intersection(r |> select(P_TOTAL, r_area), units |> select(all_of(id))) |>
      mutate(w = pmin(as.numeric(st_area(geometry)) / r_area, 1), pop = P_TOTAL * w) |>
      st_drop_geometry() |> group_by(.data[[id]]) |> summarise(pop = sum(pop), .groups = "drop")
  }
}

# Unidades: subcuencas (32) y los 11 departamentos recortados a la Puna
sub_u <- subwatersheds |> select(Subcca, area_km2)
dep_u <- st_intersection(departments |> filter(FNA %in% dept$FNA) |> select(FNA), study_union) |>
  mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)
cnt_sub <- count_by_polygon(puestos, sub_u, "Subcca") |> select(Subcca, n_all)
cnt_dep <- count_by_polygon(puestos, dep_u, "FNA") |> select(FNA, n_all, n_active)
# Departamento completo: población ponderada de los radios que intersectan la Puna y superficie total
dep_full <- departments |> filter(FNA %in% dept$FNA) |> select(FNA, area_km2)
cnt_full <- count_by_polygon(puestos, dep_full, "FNA") |> select(FNA, n_all)

# active = TRUE: solo estructuras activas (corrales y viviendas con señales visibles de uso; Figura 4b)
fit_set <- function(scale, method, thr, excl_lq = FALSE, active = FALSE) {
  if (scale == "Sub-watersheds") {
    d <- sub_u |> st_drop_geometry() |> left_join(cnt_sub, by = "Subcca") |>
      left_join(pop_units(sub_u, "Subcca", thr, method), by = "Subcca")
    if (excl_lq) d <- d |> filter(Subcca != "YAVI-LA QUIACA")
  } else if (grepl("whole", scale)) {
    d <- dep_full |> st_drop_geometry() |> left_join(cnt_full, by = "FNA") |>
      left_join(pop_units(dep_full, "FNA", thr, method), by = "FNA")
  } else {
    d <- dep_u |> st_drop_geometry() |> left_join(cnt_dep, by = "FNA") |>
      left_join(pop_units(dep_u, "FNA", thr, method), by = "FNA")
    if (active) d <- d |> mutate(n_all = n_active)
  }
  d <- d |> mutate(n_all = tidyr::replace_na(n_all, 0), pop = tidyr::replace_na(pop, 0),
                   feat_km2 = n_all / area_km2, pop_km2 = pop / area_km2)
  mc <- lm(pop ~ n_all, d); md <- lm(pop_km2 ~ feat_km2, d); ma <- lm(pop ~ n_all + area_km2, d)
  tibble(Scale = scale, Structures = ifelse(active, "Active", "All"), Assignment = method,
         Threshold = ifelse(is.finite(thr), paste0("<= ", thr, " inh."), "All tracts"),
         Units = ifelse(excl_lq, "excl. Yavi–La Quiaca", "all"), n = nrow(d),
         R2_counts = summary(mc)$r.squared, p_counts = coef(summary(mc))[2, 4],
         R2_density = summary(md)$r.squared, p_density = coef(summary(md))[2, 4],
         slope_density = coef(md)[2],
         R2_area_adj = summary(ma)$r.squared, p_area = coef(summary(ma))["area_km2", 4],
         SW_W = unname(shapiro.test(residuals(mc))$statistic), SW_p = shapiro.test(residuals(mc))$p.value,
         BP = unname(bptest(mc)$statistic), BP_p = bptest(mc)$p.value,
         DW = durbinWatsonTest(mc)$dw, DW_p = durbinWatsonTest(mc, reps = 2000)$p,
         data = list(d))
}
set.seed(SEED)
combos <- tibble::tribble(~scale, ~method, ~thr, ~excl, ~active,
  "Sub-watersheds", "Areal weighting", 500, FALSE, FALSE,
  "Sub-watersheds", "Centroid", 500, FALSE, FALSE,
  "Sub-watersheds", "Areal weighting", 1000, FALSE, FALSE,
  "Sub-watersheds", "Areal weighting", 2000, FALSE, FALSE,
  "Sub-watersheds", "Areal weighting", Inf, FALSE, FALSE,
  "Sub-watersheds", "Areal weighting", 500, TRUE, FALSE,
  "Sub-watersheds", "Centroid", Inf, TRUE, FALSE,
  "Departments (11, whole department)", "Areal weighting", 500, FALSE, FALSE,
  "Departments (11, clipped to Puna)", "Areal weighting", 500, FALSE, FALSE,
  "Departments (11, clipped to Puna)", "Centroid", 500, FALSE, FALSE,
  "Departments (11, clipped to Puna)", "Areal weighting", Inf, FALSE, FALSE,
  "Departments (11, clipped to Puna)", "Areal weighting", 500, FALSE, TRUE)
s4 <- purrr::pmap_dfr(combos, function(scale, method, thr, excl, active) fit_set(scale, method, thr, excl, active))

# Población total departamental (dato del CNA/Censo 2022 por departamento completo; Fig. S4)
mt <- lm(pop_2022 ~ n_all, dept); mtd <- lm(pop_2022_km2 ~ I(n_all / area_km2), dept)
s4 <- bind_rows(tibble(Scale = "Departments (11, whole department)", Structures = "All", Assignment = "Census table total",
                       Threshold = "Total population", Units = "all", n = 11,
                       R2_counts = summary(mt)$r.squared, p_counts = coef(summary(mt))[2, 4],
                       R2_density = summary(mtd)$r.squared, p_density = coef(summary(mtd))[2, 4]), s4)
write.csv(s4 |> select(-data), file.path(TAB_SUP, "Table_S4_population_models.csv"), row.names = FALSE)
print(s4 |> select(Scale, Structures, Assignment, Threshold, Units, n, R2_counts, p_counts, R2_density, p_density, R2_area_adj, p_area) |> as.data.frame(), digits = 3)
main <- s4 |> filter(Scale == "Sub-watersheds", Assignment == "Areal weighting", Threshold == "<= 500 inh.", Units == "all")
print(main |> select(SW_W, SW_p, BP, BP_p, DW, DW_p))
dep_main <- s4 |> filter(Scale == "Departments (11, clipped to Puna)", Structures == "Active", Assignment == "Areal weighting", Threshold == "<= 500 inh.")
print(dep_main |> select(SW_W, SW_p, BP, BP_p, DW, DW_p))
saveRDS(list(s4 = s4, sub_main = main$data[[1]], dep_main = dep_main$data[[1]]), file.path(CACHE, "population_models.rds"))
write.csv(main$data[[1]], file.path(TAB_SUP, "subwatershed_data_32.csv"), row.names = FALSE)

# --- Figura S4 --------------------------------------------------------------------
ann <- sprintf("n = 11\nR² = %.3f, p = %.2f", summary(mt)$r.squared, coef(summary(mt))[2, 4])
fs1 <- ggplot(dept, aes(n_all, pop_2022 / 1000)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey80") +
  geom_point(size = 2.6, colour = "#1d3557") +
  geom_text(aes(label = tools::toTitleCase(tolower(FNA))), size = 2.7, vjust = -0.9, check_overlap = TRUE) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, label = ann, size = 3.4, fontface = "italic") +
  labs(x = "Mapped infrastructure features (n)", y = "Total population 2022 (thousands)") + theme_classic(11)
save_fig(fs1, file.path(FIG_SUP, "Figure_S4_population_departments"), 6.5, 4.8)

# --- Figura S3: radios censales y subcuencas ------------------------------------
rad_cl <- radios |> st_intersection(study_union) |>
  mutate(cl = case_when(P_TOTAL > 500 ~ "> 500 inh. (excluded)", P_TOTAL == 0 ~ "0 inh.", TRUE ~ "1–500 inh. (rural)"))
bb <- st_bbox(study_area)
subpop <- sub_u |> left_join(main$data[[1]] |> select(Subcca, pop_km2), by = "Subcca")
p1 <- ggplot() + geom_sf(data = rad_cl, aes(fill = cl), colour = "grey40", linewidth = .1) +
  geom_sf(data = study_area, fill = NA, colour = "black", linewidth = .4) +
  scale_fill_manual(values = c("> 500 inh. (excluded)" = "#d62728", "0 inh." = "grey90", "1–500 inh. (rural)" = "#9ecae1"), name = "Census radio 2022") +
  labs(title = "a) Census radios") + theme_bw(9) + theme(legend.position = "bottom", legend.direction = "vertical")
p2 <- ggplot() + geom_sf(data = subpop, aes(fill = pop_km2), colour = "grey30", linewidth = .2) +
  scale_fill_viridis_c(option = "rocket", direction = -1, trans = "sqrt", name = expression("Rural inh. km"^-2)) +
  labs(title = "b) Rural population by sub-watershed") + theme_bw(9) + theme(legend.position = "bottom")
ms <- summary(lm(pop_km2 ~ feat_km2, main$data[[1]])); mc <- summary(lm(pop ~ n_all, main$data[[1]]))
p3 <- ggplot(main$data[[1]], aes(feat_km2, pop_km2)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey80") +
  geom_point(size = 2.2, colour = "#6a51a3") +
  annotate("text", x = -Inf, y = Inf, hjust = -.05, vjust = 1.15, size = 3,
           label = sprintf("y = %.2f + %.2f x\nR² = %.3f, p < 0.0001\n(counts: R² = %.3f)\nn = 32 sub-watersheds",
                           coef(ms)[1, 1], coef(ms)[2, 1], ms$r.squared, mc$r.squared)) +
  labs(title = "c) Sub-watershed regression", x = expression("Mapped infrastructure features km"^-2),
       y = expression("Rural inhabitants km"^-2)) + theme_classic(9) + theme(aspect.ratio = 1)
save_fig(p1 + p2 + p3 + plot_layout(widths = c(1, 1, 1.25)), file.path(FIG_SUP, "Figure_S3_census_radios_aggregation"), 13, 7.5)
