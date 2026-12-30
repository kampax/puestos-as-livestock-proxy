# =============================================================================
# 01_inventory_table1.R — Inventario, Tabla 1, Tabla S2 y Tabla auxiliar
#   Tabla S2: clave de fotointerpretación (11 categorías) y recuentos
#   Tabla 1 : estructuras por provincia y departamento (activas, viviendas, corrales)
#   Tabla auxiliar: los 29 departamentos que intersectan la Puna (superficie dentro, inclusión)
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))

# --- Tabla S2 -------------------------------------------------------------------
cat_def <- tibble::tribble(
  ~category, ~label, ~criteria, ~included,
  1, "Active corral", "Circular or rectangular stone enclosure with visible traces of feces (dark manure) and intact walls", "Yes",
  2, "Inactive corral", "Stone enclosure without visible traces of feces or with collapsed walls", "Yes",
  3, "Active dwelling (residential puesto)", "One or more dwellings with associated corrals showing visible traces of feces", "Yes",
  4, "Inactive dwelling (residential puesto)", "Dwelling or dwelling ruins whose associated corrals show no visible traces of feces", "Yes",
  5, "Small village", "Clustered dwellings occupying 1–2 grid cells (500 × 500 m)", "No",
  6, "Large village", "Clustered dwellings occupying > 2 grid cells", "No",
  7, "Civil works and other structures", "Roads, railway, public or civil infrastructure, and other structures not identified as corrals or dwellings", "No",
  8, "Archaeological ruins", "Diffuse stone ruins without recent use", "No",
  9, "Crop plots", "Agricultural plots or terraces", "No",
  10, "Peatland exclosures", "Fenced or walled exclosures in peatlands", "No",
  11, "Mining", "Mining camps, pits and facilities", "No")

s1 <- puestos_raw |> st_drop_geometry() |> count(category, name = "n") |>
  right_join(cat_def, by = "category") |>
  mutate(n = tidyr::replace_na(n, 0L),
         pct_of_pastoral = ifelse(category <= 4, 100 * n / sum(n[category <= 4]), NA),
         pct_of_all = 100 * n / sum(n)) |>
  select(category, label, criteria, included, n, pct_of_pastoral, pct_of_all)
write.csv(s1, file.path(TAB_SUP, "Table_S2_photointerpretation_key.csv"), row.names = FALSE)

# --- Asignación por provincia y departamento -----------------------------------
prov_lab <- provinces |> select(provincia = nam)
pu_admin <- puestos |>
  st_join(prov_lab, join = st_within) |>
  st_join(departments |> select(FNA), join = st_within)

dept_all <- departments |> select(FNA, area_km2)
inside <- st_intersection(dept_all, study_union) |>
  mutate(area_in_km2 = as.numeric(st_area(geometry)) / 1e6) |>
  st_drop_geometry() |> group_by(FNA) |> summarise(area_in_km2 = sum(area_in_km2))
dept_prov <- st_join(st_point_on_surface(departments |> select(FNA)), prov_lab) |>
  st_drop_geometry()

census_fna <- census_2018$FNA
by_dept <- pu_admin |> st_drop_geometry() |> filter(!is.na(FNA)) |>
  group_by(FNA) |>
  summarise(n_structures = n(), n_active = sum(status == "Active"),
            n_dwellings = sum(structure_type == "Dwelling"), n_corrals = sum(structure_type == "Corral"),
            .groups = "drop")

s8 <- dept_all |> st_drop_geometry() |>
  left_join(inside, by = "FNA") |> left_join(dept_prov, by = "FNA") |>
  left_join(by_dept, by = "FNA") |>
  mutate(across(c(n_structures, n_active, n_dwellings, n_corrals), ~ tidyr::replace_na(.x, 0L)),
         area_in_km2 = tidyr::replace_na(area_in_km2, 0),
         pct_in_puna = 100 * area_in_km2 / area_km2,
         pct_active = ifelse(n_structures > 0, 100 * n_active / n_structures, NA),
         census_2018_analysis = FNA %in% census_fna,
         density_in_puna_km2 = ifelse(area_in_km2 > 0, n_structures / area_in_km2, NA)) |>
  arrange(desc(census_2018_analysis), provincia, desc(n_structures))
write.csv(s8, file.path(TAB_SUP, "departments_overlap.csv"), row.names = FALSE)

# --- Tabla 1 (departamentos con estructuras mapeadas) --------------------------
t1 <- s8 |> filter(n_structures > 0) |>
  left_join(census_2018 |> select(FNA, sheep_goat_llama), by = "FNA") |>
  mutate(Department = tools::toTitleCase(tolower(FNA)),
         Department = ifelse(census_2018_analysis, Department, paste0(Department, "*"))) |>
  arrange(provincia, desc(census_2018_analysis), desc(n_structures)) |>
  mutate(Code = NA_integer_)
# Códigos publicados en la Tabla 1 del manuscrito (también usados en la Fig. 3b)
code_order <- c("ANTOFAGASTA DE LA SIERRA", "COCHINOCA", "HUMAHUACA", "RINCONADA", "SANTA CATALINA",
                "SUSQUES", "TUMBAYA", "YAVI", "LA POMA", "LOS ANDES", "ROSARIO DE LERMA",
                "SANTA MARIA", "BELEN", "TINOGASTA", "IRUYA", "TILCARA", "SAN CARLOS",
                "CACHI", "MOLINOS", "ORAN", "CAFAYATE")
t1$Code <- match(toupper(iconv(t1$FNA, to = "ASCII//TRANSLIT")), code_order)
stopifnot(!anyNA(t1$Code), !anyDuplicated(t1$Code))
t1 <- t1 |> arrange(provincia, Code)
t1_out <- t1 |> transmute(Province = provincia, Department, Code,
                          `Mapped features` = n_structures, `% active` = round(pct_active, 1),
                          Dwellings = n_dwellings, Corrals = n_corrals,
                          `% area in Puna` = round(pct_in_puna, 1),
                          `Small livestock 2018` = sheep_goat_llama)
write.csv(t1_out, file.path(TAB_MAIN, "Table_1_features_by_department.csv"), row.names = FALSE)

# --- Resumen por provincia (para Resultados) ------------------------------------
by_prov <- pu_admin |> st_drop_geometry() |>
  mutate(provincia = tidyr::replace_na(provincia, "Unassigned")) |>
  group_by(provincia) |>
  summarise(n = n(), active = sum(status == "Active"), pct_active = 100 * active / n,
            dwellings = sum(structure_type == "Dwelling"), corrals = sum(structure_type == "Corral"),
            .groups = "drop") |>
  mutate(pct_of_total = 100 * n / sum(n))
write.csv(by_prov, file.path(TAB_SUP, "inventory_by_province.csv"), row.names = FALSE)

summ <- list(
  n_records_total = nrow(puestos_raw),
  n_pastoral = nrow(puestos),
  n_nonpastoral = sum(puestos_raw$category > 4),
  n_active = sum(puestos$status == "Active"),
  pct_active = 100 * mean(puestos$status == "Active"),
  n_dwellings = sum(puestos$structure_type == "Dwelling"),
  n_corrals = sum(puestos$structure_type == "Corral"),
  pct_dwellings_active = 100 * mean(puestos$status[puestos$structure_type == "Dwelling"] == "Active"),
  pct_corrals_active = 100 * mean(puestos$status[puestos$structure_type == "Corral"] == "Active"),
  corrals_per_dwelling = sum(puestos$structure_type == "Corral") / sum(puestos$structure_type == "Dwelling"),
  jujuy_by_province_polygon = by_prov$n[by_prov$provincia == "Jujuy"],
  jujuy_pct = by_prov$pct_of_total[by_prov$provincia == "Jujuy"],
  jujuy_pct_active = by_prov$pct_active[by_prov$provincia == "Jujuy"],
  jujuy_by_department_sum = sum(s8$n_structures[s8$provincia == "Jujuy"]),
  n_outside_departments = sum(is.na(pu_admin$FNA))
)
saveRDS(summ, file.path(CACHE, "inventory_summary.rds"))
print(by_prov); print(t1_out); str(summ)
