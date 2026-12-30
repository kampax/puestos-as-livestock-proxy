# =============================================================================
# 00_setup.R - Shared configuration
# Every R script in this folder sources this file. Paths are relative to the
# repository root, so scripts can be run from any working directory:
#   Rscript scripts/01_inventory_table1.R
# =============================================================================

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggspatial)
  library(patchwork)
  library(lmtest)
  library(car)
  library(randomForest)
  library(pROC)
  library(exactextractr)
})

sf_use_s2(FALSE)

# --- Raíz del paquete ---------------------------------------------------------
.get_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(normalizePath(file.path(dirname(f), ".."), winslash = "/"))
  if (dir.exists("Puestos Database")) return(normalizePath(".", winslash = "/"))
  normalizePath("..", winslash = "/")
}
ROOT    <- .get_root()
CAPAS   <- ROOT
FIG_MAIN <- file.path(ROOT, "figures", "main")
FIG_SUP  <- file.path(ROOT, "figures", "supplementary")
TAB_MAIN <- file.path(ROOT, "tables", "main")
TAB_SUP  <- file.path(ROOT, "tables", "supplementary")
CACHE    <- file.path(ROOT, "scripts", "cache")
for (d in c(FIG_MAIN, FIG_SUP, TAB_MAIN, TAB_SUP, CACHE)) dir.create(d, FALSE, TRUE)

TARGET_CRS <- 32719   # WGS 84 / UTM 19S
SEED <- 124
set.seed(SEED)

# --- Terminología ---------------------------------------------------------------
#  * puestos: lugares de organización de la actividad pastoril (concepto territorial)
#  * pastoral infrastructure: estructuras físicas identificadas (corrales y viviendas)
#  * mapped infrastructure features: registros individuales georreferenciados y contados
LAB_FEAT_KM2 <- expression("Mapped infrastructure features (n km"^-2*")")
LAB_HEADS_KM2 <- expression("Small livestock (heads km"^-2*")")

# --- Carga de datos -------------------------------------------------------------
read_layer <- function(rel) {
  st_read(file.path(CAPAS, rel), quiet = TRUE) |> st_make_valid() |> st_transform(TARGET_CRS)
}

study_area <- read_layer("Study area/StudyArea_edited.shp")
study_union <- st_union(study_area) |> st_make_valid()

departments <- read_layer("Departaments/departamentos_puna_32719.shp") |>
  mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)

provinces <- read_layer("Provinces/provincia.shp")

subwatersheds <- read_layer("Subwatersheds/Subcuencas_Puna_Argentina_32719.shp") |>
  mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)

puestos_raw <- st_read(file.path(CAPAS,
  "Puestos Database/Maps_of_corrals_and_cattleRanches_in_the_ArgentinePuna_REVISADO_v2_EPSG32719.shp"),
  quiet = TRUE) |> st_transform(TARGET_CRS)

# Estructuras pastoriles (categorías 1–4); 5–11 son rasgos no pastoriles excluidos
puestos <- puestos_raw |>
  filter(category %in% 1:4) |>
  mutate(
    status = ifelse(category %in% c(1, 3), "Active", "Inactive"),
    structure_type = ifelse(category %in% c(3, 4), "Dwelling", "Corral"),
    type_clean = c("Active corral", "Inactive corral",
                   "Active dwelling (residential puesto)",
                   "Inactive dwelling (residential puesto)")[category]
  )

census_all <- read.delim(file.path(CAPAS, "Livestock Census/censos ganaderos-PUNA.csv"),
                         sep = ";", check.names = TRUE)
census_2018 <- census_all |>
  filter(censos == 2018) |>
  mutate(
    sheep_goat_llama    = rowSums(across(c(ovinos, caprinos, llamas)), na.rm = TRUE),
    sheep_goat_llama_eq = rowSums(across(c(ovino.eq.vaca..0.16., caprino.eq.vaca..0.16.,
                                           llamas.eq.vaca.0.3.)), na.rm = TRUE),
    total_all_livestock = rowSums(across(c(bovinos, equinos, ovinos, caprinos, llamas)), na.rm = TRUE)
  )

census_radios <- read_layer("Census radios/join_todos.shp") |>
  mutate(P_TOTAL = as.numeric(P_TOTAL))

# Presencias y puntos de fondo con variables ambientales. En las presencias, el segundo
# campo de system:index es (en hexadecimal) la fila de la capa de estructuras, y permite
# descartar los puntos que la versión 2 ya no clasifica como corral o vivienda.
read_environment <- function() {
  e <- read.csv(file.path(CAPAS, "Environmental_Variables.csv"))
  row <- rep(NA_integer_, nrow(e)); i <- e$presence == 1
  row[i] <- strtoi(sub("^0+(?=.)", "", sapply(strsplit(e$system.index[i], "_"), `[`, 2), perl = TRUE), 16L) + 1L
  keep <- !i | puestos_raw$category[row] %in% 1:4
  e[keep, ] |> select(-any_of(c("system.index", ".geo"))) |> tidyr::drop_na()
}

# --- Utilidades -------------------------------------------------------------------
fmt_p <- function(p) ifelse(p < 0.0001, "< 0.0001", sprintf("%.4f", p))
fmt_n <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)

save_fig <- function(p, file, w, h, dpi = 300) {
  ggsave(paste0(file, ".png"), p, width = w, height = h, dpi = dpi, bg = "white")
  ggsave(paste0(file, ".pdf"), p, width = w, height = h, bg = "white")
  invisible(file)
}

# Recuento de estructuras por polígono (st_within, igual que la revisión previa)
count_by_polygon <- function(points, polys, id) {
  st_join(points, polys |> select(all_of(id)), join = st_within) |>
    st_drop_geometry() |>
    filter(!is.na(.data[[id]])) |>
    group_by(.data[[id]]) |>
    summarise(
      n_all            = n(),
      n_active         = sum(status == "Active"),
      n_inactive       = sum(status == "Inactive"),
      n_dwell          = sum(structure_type == "Dwelling"),
      n_dwell_active   = sum(structure_type == "Dwelling" & status == "Active"),
      n_dwell_inactive = sum(structure_type == "Dwelling" & status == "Inactive"),
      n_corral          = sum(structure_type == "Corral"),
      n_corral_active   = sum(structure_type == "Corral" & status == "Active"),
      n_corral_inactive = sum(structure_type == "Corral" & status == "Inactive"),
      .groups = "drop")
}

# Tabla departamental (11 departamentos con datos del CNA 2018)
build_dept_table <- function() {
  cnt <- count_by_polygon(puestos, departments, "FNA")
  inside <- st_intersection(departments |> select(FNA), study_union) |>
    mutate(area_in_km2 = as.numeric(st_area(geometry)) / 1e6) |>
    st_drop_geometry() |> group_by(FNA) |> summarise(area_in_km2 = sum(area_in_km2))
  departments |> st_drop_geometry() |>
    inner_join(census_2018, by = "FNA") |>
    left_join(cnt, by = "FNA") |>
    left_join(inside, by = "FNA") |>
    mutate(across(starts_with("n_"), ~ tidyr::replace_na(.x, 0)),
           pct_in_puna = 100 * area_in_km2 / area_km2,
           livestock_km2 = sheep_goat_llama / area_km2,
           livestock_eq_km2 = sheep_goat_llama_eq / area_km2,
           ovinos_km2 = ovinos / area_km2,
           caprinos_km2 = caprinos / area_km2,
           llamas_km2 = llamas / area_km2,
           pop_2022_km2 = pop_2022 / area_km2)
}

message("Setup OK | raíz: ", ROOT, " | estructuras cat 1–4: ", nrow(puestos),
        " | registros totales: ", nrow(puestos_raw))
