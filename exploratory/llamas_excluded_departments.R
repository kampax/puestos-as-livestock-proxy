# =============================================================================
# 10_llamas_excluded_depts_exploratory.R  (EXPLORATORIO, no forma parte del MS)
#   Validación fuera de muestra: ¿predice la infraestructura mapeada las llamas
#   de los departamentos que NO entraron en la calibración (los 18 restantes)?
#
#   El CNA 2018 sólo publica llamas por provincia (INDEC, Resultados definitivos,
#   Cuadro 5.32) y, en nuestra base, por departamento sólo para los 11 de la
#   calibración. Por eso la "observación" es el residuo provincial:
#     llamas fuera de la calibración = total provincial − suma de los 11 dptos.
#   Ese residuo incluye departamentos que no tocan la Puna; como las llamas se
#   crían casi sólo en altura, es una cota superior razonable de las llamas de
#   los sectores puneños excluidos.
#
#   Predicciones (estructuras dentro del área de estudio de cada dpto excluido):
#     P1  razón llamas/estructura de los 11 dptos (171.252 / estructuras)
#     P2  superficie de 5 km (cabezas de ganado menor) × 33,4 % (proporción de
#         llamas en los 11 dptos)
#     P3  igual que P2 pero con la proporción de llamas de los dptos calibrados de
#         la misma provincia (Catamarca 25,7 %; Salta 19,1 %; Jujuy 38,6 %)
#     P4  modelo de densidad específico de llamas (llamas km⁻² = a + b·estr km⁻²,
#         n = 11) aplicado a las celdas de 5 km ocupadas (negativos → 0)
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "scripts", "00_setup.R"))
suppressMessages(library(exactextractr))
mods <- readRDS(file.path(CACHE, "livestock_models.rds")); dept11 <- mods$dept
OUT <- file.path(ROOT, "exploratory", "tables"); dir.create(OUT, FALSE, TRUE)

s8 <- read.csv(file.path(ROOT, "tables/supplementary/departments_overlap.csv"))
cal <- s8$FNA[s8$census_2018_analysis]
# Totales provinciales de llamas, CNA 2018 (INDEC, Cuadro 5.32, resultados definitivos)
prov_tot <- c(Catamarca = 12107, Jujuy = 156422, Salta = 22076, `La Rioja` = 59,
              `San Juan` = 84, `Tucumán` = 21)

# --- calibración (11 dptos) --------------------------------------------------
d11 <- dept11 |> mutate(prov = s8$provincia[match(FNA, s8$FNA)])
ratio_ll_str <- sum(d11$llamas) / sum(d11$n_all)
share_all <- sum(d11$llamas) / sum(d11$sheep_goat_llama)
share_prov <- d11 |> group_by(prov) |> summarise(share = sum(llamas) / sum(sheep_goat_llama))
m_ll <- lm(llamas_km2 ~ n_all_km2, d11); a_ll <- coef(m_ll)[1]; b_ll <- coef(m_ll)[2]

# --- rasters de 5 km ----------------------------------------------------------
G <- file.path(CAPAS, "Grid_5km")
r_heads <- rast(file.path(G, "livestock_heads_cell_5km.tif"))
r_cnt   <- rast(file.path(G, "features_count_5km.tif"))
r_ll    <- ifel(r_cnt > 0, a_ll + b_ll * r_cnt / 25, 0); r_ll <- ifel(r_ll < 0, 0, r_ll) * 25

# Parte de cada departamento dentro del área de estudio
dpt_in <- st_intersection(departments |> select(FNA), study_union) |>
  group_by(FNA) |> summarise(.groups = "drop")
dpt_in$heads <- exact_extract(r_heads, dpt_in, "sum", progress = FALSE)
dpt_in$ll_model <- exact_extract(r_ll, dpt_in, "sum", progress = FALSE)
cnt <- count_by_polygon(puestos, departments, "FNA") |> select(FNA, n_all)

ex <- dpt_in |> st_drop_geometry() |> left_join(cnt, by = "FNA") |>
  mutate(n_all = tidyr::replace_na(n_all, 0),
         prov = s8$provincia[match(FNA, s8$FNA)],
         pct_in_puna = s8$pct_in_puna[match(FNA, s8$FNA)]) |>
  filter(!FNA %in% cal, !is.na(prov)) |>
  left_join(share_prov, by = "prov") |>
  mutate(P1_ratio = n_all * ratio_ll_str,
         P2_share334 = heads * share_all,
         P3_share_prov = heads * share,
         P4_llama_model = ll_model) |>
  arrange(prov, desc(n_all))

by_dept <- ex |> transmute(Province = prov, Department = FNA, pct_in_puna = round(pct_in_puna, 1),
                           structures = n_all, P1_ratio = round(P1_ratio), P2_share334 = round(P2_share334),
                           P3_share_prov = round(P3_share_prov), P4_llama_model = round(P4_llama_model))
write.csv(by_dept, file.path(OUT, "llamas_excluded_depts_predictions.csv"), row.names = FALSE)

obs <- tibble(prov = names(prov_tot), census_prov_total = prov_tot) |>
  left_join(d11 |> group_by(prov) |> summarise(census_calib = sum(llamas)), by = "prov") |>
  mutate(census_calib = tidyr::replace_na(census_calib, 0),
         observed_residual = census_prov_total - census_calib)
by_prov <- ex |> group_by(prov) |>
  summarise(structures = sum(n_all), across(c(P1_ratio, P2_share334, P3_share_prov, P4_llama_model), sum)) |>
  right_join(obs, by = "prov") |>
  mutate(across(where(is.numeric), ~ round(tidyr::replace_na(.x, 0)))) |>
  select(Province = prov, census_prov_total, census_calib, observed_residual, structures,
         P1_ratio, P2_share334, P3_share_prov, P4_llama_model)
write.csv(by_prov, file.path(OUT, "llamas_excluded_depts_by_province.csv"), row.names = FALSE)

sink(file.path(CACHE, "llamas_excluded_log.txt"))
cat("Llamas/estructura (11 dptos):", round(ratio_ll_str, 2), "\n")
cat("Proporción de llamas en ganado menor (11 dptos):", round(share_all, 3), "\n")
print(share_prov)
cat("Modelo llamas km-2 = ", round(a_ll, 3), "+", round(b_ll, 3), "· estr km-2; R² =",
    round(summary(m_ll)$r.squared, 3), "\n\n")
print(as.data.frame(by_prov)); cat("\n"); print(as.data.frame(by_dept))
sink()
message("OK llamas excluded")
