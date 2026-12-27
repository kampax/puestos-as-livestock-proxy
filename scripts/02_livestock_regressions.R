# =============================================================================
# 02_livestock_regressions.R — Relación infraestructura–ganado (n = 11 departamentos)
#   Tabla S6 : conteos y densidades × tipo de estructura × estado de actividad,
#              LOOCV (Q², MAE, RMSE), IC 95 % de la pendiente, bootstrap (B = 1000),
#              diagnósticos, control por área, UG y sensibilidad al solapamiento.
#   Figura S1: composición del rodeo (CNA 2018) en los 11 departamentos.
#   Panel a de la Figura 4 (guardado en cache para 08_main_figures.R).
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))

dept <- build_dept_table()
stopifnot(nrow(dept) == 11)
for (v in grep("^n_", names(dept), value = TRUE)) dept[[paste0(v, "_km2")]] <- dept[[v]] / dept$area_km2

eval_lm <- function(f, d, label, group = "", status = "", scale = "") {
  fit <- lm(f, data = d); s <- summary(fit)
  n <- nrow(d); y <- model.response(model.frame(fit)); yp <- numeric(n)
  for (i in seq_len(n)) yp[i] <- predict(lm(f, data = d[-i, ]), newdata = d[i, , drop = FALSE])
  ci <- confint(fit)[2, ]
  tibble(Model = label, Scale = scale, Structures = group, Status = status, n = n,
         Intercept = coef(fit)[1], Slope = coef(fit)[2], Slope_CI_low = ci[1], Slope_CI_high = ci[2],
         R2 = s$r.squared, R2_adj = s$adj.r.squared, p = coef(s)[2, 4],
         Q2_LOOCV = 1 - sum((y - yp)^2) / sum((y - mean(y))^2),
         MAE_LOOCV = mean(abs(y - yp)), RMSE_LOOCV = sqrt(mean((y - yp)^2)),
         Shapiro_W = unname(shapiro.test(residuals(fit))$statistic),
         Shapiro_p = shapiro.test(residuals(fit))$p.value,
         BP = unname(bptest(fit)$statistic), BP_p = bptest(fit)$p.value,
         DW = durbinWatsonTest(fit)$dw, DW_p = durbinWatsonTest(fit, reps = 2000)$p)
}

set.seed(SEED)
grid <- expand.grid(group = c("All", "Dwellings", "Corrals"),
                    status = c("All", "Active", "Inactive"),
                    scale = c("Counts", "Density"), stringsAsFactors = FALSE)
var_of <- function(g, s) {
  base <- c(All = "n_all", Dwellings = "n_dwell", Corrals = "n_corral")[g]
  if (s == "All") base else if (g == "All") paste0("n_", tolower(s)) else paste0(base, "_", tolower(s))
}
battery <- purrr::pmap_dfr(grid, function(group, status, scale) {
  x <- var_of(group, status)
  if (scale == "Counts") f <- as.formula(paste("sheep_goat_llama ~", x))
  else f <- as.formula(paste("livestock_km2 ~", paste0(x, "_km2")))
  eval_lm(f, dept, paste(scale, group, status, sep = " | "), group, status, scale)
})

# Análisis de sensibilidad del modelo principal (estructuras activas)
extra <- bind_rows(
  eval_lm(sheep_goat_llama ~ n_active + area_km2, dept, "Counts + area covariate", "All", "Active", "Counts+area"),
  eval_lm(livestock_eq_km2 ~ n_active_km2, dept, "Livestock units (cattle eq.) km-2", "All", "Active", "LU density"),
  eval_lm(llamas_km2 ~ n_active_km2, dept, "Llamas km-2", "All", "Active", "Species density"),
  eval_lm(ovinos_km2 ~ n_active_km2, dept, "Sheep km-2", "All", "Active", "Species density"),
  eval_lm(caprinos_km2 ~ n_active_km2, dept, "Goats km-2", "All", "Active", "Species density"),
  eval_lm(livestock_km2 ~ n_active_km2, dept |> filter(pct_in_puna >= 90), "Density, departments >= 90% in Puna", "All", "Active", "Density (overlap)"),
  eval_lm(livestock_km2 ~ n_active_km2, dept |> filter(pct_in_puna >= 98), "Density, departments >= 98% in Puna", "All", "Active", "Density (overlap)")
)
area_p <- coef(summary(lm(sheep_goat_llama ~ n_active + area_km2, dept)))["area_km2", 4]
extra$Note <- ""; extra$Note[1] <- sprintf("area p = %.3f", area_p)
extra$n_overlap <- NA

# Bootstrap (B = 1000) de R² y pendiente para conteos y densidades: estructuras activas (modelo principal) y todas
boot_fun <- function(f) {
  set.seed(SEED)
  b <- replicate(1000, { i <- sample(nrow(dept), replace = TRUE); m <- lm(f, dept[i, ]); c(coef(m)[2], summary(m)$r.squared) })
  c(R2_boot_low = quantile(b[2, ], .025), R2_boot_high = quantile(b[2, ], .975),
    Slope_boot_low = quantile(b[1, ], .025), Slope_boot_high = quantile(b[1, ], .975))
}
bc <- boot_fun(sheep_goat_llama ~ n_active); bd <- boot_fun(livestock_km2 ~ n_active_km2)
bc_all <- boot_fun(sheep_goat_llama ~ n_all); bd_all <- boot_fun(livestock_km2 ~ n_all_km2)

s3 <- bind_rows(battery, extra) |>
  mutate(R2_boot_low = NA_real_, R2_boot_high = NA_real_)
boots <- list("Counts | All | Active" = bc, "Density | All | Active" = bd, "Counts | All | All" = bc_all, "Density | All | All" = bd_all)
for (m in names(boots)) { i <- which(s3$Model == m); s3$R2_boot_low[i] <- boots[[m]][1]; s3$R2_boot_high[i] <- boots[[m]][2] }
write.csv(s3, file.path(TAB_SUP, "Table_S6_departmental_models.csv"), row.names = FALSE)

dept_out <- dept |> select(FNA, provincia, area_km2, area_in_km2, pct_in_puna, ovinos, caprinos, llamas,
                           bovinos, equinos, sheep_goat_llama, sheep_goat_llama_eq, pop_2022,
                           starts_with("n_"), livestock_km2)
write.csv(dept_out, file.path(TAB_SUP, "departmental_data_11.csv"), row.names = FALSE)
saveRDS(list(dept = dept, s3 = s3, boot_counts = bc, boot_density = bd), file.path(CACHE, "livestock_models.rds"))

# --- Figura S1: composición del rodeo -------------------------------------------
comp <- census_2018 |> filter(FNA %in% dept$FNA) |>
  select(dpto, provincia, Sheep = ovinos, Llamas = llamas, Goats = caprinos, Cattle = bovinos, Equids = equinos) |>
  pivot_longer(Sheep:Equids, names_to = "Species", values_to = "Heads") |>
  mutate(Heads = tidyr::replace_na(Heads, 0),
         Species = factor(Species, levels = c("Sheep", "Llamas", "Goats", "Cattle", "Equids")))
tot <- comp |> group_by(Species) |> summarise(Heads = sum(Heads)) |> mutate(pct = 100 * Heads / sum(Heads))
write.csv(tot, file.path(TAB_SUP, "herd_composition_2018_11depts.csv"), row.names = FALSE)
pal <- c(Sheep = "#4C78A8", Llamas = "#F58518", Goats = "#54A24B", Cattle = "#B279A2", Equids = "#9D755D")
pa <- ggplot(tot, aes(x = reorder(Species, -Heads), y = Heads / 1000, fill = Species)) +
  geom_col(width = .7) + geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -.3, size = 3.4) +
  scale_fill_manual(values = pal, guide = "none") + scale_y_continuous(expand = expansion(c(0, .12))) +
  labs(x = NULL, y = "Heads (thousands)", title = "a) 11 departments combined") + theme_classic(11)
pb <- comp |> group_by(dpto) |> mutate(share = Heads / sum(Heads)) |> ungroup() |>
  ggplot(aes(x = share, y = reorder(dpto, Heads, sum), fill = Species)) + geom_col(width = .75) +
  scale_fill_manual(values = pal, name = NULL) + scale_x_continuous(labels = scales::percent) +
  labs(x = "Share of heads", y = NULL, title = "b) By department") + theme_classic(11) +
  theme(legend.position = "bottom")
save_fig(pa + pb + plot_layout(widths = c(1, 1.6)), file.path(FIG_SUP, "Figure_S1_herd_composition_2018"), 10, 4.6)

print(s3 |> select(Model, n, Slope, R2, p, Q2_LOOCV, MAE_LOOCV, RMSE_LOOCV, Slope_CI_low, Slope_CI_high) |> as.data.frame(), digits = 3)
print(bc); print(bd); print(tot)
