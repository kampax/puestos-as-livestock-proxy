# =============================================================================
# gpw_comparison.R - Comparison with Global Pasture Watch GLD-1km
# Inputs: GPW/gpw_{sheep,goats}_2018_puna.tif, clipped with gpw_prepare.R from
# Parente et al. (Zenodo 10.5281/zenodo.17490692 and 10.5281/zenodo.17490112, CC BY 4.0).
# Requires scripts 02 and 03.
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "scripts", "00_setup.R"))
dept <- readRDS(file.path(CACHE, "livestock_models.rds"))$dept
G <- file.path(CAPAS, "GPW")

# --- GLD-1km by department ---------------------------------------------------
r_sh <- rast(file.path(G, "gpw_sheep_2018_puna.tif")); r_go <- rast(file.path(G, "gpw_goats_2018_puna.tif"))
sa_v <- vect(st_transform(study_area, crs(r_sh)))
r_sh <- mask(crop(r_sh, sa_v), sa_v); r_go <- mask(crop(r_go, sa_v), sa_v)
d11 <- departments |> filter(FNA %in% dept$FNA)
d11_v <- vect(st_transform(d11, crs(r_sh)))
gtab <- tibble(FNA = d11$FNA,
               gld_sheep = terra::extract(r_sh, d11_v, fun = sum, na.rm = TRUE)[, 2],
               gld_goats = terra::extract(r_go, d11_v, fun = sum, na.rm = TRUE)[, 2])
g <- dept |> select(FNA, provincia, area_km2, n_all, ovinos, caprinos, llamas, sheep_goat_llama) |>
  left_join(gtab, by = "FNA") |>
  mutate(census_sg = ovinos + caprinos, gld_sg = gld_sheep + gld_goats,
         gld_sg_km2 = gld_sg / area_km2, census_sg_km2 = census_sg / area_km2,
         census_tot_km2 = sheep_goat_llama / area_km2, feat_km2 = n_all / area_km2,
         err_sg_pct = 100 * (gld_sg - census_sg) / census_sg)
write.csv(g |> select(FNA, ovinos, gld_sheep, caprinos, gld_goats, llamas, census_sg, gld_sg, err_sg_pct) |> arrange(desc(census_sg)),
          file.path(ROOT, "exploratory", "tables", "GLD1km_by_department.csv"), row.names = FALSE)

# --- 5 x 5 km grid: GLD-1km density vs. mapped infrastructure ---------------------------
r_cnt <- rast(file.path(CAPAS, "Grid_5km", "features_count_5km.tif"))
r_den <- rast(file.path(CAPAS, "Grid_5km", "features_density_5km.tif"))
r_gld <- project((r_sh + r_go) / cellSize(r_sh, unit = "km"), r_den, method = "average") |> mask(r_cnt)
df5 <- tibble(feat_km2 = values(r_den)[, 1], gld_km2 = values(r_gld)[, 1]) |> tidyr::drop_na()

row_dep <- function(lab, fc, fd) {
  mc <- summary(lm(fc, g)); md <- summary(lm(fd, g))
  tibble(Comparison = lab, Unit = "Departments", n = nrow(g), R2_counts = mc$r.squared,
         R2_densities = md$r.squared, p_densities = coef(md)[2, 4])
}
m5 <- summary(lm(gld_km2 ~ feat_km2, df5)); rho5 <- cor(df5$gld_km2, df5$feat_km2, method = "spearman")
s7 <- bind_rows(
  row_dep("GLD-1km (sheep + goats) vs. census small livestock (incl. llamas)", sheep_goat_llama ~ gld_sg, census_tot_km2 ~ gld_sg_km2),
  row_dep("Mapped infrastructure vs. census small livestock (incl. llamas)", sheep_goat_llama ~ n_all, census_tot_km2 ~ feat_km2),
  row_dep("GLD-1km (sheep + goats) vs. census sheep + goats only", census_sg ~ gld_sg, census_sg_km2 ~ gld_sg_km2),
  row_dep("Mapped infrastructure vs. census sheep + goats only", census_sg ~ n_all, census_sg_km2 ~ feat_km2),
  row_dep("GLD-1km (sheep + goats) vs. mapped pastoral infrastructure", gld_sg ~ n_all, gld_sg_km2 ~ feat_km2),
  tibble(Comparison = sprintf("GLD-1km (sheep + goats) vs. mapped pastoral infrastructure (rho = %.2f)", rho5),
         Unit = "5 x 5 km grid", n = nrow(df5), R2_counts = NA, R2_densities = m5$r.squared, p_densities = coef(m5)[2, 4]))
write.csv(s7, file.path(ROOT, "exploratory", "tables", "GPW_comparison.csv"), row.names = FALSE)
print(as.data.frame(s7), digits = 3)
cat(sprintf("Goats: GLD %.0f vs census %.0f; R2 = %.3f\n", sum(g$gld_goats), sum(g$caprinos),
            summary(lm(caprinos ~ gld_goats, g))$r.squared))

# --- Figure ---------------------------------------------------------------------------
ma <- summary(lm(census_tot_km2 ~ gld_sg_km2, g))
pa <- ggplot(g, aes(gld_sg_km2, census_tot_km2)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey85", linewidth = 0.7) +
  geom_point(colour = "#e76f51", size = 2.5) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.35, size = 3.3,
           label = sprintf("R² = %.3f, p = %.4f\nn = 11 departments", ma$r.squared, coef(ma)[2, 4])) +
  labs(
    title = "a) GPW GLD-1km vs. 2018 census",
    x = expression("GLD-1km sheep + goats (heads km"^-2*")"),
    y = expression("Census small livestock (heads km"^-2*")")
  ) +
  theme_classic(10.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

pb <- ggplot(df5, aes(feat_km2, gld_km2)) +
  geom_bin2d(bins = 35) +
  scale_fill_viridis_c(option = "mako", trans = "log10", name = "Cells") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#e76f51", se = FALSE, linewidth = 0.7, linetype = "dashed") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.20))) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.35, size = 3.3,
           label = sprintf("R² = %.3f, Spearman rho = %.2f\nn = %s cells (5 x 5 km)",
                           m5$r.squared, rho5, format(nrow(df5), big.mark = ","))) +
  labs(
    title = "b) GPW GLD-1km vs. mapped infrastructure",
    x = expression("Mapped infrastructure features km"^-2),
    y = expression("GLD-1km sheep + goats (heads km"^-2*")")
  ) +
  theme_classic(10.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

save_fig(pa + pb, file.path(ROOT, "exploratory", "figures", "GPW_comparison"), 9.2, 4)
