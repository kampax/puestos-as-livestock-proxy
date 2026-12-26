# =============================================================================
# 05b_rf_importance_figures.R - Table S5a, Figure S5a (correlation matrix) and Figure S5b-c
# (variable importance of the point-level Random Forest). Performance metrics,
# Tables S5b-c and Figure S6 come from 05_random_forest.py.
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages(library(corrplot))

env_df <- read.csv(file.path(CAPAS, "Environmental_Variables.csv")) |>
  select(-any_of(c("system.index", ".geo"))) |>
  mutate(presence = factor(presence, levels = c(0, 1), labels = c("Absence", "Presence"))) |>
  tidyr::drop_na()
all_pred <- c("NDVI", "Precipitation", "Cost_distance", "DEM", "Slope", "LST", "NBR", "NDSI", "NDWI", "Vegas")
sel_pred <- c("NDVI", "Precipitation", "Cost_distance", "LST", "Slope", "DEM", "NBR", "Vegas")
rf_formula <- reformulate(sel_pred, "presence")
cat("Puntos:", nrow(env_df), "\n"); print(table(env_df$presence))

cor_mat <- cor(env_df[, all_pred])

# Table S5a: VIF of the logistic presence/background model (car::vif) and environmental profiles
vif_all <- car::vif(glm(reformulate(all_pred, "presence"), data = env_df, family = binomial()))
vif_sel <- car::vif(glm(rf_formula, data = env_df, family = binomial()))
s5a <- tibble(Variable = names(vif_all), VIF_10_predictors = as.numeric(vif_all),
              VIF_8_retained = as.numeric(vif_sel[names(vif_all)])) |>
  left_join(purrr::map_dfr(sel_pred, function(v) {
    x1 <- env_df[[v]][env_df$presence == "Presence"]; x0 <- env_df[[v]][env_df$presence == "Absence"]
    tibble(Variable = v, Median_presence = median(x1), IQR_presence = IQR(x1), Median_background = median(x0),
           IQR_background = IQR(x0), Wilcoxon_p = fmt_p(wilcox.test(x1, x0)$p.value))
  }), by = "Variable") |> mutate(Variable = ifelse(Variable == "Vegas", "Peatlands", Variable))
write.csv(s5a, file.path(TAB_SUP, "Table_S5a_RF_VIF_profiles.csv"), row.names = FALSE)

set.seed(SEED)
rf_full <- randomForest(rf_formula, data = env_df, ntree = 500, importance = TRUE)

png(file.path(FIG_SUP, "Figure_S5a_correlation_matrix.png"), 7, 6.5, units = "in", res = 300)
corrplot(cor_mat, method = "color", type = "upper", tl.col = "black", tl.srt = 45,
         addCoef.col = "black", number.cex = .75, mar = c(0, 0, 1, 0))
dev.off()
imp <- as.data.frame(importance(rf_full)) |> tibble::rownames_to_column("Variable") |>
  mutate(Variable = dplyr::recode(Variable, Cost_distance = "Cost distance", Vegas = "Peatlands"))
pa <- ggplot(imp, aes(reorder(Variable, MeanDecreaseAccuracy), MeanDecreaseAccuracy)) + geom_col(fill = "#1d3557", width = .7) +
  coord_flip() + labs(title = "b) Mean decrease accuracy", x = NULL, y = NULL) + theme_classic(11)
pg <- ggplot(imp, aes(reorder(Variable, MeanDecreaseGini), MeanDecreaseGini)) + geom_col(fill = "#457b9d", width = .7) +
  coord_flip() + labs(title = "c) Mean decrease Gini", x = NULL, y = NULL) + theme_classic(11)
save_fig(pa + pg, file.path(FIG_SUP, "Figure_S5bc_RF_importance"), 9, 4)
write.csv(imp, file.path(TAB_SUP, "RF_importance_point_model.csv"), row.names = FALSE)

