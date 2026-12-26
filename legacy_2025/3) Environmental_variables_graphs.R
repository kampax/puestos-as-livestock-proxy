# ============================================================
# Title: Environmental Variable Correlation and Importance Analysis
# Author: Carlos Navarro
# Date: 2025-12-03
# DESCRIPTION:
#   This script performs a correlation analysis among environmental 
#   predictors in point of puestos ocurrence and pseudoabsences 
#   and evaluates variable importance using a Random Forest model.
#   It combines correlation and importance plots into one figure.
# ============================================================

# --- Load required packages ---
library(tidyverse)
library(corrplot)
library(randomForest)
library(cowplot)

# --- Load dataset ---
df <- read.delim("Environmental_Variables.csv", sep = ",")

# --- Data cleaning ---
# Remove unnecessary columns
df <- df %>%
  dplyr::select(-c("system.index", ".geo"))

# Convert 'presence' to a factor (0 = Absence, 1 = Presence)
df$presence <- factor(df$presence, 
                      levels = c(0, 1), 
                      labels = c("Absence", "Presence"))

# --- Select numeric variables for correlation ---
numeric_vars <- df %>% 
  dplyr::select(NDVI, Precipitation, Cost_distance, DEM, Slope, LST, NBR, NDSI, NDWI)

# Rename column for readability
colnames(numeric_vars) <- gsub("Cost_distance", "Cost distance", colnames(numeric_vars))

# --- Compute Pearson correlation matrix ---
cor_matrix <- cor(numeric_vars, method = "pearson")

# --- Correlation plot ---
corr_plot <- corrplot(cor_matrix, 
                      method = "color", 
                      type = "upper",
                      tl.col = "black", 
                      tl.srt = 45, 
                      addCoef.col = "black",
                      tl.cex = 2,
                      number.cex = 1, 
                      cl.cex = 1.2)


# --- Random Forest model ---
set.seed(124)
rf_model <- randomForest(presence ~ NDVI + Precipitation + Cost_distance + LST + 
                           Slope + DEM + NBR, 
                         data = df, 
                         importance = TRUE)

# --- Variable importance ---
importance_df <- as.data.frame(importance(rf_model))
importance_df$Variable <- rownames(importance_df)
importance_df$Variable <- gsub("Cost_distance", "Cost distance", importance_df$Variable)

# Sort by Mean Decrease Gini
importance_df <- importance_df[order(-importance_df$MeanDecreaseGini), ]

# --- Variable importance plot ---
importance_plot <- ggplot(importance_df, aes(x = reorder(Variable, MeanDecreaseGini), 
                                             y = MeanDecreaseGini)) +
  geom_col(aes(fill = MeanDecreaseGini), width = 0.7) +
  coord_flip() +
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  labs(title = "Variable Importance",
       subtitle = "Measured by Mean Decrease Gini",
       x = "",
       y = "") +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.y = element_blank(),
        axis.title = element_text(size = 5),
        axis.text = element_text(size = 20),
        panel.grid = element_blank(),
        axis.text.x = element_text(size = 22),
        axis.text.y = element_text(size = 22),
        plot.title = element_text(size = 28),
        plot.subtitle = element_text(size = 20))

print(importance_plot)

# --- Combine both plots using cowplot ---
# Convert corrplot (base graphics) to an image for combination
# Save the correlation plot first
png("figures/correlation_matrix.png", width = 1200, height = 900, res = 150)
corrplot(cor_matrix, method = "color", type = "upper",
         tl.col = "black", tl.srt = 45, addCoef.col = "black", number.cex = 1.2, tl.cex = 1.8, cl.cex = 1.6)
dev.off()

# Import the saved correlation plot
correlation_img <- cowplot::ggdraw() + 
  draw_image("figures/correlation_matrix.png")

# Combine both plots vertically
combined_plot <- plot_grid(
  correlation_img,
  importance_plot,
  labels = c("a)", "b)"),
  ncol = 2,
  label_size = 26,
  rel_heights = c(1, 1.5)
)

combined_plot

plot_grid(correlation_img, importance_plot, labels = c("a)", "b)"), ncol = 2)

# --- Save final figure ---
ggsave("figures/Figure_6_variable_importance_and_correlation.png",
       combined_plot,
       width = 16, height = 8, dpi = 300)


# ===========================================================================
# END OF SCRIPT
# ============================================================================
