# ==============================================================================
# TECHNICAL OVERVIEW: COLLINEARITY AND FUNCTIONAL DISTINCTIVENESS SENSITIVITY
# ==============================================================================
# Prerequisite: Run major preprocessing scripts (e.g., figure-01.R, figure-02.R, 
# or figure-03.R) first so that `trait_final` and `tree_dat` are loaded in your 
# R environment.
#
# Methodological Summary:
# To verify that parameter estimates in multi predictor regressions were not 
# distorted by morphological collinearity or single species leverage, we 
# executed two diagnostic checks:
#   1. Morphological Collinearity Diagnostics: Evaluated pairwise rank 
#      correlation (Spearman's rho) and Variance Inflation Factors (VIF) between 
#      log transformed body mass and log transformed wing length across the 
#      species level dataset to confirm negligible multicollinearity.
#   2. Functional Distinctiveness Independence and Leverage: Compared ordinary 
#      least squares models predicting microplastic burden from functional 
#      distinctiveness alone versus a controlled specification incorporating 
#      body mass, wing length, and primary foraging habitat. Influence 
#      diagnostics (Cook's distance) and targeted inspection of high leverage 
#      taxa (such as Parus major) confirmed parameter stability.
# ==============================================================================

library(car)
library(tidyverse)

# ==============================================================================
# 1. VIF AND COLLINEARITY CHECK FOR BODY MASS AND WING LENGTH
# ==============================================================================

# Fit standard linear model with both mass and wing length
vif_model <- lm(logMP ~ log10_Mass + log10_Wing, data = trait_final)

# Calculate Variance Inflation Factors
vif_values <- vif(vif_model)
cat("\n=== VARIANCE INFLATION FACTORS (VIF) ===\n")
print(vif_values)

# Calculate Spearman correlation between mass and wing length
mass_wing_cor <- cor.test(
  trait_final$log10_Mass,
  trait_final$log10_Wing,
  method = "spearman",
  exact = FALSE
)
cat("\n=== SPEARMAN CORRELATION (Mass vs Wing Length) ===\n")
print(mass_wing_cor)


# ==============================================================================
# 2. SENSITIVITY CHECK: FUNCTIONAL DISTINCTIVENESS VS UNDERLYING TRAITS
# ==============================================================================

# Model comparison
model_dist_only <- lm(logMP ~ distinctiveness, data = tree_dat)
model_controlled <- lm(
  logMP ~ distinctiveness + logMass + Wing.Length + Habitat,
  data = tree_dat
)

cat("\n=== DISTINCTIVENESS MODEL COMPARISON ===\n")
cat("Distinctiveness alone:\n")
print(summary(model_dist_only)$coefficients)

cat("\nControlled for Mass, Wing Length, and Habitat:\n")
print(summary(model_controlled)$coefficients)
cat("===========================================\n")

# Parus major and influence check
parus_check <- tree_dat %>%
  mutate(row_num = row_number()) %>%
  filter(str_detect(Species, "Parus major"))

cat("\n=== PARUS MAJOR INFLUENCE CHECK ===\n")
if (nrow(parus_check) > 0) {
  print(as.data.frame(
    parus_check[, c("Species", "logMP", "distinctiveness", "logMass", "Wing.Length")]
  ))
  
  # Calculate Cook's distance
  cooks_d <- cooks.distance(model_controlled)
  influential_points <- which(cooks_d > (4 / nrow(tree_dat)))
  cat("\nNumber of influential points (Cook's D > 4/n):", length(influential_points), "\n")
} else {
  cat("Parus major not found directly in tree_dat species names.\n")
}
cat("===================================\n")