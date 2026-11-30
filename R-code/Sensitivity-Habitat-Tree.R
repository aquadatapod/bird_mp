# ==============================================================================
# TECHNICAL OVERVIEW: FINE SCALE HABITAT SENSITIVITY TREE
# ==============================================================================
# Prerequisite: Ensure that `tree_dat` is loaded in your R environment from 
# prior preprocessing and data aggregation scripts.
#
# Methodological Summary:
# To verify that collapsing primary foraging habitats into binary aquatic 
# versus terrestrial categories did not artificially force initial splits 
# or obscure fine scale ecological variation, we refitted the recursive 
# partitioning regression tree (using the ANOVA method implemented in rpart) 
# with the uncollapsed, multi category habitat classification alongside all 
# morphological and ecological predictors. Model fitting was constrained 
# using a minimum split size of 10 observations, minimum terminal bucket size 
# of 5 observations, maximum tree depth of 4, complexity parameter threshold 
# of 0.005, and 10 fold cross validation to evaluate predictive stability.
# ==============================================================================

library(rpart)
library(rpart.plot)
library(here)

# 1. Run decision tree using the full multi category Habitat factor
# (without collapsing into binary aquatic versus terrestrial categories)
fine_habitat_tree <- rpart(
  logMP ~ distinctiveness + Beak.Length_Culmen + Wing.Length + Mass + Migration + Habitat + Trophic.Niche,
  data = tree_dat,
  method = "anova",
  control = rpart.control(
    minsplit = 10,
    minbucket = 5,
    cp = 0.005,
    maxdepth = 4,
    xval = 10
  )
)

# 2. Print complexity parameter table and variable importance to verify stability
cat("\n=== FINE SCALE HABITAT SENSITIVITY CP TABLE ===\n")
print(fine_habitat_tree$cptable)

cat("\n=== VARIABLE IMPORTANCE (Fine Scale Tree) ===\n")
print(fine_habitat_tree$variable.importance)

# 3. Export standalone Fine Scale Decision Tree Plot PDF for Supplementary Material
if (!dir.exists(here("output"))) {
  dir.create(here("output"), recursive = TRUE)
}

pdf(here("output", "Figure_S_Fine_Habitat_Tree.pdf"), width = 10, height = 7)
rpart.plot(
  fine_habitat_tree,
  type = 4,
  extra = 101,
  box.palette = "-RdBu",
  shadow.col = "gray",
  nn = FALSE,
  fallen.leaves = TRUE,
  main = "Fine scale habitat decision tree sensitivity analysis",
  sub = paste("Multi category habitat classification (N =", nrow(tree_dat), "species)")
)
dev.off()

cat("\nFine scale habitat sensitivity tree generated and saved to /output/Figure_S_Fine_Habitat_Tree.pdf\n")