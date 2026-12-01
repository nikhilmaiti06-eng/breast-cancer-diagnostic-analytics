# Data loading, feature groups and shared helpers
load_bc <- function(path = "data/breast_cancer_wisconsin.csv") {
  d <- read.csv(path, stringsAsFactors = FALSE)
  d$malignant <- as.integer(d$diagnosis == "M")
  d$diagnosis <- factor(d$diagnosis, levels = c("B", "M"), labels = c("Benign", "Malignant"))
  d
}
FEATURES <- c("radius", "texture", "perimeter", "area", "smoothness", "compactness", "concavity",
              "concave_points", "symmetry", "fractal_dimension")
feat_cols <- function(d) setdiff(names(d), c("diagnosis", "malignant"))
feat_group <- function(x) ifelse(grepl("_mean$", x), "mean", ifelse(grepl("_se$", x), "se", "worst"))
nice <- function(x) gsub("_", " ", x)

# Compact logistic model: one size measure and one shape/texture measure each, to avoid collinearity
COMPACT <- c("area_worst", "concave_points_worst", "texture_worst", "smoothness_worst", "symmetry_worst")

auc_of <- function(y, p) as.numeric(pROC::auc(pROC::roc(y, p, quiet = TRUE, direction = "<")))
metrics_at <- function(y, p, cut = 0.5) {
  pred <- as.integer(p >= cut)
  tp <- sum(pred == 1 & y == 1); tn <- sum(pred == 0 & y == 0); fp <- sum(pred == 1 & y == 0); fn <- sum(pred == 0 & y == 1)
  list(tp = tp, tn = tn, fp = fp, fn = fn, sens = tp / (tp + fn), spec = tn / (tn + fp),
       ppv = ifelse(tp + fp == 0, NA, tp / (tp + fp)), npv = ifelse(tn + fn == 0, NA, tn / (tn + fn)),
       acc = (tp + tn) / length(y))
}
ks_of <- function(y, p) { r <- pROC::roc(y, p, quiet = TRUE, direction = "<"); max(r$sensitivities + r$specificities - 1) }

# Stratified repeated k-fold ids
make_folds <- function(y, k = 5, seed = 1) {
  set.seed(seed); f <- integer(length(y))
  for (cl in unique(y)) { i <- which(y == cl); f[i] <- sample(rep_len(1:k, length(i))) }
  f
}
