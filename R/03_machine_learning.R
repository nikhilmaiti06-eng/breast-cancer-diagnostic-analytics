# Machine learning benchmark with repeated stratified 5-fold cross-validation (n = 569 is too small for one hold-out split)
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(glmnet); library(ranger); library(gbm); library(pROC)})
source("R/00_data.R")
d <- load_bc(); fc <- feat_cols(d); y <- d$malignant; n <- nrow(d)
REPEATS <- 5; K <- 5
models <- c("Compact logistic", "Lasso logistic", "Random forest", "Gradient boosting")

fit_predict <- function(m, tr, te) {
  if (m == "Compact logistic") {
    mu <- sapply(tr[COMPACT], mean); sg <- sapply(tr[COMPACT], sd)
    sc <- function(x) as.data.frame(scale(x[COMPACT], mu, sg))
    a <- sc(tr); a$malignant <- tr$malignant
    f <- suppressWarnings(glm(malignant ~ ., data = a, family = binomial))
    return(suppressWarnings(predict(f, sc(te), type = "response")))
  }
  if (m == "Lasso logistic") {
    f <- cv.glmnet(as.matrix(tr[fc]), tr$malignant, family = "binomial", alpha = 1, nfolds = 5, standardize = TRUE)
    return(as.numeric(predict(f, as.matrix(te[fc]), s = "lambda.1se", type = "response")))
  }
  if (m == "Random forest") {
    f <- ranger(x = tr[fc], y = factor(tr$malignant), probability = TRUE, num.trees = 500, seed = 7)
    return(predict(f, te[fc])$predictions[, "1"])
  }
  f <- gbm(malignant ~ ., data = tr[c(fc, "malignant")], distribution = "bernoulli", n.trees = 300, interaction.depth = 3,
           shrinkage = 0.05, bag.fraction = 0.7, cv.folds = 0, verbose = FALSE)
  predict(f, te[fc], n.trees = 300, type = "response")
}

oof <- array(NA_real_, c(n, length(models), REPEATS), dimnames = list(NULL, models, NULL))
rep_auc <- matrix(NA, REPEATS, length(models), dimnames = list(NULL, models))
for (r in 1:REPEATS) {
  fid <- make_folds(y, K, seed = 100 + r)
  for (k in 1:K) { tr <- d[fid != k, ]; te <- d[fid == k, ]
    for (m in models) oof[fid == k, m, r] <- fit_predict(m, tr, te) }
  for (m in models) rep_auc[r, m] <- auc_of(y, oof[, m, r])
  cat("repeat", r, "done\n")
}
P <- apply(oof, c(1, 2), mean)   # average out-of-fold probability across repeats
comp <- do.call(rbind, lapply(models, function(m) {
  mt <- metrics_at(y, P[, m], 0.5)
  data.frame(model = m, auc = auc_of(y, P[, m]), auc_cv_mean = mean(rep_auc[, m]), auc_cv_sd = sd(rep_auc[, m]),
             gini = 2 * auc_of(y, P[, m]) - 1, ks = ks_of(y, P[, m]), brier = mean((P[, m] - y)^2),
             accuracy = mt$acc, sensitivity = mt$sens, specificity = mt$spec, false_negatives = mt$fn, false_positives = mt$fp)
}))
best <- comp$model[which.max(comp$auc_cv_mean)]
write.csv(comp, "outputs/model_comparison.csv", row.names = FALSE)
oofdf <- data.frame(diagnosis = d$diagnosis, malignant = y, P, check.names = FALSE); write.csv(oofdf, "outputs/oof_predictions.csv", row.names = FALSE)
roc_pts <- do.call(rbind, lapply(models, function(m) { r <- roc(y, P[, m], quiet = TRUE, direction = "<")
  data.frame(model = m, fpr = 1 - r$specificities, tpr = r$sensitivities)[seq(1, length(r$sensitivities), length.out = min(120, length(r$sensitivities))), ] }))
write.csv(roc_pts, "outputs/roc_points.csv", row.names = FALSE)

# Calibration of each model's out-of-fold probabilities
cal <- do.call(rbind, lapply(models, function(m) {
  bins <- cut(P[, m], c(-.001, .05, .2, .4, .6, .8, .95, 1.001), labels = c("0-5%", "5-20%", "20-40%", "40-60%", "60-80%", "80-95%", "95-100%"))
  data.frame(bin = bins, p = P[, m], y = y) %>% group_by(bin) %>% summarise(n = n(), predicted = mean(p), observed = mean(y), .groups = "drop") %>% mutate(model = m) }))
write.csv(cal, "outputs/calibration.csv", row.names = FALSE)

# Importance: random forest permutation on the full data, plus lasso coefficients
rf_full <- ranger(x = d[fc], y = factor(y), probability = TRUE, num.trees = 1000, importance = "permutation", seed = 7)
imp <- data.frame(feature = names(rf_full$variable.importance), importance = as.numeric(rf_full$variable.importance)) %>% arrange(desc(importance))
write.csv(imp, "outputs/feature_importance.csv", row.names = FALSE)
cvl <- cv.glmnet(as.matrix(d[fc]), y, family = "binomial", alpha = 1, nfolds = 10); cf <- as.matrix(coef(cvl, s = "lambda.1se"))
lasso_kept <- sum(cf[-1, 1] != 0)

# Fewest features needed: AUC of random forest using top-k features (by permutation importance), 5-fold CV
topk <- sapply(c(1, 2, 3, 5, 8, 12, 20, 30), function(k) { fv <- imp$feature[1:k]; fid <- make_folds(y, 5, 55); p <- numeric(n)
  for (kk in 1:5) { f <- ranger(x = d[fid != kk, fv, drop = FALSE], y = factor(y[fid != kk]), probability = TRUE, num.trees = 300, seed = 3)
    p[fid == kk] <- predict(f, d[fid == kk, fv, drop = FALSE])$predictions[, "1"] }; auc_of(y, p) })
write.csv(data.frame(k = c(1, 2, 3, 5, 8, 12, 20, 30), auc = topk), "outputs/auc_vs_features.csv", row.names = FALSE)

write.csv(data.frame(best_model = best, n = n, repeats = REPEATS, folds = K, lasso_features_kept = lasso_kept), "outputs/model_meta.csv", row.names = FALSE)
sink("outputs/ml_summary.txt"); cat("Repeated", K, "-fold CV x", REPEATS, "\n"); print(comp, digits = 3); cat("\nBest:", best, "\nLasso kept", lasso_kept, "of 30 features\n")
cat("\nTop 8 features (RF permutation):\n"); print(head(imp, 8), digits = 3); cat("\nAUC with top-k features:\n"); print(data.frame(k = c(1, 2, 3, 5, 8, 12, 20, 30), auc = round(topk, 4)))
print(cal, digits = 3); sink()

ggsave("figures/08_roc_curves.png", ggplot(roc_pts, aes(fpr, tpr, colour = model)) + geom_abline(linetype = 2, colour = "grey60") + geom_line(linewidth = 1) +
  labs(title = "ROC curves (out-of-fold)", x = "False positive rate", y = "True positive rate", colour = NULL) + theme(legend.position = "bottom"), width = 6.5, height = 5, dpi = 150)
ggsave("figures/09_feature_importance.png", imp %>% slice_head(n = 12) %>% mutate(feature = reorder(nice(feature), importance)) %>%
  ggplot(aes(feature, importance)) + geom_col(fill = "#6a1b9a") + coord_flip() + labs(title = "Random forest permutation importance", x = NULL, y = "Drop in accuracy when shuffled"), width = 7, height = 4.5, dpi = 150)
ggsave("figures/10_auc_vs_features.png", ggplot(data.frame(k = c(1, 2, 3, 5, 8, 12, 20, 30), auc = topk), aes(k, auc)) + geom_line(colour = "#6a1b9a") + geom_point(size = 3, colour = "#c2185b") +
  labs(title = "How many measurements are really needed?", x = "Number of top features used", y = "Cross-validated AUC"), width = 6.5, height = 4, dpi = 150)
cat(readLines("outputs/ml_summary.txt"), sep = "\n")
