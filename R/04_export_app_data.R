# Copy the result tables the dashboard needs into app/data
dir.create("app/data", showWarnings = FALSE, recursive = TRUE)
for (f in c("effect_sizes", "pca_scores", "pca_variance", "corr_mean_features", "linear_regression_coefficients", "linear_regression_performance",
            "linear_fit_points", "logistic_coefficients", "logistic_final_model", "logistic_performance", "model_comparison", "oof_predictions",
            "roc_points", "calibration", "feature_importance", "auc_vs_features", "model_meta"))
  file.copy(file.path("outputs", paste0(f, ".csv")), file.path("app/data", paste0(f, ".csv")), overwrite = TRUE)
file.copy("data/breast_cancer_wisconsin.csv", "app/data/breast_cancer_wisconsin.csv", overwrite = TRUE)
cat("Exported", length(list.files("app/data")), "files to app/data\n")
