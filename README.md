# Breast Cancer Diagnostic Analytics

End-to-end analysis of 569 breast mass biopsies: exploratory analysis, linear and logistic regression, machine learning benchmarks, a cost-based screening threshold, and an interactive R Shiny dashboard.

**Question:** can measurements of cell nuclei from a fine-needle biopsy separate malignant from benign tumours, which measurements matter, and how should a screening threshold be chosen when a missed cancer is far worse than a false alarm?

> Educational analysis of a public research dataset. It is not a medical device and must not be used to diagnose anyone.

## Headline results (repeated 5-fold cross-validation, 5 repeats)

| Model | AUC | Sensitivity at 0.5 | Specificity at 0.5 |
|---|---|---|---|
| Compact logistic (5 predictors) | 0.989 | 0.958 | 0.983 |
| Lasso logistic (30 features) | 0.992 | 0.920 | 0.989 |
| Random forest | 0.989 | 0.929 | 0.975 |
| Gradient boosting | 0.991 | 0.948 | 0.983 |

- 37.3% of the 569 patients have a malignant tumour (212 malignant, 357 benign). No missing values.
- The best single features are about 2.5 standard deviations apart between groups (concave points worst d = 2.69, perimeter worst 2.60, radius worst 2.54).
- Radius, perimeter and area are almost the same measurement (r above 0.98). 21 of the 435 feature pairs have |r| above 0.9, and 10 principal components hold 95% of the variance.
- All four models are within about 0.3 AUC points, which is inside the noise for 569 patients. A five-variable logistic model is as good as gradient boosting and is fully explainable.
- About 8 to 12 features are enough for an AUC near 0.99. One feature alone already gives 0.956.
- Treating a missed cancer as 10 times worse than a false alarm moves the best threshold from 0.50 to about 0.09 to 0.21. For the compact logistic model that cuts missed cancers from 9 to 2 at the price of 26 more false alarms.
- Linear regression of log tumour area on shape and texture measures reaches R-squared 0.82. A malignant tumour is about 31% larger in area than a benign one with the same shape and texture.

## Dashboard preview

![Dashboard tour](images/dashboard_tour.gif)

| Overview | Features |
|---|---|
| ![Overview](images/1_overview.png) | ![Features](images/2_features.png) |
| **Regression** | **Machine learning** |
| ![Regression](images/3_regression.png) | ![Machine learning](images/4_machine_learning.png) |
| **Clinical threshold** | **Patient scorer** |
| ![Clinical threshold](images/5_clinical_threshold.png) | ![Patient scorer](images/6_patient_scorer.png) |

## What is in this repository

| Path | Contents |
|---|---|
| `R/00_data.R` | Loading, feature groups, shared metric helpers |
| `R/01_eda.R` | Class balance, effect sizes, correlation, PCA |
| `R/02_regression.R` | Linear regression (tumour size) and logistic regression (malignancy) |
| `R/03_machine_learning.R` | Lasso, random forest, gradient boosting, cross-validation, calibration, importance |
| `R/04_export_app_data.R` | Copies result tables into the dashboard folder |
| `app/` | The Shiny dashboard (`app.R` and its data) |
| `figures/` | Static charts produced by the scripts |
| `outputs/` | Result tables and text summaries |
| `reports/` | PDF report |
| `data/` | Dataset |

## Method notes

- **Cross-validation instead of one split.** With 569 patients a single hold-out set of about 170 is too noisy, so every model is scored on out-of-fold predictions, repeated five times.
- **Compact logistic model.** One size measure and a few shape and texture measures (area worst, concave points worst, texture worst, smoothness worst, symmetry worst), chosen to avoid collinearity (largest VIF 4.1).
- **Near-separable classes.** Size alone almost separates the groups, so the odds ratio for area worst is huge and unstable (3,461 per standard deviation, interval 336 to 68,000). This is reported openly rather than hidden.
- **Cost-based threshold.** The dashboard lets you set how much worse a missed cancer is than a false alarm and see the best cut-off.

## Run the dashboard

```r
install.packages(c("shiny", "bslib", "plotly", "DT", "dplyr"))
shiny::runApp("app")
```

Rebuild every result from the raw data:

```r
install.packages(c("dplyr", "ggplot2", "tidyr", "pROC", "glmnet", "ranger", "gbm"))
source("R/run_all.R")
```

## Data

Breast Cancer Wisconsin (Diagnostic) Dataset (Wolberg, Street and Mangasarian): 569 biopsies, a diagnosis (malignant or benign) and 30 measurements computed from digitised images of cell nuclei (mean, standard error and worst value of ten features). Original source: https://www.kaggle.com/datasets/uciml/breast-cancer-wisconsin-data , also in the UCI Machine Learning Repository. A copy is kept in this repository (`data/breast_cancer_wisconsin.csv`, column names follow the Kaggle file, without the id column) so the code and dashboard run without a download.

## Limitations

The data come from one study, and the images were taken from patients already referred for biopsy, so the results say little about screening an unselected population. With 569 patients the model differences are not statistically meaningful, and the costs in the threshold tab are illustrative assumptions.

Author: Ritam Kumar Maity, M.Sc. Data Science, Chennai Mathematical Institute.
