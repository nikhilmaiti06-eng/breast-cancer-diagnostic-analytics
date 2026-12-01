# Linear regression (tumour size) and logistic regression (malignancy)
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
source("R/00_data.R")
d <- load_bc()
theme_set(theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold", colour = "#3a1c3f")))

## ---- Linear regression: what explains how large a tumour is? --------------------------
# log(area_mean) on shape and texture measures (size measures themselves are left out on purpose)
lin_x <- c("texture_mean", "smoothness_mean", "concavity_mean", "symmetry_mean", "fractal_dimension_mean")
lm_d <- d[, c("area_mean", lin_x, "malignant")]; lm_d$log_area <- log(lm_d$area_mean)
lm_fit <- lm(log_area ~ . - area_mean, data = lm_d)
s <- summary(lm_fit); ci <- confint(lm_fit)
lm_coef <- data.frame(term = rownames(s$coefficients), estimate = s$coefficients[, 1], lo = ci[, 1], hi = ci[, 2],
                      p_value = s$coefficients[, 4], pct_effect = 100 * (exp(s$coefficients[, 1]) - 1), row.names = NULL)
vif <- sapply(lin_x, function(v) 1 / (1 - summary(lm(reformulate(setdiff(c(lin_x, "malignant"), v), v), data = lm_d))$r.squared))
lm_perf <- data.frame(r2 = s$r.squared, adj_r2 = s$adj.r.squared, rmse_log = sqrt(mean(s$residuals^2)), n = nrow(lm_d), max_vif = max(vif))
write.csv(lm_coef, "outputs/linear_regression_coefficients.csv", row.names = FALSE)
write.csv(lm_perf, "outputs/linear_regression_performance.csv", row.names = FALSE)
write.csv(data.frame(fitted = fitted(lm_fit), actual = lm_d$log_area, diagnosis = d$diagnosis), "outputs/linear_fit_points.csv", row.names = FALSE)

# residual diagnostics
shapiro <- shapiro.test(residuals(lm_fit))
sink("outputs/regression_summary.txt")
cat("=== Linear regression: log(area_mean) ===\n"); print(s); cat("Max VIF:", round(max(vif), 2), "\n")
cat("Shapiro-Wilk on residuals p =", signif(shapiro$p.value, 3), "\n")
cat("\nA malignant tumour is on average", round(lm_coef$pct_effect[lm_coef$term == "malignant"], 1), "% larger in area, other measures equal.\n\n")

## ---- Logistic regression: probability of malignancy ----------------------------------
Z <- d[COMPACT]; mu <- sapply(Z, mean); sdv <- sapply(Z, sd)
Zs <- as.data.frame(scale(Z)); Zs$malignant <- d$malignant
lg <- glm(malignant ~ ., data = Zs, family = binomial)
sl <- summary(lg); cl <- suppressMessages(confint(lg))
lg_coef <- data.frame(term = rownames(sl$coefficients), coef = sl$coefficients[, 1], odds_ratio = exp(sl$coefficients[, 1]),
                      lo = exp(cl[, 1]), hi = exp(cl[, 2]), p_value = sl$coefficients[, 4], row.names = NULL)
lg_coef <- lg_coef[lg_coef$term != "(Intercept)", ]
null <- glm(malignant ~ 1, data = Zs, family = binomial)
mcf <- 1 - as.numeric(logLik(lg)) / as.numeric(logLik(null))
cat("=== Logistic regression (5 standardised predictors) ===\n"); print(sl)
cat("Odds ratios per one standard deviation:\n"); print(data.frame(term = lg_coef$term, round(lg_coef[, c("odds_ratio", "lo", "hi")], 2)), row.names = FALSE)
cat("McFadden R2:", round(mcf, 3), "\n")
vif_l <- sapply(COMPACT, function(v) 1 / (1 - summary(lm(reformulate(setdiff(COMPACT, v), v), data = Zs))$r.squared))
cat("VIF:", paste(names(vif_l), round(vif_l, 2), collapse = "; "), "\n")
sink()
write.csv(lg_coef, "outputs/logistic_coefficients.csv", row.names = FALSE)
# Final model on the original scale for the patient scorer
write.csv(data.frame(term = c("(Intercept)", COMPACT), mean = c(NA, mu), sd = c(NA, sdv), coef = coef(lg)),
          "outputs/logistic_final_model.csv", row.names = FALSE)
write.csv(data.frame(mcfadden_r2 = mcf, aic = AIC(lg), n = nrow(Zs), max_vif = max(vif_l)), "outputs/logistic_performance.csv", row.names = FALSE)

ggsave("figures/06_logistic_odds_ratios.png", lg_coef %>% mutate(term = reorder(nice(term), odds_ratio)) %>%
  ggplot(aes(term, odds_ratio)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(ymin = lo, ymax = hi), colour = "#6a1b9a") + coord_flip() + scale_y_log10() +
  labs(title = "Odds of malignancy per 1 SD increase", x = NULL, y = "Odds ratio (log scale, 95% CI)"), width = 7, height = 4, dpi = 150)
ggsave("figures/07_linear_fit.png", ggplot(data.frame(f = fitted(lm_fit), a = lm_d$log_area, dx = d$diagnosis), aes(f, a, colour = dx)) +
  geom_point(alpha = .7) + geom_abline(colour = "grey40", linetype = 2) + scale_colour_manual(values = c(Benign = "#2a9d8f", Malignant = "#c2185b")) +
  labs(title = sprintf("Linear model: R-squared %.2f for log tumour area", s$r.squared), x = "Fitted log(area)", y = "Actual log(area)", colour = NULL),
  width = 6.5, height = 4.5, dpi = 150)
cat(readLines("outputs/regression_summary.txt"), sep = "\n")
