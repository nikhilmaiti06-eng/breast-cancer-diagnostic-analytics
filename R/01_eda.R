# Exploratory analysis: balance, effect sizes, correlation, PCA
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})
source("R/00_data.R")
dir.create("figures", showWarnings = FALSE); dir.create("outputs", showWarnings = FALSE)
d <- load_bc(); fc <- feat_cols(d)
theme_set(theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold", colour = "#3a1c3f")))
pal <- c(Benign = "#2a9d8f", Malignant = "#c2185b")

sink("outputs/eda_summary.txt")
cat("Rows:", nrow(d), " Features:", length(fc), " Missing values:", sum(is.na(d)), "\n")
print(table(d$diagnosis)); print(round(prop.table(table(d$diagnosis)), 3))

# Effect sizes: Cohen's d and Welch t-test per feature
eff <- lapply(fc, function(v) {
  a <- d[[v]][d$malignant == 1]; b <- d[[v]][d$malignant == 0]
  sp <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) / (length(a) + length(b) - 2))
  data.frame(feature = v, group = feat_group(v), mean_benign = mean(b), mean_malignant = mean(a),
             cohens_d = (mean(a) - mean(b)) / sp, p_value = t.test(a, b)$p.value)
}) %>% bind_rows() %>% arrange(desc(abs(cohens_d)))
cat("\nTop effect sizes (Cohen's d, malignant minus benign):\n"); print(head(eff, 10), digits = 3)
write.csv(eff, "outputs/effect_sizes.csv", row.names = FALSE)

# Correlation among the ten mean features
cm <- cor(d[paste0(FEATURES, "_mean")])
cat("\nCorrelation radius/perimeter/area (mean):", round(cm["radius_mean", "perimeter_mean"], 3), round(cm["radius_mean", "area_mean"], 3), "\n")
cat("Pairs with |r| > 0.9 among all 30 features:", sum(abs(cor(d[fc])[upper.tri(cor(d[fc]))]) > 0.9), "of", choose(30, 2), "\n")

# PCA
pc <- prcomp(d[fc], scale. = TRUE); ve <- pc$sdev^2 / sum(pc$sdev^2)
cat("\nVariance explained: PC1", round(ve[1], 3), " PC2", round(ve[2], 3), " first 5:", round(sum(ve[1:5]), 3), " first 10:", round(sum(ve[1:10]), 3), "\n")
cat("Components needed for 95% variance:", which(cumsum(ve) >= 0.95)[1], "\n")
sink()
sc <- data.frame(pc$x[, 1:3], diagnosis = d$diagnosis); write.csv(sc, "outputs/pca_scores.csv", row.names = FALSE)
write.csv(data.frame(pc = 1:length(ve), var = ve, cum = cumsum(ve)), "outputs/pca_variance.csv", row.names = FALSE)
write.csv(as.data.frame(cm) %>% mutate(row = rownames(cm)), "outputs/corr_mean_features.csv", row.names = FALSE)

# Figures
ggsave("figures/01_class_balance.png", ggplot(d, aes(diagnosis, fill = diagnosis)) + geom_bar(width = .6) +
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -.4) + scale_fill_manual(values = pal) +
  labs(title = "Diagnosis balance (569 biopsies)", x = NULL, y = "Patients") + theme(legend.position = "none"), width = 5, height = 4, dpi = 150)
top <- head(eff$feature, 6)
ggsave("figures/02_top_features.png", d %>% select(diagnosis, all_of(top)) %>% pivot_longer(-diagnosis) %>%
  ggplot(aes(diagnosis, value, fill = diagnosis)) + geom_boxplot(outlier.size = .8) + facet_wrap(~name, scales = "free_y") +
  scale_fill_manual(values = pal) + labs(title = "The six most separating measurements", x = NULL, y = NULL) +
  theme(legend.position = "none"), width = 8, height = 5, dpi = 150)
ggsave("figures/03_effect_sizes.png", eff %>% slice_head(n = 15) %>% mutate(feature = reorder(nice(feature), cohens_d)) %>%
  ggplot(aes(feature, cohens_d)) + geom_col(fill = "#6a1b9a") + coord_flip() +
  labs(title = "Effect size by feature (Cohen's d)", x = NULL, y = "Standardised difference, malignant vs benign"), width = 7, height = 5, dpi = 150)
cmm <- as.data.frame(as.table(cm)); names(cmm) <- c("a", "b", "r")
ggsave("figures/04_correlation.png", ggplot(cmm, aes(nice(a), nice(b), fill = r)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", r)), size = 2.6) +
  scale_fill_gradient2(low = "#2a9d8f", mid = "white", high = "#c2185b", limits = c(-1, 1)) +
  labs(title = "Mean measurements are strongly correlated", x = NULL, y = NULL) + theme(axis.text.x = element_text(angle = 45, hjust = 1)),
  width = 7.5, height = 6, dpi = 150)
ggsave("figures/05_pca.png", ggplot(sc, aes(PC1, PC2, colour = diagnosis)) + geom_point(alpha = .7, size = 1.8) +
  scale_colour_manual(values = pal) + labs(title = sprintf("PCA: two components hold %.0f%% of the variance", 100 * sum(ve[1:2])),
  x = sprintf("PC1 (%.0f%%)", 100 * ve[1]), y = sprintf("PC2 (%.0f%%)", 100 * ve[2])), width = 6.5, height = 4.5, dpi = 150)
cat(readLines("outputs/eda_summary.txt"), sep = "\n")
