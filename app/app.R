# Breast Cancer Diagnostic Analytics (R Shiny)
suppressPackageStartupMessages({library(shiny); library(bslib); library(plotly); library(DT); library(dplyr)})
rd <- function(f) read.csv(file.path("data", paste0(f, ".csv")), check.names = FALSE, stringsAsFactors = FALSE)
raw <- rd("breast_cancer_wisconsin"); raw$diagnosis <- factor(raw$diagnosis, levels = c("B", "M"), labels = c("Benign", "Malignant"))
eff <- rd("effect_sizes"); pca <- rd("pca_scores"); pcv <- rd("pca_variance"); cm <- rd("corr_mean_features")
lmc <- rd("linear_regression_coefficients"); lmp <- rd("linear_regression_performance"); lmf <- rd("linear_fit_points")
lgc <- rd("logistic_coefficients"); lgf <- rd("logistic_final_model"); lgp <- rd("logistic_performance")
comp <- rd("model_comparison"); oof <- rd("oof_predictions"); rocp <- rd("roc_points"); cal <- rd("calibration")
imp <- rd("feature_importance"); topk <- rd("auc_vs_features"); meta <- rd("model_meta")
FEATS <- setdiff(names(raw), "diagnosis"); MODELS <- comp$model
plum <- "#3a1c3f"; purple <- "#6a1b9a"; rose <- "#c2185b"; teal <- "#2a9d8f"; grey <- "#8d99ae"
dcol <- c(Benign = teal, Malignant = rose)
nice <- function(x) gsub("_", " ", x)
pct <- function(x, d = 1) paste0(formatC(100 * x, format = "f", digits = d), "%")
kpi <- function(label, value, sub = NULL, color = plum)
  div(class = "kpi", style = paste0("border-top:4px solid ", color), div(class = "kl", label), div(class = "kv", value), if (!is.null(sub)) div(class = "ks", sub))
lay <- function(p) p %>% layout(font = list(family = "Inter, Segoe UI, sans-serif", color = plum), paper_bgcolor = "rgba(0,0,0,0)",
  plot_bgcolor = "rgba(0,0,0,0)", margin = list(l = 55, r = 40, t = 30, b = 60), legend = list(orientation = "h", y = -0.25)) %>% config(displayModeBar = FALSE)
css <- "
body{background:#f7f4f9}
.kpi{background:#fff;border-radius:10px;padding:14px 16px;box-shadow:0 1px 4px rgba(58,28,63,.1);height:100%}
.kl{font-size:.72rem;letter-spacing:.06em;text-transform:uppercase;color:#7a6b80;font-weight:600}
.kv{font-size:1.7rem;font-weight:700;color:#3a1c3f;line-height:1.2}.ks{font-size:.78rem;color:#7a6b80}
.card{border:none!important;box-shadow:0 1px 4px rgba(58,28,63,.1)}.card-header{font-weight:600;background:#fff!important;color:#3a1c3f}
.hero{background:linear-gradient(120deg,#3a1c3f,#8e2a6b);color:#fff;border-radius:12px;padding:18px 24px;margin-bottom:14px}
.hero h2{margin:0;font-weight:700;font-size:1.5rem}.hero p{margin:4px 0 0;opacity:.88}
.pbox{text-align:center;padding:18px;border-radius:12px;color:#fff}.pbox .big{font-size:3.2rem;font-weight:800;line-height:1}
.note{font-size:.82rem;color:#7a6b80}.warn{background:#fff4e5;border-left:4px solid #edae49;padding:8px 12px;border-radius:6px;font-size:.82rem;color:#5c4a1f}"

ui <- page_navbar(
  title = "Breast Cancer Diagnostics", theme = bs_theme(version = 5, primary = purple, base_font = font_google("Inter", local = FALSE)),
  header = tags$head(tags$style(css)), fillable = FALSE,
  nav_panel("Overview",
    div(class = "hero", h2("Can cell measurements tell benign from malignant?"),
        p("569 fine-needle biopsies of breast masses. Ten measurements of each cell nucleus, summarised three ways, give 30 features per patient.")),
    layout_columns(col_widths = c(3, 3, 3, 3), uiOutput("k1"), uiOutput("k2"), uiOutput("k3"), uiOutput("k4")),
    layout_columns(col_widths = c(7, 5), class = "mt-3",
      card(card_header("Feature explorer"),
        layout_columns(col_widths = c(6, 6), selectInput("xv", "X axis", FEATS, "area_worst"), selectInput("yv", "Y axis", FEATS, "concave_points_worst")),
        plotlyOutput("p_scatter", height = 360)),
      card(card_header("Distribution of the X feature"), plotlyOutput("p_box", height = 300),
           p(class = "note", "Boxes show the middle 50% of patients in each group."))),
    layout_columns(col_widths = c(6, 6), class = "mt-3",
      card(card_header("PCA: all 30 features on two axes"), plotlyOutput("p_pca", height = 330)),
      card(card_header("Variance explained by components"), plotlyOutput("p_scree", height = 330),
           p(class = "note", "Strongly correlated measurements carry the same information, so a few components summarise most of it."))),
    div(class = "warn mt-3", "Educational analysis of a public research dataset. It is not a medical device and must not be used to diagnose anyone.")),
  nav_panel("Features",
    layout_columns(col_widths = c(6, 6),
      card(card_header("Effect size: how strongly each feature separates the groups"),
        sliderInput("topn", "Show top", 5, 30, 15, 1), plotlyOutput("p_eff", height = 480),
        p(class = "note", "Cohen's d is the gap between group means in standard deviations. Above 0.8 is large; here the best features exceed 2.5.")),
      card(card_header("Correlation of the ten mean measurements"), plotlyOutput("p_corr", height = 560),
        p(class = "note", "Radius, perimeter and area are almost perfectly correlated (r above 0.98), so a regression should include only one of them."))),
    card(class = "mt-3", card_header("Effect size table"), DTOutput("t_eff"))),
  nav_panel("Regression",
    layout_columns(col_widths = c(6, 6),
      card(card_header("Logistic regression: odds of malignancy per 1 SD increase"), plotlyOutput("p_or", height = 340), uiOutput("lg_box"),
        p(class = "note", "Odds ratio above 1 raises the odds of malignancy. The huge range for area worst is a sign that the two groups are almost perfectly separable on size, which makes the exact odds ratio unstable.")),
      card(card_header("Linear regression: what explains tumour size (log area)?"), uiOutput("lm_box"), plotlyOutput("p_lm", height = 300))),
    card(class = "mt-3", card_header("Linear regression coefficients"), DTOutput("t_lm"),
      p(class = "note mt-2", "Percent effect is the change in tumour area for a one-unit change in the predictor, other things equal. Fractal dimension has a large negative coefficient because its values are tiny (about 0.06)."))),
  nav_panel("Machine learning",
    layout_columns(col_widths = c(5, 7),
      card(card_header("Model comparison (5-fold cross-validation, repeated 5 times)"), DTOutput("t_comp"),
        p(class = "note mt-2", "All four models are within about 0.3 AUC points of each other. With only 569 patients, differences this small are within noise, so the simple, explainable logistic model is a fair choice.")),
      card(card_header("ROC curves (out-of-fold predictions)"), plotlyOutput("p_roc", height = 380))),
    layout_columns(col_widths = c(4, 4, 4), class = "mt-3",
      card(card_header("Random forest feature importance"), plotlyOutput("p_imp", height = 340)),
      card(card_header("How many features are needed?"), plotlyOutput("p_k", height = 340),
        p(class = "note", "AUC reaches about 0.99 by 8 to 12 features.")),
      card(card_header("Calibration"), selectInput("calm", NULL, MODELS, "Compact logistic"), plotlyOutput("p_cal", height = 280)))),
  nav_panel("Clinical threshold",
    layout_columns(col_widths = c(3, 9),
      card(card_header("Screening policy"),
        selectInput("tm", "Model", MODELS, comp$model[which.max(comp$auc_cv_mean)]),
        sliderInput("cr", "A missed cancer costs this many times a false alarm", 1, 30, 10, 1),
        sliderInput("tcut", "Flag as malignant if probability is at least", 0.05, 0.95, 0.5, 0.01),
        p(class = "note", "Missing a cancer is far worse than a false alarm that leads to a further test, so a lower threshold is usually chosen. Results use out-of-fold predictions for all 569 patients.")),
      div(layout_columns(col_widths = c(3, 3, 3, 3), uiOutput("c1"), uiOutput("c2"), uiOutput("c3"), uiOutput("c4")),
        layout_columns(col_widths = c(7, 5), class = "mt-3",
          card(card_header("Total cost by threshold"), plotlyOutput("p_cost", height = 320)),
          card(card_header("Confusion matrix at this threshold"), plotlyOutput("p_conf", height = 320)))))),
  nav_panel("Patient scorer",
    layout_columns(col_widths = c(4, 8),
      card(card_header("Enter measurements (worst values of a biopsy)"),
        uiOutput("sliders"), actionButton("rst", "Reset to typical patient", class = "btn-sm btn-outline-secondary mt-2")),
      div(layout_columns(col_widths = c(5, 7), uiOutput("pbox"), card(card_header("What pushes the probability up or down"), plotlyOutput("p_contrib", height = 260))),
        div(class = "warn mt-3", "Illustration of the logistic model for teaching. Not a diagnostic tool.")))),
  nav_panel("Data",
    card(card_header("Dataset"), p("Breast Cancer Wisconsin (Diagnostic) Dataset: Wolberg, Street and Mangasarian. Original source on Kaggle: ",
      a("kaggle.com/datasets/uciml/breast-cancer-wisconsin-data", href = "https://www.kaggle.com/datasets/uciml/breast-cancer-wisconsin-data", target = "_blank"), ". Also in the UCI Machine Learning Repository."),
      DTOutput("t_data")))
)

server <- function(input, output, session) {
  best <- meta$best_model; bc <- comp[comp$model == best, ]
  output$k1 <- renderUI(kpi("Patients", nrow(raw), "fine-needle biopsies"))
  output$k2 <- renderUI(kpi("Malignant", pct(mean(raw$diagnosis == "Malignant")), paste(sum(raw$diagnosis == "Malignant"), "of", nrow(raw)), rose))
  output$k3 <- renderUI(kpi("Best AUC", sprintf("%.3f", bc$auc_cv_mean), paste(best, "(cross-validated)"), purple))
  output$k4 <- renderUI(kpi("Features needed", "8 to 12", "of 30 for AUC near 0.99", teal))
  output$p_scatter <- renderPlotly({ x <- input$xv; y <- input$yv
    plot_ly(raw, x = ~get(x), y = ~get(y), color = ~diagnosis, colors = dcol, type = "scatter", mode = "markers",
            marker = list(size = 7, opacity = .7), text = ~diagnosis, hoverinfo = "text+x+y") %>% lay() %>% layout(xaxis = list(title = nice(x)), yaxis = list(title = nice(y))) })
  output$p_box <- renderPlotly({ x <- input$xv; plot_ly(raw, y = ~get(x), color = ~diagnosis, colors = dcol, type = "box") %>% lay() %>% layout(yaxis = list(title = nice(x))) })
  output$p_pca <- renderPlotly(plot_ly(pca, x = ~PC1, y = ~PC2, color = ~diagnosis, colors = dcol, type = "scatter", mode = "markers", marker = list(size = 7, opacity = .7)) %>%
    lay() %>% layout(xaxis = list(title = sprintf("PC1 (%.0f%%)", 100 * pcv$var[1])), yaxis = list(title = sprintf("PC2 (%.0f%%)", 100 * pcv$var[2]))))
  output$p_scree <- renderPlotly(plot_ly(pcv[1:10, ], x = ~pc) %>% add_bars(y = ~var, name = "Each component", marker = list(color = purple)) %>%
    add_lines(y = ~cum, name = "Cumulative", line = list(color = rose)) %>% lay() %>% layout(xaxis = list(title = "Component", dtick = 1), yaxis = list(title = "Share of variance", tickformat = ".0%")))
  output$p_eff <- renderPlotly({ e <- head(eff, input$topn); e$feature <- factor(nice(e$feature), levels = rev(nice(e$feature)))
    plot_ly(e, x = ~cohens_d, y = ~feature, type = "bar", orientation = "h", marker = list(color = purple), hovertemplate = "%{y}: d = %{x:.2f}<extra></extra>") %>% lay() %>% layout(xaxis = list(title = "Cohen's d"), yaxis = list(title = "")) })
  output$p_corr <- renderPlotly({ m <- as.matrix(cm[, setdiff(names(cm), "row")]); rownames(m) <- cm$row
    plot_ly(x = nice(colnames(m)), y = nice(rownames(m)), z = m, type = "heatmap", zmin = -1, zmax = 1,
      colorscale = list(c(0, teal), c(.5, "#ffffff"), c(1, rose)), hovertemplate = "%{y} vs %{x}: %{z:.2f}<extra></extra>") %>% lay() %>% layout(margin = list(l = 130, b = 130)) })
  output$t_eff <- renderDT({ e <- eff; e$feature <- nice(e$feature); e$mean_benign <- signif(e$mean_benign, 3); e$mean_malignant <- signif(e$mean_malignant, 3)
    e$cohens_d <- round(e$cohens_d, 2); e$p_value <- signif(e$p_value, 2); datatable(e, rownames = FALSE, options = list(pageLength = 8, dom = "tip")) })
  output$p_or <- renderPlotly({ g <- lgc[order(lgc$odds_ratio), ]; g$term <- factor(nice(g$term), levels = nice(g$term))
    plot_ly(g, x = ~odds_ratio, y = ~term, type = "scatter", mode = "markers", marker = list(color = purple, size = 10),
      error_x = list(type = "data", symmetric = FALSE, array = g$hi - g$odds_ratio, arrayminus = g$odds_ratio - g$lo, color = "#9e7ab0"),
      hovertemplate = "%{y}: OR %{x:.1f}<extra></extra>") %>% lay() %>% layout(xaxis = list(title = "Odds ratio (log scale)", type = "log"), yaxis = list(title = "")) })
  output$lg_box <- renderUI(div(class = "note", sprintf("McFadden R-squared %.2f; largest VIF %.1f (no worrying collinearity among the five predictors).", lgp$mcfadden_r2, lgp$max_vif)))
  output$lm_box <- renderUI(layout_columns(col_widths = c(4, 4, 4), kpi("R-squared", sprintf("%.2f", lmp$r2), "of variation in log area", purple),
    kpi("Residual SD", sprintf("%.2f", lmp$rmse_log), "log units, about 21% error", plum), kpi("Max VIF", sprintf("%.1f", lmp$max_vif), "no collinearity problem", teal)))
  output$p_lm <- renderPlotly({ lo <- range(c(lmf$fitted, lmf$actual)); plot_ly(lmf, x = ~fitted, y = ~actual, color = ~diagnosis, colors = dcol, type = "scatter", mode = "markers", marker = list(size = 6, opacity = .7)) %>%
    add_lines(x = lo, y = lo, inherit = FALSE, line = list(color = grey, dash = "dash"), showlegend = FALSE) %>% lay() %>% layout(xaxis = list(title = "Fitted log(area)"), yaxis = list(title = "Actual log(area)")) })
  output$t_lm <- renderDT({ t <- lmc; t$term <- nice(t$term); t[, 2:4] <- round(t[, 2:4], 3); t$p_value <- ifelse(t$p_value < 0.001, "<0.001", as.character(signif(t$p_value, 2))); t$pct_effect <- ifelse(t$term == "(Intercept)", NA, round(t$pct_effect, 1))
    names(t) <- c("Term", "Estimate", "CI low", "CI high", "p-value", "% area change per +1 unit")
    datatable(t, rownames = FALSE, options = list(dom = "t", pageLength = 10)) })
  output$t_comp <- renderDT({ t <- comp[, c("model", "auc_cv_mean", "auc_cv_sd", "sensitivity", "specificity", "brier")]
    names(t) <- c("Model", "AUC", "AUC SD", "Sensitivity", "Specificity", "Brier"); t[, -1] <- round(t[, -1], 3); datatable(t, rownames = FALSE, options = list(dom = "t")) })
  output$p_roc <- renderPlotly(plot_ly(rocp, x = ~fpr, y = ~tpr, color = ~model, type = "scatter", mode = "lines", line = list(width = 2.5)) %>%
    add_lines(x = c(0, 1), y = c(0, 1), inherit = FALSE, line = list(color = grey, dash = "dash"), showlegend = FALSE) %>% lay() %>% layout(xaxis = list(title = "False positive rate"), yaxis = list(title = "True positive rate")))
  output$p_imp <- renderPlotly({ i <- head(imp, 10); i$feature <- factor(nice(i$feature), levels = rev(nice(i$feature)))
    plot_ly(i, x = ~importance, y = ~feature, type = "bar", orientation = "h", marker = list(color = purple)) %>% lay() %>% layout(xaxis = list(title = "Importance"), yaxis = list(title = ""), margin = list(l = 140)) })
  output$p_k <- renderPlotly(plot_ly(topk, x = ~k, y = ~auc, type = "scatter", mode = "lines+markers", line = list(color = purple), marker = list(color = rose, size = 9)) %>%
    lay() %>% layout(xaxis = list(title = "Top features used"), yaxis = list(title = "Cross-validated AUC", range = c(.94, 1))))
  output$p_cal <- renderPlotly({ c <- cal[cal$model == input$calm, ]
    plot_ly(c, x = ~predicted, y = ~observed, type = "scatter", mode = "markers", size = ~n, marker = list(color = purple, sizemode = "area", sizeref = 2 * max(c$n) / 900), text = ~paste(bin, "n =", n), hoverinfo = "text") %>%
      add_lines(x = c(0, 1), y = c(0, 1), inherit = FALSE, line = list(color = grey, dash = "dash"), showlegend = FALSE) %>% lay() %>% layout(xaxis = list(title = "Predicted", range = c(-.05, 1.05)), yaxis = list(title = "Observed", range = c(-.05, 1.05)), showlegend = FALSE) })
  # Clinical threshold
  tm <- reactive({ p <- oof[[input$tm]]; y <- oof$malignant
    list(p = p, y = y, res = function(cut) { pr <- as.integer(p >= cut); c(tp = sum(pr == 1 & y == 1), fn = sum(pr == 0 & y == 1), fp = sum(pr == 1 & y == 0), tn = sum(pr == 0 & y == 0)) }) })
  output$c1 <- renderUI({ r <- tm()$res(input$tcut); kpi("Sensitivity", pct(r["tp"] / (r["tp"] + r["fn"])), "cancers caught", rose) })
  output$c2 <- renderUI({ r <- tm()$res(input$tcut); kpi("Specificity", pct(r["tn"] / (r["tn"] + r["fp"])), "benign cleared", teal) })
  output$c3 <- renderUI({ r <- tm()$res(input$tcut); kpi("Missed cancers", r["fn"], paste(r["fp"], "false alarms"), plum) })
  output$c4 <- renderUI({ r <- tm()$res(input$tcut); kpi("Total cost", r["fn"] * input$cr + r["fp"], "false-alarm units", purple) })
  output$p_cost <- renderPlotly({ cuts <- seq(0.02, 0.98, 0.01); t <- tm(); cost <- sapply(cuts, function(c) { r <- t$res(c); r["fn"] * input$cr + r["fp"] })
    d <- data.frame(cut = cuts, cost = cost); bi <- which.min(d$cost)
    plot_ly(d, x = ~cut, y = ~cost, type = "scatter", mode = "lines", line = list(color = purple, width = 3), name = "Cost") %>%
      add_markers(x = d$cut[bi], y = d$cost[bi], marker = list(color = teal, size = 12), name = sprintf("Lowest cost at %.2f", d$cut[bi])) %>%
      add_lines(x = rep(input$tcut, 2), y = c(0, max(cost)), line = list(color = rose, dash = "dash"), name = "Your threshold") %>% lay() %>%
      layout(xaxis = list(title = "Threshold", tickformat = ".0%"), yaxis = list(title = "Total cost")) })
  output$p_conf <- renderPlotly({ r <- tm()$res(input$tcut); z <- matrix(c(r["fn"], r["tp"], r["tn"], r["fp"]), 2, byrow = TRUE)
    plot_ly(x = c("Predicted benign", "Predicted malignant"), y = c("Actually malignant", "Actually benign"), z = z, type = "heatmap",
      colorscale = list(c(0, "#f3e5f5"), c(1, purple)), showscale = FALSE, xgap = 3, ygap = 3,
      text = z, texttemplate = "%{text}", textfont = list(size = 28), hoverinfo = "skip") %>% lay() %>%
      layout(yaxis = list(autorange = "reversed"), margin = list(l = 130, b = 60)) })
  # Patient scorer
  ref <- lgf[lgf$term != "(Intercept)", ]
  output$sliders <- renderUI(tagList(lapply(seq_len(nrow(ref)), function(i) { v <- ref$term[i]; x <- raw[[v]]
    sliderInput(paste0("s_", v), nice(v), min = round(min(x), 3), max = round(max(x), 3), value = round(median(x), 3), step = signif((max(x) - min(x)) / 200, 2)) })))
  observeEvent(input$rst, for (v in ref$term) updateSliderInput(session, paste0("s_", v), value = round(median(raw[[v]]), 3)))
  z_contrib <- reactive({ b <- setNames(lgf$coef, lgf$term); z <- sapply(seq_len(nrow(ref)), function(i) { v <- ref$term[i]; val <- input[[paste0("s_", v)]]; if (is.null(val)) val <- median(raw[[v]]); (val - ref$mean[i]) / ref$sd[i] })
    list(contrib = z * ref$coef, intercept = b["(Intercept)"]) })
  pr <- reactive({ zc <- z_contrib(); 1 / (1 + exp(-(zc$intercept + sum(zc$contrib)))) })
  output$pbox <- renderUI({ p <- pr(); col <- if (p < .2) teal else if (p < .5) "#edae49" else rose
    div(class = "pbox", style = paste0("background:", col), div("Probability of malignancy"), div(class = "big", pct(p, 0)),
        div(if (p < .2) "Low" else if (p < .5) "Intermediate" else "High")) })
  output$p_contrib <- renderPlotly({ zc <- z_contrib(); d <- data.frame(f = nice(ref$term), v = zc$contrib); d$f <- factor(d$f, levels = d$f[order(d$v)])
    plot_ly(d, x = ~v, y = ~f, type = "bar", orientation = "h", marker = list(color = ifelse(d$v > 0, rose, teal))) %>% lay() %>% layout(xaxis = list(title = "Push on log-odds (right = towards malignant)"), yaxis = list(title = ""), margin = list(l = 150)) })
  output$t_data <- renderDT(datatable(raw, rownames = FALSE, options = list(pageLength = 8, scrollX = TRUE)) %>% formatSignif(2:ncol(raw), 4))
}
shinyApp(ui, server)
