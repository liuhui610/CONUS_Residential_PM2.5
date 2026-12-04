# ============================================================
# Cin XGBoost + RFE + Bayesian Optimization + SHAP
# ------------------------------------------------------------
# Corresponding manuscript methods:
#   - XGBoost (reg:squarederror) as the core predictor
#   - RFE driven by XGBoost Gain, iteratively removing the least
#     informative variable
#   - Bayesian optimization (GP prior, UCB, kappa = 2.576)
#   - 10-fold cross-validation (RMSE / MAE / NRMSE / R2 / MAPE)
#   - SHAP (predcontrib) for global and directional interpretation
#
# Input data requirements:
#   - CSV containing the target column "Cin"
#   - Predictors are numeric and already Z-score standardized
#   - No non-numeric columns (ID/State/County/Month); see the
#     separate spatiotemporal CV script for those
#   - Cin contains no negative values (no non-negativity
#     post-processing is applied)
#
# Environment: R >= 4.4.2
# ============================================================

# ------------------------- User configuration ----------------
# Modify the paths below for your local environment.
# Do NOT commit real local paths to the repository.
input_csv  <- "data/Cin.csv"          # TODO: local input file
output_dir <- "output/Cin"            # TODO: local output directory
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

SEED                 <- 142   # Global random seed
CUSTOM_FEATURE_COUNT <- 18    # Number of features retained after RFE
N_CORES              <- max(1, parallel::detectCores() - 5)  # Parallel cores

# ------------------------- Packages --------------------------
suppressPackageStartupMessages({
  library(xgboost)
  library(caret)
  library(dplyr)
  library(tidyr)
  library(doParallel)
  library(ParBayesianOptimization)
  library(SHAPforxgboost)
  library(ggplot2)
  library(RColorBrewer)
  library(viridis)
})

# Parallel backend
cl <- makeCluster(N_CORES)
registerDoParallel(cl)
on.exit(stopCluster(cl), add = TRUE)  # Ensure cluster is closed on error

# ------------------------- Utility functions -----------------
# Evaluation metrics (RMSE / MAE / R2 / MAPE / NRMSE)
calculate_metrics <- function(observed, predicted) {
  rmse <- sqrt(mean((observed - predicted)^2))
  mae  <- mean(abs(observed - predicted))
  r2   <- 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
  nz   <- observed != 0
  mape <- if (sum(nz) > 0) {
    mean(abs((observed[nz] - predicted[nz]) / observed[nz])) * 100
  } else NA
  nrmse <- rmse / mean(observed)
  c(RMSE = rmse, MAE = mae, Rsquared = r2, MAPE = mape, NRMSE = nrmse)
}

# Missing values: median imputation for numeric columns
handle_missing_values <- function(df) {
  num_cols <- sapply(df, is.numeric)
  df[num_cols] <- lapply(df[num_cols], function(x) {
    if (any(is.na(x))) x[is.na(x)] <- median(x, na.rm = TRUE)
    x
  })
  df
}

print_metrics <- function(metrics, title = "Performance Metrics") {
  cat("\n", title, "\n", strrep("=", 40), "\n", sep = "")
  cat(sprintf("RMSE:  %.4f\n", metrics["RMSE"]))
  cat(sprintf("MAE:   %.4f\n", metrics["MAE"]))
  cat(sprintf("R2:    %.4f\n", metrics["Rsquared"]))
  cat(sprintf("MAPE:  %.4f%%\n", metrics["MAPE"]))
  cat(sprintf("NRMSE: %.4f\n", metrics["NRMSE"]))
  cat(strrep("=", 40), "\n")
}

# ------------------------- Load and preprocess --------------
data <- read.csv(input_csv, stringsAsFactors = FALSE)
cat("Numeric columns:", sum(sapply(data, is.numeric)), "\n")
data_clean <- handle_missing_values(data)

set.seed(SEED)
train_index <- createDataPartition(data_clean$Cin, p = 0.8, list = FALSE)
train_data  <- data_clean[train_index, ]
test_data   <- data_clean[-train_index, ]

cat("Train:", dim(train_data), "| Test:", dim(test_data),
    "| Total:", dim(data_clean), "\n")

# ------------------------- RFE (XGBoost Gain) ---------------
rfe_xgb_full_features <- function(data, target, max_features = NULL) {
  features <- setdiff(names(data), target)
  if (is.null(max_features)) max_features <- length(features)
  best_features <- features; best_rmse <- Inf
  best_metrics <- NULL; best_n_features <- length(features)
  history <- data.frame(); feature_ranking <- c()
  
  set.seed(SEED)
  idx <- createDataPartition(data[[target]], p = 0.8, list = FALSE)
  train <- data[idx, ]; valid <- data[-idx, ]
  
  while (length(features) > 1) {
    dtrain <- xgb.DMatrix(as.matrix(train[, features, drop = FALSE]),
                          label = train[[target]])
    dvalid <- xgb.DMatrix(as.matrix(valid[, features, drop = FALSE]),
                          label = valid[[target]])
    
    model <- xgb.train(
      params = list(objective = "reg:squarederror", eta = 0.1, max_depth = 6,
                    min_child_weight = 1, subsample = 0.8, colsample_bytree = 0.8,
                    eval_metric = "rmse"),
      data = dtrain, nrounds = 500,
      watchlist = list(train = dtrain, valid = dvalid),
      early_stopping_rounds = 50, verbose = 0)
    
    importance <- tryCatch(
      xgb.importance(model = model, feature_names = features),
      error = function(e) data.frame(Feature = character(), Gain = numeric()))
    
    preds <- predict(model, dvalid)
    m <- calculate_metrics(valid[[target]], preds)
    
    history <- rbind(history, data.frame(
      n_features = length(features), RMSE = m["RMSE"], MAE = m["MAE"],
      Rsquared = m["Rsquared"], MAPE = m["MAPE"], NRMSE = m["NRMSE"],
      removed_feature = NA))
    
    if (m["RMSE"] < best_rmse && length(features) <= max_features) {
      best_rmse <- m["RMSE"]; best_features <- features
      best_n_features <- length(features); best_metrics <- m
    }
    
    removed <- if (nrow(importance) == 0) sample(features, 1) else
      importance$Feature[which.min(importance$Gain)]
    history$removed_feature[nrow(history)] <- removed
    feature_ranking <- c(removed, feature_ranking)
    features <- setdiff(features, removed)
    
    cat(sprintf("n=%2d | RMSE=%.4f R2=%.4f MAPE=%.2f%% | removed: %s\n",
                length(features), m["RMSE"], m["Rsquared"], m["MAPE"], removed))
  }
  if (length(features) == 1) feature_ranking <- c(features, feature_ranking)
  
  list(best_features = best_features, best_n_features = best_n_features,
       best_rmse = best_rmse, best_metrics = best_metrics,
       history = history, feature_ranking = feature_ranking)
}

set.seed(SEED)
rfe_result <- rfe_xgb_full_features(train_data, "Cin")

cat("\n=== Optimal Feature Subset ===\n")
cat("Number of features:", rfe_result$best_n_features, "\n")
print_metrics(rfe_result$best_metrics, "Best Model Performance")

# Select the user-specified number of features
n_feat <- min(CUSTOM_FEATURE_COUNT, length(rfe_result$feature_ranking))
selected_features <- rfe_result$feature_ranking[1:n_feat]
cat("\nSelected features (n =", n_feat, "):\n")
cat(paste(sort(selected_features), collapse = ", "), "\n")

# RFE performance curve
performance_plot <- rfe_result$history %>%
  select(n_features, RMSE, MAE, Rsquared, MAPE, NRMSE) %>%
  pivot_longer(-n_features, names_to = "Metric", values_to = "Value") %>%
  ggplot(aes(n_features, Value, color = Metric)) +
  geom_line() + geom_point() +
  geom_vline(xintercept = rfe_result$best_n_features,
             linetype = "dashed", color = "red") +
  facet_wrap(~ Metric, scales = "free_y", ncol = 1) +
  labs(title = "Recursive Feature Elimination",
       x = "Number of Features", y = "Metric") +
  theme_minimal() + theme(legend.position = "none")
ggsave(file.path(output_dir, "RFE_performance.png"), performance_plot,
       width = 8, height = 10, dpi = 300)

# ------------------------- Bayesian optimization ------------
train_processed_final <- train_data[, selected_features, drop = FALSE]
train_processed_final$Cin <- train_data$Cin
dtrain_final <- xgb.DMatrix(as.matrix(train_processed_final[, selected_features]),
                            label = train_processed_final$Cin)

# Objective: use xgb.cv test_rmse_mean directly to avoid
# prediction-alignment issues across folds
xgb_bayes_obj <- function(eta, max_depth, min_child_weight, subsample, colsample_bytree) {
  params <- list(objective = "reg:squarederror", eta = eta,
                 max_depth = floor(max_depth), min_child_weight = min_child_weight,
                 subsample = subsample, colsample_bytree = colsample_bytree,
                 eval_metric = "rmse")
  cv <- xgb.cv(params = params, data = dtrain_final, nrounds = 500, nfold = 5,
               early_stopping_rounds = 20, verbose = 0, maximize = FALSE)
  best_rmse <- min(cv$evaluation_log$test_rmse_mean)
  list(Score = -best_rmse, nrounds = cv$best_iteration)
}

bounds <- list(
  eta              = c(0.01, 0.3),
  max_depth        = c(3L, 10L),
  min_child_weight = c(1, 10),
  subsample        = c(0.5, 1),
  colsample_bytree = c(0.5, 1))

set.seed(SEED)
bayes_results <- bayesOpt(FUN = xgb_bayes_obj, bounds = bounds,
                          initPoints = 10, iters.n = 20,
                          acq = "ucb", kappa = 2.576, verbose = TRUE)

best_params <- append(getBestPars(bayes_results),
                      list(objective = "reg:squarederror", eval_metric = "rmse"))
# Best number of rounds recommended by Bayesian optimization
# (used for the final model instead of a hard-coded 500)
best_nrounds <- as.integer(
  bayes_results$scoreSummary$nrounds[
    which.max(bayes_results$scoreSummary$Score)])
cat("\nBest params:\n"); print(best_params)
cat("Best nrounds from Bayesian optimization:", best_nrounds, "\n")

# ------------------------- Random 10-fold CV (training set) -
set.seed(SEED)
folds <- createFolds(train_data$Cin, k = 10)
cv_pred <- rep(NA, nrow(train_data))

for (i in seq_along(folds)) {
  tr <- unlist(folds[-i]); va <- folds[[i]]
  dtrain <- xgb.DMatrix(as.matrix(train_data[tr, selected_features, drop = FALSE]),
                        label = train_data$Cin[tr])
  dvalid <- xgb.DMatrix(as.matrix(train_data[va, selected_features, drop = FALSE]),
                        label = train_data$Cin[va])
  m <- xgb.train(params = best_params, data = dtrain, nrounds = best_nrounds,
                 watchlist = list(train = dtrain, valid = dvalid),
                 early_stopping_rounds = 20, verbose = 0)
  cv_pred[va] <- predict(m, dvalid)
  cat(sprintf("Fold %d done\n", i))
}

overall_cv <- calculate_metrics(train_data$Cin, cv_pred)
cat("\n=== 10-fold CV on Training Set ===\n")
print_metrics(overall_cv, "Training Set CV")

# ------------------------- Full-data 10-fold CV ------------
# Robustness check: CV on the full dataset using hyperparameters
# tuned on the training set. Mention this in the manuscript.
full_pred <- rep(NA, nrow(data_clean))
set.seed(SEED)
full_folds <- createFolds(data_clean$Cin, k = 10)
for (i in seq_along(full_folds)) {
  tr <- unlist(full_folds[-i]); va <- full_folds[[i]]
  dtrain <- xgb.DMatrix(as.matrix(data_clean[tr, selected_features, drop = FALSE]),
                        label = data_clean$Cin[tr])
  dvalid <- xgb.DMatrix(as.matrix(data_clean[va, selected_features, drop = FALSE]))
  m <- xgb.train(params = best_params, data = dtrain, nrounds = best_nrounds, verbose = 0)
  full_pred[va] <- predict(m, dvalid)
  cat(sprintf("Full CV fold %d done\n", i))
}
full_cv_metrics <- calculate_metrics(data_clean$Cin, full_pred)
cat("\n=== 10-fold CV on Full Dataset (robustness check) ===\n")
print_metrics(full_cv_metrics, "Full Dataset CV")

# ------------------------- Final model ----------------------
# Final model uses a fixed number of rounds (Bayesian-optimal),
# so no early stopping is configured here.
final_model <- xgb.train(params = best_params, data = dtrain_final,
                         nrounds = best_nrounds, verbose = 0)

# ------------------------- Feature importance ---------------
final_importance <- xgb.importance(model = final_model,
                                   feature_names = selected_features)
all_features_importance <- data.frame(Feature = selected_features,
                                      Gain = 0, Cover = 0, Frequency = 0)
final_importance_complete <- all_features_importance %>%
  left_join(final_importance, by = "Feature") %>%
  mutate(Gain      = ifelse(is.na(Gain.y), Gain.x, Gain.y),
         Cover     = ifelse(is.na(Cover.y), Cover.x, Cover.y),
         Frequency = ifelse(is.na(Frequency.y), Frequency.x, Frequency.y)) %>%
  select(Feature, Gain, Cover, Frequency) %>%
  arrange(desc(Gain))
write.csv(final_importance_complete,
          file.path(output_dir, "Cin_Feature_Importance.csv"), row.names = FALSE)

# ------------------------- SHAP -----------------------------
X_train_final <- as.matrix(train_processed_final[, selected_features])
shap_values_train <- predict(final_model, X_train_final, predcontrib = TRUE)
shap_scores_train <- shap_values_train[, -ncol(shap_values_train), drop = FALSE]

shap_df_train <- data.frame(shap_scores_train)
colnames(shap_df_train) <- selected_features
ordered_features <- final_importance_complete$Feature
shap_df_train_ordered <- shap_df_train[, ordered_features]

mean_shap <- sort(colMeans(abs(shap_df_train_ordered)), decreasing = TRUE)
mean_shap_df <- data.frame(Feature = names(mean_shap), Mean_SHAP = mean_shap)

# Long format: feature values min-max normalized for dependence-plot coloring
normalize_features_for_long <- function(df) {
  for (col in names(df)) {
    rng <- range(df[[col]], na.rm = TRUE)
    df[[col]] <- if (diff(rng) > 0) (df[[col]] - rng[1]) / diff(rng) else 0.5
  }
  df
}
orig_feat <- train_data[, selected_features, drop = FALSE]
norm_feat <- normalize_features_for_long(orig_feat)
norm_feat$ID <- seq_len(nrow(norm_feat))
shap_df_id <- shap_scores_train
shap_df_id$ID <- seq_len(nrow(shap_df_id))

shap_long_final <- shap_df_id %>%
  pivot_longer(-ID, names_to = "Feature", values_to = "SHAP") %>%
  left_join(norm_feat %>% pivot_longer(-ID, names_to = "Feature",
                                       values_to = "FeatureValue"),
            by = c("ID", "Feature")) %>%
  mutate(FeatureValue = ifelse(is.na(FeatureValue), 0.5, FeatureValue)) %>%
  arrange(ID, Feature)

shap_summary <- shap_long_final %>%
  group_by(Feature) %>%
  summarise(Mean_SHAP = mean(SHAP), Median_SHAP = median(SHAP),
            Mean_Abs_SHAP = mean(abs(SHAP)), SD_SHAP = sd(SHAP),
            Min_SHAP = min(SHAP), Max_SHAP = max(SHAP),
            Mean_FeatureValue = mean(FeatureValue),
            Positive_Ratio = sum(SHAP > 0) / n() * 100,
            Negative_Ratio = sum(SHAP < 0) / n() * 100,
            .groups = "drop") %>%
  arrange(desc(Mean_Abs_SHAP))

write.csv(shap_long_final,      file.path(output_dir, "Cin_SHAP_long_format.csv"), row.names = FALSE)
write.csv(shap_summary,         file.path(output_dir, "Cin_SHAP_summary.csv"),     row.names = FALSE)
write.csv(shap_df_train_ordered, file.path(output_dir, "Cin_SHAP_values.csv"),     row.names = FALSE)
write.csv(mean_shap_df,         file.path(output_dir, "Cin_SHAP_importance.csv"),  row.names = FALSE)

# ------------------------- Predictions and figures ----------
cv_results_train <- data.frame(
  Observed = train_data$Cin,
  Predicted = cv_pred,
  Dataset = "Training (10-fold CV)", Data_Type = "Training_CV", Set = "Training")

full_cv_results <- data.frame(
  Observed = data_clean$Cin,
  Predicted = full_pred,
  Dataset = "Full Data (10-fold CV)", Data_Type = "Full_CV",
  Set = ifelse(seq_len(nrow(data_clean)) %in% train_index, "Training", "Test"))

write.csv(cv_results_train,
          file.path(output_dir, "Cin_Observed_vs_Predicted_CV.csv"), row.names = FALSE)
write.csv(full_cv_results,
          file.path(output_dir, "Cin_Observed_vs_Predicted_Full_CV.csv"), row.names = FALSE)

p1 <- ggplot(cv_results_train, aes(Observed, Predicted)) +
  geom_point(alpha = 0.6, color = "purple") +
  geom_abline(linetype = "dashed", color = "gray") +
  labs(x = "Observed Cin", y = "Predicted Cin",
       title = "Training Set: 10-fold CV",
       subtitle = sprintf("R2 = %.4f | RMSE = %.4f | MAPE = %.2f%% | N = %d",
                          overall_cv["Rsquared"], overall_cv["RMSE"],
                          overall_cv["MAPE"], nrow(cv_results_train))) +
  theme_minimal() + coord_equal()
ggsave(file.path(output_dir, "CV_scatter.png"), p1,
       width = 6, height = 6, dpi = 300)

p3 <- ggplot(full_cv_results, aes(Observed, Predicted)) +
  stat_bin_hex(bins = 50, alpha = 0.8) +
  scale_fill_viridis_c(option = "plasma", trans = "log", name = "Density (log)") +
  geom_abline(linetype = "dashed", color = "white", linewidth = 1) +
  labs(title = "Full Dataset: 10-fold CV (density)",
       subtitle = sprintf("R2 = %.4f | RMSE = %.4f | MAPE = %.2f%% | Features = %d | N = %d",
                          full_cv_metrics["Rsquared"], full_cv_metrics["RMSE"],
                          full_cv_metrics["MAPE"], n_feat, nrow(full_cv_results)),
       x = "Observed Cin", y = "Predicted Cin") +
  theme_minimal() + coord_equal()
ggsave(file.path(output_dir, "FullCV_density.png"), p3,
       width = 7, height = 6, dpi = 300)

performance_comparison <- data.frame(
  Dataset = c("Training Set (10-fold CV)", "Full Dataset (10-fold CV)"),
  RMSE     = c(overall_cv["RMSE"],     full_cv_metrics["RMSE"]),
  Rsquared = c(overall_cv["Rsquared"], full_cv_metrics["Rsquared"]),
  MAE      = c(overall_cv["MAE"],      full_cv_metrics["MAE"]),
  MAPE     = c(overall_cv["MAPE"],     full_cv_metrics["MAPE"]),
  NRMSE    = c(overall_cv["NRMSE"],    full_cv_metrics["NRMSE"]),
  Sample_Size = c(nrow(train_data), nrow(data_clean)))
write.csv(performance_comparison,
          file.path(output_dir, "Cin_Model_Performance_Comparison.csv"), row.names = FALSE)

# Save R objects
save(rfe_result, final_model, bayes_results, best_params, best_nrounds,
     overall_cv, full_cv_metrics,
     final_importance_complete, shap_values_train, shap_long_final, shap_summary,
     file = file.path(output_dir, "Cin_xgboost_SHAP.RData"))

stopCluster(cl)
cat("\n=== Done. Outputs saved to:", output_dir, "===\n")