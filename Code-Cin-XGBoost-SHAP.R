# Load required packages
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

# Set up parallel computing
cl <- makeCluster(detectCores() - 5)
registerDoParallel(cl)

# Read data
data <- read.csv("Path/Cin.csv", stringsAsFactors = FALSE)

# =============================================
# Define metric calculation function
# =============================================
calculate_metrics <- function(observed, predicted) {
  rmse <- sqrt(mean((observed - predicted)^2))
  mae <- mean(abs(observed - predicted))
  ss_res <- sum((observed - predicted)^2)
  ss_tot <- sum((observed - mean(observed))^2)
  r2 <- 1 - (ss_res / ss_tot)
  nrmse <- rmse / mean(observed)
  return(c(RMSE = rmse, MAE = mae, Rsquared = r2, NRMSE = nrmse))
}

# Function to print evaluation metrics
print_metrics <- function(metrics, title = "Performance Metrics") {
  cat("\n", title, "\n", sep = "")
  cat("========================================\n")
  cat(sprintf("RMSE:  %.4f\n", metrics["RMSE"]))
  cat(sprintf("MAE:   %.4f\n", metrics["MAE"]))
  cat(sprintf("R²:    %.4f\n", metrics["Rsquared"]))
  cat(sprintf("NRMSE: %.4f\n", metrics["NRMSE"]))
  cat("========================================\n")
}

# =============================================
# Data splitting
# =============================================
set.seed(142)
train_index <- createDataPartition(data$Cin, p = 0.8, list = FALSE)
train_data <- data[train_index, ]
test_data <- data[-train_index, ]

cat("Training data dimensions:", dim(train_data), "\n")
cat("Test data dimensions:", dim(test_data), "\n")
cat("Total data dimensions:", dim(data), "\n")

# =============================================
# Recursive Feature Elimination (RFE) using XGBoost
# =============================================
rfe_xgb_full_features <- function(data, target, max_features = NULL, metrics = c("RMSE", "MAE", "Rsquared")) {
  if (is.null(max_features)) {
    max_features <- ncol(data) - 1
  }
  
  features <- setdiff(names(data), target)
  best_features <- features
  best_rmse <- Inf
  best_metrics <- NULL
  best_n_features <- length(features)
  history <- data.frame()
  
  # Split training data internally into train/validation for early stopping
  set.seed(142)
  train_idx <- createDataPartition(data[[target]], p = 0.8, list = FALSE)
  train <- data[train_idx, ]
  valid <- data[-train_idx, ]
  
  feature_ranking <- c()
  
  while (length(features) > 1) {
    train_processed <- train[, features, drop = FALSE]
    valid_processed <- valid[, features, drop = FALSE]
    
    train_processed[[target]] <- train[[target]]
    valid_processed[[target]] <- valid[[target]]
    
    dtrain <- xgb.DMatrix(data = as.matrix(train_processed[, features]),
                          label = train_processed[[target]])
    dvalid <- xgb.DMatrix(data = as.matrix(valid_processed[, features]),
                          label = valid_processed[[target]])
    
    model <- xgb.train(
      params = list(
        objective = "reg:squarederror",
        eta = 0.1,
        max_depth = 6,
        min_child_weight = 1,
        subsample = 0.8,
        colsample_bytree = 0.8,
        eval_metric = "rmse"
      ),
      data = dtrain,
      nrounds = 500,
      watchlist = list(train = dtrain, valid = dvalid),
      early_stopping_rounds = 50,
      verbose = 0
    )
    
    importance <- tryCatch({
      xgb.importance(model = model, feature_names = features)
    }, error = function(e) {
      data.frame(Feature = character(), Gain = numeric())
    })
    
    preds <- predict(model, dvalid)
    
    current_metrics <- calculate_metrics(observed = valid[[target]], predicted = preds)
    current_rmse <- current_metrics["RMSE"]
    
    history <- rbind(history, data.frame(
      n_features = length(features),
      RMSE = current_metrics["RMSE"],
      MAE = current_metrics["MAE"],
      Rsquared = current_metrics["Rsquared"],
      NRMSE = current_metrics["NRMSE"],
      removed_feature = NA
    ))
    
    if (current_rmse < best_rmse && length(features) <= max_features) {
      best_rmse <- current_rmse
      best_features <- features
      best_n_features <- length(features)
      best_metrics <- current_metrics
    }
    
    # Remove the feature with the lowest importance
    if (nrow(importance) == 0) {
      removed_feature <- sample(features, 1)
    } else {
      removed_feature <- importance$Feature[which.min(importance$Gain)]
    }
    
    history$removed_feature[nrow(history)] <- removed_feature
    feature_ranking <- c(removed_feature, feature_ranking)
    features <- setdiff(features, removed_feature)
    
    cat(sprintf("Current features: %d, RMSE: %.4f, MAE: %.4f, R2: %.4f, NRMSE: %.4f, Removed: %s\n",
                length(features),
                current_metrics["RMSE"],
                current_metrics["MAE"],
                current_metrics["Rsquared"],
                current_metrics["NRMSE"],
                removed_feature))
  }
  
  if (length(features) == 1) {
    feature_ranking <- c(features, feature_ranking)
  }
  
  return(list(
    best_features = best_features,
    best_n_features = best_n_features,
    best_rmse = best_rmse,
    best_metrics = best_metrics,
    history = history,
    feature_ranking = feature_ranking
  ))
}

# Execute RFE feature selection
set.seed(142)
rfe_result <- rfe_xgb_full_features(train_data, "Cin")

cat("\n=== Optimal Feature Subset ===\n")
cat("Number of features:", rfe_result$best_n_features, "\n")
print_metrics(rfe_result$best_metrics, "Best Model Performance")
cat("Features:", paste(sort(rfe_result$best_features), collapse = ", "), "\n")

cat("\n=== Feature Importance Ranking (from most to least important) ===\n")
for (i in 1:length(rfe_result$feature_ranking)) {
  cat(sprintf("%2d. %s\n", i, rfe_result$feature_ranking[i]))
}

# Plot RFE performance
performance_plot <- rfe_result$history %>%
  select(n_features, RMSE, MAE, Rsquared, NRMSE, removed_feature) %>%
  pivot_longer(cols = c(RMSE, MAE, Rsquared, NRMSE),
               names_to = "Metric",
               values_to = "Value") %>%
  ggplot(aes(x = n_features, y = Value, color = Metric)) +
  geom_line() +
  geom_point() +
  geom_vline(xintercept = rfe_result$best_n_features, linetype = "dashed", color = "red") +
  facet_wrap(~ Metric, scales = "free_y", ncol = 1) +
  labs(title = "Recursive Feature Elimination Performance",
       x = "Number of Features",
       y = "Metric Value") +
  theme_minimal() +
  theme(legend.position = "none")

print(performance_plot)

# =============================================
# Use the RFE-selected optimal feature set for subsequent analysis
# =============================================
selected_features <- rfe_result$best_features
best_metrics_rfe <- rfe_result$best_metrics

cat("\n=== Selected Feature Subset (RFE Optimal) ===\n")
cat("Number of features:", length(selected_features), "\n")
print_metrics(best_metrics_rfe, "Performance from RFE")
cat("Features:", paste(sort(selected_features), collapse = ", "), "\n")

train_processed_final <- train_data[, selected_features, drop = FALSE]
train_processed_final$Cin <- train_data$Cin

dtrain_final <- xgb.DMatrix(data = as.matrix(train_processed_final[, selected_features]),
                            label = train_processed_final$Cin)

# =============================================
# Bayesian optimization objective function
# =============================================
xgb_bayes_obj <- function(eta, max_depth, min_child_weight, subsample, colsample_bytree) {
  
  params <- list(
    objective = "reg:squarederror",
    eta = eta,
    max_depth = floor(max_depth),
    min_child_weight = min_child_weight,
    subsample = subsample,
    colsample_bytree = colsample_bytree,
    eval_metric = "rmse"
  )
  
  cv <- xgb.cv(
    params = params,
    data = dtrain_final,
    nrounds = 500,
    nfold = 5,
    early_stopping_rounds = 20,
    verbose = 0,
    maximize = FALSE,
    prediction = TRUE
  )
  
  cv_rmse <- sqrt(mean((rep(train_processed_final$Cin, 5) - cv$pred)^2))
  
  return(list(Score = -cv_rmse,
              nrounds = cv$best_iteration))
}

bounds <- list(
  eta = c(0.01, 0.3),
  max_depth = c(3L, 10L),
  min_child_weight = c(1, 10),
  subsample = c(0.5, 1),
  colsample_bytree = c(0.5, 1)
)

set.seed(142)
bayes_results <- bayesOpt(
  FUN = xgb_bayes_obj,
  bounds = bounds,
  initPoints = 10,
  iters.n = 20,
  acq = "ucb",
  kappa = 2.576,
  verbose = TRUE
)

best_params <- append(
  getBestPars(bayes_results),
  list(objective = "reg:squarederror", eval_metric = "rmse")
)

# =============================================
# Generic function for repeated k-fold CV
# =============================================
repeated_cv <- function(dataset, target, features, params,
                        n_repeats = 10, k = 10, seed = 142,
                        nrounds = 500, early_stopping_rounds = 20,
                        verbose_fold = TRUE) {
  set.seed(seed)
  
  repeat_metrics <- data.frame()
  predictions_list <- list()
  
  for (r in 1:n_repeats) {
    set.seed(seed + r)
    folds <- createFolds(dataset[[target]], k = k)
    
    pred <- rep(NA, nrow(dataset))
    
    for (i in 1:k) {
      train_idx <- unlist(folds[-i])
      valid_idx <- folds[[i]]
      
      train_fold <- dataset[train_idx, features, drop = FALSE]
      valid_fold <- dataset[valid_idx, features, drop = FALSE]
      
      dtrain_fold <- xgb.DMatrix(data = as.matrix(train_fold),
                                 label = dataset[[target]][train_idx])
      dvalid_fold <- xgb.DMatrix(data = as.matrix(valid_fold),
                                 label = dataset[[target]][valid_idx])
      
      cv_model <- xgb.train(
        params = params,
        data = dtrain_fold,
        nrounds = nrounds,
        watchlist = list(train = dtrain_fold, valid = dvalid_fold),
        early_stopping_rounds = early_stopping_rounds,
        verbose = 0
      )
      
      preds <- predict(cv_model, dvalid_fold)
      pred[valid_idx] <- preds
      
      if (verbose_fold) {
        cat(sprintf("  Repeat %d - Fold %d completed\n", r, i))
      }
    }
    
    rep_metrics <- calculate_metrics(observed = dataset[[target]], predicted = pred)
    repeat_metrics <- rbind(repeat_metrics, data.frame(
      Repeat = r,
      RMSE = rep_metrics["RMSE"],
      MAE = rep_metrics["MAE"],
      Rsquared = rep_metrics["Rsquared"],
      NRMSE = rep_metrics["NRMSE"]
    ))
    
    predictions_list[[r]] <- pred
    
    cat(sprintf("Repeat %d: RMSE = %.4f, MAE = %.4f, R2 = %.4f, NRMSE = %.4f\n",
                r, rep_metrics["RMSE"], rep_metrics["MAE"],
                rep_metrics["Rsquared"], rep_metrics["NRMSE"]))
  }
  
  # Summarize metrics across repeats
  summary_metrics <- data.frame(
    Metric = c("RMSE", "MAE", "Rsquared", "NRMSE"),
    Mean = c(mean(repeat_metrics$RMSE), mean(repeat_metrics$MAE),
             mean(repeat_metrics$Rsquared), mean(repeat_metrics$NRMSE)),
    SD = c(sd(repeat_metrics$RMSE), sd(repeat_metrics$MAE),
           sd(repeat_metrics$Rsquared), sd(repeat_metrics$NRMSE))
  )
  
  return(list(
    repeat_metrics = repeat_metrics,
    summary_metrics = summary_metrics,
    predictions = predictions_list
  ))
}

# =============================================
# Training set: repeated 10x10-fold CV
# =============================================
cat("\n=== Repeated 10x10-fold CV on Training Set ===\n")

train_cv_repeated <- repeated_cv(
  dataset = train_data,
  target = "Cin",
  features = selected_features,
  params = best_params,
  n_repeats = 10,
  k = 10,
  seed = 142,
  nrounds = 500,
  early_stopping_rounds = 20,
  verbose_fold = FALSE
)

cat("\n=== Training Set Repeated 10x10-fold CV Summary ===\n")
print(train_cv_repeated$summary_metrics)

# =============================================
# Test set: repeated 10x10-fold CV
# =============================================
cat("\n=== Repeated 10x10-fold CV on Test Set (independent evaluation) ===\n")

test_cv_repeated <- repeated_cv(
  dataset = test_data,
  target = "Cin",
  features = selected_features,
  params = best_params,
  n_repeats = 10,
  k = 10,
  seed = 2024,
  nrounds = 500,
  early_stopping_rounds = 20,
  verbose_fold = FALSE
)

cat("\n=== Test Set Repeated 10x10-fold CV Summary ===\n")
print(test_cv_repeated$summary_metrics)

# =============================================
# Retrain final model using all training data
# =============================================
final_model <- xgb.train(
  params = best_params,
  data = dtrain_final,
  nrounds = 500,
  watchlist = list(train = dtrain_final),
  early_stopping_rounds = 20,
  verbose = 1
)

# =============================================
# Final independent evaluation on test set
# =============================================
test_processed_final <- test_data[, selected_features, drop = FALSE]
dtest_final <- xgb.DMatrix(data = as.matrix(test_processed_final),
                           label = test_data$Cin)

test_predictions <- predict(final_model, dtest_final)
test_metrics <- calculate_metrics(observed = test_data$Cin, predicted = test_predictions)

cat("\n=== Final Independent Test Set Evaluation (held-out test set) ===\n")
print_metrics(test_metrics, "Test Set Performance")

# =============================================
# Feature importance analysis
# =============================================
final_importance <- xgb.importance(model = final_model, feature_names = selected_features)

all_features_importance <- data.frame(
  Feature = selected_features,
  Gain = 0,
  Cover = 0,
  Frequency = 0
)

final_importance_complete <- all_features_importance %>%
  left_join(final_importance, by = "Feature") %>%
  mutate(
    Gain = ifelse(is.na(Gain.y), Gain.x, Gain.y),
    Cover = ifelse(is.na(Cover.y), Cover.x, Cover.y),
    Frequency = ifelse(is.na(Frequency.y), Frequency.x, Frequency.y)
  ) %>%
  select(Feature, Gain, Cover, Frequency) %>%
  arrange(desc(Gain))

write.csv(final_importance_complete,
          file = "Path/Cin_Feature_Importance.csv",
          row.names = FALSE)

# =============================================
# SHAP analysis
# =============================================
X_train_final <- as.matrix(train_processed_final[, selected_features])

shap_values_train <- predict(final_model, X_train_final, predcontrib = TRUE)
shap_scores_train <- shap_values_train[, -ncol(shap_values_train)]

# SHAP values data frame
shap_df_train <- data.frame(shap_scores_train)
colnames(shap_df_train) <- selected_features

# Order features by importance
ordered_features <- final_importance_complete$Feature
shap_df_train_ordered <- shap_df_train[, ordered_features, drop = FALSE]

# SHAP importance
mean_shap <- colMeans(abs(shap_df_train_ordered))
mean_shap <- sort(mean_shap, decreasing = TRUE)
mean_shap_df <- data.frame(Feature = names(mean_shap), Mean_SHAP = mean_shap)

# =============================================
# Create SHAP long-format data
# =============================================
normalize_features_for_long <- function(df) {
  normalized_df <- df
  numeric_cols <- sapply(df, is.numeric)
  
  for (col in names(df)[numeric_cols]) {
    min_val <- min(df[[col]], na.rm = TRUE)
    max_val <- max(df[[col]], na.rm = TRUE)
    
    if (max_val - min_val > 0) {
      normalized_df[[col]] <- (df[[col]] - min_val) / (max_val - min_val)
    } else {
      normalized_df[[col]] <- 0.5
    }
  }
  return(normalized_df)
}

original_train_features <- train_data[, selected_features, drop = FALSE]
normalized_train_features <- normalize_features_for_long(original_train_features)
normalized_train_features$ID <- 1:nrow(normalized_train_features)

shap_values_train_df <- data.frame(shap_scores_train)
colnames(shap_values_train_df) <- selected_features
shap_values_train_df$ID <- 1:nrow(shap_values_train_df)

shap_long <- shap_values_train_df %>%
  pivot_longer(cols = -ID, names_to = "Feature", values_to = "SHAP_value")

feature_long <- normalized_train_features %>%
  pivot_longer(cols = -ID, names_to = "Feature", values_to = "FeatureValue_normalized")

shap_long_final <- shap_long %>%
  left_join(feature_long, by = c("ID", "Feature")) %>%
  mutate(FeatureValue_normalized = ifelse(is.na(FeatureValue_normalized), 0.5, FeatureValue_normalized)) %>%
  select(ID = ID, Feature = Feature, SHAP = SHAP_value, FeatureValue = FeatureValue_normalized) %>%
  arrange(ID, Feature)

write.csv(shap_long_final,
          file = "Path/Cin_SHAP_long_format.csv",
          row.names = FALSE)

# SHAP summary statistics
shap_summary <- shap_long_final %>%
  group_by(Feature) %>%
  summarise(
    Mean_SHAP = mean(SHAP),
    Median_SHAP = median(SHAP),
    Mean_Abs_SHAP = mean(abs(SHAP)),
    SD_SHAP = sd(SHAP),
    Min_SHAP = min(SHAP),
    Max_SHAP = max(SHAP),
    Mean_FeatureValue = mean(FeatureValue),
    Positive_Ratio = sum(SHAP > 0) / n() * 100,
    Negative_Ratio = sum(SHAP < 0) / n() * 100
  ) %>%
  arrange(desc(Mean_Abs_SHAP))

write.csv(shap_summary,
          file = "Path/Cin_SHAP_summary.csv",
          row.names = FALSE)

# Export SHAP values data frame
write.csv(shap_df_train_ordered,
          file = "Path/Cin_SHAP_values.csv",
          row.names = FALSE)

# Export SHAP importance
write.csv(mean_shap_df,
          file = "Path/Cin_SHAP_importance.csv",
          row.names = FALSE)

# =============================================
# Export prediction results
# =============================================
# 1. Training set: predictions from repeated 10x10-fold CV
train_cv_results <- data.frame(
  Observed = train_data$Cin,
  Predicted_Repeat1 = train_cv_repeated$predictions[[1]],
  Dataset = "Training (Repeated 10x10-fold CV)",
  Data_Type = "Training_CV",
  Set = "Training"
)

# 2. Test set: predictions from repeated 10x10-fold CV
test_cv_results <- data.frame(
  Observed = test_data$Cin,
  Predicted_Repeat1 = test_cv_repeated$predictions[[1]],
  Dataset = "Test (Repeated 10x10-fold CV)",
  Data_Type = "Test_CV",
  Set = "Test"
)

# 3. Test set: final independent evaluation
test_final_results <- data.frame(
  Observed = test_data$Cin,
  Predicted = test_predictions,
  Dataset = "Test (Final Model, Independent)",
  Data_Type = "Test_Final",
  Set = "Test"
)

write.csv(train_cv_results,
          file = "Path/Cin_Observed_vs_Predicted_Train_CV.csv",
          row.names = FALSE)

write.csv(test_cv_results,
          file = "Path/Cin_Observed_vs_Predicted_Test_CV.csv",
          row.names = FALSE)

write.csv(test_final_results,
          file = "Path/Cin_Observed_vs_Predicted_Test_Final.csv",
          row.names = FALSE)

# Export per-repeat metrics
write.csv(train_cv_repeated$repeat_metrics,
          file = "Path/Cin_Train_RepeatedCV_RepeatMetrics.csv",
          row.names = FALSE)

write.csv(test_cv_repeated$repeat_metrics,
          file = "Path/Cin_Test_RepeatedCV_RepeatMetrics.csv",
          row.names = FALSE)

# Export summary metrics
write.csv(train_cv_repeated$summary_metrics,
          file = "Path/Cin_Train_RepeatedCV_Summary.csv",
          row.names = FALSE)

write.csv(test_cv_repeated$summary_metrics,
          file = "Path/Cin_Test_RepeatedCV_Summary.csv",
          row.names = FALSE)

# Model performance comparison
performance_comparison <- data.frame(
  Dataset = c("Training Set (Repeated 10x10-fold CV, mean)",
              "Test Set (Repeated 10x10-fold CV, mean)",
              "Test Set (Final Model, Independent)"),
  RMSE = c(train_cv_repeated$summary_metrics$Mean[train_cv_repeated$summary_metrics$Metric == "RMSE"],
           test_cv_repeated$summary_metrics$Mean[test_cv_repeated$summary_metrics$Metric == "RMSE"],
           test_metrics["RMSE"]),
  MAE = c(train_cv_repeated$summary_metrics$Mean[train_cv_repeated$summary_metrics$Metric == "MAE"],
          test_cv_repeated$summary_metrics$Mean[test_cv_repeated$summary_metrics$Metric == "MAE"],
          test_metrics["MAE"]),
  Rsquared = c(train_cv_repeated$summary_metrics$Mean[train_cv_repeated$summary_metrics$Metric == "Rsquared"],
               test_cv_repeated$summary_metrics$Mean[test_cv_repeated$summary_metrics$Metric == "Rsquared"],
               test_metrics["Rsquared"]),
  NRMSE = c(train_cv_repeated$summary_metrics$Mean[train_cv_repeated$summary_metrics$Metric == "NRMSE"],
            test_cv_repeated$summary_metrics$Mean[test_cv_repeated$summary_metrics$Metric == "NRMSE"],
            test_metrics["NRMSE"]),
  Sample_Size = c(nrow(train_data), nrow(test_data), nrow(test_data))
)

write.csv(performance_comparison,
          file = "Path/Cin_Model_Performance_Comparison.csv",
          row.names = FALSE)

# Save all results
save(rfe_result, final_model, bayes_results,
     train_cv_repeated, test_cv_repeated,
     test_metrics,
     final_importance_complete,
     shap_df_train_ordered, mean_shap_df,
     shap_long_final, shap_summary,
     file = "Path/Cin_xgboost_SHAP.RData")

# Stop parallel cluster
stopCluster(cl)