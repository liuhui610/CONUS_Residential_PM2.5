# Load required packages
library(dplyr)
library(ineq)      
library(ggplot2)
library(tidyr)

# ============================================
# 1. Read input data
# ============================================

input_file <- "path/to/input/Cin_threshold_wide.csv"

df <- read.csv(input_file,
               header = TRUE,
               check.names = FALSE)
expected_cols <- c("Year", "Threshold", "Pct_Asian", "Pct_Black",
                   "Pct_Hispanic", "Pct_Other", "Pct_White")

if (ncol(df) != length(expected_cols)) {
  stop(sprintf("Expected %d columns, found %d. Please check input format.",
               length(expected_cols), ncol(df)))
}
colnames(df) <- expected_cols

# Inspect data structure
print("========== First rows ==========")
head(df)
str(df)

# Race columns
race_cols <- c("Pct_Asian", "Pct_Black", "Pct_Hispanic", "Pct_Other", "Pct_White")

# ============================================
# 2. Compute disparity indices by threshold and year
# ============================================

results <- data.frame()

for (thresh in c(5, 9)) {
  
  df_thresh <- df %>% filter(Threshold == thresh)
  
  if (nrow(df_thresh) == 0) {
    warning(paste("No data for threshold", thresh))
    next
  }
  
  for (yr in unique(df_thresh$Year)) {
    
    pct_values <- df_thresh %>%
      filter(Year == yr) %>%
      select(all_of(race_cols)) %>%
      unlist() %>%
      as.numeric()
    
    if (any(is.na(pct_values))) {
      warning(paste("Year", yr, "Threshold", thresh, "has missing values. Skipping."))
      next
    }
    
    # Coefficient of variation
    mean_val <- mean(pct_values)
    sd_val   <- sd(pct_values)
    cov_val  <- ifelse(mean_val != 0, sd_val / mean_val, NA)
    
    # Gini coefficient
    gini_val <- ineq::Gini(pct_values)
    
    results <- rbind(results, data.frame(
      Threshold = thresh,
      Year      = yr,
      CoV       = cov_val,
      Gini      = gini_val,
      Mean_Pct  = mean_val,
      SD_Pct    = sd_val
    ))
  }
}

# ============================================
# 3. Save results
# ============================================

if (nrow(results) > 0) {
  
  results <- results %>% arrange(Threshold, Year)
  
  print("========== Racial exposure disparity indices ==========")
  print(results)
  
  output_dir <- "path/to/output/disparity"
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  write.csv(results,
            file.path(output_dir, "Cin_CV_Gini_results.csv"),
            row.names = FALSE)
  
  # ============================================
  # 4. Summary statistics
  # ============================================
  
  cat("\n========== Summary of racial exposure disparity ==========\n")
  summary_stats <- results %>%
    group_by(Threshold) %>%
    summarise(
      Mean_CoV   = mean(CoV,  na.rm = TRUE),
      SD_CoV     = sd(CoV,    na.rm = TRUE),
      CoV_Range  = paste(round(min(CoV),  4), "-", round(max(CoV),  4)),
      Mean_Gini  = mean(Gini, na.rm = TRUE),
      SD_Gini    = sd(Gini,   na.rm = TRUE),
      Gini_Range = paste(round(min(Gini), 4), "-", round(max(Gini), 4)),
      N_Years    = n()
    )
  print(summary_stats)
  
  cat("\n========== Yearly detail ==========\n")
  results %>%
    select(Threshold, Year, CoV, Gini) %>%
    mutate(CoV  = round(CoV,  4),
           Gini = round(Gini, 4)) %>%
    print(n = Inf)
  
  cat("\n========== Top 3 most unequal years (by Gini) ==========\n")
  results %>%
    group_by(Threshold) %>%
    arrange(desc(Gini)) %>%
    slice_head(n = 3) %>%
    select(Threshold, Year, Gini, CoV) %>%
    mutate(Gini = round(Gini, 4), CoV = round(CoV, 4)) %>%
    print()
  
} else {
  cat("No valid data to analyze. Please check the input file format.\n")
}

cat("\n========== Data overview ==========\n")
cat("Year range:", min(df$Year), "-", max(df$Year), "\n")
cat("Total observations:", nrow(df), "\n")
cat("Threshold distribution:\n")
print(table(df$Threshold))
cat("\nRace categories:",
    paste(gsub("Pct_", "", race_cols), collapse = ", "), "\n")