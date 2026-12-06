# Load required packages
library(dplyr)
library(ineq)      # For Gini coefficient
library(ggplot2)
library(tidyr)

# ============================================
# 1. Read input data
# ============================================

input_file <- "path/to/input/Cin_threshold_wide.csv"

df <- read.csv(input_file,
               header = TRUE,
               # sep = "\t",   # uncomment if tab-delimited
               check.names = FALSE)

# Rename columns (verify order matches the input file)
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

# Ensure numeric types
df$Year        <- as.numeric(df$Year)
df$Threshold   <- as.numeric(df$Threshold)
df$Pct_Asian   <- as.numeric(df$Pct_Asian)
df$Pct_Black   <- as.numeric(df$Pct_Black)
df$Pct_Hispanic<- as.numeric(df$Pct_Hispanic)
df$Pct_Other   <- as.numeric(df$Pct_Other)
df$Pct_White   <- as.numeric(df$Pct_White)

# Drop rows with any NA
df <- df %>% filter(complete.cases(.))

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
    
    # Race percentage values for this year and threshold
    pct_values <- df_thresh %>%
      filter(Year == yr) %>%
      select(all_of(race_cols)) %>%
      unlist() %>%
      as.numeric()
    
    if (any(is.na(pct_values))) {
      warning(paste("Year", yr, "Threshold", thresh, "has missing values. Skipping."))
      next
    }
    
    # Coefficient of variation (CoV = SD / mean)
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
  # 4. Visualization
  # ============================================
  
  # 4.1 CV and Gini trends over time (by threshold)
  results_long <- results %>%
    pivot_longer(cols = c(CoV, Gini), names_to = "Index", values_to = "Value")
  
  p1 <- ggplot(results_long,
               aes(x = Year, y = Value,
                   color = factor(Threshold),
                   group = interaction(Threshold, Index))) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    facet_wrap(~Index, scales = "free_y", ncol = 1) +
    labs(title = "Racial exposure disparity: CoV and Gini over time",
         subtitle = "Based on race-specific PM2.5 exposure shares",
         x = "Year", y = "Index value", color = "Threshold (ug/m3)") +
    theme_minimal() +
    theme(legend.position = "bottom",
          plot.title    = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5))
  
  print(p1)
  ggsave(file.path(output_dir, "Race_CV_Gini_trends.png"),
         plot = p1, width = 10, height = 7, dpi = 300)
  
  # 4.2 Race-level comparison in the latest year
  latest_year <- max(results$Year)
  df_latest <- df %>% filter(Year == latest_year)
  
  if (nrow(df_latest) > 0) {
    df_latest_long <- df_latest %>%
      pivot_longer(cols = all_of(race_cols),
                   names_to = "Race", values_to = "Percentage") %>%
      mutate(Race = gsub("Pct_", "", Race))
    
    p2 <- ggplot(df_latest_long,
                 aes(x = Race, y = Percentage, fill = factor(Threshold))) +
      geom_bar(stat = "identity", position = position_dodge(width = 0.7)) +
      labs(title = paste0("Race-specific PM2.5 exposure shares (", latest_year, ")"),
           x = "Race", y = "Exposed population share (%)", fill = "Threshold (ug/m3)") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            plot.title  = element_text(hjust = 0.5)) +
      scale_fill_manual(values = c("5" = "#2E86AB", "9" = "#A23B72"))
    
    print(p2)
    ggsave(file.path(output_dir, "Race_comparison.png"),
           plot = p2, width = 8, height = 6, dpi = 300)
  }
  
  # 4.3 Heatmap: race exposure shares over time
  df_long_all <- df %>%
    pivot_longer(cols = all_of(race_cols),
                 names_to = "Race", values_to = "Percentage") %>%
    mutate(Race = gsub("Pct_", "", Race))
  
  p3 <- ggplot(df_long_all, aes(x = Year, y = Race, fill = Percentage)) +
    geom_tile() +
    facet_wrap(~Threshold,
               labeller = labeller(Threshold = c("5" = "Threshold 5 ug/m3",
                                                 "9" = "Threshold 9 ug/m3"))) +
    scale_fill_gradient(low = "lightyellow", high = "darkred",
                        name = "Exposed\nshare (%)") +
    labs(title = "Heatmap of race-specific PM2.5 exposure shares",
         x = "Year", y = "Race") +
    theme_minimal() +
    theme(plot.title   = element_text(hjust = 0.5),
          axis.text.x  = element_text(angle = 45, hjust = 1))
  
  print(p3)
  ggsave(file.path(output_dir, "Race_heatmap.png"),
         plot = p3, width = 10, height = 6, dpi = 300)
  
  # 4.4 CV vs Gini comparison (same panel)
  p4 <- ggplot(results, aes(x = Year)) +
    geom_line(aes(y = CoV,  color = "CoV",  linetype = "CoV"),  linewidth = 1) +
    geom_point(aes(y = CoV,  color = "CoV"),  size = 2) +
    geom_line(aes(y = Gini, color = "Gini", linetype = "Gini"), linewidth = 1) +
    geom_point(aes(y = Gini, color = "Gini"), size = 2) +
    facet_wrap(~Threshold, ncol = 1, scales = "free_y",
               labeller = labeller(Threshold = c("5" = "Threshold 5 ug/m3",
                                                 "9" = "Threshold 9 ug/m3"))) +
    labs(title = "Comparison of racial exposure disparity indices",
         x = "Year", y = "Index value",
         color = "Index", linetype = "Index") +
    theme_minimal() +
    theme(legend.position = "bottom",
          plot.title      = element_text(hjust = 0.5)) +
    scale_color_manual(values = c("CoV" = "#1F77B4", "Gini" = "#FF7F0E"))
  
  print(p4)
  ggsave(file.path(output_dir, "Race_CV_Gini_comparison.png"),
         plot = p4, width = 10, height = 8, dpi = 300)
  
  # ============================================
  # 5. Summary statistics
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

# ============================================
# 6. Data overview
# ============================================

cat("\n========== Data overview ==========\n")
cat("Year range:", min(df$Year), "-", max(df$Year), "\n")
cat("Total observations:", nrow(df), "\n")
cat("Threshold distribution:\n")
print(table(df$Threshold))
cat("\nRace categories:",
    paste(gsub("Pct_", "", race_cols), collapse = ", "), "\n")