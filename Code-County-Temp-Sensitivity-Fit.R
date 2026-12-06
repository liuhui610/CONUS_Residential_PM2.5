# Load required packages
library(data.table)
library(parallel)

# ============================================
# Set file paths
# ============================================

# Monthly difference file directory
diff_dir <- "path/to/diff_data/"

# Output directory
output_dir <- "path/to/output/Linear_Fit_Results/"

# Create output directory
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# ============================================
# Define variables
# ============================================

# Dependent variables (only 3)
vars_to_fit <- c("ΔCin_Pop_weighted", "ΔCin_ep_Pop_weighted", "ΔCin_o_Pop_weighted")

# Independent variable
x_var <- "Δt2m_Pop_weighted"

# Identifier columns
id_cols <- c("Region", "State", "County")

# ============================================
# Define three periods
# ============================================

periods <- list(
  list(name = "2005-2014", start_year = 2005, end_year = 2014),
  list(name = "2014-2023", start_year = 2014, end_year = 2023),
  list(name = "2005-2023", start_year = 2005, end_year = 2023)
)

# ============================================
# Function: load data for a given period
# ============================================

load_period_data <- function(start_year, end_year, diff_dir, id_cols, vars_to_fit, x_var) {
  years <- start_year:end_year
  months <- 1:12
  
  all_files <- c()
  for (year in years) {
    for (month in months) {
      filename <- sprintf("%d%02d.csv", year, month)
      filepath <- file.path(diff_dir, filename)
      if (file.exists(filepath)) {
        all_files <- c(all_files, filepath)
      }
    }
  }
  
  cat(sprintf("  Loading period %d-%d, %d files\n", start_year, end_year, length(all_files)))
  
  data_list <- list()
  for (i in seq_along(all_files)) {
    if (i %% 50 == 0) {
      cat(sprintf("    Loaded %d/%d files\n", i, length(all_files)))
    }
    dt <- fread(all_files[i], select = c(id_cols, vars_to_fit, x_var), showProgress = FALSE)
    data_list[[i]] <- dt
  }
  
  dt_all <- rbindlist(data_list, fill = TRUE)
  cat(sprintf("  Merge complete, total rows: %s\n", format(nrow(dt_all), big.mark = ",")))
  
  return(dt_all)
}

# ============================================
# Function: linear fit for a single county
# ============================================

calculate_county_fit <- function(dt_county, vars_to_fit, x_var) {
  x <- dt_county[[x_var]]
  result <- list()
  
  for (var in vars_to_fit) {
    y <- dt_county[[var]]
    
    if (length(x) >= 3) {
      lm_model <- lm(y ~ x)
      coef_info <- coef(summary(lm_model))
      
      k_value <- coef_info[2, 1]
      k_se <- coef_info[2, 2]
      p_value <- coef_info[2, 4]
      
      result[[paste0(var, "_k")]] <- k_value
      result[[paste0(var, "_k_ci_lower")]] <- k_value - 1.96 * k_se
      result[[paste0(var, "_k_ci_upper")]] <- k_value + 1.96 * k_se
      result[[paste0(var, "_p_value")]] <- p_value
    } else {
      result[[paste0(var, "_k")]] <- NA_real_
      result[[paste0(var, "_k_ci_lower")]] <- NA_real_
      result[[paste0(var, "_k_ci_upper")]] <- NA_real_
      result[[paste0(var, "_p_value")]] <- NA_real_
    }
  }
  
  return(as.data.table(result))
}

# ============================================
# Function: process one period (sequential)
# ============================================

process_period <- function(period, diff_dir, output_dir, id_cols, vars_to_fit, x_var) {
  period_name <- period$name
  start_year <- period$start_year
  end_year <- period$end_year
  
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat(sprintf("Processing period: %s (%d-%d)\n", period_name, start_year, end_year))
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  start_time <- Sys.time()
  
  # 1. Load data
  dt_all <- load_period_data(start_year, end_year, diff_dir, id_cols, vars_to_fit, x_var)
  
  # 2. Fit by county
  cat("\nComputing linear fit statistics by county...\n")
  
  unique_counties <- unique(dt_all[, ..id_cols])
  cat(sprintf("Total counties to process: %d\n", nrow(unique_counties)))
  
  results_list <- list()
  
  for (i in 1:nrow(unique_counties)) {
    if (i %% 500 == 0) {
      cat(sprintf("  Progress: %d/%d (%.1f%%)\n", i, nrow(unique_counties), 100 * i / nrow(unique_counties)))
    }
    
    county_key <- unique_counties[i, ]
    dt_county <- dt_all[Region == county_key$Region & 
                          State == county_key$State & 
                          County == county_key$County]
    
    dt_fit <- calculate_county_fit(dt_county, vars_to_fit, x_var)
    results_list[[i]] <- cbind(county_key, dt_fit)
  }
  
  dt_results <- rbindlist(results_list, fill = TRUE)
  
  # 3. Save results
  output_file <- file.path(output_dir, paste0("Linear_Fit_", period_name, ".csv"))
  fwrite(dt_results, output_file, row.names = FALSE)
  
  end_time <- difftime(Sys.time(), start_time, units = "secs")
  
  cat(sprintf("\nPeriod %s complete!\n", period_name))
  cat(sprintf("  Output: %s\n", basename(output_file)))
  cat(sprintf("  Counties: %d\n", nrow(dt_results)))
  cat(sprintf("  Elapsed: %.2f sec (%.2f min)\n", end_time, end_time / 60))
  
  return(dt_results)
}

# ============================================
# Function: process one period (parallel, optional)
# ============================================

process_period_parallel <- function(period, diff_dir, output_dir, id_cols, vars_to_fit, x_var, n_cores = NULL) {
  period_name <- period$name
  start_year <- period$start_year
  end_year <- period$end_year
  
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat(sprintf("Processing period: %s (%d-%d) [parallel]\n", period_name, start_year, end_year))
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  start_time <- Sys.time()
  
  dt_all <- load_period_data(start_year, end_year, diff_dir, id_cols, vars_to_fit, x_var)
  
  cat("\nComputing linear fit statistics by county (parallel)...\n")
  
  unique_counties <- unique(dt_all[, ..id_cols])
  cat(sprintf("Total counties to process: %d\n", nrow(unique_counties)))
  
  if (is.null(n_cores)) {
    n_cores <- max(1, detectCores() - 1)
  }
  cat(sprintf("Using %d cores\n", n_cores))
  
  county_list <- split(unique_counties, rep(1:n_cores, each = ceiling(nrow(unique_counties) / n_cores), length.out = nrow(unique_counties)))
  
  process_county_group <- function(county_group, dt_all, vars_to_fit, x_var) {
    library(data.table)
    
    results <- list()
    for (j in 1:nrow(county_group)) {
      county_key <- county_group[j, ]
      dt_county <- dt_all[Region == county_key$Region & 
                            State == county_key$State & 
                            County == county_key$County]
      
      x <- dt_county[[x_var]]
      result_row <- data.table(Region = county_key$Region,
                               State = county_key$State,
                               County = county_key$County)
      
      for (var in vars_to_fit) {
        y <- dt_county[[var]]
        
        if (length(x) >= 3) {
          lm_model <- lm(y ~ x)
          coef_info <- coef(summary(lm_model))
          
          k_value <- coef_info[2, 1]
          k_se <- coef_info[2, 2]
          p_value <- coef_info[2, 4]
          
          result_row[[paste0(var, "_k")]] <- k_value
          result_row[[paste0(var, "_k_ci_lower")]] <- k_value - 1.96 * k_se
          result_row[[paste0(var, "_k_ci_upper")]] <- k_value + 1.96 * k_se
          result_row[[paste0(var, "_p_value")]] <- p_value
        } else {
          result_row[[paste0(var, "_k")]] <- NA_real_
          result_row[[paste0(var, "_k_ci_lower")]] <- NA_real_
          result_row[[paste0(var, "_k_ci_upper")]] <- NA_real_
          result_row[[paste0(var, "_p_value")]] <- NA_real_
        }
      }
      
      results[[j]] <- result_row
    }
    
    return(rbindlist(results))
  }
  
  cl <- makeCluster(n_cores)
  clusterExport(cl, c("dt_all", "vars_to_fit", "x_var"), envir = environment())
  clusterEvalQ(cl, library(data.table))
  
  parallel_results <- parLapply(cl, county_list, process_county_group, dt_all, vars_to_fit, x_var)
  
  stopCluster(cl)
  
  dt_results <- rbindlist(parallel_results, fill = TRUE)
  
  output_file <- file.path(output_dir, paste0("Linear_Fit_", period_name, ".csv"))
  fwrite(dt_results, output_file, row.names = FALSE)
  
  end_time <- difftime(Sys.time(), start_time, units = "secs")
  
  cat(sprintf("\nPeriod %s complete!\n", period_name))
  cat(sprintf("  Output: %s\n", basename(output_file)))
  cat(sprintf("  Counties: %d\n", nrow(dt_results)))
  cat(sprintf("  Elapsed: %.2f sec (%.2f min)\n", end_time, end_time / 60))
  
  return(dt_results)
}

# ============================================
# Main program
# ============================================

cat("=", paste(rep("=", 60), collapse = ""), "\n")
cat("Linear fit of county-level difference variables vs temperature difference\n")
cat("=", paste(rep("=", 60), collapse = ""), "\n\n")

cat("Difference file directory:", diff_dir, "\n")
cat("Output directory:", output_dir, "\n")
cat("Variables to fit:\n")
for (var in vars_to_fit) {
  cat(sprintf("  - %s ~ %s\n", var, x_var))
}
cat("\n")

# ============================================
# Choose processing mode
# ============================================

use_parallel <- FALSE  # set to TRUE to enable parallel processing

if (use_parallel) {
  for (period in periods) {
    process_period_parallel(period, diff_dir, output_dir, id_cols, vars_to_fit, x_var)
  }
} else {
  for (period in periods) {
    process_period(period, diff_dir, output_dir, id_cols, vars_to_fit, x_var)
  }
}

# ============================================
# Verify output files
# ============================================

cat("\n", paste(rep("=", 60), collapse = ""), "\n")
cat("Verifying output files\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

output_files <- list.files(output_dir, pattern = "\\.csv$", full.names = TRUE)
cat(sprintf("Generated %d output files\n", length(output_files)))

for (output_file in output_files) {
  cat(sprintf("\nFile: %s\n", basename(output_file)))
  dt_sample <- fread(output_file, nrows = 5)
  cat(sprintf("  Rows: %s\n", format(nrow(fread(output_file)), big.mark = ",")))
  cat(sprintf("  Columns: %d\n", ncol(dt_sample)))
  cat("  First 3 rows:\n")
  print(head(dt_sample, 3))
}

cat("\nAll processing complete!\n")