# Load required libraries
library(data.table)

# ============================================
# Function to process a single monthly file (county-level aggregation, keep only 4 variables)
# ============================================

process_monthly_file <- function(file_path, output_dir) {
  # Extract filename without path
  filename <- basename(file_path)
  
  message(sprintf("Reading %s...", filename))
  
  # Define the 4 core variables to keep and compute population-weighted averages for
  vars_to_weight <- c("Cin", "Cin_o", "Cin_ep", "Cout")
  
  # Read CSV efficiently with data.table (only required columns)
  dt <- fread(
    file_path,
    select = c("Region", "State", "County", "Population", vars_to_weight),
    na.strings = c("NA", "", "NULL"),
    stringsAsFactors = FALSE
  )
  
  # Filter valid rows: Population > 0 and none of the 4 variables is NA
  condition <- "Population > 0"
  for (var in vars_to_weight) {
    condition <- paste0(condition, " & !is.na(", var, ")")
  }
  
  dt_valid <- dt[eval(parse(text = condition))]
  
  # Return NULL if no valid data after filtering
  if (nrow(dt_valid) == 0) {
    message(sprintf("No valid data in file %s", filename))
    return(NULL)
  }
  
  message(sprintf("  Valid rows: %s", format(nrow(dt_valid), big.mark=",")))
  
  # Use data.table aggregation to directly compute weighted averages
  result <- dt_valid[, {
    # Compute total population
    total_pop <- sum(Population)
    
    # Compute population-weighted average for each variable
    weighted_avg <- lapply(.SD[, ..vars_to_weight], function(x) {
      weighted.mean(x, Population, na.rm = TRUE)
    })
    
    # Return results
    c(list(
      Population = total_pop,
      Site_Count = .N
    ), weighted_avg)
    
  }, by = .(Region, State, County)]
  
  # Rename columns to match output requirements (add _Pop_weighted suffix)
  setnames(result, 
           old = vars_to_weight,
           new = paste0(vars_to_weight, "_Pop_weighted"))
  
  # Sort by Region, State, County
  setorder(result, Region, State, County)
  
  # Create output directory if it does not exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Write output file
  output_path <- file.path(output_dir, filename)
  fwrite(result, output_path, row.names = FALSE)
  
  message(sprintf("  Processed %s: %d counties, %d sites", 
                  filename, nrow(result), nrow(dt_valid)))
  
  return(result)
}

# ============================================
# Main processing function: batch process all files
# ============================================

process_all_files <- function(input_dir, output_dir) {
  csv_files <- list.files(
    path = input_dir,
    pattern = "\\.csv$",
    full.names = TRUE,
    recursive = FALSE
  )
  
  csv_files <- sort(csv_files)
  
  message("=", paste(rep("=", 60), collapse = ""))
  message("Starting batch processing of monthly files (only Cin, Cin_o, Cin_ep, Cout)")
  message("=", paste(rep("=", 60)))
  
  success_count <- 0
  fail_count <- 0
  
  for (i in seq_along(csv_files)) {
    message(sprintf("\n[%d/%d] Processing: %s", 
                    i, length(csv_files), basename(csv_files[i])))
    
    result <- tryCatch({
      process_monthly_file(csv_files[i], output_dir)
    }, error = function(e) {
      message(sprintf("  Error: %s", e$message))
      return(NULL)
    })
    
    if (!is.null(result)) {
      success_count <- success_count + 1
    } else {
      fail_count <- fail_count + 1
    }
    
    gc() # Free memory
  }
  
  message("\nProcessing complete! Success: ", success_count, ", Failed: ", fail_count)
}

# ============================================
# Fallback: chunked processing for large files
# ============================================

process_monthly_file_chunked <- function(file_path, output_dir, chunk_size = 500000) {
  filename <- basename(file_path)
  message(sprintf("Processing %s in chunks...", filename))
  
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  output_path <- file.path(output_dir, filename)
  
  # Define variables to compute
  vars_to_weight <- c("Cin", "Cin_o", "Cin_ep", "Cout")
  
  accum <- data.table()
  chunk_count <- 0
  total_rows <- 0
  
  con <- file(file_path, "r")
  on.exit(close(con))
  
  # Read header and identify required column indices
  header <- readLines(con, n = 1)
  header_parts <- strsplit(header, ",")[[1]]
  needed_cols <- c("Region", "State", "County", "Population", vars_to_weight)
  
  while (TRUE) {
    chunk <- readLines(con, n = chunk_size)
    if (length(chunk) == 0) break
    
    chunk_count <- chunk_count + 1
    
    # Convert chunk to data.table
    dt_chunk <- fread(
      text = paste(chunk, collapse = "\n"),
      header = FALSE,
      col.names = header_parts,
      na.strings = c("NA", "", "NULL")
    )
    
    dt_chunk <- dt_chunk[, ..needed_cols]
    
    # Filter valid rows
    condition <- "Population > 0"
    for (var in vars_to_weight) {
      condition <- paste0(condition, " & !is.na(", var, ")")
    }
    dt_valid <- dt_chunk[eval(parse(text = condition))]
    total_rows <- total_rows + nrow(dt_valid)
    
    if (nrow(dt_valid) > 0) {
      dt_agg <- dt_valid[, {
        total_pop <- sum(Population)
        weighted_sum <- lapply(.SD[, ..vars_to_weight], function(x) {
          sum(x * Population, na.rm = TRUE)
        })
        c(list(Population = total_pop, Site_Count = .N), weighted_sum)
      }, by = .(Region, State, County)]
      
      if (nrow(accum) == 0) {
        accum <- dt_agg
      } else {
        accum <- merge(accum, dt_agg, by = c("Region", "State", "County"), all = TRUE, suffixes = c("", "_new"))
        
        accum[, Population := Population + ifelse(is.na(Population_new), 0, Population_new)]
        accum[, Site_Count := Site_Count + ifelse(is.na(Site_Count_new), 0, Site_Count_new)]
        
        for (var in vars_to_weight) {
          accum[, (var) := get(var) + ifelse(is.na(get(paste0(var, "_new"))), 0, get(paste0(var, "_new")))]
        }
        accum[, grep("_new$", names(accum), value = TRUE) := NULL]
      }
    }
    rm(dt_chunk, dt_valid, dt_agg)
    gc()
  }
  
  # Compute final weighted averages
  if (nrow(accum) > 0) {
    for (var in vars_to_weight) {
      result_var_name <- paste0(var, "_Pop_weighted")
      accum[, (result_var_name) := get(var) / Population]
      accum[, (var) := NULL]
    }
    setorder(accum, Region, State, County)
    fwrite(accum, output_path, row.names = FALSE)
    message(sprintf("  Processed %s: %d counties, %d sites", filename, nrow(accum), total_rows))
  }
  return(invisible(accum))
}

# ============================================
# Function to verify output files
# ============================================

verify_output <- function(output_dir) {
  output_files <- list.files(output_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(output_files) == 0) return(NULL)
  
  sample_file <- output_files[1]
  message(sprintf("\nSample file: %s", basename(sample_file)))
  sample_data <- fread(sample_file, nrows = 10)
  
  print(names(sample_data))
  print(head(sample_data, 5))
}

# ============================================
# Run code
# ============================================

input_directory <- "path/to/input/Monthly_data"
output_directory <- "path/to/output/County_weighted_4vars"

# Run standard processing
process_all_files(input_directory, output_directory)

# Verify output (optional)
# verify_output(output_directory)