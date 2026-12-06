
# 1. Load Required Libraries -----------------------------------------------
if (!require("data.table")) install.packages("data.table")
library(data.table)

# 2. Core Functions --------------------------------------------------------

#' Process a Single Monthly File (County Level)
#' 
#' @param file_path Path to the input CSV file.
#' @param output_dir Directory to save the processed file.
process_monthly_file <- function(file_path, output_dir) {
  filename <- basename(file_path)
  message(sprintf("Reading %s...", filename))
  
  # Variables to calculate population-weighted averages for
  vars_to_weight <- c("Cin", "Cin_o", "Cin_ep", "Cout")
  
  # Efficiently read CSV with data.table
  dt <- fread(
    file_path,
    select = c("Region", "State", "County", "Population", vars_to_weight),
    na.strings = c("NA", "", "NULL"),
    stringsAsFactors = FALSE
  )
  
  # Filter valid rows: Population > 0 and no NA in target variables
  condition <- "Population > 0"
  for (var in vars_to_weight) {
    condition <- paste0(condition, " & !is.na(", var, ")")
  }
  
  dt_valid <- dt[eval(parse(text = condition))]
  
  if (nrow(dt_valid) == 0) {
    message(sprintf("  No valid data in %s", filename))
    return(NULL)
  }
  
  message(sprintf("  Valid rows: %s", format(nrow(dt_valid), big.mark=",")))
  
  # Calculate population-weighted averages by County
  result <- dt_valid[, {
    total_pop <- sum(Population)
    weighted_avg <- lapply(.SD[, ..vars_to_weight], function(x) {
      weighted.mean(x, Population, na.rm = TRUE)
    })
    c(list(Population = total_pop, Site_Count = .N), weighted_avg)
  }, by = .(Region, State, County)]
  
  # Rename columns (append "_Pop_weighted")
  setnames(result, 
           old = vars_to_weight,
           new = paste0(vars_to_weight, "_Pop_weighted"))
  
  setorder(result, Region, State, County)
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  # Save to CSV
  output_path <- file.path(output_dir, filename)
  fwrite(result, output_path, row.names = FALSE)
  
  message(sprintf("  Processed %s: %d counties, %d sites", 
                  filename, nrow(result), nrow(dt_valid)))
  
  return(result)
}

#' Batch Process All Monthly Files
#' 
#' @param input_dir Directory containing raw CSV files.
#' @param output_dir Directory for processed output files.
process_all_files <- function(input_dir, output_dir) {
  csv_files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)
  csv_files <- sort(csv_files)
  
  if (length(csv_files) == 0) {
    stop("No CSV files found in the input directory.")
  }
  
  message("============================================================")
  message("Starting batch processing (Variables: Cin, Cin_o, Cin_ep, Cout)")
  message("============================================================")
  
  success_count <- 0
  fail_count <- 0
  
  for (i in seq_along(csv_files)) {
    message(sprintf("\n[%d/%d] Processing: %s", i, length(csv_files), basename(csv_files[i])))
    
    result <- tryCatch({
      process_monthly_file(csv_files[i], output_dir)
    }, error = function(e) {
      message(sprintf("  Error: %s", e$message))
      return(NULL)
    })
    
    if (!is.null(result)) success_count <- success_count + 1 else fail_count <- fail_count + 1
    gc() # Free memory
  }
  
  message("\nProcessing Complete! Success: ", success_count, ", Failed: ", fail_count)
}

#' Fallback: Chunked Processing for Large Files
#' 
#' @param file_path Path to the large CSV file.
#' @param output_dir Output directory.
#' @param chunk_size Number of rows per chunk (default: 500,000).
process_monthly_file_chunked <- function(file_path, output_dir, chunk_size = 500000) {
  filename <- basename(file_path)
  message(sprintf("Chunked processing %s...", filename))
  
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  output_path <- file.path(output_dir, filename)
  
  vars_to_weight <- c("Cin", "Cin_o", "Cin_ep", "Cout")
  accum <- data.table()
  total_rows <- 0
  
  con <- file(file_path, "r")
  on.exit(close(con))
  
  header <- readLines(con, n = 1)
  header_parts <- strsplit(header, ",")[[1]]
  needed_cols <- c("Region", "State", "County", "Population", vars_to_weight)
  
  while (TRUE) {
    chunk <- readLines(con, n = chunk_size)
    if (length(chunk) == 0) break
    
    dt_chunk <- fread(
      text = paste(chunk, collapse = "\n"),
      header = FALSE, col.names = header_parts, na.strings = c("NA", "", "NULL")
    )
    dt_chunk <- dt_chunk[, ..needed_cols]
    
    condition <- "Population > 0"
    for (var in vars_to_weight) condition <- paste0(condition, " & !is.na(", var, ")")
    
    dt_valid <- dt_chunk[eval(parse(text = condition))]
    total_rows <- total_rows + nrow(dt_valid)
    
    if (nrow(dt_valid) > 0) {
      dt_agg <- dt_valid[, {
        total_pop <- sum(Population)
        weighted_sum <- lapply(.SD[, ..vars_to_weight], function(x) sum(x * Population, na.rm = TRUE))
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
    rm(dt_chunk, dt_valid, dt_agg); gc()
  }
  
  if (nrow(accum) > 0) {
    for (var in vars_to_weight) {
      accum[, (paste0(var, "_Pop_weighted")) := get(var) / Population]
      accum[, (var) := NULL]
    }
    setorder(accum, Region, State, County)
    fwrite(accum, output_path, row.names = FALSE)
    message(sprintf("  Processed %s: %d counties, %d sites", filename, nrow(accum), total_rows))
  }
  return(invisible(accum))
}

# 3. Execution Example -----------------------------------------------------

# IMPORTANT: Modify these paths to match your local environment.
# For GitHub users, it is recommended to use relative paths (e.g., "./data/raw").
input_directory  <- "./data/raw_monthly_data"
output_directory <- "./data/processed_county_weighted"

# Run the standard processing
# If your files are extremely large, replace process_all_files with a loop calling process_monthly_file_chunked
if (dir.exists(input_directory)) {
  process_all_files(input_directory, output_directory)
} else {
  message("Input directory not found. Please update 'input_directory' in the script.")
}