
# ==================== Packages ====================
library(data.table)
library(Rcpp)
library(parallel)
library(doParallel)
library(foreach)

# ==================== Configuration ====================
set.seed(12345)   # global seed (state in manuscript)

# ---- User paths: replace with local paths (do not commit) ----
concentration_folder <- "data/concentration/"   # TODO: <year>.csv per year
mrbrt_file           <- "data/mrbrt/IHD.csv"   # TODO: MR-BRT curve
baseline_file        <- "data/bmr/IHD.csv"      # TODO: BMR (Year, State, ...)
output_folder        <- "output/IHD/"           # TODO: output directory
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

# ---- Exposure parameters ----
Cout_RMSE    <- 1.7    # RMSE_Cout from prediction
Cin_RMSE     <- 0.9    # RMSE_Cin  from prediction
frac_indoor  <- 0.8    # indoor time weight
frac_outdoor <- 0.2    # outdoor time weight

# ---- Monte Carlo settings ----
Np <- 100   # parameter-uncertainty draws (BMR + MR-BRT)
Ne <- 50    # exposure-uncertainty draws

# ---- Age-sex strata (4 age groups x 2 sexes) ----
age_sex_groups <- c(
  "Male_0_14", "Male_15_49", "Male_50_69", "Male_70_plus",
  "Female_0_14", "Female_15_49", "Female_50_69", "Female_70_plus"
)

CHUNK_SIZE      <- 50000   # rows per chunk (memory control)
N_THREADS_INNER <- 4       # OpenMP threads

# ==================== Load MR-BRT curve ====================
cat("Loading MR-BRT curve...\n")
mrbrt_dt <- fread(mrbrt_file)
setorder(mrbrt_dt, Concentration)
cat("MR-BRT columns:", names(mrbrt_dt), "\n")

mrbrt_conc  <- mrbrt_dt$Concentration
mrbrt_mean  <- mrbrt_dt$`MRBRT-mean`    # RR - 1
mrbrt_lower <- mrbrt_dt$`MRBRT-lower`   # RR_lower - 1
mrbrt_upper <- mrbrt_dt$`MRBRT-upper`   # RR_upper - 1

cat(sprintf("MR-BRT loaded: %d rows, conc range [%.2f, %.2f]\n",
            nrow(mrbrt_dt), min(mrbrt_conc), max(mrbrt_conc)))

# ==================== C++ MR-BRT interpolation ====================
# MR-BRT stores RR-1, so:
#   RR  = 1 + interp(C)
#   PAF = (RR-1)/RR = interp(C) / (1 + interp(C))
cpp_code <- '
#include <Rcpp.h>
#include <omp.h>
#include <vector>
#include <algorithm>
#include <numeric>

using namespace Rcpp;
// [[Rcpp::plugins(openmp)]]

// Linear interpolation; clamp outside the curve range
inline double interp_linear(double x,
                            const std::vector<double>& xv,
                            const std::vector<double>& yv) {
  if (x <= xv.front()) return yv.front();
  if (x >= xv.back())  return yv.back();
  auto it = std::lower_bound(xv.begin(), xv.end(), x);
  size_t i = std::distance(xv.begin(), it) - 1;
  double x0 = xv[i], x1 = xv[i+1];
  double y0 = yv[i], y1 = yv[i+1];
  return y0 + (y1 - y0) * (x - x0) / (x1 - x0);
}

// [[Rcpp::export]]
List calculate_deaths_mrbrt(
    NumericMatrix exposure_mat,     // n_rows x Ne
    NumericVector pop_vec,          // n_rows
    NumericVector bmr_samples,      // length Np
    NumericVector mrbrt_conc,
    NumericVector mrbrt_mean,       // RR - 1
    NumericVector mrbrt_lower,      // RR_lower - 1
    NumericVector mrbrt_upper,      // RR_upper - 1
    int Np,
    int Ne,
    int n_threads
) {
  int n_rows = exposure_mat.nrow();
  int total_sims = Np * Ne;

  NumericVector result_mean(n_rows);
  NumericVector result_lower(n_rows);
  NumericVector result_upper(n_rows);

  std::vector<double> c_vec(mrbrt_conc.begin(), mrbrt_conc.end());
  std::vector<double> m_vec(mrbrt_mean.begin(), mrbrt_mean.end());
  std::vector<double> l_vec(mrbrt_lower.begin(), mrbrt_lower.end());
  std::vector<double> u_vec(mrbrt_upper.begin(), mrbrt_upper.end());

  #pragma omp parallel num_threads(n_threads)
  {
    #pragma omp for schedule(dynamic, 64)
    for (int i = 0; i < n_rows; i++) {

      double pop_val = pop_vec[i];
      if (pop_val <= 0) continue;

      std::vector<double> deaths(total_sims);
      int idx = 0;

      for (int e = 0; e < Ne; e++) {
        double C = exposure_mat(i, e);

        // RR-1 and PAF (TMREL-centered curve)
        double rr_minus_1     = interp_linear(C, c_vec, m_vec);
        double paf            = rr_minus_1 / (1.0 + rr_minus_1);
        double rr_low_minus_1 = interp_linear(C, c_vec, l_vec);
        double paf_lower      = rr_low_minus_1 / (1.0 + rr_low_minus_1);
        double rr_up_minus_1  = interp_linear(C, c_vec, u_vec);
        double paf_upper      = rr_up_minus_1 / (1.0 + rr_up_minus_1);

        for (int p = 0; p < Np; p++) {
          double bmr = bmr_samples[p];
          deaths[idx++] = paf * pop_val * bmr;
        }
      }

      std::sort(deaths.begin(), deaths.end());
      result_mean[i]  = std::accumulate(deaths.begin(), deaths.end(), 0.0) / total_sims;
      // 2.5th / 97.5th percentiles (0-based index)
      result_lower[i] = deaths[(int)(0.025 * (total_sims - 1))];
      result_upper[i] = deaths[(int)(0.975 * (total_sims - 1))];
    }
  }

  return List::create(
    _["mean"]  = result_mean,
    _["lower"] = result_lower,
    _["upper"] = result_upper
  );
}
'

Sys.setenv(MAKE = "make")
sourceCpp(code = cpp_code)

# ==================== Chunked computation ====================
# For each grid: draw Ne Cin/Cout values, combine into C_integrated,
# then pair each C with Np BMR draws -> Np*Ne deaths per grid.
calculate_chunk_mrbrt <- function(dt, bmr_vec, pop_vec) {
  
  n_rows <- nrow(dt)
  
  Cin_mat <- matrix(dt$Cin, nrow = n_rows, ncol = Ne) +
    matrix(rnorm(n_rows * Ne, 0, Cin_RMSE), nrow = n_rows, ncol = Ne)
  Cout_mat <- matrix(dt$Cout, nrow = n_rows, ncol = Ne) +
    matrix(rnorm(n_rows * Ne, 0, Cout_RMSE), nrow = n_rows, ncol = Ne)
  
  exposure_mat <- frac_indoor * Cin_mat + frac_outdoor * Cout_mat
  rm(Cin_mat, Cout_mat)
  
  res <- calculate_deaths_mrbrt(
    exposure_mat, pop_vec, bmr_vec,
    mrbrt_conc, mrbrt_mean, mrbrt_lower, mrbrt_upper,
    Np, Ne, N_THREADS_INNER
  )
  rm(exposure_mat); gc(full = FALSE)
  
  list(mean = res$mean, lower = res$lower, upper = res$upper)
}

# ==================== Single-year processing ====================
process_year_mrbrt <- function(year, baseline_data) {
  
  grid_file <- file.path(output_folder, paste0("IHD_grid_", year, ".csv"))
  if (file.exists(grid_file)) {
    cat(sprintf("[%s] Year %d already exists, skipping.\n", Sys.time(), year))
    return(NULL)
  }
  cat(sprintf("[%s] Processing year: %d\n", Sys.time(), year))
  
  con_file <- file.path(concentration_folder, paste0(year, ".csv"))
  if (!file.exists(con_file)) {
    cat(sprintf("  File not found: %s\n", con_file)); return(NULL)
  }
  
  cols <- c("GISJOIN", "ID", "State", "Cin", "Cout", "Population", age_sex_groups)
  dt <- fread(con_file, select = cols)
  dt <- dt[Population > 0 & Cout > 0 & !is.na(Cout) & Cin >= 0 & !is.na(Cin)]
  if (nrow(dt) == 0) { cat("  No valid data.\n"); return(NULL) }
  cat(sprintf("  Valid rows: %d\n", nrow(dt)))
  
  base_year <- baseline_data[Year == year]
  if (nrow(base_year) == 0) { cat("  No baseline data for this year.\n"); return(NULL) }
  
  # Draw Np BMR samples per (State, Sex_age) and store in a lookup
  # keyed by State + Sex_age. Each grid inherits its state's draws.
  bmr_lookup <- base_year[, {
    m <- Value / 1e5
    s <- (Upper - Lower) / (2 * 1.96 * 1e5)
    samples <- pmax(rnorm(Np, m, s), 0)
    list(samples = list(samples))
  }, by = .(State, Sex_age)]
  
  # Reshape to a keyed list: key = "State|Sex_age" -> numeric vector Np
  bmr_map <- setNames(bmr_lookup$samples,
                      paste(bmr_lookup$State, bmr_lookup$Sex_age, sep = "|"))
  
  # For each grid row, the BMR draws depend on (State, Sex_age).
  # We compute per (State, Sex_age) group to reuse BMR draws across grids.
  chunks <- ceiling(nrow(dt) / CHUNK_SIZE)
  cat(sprintf("  Total chunks: %d\n", chunks))
  result_list <- vector("list", chunks)
  
  for (k in seq_len(chunks)) {
    rows <- ((k - 1) * CHUNK_SIZE + 1):min(k * CHUNK_SIZE, nrow(dt))
    dt_chunk <- dt[rows]
    
    chunk_result <- data.table(GISJOIN = dt_chunk$GISJOIN, ID = dt_chunk$ID)
    
    # Age-sex population columns = stratum share * total population
    for (asg in age_sex_groups) {
      chunk_result[[asg]]                   <- 0
      chunk_result[[paste0(asg, "_lower")]] <- 0
      chunk_result[[paste0(asg, "_upper")]] <- 0
    }
    
    # Iterate over states present in this chunk
    for (st in unique(dt_chunk$State)) {
      idx_state <- which(dt_chunk$State == st)
      if (length(idx_state) == 0) next
      
      for (asg in age_sex_groups) {
        key <- paste(st, asg, sep = "|")
        bmr_vec <- bmr_map[[key]]
        if (is.null(bmr_vec) || all(bmr_vec <= 0)) next
        
        sub_dt <- dt_chunk[idx_state]
        pop_vec <- sub_dt[[asg]] * sub_dt$Population
        
        res <- calculate_chunk_mrbrt(sub_dt, bmr_vec, pop_vec)
        
        chunk_result[[asg]][idx_state]                   <- res$mean
        chunk_result[[paste0(asg, "_lower")]][idx_state] <- res$lower
        chunk_result[[paste0(asg, "_upper")]][idx_state] <- res$upper
      }
    }
    
    result_list[[k]] <- chunk_result
    cat(sprintf("  Chunk %d/%d done\n", k, chunks))
  }
  
  grid <- rbindlist(result_list, fill = TRUE)
  fwrite(grid, grid_file)
  
  # National totals by age-sex group
  nat <- data.table(
    Year = year,
    Sex_age = age_sex_groups,
    Deaths_total = sapply(age_sex_groups, function(x) sum(grid[[x]], na.rm = TRUE)),
    Deaths_lower = sapply(age_sex_groups, function(x) {
      nm <- paste0(x, "_lower"); if (nm %in% names(grid)) sum(grid[[nm]], na.rm = TRUE) else 0 }),
    Deaths_upper = sapply(age_sex_groups, function(x) {
      nm <- paste0(x, "_upper"); if (nm %in% names(grid)) sum(grid[[nm]], na.rm = TRUE) else 0 })
  )
  fwrite(nat, file.path(output_folder, paste0("IHD_national_", year, ".csv")))
  cat(sprintf("[%s] Year %d done.\n", Sys.time(), year))
  nat
}

# ==================== Main loop (2005-2023) ====================
cat("===== IHD Mortality (MR-BRT Pipeline) =====\n\n")
baseline_data <- fread(baseline_file)
setkey(baseline_data, Year)

years <- 2005:2023
cat("Processing years:", paste(years, collapse = ", "), "\n\n")

# Serial loop (stable, restartable; parallelize by year if needed)
for (y in years) {
  cat(sprintf("\n========== Year %d ==========\n", y))
  process_year_mrbrt(y, baseline_data)
}

# ==================== Aggregation ====================
cat("\n\nMerging results...\n")
nat_files <- list.files(output_folder, pattern = "IHD_national_\\d{4}\\.csv", full.names = TRUE)

if (length(nat_files) > 0) {
  national_all <- rbindlist(lapply(nat_files, fread))
  fwrite(national_all, file.path(output_folder, "IHD_national_all_years.csv"))
  
  summary_by_year <- national_all[, .(
    Deaths_total = sum(Deaths_total),
    Deaths_lower = sum(Deaths_lower),
    Deaths_upper = sum(Deaths_upper)), by = Year]
  setorder(summary_by_year, Year)
  cat("===== NATIONAL SUMMARY BY YEAR =====\n"); print(summary_by_year)
  
  summary_by_group <- national_all[, .(
    Deaths_total = sum(Deaths_total),
    Deaths_lower = sum(Deaths_lower),
    Deaths_upper = sum(Deaths_upper)), by = Sex_age]
  setorder(summary_by_group, Sex_age)
  cat("\n===== NATIONAL SUMMARY BY AGE-SEX GROUP =====\n"); print(summary_by_group)
  
  cat("\n===== TOTAL (2005-2023) =====\n")
  cat("Total deaths:", format(sum(national_all$Deaths_total), big.mark = ","), "\n")
  cat("95% CI: [", format(sum(national_all$Deaths_lower), big.mark = ","), ", ",
      format(sum(national_all$Deaths_upper), big.mark = ","), "]\n")
}

cat("\n===== ALL DONE =====\n")