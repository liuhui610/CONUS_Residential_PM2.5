# ==================== Load Packages ====================
library(data.table)
library(Rcpp)
library(parallel)
library(doParallel)
library(foreach)

set.seed(12345)

# Path settings
concentration_folder <- "./data/Concentration/"
mrbrt_file           <- "./data/MR-BRT/IHD.csv"
baseline_file        <- "./data/BMR/IHD.csv"
output_folder        <- "./results/IHD/"

if (!dir.exists(output_folder)) dir.create(output_folder, recursive = TRUE)

# Exposure parameters
Cout_RMSE    <- 1.7
Cin_RMSE     <- 0.9
frac_indoor  <- 0.8
frac_outdoor <- 0.2

# Monte Carlo simulations
Np           <- 100
Ne           <- 50

# TMREL parameters (Uniform distribution 2.4 - 5.9 μg/m3)
TMREL_MIN     <- 2.4
TMREL_MAX     <- 5.9

# Generate TMREL samples for Np parameter draws
tmrel_samples <- runif(Np, TMREL_MIN, TMREL_MAX)

age_sex_groups <- c(
  "Male_0_14", "Male_15_49", "Male_50_69", "Male_70_plus",
  "Female_0_14", "Female_15_49", "Female_50_69", "Female_70_plus"
)

CHUNK_SIZE      <- 50000
N_THREADS_INNER <- 4

# ==================== Read MR-BRT Curve ====================
cat("Loading MR-BRT curve...\n")
mrbrt_dt <- fread(mrbrt_file)
setorder(mrbrt_dt, Concentration)

cat("MR-BRT columns:", names(mrbrt_dt), "\n")

mrbrt_conc  <- mrbrt_dt$Concentration
mrbrt_mean  <- mrbrt_dt$`MRBRT-mean`   
mrbrt_lower <- mrbrt_dt$`MRBRT-lower`  
mrbrt_upper <- mrbrt_dt$`MRBRT-upper`  

cat(sprintf("MR-BRT loaded: %d rows, conc range [%.2f, %.2f]\n",
            nrow(mrbrt_dt), min(mrbrt_conc), max(mrbrt_conc)))

# ==================== C++ MR-BRT Interpolation ====================
cpp_code <- '
#include <Rcpp.h>
#include <omp.h>
#include <vector>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>

using namespace Rcpp;
// [[Rcpp::plugins(openmp)]]

inline double interp_linear(double x,
                            const std::vector<double>& xv,
                            const std::vector<double>& yv) {
  if (x <= xv.front()) return yv.front();
  if (x >= xv.back()) return yv.back();
  auto it = std::lower_bound(xv.begin(), xv.end(), x);
  size_t i = std::distance(xv.begin(), it) - 1;
  double x0 = xv[i], x1 = xv[i+1];
  double y0 = yv[i], y1 = yv[i+1];
  return y0 + (y1 - y0) * (x - x0) / (x1 - x0);
}

// [[Rcpp::export]]
List calculate_deaths_mrbrt(
    NumericMatrix exposure_mat,
    NumericVector pop_vec,
    NumericVector bmr_samples,
    NumericVector tmrel_samples,    // TMREL samples
    NumericVector mrbrt_conc,
    NumericVector mrbrt_mean,       // MRBRT mean curve
    NumericVector mrbrt_lower,      // MRBRT lower bound
    NumericVector mrbrt_upper,      // MRBRT upper bound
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

  // Random number generator (for MR-BRT curve parameter uncertainty)
  std::random_device rd;

  #pragma omp parallel num_threads(n_threads)
  {
    // Create independent random number generator per thread (thread-safe)
    std::mt19937 local_gen(rd());
    std::normal_distribution<> norm_dist(0.0, 1.0);
    
    #pragma omp for schedule(dynamic, 64)
    for (int i = 0; i < n_rows; i++) {

      double pop_val = pop_vec[i];
      if (pop_val <= 0) continue;

      std::vector<double> deaths(total_sims);
      int idx = 0;

      for (int e = 0; e < Ne; e++) {
        double C = exposure_mat(i, e);
        if (C < 0) C = 0;

        for (int p = 0; p < Np; p++) {
          double bmr = bmr_samples[p];
          double tmrel = tmrel_samples[p];
          
          // 1. Compute MRBRT at TMREL and its standard error
          double m_tmrel = interp_linear(tmrel, c_vec, m_vec);
          double l_tmrel = interp_linear(tmrel, c_vec, l_vec);
          double u_tmrel = interp_linear(tmrel, c_vec, u_vec);
          // 95% CI width corresponds to approximately 3.92 standard deviations
          double sd_tmrel = (u_tmrel - l_tmrel) / 3.92;
          sd_tmrel = std::max(sd_tmrel, 0.0); // Prevent negative values
          
          // 2. Compute MRBRT at C and its standard error
          double m_C = interp_linear(C, c_vec, m_vec);
          double l_C = interp_linear(C, c_vec, l_vec);
          double u_C = interp_linear(C, c_vec, u_vec);
          double sd_C = (u_C - l_C) / 3.92;
          sd_C = std::max(sd_C, 0.0);

          // 3. Sample MR-BRT curve parameter uncertainty (part of parameter uncertainty)
          double rand_z_tmrel = norm_dist(local_gen); 
          double rand_z_C     = norm_dist(local_gen);
          
          double mrbrt_C_perturbed    = m_C + rand_z_C * sd_C;
          double mrbrt_tmrel_perturbed = m_tmrel + rand_z_tmrel * sd_tmrel;

          // Safeguard: MRBRT curve values are typically not below 0
          if (mrbrt_C_perturbed < 0) mrbrt_C_perturbed = 0;
          if (mrbrt_tmrel_perturbed < 0) mrbrt_tmrel_perturbed = 0;

          // 4. Calculate PAF
          // PAF = ( MRBRT(C) - MRBRT(TMREL) ) / (1 + MRBRT(C))
          double numerator = mrbrt_C_perturbed - mrbrt_tmrel_perturbed;
          if (numerator < 0) numerator = 0; // No attributable risk when C < TMREL
          
          double denominator = 1.0 + mrbrt_C_perturbed;
          double paf = numerator / denominator;

          // 5. Calculate deaths
          deaths[idx++] = paf * pop_val * bmr;
        }
      }

      std::sort(deaths.begin(), deaths.end());
      result_mean[i]  = std::accumulate(deaths.begin(), deaths.end(), 0.0) / total_sims;
      result_lower[i] = deaths[(int)(0.025 * total_sims)];
      result_upper[i] = deaths[(int)(0.975 * total_sims)];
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

# ==================== Chunked Calculation ====================
calculate_chunk_mrbrt <- function(dt, bmr_vec, pop_vec) {
  
  n_rows <- nrow(dt)
  
  Cin_mat <- pmax(
    matrix(dt$Cin,  nrow = n_rows, ncol = Ne) +
      matrix(rnorm(n_rows * Ne, 0, Cin_RMSE), nrow = n_rows, ncol = Ne),
    0
  )
  
  Cout_mat <- pmax(
    matrix(dt$Cout, nrow = n_rows, ncol = Ne) +
      matrix(rnorm(n_rows * Ne, 0, Cout_RMSE), nrow = n_rows, ncol = Ne),
    0
  )
  
  exposure_mat <- frac_indoor * Cin_mat + frac_outdoor * Cout_mat
  rm(Cin_mat, Cout_mat)
  
  res <- calculate_deaths_mrbrt(
    exposure_mat,
    pop_vec,
    bmr_vec,
    tmrel_samples,     
    mrbrt_conc,
    mrbrt_mean,
    mrbrt_lower,
    mrbrt_upper,
    Np,
    Ne,
    N_THREADS_INNER
  )
  
  rm(exposure_mat)
  gc(full = FALSE)
  
  list(mean = res$mean, lower = res$lower, upper = res$upper)
}

# ==================== Single Year Processing ====================
process_year_mrbrt <- function(year, baseline_data) {
  
  grid_file <- file.path(output_folder, paste0("IHD_grid_", year, ".csv"))
  if (file.exists(grid_file)) {
    cat(sprintf("[%s] Year %d already exists, skipping.\n", Sys.time(), year))
    return(NULL)
  }
  
  cat(sprintf("[%s] Processing year: %d\n", Sys.time(), year))
  
  con_file <- file.path(concentration_folder, paste0(year, ".csv"))
  if (!file.exists(con_file)) {
    cat(sprintf("  File not found: %s\n", con_file))
    return(NULL)
  }
  
  cols <- c("GISJOIN", "ID", "Cin", "Cout", "Population", age_sex_groups)
  dt <- fread(con_file, select = cols)
  dt <- dt[
    Population > 0 &
      Cout > 0 & !is.na(Cout) &
      Cin >= 0 & !is.na(Cin)
  ]
  
  if (nrow(dt) == 0) {
    cat("  No valid data.\n")
    return(NULL)
  }
  
  cat(sprintf("  Valid rows: %d\n", nrow(dt)))
  
  base <- baseline_data[Year == year]
  if (nrow(base) == 0) {
    cat("  No baseline data.\n")
    return(NULL)
  }
  
  bmr_list <- lapply(age_sex_groups, function(asg) {
    x <- base[Sex_age == asg]
    if (nrow(x) == 0 || x$Value[1] <= 0) return(rep(0, Np))
    m <- x$Value[1] / 1e5
    s <- (x$Upper[1] - x$Lower[1]) / (2 * 1.96 * 1e5)
    pmax(rnorm(Np, m, s), 0)
  })
  names(bmr_list) <- age_sex_groups
  
  active_groups <- names(bmr_list)[sapply(bmr_list, function(x) any(x > 0))]
  if (length(active_groups) == 0) {
    cat("  No active age groups.\n")
    return(NULL)
  }
  
  cat(sprintf("  Active groups: %s\n", paste(active_groups, collapse = ", ")))
  
  pop_mat <- matrix(0, nrow(dt), length(age_sex_groups))
  colnames(pop_mat) <- age_sex_groups
  for (j in seq_along(age_sex_groups)) {
    pop_mat[, j] <- dt[[age_sex_groups[j]]] * dt$Population
  }
  
  chunks <- ceiling(nrow(dt) / CHUNK_SIZE)
  cat(sprintf("  Total chunks: %d\n", chunks))
  result_list <- vector("list", chunks)
  
  for (k in seq_len(chunks)) {
    row_start <- (k - 1) * CHUNK_SIZE + 1
    row_end   <- min(k * CHUNK_SIZE, nrow(dt))
    rows      <- row_start:row_end
    
    dt_chunk <- dt[rows]
    pop_chunk <- pop_mat[rows, , drop = FALSE]
    
    chunk_result <- data.table(
      GISJOIN = dt_chunk$GISJOIN,
      ID      = dt_chunk$ID
    )
    
    for (asg in active_groups) {
      j <- which(age_sex_groups == asg)
      res <- calculate_chunk_mrbrt(
        dt_chunk,
        bmr_list[[asg]],
        pop_chunk[, j]
      )
      chunk_result[[asg]]           <- res$mean
      chunk_result[[paste0(asg, "_lower")]] <- res$lower
      chunk_result[[paste0(asg, "_upper")]] <- res$upper
    }
    
    result_list[[k]] <- chunk_result
    cat(sprintf("  Chunk %d/%d done\n", k, chunks))
  }
  
  grid <- rbindlist(result_list, fill = TRUE)
  fwrite(grid, grid_file)
  
  nat <- data.table(
    Year = year,
    Sex_age = age_sex_groups,
    Deaths_total = sapply(age_sex_groups, function(x)
      if (x %in% active_groups) sum(grid[[x]], na.rm = TRUE) else 0),
    Deaths_lower = sapply(age_sex_groups, function(x) {
      nm <- paste0(x, "_lower")
      if (nm %in% names(grid)) sum(grid[[nm]], na.rm = TRUE) else 0
    }),
    Deaths_upper = sapply(age_sex_groups, function(x) {
      nm <- paste0(x, "_upper")
      if (nm %in% names(grid)) sum(grid[[nm]], na.rm = TRUE) else 0
    })
  )
  
  fwrite(nat, file.path(output_folder, paste0("IHD_national_", year, ".csv")))
  cat(sprintf("[%s] Year %d done.\n", Sys.time(), year))
  nat
}

# ==================== Main Program (Batch Processing 2005–2023) ====================
cat("===== IHD Mortality (MR-BRT Pipeline) =====\n\n")

baseline_data <- fread(baseline_file)
setkey(baseline_data, Year)

years <- 2005:2023
cat("Processing years:", paste(years, collapse = ", "), "\n\n")

for (y in years) {
  cat(sprintf("\n========== Year %d ==========\n", y))
  process_year_mrbrt(y, baseline_data)
}

# ==================== Summary ====================
cat("\n\nMerging results...\n")

nat_files <- list.files(output_folder, pattern = "IHD_national_\\d{4}\\.csv", full.names = TRUE)

if (length(nat_files) > 0) {
  national_all <- rbindlist(lapply(nat_files, fread))
  fwrite(national_all, file.path(output_folder, "IHD_national_all_years.csv"))
  
  summary_by_year <- national_all[, .(
    Deaths_total = sum(Deaths_total),
    Deaths_lower = sum(Deaths_lower),
    Deaths_upper = sum(Deaths_upper)
  ), by = Year]
  setorder(summary_by_year, Year)
  
  cat("===== NATIONAL SUMMARY BY YEAR =====\n")
  print(summary_by_year)
  
  summary_by_group <- national_all[, .(
    Deaths_total = sum(Deaths_total),
    Deaths_lower = sum(Deaths_lower),
    Deaths_upper = sum(Deaths_upper)
  ), by = Sex_age]
  setorder(summary_by_group, Sex_age)
  
  cat("\n===== NATIONAL SUMMARY BY AGE-SEX GROUP =====\n")
  print(summary_by_group)
  
  cat("\n===== TOTAL (2005–2023) =====\n")
  cat("Total deaths:", format(sum(national_all$Deaths_total), big.mark = ","), "\n")
  cat("95% CI: [",
      format(sum(national_all$Deaths_lower), big.mark = ","), ", ",
      format(sum(national_all$Deaths_upper), big.mark = ","), "]\n")
}

cat("\n===== ALL DONE =====\n")