
# -------------------- Packages --------------------
suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(spdep)
  library(viridis)
  library(RColorBrewer)
})

# -------------------- User configuration --------------------
mortality_file <- "data/TOT_county_2005_2023_mean.csv"   # TODO
county_shp_path <- "data/cb_2024_us_county_500k.shp"     # TODO
region_lines_path <- "data/usa_continent_region_lines.shp" # 
output_root <- "output/moran"                            # TODO

period <- "2005_2023"   # label used in output paths and plots
SEED   <- 123           # global random seed

out_dir <- file.path(output_root, period)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------- 1. Read data --------------------
cat(strrep("=", 60), "\nStep 1: reading mortality data\n", strrep("=", 60), "\n", sep = "")

mortality_data <- fread(mortality_file)

required_cols <- c("State", "County", "County_Key", "Deaths",
                   "Age_Adj_Rate", "Population", "Crude_Rate")
missing_cols <- setdiff(required_cols, names(mortality_data))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

county_shp <- st_read(county_shp_path, quiet = TRUE)

region_lines <- NULL
if (!is.null(region_lines_path) && file.exists(region_lines_path)) {
  region_lines <- st_read(region_lines_path, quiet = TRUE)
  cat(sprintf("Region boundary lines loaded: %d features\n", nrow(region_lines)))
} else {
  cat("Region boundary lines not provided; maps will omit them.\n")
}

cat(sprintf("Mortality rows: %s\n", format(nrow(mortality_data), big.mark = ",")))
cat(sprintf("County shapefile features: %s\n", format(nrow(county_shp), big.mark = ",")))

# -------------------- 2. Preprocess and match --------------------
cat("\n", strrep("=", 60), "\nStep 2: preprocessing and matching\n", strrep("=", 60), "\n", sep = "")

county_shp$NAME_clean <- trimws(toupper(county_shp$NAME))
mortality_data$County_clean <- trimws(toupper(mortality_data$County))

# Normalize State to a 2-letter abbreviation
if (all(nchar(mortality_data$State) == 2)) {
  mortality_data$STUSPS <- mortality_data$State
} else if (all(nchar(mortality_data$State) > 2)) {
  state_abbr <- data.frame(
    full_name = toupper(state.name),
    STUSPS    = state.abb,
    stringsAsFactors = FALSE
  )
  state_abbr <- rbind(state_abbr,
                      data.frame(full_name = "DISTRICT OF COLUMBIA", STUSPS = "DC"))
  mortality_data <- merge(mortality_data, state_abbr,
                          by.x = "State", by.y = "full_name", all.x = TRUE)
} else {
  stop("State column mixes abbreviations and full names; please standardize it first.")
}

# Join mortality to county polygons
merged_data <- county_shp %>%
  left_join(mortality_data, by = c("STUSPS" = "STUSPS", "NAME_clean" = "County_clean"))

# Restrict to CONUS counties with valid values
conus_exclude <- c("AK", "HI", "PR", "VI", "MP", "GU", "AS")
mainland_data <- merged_data %>%
  filter(!is.na(Deaths), !is.na(Age_Adj_Rate), !STUSPS %in% conus_exclude)

cat(sprintf("\nCONUS counties with data: %s\n", format(nrow(mainland_data), big.mark = ",")))
cat(sprintf("Deaths range: %.2f - %.2f\n",
            range(mainland_data$Deaths, na.rm = TRUE)[1],
            range(mainland_data$Deaths, na.rm = TRUE)[2]))
cat(sprintf("Age-adjusted rate range: %.2f - %.2f per 100k\n",
            range(mainland_data$Age_Adj_Rate, na.rm = TRUE)[1],
            range(mainland_data$Age_Adj_Rate, na.rm = TRUE)[2]))

# Align CRS for optional region lines
if (!is.null(region_lines) && st_crs(region_lines) != st_crs(mainland_data)) {
  region_lines <- st_transform(region_lines, st_crs(mainland_data))
  cat("Region lines reprojected to match county data.\n")
}

# Ensure GEOID (5-digit county FIPS)
if (!"GEOID" %in% names(mainland_data)) {
  if (all(c("STATEFP", "COUNTYFP") %in% names(mainland_data))) {
    mainland_data$GEOID <- paste0(mainland_data$STATEFP, mainland_data$COUNTYFP)
  } else {
    stop("Cannot construct GEOID: missing STATEFP/COUNTYFP.")
  }
}

# -------------------- 3. Spatial weights --------------------
cat("\n", strrep("=", 60), "\nStep 3: spatial weights\n", strrep("=", 60), "\n", sep = "")

# Queen contiguity; islands are handled by zero.policy = TRUE downstream
nb <- poly2nb(mainland_data, queen = TRUE)
cat(sprintf("Neighbors: mean = %.2f, islands (0 neighbors) = %d\n",
            mean(card(nb)), sum(card(nb) == 0)))

lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

# -------------------- 4. Global Moran's I --------------------
cat("\n", strrep("=", 60), "\nStep 4: global Moran's I\n", strrep("=", 60), "\n", sep = "")

moran_deaths <- moran.test(mainland_data$Deaths,       lw, zero.policy = TRUE)
moran_rate   <- moran.test(mainland_data$Age_Adj_Rate, lw, zero.policy = TRUE)

cat("\n[Deaths] global Moran's I\n"); print(moran_deaths)
cat("\n[Age_Adj_Rate] global Moran's I\n"); print(moran_rate)

# Moran scatter plots
plot_moran_scatter <- function(variable, variable_name, lw, title_prefix) {
  var_std <- as.numeric(scale(variable))
  var_lag <- lag.listw(lw, var_std, zero.policy = TRUE)
  df <- data.frame(x = var_std, y = var_lag)
  
  res <- moran.test(variable, lw, zero.policy = TRUE)
  mi  <- round(res$estimate[1], 4)
  pv  <- round(res$p.value, 4)
  
  ggplot(df, aes(x, y)) +
    geom_point(alpha = 0.5, size = 0.8, color = "steelblue") +
    geom_smooth(method = "lm", se = TRUE, color = "red", fill = "pink", alpha = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    labs(title = paste(title_prefix, "- Moran's I scatter plot"),
         subtitle = sprintf("%s | Moran's I = %.4f (p = %.4f)", period, mi, pv),
         x = paste(variable_name, "(standardized)"),
         y = "Spatial lag (standardized)") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 11),
          panel.grid.minor = element_blank(),
          panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA))
}

ggsave(file.path(out_dir, "Moran_Scatter_Deaths.png"),
       plot_moran_scatter(mainland_data$Deaths, "Deaths", lw, "Deaths"),
       width = 10, height = 8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Moran_Scatter_Rate.png"),
       plot_moran_scatter(mainland_data$Age_Adj_Rate,
                          "Age-adjusted rate (per 100k)", lw, "Age-Adjusted Rate"),
       width = 10, height = 8, dpi = 300, bg = "white")
cat("Moran scatter plots saved.\n")

# -------------------- 5. Local Moran's I (LISA) --------------------
cat("\n", strrep("=", 60), "\nStep 5: local Moran's I (LISA)\n", strrep("=", 60), "\n", sep = "")

lisa_deaths <- localmoran(mainland_data$Deaths,       lw, zero.policy = TRUE)
lisa_rate   <- localmoran(mainland_data$Age_Adj_Rate, lw, zero.policy = TRUE)

mainland_data$Deaths_LocalI <- lisa_deaths[, "Ii"]
mainland_data$Deaths_Pvalue <- lisa_deaths[, "Pr(z != E(Ii))"]
mainland_data$Rate_LocalI   <- lisa_rate[,   "Ii"]
mainland_data$Rate_Pvalue   <- lisa_rate[,   "Pr(z != E(Ii))"]

# -------------------- 6. Cluster classification --------------------
cat("\n", strrep("=", 60), "\nStep 6: cluster classification\n", strrep("=", 60), "\n", sep = "")

mainland_data$Deaths_std <- as.numeric(scale(mainland_data$Deaths))
mainland_data$Rate_std   <- as.numeric(scale(mainland_data$Age_Adj_Rate))
mainland_data$Deaths_lag <- lag.listw(lw, mainland_data$Deaths_std, zero.policy = TRUE)
mainland_data$Rate_lag   <- lag.listw(lw, mainland_data$Rate_std,   zero.policy = TRUE)

alpha <- 0.05
cluster_levels <- c("High-High", "Low-Low", "High-Low", "Low-High", "Not Significant")

classify_cluster <- function(std, lag, p) {
  dplyr::case_when(
    is.na(p) | p > alpha        ~ "Not Significant",
    std > 0 & lag > 0           ~ "High-High",
    std < 0 & lag < 0           ~ "Low-Low",
    std > 0 & lag < 0           ~ "High-Low",
    std < 0 & lag > 0           ~ "Low-High",
    TRUE                        ~ "Not Significant"
  )
}

mainland_data$Deaths_Cluster <- factor(
  classify_cluster(mainland_data$Deaths_std, mainland_data$Deaths_lag,
                   mainland_data$Deaths_Pvalue),
  levels = cluster_levels)
mainland_data$Rate_Cluster <- factor(
  classify_cluster(mainland_data$Rate_std, mainland_data$Rate_lag,
                   mainland_data$Rate_Pvalue),
  levels = cluster_levels)

cat("\n[Deaths] cluster counts:\n"); print(table(mainland_data$Deaths_Cluster, useNA = "ifany"))
cat("\n[Age_Adj_Rate] cluster counts:\n"); print(table(mainland_data$Rate_Cluster, useNA = "ifany"))

# -------------------- 7. Save spatial statistics --------------------
cat("\n", strrep("=", 60), "\nStep 7: saving spatial statistics\n", strrep("=", 60), "\n", sep = "")

global_moran <- data.frame(
  Period    = period,
  Variable  = c("Deaths", "Age_Adj_Rate"),
  Morans_I  = c(moran_deaths$estimate[1], moran_rate$estimate[1]),
  Expected_I= c(moran_deaths$estimate[2], moran_rate$estimate[2]),
  Variance  = c(moran_deaths$estimate[3], moran_rate$estimate[3]),
  P_value   = c(moran_deaths$p.value,     moran_rate$p.value),
  Z_score   = c(moran_deaths$statistic,   moran_rate$statistic)
)

local_moran_df <- data.frame(
  GEOID = mainland_data$GEOID,
  STUSPS = mainland_data$STUSPS,
  County = mainland_data$NAME_clean,
  Deaths = mainland_data$Deaths,
  Age_Adj_Rate = mainland_data$Age_Adj_Rate,
  Population = mainland_data$Population,
  Crude_Rate = mainland_data$Crude_Rate,
  Deaths_LocalI = mainland_data$Deaths_LocalI,
  Deaths_Pvalue = mainland_data$Deaths_Pvalue,
  Deaths_Cluster = mainland_data$Deaths_Cluster,
  Rate_LocalI = mainland_data$Rate_LocalI,
  Rate_Pvalue = mainland_data$Rate_Pvalue,
  Rate_Cluster = mainland_data$Rate_Cluster,
  stringsAsFactors = FALSE
)
local_moran_df <- local_moran_df[order(-abs(local_moran_df$Deaths_LocalI)), ]

fwrite(global_moran,   file.path(out_dir, "global_moran_index.csv"))
fwrite(local_moran_df, file.path(out_dir, "local_moran_results.csv"))
cat("Saved global_moran_index.csv and local_moran_results.csv.\n")

# -------------------- 8-9. LISA maps --------------------
cat("\n", strrep("=", 60), "\nStep 8-9: LISA cluster maps\n", strrep("=", 60), "\n", sep = "")

cluster_colors <- c("High-High" = "#D73027",
                    "Low-Low"   = "#313695",
                    "High-Low"  = "#FDB863",
                    "Low-High"  = "#74A9CF",
                    "Not Significant" = "#E0E0E0")

base_map <- function(var, title, subtitle, with_legend) {
  p <- ggplot() +
    geom_sf(data = mainland_data, aes(fill = .data[[var]]),
            color = "gray50", size = 0.05) +
    { if (!is.null(region_lines))
      geom_sf(data = region_lines, color = "black", linewidth = 0.4, fill = NA) } +
    scale_fill_manual(values = cluster_colors, name = "LISA cluster",
                      na.value = "gray90",
                      guide = if (with_legend) guide_legend(
                        title.position = "top", title.hjust = 0.5,
                        ncol = 1, keyheight = unit(0.6, "cm"),
                        keywidth = unit(0.6, "cm")) else "none") +
    coord_sf(xlim = c(-125, -65), ylim = c(24, 50)) +
    labs(title = title, subtitle = subtitle) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          legend.position = if (with_legend) "right" else "none",
          legend.title = element_text(size = 14, face = "bold"),
          legend.text  = element_text(size = 12),
          axis.text = element_blank(), axis.title = element_blank(),
          axis.ticks = element_blank(), panel.grid = element_blank(),
          panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA))
  p
}

subtitle_txt <- if (!is.null(region_lines)) "Black lines: region boundaries" else ""

for (spec in list(
  list(var = "Deaths_Cluster", prefix = "Deaths_LISA_map",
       title = paste("Deaths LISA cluster map", period)),
  list(var = "Rate_Cluster", prefix = "Rate_LISA_map",
       title = paste("Age-adjusted mortality rate LISA cluster map", period))
)) {
  for (lg in c(TRUE, FALSE)) {
    fn <- sprintf("%s_%s.png", spec$prefix, if (lg) "with_legend" else "no_legend")
    ggsave(file.path(out_dir, fn),
           base_map(spec$var, spec$title, subtitle_txt, lg),
           width = 16, height = 10, dpi = 300, bg = "white")
  }
  cat(sprintf("Saved %s maps.\n", spec$prefix))
}

# -------------------- 10. Bivariate comparison map --------------------
cat("\n", strrep("=", 60), "\nStep 10: bivariate comparison map\n", strrep("=", 60), "\n", sep = "")

mainland_data$Both_Cluster <- factor(dplyr::case_when(
  mainland_data$Deaths_Cluster == "High-High" & mainland_data$Rate_Cluster == "High-High" ~ "Both HH",
  mainland_data$Deaths_Cluster == "Low-Low"   & mainland_data$Rate_Cluster   == "Low-Low"   ~ "Both LL",
  mainland_data$Deaths_Cluster == "High-High" ~ "Deaths HH only",
  mainland_data$Rate_Cluster   == "High-High" ~ "Rate HH only",
  mainland_data$Deaths_Cluster == "Low-Low"   ~ "Deaths LL only",
  mainland_data$Rate_Cluster   == "Low-Low"   ~ "Rate LL only",
  TRUE ~ "Other/Not Significant"
))

p_both <- ggplot() +
  geom_sf(data = mainland_data, aes(fill = Both_Cluster),
          color = "gray50", size = 0.05) +
  { if (!is.null(region_lines))
    geom_sf(data = region_lines, color = "black", linewidth = 0.4, fill = NA) } +
  scale_fill_manual(
    values = c("Both HH" = "#FB8072", "Both LL" = "#80B1D3",
               "Deaths HH only" = "#FCCDE5", "Rate HH only" = "#FDB462",
               "Deaths LL only" = "#8DD3C7", "Rate LL only" = "#B3DE69",
               "Other/Not Significant" = "#D9D9D9"),
    name = "Cluster type", na.value = "gray90") +
  coord_sf(xlim = c(-125, -65), ylim = c(24, 50)) +
  labs(title = paste("Comparison of Deaths and Age-Adjusted Rate LISA clusters", period),
       subtitle = "Red shades: High-High; blue shades: Low-Low") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 12),
        legend.position = "right",
        legend.title = element_text(size = 12, face = "bold"),
        legend.text  = element_text(size = 10),
        axis.text = element_blank(), axis.title = element_blank(),
        axis.ticks = element_blank(), panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA))
ggsave(file.path(out_dir, "Both_Cluster_comparison.png"), p_both,
       width = 16, height = 10, dpi = 300, bg = "white")
cat("Saved bivariate comparison map.\n")

# -------------------- 11. Text report --------------------
cat("\n", strrep("=", 60), "\nStep 11: analysis report\n", strrep("=", 60), "\n", sep = "")

report_path <- file.path(out_dir, "analysis_report.txt")
sink(report_path)
on.exit(sink(), add = TRUE)

cat(strrep("=", 80), "\n")
cat("County-level spatial autocorrelation of mortality burden\n")
cat(strrep("=", 80), "\n\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Period:", period, "\n\n")

cat("1. Data summary\n", strrep("-", 40), "\n", sep = "")
cat(sprintf("  Counties analysed: %s\n", format(nrow(mainland_data), big.mark = ",")))
cat(sprintf("  Mean neighbors: %.2f\n", mean(card(nb))))
cat(sprintf("  Deaths range: %.2f - %.2f\n",
            range(mainland_data$Deaths)[1], range(mainland_data$Deaths)[2]))
cat(sprintf("  Age-adjusted rate range: %.2f - %.2f per 100k\n",
            range(mainland_data$Age_Adj_Rate)[1],
            range(mainland_data$Age_Adj_Rate)[2]))

cat("\n2. Global Moran's I\n", strrep("-", 40), "\n", sep = "")
for (nm in c("Deaths", "Age_Adj_Rate")) {
  r <- if (nm == "Deaths") moran_deaths else moran_rate
  cat(sprintf("\n[%s]\n", nm))
  cat(sprintf("  Moran's I: %.4f\n", r$estimate[1]))
  cat(sprintf("  Expected I: %.4f\n", r$estimate[2]))
  cat(sprintf("  P-value: %.4f\n", r$p.value))
  cat(sprintf("  Z-score: %.4f\n", r$statistic))
}

cat("\n3. LISA cluster counts\n", strrep("-", 40), "\n", sep = "")
cat("\n[Deaths]\n"); print(table(mainland_data$Deaths_Cluster))
cat("\n[Age_Adj_Rate]\n"); print(table(mainland_data$Rate_Cluster))

cat("\n4. Interpretation\n", strrep("-", 40), "\n", sep = "")
for (nm in c("Deaths", "Age_Adj_Rate")) {
  r <- if (nm == "Deaths") moran_deaths else moran_rate
  if (r$p.value < 0.05) {
    dir <- if (r$estimate[1] > 0) "positive" else "negative"
    cat(sprintf("  %s shows significant %s spatial autocorrelation.\n", nm, dir))
  } else {
    cat(sprintf("  %s shows no significant spatial autocorrelation.\n", nm))
  }
}

cat("\n5. Hotspot counties (High-High)\n", strrep("-", 40), "\n", sep = "")
cat(sprintf("  Deaths HH counties: %d\n",
            sum(mainland_data$Deaths_Cluster == "High-High", na.rm = TRUE)))
cat(sprintf("  Age-adjusted rate HH counties: %d\n",
            sum(mainland_data$Rate_Cluster == "High-High", na.rm = TRUE)))

sink()
cat("Saved analysis_report.txt.\n")

cat("\n", strrep("=", 60), "\nAll done. Outputs in: ", out_dir, "\n", strrep("=", 60), "\n", sep = "")