rm(list = ls())
# Module 3: Habitat Heterogeneity Analysis (with PAR integration)
# Output directory: D:/YXYR/Urban park/All/3 HH

# ============================================================
# 1. Load packages
# ============================================================
library(tidyverse)
library(vegan)
library(readxl)
library(writexl)
library(openxlsx)
library(gridExtra)
library(grid)
library(patchwork)
library(corrplot)
library(ggpubr)
library(car)

# ============================================================
# Set working directory and output directory
# ============================================================
output_dir <- "D:/YXYR/Urban park/All/3 HH"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

setwd(output_dir)
cat("===== Working directory set to:", output_dir, "=====\n\n")

# ============================================================
# 2. Read data
# ============================================================
cat("===== 1. Reading data =====\n")

# Read input files
park_info <- read_excel("D:/YXYR/Urban park/All/Input/Park_Information.xlsx")
micro_diversity <- read_excel("D:/YXYR/Urban park/All/Input/Microbial_Diversity.xlsx")
soil_properties <- read_excel("D:/YXYR/Urban park/All/Input/Soil_Properties.xlsx")

cat("✓ Park information rows:", nrow(park_info), "\n")
cat("✓ Microbial data rows:", nrow(micro_diversity), "\n")
cat("✓ Soil properties rows:", nrow(soil_properties), "\n\n")

# ============================================================
# 3. Data preprocessing
# ============================================================
cat("===== 2. Data preprocessing =====\n")

# Clean soil data
soil_data <- soil_properties
names(soil_data)[1:2] <- c("Sample_ID", "Park_ID")

# Calculate Sand
soil_data$Sand <- soil_data$Fine_Sand + soil_data$Coarse_Sand

# Ensure numeric columns
soil_data <- soil_data %>%
  mutate(
    pH = as.numeric(pH),
    Moisture = as.numeric(Moisture),
    EC = as.numeric(EC),
    SOM = as.numeric(SOM),
    TN = as.numeric(TN),
    Clay = as.numeric(Clay),
    Silt = as.numeric(Silt),
    Sand = as.numeric(Sand)
  )

# Clean microbial data
micro_data <- micro_diversity %>%
  mutate(
    Bacteria_Chao1 = as.numeric(Bacteria_Chao1),
    Fungi_Chao1 = as.numeric(Fungi_Chao1),
    Protist_Chao1 = as.numeric(Protist_Chao1),
    Metazoa_Chao1 = as.numeric(Metazoa_Chao1)
  )

cat("✓ Data preprocessing completed\n\n")

# ============================================================
# 4. Check sample size per park
# ============================================================
cat("===== 3. Sample size check =====\n")

sample_counts <- soil_data %>%
  group_by(Park_ID) %>%
  summarise(N_samples = n(), .groups = "drop")

print(sample_counts)

# All parks have 9 samples, so all are valid
valid_parks <- sample_counts$Park_ID
cat("✓ All", length(valid_parks), "parks have", min(sample_counts$N_samples), "samples\n\n")

soil_data <- soil_data %>% filter(Park_ID %in% valid_parks)
micro_data <- micro_data %>% filter(Park_ID %in% valid_parks)
park_info <- park_info %>% filter(Park_ID %in% valid_parks)

# ============================================================
# 5. Calculate habitat heterogeneity indices
# ============================================================
cat("===== 4. Calculating habitat heterogeneity =====\n")

park_ids <- unique(soil_data$Park_ID)
heterogeneity_list <- list()

for(i in seq_along(park_ids)) {
  park_id <- park_ids[i]
  park_soil <- soil_data %>% filter(Park_ID == park_id)
  
  # Extract soil variables
  soil_vars <- park_soil[, c("pH", "SOM", "TN", "EC", "Moisture", "Clay", "Silt", "Sand")]
  soil_vars <- soil_vars[complete.cases(soil_vars), ]
  
  if(nrow(soil_vars) >= 2) {
    # Standardize
    soil_scaled <- scale(soil_vars)
    # Calculate mean distance
    dist_matrix <- dist(soil_scaled)
    soil_heterogeneity <- mean(dist_matrix, na.rm = TRUE)
  } else {
    soil_heterogeneity <- NA
  }
  
  heterogeneity_list[[i]] <- data.frame(
    Park_ID = park_id,
    N_samples = nrow(park_soil),
    Soil_Heterogeneity = soil_heterogeneity
  )
}

heterogeneity <- do.call(rbind, heterogeneity_list)
heterogeneity <- heterogeneity %>% filter(!is.na(Soil_Heterogeneity))

cat("✓ Heterogeneity indices calculated\n")
cat("  - Valid parks:", nrow(heterogeneity), "\n\n")

if(nrow(heterogeneity) == 0) {
  stop("ERROR: No valid heterogeneity indices calculated.")
}

# Save heterogeneity data
write_xlsx(list(Heterogeneity = heterogeneity), 
           file.path(output_dir, "Heterogeneity_Indices.xlsx"))
cat("✓ Saved: Heterogeneity_Indices.xlsx\n")

# ============================================================
# 6. Calculate park-level microbial diversity means
# ============================================================
cat("===== 5. Calculating microbial diversity means =====\n")

micro_means <- micro_data %>%
  group_by(Park_ID) %>%
  summarise(
    Bacteria_Chao1 = mean(Bacteria_Chao1, na.rm = TRUE),
    Fungi_Chao1 = mean(Fungi_Chao1, na.rm = TRUE),
    Protist_Chao1 = mean(Protist_Chao1, na.rm = TRUE),
    Metazoa_Chao1 = mean(Metazoa_Chao1, na.rm = TRUE),
    n_samples_micro = n(),
    .groups = "drop"
  )

cat("✓ Microbial means calculated\n\n")

# ============================================================
# 7. Merge all data (including PAR from park_info)
# ============================================================
cat("===== 6. Merging analysis data (including PAR) =====\n")

analysis_data <- heterogeneity %>%
  left_join(micro_means, by = "Park_ID") %>%
  left_join(park_info %>% dplyr::select(Park_ID, Area_m2, PAR), by = "Park_ID") %>%
  filter(complete.cases(.)) %>%
  mutate(
    log_Area = log10(Area_m2),
    Multidiversity = (Bacteria_Chao1 + Fungi_Chao1 + Protist_Chao1 + Metazoa_Chao1) / 4
  )

cat("✓ Final analysis dataset\n")
cat("  - Parks:", nrow(analysis_data), "\n")
cat("  - Variables: log_Area, PAR, Soil_Heterogeneity, and diversity metrics\n\n")

if(nrow(analysis_data) == 0) {
  stop("ERROR: No complete cases after merging.")
}

# Save merged data
write_xlsx(list(Analysis_Data = analysis_data), 
           file.path(output_dir, "Analysis_Data_Merged.xlsx"))
cat("✓ Saved: Analysis_Data_Merged.xlsx\n")

# ============================================================
# 8. Check simple and multiple regression for Area-Heterogeneity
# ============================================================
cat("===== 7. Checking Area-Heterogeneity relationships =====\n")

# Simple regression: Area only
model_area_simple <- lm(Soil_Heterogeneity ~ log_Area, data = analysis_data)
summary_area_simple <- summary(model_area_simple)

# Simple regression: PAR only
model_par_simple <- lm(Soil_Heterogeneity ~ PAR, data = analysis_data)
summary_par_simple <- summary(model_par_simple)

# Multiple regression: Area + PAR
model_landscape <- lm(Soil_Heterogeneity ~ log_Area + PAR, data = analysis_data)
summary_landscape <- summary(model_landscape)

cat("Simple regression (Area only):\n")
cat("  Coefficient:", round(coef(model_area_simple)[2], 3), 
    " p=", format.pval(summary_area_simple$coefficients[2,4], digits=3), 
    " R²=", round(summary_area_simple$r.squared, 3), "\n")
cat("Simple regression (PAR only):\n")
cat("  Coefficient:", round(coef(model_par_simple)[2], 3), 
    " p=", format.pval(summary_par_simple$coefficients[2,4], digits=3), 
    " R²=", round(summary_par_simple$r.squared, 3), "\n")
cat("Multiple regression (Area + PAR):\n")
cat("  Area coefficient:", round(coef(model_landscape)[2], 3), 
    " p=", format.pval(summary_landscape$coefficients[2,4], digits=3), "\n")
cat("  PAR coefficient:", round(coef(model_landscape)[3], 3), 
    " p=", format.pval(summary_landscape$coefficients[3,4], digits=3), 
    " Model R²=", round(summary_landscape$r.squared, 3), "\n\n")

# ============================================================
# 9. Standardize variables
# ============================================================
cat("===== 8. Standardizing variables =====\n")

std_data <- analysis_data %>%
  mutate(
    log_Area_std = scale(log_Area)[,1],
    PAR_std = scale(PAR)[,1],
    Soil_Heterogeneity_std = scale(Soil_Heterogeneity)[,1],
    Bacteria_std = scale(Bacteria_Chao1)[,1],
    Fungi_std = scale(Fungi_Chao1)[,1],
    Protist_std = scale(Protist_Chao1)[,1],
    Metazoa_std = scale(Metazoa_Chao1)[,1],
    Multidiversity_std = scale(Multidiversity)[,1]
  )

cat("✓ All variables standardized\n\n")

# ============================================================
# 10. Define group order and colors
# ============================================================
group_order <- c("Multidiversity", "Bacteria", "Fungi", "Protist", "Metazoa")

groups <- c("Multidiversity_std", "Bacteria_std", "Fungi_std", "Protist_std", "Metazoa_std")
group_names <- c(
  "Multidiversity_std" = "Multidiversity",
  "Bacteria_std" = "Bacteria",
  "Fungi_std" = "Fungi",
  "Protist_std" = "Protist",
  "Metazoa_std" = "Metazoa"
)

group_colors <- c(
  "Multidiversity" = "#984EA3",
  "Bacteria" = "#E64B35FF", 
  "Fungi" = "#4DBBD5FF", 
  "Protist" = "#00A087FF",
  "Metazoa" = "#3C5488FF"
)

# ============================================================
# 11. Mediation analysis function (with two IVs)
# ============================================================
cat("===== 9. Running mediation analysis with Area and PAR =====\n")

run_mediation_dual <- function(dv_std, mv_std, iv1_std, iv2_std, data) {
  
  # Complete cases
  temp_data <- data[, c(iv1_std, iv2_std, mv_std, dv_std)]
  temp_data <- temp_data[complete.cases(temp_data), ]
  
  if(nrow(temp_data) < 5) return(NULL)
  
  # Path a1: IV1 -> MV
  model_a1 <- lm(temp_data[[mv_std]] ~ temp_data[[iv1_std]])
  a1_coef <- coef(model_a1)[2]
  a1_p <- summary(model_a1)$coefficients[2, 4]
  
  # Path a2: IV2 -> MV
  model_a2 <- lm(temp_data[[mv_std]] ~ temp_data[[iv2_std]])
  a2_coef <- coef(model_a2)[2]
  a2_p <- summary(model_a2)$coefficients[2, 4]
  
  # Path a_both: Both IVs -> MV
  model_a_both <- lm(temp_data[[mv_std]] ~ temp_data[[iv1_std]] + temp_data[[iv2_std]])
  a1_both_coef <- coef(model_a_both)[2]
  a2_both_coef <- coef(model_a_both)[3]
  a1_both_p <- summary(model_a_both)$coefficients[2, 4]
  a2_both_p <- summary(model_a_both)$coefficients[3, 4]
  
  # Path b and c': MV + IVs -> DV
  model_b <- lm(temp_data[[dv_std]] ~ temp_data[[mv_std]] + temp_data[[iv1_std]] + temp_data[[iv2_std]])
  b_coef <- coef(model_b)[2]
  b_p <- summary(model_b)$coefficients[2, 4]
  c1_prime_coef <- coef(model_b)[3]
  c1_prime_p <- summary(model_b)$coefficients[3, 4]
  c2_prime_coef <- coef(model_b)[4]
  c2_prime_p <- summary(model_b)$coefficients[4, 4]
  
  # Path c: IVs -> DV (total effects)
  model_c1 <- lm(temp_data[[dv_std]] ~ temp_data[[iv1_std]])
  total1_effect <- coef(model_c1)[2]
  total1_p <- summary(model_c1)$coefficients[2, 4]
  
  model_c2 <- lm(temp_data[[dv_std]] ~ temp_data[[iv2_std]])
  total2_effect <- coef(model_c2)[2]
  total2_p <- summary(model_c2)$coefficients[2, 4]
  
  # Mediation effects
  acme1 <- a1_both_coef * b_coef
  acme2 <- a2_both_coef * b_coef
  
  # Bootstrap CI for ACME
  set.seed(123)
  boot_acme1 <- replicate(500, {
    idx <- sample(1:nrow(temp_data), replace = TRUE)
    boot_data <- temp_data[idx, ]
    
    boot_a <- lm(boot_data[[mv_std]] ~ boot_data[[iv1_std]] + boot_data[[iv2_std]])
    boot_b <- lm(boot_data[[dv_std]] ~ boot_data[[mv_std]] + boot_data[[iv1_std]] + boot_data[[iv2_std]])
    
    coef(boot_a)[2] * coef(boot_b)[2]
  })
  
  boot_acme2 <- replicate(500, {
    idx <- sample(1:nrow(temp_data), replace = TRUE)
    boot_data <- temp_data[idx, ]
    
    boot_a <- lm(boot_data[[mv_std]] ~ boot_data[[iv1_std]] + boot_data[[iv2_std]])
    boot_b <- lm(boot_data[[dv_std]] ~ boot_data[[mv_std]] + boot_data[[iv1_std]] + boot_data[[iv2_std]])
    
    coef(boot_a)[3] * coef(boot_b)[2]
  })
  
  acme1_ci <- quantile(boot_acme1, c(0.025, 0.975), na.rm = TRUE)
  acme2_ci <- quantile(boot_acme2, c(0.025, 0.975), na.rm = TRUE)
  
  acme1_p <- 2 * (1 - pnorm(abs(acme1 / sd(boot_acme1, na.rm = TRUE))))
  acme2_p <- 2 * (1 - pnorm(abs(acme2 / sd(boot_acme2, na.rm = TRUE))))
  
  # Proportion mediated
  prop1_mediated <- acme1 / total1_effect
  prop2_mediated <- acme2 / total2_effect
  
  # Significance markers
  a1_sig <- ifelse(a1_p < 0.001, "***", ifelse(a1_p < 0.01, "**", 
                                               ifelse(a1_p < 0.05, "*", ifelse(a1_p < 0.1, ".", ""))))
  a2_sig <- ifelse(a2_p < 0.001, "***", ifelse(a2_p < 0.01, "**", 
                                               ifelse(a2_p < 0.05, "*", ifelse(a2_p < 0.1, ".", ""))))
  a1_both_sig <- ifelse(a1_both_p < 0.001, "***", ifelse(a1_both_p < 0.01, "**", 
                                                         ifelse(a1_both_p < 0.05, "*", ifelse(a1_both_p < 0.1, ".", ""))))
  a2_both_sig <- ifelse(a2_both_p < 0.001, "***", ifelse(a2_both_p < 0.01, "**", 
                                                         ifelse(a2_both_p < 0.05, "*", ifelse(a2_both_p < 0.1, ".", ""))))
  b_sig <- ifelse(b_p < 0.001, "***", ifelse(b_p < 0.01, "**",
                                             ifelse(b_p < 0.05, "*", ifelse(b_p < 0.1, ".", ""))))
  acme1_sig <- ifelse(acme1_p < 0.001, "***", ifelse(acme1_p < 0.01, "**",
                                                     ifelse(acme1_p < 0.05, "*", ifelse(acme1_p < 0.1, ".", ""))))
  acme2_sig <- ifelse(acme2_p < 0.001, "***", ifelse(acme2_p < 0.01, "**",
                                                     ifelse(acme2_p < 0.05, "*", ifelse(acme2_p < 0.1, ".", ""))))
  total1_sig <- ifelse(total1_p < 0.001, "***", ifelse(total1_p < 0.01, "**",
                                                       ifelse(total1_p < 0.05, "*", ifelse(total1_p < 0.1, ".", ""))))
  total2_sig <- ifelse(total2_p < 0.001, "***", ifelse(total2_p < 0.01, "**",
                                                       ifelse(total2_p < 0.05, "*", ifelse(total2_p < 0.1, ".", ""))))
  
  return(list(
    a1_coef = a1_coef, a1_p = a1_p, a1_sig = a1_sig,
    a2_coef = a2_coef, a2_p = a2_p, a2_sig = a2_sig,
    a1_both_coef = a1_both_coef, a1_both_p = a1_both_p, a1_both_sig = a1_both_sig,
    a2_both_coef = a2_both_coef, a2_both_p = a2_both_p, a2_both_sig = a2_both_sig,
    b_coef = b_coef, b_p = b_p, b_sig = b_sig,
    c1_prime_coef = c1_prime_coef, c1_prime_p = c1_prime_p,
    c2_prime_coef = c2_prime_coef, c2_prime_p = c2_prime_p,
    total1_effect = total1_effect, total1_p = total1_p, total1_sig = total1_sig,
    total2_effect = total2_effect, total2_p = total2_p, total2_sig = total2_sig,
    acme1 = acme1, acme1_ci = acme1_ci, acme1_p = acme1_p, acme1_sig = acme1_sig,
    acme2 = acme2, acme2_ci = acme2_ci, acme2_p = acme2_p, acme2_sig = acme2_sig,
    prop1_mediated = prop1_mediated, prop2_mediated = prop2_mediated,
    n = nrow(temp_data)
  ))
}

# ============================================================
# 12. Run mediation for each group
# ============================================================
cat("\nRunning dual mediation analysis for each group...\n")

mv <- "Soil_Heterogeneity_std"
iv1 <- "log_Area_std"
iv2 <- "PAR_std"

mediation_results <- list()

for(g in groups) {
  cat("  Analyzing:", group_names[g], "...")
  result <- run_mediation_dual(g, mv, iv1, iv2, std_data)
  if(!is.null(result)) {
    mediation_results[[g]] <- result
    cat(" Done\n")
  } else {
    cat(" Failed\n")
  }
}

cat("\n✓ Mediation analysis completed\n\n")

# ============================================================
# 13. Create results table with all coefficients
# ============================================================
cat("===== 10. Creating comprehensive results table =====\n")

if(length(mediation_results) > 0) {
  
  results_df <- data.frame(
    Group = names(mediation_results),
    Group_Name = factor(group_names[names(mediation_results)], 
                        levels = group_order),
    
    # Path a (joint model) - Area → HH (controlling for PAR)
    Path_a_Area_joint = sapply(mediation_results, function(x) round(x$a1_both_coef, 3)),
    Path_a_Area_joint_sig = sapply(mediation_results, function(x) x$a1_both_sig),
    Path_a_Area_joint_p = sapply(mediation_results, function(x) format.pval(x$a1_both_p, digits=3)),
    
    # Path a (joint model) - PAR → HH (controlling for Area)
    Path_a_PAR_joint = sapply(mediation_results, function(x) round(x$a2_both_coef, 3)),
    Path_a_PAR_joint_sig = sapply(mediation_results, function(x) x$a2_both_sig),
    Path_a_PAR_joint_p = sapply(mediation_results, function(x) format.pval(x$a2_both_p, digits=3)),
    
    # Path b - HH → Diversity
    Path_b = sapply(mediation_results, function(x) round(x$b_coef, 3)),
    Path_b_sig = sapply(mediation_results, function(x) x$b_sig),
    Path_b_p = sapply(mediation_results, function(x) format.pval(x$b_p, digits=3)),
    
    # Direct effects - Area → Diversity
    Direct_Area = sapply(mediation_results, function(x) round(x$c1_prime_coef, 3)),
    Direct_Area_p = sapply(mediation_results, function(x) format.pval(x$c1_prime_p, digits=3)),
    
    # Direct effects - PAR → Diversity
    Direct_PAR = sapply(mediation_results, function(x) round(x$c2_prime_coef, 3)),
    Direct_PAR_p = sapply(mediation_results, function(x) format.pval(x$c2_prime_p, digits=3)),
    
    # Indirect effects (ACME) - Area → HH → Diversity
    ACME_Area = sapply(mediation_results, function(x) round(x$acme1, 3)),
    ACME_Area_sig = sapply(mediation_results, function(x) x$acme1_sig),
    ACME_Area_p = sapply(mediation_results, function(x) format.pval(x$acme1_p, digits=3)),
    ACME_Area_CI_low = sapply(mediation_results, function(x) round(x$acme1_ci[1], 3)),
    ACME_Area_CI_high = sapply(mediation_results, function(x) round(x$acme1_ci[2], 3)),
    
    # Indirect effects (ACME) - PAR → HH → Diversity
    ACME_PAR = sapply(mediation_results, function(x) round(x$acme2, 3)),
    ACME_PAR_sig = sapply(mediation_results, function(x) x$acme2_sig),
    ACME_PAR_p = sapply(mediation_results, function(x) format.pval(x$acme2_p, digits=3)),
    ACME_PAR_CI_low = sapply(mediation_results, function(x) round(x$acme2_ci[1], 3)),
    ACME_PAR_CI_high = sapply(mediation_results, function(x) round(x$acme2_ci[2], 3)),
    
    # Total effects
    Total_Area = sapply(mediation_results, function(x) round(x$total1_effect, 3)),
    Total_Area_sig = sapply(mediation_results, function(x) x$total1_sig),
    Total_Area_p = sapply(mediation_results, function(x) format.pval(x$total1_p, digits=3)),
    
    Total_PAR = sapply(mediation_results, function(x) round(x$total2_effect, 3)),
    Total_PAR_sig = sapply(mediation_results, function(x) x$total2_sig),
    Total_PAR_p = sapply(mediation_results, function(x) format.pval(x$total2_p, digits=3)),
    
    # Proportion mediated
    Prop_Area = sapply(mediation_results, function(x) round(x$prop1_mediated * 100, 1)),
    Prop_PAR = sapply(mediation_results, function(x) round(x$prop2_mediated * 100, 1)),
    
    N = sapply(mediation_results, function(x) x$n)
  )
  
  results_df$ACME_Area_CI <- paste0("[", results_df$ACME_Area_CI_low, ", ", results_df$ACME_Area_CI_high, "]")
  results_df$ACME_PAR_CI <- paste0("[", results_df$ACME_PAR_CI_low, ", ", results_df$ACME_PAR_CI_high, "]")
  
  # Sort by specified order
  results_df <- results_df[order(results_df$Group_Name), ]
  
  # Save full results table
  write_xlsx(list(Full_Mediation_Results = results_df), 
             file.path(output_dir, "Table_Full_Results.xlsx"))
  cat("✓ Saved: Table_Full_Results.xlsx\n\n")
  
  # ============================================================
  # 14. TABLE 1: Landscape effects on Habitat Heterogeneity
  # ============================================================
  cat("===== 11. Creating Table 1: Landscape effects on HH =====\n")
  
  table1 <- data.frame(
    Predictor = c("Area (log10)", "PAR", "Area + PAR (Model)"),
    Coefficient = c(
      paste0(round(coef(model_area_simple)[2], 3), 
             ifelse(summary_area_simple$coefficients[2,4] < 0.05, "*", "")),
      paste0(round(coef(model_par_simple)[2], 3),
             ifelse(summary_par_simple$coefficients[2,4] < 0.05, "*", "")),
      "—"
    ),
    P_value = c(
      format.pval(summary_area_simple$coefficients[2,4], digits=3),
      format.pval(summary_par_simple$coefficients[2,4], digits=3),
      "—"
    ),
    R_squared = c(
      round(summary_area_simple$r.squared, 3),
      round(summary_par_simple$r.squared, 3),
      round(summary_landscape$r.squared, 3)
    ),
    F_statistic = c(
      round(summary_area_simple$fstatistic[1], 2),
      round(summary_par_simple$fstatistic[1], 2),
      round(summary_landscape$fstatistic[1], 2)
    ),
    stringsAsFactors = FALSE
  )
  
  write_xlsx(list(Table1_Landscape_HH = table1), 
             file.path(output_dir, "Table1_Landscape_HH.xlsx"))
  cat("✓ Saved: Table1_Landscape_HH.xlsx\n\n")
  
  # ============================================================
  # 15. FIGURE 1: Landscape effects on Habitat Heterogeneity (Three-panel)
  # ============================================================
  cat("===== 12. Creating Figure 1: Landscape effects on HH (Three-panel) =====\n")
  
  pdf(file.path(output_dir, "Figure1_Landscape_HH.pdf"), width = 15, height = 5)
  
  # Panel 1: Area effect (简单回归)
  area_simple_coef <- round(coef(model_area_simple)[2], 3)
  area_simple_p <- summary(model_area_simple)$coefficients[2, 4]
  area_simple_sig <- ifelse(area_simple_p < 0.001, "***", 
                            ifelse(area_simple_p < 0.01, "**",
                                   ifelse(area_simple_p < 0.05, "*",
                                          ifelse(area_simple_p < 0.1, ".", ""))))
  
  p_area <- ggplot(analysis_data, aes(x = log_Area, y = Soil_Heterogeneity)) +
    geom_point(size = 3, alpha = 0.7, color = "#2E86AB") +
    geom_smooth(method = "lm", se = TRUE, color = "#2E86AB", fill = "lightblue", alpha = 0.3) +
    annotate("text", x = min(analysis_data$log_Area), y = max(analysis_data$Soil_Heterogeneity),
             label = paste0("y = ", area_simple_coef, "x + ", round(coef(model_area_simple)[1], 2),
                            "\nβ = ", area_simple_coef, area_simple_sig,
                            "\nR² = ", round(summary(model_area_simple)$r.squared, 3),
                            "\np = ", format.pval(area_simple_p, digits = 3)),
             hjust = 0, vjust = 1, size = 3.5) +
    labs(x = "log₁₀(Area)", y = "Soil Heterogeneity",
         title = "A: Area Effect (Simple Regression)") +
    theme_bw()
  
  # Panel 2: PAR effect (简单回归)
  par_simple_coef <- round(coef(model_par_simple)[2], 3)
  par_simple_p <- summary(model_par_simple)$coefficients[2, 4]
  par_simple_sig <- ifelse(par_simple_p < 0.001, "***", 
                           ifelse(par_simple_p < 0.01, "**",
                                  ifelse(par_simple_p < 0.05, "*",
                                         ifelse(par_simple_p < 0.1, ".", ""))))
  
  p_par <- ggplot(analysis_data, aes(x = PAR, y = Soil_Heterogeneity)) +
    geom_point(size = 3, alpha = 0.7, color = "#A23B72") +
    geom_smooth(method = "lm", se = TRUE, color = "#A23B72", fill = "pink", alpha = 0.3) +
    annotate("text", x = min(analysis_data$PAR), y = max(analysis_data$Soil_Heterogeneity),
             label = paste0("y = ", par_simple_coef, "x + ", round(coef(model_par_simple)[1], 2),
                            "\nβ = ", par_simple_coef, par_simple_sig,
                            "\nR² = ", round(summary(model_par_simple)$r.squared, 3),
                            "\np = ", format.pval(par_simple_p, digits = 3)),
             hjust = 0, vjust = 1, size = 3.5) +
    labs(x = "PAR", y = "Soil Heterogeneity",
         title = "B: PAR Effect (Simple Regression)") +
    theme_bw()
  
  # Panel 3: Joint effect (预测 vs 观测)
  analysis_data$predicted <- predict(model_landscape)
  model_joint <- lm(Soil_Heterogeneity ~ predicted, data = analysis_data)
  joint_r2 <- round(summary(model_joint)$r.squared, 3)
  
  p_joint <- ggplot(analysis_data, aes(x = predicted, y = Soil_Heterogeneity)) +
    geom_point(size = 3, alpha = 0.7, color = "#4DBBD5FF") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    geom_smooth(method = "lm", se = TRUE, color = "#4DBBD5FF", fill = "lightblue", alpha = 0.3) +
    annotate("text", x = min(analysis_data$predicted), y = max(analysis_data$Soil_Heterogeneity),
             label = paste0("Model: HH = ", round(coef(model_landscape)[2], 3), "×Area + ",
                            round(coef(model_landscape)[3], 3), "×PAR + ", round(coef(model_landscape)[1], 2),
                            "\nR² = ", joint_r2,
                            "\nArea p = ", format.pval(summary_landscape$coefficients[2,4], digits = 3), 
                            ifelse(summary_landscape$coefficients[2,4] < 0.001, "***",
                                   ifelse(summary_landscape$coefficients[2,4] < 0.01, "**",
                                          ifelse(summary_landscape$coefficients[2,4] < 0.05, "*", ""))),
                            "\nPAR p = ", format.pval(summary_landscape$coefficients[3,4], digits = 3), 
                            ifelse(summary_landscape$coefficients[3,4] < 0.001, "***",
                                   ifelse(summary_landscape$coefficients[3,4] < 0.01, "**",
                                          ifelse(summary_landscape$coefficients[3,4] < 0.05, "*", "")))),
             hjust = 0, vjust = 1, size = 3.5) +
    labs(x = "Predicted Values", y = "Observed Soil Heterogeneity",
         title = "C: Joint Model (Area + PAR)") +
    theme_bw()
  
  grid.arrange(p_area, p_par, p_joint, ncol = 3, 
               top = "Figure 1: Effects of Landscape Factors on Habitat Heterogeneity")
  dev.off()
  cat("✓ Saved: Figure1_Landscape_HH.pdf\n\n")
  
  # ============================================================
  # 16. TABLE 2: Path coefficients and Effects combined
  # ============================================================
  cat("===== 13. Creating Table 2: Path coefficients and Effects =====\n")
  
  table2 <- results_df %>%
    mutate(
      `Area → HH` = paste0(Path_a_Area_joint, Path_a_Area_joint_sig),
      `PAR → HH` = paste0(Path_a_PAR_joint, Path_a_PAR_joint_sig),
      `HH → Diversity` = paste0(Path_b, Path_b_sig),
      `Direct Area` = paste0(Direct_Area, ""),
      `Direct PAR` = paste0(Direct_PAR, ""),
      `Indirect Area` = paste0(ACME_Area, ACME_Area_sig),
      `Indirect PAR` = paste0(ACME_PAR, ACME_PAR_sig),
      `Total Area` = paste0(Total_Area, Total_Area_sig),
      `Total PAR` = paste0(Total_PAR, Total_PAR_sig),
      `Prop Area (%)` = Prop_Area,
      `Prop PAR (%)` = Prop_PAR
    ) %>%
    dplyr::select(Group_Name, `Area → HH`, `PAR → HH`, `HH → Diversity`,
                  `Direct Area`, `Direct PAR`, `Indirect Area`, `Indirect PAR`,
                  `Total Area`, `Total PAR`, `Prop Area (%)`, `Prop PAR (%)`) %>%
    arrange(Group_Name)
  
  write_xlsx(list(Table2_Path_Coefficients_Effects = table2), 
             file.path(output_dir, "Table2_Path_Coefficients_Effects.xlsx"))
  cat("✓ Saved: Table2_Path_Coefficients_Effects.xlsx\n\n")
  
  # ============================================================
  # 17. FIGURE 2: Combined plot - Path coefficients and all effects
  # ============================================================
  cat("===== 14. Creating Figure 2: Combined Path coefficients and Effects =====\n")
  
  # Prepare combined data for all metrics
  all_metrics_data <- bind_rows(
    # Path coefficients
    results_df %>%
      mutate(
        Metric_Type = "Path: Area → HH",
        Metric_Category = "Path Coefficients",
        Value = Path_a_Area_joint,
        Sig = Path_a_Area_joint_sig,
        Label = paste0(round(Path_a_Area_joint, 2), Sig),
        Color = "#2E86AB",
        Alpha = 1,
        Order = 1
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order),
    
    results_df %>%
      mutate(
        Metric_Type = "Path: PAR → HH",
        Metric_Category = "Path Coefficients",
        Value = Path_a_PAR_joint,
        Sig = Path_a_PAR_joint_sig,
        Label = paste0(round(Path_a_PAR_joint, 2), Sig),
        Color = "#A23B72",
        Alpha = 1,
        Order = 2
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order),
    
    results_df %>%
      mutate(
        Metric_Type = "Path: HH → Diversity",
        Metric_Category = "Path Coefficients",
        Value = Path_b,
        Sig = Path_b_sig,
        Label = paste0(round(Path_b, 2), Sig),
        Color = "#00A087FF",
        Alpha = 1,
        Order = 3
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order),
    
    # Direct effects
    results_df %>%
      mutate(
        Metric_Type = "Direct Area",
        Metric_Category = "Direct Effects",
        Value = Direct_Area,
        Sig = "",
        Label = paste0(round(Direct_Area, 2)),
        Color = "#2E86AB",
        Alpha = 0.5,
        Order = 4
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order),
    
    results_df %>%
      mutate(
        Metric_Type = "Direct PAR",
        Metric_Category = "Direct Effects",
        Value = Direct_PAR,
        Sig = "",
        Label = paste0(round(Direct_PAR, 2)),
        Color = "#A23B72",
        Alpha = 0.5,
        Order = 5
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order),
    
    # Indirect effects
    results_df %>%
      mutate(
        Metric_Type = "Indirect Area",
        Metric_Category = "Indirect Effects",
        Value = ACME_Area,
        Sig = ACME_Area_sig,
        Label = paste0(round(ACME_Area, 2), Sig),
        Color = "#2E86AB",
        Alpha = 1,
        Order = 6
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order),
    
    results_df %>%
      mutate(
        Metric_Type = "Indirect PAR",
        Metric_Category = "Indirect Effects",
        Value = ACME_PAR,
        Sig = ACME_PAR_sig,
        Label = paste0(round(ACME_PAR, 2), Sig),
        Color = "#A23B72",
        Alpha = 1,
        Order = 7
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order),
    
    # Total effects
    results_df %>%
      mutate(
        Metric_Type = "Total Area",
        Metric_Category = "Total Effects",
        Value = Total_Area,
        Sig = Total_Area_sig,
        Label = paste0(round(Total_Area, 2), Sig),
        Color = "#2E86AB",
        Alpha = 0.8,
        Order = 8
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order),
    
    results_df %>%
      mutate(
        Metric_Type = "Total PAR",
        Metric_Category = "Total Effects",
        Value = Total_PAR,
        Sig = Total_PAR_sig,
        Label = paste0(round(Total_PAR, 2), Sig),
        Color = "#A23B72",
        Alpha = 0.8,
        Order = 9
      ) %>% dplyr::select(Group_Name, Metric_Type, Metric_Category, Value, Sig, Label, Color, Alpha, Order)
  )
  
  all_metrics_data$Group_Name <- factor(all_metrics_data$Group_Name, levels = group_order)
  
  # Set factor levels for Metric_Type in desired order
  metric_levels <- c(
    "Path: Area → HH", "Path: PAR → HH", "Path: HH → Diversity",
    "Direct Area", "Direct PAR",
    "Indirect Area", "Indirect PAR",
    "Total Area", "Total PAR"
  )
  
  all_metrics_data$Metric_Type <- factor(all_metrics_data$Metric_Type, levels = metric_levels)
  
  # Scale bubble size by absolute value
  all_metrics_data$Size <- abs(all_metrics_data$Value) * 10 + 3
  
  pdf(file.path(output_dir, "Figure2_All_Metrics_Combined.pdf"), width = 14, height = 10)
  
  p2 <- ggplot(all_metrics_data, aes(x = Group_Name, y = Metric_Type, size = Size, color = Value, alpha = Alpha)) +
    geom_point() +
    geom_text(aes(label = Label), size = 2.8, color = "black", fontface = "bold") +
    scale_color_gradient2(
      low = "#d73027", mid = "white", high = "#4575b4", 
      midpoint = 0, name = "Standardized β",
      limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1)
    ) +
    scale_size_continuous(range = c(3, 15), guide = "none") +
    scale_alpha_continuous(range = c(0.4, 1), guide = "none") +
    labs(x = "", y = "", 
         title = "Figure 2: Complete Mediation Analysis Results",
         subtitle = "Path coefficients, Direct, Indirect, and Total effects. * p<0.05, ** p<0.01, *** p<0.001") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
      axis.text.y = element_text(size = 10),
      panel.grid.major = element_line(color = "gray90"),
      legend.position = "right"
    ) +
    # Add horizontal lines to separate different categories
    geom_hline(yintercept = 3.5, linetype = "solid", color = "gray30", size = 0.8) +
    geom_hline(yintercept = 5.5, linetype = "solid", color = "gray30", size = 0.8) +
    geom_hline(yintercept = 7.5, linetype = "solid", color = "gray30", size = 0.8) +
    # Add category labels
    annotate("text", x = 0.5, y = 2, label = "PATH COEFFICIENTS", 
             hjust = 0, size = 4, fontface = "bold", color = "gray20") +
    annotate("text", x = 0.5, y = 4.5, label = "DIRECT EFFECTS", 
             hjust = 0, size = 4, fontface = "bold", color = "gray20") +
    annotate("text", x = 0.5, y = 6.5, label = "INDIRECT EFFECTS", 
             hjust = 0, size = 4, fontface = "bold", color = "gray20") +
    annotate("text", x = 0.5, y = 8.5, label = "TOTAL EFFECTS", 
             hjust = 0, size = 4, fontface = "bold", color = "gray20")
  
  print(p2)
  dev.off()
  cat("✓ Saved: Figure2_All_Metrics_Combined.pdf\n\n")
  
  # ============================================================
  # 18. TABLE 3: Summary statistics
  # ============================================================
  cat("===== 15. Creating Table 3: Summary statistics =====\n")
  
  summary_stats <- analysis_data %>%
    summarise(
      Variable = "All parks",
      N = n(),
      Area_mean = round(mean(Area_m2), 0),
      Area_sd = round(sd(Area_m2), 0),
      PAR_mean = round(mean(PAR), 6),
      PAR_sd = round(sd(PAR), 6),
      Heterogeneity_mean = round(mean(Soil_Heterogeneity), 4),
      Heterogeneity_sd = round(sd(Soil_Heterogeneity), 4),
      Bacteria_mean = round(mean(Bacteria_Chao1), 1),
      Bacteria_sd = round(sd(Bacteria_Chao1), 1),
      Fungi_mean = round(mean(Fungi_Chao1), 1),
      Fungi_sd = round(sd(Fungi_Chao1), 1),
      Protist_mean = round(mean(Protist_Chao1), 1),
      Protist_sd = round(sd(Protist_Chao1), 1),
      Metazoa_mean = round(mean(Metazoa_Chao1), 1),
      Metazoa_sd = round(sd(Metazoa_Chao1), 1),
      Multidiversity_mean = round(mean(Multidiversity), 3),
      Multidiversity_sd = round(sd(Multidiversity), 3)
    )
  
  write_xlsx(list(Table3_Summary_Statistics = summary_stats), 
             file.path(output_dir, "Table3_Summary_Statistics.xlsx"))
  cat("✓ Saved: Table3_Summary_Statistics.xlsx\n\n")
}

# ============================================================
# 19. Summary report
# ============================================================
cat("\n", rep("=", 60), "\n", sep = "")
cat("MODULE 3 COMPLETED SUCCESSFULLY!")
cat("\n", rep("=", 60), "\n", sep = "")
cat("\nOutput directory:", output_dir)
cat("\n\nFiles generated:")
cat("\n\n  TABLES (each with corresponding figure):")
cat("\n  - Table1_Landscape_HH.xlsx  ←→  Figure1_Landscape_HH.pdf (Three-panel)")
cat("\n  - Table2_Path_Coefficients_Effects.xlsx  ←→  Figure2_All_Metrics_Combined.pdf (All metrics)")
cat("\n  - Table3_Summary_Statistics.xlsx")
cat("\n\n  ADDITIONAL FILES:")
cat("\n  - Table_Full_Results.xlsx (complete results)")
cat("\n  - Heterogeneity_Indices.xlsx")
cat("\n  - Analysis_Data_Merged.xlsx")
cat("\n\n", rep("=", 60), "\n", sep = "")

