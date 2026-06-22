rm(list = ls())
# Module 2: Complete Soil Analysis - Fixed RF plot labels
# Output directory: D:/YXYR/Urban park/All/2 Soil

# ====================================================
# Load required packages
# ====================================================
library(tidyverse)
library(readxl)
library(writexl)
library(corrplot)
library(randomForest)
library(patchwork)
library(gridExtra)
library(grid)

# ====================================================
# Set output directory
# ====================================================
output_dir <- "D:/YXYR/Urban park/All/2 Soil"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

cat("\n", rep("=", 60), "\n", sep = "")
cat("MODULE 2: COMPLETE SOIL ANALYSIS")
cat("\n", rep("=", 60), "\n", sep = "")
cat("Output directory:", output_dir, "\n")
cat("All figures and tables will be saved directly in this directory\n")

# ====================================================
# Define color schemes
# ====================================================
group_colors <- c(
  "Multidiversity" = "#984EA3",
  "Bacteria" = "#E64B35FF", 
  "Fungi" = "#4DBBD5FF", 
  "Protist" = "#00A087FF",
  "Metazoa" = "#3C5488FF"
)

# ====================================================
# Define 0-1 normalization function
# ====================================================
scale_01 <- function(x) {
  if(all(is.na(x))) return(x)
  if(length(unique(x[!is.na(x)])) == 1) return(rep(0.5, length(x)))
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

# ====================================================
# Read data
# ====================================================
cat("\nReading data...\n")

park_info <- read_excel("D:/YXYR/Urban park/All/Input/Park_Information.xlsx")
micro_diversity <- read_excel("D:/YXYR/Urban park/All/Input/Microbial_Diversity.xlsx")
soil_properties <- read_excel("D:/YXYR/Urban park/All/Input/Soil_Properties.xlsx")

cat("Park information rows:", nrow(park_info), "\n")
cat("Microbial data rows:", nrow(micro_diversity), "\n")
cat("Soil properties rows:", nrow(soil_properties), "\n")

# Ensure numeric columns
micro_diversity <- micro_diversity %>%
  mutate(
    Bacteria_Chao1 = as.numeric(Bacteria_Chao1),
    Fungi_Chao1 = as.numeric(Fungi_Chao1),
    Protist_Chao1 = as.numeric(Protist_Chao1),
    Metazoa_Chao1 = as.numeric(Metazoa_Chao1)
  )

soil_properties <- soil_properties %>%
  mutate(
    pH = as.numeric(pH),
    Moisture = as.numeric(Moisture),
    EC = as.numeric(EC),
    SOM = as.numeric(SOM),
    TN = as.numeric(TN),
    Clay = as.numeric(Clay),
    Silt = as.numeric(Silt),
    Fine_Sand = as.numeric(Fine_Sand),
    Coarse_Sand = as.numeric(Coarse_Sand)
  )

# ====================================================
# Calculate park-level means
# ====================================================
cat("\nCalculating park-level means...\n")

# Microbial diversity means
df_micro <- micro_diversity %>%
  group_by(Park_ID) %>%
  summarise(
    Bacteria_Chao1 = mean(Bacteria_Chao1, na.rm = TRUE),
    Fungi_Chao1 = mean(Fungi_Chao1, na.rm = TRUE),
    Protist_Chao1 = mean(Protist_Chao1, na.rm = TRUE),
    Metazoa_Chao1 = mean(Metazoa_Chao1, na.rm = TRUE),
    .groups = "drop"
  )

# Soil properties means
df_soil <- soil_properties %>%
  group_by(Park_ID) %>%
  summarise(
    pH = mean(pH, na.rm = TRUE),
    Moisture = mean(Moisture, na.rm = TRUE),
    EC = mean(EC, na.rm = TRUE),
    SOM = mean(SOM, na.rm = TRUE),
    TN = mean(TN, na.rm = TRUE),
    Clay = mean(Clay, na.rm = TRUE),
    Silt = mean(Silt, na.rm = TRUE),
    Sand = mean(Fine_Sand + Coarse_Sand, na.rm = TRUE),
    .groups = "drop"
  )

# Merge all data
df_park <- df_micro %>%
  left_join(df_soil, by = "Park_ID") %>%
  left_join(park_info %>% dplyr::select(Park_ID, Area_m2, PAR), by = "Park_ID") %>%
  filter(complete.cases(.)) %>%
  mutate(
    logArea = log10(Area_m2)
  )

cat("Number of parks after merging:", nrow(df_park), "\n")

if(nrow(df_park) == 0) {
  stop("ERROR: No data after merging. Please check your input files.")
}

# ====================================================
# Calculate normalized diversity indices
# ====================================================
cat("\nCalculating normalized diversity indices...\n")

df_park <- df_park %>%
  mutate(
    Bacteria_norm = scale_01(Bacteria_Chao1),
    Fungi_norm = scale_01(Fungi_Chao1),
    Protist_norm = scale_01(Protist_Chao1),
    Metazoa_norm = scale_01(Metazoa_Chao1),
    Multidiversity = (Bacteria_norm + Fungi_norm + Protist_norm + Metazoa_norm) / 4
  )

# Define variables
all_groups <- c("Multidiversity", "Bacteria", "Fungi", "Protist", "Metazoa")
soil_vars <- c("pH", "Moisture", "EC", "SOM", "TN", "Clay", "Silt", "Sand")

# ====================================================
# TABLE 1: Descriptive statistics of soil properties
# ====================================================
cat("\nGenerating Table 1: Soil properties descriptive statistics...\n")

table1 <- df_park %>%
  summarise(
    Variable = "All parks",
    N = n(),
    pH_mean = round(mean(pH, na.rm = TRUE), 2),
    pH_sd = round(sd(pH, na.rm = TRUE), 2),
    Moisture_mean = round(mean(Moisture, na.rm = TRUE), 3),
    Moisture_sd = round(sd(Moisture, na.rm = TRUE), 3),
    EC_mean = round(mean(EC, na.rm = TRUE), 1),
    EC_sd = round(sd(EC, na.rm = TRUE), 1),
    SOM_mean = round(mean(SOM, na.rm = TRUE), 1),
    SOM_sd = round(sd(SOM, na.rm = TRUE), 1),
    TN_mean = round(mean(TN, na.rm = TRUE), 3),
    TN_sd = round(sd(TN, na.rm = TRUE), 3),
    Clay_mean = round(mean(Clay, na.rm = TRUE), 1),
    Clay_sd = round(sd(Clay, na.rm = TRUE), 1),
    Silt_mean = round(mean(Silt, na.rm = TRUE), 1),
    Silt_sd = round(sd(Silt, na.rm = TRUE), 1),
    Sand_mean = round(mean(Sand, na.rm = TRUE), 1),
    Sand_sd = round(sd(Sand, na.rm = TRUE), 1)
  )

write_xlsx(list(Table1_Soil_Descriptive = table1), 
           file.path(output_dir, "Table1_Soil_Descriptive.xlsx"))
cat("  Saved: Table1_Soil_Descriptive.xlsx\n")

# ====================================================
# FIGURE 1: Soil properties correlation heatmap
# ====================================================
cat("\nGenerating Figure 1: Soil properties correlation heatmap...\n")

soil_data <- df_park %>% dplyr::select(all_of(soil_vars))
soil_cor <- cor(soil_data, use = "complete.obs")

pdf(file.path(output_dir, "Figure1_Soil_Correlation.pdf"), width = 8, height = 8)
corrplot(soil_cor, 
         method = "color", 
         type = "upper", 
         tl.col = "black", 
         tl.srt = 45,
         addCoef.col = "black", 
         number.cex = 0.8,
         col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         title = "Figure 1: Soil Properties Correlation Matrix",
         mar = c(0, 0, 2, 0))
dev.off()
cat("  Saved: Figure1_Soil_Correlation.pdf\n")

# ====================================================
# FIGURE 2: Soil-diversity correlation heatmap with significance
# ====================================================
cat("\nGenerating Figure 2: Soil-diversity correlation heatmap...\n")

# Calculate correlations
cor_results <- data.frame()

for(group in all_groups) {
  if(group == "Multidiversity") {
    div_var <- "Multidiversity"
  } else {
    div_var <- paste0(group, "_norm")
  }
  
  for(soil_var in soil_vars) {
    test <- cor.test(df_park[[div_var]], df_park[[soil_var]], method = "pearson")
    
    cor_results <- rbind(cor_results, data.frame(
      Group = group,
      Soil_Variable = soil_var,
      Correlation = round(test$estimate, 3),
      P_value = round(test$p.value, 4),
      stringsAsFactors = FALSE
    ))
  }
}

# Add significance labels
cor_results <- cor_results %>%
  mutate(
    Significance = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01 ~ "**",
      P_value < 0.05 ~ "*",
      P_value < 0.1 ~ ".",
      TRUE ~ ""
    )
  )

# Create matrices
cor_matrix <- matrix(NA, nrow = length(soil_vars), ncol = length(all_groups))
rownames(cor_matrix) <- soil_vars
colnames(cor_matrix) <- all_groups

sig_matrix <- matrix("", nrow = length(soil_vars), ncol = length(all_groups))
rownames(sig_matrix) <- soil_vars
colnames(sig_matrix) <- all_groups

for(i in 1:nrow(cor_results)) {
  row_name <- cor_results$Soil_Variable[i]
  col_name <- cor_results$Group[i]
  cor_matrix[row_name, col_name] <- cor_results$Correlation[i]
  sig_matrix[row_name, col_name] <- cor_results$Significance[i]
}

# Save heatmap
pdf(file.path(output_dir, "Figure2_Soil_Diversity_Heatmap.pdf"), width = 10, height = 8)
corrplot(cor_matrix, 
         method = "color", 
         type = "full", 
         tl.col = "black", 
         tl.srt = 45,
         col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         addCoef.col = "black", 
         number.cex = 0.8,
         cl.lim = c(-1, 1),
         title = "Figure 2: Soil-Diversity Correlations with Significance", 
         mar = c(0, 0, 2, 5))

# Add significance markers
for(i in 1:nrow(sig_matrix)) {
  for(j in 1:ncol(sig_matrix)) {
    if(sig_matrix[i,j] != "" && sig_matrix[i,j] != "ns") {
      text(x = j, y = nrow(sig_matrix) - i + 1, 
           labels = sig_matrix[i,j],
           cex = 1.2, col = "red", font = 2, pos = 3, offset = 0.3)
    }
  }
}
dev.off()
cat("  Saved: Figure2_Soil_Diversity_Heatmap.pdf\n")

# ====================================================
# TABLE 2: Correlation results
# ====================================================
cat("\nGenerating Table 2: Correlation results...\n")

table2 <- cor_results %>%
  dplyr::select(Group, Soil_Variable, Correlation, P_value, Significance) %>%
  arrange(Group, desc(abs(Correlation)))

write_xlsx(list(Table2_Correlation_Results = table2), 
           file.path(output_dir, "Table2_Correlation_Results.xlsx"))
cat("  Saved: Table2_Correlation_Results.xlsx\n")

# ====================================================
# RANDOM FOREST FOR EACH GROUP
# ====================================================
cat("\n", rep("=", 40), "\n", sep = "")
cat("Running Random Forest for each group")
cat("\n", rep("=", 40), "\n", sep = "")

# Prepare data
rf_predictors <- soil_vars
rf_all_results <- data.frame()
rf_models <- list()
rf_r2 <- data.frame(Group = character(), R2 = numeric(), stringsAsFactors = FALSE)

for(group in all_groups) {
  cat("\n", rep("-", 30), "\n", sep = "")
  cat("Group:", group, "\n")
  
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
  }
  
  rf_data <- df_park %>%
    dplyr::select(all_of(response_var), all_of(rf_predictors)) %>%
    filter(complete.cases(.))
  
  cat("  Sample size:", nrow(rf_data), "\n")
  
  if(nrow(rf_data) >= 10) {
    set.seed(123)
    rf_model <- randomForest(as.formula(paste(response_var, "~ .")), 
                             data = rf_data, 
                             importance = TRUE, 
                             ntree = 1000,
                             mtry = max(1, floor(length(rf_predictors)/3)))
    
    # Store model
    rf_models[[group]] <- rf_model
    
    # Extract R²
    r2_value <- round(tail(rf_model$rsq, 1), 3)
    rf_r2 <- rbind(rf_r2, data.frame(Group = group, R2 = r2_value))
    
    cat("  Model R²:", r2_value, "\n")
    
    # Extract importance
    imp <- as.data.frame(importance(rf_model))
    imp$Variable <- rownames(imp)
    imp <- imp %>%
      mutate(
        Group = group,
        Importance = round(`%IncMSE`, 2),
        IncNodePurity = round(IncNodePurity, 2),
        R2 = r2_value
      ) %>%
      dplyr::select(Group, Variable, Importance, IncNodePurity, R2) %>%
      arrange(desc(Importance))
    
    rf_all_results <- rbind(rf_all_results, imp)
    
    cat("  Top 3 variables:\n")
    print(head(imp[, c("Variable", "Importance")], 3))
    
  } else {
    cat("  Insufficient data (need >= 10 samples), skipping\n")
  }
}

# ====================================================
# FIGURE 3: All groups random forest importance in one page (FIXED LABELS)
# ====================================================
cat("\nGenerating Figure 3: All groups RF importance (single page)...\n")

# Create a list to store all plots
all_plots <- list()

for(group in unique(rf_all_results$Group)) {
  df_imp <- rf_all_results %>% filter(Group == group)
  color <- group_colors[group]
  
  if(nrow(df_imp) > 0) {
    # Sort data for better visualization
    df_imp <- df_imp %>% arrange(Importance)
    df_imp$Variable <- factor(df_imp$Variable, levels = df_imp$Variable)
    
    # Calculate max importance for x-axis expansion
    max_imp <- max(df_imp$Importance)
    
    # Create plot with expanded x-axis to show all labels
    p <- ggplot(df_imp, aes(x = Variable, y = Importance)) +
      geom_bar(stat = "identity", fill = color, width = 0.7, alpha = 0.9) +
      geom_text(aes(label = Importance), 
                hjust = -0.1,  # Place label slightly to the right of bar
                size = 3) +
      coord_flip() +
      scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +  # Add 20% space on top
      labs(x = "", y = "%IncMSE",
           title = paste0(group, " (R²=", unique(df_imp$R2), ")")) +
      theme_bw() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 10, color = color),
        axis.text = element_text(size = 8),
        axis.title = element_text(size = 9),
        panel.grid.major.y = element_blank()
      )
    
    all_plots[[group]] <- p
  }
}

# Arrange all plots on one page
if(length(all_plots) > 0) {
  # Order plots
  plot_order <- all_groups[all_groups %in% names(all_plots)]
  
  # Open PDF device - increase width to accommodate labels
  pdf(file.path(output_dir, "Figure3_RF_All_Groups.pdf"), width = 15, height = 12)
  
  # Use grid.arrange with the plots in correct order
  if(length(plot_order) == 5) {
    grid.arrange(all_plots[[plot_order[1]]], 
                 all_plots[[plot_order[2]]], 
                 all_plots[[plot_order[3]]], 
                 all_plots[[plot_order[4]]], 
                 all_plots[[plot_order[5]]], 
                 ncol = 3,
                 top = textGrob("Figure 3: Random Forest Variable Importance by Group", 
                                gp = gpar(fontsize = 14, fontface = "bold")))
  } else if(length(plot_order) == 4) {
    grid.arrange(all_plots[[plot_order[1]]], 
                 all_plots[[plot_order[2]]], 
                 all_plots[[plot_order[3]]], 
                 all_plots[[plot_order[4]]], 
                 ncol = 2,
                 top = textGrob("Figure 3: Random Forest Variable Importance by Group", 
                                gp = gpar(fontsize = 14, fontface = "bold")))
  } else {
    # Generic approach
    do.call(grid.arrange, c(all_plots[plot_order], 
                            ncol = min(3, length(plot_order)),
                            top = textGrob("Figure 3: Random Forest Variable Importance by Group", 
                                           gp = gpar(fontsize = 14, fontface = "bold"))))
  }
  
  # Close PDF device
  dev.off()
  cat("  Saved: Figure3_RF_All_Groups.pdf\n")
} else {
  cat("  Warning: No plots generated for Figure 3\n")
}

# ====================================================
# FIGURE 4: Random Forest Importance Heatmap
# ====================================================
cat("\nGenerating Figure 4: RF importance heatmap...\n")

# Create importance matrix
imp_matrix <- rf_all_results %>%
  dplyr::select(Group, Variable, Importance) %>%
  pivot_wider(names_from = Group, values_from = Importance) %>%
  column_to_rownames("Variable")

# Order by Multidiversity importance
if("Multidiversity" %in% colnames(imp_matrix)) {
  multi_imp <- rf_all_results %>% 
    filter(Group == "Multidiversity") %>% 
    arrange(desc(Importance))
  imp_matrix <- imp_matrix[multi_imp$Variable, ]
}

# Create significance matrix based on importance values
imp_sig_matrix <- imp_matrix
imp_sig_matrix[,] <- ""

for(i in 1:nrow(imp_matrix)) {
  for(j in 1:ncol(imp_matrix)) {
    val <- imp_matrix[i,j]
    if(!is.na(val)) {
      if(val > 30) {
        imp_sig_matrix[i,j] <- "***"
      } else if(val > 20) {
        imp_sig_matrix[i,j] <- "**"
      } else if(val > 10) {
        imp_sig_matrix[i,j] <- "*"
      }
    }
  }
}

# Save heatmap
pdf(file.path(output_dir, "Figure4_RF_Importance_Heatmap.pdf"), width = 10, height = 8)
corrplot(as.matrix(imp_matrix), 
         method = "color", 
         type = "full", 
         tl.col = "black", 
         tl.srt = 45,
         col = colorRampPalette(c("white", "yellow", "orange", "red"))(100),
         addCoef.col = "black", 
         number.cex = 0.8,
         is.corr = FALSE,
         cl.lim = c(0, max(imp_matrix, na.rm = TRUE)),
         title = "Figure 4: Random Forest Importance by Group", 
         mar = c(0, 0, 2, 5))

# Add significance markers
for(i in 1:nrow(imp_sig_matrix)) {
  for(j in 1:ncol(imp_sig_matrix)) {
    if(imp_sig_matrix[i,j] != "") {
      text(x = j, y = nrow(imp_sig_matrix) - i + 1, 
           labels = imp_sig_matrix[i,j],
           cex = 1.2, col = "blue", font = 2, pos = 3, offset = 0.3)
    }
  }
}
dev.off()
cat("  Saved: Figure4_RF_Importance_Heatmap.pdf\n")

# ====================================================
# FIGURE 5: Model Performance Comparison (R²)
# ====================================================
cat("\nGenerating Figure 5: Model performance comparison...\n")

p_r2 <- ggplot(rf_r2, aes(x = reorder(Group, R2), y = R2, fill = Group)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = round(R2, 3)), vjust = -0.5, size = 5) +
  scale_fill_manual(values = group_colors) +
  labs(x = "", y = "R²",
       title = "Figure 5: Random Forest Model Performance by Group") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(output_dir, "Figure5_RF_Performance.pdf"), 
       p_r2, width = 8, height = 6, dpi = 300)
cat("  Saved: Figure5_RF_Performance.pdf\n")

# ====================================================
# FIGURE 6: Predicted vs Observed for all groups in one page
# ====================================================
cat("\nGenerating Figure 6: Predicted vs Observed (single page)...\n")

# Get predictions for each group
rf_predictions <- list()

for(group in names(rf_models)) {
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
  }
  
  rf_data <- df_park %>%
    dplyr::select(all_of(response_var), all_of(rf_predictors)) %>%
    filter(complete.cases(.))
  
  rf_predictions[[group]] <- data.frame(
    Observed = rf_data[[response_var]],
    Predicted = predict(rf_models[[group]], rf_data)
  )
}

# Create prediction plots
pred_plots <- list()

for(group in names(rf_predictions)) {
  pred_df <- rf_predictions[[group]]
  
  # Calculate R²
  r2_val <- round(cor(pred_df$Observed, pred_df$Predicted)^2, 3)
  
  p <- ggplot(pred_df, aes(x = Observed, y = Predicted)) +
    geom_point(size = 2, alpha = 0.7, color = group_colors[group]) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "solid", size = 0.5) +
    annotate("text", x = min(pred_df$Observed), y = max(pred_df$Predicted),
             label = paste0("R² = ", r2_val),
             hjust = 0, vjust = 1, size = 3) +
    labs(x = "Observed", y = "Predicted",
         title = group) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10, color = group_colors[group]),
          axis.text = element_text(size = 8))
  
  pred_plots[[group]] <- p
}

# Arrange all prediction plots on one page
if(length(pred_plots) > 0) {
  plot_order <- all_groups[all_groups %in% names(pred_plots)]
  
  pdf(file.path(output_dir, "Figure6_RF_Predictions.pdf"), width = 14, height = 12)
  
  if(length(plot_order) == 5) {
    grid.arrange(pred_plots[[plot_order[1]]], 
                 pred_plots[[plot_order[2]]], 
                 pred_plots[[plot_order[3]]], 
                 pred_plots[[plot_order[4]]], 
                 pred_plots[[plot_order[5]]], 
                 ncol = 3,
                 top = textGrob("Figure 6: Random Forest - Predicted vs Observed by Group", 
                                gp = gpar(fontsize = 14, fontface = "bold")))
  } else {
    do.call(grid.arrange, c(pred_plots[plot_order], 
                            ncol = min(3, length(plot_order)),
                            top = textGrob("Figure 6: Random Forest - Predicted vs Observed by Group", 
                                           gp = gpar(fontsize = 14, fontface = "bold"))))
  }
  
  dev.off()
  cat("  Saved: Figure6_RF_Predictions.pdf\n")
}

# ====================================================
# FIGURE 7: Residual plots for all groups in one page
# ====================================================
cat("\nGenerating Figure 7: Residual plots (single page)...\n")

resid_plots <- list()

for(group in names(rf_predictions)) {
  pred_df <- rf_predictions[[group]]
  pred_df$Residuals <- pred_df$Observed - pred_df$Predicted
  
  p <- ggplot(pred_df, aes(x = Predicted, y = Residuals)) +
    geom_point(size = 2, alpha = 0.7, color = group_colors[group]) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_smooth(method = "loess", se = FALSE, color = "black", size = 0.5) +
    labs(x = "Predicted", y = "Residuals",
         title = group) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10, color = group_colors[group]),
          axis.text = element_text(size = 8))
  
  resid_plots[[group]] <- p
}

# Arrange all residual plots on one page
if(length(resid_plots) > 0) {
  plot_order <- all_groups[all_groups %in% names(resid_plots)]
  
  pdf(file.path(output_dir, "Figure7_RF_Residuals.pdf"), width = 14, height = 12)
  
  if(length(plot_order) == 5) {
    grid.arrange(resid_plots[[plot_order[1]]], 
                 resid_plots[[plot_order[2]]], 
                 resid_plots[[plot_order[3]]], 
                 resid_plots[[plot_order[4]]], 
                 resid_plots[[plot_order[5]]], 
                 ncol = 3,
                 top = textGrob("Figure 7: Random Forest - Residual Plots by Group", 
                                gp = gpar(fontsize = 14, fontface = "bold")))
  } else {
    do.call(grid.arrange, c(resid_plots[plot_order], 
                            ncol = min(3, length(plot_order)),
                            top = textGrob("Figure 7: Random Forest - Residual Plots by Group", 
                                           gp = gpar(fontsize = 14, fontface = "bold"))))
  }
  
  dev.off()
  cat("  Saved: Figure7_RF_Residuals.pdf\n")
}

# ====================================================
# TABLE 3: Random Forest Results Summary
# ====================================================
cat("\nGenerating Table 3: RF results summary...\n")

table3 <- rf_all_results %>%
  arrange(Group, desc(Importance))

write_xlsx(list(Table3_RF_Results = table3), 
           file.path(output_dir, "Table3_RF_Results.xlsx"))
cat("  Saved: Table3_RF_Results.xlsx\n")

# ====================================================
# TABLE 4: Model Performance Summary
# ====================================================
cat("\nGenerating Table 4: Model performance summary...\n")

table4 <- rf_r2 %>%
  arrange(desc(R2))

write_xlsx(list(Table4_Model_Performance = table4), 
           file.path(output_dir, "Table4_Model_Performance.xlsx"))
cat("  Saved: Table4_Model_Performance.xlsx\n")

# ====================================================
# TABLE 5: Prediction Summary
# ====================================================
cat("\nGenerating Table 5: Prediction summary...\n")

pred_summary <- data.frame()

for(group in names(rf_predictions)) {
  pred_df <- rf_predictions[[group]]
  pred_df$Residuals <- pred_df$Observed - pred_df$Predicted
  
  pred_summary <- rbind(pred_summary, data.frame(
    Group = group,
    RMSE = round(sqrt(mean(pred_df$Residuals^2)), 4),
    MAE = round(mean(abs(pred_df$Residuals)), 4),
    R2 = round(cor(pred_df$Observed, pred_df$Predicted)^2, 3),
    stringsAsFactors = FALSE
  ))
}

write_xlsx(list(Table5_Prediction_Summary = pred_summary), 
           file.path(output_dir, "Table5_Prediction_Summary.xlsx"))
cat("  Saved: Table5_Prediction_Summary.xlsx\n")

# ====================================================
# FIGURE 8: Partial Dependence Plots (top 3 variables) in one page
# ====================================================
cat("\nGenerating Figure 8: Partial dependence plots...\n")

# Get top 3 variables from Multidiversity model
if("Multidiversity" %in% names(rf_models)) {
  top_vars <- rf_all_results %>%
    filter(Group == "Multidiversity") %>%
    slice_head(n = 3) %>%
    pull(Variable)
  
  pdp_plots <- list()
  
  for(var in top_vars) {
    # Create partial dependence data
    pd <- data.frame()
    var_range <- seq(min(df_park[[var]], na.rm = TRUE), 
                     max(df_park[[var]], na.rm = TRUE), 
                     length.out = 30)
    
    for(val in var_range) {
      pred_df <- data.frame(x = val)
      
      for(group in names(rf_models)) {
        if(group == "Multidiversity") {
          response_var <- "Multidiversity"
        } else {
          response_var <- paste0(group, "_norm")
        }
        
        # Create temporary data
        temp_data <- df_park
        temp_data[[var]] <- val
        
        # Get predictions
        pred <- predict(rf_models[[group]], temp_data)
        pred_df[[group]] <- mean(pred, na.rm = TRUE)
      }
      
      pd <- rbind(pd, pred_df)
    }
    
    # Reshape for plotting
    pd_long <- pd %>%
      pivot_longer(cols = -x, names_to = "Group", values_to = "Prediction")
    
    p <- ggplot(pd_long, aes(x = x, y = Prediction, color = Group)) +
      geom_line(size = 1) +
      scale_color_manual(values = group_colors) +
      labs(x = var, y = "Predicted Value",
           title = paste0("Partial Dependence: ", var)) +
      theme_bw() +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
            legend.position = "bottom",
            legend.title = element_blank(),
            legend.text = element_text(size = 8))
    
    pdp_plots[[var]] <- p
  }
  
  # Arrange PDP plots on one page
  if(length(pdp_plots) > 0) {
    pdf(file.path(output_dir, "Figure8_Partial_Dependence.pdf"), width = 14, height = 10)
    
    if(length(pdp_plots) == 3) {
      grid.arrange(pdp_plots[[1]], pdp_plots[[2]], pdp_plots[[3]], 
                   ncol = 2,
                   top = textGrob("Figure 8: Partial Dependence Plots for Top 3 Variables", 
                                  gp = gpar(fontsize = 14, fontface = "bold")))
    } else {
      do.call(grid.arrange, c(pdp_plots, ncol = 2,
                              top = textGrob("Figure 8: Partial Dependence Plots for Top 3 Variables", 
                                             gp = gpar(fontsize = 14, fontface = "bold"))))
    }
    
    dev.off()
    cat("  Saved: Figure8_Partial_Dependence.pdf\n")
  }
}

# ====================================================
# Additional Tables Based on Figures
# ====================================================
cat("\n", rep("=", 40), "\n", sep = "")
cat("Generating Additional Tables Based on Figures")
cat("\n", rep("=", 40), "\n", sep = "")

# ====================================================
# TABLE 6: Figure 1 - Soil Properties Correlation Matrix
# ====================================================
cat("\nGenerating Table 6: Soil properties correlation matrix...\n")

# Convert correlation matrix to long format table
table6 <- as.data.frame(soil_cor) %>%
  mutate(Variable1 = rownames(soil_cor)) %>%
  pivot_longer(cols = -Variable1, names_to = "Variable2", values_to = "Correlation") %>%
  mutate(Correlation = round(Correlation, 3)) %>%
  arrange(Variable1, Variable2)

write_xlsx(list(Table6_Soil_Correlation_Matrix = table6), 
           file.path(output_dir, "Table6_Soil_Correlation_Matrix.xlsx"))
cat("  Saved: Table6_Soil_Correlation_Matrix.xlsx\n")

# ====================================================
# TABLE 7: Figure 3 - RF Variable Importance by Group (Ranked)
# ====================================================
cat("\nGenerating Table 7: RF variable importance (ranked)...\n")

# Add rank within each group
table7 <- rf_all_results %>%
  group_by(Group) %>%
  mutate(Rank = row_number(desc(Importance))) %>%
  ungroup() %>%
  select(Group, Rank, Variable, Importance, IncNodePurity, R2) %>%
  arrange(Group, Rank)

write_xlsx(list(Table7_RF_Importance_Ranked = table7), 
           file.path(output_dir, "Table7_RF_Importance_Ranked.xlsx"))
cat("  Saved: Table7_RF_Importance_Ranked.xlsx\n")

# ====================================================
# TABLE 8: Figure 4 - RF Importance Matrix (Wide Format)
# ====================================================
cat("\nGenerating Table 8: RF importance matrix...\n")

# Use the importance matrix created for Figure 4
table8 <- imp_matrix %>%
  rownames_to_column("Soil_Variable") %>%
  mutate(across(where(is.numeric), ~round(.x, 2)))  # 仅对数值列四舍五入

write_xlsx(list(Table8_RF_Importance_Matrix = table8), 
           file.path(output_dir, "Table8_RF_Importance_Matrix.xlsx"))
cat("  Saved: Table8_RF_Importance_Matrix.xlsx\n")

# ====================================================
# TABLE 9: Figure 8 - Partial Dependence Data
# ====================================================
if("Multidiversity" %in% names(rf_models) && length(pdp_plots) > 0) {
  cat("\nGenerating Table 9: Partial dependence data...\n")
  
  # Combine all PDP data
  pdp_data_all <- data.frame()
  
  for(var in top_vars) {
    # Recreate PDP data for table
    pd <- data.frame()
    var_range <- seq(min(df_park[[var]], na.rm = TRUE), 
                     max(df_park[[var]], na.rm = TRUE), 
                     length.out = 30)
    
    for(val in var_range) {
      pred_df <- data.frame(Variable = var, Value = val)
      
      for(group in names(rf_models)) {
        if(group == "Multidiversity") {
          response_var <- "Multidiversity"
        } else {
          response_var <- paste0(group, "_norm")
        }
        
        # Create temporary data
        temp_data <- df_park
        temp_data[[var]] <- val
        
        # Get predictions
        pred <- predict(rf_models[[group]], temp_data)
        pred_df[[group]] <- round(mean(pred, na.rm = TRUE), 4)
      }
      
      pd <- rbind(pd, pred_df)
    }
    
    pdp_data_all <- rbind(pdp_data_all, pd)
  }
  
  write_xlsx(list(Table9_Partial_Dependence_Data = pdp_data_all), 
             file.path(output_dir, "Table9_Partial_Dependence_Data.xlsx"))
  cat("  Saved: Table9_Partial_Dependence_Data.xlsx\n")
}

# ====================================================
# TABLE 10: Full Prediction Data (Figure 6 & 7)
# ====================================================
cat("\nGenerating Table 10: Full prediction data...\n")

pred_full_data <- data.frame()

for(group in names(rf_predictions)) {
  pred_df <- rf_predictions[[group]]
  pred_df$Residuals <- pred_df$Observed - pred_df$Predicted
  pred_df$Group <- group
  pred_df$Park_ID <- df_park$Park_ID[1:nrow(pred_df)] # Add Park ID for reference
  
  pred_full_data <- rbind(pred_full_data, pred_df)
}

pred_full_data <- pred_full_data %>%
  select(Group, Park_ID, Observed, Predicted, Residuals) %>%
  arrange(Group, Park_ID)

write_xlsx(list(Table10_Prediction_Full_Data = pred_full_data), 
           file.path(output_dir, "Table10_Prediction_Full_Data.xlsx"))
cat("  Saved: Table10_Prediction_Full_Data.xlsx\n")

# ====================================================
# Completion message
# ====================================================
cat("\n", rep("=", 60), "\n", sep = "")
cat("MODULE 2 COMPLETED SUCCESSFULLY!")
cat("\n", rep("=", 60), "\n", sep = "")
cat("\nOutput directory:", output_dir)
cat("\n\nFiles generated in", output_dir, ":\n")
cat("  FIGURES:\n")
cat("  - Figure1_Soil_Correlation.pdf\n")
cat("  - Figure2_Soil_Diversity_Heatmap.pdf\n")
cat("  - Figure3_RF_All_Groups.pdf (all groups on one page - labels fixed)\n")
cat("  - Figure4_RF_Importance_Heatmap.pdf\n")
cat("  - Figure5_RF_Performance.pdf\n")
cat("  - Figure6_RF_Predictions.pdf (all groups on one page)\n")
cat("  - Figure7_RF_Residuals.pdf (all groups on one page)\n")
cat("  - Figure8_Partial_Dependence.pdf\n")
cat("  TABLES:\n")
cat("  - Table1_Soil_Descriptive.xlsx\n")
cat("  - Table2_Correlation_Results.xlsx\n")
cat("  - Table3_RF_Results.xlsx\n")
cat("  - Table4_Model_Performance.xlsx\n")
cat("  - Table5_Prediction_Summary.xlsx\n")
cat("  - Table6_Soil_Correlation_Matrix.xlsx (Figure 1 data)\n")
cat("  - Table7_RF_Importance_Ranked.xlsx (Figure 3 ranked data)\n")
cat("  - Table8_RF_Importance_Matrix.xlsx (Figure 4 matrix data)\n")
cat("  - Table9_Partial_Dependence_Data.xlsx (Figure 8 data)\n")
cat("  - Table10_Prediction_Full_Data.xlsx (Figure 6 & 7 full data)\n")
cat("\n", rep("=", 60), "\n", sep = "")
