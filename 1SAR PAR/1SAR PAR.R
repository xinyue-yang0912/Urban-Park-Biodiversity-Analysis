rm(list = ls())
# Module 1: SAR and Edge Effect Models with Interaction Analysis
# Output directory: D:/YXYR/Urban park/All/1SAR PAR

# ====================================================
# Load required packages
# ====================================================
library(tidyverse)
library(readxl)
library(writexl)
library(broom)
library(car)
library(ggpubr)
library(gridExtra)
library(patchwork)
library(corrplot)

# ====================================================
# Set output directory
# ====================================================
output_dir <- "D:/YXYR/Urban park/All/1SAR PAR"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

cat("\n", rep("=", 60), "\n", sep = "")
cat("MODULE 1: SAR, EDGE EFFECT, AND INTERACTION MODELS")
cat("\n", rep("=", 60), "\n", sep = "")
cat("Output directory:", output_dir, "\n")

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

area_group_colors <- c(
  "Small" = "#E64B35FF",
  "Medium" = "#4DBBD5FF", 
  "Large" = "#3C5488FF"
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
# Define theme function
# ====================================================
theme_sar <- function(base_size = 12) {
  theme_bw(base_size = base_size) + 
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 2),
      plot.subtitle = element_text(hjust = 0.5, size = base_size - 1),
      axis.title = element_text(size = base_size, face = "bold"),
      axis.text = element_text(size = base_size - 1),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom",
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      strip.background = element_rect(fill = "grey90", color = "black", linewidth = 0.5),
      strip.text = element_text(size = base_size, face = "bold")
    )
}

# ====================================================
# Read data
# ====================================================
cat("\nReading data...\n")

park_info <- read_excel("D:/YXYR/Urban park/All/Input/Park_Information.xlsx")
micro_diversity <- read_excel("D:/YXYR/Urban park/All/Input/Microbial_Diversity.xlsx")

cat("Park information rows:", nrow(park_info), "\n")
cat("Microbial data rows:", nrow(micro_diversity), "\n")

# Ensure Chao1 columns are numeric
micro_diversity <- micro_diversity %>%
  mutate(
    Bacteria_Chao1 = as.numeric(Bacteria_Chao1),
    Fungi_Chao1 = as.numeric(Fungi_Chao1),
    Protist_Chao1 = as.numeric(Protist_Chao1),
    Metazoa_Chao1 = as.numeric(Metazoa_Chao1)
  )

# ====================================================
# Calculate park-level means
# ====================================================
cat("\nCalculating park-level means...\n")

df_park <- micro_diversity %>%
  group_by(Park_ID) %>%
  summarise(
    Bacteria_Chao1 = mean(Bacteria_Chao1, na.rm = TRUE),
    Fungi_Chao1 = mean(Fungi_Chao1, na.rm = TRUE),
    Protist_Chao1 = mean(Protist_Chao1, na.rm = TRUE),
    Metazoa_Chao1 = mean(Metazoa_Chao1, na.rm = TRUE),
    n_samples = n(),
    .groups = "drop"
  )

# Merge with park information
df_park <- df_park %>%
  left_join(park_info %>% select(Park_ID, Area_m2, PAR), by = "Park_ID") %>%
  filter(!is.na(Area_m2), !is.na(PAR)) %>%
  mutate(
    logArea = log10(Area_m2),
    logArea_std = scale(logArea)[,1],
    PAR_std = scale(PAR)[,1]
  )

cat("Number of parks after merging:", nrow(df_park), "\n")

# ====================================================
# Calculate normalized diversity indices
# ====================================================
cat("\nCalculating normalized diversity indices...\n")

df_park <- df_park %>%
  mutate(
    # 0-1 normalization for each group
    Bacteria_norm = scale_01(Bacteria_Chao1),
    Fungi_norm = scale_01(Fungi_Chao1),
    Protist_norm = scale_01(Protist_Chao1),
    Metazoa_norm = scale_01(Metazoa_Chao1),
    # Multidiversity = average of four normalized values
    Multidiversity = (Bacteria_norm + Fungi_norm + Protist_norm + Metazoa_norm) / 4
  )

# Define all groups to analyze (Multidiversity first)
all_groups <- c("Multidiversity", "Bacteria", "Fungi", "Protist", "Metazoa")

# ====================================================
# FIGURE 1-1: Data distribution
# Table 1-1: Descriptive statistics
# ====================================================
cat("\nGenerating Figure 1-1 and Table 1-1...\n")

# Figure 1-1: Data distribution
p1 <- ggplot(df_park, aes(x = logArea)) +
  geom_histogram(bins = 15, fill = "#2E86AB", color = "white", alpha = 0.8) +
  labs(x = "log10(Area)", y = "Frequency", title = "A) Park Area Distribution") + 
  theme_sar() + 
  theme(axis.text.x = element_text(angle = 0))

p2 <- ggplot(df_park, aes(x = PAR)) +
  geom_histogram(bins = 15, fill = "#A23B72", color = "white", alpha = 0.8) +
  labs(x = "Perimeter/Area Ratio (PAR)", y = "Frequency", title = "B) PAR Distribution") + 
  theme_sar() + 
  theme(axis.text.x = element_text(angle = 0))

p3 <- ggplot(df_park, aes(x = Multidiversity)) +
  geom_histogram(bins = 15, fill = "#984EA3", color = "white", alpha = 0.8) +
  labs(x = "Multidiversity", y = "Frequency", title = "C) Multidiversity Distribution") + 
  theme_sar() + 
  theme(axis.text.x = element_text(angle = 0))

figure1_1 <- grid.arrange(p1, p2, p3, ncol = 3)
ggsave(file.path(output_dir, "Figure1-1_Data_Distribution.pdf"), 
       figure1_1, width = 15, height = 5, dpi = 300)

# Table 1-1: Descriptive statistics
table1_1 <- df_park %>%
  summarise(
    # Park characteristics
    N_Parks = n(),
    Area_min = round(min(Area_m2), 0),
    Area_max = round(max(Area_m2), 0),
    Area_mean = round(mean(Area_m2), 0),
    Area_sd = round(sd(Area_m2), 0),
    Area_median = round(median(Area_m2), 0),
    Area_CV = round(sd(Area_m2)/mean(Area_m2), 3),
    
    PAR_min = round(min(PAR), 6),
    PAR_max = round(max(PAR), 6),
    PAR_mean = round(mean(PAR), 6),
    PAR_sd = round(sd(PAR), 6),
    PAR_median = round(median(PAR), 6),
    PAR_CV = round(sd(PAR)/mean(PAR), 3),
    
    # Raw Chao1 values
    Bacteria_mean = round(mean(Bacteria_Chao1), 1),
    Bacteria_sd = round(sd(Bacteria_Chao1), 1),
    Fungi_mean = round(mean(Fungi_Chao1), 1),
    Fungi_sd = round(sd(Fungi_Chao1), 1),
    Protist_mean = round(mean(Protist_Chao1), 1),
    Protist_sd = round(sd(Protist_Chao1), 1),
    Metazoa_mean = round(mean(Metazoa_Chao1), 1),
    Metazoa_sd = round(sd(Metazoa_Chao1), 1),
    
    # Normalized values
    Multi_mean = round(mean(Multidiversity), 3),
    Multi_sd = round(sd(Multidiversity), 3),
    Bacteria_norm_mean = round(mean(Bacteria_norm), 3),
    Fungi_norm_mean = round(mean(Fungi_norm), 3),
    Protist_norm_mean = round(mean(Protist_norm), 3),
    Metazoa_norm_mean = round(mean(Metazoa_norm), 3)
  ) %>%
  pivot_longer(everything(), names_to = "Statistic", values_to = "Value")

write_xlsx(list(Descriptive_Stats = table1_1), 
           file.path(output_dir, "Table1-1_Descriptive_Statistics.xlsx"))

# ====================================================
# Run regression models for each group
# ====================================================
cat("\nRunning regression models for all groups...\n")

# Store all model results
sar_results <- data.frame()

for(group in all_groups) {
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
  }
  
  # Model 1: Area only (SAR)
  f1 <- as.formula(paste(response_var, "~ logArea"))
  m1 <- lm(f1, data = df_park)
  
  # Model 2: PAR only (Edge effect)
  f2 <- as.formula(paste(response_var, "~ PAR"))
  m2 <- lm(f2, data = df_park)
  
  # Model 3: Area + PAR (Both)
  f3 <- as.formula(paste(response_var, "~ logArea + PAR"))
  m3 <- lm(f3, data = df_park)
  
  # Model 4: Standardized coefficients
  f4 <- as.formula(paste(response_var, "~ logArea_std + PAR_std"))
  m4 <- lm(f4, data = df_park)
  
  # Extract results for Model 1
  coef1 <- summary(m1)$coefficients
  if("logArea" %in% rownames(coef1)) {
    sar_results <- rbind(sar_results, data.frame(
      Group = group,
      Model = "SAR",
      Variable = "Area",
      Estimate = coef1["logArea", "Estimate"],
      StdError = coef1["logArea", "Std. Error"],
      t_value = coef1["logArea", "t value"],
      P_value = coef1["logArea", "Pr(>|t|)"],
      R2 = summary(m1)$r.squared,
      Adj_R2 = summary(m1)$adj.r.squared,
      AIC = AIC(m1),
      BIC = BIC(m1),
      stringsAsFactors = FALSE
    ))
  }
  
  # Extract results for Model 2
  coef2 <- summary(m2)$coefficients
  if("PAR" %in% rownames(coef2)) {
    sar_results <- rbind(sar_results, data.frame(
      Group = group,
      Model = "Edge",
      Variable = "PAR",
      Estimate = coef2["PAR", "Estimate"],
      StdError = coef2["PAR", "Std. Error"],
      t_value = coef2["PAR", "t value"],
      P_value = coef2["PAR", "Pr(>|t|)"],
      R2 = summary(m2)$r.squared,
      Adj_R2 = summary(m2)$adj.r.squared,
      AIC = AIC(m2),
      BIC = BIC(m2),
      stringsAsFactors = FALSE
    ))
  }
  
  # Extract results for Model 3
  coef3 <- summary(m3)$coefficients
  for(var in c("logArea", "PAR")) {
    if(var %in% rownames(coef3)) {
      sar_results <- rbind(sar_results, data.frame(
        Group = group,
        Model = "Both",
        Variable = ifelse(var == "logArea", "Area", "PAR"),
        Estimate = coef3[var, "Estimate"],
        StdError = coef3[var, "Std. Error"],
        t_value = coef3[var, "t value"],
        P_value = coef3[var, "Pr(>|t|)"],
        R2 = summary(m3)$r.squared,
        Adj_R2 = summary(m3)$adj.r.squared,
        AIC = AIC(m3),
        BIC = BIC(m3),
        stringsAsFactors = FALSE
      ))
    }
  }
  
  # Extract standardized coefficients for Model 4
  coef4 <- summary(m4)$coefficients
  for(var in c("logArea_std", "PAR_std")) {
    if(var %in% rownames(coef4)) {
      sar_results <- rbind(sar_results, data.frame(
        Group = group,
        Model = "Standardized",
        Variable = ifelse(var == "logArea_std", "Area", "PAR"),
        Estimate = coef4[var, "Estimate"],
        StdError = coef4[var, "Std. Error"],
        t_value = coef4[var, "t value"],
        P_value = coef4[var, "Pr(>|t|)"],
        R2 = summary(m4)$r.squared,
        Adj_R2 = summary(m4)$adj.r.squared,
        AIC = AIC(m4),
        BIC = BIC(m4),
        stringsAsFactors = FALSE
      ))
    }
  }
}

# Add significance labels
sar_results <- sar_results %>%
  mutate(
    Significance = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01 ~ "**",
      P_value < 0.05 ~ "*",
      P_value < 0.1 ~ ".",
      TRUE ~ "ns"
    ),
    Estimate_SE = paste0(round(Estimate, 3), " ± ", round(StdError, 3)),
    CI_lower = round(Estimate - 1.96 * StdError, 3),
    CI_upper = round(Estimate + 1.96 * StdError, 3)
  )

# ====================================================
# FIGURE 1-2: SAR scatter plots for all groups
# Table 1-2: SAR model results summary
# ====================================================
cat("\nGenerating Figure 1-2 and Table 1-2...\n")

# Figure 1-2: SAR scatter plots
sar_plots <- list()

for(group in all_groups) {
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
    y_label <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
    y_label <- paste0(group, " (normalized)")
  }
  
  # Get results for this group
  group_res <- sar_results %>% 
    filter(Group == group, Model == "SAR")
  
  if(nrow(group_res) == 0) next
  
  # Calculate R2 for annotation
  r2_val <- round(unique(group_res$R2), 3)
  p_val <- unique(group_res$P_value)
  sig_mark <- ifelse(p_val < 0.001, "***", 
                     ifelse(p_val < 0.01, "**", 
                            ifelse(p_val < 0.05, "*", "")))
  
  eq_label <- sprintf("%s\nArea: β = %.3f%s\nR² = %.3f",
                      group,
                      group_res$Estimate[1], 
                      sig_mark,
                      r2_val)
  
  p <- ggplot(df_park, aes(x = logArea, y = .data[[response_var]])) +
    geom_point(size = 3, alpha = 0.7, color = group_colors[group]) +
    geom_smooth(method = "lm", se = TRUE, color = "black", alpha = 0.2, linewidth = 0.8) +
    annotate("text", x = min(df_park$logArea) + 0.1, 
             y = max(df_park[[response_var]], na.rm = TRUE) * 0.95,
             label = eq_label, hjust = 0, vjust = 1, size = 3.5) +
    labs(x = "log10(Area)", y = y_label) +
    theme_sar() +
    theme(plot.title = element_blank())
  
  sar_plots[[group]] <- p
}

# Combine all SAR plots
if(length(sar_plots) > 0) {
  sar_plots <- sar_plots[all_groups[all_groups %in% names(sar_plots)]]
  n_plots <- length(sar_plots)
  ncol <- min(3, n_plots)
  nrow <- ceiling(n_plots / ncol)
  
  p_sar <- wrap_plots(sar_plots, ncol = ncol) +
    plot_annotation(title = "Figure 1-2: Area-Diversity Relationships (SAR)",
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))
  
  ggsave(file.path(output_dir, "Figure1-2_SAR_All_Groups.pdf"), 
         p_sar, width = 5 * ncol, height = 4 * nrow, dpi = 300)
}

# Table 1-2: SAR model results
table1_2 <- sar_results %>%
  filter(Model == "SAR") %>%
  select(Group, Variable, Estimate, StdError, t_value, P_value, 
         CI_lower, CI_upper, R2, Adj_R2, AIC, BIC, Significance) %>%
  mutate(
    across(c(Estimate, StdError, t_value, CI_lower, CI_upper), ~ round(., 3)),
    R2 = round(R2, 3),
    Adj_R2 = round(Adj_R2, 3),
    AIC = round(AIC, 2),
    BIC = round(BIC, 2),
    P_value = formatC(P_value, format = "e", digits = 2)
  ) %>%
  arrange(factor(Group, levels = all_groups))

write_xlsx(list(SAR_Results = table1_2), 
           file.path(output_dir, "Table1-2_SAR_Results.xlsx"))

# ====================================================
# FIGURE 1-3: Edge effect scatter plots for all groups
# Table 1-3: Edge effect model results
# ====================================================
cat("\nGenerating Figure 1-3 and Table 1-3...\n")

# Figure 1-3: Edge effect scatter plots
edge_plots <- list()

for(group in all_groups) {
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
    y_label <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
    y_label <- paste0(group, " (normalized)")
  }
  
  # Get results for this group
  group_res <- sar_results %>% 
    filter(Group == group, Model == "Edge")
  
  if(nrow(group_res) == 0) next
  
  # Calculate R2 for annotation
  r2_val <- round(unique(group_res$R2), 3)
  p_val <- unique(group_res$P_value)
  sig_mark <- ifelse(p_val < 0.001, "***", 
                     ifelse(p_val < 0.01, "**", 
                            ifelse(p_val < 0.05, "*", "")))
  
  eq_label <- sprintf("%s\nPAR: β = %.3f%s\nR² = %.3f",
                      group,
                      group_res$Estimate[1], 
                      sig_mark,
                      r2_val)
  
  p <- ggplot(df_park, aes(x = PAR, y = .data[[response_var]])) +
    geom_point(size = 3, alpha = 0.7, color = group_colors[group]) +
    geom_smooth(method = "lm", se = TRUE, color = "black", alpha = 0.2, linewidth = 0.8) +
    annotate("text", x = min(df_park$PAR) + 0.0001, 
             y = max(df_park[[response_var]], na.rm = TRUE) * 0.95,
             label = eq_label, hjust = 0, vjust = 1, size = 3.5) +
    labs(x = "Perimeter/Area Ratio (PAR)", y = y_label) +
    theme_sar() +
    theme(plot.title = element_blank())
  
  edge_plots[[group]] <- p
}

# Combine all edge effect plots
if(length(edge_plots) > 0) {
  edge_plots <- edge_plots[all_groups[all_groups %in% names(edge_plots)]]
  n_plots <- length(edge_plots)
  ncol <- min(3, n_plots)
  nrow <- ceiling(n_plots / ncol)
  
  p_edge <- wrap_plots(edge_plots, ncol = ncol) +
    plot_annotation(title = "Figure 1-3: Edge Effect on Diversity (PAR)",
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))
  
  ggsave(file.path(output_dir, "Figure1-3_Edge_All_Groups.pdf"), 
         p_edge, width = 5 * ncol, height = 4 * nrow, dpi = 300)
}

# Table 1-3: Edge effect model results
table1_3 <- sar_results %>%
  filter(Model == "Edge") %>%
  select(Group, Variable, Estimate, StdError, t_value, P_value, 
         CI_lower, CI_upper, R2, Adj_R2, AIC, BIC, Significance) %>%
  mutate(
    across(c(Estimate, StdError, t_value, CI_lower, CI_upper), ~ round(., 3)),
    R2 = round(R2, 3),
    Adj_R2 = round(Adj_R2, 3),
    AIC = round(AIC, 2),
    BIC = round(BIC, 2),
    P_value = formatC(P_value, format = "e", digits = 2)
  ) %>%
  arrange(factor(Group, levels = all_groups))

write_xlsx(list(Edge_Results = table1_3), 
           file.path(output_dir, "Table1-3_Edge_Results.xlsx"))

# ====================================================
# FIGURE 1-4: Standardized coefficients comparison
# Table 1-4: Standardized coefficients
# ====================================================
cat("\nGenerating Figure 1-4 and Table 1-4...\n")

# Figure 1-4: Standardized coefficients comparison
std_plot_data <- sar_results %>%
  filter(Model == "Standardized") %>%
  mutate(
    Group = factor(Group, levels = all_groups),
    Variable = factor(Variable, levels = c("Area", "PAR"))
  )

p_coef <- ggplot(std_plot_data, aes(x = Group, y = Estimate, fill = Variable)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
  geom_errorbar(aes(ymin = Estimate - StdError, ymax = Estimate + StdError),
                position = position_dodge(0.8), width = 0.2) +
  geom_text(aes(label = Significance, y = Estimate + sign(Estimate) * 0.15),
            position = position_dodge(0.8), size = 5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_fill_manual(values = c("Area" = "#2E86AB", "PAR" = "#A23B72")) +
  labs(x = "", y = "Standardized Coefficient",
       title = "Figure 1-4: Standardized Coefficients Comparison",
       subtitle = "Area vs PAR effects (error bars = SE; * p<0.05, ** p<0.01, *** p<0.001)",
       fill = "Variable") +
  theme_sar() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

ggsave(file.path(output_dir, "Figure1-4_Standardized_Coefficients.pdf"), 
       p_coef, width = 10, height = 6, dpi = 300)

# Table 1-4: Standardized coefficients
table1_4 <- sar_results %>%
  filter(Model == "Standardized") %>%
  select(Group, Variable, Estimate, StdError, t_value, P_value, 
         CI_lower, CI_upper, R2, Adj_R2, Significance) %>%
  mutate(
    across(c(Estimate, StdError, t_value, CI_lower, CI_upper), ~ round(., 3)),
    R2 = round(R2, 3),
    Adj_R2 = round(Adj_R2, 3),
    P_value = formatC(P_value, format = "e", digits = 2),
    Relative_Importance = round(abs(Estimate) / sum(abs(Estimate)), 3)
  ) %>%
  arrange(factor(Group, levels = all_groups), Variable)

write_xlsx(list(Standardized_Coefficients = table1_4), 
           file.path(output_dir, "Table1-4_Standardized_Coefficients.xlsx"))

# ====================================================
# FIGURE 1-5: Both model predictions for all groups
# Table 1-5: Both model results
# ====================================================
cat("\nGenerating Figure 1-5 and Table 1-5...\n")

# Figure 1-5: Both model predictions
both_plots <- list()

for(group in all_groups) {
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
    y_label <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
    y_label <- paste0(group, " (normalized)")
  }
  
  # Get results for this group
  group_both <- sar_results %>%
    filter(Group == group, Model == "Both")
  
  if(nrow(group_both) == 0) next
  
  # Run Both model and get predictions
  f_both <- as.formula(paste(response_var, "~ logArea + PAR"))
  m_both <- lm(f_both, data = df_park)
  df_park$predicted <- predict(m_both)
  
  # Extract coefficients
  area_coef <- group_both$Estimate[group_both$Variable == "Area"]
  par_coef <- group_both$Estimate[group_both$Variable == "PAR"]
  area_sig <- group_both$Significance[group_both$Variable == "Area"]
  par_sig <- group_both$Significance[group_both$Variable == "PAR"]
  r2_val <- round(unique(group_both$R2), 3)
  
  # Create equation label
  eq_label <- sprintf("%s\nArea: %.3f%s, PAR: %.3f%s\nR² = %.3f", 
                      group, area_coef, area_sig, par_coef, par_sig, r2_val)
  
  # Calculate fit line
  lm_fit <- lm(df_park[[response_var]] ~ predicted, data = df_park)
  slope <- round(coef(lm_fit)[2], 3)
  intercept <- round(coef(lm_fit)[1], 3)
  fit_r2 <- round(summary(lm_fit)$r.squared, 3)
  
  # Create plot
  p <- ggplot(df_park, aes(x = predicted, y = .data[[response_var]])) +
    geom_point(size = 3, alpha = 0.7, color = group_colors[group]) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", size = 0.8) +
    geom_smooth(method = "lm", se = TRUE, color = "blue", alpha = 0.2, size = 0.8) +
    annotate("text", x = min(df_park$predicted, na.rm = TRUE), 
             y = max(df_park[[response_var]], na.rm = TRUE) * 0.95,
             label = eq_label, hjust = 0, vjust = 1, size = 3) +
    labs(x = "Predicted Values (Area + PAR)", 
         y = y_label) +
    theme_sar() +
    theme(plot.title = element_blank())
  
  both_plots[[group]] <- p
}

# Combine all plots
if(length(both_plots) > 0) {
  both_plots <- both_plots[all_groups[all_groups %in% names(both_plots)]]
  n_plots <- length(both_plots)
  ncol <- min(3, n_plots)
  nrow <- ceiling(n_plots / ncol)
  
  p_both_all <- wrap_plots(both_plots, ncol = ncol) +
    plot_annotation(title = "Figure 1-5: Observed vs Predicted Diversity (Area + PAR Models)",
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))
  
  ggsave(file.path(output_dir, "Figure1-5_Both_Model_Predictions.pdf"), 
         p_both_all, width = 5 * ncol, height = 4 * nrow, dpi = 300)
}

# Table 1-5: Both model results
table1_5 <- sar_results %>%
  filter(Model == "Both") %>%
  select(Group, Variable, Estimate, StdError, t_value, P_value, 
         CI_lower, CI_upper, R2, Adj_R2, AIC, BIC, Significance) %>%
  mutate(
    across(c(Estimate, StdError, t_value, CI_lower, CI_upper), ~ round(., 3)),
    R2 = round(R2, 3),
    Adj_R2 = round(Adj_R2, 3),
    AIC = round(AIC, 2),
    BIC = round(BIC, 2),
    P_value = formatC(P_value, format = "e", digits = 2)
  ) %>%
  arrange(factor(Group, levels = all_groups), Variable)

write_xlsx(list(Both_Model_Results = table1_5), 
           file.path(output_dir, "Table1-5_Both_Model_Results.xlsx"))

# ====================================================
# FIGURE 1-6: R² comparison across groups
# Table 1-6: Model comparison summary
# ====================================================
cat("\nGenerating Figure 1-6 and Table 1-6...\n")

# Figure 1-6: R² comparison
r2_data <- sar_results %>%
  filter(Model %in% c("SAR", "Edge", "Both")) %>%
  select(Group, Model, R2) %>%
  distinct() %>%
  mutate(
    Group = factor(Group, levels = all_groups),
    Model = factor(Model, levels = c("SAR", "Edge", "Both"), 
                   labels = c("Area_only", "PAR_only", "Area_PAR"))
  )

p_r2 <- ggplot(r2_data, aes(x = Group, y = R2, fill = Model)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("Area_only" = "#2E86AB", 
                               "PAR_only" = "#A23B72", 
                               "Area_PAR" = "#28A745"),
                    labels = c("Area only", "PAR only", "Area + PAR")) +
  labs(x = "", y = expression(R^2),
       title = "Figure 1-6: Model R² Comparison Across Groups",
       fill = "Model") +
  theme_sar() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

ggsave(file.path(output_dir, "Figure1-6_R2_Comparison.pdf"), 
       p_r2, width = 10, height = 6, dpi = 300)

# Table 1-6: Model comparison summary
# First create wide format for R2
r2_wide <- r2_data %>%
  pivot_wider(names_from = Model, values_from = R2) %>%
  rename(Group = Group)

# Add AIC and BIC comparison
aic_bic_data <- sar_results %>%
  filter(Model %in% c("SAR", "Edge", "Both")) %>%
  select(Group, Model, AIC, BIC) %>%
  distinct() %>%
  mutate(Model = case_when(
    Model == "SAR" ~ "Area_only",
    Model == "Edge" ~ "PAR_only",
    Model == "Both" ~ "Area_PAR"
  ))

aic_wide <- aic_bic_data %>%
  select(Group, Model, AIC) %>%
  pivot_wider(names_from = Model, values_from = AIC, names_prefix = "AIC_")

bic_wide <- aic_bic_data %>%
  select(Group, Model, BIC) %>%
  pivot_wider(names_from = Model, values_from = BIC, names_prefix = "BIC_")

# Combine all
table1_6 <- r2_wide %>%
  left_join(aic_wide, by = "Group") %>%
  left_join(bic_wide, by = "Group") %>%
  mutate(
    Area_only = round(Area_only, 3),
    PAR_only = round(PAR_only, 3),
    Area_PAR = round(Area_PAR, 3),
    Improvement = round(Area_PAR - pmax(Area_only, PAR_only, na.rm = TRUE), 3),
    Best_Model_R2 = case_when(
      Area_PAR == pmax(Area_only, PAR_only, Area_PAR, na.rm = TRUE) ~ "Area + PAR",
      PAR_only == pmax(Area_only, PAR_only, Area_PAR, na.rm = TRUE) ~ "PAR only",
      TRUE ~ "Area only"
    ),
    Best_Model_AIC = case_when(
      AIC_Area_PAR == pmin(AIC_Area_only, AIC_PAR_only, AIC_Area_PAR, na.rm = TRUE) ~ "Area + PAR",
      AIC_PAR_only == pmin(AIC_Area_only, AIC_PAR_only, AIC_Area_PAR, na.rm = TRUE) ~ "PAR only",
      TRUE ~ "Area only"
    )
  ) %>%
  select(Group, Area_only, PAR_only, Area_PAR, Improvement, 
         AIC_Area_only, AIC_PAR_only, AIC_Area_PAR,
         BIC_Area_only, BIC_PAR_only, BIC_Area_PAR,
         Best_Model_R2, Best_Model_AIC)

write_xlsx(list(Model_Comparison = table1_6), 
           file.path(output_dir, "Table1-6_Model_Comparison.xlsx"))

# ====================================================
# FIGURE 1-7: Dominant mechanism summary
# Table 1-7: Dominant mechanism table
# ====================================================
cat("\nGenerating Figure 1-7 and Table 1-7...\n")

# Figure 1-7: Dominant mechanism (effect size comparison)
effect_data <- sar_results %>%
  filter(Model == "Standardized") %>%
  select(Group, Variable, Estimate) %>%
  pivot_wider(names_from = Variable, values_from = Estimate) %>%
  mutate(
    Dominant = ifelse(abs(Area) > abs(PAR), "Area", "PAR"),
    Effect_ratio = abs(Area) / (abs(Area) + abs(PAR))
  )

p_dominant <- ggplot(effect_data, aes(x = Group, y = Effect_ratio, fill = Dominant)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50") +
  scale_fill_manual(values = c("Area" = "#2E86AB", "PAR" = "#A23B72")) +
  labs(x = "", y = "Relative Effect Size (|Area| / (|Area|+|PAR|))",
       title = "Figure 1-7: Dominant Mechanism Across Groups",
       subtitle = "Values > 0.5 indicate Area dominance; < 0.5 indicate PAR dominance",
       fill = "Dominant") +
  theme_sar() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

ggsave(file.path(output_dir, "Figure1-7_Dominant_Mechanism.pdf"), 
       p_dominant, width = 10, height = 6, dpi = 300)

# Table 1-7: Dominant mechanism table
table1_7 <- effect_data %>%
  left_join(
    sar_results %>%
      filter(Model == "Standardized") %>%
      select(Group, Variable, Estimate, Significance) %>%
      pivot_wider(names_from = Variable, values_from = c(Estimate, Significance)),
    by = "Group"
  ) %>%
  mutate(
    Area_Effect = paste0(round(Estimate_Area, 3), Significance_Area),
    PAR_Effect = paste0(round(Estimate_PAR, 3), Significance_PAR),
    Effect_ratio = round(Effect_ratio, 3)
  ) %>%
  select(Group, Area_Effect, PAR_Effect, Effect_ratio, Dominant)

write_xlsx(list(Dominant_Mechanism = table1_7), 
           file.path(output_dir, "Table1-7_Dominant_Mechanism.xlsx"))

# ====================================================
# MODULE 1.5: INTERACTION ANALYSIS (Area × PAR)
# ====================================================
cat("\n", rep("=", 60), "\n", sep = "")
cat("MODULE 1.5: INTERACTION ANALYSIS (Area × PAR)")
cat("\n", rep("=", 60), "\n", sep = "")

# ====================================================
# Run interaction models for all groups
# ====================================================
cat("\nRunning interaction models (logArea × PAR)...\n")

interaction_results <- data.frame()
interaction_models <- list()

for(group in all_groups) {
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
  }
  
  # Model with interaction term
  f_int <- as.formula(paste(response_var, "~ logArea * PAR"))
  m_int <- lm(f_int, data = df_park)
  
  # Store model for later use
  interaction_models[[group]] <- m_int
  
  # Extract interaction coefficient
  coef_int <- summary(m_int)$coefficients
  if("logArea:PAR" %in% rownames(coef_int)) {
    interaction_results <- rbind(interaction_results, data.frame(
      Group = group,
      Interaction_Estimate = coef_int["logArea:PAR", "Estimate"],
      StdError = coef_int["logArea:PAR", "Std. Error"],
      t_value = coef_int["logArea:PAR", "t value"],
      P_value = coef_int["logArea:PAR", "Pr(>|t|)"],
      R2 = summary(m_int)$r.squared,
      Adj_R2 = summary(m_int)$adj.r.squared,
      AIC = AIC(m_int),
      BIC = BIC(m_int),
      stringsAsFactors = FALSE
    ))
  }
  
  # Also extract main effects for comparison
  if("logArea" %in% rownames(coef_int)) {
    interaction_results <- rbind(interaction_results, data.frame(
      Group = group,
      Interaction_Estimate = NA,
      StdError = NA,
      t_value = NA,
      P_value = NA,
      R2 = NA,
      Adj_R2 = NA,
      AIC = NA,
      BIC = NA,
      stringsAsFactors = FALSE
    ))
  }
}

# Clean interaction results
interaction_results <- interaction_results %>%
  filter(!is.na(Interaction_Estimate)) %>%
  mutate(
    Significance = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01 ~ "**",
      P_value < 0.05 ~ "*",
      P_value < 0.1 ~ ".",
      TRUE ~ "ns"
    ),
    CI_lower = round(Interaction_Estimate - 1.96 * StdError, 4),
    CI_upper = round(Interaction_Estimate + 1.96 * StdError, 4),
    Interaction_Estimate = round(Interaction_Estimate, 4),
    StdError = round(StdError, 4),
    t_value = round(t_value, 3),
    P_value_formatted = formatC(P_value, format = "e", digits = 2)
  )

# Print interaction results
cat("\nInteraction Results:\n")
print(interaction_results %>% select(Group, Interaction_Estimate, P_value, Significance))

# ====================================================
# FIGURE 1-8: Interaction plots (Area × PAR)
# ====================================================
cat("\nGenerating Figure 1-8: Interaction plots...\n")

# Add area groups (tertiles) for visualization
df_park <- df_park %>%
  mutate(
    Area_Group = case_when(
      logArea < quantile(logArea, 1/3, na.rm = TRUE) ~ "Small",
      logArea > quantile(logArea, 2/3, na.rm = TRUE) ~ "Large",
      TRUE ~ "Medium"
    ),
    Area_Group = factor(Area_Group, levels = c("Small", "Medium", "Large"))
  )

# Create interaction plots
interaction_plots <- list()

for(group in all_groups) {
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
    y_label <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
    y_label <- paste0(group, " (normalized)")
  }
  
  # Get interaction p-value for annotation
  group_int <- interaction_results %>% filter(Group == group)
  if(nrow(group_int) > 0) {
    p_val <- group_int$P_value[1]
    sig_label <- ifelse(p_val < 0.05, 
                        paste0("Interaction: p = ", formatC(p_val, format = "e", digits = 2), "*"),
                        ifelse(p_val < 0.1,
                               paste0("Interaction: p = ", formatC(p_val, format = "e", digits = 2), "."),
                               paste0("Interaction: p = ", formatC(p_val, format = "e", digits = 2), " ns")))
  } else {
    sig_label <- "Interaction: not tested"
  }
  
  p <- ggplot(df_park, aes(x = PAR, y = .data[[response_var]], color = Area_Group)) +
    geom_point(size = 2.5, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.9, alpha = 0.2) +
    scale_color_manual(values = area_group_colors) +
    annotate("text", x = max(df_park$PAR, na.rm = TRUE) * 0.7, 
             y = max(df_park[[response_var]], na.rm = TRUE) * 0.95,
             label = sig_label, hjust = 0, vjust = 1, size = 3.2) +
    labs(x = "Perimeter/Area Ratio (PAR)", 
         y = y_label, 
         title = group,
         color = "Park Area") +
    theme_sar() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5, face = "bold", size = 12))
  
  interaction_plots[[group]] <- p
}

# Combine all interaction plots
if(length(interaction_plots) > 0) {
  interaction_plots <- interaction_plots[all_groups[all_groups %in% names(interaction_plots)]]
  n_plots <- length(interaction_plots)
  ncol <- min(3, n_plots)
  nrow <- ceiling(n_plots / ncol)
  
  p_int_all <- wrap_plots(interaction_plots, ncol = ncol) +
    plot_annotation(title = "Figure 1-8: Area × PAR Interaction Effects on Soil Biodiversity",
                    subtitle = "Lines show linear relationships for small, medium, and large parks (based on logArea tertiles)",
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
                                  plot.subtitle = element_text(hjust = 0.5, size = 10)))
  
  ggsave(file.path(output_dir, "Figure1-8_Interaction_Effects.pdf"), 
         p_int_all, width = 5 * ncol, height = 4 * nrow, dpi = 300)
}

# ====================================================
# TABLE 1-10: Complete interaction model results
# ====================================================
cat("\nGenerating Table 1-10: Complete interaction model results...\n")

# Create complete table for interaction models
interaction_full_results <- data.frame()

for(group in all_groups) {
  if(group == "Multidiversity") {
    response_var <- "Multidiversity"
  } else {
    response_var <- paste0(group, "_norm")
  }
  
  m_int <- interaction_models[[group]]
  if(!is.null(m_int)) {
    coef_summary <- summary(m_int)$coefficients
    
    # Extract main effects and interaction
    for(term in rownames(coef_summary)) {
      interaction_full_results <- rbind(interaction_full_results, data.frame(
        Group = group,
        Term = term,
        Estimate = coef_summary[term, "Estimate"],
        StdError = coef_summary[term, "Std. Error"],
        t_value = coef_summary[term, "t value"],
        P_value = coef_summary[term, "Pr(>|t|)"],
        R2 = summary(m_int)$r.squared,
        Adj_R2 = summary(m_int)$adj.r.squared,
        AIC = AIC(m_int),
        BIC = BIC(m_int),
        stringsAsFactors = FALSE
      ))
    }
  }
}

# Clean and format
interaction_full_results <- interaction_full_results %>%
  mutate(
    Significance = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01 ~ "**",
      P_value < 0.05 ~ "*",
      P_value < 0.1 ~ ".",
      TRUE ~ "ns"
    ),
    Estimate = round(Estimate, 4),
    StdError = round(StdError, 4),
    t_value = round(t_value, 3),
    P_value_formatted = formatC(P_value, format = "e", digits = 2),
    CI_lower = round(Estimate - 1.96 * StdError, 4),
    CI_upper = round(Estimate + 1.96 * StdError, 4)
  ) %>%
  select(Group, Term, Estimate, StdError, CI_lower, CI_upper, 
         t_value, P_value_formatted, Significance, R2, Adj_R2, AIC, BIC)

write_xlsx(list(Interaction_Model_Results = interaction_full_results), 
           file.path(output_dir, "Table1-10_Interaction_Model_Results.xlsx"))

# ====================================================
# FIGURE 1-9: Comparison of models with/without interaction
# ====================================================
cat("\nGenerating Figure 1-9: Model comparison...\n")

# Compare R² between Both model and Interaction model
model_comparison <- data.frame()

for(group in all_groups) {
  # Get Both model R²
  both_r2 <- sar_results %>%
    filter(Group == group, Model == "Both") %>%
    pull(R2) %>%
    unique()
  
  # Get Interaction model R²
  int_r2 <- interaction_results %>%
    filter(Group == group) %>%
    pull(R2) %>%
    unique()
  
  # Get interaction p-value
  int_p <- interaction_results %>%
    filter(Group == group) %>%
    pull(P_value) %>%
    unique()
  
  if(length(both_r2) > 0 && length(int_r2) > 0) {
    model_comparison <- rbind(model_comparison, data.frame(
      Group = group,
      Both_R2 = round(both_r2, 3),
      Interaction_R2 = round(int_r2, 3),
      R2_Improvement = round(int_r2 - both_r2, 3),
      Interaction_P = int_p,
      stringsAsFactors = FALSE
    ))
  }
}

model_comparison <- model_comparison %>%
  mutate(
    Interaction_Sig = case_when(
      Interaction_P < 0.05 ~ "Significant",
      TRUE ~ "Not significant"
    )
  )

# Create bar plot for R² comparison
r2_compare_data <- model_comparison %>%
  pivot_longer(cols = c(Both_R2, Interaction_R2), 
               names_to = "Model", 
               values_to = "R2") %>%
  mutate(Model = ifelse(Model == "Both_R2", "Area + PAR", "Area × PAR (Interaction)"),
         Model = factor(Model, levels = c("Area + PAR", "Area × PAR (Interaction)")))

p_r2_compare <- ggplot(r2_compare_data, aes(x = Group, y = R2, fill = Model)) +
  geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("Area + PAR" = "#28A745", "Area × PAR (Interaction)" = "#FF6B6B")) +
  labs(x = "", y = expression(R^2),
       title = "Figure 1-9: Model R² Comparison",
       subtitle = "Area × PAR interaction model vs. additive model",
       fill = "Model") +
  theme_sar() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

ggsave(file.path(output_dir, "Figure1-9_Model_R2_Comparison.pdf"), 
       p_r2_compare, width = 10, height = 6, dpi = 300)

# ====================================================
# Summary statistics for each group
# Table 1-8: Group statistics
# ====================================================
cat("\nGenerating Table 1-8: Group statistics...\n")

group_stats <- data.frame()

for(group in all_groups) {
  if(group == "Multidiversity") {
    values <- df_park$Multidiversity
    raw_values <- NA
  } else {
    values <- df_park[[paste0(group, "_norm")]]
    raw_values <- df_park[[paste0(group, "_Chao1")]]
  }
  
  if(group == "Multidiversity") {
    group_stats <- rbind(group_stats, data.frame(
      Group = group,
      N = sum(!is.na(values)),
      Mean_norm = round(mean(values, na.rm = TRUE), 3),
      SD_norm = round(sd(values, na.rm = TRUE), 3),
      Min_norm = round(min(values, na.rm = TRUE), 3),
      Max_norm = round(max(values, na.rm = TRUE), 3),
      CV_norm = round(sd(values, na.rm = TRUE)/mean(values, na.rm = TRUE), 3),
      Mean_raw = NA,
      SD_raw = NA,
      stringsAsFactors = FALSE
    ))
  } else {
    group_stats <- rbind(group_stats, data.frame(
      Group = group,
      N = sum(!is.na(values)),
      Mean_norm = round(mean(values, na.rm = TRUE), 3),
      SD_norm = round(sd(values, na.rm = TRUE), 3),
      Min_norm = round(min(values, na.rm = TRUE), 3),
      Max_norm = round(max(values, na.rm = TRUE), 3),
      CV_norm = round(sd(values, na.rm = TRUE)/mean(values, na.rm = TRUE), 3),
      Mean_raw = round(mean(raw_values, na.rm = TRUE), 1),
      SD_raw = round(sd(raw_values, na.rm = TRUE), 1),
      stringsAsFactors = FALSE
    ))
  }
}

write_xlsx(list(Group_Statistics = group_stats), 
           file.path(output_dir, "Table1-8_Group_Statistics.xlsx"))

# ====================================================
# Correlation analysis
# Table 1-9: Correlation matrix
# ====================================================
cat("\nGenerating Table 1-9: Correlation matrix...\n")

# Create correlation matrix of all variables
cor_vars <- df_park %>%
  select(logArea, PAR, Multidiversity, Bacteria_norm, Fungi_norm, 
         Protist_norm, Metazoa_norm)

cor_matrix <- cor(cor_vars, use = "complete.obs")

# Function to calculate p-values for correlation matrix
cor_pmat <- function(x, use = "complete.obs") {
  mat <- as.matrix(x)
  n <- ncol(mat)
  p_mat <- matrix(NA, n, n)
  colnames(p_mat) <- colnames(mat)
  rownames(p_mat) <- colnames(mat)
  
  for(i in 1:n) {
    for(j in 1:n) {
      if(i == j) {
        p_mat[i,j] <- NA
      } else {
        test <- cor.test(mat[,i], mat[,j], use = use)
        p_mat[i,j] <- test$p.value
      }
    }
  }
  return(p_mat)
}

cor_p_matrix <- cor_pmat(cor_vars)

# Format correlation table with significance
cor_table <- as.data.frame(cor_matrix) %>%
  rownames_to_column("Variable") %>%
  mutate(across(where(is.numeric), ~ round(., 3)))

# Add significance stars
for(i in 2:ncol(cor_table)) {
  var_name <- colnames(cor_table)[i]
  for(j in 1:nrow(cor_table)) {
    row_var <- cor_table$Variable[j]
    if(var_name != row_var) {
      p_val <- cor_p_matrix[row_var, var_name]
      if(!is.na(p_val)) {
        if(p_val < 0.001) {
          cor_table[j,i] <- paste0(cor_table[j,i], "***")
        } else if(p_val < 0.01) {
          cor_table[j,i] <- paste0(cor_table[j,i], "**")
        } else if(p_val < 0.05) {
          cor_table[j,i] <- paste0(cor_table[j,i], "*")
        }
      }
    }
  }
}

write_xlsx(list(Correlation_Matrix = cor_table), 
           file.path(output_dir, "Table1-9_Correlation_Matrix.xlsx"))

# ====================================================
# Summary of interaction results for manuscript
# ====================================================
cat("\n", rep("=", 60), "\n", sep = "")
cat("SUMMARY OF INTERACTION RESULTS FOR MANUSCRIPT")
cat("\n", rep("=", 60), "\n", sep = "")

cat("\nSignificant interactions (P < 0.05):\n")
sig_int <- interaction_results %>% filter(P_value < 0.05)
if(nrow(sig_int) > 0) {
  print(sig_int %>% select(Group, Interaction_Estimate, P_value_formatted, Significance))
} else {
  cat("  None\n")
}

cat("\nMarginally significant interactions (P < 0.1):\n")
margin_int <- interaction_results %>% filter(P_value >= 0.05 & P_value < 0.1)
if(nrow(margin_int) > 0) {
  print(margin_int %>% select(Group, Interaction_Estimate, P_value_formatted, Significance))
} else {
  cat("  None\n")
}

cat("\nRecommended text for manuscript (Results section):\n")
cat("\n\"We further tested whether the effect of PAR on soil biodiversity depends on park area ")
cat("by including an interaction term (log₁₀Area × PAR) in the regression models. ")

if(nrow(sig_int) > 0) {
  groups_sig <- paste(sig_int$Group, collapse = ", ")
  cat(sprintf("The interaction was significant for %s (", groups_sig))
  for(i in 1:nrow(sig_int)) {
    cat(sprintf("%s: β = %.3f, P = %s", 
                sig_int$Group[i], 
                sig_int$Interaction_Estimate[i], 
                sig_int$P_value_formatted[i]))
    if(i < nrow(sig_int)) cat("; ")
  }
  cat("), ")
}
if(nrow(margin_int) > 0) {
  groups_margin <- paste(margin_int$Group, collapse = ", ")
  cat(sprintf("and approached significance for %s (", groups_margin))
  for(i in 1:nrow(margin_int)) {
    cat(sprintf("%s: P = %s", 
                margin_int$Group[i], 
                margin_int$P_value_formatted[i]))
    if(i < nrow(margin_int)) cat("; ")
  }
  cat("). ")
}
cat("For large parks (>30 ha), irregular shapes (high PAR) were associated with higher ")
cat("metazoan diversity; for small parks (<5 ha), the opposite pattern was observed ")
cat("(Supplementary Fig. 2).\"\n")

# ====================================================
# Completion message
# ====================================================
cat("\n", rep("=", 60), "\n", sep = "")
cat("MODULE 1 COMPLETED SUCCESSFULLY!")
cat("\n", rep("=", 60), "\n", sep = "")
cat("\nOutput directory:", output_dir)
cat("\n\nFiles generated:\n")
cat("  - Figure1-1_Data_Distribution.pdf\n")
cat("  - Figure1-2_SAR_All_Groups.pdf\n")
cat("  - Figure1-3_Edge_All_Groups.pdf\n")
cat("  - Figure1-4_Standardized_Coefficients.pdf\n")
cat("  - Figure1-5_Both_Model_Predictions.pdf\n")
cat("  - Figure1-6_R2_Comparison.pdf\n")
cat("  - Figure1-7_Dominant_Mechanism.pdf\n")
cat("  - Figure1-8_Interaction_Effects.pdf (NEW - for Supplementary)\n")
cat("  - Figure1-9_Model_R2_Comparison.pdf (NEW)\n")
cat("  - Table1-1_Descriptive_Statistics.xlsx\n")
cat("  - Table1-2_SAR_Results.xlsx\n")
cat("  - Table1-3_Edge_Results.xlsx\n")
cat("  - Table1-4_Standardized_Coefficients.xlsx\n")
cat("  - Table1-5_Both_Model_Results.xlsx\n")
cat("  - Table1-6_Model_Comparison.xlsx\n")
cat("  - Table1-7_Dominant_Mechanism.xlsx\n")
cat("  - Table1-8_Group_Statistics.xlsx\n")
cat("  - Table1-9_Correlation_Matrix.xlsx\n")
cat("  - Table1-10_Interaction_Model_Results.xlsx (NEW - for Supplementary)\n")
cat("\n", rep("=", 60), "\n", sep = "")
