rm(list = ls())
# ============================================================================
# ECOSYSTEM SERVICES ANALYSIS - COMPLETE VERSION 
# WITH BOTH BAR PLOTS AND CORRELATION SCATTER PLOTS
# INCLUDING REGRESSION EQUATIONS (β as slope)
# ============================================================================

# Load required packages
library(tidyverse)
library(readxl)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(corrplot)

# Set output directory
output_path <- "D:/YXYR/Urban park/All/5 Services"
if(!dir.exists(output_path)) dir.create(output_path, recursive = TRUE)

# Create output folders
fig_path <- file.path(output_path, "Figures")
table_path <- file.path(output_path, "Tables")
correlation_path <- file.path(output_path, "Correlation_Analysis")

for(path in c(fig_path, table_path, correlation_path)) {
  if(!dir.exists(path)) dir.create(path, recursive = TRUE)
}

cat("Output directories created:\n")
cat("Tables:", table_path, "\n")
cat("Figures:", fig_path, "\n")
cat("Correlation:", correlation_path, "\n\n")

# ============================================================================
# Part 1: Define functional genes and groups
# ============================================================================

cat("Defining functional genes and groups...\n")

# Nitrogen cycling related functional genes
nitrogen_functions <- c(
  # Nitrogen fixation
  "nifH", "nifD", "nifK", "anfG", "vnfD", "nif", "Nitrogen_fixation",
  # Nitrification
  "amoA", "amoB", "amoC", "hao", "nxrA", "nxrB", "Nitrification",
  # Denitrification
  "narG", "narH", "narI", "napA", "napB", "nirK", "nirS", "norB", 
  "norC", "nosZ", "Denitrification",
  # Nitrate assimilation/dissimilation
  "nasA", "nasB", "nirA", "nirB", "NR", "Nitrate_reductase",
  "nrfA", "nrfH", "DNRA",
  # Ammonification
  "ureC", "gdh", "urease", "Ammonification",
  # Anammox
  "hzo", "hzs", "Anammox"
)

# Common nitrogen cycling bacterial taxa
bacteria_nitrogen_taxa <- c(
  "Rhizobiales", "Bradyrhizobium", "Rhizobium", "Nitrosomonas", 
  "Nitrosospira", "Nitrobacter", "Nitrospira", "Pseudomonas",
  "Paracoccus", "Bacillus", "Paenibacillus", "Azospirillum",
  "Azotobacter", "Clostridium", "Klebsiella", "Frankia"
)

# ============================================================================
# Part 2: Read bacterial data and screen nitrogen cycling ASVs
# ============================================================================

cat("\nReading bacterial data and screening nitrogen cycling ASVs...\n")

# Read bacterial data
bacteria_tax <- read_tsv("D:/YXYR/Urban park/All/Input/Bacteria_taxonomy.tsv")
bacteria_asv <- read.table("D:/YXYR/Urban park/All/Input/Bacteria_asv.txt", 
                           header = TRUE, row.names = 1, check.names = FALSE)

cat("Bacteria ASV table dimensions:", dim(bacteria_asv), "\n")
cat("Bacteria taxonomy table dimensions:", dim(bacteria_tax), "\n")

# Determine taxonomy column name
tax_col <- if("Taxon" %in% colnames(bacteria_tax)) "Taxon" else "Taxonomy"

# Clean taxonomy
bacteria_tax_clean <- bacteria_tax %>%
  select(ASV_ID, all_of(tax_col)) %>%
  rename(Taxonomy = all_of(tax_col)) %>%
  separate(Taxonomy, into = c("Kingdom", "Phylum", "Class", "Order", 
                              "Family", "Genus", "Species"), sep = ";", fill = "right")

# Screen nitrogen cycling ASVs
bacteria_n_cycling <- bacteria_tax_clean %>%
  filter(
    str_detect(Genus, paste(nitrogen_functions, collapse = "|")) |
      str_detect(Family, paste(nitrogen_functions, collapse = "|")) |
      str_detect(Order, paste(nitrogen_functions, collapse = "|")) |
      str_detect(Class, paste(nitrogen_functions, collapse = "|")) |
      str_detect(Genus, paste(bacteria_nitrogen_taxa, collapse = "|")) |
      str_detect(Family, paste(bacteria_nitrogen_taxa, collapse = "|")) |
      str_detect(Order, paste(bacteria_nitrogen_taxa, collapse = "|"))
  )

cat("Nitrogen cycling ASVs identified:", nrow(bacteria_n_cycling), "\n")

# ============================================================================
# Part 3: Read pathogen data
# ============================================================================

cat("\nReading pathogen data...\n")

pathogen_tax <- read_tsv("D:/YXYR/Urban park/All/Input/Pathogen_taxonomy.tsv")
pathogen_asv <- read.table("D:/YXYR/Urban park/All/Input/Pathogen_asv.txt", 
                           header = TRUE, row.names = 1, check.names = FALSE)

cat("Pathogen ASV table dimensions:", dim(pathogen_asv), "\n")
cat("Pathogen taxonomy table dimensions:", dim(pathogen_tax), "\n")

# Determine taxonomy column name
tax_col_path <- if("Taxon" %in% colnames(pathogen_tax)) "Taxon" else "Taxonomy"

# Clean pathogen taxonomy
pathogen_tax_clean <- pathogen_tax %>%
  select(ASV_ID, all_of(tax_col_path)) %>%
  rename(Taxonomy = all_of(tax_col_path)) %>%
  separate(Taxonomy, into = c("Kingdom", "Phylum", "Class", "Order", 
                              "Family", "Genus", "Species"), sep = ";", fill = "right")

# Get pathogen ASV IDs
pathogen_asv_ids <- pathogen_tax_clean$ASV_ID
cat("Pathogen ASVs identified:", length(pathogen_asv_ids), "\n")

# ============================================================================
# Part 4: Generate nitrogen cycling summary tables (Table S1-S3)
# ============================================================================

cat("\nGenerating nitrogen cycling summary tables...\n")

# Table S1: Taxonomic summary
table_s1 <- bacteria_n_cycling %>%
  group_by(Phylum, Class, Order, Family, Genus) %>%
  summarise(
    ASV_Count = n(),
    .groups = "drop"
  ) %>%
  arrange(Phylum, Class, Order, Family, Genus)

write.csv(table_s1, 
          file.path(table_path, "Table_S1_N_Cycling_Taxonomy_Summary.csv"),
          row.names = FALSE)
cat("Table S1 saved\n")

# Table S2: Phylum distribution
table_s2 <- bacteria_n_cycling %>%
  group_by(Phylum) %>%
  summarise(
    ASV_Count = n(),
    Percentage = n() / nrow(bacteria_n_cycling) * 100,
    .groups = "drop"
  ) %>%
  arrange(desc(ASV_Count))

write.csv(table_s2, 
          file.path(table_path, "Table_S2_N_Cycling_By_Phylum.csv"),
          row.names = FALSE)
cat("Table S2 saved\n")

# Table S3: Top 20 genera
table_s3 <- bacteria_n_cycling %>%
  filter(!is.na(Genus), Genus != "") %>%
  group_by(Genus) %>%
  summarise(
    ASV_Count = n(),
    Percentage = n() / nrow(bacteria_n_cycling) * 100,
    .groups = "drop"
  ) %>%
  arrange(desc(ASV_Count)) %>%
  head(20)

write.csv(table_s3, 
          file.path(table_path, "Table_S3_N_Cycling_Top_Genera.csv"),
          row.names = FALSE)
cat("Table S3 saved\n")

# ============================================================================
# Part 5: Read food web data
# ============================================================================

cat("\nReading food web data...\n")

foodweb_file <- "D:/YXYR/Urban park/All/4 Food web/Tables/Table_1_Network_Metrics_All_Sites.csv"
if(file.exists(foodweb_file)) {
  foodweb_data <- read.csv(foodweb_file)
  cat("Food web data dimensions:", dim(foodweb_data), "\n")
  cat("Samples:", nrow(foodweb_data), "\n")
} else {
  stop("Error: Food web file not found!")
}

# ============================================================================
# Part 6: Calculate functional group richness and abundance per site
# ============================================================================

cat("\nCalculating functional group richness per site...\n")

# Get sample columns
sample_cols <- colnames(bacteria_asv)
pathogen_sample_cols <- colnames(pathogen_asv)

cat("Bacteria samples:", length(sample_cols), "\n")
cat("Pathogen samples:", length(pathogen_sample_cols), "\n")

# Nitrogen cycling richness and abundance
n_cycling_asv_ids <- bacteria_n_cycling$ASV_ID
sample_n_cycling <- data.frame(
  Sample_ID = sample_cols,
  N_Cycling_Richness = colSums(bacteria_asv[rownames(bacteria_asv) %in% n_cycling_asv_ids, ] > 0),
  N_Cycling_Abundance = colSums(bacteria_asv[rownames(bacteria_asv) %in% n_cycling_asv_ids, ])
)

# Pathogen richness and abundance
sample_pathogen <- data.frame(
  Sample_ID = pathogen_sample_cols,
  Pathogen_Richness = colSums(pathogen_asv[rownames(pathogen_asv) %in% pathogen_asv_ids, ] > 0),
  Pathogen_Abundance = colSums(pathogen_asv[rownames(pathogen_asv) %in% pathogen_asv_ids, ])
)

# Total bacterial richness and abundance
total_bacteria_abundance <- data.frame(
  Sample_ID = sample_cols,
  Total_Bacteria_Richness = colSums(bacteria_asv > 0),
  Total_Bacteria_Abundance = colSums(bacteria_asv)
)

# ============================================================================
# Part 7: Merge all site-level data
# ============================================================================

cat("\nMerging all site-level data...\n")

site_data <- foodweb_data %>%
  left_join(sample_n_cycling, by = "Sample_ID") %>%
  left_join(sample_pathogen, by = "Sample_ID") %>%
  left_join(total_bacteria_abundance, by = "Sample_ID")

cat("Merged data dimensions:", dim(site_data), "\n")

# ============================================================================
# Part 8: Calculate Multidiversity for each site
# ============================================================================

cat("\nCalculating Multidiversity...\n")

# 0-1 normalization function
scale_01 <- function(x) {
  if(all(is.na(x))) return(x)
  if(length(unique(x[!is.na(x)])) == 1) return(rep(0.5, length(x)))
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

# Safe numeric conversion
safe_as_numeric <- function(x) {
  x_num <- as.numeric(x)
  if(any(is.na(x_num) & !is.na(x))) {
    x_clean <- gsub("[^0-9.-]", "", as.character(x))
    x_clean[x_clean == ""] <- NA
    x_num <- as.numeric(x_clean)
  }
  return(x_num)
}

# Convert Chao1 to numeric
site_data <- site_data %>%
  mutate(
    Bacteria_Chao1 = safe_as_numeric(Bacteria_Chao1),
    Fungi_Chao1 = safe_as_numeric(Fungi_Chao1),
    Protist_Chao1 = safe_as_numeric(Protist_Chao1),
    Metazoa_Chao1 = safe_as_numeric(Metazoa_Chao1)
  )

# Fill NAs with median
site_data <- site_data %>%
  mutate(
    Bacteria_Chao1 = ifelse(is.na(Bacteria_Chao1), median(Bacteria_Chao1, na.rm = TRUE), Bacteria_Chao1),
    Fungi_Chao1 = ifelse(is.na(Fungi_Chao1), median(Fungi_Chao1, na.rm = TRUE), Fungi_Chao1),
    Protist_Chao1 = ifelse(is.na(Protist_Chao1), median(Protist_Chao1, na.rm = TRUE), Protist_Chao1),
    Metazoa_Chao1 = ifelse(is.na(Metazoa_Chao1), median(Metazoa_Chao1, na.rm = TRUE), Metazoa_Chao1)
  )

# Calculate normalized values and Multidiversity
site_data <- site_data %>%
  mutate(
    Bacteria_norm = scale_01(Bacteria_Chao1),
    Fungi_norm = scale_01(Fungi_Chao1),
    Protist_norm = scale_01(Protist_Chao1),
    Metazoa_norm = scale_01(Metazoa_Chao1),
    Multidiversity = (Bacteria_norm + Fungi_norm + Protist_norm + Metazoa_norm) / 4
  )

cat("Multidiversity range: [", min(site_data$Multidiversity, na.rm = TRUE), ", ", 
    max(site_data$Multidiversity, na.rm = TRUE), "]\n")

# ============================================================================
# Part 9: Aggregate to park level
# ============================================================================

cat("\nAggregating to park level...\n")

park_level_data <- site_data %>%
  group_by(Park_ID, Park_Type) %>%
  summarise(
    # Microbial diversity
    Bacteria_Chao1 = mean(Bacteria_Chao1, na.rm = TRUE),
    Fungi_Chao1 = mean(Fungi_Chao1, na.rm = TRUE),
    Protist_Chao1 = mean(Protist_Chao1, na.rm = TRUE),
    Metazoa_Chao1 = mean(Metazoa_Chao1, na.rm = TRUE),
    Multidiversity = mean(Multidiversity, na.rm = TRUE),
    
    # Nitrogen cycling
    N_Cycling_Richness = mean(N_Cycling_Richness, na.rm = TRUE),
    N_Cycling_Abundance = mean(N_Cycling_Abundance, na.rm = TRUE),
    
    # Pathogens
    Pathogen_Richness = mean(Pathogen_Richness, na.rm = TRUE),
    Pathogen_Abundance = mean(Pathogen_Abundance, na.rm = TRUE),
    
    # Total bacteria
    Total_Bacteria_Richness = mean(Total_Bacteria_Richness, na.rm = TRUE),
    Total_Bacteria_Abundance = mean(Total_Bacteria_Abundance, na.rm = TRUE),
    
    # Soil properties
    pH = mean(pH, na.rm = TRUE),
    Moisture = mean(Moisture, na.rm = TRUE),
    EC = mean(EC, na.rm = TRUE),
    SOM = mean(SOM, na.rm = TRUE),
    TN = mean(TN, na.rm = TRUE),
    Clay = mean(Clay, na.rm = TRUE),
    Silt = mean(Silt, na.rm = TRUE),
    Fine_Sand = mean(Fine_Sand, na.rm = TRUE),
    Coarse_Sand = mean(Coarse_Sand, na.rm = TRUE),
    
    # Food web metrics
    Connectance = mean(Connectance, na.rm = TRUE),
    Modularity = mean(Modularity, na.rm = TRUE),
    Nestedness = mean(Nestedness, na.rm = TRUE),
    Robustness = mean(Robustness, na.rm = TRUE),
    Cohesion = mean(Cohesion, na.rm = TRUE),
    
    # Park characteristics
    Perimeter_m = first(Perimeter_m),
    PAR = first(PAR),
    logArea = first(logArea),
    
    # Number of samples
    n_samples = n(),
    .groups = "drop"
  )

cat("Number of parks:", nrow(park_level_data), "\n")
cat("\nPark type distribution:\n")
print(table(park_level_data$Park_Type))

# ============================================================================
# Part 10: Calculate Health Index
# ============================================================================

cat("\nCalculating Health Index...\n")

park_level_data <- park_level_data %>%
  mutate(
    Pathogen_Relative_Richness = Pathogen_Richness / (Total_Bacteria_Richness + 1),
    Health_Index = 1 - scale_01(Pathogen_Relative_Richness),
    Health_Level = case_when(
      Health_Index >= 0.8 ~ "Excellent",
      Health_Index >= 0.6 ~ "Good",
      Health_Index >= 0.4 ~ "Moderate",
      Health_Index >= 0.2 ~ "Poor",
      TRUE ~ "Very Poor"
    ),
    Risk_Level = case_when(
      Pathogen_Relative_Richness < 0.01 ~ "Low Risk",
      Pathogen_Relative_Richness < 0.05 ~ "Medium Risk",
      Pathogen_Relative_Richness < 0.10 ~ "High Risk",
      TRUE ~ "Very High Risk"
    )
  )

cat("\nHealth Index statistics:\n")
cat("Range: [", round(min(park_level_data$Health_Index, na.rm = TRUE), 3), ", ", 
    round(max(park_level_data$Health_Index, na.rm = TRUE), 3), "]\n")
cat("Mean ± SD:", round(mean(park_level_data$Health_Index, na.rm = TRUE), 3), "±", 
    round(sd(park_level_data$Health_Index, na.rm = TRUE), 3), "\n")

# ============================================================================
# Part 11: Calculate Ecosystem Services (Modified with distinct indicators)
# ============================================================================

cat("\nCalculating Ecosystem Services...\n")

norm <- function(x) {
  if(all(is.na(x))) return(rep(NA, length(x)))
  if(min(x, na.rm = TRUE) == max(x, na.rm = TRUE)) return(rep(0.5, length(x)))
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

# Calculate ecosystem services
es_results <- park_level_data %>%
  mutate(
    # Normalization for all groups
    SOM_norm = norm(SOM),
    TN_norm = norm(TN),
    Clay_norm = norm(Clay),
    Silt_norm = norm(Silt),
    logArea_norm = norm(logArea),
    PAR_norm = norm(PAR),
    
    # Microbial diversity norms
    Bacteria_norm = norm(Bacteria_Chao1),
    Fungi_norm = norm(Fungi_Chao1),
    Protist_norm = norm(Protist_Chao1),
    Metazoa_norm = norm(Metazoa_Chao1),
    
    # Composite diversity norms
    Multidiversity_norm = norm(Multidiversity),
    
    # Food web norms
    Connectance_norm = norm(Connectance),
    Modularity_norm = norm(Modularity),
    Nestedness_norm = norm(Nestedness),
    Robustness_norm = norm(Robustness),
    Cohesion_norm = norm(Cohesion),
    
    # Nitrogen cycling norm
    N_Cycling_Microbes_norm = norm(N_Cycling_Richness),
    
    # pH optimum (0-1 scale, optimal at 6.5)
    pH_optimum = 1 - abs(pH - 6.5) / 3.5,
    pH_optimum = ifelse(pH_optimum < 0, 0, ifelse(pH_optimum > 1, 1, pH_optimum)),
    
    # ========================================================
    # PROVISIONING SERVICES (供给服务)
    # ========================================================
    
    # 土壤肥力 - 基于土壤理化性质
    Soil_Fertility = (SOM_norm * 0.4 + TN_norm * 0.4 + pH_optimum * 0.2) * 100,
    
    # 微生物资源 - 强调微生物和原生生物多样性
    # 细菌(0.4) + 真菌(0.3) + 原生生物(0.3)
    Microbial_Resource = (Bacteria_norm * 0.4 + Fungi_norm * 0.3 + Protist_norm * 0.3) * 100,
    
    # 栖息地提供 - 基于公园面积和形状
    Habitat_Provision = (logArea_norm * 0.6 + PAR_norm * 0.4) * 100,
    
    # ========================================================
    # REGULATING SERVICES (调节服务)
    # ========================================================
    
    # 碳储存 - 基于土壤有机质
    Carbon_Storage = SOM * 10,
    
    # 氮循环 - 土壤氮素和氮循环微生物
    N_Cycling = (TN_norm * 0.5 + N_Cycling_Microbes_norm * 0.5) * 100,
    
    # 土壤结构 - 基于土壤质地
    Soil_Structure = (Clay_norm * 0.3 + Silt_norm * 0.3 + SOM_norm * 0.4) * 100,
    
    # ========================================================
    # SUPPORTING SERVICES (支持服务)
    # ========================================================
    
    # 养分循环 - 微生物功能和土壤养分
    Nutrient_Cycling = (Bacteria_norm * 0.25 + Fungi_norm * 0.25 + 
                          SOM_norm * 0.25 + TN_norm * 0.25) * 100,
    
    # 食物网复杂性 - 网络结构指标
    FoodWeb_Complexity = (Connectance_norm * 0.4 + Modularity_norm * 0.3 + 
                            Nestedness_norm * 0.3) * 100,
    
    # 生物多样性维持 - 强调整体多类群多样性
    Biodiversity_Maintenance = Multidiversity_norm * 100,
    
    # ========================================================
    # CULTURAL SERVICES (文化服务)
    # ========================================================
    
    # 网络稳定性 - 食物网稳健性和凝聚力
    Network_Stability = (Robustness_norm * 0.6 + Cohesion_norm * 0.4) * 100,
    
    # 景观美学 - 公园特征和生物多样性
    Landscape_Aesthetic = (logArea_norm * 0.4 + PAR_norm * 0.3 + Multidiversity_norm * 0.3) * 100
  ) %>%
  mutate(
    # 计算四个服务类别的综合指数
    Provisioning = rowMeans(select(., Soil_Fertility, Microbial_Resource, Habitat_Provision), na.rm = TRUE),
    Regulating = rowMeans(select(., Carbon_Storage, N_Cycling, Soil_Structure), na.rm = TRUE),
    Supporting = rowMeans(select(., Nutrient_Cycling, FoodWeb_Complexity, Biodiversity_Maintenance), na.rm = TRUE),
    Cultural = rowMeans(select(., Network_Stability, Landscape_Aesthetic), na.rm = TRUE),
    
    # 生态系统服务综合指数 (加权平均)
    ES_Composite = (Provisioning * 0.25 + Regulating * 0.35 + Supporting * 0.25 + Cultural * 0.15)
  )

cat("Ecosystem services calculated\n")

# 输出各指标的统计信息
cat("\n【Microbial Resource 组成】\n")
cat("Bacteria权重: 0.4\n")
cat("Fungi权重: 0.3\n")
cat("Protist权重: 0.3\n")
cat("\nMicrobial Resource 范围: [", 
    round(min(es_results$Microbial_Resource, na.rm = TRUE), 1), ", ",
    round(max(es_results$Microbial_Resource, na.rm = TRUE), 1), "]\n")

cat("\n【Biodiversity Maintenance】\n")
cat("基于 Multidiversity (细菌、真菌、原生生物、后生动物综合)\n")
cat("Biodiversity Maintenance 范围: [",
    round(min(es_results$Biodiversity_Maintenance, na.rm = TRUE), 1), ", ",
    round(max(es_results$Biodiversity_Maintenance, na.rm = TRUE), 1), "]\n")

# 检查两个指标的相关性
cor_test <- cor.test(es_results$Microbial_Resource, es_results$Biodiversity_Maintenance)
cat("\n【Microbial Resource vs Biodiversity Maintenance】\n")
cat("相关性 r =", round(cor_test$estimate, 3), "\n")
cat("p值 =", format.pval(cor_test$p.value, digits = 3), "\n")

# ============================================================================
# Part 12: Generate significance tables (Table 4-6)
# ============================================================================

cat("\nGenerating significance tables...\n")

# Function to perform ANOVA and Tukey HSD and return formatted results
get_significance_table <- function(data, var_name) {
  formula <- as.formula(paste(var_name, "~ Park_Type"))
  aov_result <- aov(formula, data = data)
  tukey <- TukeyHSD(aov_result)
  tukey_df <- as.data.frame(tukey[[1]])
  tukey_df$Comparison <- rownames(tukey_df)
  
  result <- tukey_df %>%
    mutate(
      Variable = var_name,
      Difference = round(diff, 3),
      `p-value` = format.pval(`p adj`, digits = 3, eps = 0.001),
      Significance = case_when(
        `p adj` < 0.001 ~ "***",
        `p adj` < 0.01 ~ "**",
        `p adj` < 0.05 ~ "*",
        `p adj` < 0.1 ~ ".",
        TRUE ~ "ns"
      )
    ) %>%
    select(Variable, Comparison, Difference, `p-value`, Significance)
  
  return(result)
}

# List of all ES variables
es_vars <- c("Soil_Fertility", "Microbial_Resource", "Habitat_Provision",
             "Carbon_Storage", "N_Cycling", "Soil_Structure",
             "Nutrient_Cycling", "FoodWeb_Complexity", "Biodiversity_Maintenance",
             "Network_Stability", "Landscape_Aesthetic",
             "Provisioning", "Regulating", "Supporting", "Cultural", "ES_Composite")

# Generate significance table for all ES variables (Table 4)
sig_table_es <- data.frame()
for(var in es_vars) {
  sig_table_es <- bind_rows(sig_table_es, get_significance_table(es_results, var))
}

write.csv(sig_table_es, 
          file.path(table_path, "Table_4_Significance_ES.csv"),
          row.names = FALSE)
cat("Table 4 (ES significance) saved\n")

# Generate significance table for Health Index (Table 5)
sig_table_health <- get_significance_table(park_level_data, "Health_Index")
write.csv(sig_table_health, 
          file.path(table_path, "Table_5_Significance_Health.csv"),
          row.names = FALSE)
cat("Table 5 (Health significance) saved\n")

# Summary of significant differences (Table 6)
sig_summary <- sig_table_es %>%
  filter(Significance %in% c("*", "**", "***")) %>%
  group_by(Variable) %>%
  summarise(
    Significant_Comparisons = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(Significant_Comparisons))

write.csv(sig_summary, 
          file.path(table_path, "Table_6_Significance_Summary.csv"),
          row.names = FALSE)
cat("Table 6 (Significance summary) saved\n")

# ============================================================================
# Part 13: Generate main data tables (Table 1-3)
# ============================================================================

cat("\nGenerating main data tables...\n")

# Table 1: Park level ecosystem services
table_1 <- es_results %>%
  select(Park_ID, Park_Type, n_samples,
         Soil_Fertility, Microbial_Resource, Habitat_Provision,
         Carbon_Storage, N_Cycling, Soil_Structure,
         Nutrient_Cycling, FoodWeb_Complexity, Biodiversity_Maintenance,
         Network_Stability, Landscape_Aesthetic,
         Provisioning, Regulating, Supporting, Cultural, ES_Composite)

write.csv(table_1, 
          file.path(table_path, "Table_1_Ecosystem_Services_Park_Level.csv"),
          row.names = FALSE)
cat("Table 1 saved\n")

# Table 2: Summary statistics by park type
table_2 <- es_results %>%
  group_by(Park_Type) %>%
  summarise(
    n = n(),
    
    # Provisioning Services
    Soil_Fertility = paste0(round(mean(Soil_Fertility, na.rm = TRUE), 1), 
                            " ± ", round(sd(Soil_Fertility, na.rm = TRUE)/sqrt(n()), 1)),
    Microbial_Resource = paste0(round(mean(Microbial_Resource, na.rm = TRUE), 1), 
                                " ± ", round(sd(Microbial_Resource, na.rm = TRUE)/sqrt(n()), 1)),
    Habitat_Provision = paste0(round(mean(Habitat_Provision, na.rm = TRUE), 1), 
                               " ± ", round(sd(Habitat_Provision, na.rm = TRUE)/sqrt(n()), 1)),
    
    # Regulating Services
    Carbon_Storage = paste0(round(mean(Carbon_Storage, na.rm = TRUE), 1), 
                            " ± ", round(sd(Carbon_Storage, na.rm = TRUE)/sqrt(n()), 1)),
    N_Cycling = paste0(round(mean(N_Cycling, na.rm = TRUE), 1), 
                       " ± ", round(sd(N_Cycling, na.rm = TRUE)/sqrt(n()), 1)),
    Soil_Structure = paste0(round(mean(Soil_Structure, na.rm = TRUE), 1), 
                            " ± ", round(sd(Soil_Structure, na.rm = TRUE)/sqrt(n()), 1)),
    
    # Supporting Services
    Nutrient_Cycling = paste0(round(mean(Nutrient_Cycling, na.rm = TRUE), 1), 
                              " ± ", round(sd(Nutrient_Cycling, na.rm = TRUE)/sqrt(n()), 1)),
    FoodWeb_Complexity = paste0(round(mean(FoodWeb_Complexity, na.rm = TRUE), 1), 
                                " ± ", round(sd(FoodWeb_Complexity, na.rm = TRUE)/sqrt(n()), 1)),
    Biodiversity_Maintenance = paste0(round(mean(Biodiversity_Maintenance, na.rm = TRUE), 1), 
                                      " ± ", round(sd(Biodiversity_Maintenance, na.rm = TRUE)/sqrt(n()), 1)),
    
    # Cultural Services
    Network_Stability = paste0(round(mean(Network_Stability, na.rm = TRUE), 1), 
                               " ± ", round(sd(Network_Stability, na.rm = TRUE)/sqrt(n()), 1)),
    Landscape_Aesthetic = paste0(round(mean(Landscape_Aesthetic, na.rm = TRUE), 1), 
                                 " ± ", round(sd(Landscape_Aesthetic, na.rm = TRUE)/sqrt(n()), 1)),
    
    # Composite Indices
    Provisioning = paste0(round(mean(Provisioning, na.rm = TRUE), 1), 
                          " ± ", round(sd(Provisioning, na.rm = TRUE)/sqrt(n()), 1)),
    Regulating = paste0(round(mean(Regulating, na.rm = TRUE), 1), 
                        " ± ", round(sd(Regulating, na.rm = TRUE)/sqrt(n()), 1)),
    Supporting = paste0(round(mean(Supporting, na.rm = TRUE), 1), 
                        " ± ", round(sd(Supporting, na.rm = TRUE)/sqrt(n()), 1)),
    Cultural = paste0(round(mean(Cultural, na.rm = TRUE), 1), 
                      " ± ", round(sd(Cultural, na.rm = TRUE)/sqrt(n()), 1)),
    ES_Composite = paste0(round(mean(ES_Composite, na.rm = TRUE), 1), 
                          " ± ", round(sd(ES_Composite, na.rm = TRUE)/sqrt(n()), 1))
  )

write.csv(table_2, 
          file.path(table_path, "Table_2_Ecosystem_Services_by_Park_Type.csv"),
          row.names = FALSE)
cat("Table 2 saved\n")

# Table 3: Health Index data
table_3 <- park_level_data %>%
  select(Park_ID, Park_Type, n_samples,
         Total_Bacteria_Richness, Pathogen_Richness, Pathogen_Relative_Richness,
         Health_Index, Health_Level, Risk_Level)

write.csv(table_3, 
          file.path(table_path, "Table_3_Health_Index_Detailed.csv"),
          row.names = FALSE)
cat("Table 3 saved\n")

# Table S4: Site level functional groups
table_s4 <- site_data %>%
  select(Sample_ID, Park_ID, Park_Type, 
         Bacteria_Chao1, Fungi_Chao1, Protist_Chao1, Metazoa_Chao1, Multidiversity,
         N_Cycling_Richness, N_Cycling_Abundance,
         Pathogen_Richness, Pathogen_Abundance,
         Total_Bacteria_Richness, Total_Bacteria_Abundance,
         pH, SOM, TN, Clay, Silt, logArea, PAR,
         Connectance, Modularity, Nestedness, Robustness, Cohesion)

write.csv(table_s4, 
          file.path(table_path, "Table_S4_Site_Level_Functional_Groups.csv"),
          row.names = FALSE)
cat("Table S4 saved\n")

# Table S5: Health Index by park type
health_by_park <- park_level_data %>%
  group_by(Park_Type) %>%
  summarise(
    n = n(),
    Health_Index_mean = round(mean(Health_Index, na.rm = TRUE), 3),
    Health_Index_se = round(sd(Health_Index, na.rm = TRUE) / sqrt(n()), 3),
    Pathogen_Relative_Richness_mean = round(mean(Pathogen_Relative_Richness, na.rm = TRUE), 4),
    Pathogen_Relative_Richness_se = round(sd(Pathogen_Relative_Richness, na.rm = TRUE) / sqrt(n()), 4),
    .groups = "drop"
  )

write.csv(health_by_park, 
          file.path(table_path, "Table_S5_Health_Index_by_Park_Type.csv"),
          row.names = FALSE)
cat("Table S5 saved\n")

# ============================================================================
# Part 14: Generate bar plots with significance (Figure 1-6)
# ============================================================================

cat("\nGenerating bar plots with significance (Figures 1-6)...\n")

# Color scheme
park_colors <- c(
  "EG1" = "#3F6F76",
  "G11" = "#69B7CE", 
  "G12" = "#C65840", 
  "G13" = "#F4CE4B", 
  "G14" = "#62496F"
)

# Theme settings
theme_set(theme_bw() + 
            theme(panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(),
                  strip.background = element_rect(fill = "grey90"),
                  legend.position = "none",
                  axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
                  axis.title = element_text(size = 12),
                  plot.title = element_text(hjust = 0.5, size = 14, face = "bold")))

# Get actual park types
actual_types <- unique(es_results$Park_Type)
used_colors <- park_colors[names(park_colors) %in% actual_types]

# Function to add significance bars
add_significance_bars <- function(p, data, x_var, y_var) {
  # Perform ANOVA and Tukey HSD
  formula <- as.formula(paste(y_var, "~", x_var))
  aov_result <- aov(formula, data = data)
  tukey <- TukeyHSD(aov_result)
  tukey_df <- as.data.frame(tukey[[1]])
  tukey_df$comparison <- rownames(tukey_df)
  
  # Get data range
  y_max <- max(data[[y_var]], na.rm = TRUE)
  y_range <- diff(range(data[[y_var]], na.rm = TRUE))
  
  # Get park types
  park_types <- unique(data[[x_var]])
  n_types <- length(park_types)
  
  # X positions
  x_positions <- 1:n_types
  names(x_positions) <- park_types
  
  # Create significance data
  sig_data <- data.frame()
  sig_count <- 0
  
  for(i in 1:(n_types-1)) {
    for(j in (i+1):n_types) {
      type1 <- park_types[i]
      type2 <- park_types[j]
      comp_name <- paste0(type2, "-", type1)
      
      if(comp_name %in% rownames(tukey_df)) {
        p_value <- tukey_df[comp_name, "p adj"]
        
        sig_symbol <- ifelse(p_value < 0.001, "***",
                             ifelse(p_value < 0.01, "**",
                                    ifelse(p_value < 0.05, "*", "")))
        
        if(sig_symbol != "") {
          sig_count <- sig_count + 1
          y_pos <- y_max + y_range * (0.1 + 0.08 * sig_count)
          
          sig_data <- rbind(sig_data, data.frame(
            x1 = x_positions[type1],
            x2 = x_positions[type2],
            y_pos = y_pos,
            label = sig_symbol
          ))
        }
      }
    }
  }
  
  # Add significance annotations
  if(nrow(sig_data) > 0) {
    new_y_max <- max(y_max + y_range * 0.1 * (sig_count + 1), 
                     max(sig_data$y_pos) + y_range * 0.05)
    
    p <- p + 
      geom_segment(data = sig_data,
                   aes(x = x1, xend = x2, y = y_pos, yend = y_pos),
                   inherit.aes = FALSE, linewidth = 0.5) +
      geom_text(data = sig_data,
                aes(x = (x1 + x2)/2, y = y_pos + y_range * 0.02, label = label),
                inherit.aes = FALSE, size = 5) +
      ylim(NA, new_y_max)
  }
  
  return(p)
}

# Calculate summary statistics for plotting
get_summary <- function(data, var) {
  data %>%
    group_by(Park_Type) %>%
    summarise(
      mean = mean(!!sym(var), na.rm = TRUE),
      se = sd(!!sym(var), na.rm = TRUE)/sqrt(n()),
      .groups = "drop"
    )
}

# Figure 1: Provisioning Services
cat("Generating Figure 1: Provisioning Services...\n")

p1a <- ggplot(get_summary(es_results, "Soil_Fertility"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Soil Fertility", x = "", y = "Index Value")

p1a <- add_significance_bars(p1a, es_results, "Park_Type", "Soil_Fertility")

p1b <- ggplot(get_summary(es_results, "Microbial_Resource"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Microbial Resource", x = "", y = "Index Value")

p1b <- add_significance_bars(p1b, es_results, "Park_Type", "Microbial_Resource")

p1c <- ggplot(get_summary(es_results, "Habitat_Provision"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Habitat Provision", x = "", y = "Index Value")

p1c <- add_significance_bars(p1c, es_results, "Park_Type", "Habitat_Provision")

figure1 <- wrap_plots(p1a, p1b, p1c, ncol = 3) +
  plot_annotation(title = "Figure 1. Provisioning Services",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))

ggsave(file.path(fig_path, "Figure_1_Provisioning_Services.pdf"), 
       figure1, width = 14, height = 6)
cat("Figure 1 saved\n")

# Figure 2: Regulating Services
cat("Generating Figure 2: Regulating Services...\n")

p2a <- ggplot(get_summary(es_results, "Carbon_Storage"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Carbon Storage", x = "", y = "Index Value")

p2a <- add_significance_bars(p2a, es_results, "Park_Type", "Carbon_Storage")

p2b <- ggplot(get_summary(es_results, "N_Cycling"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "N Cycling", x = "", y = "Index Value")

p2b <- add_significance_bars(p2b, es_results, "Park_Type", "N_Cycling")

p2c <- ggplot(get_summary(es_results, "Soil_Structure"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Soil Structure", x = "", y = "Index Value")

p2c <- add_significance_bars(p2c, es_results, "Park_Type", "Soil_Structure")

figure2 <- wrap_plots(p2a, p2b, p2c, ncol = 3) +
  plot_annotation(title = "Figure 2. Regulating Services",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))

ggsave(file.path(fig_path, "Figure_2_Regulating_Services.pdf"), 
       figure2, width = 14, height = 6)
cat("Figure 2 saved\n")

# Figure 3: Supporting Services
cat("Generating Figure 3: Supporting Services...\n")

p3a <- ggplot(get_summary(es_results, "Nutrient_Cycling"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Nutrient Cycling", x = "", y = "Index Value")

p3a <- add_significance_bars(p3a, es_results, "Park_Type", "Nutrient_Cycling")

p3b <- ggplot(get_summary(es_results, "FoodWeb_Complexity"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Food Web Complexity", x = "", y = "Index Value")

p3b <- add_significance_bars(p3b, es_results, "Park_Type", "FoodWeb_Complexity")

p3c <- ggplot(get_summary(es_results, "Biodiversity_Maintenance"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Biodiversity Maintenance", x = "", y = "Index Value")

p3c <- add_significance_bars(p3c, es_results, "Park_Type", "Biodiversity_Maintenance")

figure3 <- wrap_plots(p3a, p3b, p3c, ncol = 3) +
  plot_annotation(title = "Figure 3. Supporting Services",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))

ggsave(file.path(fig_path, "Figure_3_Supporting_Services.pdf"), 
       figure3, width = 14, height = 6)
cat("Figure 3 saved\n")

# Figure 4: Cultural Services
cat("Generating Figure 4: Cultural Services...\n")

p4a <- ggplot(get_summary(es_results, "Network_Stability"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Network Stability", x = "", y = "Index Value")

p4a <- add_significance_bars(p4a, es_results, "Park_Type", "Network_Stability")

p4b <- ggplot(get_summary(es_results, "Landscape_Aesthetic"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Landscape Aesthetic", x = "", y = "Index Value")

p4b <- add_significance_bars(p4b, es_results, "Park_Type", "Landscape_Aesthetic")

figure4 <- wrap_plots(p4a, p4b, ncol = 2) +
  plot_annotation(title = "Figure 4. Cultural Services",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))

ggsave(file.path(fig_path, "Figure_4_Cultural_Services.pdf"), 
       figure4, width = 10, height = 6)
cat("Figure 4 saved\n")

# Figure 5: Composite Indices
cat("Generating Figure 5: Composite Indices...\n")

p5a <- ggplot(get_summary(es_results, "Provisioning"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Provisioning", x = "", y = "Index Value")

p5a <- add_significance_bars(p5a, es_results, "Park_Type", "Provisioning")

p5b <- ggplot(get_summary(es_results, "Regulating"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Regulating", x = "", y = "Index Value")

p5b <- add_significance_bars(p5b, es_results, "Park_Type", "Regulating")

p5c <- ggplot(get_summary(es_results, "Supporting"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Supporting", x = "", y = "Index Value")

p5c <- add_significance_bars(p5c, es_results, "Park_Type", "Supporting")

p5d <- ggplot(get_summary(es_results, "Cultural"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Cultural", x = "", y = "Index Value")

p5d <- add_significance_bars(p5d, es_results, "Park_Type", "Cultural")

p5e <- ggplot(get_summary(es_results, "ES_Composite"), 
              aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "ES Composite", x = "", y = "Index Value")

p5e <- add_significance_bars(p5e, es_results, "Park_Type", "ES_Composite")

figure5 <- wrap_plots(p5a, p5b, p5c, p5d, p5e, ncol = 3) +
  plot_annotation(title = "Figure 5. Ecosystem Service Composite Indices",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold")))

ggsave(file.path(fig_path, "Figure_5_Composite_Indices.pdf"), 
       figure5, width = 16, height = 10)
cat("Figure 5 saved\n")

# Figure 6: Health Index
cat("Generating Figure 6: Health Index...\n")

summary_health <- park_level_data %>%
  group_by(Park_Type) %>%
  summarise(
    mean = mean(Health_Index, na.rm = TRUE),
    se = sd(Health_Index, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

p6 <- ggplot(summary_health, aes(x = Park_Type, y = mean, fill = Park_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  scale_fill_manual(values = used_colors) +
  labs(title = "Figure 6. Ecosystem Health Index",
       x = "Park Type", y = "Health Index (0-1)")

# Add significance bars
p6 <- add_significance_bars(p6, park_level_data, "Park_Type", "Health_Index")

ggsave(file.path(fig_path, "Figure_6_Health_Index.pdf"), p6, width = 8, height = 6)
cat("Figure 6 saved\n")

# ============================================================================
# Part 15: CORRELATION ANALYSIS WITH REGRESSION EQUATIONS (Figure 7-9)
# ============================================================================

cat("\n\n========================================================\n")
cat("PART 15: CORRELATION ANALYSIS WITH REGRESSION EQUATIONS\n")
cat("========================================================\n")

# Define total indicators
total_indicators <- c("Provisioning", "Regulating", "Supporting", "Cultural", "ES_Composite")

# Calculate correlations and regressions for total indicators
total_correlation <- data.frame()
total_regression <- data.frame()

for(var in total_indicators) {
  # Pearson correlation
  cor_test <- cor.test(es_results[[var]], es_results$Health_Index, 
                       method = "pearson", use = "complete.obs")
  
  # Linear regression
  lm_model <- lm(Health_Index ~ get(var), data = es_results)
  lm_summary <- summary(lm_model)
  
  # Extract coefficients
  intercept <- coef(lm_model)[1]
  beta <- coef(lm_model)[2]  # β is the slope
  beta_p <- lm_summary$coefficients[2, 4]
  beta_se <- lm_summary$coefficients[2, 2]
  r_squared <- lm_summary$r.squared
  
  total_correlation <- rbind(total_correlation, data.frame(
    Service_Type = var,
    Correlation = round(cor_test$estimate, 3),
    P_value = cor_test$p.value,
    P_value_formatted = format.pval(cor_test$p.value, digits = 3, eps = 0.001),
    Significance = case_when(
      cor_test$p.value < 0.001 ~ "***",
      cor_test$p.value < 0.01 ~ "**",
      cor_test$p.value < 0.05 ~ "*",
      cor_test$p.value < 0.1 ~ ".",
      TRUE ~ "ns"
    ),
    N = sum(complete.cases(es_results[[var]], es_results$Health_Index))
  ))
  
  # Store regression results with β
  total_regression <- rbind(total_regression, data.frame(
    Service_Type = var,
    Intercept = round(intercept, 4),
    Beta = round(beta, 4),  # β is the slope
    Beta_SE = round(beta_se, 4),
    Beta_p = format.pval(beta_p, digits = 3, eps = 0.001),
    Beta_sig = case_when(
      beta_p < 0.001 ~ "***",
      beta_p < 0.01 ~ "**",
      beta_p < 0.05 ~ "*",
      beta_p < 0.1 ~ ".",
      TRUE ~ "ns"
    ),
    R_squared = round(r_squared, 4),
    Equation = paste0("Health = ", round(intercept, 2), 
                      ifelse(beta >= 0, " + ", " - "),
                      abs(round(beta, 2)), " * ", var)
  ))
}

# Sort by absolute correlation strength
total_correlation <- total_correlation %>%
  arrange(desc(abs(Correlation)))

# Save total correlation results (Table 7)
write.csv(total_correlation, 
          file.path(correlation_path, "Table_7_Total_Indicators_Correlation.csv"),
          row.names = FALSE)
cat("Table 7 (Total Indicators Correlation) saved\n")

# Save total regression results (Table 7 Regression)
write.csv(total_regression, 
          file.path(correlation_path, "Table_7_Total_Indicators_Regression.csv"),
          row.names = FALSE)
cat("Table 7 (Total Indicators Regression) saved\n")

# Print regression equations
cat("\n【Total Indicators Regression Equations】\n")
for(i in 1:nrow(total_regression)) {
  cat(sprintf("  %s: %s (R² = %.3f, β p %s)\n", 
              total_regression$Service_Type[i],
              total_regression$Equation[i],
              total_regression$R_squared[i],
              total_regression$Beta_p[i]))
}

# Identify significant total indicators (p < 0.1)
significant_totals <- total_correlation %>%
  filter(P_value < 0.1) %>%
  pull(Service_Type)

cat("\nSignificant total indicators (p < 0.1):\n")
if(length(significant_totals) > 0) {
  cat(paste(significant_totals, collapse = ", "), "\n")
} else {
  # If none significant at p<0.1, use top 2 with lowest p-values
  significant_totals <- total_correlation %>%
    arrange(P_value) %>%
    slice(1:min(2, n())) %>%
    pull(Service_Type)
  cat("\nUsing top indicators with lowest p-values:\n")
  cat(paste(significant_totals, collapse = ", "), "\n")
}

# Define components for each service type
service_components <- list(
  "Provisioning" = c("Soil_Fertility", "Microbial_Resource", "Habitat_Provision"),
  "Regulating" = c("Carbon_Storage", "N_Cycling", "Soil_Structure"),
  "Supporting" = c("Nutrient_Cycling", "FoodWeb_Complexity", "Biodiversity_Maintenance"),
  "Cultural" = c("Network_Stability", "Landscape_Aesthetic"),
  "ES_Composite" = c("Provisioning", "Regulating", "Supporting", "Cultural")
)

# Calculate correlations and regressions for all component indicators
all_components_correlation <- data.frame()
all_components_regression <- data.frame()

for(total_var in significant_totals) {
  
  # Get components for this total indicator
  components <- service_components[[total_var]]
  
  if(is.null(components)) next
  
  cat("\n", total_var, "components:\n")
  
  # Calculate correlation for each component
  for(comp_var in components) {
    
    if(!comp_var %in% colnames(es_results)) next
    
    # Pearson correlation
    cor_test <- cor.test(es_results[[comp_var]], es_results$Health_Index, 
                         method = "pearson", use = "complete.obs")
    
    # Linear regression
    lm_model <- lm(Health_Index ~ get(comp_var), data = es_results)
    lm_summary <- summary(lm_model)
    
    # Extract coefficients
    intercept <- coef(lm_model)[1]
    beta <- coef(lm_model)[2]  # β is the slope
    beta_p <- lm_summary$coefficients[2, 4]
    beta_se <- lm_summary$coefficients[2, 2]
    r_squared <- lm_summary$r.squared
    
    all_components_correlation <- rbind(all_components_correlation, data.frame(
      Total_Service = total_var,
      Component = comp_var,
      Correlation = round(cor_test$estimate, 3),
      P_value = cor_test$p.value,
      P_value_formatted = format.pval(cor_test$p.value, digits = 3, eps = 0.001),
      Significance = case_when(
        cor_test$p.value < 0.001 ~ "***",
        cor_test$p.value < 0.01 ~ "**",
        cor_test$p.value < 0.05 ~ "*",
        cor_test$p.value < 0.1 ~ ".",
        TRUE ~ "ns"
      ),
      N = sum(complete.cases(es_results[[comp_var]], es_results$Health_Index))
    ))
    
    # Store regression results with β
    all_components_regression <- rbind(all_components_regression, data.frame(
      Total_Service = total_var,
      Component = comp_var,
      Intercept = round(intercept, 4),
      Beta = round(beta, 4),  # β is the slope
      Beta_SE = round(beta_se, 4),
      Beta_p = format.pval(beta_p, digits = 3, eps = 0.001),
      Beta_sig = case_when(
        beta_p < 0.001 ~ "***",
        beta_p < 0.01 ~ "**",
        beta_p < 0.05 ~ "*",
        beta_p < 0.1 ~ ".",
        TRUE ~ "ns"
      ),
      R_squared = round(r_squared, 4),
      Equation = paste0("Health = ", round(intercept, 2), 
                        ifelse(beta >= 0, " + ", " - "),
                        abs(round(beta, 2)), " * ", comp_var)
    ))
    
    # Print significant regression equations
    if(beta_p < 0.1) {
      cat(sprintf("  %s: %s (R² = %.3f, β p %s)\n", 
                  comp_var,
                  paste0("Health = ", round(intercept, 2), 
                         ifelse(beta >= 0, " + ", " - "),
                         abs(round(beta, 2)), " * ", comp_var),
                  r_squared,
                  ifelse(beta_p < 0.001, "<0.001", 
                         ifelse(beta_p < 0.01, "<0.01",
                                ifelse(beta_p < 0.05, "<0.05",
                                       round(beta_p, 3))))))
    }
  }
}

# Save all component correlations (Table 8)
write.csv(all_components_correlation, 
          file.path(correlation_path, "Table_8_All_Components_Correlation.csv"),
          row.names = FALSE)
cat("\nTable 8 (All Components Correlation) saved\n")

# Save all component regressions (Table 8 Regression)
write.csv(all_components_regression, 
          file.path(correlation_path, "Table_8_All_Components_Regression.csv"),
          row.names = FALSE)
cat("Table 8 (All Components Regression) saved\n")

# Extract key components (p < 0.1)
key_components <- all_components_correlation %>%
  filter(P_value < 0.1) %>%
  arrange(Total_Service, desc(abs(Correlation)))

# Extract key regressions
key_regressions <- all_components_regression %>%
  filter(Component %in% key_components$Component)

# Save key components (Table 9)
if(nrow(key_components) > 0) {
  write.csv(key_components, 
            file.path(correlation_path, "Table_9_Key_Components.csv"),
            row.names = FALSE)
  
  # Save key regressions (Table 9 Regression)
  write.csv(key_regressions, 
            file.path(correlation_path, "Table_9_Key_Components_Regression.csv"),
            row.names = FALSE)
  cat("Table 9 (Key Components Regression) saved\n")
  
  # Print key regression equations
  cat("\n【Key Components Regression Equations】\n")
  for(i in 1:nrow(key_regressions)) {
    cat(sprintf("  %s (%s): %s (R² = %.3f, β %s)\n", 
                key_regressions$Component[i],
                key_regressions$Total_Service[i],
                key_regressions$Equation[i],
                key_regressions$R_squared[i],
                key_regressions$Beta_sig[i]))
  }
  
} else {
  # If none significant, use top 5 with lowest p-values
  key_components <- all_components_correlation %>%
    arrange(P_value) %>%
    slice(1:min(5, n())) %>%
    mutate(Note = "Top 5 by p-value")
  
  key_regressions <- all_components_regression %>%
    filter(Component %in% key_components$Component)
  
  write.csv(key_components, 
            file.path(correlation_path, "Table_9_Top_Components.csv"),
            row.names = FALSE)
  
  write.csv(key_regressions, 
            file.path(correlation_path, "Table_9_Top_Components_Regression.csv"),
            row.names = FALSE)
  cat("Table 9 (Top Components Regression) saved\n")
  
  # Print top 5 regression equations
  cat("\n【Top 5 Components Regression Equations】\n")
  for(i in 1:nrow(key_regressions)) {
    cat(sprintf("  %s (%s): %s (R² = %.3f, β p %s)\n", 
                key_regressions$Component[i],
                key_regressions$Total_Service[i],
                key_regressions$Equation[i],
                key_regressions$R_squared[i],
                key_regressions$Beta_p[i]))
  }
}
cat("Table 9 (Key Components) saved\n")

# Theme for scatter plots
scatter_theme <- theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.2),
    plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "gray30"),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    legend.position = "bottom",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    strip.background = element_rect(fill = "gray90"),
    strip.text = element_text(size = 9, face = "bold")
  )

# ----------------------------------------------------------------------------
# Figure 7: Scatter plots for total indicators
# ----------------------------------------------------------------------------

cat("\nGenerating Figure 7: Total indicators scatter plots...\n")

total_plots <- list()

for(var in total_indicators) {
  
  # Get correlation info
  cor_info <- total_correlation %>% filter(Service_Type == var)
  reg_info <- total_regression %>% filter(Service_Type == var)
  
  # Create scatter plot
  p <- ggplot(es_results, aes(x = !!sym(var), y = Health_Index)) +
    geom_point(aes(color = Park_Type), size = 3, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, color = "black", alpha = 0.2, linewidth = 0.8) +
    scale_color_manual(values = used_colors) +
    labs(
      title = var,
      subtitle = sprintf("r = %.3f %s | β = %.3f %s", 
                         cor_info$Correlation, 
                         cor_info$Significance,
                         reg_info$Beta,
                         reg_info$Beta_sig),
      x = var,
      y = "Health Index",
      color = "Park Type"
    ) +
    scatter_theme +
    theme(legend.position = "none") +
    annotate("text", x = Inf, y = -Inf, 
             label = reg_info$Equation, 
             hjust = 1.1, vjust = -0.5, 
             size = 3, color = "gray30")
  
  total_plots[[var]] <- p
}

# Combine total indicator plots
if(length(total_plots) > 0) {
  n_col <- min(3, length(total_plots))
  n_row <- ceiling(length(total_plots) / n_col)
  
  figure7 <- wrap_plots(total_plots, ncol = n_col) +
    plot_annotation(
      title = "Figure 7: Total Ecosystem Service Indicators vs Health Index",
      theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
    ) +
    plot_layout(guides = "collect") & 
    theme(legend.position = "bottom")
  
  ggsave(file.path(correlation_path, "Figure_7_Total_Indicators_Scatter.pdf"),
         figure7, width = n_col * 5, height = n_row * 4)
  cat("  Figure 7 saved\n")
}

# ----------------------------------------------------------------------------
# Figure 8: Scatter plots for key components (p < 0.1)
# ----------------------------------------------------------------------------

cat("\nGenerating Figure 8: Key components scatter plots...\n")

if(nrow(key_components) > 0) {
  
  component_plots <- list()
  
  for(i in 1:nrow(key_components)) {
    
    comp_var <- key_components$Component[i]
    total_var <- key_components$Total_Service[i]
    cor_val <- key_components$Correlation[i]
    sig <- key_components$Significance[i]
    
    # Get regression info
    reg_info <- key_regressions %>% filter(Component == comp_var)
    
    # Create scatter plot
    p <- ggplot(es_results, aes(x = !!sym(comp_var), y = Health_Index)) +
      geom_point(aes(color = Park_Type), size = 3, alpha = 0.7) +
      geom_smooth(method = "lm", se = TRUE, color = "black", alpha = 0.2, linewidth = 0.8) +
      scale_color_manual(values = used_colors) +
      labs(
        title = comp_var,
        subtitle = sprintf("%s | r = %.3f %s | β = %.3f %s", 
                           total_var, cor_val, sig,
                           reg_info$Beta, reg_info$Beta_sig),
        x = comp_var,
        y = "Health Index",
        color = "Park Type"
      ) +
      scatter_theme +
      theme(legend.position = "none") +
      annotate("text", x = Inf, y = -Inf, 
               label = reg_info$Equation, 
               hjust = 1.1, vjust = -0.5, 
               size = 2.8, color = "gray30")
    
    component_plots[[comp_var]] <- p
  }
  
  # Combine component plots
  if(length(component_plots) > 0) {
    n_col <- min(3, length(component_plots))
    n_row <- ceiling(length(component_plots) / n_col)
    
    figure8 <- wrap_plots(component_plots, ncol = n_col) +
      plot_annotation(
        title = "Figure 8: Key Ecosystem Service Components vs Health Index",
        subtitle = "Components with p < 0.1",
        theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
                      plot.subtitle = element_text(hjust = 0.5, size = 11))
      ) +
      plot_layout(guides = "collect") & 
      theme(legend.position = "bottom")
    
    ggsave(file.path(correlation_path, "Figure_8_Key_Components_Scatter.pdf"),
           figure8, width = n_col * 5, height = n_row * 4)
    cat("  Figure 8 saved\n")
  }
}

# ----------------------------------------------------------------------------
# Figure 9: All components for each significant total indicator
# ----------------------------------------------------------------------------

cat("\nGenerating Figure 9: All components by service type...\n")

for(total_var in significant_totals) {
  
  components <- service_components[[total_var]]
  components <- components[components %in% colnames(es_results)]
  
  if(length(components) == 0) next
  
  # Create plots for all components of this service type
  all_comp_plots <- list()
  
  for(comp_var in components) {
    
    # Get correlation and regression info
    cor_info <- all_components_correlation %>%
      filter(Component == comp_var, Total_Service == total_var)
    
    reg_info <- all_components_regression %>%
      filter(Component == comp_var, Total_Service == total_var)
    
    if(nrow(cor_info) == 0 || nrow(reg_info) == 0) next
    
    p <- ggplot(es_results, aes(x = !!sym(comp_var), y = Health_Index)) +
      geom_point(aes(color = Park_Type), size = 2.5, alpha = 0.7) +
      geom_smooth(method = "lm", se = TRUE, color = "black", alpha = 0.2, linewidth = 0.5) +
      scale_color_manual(values = used_colors) +
      labs(
        title = comp_var,
        subtitle = sprintf("r = %.3f %s | β = %.3f %s", 
                           cor_info$Correlation, 
                           cor_info$Significance,
                           reg_info$Beta,
                           reg_info$Beta_sig),
        x = comp_var,
        y = "Health Index"
      ) +
      scatter_theme +
      theme(legend.position = "none",
            axis.title.y = element_text(size = 8),
            axis.title.x = element_text(size = 8)) +
      annotate("text", x = Inf, y = -Inf, 
               label = reg_info$Equation, 
               hjust = 1.1, vjust = -0.5, 
               size = 2.5, color = "gray30")
    
    all_comp_plots[[comp_var]] <- p
  }
  
  if(length(all_comp_plots) > 0) {
    n_col <- min(3, length(all_comp_plots))
    n_row <- ceiling(length(all_comp_plots) / n_col)
    
    figure9 <- wrap_plots(all_comp_plots, ncol = n_col) +
      plot_annotation(
        title = paste("Figure 9:", total_var, "Components vs Health Index"),
        theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
      ) +
      plot_layout(guides = "collect") & 
      theme(legend.position = "bottom")
    
    ggsave(file.path(correlation_path, paste0("Figure_9_", total_var, "_Components.pdf")),
           figure9, width = n_col * 4, height = n_row * 3.5)
    cat("  Figure 9 -", total_var, "saved\n")
  }
}

# ============================================================================
# Part 16: Generate final report
# ============================================================================

cat("\nGenerating final report...\n")

sink(file.path(output_path, "Analysis_Report.txt"))
cat("========================================================\n")
cat("ECOSYSTEM SERVICES ANALYSIS REPORT\n")
cat("========================================================\n\n")
cat("Analysis Date:", date(), "\n\n")

cat("DATA SUMMARY\n")
cat("--------------------------------------------------------\n")
cat("Total samples:", nrow(site_data), "\n")
cat("Total parks:", nrow(park_level_data), "\n")
cat("Park types:", paste(unique(park_level_data$Park_Type), collapse = ", "), "\n\n")

cat("NITROGEN CYCLING BACTERIA\n")
cat("--------------------------------------------------------\n")
cat("Total N-cycling ASVs:", nrow(bacteria_n_cycling), "\n")
cat("Top phyla:\n")
print(table_s2 %>% head(5))
cat("\nTop genera:\n")
print(table_s3 %>% head(5))
cat("\n")

cat("PATHOGENS\n")
cat("--------------------------------------------------------\n")
cat("Total pathogen ASVs:", length(pathogen_asv_ids), "\n")
cat("Mean pathogen richness:", round(mean(park_level_data$Pathogen_Richness, na.rm = TRUE), 2), "\n")
cat("Mean pathogen relative richness:", round(mean(park_level_data$Pathogen_Relative_Richness, na.rm = TRUE), 4), "\n\n")

cat("HEALTH INDEX\n")
cat("--------------------------------------------------------\n")
cat("Health index range: [", round(min(park_level_data$Health_Index, na.rm = TRUE), 3), ", ", 
    round(max(park_level_data$Health_Index, na.rm = TRUE), 3), "]\n")
cat("Health index mean:", round(mean(park_level_data$Health_Index, na.rm = TRUE), 3), "\n\n")

cat("MICROBIAL RESOURCE vs BIODIVERSITY MAINTENANCE\n")
cat("--------------------------------------------------------\n")
cat("Correlation r =", round(cor_test$estimate, 3), "\n")
cat("p-value =", format.pval(cor_test$p.value, digits = 3), "\n\n")

cat("SIGNIFICANCE LEVELS\n")
cat("--------------------------------------------------------\n")
cat("*** : p < 0.001\n")
cat("**  : p < 0.01\n")
cat("*   : p < 0.05\n")
cat(".   : p < 0.1\n")
cat("ns  : not significant\n\n")

cat("GENERATED TABLES\n")
cat("--------------------------------------------------------\n")
cat("Main Tables:\n")
cat("  - Table_1_Ecosystem_Services_Park_Level.csv\n")
cat("  - Table_2_Ecosystem_Services_by_Park_Type.csv\n")
cat("  - Table_3_Health_Index_Detailed.csv\n")
cat("  - Table_4_Significance_ES.csv\n")
cat("  - Table_5_Significance_Health.csv\n")
cat("  - Table_6_Significance_Summary.csv\n\n")
cat("Correlation Tables:\n")
cat("  - Table_7_Total_Indicators_Correlation.csv\n")
cat("  - Table_7_Total_Indicators_Regression.csv (with β coefficients)\n")
cat("  - Table_8_All_Components_Correlation.csv\n")
cat("  - Table_8_All_Components_Regression.csv (with β coefficients)\n")
cat("  - Table_9_Key_Components.csv\n")
cat("  - Table_9_Key_Components_Regression.csv (with β coefficients)\n\n")
cat("Supplementary Tables:\n")
cat("  - Table_S1_N_Cycling_Taxonomy_Summary.csv\n")
cat("  - Table_S2_N_Cycling_By_Phylum.csv\n")
cat("  - Table_S3_N_Cycling_Top_Genera.csv\n")
cat("  - Table_S4_Site_Level_Functional_Groups.csv\n")
cat("  - Table_S5_Health_Index_by_Park_Type.csv\n\n")

cat("GENERATED FIGURES\n")
cat("--------------------------------------------------------\n")
cat("Bar Plots (by Park Type):\n")
cat("  - Figure_1_Provisioning_Services.pdf\n")
cat("  - Figure_2_Regulating_Services.pdf\n")
cat("  - Figure_3_Supporting_Services.pdf\n")
cat("  - Figure_4_Cultural_Services.pdf\n")
cat("  - Figure_5_Composite_Indices.pdf\n")
cat("  - Figure_6_Health_Index.pdf\n\n")
cat("Correlation Scatter Plots (with regression equations):\n")
cat("  - Figure_7_Total_Indicators_Scatter.pdf\n")
cat("  - Figure_8_Key_Components_Scatter.pdf\n")
cat("  - Figure_9_*_Components.pdf (by service type)\n")

sink()

cat("\n========================================================\n")
cat("ANALYSIS COMPLETE!\n")
cat("Tables saved to:", table_path, "\n")
cat("Figures saved to:", fig_path, "\n")
cat("Correlation analysis saved to:", correlation_path, "\n")
cat("Report saved to:", file.path(output_path, "Analysis_Report.txt"), "\n")
cat("========================================================\n")

# Print summary of key regression equations
cat("\n\n")
cat("========================================================\n")
cat("SUMMARY OF KEY REGRESSION EQUATIONS\n")
cat("========================================================\n")

if(exists("key_regressions") && nrow(key_regressions) > 0) {
  for(i in 1:nrow(key_regressions)) {
    cat(sprintf("\n【%s】\n", key_regressions$Component[i]))
    cat(sprintf("  Equation: %s\n", key_regressions$Equation[i]))
    cat(sprintf("  β = %.3f %s, R² = %.3f\n", 
                key_regressions$Beta[i],
                key_regressions$Beta_sig[i],
                key_regressions$R_squared[i]))
    cat(sprintf("  Interpretation: %s每增加1个单位，健康指数%s%.3f个单位\n",
                key_regressions$Component[i],
                ifelse(key_regressions$Beta[i] >= 0, "增加", "减少"),
                abs(key_regressions$Beta[i])))
  }
} else {
  cat("\nNo significant regression equations found.\n")
}

cat("\n========================================================\n")

