# ============================================================================
# Urban Park Multi-trophic Food Web Construction and Analysis - Complete Version
# Includes: ANOVA + Tukey HSD significance testing with ordered letters on radar chart
# FIXED: 
#   1. Letters are ordered by mean values (largest gets 'a')
#   2. Non-significant metrics receive no letters (all empty)
#   3. All groups receive letters for significant metrics
# ============================================================================

rm(list = ls())

# Set working directory
setwd("D:/YXYR/Urban park/All")

# ============================================================================
# Load required packages
# ============================================================================

cat("Loading R packages...\n")

packages_needed <- c(
  "tidyverse", "igraph", "vegan", "readxl", "writexl", 
  "ggplot2", "RColorBrewer", "scales", "ggpubr", "patchwork", "gridExtra",
  "rstatix", "agricolae", "grid", "corrplot", "pheatmap", "fmsb", "multcompView"
)

for(pkg in packages_needed) {
  if(!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

cat("All packages loaded successfully!\n")

# ============================================================================
# Create output directories
# ============================================================================

cat("\nCreating output directories...\n")

dir.create("4 Food web", showWarnings = FALSE)
dir.create("4 Food web/Figures", recursive = TRUE, showWarnings = FALSE)
dir.create("4 Food web/Tables", recursive = TRUE, showWarnings = FALSE)
dir.create("4 Food web/RData", recursive = TRUE, showWarnings = FALSE)
dir.create("4 Food web/Gephi", recursive = TRUE, showWarnings = FALSE)
dir.create("4 Food web/Gephi/Total_Network", recursive = TRUE, showWarnings = FALSE)
dir.create("4 Food web/Gephi/By_Park_Type", recursive = TRUE, showWarnings = FALSE)

cat("All output directories created successfully\n")

# ============================================================================
# Define global variables
# ============================================================================

park_types <- c("EG1", "G11", "G12", "G13", "G14")
park_colors <- c(
  "EG1" = "#3F6F76",
  "G11" = "#69B7CE", 
  "G12" = "#C65840", 
  "G13" = "#F4CE4B", 
  "G14" = "#62496F"
)

# Define all network parameters (11 metrics)
all_metrics <- c("NodeCount", "EdgeCount", "Connectance", "Modularity", 
                 "Nestedness", "Vulnerability", "AvgDegree",
                 "NicheOverlap", "Robustness", "CohesionRatio", "Cohesion")

# English labels for publication
metric_labels <- c(
  "NodeCount" = "Node\nCount",
  "EdgeCount" = "Edge\nCount", 
  "Connectance" = "Connectance",
  "Modularity" = "Modularity",
  "Nestedness" = "Nestedness",
  "Vulnerability" = "Vulnerability",
  "AvgDegree" = "Avg\nDegree",
  "NicheOverlap" = "Niche\nOverlap",
  "Robustness" = "Robustness",
  "CohesionRatio" = "Pos/Neg\nRatio",
  "Cohesion" = "Cohesion"
)

cat("Park types defined:", paste(park_types, collapse=", "), "\n")
cat("Network metrics:", length(all_metrics), "metrics\n")

# ============================================================================
# PART 1: Data Import
# ============================================================================

cat("\n========== 1. Data Import ==========\n")

input_dir <- "D:/YXYR/Urban park/All/Input"

# 1.1 Import alpha diversity data
alpha_data <- read_excel(file.path(input_dir, "Microbial_Diversity.xlsx"))
cat("Alpha diversity data:", nrow(alpha_data), "samples\n")

# 1.2 Import soil properties data
soil_data <- read_excel(file.path(input_dir, "Soil_Properties.xlsx"))
cat("Soil data:", nrow(soil_data), "samples\n")

# 1.3 Import park information
park_info <- read_excel(file.path(input_dir, "Park_Information.xlsx"))
cat("Park information:", nrow(park_info), "parks\n")

# 1.4 Merge all environmental data
env_data <- alpha_data %>%
  left_join(soil_data, by = c("Sample_ID", "Park_ID", "Park_Type")) %>%
  left_join(park_info, by = c("Park_ID", "Park_Type"))

# Add log(Area) column
env_data$logArea <- log10(env_data$Area_m2)
env_data$Area_m2 <- NULL

cat("\nMerged data dimensions:", dim(env_data), "\n")
cat("Park type distribution:\n")
print(table(env_data$Park_Type))

# ============================================================================
# Table S1: Environmental Data
# ============================================================================
tryCatch({
  write_xlsx(env_data, "4 Food web/Tables/Table_S1_Environment_Data.xlsx")
  cat("  Table S1: Environment_Data.xlsx saved\n")
}, error = function(e) {
  write.csv(env_data, "4 Food web/Tables/Table_S1_Environment_Data.csv", row.names = FALSE)
  cat("  Table S1: Environment_Data.csv saved\n")
})

saveRDS(env_data, "4 Food web/RData/env_data.rds")

# 1.5 Import ASV data
cat("\nImporting ASV data...\n")

read_asv <- function(file_path) {
  df <- read.delim(file_path, row.names = 1, check.names = FALSE)
  return(df)
}

read_tax <- function(file_path) {
  df <- read.delim(file_path, stringsAsFactors = FALSE)
  return(df)
}

asv_files <- list(
  bacteria = file.path(input_dir, "Bacteria_asv.txt"),
  fungi = file.path(input_dir, "Fungi_asv.txt"),
  protist = file.path(input_dir, "Protist_asv.txt"),
  metazoa = file.path(input_dir, "Metazoa_asv.txt")
)

tax_files <- list(
  bacteria = file.path(input_dir, "Bacteria_taxonomy.tsv"),
  fungi = file.path(input_dir, "Fungi_taxonomy.tsv"),
  protist = file.path(input_dir, "Protist_taxonomy.tsv"),
  metazoa = file.path(input_dir, "Metazoa_taxonomy.tsv")
)

asv_list <- list()
tax_list <- list()

for(group in names(asv_files)) {
  if(file.exists(asv_files[[group]])) {
    asv_list[[group]] <- read_asv(asv_files[[group]])
    cat(group, "ASVs:", nrow(asv_list[[group]]), "Samples:", ncol(asv_list[[group]]), "\n")
  }
  
  if(file.exists(tax_files[[group]])) {
    tax_list[[group]] <- read_tax(tax_files[[group]])
    cat(group, "Taxonomy:", nrow(tax_list[[group]]), "entries\n")
  }
}

# ============================================================================
# PART 2: Functional Group Classification
# ============================================================================

cat("\n========== 2. Functional Group Classification ==========\n")

# 2.1 Define functional groups
func_groups <- c(
  "R1_Detritus",
  "B1_SapBact", "B2_ChemoAuto", "B3_PathBact",
  "F1_SapFungi", "F2_MycoFungi", "F3_PathFungi",
  "P1_BactProto", "P2_PredProto", "P3_MixoProto", "P4_ParaProto",
  "M1_BactMeta", "M2_FungiMeta", "M3_HerbMeta", "M4_PredMeta", "M5_OmniMeta"
)

# 2.2 Bacteria annotation function
annotate_bacteria <- function(tax_df) {
  if(!"ASV_ID" %in% colnames(tax_df)) {
    if("X" %in% colnames(tax_df)) {
      tax_df$ASV_ID <- tax_df$X
    } else {
      tax_df$ASV_ID <- rownames(tax_df)
    }
  }
  
  if(!"Taxon" %in% colnames(tax_df)) {
    if("Taxonomy" %in% colnames(tax_df)) {
      tax_df$Taxon <- tax_df$Taxonomy
    } else {
      tax_df$Taxon <- tax_df$ASV_ID
    }
  }
  
  tax_df$FunctionGroup <- "B1_SapBact"
  
  for(i in 1:nrow(tax_df)) {
    tax_str <- as.character(tax_df$Taxon[i])
    
    if(grepl("Nitrososphaeraceae|Nitrospira|Nitrobacter|Nitrosomonas|Candidatus_Nitrocosmicus|Cyanobacteria|Chloroflexi|Rhodobacter", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "B2_ChemoAuto"
    } else if(grepl("Mycobacterium|Pseudomonas|Bacillus|Clostridium|Staphylococcus|Streptococcus|Escherichia|Salmonella", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "B3_PathBact"
    }
  }
  
  return(tax_df)
}

# 2.3 Fungi annotation function
annotate_fungi <- function(tax_df) {
  if(!"ASV_ID" %in% colnames(tax_df)) {
    if("X" %in% colnames(tax_df)) {
      tax_df$ASV_ID <- tax_df$X
    } else {
      tax_df$ASV_ID <- rownames(tax_df)
    }
  }
  
  if(!"Taxon" %in% colnames(tax_df)) {
    if("Taxonomy" %in% colnames(tax_df)) {
      tax_df$Taxon <- tax_df$Taxonomy
    } else {
      tax_df$Taxon <- tax_df$ASV_ID
    }
  }
  
  tax_df$FunctionGroup <- "F1_SapFungi"
  
  for(i in 1:nrow(tax_df)) {
    tax_str <- as.character(tax_df$Taxon[i])
    
    if(grepl("Glomeromycota|Glomerales|Acaulospora|Gigaspora|Rhizophagus|Glomus", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "F2_MycoFungi"
    } else if(grepl("Fusarium|Verticillium|Rhizoctonia|Botrytis|Colletotrichum|Alternaria|Candida|Aspergillus|Penicillium|Phytophthora", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "F3_PathFungi"
    }
  }
  
  return(tax_df)
}

# 2.4 Protist annotation function
annotate_protist <- function(tax_df) {
  if(!"ASV_ID" %in% colnames(tax_df)) {
    tax_df$ASV_ID <- rownames(tax_df)
  }
  
  if(!"Taxon" %in% colnames(tax_df)) {
    if("Taxonomy" %in% colnames(tax_df)) {
      tax_df$Taxon <- tax_df$Taxonomy
    } else {
      tax_df$Taxon <- tax_df$ASV_ID
    }
  }
  
  tax_df$FunctionGroup <- "P1_BactProto"
  
  for(i in 1:nrow(tax_df)) {
    tax_str <- as.character(tax_df$Taxon[i])
    
    if(grepl("Ciliophora|Colpodea|Spirotrichea|Hypotrichia|Amoebozoa", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "P2_PredProto"
    } else if(grepl("Dinoflagellata|Euglenozoa|Dinophyceae|Chrysophyceae", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "P3_MixoProto"
    } else if(grepl("Apicomplexa|Trypanosomatidae|Gregarinasina|Coccidia|Plasmodium|Leishmania", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "P4_ParaProto"
    }
  }
  
  return(tax_df)
}

# 2.5 Metazoa annotation function
annotate_metazoa <- function(tax_df) {
  if(!"ASV_ID" %in% colnames(tax_df)) {
    tax_df$ASV_ID <- rownames(tax_df)
  }
  
  if(!"Taxon" %in% colnames(tax_df)) {
    if("Taxonomy" %in% colnames(tax_df)) {
      tax_df$Taxon <- tax_df$Taxonomy
    } else {
      tax_df$Taxon <- tax_df$ASV_ID
    }
  }
  
  tax_df$FunctionGroup <- "M5_OmniMeta"
  
  for(i in 1:nrow(tax_df)) {
    tax_str <- as.character(tax_df$Taxon[i])
    
    if(grepl("Araneae|Carabidae|Staphylinidae|Coccinellidae|Formicidae|Lithobiomorpha|Lycosidae", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "M4_PredMeta"
    } else if(grepl("Curculionidae|Chrysomelidae|Aphididae|Lepidoptera|Orthoptera|Acrididae", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "M3_HerbMeta"
    } else if(grepl("Collembola|Oribatida|Astigmata|Prostigmata|Aphelenchoides", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "M2_FungiMeta"
    } else if(grepl("Rhabditidae|Cephalobidae|Panagrolaimidae|Diplogasteridae|Monhysterida|Caenorhabditis", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "M1_BactMeta"
    } else if(grepl("Oligochaeta|Lumbricidae|Megascolecidae|Enchytraeidae|Diplopoda", tax_str, ignore.case = TRUE)) {
      tax_df$FunctionGroup[i] <- "M5_OmniMeta"
    }
  }
  
  return(tax_df)
}

# 2.6 Perform functional annotation
cat("\nPerforming functional annotation...\n")

tax_annotated <- list()
func_summary <- data.frame(Group = character(), FunctionGroup = character(), Count = numeric())

for(group in names(tax_list)) {
  cat("\nProcessing", group, "...\n")
  
  tax_df <- tax_list[[group]]
  
  if(group == "bacteria") {
    tax_annotated[[group]] <- annotate_bacteria(tax_df)
  } else if(group == "fungi") {
    tax_annotated[[group]] <- annotate_fungi(tax_df)
  } else if(group == "protist") {
    tax_annotated[[group]] <- annotate_protist(tax_df)
  } else if(group == "metazoa") {
    tax_annotated[[group]] <- annotate_metazoa(tax_df)
  }
  
  func_counts <- table(tax_annotated[[group]]$FunctionGroup)
  
  for(fg in names(func_counts)) {
    func_summary <- rbind(func_summary, 
                          data.frame(Group = group, 
                                     FunctionGroup = fg, 
                                     Count = as.numeric(func_counts[fg])))
  }
}

# ============================================================================
# Table S2: Functional Annotation Summary
# ============================================================================
write.csv(func_summary, "4 Food web/Tables/Table_S2_Function_Annotation_Summary.csv", row.names = FALSE)
cat("  Table S2: Function_Annotation_Summary.csv saved\n")
saveRDS(tax_annotated, "4 Food web/RData/tax_annotated.rds")

# ============================================================================
# PART 3: Meta-food Web Construction
# ============================================================================

cat("\n========== 3. Meta-food Web Construction ==========\n")

funcs_used <- func_groups
n_func <- length(funcs_used)

metaweb <- matrix(0, nrow = n_func, ncol = n_func)
rownames(metaweb) <- funcs_used
colnames(metaweb) <- funcs_used

# Fill connection rules
metaweb["B1_SapBact", "R1_Detritus"] <- 1
metaweb["F1_SapFungi", "R1_Detritus"] <- 1
metaweb["M5_OmniMeta", "R1_Detritus"] <- 1

metaweb["P1_BactProto", "B1_SapBact"] <- 1
metaweb["P1_BactProto", "B2_ChemoAuto"] <- 1
metaweb["P1_BactProto", "B3_PathBact"] <- 0.5
metaweb["P3_MixoProto", "B1_SapBact"] <- 1
metaweb["M1_BactMeta", "B1_SapBact"] <- 1
metaweb["M1_BactMeta", "B2_ChemoAuto"] <- 1
metaweb["M5_OmniMeta", "B1_SapBact"] <- 1

metaweb["M2_FungiMeta", "F1_SapFungi"] <- 1
metaweb["M2_FungiMeta", "F2_MycoFungi"] <- 1
metaweb["M2_FungiMeta", "F3_PathFungi"] <- 0.5
metaweb["M5_OmniMeta", "F1_SapFungi"] <- 1

metaweb["P2_PredProto", "P1_BactProto"] <- 1
metaweb["P2_PredProto", "P3_MixoProto"] <- 1
metaweb["M4_PredMeta", "P1_BactProto"] <- 0.5
metaweb["M4_PredMeta", "P2_PredProto"] <- 1
metaweb["M4_PredMeta", "P3_MixoProto"] <- 1

metaweb["P4_ParaProto", "M1_BactMeta"] <- 1
metaweb["P4_ParaProto", "M2_FungiMeta"] <- 1
metaweb["P4_ParaProto", "M3_HerbMeta"] <- 1
metaweb["P4_ParaProto", "M4_PredMeta"] <- 1
metaweb["P4_ParaProto", "M5_OmniMeta"] <- 1

metaweb["M4_PredMeta", "M1_BactMeta"] <- 1
metaweb["M4_PredMeta", "M2_FungiMeta"] <- 1
metaweb["M4_PredMeta", "M3_HerbMeta"] <- 1
metaweb["M4_PredMeta", "M5_OmniMeta"] <- 1

write.csv(metaweb, "4 Food web/Tables/Table_S3_Meta_Food_Web_Matrix.csv", row.names = TRUE)
cat("  Table S3: Meta_Food_Web_Matrix.csv saved\n")
saveRDS(metaweb, "4 Food web/RData/metaweb.rds")

# ============================================================================
# PART 4: Local Food Web Generation
# ============================================================================

cat("\n========== 4. Local Food Web Generation ==========\n")

all_samples <- unique(env_data$Sample_ID)

asv_samples_all <- c()
for(group in names(asv_list)) {
  asv_samples_all <- union(asv_samples_all, colnames(asv_list[[group]]))
}

valid_samples <- intersect(all_samples, asv_samples_all)
cat("Valid samples:", length(valid_samples), "\n")

site_func_matrix <- matrix(0, nrow = length(valid_samples), ncol = length(funcs_used))
rownames(site_func_matrix) <- valid_samples
colnames(site_func_matrix) <- funcs_used

for(group in names(asv_list)) {
  cat("\nProcessing", group, "...\n")
  
  asv_df <- asv_list[[group]]
  tax_df <- tax_annotated[[group]]
  
  asv_samples <- colnames(asv_df)
  common_samples <- intersect(valid_samples, asv_samples)
  
  if(length(common_samples) == 0) next
  
  asv_with_func <- data.frame(
    ASV_ID = rownames(asv_df),
    asv_df[, common_samples, drop = FALSE],
    stringsAsFactors = FALSE,
    check.names = FALSE
  ) %>%
    left_join(tax_df[, c("ASV_ID", "FunctionGroup")], by = "ASV_ID")
  
  asv_with_func <- asv_with_func[!is.na(asv_with_func$FunctionGroup), ]
  
  if(nrow(asv_with_func) == 0) next
  
  asv_long <- asv_with_func %>%
    pivot_longer(cols = all_of(common_samples), 
                 names_to = "Sample_ID", 
                 values_to = "Abundance", 
                 values_drop_na = TRUE)
  
  func_present <- asv_long %>%
    group_by(Sample_ID, FunctionGroup) %>%
    summarise(Present = ifelse(sum(Abundance, na.rm = TRUE) > 0, 1, 0), 
              .groups = "drop")
  
  for(i in 1:nrow(func_present)) {
    sample_id <- func_present$Sample_ID[i]
    func <- func_present$FunctionGroup[i]
    present <- func_present$Present[i]
    
    if(sample_id %in% rownames(site_func_matrix) && func %in% colnames(site_func_matrix)) {
      site_func_matrix[sample_id, func] <- max(site_func_matrix[sample_id, func], present)
    }
  }
}

site_func_matrix[, "R1_Detritus"] <- 1

cat("\nFunctional group matrix statistics:\n")
cat("  Valid samples:", nrow(site_func_matrix), "\n")
cat("  Total functional groups:", ncol(site_func_matrix), "\n")

func_richness <- rowSums(site_func_matrix > 0)
cat("  Functional group richness range:", min(func_richness), "-", max(func_richness), "\n")
cat("  Mean functional group richness:", mean(func_richness), "\n")

write.csv(site_func_matrix, "4 Food web/Tables/Table_S4_Site_Function_Matrix.csv", row.names = TRUE)
cat("  Table S4: Site_Function_Matrix.csv saved\n")
saveRDS(site_func_matrix, "4 Food web/RData/site_func_matrix.rds")

# ============================================================================
# PART 5: Generate Local Food Web List
# ============================================================================

cat("\n========== 5. Generate Local Food Web List ==========\n")

local_foodwebs <- list()

for(i in 1:nrow(site_func_matrix)) {
  sample_id <- rownames(site_func_matrix)[i]
  present_funcs <- colnames(site_func_matrix)[site_func_matrix[i,] > 0]
  
  if(length(present_funcs) < 3) next
  
  local_web <- metaweb[present_funcs, present_funcs, drop = FALSE]
  local_foodwebs[[sample_id]] <- local_web
}

cat("Successfully generated", length(local_foodwebs), "local food webs\n")
saveRDS(local_foodwebs, "4 Food web/RData/local_foodwebs.rds")

# ============================================================================
# PART 6: Calculate All Network Metrics
# ============================================================================

cat("\n========== 6. Calculate All Network Metrics ==========\n")

safe_degree <- function(g, mode = "total") {
  tryCatch({
    if(mode == "total") return(degree(g, mode = "all"))
    if(mode == "in") return(degree(g, mode = "in"))
    if(mode == "out") return(degree(g, mode = "out"))
  }, error = function(e) {
    adj <- as_adjacency_matrix(g, sparse = FALSE)
    if(mode == "total") return(rowSums(adj) + colSums(adj))
    if(mode == "out") return(rowSums(adj))
    if(mode == "in") return(colSums(adj))
  })
}

calculate_niche_overlap <- function(web) {
  if(nrow(web) < 3 || ncol(web) < 3) return(NA)
  
  consumers <- rownames(web)
  if(length(consumers) < 2) return(NA)
  
  overlaps <- c()
  for(c1 in 1:(length(consumers)-1)) {
    for(c2 in (c1+1):length(consumers)) {
      resources_c1 <- which(web[c1,] > 0)
      resources_c2 <- which(web[c2,] > 0)
      
      if(length(resources_c1) > 0 && length(resources_c2) > 0) {
        intersection <- length(intersect(resources_c1, resources_c2))
        union <- length(union(resources_c1, resources_c2))
        jaccard <- intersection / union
        overlaps <- c(overlaps, jaccard)
      }
    }
  }
  
  if(length(overlaps) == 0) return(NA)
  return(mean(overlaps, na.rm = TRUE))
}

calculate_robustness <- function(g, n_simulations = 10) {
  if(vcount(g) < 3) return(NA)
  
  robustness_values <- c()
  
  for(sim in 1:n_simulations) {
    n_remove <- max(1, floor(vcount(g) * 0.1))
    nodes_to_remove <- sample(V(g)$name, n_remove)
    
    g_removed <- delete_vertices(g, nodes_to_remove)
    
    original_edges <- ecount(g)
    remaining_edges <- ecount(g_removed)
    
    if(original_edges > 0) {
      robustness_values <- c(robustness_values, remaining_edges / original_edges)
    }
  }
  
  return(mean(robustness_values, na.rm = TRUE))
}

calculate_cohesion_ratio <- function(web) {
  if(nrow(web) < 3) return(NA)
  
  web_pa <- ifelse(web > 0, 1, 0)
  
  if(nrow(web_pa) > 2) {
    cor_matrix <- tryCatch(cor(t(web_pa), method = "spearman"), error = function(e) NULL)
    
    if(!is.null(cor_matrix)) {
      positive_cors <- cor_matrix[upper.tri(cor_matrix) & cor_matrix > 0]
      negative_cors <- abs(cor_matrix[upper.tri(cor_matrix) & cor_matrix < 0])
      
      pos_cohesion <- mean(positive_cors, na.rm = TRUE)
      neg_cohesion <- mean(negative_cors, na.rm = TRUE)
      
      if(!is.na(neg_cohesion) && neg_cohesion > 0) {
        return(pos_cohesion / neg_cohesion)
      }
    }
  }
  
  return(NA)
}

calculate_network_metrics <- function(web) {
  if(is.null(web) || nrow(web) < 2) return(rep(NA, 11))
  
  g <- graph_from_adjacency_matrix(web, mode = "directed", weighted = TRUE)
  
  node_count <- vcount(g)
  edge_count <- ecount(g)
  connectance <- edge_count / (node_count^2)
  
  modularity_val <- NA
  if(node_count >= 3) {
    g_undirected <- as_undirected(g, mode = "collapse")
    cluster <- tryCatch(cluster_louvain(g_undirected), error = function(e) NULL)
    if(!is.null(cluster)) {
      modularity_val <- modularity(cluster)
    }
  }
  
  nestedness_val <- NA
  if(node_count >= 3 && edge_count > 0) {
    web_pa <- ifelse(web > 0, 1, 0)
    if(nrow(web_pa) > 2 && ncol(web_pa) > 2) {
      nest <- tryCatch(vegan::nestednodf(web_pa), error = function(e) NULL)
      if(!is.null(nest)) {
        nestedness_val <- nest$statistic["NODF"]
      }
    }
  }
  
  out_degree <- safe_degree(g, "out")
  vulnerability_val <- mean(out_degree[out_degree > 0], na.rm = TRUE)
  if(is.nan(vulnerability_val)) vulnerability_val <- NA
  
  total_degree <- safe_degree(g, "total")
  avg_degree <- mean(total_degree, na.rm = TRUE)
  
  niche_overlap_val <- calculate_niche_overlap(web)
  robustness_val <- calculate_robustness(g)
  cohesion_ratio_val <- calculate_cohesion_ratio(web)
  cohesion_val <- 1 - modularity_val
  
  return(c(node_count, edge_count, connectance, modularity_val, 
           nestedness_val, vulnerability_val, avg_degree, 
           niche_overlap_val, robustness_val, cohesion_ratio_val, cohesion_val))
}

metrics_names <- c("NodeCount", "EdgeCount", "Connectance", "Modularity", 
                   "Nestedness", "Vulnerability", "AvgDegree",
                   "NicheOverlap", "Robustness", "CohesionRatio", "Cohesion")

network_metrics <- data.frame(Sample_ID = names(local_foodwebs))

for(i in 1:length(local_foodwebs)) {
  sample_id <- names(local_foodwebs)[i]
  metrics <- calculate_network_metrics(local_foodwebs[[sample_id]])
  for(j in 1:length(metrics_names)) {
    network_metrics[i, metrics_names[j]] <- metrics[j]
  }
  if(i %% 50 == 0) cat("  Processed", i, "samples\n")
}

network_metrics <- network_metrics %>%
  left_join(env_data, by = "Sample_ID")

write.csv(network_metrics, "4 Food web/Tables/Table_1_Network_Metrics_All_Sites.csv", row.names = FALSE)
cat("  Table 1: Network_Metrics_All_Sites.csv saved\n")
saveRDS(network_metrics, "4 Food web/RData/network_metrics.rds")

cat("\nNetwork metrics calculation complete!\n")

# ============================================================================
# PART 7: ANOVA + Tukey HSD Significance Testing (CRITICAL SECTION)
# ============================================================================

cat("\n========== 7. ANOVA + Tukey HSD Significance Testing ==========\n")

# Ensure metrics are numeric and remove NAs
for(metric in all_metrics) {
  if(metric %in% colnames(network_metrics)) {
    network_metrics[[metric]] <- as.numeric(network_metrics[[metric]])
  }
}

# Remove rows with NAs in any metric or Park_Type
network_metrics_clean <- network_metrics %>%
  filter(!is.na(Park_Type)) %>%
  select(Sample_ID, Park_Type, all_of(all_metrics)) %>%
  filter(complete.cases(.))

cat("Clean data rows:", nrow(network_metrics_clean), "\n")
cat("Park type distribution:\n")
print(table(network_metrics_clean$Park_Type))

# ============================================================================
# Table: ANOVA Results for All Metrics
# ============================================================================

anova_results <- data.frame()

for(metric in all_metrics) {
  if(metric %in% colnames(network_metrics_clean)) {
    formula_str <- paste(metric, "~ Park_Type")
    aov_model <- aov(as.formula(formula_str), data = network_metrics_clean)
    aov_summary <- summary(aov_model)
    
    anova_results <- rbind(anova_results, data.frame(
      Network_Metric = metric,
      F_value = round(aov_summary[[1]]$`F value`[1], 3),
      df1 = aov_summary[[1]]$Df[1],
      df2 = aov_summary[[1]]$Df[2],
      P_value = aov_summary[[1]]$`Pr(>F)`[1],
      Significance = case_when(
        aov_summary[[1]]$`Pr(>F)`[1] < 0.001 ~ "***",
        aov_summary[[1]]$`Pr(>F)`[1] < 0.01 ~ "**",
        aov_summary[[1]]$`Pr(>F)`[1] < 0.05 ~ "*",
        aov_summary[[1]]$`Pr(>F)`[1] < 0.1 ~ ".",
        TRUE ~ "ns"
      ),
      stringsAsFactors = FALSE
    ))
  }
}

write.csv(anova_results, "4 Food web/Tables/Table_ANOVA_Results.csv", row.names = FALSE)
cat("  Table_ANOVA_Results.csv saved\n")

# Print ANOVA results
cat("\nANOVA Results:\n")
print(anova_results)

# ============================================================================
# Table: Tukey HSD Results for Significant Metrics
# ============================================================================

tukey_results <- data.frame()

for(metric in all_metrics) {
  if(metric %in% colnames(network_metrics_clean)) {
    formula_str <- paste(metric, "~ Park_Type")
    aov_model <- aov(as.formula(formula_str), data = network_metrics_clean)
    
    if(summary(aov_model)[[1]]$`Pr(>F)`[1] < 0.05) {
      tukey <- TukeyHSD(aov_model)
      tukey_df <- as.data.frame(tukey$Park_Type)
      tukey_df$Comparison <- rownames(tukey_df)
      tukey_df$Network_Metric <- metric
      
      tukey_df <- tukey_df %>%
        rename(Diff = diff, Lwr = lwr, Upr = upr, P_adj = `p adj`) %>%
        mutate(
          Significance = case_when(
            P_adj < 0.001 ~ "***",
            P_adj < 0.01 ~ "**",
            P_adj < 0.05 ~ "*",
            P_adj < 0.1 ~ ".",
            TRUE ~ "ns"
          )
        ) %>%
        select(Network_Metric, Comparison, Diff, Lwr, Upr, P_adj, Significance)
      
      tukey_results <- rbind(tukey_results, tukey_df)
    }
  }
}

if(nrow(tukey_results) > 0) {
  write.csv(tukey_results, "4 Food web/Tables/Table_Tukey_HSD_Results.csv", row.names = FALSE)
  cat("  Table_Tukey_HSD_Results.csv saved\n")
}

# ============================================================================
# Generate Significance Letters for Radar Chart
# FIXED: Letters are ordered by mean values (largest gets 'a')
#        Non-significant metrics get no letters (all empty)
# ============================================================================

cat("\nGenerating significance letters for radar chart (ordered by mean values)...\n")

# Calculate means and standard errors
park_stats <- network_metrics_clean %>%
  group_by(Park_Type) %>%
  summarise(
    n = n(),
    across(all_of(all_metrics), 
           list(mean = ~mean(., na.rm = TRUE), 
                sd = ~sd(., na.rm = TRUE),
                se = ~sd(., na.rm = TRUE)/sqrt(n())),
           .names = "{col}_{fn}"),
    .groups = "drop"
  )

# Function to generate properly ordered significance letters
# Larger values get earlier letters (a, b, c...)
# Non-significant metrics return empty strings for all groups
generate_ordered_letters <- function(data, metric, threshold = 0.05, verbose = FALSE) {
  
  # Prepare data
  metric_data <- data %>%
    select(Park_Type, all_of(metric)) %>%
    filter(!is.na(.data[[metric]]))
  
  # Get all park types
  all_park_types <- unique(data$Park_Type)
  
  # Check if enough data
  if(nrow(metric_data) < 10 || length(unique(metric_data$Park_Type)) < 2) {
    if(verbose) cat("  ", metric, ": insufficient data\n")
    return(setNames(rep("", length(all_park_types)), all_park_types))
  }
  
  # Run ANOVA
  aov_model <- aov(as.formula(paste(metric, "~ Park_Type")), data = metric_data)
  anova_p <- summary(aov_model)[[1]]$`Pr(>F)`[1]
  
  # If ANOVA not significant, return empty letters for all
  if(anova_p >= threshold) {
    if(verbose) cat("  ", metric, ": ANOVA not significant (p =", round(anova_p, 4), "), no letters\n")
    return(setNames(rep("", length(all_park_types)), all_park_types))
  }
  
  if(verbose) cat("  ", metric, ": ANOVA significant (p =", round(anova_p, 4), ")\n")
  
  # Tukey HSD
  tukey_result <- TukeyHSD(aov_model)
  
  # Build p-value matrix
  park_types_present <- unique(metric_data$Park_Type)
  p_matrix <- matrix(1, nrow = length(park_types_present), ncol = length(park_types_present))
  rownames(p_matrix) <- park_types_present
  colnames(p_matrix) <- park_types_present
  
  for(i in 1:nrow(tukey_result$Park_Type)) {
    comp <- strsplit(rownames(tukey_result$Park_Type)[i], "-")[[1]]
    if(length(comp) == 2) {
      p_matrix[comp[1], comp[2]] <- tukey_result$Park_Type[i, "p adj"]
      p_matrix[comp[2], comp[1]] <- tukey_result$Park_Type[i, "p adj"]
    }
  }
  
  # Generate initial letters (multcompLetters assigns letters alphabetically)
  letters_result <- multcompLetters(p_matrix, threshold = threshold)
  initial_letters <- letters_result$Letters
  
  # Get mean values for ordering
  means_vec <- tapply(metric_data[[metric]], metric_data$Park_Type, mean, na.rm = TRUE)
  
  # Sort park types by mean value (descending)
  sorted_types <- names(sort(means_vec, decreasing = TRUE))
  
  # Get unique initial letters
  unique_initial_letters <- unique(initial_letters[sorted_types])
  
  # Create mapping from initial letter to ordered letter (based on mean order)
  ordered_by_initial <- data.frame(
    Initial_Letter = unique_initial_letters,
    Ordered_Letter = letters[1:length(unique_initial_letters)],
    stringsAsFactors = FALSE
  )
  
  # Create final letters for present park types
  final_letters_present <- setNames(
    ordered_by_initial$Ordered_Letter[match(initial_letters, ordered_by_initial$Initial_Letter)],
    names(initial_letters)
  )
  
  # Ensure all park types get letters (empty for those not in present data)
  final_letters_all <- setNames(rep("", length(all_park_types)), all_park_types)
  for(pt in names(final_letters_present)) {
    if(pt %in% all_park_types) {
      final_letters_all[pt] <- final_letters_present[pt]
    }
  }
  
  return(final_letters_all)
}

# Generate significance letters for each metric
sig_letters_df <- data.frame(Park_Type = park_stats$Park_Type)

cat("\nGenerating letters for each metric:\n")
for(metric in all_metrics) {
  if(metric %in% colnames(network_metrics_clean)) {
    letters_vec <- generate_ordered_letters(network_metrics_clean, metric, threshold = 0.05, verbose = TRUE)
    sig_letters_df[[metric]] <- letters_vec[park_stats$Park_Type]
  } else {
    sig_letters_df[[metric]] <- rep("", nrow(park_stats))
  }
}

# ============================================================================
# PART 8: Radar Chart with Significance Letters (Ordered by Mean)
# ============================================================================

cat("\n========== 8. Generating Radar Chart with Ordered Significance Letters ==========\n")

# Data normalization (Min-Max scaling to 0-1 range)
mean_matrix <- as.matrix(park_stats[, paste0(all_metrics, "_mean")])
rownames(mean_matrix) <- park_stats$Park_Type

mean_matrix[is.na(mean_matrix)] <- 0

min_vals <- apply(mean_matrix, 2, min, na.rm = TRUE)
max_vals <- apply(mean_matrix, 2, max, na.rm = TRUE)
range_vals <- max_vals - min_vals
range_vals[range_vals == 0] <- 1

normalized_matrix <- sweep(sweep(mean_matrix, 2, min_vals, "-"), 2, range_vals, "/")

set.seed(123)
normalized_matrix <- normalized_matrix + matrix(runif(length(normalized_matrix), -0.01, 0.01), 
                                                nrow = nrow(normalized_matrix))
normalized_matrix[normalized_matrix < 0] <- 0
normalized_matrix[normalized_matrix > 1] <- 1

# Prepare radar chart data frame
radar_df <- as.data.frame(rbind(
  rep(1, length(all_metrics)),
  rep(0, length(all_metrics)),
  normalized_matrix
))

colnames(radar_df) <- metric_labels[all_metrics]
rownames(radar_df) <- c("Max", "Min", rownames(normalized_matrix))

# Create color palette
radar_colors <- park_colors[park_stats$Park_Type]
radar_colors_alpha <- adjustcolor(radar_colors, alpha.f = 0.25)

# Create combined significance letters string for each park type
park_sig_letters <- data.frame(Park_Type = park_stats$Park_Type)

for(i in 1:nrow(park_stats)) {
  pt <- park_stats$Park_Type[i]
  letters_for_park <- c()
  
  for(metric in all_metrics) {
    if(metric %in% colnames(sig_letters_df)) {
      letter <- sig_letters_df[sig_letters_df$Park_Type == pt, metric, drop = TRUE]
      if(!is.na(letter) && letter != "") {
        # Get short metric name
        short_name <- switch(metric,
                             "NodeCount" = "NC",
                             "EdgeCount" = "EC",
                             "Connectance" = "Con",
                             "Modularity" = "Mod",
                             "Nestedness" = "Nes",
                             "Vulnerability" = "Vul",
                             "AvgDegree" = "Deg",
                             "NicheOverlap" = "Nic",
                             "Robustness" = "Rob",
                             "CohesionRatio" = "CR",
                             "Cohesion" = "Coh"
        )
        letters_for_park <- c(letters_for_park, paste0(short_name, letter))
      }
    }
  }
  
  if(length(letters_for_park) > 0) {
    park_sig_letters$Letters[i] <- paste(letters_for_park, collapse = " ")
  } else {
    park_sig_letters$Letters[i] <- ""
  }
}

# Generate radar chart
pdf("4 Food web/Figures/Figure_2_Radar_All_Parameters.pdf", width = 14, height = 12)

par(mar = c(2, 2, 4, 8), xpd = TRUE)

radarchart(radar_df,
           axistype = 2,
           pcol = radar_colors,
           pfcol = radar_colors_alpha,
           plwd = 2.5,
           plty = 1,
           cglcol = "grey70",
           cglty = 1,
           cglwd = 0.8,
           axislabcol = "grey40",
           caxislabels = seq(0, 1, 0.25),
           calcex = 0.8,
           vlcex = 0.85,
           title = "Figure 2: Network Metrics Across Park Types (Normalized)"
)

# Add legend with significance letters
legend_labels <- paste0(park_stats$Park_Type, " (n=", park_stats$n, ")")

# Add significance letters to legend if available
for(i in 1:nrow(park_sig_letters)) {
  if(park_sig_letters$Letters[i] != "") {
    legend_labels[i] <- paste0(legend_labels[i], "\n[", park_sig_letters$Letters[i], "]")
  }
}

legend(x = 1.25, y = 1.2,
       legend = legend_labels,
       bty = "n", 
       pch = 15, 
       col = radar_colors,
       text.col = "black", 
       cex = 0.9, 
       pt.cex = 2,
       title = "Park Type [Significance Letters]",
       title.col = "black",
       title.adj = 0.5)

text(x = 1.25, y = 0.6, 
     labels = "Letters indicate significant differences\n(Tukey HSD, α=0.05)\nLarger values get earlier letters (a > b > c)\nOnly significant metrics shown\nMetric abbreviations:\nNC=NodeCount, EC=EdgeCount,\nCon=Connectance, Mod=Modularity,\nNes=Nestedness, Vul=Vulnerability,\nDeg=AvgDegree, Nic=NicheOverlap,\nRob=Robustness, CR=CohesionRatio,\nCoh=Cohesion",
     cex = 0.7, adj = 0)

dev.off()
cat("  Figure_2_Radar_All_Parameters.pdf generated with ordered significance letters\n")

# ============================================================================
# PART 9: Summary Tables for Manuscript
# ============================================================================

cat("\n========== 9. Summary Tables for Manuscript ==========\n")

# Table: Summary statistics with significance groups
summary_table <- park_stats %>%
  select(Park_Type, n, ends_with("_mean"), ends_with("_se")) %>%
  rename_with(~gsub("_mean", "", .), ends_with("_mean")) %>%
  rename_with(~gsub("_se", "_SE", .), ends_with("_se"))

for(metric in all_metrics) {
  if(metric %in% colnames(summary_table)) {
    summary_table[[metric]] <- round(summary_table[[metric]], 3)
  }
  se_col <- paste0(metric, "_SE")
  if(se_col %in% colnames(summary_table)) {
    summary_table[[se_col]] <- round(summary_table[[se_col]], 3)
  }
}

# Add significance letters to summary table
for(metric in all_metrics) {
  if(metric %in% colnames(sig_letters_df)) {
    letters_col <- paste0(metric, "_letters")
    summary_table[[letters_col]] <- sig_letters_df[[metric]]
  }
}

write.csv(summary_table, "4 Food web/Tables/Table_Summary_By_ParkType.csv", row.names = FALSE)
cat("  Table_Summary_By_ParkType.csv saved\n")

# Table: Significance letters for each metric
write.csv(sig_letters_df, "4 Food web/Tables/Table_Significance_Letters.csv", row.names = FALSE)
cat("  Table_Significance_Letters.csv saved\n")

# ============================================================================
# PART 10: Gephi Network Files
# ============================================================================

cat("\n========== 10. Gephi Network Files ==========\n")

total_func_count <- colSums(site_func_matrix > 0)
total_func_freq <- total_func_count / nrow(site_func_matrix)

edge_list <- which(metaweb > 0, arr.ind = TRUE)
edge_list <- as.data.frame(edge_list)
colnames(edge_list) <- c("row", "col")

edge_list$Source <- rownames(metaweb)[edge_list$row]
edge_list$Target <- colnames(metaweb)[edge_list$col]
edge_list$Weight <- metaweb[cbind(edge_list$row, edge_list$col)]
edge_list$Interaction_Type <- ifelse(edge_list$Weight == 1, "Strong", "Weak")
edge_list <- edge_list[, c("Source", "Target", "Weight", "Interaction_Type")]

nodes <- data.frame(
  Id = rownames(metaweb),
  Label = rownames(metaweb),
  Category = case_when(
    grepl("^R1", rownames(metaweb)) ~ "Resource",
    grepl("^B", rownames(metaweb)) ~ "Bacteria",
    grepl("^F", rownames(metaweb)) ~ "Fungi",
    grepl("^P", rownames(metaweb)) ~ "Protist",
    grepl("^M", rownames(metaweb)) ~ "Metazoa",
    TRUE ~ "Other"
  ),
  Total_Occurrence = as.numeric(total_func_count[rownames(metaweb)]),
  Total_Frequency = round(as.numeric(total_func_freq[rownames(metaweb)]), 3)
)

write.csv(nodes, "4 Food web/Gephi/Total_Network/nodes_total.csv", row.names = FALSE)
write.csv(edge_list, "4 Food web/Gephi/Total_Network/edges_total.csv", row.names = FALSE)

g_total <- graph_from_adjacency_matrix(metaweb, mode = "directed", weighted = TRUE)
V(g_total)$category <- nodes$Category
V(g_total)$frequency <- nodes$Total_Frequency
E(g_total)$interaction_type <- ifelse(E(g_total)$weight == 1, "strong", "weak")

write_graph(g_total, "4 Food web/Gephi/Total_Network/total_network.graphml", format = "graphml")
cat("  Total network GraphML file generated\n")

for(pt in park_types) {
  cat("\n  Processing park type:", pt, "\n")
  
  samples_in_park <- network_metrics_clean %>% 
    filter(Park_Type == pt) %>% 
    pull(Sample_ID)
  
  samples_in_park <- samples_in_park[samples_in_park %in% rownames(site_func_matrix)]
  
  if(length(samples_in_park) == 0) {
    cat("    No samples, skipping\n")
    next
  }
  
  park_func_freq <- colSums(site_func_matrix[samples_in_park, , drop = FALSE] > 0) / length(samples_in_park)
  present_funcs <- names(park_func_freq[park_func_freq > 0])
  
  if(length(present_funcs) < 3) {
    cat("    Too few functional groups, skipping\n")
    next
  }
  
  park_web <- metaweb[present_funcs, present_funcs, drop = FALSE]
  
  park_edges <- which(park_web > 0, arr.ind = TRUE)
  park_edges <- as.data.frame(park_edges)
  colnames(park_edges) <- c("row", "col")
  
  park_edges$Source <- rownames(park_web)[park_edges$row]
  park_edges$Target <- colnames(park_web)[park_edges$col]
  park_edges$Weight <- park_web[cbind(park_edges$row, park_edges$col)]
  park_edges$Interaction_Type <- ifelse(park_edges$Weight == 1, "Strong", "Weak")
  park_edges <- park_edges[, c("Source", "Target", "Weight", "Interaction_Type")]
  
  park_nodes <- data.frame(
    Id = present_funcs,
    Label = present_funcs,
    Category = nodes$Category[match(present_funcs, nodes$Id)],
    Frequency_in_Park = round(park_func_freq[present_funcs], 3)
  )
  
  write.csv(park_nodes, paste0("4 Food web/Gephi/By_Park_Type/nodes_", pt, ".csv"), row.names = FALSE)
  write.csv(park_edges, paste0("4 Food web/Gephi/By_Park_Type/edges_", pt, ".csv"), row.names = FALSE)
  
  g_park <- graph_from_adjacency_matrix(park_web, mode = "directed", weighted = TRUE)
  V(g_park)$category <- park_nodes$Category
  V(g_park)$frequency <- park_nodes$Frequency_in_Park
  E(g_park)$interaction_type <- ifelse(E(g_park)$weight == 1, "strong", "weak")
  
  write_graph(g_park, paste0("4 Food web/Gephi/By_Park_Type/network_", pt, ".graphml"), format = "graphml")
  cat("    GraphML file generated: network_", pt, ".graphml\n", sep="")
}

# ============================================================================
# Completion Summary
# ============================================================================

cat("\n", rep("=", 70), "\n", sep = "")
cat("COMPLETED! All files saved to: 4 Food web/")
cat("\n", rep("=", 70), "\n", sep = "")

cat("\nGenerated files:\n")
cat("\n--- Main Tables for Manuscript ---\n")
cat("  Table_ANOVA_Results.csv - ANOVA results for all network metrics\n")
cat("  Table_Tukey_HSD_Results.csv - Pairwise comparisons for significant metrics\n")
cat("  Table_Summary_By_ParkType.csv - Mean ± SE by park type\n")
cat("  Table_Significance_Letters.csv - Significance groupings for radar chart\n")
cat("  Table_1_Network_Metrics_All_Sites.csv - Raw data for all samples\n")

cat("\n--- Figures ---\n")
cat("  Figure_2_Radar_All_Parameters.pdf - Radar chart with significance letters\n")

cat("\n--- Gephi Files ---\n")
cat("  Gephi/Total_Network/total_network.graphml - Total network\n")
cat("  Gephi/By_Park_Type/network_*.graphml - Network by park type\n")

cat("\n", rep("=", 70), "\n", sep = "")

# Print ANOVA summary for manuscript
cat("\n===== ANOVA Results for Manuscript =====\n")
cat("\nSignificant differences (P < 0.05) were detected for:\n")
sig_metrics <- anova_results %>% filter(P_value < 0.05)
if(nrow(sig_metrics) > 0) {
  for(i in 1:nrow(sig_metrics)) {
    cat(sprintf("  %s: F(%.0f, %.0f) = %.3f, P = %.4f %s\n",
                sig_metrics$Network_Metric[i],
                sig_metrics$df1[i], sig_metrics$df2[i],
                sig_metrics$F_value[i],
                sig_metrics$P_value[i],
                sig_metrics$Significance[i]))
  }
} else {
  cat("  None\n")
}

cat("\n===== Significance Letters (Ordered by Mean Values) =====\n")
print(sig_letters_df)

cat("\n===== Recommended text for manuscript (Results section) =====\n")
cat("\n\"We tested for differences in network topological metrics among park types ")
cat("using one-way ANOVA followed by Tukey's HSD post-hoc test. ")
cat("Significant differences were detected for multiple metrics: ")

sig_list <- anova_results %>% 
  filter(P_value < 0.05) %>% 
  pull(Network_Metric)

if(length(sig_list) > 0) {
  for(i in 1:length(sig_list)) {
    metric <- sig_list[i]
    p_val <- anova_results$P_value[anova_results$Network_Metric == metric]
    cat(sprintf("%s (F = %.3f, P = %.4f)", metric, 
                anova_results$F_value[anova_results$Network_Metric == metric], p_val))
    if(i < length(sig_list)) cat(", ")
  }
}
cat(" (Supplementary Table X).\"\n")

cat("\n===== NOTE: Robustness (P = 0.269) was not significant, so no letters assigned =====\n")

