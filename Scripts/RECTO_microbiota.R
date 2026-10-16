#Microbiome data analysis
#Date: 21/09/2026

#Install packages ----
# remotes::install_local(
# path = here("Carpeta_personal", "qiime2R-master.zip"), 
# dependencies = TRUE, 
# upgrade = "never")

#Load packages ----
library(tidyverse)
library(here)
library(readxl)
library(writexl)
library(devtools)
library(ape)
library(qiime2R)
library(phyloseq)
library(ggtree)
library(ANCOMBC)
library(microbiome)
library(vegan)
library(picante)
library(ggpicrust2)
library(ggpubr)


# The results sent by Igor are in the folder Microbiota > Analysis_final > qiime_results
# Inside this folder, there are four different sub-folders: 

# denoise_data: 
## Abundancy tables: 
### table.qza/table.qzv: crude abundancies table, generated from the DADA2 algorithm
### mapped-table.qza/mapped-table.qzv: tables with mapped sequences against a reference database
### mapped-table-filtered.qza: mapped-table after applying the filtering
### mapped-table-no-contaminants.qza: final file to be analyzed. Clean table without contaminants
## Representative sequencies: 
### rep-seqs.qza/rep-seqs.qzv: complete ASVs sequences before filtering
### non_v4_rep-seqs.qza/non_v4_rep-seqs.qzv: 
## Quality and frequency statistics: 
### denoising-stats.qza/denoising-stats.qzv: quality repor of the denoising. How many reads we have in the start, how many go ahead after the quality filtering, how many weren's chimeras and how many survived in the end for each sample
### base-transition-stats.qza: technical statistics on base substitutions calculated by DADA2
### feature-frequencies.qza/feature-frequencies.qzv: frequency and intensity of each ASV in all the dataset
### sample-frequencies.qza/sample-frequencies.qzv: total number of reads of each sample. Key file to determine the rarefaction. 

# diversity_data:
## Phylogenetic trees: 
### rooted-tree.qza/unrooted-tree.qza: phylogenetic trees in QIIME2 format
### folders: rooted-tree and unrooted-tree: physical folders with the same trees but in .nwk format
### aligned-rep-seqs.qza: multiple alignment of the sequencies (MAFFT) before constructing the tree
### masked-aligned-rep-seqs.qza: filtered alignment. It deletes the highly variable positions
## Alpha diversity: 
### alpha_diversity_observed_features.qza: number of pure detected ASVs per sample (Richness)
### alpha_diversity_chao1.qza: richness estimator
### alpha_diversity_shannon.qza/alpha_diversity_simpson.qza: richness and uniformity estimators
### alpha_group_significance.qzv: Web visualizers of the comparison of the experimental groups (Kruskal-Wallis)
### alpha_rarefaction.qzv: graph
## Beta diversity:
### beta_diversity_braycurtis/jaccard/unifrac_unweighted/unifrac_weighted.qza: beta diversity 
### pcoa.qza: previous matrices reduced to bidimensional/tridimensional graphs
### emperor_plot.qzv: 3D visualizers
### beta_group_sig...treatment.qzv: statistical probes (PERNAMOVA/ANOSIM) calculated if the visual differences of the PCoA are statistically significant
## Core microbiome: 
### core_features_50percent.qzv/core_features_75percent.qzv: interactive lists that explain which specific bacteria are present in at least 50/75% of the samples

# taxonomy_data: 
## Taxonomic classification: 
### final_taxonomy.qza: correspondence of each ASV and its complete bacteria lineage
### final_taxonomy.qzv: interactive taxonomy visualizer. 
### final_taxonomy folder: previous files exported as plain test (.tsv)
## Frequency and abundance tables: 
### feature_table_relative.qza: abundances table converted to percentages
### feature_table_raw/feature_table relative folder: exported matrices in plain text format
### taxa-bar-plots.qzv: QIIME2 visualizer. Interactive barplots of the sample. 
## ANCOM: 
### composition-table.qza: modified version of the ASVs table with an added pseudocount
### ancom_sample_type_Basal_Vs_Pre_Surge...: visualizer of the bacteria that significantly change
### ancom_sex_differencies.qzv: interactive statistical report to identify sex differences
### ancom_treatment_response.qzv: interative report that evaluates the taxonomic changes in response


#picrust: with the functional metabolic prediction infered from the ASVs
#imported_data: with the original FASTQ files. We won't use them. 


#Phyloseq object ----
ps_ASVs <- qza_to_phyloseq(
  features = here("Docs", "Microbiota", "mapped-table-no-contaminants.qza"),
  taxonomy = here("Docs", "Microbiota", "final_taxonomy.qza"),
  tree = here("Docs", "Microbiota", "rooted-tree.qza"),
  metadata = here("Docs", "Microbiota", "Metadata_curated_RECTO.txt"))

metadata_ps_ASVs <- data.frame(sample_data(ps_ASVs))

#Generar el BB_code para que coincida con el código del proyecto de RECTO

metadata_ps_ASVs_clean <- metadata_ps_ASVs %>%
  rownames_to_column("BB_code") %>% 
  rename(moment = Sample) %>% 
  mutate(
    patient_id = sub(".*_((BT|BB)[0-9]+)_D1$", "\\1", BB_code),
    patient_id = sub("_.*", "", patient_id),
    moment = factor(moment, levels = c("basal", "pre_surgery")),
    response = factor(response, levels = c("Bad response", "Good response"))
  )

rownames(metadata_ps_ASVs_clean) <- metadata_ps_ASVs_clean$BB_code

sample_data(ps_ASVs) <- sample_data(metadata_ps_ASVs_clean)

saveRDS(ps_ASVs, file = here("Datasets","ps_ASVs.rds"))

ps_ASVs_basal <- subset_samples(ps_ASVs, moment == "basal")
saveRDS(ps_ASVs_basal, file = here("Datasets","ps_ASVs_basal.rds"))

ps_ASVs_pre_surgery <- subset_samples(ps_ASVs, moment == "pre_surgery")
saveRDS(ps_ASVs_pre_surgery, file = here("Datasets","ps_ASVs_pre_surgery.rds"))

ps_ASVs_paired_samples <- data.frame(sample_data(ps_ASVs)) %>%
  group_by(patient_id) %>%
  filter(n_distinct(moment) == 2) %>%
  ungroup() %>%
  pull(BB_code)
ps_ASVs_paired <- prune_samples(ps_ASVs_paired_samples, ps_ASVs) 

saveRDS(ps_ASVs_paired, file = here("Datasets","ps_ASVs_paired.rds"))

##Specie ----
ps_specie <- tax_glom(ps_ASVs, taxrank = "Species")
saveRDS(ps_specie, file = here("Datasets","ps_specie.rds"))

ps_specie_basal <- subset_samples(ps_specie, moment == "basal")
saveRDS(ps_specie_basal, file = here("Datasets","ps_specie_basal.rds"))

ps_specie_pre_surgery <- subset_samples(ps_specie, moment == "pre_surgery")
saveRDS(ps_specie_pre_surgery, file = here("Datasets","ps_specie_pre_surgery.rds"))

ps_specie_paired_samples <- data.frame(sample_data(ps_specie)) %>%
  group_by(patient_id) %>%
  filter(n_distinct(moment) == 2) %>%
  ungroup() %>%
  pull(BB_code)

ps_specie_paired <- prune_samples(ps_specie_paired_samples, ps_specie) 
saveRDS(ps_specie_paired, file = here("Datasets","ps_specie_paired.rds"))


##Genus ----
ps_genus <- tax_glom(ps_ASVs, taxrank = "Genus")
saveRDS(ps_genus, file = here("Datasets","ps_genus.rds"))

ps_genus_basal <- subset_samples(ps_genus, moment == "basal")
saveRDS(ps_genus_basal, file = here("Datasets","ps_genus_basal.rds"))

ps_genus_pre_surgery <- subset_samples(ps_genus, moment == "pre_surgery")
saveRDS(ps_genus_pre_surgery, file = here("Datasets","ps_genus_pre_surgery.rds"))

ps_genus_paired_samples <- data.frame(sample_data(ps_genus)) %>%
  group_by(patient_id) %>%
  filter(n_distinct(moment) == 2) %>%
  ungroup() %>%
  pull(BB_code)
ps_genus_paired <- prune_samples(ps_genus_paired_samples, ps_genus) 
saveRDS(ps_genus_paired, file = here("Datasets","ps_genus_paired.rds"))


##Family ----
ps_family <- tax_glom(ps_ASVs, taxrank = "Family")
saveRDS(ps_family, file = here("Datasets","ps_family.rds"))

ps_family_basal <- subset_samples(ps_family, moment == "basal")
saveRDS(ps_family_basal, file = here("Datasets","ps_family_basal.rds"))

ps_family_pre_surgery <- subset_samples(ps_family, moment == "pre_surgery")
saveRDS(ps_family_pre_surgery, file = here("Datasets","ps_family_pre_surgery.rds"))

ps_family_paired_samples <- data.frame(sample_data(ps_family)) %>%
  group_by(patient_id) %>%
  filter(n_distinct(moment) == 2) %>%
  ungroup() %>%
  pull(BB_code)
ps_family_paired <- prune_samples(ps_family_paired_samples, ps_family) 
saveRDS(ps_family_paired, file = here("Datasets","ps_family_paired.rds"))


##Phylum ----
ps_phylum <- tax_glom(ps_ASVs, taxrank = "Phylum")
saveRDS(ps_phylum, file = here("Datasets","ps_phylum.rds"))

ps_phylum_basal <- subset_samples(ps_phylum, moment == "basal")
saveRDS(ps_phylum_basal, file = here("Datasets","ps_phylum_basal.rds"))

ps_phylum_pre_surgery <- subset_samples(ps_phylum, moment == "pre_surgery")
saveRDS(ps_phylum_pre_surgery, file = here("Datasets","ps_phylum_pre_surgery.rds"))


#1. Phylogenetic tree (MAFFT + FastTree) ----
  ##Faith's Phylogenetic Diversity----

#2. Alpha rarefaction curves ----

#3. Core diversity metrics ----
##a) Alpha-diversity ----
##b) Beta-diversity ----

#4. Core microbiome analysis ----

#5. Dysbiosis analysis ----

#6. ANCOMBC2 differential abundance analysis ----

##Functions------

###Differential analyses-----

run_ancombc2 <- function(ps, formula_var, grupo_var, type = NULL){
  if(is.null(type)){
    out = ancombc2(
      data = ps, 
      fix_formula = formula_var,
      p_adj_method = "fdr",
      prv_cut = 0.10,
      group = grupo_var,
      struc_zero = TRUE,
      neg_lb = TRUE,
      alpha = 0.05,
      pseudo_sens = TRUE)
    return(out)
    }
  if(type == "paired"){
    out <- ancombc2(
      data = ps, 
      fix_formula = formula_var,
      rand_formula = "(1 | patient_id)",
      p_adj_method = "fdr",
      prv_cut = 0.10,
      group = grupo_var,
      struc_zero = TRUE,
      neg_lb = TRUE,
      alpha = 0.05,
      pseudo_sens = TRUE)
    return(out)
  }
}

###Generate data table------
process_ancombc2 <- function(ancom_obj, ps, type = NULL, target_var = "response", solo_sig = TRUE) {
  df_res   <- ancom_obj$res
  df_zeros <- ancom_obj$zero_ind         
  cols_lfc <- colnames(df_res)[grep("^lfc_", colnames(df_res))] 
  
  # 1. Identificar columna LFC de manera dinámica basada en target_var
  if(is.null(type)){
    col_lfc_target <- cols_lfc[grep(target_var, cols_lfc)]  
    col_lfc_target <- col_lfc_target[!grepl("Intercept", col_lfc_target)][1]
  }     
  
  if(!is.null(type) && type == "paired"){
    # Para pareados con interacción o múltiples variables, busca el target_var o la interacción ":"
    col_lfc_target <- cols_lfc[grep(target_var, cols_lfc)]
    if(length(grep(":", col_lfc_target)) > 0) {
      col_lfc_target <- col_lfc_target[grep(":", col_lfc_target)][1]
    } else {
      col_lfc_target <- col_lfc_target[1]
    }
  }      
  
  # Si no encuentra columna, lanzar un aviso claro
  if(is.na(col_lfc_target) || length(col_lfc_target) == 0) {
    stop(paste("No se encontró ninguna columna LFC que coincida con la variable:", target_var))
  }
  
  suffix  <- sub("^lfc_", "", col_lfc_target)      
  col_lfc  <- paste0("lfc_", suffix)   
  col_se   <- paste0("se_", suffix)   
  col_w    <- paste0("W_", suffix)   
  col_p    <- paste0("p_", suffix)   
  col_q    <- paste0("q_", suffix)   
  col_diff <- paste0("diff_", suffix)      
  
  if (!col_q %in% colnames(df_res)) {
    suffix_clean <- gsub(":", "_", suffix)     
    col_q    <- paste0("q_", suffix_clean)     
    col_diff <- paste0("diff_", suffix_clean)     
    col_se   <- paste0("se_", suffix_clean)     
    col_w    <- paste0("W_", suffix_clean)     
    col_p    <- paste0("p_", suffix_clean)
  }     
  
  # 2. Prevalencias dinámicas usando target_var
  ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))       
  df_melted <- psmelt(ps_rel)           
  
  df_percentages <- df_melted %>%         
    group_by(OTU, !!sym(target_var)) %>%      
    summarise(Prevalence = round((sum(Abundance > 0) / n()) * 100, 1), .groups = "drop") %>%  
    pivot_wider(names_from = !!sym(target_var), values_from = Prevalence, names_prefix = "Prev_Pct_")   
  
  # 3. Identificar las categorías (niveles) reales de la variable en df_zeros
  cols_zero_target <- colnames(df_zeros)[grep(target_var, colnames(df_zeros))]
  
  if(length(cols_zero_target) < 2) {
    # Si ANCOM-BC2 solo generó una columna de cero estructural para el grupo de referencia
    col_zero_1 <- cols_zero_target[1]
    col_zero_2 <- col_zero_1 # Evitamos que rompa asignando la misma temporalmente
  } else {
    col_zero_1 <- cols_zero_target[1]
    col_zero_2 <- cols_zero_target[2]
  }
  
  # SUBFUNCIÓN DE LIMPIEZA: Corrige cadenas como "structural_zero_Sex=Female" -> "Female"
  clean_cat_name <- function(col_name, var) {
    name <- sub("^structural_zero", "", col_name) # Remueve prefijo estructural
    name <- sub(paste0("^", var), "", name)        # Remueve el nombre de la variable (ej: Sex)
    name <- gsub("[()=]", "", name)              # Limpia símbolos sobrantes como '=' o '_'
    return(name)
  }
  
  # Nombres limpios finales para las categorías (ej: "Male", "Female" o "Good response")
  cat_1 <- clean_cat_name(col_zero_1, target_var)
  cat_2 <- clean_cat_name(col_zero_2, target_var)
  
  res <- df_res %>% 
    dplyr::select(
      taxon, 
      LFC = !!sym(col_lfc), 
      SE = !!sym(col_se), 
      W = !!sym(col_w), 
      P_val = !!sym(col_p), 
      Q_val = !!sym(col_q), 
      Diff = !!sym(col_diff)) %>%
    left_join(df_zeros, by = "taxon") %>%
    left_join(df_percentages, by = c("taxon" = "OTU"))
  
  tabla_taxonomia <- as.data.frame(tax_table(ps)) %>% rownames_to_column("taxon")
  
  # 4. Construcción dinámica de Biomarker_Status basándonos en las categorías reales (CORREGIDO)
  res_final <- res %>%
    mutate(
      Zero_Cat1 = !!sym(col_zero_1),
      Zero_Cat2 = !!sym(col_zero_2)) %>%
    mutate(
      Biomarker_Status = case_when(
        Zero_Cat1 == TRUE ~ paste("Structural Zero in", cat_1),
        Zero_Cat2 == TRUE ~ paste("Structural Zero in", cat_2),
        as.logical(Diff) == TRUE & LFC > 0 ~ paste("Enriched in", cat_1),
        as.logical(Diff) == TRUE & LFC < 0 ~ paste("Enriched in", cat_2),
        TRUE ~ "Not Significant")) %>%
    mutate(
      LFC   = ifelse(Zero_Cat1 == TRUE | Zero_Cat2 == TRUE, NA, LFC),
      SE    = ifelse(Zero_Cat1 == TRUE | Zero_Cat2 == TRUE, NA, SE),
      W     = ifelse(Zero_Cat1 == TRUE | Zero_Cat2 == TRUE, NA, W),
      P_val = ifelse(Zero_Cat1 == TRUE | Zero_Cat2 == TRUE, NA, P_val),
      Q_val = ifelse(Zero_Cat1 == TRUE | Zero_Cat2 == TRUE, NA, Q_val),
      Diff  = ifelse(Zero_Cat1 == TRUE | Zero_Cat2 == TRUE, TRUE, Diff)) %>%
    left_join(tabla_taxonomia, by = "taxon")
  
  # 5. Tratamiento de taxonomía (Mantiene tu lógica original intacta)
  col_especie <- colnames(res_final)[grep("^species$", colnames(res_final), ignore.case = TRUE)]
  col_genero  <- colnames(res_final)[grep("^genus$", colnames(res_final), ignore.case = TRUE)]
  col_familia <- colnames(res_final)[grep("^family$", colnames(res_final), ignore.case = TRUE)]
  
  id_tecnico_backup <- res_final$taxon
  
  if(length(col_especie) > 0 && !all(is.na(res_final[[col_especie[1]]]))){
    res_final$taxon <- res_final[[col_especie[1]]]} 
  else if (length(col_genero) > 0 && !all(is.na(res_final[[col_genero[1]]]))){
    res_final$taxon <- res_final[[col_genero[1]]]} 
  else if (length(col_familia) > 0 && !all(is.na(res_final[[col_familia[1]]]))){
    res_final$taxon <- res_final[[col_familia[1]]]}
  
  res_final <- res_final %>%
    mutate(taxon = ifelse(is.na(taxon) | taxon == "" | grepl("__$", taxon), id_tecnico_backup, taxon))
  
  # 6. Selección final dinámica de columnas de prevalencia
  col_prev_1 <- colnames(df_percentages)[2] # Primera categoría de prevalencia
  col_prev_2 <- colnames(df_percentages)[3] # Segunda categoría de prevalencia
  
  res_final <- res_final %>%
    select(
      Taxon = taxon, 
      Biomarker_Status,
      LFC, 
      Q_val, 
      !!sym(col_prev_1), 
      !!sym(col_prev_2), 
      Diff)
  
  if (solo_sig) {
    res_final <- res_final %>% 
      dplyr::filter(Diff == TRUE)}
  
  return(res_final)
}

##Load files-----

ps_ASVs_basal <- readRDS(
  here("Datasets", "ps_ASVs_basal.rds"))
ps_ASVs_pre_surgery <- readRDS(
  here("Datasets", "ps_ASVs_pre_surgery.rds"))
ps_ASVs_paired <- readRDS(
  here("Datasets", "ps_ASVs_paired.rds"))

ps_specie_basal <- readRDS(
  here("Datasets", "ps_specie_basal.rds"))
ps_specie_pre_surgery <- readRDS(
  here("Datasets", "ps_specie_pre_surgery.rds"))
ps_specie_paired <- readRDS(
  here("Datasets", "ps_specie_paired.rds"))

ps_genus_basal <- readRDS(
  here("Datasets", "ps_genus_basal.rds"))
ps_genus_pre_surgery <- readRDS(
  here("Datasets", "ps_genus_pre_surgery.rds"))
ps_genus_paired <- readRDS(
  here("Datasets", "ps_genus_paired.rds"))

ps_family_basal <- readRDS(
  here("Datasets", "ps_family_basal.rds"))
ps_family_pre_surgery <- readRDS(
  here("Datasets", "ps_family_pre_surgery.rds"))
ps_family_paired <- readRDS(
  here("Datasets", "ps_family_paired.rds"))

ps_phylum <- readRDS(
  here("Datasets", "ps_phylum.rds"))
ps_phylum_basal <- readRDS(
  here("Datasets", "ps_phylum_basal.rds"))
ps_phylum_pre_surgery <- readRDS(
  here("Datasets", "ps_phylum_pre_surgery.rds"))

##According sex-----

#Primero evaluar si hay diferencias entre sexos que justifiquen el ajuste

###Specie------
ancombc2_specie_basal_sex <- run_ancombc2(ps_specie_basal, "Sex", "Sex")
ancombc2_specie_pre_surgery_sex <- run_ancombc2(ps_specie_pre_surgery, "Sex", "Sex")
ancombc2_specie_paired_sex <- run_ancombc2(ps_specie_paired, "Sex + moment", "Sex", type = "paired")

ancombc2_df_specie_basal_sex <- process_ancombc2(ancombc2_specie_basal_sex, ps_specie_basal, target_var = "Sex")
saveRDS(ancombc2_df_specie_basal_sex, file = here("Datasets", "ancombc2_df_specie_basal_sex.rds"))
saveRDS(ancombc2_specie_basal_sex, file = here("Datasets", "ancombc2_specie_basal_sex.rds"))

ancombc2_df_specie_pre_surgery_sex <- process_ancombc2(ancombc2_specie_pre_surgery_sex, ps_specie_pre_surgery, target_var = "Sex")
saveRDS(ancombc2_df_specie_pre_surgery_sex, file = here("Datasets", "ancombc2_df_specie_pre_surgery_sex.rds"))
saveRDS(ancombc2_specie_pre_surgery_sex, file = here("Datasets", "ancombc2_specie_pre_surgery_sex.rds"))

ancombc2_df_specie_paired_sex <- process_ancombc2(ancombc2_specie_paired_sex, ps_specie_paired, type = "paired", target_var = "Sex")
saveRDS(ancombc2_df_specie_paired_sex, file = here("Datasets", "ancombc2_df_specie_paired_sex.rds"))
saveRDS(ancombc2_specie_paired_sex, file = here("Datasets", "ancombc2_specie_paired_sex.rds"))

###Genus-----

ancombc2_genus_basal_sex <- run_ancombc2(ps_genus_basal, "Sex", "Sex")
ancombc2_genus_pre_surgery_sex <- run_ancombc2(ps_genus_pre_surgery, "Sex", "Sex")
ancombc2_genus_paired_sex <- run_ancombc2(ps_genus_paired, "Sex + moment", "Sex", type = "paired")

ancombc2_df_genus_basal_sex <- process_ancombc2(ancombc2_genus_basal_sex, ps_genus_basal, target_var = "Sex")
saveRDS(ancombc2_df_genus_basal_sex, file = here("Datasets", "ancombc2_df_genus_basal_sex.rds"))
saveRDS(ancombc2_genus_basal_sex, file = here("Datasets", "ancombc2_genus_basal_sex.rds"))

ancombc2_df_genus_pre_surgery_sex <- process_ancombc2(ancombc2_genus_pre_surgery_sex, ps_genus_pre_surgery, target_var = "Sex")
saveRDS(ancombc2_df_genus_pre_surgery_sex, file = here("Datasets", "ancombc2_df_genus_pre_surgery_sex.rds"))
saveRDS(ancombc2_genus_pre_surgery_sex, file = here("Datasets", "ancombc2_genus_pre_surgery_sex.rds"))

ancombc2_df_genus_paired_sex <- process_ancombc2(ancombc2_genus_paired_sex, ps_genus_paired, type = "paired", target_var = "Sex")
saveRDS(ancombc2_df_genus_paired_sex, file = here("Datasets", "ancombc2_df_genus_paired_sex.rds"))
saveRDS(ancombc2_genus_paired_sex, file = here("Datasets", "ancombc2_genus_paired_sex.rds"))

###Family----

ancombc2_family_basal_sex <- run_ancombc2(ps_family_basal, "Sex", "Sex")
ancombc2_family_pre_surgery_sex <- run_ancombc2(ps_family_pre_surgery, "Sex", "Sex")
ancombc2_family_paired_sex <- run_ancombc2(ps_family_paired, "Sex + moment", "Sex", type = "paired")

ancombc2_df_family_basal_sex <- process_ancombc2(ancombc2_family_basal_sex, ps_family_basal, target_var = "Sex")
saveRDS(ancombc2_df_family_basal_sex, file = here("Datasets", "ancombc2_df_family_basal_sex.rds"))
saveRDS(ancombc2_family_basal_sex, file = here("Datasets", "ancombc2_family_basal_sex.rds"))

ancombc2_df_family_pre_surgery_sex <- process_ancombc2(ancombc2_family_pre_surgery_sex, ps_family_pre_surgery, target_var = "Sex")
saveRDS(ancombc2_df_family_pre_surgery_sex, file = here("Datasets", "ancombc2_df_family_pre_surgery_sex.rds"))
saveRDS(ancombc2_family_pre_surgery_sex, file = here("Datasets", "ancombc2_family_pre_surgery_sex.rds"))

ancombc2_df_family_paired_sex <- process_ancombc2(ancombc2_family_paired_sex, ps_family_paired, type = "paired", target_var = "Sex")
saveRDS(ancombc2_df_family_paired_sex, file = here("Datasets", "ancombc2_df_family_paired_sex.rds"))
saveRDS(ancombc2_family_paired_sex, file = here("Datasets", "ancombc2_family_paired_sex.rds"))

##According response------
#NOTA: after confirm differences between sexes, all comparisons were adjusted by sex with the exception of paired comparison
#because the sample size is not enough to assess the interaction moment:response with the adjustment by sex. 

ancombc2_specie_basal <- run_ancombc2(ps_specie_basal, "response + Sex", "response")
ancombc2_specie_pre_surgery <- run_ancombc2(ps_specie_pre_surgery, "response + Sex", "response")
ancombc2_specie_paired <- run_ancombc2(ps_specie_paired, "moment * response", "response", type = "paired")

ancombc2_genus_basal <- run_ancombc2(ps_genus_basal, "response + Sex", "response")
ancombc2_genus_pre_surgery <- run_ancombc2(ps_genus_pre_surgery, "response + Sex", "response")
ancombc2_genus_paired <- run_ancombc2(ps_genus_paired, "moment * response", "response", type = "paired")

ancombc2_family_basal <- run_ancombc2(ps_family_basal, "response + Sex", "response")
ancombc2_family_pre_surgery <- run_ancombc2(ps_family_pre_surgery, "response + Sex", "response")
ancombc2_family_paired <- run_ancombc2(ps_family_paired, "moment * response", "response", type = "paired")

ancombc2_phylum_basal <- run_ancombc2(ps_phylum_basal, "response + Sex", "response")
ancombc2_phylum_pre_surgery <- run_ancombc2(ps_phylum_pre_surgery, "response + Sex", "response")


# process_ancombc2_irene <- function(ancom_obj, ps, type = NULL, solo_sig = TRUE) {
#   df_res   <- ancom_obj$res
#   df_zeros <- ancom_obj$zero_ind
#   cols_lfc <- colnames(df_res)[grep("^lfc_", colnames(df_res))]
# 
#   if(is.null(type)){
#     col_lfc_target <- cols_lfc[grep("response", cols_lfc)]
#     col_lfc_target <- col_lfc_target[!grepl("Sex|Intercept", col_lfc_target)][1]}
# 
#   if(!is.null(type) && type == "paired"){
#     col_lfc_target <- cols_lfc[grep(":", cols_lfc)][1]}
# 
#   suffix <- sub("^lfc_", "", col_lfc_target)
#   col_lfc  <- paste0("lfc_", suffix)
#   col_se   <- paste0("se_", suffix)
#   col_w    <- paste0("W_", suffix)
#   col_p    <- paste0("p_", suffix)
#   col_q    <- paste0("q_", suffix)
#   col_diff <- paste0("diff_", suffix)
# 
#   if (!col_q %in% colnames(df_res)) {
#     suffix_clean <- gsub(":", "_", suffix)
#     col_q    <- paste0("q_", suffix_clean)
#     col_diff <- paste0("diff_", suffix_clean)
#     col_se   <- paste0("se_", suffix_clean)
#     col_w    <- paste0("W_", suffix_clean)
#     col_p    <- paste0("p_", suffix_clean)}
# 
#   ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
#   df_melted <- psmelt(ps_rel)
#   df_percentages <- df_melted %>%
#     group_by(OTU, response) %>%
#     summarise(Prevalence = round((sum(Abundance > 0) / n()) * 100, 1), .groups = "drop") %>%
#     pivot_wider(names_from = response, values_from = Prevalence, names_prefix = "Prev_Pct_")
# 
#   if(!"Prev_Pct_Good response" %in% colnames(df_percentages)) df_percentages$`Prev_Pct_Good response` <- 0
#   if(!"Prev_Pct_Bad response" %in% colnames(df_percentages))  df_percentages$`Prev_Pct_Bad response`  <- 0
# 
#   res <- df_res %>%
#     dplyr::select(
#       taxon,
#       LFC = !!sym(col_lfc),
#       SE = !!sym(col_se),
#       W = !!sym(col_w),
#       P_val = !!sym(col_p),
#       Q_val = !!sym(col_q),
#       Diff = !!sym(col_diff)) %>%
#     left_join(df_zeros, by = "taxon") %>%
#     left_join(df_percentages, by = c("taxon" = "OTU"))
# 
#   col_zero_bad  <- colnames(df_zeros)[grep("Bad response", colnames(df_zeros))][1]
#   col_zero_good <- colnames(df_zeros)[grep("Good response", colnames(df_zeros))][1]
# 
#   tabla_taxonomia <- as.data.frame(tax_table(ps)) %>% rownames_to_column("taxon")
# 
#   res_final <- res %>%
#     mutate(
#       Zero_Bad  = !!sym(col_zero_bad),
#       Zero_Good = !!sym(col_zero_good)) %>%
#     mutate(
#       Biomarker_Status = case_when(
#         Zero_Bad  == TRUE ~ "Structural Zero in Non-Responders",
#         Zero_Good == TRUE ~ "Structural Zero in Responders",
#         as.logical(Diff) == TRUE & LFC > 0 ~ "Enriched in Responders",
#         as.logical(Diff) == TRUE & LFC < 0 ~ "Enriched in Non-Responders",
#         TRUE ~ "Not Significant")) %>%
#     mutate(
#       LFC   = ifelse(Zero_Bad == TRUE | Zero_Good == TRUE, NA, LFC),
#       SE    = ifelse(Zero_Bad == TRUE | Zero_Good == TRUE, NA, SE),
#       W     = ifelse(Zero_Bad == TRUE | Zero_Good == TRUE, NA, W),
#       P_val = ifelse(Zero_Bad == TRUE | Zero_Good == TRUE, NA, P_val),
#       Q_val = ifelse(Zero_Bad == TRUE | Zero_Good == TRUE, NA, Q_val),
#       Diff  = ifelse(Zero_Bad == TRUE | Zero_Good == TRUE, TRUE, Diff)) %>%
#     left_join(tabla_taxonomia, by = "taxon")
# 
#   col_especie <- colnames(res_final)[grep("^species$", colnames(res_final), ignore.case = TRUE)]
#   col_genero  <- colnames(res_final)[grep("^genus$", colnames(res_final), ignore.case = TRUE)]
#   col_familia <- colnames(res_final)[grep("^family$", colnames(res_final), ignore.case = TRUE)]
# 
#   id_tecnico_backup <- res_final$taxon
# 
#   if(length(col_especie) > 0 && !all(is.na(res_final[[col_especie[1]]]))){
#     res_final$taxon <- res_final[[col_especie[1]]]}
#   else if (length(col_genero) > 0 && !all(is.na(res_final[[col_genero[1]]]))){
#     res_final$taxon <- res_final[[col_genero[1]]]}
#   else if (length(col_familia) > 0 && !all(is.na(res_final[[col_familia[1]]]))){
#     res_final$taxon <- res_final[[col_familia[1]]]}
# 
#   res_final <- res_final %>%
#     mutate(taxon = ifelse(is.na(taxon) | taxon == "" | grepl("__$", taxon), id_tecnico_backup, taxon))
# 
#   res_final <- res_final %>%
#     select(
#       Taxon = taxon,
#       Biomarker_Status,
#       LFC,
#       Q_val,
#       `Prevalence_Good_(%)` = `Prev_Pct_Good response`,
#       `Prevalence_Bad_(%)`  = `Prev_Pct_Bad response`,
#       Diff)
# 
#   if (solo_sig) {
#     res_final <- res_final %>%
#       dplyr::filter(Diff == TRUE)}
#   return(res_final)}

ancombc2_df_specie_basal <- process_ancombc2(ancombc2_specie_basal, ps_specie_basal)
saveRDS(ancombc2_df_specie_basal, file = here("Datasets", "ancombc2_df_specie_basal.rds"))
saveRDS(ancombc2_specie_basal, file = here("Datasets", "ancombc2_specie_basal.rds"))

ancombc2_df_specie_pre_surgery <- process_ancombc2(ancombc2_specie_pre_surgery, ps_specie_pre_surgery)
saveRDS(ancombc2_df_specie_pre_surgery, file = here("Datasets", "ancombc2_df_specie_pre_surgery.rds"))
saveRDS(ancombc2_specie_pre_surgery, file = here("Datasets", "ancombc2_specie_pre_surgery.rds"))

ancombc2_df_specie_paired <- process_ancombc2(ancombc2_specie_paired, ps_specie_paired, type = "paired")
saveRDS(ancombc2_df_specie_paired, file = here("Datasets", "ancombc2_df_specie_paired.rds"))
saveRDS(ancombc2_specie_paired, file = here("Datasets", "ancombc2_specie_paired.rds"))

ancombc2_df_genus_basal <- process_ancombc2(ancombc2_genus_basal, ps_genus_basal)
saveRDS(ancombc2_df_genus_basal, file = here("Datasets", "ancombc2_df_genus_basal.rds"))
saveRDS(ancombc2_genus_basal, file = here("Datasets", "ancombc2_genus_basal.rds"))

ancombc2_df_genus_pre_surgery <- process_ancombc2(ancombc2_genus_pre_surgery, ps_genus_pre_surgery)
saveRDS(ancombc2_df_genus_pre_surgery, file = here("Datasets", "ancombc2_df_genus_pre_surgery.rds"))
saveRDS(ancombc2_genus_pre_surgery, file = here("Datasets", "ancombc2_genus_pre_surgery.rds"))

ancombc2_df_genus_paired <- process_ancombc2(ancombc2_genus_paired, ps_genus_paired, type = "paired")
saveRDS(ancombc2_df_genus_paired, file = here("Datasets", "ancombc2_df_genus_paired.rds"))
saveRDS(ancombc2_genus_paired, file = here("Datasets", "ancombc2_genus_paired.rds"))

ancombc2_df_family_basal <- process_ancombc2(ancombc2_family_basal, ps_family_basal)
saveRDS(ancombc2_df_family_basal, file = here("Datasets", "ancombc2_df_family_basal.rds"))
saveRDS(ancombc2_family_basal, file = here("Datasets", "ancombc2_family_basal.rds"))

ancombc2_df_family_pre_surgery <- process_ancombc2(ancombc2_family_pre_surgery, ps_family_pre_surgery)
saveRDS(ancombc2_df_family_pre_surgery, file = here("Datasets", "ancombc2_df_family_pre_surgery.rds"))
saveRDS(ancombc2_family_pre_surgery, file = here("Datasets", "ancombc2_family_pre_surgery.rds"))

ancombc2_df_phylum_basal <- process_ancombc2(ancombc2_phylum_basal, ps_phylum_basal)
saveRDS(ancombc2_df_phylum_basal, file = here("Datasets", "ancombc2_df_phylum_basal.rds"))
saveRDS(ancombc2_phylum_basal, file = here("Datasets", "ancombc2_phylum_basal.rds"))

ancombc2_df_phylum_pre_surgery <- process_ancombc2(ancombc2_phylum_pre_surgery, ps_phylum_pre_surgery)
saveRDS(ancombc2_df_phylum_pre_surgery, file = here("Datasets", "ancombc2_df_phylum_pre_surgery.rds"))
saveRDS(ancombc2_phylum_pre_surgery, file = here("Datasets", "ancombc2_phylum_pre_surgery.rds"))


#7. PICRUSt2 functional metagenome prediction ----

##Nearest Sequence Taxon Index (NSTI)----

###Load files----
nsti_raw <- read_tsv(
  here("Docs", "Microbiota", "combined_marker_predicted_and_nsti.tsv.gz"))

ps_specie <- readRDS(
  here("Datasets", "ps_specie.rds"))

#Calcular la abundancia relativa de las muestras a partir de conteos absolutos
otu_metadata <- as.data.frame(otu_table(ps_specie))
otu_metadata_rel <- apply(otu_metadata, 2, function(x) x/sum(x)) %>%
  as.data.frame() %>%
  rownames_to_column("sequence")

#Añadir la abundancia relativa a las secuencias identificadas
nsti_mapped <- nsti_raw %>%
  select(sequence, metadata_NSTI) %>%
  left_join(otu_metadata_rel, by = "sequence")

#Generar nuestro sample_id y añadir NSTI_weighted (sumatoria de la abund. rel * NSTI de la basteria)
patients <- colnames(otu_metadata)
nsti_patient <- data.frame(sample_id = patients, NSTI_weighted = NA)

for (i in seq_along(patients)) {
  patient <- patients[i]
  nsti_patient$NSTI_weighted[i] <- sum(nsti_mapped$metadata_NSTI * nsti_mapped[[patient]], na.rm = TRUE)}

metadata_clean_df <- data.frame(sample_data(ps_specie))
if (!"sample_id" %in% colnames(metadata_clean_df)) {
  metadata_clean_df <- metadata_clean_df %>% rownames_to_column("sample_id")}

nsti_final <- nsti_patient %>%
  left_join(metadata_clean_df, by = "sample_id")

write_xlsx(nsti_final, here("Datasets", "nsti_final.xlsx"))


##Metacyc - Metabolic pathways----

###Load files------
picrust_matrix <- read_tsv(
  here("Docs", "Microbiota", "path_abun_unstrat.tsv.gz"))

picrust_dictionaire <- pathway_annotation(
  file = here("Docs", "Microbiota", "path_abun_unstrat.tsv.gz"),
  pathway = "MetaCyc")

data("metacyc_to_ec_reference", package = "ggpicrust2", envir = environment())
data("ko_to_kegg_reference", package = "ggpicrust2", envir = environment())


metacyc_kegg <- metacyc_to_ec_reference %>%
  mutate(
    ec_clean = sub(";.*", "", ec_numbers),
    ec_clean = paste0("EC:", ec_clean)) %>%
  left_join(ko_to_kegg_reference %>%
              select(ec_number, category_macro = pathway_name) %>%
              distinct(ec_number, .keep_all = TRUE),
            by = c("ec_clean" = "ec_number")) %>%
  select(pathway, group = category_macro)

###ANCOMBC matrix------
#Se le asigna a Kingdom, "Metagenome" para que la matriz tenga el formato de ANCOMBC
tax_matrix_picrust <- picrust_dictionaire %>%
  select(pathway, description) %>%
  left_join(metacyc_kegg %>%
              select(pathway, group) %>%
              distinct(pathway, .keep_all = TRUE)
            , by = "pathway") %>%
  distinct(pathway, .keep_all = TRUE) %>%
  column_to_rownames("pathway") %>%
  mutate(
    Kingdom = "Metagenome", 
    Phylum = ifelse(is.na(group) | group == "NA", "Unclassified Function", group), 
    Class = Phylum, 
    Order = Phylum, Family = Phylum, Genus = Phylum, 
    Species = description) %>%
  as.matrix()


otu_mat_picrust <- picrust_dictionaire %>%
  select(-description) %>%
  column_to_rownames("pathway") %>%
  as.matrix()

metadata_picrust <- metadata_ps_ASVs_clean[colnames(otu_mat_picrust), , drop = FALSE]

###ANCOMBC object------

ps_picrust <- phyloseq(
  otu_table(otu_mat_picrust, taxa_are_rows = TRUE),
  tax_table(tax_matrix_picrust),
  sample_data(metadata_picrust))
saveRDS(ps_picrust, file = here("Datasets", "ps_picrust.rds"))

ps_picrust_basal <- subset_samples(ps_picrust, moment == "basal")
saveRDS(ps_picrust_basal, file = here("Datasets", "ps_picrust_basal.rds"))

ps_picrust_pre_surgery <- subset_samples(ps_picrust, moment == "pre_surgery")
saveRDS(ps_picrust_pre_surgery, file = here("Datasets", "ps_picrust_pre_surgery.rds"))

tax_table(ps_picrust)

##Function picrust----

run_ancombc_picrust <- function(ps, formula = "response"){
  ancombc2(
    data = ps,
    fix_formula = formula, 
    p_adj_method = "fdr",
    prv_cut = 0.10,
    group = "response", 
    struc_zero = TRUE,
    neg_lb = TRUE,
    alpha = 0.05
  )
}

ancombc_picrust_basal <- run_ancombc_picrust(ps_picrust_basal)
ancombc_picrust_basal_adjSex <- run_ancombc_picrust(ps_picrust_basal, "response + Sex")
saveRDS(ancombc_picrust_basal, here("Datasets", "ancombc_picrust_basal.rds"))
saveRDS(ancombc_picrust_basal_adjSex, here("Datasets", "ancombc_picrust_basal_adjSex.rds"))

ancombc_picrust_pre_surgery <- run_ancombc_picrust(ps_picrust_pre_surgery)
ancombc_picrust_pre_surgery_adjSex <- run_ancombc_picrust(ps_picrust_pre_surgery, "response + Sex")
saveRDS(ancombc_picrust_pre_surgery, here("Datasets", "ancombc_picrust_pre_surgery.rds"))
saveRDS(ancombc_picrust_pre_surgery_adjSex, here("Datasets", "ancombc_picrust_pre_surgery_adjSex.rds"))

process_ancombc_picrust <- function(ancom_obj, ps_obj){
  df_res <- ancom_obj$res
  df_zero <- ancom_obj$zero_ind
  
  cols_lfc <- colnames(df_res)[grep("^lfc_", colnames(df_res))]
  col_lfc_target <- cols_lfc[grep("response", cols_lfc)]
  col_lfc_target <- col_lfc_target[!grepl("Sex|Intercept", col_lfc_target)][1]
  
  suffix <- sub("^lfc_", "", col_lfc_target)
  col_lfc  <- paste0("lfc_", suffix)
  col_q    <- paste0("q_", suffix)
  col_diff <- paste0("diff_", suffix)
  
  if (!col_q %in% colnames(df_res)) {
    suffix_clean <- gsub(":", "_", suffix)
    col_q    <- paste0("q_", suffix_clean)
    col_diff <- paste0("diff_", suffix_clean)}
  
  col_zero_bad  <- colnames(df_zero)[grep("Bad", colnames(df_zero), ignore.case = TRUE)][1]
  col_zero_good <- colnames(df_zero)[grep("Good", colnames(df_zero), ignore.case = TRUE)][1]
  
  sig_pathways <- df_res %>%
    select(
      Pathway = taxon, 
      LFC = !!sym(col_lfc),
      Q_val = !!sym(col_q),
      Diff = !!sym(col_diff)) %>%
    left_join(df_zero, by = c("Pathway" = "taxon")) %>%
    mutate(
      Biomarker_Status = case_when(
        !!sym(col_zero_bad)  == TRUE ~ "Structural Zero in Non-Responders",
        !!sym(col_zero_good) == TRUE ~ "Structural Zero in Responders",
        as.logical(Diff) == TRUE & LFC > 0 ~ "Enriched in Responders",
        as.logical(Diff) == TRUE & LFC < 0 ~ "Enriched in Non-Responders",
        TRUE ~ "Not Significant")) %>%
    filter(Diff == TRUE | Biomarker_Status %in% c("Structural Zero in Non-Responders", "Structural Zero in Responders")) %>%
    select(Pathway, Biomarker_Status, LFC, Q_val)
  
  picrust_dictionaire <- data.frame(tax_table(ps_obj)) %>%
    rownames_to_column("Pathway") %>%
    select(Pathway, Supercategory = Phylum, Description = Species)
  
  sig_pathways_final <- sig_pathways %>%
    left_join(picrust_dictionaire, by = "Pathway") %>%
    mutate(Description = coalesce(Description, Pathway)) %>%
    mutate(Description = ifelse(Description == "NA" | is.na(Description), Pathway, Description)) %>%
    select(Pathway, Biomarker_Status, LFC, Q_val, Description, Supercategory) %>%
    arrange(desc(abs(LFC)))
    
  return(sig_pathways_final)}

ancombc_picrust_df_basal <- process_ancombc_picrust(ancombc_picrust_basal, ps_picrust_basal)
ancombc_picrust_df_basal_adjSex <- process_ancombc_picrust(ancombc_picrust_basal_adjSex, ps_picrust_basal)
saveRDS(ancombc_picrust_df_basal, here("Datasets", "ancombc_df_picrust_basal.rds"))
saveRDS(ancombc_picrust_df_basal_adjSex, here("Datasets", "ancombc_picrust_df_basal_adjSex.rds"))

ancombc_picrust_df_pre_surgery <- process_ancombc_picrust(ancombc_picrust_pre_surgery, ps_picrust_pre_surgery)
ancombc_picrust_df_pre_surgery_adjSex <- process_ancombc_picrust(ancombc_picrust_pre_surgery_adjSex, ps_picrust_pre_surgery)
saveRDS(ancombc_picrust_df_pre_surgery, here("Datasets", "ancombc_df_picrust_pre_surgery.rds"))
saveRDS(ancombc_picrust_pre_surgery_adjSex, here("Datasets", "ancombc_picrust_pre_surgery_adjSex.rds"))

##KEGG KO----

###Load files-----

Sys.setenv("VROOM_CONNECTION_SIZE" = 131072 * 2)
kegg_matrix_raw <- read_tsv(here("Docs", "Microbiota", "KO_metagenome_out", "pred_metagenome_unstrat.tsv.gz"))

otu_mat_kegg <- kegg_matrix_raw %>%
  mutate(`function` = sub("ko:", "", `function`)) %>%
  distinct(`function`, .keep_all = TRUE) %>%
  column_to_rownames("function") %>%
  as.matrix()

data("ko_to_kegg_reference", package = "ggpicrust2", envir = environment())

kegg_features <- data.frame(ko_id = rownames(otu_mat_kegg))

###Functions KEGG-----

process_ancombc_kegg <- function(ancom_obj, ps_obj){
  df_res  <- ancom_obj$res
  df_zero <- ancom_obj$zero_ind
  
  cols_lfc <- colnames(df_res)[grep("^lfc_", colnames(df_res))]
  col_lfc_target <- cols_lfc[grep("response", cols_lfc)]
  col_lfc_target <- col_lfc_target[!grepl("Sex|Intercept", col_lfc_target)][1]
  
  suffix   <- sub("^lfc_", "", col_lfc_target)
  col_lfc  <- paste0("lfc_", suffix)
  col_q    <- paste0("q_", suffix)
  col_diff <- paste0("diff_", suffix)
  
  if (!col_q %in% colnames(df_res)) {
    suffix_clean <- gsub(":", "_", suffix)
    col_q    <- paste0("q_", suffix_clean)
    col_diff <- paste0("diff_", suffix_clean)}
  
  col_zero_bad  <- colnames(df_zero)[grep("Bad", colnames(df_zero), ignore.case = TRUE)][1]
  col_zero_good <- colnames(df_zero)[grep("Good", colnames(df_zero), ignore.case = TRUE)][1]
  
  sig_features <- df_res %>%
    select(
      KO_Id = taxon, 
      LFC = !!sym(col_lfc),
      Q_val = !!sym(col_q),
      Diff = !!sym(col_diff)) %>%
    left_join(df_zero, by = c("KO_Id" = "taxon")) %>%
    mutate(
      Biomarker_Status = case_when(
        !!sym(col_zero_bad)  == TRUE ~ "Structural Zero in Non-Responders",
        !!sym(col_zero_good) == TRUE ~ "Structural Zero in Responders",
        as.logical(Diff) == TRUE & LFC > 0 ~ "Enriched in Responders",
        as.logical(Diff) == TRUE & LFC < 0 ~ "Enriched in Non-Responders",
        TRUE ~ "Not Significant")) %>%
    filter(Diff == TRUE | Biomarker_Status %in% c("Structural Zero in Non-Responders", "Structural Zero in Responders")) %>%
    select(KO_Id, Biomarker_Status, LFC, Q_val)
  
  kegg_dictionaire <- data.frame(tax_table(ps_obj)) %>%
    rownames_to_column("KO_Id") %>%
    select(KO_Id, Supercategory = Phylum, Description = Species)
  
  sig_features_final <- sig_features %>%
    left_join(kegg_dictionaire, by = "KO_Id") %>%
    mutate(Description = coalesce(Description, KO_Id)) %>%
    mutate(Description = ifelse(Description == "NA" | is.na(Description), KO_Id, Description)) %>%
    select(KO_Id, Biomarker_Status, LFC, Q_val, Description, Supercategory) %>%
    arrange(Supercategory, desc(abs(coalesce(LFC, 0))))
  
  return(sig_features_final)}

###ANCOMBC2 object---------
#level1: que es Metabolism se asignará como "Kingdom"
#level2: que es Carbohydrate metabolism se asignará como "Phylum"
#level3: que es Glycolysis/Gluconegenesis se asignará como "Class"

tax_matrix_kegg <- kegg_features %>%
  left_join(ko_to_kegg_reference %>%
              select(ko_id, level1, level2, level3, ko_description) %>%
              distinct(ko_id, .keep_all = TRUE),
            by = "ko_id") %>%
  distinct(ko_id, .keep_all = TRUE) %>%
  column_to_rownames("ko_id") %>%
  mutate(
    Kingdom = ifelse(is.na(level1) | level1 == "NA" | level1 == "", "Unclassified Function", level1),
    Phylum  = ifelse(is.na(level2) | level2 == "NA" | level2 == "", "Unclassified Function", level2),
    Class   = ifelse(is.na(level3) | level3 == "NA" | level3 == "", "Unclassified Function", level3),
    Order   = Class,
    Family  = Class,
    Genus   = Class,
    Species = ifelse(is.na(ko_description) | ko_description == "NA" | ko_description == "", rownames(.), ko_description)) %>%
  select(Kingdom, Phylum, Class, Order, Family, Genus, Species) %>%
  as.matrix()

metadata_kegg <- metadata_ps_ASVs_clean
if (colnames(metadata_kegg)[1] == "BB_code" || "sample_id" %in% colnames(metadata_kegg)) {
  rownames(metadata_kegg) <- metadata_ps_ASVs_clean[[1]]}
metadata_kegg <- metadata_kegg[colnames(otu_mat_kegg), , drop = FALSE]

ps_kegg <- phyloseq(
  otu_table(otu_mat_kegg, taxa_are_rows = TRUE),
  tax_table(tax_matrix_kegg),
  sample_data(metadata_kegg))
saveRDS(ps_kegg, file = here("Datasets", "ps_kegg.rds"))

ps_kegg_basal <- subset_samples(ps_kegg, moment == "basal")
saveRDS(ps_kegg_basal, file = here("Datasets", "ps_kegg_basal.rds"))

ps_kegg_pre_surgery <- subset_samples(ps_kegg, moment == "pre_surgery")
saveRDS(ps_kegg_pre_surgery, file = here("Datasets", "ps_kegg_pre_surgery.rds"))

###Metabolism------

ancombc_kegg_basal <- run_ancombc_picrust(ps_kegg_basal)
ancombc_kegg_basal_adjSex <- run_ancombc_picrust(ps_kegg_basal, "response + Sex")
saveRDS(ancombc_kegg_basal, here("Datasets", "ancombc_kegg_basal.rds"))
saveRDS(ancombc_kegg_basal_adjSex, here("Datasets", "ancombc_kegg_basal_adjSex.rds"))

ancombc_kegg_pre_surgery <- run_ancombc_picrust(ps_kegg_pre_surgery)
##Me quedé aquí------
ancombc_kegg_pre_surgery_adjSex <- run_ancombc_picrust(ps_kegg_pre_surgery_adjSex, "response + Sex")
saveRDS(ancombc_kegg_pre_surgery, here("Datasets", "ancombc_kegg_pre_surgery.rds"))
saveRDS(ancombc_kegg_pre_surgery_adjSex, here("Datasets", "ancombc_kegg_pre_surgery_adjSex.rds"))

ancombc_kegg_df_basal <- process_ancombc_kegg(ancombc_kegg_basal, ps_kegg_basal)
ancombc_kegg_df_basal_adjSex <- process_ancombc_kegg(ancombc_kegg_basal_adjSex, ps_kegg_basal)
saveRDS(ancombc_kegg_df_basal, here("Datasets", "ancombc_df_kegg_basal.rds"))
saveRDS(ancombc_kegg_df_basal_adjSex, here("Datasets", "ancombc_kegg_df_basal_adjSex.rds"))


View(ancombc_kegg_df_pre_surgery)
ancombc_kegg_df_pre_surgery <- process_ancombc_kegg(ancombc_kegg_pre_surgery, ps_kegg_pre_surgery)
ancombc_kegg_df_pre_surgery_adjSex <- process_ancombc_kegg(ancombc_kegg_pre_surgery_adjSex, ps_kegg_pre_surgery)
saveRDS(ancombc_kegg_df_pre_surgery, here("Datasets", "ancombc_df_kegg_pre_surgery.rds"))
saveRDS(ancombc_kegg_df_pre_surgery_adjSex, here("Datasets", "ancombc_kegg_df_pre_surgery_adjSex.rds"))

#Probar agrupar todos de antemano y así correr la misma función y en principio tarda menos: ps_level2 <- tax_glom(ps, taxrank = "Phylum")
run_ancombc_picrust_level2 <- function(ps){
  ancombc2(
    data = ps,
    tax_level = "Phylum", 
    fix_formula = "response", 
    p_adj_method = "fdr",
    prv_cut = 0.10,
    group = "response", 
    struc_zero = TRUE,
    neg_lb = TRUE,
    alpha = 0.05)}

######

ancombc_kegg_basal_level2 <- run_ancombc_picrust_level2(ps_kegg_basal)
saveRDS(ancombc_kegg_basal_level2, here("Datasets", "ancombc_kegg_basal_level2.rds"))

ancombc_kegg_pre_surgery_level2 <- run_ancombc_picrust_level2(ps_kegg_pre_surgery)
saveRDS(ancombc_kegg_pre_surgery_level2, here("Datasets", "ancombc_kegg_pre_surgery_level2.rds"))

View(ps_kegg)

run_ancombc_picrust_level3 <- function(ps){
  ancombc2(
    data = ps,
    tax_level = "Class", 
    fix_formula = "response", 
    p_adj_method = "fdr",
    prv_cut = 0.10,
    group = "response", 
    struc_zero = TRUE,
    neg_lb = TRUE,
    alpha = 0.05)}

ancombc_kegg_basal_level3 <- run_ancombc_picrust_level3(ps_kegg_basal)
saveRDS(ancombc_kegg_basal_level3, here("Datasets", "ancombc_kegg_basal_level3.rds"))

ancombc_kegg_pre_surgery_level3 <- run_ancombc_picrust_level3(ps_kegg_pre_surgery)
saveRDS(ancombc_kegg_pre_surgery_level3, here("Datasets", "ancombc_kegg_pre_surgery_level3.rds"))


process_ancombc_picrust_levels <- function(ancom_obj){
  df_res  <- ancom_obj$res
  df_zero <- ancom_obj$zero_ind
  
  cols_lfc <- colnames(df_res)[grep("^lfc_", colnames(df_res))]
  col_lfc_target <- cols_lfc[grep("response", cols_lfc)]
  col_lfc_target <- col_lfc_target[!grepl("sexo|Intercept", col_lfc_target)][1]
  
  suffix <- sub("^lfc_", "", col_lfc_target)
  col_lfc  <- paste0("lfc_", suffix)
  col_q    <- paste0("q_", suffix)
  col_diff <- paste0("diff_", suffix)
  
  if (!col_q %in% colnames(df_res)) {
    suffix_clean <- gsub(":", "_", suffix)
    col_q    <- paste0("q_", suffix_clean)
    col_diff <- paste0("diff_", suffix_clean)}
  
  col_zero_bad  <- colnames(df_zero)[grep("Bad", colnames(df_zero), ignore.case = TRUE)][1]
  col_zero_good <- colnames(df_zero)[grep("Good", colnames(df_zero), ignore.case = TRUE)][1]
  
  sig_levels <- df_res %>%
    select(
      KO_Id = taxon, 
      LFC = !!sym(col_lfc),
      Q_val = !!sym(col_q),
      Diff = !!sym(col_diff)) %>%
    left_join(df_zero, by = c("KO_Id" = "taxon")) %>%
    mutate(
      Biomarker_Status = case_when(
        !!sym(col_zero_bad)  == TRUE ~ "Structural Zero in Non-Responders",
        !!sym(col_zero_good) == TRUE ~ "Structural Zero in Responders",
        as.logical(Diff) == TRUE & LFC > 0 ~ "Enriched in Responders",
        as.logical(Diff) == TRUE & LFC < 0 ~ "Enriched in Non-Responders",
        TRUE ~ "Not Significant"),
      Description = KO_Id,
      Supercategory = KO_Id) %>%
    filter(Diff == TRUE | Biomarker_Status %in% c("Structural Zero in Non-Responders", "Structural Zero in Responders")) %>%
    select(KO_Id, Biomarker_Status, LFC, Q_val, Description, Supercategory) %>%
    arrange(desc(abs(coalesce(LFC, 0)))) 
  
  return(sig_levels)}


ancombc_df_kegg_basal_level2 <- process_ancombc_picrust_levels(ancombc_kegg_basal_level2)
saveRDS(ancombc_df_kegg_basal_level2, here("Datasets", "ancombc_df_kegg_basal_level2.rds"))

ancombc_df_kegg_pre_surgery_level2 <- process_ancombc_picrust_levels(ancombc_kegg_pre_surgery_level2)
saveRDS(ancombc_df_kegg_pre_surgery_level2, here("Datasets", "ancombc_df_kegg_pre_surgery_level2.rds"))

ancombc_df_kegg_basal_level3 <- process_ancombc_picrust_levels(ancombc_kegg_basal_level3)
saveRDS(ancombc_df_kegg_basal_level3, here("Datasets", "ancombc_df_kegg_basal_level3.rds"))

ancombc_df_kegg_pre_surgery_level3 <- process_ancombc_picrust_levels(ancombc_kegg_pre_surgery_level3)
saveRDS(ancombc_df_kegg_pre_surgery_level3, here("Datasets", "ancombc_df_kegg_pre_surgery_level3.rds"))
