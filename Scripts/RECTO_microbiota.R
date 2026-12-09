#Microbiome data analysis
#Date: 19/10/2026

#This code includes:
#ANCOMBC2 abundance analyses
#Picrust2 analyses:MetaCyc and Kegg (3 levels)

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
  metadata = here("Datasets_response2", "Metadata_curated_RECTO.txt"))

metadata_ps_ASVs <- data.frame(sample_data(ps_ASVs))

#Generar el BB_code para que coincida con el código del proyecto de RECTO

metadata_ps_ASVs_clean <- metadata_ps_ASVs %>%
  rownames_to_column("BB_code") %>% 
  rename(moment = Sample) %>% 
  mutate(
    patient_id = sub(".*_((BT|BB)[0-9]+)_D1$", "\\1", BB_code),
    patient_id = sub("_.*", "", patient_id),
    moment = factor(moment, levels = c("basal", "pre_surgery")),
    response = factor(response, levels = c("Non-responders", "Responders")),
    #Batch como factor: si es numérico, ANCOMBC2 lo ajusta como variable continua (efecto lineal del batch 1 al 5)
    Batch = factor(Batch),
    #Batch agrupado: el batch 1 es el que se separa del resto en la PCoA
    Batch_group = factor(ifelse(Batch == "1", "Batch 1", "Batches 2-5"), levels = c("Batch 1", "Batches 2-5"))
  )

rownames(metadata_ps_ASVs_clean) <- metadata_ps_ASVs_clean$BB_code

sample_data(ps_ASVs) <- sample_data(metadata_ps_ASVs_clean)

saveRDS(ps_ASVs, file = here("Datasets_response2","ps_ASVs.rds"))

ps_ASVs_basal <- subset_samples(ps_ASVs, moment == "basal")
saveRDS(ps_ASVs_basal, file = here("Datasets_response2","ps_ASVs_basal.rds"))

ps_ASVs_pre_surgery <- subset_samples(ps_ASVs, moment == "pre_surgery")
saveRDS(ps_ASVs_pre_surgery, file = here("Datasets_response2","ps_ASVs_pre_surgery.rds"))

ps_ASVs_paired_samples <- data.frame(sample_data(ps_ASVs)) %>%
  group_by(patient_id) %>%
  filter(n_distinct(moment) == 2) %>%
  ungroup() %>%
  pull(BB_code)
ps_ASVs_paired <- prune_samples(ps_ASVs_paired_samples, ps_ASVs) 

saveRDS(ps_ASVs_paired, file = here("Datasets_response2","ps_ASVs_paired.rds"))

##ASVs rarefied (diversity) ----
#Para la diversidad alfa y beta se rarefacta a la muestra con menor número de lecturas (92637), para que la riqueza no dependa de la profundidad de secuenciación
#Se rarefacta ps_ASVs entero y después se separa por momento, así basal, pre_surgery y paired comparten las mismas cuentas rarefactadas
#multi2di: el árbol de FastTree tiene nodos con más de 2 ramas (politomías) y phyloseq::UniFrac da valores incorrectos con ellas; multi2di las resuelve con ramas de longitud 0 (no cambia las distancias)
ps_ASVs <- readRDS(
  here("Datasets_response2", "ps_ASVs.rds"))

ps_ASVs_paired <- readRDS(
  here("Datasets_response2", "ps_ASVs_paired.rds"))

set.seed(123)
ps_ASVs_rarefied <- rarefy_even_depth(ps_ASVs, sample.size = min(sample_sums(ps_ASVs)), rngseed = FALSE, replace = FALSE, trimOTUs = TRUE)
phy_tree(ps_ASVs_rarefied) <- multi2di(phy_tree(ps_ASVs_rarefied), random = FALSE)

ps_ASVs_basal_rarefied <- subset_samples(ps_ASVs_rarefied, moment == "basal")
saveRDS(ps_ASVs_basal_rarefied, file = here("Datasets_response2","ps_ASVs_basal_rarefied.rds"))

ps_ASVs_pre_surgery_rarefied <- subset_samples(ps_ASVs_rarefied, moment == "pre_surgery")
saveRDS(ps_ASVs_pre_surgery_rarefied, file = here("Datasets_response2","ps_ASVs_pre_surgery_rarefied.rds"))

ps_ASVs_paired_rarefied <- prune_samples(sample_names(ps_ASVs_paired), ps_ASVs_rarefied)
saveRDS(ps_ASVs_paired_rarefied, file = here("Datasets_response2","ps_ASVs_paired_rarefied.rds"))

##Specie ----
ps_specie <- tax_glom(ps_ASVs, taxrank = "Species")
saveRDS(ps_specie, file = here("Datasets_response2","ps_specie.rds"))

ps_specie_basal <- subset_samples(ps_specie, moment == "basal")
saveRDS(ps_specie_basal, file = here("Datasets_response2","ps_specie_basal.rds"))

ps_specie_pre_surgery <- subset_samples(ps_specie, moment == "pre_surgery")
saveRDS(ps_specie_pre_surgery, file = here("Datasets_response2","ps_specie_pre_surgery.rds"))

ps_specie_paired_samples <- data.frame(sample_data(ps_specie)) %>%
  group_by(patient_id) %>%
  filter(n_distinct(moment) == 2) %>%
  ungroup() %>%
  pull(BB_code)

ps_specie_paired <- prune_samples(ps_specie_paired_samples, ps_specie) 
saveRDS(ps_specie_paired, file = here("Datasets_response2","ps_specie_paired.rds"))


##Genus ----
ps_genus <- tax_glom(ps_ASVs, taxrank = "Genus")
saveRDS(ps_genus, file = here("Datasets_response2","ps_genus.rds"))

ps_genus_basal <- subset_samples(ps_genus, moment == "basal")
saveRDS(ps_genus_basal, file = here("Datasets_response2","ps_genus_basal.rds"))

ps_genus_pre_surgery <- subset_samples(ps_genus, moment == "pre_surgery")
saveRDS(ps_genus_pre_surgery, file = here("Datasets_response2","ps_genus_pre_surgery.rds"))

ps_genus_paired_samples <- data.frame(sample_data(ps_genus)) %>%
  group_by(patient_id) %>%
  filter(n_distinct(moment) == 2) %>%
  ungroup() %>%
  pull(BB_code)
ps_genus_paired <- prune_samples(ps_genus_paired_samples, ps_genus) 
saveRDS(ps_genus_paired, file = here("Datasets_response2","ps_genus_paired.rds"))


##Family ----
ps_family <- tax_glom(ps_ASVs, taxrank = "Family")
saveRDS(ps_family, file = here("Datasets_response2","ps_family.rds"))

ps_family_basal <- subset_samples(ps_family, moment == "basal")
saveRDS(ps_family_basal, file = here("Datasets_response2","ps_family_basal.rds"))

ps_family_pre_surgery <- subset_samples(ps_family, moment == "pre_surgery")
saveRDS(ps_family_pre_surgery, file = here("Datasets_response2","ps_family_pre_surgery.rds"))

ps_family_paired_samples <- data.frame(sample_data(ps_family)) %>%
  group_by(patient_id) %>%
  filter(n_distinct(moment) == 2) %>%
  ungroup() %>%
  pull(BB_code)
ps_family_paired <- prune_samples(ps_family_paired_samples, ps_family) 
saveRDS(ps_family_paired, file = here("Datasets_response2","ps_family_paired.rds"))


##Phylum ----
ps_phylum <- tax_glom(ps_ASVs, taxrank = "Phylum")
saveRDS(ps_phylum, file = here("Datasets_response2","ps_phylum.rds"))

ps_phylum_basal <- subset_samples(ps_phylum, moment == "basal")
saveRDS(ps_phylum_basal, file = here("Datasets_response2","ps_phylum_basal.rds"))

ps_phylum_pre_surgery <- subset_samples(ps_phylum, moment == "pre_surgery")
saveRDS(ps_phylum_pre_surgery, file = here("Datasets_response2","ps_phylum_pre_surgery.rds"))

#ANCOMBC2----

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
  
  # SUBFUNCIÓN DE LIMPIEZA: Corrige cadenas como "structural_zero (Sex = Female)" -> "Female"
  clean_cat_name <- function(col_name, var) {
    name <- sub("^structural_zero", "", col_name) # Remueve prefijo estructural
    name <- gsub("[()]", "", name)                # Limpia paréntesis
    name <- sub(paste0("^\\s*", var, "\\s*=\\s*"), "", name) # Remueve el nombre de la variable y el '='
    name <- trimws(name)
    return(name)
  }
  
  # Nombres limpios finales para las categorías (ej: "Male", "Female" o "Responders")
  cat_1 <- clean_cat_name(col_zero_1, target_var)
  cat_2 <- clean_cat_name(col_zero_2, target_var)

  # En la interacción (moment:response) el LFC indica la diferencia en el cambio basal -> pre_surgery entre grupos,
  # no en qué grupo está más abundante el taxón
  label_pos <- paste("Enriched in", cat_2)
  label_neg <- paste("Enriched in", cat_1)
  if (grepl(":", suffix)) {
    label_pos <- paste("Greater increase in", cat_2)
    label_neg <- paste("Greater increase in", cat_1)
  }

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
        as.logical(Diff) == TRUE & LFC > 0 ~ label_pos,
        as.logical(Diff) == TRUE & LFC < 0 ~ label_neg,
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
  col_orden   <- colnames(res_final)[grep("^order$", colnames(res_final), ignore.case = TRUE)]
  col_clase   <- colnames(res_final)[grep("^class$", colnames(res_final), ignore.case = TRUE)]
  col_filo    <- colnames(res_final)[grep("^phylum$", colnames(res_final), ignore.case = TRUE)]

  id_tecnico_backup <- res_final$taxon

  if(length(col_especie) > 0 && !all(is.na(res_final[[col_especie[1]]]))){
    res_final$taxon <- res_final[[col_especie[1]]]}
  else if (length(col_genero) > 0 && !all(is.na(res_final[[col_genero[1]]]))){
    res_final$taxon <- res_final[[col_genero[1]]]}
  else if (length(col_familia) > 0 && !all(is.na(res_final[[col_familia[1]]]))){
    res_final$taxon <- res_final[[col_familia[1]]]}
  else if (length(col_orden) > 0 && !all(is.na(res_final[[col_orden[1]]]))){
    res_final$taxon <- res_final[[col_orden[1]]]}
  else if (length(col_clase) > 0 && !all(is.na(res_final[[col_clase[1]]]))){
    res_final$taxon <- res_final[[col_clase[1]]]}
  else if (length(col_filo) > 0 && !all(is.na(res_final[[col_filo[1]]]))){
    res_final$taxon <- res_final[[col_filo[1]]]}
  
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
  here("Datasets_response2", "ps_ASVs_basal.rds"))
ps_ASVs_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_ASVs_pre_surgery.rds"))
ps_ASVs_paired <- readRDS(
  here("Datasets_response2", "ps_ASVs_paired.rds"))

ps_specie_basal <- readRDS(
  here("Datasets_response2", "ps_specie_basal.rds"))
ps_specie_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_specie_pre_surgery.rds"))
ps_specie_paired <- readRDS(
  here("Datasets_response2", "ps_specie_paired.rds"))

ps_genus_basal <- readRDS(
  here("Datasets_response2", "ps_genus_basal.rds"))
ps_genus_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_genus_pre_surgery.rds"))
ps_genus_paired <- readRDS(
  here("Datasets_response2", "ps_genus_paired.rds"))

ps_family_basal <- readRDS(
  here("Datasets_response2", "ps_family_basal.rds"))
ps_family_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_family_pre_surgery.rds"))
ps_family_paired <- readRDS(
  here("Datasets_response2", "ps_family_paired.rds"))

ps_phylum <- readRDS(
  here("Datasets_response2", "ps_phylum.rds"))
ps_phylum_basal <- readRDS(
  here("Datasets_response2", "ps_phylum_basal.rds"))
ps_phylum_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_phylum_pre_surgery.rds"))


##According response------
#NOTA: after confirm differences between sexes, all comparisons were adjusted by sex with the exception of paired comparison
#because the sample size is not enough to assess the interaction moment:response with the adjustment by sex. 

###Specie------


ancombc2_specie_basal <- run_ancombc2(ps_specie_basal, "response + Sex", "response")
ancombc2_df_specie_basal <- process_ancombc2(ancombc2_specie_basal, ps_specie_basal)
saveRDS(ancombc2_df_specie_basal, file = here("Datasets_response2", "ancombc2_df_specie_basal.rds"))
saveRDS(ancombc2_specie_basal, file = here("Datasets_response2", "ancombc2_specie_basal.rds"))

ancombc2_specie_pre_surgery <- run_ancombc2(ps_specie_pre_surgery, "response + Sex", "response")
ancombc2_df_specie_pre_surgery <- process_ancombc2(ancombc2_specie_pre_surgery, ps_specie_pre_surgery)
saveRDS(ancombc2_df_specie_pre_surgery, file = here("Datasets_response2", "ancombc2_df_specie_pre_surgery.rds"))
saveRDS(ancombc2_specie_pre_surgery, file = here("Datasets_response2", "ancombc2_specie_pre_surgery.rds"))

ancombc2_specie_basal_batch <- run_ancombc2(ps_specie_basal, "response + Sex + Batch", "response")
ancombc2_df_specie_basal_batch <- process_ancombc2(ancombc2_specie_basal_batch, ps_specie_basal)
saveRDS(ancombc2_df_specie_basal_batch, file = here("Datasets_response2", "ancombc2_df_specie_basal_batch.rds"))
saveRDS(ancombc2_specie_basal_batch, file = here("Datasets_response2", "ancombc2_specie_basal_batch.rds"))

ancombc2_specie_pre_surgery_batch <- run_ancombc2(ps_specie_pre_surgery, "response + Sex + Batch", "response")
ancombc2_df_specie_pre_surgery_batch <- process_ancombc2(ancombc2_specie_pre_surgery_batch, ps_specie_pre_surgery)
saveRDS(ancombc2_df_specie_pre_surgery_batch, file = here("Datasets_response2", "ancombc2_df_specie_pre_surgery_batch.rds"))
saveRDS(ancombc2_specie_pre_surgery_batch, file = here("Datasets_response2", "ancombc2_specie_pre_surgery_batch.rds"))

ancombc2_specie_paired <- run_ancombc2(ps_specie_paired, "moment * response", "response", type = "paired")
ancombc2_df_specie_paired <- process_ancombc2(ancombc2_specie_paired, ps_specie_paired, type = "paired")
saveRDS(ancombc2_df_specie_paired, file = here("Datasets_response2", "ancombc2_df_specie_paired.rds"))
saveRDS(ancombc2_specie_paired, file = here("Datasets_response2", "ancombc2_specie_paired.rds"))


###Genus----

ancombc2_genus_basal <- run_ancombc2(ps_genus_basal, "response + Sex", "response")
ancombc2_df_genus_basal <- process_ancombc2(ancombc2_genus_basal, ps_genus_basal)
saveRDS(ancombc2_df_genus_basal, file = here("Datasets_response2", "ancombc2_df_genus_basal.rds"))
saveRDS(ancombc2_genus_basal, file = here("Datasets_response2", "ancombc2_genus_basal.rds"))

ancombc2_genus_pre_surgery <- run_ancombc2(ps_genus_pre_surgery, "response + Sex", "response")
ancombc2_df_genus_pre_surgery <- process_ancombc2(ancombc2_genus_pre_surgery, ps_genus_pre_surgery)
saveRDS(ancombc2_df_genus_pre_surgery, file = here("Datasets_response2", "ancombc2_df_genus_pre_surgery.rds"))
saveRDS(ancombc2_genus_pre_surgery, file = here("Datasets_response2", "ancombc2_genus_pre_surgery.rds"))

ancombc2_genus_basal_batch <- run_ancombc2(ps_genus_basal, "response + Sex + Batch", "response")
ancombc2_df_genus_basal_batch <- process_ancombc2(ancombc2_genus_basal_batch, ps_genus_basal)
saveRDS(ancombc2_df_genus_basal_batch, file = here("Datasets_response2", "ancombc2_df_genus_basal_batch.rds"))
saveRDS(ancombc2_genus_basal_batch, file = here("Datasets_response2", "ancombc2_genus_basal_batch.rds"))

ancombc2_genus_pre_surgery_batch <- run_ancombc2(ps_genus_pre_surgery, "response + Sex + Batch", "response")
ancombc2_df_genus_pre_surgery_batch <- process_ancombc2(ancombc2_genus_pre_surgery_batch, ps_genus_pre_surgery)
saveRDS(ancombc2_df_genus_pre_surgery_batch, file = here("Datasets_response2", "ancombc2_df_genus_pre_surgery_batch.rds"))
saveRDS(ancombc2_genus_pre_surgery_batch, file = here("Datasets_response2", "ancombc2_genus_pre_surgery_batch.rds"))

ancombc2_genus_paired <- run_ancombc2(ps_genus_paired, "moment * response", "response", type = "paired")
ancombc2_df_genus_paired <- process_ancombc2(ancombc2_genus_paired, ps_genus_paired, type = "paired")
saveRDS(ancombc2_df_genus_paired, file = here("Datasets_response2", "ancombc2_df_genus_paired.rds"))
saveRDS(ancombc2_genus_paired, file = here("Datasets_response2", "ancombc2_genus_paired.rds"))

#Pareado ajustado por batch: el 50 % de los pacientes tienen la muestra basal y la post-NAT en batches distintos
ancombc2_genus_paired_batch <- run_ancombc2(ps_genus_paired, "moment * response + Batch", "response", type = "paired")
ancombc2_df_genus_paired_batch <- process_ancombc2(ancombc2_genus_paired_batch, ps_genus_paired, type = "paired")
saveRDS(ancombc2_df_genus_paired_batch, file = here("Datasets_response2", "ancombc2_df_genus_paired_batch.rds"))
saveRDS(ancombc2_genus_paired_batch, file = here("Datasets_response2", "ancombc2_genus_paired_batch.rds"))


###Family----

ancombc2_family_basal <- run_ancombc2(ps_family_basal, "response + Sex", "response")
ancombc2_df_family_basal <- process_ancombc2(ancombc2_family_basal, ps_family_basal)
saveRDS(ancombc2_df_family_basal, file = here("Datasets_response2", "ancombc2_df_family_basal.rds"))
saveRDS(ancombc2_family_basal, file = here("Datasets_response2", "ancombc2_family_basal.rds"))

ancombc2_family_pre_surgery <- run_ancombc2(ps_family_pre_surgery, "response + Sex", "response")
ancombc2_df_family_pre_surgery <- process_ancombc2(ancombc2_family_pre_surgery, ps_family_pre_surgery)
saveRDS(ancombc2_df_family_pre_surgery, file = here("Datasets_response2", "ancombc2_df_family_pre_surgery.rds"))
saveRDS(ancombc2_family_pre_surgery, file = here("Datasets_response2", "ancombc2_family_pre_surgery.rds"))

ancombc2_family_basal_batch <- run_ancombc2(ps_family_basal, "response + Sex + Batch", "response")
ancombc2_df_family_basal_batch <- process_ancombc2(ancombc2_family_basal_batch, ps_family_basal)
saveRDS(ancombc2_df_family_basal_batch, file = here("Datasets_response2", "ancombc2_df_family_basal_batch.rds"))
saveRDS(ancombc2_family_basal_batch, file = here("Datasets_response2", "ancombc2_family_basal_batch.rds"))

ancombc2_family_pre_surgery_batch <- run_ancombc2(ps_family_pre_surgery, "response + Sex + Batch", "response")
ancombc2_df_family_pre_surgery_batch <- process_ancombc2(ancombc2_family_pre_surgery_batch, ps_family_pre_surgery)
saveRDS(ancombc2_df_family_pre_surgery_batch, file = here("Datasets_response2", "ancombc2_df_family_pre_surgery_batch.rds"))
saveRDS(ancombc2_family_pre_surgery_batch, file = here("Datasets_response2", "ancombc2_family_pre_surgery_batch.rds"))

#ancombc2_family_paired <- run_ancombc2(ps_family_paired, "moment * response", "response", type = "paired")

###Phylum-----

ancombc2_phylum_basal <- run_ancombc2(ps_phylum_basal, "response + Sex", "response")
ancombc2_df_phylum_basal <- process_ancombc2(ancombc2_phylum_basal, ps_phylum_basal)
saveRDS(ancombc2_df_phylum_basal, file = here("Datasets_response2", "ancombc2_df_phylum_basal.rds"))
saveRDS(ancombc2_phylum_basal, file = here("Datasets_response2", "ancombc2_phylum_basal.rds"))

ancombc2_phylum_pre_surgery <- run_ancombc2(ps_phylum_pre_surgery, "response + Sex", "response")
ancombc2_df_phylum_pre_surgery <- process_ancombc2(ancombc2_phylum_pre_surgery, ps_phylum_pre_surgery)
saveRDS(ancombc2_df_phylum_pre_surgery, file = here("Datasets_response2", "ancombc2_df_phylum_pre_surgery.rds"))
saveRDS(ancombc2_phylum_pre_surgery, file = here("Datasets_response2", "ancombc2_phylum_pre_surgery.rds"))

ancombc2_phylum_basal_batch <- run_ancombc2(ps_phylum_basal, "response + Sex + Batch", "response")
ancombc2_df_phylum_basal_batch <- process_ancombc2(ancombc2_phylum_basal_batch, ps_phylum_basal)
saveRDS(ancombc2_df_phylum_basal_batch, file = here("Datasets_response2", "ancombc2_df_phylum_basal_batch.rds"))
saveRDS(ancombc2_phylum_basal_batch, file = here("Datasets_response2", "ancombc2_phylum_basal_batch.rds"))

ancombc2_phylum_pre_surgery_batch <- run_ancombc2(ps_phylum_pre_surgery, "response + Sex + Batch", "response")
ancombc2_df_phylum_pre_surgery_batch <- process_ancombc2(ancombc2_phylum_pre_surgery_batch, ps_phylum_pre_surgery)
saveRDS(ancombc2_df_phylum_pre_surgery_batch, file = here("Datasets_response2", "ancombc2_df_phylum_pre_surgery_batch.rds"))
saveRDS(ancombc2_phylum_pre_surgery_batch, file = here("Datasets_response2", "ancombc2_phylum_pre_surgery_batch.rds"))

#PICRUSt2----

##Nearest Sequence Taxon Index (NSTI)----

###Load files----
nsti_raw <- read_tsv(
  here("Docs", "Microbiota", "combined_marker_predicted_and_nsti.tsv.gz"))

#El NSTI lo calcula PICRUSt2 para cada ASV, por lo que se usa ps_ASVs (no ps_specie, que agrupa las ASVs por especie)
ps_ASVs <- readRDS(
  here("Datasets_response2", "ps_ASVs.rds"))

###NSTI-weighted------

#Calcular la abundancia relativa de las muestras a partir de conteos absolutos
otu_metadata <- as.data.frame(otu_table(ps_ASVs))
otu_metadata_rel <- apply(otu_metadata, 2, function(x) x/sum(x)) %>%
  as.data.frame() %>%
  rownames_to_column("sequence")

#Añadir la abundancia relativa a las secuencias identificadas
nsti_mapped <- nsti_raw %>%
  select(sequence, metadata_NSTI) %>%
  left_join(otu_metadata_rel, by = "sequence")

#Generar nuestro sample_id y añadir NSTI_weighted (sumatoria de la abund. rel * NSTI de la bacteria / abund. rel de las ASVs con NSTI)
#PICRUSt2_coverage: % de lecturas de la muestra que pertenecen a ASVs presentes en la salida de PICRUSt2
patients <- colnames(otu_metadata)
nsti_patient <- data.frame(sample_id = patients, NSTI_weighted = NA, PICRUSt2_coverage = NA)

for (i in seq_along(patients)) {
  patient <- patients[i]
  coverage <- sum(nsti_mapped[[patient]], na.rm = TRUE)
  nsti_patient$NSTI_weighted[i] <- sum(nsti_mapped$metadata_NSTI * nsti_mapped[[patient]], na.rm = TRUE) / coverage
  nsti_patient$PICRUSt2_coverage[i] <- round(100 * coverage, 1)}

metadata_clean_df <- data.frame(sample_data(ps_ASVs))
if (!"sample_id" %in% colnames(metadata_clean_df)) {
  metadata_clean_df <- metadata_clean_df %>% rownames_to_column("sample_id")}

nsti_final <- nsti_patient %>%
  left_join(metadata_clean_df, by = "sample_id")

write_xlsx(nsti_final, here("Datasets_response2", "nsti_final.xlsx"))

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

###ANCOMBC object------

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

#Generate a phyloseq file

ps_picrust <- phyloseq(
  otu_table(otu_mat_picrust, taxa_are_rows = TRUE),
  tax_table(tax_matrix_picrust),
  sample_data(metadata_picrust))
saveRDS(ps_picrust, file = here("Datasets_response2", "ps_picrust.rds"))

ps_picrust_basal <- subset_samples(ps_picrust, moment == "basal")
saveRDS(ps_picrust_basal, file = here("Datasets_response2", "ps_picrust_basal.rds"))

ps_picrust_pre_surgery <- subset_samples(ps_picrust, moment == "pre_surgery")
saveRDS(ps_picrust_pre_surgery, file = here("Datasets_response2", "ps_picrust_pre_surgery.rds"))

##Functions picrust----

###Differences------

run_ancombc_picrust <- function(ps, formula = "response", min_rel_abund = 0.001){
  #Filtro de abundancia: se eliminan las funciones con abundancia relativa media < min_rel_abund (%),
  #ya que prv_cut solo exige valores > 0 y PICRUSt2 predice funciones con abundancias prácticamente nulas
  ps_rel <- transform_sample_counts(ps, function(x) 100 * x / sum(x))
  ps <- prune_taxa(taxa_sums(ps_rel) / nsamples(ps_rel) >= min_rel_abund, ps)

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

###Generate data table-----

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
  
  col_zero_bad  <- colnames(df_zero)[grep("= Non-responders", colnames(df_zero), fixed = TRUE)][1]
  col_zero_good <- colnames(df_zero)[grep("= Responders", colnames(df_zero), fixed = TRUE)][1]
  
  sig_pathways <- df_res %>%
    select(
      Pathway = taxon, 
      LFC = !!sym(col_lfc),
      Q_val = !!sym(col_q),
      Diff = !!sym(col_diff)) %>%
    left_join(df_zero, by = c("Pathway" = "taxon")) %>%
    mutate(
      Biomarker_Status = case_when(
        !!sym(col_zero_bad)  == TRUE ~ "Structural Zero in Non-responders",
        !!sym(col_zero_good) == TRUE ~ "Structural Zero in Responders",
        as.logical(Diff) == TRUE & LFC > 0 ~ "Enriched in Responders",
        as.logical(Diff) == TRUE & LFC < 0 ~ "Enriched in Non-responders",
        TRUE ~ "Not Significant")) %>%
    filter(Diff == TRUE | Biomarker_Status %in% c("Structural Zero in Non-responders", "Structural Zero in Responders")) %>%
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

##Comparisons-----

###Basal--------
ps_picrust_basal <- readRDS(
  here("Datasets_response2", "ps_picrust_basal.rds"))

ancombc_picrust_basal <- run_ancombc_picrust(ps_picrust_basal)
ancombc_picrust_basal_adjSex <- run_ancombc_picrust(ps_picrust_basal, "response + Sex")
ancombc_picrust_basal_adjSex_batch <- run_ancombc_picrust(ps_picrust_basal, "response + Sex + Batch")
saveRDS(ancombc_picrust_basal, here("Datasets_response2", "ancombc_picrust_basal.rds"))
saveRDS(ancombc_picrust_basal_adjSex, here("Datasets_response2", "ancombc_picrust_basal_adjSex.rds"))
saveRDS(ancombc_picrust_basal_adjSex_batch, here("Datasets_response2", "ancombc_picrust_basal_adjSex_batch.rds"))

ancombc_picrust_df_basal <- process_ancombc_picrust(ancombc_picrust_basal, ps_picrust_basal)
ancombc_picrust_df_basal_adjSex <- process_ancombc_picrust(ancombc_picrust_basal_adjSex, ps_picrust_basal)
ancombc_picrust_df_basal_adjSex_batch <- process_ancombc_picrust(ancombc_picrust_basal_adjSex_batch, ps_picrust_basal)
saveRDS(ancombc_picrust_df_basal, here("Datasets_response2", "ancombc_df_picrust_basal.rds"))
saveRDS(ancombc_picrust_df_basal_adjSex, here("Datasets_response2", "ancombc_picrust_df_basal_adjSex.rds"))
saveRDS(ancombc_picrust_df_basal_adjSex_batch, here("Datasets_response2", "ancombc_picrust_df_basal_adjSex_batch.rds"))

###Pre-surgery-------

ps_picrust_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_picrust_pre_surgery.rds"))

ancombc_picrust_pre_surgery <- run_ancombc_picrust(ps_picrust_pre_surgery)
ancombc_picrust_pre_surgery_adjSex <- run_ancombc_picrust(ps_picrust_pre_surgery, "response + Sex")
ancombc_picrust_pre_surgery_adjSex_batch <- run_ancombc_picrust(ps_picrust_pre_surgery, "response + Sex + Batch")
saveRDS(ancombc_picrust_pre_surgery, here("Datasets_response2", "ancombc_picrust_pre_surgery.rds"))
saveRDS(ancombc_picrust_pre_surgery_adjSex, here("Datasets_response2", "ancombc_picrust_pre_surgery_adjSex.rds"))
saveRDS(ancombc_picrust_pre_surgery_adjSex_batch, here("Datasets_response2", "ancombc_picrust_pre_surgery_adjSex_batch.rds"))


ancombc_picrust_df_pre_surgery <- process_ancombc_picrust(ancombc_picrust_pre_surgery, ps_picrust_pre_surgery)
ancombc_picrust_df_pre_surgery_adjSex <- process_ancombc_picrust(ancombc_picrust_pre_surgery_adjSex, ps_picrust_pre_surgery)
ancombc_picrust_df_pre_surgery_adjSex_batch <- process_ancombc_picrust(ancombc_picrust_pre_surgery_adjSex_batch, ps_picrust_pre_surgery)
saveRDS(ancombc_picrust_df_pre_surgery, here("Datasets_response2", "ancombc_df_picrust_pre_surgery.rds"))
saveRDS(ancombc_picrust_df_pre_surgery_adjSex, here("Datasets_response2", "ancombc_picrust_df_pre_surgery_adjSex.rds"))
saveRDS(ancombc_picrust_df_pre_surgery_adjSex_batch, here("Datasets_response2", "ancombc_picrust_df_pre_surgery_adjSex_batch.rds"))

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

####Generate a table------

process_ancombc_kegg <- function(ancom_obj, ps_obj, desc_rank = "Species"){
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
  
  col_zero_bad  <- colnames(df_zero)[grep("= Non-responders", colnames(df_zero), fixed = TRUE)][1]
  col_zero_good <- colnames(df_zero)[grep("= Responders", colnames(df_zero), fixed = TRUE)][1]
  
  sig_features <- df_res %>%
    select(
      KO_Id = taxon, 
      LFC = !!sym(col_lfc),
      Q_val = !!sym(col_q),
      Diff = !!sym(col_diff)) %>%
    left_join(df_zero, by = c("KO_Id" = "taxon")) %>%
    mutate(
      Biomarker_Status = case_when(
        !!sym(col_zero_bad)  == TRUE ~ "Structural Zero in Non-responders",
        !!sym(col_zero_good) == TRUE ~ "Structural Zero in Responders",
        as.logical(Diff) == TRUE & LFC > 0 ~ "Enriched in Responders",
        as.logical(Diff) == TRUE & LFC < 0 ~ "Enriched in Non-responders",
        TRUE ~ "Not Significant")) %>%
    filter(Diff == TRUE | Biomarker_Status %in% c("Structural Zero in Non-responders", "Structural Zero in Responders")) %>%
    select(KO_Id, Biomarker_Status, LFC, Q_val)
  
  kegg_dictionaire <- data.frame(tax_table(ps_obj)) %>%
    rownames_to_column("KO_Id") %>%
    select(KO_Id, Kingdom, Phylum, Class, Species) %>%
    mutate(Description = !!sym(desc_rank))
  
  sig_features_final <- sig_features %>%
    left_join(kegg_dictionaire, by = "KO_Id") %>%
    mutate(Description = coalesce(Description, KO_Id)) %>%
    mutate(Description = ifelse(Description == "NA" | is.na(Description), KO_Id, Description)) %>%
    select(KO_Id, Biomarker_Status, LFC, Q_val, Description, Kingdom, Phylum, Class) %>%
    arrange(Kingdom, Phylum, desc(abs(coalesce(LFC, 0))))
  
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

#Phyloseq file

ps_kegg <- phyloseq(
  otu_table(otu_mat_kegg, taxa_are_rows = TRUE),
  tax_table(tax_matrix_kegg),
  sample_data(metadata_kegg))
saveRDS(ps_kegg, file = here("Datasets_response2", "ps_kegg.rds"))

ps_kegg_basal <- subset_samples(ps_kegg, moment == "basal")
saveRDS(ps_kegg_basal, file = here("Datasets_response2", "ps_kegg_basal.rds"))

ps_kegg_pre_surgery <- subset_samples(ps_kegg, moment == "pre_surgery")
saveRDS(ps_kegg_pre_surgery, file = here("Datasets_response2", "ps_kegg_pre_surgery.rds"))

###Level1: Metabolism------

####Basal------
ps_kegg_basal <- readRDS(
  here("Datasets_response2", "ps_kegg_basal.rds"))
ancombc_kegg_basal <- readRDS(
  here("Datasets_response2", "ancombc_kegg_basal.rds"))
ancombc_kegg_basal_adjSex <- readRDS(
  here("Datasets_response2", "ancombc_kegg_basal_adjSex.rds"))

ancombc_kegg_basal <- run_ancombc_picrust(ps_kegg_basal)
ancombc_kegg_basal_adjSex <- run_ancombc_picrust(ps_kegg_basal, "response + Sex")
ancombc_kegg_basal_adjSex_batch <- run_ancombc_picrust(ps_kegg_basal, "response + Sex + Batch")
saveRDS(ancombc_kegg_basal, here("Datasets_response2", "ancombc_kegg_basal.rds"))
saveRDS(ancombc_kegg_basal_adjSex, here("Datasets_response2", "ancombc_kegg_basal_adjSex.rds"))
saveRDS(ancombc_kegg_basal_adjSex_batch, here("Datasets_response2", "ancombc_kegg_basal_adjSex_batch.rds"))

ancombc_kegg_df_basal <- process_ancombc_kegg(ancombc_kegg_basal, ps_kegg_basal)
ancombc_kegg_df_basal_adjSex <- process_ancombc_kegg(ancombc_kegg_basal_adjSex, ps_kegg_basal)
ancombc_kegg_df_basal_adjSex_batch <- process_ancombc_kegg(ancombc_kegg_basal_adjSex_batch, ps_kegg_basal)
saveRDS(ancombc_kegg_df_basal, here("Datasets_response2", "ancombc_df_kegg_basal.rds"))
saveRDS(ancombc_kegg_df_basal_adjSex, here("Datasets_response2", "ancombc_kegg_df_basal_adjSex.rds"))
saveRDS(ancombc_kegg_df_basal_adjSex_batch, here("Datasets_response2", "ancombc_kegg_df_basal_adjSex_batch.rds"))

####Pre-surgery---------

ps_kegg_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_kegg_pre_surgery.rds"))

ancombc_kegg_pre_surgery <- run_ancombc_picrust(ps_kegg_pre_surgery)
ancombc_kegg_pre_surgery_adjSex <- run_ancombc_picrust(ps_kegg_pre_surgery, "response + Sex")
ancombc_kegg_pre_surgery_adjSex_batch <- run_ancombc_picrust(ps_kegg_pre_surgery, "response + Sex + Batch")
saveRDS(ancombc_kegg_pre_surgery, here("Datasets_response2", "ancombc_kegg_pre_surgery.rds"))
saveRDS(ancombc_kegg_pre_surgery_adjSex, here("Datasets_response2", "ancombc_kegg_pre_surgery_adjSex.rds"))
saveRDS(ancombc_kegg_pre_surgery_adjSex_batch, here("Datasets_response2", "ancombc_kegg_pre_surgery_adjSex_batch.rds"))

ps_kegg_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_kegg_pre_surgery.rds"))
ancombc_kegg_pre_surgery <- readRDS(
  here("Datasets_response2", "ancombc_kegg_pre_surgery.rds"))
ancombc_kegg_pre_surgery_adjSex <- readRDS(
  here("Datasets_response2", "ancombc_kegg_pre_surgery_adjSex.rds"))
ancombc_kegg_pre_surgery_adjSex_batch <- readRDS(
  here("Datasets_response2", "ancombc_kegg_pre_surgery_adjSex_batch.rds"))

ancombc_kegg_df_pre_surgery <-process_ancombc_kegg(ancombc_kegg_pre_surgery, ps_kegg_pre_surgery)
ancombc_kegg_df_pre_surgery_adjSex <- process_ancombc_kegg(ancombc_kegg_pre_surgery_adjSex, ps_kegg_pre_surgery)
ancombc_kegg_df_pre_surgery_adjSex_batch <- process_ancombc_kegg(ancombc_kegg_pre_surgery_adjSex_batch, ps_kegg_pre_surgery)
saveRDS(ancombc_kegg_df_pre_surgery, here("Datasets_response2", "ancombc_df_kegg_pre_surgery.rds"))
saveRDS(ancombc_kegg_df_pre_surgery_adjSex, here("Datasets_response2", "ancombc_kegg_df_pre_surgery_adjSex.rds"))
saveRDS(ancombc_kegg_df_pre_surgery_adjSex_batch, here("Datasets_response2", "ancombc_kegg_df_pre_surgery_adjSex_batch.rds"))

###Level2: CHO metabolism----
#codificado en Phylum

ps_kegg_basal_level2 <- tax_glom(ps_kegg_basal, taxrank = "Phylum")
saveRDS(ps_kegg_basal_level2, here("Datasets_response2", "ps_kegg_basal_level2.rds"))

ps_kegg_pre_surgery_level2 <- tax_glom(ps_kegg_pre_surgery, taxrank = "Phylum")
saveRDS(ps_kegg_pre_surgery_level2, here("Datasets_response2", "ps_kegg_pre_surgery_level2.rds"))

####Basal--------
ps_kegg_basal_level2 <- readRDS(
  here("Datasets_response2", "ps_kegg_basal_level2.rds"))

ancombc_kegg_basal_level2 <- run_ancombc_picrust(ps_kegg_basal_level2)
ancombc_kegg_basal_level2_adjSex <- run_ancombc_picrust(ps_kegg_basal_level2, "response + Sex")
ancombc_kegg_basal_level2_adjSex_batch <- run_ancombc_picrust(ps_kegg_basal_level2, "response + Sex + Batch")
saveRDS(ancombc_kegg_basal_level2, here("Datasets_response2", "ancombc_kegg_basal_level2.rds"))
saveRDS(ancombc_kegg_basal_level2_adjSex, here("Datasets_response2", "ancombc_kegg_basal_level2_adjSex.rds"))
saveRDS(ancombc_kegg_basal_level2_adjSex_batch, here("Datasets_response2", "ancombc_kegg_basal_level2_adjSex_batch.rds"))

ps_kegg_basal_level2 <- readRDS(
  here("Datasets_response2", "ps_kegg_basal_level2.rds"))
ancombc_kegg_basal_level2_adjSex <- readRDS(
  here("Datasets_response2", "ancombc_kegg_basal_level2_adjSex.rds"))
ancombc_kegg_basal_level2 <- readRDS(
  here("Datasets_response2", "ancombc_kegg_basal_level2.rds"))

ancombc_df_kegg_basal_level2 <- process_ancombc_kegg(ancombc_kegg_basal_level2, ps_kegg_basal_level2, desc_rank = "Phylum")
ancombc_df_kegg_basal_level2_adjSex <- process_ancombc_kegg(ancombc_kegg_basal_level2_adjSex, ps_kegg_basal_level2, desc_rank = "Phylum")
ancombc_df_kegg_basal_level2_adjSex_batch <- process_ancombc_kegg(ancombc_kegg_basal_level2_adjSex_batch, ps_kegg_basal_level2, desc_rank = "Phylum")
saveRDS(ancombc_df_kegg_basal_level2, here("Datasets_response2", "ancombc_df_kegg_basal_level2.rds"))
saveRDS(ancombc_df_kegg_basal_level2_adjSex, here("Datasets_response2", "ancombc_df_kegg_basal_level2_adjSex.rds"))
saveRDS(ancombc_df_kegg_basal_level2_adjSex_batch, here("Datasets_response2", "ancombc_df_kegg_basal_level2_adjSex_batch.rds"))

####Pre-surgery-----

ps_kegg_pre_surgery_level2 <- readRDS(
  here("Datasets_response2", "ps_kegg_pre_surgery_level2.rds"))

ancombc_kegg_pre_surgery_level2 <- run_ancombc_picrust(ps_kegg_pre_surgery_level2)
ancombc_kegg_pre_surgery_level2_adjSex <- run_ancombc_picrust(ps_kegg_pre_surgery_level2, "response + Sex")
ancombc_kegg_pre_surgery_level2_adjSex_batch <- run_ancombc_picrust(ps_kegg_pre_surgery_level2, "response + Sex + Batch")
saveRDS(ancombc_kegg_pre_surgery_level2, here("Datasets_response2", "ancombc_kegg_pre_surgery_level2.rds"))
saveRDS(ancombc_kegg_pre_surgery_level2_adjSex, here("Datasets_response2", "ancombc_kegg_pre_surgery_level2_adjSex.rds"))
saveRDS(ancombc_kegg_pre_surgery_level2_adjSex_batch, here("Datasets_response2", "ancombc_kegg_pre_surgery_level2_adjSex_batch.rds"))

ps_kegg_pre_surgery_level2 <- readRDS(
  here("Datasets_response2", "ps_kegg_pre_surgery_level2.rds"))
ancombc_kegg_pre_surgery_level2 <- readRDS(
  here("Datasets_response2", "ancombc_kegg_pre_surgery_level2.rds"))
ancombc_kegg_pre_surgery_level2_adjSex <- readRDS(
  here("Datasets_response2", "ancombc_kegg_pre_surgery_level2_adjSex.rds"))

ancombc_df_kegg_pre_surgery_level2 <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level2, ps_kegg_pre_surgery_level2, desc_rank = "Phylum")
ancombc_df_kegg_pre_surgery_level2_adjSex <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level2_adjSex, ps_kegg_pre_surgery_level2, desc_rank = "Phylum")
ancombc_df_kegg_pre_surgery_level2_adjSex_batch <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level2_adjSex_batch, ps_kegg_pre_surgery_level2, desc_rank = "Phylum")
saveRDS(ancombc_df_kegg_pre_surgery_level2, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level2.rds"))
saveRDS(ancombc_df_kegg_pre_surgery_level2_adjSex, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level2_adjSex.rds"))
saveRDS(ancombc_df_kegg_pre_surgery_level2_adjSex_batch, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level2_adjSex_batch.rds"))

###Level3: Glycolysis/Gluconegenesis-----
##Codificado como Class

ps_kegg_basal_level3 <- tax_glom(ps_kegg_basal, taxrank = "Class")
saveRDS(ps_kegg_basal_level3, here("Datasets_response2", "ps_kegg_basal_level3.rds"))

ps_kegg_pre_surgery_level3 <- tax_glom(ps_kegg_pre_surgery, taxrank = "Class")
saveRDS(ps_kegg_pre_surgery_level3, here("Datasets_response2", "ps_kegg_pre_surgery_level3.rds"))


####Basal------

ps_kegg_basal_level3 <- readRDS(
  here("Datasets_response2", "ps_kegg_basal_level3.rds"))

ancombc_kegg_basal_level3 <- run_ancombc_picrust(ps_kegg_basal_level3)
ancombc_kegg_basal_level3_adjSex <- run_ancombc_picrust(ps_kegg_basal_level3, "response + Sex")
ancombc_kegg_basal_level3_adjSex_batch <- run_ancombc_picrust(ps_kegg_basal_level3, "response + Sex + Batch")
saveRDS(ancombc_kegg_basal_level3, here("Datasets_response2", "ancombc_kegg_basal_level3.rds"))
saveRDS(ancombc_kegg_basal_level3_adjSex, here("Datasets_response2", "ancombc_kegg_basal_level3_adjSex.rds"))
saveRDS(ancombc_kegg_basal_level3_adjSex_batch, here("Datasets_response2", "ancombc_kegg_basal_level3_adjSex_batch.rds"))

ancombc_df_kegg_basal_level3 <- process_ancombc_kegg(ancombc_kegg_basal_level3, ps_kegg_basal_level3, desc_rank = "Class")
ancombc_df_kegg_basal_level3_adjSex <- process_ancombc_kegg(ancombc_kegg_basal_level3_adjSex, ps_kegg_basal_level3, desc_rank = "Class")
ancombc_df_kegg_basal_level3_adjSex_batch <- process_ancombc_kegg(ancombc_kegg_basal_level3_adjSex_batch, ps_kegg_basal_level3, desc_rank = "Class")
saveRDS(ancombc_df_kegg_basal_level3, here("Datasets_response2", "ancombc_df_kegg_basal_level3.rds"))
saveRDS(ancombc_df_kegg_basal_level3_adjSex, here("Datasets_response2", "ancombc_df_kegg_basal_level3_adjSex.rds"))
saveRDS(ancombc_df_kegg_basal_level3_adjSex_batch, here("Datasets_response2", "ancombc_df_kegg_basal_level3_adjSex_batch.rds"))

####Pre-surgery------

ps_kegg_pre_surgery_level3 <- readRDS(
  here("Datasets_response2", "ps_kegg_pre_surgery_level3.rds"))

ancombc_kegg_pre_surgery_level3 <- run_ancombc_picrust(ps_kegg_pre_surgery_level3)
ancombc_kegg_pre_surgery_level3_adjSex <- run_ancombc_picrust(ps_kegg_pre_surgery_level3, "response + Sex")
ancombc_kegg_pre_surgery_level3_adjSex_batch <- run_ancombc_picrust(ps_kegg_pre_surgery_level3, "response + Sex + Batch")
saveRDS(ancombc_kegg_pre_surgery_level3, here("Datasets_response2", "ancombc_kegg_pre_surgery_level3.rds"))
saveRDS(ancombc_kegg_pre_surgery_level3_adjSex, here("Datasets_response2", "ancombc_kegg_pre_surgery_level3_adjSex.rds"))
saveRDS(ancombc_kegg_pre_surgery_level3_adjSex_batch, here("Datasets_response2", "ancombc_kegg_pre_surgery_level3_adjSex_batch.rds"))

ancombc_df_kegg_pre_surgery_level3 <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level3, ps_kegg_pre_surgery_level3, desc_rank = "Class")
ancombc_df_kegg_pre_surgery_level3_adjSex <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level3_adjSex, ps_kegg_pre_surgery_level3, desc_rank = "Class")
ancombc_df_kegg_pre_surgery_level3_adjSex_batch <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level3_adjSex_batch, ps_kegg_pre_surgery_level3, desc_rank = "Class")
saveRDS(ancombc_df_kegg_pre_surgery_level3, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level3.rds"))
saveRDS(ancombc_df_kegg_pre_surgery_level3_adjSex, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level3_adjSex.rds"))
saveRDS(ancombc_df_kegg_pre_surgery_level3_adjSex_batch, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level3_adjSex_batch.rds"))


#Subanalysis RAPIDO----
#NOTA: subanálisis solo con los pacientes con esquema2 == "RAPIDO". Se parte de los objetos phyloseq ya generados
#(tienen esquema2 en el sample_data). Antes de ejecutar esta sección hay que cargar las librerías y las funciones de
#ANCOMBC2 (##Functions), PICRUSt2 (##Functions picrust) y KEGG (###Functions KEGG).
#No se analizan Specie ni los pareados. Todos los modelos se hacen sin ajustar y ajustados por sexo.
#Se eliminan los taxones/funciones sin lecturas en los pacientes RAPIDO.

##Load files-----

ps_ASVs_basal <- readRDS(
  here("Datasets_response2", "ps_ASVs_basal.rds"))
ps_ASVs_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_ASVs_pre_surgery.rds"))

ps_genus_basal <- readRDS(
  here("Datasets_response2", "ps_genus_basal.rds"))
ps_genus_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_genus_pre_surgery.rds"))

ps_family_basal <- readRDS(
  here("Datasets_response2", "ps_family_basal.rds"))
ps_family_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_family_pre_surgery.rds"))

ps_phylum_basal <- readRDS(
  here("Datasets_response2", "ps_phylum_basal.rds"))
ps_phylum_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_phylum_pre_surgery.rds"))

ps_picrust_basal <- readRDS(
  here("Datasets_response2", "ps_picrust_basal.rds"))
ps_picrust_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_picrust_pre_surgery.rds"))

ps_kegg_basal <- readRDS(
  here("Datasets_response2", "ps_kegg_basal.rds"))
ps_kegg_pre_surgery <- readRDS(
  here("Datasets_response2", "ps_kegg_pre_surgery.rds"))
ps_kegg_basal_level2 <- readRDS(
  here("Datasets_response2", "ps_kegg_basal_level2.rds"))
ps_kegg_pre_surgery_level2 <- readRDS(
  here("Datasets_response2", "ps_kegg_pre_surgery_level2.rds"))
ps_kegg_basal_level3 <- readRDS(
  here("Datasets_response2", "ps_kegg_basal_level3.rds"))
ps_kegg_pre_surgery_level3 <- readRDS(
  here("Datasets_response2", "ps_kegg_pre_surgery_level3.rds"))

##Phyloseq objects RAPIDO----

###ASVs----
ps_ASVs_basal_RAPIDO <- subset_samples(ps_ASVs_basal, esquema2 == "RAPIDO")
ps_ASVs_basal_RAPIDO <- prune_taxa(taxa_sums(ps_ASVs_basal_RAPIDO) > 0, ps_ASVs_basal_RAPIDO)
saveRDS(ps_ASVs_basal_RAPIDO, file = here("Datasets_response2", "ps_ASVs_basal_RAPIDO.rds"))

ps_ASVs_pre_surgery_RAPIDO <- subset_samples(ps_ASVs_pre_surgery, esquema2 == "RAPIDO")
ps_ASVs_pre_surgery_RAPIDO <- prune_taxa(taxa_sums(ps_ASVs_pre_surgery_RAPIDO) > 0, ps_ASVs_pre_surgery_RAPIDO)
saveRDS(ps_ASVs_pre_surgery_RAPIDO, file = here("Datasets_response2", "ps_ASVs_pre_surgery_RAPIDO.rds"))

###Genus----
ps_genus_basal_RAPIDO <- subset_samples(ps_genus_basal, esquema2 == "RAPIDO")
ps_genus_basal_RAPIDO <- prune_taxa(taxa_sums(ps_genus_basal_RAPIDO) > 0, ps_genus_basal_RAPIDO)
saveRDS(ps_genus_basal_RAPIDO, file = here("Datasets_response2", "ps_genus_basal_RAPIDO.rds"))

ps_genus_pre_surgery_RAPIDO <- subset_samples(ps_genus_pre_surgery, esquema2 == "RAPIDO")
ps_genus_pre_surgery_RAPIDO <- prune_taxa(taxa_sums(ps_genus_pre_surgery_RAPIDO) > 0, ps_genus_pre_surgery_RAPIDO)
saveRDS(ps_genus_pre_surgery_RAPIDO, file = here("Datasets_response2", "ps_genus_pre_surgery_RAPIDO.rds"))

###Family----
ps_family_basal_RAPIDO <- subset_samples(ps_family_basal, esquema2 == "RAPIDO")
ps_family_basal_RAPIDO <- prune_taxa(taxa_sums(ps_family_basal_RAPIDO) > 0, ps_family_basal_RAPIDO)
saveRDS(ps_family_basal_RAPIDO, file = here("Datasets_response2", "ps_family_basal_RAPIDO.rds"))

ps_family_pre_surgery_RAPIDO <- subset_samples(ps_family_pre_surgery, esquema2 == "RAPIDO")
ps_family_pre_surgery_RAPIDO <- prune_taxa(taxa_sums(ps_family_pre_surgery_RAPIDO) > 0, ps_family_pre_surgery_RAPIDO)
saveRDS(ps_family_pre_surgery_RAPIDO, file = here("Datasets_response2", "ps_family_pre_surgery_RAPIDO.rds"))

###Phylum----
ps_phylum_basal_RAPIDO <- subset_samples(ps_phylum_basal, esquema2 == "RAPIDO")
ps_phylum_basal_RAPIDO <- prune_taxa(taxa_sums(ps_phylum_basal_RAPIDO) > 0, ps_phylum_basal_RAPIDO)
saveRDS(ps_phylum_basal_RAPIDO, file = here("Datasets_response2", "ps_phylum_basal_RAPIDO.rds"))

ps_phylum_pre_surgery_RAPIDO <- subset_samples(ps_phylum_pre_surgery, esquema2 == "RAPIDO")
ps_phylum_pre_surgery_RAPIDO <- prune_taxa(taxa_sums(ps_phylum_pre_surgery_RAPIDO) > 0, ps_phylum_pre_surgery_RAPIDO)
saveRDS(ps_phylum_pre_surgery_RAPIDO, file = here("Datasets_response2", "ps_phylum_pre_surgery_RAPIDO.rds"))

###PICRUSt2 (MetaCyc)----
ps_picrust_basal_RAPIDO <- subset_samples(ps_picrust_basal, esquema2 == "RAPIDO")
ps_picrust_basal_RAPIDO <- prune_taxa(taxa_sums(ps_picrust_basal_RAPIDO) > 0, ps_picrust_basal_RAPIDO)
saveRDS(ps_picrust_basal_RAPIDO, file = here("Datasets_response2", "ps_picrust_basal_RAPIDO.rds"))

ps_picrust_pre_surgery_RAPIDO <- subset_samples(ps_picrust_pre_surgery, esquema2 == "RAPIDO")
ps_picrust_pre_surgery_RAPIDO <- prune_taxa(taxa_sums(ps_picrust_pre_surgery_RAPIDO) > 0, ps_picrust_pre_surgery_RAPIDO)
saveRDS(ps_picrust_pre_surgery_RAPIDO, file = here("Datasets_response2", "ps_picrust_pre_surgery_RAPIDO.rds"))

###KEGG----
ps_kegg_basal_RAPIDO <- subset_samples(ps_kegg_basal, esquema2 == "RAPIDO")
ps_kegg_basal_RAPIDO <- prune_taxa(taxa_sums(ps_kegg_basal_RAPIDO) > 0, ps_kegg_basal_RAPIDO)
saveRDS(ps_kegg_basal_RAPIDO, file = here("Datasets_response2", "ps_kegg_basal_RAPIDO.rds"))

ps_kegg_pre_surgery_RAPIDO <- subset_samples(ps_kegg_pre_surgery, esquema2 == "RAPIDO")
ps_kegg_pre_surgery_RAPIDO <- prune_taxa(taxa_sums(ps_kegg_pre_surgery_RAPIDO) > 0, ps_kegg_pre_surgery_RAPIDO)
saveRDS(ps_kegg_pre_surgery_RAPIDO, file = here("Datasets_response2", "ps_kegg_pre_surgery_RAPIDO.rds"))

ps_kegg_basal_level2_RAPIDO <- subset_samples(ps_kegg_basal_level2, esquema2 == "RAPIDO")
ps_kegg_basal_level2_RAPIDO <- prune_taxa(taxa_sums(ps_kegg_basal_level2_RAPIDO) > 0, ps_kegg_basal_level2_RAPIDO)
saveRDS(ps_kegg_basal_level2_RAPIDO, file = here("Datasets_response2", "ps_kegg_basal_level2_RAPIDO.rds"))

ps_kegg_pre_surgery_level2_RAPIDO <- subset_samples(ps_kegg_pre_surgery_level2, esquema2 == "RAPIDO")
ps_kegg_pre_surgery_level2_RAPIDO <- prune_taxa(taxa_sums(ps_kegg_pre_surgery_level2_RAPIDO) > 0, ps_kegg_pre_surgery_level2_RAPIDO)
saveRDS(ps_kegg_pre_surgery_level2_RAPIDO, file = here("Datasets_response2", "ps_kegg_pre_surgery_level2_RAPIDO.rds"))

ps_kegg_basal_level3_RAPIDO <- subset_samples(ps_kegg_basal_level3, esquema2 == "RAPIDO")
ps_kegg_basal_level3_RAPIDO <- prune_taxa(taxa_sums(ps_kegg_basal_level3_RAPIDO) > 0, ps_kegg_basal_level3_RAPIDO)
saveRDS(ps_kegg_basal_level3_RAPIDO, file = here("Datasets_response2", "ps_kegg_basal_level3_RAPIDO.rds"))

ps_kegg_pre_surgery_level3_RAPIDO <- subset_samples(ps_kegg_pre_surgery_level3, esquema2 == "RAPIDO")
ps_kegg_pre_surgery_level3_RAPIDO <- prune_taxa(taxa_sums(ps_kegg_pre_surgery_level3_RAPIDO) > 0, ps_kegg_pre_surgery_level3_RAPIDO)
saveRDS(ps_kegg_pre_surgery_level3_RAPIDO, file = here("Datasets_response2", "ps_kegg_pre_surgery_level3_RAPIDO.rds"))

##ANCOMBC2 RAPIDO----
#Ajustado por sexo (sin sufijo, como en el análisis general) y sin ajustar (_unadj)

###Genus----

ancombc2_genus_basal_RAPIDO <- run_ancombc2(ps_genus_basal_RAPIDO, "response + Sex", "response")
ancombc2_df_genus_basal_RAPIDO <- process_ancombc2(ancombc2_genus_basal_RAPIDO, ps_genus_basal_RAPIDO)
saveRDS(ancombc2_df_genus_basal_RAPIDO, file = here("Datasets_response2", "ancombc2_df_genus_basal_RAPIDO.rds"))
saveRDS(ancombc2_genus_basal_RAPIDO, file = here("Datasets_response2", "ancombc2_genus_basal_RAPIDO.rds"))

ancombc2_genus_basal_unadj_RAPIDO <- run_ancombc2(ps_genus_basal_RAPIDO, "response", "response")
ancombc2_df_genus_basal_unadj_RAPIDO <- process_ancombc2(ancombc2_genus_basal_unadj_RAPIDO, ps_genus_basal_RAPIDO)
saveRDS(ancombc2_df_genus_basal_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_df_genus_basal_unadj_RAPIDO.rds"))
saveRDS(ancombc2_genus_basal_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_genus_basal_unadj_RAPIDO.rds"))

ancombc2_genus_pre_surgery_RAPIDO <- run_ancombc2(ps_genus_pre_surgery_RAPIDO, "response + Sex", "response")
ancombc2_df_genus_pre_surgery_RAPIDO <- process_ancombc2(ancombc2_genus_pre_surgery_RAPIDO, ps_genus_pre_surgery_RAPIDO)
saveRDS(ancombc2_df_genus_pre_surgery_RAPIDO, file = here("Datasets_response2", "ancombc2_df_genus_pre_surgery_RAPIDO.rds"))
saveRDS(ancombc2_genus_pre_surgery_RAPIDO, file = here("Datasets_response2", "ancombc2_genus_pre_surgery_RAPIDO.rds"))

ancombc2_genus_pre_surgery_unadj_RAPIDO <- run_ancombc2(ps_genus_pre_surgery_RAPIDO, "response", "response")
ancombc2_df_genus_pre_surgery_unadj_RAPIDO <- process_ancombc2(ancombc2_genus_pre_surgery_unadj_RAPIDO, ps_genus_pre_surgery_RAPIDO)
saveRDS(ancombc2_df_genus_pre_surgery_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_df_genus_pre_surgery_unadj_RAPIDO.rds"))
saveRDS(ancombc2_genus_pre_surgery_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_genus_pre_surgery_unadj_RAPIDO.rds"))

###Family----

ancombc2_family_basal_RAPIDO <- run_ancombc2(ps_family_basal_RAPIDO, "response + Sex", "response")
ancombc2_df_family_basal_RAPIDO <- process_ancombc2(ancombc2_family_basal_RAPIDO, ps_family_basal_RAPIDO)
saveRDS(ancombc2_df_family_basal_RAPIDO, file = here("Datasets_response2", "ancombc2_df_family_basal_RAPIDO.rds"))
saveRDS(ancombc2_family_basal_RAPIDO, file = here("Datasets_response2", "ancombc2_family_basal_RAPIDO.rds"))

ancombc2_family_basal_unadj_RAPIDO <- run_ancombc2(ps_family_basal_RAPIDO, "response", "response")
ancombc2_df_family_basal_unadj_RAPIDO <- process_ancombc2(ancombc2_family_basal_unadj_RAPIDO, ps_family_basal_RAPIDO)
saveRDS(ancombc2_df_family_basal_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_df_family_basal_unadj_RAPIDO.rds"))
saveRDS(ancombc2_family_basal_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_family_basal_unadj_RAPIDO.rds"))

ancombc2_family_pre_surgery_RAPIDO <- run_ancombc2(ps_family_pre_surgery_RAPIDO, "response + Sex", "response")
ancombc2_df_family_pre_surgery_RAPIDO <- process_ancombc2(ancombc2_family_pre_surgery_RAPIDO, ps_family_pre_surgery_RAPIDO)
saveRDS(ancombc2_df_family_pre_surgery_RAPIDO, file = here("Datasets_response2", "ancombc2_df_family_pre_surgery_RAPIDO.rds"))
saveRDS(ancombc2_family_pre_surgery_RAPIDO, file = here("Datasets_response2", "ancombc2_family_pre_surgery_RAPIDO.rds"))

ancombc2_family_pre_surgery_unadj_RAPIDO <- run_ancombc2(ps_family_pre_surgery_RAPIDO, "response", "response")
ancombc2_df_family_pre_surgery_unadj_RAPIDO <- process_ancombc2(ancombc2_family_pre_surgery_unadj_RAPIDO, ps_family_pre_surgery_RAPIDO)
saveRDS(ancombc2_df_family_pre_surgery_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_df_family_pre_surgery_unadj_RAPIDO.rds"))
saveRDS(ancombc2_family_pre_surgery_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_family_pre_surgery_unadj_RAPIDO.rds"))

###Phylum----

ancombc2_phylum_basal_RAPIDO <- run_ancombc2(ps_phylum_basal_RAPIDO, "response + Sex", "response")
ancombc2_df_phylum_basal_RAPIDO <- process_ancombc2(ancombc2_phylum_basal_RAPIDO, ps_phylum_basal_RAPIDO)
saveRDS(ancombc2_df_phylum_basal_RAPIDO, file = here("Datasets_response2", "ancombc2_df_phylum_basal_RAPIDO.rds"))
saveRDS(ancombc2_phylum_basal_RAPIDO, file = here("Datasets_response2", "ancombc2_phylum_basal_RAPIDO.rds"))

ancombc2_phylum_basal_unadj_RAPIDO <- run_ancombc2(ps_phylum_basal_RAPIDO, "response", "response")
ancombc2_df_phylum_basal_unadj_RAPIDO <- process_ancombc2(ancombc2_phylum_basal_unadj_RAPIDO, ps_phylum_basal_RAPIDO)
saveRDS(ancombc2_df_phylum_basal_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_df_phylum_basal_unadj_RAPIDO.rds"))
saveRDS(ancombc2_phylum_basal_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_phylum_basal_unadj_RAPIDO.rds"))

ancombc2_phylum_pre_surgery_RAPIDO <- run_ancombc2(ps_phylum_pre_surgery_RAPIDO, "response + Sex", "response")
ancombc2_df_phylum_pre_surgery_RAPIDO <- process_ancombc2(ancombc2_phylum_pre_surgery_RAPIDO, ps_phylum_pre_surgery_RAPIDO)
saveRDS(ancombc2_df_phylum_pre_surgery_RAPIDO, file = here("Datasets_response2", "ancombc2_df_phylum_pre_surgery_RAPIDO.rds"))
saveRDS(ancombc2_phylum_pre_surgery_RAPIDO, file = here("Datasets_response2", "ancombc2_phylum_pre_surgery_RAPIDO.rds"))

ancombc2_phylum_pre_surgery_unadj_RAPIDO <- run_ancombc2(ps_phylum_pre_surgery_RAPIDO, "response", "response")
ancombc2_df_phylum_pre_surgery_unadj_RAPIDO <- process_ancombc2(ancombc2_phylum_pre_surgery_unadj_RAPIDO, ps_phylum_pre_surgery_RAPIDO)
saveRDS(ancombc2_df_phylum_pre_surgery_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_df_phylum_pre_surgery_unadj_RAPIDO.rds"))
saveRDS(ancombc2_phylum_pre_surgery_unadj_RAPIDO, file = here("Datasets_response2", "ancombc2_phylum_pre_surgery_unadj_RAPIDO.rds"))

##PICRUSt2 RAPIDO----
#Sin ajustar (sin sufijo) y ajustado por sexo (_adjSex), como en el análisis general

###Basal--------

ancombc_picrust_basal_RAPIDO <- run_ancombc_picrust(ps_picrust_basal_RAPIDO)
ancombc_picrust_basal_adjSex_RAPIDO <- run_ancombc_picrust(ps_picrust_basal_RAPIDO, "response + Sex")
saveRDS(ancombc_picrust_basal_RAPIDO, here("Datasets_response2", "ancombc_picrust_basal_RAPIDO.rds"))
saveRDS(ancombc_picrust_basal_adjSex_RAPIDO, here("Datasets_response2", "ancombc_picrust_basal_adjSex_RAPIDO.rds"))

ancombc_picrust_df_basal_RAPIDO <- process_ancombc_picrust(ancombc_picrust_basal_RAPIDO, ps_picrust_basal_RAPIDO)
ancombc_picrust_df_basal_adjSex_RAPIDO <- process_ancombc_picrust(ancombc_picrust_basal_adjSex_RAPIDO, ps_picrust_basal_RAPIDO)
saveRDS(ancombc_picrust_df_basal_RAPIDO, here("Datasets_response2", "ancombc_df_picrust_basal_RAPIDO.rds"))
saveRDS(ancombc_picrust_df_basal_adjSex_RAPIDO, here("Datasets_response2", "ancombc_picrust_df_basal_adjSex_RAPIDO.rds"))

###Pre-surgery-------

ancombc_picrust_pre_surgery_RAPIDO <- run_ancombc_picrust(ps_picrust_pre_surgery_RAPIDO)
ancombc_picrust_pre_surgery_adjSex_RAPIDO <- run_ancombc_picrust(ps_picrust_pre_surgery_RAPIDO, "response + Sex")
saveRDS(ancombc_picrust_pre_surgery_RAPIDO, here("Datasets_response2", "ancombc_picrust_pre_surgery_RAPIDO.rds"))
saveRDS(ancombc_picrust_pre_surgery_adjSex_RAPIDO, here("Datasets_response2", "ancombc_picrust_pre_surgery_adjSex_RAPIDO.rds"))

ancombc_picrust_df_pre_surgery_RAPIDO <- process_ancombc_picrust(ancombc_picrust_pre_surgery_RAPIDO, ps_picrust_pre_surgery_RAPIDO)
ancombc_picrust_df_pre_surgery_adjSex_RAPIDO <- process_ancombc_picrust(ancombc_picrust_pre_surgery_adjSex_RAPIDO, ps_picrust_pre_surgery_RAPIDO)
saveRDS(ancombc_picrust_df_pre_surgery_RAPIDO, here("Datasets_response2", "ancombc_df_picrust_pre_surgery_RAPIDO.rds"))
saveRDS(ancombc_picrust_df_pre_surgery_adjSex_RAPIDO, here("Datasets_response2", "ancombc_picrust_df_pre_surgery_adjSex_RAPIDO.rds"))

##KEGG KO RAPIDO----

###Level1: Metabolism------

####Basal------

ancombc_kegg_basal_RAPIDO <- run_ancombc_picrust(ps_kegg_basal_RAPIDO)
ancombc_kegg_basal_adjSex_RAPIDO <- run_ancombc_picrust(ps_kegg_basal_RAPIDO, "response + Sex")
saveRDS(ancombc_kegg_basal_RAPIDO, here("Datasets_response2", "ancombc_kegg_basal_RAPIDO.rds"))
saveRDS(ancombc_kegg_basal_adjSex_RAPIDO, here("Datasets_response2", "ancombc_kegg_basal_adjSex_RAPIDO.rds"))

ancombc_kegg_df_basal_RAPIDO <- process_ancombc_kegg(ancombc_kegg_basal_RAPIDO, ps_kegg_basal_RAPIDO)
ancombc_kegg_df_basal_adjSex_RAPIDO <- process_ancombc_kegg(ancombc_kegg_basal_adjSex_RAPIDO, ps_kegg_basal_RAPIDO)
saveRDS(ancombc_kegg_df_basal_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_basal_RAPIDO.rds"))
saveRDS(ancombc_kegg_df_basal_adjSex_RAPIDO, here("Datasets_response2", "ancombc_kegg_df_basal_adjSex_RAPIDO.rds"))

####Pre-surgery---------

ancombc_kegg_pre_surgery_RAPIDO <- run_ancombc_picrust(ps_kegg_pre_surgery_RAPIDO)
ancombc_kegg_pre_surgery_adjSex_RAPIDO <- run_ancombc_picrust(ps_kegg_pre_surgery_RAPIDO, "response + Sex")
saveRDS(ancombc_kegg_pre_surgery_RAPIDO, here("Datasets_response2", "ancombc_kegg_pre_surgery_RAPIDO.rds"))
saveRDS(ancombc_kegg_pre_surgery_adjSex_RAPIDO, here("Datasets_response2", "ancombc_kegg_pre_surgery_adjSex_RAPIDO.rds"))

ancombc_kegg_df_pre_surgery_RAPIDO <- process_ancombc_kegg(ancombc_kegg_pre_surgery_RAPIDO, ps_kegg_pre_surgery_RAPIDO)
ancombc_kegg_df_pre_surgery_adjSex_RAPIDO <- process_ancombc_kegg(ancombc_kegg_pre_surgery_adjSex_RAPIDO, ps_kegg_pre_surgery_RAPIDO)
saveRDS(ancombc_kegg_df_pre_surgery_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_RAPIDO.rds"))
saveRDS(ancombc_kegg_df_pre_surgery_adjSex_RAPIDO, here("Datasets_response2", "ancombc_kegg_df_pre_surgery_adjSex_RAPIDO.rds"))

###Level2: CHO metabolism----

####Basal--------

ancombc_kegg_basal_level2_RAPIDO <- run_ancombc_picrust(ps_kegg_basal_level2_RAPIDO)
ancombc_kegg_basal_level2_adjSex_RAPIDO <- run_ancombc_picrust(ps_kegg_basal_level2_RAPIDO, "response + Sex")
saveRDS(ancombc_kegg_basal_level2_RAPIDO, here("Datasets_response2", "ancombc_kegg_basal_level2_RAPIDO.rds"))
saveRDS(ancombc_kegg_basal_level2_adjSex_RAPIDO, here("Datasets_response2", "ancombc_kegg_basal_level2_adjSex_RAPIDO.rds"))

ancombc_df_kegg_basal_level2_RAPIDO <- process_ancombc_kegg(ancombc_kegg_basal_level2_RAPIDO, ps_kegg_basal_level2_RAPIDO, desc_rank = "Phylum")
ancombc_df_kegg_basal_level2_adjSex_RAPIDO <- process_ancombc_kegg(ancombc_kegg_basal_level2_adjSex_RAPIDO, ps_kegg_basal_level2_RAPIDO, desc_rank = "Phylum")
saveRDS(ancombc_df_kegg_basal_level2_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_basal_level2_RAPIDO.rds"))
saveRDS(ancombc_df_kegg_basal_level2_adjSex_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_basal_level2_adjSex_RAPIDO.rds"))

####Pre-surgery-----

ancombc_kegg_pre_surgery_level2_RAPIDO <- run_ancombc_picrust(ps_kegg_pre_surgery_level2_RAPIDO)
ancombc_kegg_pre_surgery_level2_adjSex_RAPIDO <- run_ancombc_picrust(ps_kegg_pre_surgery_level2_RAPIDO, "response + Sex")
saveRDS(ancombc_kegg_pre_surgery_level2_RAPIDO, here("Datasets_response2", "ancombc_kegg_pre_surgery_level2_RAPIDO.rds"))
saveRDS(ancombc_kegg_pre_surgery_level2_adjSex_RAPIDO, here("Datasets_response2", "ancombc_kegg_pre_surgery_level2_adjSex_RAPIDO.rds"))

ancombc_df_kegg_pre_surgery_level2_RAPIDO <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level2_RAPIDO, ps_kegg_pre_surgery_level2_RAPIDO, desc_rank = "Phylum")
ancombc_df_kegg_pre_surgery_level2_adjSex_RAPIDO <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level2_adjSex_RAPIDO, ps_kegg_pre_surgery_level2_RAPIDO, desc_rank = "Phylum")
saveRDS(ancombc_df_kegg_pre_surgery_level2_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level2_RAPIDO.rds"))
saveRDS(ancombc_df_kegg_pre_surgery_level2_adjSex_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level2_adjSex_RAPIDO.rds"))

###Level3: Glycolysis/Gluconegenesis-----

####Basal------

ancombc_kegg_basal_level3_RAPIDO <- run_ancombc_picrust(ps_kegg_basal_level3_RAPIDO)
ancombc_kegg_basal_level3_adjSex_RAPIDO <- run_ancombc_picrust(ps_kegg_basal_level3_RAPIDO, "response + Sex")
saveRDS(ancombc_kegg_basal_level3_RAPIDO, here("Datasets_response2", "ancombc_kegg_basal_level3_RAPIDO.rds"))
saveRDS(ancombc_kegg_basal_level3_adjSex_RAPIDO, here("Datasets_response2", "ancombc_kegg_basal_level3_adjSex_RAPIDO.rds"))

ancombc_df_kegg_basal_level3_RAPIDO <- process_ancombc_kegg(ancombc_kegg_basal_level3_RAPIDO, ps_kegg_basal_level3_RAPIDO, desc_rank = "Class")
ancombc_df_kegg_basal_level3_adjSex_RAPIDO <- process_ancombc_kegg(ancombc_kegg_basal_level3_adjSex_RAPIDO, ps_kegg_basal_level3_RAPIDO, desc_rank = "Class")
saveRDS(ancombc_df_kegg_basal_level3_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_basal_level3_RAPIDO.rds"))
saveRDS(ancombc_df_kegg_basal_level3_adjSex_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_basal_level3_adjSex_RAPIDO.rds"))

####Pre-surgery------

ancombc_kegg_pre_surgery_level3_RAPIDO <- run_ancombc_picrust(ps_kegg_pre_surgery_level3_RAPIDO)
ancombc_kegg_pre_surgery_level3_adjSex_RAPIDO <- run_ancombc_picrust(ps_kegg_pre_surgery_level3_RAPIDO, "response + Sex")
saveRDS(ancombc_kegg_pre_surgery_level3_RAPIDO, here("Datasets_response2", "ancombc_kegg_pre_surgery_level3_RAPIDO.rds"))
saveRDS(ancombc_kegg_pre_surgery_level3_adjSex_RAPIDO, here("Datasets_response2", "ancombc_kegg_pre_surgery_level3_adjSex_RAPIDO.rds"))

ancombc_df_kegg_pre_surgery_level3_RAPIDO <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level3_RAPIDO, ps_kegg_pre_surgery_level3_RAPIDO, desc_rank = "Class")
ancombc_df_kegg_pre_surgery_level3_adjSex_RAPIDO <- process_ancombc_kegg(ancombc_kegg_pre_surgery_level3_adjSex_RAPIDO, ps_kegg_pre_surgery_level3_RAPIDO, desc_rank = "Class")
saveRDS(ancombc_df_kegg_pre_surgery_level3_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level3_RAPIDO.rds"))
saveRDS(ancombc_df_kegg_pre_surgery_level3_adjSex_RAPIDO, here("Datasets_response2", "ancombc_df_kegg_pre_surgery_level3_adjSex_RAPIDO.rds"))
