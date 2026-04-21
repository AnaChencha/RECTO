#ANÁLISIS IRENE
#Microbiome data analysis - Package: ANCOMBC
#Date: 26/03/2026

#Load packages----
library(ANCOMBC)
library(phyloseq)
library(tidyverse)
library(readxl)
library(ape)
library(here)
library(ggpubr)
library(purrr)
library(writexl)
library(gridExtra)
library(microbiome)



#Paso 1: Generar el objeto Phyloseq ----
Data <- read_xlsx(here("Datasets", "Microbiota_join.xlsx"), sheet = "microbiota_wide")

##Feature table (Microbial count table) (OTU)

OTU_mat <- Data %>%
  mutate(OTU_ID = paste0("OTU_", row_number())) %>%
  column_to_rownames(var = "OTU_ID") %>%
  dplyr::select(-c(kingdom, phylum, class, order, family, genus, taxonomy2, otu))%>%
  as.matrix()

OTU_table <- otu_table(OTU_mat, taxa_are_rows = TRUE)

#Taxonomy table (TAX)
TAX_mat <- Data %>%
  mutate(OTU_ID = paste0("OTU_", row_number())) %>%
  dplyr::select(OTU_ID, kingdom, phylum, class, order, family, genus) %>%
  column_to_rownames(var = "OTU_ID") %>%
  as.matrix()

TAX_table <- tax_table(TAX_mat)


#Metadata
#El metadata es distinto según la muestra para la que quiero generar el objeto phyloseq, el resto es igual entre todos. 
#En el caso de los objetos de response, filtro para quedarme con aquellos codigos_BB que tienen muestra tanto en el momento basal como en pre_surgery
Metadata <- read_xlsx(here("Datasets", "Microbiota_join.xlsx"), sheet = "metadata")

SAMPLE_mat_basal <- Metadata %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample.id")%>%
  filter(Sample == "basal")

SAMPLE_mat_pre_surgery <- Metadata %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample.id")%>%
  filter(Sample == "pre_surgery")

SAMPLE_mat_response <- Metadata %>%
  group_by(codigo_BB) %>%
  filter(n_distinct(Sample) == 2) %>%
  column_to_rownames("sample.id") %>%
  ungroup()


#Phyloseq objects
PS_basal <- phyloseq(otu_table(OTU_mat, taxa_are_rows = TRUE), 
                     tax_table(TAX_mat), 
                     sample_data(SAMPLE_mat_basal))

PS_pre_surgery <- phyloseq(otu_table(OTU_mat, taxa_are_rows = TRUE), 
                           tax_table(TAX_mat), 
                           sample_data(SAMPLE_mat_pre_surgery))

PS_response <- phyloseq(otu_table(OTU_mat, taxa_are_rows = TRUE), 
                             tax_table(TAX_mat), 
                             sample_data(SAMPLE_mat_response))


#Ya tengo generado los objetos phyloseq para los tres momentos: basal, post-tratamiento y respuesta (que incluye basal y post-tratamiento)
#Genero ahora un objeto por cada nivel al que quiero estudiarlos: Genus y Family
PS_basal_genus <- aggregate_taxa(PS_basal, "genus")
PS_basal_family <- aggregate_taxa(PS_basal, "family")

PS_pre_surgery_genus <- aggregate_taxa(PS_pre_surgery, "genus")
PS_pre_surgery_family <- aggregate_taxa(PS_pre_surgery, "family")

PS_response_genus <- aggregate_taxa(PS_response, "genus")
PS_response_family <- aggregate_taxa(PS_response, "family")


#Ahora escojo un número mínimo de lecturas. Escojo que para que una bacteria se quede debe tener un mínimo de 100 reads a nivel de familia y al menos 50 reads a nivel de género
#Aplico el número mínimo de lecturas a nivel de género/familia para la muestra basal/pre-surgery y en el caso de response: para todas las muestras response (juntas). 
umbral_genus <- 50
umbral_family <- 100

PS_basal_genus       <- prune_taxa(taxa_sums(PS_basal_genus) >= umbral_genus, PS_basal_genus)
PS_basal_family      <- prune_taxa(taxa_sums(PS_basal_family) >= umbral_family, PS_basal_family)

PS_pre_surgery_genus  <- prune_taxa(taxa_sums(PS_pre_surgery_genus) >= umbral_genus, PS_pre_surgery_genus)
PS_pre_surgery_family <- prune_taxa(taxa_sums(PS_pre_surgery_family) >= umbral_family, PS_pre_surgery_family)

PS_response_genus    <- prune_taxa(taxa_sums(PS_response_genus) >= umbral_genus, PS_response_genus)
PS_response_family   <- prune_taxa(taxa_sums(PS_response_family) >= umbral_family, PS_response_family)


List_PS <- list("Basal Genus" = PS_basal_genus,
                "Basal Family" = PS_basal_family,
                "Pre-surgery Genus" = PS_pre_surgery_genus,
                "Pre-surgery Family" = PS_pre_surgery_family,
                "Response Genus" = PS_response_genus,
                "Response Family" = PS_response_family)

saveRDS(List_PS, file = here("Datasets", "List_PS.rds"))



#Paso2: Lanzamiento de ANCOM-BC2----
#Aplico ANCOM-BC2 con el filtro prv_cut = 0.10 para las muestras basal y pre-surgery, en las que solo quiero que la formula_var sea response
#Sin embargo, al aplicar ANCOM-BC2 a las muestras de response, me interesa emplear una formula_var que sea la interacción entre response y Sample. Por ello necesito aplicar la fórmula con filtro prv_ct = 0.10 y luego lo aplico manualmente. 
set.seed(123)

run_ancombc_study <- function(ps, formula_var, grupo_var) {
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
  return(out)}

Results_ANCOMBC <- list(
  "Basal_Genus"    = run_ancombc_study(PS_basal_genus, "response", "response"),
  "Basal_Family"    = run_ancombc_study(PS_basal_family, "response", "response"),
  "Pre_Genus"      = run_ancombc_study(PS_pre_surgery_genus, "response", "response"),
  "Pre_Family"      = run_ancombc_study(PS_pre_surgery_family, "response", "response"),
  "Response_Genus" = run_ancombc_study(PS_response_genus, "Sample * response", "response"),
  "Response_Family" = run_ancombc_study(PS_response_family, "Sample * response", "response"))

saveRDS(Results_ANCOMBC, file = here("Datasets", "Results_ANCOMBC.rds"))

#Paso 3: Resultados ----
##Generamos una función que permita extraer los resultados que nos interesan
procesar_ancom <- function(ancom_obj, solo_sig = TRUE) {
  df_res <- ancom_obj$res
  cols_lfc <- colnames(df_res)[grep("^lfc_", colnames(df_res))]
  interaccion <- grep(":", cols_lfc, value = TRUE)
  if(length(interaccion) > 0) {
    col_lfc_target <- interaccion[1]} else {
    interes <- grep("Sample|response", cols_lfc, value = TRUE)
    interes <- interes[!grepl("sexo|Intercept", interes)]
    if(length(interes) == 0) return(NULL)
    col_lfc_target <- interes[1]}
  suffix <- sub("lfc_", "", col_lfc_target)
  col_lfc  <- paste0("lfc_", suffix)
  col_se   <- paste0("se_", suffix)
  col_w    <- paste0("W_", suffix)
  col_p    <- paste0("p_", suffix)
  col_q    <- paste0("q_", suffix)
  col_diff <- paste0("diff_", suffix)
  res <- df_res %>% dplyr::select(taxon, 
                                  LFC = !!sym(col_lfc), 
                                  SE = !!sym(col_se), 
                                  W = !!sym(col_w), 
                                  P_val = !!sym(col_p), 
                                  Q_val = !!sym(col_q), 
                                  Diff = !!sym(col_diff),
                                  passed_ss = !!sym(paste0("passed_ss_", suffix)))
  if (solo_sig) {res <- res %>% 
    dplyr::filter(as.logical(Diff) == TRUE) %>% 
    dplyr::arrange(desc(abs(LFC)))}
  return(res)}

Tablas_Sig_Global <- lapply(Results_ANCOMBC, procesar_ancom, solo_sig = TRUE)
Tablas_Global <- lapply(Results_ANCOMBC, procesar_ancom, solo_sig = FALSE)
saveRDS(Tablas_Sig_Global, file = here("Datasets", "Tablas_Sig_Global.rds"))
saveRDS(Tablas_Global, file = here("Datasets", "Tablas_Global.rds"))


#Paso 4: Análisis ajustando por sexo----
#Repito lo mismo pero ajustando por sexo
set.seed(123)

run_ancombc_study_sex <- function(ps, variable_principal, grupo_var = NULL) {
  if(is.null(grupo_var)) grupo_var <- variable_principal
  formula_txt <- paste0("sexo + ", variable_principal)
  out = ancombc2(
    data = ps, 
    fix_formula = formula_txt, 
    p_adj_method = "fdr",
    prv_cut = 0.10,
    group = grupo_var,
    struc_zero = TRUE,
    neg_lb = TRUE,
    alpha = 0.05,
    pseudo_sens = TRUE)
  return(out)}

Results_ANCOMBC_Sex <- list(
  "Basal_Genus"    = run_ancombc_study_sex(PS_basal_genus, "response"),
  "Pre_Genus"      = run_ancombc_study_sex(PS_pre_surgery_genus, "response"),
  "Basal_Family"    = run_ancombc_study_sex(PS_basal_family, "response"),
  "Pre_Family"      = run_ancombc_study_sex(PS_pre_surgery_family, "response"),
  "Response_Genus" = run_ancombc_study_sex(PS_response_genus, "Sample * response", "Sample"),
  "Response_Family" = run_ancombc_study_sex(PS_response_family, "Sample * response", "Sample"))

saveRDS(Results_ANCOMBC_Sex, file = here("Datasets", "Results_ANCOMBC_Sex.rds"))

Tablas_Sig_Global_Sex <- lapply(Results_ANCOMBC_Sex, procesar_ancom, solo_sig = TRUE)
Tablas_Global_Sex <- lapply(Results_ANCOMBC_Sex, procesar_ancom, solo_sig = FALSE)
saveRDS(Tablas_Sig_Global_Sex, file = here("Datasets", "Tablas_Sig_Global_Sex.rds"))
saveRDS(Tablas_Global_Sex, file = here("Datasets", "Tablas_Global_Sex.rds"))


#Otros ----
##Bacterias disbiosis----
#Ejecuto los mismos cálculos que antes (solo la parte ajustada por sexo) partiendo de otro dataset creado por Ana con bacterias interesantes en cuanto a disbiosis

Data_disbiosis <- read_xlsx(here("Datasets", "microbiota_disbiosis.xlsx"), sheet = "microbiota_disbiosis")

##Feature table (Microbial count table) (OTU)
OTU_mat_disbiosis <- Data_disbiosis %>%
  mutate(OTU_ID = paste0("OTU_", row_number())) %>%
  column_to_rownames(var = "OTU_ID") %>%
  dplyr::select(-c(kingdom, phylum, class, order, family, genus, specie, taxonomy2, otu))%>%
  as.matrix()

OTU_table_disbiosis <- otu_table(OTU_mat_disbiosis, taxa_are_rows = TRUE)

#Taxonomy table (TAX)
TAX_mat_disbiosis <- Data_disbiosis %>%
  mutate(OTU_ID = paste0("OTU_", row_number())) %>%
  dplyr::select(OTU_ID, kingdom, phylum, class, order, family, genus, specie) %>%
  column_to_rownames(var = "OTU_ID") %>%
  as.matrix()

TAX_table_disbiosis <- tax_table(TAX_mat_disbiosis)

#Metadata
Metadata_disbiosis <- read_xlsx(here("Datasets", "Microbiota_join.xlsx"), sheet = "metadata")

SAMPLE_mat_basal_disbiosis <- Metadata_disbiosis %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample.id")%>%
  filter(Sample == "basal")

SAMPLE_mat_pre_surgery_disbiosis <- Metadata_disbiosis %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample.id")%>%
  filter(Sample == "pre_surgery")

SAMPLE_mat_response_disbiosis <- Metadata_disbiosis %>%
  group_by(codigo_BB) %>%
  filter(n_distinct(Sample) == 2) %>%
  select(-c(codigo_BB)) %>%
  column_to_rownames("sample.id") %>%
  ungroup()

#Phyloseq objects
PS_basal_disbiosis <- phyloseq(otu_table(OTU_mat_disbiosis, taxa_are_rows = TRUE), 
                     tax_table(TAX_mat_disbiosis), 
                     sample_data(SAMPLE_mat_basal_disbiosis))

PS_pre_surgery_disbiosis <- phyloseq(otu_table(OTU_mat_disbiosis, taxa_are_rows = TRUE), 
                           tax_table(TAX_mat_disbiosis), 
                           sample_data(SAMPLE_mat_pre_surgery_disbiosis))

PS_response_disbiosis <- phyloseq(otu_table(OTU_mat_disbiosis, taxa_are_rows = TRUE), 
                        tax_table(TAX_mat_disbiosis), 
                        sample_data(SAMPLE_mat_response_disbiosis))


#Ya tengo generado los objetos phyloseq para los tres momentos: basal, post-tratamiento y respuesta (que incluye basal y post-tratamiento)
#Genero ahora un objeto por cada nivel al que quiero estudiarlos: Genus y Specie
PS_basal_genus_disbiosis <- aggregate_taxa(PS_basal_disbiosis, "genus")
PS_basal_specie_disbiosis <- aggregate_taxa(PS_basal_disbiosis, "specie")

PS_pre_surgery_genus_disbiosis <- aggregate_taxa(PS_pre_surgery_disbiosis, "genus")
PS_pre_surgery_specie_disbiosis <- aggregate_taxa(PS_pre_surgery_disbiosis, "specie")

PS_response_genus_disbiosis <- aggregate_taxa(PS_response_disbiosis, "genus")
PS_response_specie_disbiosis <- aggregate_taxa(PS_response_disbiosis, "specie")


#Ahora escojo un número mínimo de lecturas. Escojo que para que una bacteria se quede debe tener un mínimo de 100 reads:
umbral_genus_disbiosis <- 50
umbral_specie_disbiosis <- 100

PS_basal_genus_disbiosis       <- prune_taxa(taxa_sums(PS_basal_genus_disbiosis) >= umbral_genus_disbiosis, PS_basal_genus_disbiosis)
PS_basal_specie_disbiosis      <- prune_taxa(taxa_sums(PS_basal_specie_disbiosis) >= umbral_specie_disbiosis, PS_basal_specie_disbiosis)

PS_pre_surgery_genus_disbiosis  <- prune_taxa(taxa_sums(PS_pre_surgery_genus_disbiosis) >= umbral_genus_disbiosis, PS_pre_surgery_genus_disbiosis)
PS_pre_surgery_specie_disbiosis <- prune_taxa(taxa_sums(PS_pre_surgery_specie_disbiosis) >= umbral_specie_disbiosis, PS_pre_surgery_specie_disbiosis)

PS_response_genus_disbiosis    <- prune_taxa(taxa_sums(PS_response_genus_disbiosis) >= umbral_genus_disbiosis, PS_response_genus_disbiosis)
PS_response_specie_disbiosis   <- prune_taxa(taxa_sums(PS_response_specie_disbiosis) >= umbral_specie_disbiosis, PS_response_specie_disbiosis)


List_PS_disbiosis <- list("Basal Genus Disbiosis" = PS_basal_genus_disbiosis,
                "Basal Specie Disbiosis" = PS_basal_specie_disbiosis,
                "Pre-surgery Genus Disbiosis" = PS_pre_surgery_genus_disbiosis,
                "Pre-surgery Specie Disbiosis" = PS_pre_surgery_specie_disbiosis,
                "Response Genus Disbiosis" = PS_response_genus_disbiosis,
                "Response Specie Disbiosis" = PS_response_specie_disbiosis)

saveRDS(List_PS_disbiosis, file = here("Datasets", "List_PS_disbiosis.rds"))

Results_ANCOMBC_Sex_disbiosis <- list(
  "Basal_Genus_disbiosis"    = run_ancombc_study_sex(PS_basal_genus_disbiosis, "response"),
  "Pre_Genus_disbiosis"      = run_ancombc_study_sex(PS_pre_surgery_genus_disbiosis, "response"),
  "Basal_Specie_disbiosis"    = run_ancombc_study_sex(PS_basal_specie_disbiosis, "response"),
  "Pre_Specie_disbiosis"      = run_ancombc_study_sex(PS_pre_surgery_specie_disbiosis, "response"),
  "Response_Genus_disbiosis" = run_ancombc_study_sex(PS_response_genus_disbiosis, "Sample * response", "Sample"),
  "Response_Specie_disbiosis" = run_ancombc_study_sex(PS_response_specie_disbiosis, "Sample * response", "Sample"))


saveRDS(Results_ANCOMBC_Sex_disbiosis, file = here("Datasets", "Results_ANCOMBC_Sex_disbiosis.rds"))

Tablas_Sig_Global_Sex_disbiosis <- lapply(Results_ANCOMBC_Sex_disbiosis, procesar_ancom, solo_sig = TRUE)
Tablas_Global_Sex_disbiosis <- lapply(Results_ANCOMBC_Sex_disbiosis, procesar_ancom, solo_sig = FALSE)
saveRDS(Tablas_Sig_Global_Sex_disbiosis, file = here("Datasets", "Tablas_Sig_Global_Sex_disbiosis.rds"))
saveRDS(Tablas_Global_Sex_disbiosis, file = here("Datasets", "Tablas_Global_Sex_disbiosis.rds"))



Tablas_Sig_Global_Sex <- readRDS(here("Datasets", "Tablas_Sig_Global_Sex.rds"))

Tablas_Sig_Global_Sex$Basal_Family

nrow(Tablas_Sig_Global_Sex)
