#ANÁLISIS DE DATOS DE ctDNA 
#última actualización: 22/07/2026


library(data.table)
library(readr)
library(purrr)
library(utils)
library(here)
library(readxl)
library(tidyr)
library(maftools)
library(gtsummary)
library(tidyverse)
library(ggpubr)

#Cargar files-------

#Ruta del archivo de características asociadas a cada archivo tsv
samples <- read_xlsx(
  here("Docs", "ctDNA", "RECTO_samplesinfo.xlsx"))

#Esto es para quitar la muestras repetidas que no queremos
samples$repetida[is.na(samples$repetida)] = "no"

samples_select <- samples %>%
  filter(repetida != "si") %>% 
  select(-repetida)


#MAF file-----

##Archivo unico tsv-----
#Generar una lista de todos los archivos tsv que he cargado
archivos <- list.files(path = here("Docs", "ctDNA", "tsv_files"), pattern = "\\.tsv$", full.names = TRUE, ignore.case = FALSE)

# length(archivos)
# head(archivos)

#Leer cada archivo tsv a partir de la línea 15
datos <- archivos %>% 
  lapply(\(x) read.delim(x, skip = 15, na.strings = c("", "NA", "NaN")))

#Para que no de error al juntar todos los archivos tsv, mutate como caracter todos los atributos
datos <- map(datos, ~ mutate(
  .x,
  across(where(~ is.logical(.x) || is.integer(.x) || is.double(.x)), as.character)))


# Unir y añadir columna con el nombre del archivo 
datos_unidos <- map2_dfr(datos, archivos, ~ mutate(.x, archivo = basename(.y)))

#De los datos unidos, se seleccionan las columnas que nos sirven para generar el maf file
datos_unidos <- datos_unidos %>% 
  relocate(archivo) %>% 
  select(archivo, Locus, Genotype, Ref, Observed.Allele, Type, Genes, Oncomine.Variant.Class, Oncomine.Gene.Class,
         Info, Variant.ID, Allele.Frequency.., Mol.Freq.., WT.Mol.Counts, Alt.Allele.Mol.Counts, 
         Detection.Limit.., Amino.Acid.Change, Raw.Read.Depth, Mol.Depth,
         Detection, Exon, Transcript, Coding, Variant.Effect, ClinVar) %>% 
  mutate(Mol.Freq.. = str_replace_all(Mol.Freq.., "0.0000", ""),
         Mol.Freq.. = str_replace_all(Mol.Freq.., ",", ""))


##QC values--------

#Cargar archivos con otros datos de QC que ayudarán a seleccionar las muestras que cumplen limite detección medio <=0.5
ctDNA <- read_xlsx(
  here("Docs", "ctDNA", "RESULTS-ctDNA-TODO.xlsx"), col_names = TRUE)

ctDNA <- ctDNA %>% 
  select(MB, ng_ul, ng_total, LOD_sec, CFDNA_percentage, MAPD_QC, Limits_of_Detection_percentage)

#Parámetros seleccionados para evaluar la calidad
ctDNA_QC <- ctDNA %>% 
  drop_na(LOD_sec) %>% 
  mutate(detection_class = case_when(LOD_sec <=0.5 ~ "selected",
                                     LOD_sec >0.5 ~ "quitadas")) %>% 
  inner_join(samples_select, by = "MB") 

recto_DB <- read_xlsx(
  here("Datasets", "Recto_DB.xlsx"))

response <- recto_DB %>% 
  select(codigo_BB, response)

ctDNA_QC <- ctDNA_QC %>% 
  left_join(response, by = "codigo_BB")


#Quedarnos con aquellos que cumplen con el valor de QC en el archivo generado con los archivos tsv
datos_full <- datos_unidos %>% 
  full_join(ctDNA_QC, by = "archivo") 

datos_selected <- datos_full %>% 
  filter(detection_class == "selected")

datos_quitados <- datos_full %>% 
  filter(detection_class == "quitadas")  


#Esto es porque ya había variantes vistas por Ibone
tipo_variante <- read_xlsx(
  here("Docs", "ctDNA", "RECTO_ctDNA_datosunidos_3.xlsx"), sheet = "datos_selected", col_names = TRUE) 

tipo_variante <- tipo_variante %>% 
  select(Sample.ID, Genes, Coding, Amino.Acid.Change,AMP, ACMG, ClinGen_CGC_VICC, Clinvar_oncogenic, BoostDM_CH, BoostDM, Present_PMID_34663986)

datos_selected_2 <- datos_selected %>% 
  left_join(tipo_variante, by = c("Sample.ID","Genes", "Coding", "Amino.Acid.Change"))


datos_selected_3 <- datos_selected_2  %>% 
  rename(VAF = Mol.Freq..) %>% 
  mutate(VAF = as.numeric(VAF),
         VAF = case_when(Sample.ID == "BT582.D1" & Locus == "chr5:112175207" ~ 0.5081,
                         Sample.ID == "BT899.D1" & Locus == "chr12:25398279" ~ 0.2710, 
                         Sample.ID == "BT1325.D1" & Locus == "chr17:7576851" ~ 1.0316,
                         is.na(Locus) & is.na(VAF) ~ 0,
                         TRUE ~ VAF))

#Quedarnos con aquellos que tienen las dos muestras
datos_pareados <- datos_selected_3 %>% 
  group_by(codigo_BB) %>%
  filter(n_distinct(Sample.Type) == 2) %>% 
  ungroup() %>% 
  arrange(codigo_BB, Sample.Type)



#Guardar datasets------
#datos_selected en el archivo datos_unidos_2...no incluye la info que luego agregó Ibone

writexl::write_xlsx(list("ctDNA_QC" = ctDNA_QC,
                         "datos_selected" = datos_selected_3,
                         "datos_quitados" = datos_quitados,
                         "datos_pareados" = datos_pareados), 
                    here("Datasets", "RECTO_ctDNA_datosunidos.xlsx")) 

##MAF format-----
#Crear variables clínicas para unirlas luego al MAF
MAF_clinical_variables_all <- ctDNA_QC %>%
  select(-response) %>% 
  left_join(recto_DB, by = "codigo_BB") %>% 
  rename(Tumor_Sample_Barcode =  Sample.ID)

MAF_clinical_variables_filtered <- MAF_clinical_variables_all %>% 
  drop_na(response) %>% 
  rename(Sex = sexo,
         BMI_cat = IMC_cat,
         Age = edad_diagnostico,
         Scheme = esquema2,
         Response = response) %>% 
  mutate(Sex = factor(Sex),
         BMI_cat = factor(BMI_cat, 
                          levels = c("underweight", "normalweight", "overweight", "obesity")),
         Scheme = factor(Scheme), 
         Age = as.character(Age)) %>% 
  select(Tumor_Sample_Barcode, codigo_BB, Sample.Type, Sex, BMI_cat, Age, Scheme, Response, TNM_cT, TNM_cN) %>% 
  arrange(Response, codigo_BB, Sample.Type)

MAF_clinical_variables_basal <- MAF_clinical_variables_filtered %>% 
  filter(Sample.Type == "basal") %>% 
  select(-Sample.Type, -codigo_BB) %>%
  arrange(Response)

MAF_clinical_variables_postNAT <- MAF_clinical_variables_filtered %>% 
  filter(Sample.Type == "post_NAT") %>% 
  select(-Sample.Type, -codigo_BB) %>% 
  arrange(Response)

MAF_clinical_variables_paired <- MAF_clinical_variables_filtered %>% 
  filter(n_distinct(Sample.Type) == 2) %>% 
  mutate(Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D3", ".D2"),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, "-segunda tanda", ""),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D4", ".D2")) %>% 
  arrange(Response, Tumor_Sample_Barcode, Sample.Type)

MAF_clinical_variables <- list(
  "MAF_clinical_variables_all" = MAF_clinical_variables_all,
  "MAF_clinical_variables_basal" = MAF_clinical_variables_basal,
  "MAF_clinical_variables_postNAT" = MAF_clinical_variables_postNAT,
  "MAF_clinical_variables_paired" = MAF_clinical_variables_paired)
write_xlsx(
  x = MAF_clinical_variables,
  path = here("Datasets", "MAF_clinical_variables.xlsx"))

##maf df2-------
###Separados-------

maf_oncoclass <- read_xlsx(
  here("Datasets", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_selected", col_names = TRUE)


maf_df2 <- maf_oncoclass %>% 
  drop_na(response) %>% 
  separate(Locus, into=c("Chromosome", "Start_Position"), sep= ":") %>%
  rename(Tumor_Sample_Barcode = Sample.ID,
         Hugo_Symbol = Genes,
         Reference_Allele = Ref,
         Tumor_Seq_Allele2 = Observed.Allele,
         Variant_Type = Type, 
         Variant_Classification = ClinGen_CGC_VICC) %>% 
  select(Tumor_Sample_Barcode, Sample.Type, Hugo_Symbol, Chromosome, Start_Position, Reference_Allele,
         Tumor_Seq_Allele2, Variant_Classification, Variant_Type, Variant.Effect, response, BoostDM_CH, BoostDM, Present_PMID_34663986) %>% 
  mutate(Start_Position = as.numeric(Start_Position),
         End_Position = Start_Position, .after = Start_Position) %>% 
  mutate(Chromosome = case_when(is.na(Chromosome) ~ "chr1", 
                                TRUE ~ Chromosome),
         Hugo_Symbol = case_when(is.na(Hugo_Symbol) ~ "NO_VARIANTS",
                                 TRUE ~ Hugo_Symbol),
         Start_Position = case_when(is.na(Start_Position) ~ 100000,
                                    TRUE ~ Start_Position),
         End_Position = case_when(is.na(End_Position) ~ 100000,
                                  TRUE ~ End_Position), 
         Variant_Classification = case_when(
           is.na(Variant_Classification) ~ "Silent",
           TRUE ~ Variant_Classification),
         Variant_Type = case_when(
           Variant_Type == "SNV" ~ "SNP",
           Variant.Effect == "frameshiftDeletion" ~ "DEL",
           Variant.Effect == "frameshiftInsertion" ~ "INS",
           Variant_Type == "MNV" ~ "DNP",
           is.na(Variant_Type) ~ "SNP")) %>% 
  select(-Variant.Effect, -response) %>% 
  #BT837.D2 y BT1298.D3 solo tienen variantes "Uncertain": se dejan como sin variantes para que aparezcan en el oncoplot
  mutate(Variant_Classification = case_when(Tumor_Sample_Barcode %in% c("BT837.D2", "BT1298.D3") ~ "Silent",
                                            TRUE ~ Variant_Classification),
         Variant_Type = case_when(Tumor_Sample_Barcode %in% c("BT837.D2", "BT1298.D3") ~ "SNP",
                                  TRUE ~ Variant_Type),
         Hugo_Symbol = case_when(Tumor_Sample_Barcode %in% c("BT837.D2", "BT1298.D3") ~ "NO_VARIANTS",
                                 TRUE ~ Hugo_Symbol))

maf_df_restrictivo <- maf_df2 %>% 
  mutate(Variant_Classification = case_when(Hugo_Symbol == "TP53" & Variant_Classification != "Oncogenic" &
                                              BoostDM_CH == "Driver" | 
                                              Present_PMID_34663986 == "M-CHIP" ~ "Silent",
                                            TRUE ~ Variant_Classification),
         Variant_Type = case_when(Hugo_Symbol == "TP53" & Variant_Classification != "Oncogenic" &
                                    BoostDM_CH == "Driver" | 
                                    Present_PMID_34663986 == "M-CHIP" ~ "SNP",
                                  TRUE ~ Variant_Type))

maf_basal2 <- maf_df2 %>% 
  filter(!Variant_Classification %in% c("Likely_Benign", "Low_oncogenic_support", "Uncertain", "Benign")) %>% 
  filter(Sample.Type == "basal") %>%
  select(-Sample.Type)

maf_postNAT2 <- maf_df2 %>% 
  filter(!Variant_Classification %in% c("Likely_Benign", "Low_oncogenic_support", "Uncertain", "Benign")) %>%
  filter(Sample.Type == "post_NAT") %>% 
  select(-Sample.Type)


###Pareados------
maf_oncoclass_pareada <- read_xlsx(
  here("Datasets", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_pareados", col_names = TRUE)

maf_df_pareada <- maf_oncoclass_pareada %>% 
  drop_na(response) %>% 
  separate(Locus, into=c("Chromosome", "Start_Position"), sep= ":") %>%
  rename(Tumor_Sample_Barcode = Sample.ID,
         Hugo_Symbol = Genes,
         Reference_Allele = Ref,
         Tumor_Seq_Allele2 = Observed.Allele,
         Variant_Type = Type, 
         Variant_Classification = ClinGen_CGC_VICC) %>% 
  select(Tumor_Sample_Barcode, Sample.Type, Hugo_Symbol, Chromosome, Start_Position, Reference_Allele,
         Tumor_Seq_Allele2, Variant_Classification, Variant_Type, Variant.Effect, response) %>% 
  mutate(Start_Position = as.numeric(Start_Position),
         End_Position = Start_Position, .after = Start_Position) %>% 
  mutate(Chromosome = case_when(is.na(Chromosome) ~ "chr1", 
                                TRUE ~ Chromosome),
         Hugo_Symbol = case_when(is.na(Hugo_Symbol) ~ "NO_VARIANTS",
                                 TRUE ~ Hugo_Symbol),
         Start_Position = case_when(is.na(Start_Position) ~ 100000,
                                    TRUE ~ Start_Position),
         End_Position = case_when(is.na(End_Position) ~ 100000,
                                  TRUE ~ End_Position), 
         Variant_Classification = case_when(
           is.na(Variant_Classification) ~ "Silent",
           TRUE ~ Variant_Classification),
         Variant_Type = case_when(
           Variant_Type == "SNV" ~ "SNP",
           Variant.Effect == "frameshiftDeletion" ~ "DEL",
           Variant.Effect == "frameshiftInsertion" ~ "INS",
           Variant_Type == "MNV" ~ "DNP",
           is.na(Variant_Type) ~ "SNP")) %>% 
  select(-Variant.Effect, -response) %>% 
  mutate(Variant_Classification = case_when(Tumor_Sample_Barcode == "BT837.D2" ~ "Silent",
                                            TRUE ~ Variant_Classification),
         Variant_Type = case_when(Tumor_Sample_Barcode == "BT837.D2" ~ "SNP",
                                  TRUE ~ Variant_Type),
         Hugo_Symbol = case_when(Tumor_Sample_Barcode == "BT837.D2" ~ "NO_VARIANTS",
                                 TRUE ~ Hugo_Symbol)) %>% 
  filter(!Variant_Classification %in% c("Likely_Benign", "Low_oncogenic_support", "Uncertain", "Benign")) %>%
  select(-Sample.Type) %>% 
  mutate(Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D3", ".D2"),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, "-segunda tanda", ""),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D4", ".D2")) %>% 
  arrange(Tumor_Sample_Barcode)



##Save maf-------

write.table(
  maf_basal2,
  file = here("Datasets", "maf_dataset_basal2.maf"),
  sep = "\t", quote = FALSE,
  row.names = FALSE)

write.table(
  maf_postNAT2,
  file = here("Datasets", "maf_dataset_postNAT2.maf"),
  sep = "\t", quote = FALSE,
  row.names = FALSE)

write.table(
  maf_df_pareada,
  file = here("Datasets", "maf_dataset_pareada.maf"),
  sep = "\t", quote = FALSE,
  row.names = FALSE)
