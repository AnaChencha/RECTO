
library(data.table)
library(readr)
library(purrr)
library(utils)
library(here)
library(readxl)
library(tidyr)
library(maftools)
library(gtsummary)
library(ggplot2)
library(tidyverse)
library(ggpubr)

#Cargar files-------

#Ruta de los archivos tsv

ruta <- "M:/Proyecto_recto/Codigo_analisisR/RECTO/Docs_extra/ctDNA/tsv_files"

#Ruta del archivo de características asociadas a cada archivo tsv

samples <- read_xlsx(
  here("Docs_extra", "ctDNA", "RECTO_samplesinfo.xlsx"))

#Esto es para quitar la muestras repetidas que no queremos

samples$repetida[is.na(samples$repetida)] = "no"

samples_select <- samples %>%
  filter(repetida != "si") %>% 
  select(-repetida)

#MAF file-----

##Archivo unico tsv-----

#Generar una lista de todos los archivos tsv que he cargado

archivos <- list.files(path = ruta, pattern = "\\.tsv$", full.names = TRUE, ignore.case = FALSE)
length(archivos)
head(archivos)

#Leer cada archivo tsv a partir de la línea 15

datos <- archivos %>% 
  lapply(\(x) read.delim(x, skip = 15, na.strings = c("", "NA", "NaN")))

#Para que no de error al juntar todos los archivos tsv, mutate como caracter todos los atributos

datos <- map(datos, ~ mutate(
  .x,
  across(where(~ is.logical(.x) || is.integer(.x) || is.double(.x)), as.character)
))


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
  here("Docs_extra", "ctDNA", "RESULTS-ctDNA-TODO.xlsx"), col_names = TRUE)


ctDNA <- ctDNA %>% 
  select(MB, ng_ul, ng_total, LOD_sec, CFDNA_percentage, MAPD_QC, Limits_of_Detection_percentage)

#Parámetros seleccionados para evaluar la calidad

ctDNA_QC <- ctDNA %>% 
  drop_na(LOD_sec) %>% 
  mutate(detection_class = case_when(LOD_sec <=0.5 ~ "selected",
                                     LOD_sec >0.5 ~ "quitadas")) %>% 
  inner_join(samples_select, by = "MB") 

recto_DB <- read_xlsx(
  here("Datasets", "Recto_analisis.xlsx"))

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
  here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos_3.xlsx"), sheet = "datos_selected", col_names = TRUE) 


tipo_variante <- tipo_variante %>% 
  select(Sample.ID, Genes, Coding, Amino.Acid.Change,AMP, ACMG, ClinGen_CGC_VICC, Clinvar_oncogenic)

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

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Docs_extra/ctDNA")

#datos_selected en el archivo datos_unidos_2...no incluye la info que luego agregó Ibone

writexl::write_xlsx(list("ctDNA_QC" = ctDNA_QC,
                         "datos_selected" = datos_selected_3,
                         "datos_quitados" = datos_quitados,
                         "datos_pareados" = datos_pareados), "RECTO_ctDNA_datosunidos.xlsx") 



##MAF format-----

##maf_df1-------

# maf_oncoclass <- read_xlsx(
#   here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_selected", col_names = TRUE)
# 
# 
# maf_df <- maf_oncoclass %>% 
#   drop_na(response) %>% 
#   separate(Locus, into=c("Chromosome", "Start_Position"), sep= ":") %>%
#   rename(Tumor_Sample_Barcode = Sample.ID,
#          Hugo_Symbol = Genes,
#          Reference_Allele = Ref,
#          Tumor_Seq_Allele2 = Observed.Allele,
#          Variant_Type = Type, 
#          Variant_Classification = Variant.Effect) %>% 
#   select(Tumor_Sample_Barcode, Sample.Type, Hugo_Symbol, Chromosome, Start_Position, Reference_Allele,
#          Tumor_Seq_Allele2, Variant_Classification, Variant_Type) %>% 
#   mutate(Start_Position = as.numeric(Start_Position),
#          End_Position = Start_Position, .after = Start_Position) %>% 
#   mutate(Chromosome = case_when(is.na(Chromosome) ~ "chr1", 
#                                 TRUE ~ Chromosome),
#          Hugo_Symbol = case_when(is.na(Hugo_Symbol) ~ "NO_VARIANTS",
#                                  TRUE ~ Hugo_Symbol),
#          Start_Position = case_when(is.na(Start_Position) ~ 100000,
#                                     TRUE ~ Start_Position),
#          End_Position = case_when(is.na(End_Position) ~ 100000,
#                                   TRUE ~ End_Position), 
#          Variant_Classification = case_when(
#            Variant_Classification == "frameshiftDeletion" ~ "Frame_Shift_Del",
#            Variant_Classification == "frameshiftInsertion" ~ "Frame_Shift_Ins",
#            Variant_Classification == "missense" ~ "Missense_Mutation",
#            Variant_Classification == "nonsense" ~ "Nonsense_Mutation",
#            is.na(Variant_Classification) ~ "Silent"),
#          Variant_Type = case_when(
#            Variant_Type == "SNV" ~ "SNP",
#            Variant_Classification == "Frame_Shift_Del" ~ "DEL",
#            Variant_Classification == "Frame_Shift_Ins" ~ "INS",
#            Variant_Type == "MNV" ~ "DNP",
#            is.na(Variant_Type) ~ "SNP"
#          ))
# 
# 
# maf_basal <- maf_df %>% 
#   filter(Sample.Type == "basal") %>% 
#   select(-Sample.Type)
# 
# maf_postNAT <- maf_df %>% 
#   filter(Sample.Type == "post_NAT") %>% 
#   select(-Sample.Type)

##maf df2-------

###Separados-------

maf_oncoclass <- read_xlsx(
  here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_selected", col_names = TRUE)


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
                                 TRUE ~ Hugo_Symbol))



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
   here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_pareados", col_names = TRUE)
 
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

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")

# write.table(
#   maf_basal,
#   file = "maf_dataset_basal.maf",
#   sep = "\t", quote = FALSE,
#   row.names = FALSE
# )
# 
# 
# write.table(
#   maf_postNAT,
#   file = "maf_dataset_postNAT.maf",
#   sep = "\t", quote = FALSE,
#   row.names = FALSE
# )

write.table(
  maf_basal2,
  file = "maf_dataset_basal2.maf",
  sep = "\t", quote = FALSE,
  row.names = FALSE
)


write.table(
  maf_postNAT2,
  file = "maf_dataset_postNAT2.maf",
  sep = "\t", quote = FALSE,
  row.names = FALSE
)

write.table(
  maf_df_pareada,
  file = "maf_dataset_pareada.maf",
  sep = "\t", quote = FALSE,
  row.names = FALSE
)

###Datos clinicos------

recto_DB <- read_xlsx(
  here("Datasets", "Recto_analisis.xlsx"))

clinicas <- ctDNA_QC %>%
  drop_na(response) %>% 
  select(-response) %>% 
  left_join(recto_DB, by = "codigo_BB") %>% 
  rename(Tumor_Sample_Barcode =  Sample.ID)

clin <- clinicas %>% 
  rename(Sex = sexo,
         BMI_cat = IMC_cat,
         Age = edad_diagnostico,
         Scheme = esquema,
         Response = response) %>% 
  mutate(Sex = factor(Sex, 
                      labels = c("Male", "Female")),
         BMI_cat = factor(BMI_cat, 
                          levels = c("bajo peso", "normal", "sobrepeso", "obesidad"),
                          labels = c("underweight", "normalweight", "overweight","obesity")),
         Scheme = factor(Scheme, labels = c("RAPIDO", "Concomitant")), 
         Age = as.character(Age)) %>% 
  select(Tumor_Sample_Barcode, codigo_BB, Sample.Type, Sex, BMI_cat, Age, Scheme, Response, TNM_cT, TNM_cN) %>% 
  arrange(Response, codigo_BB, Sample.Type)


clin_basal <- clin %>% 
  filter(Sample.Type == "basal") %>% 
  select(-Sample.Type, -codigo_BB) %>%
  arrange(Response)

clin_postNAT <- clin %>% 
  filter(Sample.Type == "post_NAT") %>% 
  select(-Sample.Type, -codigo_BB) %>% 
  arrange(Response)

clin_pareada <- clin %>% 
  filter(n_distinct(Sample.Type) == 2) %>% 
  mutate(Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D3", ".D2"),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, "-segunda tanda", ""),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D4", ".D2")) %>% 
  arrange(Response, codigo_BB)
  

##Oncoplot------

###Oncoplot 1--------
# setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")
# 
# onco_maf_basal <- read.maf("maf_dataset_basal.maf", 
#                             vc_nonSyn = c("Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation",
#                                           "Missense_Mutation"), clinicalData = clin_basal)
# 
# onco_maf_postNAT <- read.maf("maf_dataset_postNAT.maf", 
#                            vc_nonSyn = c("Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation",
#                                          "Missense_Mutation"), clinicalData = clin_postNAT)
# 
# 
# 
# 
# 
# col = c("orchid3","royalblue2", "seagreen3", "salmon1","gray92", "brown4")
# names(col) = c('Frame_Shift_Del','Frame_Shift_Ins', 'Missense_Mutation', 'Nonsense_Mutation', 'Silent',
#                'Multi_Hit')
# 
# 
# setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Analisis/ctDNA")
# pdf("oncoplots.pdf", width = 12, height = 9)
# oncoplot(onco_maf_basal, legendFontSize = 1.3, showTumorSampleBarcodes =FALSE, 
#          drawColBar = TRUE, colors = col, clinicalFeatures = c("Response", "TNM_cT", 
#                                                                "TNM_cN", "Sex", 
#                                                                "BMI_cat", "Scheme"), sortByAnnotation = TRUE,
#          annotationColor = annotation_col, anno_height = 2.5, showTumorSampleBarcodes = TRUE) 
# 
# 
# oncoplot(onco_maf_postNAT, legendFontSize = 1.3, showTumorSampleBarcodes =FALSE,
#          drawColBar = TRUE, colors = col, clinicalFeatures = c("Response", "TNM_cT", 
#                                                                "TNM_cN", "Sex", 
#                                                                "BMI_cat", "Scheme"), sortByAnnotation = TRUE,
#          annotationColor = annotation_col, anno_height = 2.5, showTumorSampleBarcodes = TRUE)
# 
# dev.off()


###Oncoplot 2------

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")

onco_maf_basal2 <- read.maf("maf_dataset_basal2.maf", 
                           vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"), 
                           clinicalData = clin_basal)

onco_maf_postNAT2 <- read.maf("maf_dataset_postNAT2.maf", 
                             vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"), 
                             clinicalData = clin_postNAT)

onco_maf_pareado <- read.maf("maf_dataset_pareada.maf", 
                              vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"), 
                              clinicalData = clin_pareada)

annotation_col <- list(
  Response =c('Bad response' = "red", 'Good response' = "chartreuse4"),
  TNM_cT = c("T2" = "steelblue","T3" = "steelblue2", "T4" = "royalblue4"),
  TNM_cN = c("N0" = "turquoise1", "N1" = "turquoise3", "N2" = "turquoise4", "Nx" = "turquoise"),
  Sex = c("Male" = "goldenrod1", "Female" = "orange"),
  BMI_cat = c("underweight" = "magenta4", "normalweight" = "magenta3", "overweight" = "magenta2", "obesity" = "hotpink2"),
  Scheme = c("RAPIDO" = "lightsalmon1", "Concomitant" = "coral3")
)

col2 = c("orange", "orchid3", "indianred2", "gray92", "brown4")
names(col2) = c('Likely_Oncogenic', 'Moderate_Oncogenic_Support', 'Oncogenic', 'Silent',
               'Multi_Hit')

###Para ordenar el oncoplot por respuesta y muestra: basal - post-NAT
# Extraer el clinical data

clin <- onco_maf_pareado@clinical.data

# Ordenar por Response y luego por código_BB
clin <- clin[order(clin$Response, clin$codigo_BB), ]


# Actualizar el objeto maf con el clinical ordenado
sample_order <- clin$Tumor_Sample_Barcode


setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Analisis/ctDNA")
pdf("oncoplots1.pdf", width = 12, height = 9)


oncoplot(
  onco_maf_basal2, 
  legendFontSize = 1.3, 
  showTumorSampleBarcodes =FALSE, 
  drawColBar = TRUE, 
  colors = col2,
  clinicalFeatures = c("Response", "TNM_cT", 
                       "TNM_cN", "Sex", 
                       "BMI_cat", "Scheme"), 
  sortByAnnotation = TRUE,
  annotationColor = annotation_col, 
  anno_height = 2.5
  ) 



oncoplot(
  onco_maf_postNAT2, 
  legendFontSize = 1.3, 
  showTumorSampleBarcodes = FALSE, 
  drawColBar = TRUE, colors = col2, 
  clinicalFeatures = c("Response", "TNM_cT", 
                       "TNM_cN", "Sex", 
                       "BMI_cat", "Scheme"), 
  sortByAnnotation = TRUE,
  annotationColor = annotation_col, 
  anno_height = 2.5
  )

# Crear el oncoplot sin sortByAnnotation
oncoplot(
  onco_maf_pareado,
  sampleOrder = sample_order,  # ← ESTA ES LA CLAVE
  legendFontSize = 1.3,
  showTumorSampleBarcodes = TRUE,
  drawColBar = TRUE,
  colors = col2,
  clinicalFeatures = c("Response"),
  sortByAnnotation = FALSE,
  annotationColor = annotation_col,
  anno_height = 0.5
)

dev.off()



#QC-----

ctDNA_QC <- read_xlsx(
  here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "ctDNA_QC", col_names = TRUE)

res <- cor.test(
  log10(ctDNA_QC$LOD_sec), 
  log10(ctDNA_QC$ng_ul),
  use = "complete.obs",
  method = "pearson"
)

r <- res$estimate
p <- res$p.value

text_label <- paste0("r = ", round(r,2), "\np = ", signif(p, 3))

A <- ctDNA_QC %>% 
  ggplot(aes(x=log10(LOD_sec), y=log10(ng_ul), color = detection_class)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, color = "black")+
  scale_color_manual(
    values = c("selected" = "black",
               "quitadas" = "red")
  )+
  annotate("text", 
           x= 1,
           y= 1,
           label = text_label,
           hjust = 0,
           vjust = 0,
           size = 5
  ) +
  theme(
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    panel.background = element_blank(),
    axis.text = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 16, face = "bold")
  )

res2 <- cor.test(
  log10(ctDNA_QC$LOD_sec), 
  log10(ctDNA_QC$CFDNA_percentage),
  use = "complete.obs",
  method = "pearson"
)

r2 <- res2$estimate
p2 <- res2$p.value

text_label2 <- paste0("r = ", round(r2,2), "\np = ", signif(p2, 3))

B <- ctDNA_QC %>% 
  ggplot(aes(x=log10(LOD_sec), y=log10(CFDNA_percentage), color = detection_class)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, color = "black")+
  scale_color_manual(
    values = c("selected" = "black",
               "quitadas" = "red")
  )+
  annotate("text", 
           x= 1.4,
           y= 1.99,
           label = text_label2,
           hjust = 0,
           vjust = 0,
           size = 5
  ) +
  theme(
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    panel.background = element_blank(),
    axis.text = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 16, face = "bold")
  )


res3 <- cor.test(
  log10(ctDNA_QC$LOD_sec), 
  log10(ctDNA_QC$ng_total),
  use = "complete.obs",
  method = "pearson"
)

r3 <- res3$estimate
p3 <- res3$p.value

text_label3 <- paste0("r = ", round(r3,2), "\np = ", signif(p3, 3))

C <- ctDNA_QC %>% 
  ggplot(aes(x=log10(LOD_sec), y=log10(ng_total), color = detection_class)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, color = "black")+
  scale_color_manual(
    values = c("selected" = "black",
               "quitadas" = "red")
  )+
  annotate("text", 
           x= 1.4,
           y= 2.5,
           label = text_label3,
           hjust = 0,
           vjust = 0,
           size = 5
  ) +
  theme(
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    panel.background = element_blank(),
    axis.text = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 16, face = "bold")
  )


res4 <- cor.test(
  log10(ctDNA_QC$CFDNA_percentage), 
  log10(ctDNA_QC$ng_total),
  use = "complete.obs",
  method = "pearson"
)

r4 <- res4$estimate
p4 <- res4$p.value

text_label4 <- paste0("r = ", round(r4,2), "\np = ", signif(p4, 3))

D <- ctDNA_QC %>% 
  ggplot(aes(x=log10(CFDNA_percentage), y=log10(ng_total), color = detection_class)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, color = "black")+
  scale_color_manual(
    values = c("selected" = "black",
               "quitadas" = "red")
  )+
  annotate("text", 
           x= 1.8,
           y= 2.5,
           label = text_label4,
           hjust = 0,
           vjust = 0,
           size = 5
  ) +
  theme(
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    panel.background = element_blank(),
    axis.text = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 16, face = "bold")
  )



Tabla_QC <- clinicas %>% 
  select(detection_class, response, Sample.Type, sexo,edad_diagnostico, LOD_sec, 
         ng_ul, ng_total, CFDNA_percentage) 


Tabla_QC_basal <- Tabla_QC %>% 
  filter(Sample.Type == "basal") %>% 
  select(-Sample.Type) %>% 
  tbl_summary(by = detection_class, type = list(where(is.numeric) ~ "continuous",
                                                all_dichotomous() ~ "categorical")) %>% 
  add_p() 
Tabla_QC_basal

Tabla_QC_PT <- Tabla_QC %>% 
  filter(Sample.Type == "post_NAT") %>% 
  select(-Sample.Type) %>% 
  tbl_summary(by = detection_class, type = list(where(is.numeric) ~ "continuous",
                                                all_dichotomous() ~ "categorical")) %>% 
  add_p() 
Tabla_QC_PT




clinicas <- ctDNA_QC %>%
  drop_na(response) %>% 
  select(-response) %>% 
  left_join(recto_DB, by = "codigo_BB") %>% 
  rename(Tumor_Sample_Barcode =  Sample.ID)


Tabla_QC <- clinicas %>% 
  select(detection_class, response, Sample.Type, sexo,edad_diagnostico, LOD_sec, 
         ng_ul, ng_total, CFDNA_percentage) 


Tabla_QC_basal <- Tabla_QC %>% 
  filter(Sample.Type == "basal") %>% 
  select(-Sample.Type) %>% 
  tbl_summary(by = detection_class, type = list(where(is.numeric) ~ "continuous",
                                                all_dichotomous() ~ "categorical")) %>% 
  add_p() 
Tabla_QC_basal

#VAF-----

ctDNA_selected <- read_xlsx(
  here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_selected", col_names = TRUE)

ctDNA_selected_2 <- ctDNA_selected %>% 
  mutate(
    VAF = 
      case_when(
        ClinGen_CGC_VICC %in% c("Likely_Benign", "Benign", "Low_oncogenic_support", "Uncertain") ~ 0,
                TRUE ~ VAF)
    ) %>% 
  group_by(Sample.ID) %>% 
  mutate(VAF_2 = sum(VAF)) %>% 
  ungroup()



df_mostfreq <- ctDNA_selected_2 %>%
  group_by(Sample.ID) %>%
  slice_max(order_by = VAF, n = 1, with_ties = FALSE) %>%
  ungroup() %>% 
  drop_na(response) %>% 
  mutate(
    ClinGen_CGC_VICC = 
      case_when(
        is.na(ClinGen_CGC_VICC) ~ "no mutation", 
        ClinGen_CGC_VICC == "Uncertain" ~ "no mutation",
        TRUE ~ ClinGen_CGC_VICC),
    Genes = 
      case_when(
        ClinGen_CGC_VICC == "no mutation" ~ NA,
        TRUE ~ Genes),
    ClinGen_CGC_VICC = 
      factor(ClinGen_CGC_VICC,
             levels = c("Oncogenic", "Likely_Oncogenic", "Moderate_Oncogenic_Support", "no mutation"))
    )

df_mostfreq_par <- df_mostfreq %>% 
  group_by(codigo_BB) %>%
  filter(n_distinct(Sample.Type) == 2) %>% 
  ungroup() %>% 
  mutate(ctDNA_status = if_else(VAF == 0, "negative", "positive")) 

Good_response <- df_mostfreq_par %>%
  filter(response == "Good response") %>% 
  with(table(ctDNA_status, Sample.Type))

Bad_response <- df_mostfreq_par %>%
  filter(response == "Bad response") %>% 
  with(table(ctDNA_status, Sample.Type))

View(df_mostfreq_par[c("codigo_BB", "VAF", "ctDNA_status")])


df_mostfreq_par %>% count(response, Sample.Type, ctDNA_status)

df_mostfreq_par %>% 
  ggboxplot(x= "Sample.Type", y= "ctDNA_status", facet.by= "response", 
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  labs(title = "", x= "", y = "ctDNA status")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "top", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())



C <- ctDNA_selected_wide  %>% 
  select(codigo_BB, response, VAF_2.basal, VAF_2.post_NAT) %>% 
  pivot_longer(-c(codigo_BB, response), names_to = "Sample.Type", values_to = "VAF_2") %>%
  mutate(Sample.Type = str_replace_all(Sample.Type, "VAF_2.", "")) %>% 
  ggboxplot(x= "Sample.Type", y= "VAF_2", facet.by= "response", 
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "VAF (summary of variants)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "top", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())


col3 = c("indianred2", "orange", "orchid3", "gray92")

df_mostfreq %>%
  filter(Sample.Type == "basal" & response == "Bad response") %>% 
  ggplot(aes(x = reorder(codigo_BB, -VAF), y = VAF, fill = ClinGen_CGC_VICC, VAF))+
  geom_bar(stat = "identity") + 
  geom_text(aes(label = Genes), angle = 45, hjust = 0)+
  scale_fill_manual(values = col3)+
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
  labs(title = "", x= "", y = "Bad response: basal VAF \n(most frequent variant classification)")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, h= 1),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14, face = "bold"))

df_mostfreq %>%
  filter(Sample.Type == "basal" & response == "Good response") %>% 
  ggplot(aes(x = reorder(codigo_BB, -VAF), y = VAF, fill = ClinGen_CGC_VICC, VAF))+
  geom_bar(stat = "identity") + 
  geom_text(aes(label = Genes), angle = 45, hjust = 0)+
  scale_fill_manual(values = col3)+
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
  labs(title = "", x= "", y = "Good response: basal VAF \n(most frequent variant classification)")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, h= 1),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14, face = "bold"))

df_mostfreq %>%
  filter(Sample.Type == "post_NAT" & response == "Bad response") %>% 
  ggplot(aes(x = reorder(codigo_BB, -VAF), y = VAF, fill = ClinGen_CGC_VICC, VAF))+
  geom_bar(stat = "identity") + 
  geom_text(aes(label = Genes), angle = 45, hjust = 0)+
  scale_fill_manual(values = col3)+
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
  labs(title = "", x= "", y = "Bad response: Post NAT VAF \n(most frequent variant classification)")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, h= 1),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14, face = "bold"))

df_mostfreq %>%
  filter(Sample.Type == "post_NAT" & response == "Good response") %>% 
  ggplot(aes(x = reorder(codigo_BB, -VAF), y = VAF, fill = ClinGen_CGC_VICC, VAF))+
  geom_bar(stat = "identity") + 
  geom_text(aes(label = Genes), angle = 45, hjust = 0)+
  scale_fill_manual(values = col3)+
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
  labs(title = "", x= "", y = "Post NAT VAF \n(most frequent variant classification)")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, h= 1),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14, face = "bold"))

  
  


df_max <- ctDNA_selected_2 %>%
  group_by(Sample.ID) %>%
  slice_max(order_by = VAF, n = 1, with_ties = FALSE) %>%
  ungroup() %>% 
  rename(VAF_3 = VAF) %>% 
  select(Sample.ID, VAF_3)


ctDNA_selected_2 <- ctDNA_selected_2 %>% 
  left_join(df_max, by = "Sample.ID")



ctDNA_selected_3 <- ctDNA_selected_2 %>%
  group_by(Sample.ID) %>% 
  mutate(
    kras_presente = if_else(any(Genes == "KRAS"), "si", "no"),
    kras_presente =  case_when(is.na(Genes) ~ "no",
                               TRUE ~ kras_presente) 
    )%>% 
    slice(1) %>% 
    ungroup()
  

Tabla_kras_basal <- ctDNA_selected_3 %>% 
  filter(Sample.Type == "basal") %>% 
  select(response, kras_presente) %>% 
  tbl_summary(by = response, type = list(where(is.numeric) ~ "continuous",
                                                all_dichotomous() ~ "categorical")) %>% 
  add_p() 
Tabla_kras_basal

Tabla_kras_PT <- ctDNA_selected_3 %>% 
  filter(Sample.Type == "post_NAT") %>% 
  select(response, kras_presente) %>% 
  tbl_summary(by = response, type = list(where(is.numeric) ~ "continuous",
                                         all_dichotomous() ~ "categorical")) %>% 
  add_p() 
Tabla_kras_PT

View(ctDNA_selected_3[c("Sample.ID", "Genes", "kras_presente")])


ctDNA_selected_wide <- ctDNA_selected_2 %>% 
  distinct(Sample.ID, .keep_all = TRUE) %>% 
  select(codigo_BB, Sample.Type, response,VAF_2, VAF_3) %>% 
  pivot_wider(names_from = Sample.Type, values_from = c(VAF_2, VAF_3), names_sep = ".") %>% 
  drop_na()

View(ctDNA_selected_wide)

my_comparisons_moment2 <- list(c("basal", "post_NAT"))

my_comparisons <- list(c("Bad response", "Good response"))


A <- ctDNA_selected_2 %>% 
  filter(Sample.Type == "basal") %>% 
  drop_na(response) %>% 
  ggplot(aes(x = response, y= VAF_2))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color = response), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(x= "", y = "Basal VAF (summary of variants)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )

B <- ctDNA_selected_2 %>% 
  filter(Sample.Type == "post_NAT") %>% 
  drop_na(response) %>% 
  ggplot(aes(x = response, y= VAF_2))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color = response), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(x= "", y = "Post NAT VAF (summary of variants)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


C <- ctDNA_selected_wide  %>% 
  select(codigo_BB, response, VAF_2.basal, VAF_2.post_NAT) %>% 
  pivot_longer(-c(codigo_BB, response), names_to = "Sample.Type", values_to = "VAF_2") %>%
  mutate(Sample.Type = str_replace_all(Sample.Type, "VAF_2.", "")) %>% 
  ggboxplot(x= "Sample.Type", y= "VAF_2", facet.by= "response", 
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "VAF (summary of variants)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "top", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())


ggarrange(A, B, C,
          labels = c("A", "B", "C"),
          ncol = 2, nrow = 2, common.legend = TRUE, legend = "top")

A <- ctDNA_selected_2 %>% 
  drop_na(response) %>% 
  filter(Sample.Type == "basal") %>% 
  ggplot(aes(x = response, y= VAF_3))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color = response), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(x= "", y = "VAF (most frequent variant)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


B <- ctDNA_selected_2 %>% 
  drop_na(response) %>% 
  filter(Sample.Type == "post_NAT") %>% 
  ggplot(aes(x = response, y= VAF_3))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color = response), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(x= "", y = "VAF (most frequent variant)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


C <- ctDNA_selected_wide  %>% 
  select(codigo_BB, response, VAF_3.basal, VAF_3.post_NAT) %>% 
  pivot_longer(-c(codigo_BB, response), names_to = "Sample.Type", values_to = "VAF_3") %>%
  mutate(Sample.Type = str_replace_all(Sample.Type, "VAF_3.", "")) %>% 
  ggboxplot(x= "Sample.Type", y= "VAF_3", facet.by= "response", 
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "VAF (most frequent variant)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "top", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

ggarrange(A, B, C,
          labels = c("A", "B", "C"),
          ncol = 2, nrow = 2, common.legend = TRUE, legend = "top")
