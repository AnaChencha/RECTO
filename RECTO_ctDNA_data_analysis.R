library(dplyr)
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

#Cargar files-------

#Ruta de los archivos tsv

ruta <- "M:/Proyecto_recto/Codigo_analisisR/RECTO/Docs_extra/ctDNA/tsv_files"

#Ruta del archivo de características asociadas a cada archivo tsv

samples <- read_xlsx(
  here("Docs_extra", "ctDNA", "RECTO_samplesinfo.xlsx"))

#Esto es para quitar la muestras repetidas que no queremos

samples$repetida[is.na(samples$repetida)] = "no"

samples_info <- samples %>%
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
         Info, Variant.ID, Allele.Frequency.., Mol.Freq.., Detection.Limit.., Amino.Acid.Change, Raw.Read.Depth, Mol.Depth,
         WT.Mol.Counts, Detection, Exon, Transcript, Coding, Variant.Effect, ClinVar)


##QC values--------

#Cargar archivos con otros datos de QC que ayudarán a seleccionar las muestras que cumplen limite detección medio <=0.5

ctDNA_basal <- read_xlsx(
  here("Docs_extra", "ctDNA", "Results ctDNA recto.xlsx"), sheet = "Basal", col_names = TRUE)

ctDNA_post_NAT <- read_xlsx(
  here("Docs_extra", "ctDNA", "Results ctDNA recto.xlsx"), sheet = "PostQT", col_names = TRUE)

metadata_ctDNA <- read_xlsx(
  here("Docs_extra", "ctDNA", "Results ctDNA recto.xlsx"), sheet = "Metadata", col_names = TRUE)

#Para quitar las repetidas que no queremos

metadata_ctDNA$repetida[is.na(metadata_ctDNA$repetida)] = "no"

repetidas <- metadata_ctDNA %>%
  filter(repetida != "si")

#Juntar los dos archivos de QC en uno

ctDNA <- rbind(ctDNA_basal, ctDNA_post_NAT)  

#Parámetros seleccionados para evaluar la calidad

ctDNA_QC <- ctDNA %>% 
  drop_na(VAF_Limit_detection_median) %>% 
  select(Sample.ID, MB, VAF_Limit_detection_median, ng_ul, ng_total,Vol_ml, cfDNA_per) %>% 
  mutate(VAF_Limit_detection_median = as.numeric(VAF_Limit_detection_median),
         cfDNA_per = as.numeric(cfDNA_per)) %>% 
  mutate(detection_class = case_when(VAF_Limit_detection_median <=0.5 ~ "selected",
                                     VAF_Limit_detection_median >0.5 ~ "quitadas")) 

#Quedarnos con aquellos que cumplen con el valor de QC en el archivo generado con los archivos tsv

ctDNA_selected <- ctDNA_QC %>% 
  inner_join(repetidas, by = "Sample.ID") %>% 
  filter(VAF_Limit_detection_median <=0.5 & !is.na(VAF_Limit_detection_median)) %>% 
  select(Sample.ID)

ctDNA_quitadas <- repetidas %>% 
  inner_join(ctDNA_QC, by = "Sample.ID") %>% 
  filter(VAF_Limit_detection_median >0.5 | is.na(VAF_Limit_detection_median))

datos_selected <- datos_unidos %>% 
  full_join(samples_info, by = "archivo") %>% 
  relocate(Sample.ID) %>% 
  inner_join(ctDNA_selected, by = "Sample.ID")

#Guardar datasets------

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Docs_extra/ctDNA")

#datos_selected en el archivo datos_unidos_2...no incluye la info que luego agregó Ibone

writexl::write_xlsx(list("datos_selected" = datos_selected,
                         "ctDNA_QC" = ctDNA_QC), "RECTO_ctDNA_datosunidos_2.xlsx") 


##MAF format-----

##maf_df1-------

maf_df <- datos_selected %>% 
  separate(Locus, into=c("Chromosome", "Start_Position"), sep= ":") %>%
  rename(Tumor_Sample_Barcode = Sample.ID,
         Hugo_Symbol = Genes,
         Reference_Allele = Ref,
         Tumor_Seq_Allele2 = Observed.Allele,
         Variant_Type = Type, 
         Variant_Classification = Variant.Effect) %>% 
  select(Tumor_Sample_Barcode, Sample.Type, Hugo_Symbol, Chromosome, Start_Position, Reference_Allele,
         Tumor_Seq_Allele2, Variant_Classification, Variant_Type) %>% 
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
           Variant_Classification == "frameshiftDeletion" ~ "Frame_Shift_Del",
           Variant_Classification == "frameshiftInsertion" ~ "Frame_Shift_Ins",
           Variant_Classification == "missense" ~ "Missense_Mutation",
           Variant_Classification == "nonsense" ~ "Nonsense_Mutation",
           is.na(Variant_Classification) ~ "Silent"),
         Variant_Type = case_when(
           Variant_Type == "SNV" ~ "SNP",
           Variant_Classification == "Frame_Shift_Del" ~ "DEL",
           Variant_Classification == "Frame_Shift_Ins" ~ "INS",
           Variant_Type == "MNV" ~ "DNP",
           is.na(Variant_Type) ~ "SNP"
         ))


maf_basal <- maf_df %>% 
  filter(Sample.Type == "basal") %>% 
  select(-Sample.Type)

maf_postNAT <- maf_df %>% 
  filter(Sample.Type == "post_NAT") %>% 
  select(-Sample.Type)

##maf df2-------

maf_oncoclass <- read_xlsx(
  here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos.xlsx"), col_names = TRUE)

maf_df2 <- maf_oncoclass %>% 
  separate(Locus, into=c("Chromosome", "Start_Position"), sep= ":") %>%
  rename(Tumor_Sample_Barcode = Sample.ID,
         Hugo_Symbol = Genes,
         Reference_Allele = Ref,
         Tumor_Seq_Allele2 = Observed.Allele,
         Variant_Type = Type, 
         Variant_Classification = ClinGen_CGC_VICC) %>% 
  select(Tumor_Sample_Barcode, Sample.Type, Hugo_Symbol, Chromosome, Start_Position, Reference_Allele,
         Tumor_Seq_Allele2, Variant_Classification, Variant_Type, Variant.Effect) %>% 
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
  select(-Variant.Effect)


 maf_basal2 <- maf_df2 %>% 
   filter(Sample.Type == "basal") %>% 
   select(-Sample.Type)
 
 maf_postNAT2 <- maf_df2 %>% 
   filter(Sample.Type == "post_NAT") %>% 
   select(-Sample.Type)

##Save maf-------

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")

write.table(
  maf_basal,
  file = "maf_dataset_basal.maf",
  sep = "\t", quote = FALSE,
  row.names = FALSE
)


write.table(
  maf_postNAT,
  file = "maf_dataset_postNAT.maf",
  sep = "\t", quote = FALSE,
  row.names = FALSE
)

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

###Datos clinicos------


recto_DB <- read_xlsx(
  here("Datasets", "Recto_analisis.xlsx"))

clin <- repetidas %>% 
  inner_join(recto_DB, by = c("codigo_BB")) %>% 
  rename(Tumor_Sample_Barcode = Sample.ID,
         Sex = sexo,
         BMI_cat = IMC_cat,
         Age = edad_diagnostico,
         Scheme = esquema,
         Mandard = mandard) %>% 
  mutate(Sex = factor(Sex, 
                      labels = c("Male", "Female")),
         BMI_cat = factor(BMI_cat, 
                          levels = c("bajo peso", "normal", "sobrepeso", "obesidad"),
                          labels = c("underweight", "normalweight", "overweight","obesity")),
         Scheme = factor(Scheme, labels = c("RAPIDO", "Concomitant")), 
         Age = as.character(Age)) %>% 
  select(Tumor_Sample_Barcode, Sample.Type, Sex, BMI_cat, Age, Scheme, Mandard, TNM_cT, TNM_cN)


clin_basal <- clin %>% 
  filter(Sample.Type == "basal") %>% 
  select(-Sample.Type) %>%
  mutate(Mandard = case_when(is.na(Mandard) ~ "Unknown",
                             TRUE ~ Mandard)) %>% 
  arrange(Mandard)

clin_postNAT <- clin %>% 
  filter(Sample.Type == "post_NAT") %>% 
  select(-Sample.Type) %>% 
  arrange(Mandard)

##QC-----

res <- cor.test(
  log10(ctDNA_QC$VAF_Limit_detection_median), 
  log10(ctDNA_QC$ng_ul),
  use = "complete.obs",
  method = "pearson"
)

r <- res$estimate
p <- res$p.value

text_label <- paste0("r = ", round(r,2), "\np = ", signif(p, 3))

A <- ctDNA_QC %>% 
  drop_na(VAF_Limit_detection_median) %>% 
  ggplot(aes(x=log10(VAF_Limit_detection_median), y=log10(ng_ul), color = detection_class)) +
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
    panel.background = element_blank()
  )

res2 <- cor.test(
  log10(ctDNA_QC$VAF_Limit_detection_median), 
  log10(ctDNA_QC$cfDNA_per),
  use = "complete.obs",
  method = "pearson"
)

r2 <- res2$estimate
p2 <- res2$p.value

text_label2 <- paste0("r = ", round(r2,2), "\np = ", signif(p2, 3))

B <- ctDNA_QC %>% 
  drop_na(VAF_Limit_detection_median) %>% 
  ggplot(aes(x=log10(VAF_Limit_detection_median), y=log10(cfDNA_per), color = detection_class)) +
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
    panel.background = element_blank()
  )


res3 <- cor.test(
  log10(ctDNA_QC$VAF_Limit_detection_median), 
  log10(ctDNA_QC$ng_total),
  use = "complete.obs",
  method = "pearson"
)

r3 <- res3$estimate
p3 <- res3$p.value

text_label3 <- paste0("r = ", round(r3,2), "\np = ", signif(p3, 3))

C <- ctDNA_QC %>% 
  drop_na(VAF_Limit_detection_median) %>% 
  ggplot(aes(x=log10(VAF_Limit_detection_median), y=log10(ng_total), color = detection_class)) +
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
    panel.background = element_blank()
  )


res4 <- cor.test(
  log10(ctDNA_QC$cfDNA_per), 
  log10(ctDNA_QC$ng_total),
  use = "complete.obs",
  method = "pearson"
)

r4 <- res4$estimate
p4 <- res4$p.value

text_label4 <- paste0("r = ", round(r4,2), "\np = ", signif(p4, 3))

D <- ctDNA_QC %>% 
  drop_na(VAF_Limit_detection_median) %>%
  ggplot(aes(x=log10(cfDNA_per), y=log10(ng_total), color = detection_class)) +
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
    panel.background = element_blank()
  )


Tabla_QC <- ctDNA_QC %>% 
  inner_join(metadata_ctDNA, by = "Sample.ID") %>%
  inner_join(recto_DB, by = "codigo_BB") %>% 
  filter(repetida != "si" | is.na(repetida)) %>% 
  select(detection_class, mandard, sexo, Sample.Type, edad_diagnostico, VAF_Limit_detection_median, 
         ng_ul, ng_total, cfDNA_per) 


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




##Oncoplot------

###Oncoplot 1--------
setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")

onco_maf_basal <- read.maf("maf_dataset_basal.maf", 
                            vc_nonSyn = c("Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation",
                                          "Missense_Mutation"), clinicalData = clin_basal)

onco_maf_postNAT <- read.maf("maf_dataset_postNAT.maf", 
                           vc_nonSyn = c("Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation",
                                         "Missense_Mutation"), clinicalData = clin_postNAT)





col = c("orchid3","royalblue2", "seagreen3", "salmon1","gray92", "brown4")
names(col) = c('Frame_Shift_Del','Frame_Shift_Ins', 'Missense_Mutation', 'Nonsense_Mutation', 'Silent',
               'Multi_Hit')

annotation_col <- list(
  Mandard =c('Bad response' = "red", 'Good response' = "chartreuse4", "Unknown" = "gray"),
  TNM_cT = c("T3" = "steelblue2", "T4" = "royalblue4"),
  TNM_cN = c("N0" = "turquoise1", "N1" = "turquoise3", "N2" = "turquoise4", "Nx" = "turquoise"),
  Sex = c("Male" = "goldenrod1", "Female" = "orange"),
  BMI_cat = c("underweight" = "magenta4", "normalweight" = "magenta3", "overweight" = "magenta2", "obesity" = "hotpink2"),
  Scheme = c("RAPIDO" = "lightsalmon1", "Concomitant" = "coral3")
)

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Analisis/ctDNA")
pdf("oncoplots.pdf", width = 12, height = 9)
oncoplot(onco_maf_basal, legendFontSize = 1.3, showTumorSampleBarcodes =FALSE, 
         drawColBar = TRUE, colors = col, clinicalFeatures = c("Mandard", "TNM_cT", 
                                                               "TNM_cN", "Sex", 
                                                               "BMI_cat", "Scheme"), sortByAnnotation = TRUE,
         annotationColor = annotation_col, anno_height = 2.5) 


oncoplot(onco_maf_postNAT, legendFontSize = 1.3, showTumorSampleBarcodes =FALSE,
         drawColBar = TRUE, colors = col, clinicalFeatures = c("Mandard", "TNM_cT", 
                                                               "TNM_cN", "Sex", 
                                                               "BMI_cat", "Scheme"), sortByAnnotation = TRUE,
         annotationColor = annotation_col, anno_height = 2.5)

dev.off()


###Oncoplot 2------

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")

onco_maf_basal2 <- read.maf("maf_dataset_basal2.maf", 
                           vc_nonSyn = c("Likely_Benign", "Likely_Oncogenic", "Moderate_Oncogenic_Support",
                                         "Oncogenic", "Uncertain"), clinicalData = clin_basal)

onco_maf_postNAT2 <- read.maf("maf_dataset_postNAT2.maf", 
                             vc_nonSyn = c("Likely_Benign", "Likely_Oncogenic", "Moderate_Oncogenic_Support",
                                           "Oncogenic", "Uncertain"), clinicalData = clin_postNAT)




col2 = c("seagreen3", "orange","orchid3", "indianred2","royalblue2","gray92", "brown4")
names(col2) = c('Likely_Benign','Likely_Oncogenic', 'Moderate_Oncogenic_Support', 'Oncogenic', 'Uncertain','Silent',
               'Multi_Hit')


setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Analisis/ctDNA")
pdf("oncoplots2.pdf", width = 12, height = 9)
oncoplot(onco_maf_basal2, legendFontSize = 1.3, showTumorSampleBarcodes =FALSE, 
         drawColBar = TRUE, colors = col2,clinicalFeatures = c("Mandard", "TNM_cT", 
                                                               "TNM_cN", "Sex", 
                                                               "BMI_cat", "Scheme"), sortByAnnotation = TRUE,
         annotationColor = annotation_col, anno_height = 2.5) 

oncoplot(onco_maf_postNAT2, legendFontSize = 1.3, showTumorSampleBarcodes =FALSE,
         drawColBar = TRUE, colors = col2, clinicalFeatures = c("Mandard", "TNM_cT", 
                                                               "TNM_cN", "Sex", 
                                                               "BMI_cat", "Scheme"), sortByAnnotation = TRUE,
         annotationColor = annotation_col, anno_height = 2.5)

dev.off()






    






