#ANÁLISIS DE DATOS RESONANCIA 
#última actualización: 22/10/2025
#elaborado por: Ana Elsa Huerta
#Estos análisis los he hecho en base a lo que tuvimos en la reunión monotemática del 09/09/2025

#Paquetes a instalar
#install.packages("tidyverse")
#install.packages("readxl")
#install.packages("writexl")

#Cargar las librerias ----------
library(readxl)
library(ggplot2)
library(tidyverse)
library(tidyr)
library(dplyr)
library(data.table)
library(writexl)
library(ggpubr)


#Cargar archivo -----------
Recto <- read_xlsx("M:\\Proyecto cáncer recto\\Muestras\\Pacientes GN2022-RECTO_versionBUENA_ 9sep25.xlsx", sheet = "BD_recto_variables",
                              col_names = TRUE)

#BD general -----------
Recto <- Recto %>% 
  drop_na(codigo_BB) %>% 
  select(-NHC) %>% 
  mutate_at(c("sexo", "IMC_cat", "grado_diferenciacion", "TNM_cT", "esquema", "QTesquema",
              "MMRp","TNM_cN", "TNM_cM", "localizacion", "margen_afectacion",
              "EMVI", "afectacion_esfinter", "tumor_mucinoso", "respuesta_RM",
              "mandard", "alcohol", "tabaco", "calidad_mesorrecto", "margen_reseccion_ap",
              "invasion_lifovascular", "invasion_perineural", "TNM_ypT", "TNM_ypN", "TNM_ypM", "adyuvancia",
              "NLR1_cat", "NLR_2_cat"), as.factor) %>% 
  mutate_at(vars(fecha_nacimiento, fecha_diagnostico, fecha_sangrepostneo), as.Date, format = "%Y%m%d") %>% 
  mutate(mandard = case_when(mandard == "1.I" ~ "Good response",
                             mandard == "2.II" ~ "Bad response",
                             mandard == "3.III" ~ "Bad response",
                             mandard == "4.IV" ~ "Bad response",
                             mandard == "5.V" ~ "Bad response",
                             codigo_BB == "BT1150" | codigo_BB == "BT606" ~ "Bad response", 
                             codigo_BB == "BT582" ~ "Good response", #BT1150 no se operó pero decidimos incluirlo en Bad response
                             TRUE ~ mandard), 
         mandard = if_else(codigo_BB == "BT617" | codigo_BB == "BT1013" | codigo_BB == "BB16390", 
                           NA_character_, mandard), #Quitamos estos porque solo han tenido 1 o 2 ciclos. BT617 fue Good response con RAPIDO
         respuesta_RM = case_when(respuesta_RM == "1.parcial" ~ "Incomplete",
                                  respuesta_RM == "2.completa-casi completa" ~ "Incomplete",
                                  respuesta_RM == "3.completa" ~ "Complete"),
         respuesta_RM = if_else(codigo_BB == "BT617" | codigo_BB == "BT1013" | codigo_BB == "BB16390",
                                NA_character_, respuesta_RM),
         mandard = factor(mandard, levels = c("Good response", "Bad response")), 
         respuesta_RM = factor(respuesta_RM),
         TNM_cT = case_when(TNM_cT == "T2." ~ "T2",
                            TNM_cT == "T3." ~ "T3",
                            TNM_cT == "T3a." ~ "T3",
                            TNM_cT == "T3b." ~ "T3",
                            TNM_cT == "T3c." ~ "T3",
                            TNM_cT == "T3d." ~ "T3",
                            TNM_cT == "T4a." ~ "T4",
                            TNM_cT == "T4b." ~ "T4"),
         TNM_cN = case_when(TNM_cN == "N0." ~ "N0",
                            TNM_cN == "N1." ~ "N1",
                            TNM_cN == "N1c." ~ "N1",
                            TNM_cN == "N2." ~ "N2",
                            TNM_cN == "Nx.no es posible evaluar" ~ "Nx"),
         TNM_cM = case_when(TNM_cM == "M0." ~ "M0"),
         TNM_ypT = case_when(TNM_ypT == "Tis." ~ "Tis",
                             TNM_ypT == "T0." ~ "T0",
                             TNM_ypT == "T1" ~ "T1",
                             TNM_ypT == "T2." ~ "T2",
                             TNM_ypT == "T3." ~ "T3",
                             TNM_ypT == "T4b." ~ "T4"),
         TNM_ypN = case_when(TNM_ypN == "N0." ~ "N0",
                             TNM_ypN == "N1." ~ "N1",
                             TNM_ypN == "N1a." ~ "N1", 
                             TNM_ypN == "N1b." ~ "N1",
                             TNM_ypN == "N1c." ~ "N1",
                             TNM_ypN == "N2a." ~ "N2",
                             TNM_ypN == "N2b." ~ "N2"), 
         TNM_ypM = case_when(TNM_ypM == "M0." ~ "M0"),
         TNM_cT = factor(TNM_cT, levels = c("T2", "T3", "T4")),
         TNM_cN = factor(TNM_cN, levels = c("N0", "N1", "N2", "Nx")),
         TNM_ypT = factor(TNM_ypT, levels = c("T0", "Tis", "T2", "T3", "T4")),
         TNM_ypN = factor(TNM_ypN, levels = c("N0", "N1", "N2")),
         IMC_cat = case_when(IMC_cat == "1.bajo peso" ~ "bajo peso",
                             IMC_cat == "2. normal" ~ "normal",
                             IMC_cat == "3.sobrepeso" ~ "sobrepeso",
                             IMC_cat == "4.obesidad I" ~ "obesidad",
                             IMC_cat == "5. obesidadII" ~ "obesidad",
                             IMC_cat == "6.obesidad III" ~ "obesidad"))


Tabla_general <- Recto %>% 
  drop_na(mandard) %>% 
  select(mandard, sexo, peso, talla, IMC, IMC_cat, alcohol, tabaco, esquema, QTesquema, MMRp, grado_diferenciacion,
         TNM_cT, TNM_cN, TNM_cM, localizacion, margen_afectacion, EMVI, afectacion_esfinter, respuesta_RM, respuesta_endoscopia,
         calidad_mesorrecto, margen_reseccion_ap, invasion_lifovascular, invasion_perineural, adyuvancia) %>% 
  tbl_summary(by = mandard, type = list(where(is.numeric) ~ "continuous",
                                        all_dichotomous() ~ "categorical")) %>% 
  add_p() 
Tabla_general

#BT1093 y BT963, muerte prematura, el BT963 hizo esquema rápido y lo terminó, ¿podríamos incluirlo como BAD response?


#View(Recto[c("codigo_BB", "fecha_diagnostico", "esquema","mandard", "respuesta_RM", "difusion_mean1", "difusion_mean2", "dif_mean_por")])

#Normalidad--------

##Resonancia----------

Normalidad_GR <- Recto %>% 
  drop_na(mandard) %>% 
  filter(mandard == "Good response") %>% 
  summarise(n =n(),
            difusion_mean1_n = shapiro.test(difusion_mean1)$p.value,
            difusion_median1_n = shapiro.test(difusion_median1)$p.value,
            difusion_simetria1_n = shapiro.test(difusion_simetria1)$p.value,
            difusion_curtosis1_n = shapiro.test(difusion_curtosis1)$p.value,
            difusion_mean2_n = shapiro.test(difusion_mean2)$p.value,
            difusion_median2_n = shapiro.test(difusion_median2)$p.value,
            difusion_simetria2_n = shapiro.test(difusion_simetria2)$p.value,
            difusion_curtosis2_n = shapiro.test(difusion_curtosis2)$p.value,
            dif_mean_por_n =shapiro.test(dif_mean_por)$p.value,
            dif_median_por_n = shapiro.test(dif_median_por)$p.value,
            dif_simetria_por_n = shapiro.test(dif_simetria_por)$p.value,
            dif_curtosis_por_n = shapiro.test(dif_curtosis_por)$p.value) %>% 
  pivot_longer(!n, names_to = "parameter", values_to = "p.value") %>% 
  mutate(normality = case_when(p.value > 0.05 ~ "normal", 
                               p.value <= 0.05 ~ "not_normal")) %>%  print(n=50)


Normalidad_BR <- Recto %>% 
  drop_na(mandard) %>% 
  filter(mandard == "Bad response") %>% 
  summarise(n =n(),
            difusion_mean1_n = shapiro.test(difusion_mean1)$p.value,
            difusion_median1_n = shapiro.test(difusion_median1)$p.value,
            difusion_simetria1_n = shapiro.test(difusion_simetria1)$p.value,
            difusion_curtosis1_n = shapiro.test(difusion_curtosis1)$p.value,
            difusion_mean2_n = shapiro.test(difusion_mean2)$p.value,
            difusion_median2_n = shapiro.test(difusion_median2)$p.value,
            difusion_simetria2_n = shapiro.test(difusion_simetria2)$p.value,
            difusion_curtosis2_n = shapiro.test(difusion_curtosis2)$p.value,
            dif_mean_por_n =shapiro.test(dif_mean_por)$p.value,
            dif_median_por_n = shapiro.test(dif_median_por)$p.value,
            dif_simetria_por_n = shapiro.test(dif_simetria_por)$p.value,
            dif_curtosis_por_n = shapiro.test(dif_curtosis_por)$p.value) %>% 
  pivot_longer(!n, names_to = "parameter", values_to = "p.value") %>% 
  mutate(normality = case_when(p.value > 0.05 ~ "normal", 
                               p.value <= 0.05 ~ "not_normal")) %>%  print(n=50)  

#normal: difusion_mean1, difusion_simetria1, difusion_mean2, difusion_median2, difusion_simetria2

##Datos clinicos-------

Normalidad_GR_c <- Recto %>% 
  drop_na(mandard) %>% 
  filter(mandard == "Good response") %>% 
  summarise(n =n(),
            peso_n = shapiro.test(peso)$p.value,
            talla_n = shapiro.test(talla)$p.value,
            IMC_n = shapiro.test(IMC)$p.value,
            albumina_1_n = shapiro.test(albumina_1)$p.value,
            neutrofilos_1_n = shapiro.test(neutrofilos_1)$p.value,
            linfocitos_1_n = shapiro.test(linfocitos_1)$p.value,
            plaquetas_1_n = shapiro.test(plaquetas_1)$p.value,
            NLR_1_n = shapiro.test(NLR_1)$p.value,
            PLR_2_n = shapiro.test(PLR_2)$p.value,
            albumina_2_n = shapiro.test(albumina_2)$p.value,
            neutrofilos_2_n = shapiro.test(neutrofilos_2)$p.value,
            linfocitos_2_n = shapiro.test(linfocitos_2)$p.value,
            plaquetas_2_n = shapiro.test(plaquetas_2)$p.value,
            NLR_2_n = shapiro.test(NLR_2)$p.value,
            PLR_2_n = shapiro.test(PLR_2)$p.value) %>% 
  pivot_longer(!n, names_to = "parameter", values_to = "p.value") %>% 
  mutate(normality = case_when(p.value > 0.05 ~ "normal", 
                               p.value <= 0.05 ~ "not_normal")) %>%  print(n=50)


Normalidad_BR_c <- Recto %>% 
  drop_na(mandard) %>% 
  filter(mandard == "Bad response") %>% 
  summarise(n =n(),
            peso_n = shapiro.test(peso)$p.value,
            talla_n = shapiro.test(talla)$p.value,
            IMC_n = shapiro.test(IMC)$p.value,
            albumina_1_n = shapiro.test(albumina_1)$p.value,
            neutrofilos_1_n = shapiro.test(neutrofilos_1)$p.value,
            linfocitos_1_n = shapiro.test(linfocitos_1)$p.value,
            plaquetas_1_n = shapiro.test(plaquetas_1)$p.value,
            NLR_1_n = shapiro.test(NLR_1)$p.value,
            PLR_2_n = shapiro.test(PLR_2)$p.value,
            albumina_2_n = shapiro.test(albumina_2)$p.value,
            neutrofilos_2_n = shapiro.test(neutrofilos_2)$p.value,
            linfocitos_2_n = shapiro.test(linfocitos_2)$p.value,
            plaquetas_2_n = shapiro.test(plaquetas_2)$p.value,
            NLR_2_n = shapiro.test(NLR_2)$p.value,
            PLR_2_n = shapiro.test(PLR_2)$p.value) %>% 
  pivot_longer(!n, names_to = "parameter", values_to = "p.value") %>% 
  mutate(normality = case_when(p.value > 0.05 ~ "normal", 
                               p.value <= 0.05 ~ "not_normal")) %>%  print(n=50)

#Dataset RECTO-----

setwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Datasets")
writexl::write_xlsx(list("recto_DB" = Recto),
                    "Recto_analisis.xlsx")


#ctDNA----

file.choose()

ctDNA_basal <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Docs_extra\\ctDNA\\Results ctDNA recto.xlsx", sheet = "basal",
                   col_names = TRUE)

ctDNA_post_NAT <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Docs_extra\\ctDNA\\Results ctDNA recto.xlsx", sheet = "post_NAT",
                         col_names = TRUE)

Metadata <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Docs_extra\\ctDNA\\Results ctDNA recto.xlsx", sheet = "Metadata",
                            col_names = TRUE)

Metadata_clinicas <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Recto_analisis.xlsx", sheet = "recto_DB",
                               col_names = TRUE)

Metadata_clinicas <- Metadata_clinicas %>% 
  select(codigo_BB, mandard, sexo)



Metadata$repetida[is.na(Metadata$repetida)] = "no"

repetidas <- Metadata %>%
  filter(repetida != "si") %>% 
  inner_join(Metadata_clinicas, by = "codigo_BB")


ctDNA <- rbind(ctDNA_basal, ctDNA_post_NAT)  

ctDNA_QC <- ctDNA %>% 
  select(ID, MB, VAF_Limit_detection_median) %>% 
  drop_na(VAF_Limit_detection_median)

ctDNA_selected <- ctDNA_QC %>% 
  inner_join(repetidas, by = "ID") %>% 
  filter(VAF_Limit_detection_median <=0.5)

ctDNA_quitadas <- repetidas %>% 
  inner_join(ctDNA_QC, by = "ID") %>% 
  filter(VAF_Limit_detection_median >0.5)

View(ctDNA_selected)  


ctDNA_variants <- ctDNA %>% 
  select(ID, Altered_gene, coding, protein, NM, Mol_freq_por, AMP, ACMG, Type_Alteration) %>% 
  inner_join(ctDNA_selected, by = "ID") %>% 
  select(-c(MB.x, MB.y)) %>% 
  mutate(value = 1,
         n = case_when(Altered_gene == "None" ~ 0,
                       TRUE ~ 1)) %>% 
  mutate_at(c("n"), ~na_if(.,0)) %>% 
  drop_na(mandard) %>% 
  arrange(moment, mandard) 


ctDNA_genes <- ctDNA_variants %>% 
  group_by(codigo_BB, moment, mandard) %>% 
  count(Altered_gene) %>% 
  mutate_at(c("n"), ~na_if(.,0)) %>% 
  mutate(value = 1) %>% 
  arrange(moment, mandard) %>% 
  mutate(Altered_gene = factor(Altered_gene, 
                               levels = c("None",
                                          "APC",
                                          "GNAS",
                                          "KRAS",
                                          "NRAS",
                                          "PIK3CA",
                                          "TP53"))) %>% 
  ungroup()


setwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Datasets")
writexl::write_xlsx(list("ctDNA_variants" = ctDNA_variants,
                         "ctDNA_genes" = ctDNA_genes),
                    "ctDNA_analisis.xlsx")

  
ctDNA_genes %>%  
  mutate(moment = factor(moment, labels = c("Basal", "Post-NAT"))) %>% 
  ggplot(aes(Altered_gene, codigo_BB, fill = mandard, alpha = value))+
  geom_tile(colour = "black")+
  scale_alpha_identity(guide = "none") +
  scale_x_discrete(position = "top")+
  geom_text(aes(label = n))+
  scale_fill_manual(values = c("brown1", "palegreen2")) +
  facet_wrap(~moment) +
  xlab("")+
  ylab("Código paciente")+
  labs(fill = "Mandard")+
  theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = .5, size = 12,
                                       face = "italic"),
        axis.title = element_text(size = 15, color = "black"),
        strip.text.x= element_text(size= 14, face = "bold"))




