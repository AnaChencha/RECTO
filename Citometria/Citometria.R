#ANÁLISIS CITOMETRÍA
#última actualización: 22/10/2024
#elaborado por: Ana Elsa Huerta

#Cargar las librerias ----------
library(readxl)
library(ggplot2)
library(tidyverse)
library(ggpubr)

#file.choose()

citometria <- read_xlsx("M:\\Proyecto cáncer recto\\Citometría\\Cytometry_together.xlsx",
                        col_names = TRUE)

datos_clinicos <- read_xlsx("M:\\Proyecto cáncer recto\\Muestras\\Pacientes GN2022-RECTO.xlsx", sheet = "BD_recto_variables",
                            col_names = TRUE)



citometria_full <- citometria %>%
  select(-c(Neo_type, Resp_Mandard)) %>%
  inner_join(datos_clinicos, by = "codigo_BB") %>%
  drop_na(mandard)

citometria_full$mandard <- recode(citometria_full$mandard, "1.I" = "TRG 1",
                           "2.II" = "TRG 2-5",
                           "3.III" = "TRG 2-5",
                           "4.IV" = "TRG 2-5",
                           "5.V" = "TRG 2-5")

citometria_full$mandard <- factor(citometria_full$mandard,
                           levels = c("TRG 1", "TRG 2-5"))


#citometria_full %>% 
  #count(codigo_BB, mandard) 

str(citometria_full)

#Generate change ------
#Formula: (Fin_QT - Basal)*100/Basal (percentage of change regarding basal)

citometria_full <- citometria_full %>%
  mutate(per_dif_LDN = ((LDN_finQT - LDN_basal)*100)/LDN_basal,
         per_dif_CD3 = ((CD3_finQT - CD3_basal)*100)/CD3_basal,
         per_dif_CD4 = ((CD4_finQT - CD4_basal)*100)/CD4_basal,
         per_dif_CD4FOXP3 = ((CD4FOXP3_finQT - CD4FOXP3_basal)*100)/CD4FOXP3_basal,
         per_dif_CD8 = ((CD8_finQT - CD8_basal)*100)/CD8_basal,
         per_dif_CD8KLGR1 = ((CD8KLGR1_finQT - CD8KLGR1_basal)*100)/CD8KLGR1_basal,
         per_dif_CD8CD28 = ((CD8CD28_finQT - CD8CD28_basal)*100)/CD8CD28_basal,
         per_dif_CD11b = ((CD11b_finQT - CD11b_basal)*100)/CD11b_basal,
         per_dif_CD66b = ((CD66b_finQT - CD66b_basal)*100)/CD66b_basal,
         per_dif_CD66bHLADRCD33 = ((CD66bHLADRCD33_finQT - CD66bHLADRCD33_basal)*100)/CD66bHLADRCD33_basal,
         per_dif_CD14 = ((CD14_finQT - CD14_basal)*100)/CD14_basal,
         per_dif_CD14HLADRCD33 = ((CD14HLADRCD33_finQT - CD14HLADRCD33_basal)*100)/CD14HLADRCD33_basal,
         per_dif_CD66bCD14 =((CD66bCD14_finQT - CD66bCD14_basal)*100)/CD66bCD14_basal,
         per_dif_CD66bCD14HLADRCD33 = ((CD66bCD14HLADRCD33_finQT - CD66bCD14HLADRCD33_basal)*100)/CD66bCD14HLADRCD33_basal,
         per_dif_PDL1 = ((PDL1_finQT - PDL1_basal)*100)/PDL1_basal,
         per_dif_Fceria = ((Fceria_finQT - Fceria_basal)*100)/Fceria_basal,
         per_dif_CD4PD1 = ((CD4PD1_finQT - CD4PD1_basal)*100)/CD4PD1_basal, 
         per_dif_CD8PD1 = ((CD8PD1_finQT - CD8PD1_basal)*100)/CD8PD1_basal,
         per_dif_TCRgd = ((TCRdg_finQT - TCRgd_basal)*100)/TCRgd_basal
         )
citometria_full


##Formula para calcular el cambio: Fin_QT - Basal / un dato negativo implica disminución respeto al basal

citometria_full <- citometria_full %>%
  mutate(dif_LDN = LDN_finQT - LDN_basal,
         dif_CD3 = CD3_finQT - CD3_basal,
         dif_CD4 = CD4_finQT - CD4_basal,
         dif_CD4FOXP3 = CD4FOXP3_finQT - CD4FOXP3_basal,
         dif_CD8 = CD8_finQT - CD8_basal,
         dif_CD8KLGR1 = CD8KLGR1_finQT - CD8KLGR1_basal,
         dif_CD8CD28 = CD8CD28_finQT - CD8CD28_basal,
         dif_CD11b = CD11b_finQT - CD11b_basal,
         dif_CD66b = CD66b_finQT - CD66b_basal,
         dif_CD66bHLADRCD33 = CD66bHLADRCD33_finQT - CD66bHLADRCD33_basal,
         dif_CD14 = CD14_finQT - CD14_basal,
         dif_CD14HLADRCD33 = CD14HLADRCD33_finQT - CD14HLADRCD33_basal,
         dif_CD66bCD14 =CD66bCD14_finQT - CD66bCD14_basal,
         dif_CD66bCD14HLADRCD33 = CD66bCD14HLADRCD33_finQT - CD66bCD14HLADRCD33_basal,
         dif_PDL1 = PDL1_finQT - PDL1_basal,
         dif_Fceria = Fceria_finQT - Fceria_basal,
         dif_CD4PD1 = CD4PD1_finQT - CD4PD1_basal, 
         dif_CD8PD1 = CD8PD1_finQT - CD8PD1_basal,
         dif_TCRgd = TCRdg_finQT - TCRgd_basal
  )
citometria_full



#Basal and Fin_QT: Mandard------

CompBasal_FinQT <- citometria_full %>%
  summarise(n = n(),
            LDN_basal = wilcox.test(LDN_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD3_basal = wilcox.test(CD3_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD4_basal = wilcox.test(CD4_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD4FOXP3_basal = wilcox.test(CD4FOXP3_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD8_basal = wilcox.test(CD8_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD8KLGR1_basal = wilcox.test(CD8KLGR1_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD8CD28_basal = wilcox.test(CD8CD28_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD11b_basal = wilcox.test(CD11b_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD66b_basal = wilcox.test(CD66b_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD66bHLADRCD33_basal = wilcox.test(CD66bHLADRCD33_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD14_basal = wilcox.test(CD14_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD14HLADRCD33_basal = wilcox.test(CD14HLADRCD33_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD66bCD14_basal = wilcox.test(CD66bCD14_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD66bCD14HLADRCD33_basal = wilcox.test(CD66bCD14HLADRCD33_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            PDL1_basal = wilcox.test(PDL1_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            Fceria_basal = wilcox.test(Fceria_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD4PD1_basal = wilcox.test(CD4PD1_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD8PD1_basal = wilcox.test(CD8PD1_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            TCRgd_basal = wilcox.test(TCRgd_basal~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            LDN_finQT = wilcox.test(LDN_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD3_finQT = wilcox.test(CD3_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD4_finQT = wilcox.test(CD4_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD4FOXP3_finQT = wilcox.test(CD4FOXP3_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD8_finQT = wilcox.test(CD8_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD8KLGR1_finQT = wilcox.test(CD8KLGR1_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD8CD28_finQT = wilcox.test(CD8CD28_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD11b_finQT = wilcox.test(CD11b_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD66b_finQT = wilcox.test(CD66b_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD66bHLADRCD33_finQT = wilcox.test(CD66bHLADRCD33_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD14_finQT = wilcox.test(CD14_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD14HLADRCD33_finQT = wilcox.test(CD14HLADRCD33_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD66bCD14_finQT = wilcox.test(CD66bCD14_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD66bCD14HLADRCD33_finQT = wilcox.test(CD66bCD14HLADRCD33_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            PDL1_finQT = wilcox.test(PDL1_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            Fceria_finQT = wilcox.test(Fceria_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD4PD1_finQT = wilcox.test(CD4PD1_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            CD8PD1_finQT = wilcox.test(CD8PD1_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            TCRdg_finQT = wilcox.test(TCRdg_finQT~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value) %>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  filter(p.value <= 0.1) #He filtrado las significativas o con tendencia de acuerdo al p.value
CompBasal_FinQT


#Comparison in changes --------

#str(citometria_full)

Comp_per_change <- citometria_full %>%
  summarise(n = n(),
            per_dif_LDN = wilcox.test(per_dif_LDN~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD3 = wilcox.test(per_dif_CD3~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD4 = wilcox.test(per_dif_CD4~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD4FOXP3 = wilcox.test(per_dif_CD4FOXP3~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD8 = wilcox.test(per_dif_CD8~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD8KLGR1 = wilcox.test(per_dif_CD8KLGR1~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD8CD28 = wilcox.test(per_dif_CD8CD28~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD11b = wilcox.test(per_dif_CD11b~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD66b = wilcox.test(per_dif_CD66b~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD66bHLADRCD33 = wilcox.test(per_dif_CD66bHLADRCD33~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD14 = wilcox.test(per_dif_CD14~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD14HLADRCD33 = wilcox.test(per_dif_CD14HLADRCD33~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD66bCD14 = wilcox.test(per_dif_CD66bCD14~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD66bCD14HLADRCD33 = wilcox.test(per_dif_CD66bCD14HLADRCD33~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_PDL1 = wilcox.test(per_dif_PDL1~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_Fceria = wilcox.test(per_dif_Fceria~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD4PD1 = wilcox.test(per_dif_CD4PD1~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_CD8PD1 = wilcox.test(per_dif_CD8PD1~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            per_dif_TCRgd = wilcox.test(per_dif_TCRgd~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value) %>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  filter(p.value <= 0.1) #He filtrado las significativas o con tendencia de acuerdo al p.value
Comp_per_change

Comp_change <- citometria_full %>%
  summarise(n = n(),
            dif_LDN = wilcox.test(dif_LDN~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD3 = wilcox.test(dif_CD3~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD4 = wilcox.test(dif_CD4~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD4FOXP3 = wilcox.test(dif_CD4FOXP3~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD8 = wilcox.test(dif_CD8~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD8KLGR1 = wilcox.test(dif_CD8KLGR1~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD8CD28 = wilcox.test(dif_CD8CD28~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD11b = wilcox.test(dif_CD11b~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD66b = wilcox.test(dif_CD66b~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD66bHLADRCD33 = wilcox.test(dif_CD66bHLADRCD33~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD14 = wilcox.test(dif_CD14~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD14HLADRCD33 = wilcox.test(dif_CD14HLADRCD33~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD66bCD14 = wilcox.test(dif_CD66bCD14~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD66bCD14HLADRCD33 = wilcox.test(dif_CD66bCD14HLADRCD33~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_PDL1 = wilcox.test(dif_PDL1~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_Fceria = wilcox.test(dif_Fceria~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD4PD1 = wilcox.test(dif_CD4PD1~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_CD8PD1 = wilcox.test(dif_CD8PD1~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value,
            dif_TCRgd = wilcox.test(dif_TCRgd~mandard, data=citometria_full, exact = FALSE, paired = FALSE)$p.value) %>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  filter(p.value <= 0.1) #He filtrado las significativas o con tendencia de acuerdo al p.value
Comp_change


#Basal vs Fin_QT: Mandard ------  

##Mandard TRG 1 ----

Basal_FinQT_TRG1 <- citometria_full %>%
  filter(mandard == "TRG 1")%>%
  summarise(n = n(),
            LDN = wilcox.test(LDN_basal, LDN_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD3 = wilcox.test(CD3_basal, CD3_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD4 = wilcox.test(CD4_basal, CD4_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD4FOXP3 = wilcox.test(CD4FOXP3_basal, CD4FOXP3_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD8 = wilcox.test(CD8_basal, CD8_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD8KLGR1 = wilcox.test(CD8KLGR1_basal, CD8KLGR1_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD8CD28 = wilcox.test(CD8CD28_basal, CD8CD28_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD11b = wilcox.test(CD11b_basal, CD11b_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD66b = wilcox.test(CD66b_basal, CD66b_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD66bHLADRCD33 = wilcox.test(CD66bHLADRCD33_basal, CD66bHLADRCD33_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD14 = wilcox.test(CD66bCD14HLADRCD33_basal, CD66bCD14HLADRCD33_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD14HLADRCD33 = wilcox.test(CD14HLADRCD33_basal, CD14HLADRCD33_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD66bCD14 = wilcox.test(CD66bCD14_basal, CD66bCD14_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD66bCD14HLADRCD33 = wilcox.test(CD66bCD14HLADRCD33_basal, CD66bCD14HLADRCD33_finQT, exact = FALSE, paired = TRUE)$p.value,
            PDL1 = wilcox.test(PDL1_basal, PDL1_finQT, exact = FALSE, paired = TRUE)$p.value,
            Fceria = wilcox.test(Fceria_basal, Fceria_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD4PD1 = wilcox.test(CD4PD1_basal, CD4PD1_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD8PD1 = wilcox.test(CD8PD1_basal, CD8PD1_finQT, exact = FALSE, paired = TRUE)$p.value,
            TCRgd = wilcox.test(TCRgd_basal, TCRdg_finQT, exact = FALSE, paired = TRUE)$p.value)%>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  filter(p.value <= 0.1) #He filtrado las significativas o con tendencia de acuerdo al p.value
Basal_FinQT_TRG1

##Mandard TRG 2-5 ----

Basal_FinQT_TRG2_5 <- citometria_full %>%
  filter(mandard == "TRG 2-5")%>%
  summarise(n = n(),
            LDN = wilcox.test(LDN_basal, LDN_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD3 = wilcox.test(CD3_basal, CD3_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD4 = wilcox.test(CD4_basal, CD4_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD4FOXP3 = wilcox.test(CD4FOXP3_basal, CD4FOXP3_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD8 = wilcox.test(CD8_basal, CD8_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD8KLGR1 = wilcox.test(CD8KLGR1_basal, CD8KLGR1_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD8CD28 = wilcox.test(CD8CD28_basal, CD8CD28_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD11b = wilcox.test(CD11b_basal, CD11b_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD66b = wilcox.test(CD66b_basal, CD66b_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD66bHLADRCD33 = wilcox.test(CD66bHLADRCD33_basal, CD66bHLADRCD33_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD14 = wilcox.test(CD66bCD14HLADRCD33_basal, CD66bCD14HLADRCD33_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD14HLADRCD33 = wilcox.test(CD14HLADRCD33_basal, CD14HLADRCD33_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD66bCD14 = wilcox.test(CD66bCD14_basal, CD66bCD14_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD66bCD14HLADRCD33 = wilcox.test(CD66bCD14HLADRCD33_basal, CD66bCD14HLADRCD33_finQT, exact = FALSE, paired = TRUE)$p.value,
            PDL1 = wilcox.test(PDL1_basal, PDL1_finQT, exact = FALSE, paired = TRUE)$p.value,
            Fceria = wilcox.test(Fceria_basal, Fceria_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD4PD1 = wilcox.test(CD4PD1_basal, CD4PD1_finQT, exact = FALSE, paired = TRUE)$p.value,
            CD8PD1 = wilcox.test(CD8PD1_basal, CD8PD1_finQT, exact = FALSE, paired = TRUE)$p.value,
            TCRgd = wilcox.test(TCRgd_basal, TCRdg_finQT, exact = FALSE, paired = TRUE)$p.value) %>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  filter(p.value <= 0.1) #He filtrado las significativas o con tendencia de acuerdo al p.value
Basal_FinQT_TRG2_5

n_citometria <-  citometria_full %>% 
  drop_na(LDN_basal) %>%
  count(mandard, esquema) 
n_citometria

n_citometria <-  citometria_full %>% 
  drop_na(LDN_finQT) %>%
  count(mandard, esquema) 
n_citometria

#Gráficos citometría-----

setwd("M:/Proyecto cáncer recto/Codigo_analisisR/Graficos_citometria/") #Fijar directorio
#dir.create("Graficos_1/") #Para crear una carpeta


my_comparisons <- list(c("TRG 1", "TRG 2-5"))

pdf("Graficos_1/Comp_response.pdf",width = 8, height = 8)



ggplot(citometria_full, aes(x=mandard, y=LDN_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal LDN", x= "", y = "% CD116+CD66b+ \n(from single viable cells)")+
  #xlab("") + ylab("% CD116+CD66b+ \n(from single viable cells)") + 
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))

ggplot(citometria_full, aes(x=mandard, y=CD66b_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal sample", x= "", y = "% CD66b+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))

ggplot(citometria_full, aes(x=mandard, y=CD8KLGR1_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal sample", x= "", y = "% CD8+CD4-KLRG1+CD28- \n(from single viable CD3+ cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))


ggplot(citometria_full, aes(x=mandard, y=CD66bCD14_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal sample", x= "", y = "% CD66b-CD14+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))


ggplot(citometria_full, aes(x=mandard, y=Fceria_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal sample", x= "", y = "% Fc\u03b5ri\u03b1+ \n(from single, viable CD4 cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))

ggplot(citometria_full, aes(x=mandard, y=TCRgd_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal sample", x= "", y = "% TCR\u03B3\u03B4+ \n(from single, viable CD3 cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))


ggplot(citometria_full, aes(x=mandard, y=CD14HLADRCD33_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal sample", x= "", y = "% CD14-HLADR-CD33 \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))

ggplot(citometria_full, aes(x=mandard, y=dif_CD14HLADRCD33, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Change FinQT - Basal", x= "", y = "CD14+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -1))

ggplot(citometria_full, aes(x=mandard, y=dif_LDN, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Change FinQT - Basal", x= "", y = "% CD116+CD66b+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -1))

ggplot(citometria_full, aes(x=mandard, y=CD8KLGR1_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal sample", x= "", y = "% CD8+CD4-KLRG1+CD28- \n(from single viable CD3+ cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))


ggplot(citometria_full, aes(x=mandard, y=CD4PD1_finQT, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Post-treatment sample", x= "", y = "% CD4+CD8-PD1+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))

ggplot(citometria_full, aes(x=mandard, y=dif_CD14, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Change FinQT - Basal", x= "", y = "% CD14+CD66b- \n(from single viable CD11b+ cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))

ggplot(citometria_full, aes(x=mandard, y=dif_Fceria, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Change FinQT - Basal", x= "", y = "% Fc\u03b5ri\u03b1+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))

ggplot(citometria_full, aes(x=mandard, y=per_dif_CD14, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "% change FinQT - Basal", x= "", y = "CD14+CD66b- \n(from single viable CD11b+ cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))

ggplot(citometria_full, aes(x=mandard, y=per_dif_Fceria, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "% change FinQT - Basal", x= "", y = "Fc\u03b5ri\u03b1+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -0.5))


ggplot(citometria_full, aes(x=mandard, y=dif_LDN, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Change FinQT - Basal", x= "", y = "% CD116+CD66b+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 20, face = "bold", hjust = -1))

dev.off()

#Dinámicas -----

setwd("M:/Proyecto cáncer recto/Citometría")

pdf("Graficos/Dinamicas.pdf",width = 8, height = 8)

citometria_full %>%
  drop_na(Fceria_basal)%>%
  drop_na(Fceria_finQT) %>%
  select(codigo_BB, mandard, Fceria_basal, Fceria_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics Fc\u03b5ri\u03b1+", x= "", y = "% Fc\u03b5ri\u03b1+ \n(from single, viable CD4 cells)",
       fill = "Mandard")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2))

citometria_full %>%
  drop_na(Fceria_basal)%>%
  drop_na(Fceria_finQT) %>%
  select(codigo_BB, mandard, Fceria_basal, Fceria_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics Fc\u03b5ri\u03b1+ grouping by Mandard", x= "", y = "% Fc\u03b5ri\u03b1+ \n(from single, viable CD4 cells)")+
  facet_wrap(~mandard, scales = "free") +
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2),
        strip.text = element_text(size = 14, face = "bold"),
        legend.position = "none")

citometria_full %>%
  drop_na(LDN_basal)%>%
  drop_na(LDN_finQT) %>%
  select(codigo_BB, mandard, LDN_basal, LDN_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics LDN", x= "", y = "% CD116+CD66b+ \n(from single viable cells)",
       fill = "Mandard")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2))

citometria_full %>%
  drop_na(LDN_basal)%>%
  drop_na(LDN_finQT) %>%
  select(codigo_BB, mandard, LDN_basal, LDN_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics LDN grouping by Mandard", x= "", y = "% CD116+CD66b+ \n(from single viable cells)")+
  facet_wrap(~mandard, scales = "free") +
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2),
        strip.text = element_text(size = 14, face = "bold"),
        legend.position = "none")

citometria_full %>%
  drop_na(CD66b_basal)%>%
  drop_na(CD66b_finQT) %>%
  select(codigo_BB, mandard, CD66b_basal, CD66b_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics CD66b", x= "", y = "% CD66b+ \n(from single viable cells)",
       fill = "Mandard")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2))

citometria_full %>%
  drop_na(CD66b_basal)%>%
  drop_na(CD66b_finQT) %>%
  select(codigo_BB, mandard, CD66b_basal, CD66b_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics CD66b grouping by Mandard", x= "", y = "% CD66b+ \n(from single viable cells)")+
  facet_wrap(~mandard, scales = "free") +
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2),
        strip.text = element_text(size = 14, face = "bold"),
        legend.position = "none")



citometria_full %>%
  drop_na(TCRgd_basal)%>%
  drop_na(TCRdg_finQT) %>%
  select(codigo_BB, mandard, TCRgd_basal, TCRdg_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics TCR\u03B3\u03B4", x= "", y = "% TCR\u03B3\u03B4+ \n(from single, viable CD3 cells)",
       fill = "Mandard")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2))

citometria_full %>%
  drop_na(TCRgd_basal)%>%
  drop_na(TCRdg_finQT) %>%
  select(codigo_BB, mandard, TCRgd_basal, TCRdg_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics TCR\u03B3\u03B4 grouping by Mandard", x= "", y = "% TCR\u03B3\u03B4+ \n(from single, viable CD3 cells)")+
  facet_wrap(~mandard, scales = "free") +
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2),
        strip.text = element_text(size = 14, face = "bold"),
        legend.position = "none")

citometria_full %>%
  drop_na(CD66bCD14_basal)%>%
  drop_na(CD66bCD14_finQT) %>%
  select(codigo_BB, mandard, CD66bCD14_basal, CD66bCD14_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics CD66b-CD14+ grouping by Mandard", x= "", y = "% CD66b-CD14+ \n(from single viable cells)")+
  facet_wrap(~mandard, scales = "free") +
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = -0.2),
        strip.text = element_text(size = 14, face = "bold"),
        legend.position = "none")

dev.off()

#str(citometria_full)

setwd("M:/Proyecto cáncer recto/Citometría")

pdf("Graficos/Dinamicas_RAPIDO.pdf",width = 8, height = 8)

citometria_full %>%
  filter(esquema == "1.RAPIDO")%>%
  drop_na(LDN_basal)%>%
  drop_na(LDN_finRT) %>%
  drop_na(LDN_finQT) %>%
  select(codigo_BB, mandard, LDN_basal, LDN_finRT, LDN_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("basal", "finRT", "finQT")))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics LDN grouping by Mandard \n(RAPIDO scheme)", x= "", y = "% CD116+CD66b+ \n(from single viable cells)")+
  facet_wrap(~mandard, scales = "free") +
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 14, face = "bold"),
        legend.position = "none")

citometria_full %>%
  filter(esquema == "1.RAPIDO")%>%
  drop_na(CD66b_basal)%>%
  drop_na(CD66b_finRT) %>%
  drop_na(CD66b_finQT) %>%
  select(codigo_BB, mandard, CD66b_basal, CD66b_finRT, CD66b_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("basal", "finRT", "finQT")))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics CD66b+ grouping by Mandard \n(RAPIDO scheme)", x= "", y = "% CD66b+ \n(from single viable cells)")+
  facet_wrap(~mandard, scales = "free") +
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 14, face = "bold"),
        legend.position = "none")

citometria_full %>%
  filter(esquema == "1.RAPIDO")%>%
  drop_na(CD66bCD14_basal)%>%
  drop_na(CD66bCD14_finRT) %>%
  drop_na(CD66bCD14_finQT) %>%
  select(codigo_BB, mandard, CD66bCD14_basal, CD66bCD14_finRT, CD66bCD14_finQT) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("basal", "finRT", "finQT")))%>%
  ggplot(aes(x = moment, y= value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1) +
  scale_fill_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "black") +
  labs(title = "Dynamics CD66b+CD14+ grouping by Mandard \n(RAPIDO scheme)", x= "", y = "% CD66b-CD14+ \n(from single viable cells)")+
  facet_wrap(~mandard, scales = "free") +
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 14, face = "bold"),
        legend.position = "none")


dev.off()

##Recodificar sexo----
citometria_full$sexo <- recode(citometria_full$sexo, "1.varon" = "male",
                               "2.mujer" = "female")

citometria_full$sexo <- factor(citometria_full$sexo,
                               levels = c("female", "male"))

comparisons_sexo <- list(c("female", "male"))

##Graficos sexo ------
###solo lo significativo o con tendencia

setwd("M:/Proyecto cáncer recto/Codigo_analisisR/Graficos_citometria")

pdf("Graficos_1/Comparisons_sexo.pdf",width = 8, height = 8)

ggplot(citometria_full, aes(x=sexo, y=CD3_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("% of basal CD3+ cells") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())


ggplot(citometria_full, aes(x=sexo, y=CD3_finQT, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("red"))+
  xlab("") + ylab("% of post-treatment CD3+ cells") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(citometria_full, aes(x=sexo, y=CD11b_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("% of basal CD11b+ cells") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(citometria_full, aes(x=sexo, y=CD11b_finQT, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("% of post-treatment CD11b+ cells") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(citometria_full, aes(x=sexo, y=Fceria_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Fceria+ basal sample") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())


ggplot(citometria_full, aes(x=sexo, y=Fceria_finQT, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Fceria+ post-treatment sample") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(citometria_full, aes(x=sexo, y=CD8PD1_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("% of basal CD8+PD1+ cells") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(citometria_full, aes(x=sexo, y=CD8PD1_finQT, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("% of post-treatment CD8+PD1+ cells") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(citometria_full, aes(x=sexo, y=TCRgd_basal, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("% of basal TCR\u03B3\u03B4+ \n(from single, viable CD4 cells)") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(citometria_full, aes(x=sexo, y=TCRdg_finQT, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("% of post-treatment TCR\u03B3\u03B4+ \n(from single, viable CD4 cells)") + 
  stat_compare_means(comparisons = comparisons_sexo, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())


dev.off()