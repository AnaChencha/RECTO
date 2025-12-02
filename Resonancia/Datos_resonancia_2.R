#ANÁLISIS DE DATOS RESONANCIA 
#última actualización: 11/02/2025
#elaborado por: Ana Elsa Huerta
#En este análisis vamos a dividir Respondedores (Mandard I y II) vs No respondedores (resto de Mandard), solo de los operados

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


#file.choose()

#Cargar archivo -----------
Recto_resonancia <- read_xlsx("M:\\Proyecto cáncer recto\\Muestras\\Pacientes GN2022-RECTO.xlsx", sheet = "BD_recto_variables",
                              col_names = TRUE)

#str(Recto_resonancia) #En caso de tener duda sobre el nombre de las variables

##Seleccionar variables: RM -----------
Recto_resonancia <- Recto_resonancia %>% 
  filter(cirugia == "1.si") %>%
  select(c(codigo_BB, sexo, IMC, IMC_cat,
           edad_diagnostico, MSS, grado_diferenciacion, TNM_cT, TNM_cN, 
           TNM_cM, localizacion, margen_afectacion, EMVI,
           afectacion_esfinter, tumor_mucinoso, difusion_mean1, difusion_median1,
           difusion_simetria1, difusion_curtosis1, difusion_mean2,
           difusion_median2, difusion_simetria2, difusion_curtosis2,
           dif_mean_por, dif_median_por, dif_simetria_por, dif_curtosis_por,
           respuesta_RM, mandard)) %>%
  drop_na(difusion_mean1) %>%
  mutate_at(c("sexo", "IMC_cat", "MSS", "grado_diferenciacion", "TNM_cT",
              "TNM_cN", "TNM_cM", "localizacion", "margen_afectacion",
              "EMVI", "afectacion_esfinter", "tumor_mucinoso", "respuesta_RM",
              "mandard"), as.factor) #Esto es para factorizar y quitar na... pacientes que no tengan datos resonancia
Recto_resonancia

Recto_resonancia$respuesta_RM <- recode(Recto_resonancia$respuesta_RM, "1.parcial" = "parcial",
                                        "2.completa-casi completa" = "completa-casi completa", 
                                        "3.completa" = "completa")

n_RESONANCIA <-  Recto_resonancia %>% 
  count(respuesta_RM) 
n_RESONANCIA

n_RESONANCIA <-  Recto_resonancia %>% 
  count(mandard) 
n_RESONANCIA

str(Recto_resonancia)

#str(Recto_resonancia)

##Medias y cuartiles (Pacientes con RM) -----------

#Tenemos 20 pacientes con datos de la RM analizados por Jokin (excluimos 3 porque no se operaron y 
#1 no tiene datos de resonancia porque es tumor mucinoso. 

resumen_todos <- Recto_resonancia %>%
  summarise(difusion_mean1a = median(difusion_mean1, na.rm=TRUE), Q1= quantile(difusion_mean1, probs = 0.25),
            Q3= quantile(difusion_mean1, probs = 0.75),
            difusion_mean2a = median(difusion_mean2, na.rm=TRUE), Q1a= quantile(difusion_mean2, probs = 0.25),
            Q3a= quantile(difusion_mean2, probs = 0.75),
            difusion_median1a = median(difusion_median1, na.rm = TRUE), Q1b= quantile(difusion_median1, probs = 0.25),
            Q3b= quantile(difusion_median1, probs = 0.75), 
            difusion_median2a = median(difusion_median2, na.rm = TRUE), Q1c= quantile(difusion_median2, probs = 0.25),
            Q3c= quantile(difusion_median2, probs = 0.75),
            difusion_simetria1a = median(difusion_simetria1, na.rm=TRUE), Q1d= quantile(difusion_simetria1, probs = 0.25),
            Q3d= quantile(difusion_simetria1, probs = 0.75),
            difusion_simetria2a = median(difusion_simetria2, na.rm=TRUE), Q1e= quantile(difusion_simetria2, probs = 0.25),
            Q3e= quantile(difusion_simetria2, probs = 0.75),
            difusion_curtosis1a = median(difusion_curtosis1, na.rm=TRUE), Q1f= quantile(difusion_curtosis1, probs = 0.25),
            Q3f= quantile(difusion_curtosis1, probs = 0.75),
            difusion_curtosis2a = median(difusion_curtosis2, na.rm=TRUE), Q1g= quantile(difusion_curtosis2, probs = 0.25),
            Q3g= quantile(difusion_curtosis2, probs = 0.75),
            dif_meana = median(dif_mean_por, na.rm = TRUE), Q1h= quantile(dif_mean_por, probs = 0.25),
            Q3h= quantile(dif_mean_por, probs = 0.75),
            dif_mediana = median(dif_median_por, na.rm = TRUE), Q1i= quantile(dif_median_por, probs = 0.25),
            Q3i= quantile(dif_median_por, probs = 0.75),
            dif_simetria = median(dif_simetria_por, na.rm = TRUE), Q1j= quantile(dif_simetria_por, probs = 0.25),
            Q3j= quantile(dif_simetria_por, probs = 0.75),
            dif_curtosis = median(dif_curtosis_por, na.rm = TRUE), Q1k= quantile(dif_curtosis_por, probs = 0.25),
            Q3k= quantile(dif_curtosis_por, probs = 0.75)) %>%
  as.data.frame()
resumen_todos

###Generar tabla resumen ----- #Para visualizar como data frame
  
t_resumen_todos <- data.table(resumen_todos)
t_resumen_todos <- transpose(resumen_todos)  
rownames(t_resumen_todos) <- colnames(resumen_todos)
t_resumen_todos$description <- rownames(t_resumen_todos)
t_resumen_todos <- t_resumen_todos[, c(ncol(t_resumen_todos), 1:(ncol(t_resumen_todos)-1))]
colnames(t_resumen_todos)[2] <- "value"

t_resumen_todos <- t_resumen_todos %>%
  mutate_if(is.numeric, ~round(.,2))
t_resumen_todos


#Seleccionar variables: Mandard ----------

Recto_mandard <- read_xlsx("M:\\Proyecto cáncer recto\\Muestras\\Pacientes GN2022-RECTO.xlsx", sheet = "BD_recto_variables",
                           col_names = TRUE)

Recto_mandard <- Recto_resonancia %>% select(c(codigo_BB, sexo, IMC, IMC_cat,
                                               edad_diagnostico, MSS, grado_diferenciacion, TNM_cT, TNM_cN, 
                                               TNM_cM, localizacion, margen_afectacion, EMVI, 
                                               afectacion_esfinter, tumor_mucinoso, difusion_mean1, difusion_median1,
                                               difusion_simetria1, difusion_curtosis1,
                                               difusion_mean2, difusion_median2, difusion_simetria2,
                                               difusion_curtosis2, dif_mean_por, dif_median_por, dif_simetria_por, 
                                               dif_curtosis_por, respuesta_RM, mandard)) %>%
  drop_na(mandard) %>%
  mutate_at(c("sexo", "IMC_cat", "MSS", "grado_diferenciacion", "TNM_cT",
              "TNM_cN", "TNM_cM", "localizacion", "margen_afectacion", 
              "EMVI", "afectacion_esfinter", "tumor_mucinoso", "respuesta_RM",
              "mandard"), as.factor) #Esto es para seleccionar columnas, quedarme con solo aquellos con mandard y factorizar


##Recodificar -------
Recto_mandard$mandard <- recode(Recto_mandard$mandard, "1.I" = "Responders",
                                "2.II" = "Responders",
                                "3.III" = "Non-responders",
                                "4.IV" = "Non-responders",
                                "5.V" = "Non-responders")

Recto_mandard$mandard <- factor(Recto_mandard$mandard,
                                     levels = c("Responders", "Non-responders"))

Recto_mandard$respuesta_RM <- recode(Recto_mandard$respuesta_RM, "parcial" = "partial",
                                     "completa-casi completa" = "near-complete", 
                                     "completa" = "complete")

Recto_mandard$respuesta_RM <- factor(Recto_mandard$respuesta_RM,
                                     levels = c("partial", "near-complete",
                                                "complete"))

n_RESONANCIA2 <-  Recto_mandard %>% 
  count(mandard) 
n_RESONANCIA2

##Pruebas de normalidad -----
hist(Recto_mandard$difusion_curtosis1)
qqnorm(Recto_mandard$difusion_curtosis1)
qqline(Recto_mandard$difusion_curtosis1)
shapiro.test(Recto_mandard$difusion_curtosis1) #no normal
shapiro.test(Recto_mandard$difusion_mean1) #no normal
shapiro.test(Recto_mandard$difusion_median1) #no normal
shapiro.test(Recto_mandard$difusion_simetria1) #normal
shapiro.test(Recto_mandard$difusion_curtosis2) #normal
shapiro.test(Recto_mandard$difusion_mean2) #normal
shapiro.test(Recto_mandard$difusion_median2) #normal
shapiro.test(Recto_mandard$difusion_simetria2) #normal
shapiro.test(Recto_mandard$dif_mean_por) #normal
shapiro.test(Recto_mandard$dif_median_por) #no normal
shapiro.test(Recto_mandard$dif_curtosis_por) #no normal

#View(Recto_mandard)
#Se incluyen 11 Responders y 12 non-responders, he calculado medianas y medias porque unos datos siguen la normalidad y otros no. 

##Medianas y cuartiles: por Mandard ----------
### 
resumen_difmean_mandard <- Recto_mandard %>%
  group_by(mandard)%>%
  summarise(difusion_mean1a = median(difusion_mean1, na.rm=TRUE), Q1= quantile(difusion_mean1, probs = 0.25),
            Q3= quantile(difusion_mean1, probs = 0.75),
            difusion_mean2a = median(difusion_mean2, na.rm=TRUE), Q1a= quantile(difusion_mean2, probs = 0.25),
            Q3a= quantile(difusion_mean2, probs = 0.75),
            difusion_median1a = median(difusion_median1, na.rm = TRUE), Q1b= quantile(difusion_median1, probs = 0.25),
            Q3b= quantile(difusion_median1, probs = 0.75), 
            difusion_median2a = median(difusion_median2, na.rm = TRUE), Q1c= quantile(difusion_median2, probs = 0.25),
            Q3c= quantile(difusion_median2, probs = 0.75),
            difusion_simetria1a = median(difusion_simetria1, na.rm=TRUE), Q1d= quantile(difusion_simetria1, probs = 0.25),
            Q3d= quantile(difusion_simetria1, probs = 0.75),
            difusion_simetria2a = median(difusion_simetria2, na.rm=TRUE), Q1e= quantile(difusion_simetria2, probs = 0.25),
            Q3e= quantile(difusion_simetria2, probs = 0.75),
            difusion_curtosis1a = median(difusion_curtosis1, na.rm=TRUE), Q1f= quantile(difusion_curtosis1, probs = 0.25),
            Q3f= quantile(difusion_curtosis1, probs = 0.75),
            difusion_curtosis2a = median(difusion_curtosis2, na.rm=TRUE), Q1g= quantile(difusion_curtosis2, probs = 0.25),
            Q3g= quantile(difusion_curtosis2, probs = 0.75),
            dif_meana = median(dif_mean_por, na.rm = TRUE), Q1h= quantile(dif_mean_por, probs = 0.25),
            Q3h= quantile(dif_mean_por, probs = 0.75),
            dif_mediana = median(dif_median_por, na.rm = TRUE), Q1i= quantile(dif_median_por, probs = 0.25),
            Q3i= quantile(dif_median_por, probs = 0.75),
            dif_simetria = median(dif_simetria_por, na.rm = TRUE), Q1j= quantile(dif_simetria_por, probs = 0.25),
            Q3j= quantile(dif_simetria_por, probs = 0.75),
            dif_curtosis = median(dif_curtosis_por, na.rm = TRUE), Q1k= quantile(dif_curtosis_por, probs = 0.25),
            Q3k= quantile(dif_curtosis_por, probs = 0.75)) %>%
  as.data.frame()
resumen_difmean_mandard

###Generar tabla resumen ----- #Para visualizar como data frame y con medianas y rango intercuartil

t_resumen_difmean_mandard <- data.table(resumen_difmean_mandard)
t_resumen_difmean_mandard <- transpose(resumen_difmean_mandard)  
rownames(t_resumen_difmean_mandard) <- colnames(resumen_difmean_mandard)
t_resumen_difmean_mandard$description <- rownames(t_resumen_difmean_mandard)

t_resumen_difmean_mandard <- t_resumen_difmean_mandard[, c(ncol(t_resumen_difmean_mandard), 1:(ncol(t_resumen_difmean_mandard)-1))]
colnames(t_resumen_difmean_mandard)[c(2, 3)] <- c("Responders", "Non-responders")

t_resumen_difmean_mandard <- t_resumen_difmean_mandard[-1,]

t_resumen_difmean_mandard <- t_resumen_difmean_mandard %>%
  mutate_at(c("Responders", "Non-responders"), as.numeric) %>% as.data.frame()
#View(t_resumen_difmean_mandard)

t_resumen_difmean_mandard <- t_resumen_difmean_mandard %>%
  mutate_if(is.numeric, ~round(.,2))
t_resumen_difmean_mandard

##Medias y desviación estándar: por Mandard ----------
###
resumen_difmean_mandard2 <- Recto_mandard %>%
  group_by(mandard)%>%
  summarise(difusion_mean = mean(difusion_mean1, na.rm=TRUE), SD_mean1= sd(difusion_mean1),
            difusion_mean2 = mean(difusion_mean2, na.rm=TRUE), SD_mean2= sd(difusion_mean2),
            difusion_median1 = mean(difusion_median1, na.rm = TRUE), SD_median1= sd(difusion_median1), 
            difusion_median2 = mean(difusion_median2, na.rm = TRUE), SD_median2= sd(difusion_median2),
            difusion_simetria1 = mean(difusion_simetria1, na.rm=TRUE), SD_simetria1= sd(difusion_simetria1),
            difusion_simetria2 = mean(difusion_simetria2, na.rm=TRUE), SD_simetria2= sd(difusion_simetria2),
            difusion_curtosis1 = mean(difusion_curtosis1, na.rm=TRUE), SD_curtosis1= sd(difusion_curtosis1),
            difusion_curtosis2 = mean(difusion_curtosis2, na.rm=TRUE), SD_curtosis2= sd(difusion_curtosis2),
            dif_mean = mean(dif_mean_por, na.rm = TRUE), SD_difmean= sd(dif_mean_por),
            dif_median = mean(dif_median_por, na.rm = TRUE), SD_difmedian= sd(dif_median_por),
            dif_simetria = mean(dif_simetria_por, na.rm = TRUE), SD_difsimetria= sd(dif_simetria_por),
            dif_curtosis = mean(dif_curtosis_por, na.rm = TRUE), SD_difcurtosis= sd(dif_curtosis_por)) %>%
  as.data.frame()
resumen_difmean_mandard2

###Generar tabla resumen ----- #Para visualizar como data frame y con medianas y rango intercuartil

t_resumen_difmean_mandard2 <- data.table(resumen_difmean_mandard2)
t_resumen_difmean_mandard2 <- transpose(resumen_difmean_mandard2)  
rownames(t_resumen_difmean_mandard2) <- colnames(resumen_difmean_mandard2)
t_resumen_difmean_mandard2$description <- rownames(t_resumen_difmean_mandard2)

t_resumen_difmean_mandard2 <- t_resumen_difmean_mandard2[, c(ncol(t_resumen_difmean_mandard2), 1:(ncol(t_resumen_difmean_mandard2)-1))]
colnames(t_resumen_difmean_mandard2)[c(2, 3)] <- c("Responders", "Non-responders")

t_resumen_difmean_mandard2 <- t_resumen_difmean_mandard2[-1,]

t_resumen_difmean_mandard2 <- t_resumen_difmean_mandard2 %>%
  mutate_at(c("Responders", "Non-responders"), as.numeric) %>% as.data.frame()
#View(t_resumen_difmean_mandard)

t_resumen_difmean_mandard2 <- t_resumen_difmean_mandard2 %>%
  mutate_if(is.numeric, ~round(.,2))
t_resumen_difmean_mandard2

#Tablas en Excel ---------

setwd("M:/Proyecto cáncer recto/RMN Jokin") #Fijar directorio
#dir.create("Tablas/")

writexl::write_xlsx(list("Resumen_todos" = t_resumen_todos, "Resumen_mandard" = t_resumen_difmean_mandard, 
                         "Resumen_mandard2" = t_resumen_difmean_mandard2),
                    "Tablas/Tabla_pacientesRM_2.xlsx")


#Comparaciones: no paramétricas -------
##Test estardístico usado: U de Mann-Whitney


##De acuerdo con mandard ------

comp_mandard_nopara <- Recto_mandard %>%
  summarise(n = n(),
            difusion_mean1 = wilcox.test(difusion_mean1~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_mean2 = wilcox.test(difusion_mean2~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_median1 = wilcox.test(difusion_median1~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_median2 = wilcox.test(difusion_median2~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            dif_mean_por = wilcox.test(dif_mean_por~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            dif_median_por = wilcox.test(dif_median_por~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_simetria1 = wilcox.test(difusion_simetria1~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_simetria2 = wilcox.test(difusion_simetria2~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_curtosis1 = wilcox.test(difusion_curtosis1~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_curtosis2 = wilcox.test(difusion_curtosis2~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            dif_simetria_por = wilcox.test(dif_simetria_por~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            dif_curtosis_por = wilcox.test(dif_curtosis_por~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value) %>%
  pivot_longer(!n, names_to = "parametros_RM", values_to = "p.value") %>%
  filter(p.value <= 0.2) #He filtrado las significativas o con tendencia de acuerdo al p.value
comp_mandard_nopara

#Comparaciones: paramétricas -------
##Test estardístico usado: ttest no pareado


##De acuerdo con mandard ------

comp_mandard_para <- Recto_mandard %>%
  summarise(n = n(),
            difusion_mean1 = wilcox.test(difusion_mean1~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_mean2 = wilcox.test(difusion_mean2~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_median1 = wilcox.test(difusion_median1~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_median2 = wilcox.test(difusion_median2~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            dif_mean_por = wilcox.test(dif_mean_por~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            dif_median_por = wilcox.test(dif_median_por~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_simetria1 = wilcox.test(difusion_simetria1~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_simetria2 = wilcox.test(difusion_simetria2~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_curtosis1 = wilcox.test(difusion_curtosis1~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            difusion_curtosis2 = wilcox.test(difusion_curtosis2~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            dif_simetria_por = wilcox.test(dif_simetria_por~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value,
            dif_curtosis_por = wilcox.test(dif_curtosis_por~mandard, data=Recto_mandard, exact = FALSE, paired = FALSE)$p.value) %>%
  pivot_longer(!n, names_to = "parametros_RM", values_to = "p.value") 
filter(p.value <= 0.1) #He filtrado las significativas o con tendencia de acuerdo al p.value
comp_mandard_para


#str(Recto_mandard)

##De acuerdo con sexo ------

comparaciones_sexo <- Recto_resonancia %>%
  summarise(n = n(),
            difusion_mean1 = wilcox.test(difusion_mean1~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_mean2 = wilcox.test(difusion_mean2~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_median1 = wilcox.test(difusion_median1~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_median2 = wilcox.test(difusion_median2~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            dif_mean_por = wilcox.test(dif_mean_por~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            dif_median_por = wilcox.test(dif_median_por~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_simetria1 = wilcox.test(difusion_simetria1~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_simetria2 = wilcox.test(difusion_simetria2~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_curtosis1 = wilcox.test(difusion_curtosis1~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_curtosis2 = wilcox.test(difusion_curtosis2~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            dif_simetria_por = wilcox.test(dif_simetria_por~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            dif_curtosis_por = wilcox.test(dif_curtosis_por~sexo, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value) %>%
  pivot_longer(!n, names_to = "parametros_RM", values_to = "p.value") 
#filter(p.value <= 0.1) #He filtrado las significativas o con tendencia de acuerdo al p.value
comparaciones_sexo

n_sexo <-  Recto_resonancia %>% 
  count(sexo) 
n_sexo

##De acuerdo con IMC_cat -----

comparaciones_IMC_cat <- Recto_resonancia %>%
  summarise(n = n(),
            difusion_mean1 = wilcox.test(difusion_mean1~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_mean2 = wilcox.test(difusion_mean2~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_median1 = wilcox.test(difusion_median1~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_median2 = wilcox.test(difusion_median2~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            dif_mean_por = wilcox.test(dif_mean_por~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            dif_median_por = wilcox.test(dif_median_por~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_simetria1 = wilcox.test(difusion_simetria1~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_simetria2 = wilcox.test(difusion_simetria2~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_curtosis1 = wilcox.test(difusion_curtosis1~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            difusion_curtosis2 = wilcox.test(difusion_curtosis2~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            dif_simetria_por = wilcox.test(dif_simetria_por~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value,
            dif_curtosis_por = wilcox.test(dif_curtosis_por~IMC_cat, data=Recto_resonancia, exact = FALSE, paired = FALSE)$p.value) %>%
  pivot_longer(!n, names_to = "parametros_RM", values_to = "p.value") 
#filter(p.value <= 0.1) #He filtrado las significativas o con tendencia de acuerdo al p.value
comparaciones_IMC_cat

n_IMC_cat <-  Recto_resonancia %>% 
  count(IMC_cat) 
n_IMC_cat


###Recodificar sexo----
Recto_resonancia$sexo <- recode(Recto_resonancia$sexo, "1.varon" = "male",
                                "2.mujer" = "female")

Recto_resonancia$sexo <- factor(Recto_resonancia$sexo,
                                levels = c("female", "male"))

Recto_resonancia$mandard <- recode(Recto_mandard$mandard, "1.I" = "Responders",
                                "2.II" = "Responders",
                                "3.III" = "Non-responders",
                                "4.IV" = "Non-responders",
                                "5.V" = "Non-responders")

Recto_resonancia$mandard <- factor(Recto_mandard$mandard,
                                levels = c("Responders", "Non-responders"))

Recto_resonancia$IMC_cat<- recode(Recto_resonancia$IMC_cat, "1.bajo peso" = "normal",
                       "2. normal" = "normal",
                       "3.sobrepeso" = "obesity",
                       "4.obesidad I" = "obesity",
                       "5. obesidadII" = "obesity", 
                       "6.obesidad III" = "obesity")

Recto_resonancia$IMC_cat <- factor(Recto_resonancia$IMC_cat,
                        levels = c("normal", "obesity"))
Recto_resonancia

###Comparaciones gráficos------

my_comparisons <- list(c("Responders", "Non-responders"))

my_comparisons2 <- list(c("female", "male"))

my_comparisons3 <-list(c("normal", "obesity"))


#Gráficos de acuerdo al mandard --------
##Set working directory para generar una carpeta y guardar gráficos: 
setwd("M:/Proyecto cáncer recto/RMN Jokin")
#dir.create("Graficos/")

pdf("Graficos/Recto_mandard2.pdf",width = 8, height = 8)


ggplot(Recto_mandard, aes(x=mandard, y=respuesta_RM, fill = respuesta_RM))+
  geom_dotplot(binaxis="y", stackdir = "center", binwidth = 0.1, dotsize = 0.8)+
  scale_fill_manual(values = c("red", "orange", "chartreuse4"))+
  xlab("Pathological response by Mandard") + ylab("") + labs(fill="Radiological response")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 16), axis.text.y = element_blank(), 
        axis.title = element_text(size = 18, face = "bold"), axis.title.x = element_text(vjust = -0.7),  
        legend.text = element_text(size = 16),
        axis.ticks.y = element_blank(),
        legend.title = element_text(size = 18, face = "bold"), 
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "top")



ggplot(Recto_mandard, aes(x=mandard, y=difusion_mean1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Basal mean diffusion") + 
  stat_compare_means(comparisons = my_comparisons, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

ggplot(Recto_mandard, aes(x=mandard, y=difusion_median1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Basal median diffusion") + 
  stat_compare_means(comparisons = my_comparisons, method= "wilcox.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")


#no paramétrico
ggplot(Recto_mandard, aes(x=mandard, y=difusion_mean2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "U-Mann Whitney comparison")+
  xlab("") + ylab("Post-treatment mean diffusion") + 
  stat_compare_means(comparisons = my_comparisons, method= "wilcox.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#parametric
ggplot(Recto_mandard, aes(x=mandard, y=difusion_mean2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "T test comparison")+
  xlab("") + ylab("Post-treatment mean diffusion") + 
  stat_compare_means(comparisons = my_comparisons, method= "t.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#no parametric
ggplot(Recto_mandard, aes(x=mandard, y=difusion_median2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "U-Mann Whitney comparison")+
  xlab("") + ylab("Post-treatment median diffusion") +
  stat_compare_means(comparisons = my_comparisons, method= "wilcox.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#parametric
ggplot(Recto_mandard, aes(x=mandard, y=difusion_median2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "T test comparison")+
  xlab("") + ylab("Post-treatment median diffusion") +
  stat_compare_means(comparisons = my_comparisons, method= "t.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#No parametric
ggplot(Recto_mandard, aes(x=mandard, y=dif_mean_por, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "U-Mann Whitney comparison")+
  xlab("") + ylab("Mean diffusion change \n(% of difference)") + 
  stat_compare_means(comparisons = my_comparisons, method= "wilcox.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#Parametric
ggplot(Recto_mandard, aes(x=mandard, y=dif_mean_por, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "T-test comparison")+
  xlab("") + ylab("Mean diffusion change \n(% of difference)") + 
  stat_compare_means(comparisons = my_comparisons, method= "t.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

ggplot(Recto_mandard, aes(x=mandard, y=dif_median_por, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Median diffusion change \n(% of difference)") + 
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#No parametrica
ggplot(Recto_mandard, aes(x=mandard, y=difusion_simetria1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "U-Mann Whitney comparison")+
  xlab("") + ylab("Basal skewness") + 
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#Parametrica
ggplot(Recto_mandard, aes(x=mandard, y=difusion_simetria1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "T test comparison")+
  xlab("") + ylab("Basal skewness") + 
  stat_compare_means(comparisons = my_comparisons, method = "t.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#No parametrica
ggplot(Recto_mandard, aes(x=mandard, y=difusion_simetria2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "U-Mann Whitney comparison")+
  xlab("") + ylab("Post-treatment skewness") + 
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#Paramétrica
ggplot(Recto_mandard, aes(x=mandard, y=difusion_simetria2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "T-test comparison")+
  xlab("") + ylab("Post-treatment skewness") + 
  stat_compare_means(comparisons = my_comparisons, method = "t.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")


ggplot(Recto_mandard, aes(x=mandard, y=dif_simetria_por, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Skewness change \n(% of difference)") + 
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")



ggplot(Recto_mandard, aes(x=mandard, y=difusion_curtosis1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Basal kurtosis") + 
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#No paramétrica

ggplot(Recto_mandard, aes(x=mandard, y=difusion_curtosis2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "U-Mann Whitney comparison")+
  xlab("") + ylab("Post-treatment kurtosis") + 
  stat_compare_means(comparisons = my_comparisons, method= "wilcox.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

#Paramétrica

ggplot(Recto_mandard, aes(x=mandard, y=difusion_curtosis2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(caption = "T test comparison")+
  xlab("") + ylab("Post-treatment kurtosis") + 
  stat_compare_means(comparisons = my_comparisons, method= "t.test", size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")

ggplot(Recto_mandard, aes(x=mandard, y=dif_curtosis_por, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Kurtosis change \n(% of difference)") + 
  stat_compare_means(comparisons = my_comparisons, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")


dev.off()

#Gráficos de acuerdo al sexo ----
##Set working directory para generar una carpeta y guardar gráficos: 
setwd("M:/Proyecto cáncer recto/RMN Jokin")
#dir.create("Graficos/")

pdf("Graficos/Resonancia_sexo2.pdf",width = 8, height = 8)

ggplot(Recto_resonancia, aes(x=sexo, y=difusion_simetria1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Basal skewness") + 
  stat_compare_means(comparisons = my_comparisons2, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=sexo, y=difusion_simetria2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Post-treatment skewness") + 
  stat_compare_means(comparisons = my_comparisons2, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, 
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=sexo, y=dif_simetria_por, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Skewness change \n(% of difference)") + 
  stat_compare_means(comparisons = my_comparisons2, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, 
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=sexo, y=difusion_curtosis1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Basal kurtosis") + 
  stat_compare_means(comparisons = my_comparisons2, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, 
        legend.text = element_text(size = 14), legend.title = element_blank())


ggplot(Recto_resonancia, aes(x=sexo, y=difusion_curtosis2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Post-treatment kurtosis") + 
  stat_compare_means(comparisons = my_comparisons2, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, 
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=sexo, y=dif_curtosis_por, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Kurtosis change \n(% of difference)") + 
  stat_compare_means(comparisons = my_comparisons2, size = 7.5, paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, 
        legend.text = element_text(size = 14), legend.title = element_blank())

dev.off()


#Gráficos de acuerdo al IMC ----
##Set working directory para generar una carpeta y guardar gráficos: 
setwd("M:/Proyecto cáncer recto/RMN Jokin")
#dir.create("Graficos/")

pdf("Graficos/Resonancia_IMC_2.pdf",width = 8, height = 8)

ggplot(Recto_resonancia, aes(x=IMC_cat, y=difusion_simetria1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Basal simetry diffusion") + 
  stat_compare_means(comparisons = my_comparisons3, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=IMC_cat, y=difusion_curtosis1, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Basal kurtosis diffusion") + 
  stat_compare_means(comparisons = my_comparisons3, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=IMC_cat, y=difusion_curtosis2, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("Post-treatment kurtosis diffusion") + 
  stat_compare_means(comparisons = my_comparisons3, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=IMC_cat, y=dif_curtosis_por, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  xlab("") + ylab("% difference kurtosis") + 
  stat_compare_means(comparisons = my_comparisons3, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=IMC_cat, y=difusion_simetria1, fill = sexo))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("lightpink1", "lightskyblue"))+
  xlab("") + ylab("Basal simetry diffusion") + 
  stat_compare_means(comparisons = my_comparisons3, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=IMC_cat, y=difusion_curtosis1, fill = sexo))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("lightpink1", "lightskyblue"))+
  xlab("") + ylab("Basal kurtosis diffusion") + 
  stat_compare_means(comparisons = my_comparisons3, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=IMC_cat, y=difusion_curtosis2, fill = sexo))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("lightpink1", "lightskyblue"))+
  xlab("") + ylab("Post-treatment kurtosis diffusion") + 
  stat_compare_means(comparisons = my_comparisons3, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())

ggplot(Recto_resonancia, aes(x=IMC_cat, y=dif_curtosis_por, fill = sexo))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("lightpink1", "lightskyblue"))+
  xlab("") + ylab("% difference kurtosis") + 
  stat_compare_means(comparisons = my_comparisons3, method= "wilcox.test", size = 7.5, paired = FALSE)+ #si es paramétrico en method "t.test"
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),   
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5,
        legend.text = element_text(size = 14), legend.title = element_blank())


dev.off()
