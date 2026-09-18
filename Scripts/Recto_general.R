#ANÁLISIS DE DATOS RESONANCIA 
#última actualización: 22/10/2025
#elaborado por: Ana Elsa Huerta
#Estos análisis los he hecho en base a lo que tuvimos en la reunión monotemática del 09/09/2025

#Paquetes a instalar
#install.packages("tidyverse")
#install.packages("readxl")
#install.packages("writexl")
#install.packages("irr")
# install.packages("epiR")
#install.packages(c("tidyverse", "readxl"))

#Cargar las librerias ----------
library(readxl)
library(ggplot2)
library(tidyverse)
library(tidyr)
library(dplyr)
library(data.table)
library(writexl)
library(gtsummary)
library(ggpubr)
library(quantreg)
library(broom)
library(irr)
library(epiR)
library(cutpointr)
library(here)


#Cargar archivos -----------
Recto <- read_xlsx("M:\\Proyecto_recto\\Muestras\\Pacientes_GN2022-RECTO_versionBUENA_9sep25.xlsx", sheet = "BD_recto_variables",
                              col_names = TRUE)

Volumen_RM <- read_xlsx(
  here("Datasets", "Volumen_RM.xlsx")
)

tils <- read_xlsx(
  here("Docs", "Grupos_Comparativa_densidad.xlsx")
)
  

#El BT1132 que rechaza cirugía y se pierde seguimiento, BT963 y BT1093 exitus prematuro


#BD general -----------
recto_DB <- Recto %>% 
  drop_na(codigo_BB) %>% 
  mutate_at(c("sexo", "IMC_cat", "grado_diferenciacion", "TNM_cT", "esquema", "QTesquema",
              "MMRp","TNM_cN", "TNM_cM", "localizacion", "margen_afectacion",
              "EMVI", "afectacion_esfinter", "tumor_mucinoso", "respuesta_RM",
              "mandard", "alcohol", "tabaco", "calidad_mesorrecto", "margen_reseccion_ap",
              "invasion_lifovascular", "invasion_perineural", "TNM_ypT", "TNM_ypN", "TNM_ypM", "adyuvancia",
              "NLR1_cat", "NLR_2_cat"), as.factor) %>% 
  mutate_at(vars(fecha_nacimiento, fecha_diagnostico, fecha_sangrepostneo,
                 fecha_ww, ult_seguim_recaida), as.Date, format = "%Y%m%d") %>% 
  mutate_at(c("NHC"), as.character) %>% 
  mutate(alcohol = case_when(alcohol == "1.si" ~ "Yes",
                             alcohol == "2.no" ~ "No",
                             alcohol == "3.exalcohólico" ~ "Former drinker",
                             TRUE ~ as.character(alcohol))) %>%
  mutate(tabaco = case_when(tabaco == "1.si" ~ "Smoker",
                            tabaco == "2.no" ~ "Non-smoker",
                            tabaco == "3.exfumador" ~ "Ex-smoker",
                            TRUE ~ tabaco)) %>%
  mutate(CEA_1 = case_when(
    CEA_1 == "<0,5" ~ "0.25",
    TRUE ~ CEA_1),
    CEA_1 = as.numeric(CEA_1), 
    response = case_when(
      mandard == "1.I" ~ "Good response",
      mandard == "2.II" ~ "Bad response",
      mandard == "3.III" ~ "Bad response",
      mandard == "4.IV" ~ "Bad response",
      mandard == "5.V" ~ "Bad response",
      codigo_BB == "BT1150" | codigo_BB == "BT606" ~ "Bad response", #
      codigo_BB == "BT582" |  codigo_BB == "BT893" | codigo_BB == "BT1047" | codigo_BB == "BT1086" ~ "Good response", #Pacientes que siguen en respuesta al menos con 1 año de seguimiento
      codigo_BB == "BT1244" ~ "Good response", #lo operan después y es Mandard I
      TRUE ~ mandard
      ), #hemos vuelto a incluir aquellos que han tenido 1 o 2 ciclos "BT617", "BT1013", "BT1385"
    respuesta_RM = case_when(
      respuesta_RM == "1.parcial" ~ "Partial",
      respuesta_RM == "2.completa-casi completa" ~ "Near-complete",
      respuesta_RM == "3.completa" ~ "Complete"
      ),
    respuesta_endoscopia = case_when(
      respuesta_endoscopia == "1.parcial" ~ "Partial",
      respuesta_endoscopia == "2.completa-casi completa" ~ "Near-complete",
      respuesta_endoscopia == "3. completa" ~ "Complete", 
      respuesta_endoscopia == "3.completa" ~ "Complete"
      ),
    esquema2 = case_when(
      esquema == "1.RAPIDO" ~ "1.RAPIDO",
      TRUE ~ "2.Otros TNT"
      ),
    response = factor(
      response, levels = c("Bad response", "Good response")
      ), 
    respuesta_RM = factor(
      respuesta_RM, levels = c("Complete", "Near-complete", "Partial")
      ),
    respuesta_endoscopia = factor(
      respuesta_endoscopia, levels = c("Complete", "Near-complete", "Partial")
      ),
    TNM_cT = case_when(
      TNM_cT == "T2." ~ "T2",
      TNM_cT == "T3." ~ "T3",
      TNM_cT == "T3a." ~ "T3",
      TNM_cT == "T3b." ~ "T3",
      TNM_cT == "T3c." ~ "T3",
      TNM_cT == "T3d." ~ "T3",
      TNM_cT == "T4a." ~ "T4",
      TNM_cT == "T4b." ~ "T4"
      ),
    TNM_cN = case_when(
      TNM_cN == "N0." ~ "N0",
      TNM_cN == "N1." ~ "N1",
      TNM_cN == "N1c." ~ "N1",
      TNM_cN == "N2." ~ "N2",
      TNM_cN == "Nx.no es posible evaluar" ~ "Nx"),
    TNM_cM = case_when(
      TNM_cM == "M0." ~ "M0",
      TNM_cM == "Mx." ~ "Mx"
      ),
    TNM_ypT = case_when(
      TNM_ypT == "Tis." ~ "Tis",
      TNM_ypT == "T0." ~ "T0",
      TNM_ypT == "T1" ~ "T1",
      TNM_ypT == "T2." ~ "T2",
      TNM_ypT == "T3." ~ "T3",
      TNM_ypT == "T4b." ~ "T4"),
    TNM_ypN = case_when(
      TNM_ypN == "N0." ~ "N0",
      TNM_ypN == "N1." ~ "N1",
      TNM_ypN == "N1a." ~ "N1", 
      TNM_ypN == "N1b." ~ "N1",
      TNM_ypN == "N1c." ~ "N1",
      TNM_ypN == "N2a." ~ "N2",
      TNM_ypN == "N2b." ~ "N2"
      ),
    TNM_ypM = case_when(
      TNM_ypM == "M0." ~ "M0"
      ),
    TNM_cT = factor(
      TNM_cT, levels = c("T2", "T3", "T4")
      ),
    TNM_cN = factor(
      TNM_cN, levels = c("N0", "N1", "N2", "Nx")
      ),
    TNM_ypT = factor(
      TNM_ypT, levels = c("T0", "Tis", "T2", "T3", "T4")
      ),
    TNM_ypN = factor(
      TNM_ypN, levels = c("N0", "N1", "N2")
      ),
    IMC_cat = case_when(
      IMC_cat == "1.bajo peso" ~ "Low",
      IMC_cat == "2. normal" ~ "Normal",
      IMC_cat == "3.sobrepeso" ~ "Overweight",
      IMC_cat == "4.obesidad I" ~ "Obesity",
      IMC_cat == "5. obesidadII" ~ "Obesity",
      IMC_cat == "6.obesidad III" ~ "Obesity"
      ),
    sexo = case_when(
      sexo == "1.varon" ~ "Male",
      sexo == "2.mujer" ~ "Female"
      ),
    sexo = factor(
      sexo, levels = c("Male", "Female"))
    ) %>% 
  mutate(esquema = case_when(
    esquema == "1.RAPIDO"  ~ "RAPIDO",
    esquema == "2.CONCOMITANTE"  ~ "Concomitant",
    esquema == "3.QUIMIOTERAPIA" ~ "Chemotherapy",
    esquema == "4.OPRA"  ~ "OPRA",
    TRUE ~ as.character(esquema)),
  QTesquema = case_when(
    QTesquema == "1.FOLFOX" ~ "FOLFOX",
    QTesquema == "2.XELOX"  ~ "XELOX",
    QTesquema == "3.CAPECITABINA" ~ "Capecitabine",
    TRUE ~ as.character(QTesquema)),
  MMRp = case_when(
    MMRp == "1.si" ~ "Yes",
    MMRp == "2.no" ~ "No",
    MMRp == "0.no especificada" ~ NA_character_, 
    TRUE ~ as.character(MMRp)),
  grado_diferenciacion = case_when(
    grado_diferenciacion == "1.bien diferenciado" ~ "G1",
    grado_diferenciacion == "2.moderadamente diferenciado" ~ "G2",
    grado_diferenciacion == "3.poco diferenciado" ~ "G3",
    grado_diferenciacion == "0.no especificado" ~ NA_character_,
    TRUE ~ as.character(grado_diferenciacion)),
  localizacion = case_when(
    localizacion == "1.inferior" ~ "Low",
    localizacion == "2.medio_inferior" ~ "Middle-Low",
    localizacion == "3.medio" ~ "Middle",
    localizacion == "4.medio_alt" ~ "High",
    localizacion == "5.superior" ~ "Upper",
    localizacion == "0" ~ NA_character_, 
    TRUE  ~ as.character(localizacion)),
  margen_afectacion = case_when(
    margen_afectacion == "1.si" ~ "Yes",
    margen_afectacion == "2.no" ~ "No",
    margen_afectacion == "0"  ~ NA_character_,
    TRUE ~ as.character(margen_afectacion)),
  EMVI = case_when(
    EMVI == "1.si" ~ "Yes",
    EMVI == "2.no" ~ "No",
    TRUE ~ as.character(EMVI)),
  afectacion_esfinter = case_when(
    afectacion_esfinter == "1.si" ~ "Yes",
    afectacion_esfinter == "2.no" ~ "No",
    afectacion_esfinter == "0" ~ NA_character_,
    TRUE ~ as.character(afectacion_esfinter)),
  tumor_mucinoso = case_when(
    tumor_mucinoso == "1.si" ~ "Yes",
    tumor_mucinoso == "2.no" ~ "No",
    tumor_mucinoso == "0" ~ NA_character_,
    TRUE ~ as.character(tumor_mucinoso)),
  calidad_mesorrecto = case_when(
    calidad_mesorrecto == "1.completa"   ~ "Complete",
    calidad_mesorrecto == "2.incompleta" ~ "Incomplete",
    TRUE ~ NA_character_ ),
  invasion_perineural = case_when(
    invasion_perineural == "1.si" ~ "Yes",
    invasion_perineural == "2.no" ~ "No",
    TRUE  ~ NA_character_),
  adyuvancia = case_when(
    adyuvancia == "1.si" ~ "Yes",
    adyuvancia == "2.no" ~ "No",
    TRUE ~ NA_character_)) %>%
  relocate(response, .after = mandard) %>% 
  select(-IHC_CD3, -IHC_CD8, -...91)


tils_DB <- tils %>% 
  select(NHC, BIOPSIA, starts_with("cd")) 



recto_DB <- recto_DB %>% 
  left_join(tils_DB, by = "NHC") %>% 
  left_join(Volumen_RM, by = "NHC") %>% 
  select(-NHC)

str(recto_DB)
write_xlsx(recto_DB, here("Datasets", "Recto_DB.xlsx"))

# recto_DB %>% 
#   group_by(response) %>% 
#   summarize(CEA_1_min = min(CEA_1, na.rm = TRUE),
#             CEA_1_max = max(CEA_1, na.rm = TRUE))



theme_gtsummary_compact(font_size = 14)

list("tbl_summary-str:default_con_type" = "continuous2",
     "tbl_summary-arg:statistic" = list(all_continuous() ~ c("{median} ({p25} - {p75})", "{min} - {max}"),
                                        all_categorical() ~ "{n} ({p}%)"),
     "add_stat_label-arg:location" = "row",
     "tbl_summary-arg:digits" = all_continuous2() ~ function(x) style_number(x, 1)) |>
  set_gtsummary_theme()

Tabla_general <- recto_DB %>% 
  drop_na(response) %>% 
  select(response, mandard,sexo, edad_diagnostico, peso, talla, IMC, IMC_cat, alcohol, tabaco, esquema, QTesquema, MMRp, grado_diferenciacion,
         TNM_cT, TNM_cN, TNM_cM, localizacion, margen_afectacion, EMVI, afectacion_esfinter, tumor_mucinoso,respuesta_RM, respuesta_endoscopia,
         calidad_mesorrecto, margen_reseccion_ap, invasion_lifovascular, invasion_perineural, adyuvancia, glucosa_1,glucosa_2,
         colesterol_1, colesterol_2, LDL_1, LDL_2, HDL_1, HDL_2, relcolesterol_HDL_1, relcolesterol_HDL_2,
         trigliceridos_1, trigliceridos_2, albumina_1, albumina_2, neutrofilos_1, neutrofilos_2, linfocitos_1, linfocitos_2, 
         plaquetas_1, plaquetas_2, NLR_1, NLR_2, CEA_1, CEA_2) %>% 
  tbl_summary(by = response, type = list(where(is.numeric) ~ "continuous2",
                                        all_dichotomous() ~ "categorical")) %>% 
  add_p() 
Tabla_general


tau_val <- 0.5
  
set.seed(123)

resonancia_ajustes <- recto_DB %>% 
  select(codigo_BB, difusion_mean1, difusion_mean2, dif_mean_por, difusion_median1, difusion_median2, dif_median_por,
         difusion_simetria1, difusion_simetria2, dif_simetria_por, difusion_curtosis1, difusion_curtosis2,
         dif_curtosis_por, response, sexo) %>% 
  drop_na(response) %>% 
  pivot_longer(!c("codigo_BB", "response", "sexo"), names_to = "parameter", values_to = "value") %>% 
  drop_na(value) %>% 
  mutate(sexo = factor(sexo, levels = c("Male", "Female")),
         response = factor(response, levels = c("Bad response", "Good response"))) %>% 
  nest(data = -parameter) %>% 
  mutate(
    test = map(
      data,
      ~ {
        modelo <- rq(value ~ response + sexo, data = .x, tau = tau_val)
        tidy(modelo,
             se.type = "boot",
             R = 1000      # <<--- fija las 1000 repeticiones bootstrap
        )
      }
    )
  ) %>%
  unnest(test) %>%
  filter(term %in% c("responseGood response", "sexoFemale")) %>%
  mutate(
    coef_name = case_when(
      term == "responseGood response" ~ "response",
      term == "sexoFemale" ~ "sexo"
    )
  )%>% 
  select(parameter, coef_name, estimate, p.value) %>%
  pivot_wider(
    names_from = coef_name,
    values_from = c(estimate, p.value),
    names_sep = "_"
  ) %>%
  # ajustar p únicamente del efecto de response
  mutate(
    p.adjust = p.adjust(p.value_response, method = "BH")) %>%
  arrange(p.value_response)
  
  

view(resonancia_ajustes)



#BT1093 y BT963, muerte prematura, el BT963 hizo esquema rápido y lo terminó, ¿podríamos incluirlo como BAD response?


#View(Recto[c("codigo_BB", "fecha_diagnostico", "esquema","mandard", "respuesta_RM", "difusion_mean1", "difusion_mean2", "dif_mean_por")])

#Normalidad--------

##Resonancia----------

Normalidad_GR <- recto_DB %>% 
  drop_na(response) %>% 
  filter(response == "Good response") %>% 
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


Normalidad_BR <- recto_DB %>% 
  drop_na(response) %>% 
  filter(response == "Bad response") %>% 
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

View(Recto_DB[c("")])

Normalidad_GR_c <- recto_DB %>% 
  drop_na(response) %>% 
  filter(response == "Good response") %>% 
  summarise(n =n(),
            peso_n = shapiro.test(peso)$p.value,
            talla_n = shapiro.test(talla)$p.value,
            IMC_n = shapiro.test(IMC)$p.value,
            glucosa_1_n = shapiro.test(glucosa_1)$p.value,
            albumina_1_n = shapiro.test(albumina_1)$p.value,
            neutrofilos_1_n = shapiro.test(neutrofilos_1)$p.value,
            linfocitos_1_n = shapiro.test(linfocitos_1)$p.value,
            plaquetas_1_n = shapiro.test(plaquetas_1)$p.value,
            NLR_1_n = shapiro.test(NLR_1)$p.value,
            CEA_1_n = shapiro.test(CEA_1)$p.value) %>% 
  pivot_longer(!n, names_to = "parameter", values_to = "p.value") %>% 
  mutate(normality = case_when(p.value > 0.05 ~ "normal", 
                               p.value <= 0.05 ~ "not_normal")) %>%  print(n=50)


Normalidad_BR_c <- recto_DB %>% 
  drop_na(response) %>% 
  filter(response == "Bad response") %>% 
  summarise(n =n(),
            peso_n = shapiro.test(peso)$p.value,
            talla_n = shapiro.test(talla)$p.value,
            IMC_n = shapiro.test(IMC)$p.value,
            glucosa_1_n = shapiro.test(glucosa_1)$p.value,
            albumina_1_n = shapiro.test(albumina_1)$p.value,
            neutrofilos_1_n = shapiro.test(neutrofilos_1)$p.value,
            linfocitos_1_n = shapiro.test(linfocitos_1)$p.value,
            plaquetas_1_n = shapiro.test(plaquetas_1)$p.value,
            NLR_1_n = shapiro.test(NLR_1)$p.value,
            CEA_1_n = shapiro.test(CEA_1)$p.value) %>% 
  pivot_longer(!n, names_to = "parameter", values_to = "p.value") %>% 
  mutate(normality = case_when(p.value > 0.05 ~ "normal", 
                               p.value <= 0.05 ~ "not_normal")) %>%  print(n=50)

#Dataset RECTO-----

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")
writexl::write_xlsx(list("recto_DB" = recto_DB),
                    "Recto_analisis.xlsx")



kappa_index <- recto_DB %>% 
  mutate(
    respuesta_RM_k = case_when(respuesta_RM == "Partial" ~ "Bad response",
                             respuesta_RM == "Near-complete" ~ "Bad response",
                             respuesta_RM == "Complete" ~ "Good response"),
    respuesta_endoscopia_k = case_when(respuesta_endoscopia == "Partial" ~ "Bad response",
                                     respuesta_endoscopia == "Near-complete" ~ "Bad response",
                                     respuesta_endoscopia == "Complete" ~ "Good response"),
    respuesta_RM_k = factor(respuesta_RM_k, levels = c("Good response", "Bad response")),
    respuesta_endoscopia_k = factor(respuesta_endoscopia_k, levels = c("Good response", "Bad response")),
    response = factor(response, levels = c("Good response", "Bad response"))
  )

kappa_complete1 <- kappa_index %>% 
  filter(!is.na(response), !is.na(respuesta_RM_k)) %>% 
  select(respuesta_RM_k, response)
  
tabla1_kappa <-  kappa_complete1 %>%
  with(table(respuesta_RM_k, response))


kappa2(kappa_complete1)
epi.tests(tabla1_kappa)

kappa_complete2 <- kappa_index %>% 
  filter(!is.na(response), !is.na(respuesta_endoscopia_k)) %>% 
  select(respuesta_endoscopia_k, response)

tabla2_kappa <-  kappa_complete2 %>%
  with(table(respuesta_endoscopia_k, response))


kappa2(kappa_complete2)
epi.tests(tabla2_kappa)


#Cutpointr----



CP <- cutpointr(recto_DB, CEA_1, response,
                method = maximize_metric, metric = sum_sens_spec, 
                pos_class = "Good response", na.rm = TRUE)

CP_b <- cutpointr(recto_DB, CEA_1, response,
                method = maximize_metric, metric = sum_sens_spec, 
                pos_class = "Good response", na.rm = TRUE, tabaco)

summary(CP_b)
plot(CP_b)

modelo <- glm(response ~ CEA_1 + tabaco, data = recto_DB, family = "binomial")


exp(coef(modelo))

coef(modelo) #1.0517448 + CEA_1 * -0.3534489 + [tabaco no * -0.2329529] | [exfumador * -1.1967113]

#para calcular una nueva variable a partir del modelo (GLM)

recto_DB$variable_combinada <- NA
recto_DB[rownames(modelo$model), "variable_combinada"] <-
  predict(modelo, type = "link")

str(recto_DB)





CP_variablecombinada <- cutpointr(recto_DB, variable_combinada, response,
                                  method = maximize_metric, metric = sum_sens_spec,
                                  pos_class = "Good response", na.rm = TRUE)


summary(CP_variablecombinada)
plot(CP_variablecombinada)

  
