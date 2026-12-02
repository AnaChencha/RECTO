#ANÁLISIS DE DATOS RESONANCIA 
#última actualización: 22/07/2026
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
library(here)
library(lubridate)

#Cargar archivos -----------
Recto <- read_xlsx(
  here("..", "..", "Muestras", "Pacientes_GN2022-RECTO_versionBUENA_9sep25.xlsx"), sheet = "BD_recto_variables", col_names = TRUE)

Volumen_RM <- read_xlsx(
  here("Datasets", "Volumen_RM.xlsx"))

tils <- read_xlsx(
  here("Docs", "Grupos_Comparativa_densidad.xlsx"))

#Excluidos desde el incio: BT1132 que rechaza cirugía y se pierde seguimiento, BT963 y BT1093 exitus prematuro

#BD general -----------
recto <- Recto %>% 
  drop_na(codigo_BB) %>% 
  mutate_at(c("sexo", "IMC_cat", "grado_diferenciacion", "TNM_cT", "esquema", "QTesquema",
              "MMRp","TNM_cN", "TNM_cM", "localizacion", "margen_afectacion",
              "EMVI", "afectacion_esfinter", "tumor_mucinoso", "respuesta_RM",
              "mandard", "alcohol", "tabaco", "calidad_mesorrecto", "margen_reseccion_ap",
              "invasion_lifovascular", "invasion_perineural", "TNM_ypT", "TNM_ypN", "TNM_ypM", "adyuvancia",
              "NLR1_cat", "NLR_2_cat"), as.factor) %>% 
  mutate_at(vars(fecha_nacimiento, fecha_diagnostico, fecha_sangrepostneo,
                 fecha_ww, ult_seguimiento, fecha_rec_local,
                 fecha_rec_sist, fecha_decision_comite), as.Date, format = "%Y%m%d") %>% 
  mutate_at(c("NHC"), as.character) %>% 
  mutate(CEA_1 = case_when(
    CEA_1 == "<0,5" ~ "0.25",
    TRUE ~ CEA_1),
    CEA_1 = as.numeric(CEA_1), 
    
    #Crear las columnas de tipo de recaida y recaida si o no
    relapse_type = case_when(
      recaida_local == "1.si" & recaida_sistemica == "2.no" ~ "local",
      recaida_local == "2.no" & recaida_sistemica == "1.si" ~ "systemic",
      recaida_local == "1.si" & recaida_sistemica == "1.si" ~ "both"),
    relapse = case_when(
      is.na(relapse_type) ~ "no",
      .default = "yes")
  ) %>% 
  
  #Recategorizar localizacion
  
  mutate(
    localizacion = case_when(
      localizacion == "1.inferior" ~ "lower",
      localizacion == "2.medio_inferior" ~"lower", 
      localizacion == "3.medio" ~ "middle",
      localizacion == "4.medio_alt" ~ "middle",
      localizacion == "5.superior" ~ "upper"
    )
  ) %>% 
  
  #Generar los grupos "Non-responders" y "Responders"
  #BT606, BT952 inicialmente W&W pero tuvieron cirugía por recaída y Non-responders, tienen mandard
  #BT1244 sospecha de recaída, tiene la cirugía y tiene mandard I
  #hemos vuelto a incluir aquellos que han tenido 1 o 2 ciclos "BT617", "BT1013", "BT1385"
  mutate(
    response = case_when(
      mandard == "1.I" ~ "Responders",
      mandard == "2.II" & relapse == "no" ~ "Responders",
      mandard == "2.II" & relapse == "yes" ~ "Non-responders",
      mandard == "3.III" ~ "Non-responders",
      mandard == "4.IV" ~ "Non-responders",
      mandard == "5.V" ~ "Non-responders"),
    response = case_when(
      relapse == "yes" & ILE_WW >= 12 ~ "Non-responders",
      relapse == "no" & ILE_WW >= 12 ~ "Responders",
      TRUE ~ response),
    
    #Además en el grupo de Non-responders se incluye al BT1150 por márgenes afectos tras TNT
    response = case_when(
      codigo_BB == "BT1150" ~ "Non-responders",
      TRUE ~ response
    )
  ) %>% 
  
  #recodificación otras variables
  mutate(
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
      esquema == "1.RAPIDO" ~ "RAPIDO",
      esquema == "2.CONCOMITANTE" ~ "CONCOMITANT",
      esquema == "3.QUIMIOTERAPIA" ~"CHEMOTHERAPY",
      esquema == "4.OPRA" ~"OPRA",
      TRUE ~ esquema
    ),
    response = factor(
      response, levels = c("Non-responders", "Responders")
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
      IMC_cat == "1.bajo peso" ~ "underweight",
      IMC_cat == "2. normal" ~ "normalweight",
      IMC_cat == "3.sobrepeso" ~ "overweight",
      IMC_cat == "4.obesidad I" ~ "obesity",
      IMC_cat == "5. obesidadII" ~ "obesity",
      IMC_cat == "6.obesidad III" ~ "obesity"
    ),
    sexo = case_when(
      sexo == "1.varon" ~ "Male",
      sexo == "2.mujer" ~ "Female"
    ),
    sexo = factor(
      sexo, levels = c("Male", "Female"))
  ) %>% 
  relocate(response, .after = mandard) %>% 
  select(-IHC_CD3, -IHC_CD8, -...96) %>% 
  
  #mutate respuesta composite
  
  mutate(response_composite = case_when(
    respuesta_RM == "Complete" & respuesta_endoscopia == "Complete" ~ "Responders", 
    respuesta_RM == "Near-complete" & respuesta_endoscopia == "Near-complete" ~ "Responders",
    respuesta_RM == "Complete" & is.na(respuesta_endoscopia) ~ "Responders",
    is.na(respuesta_RM) & respuesta_endoscopia == "Complete" ~"Responders",
    respuesta_RM == "Near-complete" & is.na(respuesta_endoscopia) ~ "Responders",
    is.na(respuesta_RM) & respuesta_endoscopia == "Near-complete" ~"Responders",
    respuesta_RM == "Near-complete" & respuesta_endoscopia == "Complete" ~ "Responders",
    respuesta_RM == "Complete" & respuesta_endoscopia == "Near-complete" ~ "Responders",
    is.na(respuesta_RM) & is.na(respuesta_endoscopia) ~ NA_character_,
    .default = "Non-responders"
  ) ) %>%  
  
  #recodificar MMRp por dMMR
  
  mutate(
    MMR = case_when(
      MMRp == "1.si" ~ "pMMR",
      MMRp == "2.no" ~ "dMMR"
      )
  ) %>% 
  
  #Juntar TNM T y N
  
  mutate(
    TN = paste(
      TNM_cT, TNM_cN, sep = ""
    )
  ) %>% 
  
  #Calular el tiempo de seguimiento, lo he hecho desde la fecha post-nat porque es la que tenemos, pero en los 
  #que se perdió la segunda muestra no está, lo mejor sería tener la fecha fin de la neoadyuvancia
  mutate(
    follow_up = interval(fecha_diagnostico, ult_seguimiento) / months(1),
    follow_R = interval(fecha_decision_comite, ult_seguimiento) / months(1)
  )   %>% 
  
  #He dicotomizados CEA_1 como normal y alto, en no fumadores high >5 y en fumadores high > 10 -- rangos cogido del Hospital de Navarra
  mutate(
    CEA_1_dic = case_when(
      tabaco == "1.si" & CEA_1 > 10 ~ "high",
      tabaco != "1.si" & CEA_1 > 5 ~ "high",
      tabaco == "1.si" & CEA_1 <= 10 ~ "normal",
      tabaco != "1.si" & CEA_1 <= 5 ~ "normal")
  ) %>% 
 
  #reclasificacion tumor TN
  mutate(
    TN_estadio = (case_when(
      TNM_cT %in% c("T1", "T2") & TNM_cN %in% "N0"  ~ "I",
      TNM_cT %in% c("T3", "T4") & TNM_cN == "N0"  ~ "II",
      TNM_cN %in% c("N1", "N2") ~ "III" )
      )
  )

tils_DB <- tils %>% 
  select(NHC, BIOPSIA, starts_with("cd")) 

recto_DB <- recto %>% 
  left_join(tils_DB, by = "NHC") %>% 
  left_join(Volumen_RM, by = "NHC") %>%
  select(-NHC) %>%

  #Corregir volumen en pacientes con una sola RM (basal): el volumen aparece en volumen_cm3_2
  mutate(
    volumen_basal_en_2 = is.na(volumen_cm3_1) & !is.na(volumen_cm3_2) &
      !is.na(difusion_simetria1) & is.na(difusion_simetria2),
    volumen_cm3_1 = case_when(
      volumen_basal_en_2 ~ volumen_cm3_2,
      TRUE ~ volumen_cm3_1),
    volumen_cm3_2 = case_when(
      volumen_basal_en_2 ~ NA_real_,
      TRUE ~ volumen_cm3_2)
  ) %>%
  select(-volumen_basal_en_2) %>%

  #BT1225: segunda RM poco fiable y muy artefactada (radiólogo), no se tiene en cuenta
  mutate(
    volumen_cm3_2 = case_when(
      codigo_BB == "BT1225" ~ NA_real_,
      TRUE ~ volumen_cm3_2),
    diferencia_volumen = case_when(
      codigo_BB == "BT1225" ~ NA_real_,
      TRUE ~ diferencia_volumen)
  ) %>%
  
  #Calcular el ratio CD4/CD8 e infiltración
  mutate(ratio_CD4_CD8 = cd4_density / cd8_density,
         infiltracion_cd3 = ifelse(
           cd3_density > median(cd3_density, na.rm = TRUE), 1, 0),
         infiltracion_cd4 = ifelse(
           cd4_density > median(cd4_density, na.rm = TRUE), 1, 0), 
         infiltracion_cd8 = ifelse(
           cd8_density > median(cd8_density, na.rm = TRUE), 1, 0)
         ) %>% 
  mutate(infiltracion_total =
           infiltracion_cd3 + infiltracion_cd4 + infiltracion_cd8) %>% 
  
  #Clasificar por nivel de infiltración
  mutate(
    nivel_infil_total = case_when(infiltracion_total <= 1 ~ "Low",
                                   infiltracion_total == 2 ~ "Intermediate",
                                   infiltracion_total == 3 ~ "High"),
    nivel_infil_cd3 = ifelse(
      cd3_density > median(cd3_density, na.rm = TRUE), "High", "Low"),
    nivel_infil_cd4 = ifelse(
      cd4_density > median(cd4_density, na.rm = TRUE), "High", "Low"),
    nivel_infil_cd8 = ifelse(
      cd8_density > median(cd8_density, na.rm = TRUE), "High", "Low")
  )

#Calcular el inmunoscore en la biopsia - ISB (Sissy et al., AACR, 2020 / Sissy et al, ASCO JCO, 2023)

recto_DB <- recto_DB %>% 
  mutate(
    cd3_percentil = percent_rank(cd3_density)*100,
    cd8_percentil = percent_rank(cd8_density)*100
    ) %>% 
  
  #Media aritmética de los dos percentiles
  mutate(
    mean_percentile = (cd3_percentil + cd8_percentil) / 2
  ) %>% 
  
  #Convertir esa media en el imunoscore final 
  mutate(
    ISB_percentage = percent_rank(mean_percentile) * 100
  ) %>% 
  
  #Crear categorías del inmunoscore
  
  mutate(
    ISB_category = case_when(
      ISB_percentage <= 25 ~ "ISB low",
      ISB_percentage > 25 & ISB_percentage <= 70 ~"ISB intermediate",
      ISB_percentage > 70 ~ "ISB high"
    )
  )

#Dataset RECTO-----
writexl::write_xlsx(recto_DB, here("Datasets_response2", "Recto_DB.xlsx"))
