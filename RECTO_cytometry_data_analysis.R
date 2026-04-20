#Ana Elsa Huerta
#Creation of cytometry datasets
#Date: 22/12/2025


#Load libraries ----
library(readxl)
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(rqdatatable)
library(gtsummary)
library(broom)
library(car)
library(rstatix)
library(purrr)
library(here)
library(coin)

#PANEL 1 ----

#Cargar los archivos y unirlos

ruta <- "M:/Proyecto_recto/Citometría/Panel1/Analisis"

archivos <- list.files(path = ruta, pattern = "\\.xls$", full.names = TRUE, ignore.case = FALSE)


datos_unidos_panel1 <- map_df(
  archivos,
  ~ read_xls(.x) %>%
    mutate(origen_archivo = basename(.x))
)


#Modificar los parámetros para generar las columnas que quiero

panel1 <- datos_unidos_panel1 %>% 
  mutate(Name = if_else(
    str_starts(Name, "FMOs"), NA_character_, Name)) %>% 
  drop_na(Name) %>% 
  select(-Depth) %>% 
  separate(Name, into=c("codigo_BB", "Cells"), sep= "Vi") %>%
  mutate(Cells = if_else(str_ends(Cells, "able cells"), "viable_cells", Cells),
         Cells = if_else(str_ends(Cells, "able Cells"), "viable_cells", Cells),
         Cells = str_replace_all(Cells, "^able cells/", ""),
         Cells = str_replace_all(Cells, "^able Cells/", "")) %>% 
  drop_na(Cells) %>% 
  mutate(codigo_BB = str_remove_all(codigo_BB, ".fcs.*$"), 
         codigo_BB = str_replace_all(codigo_BB, "n_Q", "nQ"),
         codigo_BB = str_replace_all(codigo_BB, "n_R", "nR"),
         codigo_BB = str_replace_all(codigo_BB, "t_R", "tR"),
         codigo_BB = str_replace_all(codigo_BB, "T_Q", "TQ")) %>% 
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep = "_") %>% 
  mutate(codigo_BB = str_remove_all(codigo_BB, "-Voltajes antiguos")) %>% 
  mutate(moment = case_when(
    moment == "FiinRT" | 
      moment == "FinRT" | 
      moment == "PostRT" | 
      moment == "finRT" ~ "Fin_RT",
    moment == "FinQT" |
      moment == "FinQTRT" |
      moment == "FinRTQT" |
      moment == "finQT" |
      moment == "finQTRT" |
      moment == "finRTQT" ~ "Post_NAT", 
    TRUE ~ moment)) %>% 
  rename(Num_cells = "#Cells") 
  
#renombrar las células (Cells)

panel1_cells <- panel1 %>% 
  mutate(Cells = case_when(
    Cells == "CD66b+, SSC-A (LDN)" |
      Cells == "CD66b, SSC-A (LDN)" ~ "LDN", #sobre las viables
    Cells == "CD66b+, SSC-A (LDN)/CD10-" |
      Cells == "CD66b, SSC-A (LDN)/CD10-" ~ "LDN_cd10neg", #porcentaje sobre LDN - no las vamos a querer
    Cells == "CD66b+, SSC-A (LDN)/CD101+" |
      Cells == "CD66b, SSC-A (LDN)/CD101+" ~ "LDN_cd101pos", #porcentaje sobre LDN
    Cells == "CD66b+, SSC-A (LDN)/CD62L+" |
      Cells == "CD66b, SSC-A (LDN)/CD62L+" ~ "LDN_cd62lpos", #porcentaje sobre LDN
    Cells == "CD66b+, SSC-A (LDN)/Q1: CXCR2- , CXCR4+" |
      Cells == "CD66b+, SSC-A (LDN)/Q1: CXCR2- , CXCR4+ (Aged)" | 
      Cells == "CD66b, SSC-A (LDN)/Q1: CXCR2- , CXCR4+" ~ "LDN_cxcr2neg_cxcr4pos", #porcentaje sobre LDN - no las vamos a querer
    Cells == "CD66b+, SSC-A (LDN)/Q2: CXCR2+ , CXCR4+" |
      Cells == "CD66b+, SSC-A (LDN)/Q2: CXCR2+ , CXCR4+ (Inmature)" |
      Cells == "CD66b, SSC-A (LDN)/Q2: CXCR2+ , CXCR4+" ~ "LDN_cxcr2pos_cxcr4pos", #porcentaje sobre LDN - no las vamos a querer
    Cells == "CD66b+, SSC-A (LDN)/Q3: CXCR2+ , CXCR4-"|
      Cells == "CD66b+, SSC-A (LDN)/Q3: CXCR2+ , CXCR4- (Activated-Maduros)" |
      Cells == "CD66b, SSC-A (LDN)/Q3: CXCR2+ , CXCR4-" ~ "LDN_cxcr2pos_cxcr4neg", #porcentaje sobre LDN 
    Cells == "CD66b+, SSC-A (LDN)/Q4: CXCR2- , CXCR4-" |
      Cells == "CD66b+, SSC-A (LDN)/Q4: CXCR2- , CXCR4- (duda-MDSC?)"  |
      Cells == "CD66b, SSC-A (LDN)/Q4: CXCR2- , CXCR4-" ~ "LDN_cxcr2neg_cxcr4neg", #porcentaje sobre LDN 
    TRUE ~ Cells )
    )

#Para calcular los porcentajes sobre LDN o viable_cells

panel1_viablecells <- panel1_cells %>% 
  filter(Cells == "viable_cells") %>% 
  select(codigo_BB, moment, Cells, Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = Num_cells)

panel1_LDN <- panel1_cells %>% 
  filter(Cells == "LDN") %>% 
  select(codigo_BB, moment, Cells, Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = Num_cells)
  
  
#Para ver si hay duplicados

#panel1_cells_sum <- panel1_cells %>% 
  #select(-c(origen_archivo, Statistic)) %>% 
  #dplyr::summarise(n = dplyr::n(), .by = c(codigo_BB, Cells, moment)) |>
  #dplyr::filter(n > 1L) %>%  print(n= 50)

#duplicados_revisar <- panel1_cells_sum %>% 
  #select(-n) %>% 
  #inner_join(panel1_cells, by = c("codigo_BB", "Cells", "moment"))

panel1_cells_long_LDN <- panel1_cells %>% 
  select(-origen_archivo, -Statistic) %>% 
  filter(Cells == "LDN") %>% 
  left_join(panel1_viablecells, by = "codigo_BB") %>% 
  mutate(per = case_when(
    moment == "Basal" ~ (Num_cells/viable_cells_Basal)*100,
    moment == "Fin_RT" ~ (Num_cells/viable_cells_Fin_RT)*100,
    moment == "Post_NAT" ~ (Num_cells/viable_cells_Post_NAT)*100
  )) %>% 
  select(-
           starts_with("viable"))

panel1_cells_long_others <- panel1_cells %>% 
  select(-origen_archivo, -Statistic) %>% 
  filter(!(Cells %in% c("viable_cells", "LDN", "LDN_cd10neg", "LDN_cxcr2neg_cxcr4pos", "LDN_cxcr2pos_cxcr4pos"))) %>% 
  left_join(panel1_LDN, by = "codigo_BB") %>% 
  group_by(Cells) %>% 
  mutate(per = case_when(
    moment == "Basal" ~ (Num_cells/LDN_Basal)*100,
    moment == "Fin_RT" ~ (Num_cells/LDN_Fin_RT)*100,
    moment == "Post_NAT" ~ (Num_cells/LDN_Post_NAT)*100
  )) %>% 
  select(-
           starts_with("LDN"))

panel1_cells_long <- panel1_cells_long_LDN %>% 
  bind_rows(panel1_cells_long_others)
  


#PANEL 2 ----

#Cargar los archivos y unirlos 

ruta2 <- "M:/Proyecto_recto/Citometría/Panel2/Analisis"

archivos2 <- list.files(path = ruta2, pattern = "\\.xls$", full.names = TRUE, ignore.case = FALSE)

datos_unidos_panel2 <- map_df(
  archivos2,
  ~ read_xls(.x) %>%
    mutate(origen_archivo = basename(.x))
)


#Modificar los parámetros para generar las columnas que quiero


panel2 <- datos_unidos_panel2 %>% 
  mutate(Name = if_else(
    str_starts(Name, "FMO"), NA_character_, Name),
    Name = if_else(
      str_starts(Name, "Compensation"), NA_character_, Name)) %>% 
  drop_na(Name) %>% 
  select(-Depth) %>%
  separate(Name, into=c("codigo_BB", "Cells"), sep= "Vi") %>%
  mutate(Cells = if_else(str_ends(Cells, "able cells"), "viable_cells", Cells),
         Cells = if_else(str_ends(Cells, "able Cells"), "viable_cells", Cells),
         Cells =if_else(str_ends(Cells, "ability"), "viable_cells", Cells),
         Cells = str_replace_all(Cells, "^able cells/", ""),
         Cells = str_replace_all(Cells, "^able Cells/", ""),
         Cells = str_replace_all(Cells, "^ability/", "")) %>% 
  drop_na(Cells) %>% 
  mutate(codigo_BB = str_remove_all(codigo_BB, ".fcs.*$"), 
         codigo_BB = str_replace_all(codigo_BB, "n_Q", "nQ"),
         codigo_BB = str_replace_all(codigo_BB, "n_R", "nR"),
         codigo_BB = str_replace_all(codigo_BB, "t_R", "tR"),
         codigo_BB = str_replace_all(codigo_BB, "T_Q", "TQ"),
         codigo_BB = str_replace_all(codigo_BB, "l_R", "lR")) %>% 
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep = "_") %>% 
  mutate(moment = case_when(
    moment == "Basal-new" ~ "Basal",
    moment == "FiinRT" | 
      moment == "FinRT" | 
      moment == "PostRT" | 
      moment == "finRT" |
      moment == "FinalRT" ~ "Fin_RT",
    moment == "FinQT" |
      moment == "FinQTRT" |
      moment == "FinRTQT" |
      moment == "finQT" |
      moment == "finQTRT" |
      moment == "finRTQT" ~ "Post_NAT", 
    TRUE ~ moment)) %>% 
  rename(Num_cells = "#Cells")
  


#renombrar las células (Cells)

#hacer porcentaje sobre las viables. 
panel2_cells <- panel2 %>% 
  mutate(Cells = case_when(
    Cells == "CD3+" ~ "P2_cd3pos",
    Cells == "CD3+/Q1: CD8- , CD4+" |
      Cells == "CD3+/Q1: CD8- , CD4+ (CD4+, Th)" ~ "P2_cd8neg_cd4pos", 
    Cells == "CD3+/Q1: CD8- , CD4+ (CD4+, Th)/FOXP3+" |
      Cells == "CD3+/Q1: CD8- , CD4+ (CD4+, Th)/FoxP3+" |
      Cells == "CD3+/Q1: CD8- , CD4+/FOXP3+" |
      Cells == "CD3+/Q1: CD8- , CD4+/FOxP3+" ~ "foxp3pos",
    Cells == "CD3+/Q2: CD8+ , CD4+" ~ "P2_cd8pos_cd4pos", #estas no las queremos
    Cells == "CD3+/Q3: CD8+ , CD4-" |
      Cells == "CD3+/Q3: CD8+ , CD4- (CD8+, Tc)" ~ "P2_cd8pos_cd4neg",
    Cells == "CD3+/Q3: CD8+ , CD4- (CD8+, Tc)/KLRG1+, CD28- (senescence)" |
      Cells == "CD3+/Q3: CD8+ , CD4-/KLRG1+, CD28-" |
      Cells == "CD3+/Q3: CD8+ , CD4-/KLRG1+, CD28- (senescent)" ~ "klrg1pos_cd28neg",
    Cells == "CD3+/Q3: CD8+ , CD4- (CD8+, Tc)/KLRG1-, CD28+ (activation)" |
      Cells == "CD3+/Q3: CD8+ , CD4-/KLRG1-, CD28+" |
      Cells == "CD3+/Q3: CD8+ , CD4-/KLRG1-, CD28+ (activation)" ~ "klrg1neg_cd28pos",
    Cells == "CD3+/Q4: CD8- , CD4-" |
      Cells == "CD3+/Q4: CD8- , CD4- (Double neg)" ~ "P2_cd8neg_cd4neg", #estas no las queremos
    TRUE ~ Cells)
    )

panel2_cells %>% 
  count(moment)

panel2_viablecells <- panel2_cells %>% 
  filter(Cells == "viable_cells") %>% 
  select(codigo_BB, moment, Cells, Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = Num_cells)

panel2_cells_long <- panel2_cells %>% 
  select(-origen_archivo, -Statistic) %>% 
  filter(!(Cells %in% c("viable_cells", "P2_cd8pos_cd4pos", "P2_cd8neg_cd4neg"))) %>% 
  left_join(panel2_viablecells, by = "codigo_BB") %>% 
  group_by(Cells) %>% 
  mutate(per = case_when(
    moment == "Basal" ~ (Num_cells/viable_cells_Basal)*100,
    moment == "Fin_RT" ~ (Num_cells/viable_cells_Fin_RT)*100,
    moment == "Post_NAT" ~ (Num_cells/viable_cells_Post_NAT)*100
  )) %>% 
  select(-
           starts_with("viable"))

panel2_cells_wide <- panel2_cells_long %>% 
  arrange(Cells, moment, codigo_BB) %>% 
  select(-Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = per)

#PANEL 3 ----

#Cargar los archivos y unirlos

ruta3 <- "M:/Proyecto_recto/Citometría/Panel3/Analisis"

archivos3 <- list.files(path = ruta3, pattern = "\\.xls$", full.names = TRUE, ignore.case = FALSE)



datos_unidos_panel3 <- map_df(
  archivos3,
  ~ read_xls(.x) %>%
    mutate(origen_archivo = basename(.x))
)

#Modificar los parámetros para generar las columnas que quiero

panel3 <- datos_unidos_panel3 %>% 
  mutate(Name = if_else(
    str_starts(Name, "FMO"), NA_character_, Name),
    Name = if_else(
      str_starts(Name, "Prueba"), NA_character_, Name)) %>% 
  drop_na(Name) %>% 
  select(-Depth) %>%
  separate(Name, into=c("codigo_BB", "Cells"), sep= "Vi") %>% 
  mutate(Cells = if_else(str_ends(Cells, "able cells"), "viable_cells", Cells),
         Cells = if_else(str_ends(Cells, "able Cells"), "viable_cells", Cells),
         Cells =if_else(str_ends(Cells, "ability"), "viable_cells", Cells),
         Cells = str_replace_all(Cells, "^able cells/", ""),
         Cells = str_replace_all(Cells, "^able Cells/", ""),
         Cells = str_replace_all(Cells, "^ability/", "")) %>% 
  drop_na(Cells) %>% 
  mutate(codigo_BB = str_remove_all(codigo_BB, ".fcs.*$"),
         codigo_BB = str_replace_all(codigo_BB, "n_Q", "nQ"),
         codigo_BB = str_replace_all(codigo_BB, "n_R", "nR"),
         codigo_BB = str_replace_all(codigo_BB, "t_R", "tR"),
         codigo_BB = str_replace_all(codigo_BB, "T_Q", "TQ"),
         codigo_BB = str_replace_all(codigo_BB, "l_R", "lR")) %>% 
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep = "_") %>% 
  mutate(moment = str_replace_all(moment, "BT582-Basal-Panel3", "Basal"),
         moment = str_replace_all(moment, "BT606-Basal-Panel3", "Basal")) %>% 
  mutate(moment = case_when(
      moment == "FinRT" | 
      moment == "PostRT" | 
      moment == "finRT" ~ "Fin_RT",
    moment == "FinQT" |
      moment == "FinQTRT" |
      moment == "FinRTQT" |
      moment == "finQT" |
      moment == "finQTRT" |
      moment == "finRTQT" ~ "Post_NAT", 
    TRUE ~ moment)) %>% 
  rename(Num_cells = "#Cells")

panel3 %>% 
  filter(Cells == "CD11b+/CD66b-, CD14+/CD33+, HLADR+")

#renombrar las células (Cells)

panel3_cells <- panel3 %>% 
  mutate(Cells = case_when(
    Cells == "CD11b+" ~ "cd11bpos",
    Cells == "CD11b+/CD14+, CD66b-" |
      Cells == "CD11b+/CD14+,CD66b-" |
      Cells == "CD11b+/CD66b-, CD14+" ~ "cd11bpos_cd14pos",
    Cells == "CD11b+/CD14+, CD66b-/CD33+, HLADR-" |
      Cells == "CD11b+/CD14+,CD66b-/CD33+, HLADR-" |
      Cells == "CD11b+/CD66b-, CD14+/CD33+, HLADR-" |
      Cells == "CD11b+/CD66b-, CD14+/CD33+, HLADR+" ~ "cd11bpos_cd14pos_cd33pos_hladrneg", # se supone que es HLADRneg
    Cells == "CD11b+/PDL1+" ~ "cd11pos_pdl1pos",
    Cells == "CD45+" ~ "P3_cd45pos", #no las queremos
    Cells == "CD66b+, SSC-A (LDN)" ~ "P3_LDN", #para hacer el porcentaje de las siguientes
    Cells == "CD66b+, SSC-A (LDN)/CD11b-" ~ "P3_LDN_cd11bneg", #% sobre los P3_LDN 
    Cells == "CD66b+, SSC-A (LDN)/CD33dim, HLADR-" |
      Cells == "CD66b+, SSC-A (LDN)/CD33dim,HLADR-" ~ "LDN_cd33dim_hladrneg", #Porcentaje sobre P3_LDN
    TRUE ~ Cells)
    )

panel3_viablecells <- panel3_cells %>% 
  filter(Cells == "viable_cells") %>% 
  select(codigo_BB, moment, Cells, Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = Num_cells)

panel3_LDN <- panel3_cells %>% 
  filter(Cells == "P3_LDN") %>% 
  select(codigo_BB, moment, Cells, Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = Num_cells)



panel3_cells_long_viable <- panel3_cells %>% 
  select(-origen_archivo, -Statistic) %>% 
  filter(!(Cells %in% c("viable_cells", "P3_cd45pos", "P3_LDN", "P3_LDN_cd11bneg", "LDN_cd33dim_hladrneg")))  %>% 
  left_join(panel3_viablecells, by = "codigo_BB") %>% 
  mutate(per = case_when(
    moment == "Basal" ~ (Num_cells/viable_cells_Basal)*100,
    moment == "Fin_RT" ~ (Num_cells/viable_cells_Fin_RT)*100,
    moment == "Post_NAT" ~ (Num_cells/viable_cells_Post_NAT)*100
  )) %>% 
  select(-
           starts_with("viable"))

panel1_cells_long_LDN <- panel3_cells %>% 
  select(-origen_archivo, -Statistic) %>% 
  filter(Cells %in% c("P3_LDN_cd11bneg", "LDN_cd33dim_hladrneg")) %>% 
  left_join(panel3_LDN, by = "codigo_BB") %>% 
  group_by(Cells) %>% 
  mutate(per = case_when(
    moment == "Basal" ~ (Num_cells/P3_LDN_Basal)*100,
    moment == "Fin_RT" ~ (Num_cells/P3_LDN_Fin_RT)*100,
    moment == "Post_NAT" ~ (Num_cells/P3_LDN_Post_NAT)*100
  )) %>% 
  select(-
           starts_with("P3_LDN"))

panel3_cells_long <- panel3_cells_long_viable %>% 
  bind_rows(panel1_cells_long_LDN)



#PANEL 4 ----

#Cargar los archivos y unirlos

ruta4 <- "M:/Proyecto_recto/Citometría/Panel4/Analisis"

archivos4 <- list.files(path = ruta4, pattern = "\\.xls$", full.names = TRUE, ignore.case = FALSE)



datos_unidos_panel4 <- map_df(
  archivos4,
  ~ read_xls(.x) %>%
    mutate(origen_archivo = basename(.x))
)

#Modificar los parámetros para generar las columnas que quiero

panel4 <- datos_unidos_panel4 %>% 
  mutate(Name = if_else(
    str_starts(Name, "FMO"), NA_character_, Name)) %>% 
  drop_na(Name) %>% 
  select(-Depth) %>%
  separate(Name, into=c("codigo_BB", "Cells"), sep= "Vi") %>% 
  mutate(Cells = if_else(str_ends(Cells, "able cells"), "viable_cells", Cells),
         Cells = if_else(str_ends(Cells, "able Cells"), "viable_cells", Cells),
         Cells =if_else(str_ends(Cells, "ability"), "viable_cells", Cells),
         Cells = str_replace_all(Cells, "^able cells/", ""),
         Cells = str_replace_all(Cells, "^able Cells/", ""),
         Cells = str_replace_all(Cells, "^ability/", "")) %>% 
  drop_na(Cells) %>% 
  mutate(codigo_BB = str_remove_all(codigo_BB, ".fcs.*$"),
         codigo_BB = str_replace_all(codigo_BB, "n_Q", "nQ"),
         codigo_BB = str_replace_all(codigo_BB, "n_R", "nR"),
         codigo_BB = str_replace_all(codigo_BB, "t_R", "tR"),
         codigo_BB = str_replace_all(codigo_BB, "T_Q", "TQ"),
         codigo_BB = str_replace_all(codigo_BB, "l_R", "lR")) %>% 
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep = "_") %>% 
  mutate(moment = case_when(
    moment == "Basal2-voltajes originales" ~ "Basal",
    moment == "FinRT" | 
      moment == "PostRT" | 
      moment == "finRT" |
      moment == "FinalRT" ~ "Fin_RT",
    moment == "FinQT" |
      moment == "FinQTRT" |
      moment == "FinRTQT" |
      moment == "finQT" |
      moment == "finQTRT" |
      moment == "finRTQT" |
      moment == "finQRT" |
      moment == "fnQTRT" ~ "Post_NAT", 
    TRUE ~ moment)) %>% 
  rename(Num_cells = "#Cells")

#renombrar las células (Cells)

panel4_cells <- panel4 %>% 
  mutate(Cells = case_when(
    Cells == "CD3+" ~ "P4_cd3pos", #no hace falta
    Cells == "CD3+/TCRgd+" |
      Cells == "CD3+/TCRyg+" ~ "cd3pos_tcrgdpos",
    Cells == "CD4+" |
      Cells == "Q1: CD8- , CD4+" | 
      Cells == "Q5: CD8- , CD4+" ~ "P4_cd8neg_cd4pos", #no hacen falta
    Cells == "CD4+/PD1+" |
      Cells == "Q1: CD8- , CD4+/PD1+" |
      Cells == "Q5: CD8- , CD4+/CD4+PD1+" ~ "cd4pos_pd1pos", 
    Cells == "CD45+" ~ "P4_cd45pos", #no hace falta
    Cells == "CD8+" |
      Cells == "Q3: CD8+ , CD4-" |
      Cells == "Q7: CD8+ , CD4-" ~ "P4_cd8pos_cd4neg", #no hace falta
    Cells == "CD8+/PD1+" |
      Cells == "Q3: CD8+ , CD4-/PD1+" |
      Cells == "Q3: CD8+ , CD4-/PD1+, CD8+" |
      Cells == "Q7: CD8+ , CD4-/CD8+PD1+" ~ "cd8pos_pd1pos",
    Cells == "Q2: CD8+ , CD4+" |
      Cells == "Q6: CD8+ , CD4+" ~ "P4_cd8pos_cd4pos", #no hacen falta
    Cells == "Q4: CD8- , CD4-" |
      Cells == "Q8: CD8- , CD4-" ~ "P4_cd8neg_cd4neg", #no hacen falta
    Cells == "FceRIa+" ~ "FceRIa_pos",
    TRUE ~ Cells)
    )


panel4_viablecells <- panel4_cells %>% 
  filter(Cells == "viable_cells") %>% 
  select(codigo_BB, moment, Cells, Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = Num_cells)

panel4_cells_long <- panel4_cells %>% 
  select(-origen_archivo, -Statistic) %>% 
  filter(!(Cells %in% c("viable_cells", "P4_cd3pos", "P4_cd8neg_cd4pos", "P4_cd45pos", "P4_cd8pos_cd4neg",
                        "P4_cd8pos_cd4pos", "P4_cd8neg_cd4neg"))) %>% 
  left_join(panel4_viablecells, by = "codigo_BB") %>% 
  group_by(Cells) %>% 
  mutate(per = case_when(
    moment == "Basal" ~ (Num_cells/viable_cells_Basal)*100,
    moment == "Fin_RT" ~ (Num_cells/viable_cells_Fin_RT)*100,
    moment == "Post_NAT" ~ (Num_cells/viable_cells_Post_NAT)*100
  )) %>% 
  select(-
           starts_with("viable"))


#FULL CYTOMETRY DATASET ----
cytometry_full_long <- rbind(panel1_cells_long, panel2_cells_long)

cytometry_full_long <- rbind(cytometry_full_long, panel3_cells_long)

cytometry_full_long <- rbind(cytometry_full_long, panel4_cells_long)


##Add clinical data ----

recto_DB <- read_xlsx(
  here("Datasets", "Recto_analisis.xlsx"))


metadata_selected <- recto_DB %>%
  select(codigo_BB, response, sexo, esquema)

cytometry_dataset <- cytometry_full_long %>% 
  inner_join(metadata_selected, by = "codigo_BB") %>% 
  mutate(esquema2 = case_when(esquema == "1.RAPIDO" ~ "1.RAPIDO",
                              TRUE ~ "2.Otros TTD")
         )

cytometry_dataset_wide <- cytometry_dataset %>% 
  arrange(Cells, moment, codigo_BB) %>% 
  select(-Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = per)




setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")
writexl::write_xlsx(list("cytometry_dataset" = cytometry_dataset, "cytometry_dataset_wide" = cytometry_dataset_wide),
                    "citometria_analisis.xlsx")



#REPORTE---------

recto_DB <- read_xlsx(
  here("Datasets", "Recto_analisis.xlsx"), sheet = "recto_DB", col_names = TRUE)

citometry_wide <- read_xlsx(
  here("Datasets", "citometria_analisis.xlsx"), sheet = "cytometry_dataset_wide", col_names = TRUE)

cytometry_long <- read_xlsx(
  here("Datasets", "citometria_analisis.xlsx"), sheet = "cytometry_dataset", col_names = TRUE)


#Tabla general----

tbl_citometria <- citometry_wide %>% 
  drop_na(response) %>% 
  select(-codigo_BB) %>% 
  tbl_summary(by = response, type = list(where(is.numeric) ~ "continuous",
                                        all_dichotomous() ~ "categorical")) %>% 
  add_p() %>% 
  add_q()
tbl_citometria

#Test wilcox--------

citometria_significativas_basal <- cytometry_long %>%
  filter(moment == "Basal") %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate(moment = "Basal") %>% 
  relocate(moment)

citometria_significativas_PT <- cytometry_long %>%
  filter(moment == "Post_NAT") %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate (moment = "Post_NAT") %>% 
  relocate(moment)
  

citometria_significativas_FinRT <- cytometry_long %>%
  filter(moment == "Fin_RT") %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate(moment = "Fin_RT") %>% 
  relocate(moment)

citometria_significativas <- rbind(citometria_significativas_basal, citometria_significativas_PT)
citometria_significativas <- rbind(citometria_significativas, citometria_significativas_FinRT)

##Gaphs--------

my_comparisons <- list(c("Bad response", "Good response"))

my_comparisons_moment <- list(c("Basal", "PostNAT"))


##Good response vs Bad response 

A <- cytometry_long %>%
  filter(Cells == "klrg1neg_cd28pos" & moment == "Basal") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(mandard, labels = c("Bad response", "Good response"))) %>% 
  ggboxplot(x= "mandard", y= "per", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "", x= "", y = "Basal %KLGR1-CD28+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

B <- cytometry_long %>%
  filter(Cells == "P2_cd8pos_cd4neg" & moment == "Post_NAT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(mandard, labels = c("Bad response", "Good response"))) %>% 
  ggboxplot(x= "mandard", y= "per", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "", x= "", y = "Post_NAT %CD8+CD4- \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

C <- cytometry_long %>%
  filter(Cells == "P2_cd3pos" & moment == "Fin_RT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(mandard, labels = c("Bad response", "Good response"))) %>% 
  ggboxplot(x= "mandard", y= "per", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "", x= "", y = "Post_RT %CD3+ \n(from single viable cells)",
       subtitle = "Patients with RAPIDO scheme")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

D <- cytometry_long %>%
  filter(Cells == "P2_cd8neg_cd4pos" & moment == "Fin_RT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(mandard, labels = c("Bad response", "Good response"))) %>% 
  ggboxplot(x= "mandard", y= "per", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "", x= "", y = "Post_RT %CD8-CD4+ \n(from single viable cells)",
       subtitle = "Patients with RAPIDO scheme")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())


ggarrange(A, B, C, D, 
          labels = c("A", "B", "C", "D"),
          ncol = 2, nrow = 2)

#Test wilcox-------

cytometry_wide_2 <- cytometry_long  %>% 
  select(-Num_cells) %>% 
  pivot_wider(names_from = Cells, values_from = per)


cytometry_wide_3 <- cytometry_long %>% 
  select(-Num_cells) %>% 
  pivot_wider(names_from = moment, values_from = per)


sig__BvsPT_GR <- cytometry_wide_3 %>%
  filter(mandard == "Good response") %>% 
  arrange(Cells, codigo_BB) %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(Basal, Post_NAT)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value)
sig__BvsPT_GR 

sig__BvsPT_BR <- cytometry_wide_3 %>%
  filter(mandard == "Bad response") %>% 
  arrange(Cells, codigo_BB) %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(Basal, Post_NAT)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value)
sig__BvsPT_BR 

#Tbl wilcox-----------

tbl_citometria_GR <- cytometry_wide_2 %>%
  filter(mandard == "Good response") %>% 
  filter(moment == "Basal" | moment == "Post_NAT") %>% 
  mutate(moment = factor(moment)) %>% 
  select(-c("sexo", "esquema", "mandard")) %>% 
  tbl_summary(by = moment, include = -codigo_BB, type = list(where(is.numeric) ~ "continuous")) %>% 
  add_p(test = list(
    all_continuous() ~ "paired.wilcox.test"), group = "codigo_BB") 
tbl_citometria_GR 

tbl_citometria_BR <- cytometry_wide_2 %>%
  filter(mandard == "Bad response") %>% 
  filter(moment == "Basal" | moment == "Post_NAT") %>% 
  mutate(moment = factor(moment)) %>% 
  select(-c("sexo", "esquema", "mandard")) %>% 
  tbl_summary(by = moment, include = -codigo_BB, type = list(where(is.numeric) ~ "continuous")) %>% 
  add_p(test = list(
    all_continuous() ~ "paired.wilcox.test"), group = "codigo_BB") 
tbl_citometria_BR 


##Graphs--------

A <- citometry_wide %>% 
  drop_na(P2_cd8neg_cd4pos_Basal) %>% 
  drop_na(P2_cd8neg_cd4pos_Post_NAT) %>% 
  select(codigo_BB, mandard, P2_cd8neg_cd4pos_Basal, P2_cd8neg_cd4pos_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "P2_", "P2"),
         Cells = str_replace_all(Cells, "_c", "c")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment_2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%CD8-CD4+ \n(from single viable cells)")+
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

B <- citometry_wide %>% 
  drop_na(P2_cd8pos_cd4neg_Basal) %>% 
  drop_na(P2_cd8pos_cd4neg_Post_NAT) %>% 
  select(codigo_BB, mandard, P2_cd8pos_cd4neg_Basal, P2_cd8pos_cd4neg_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "P2_", "P2"),
         Cells = str_replace_all(Cells, "_c", "c")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment_2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%CD8+CD4- \n(from single viable cells)")+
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

C <- citometry_wide %>% 
  drop_na(cd8pos_pd1pos_Basal) %>% 
  drop_na(cd8pos_pd1pos_Post_NAT) %>% 
  select(codigo_BB, mandard, cd8pos_pd1pos_Basal, cd8pos_pd1pos_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "_p", "p")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment_2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%CD8+PD1+ \n(from single viable cells)")+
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

D <- citometry_wide %>% 
  drop_na(cd11pos_pdl1pos_Basal) %>% 
  drop_na(cd11pos_pdl1pos_Post_NAT) %>% 
  select(codigo_BB, mandard, cd11pos_pdl1pos_Basal, cd11pos_pdl1pos_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "_p", "p")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment_2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%CD11+PD1+ \n(from single viable cells)")+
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

E <- citometry_wide %>% 
  drop_na(klrg1neg_cd28pos_Basal) %>% 
  drop_na(klrg1neg_cd28pos_Post_NAT) %>% 
  select(codigo_BB, mandard, klrg1neg_cd28pos_Basal, klrg1neg_cd28pos_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "_c", "p")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment_2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%KLRG1-CD28+ \n(from single viable cells)")+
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

G <- citometry_wide %>% 
  drop_na(klrg1pos_cd28neg_Basal) %>% 
  drop_na(klrg1pos_cd28neg_Post_NAT) %>% 
  select(codigo_BB, mandard, klrg1pos_cd28neg_Basal, klrg1pos_cd28neg_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "_c", "p")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment_2, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%KLRG1+CD28- \n(from single viable cells)")+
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

ggarrange(A, B, C, D, E, G, 
          labels = c("A", "B", "C", "D", "E", "F"),
          ncol = 2, nrow = 3, common.legend = TRUE, legend = "top")

##Graphs: Linfoides----
A <- citometry_wide %>% 
  drop_na(LDN_cd101pos_Basal) %>% 
  drop_na(LDN_cd101pos_Post_NAT) %>% 
  select(codigo_BB, mandard, LDN_cd101pos_Basal, LDN_cd101pos_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "_c", "c")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%LDN CD101+")+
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

B <- citometry_wide %>% 
  drop_na(LDN_cd62lpos_Basal) %>% 
  drop_na(LDN_cd62lpos_Post_NAT) %>% 
  select(codigo_BB, mandard, LDN_cd62lpos_Basal, LDN_cd62lpos_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "_c", "c")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%LDN CD62L+")+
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

C <- citometry_wide %>% 
  drop_na(P3_LDN_cd11bneg_Basal) %>% 
  drop_na(P3_LDN_cd11bneg_Post_NAT) %>% 
  select(codigo_BB, mandard, P3_LDN_cd11bneg_Basal, P3_LDN_cd11bneg_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "P3_", "P3"),
         Cells = str_replace_all(Cells, "_c", "c")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%LDN CD11b-")+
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

D <- citometry_wide %>% 
  drop_na(LDN_cxcr2pos_cxcr4neg_Basal) %>% 
  drop_na(LDN_cxcr2pos_cxcr4neg_Post_NAT) %>% 
  select(codigo_BB, mandard, LDN_cxcr2pos_cxcr4neg_Basal, LDN_cxcr2pos_cxcr4neg_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "_c", "c")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%LDN CXCR2+ CXCR4-")+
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

E <- citometry_wide %>% 
  drop_na(LDN_cxcr2neg_cxcr4neg_Basal) %>% 
  drop_na(LDN_cxcr2neg_cxcr4neg_Post_NAT) %>% 
  select(codigo_BB, mandard, LDN_cxcr2neg_cxcr4neg_Basal, LDN_cxcr2neg_cxcr4neg_Post_NAT) %>% 
  drop_na(mandard) %>% 
  pivot_longer(-c(codigo_BB, mandard), names_to = "Cells", values_to = "per") %>%
  mutate(Cells = str_replace_all(Cells, "t_NAT", "tNAT"), 
         Cells = str_replace_all(Cells, "_c", "c")) %>% 
  separate(Cells, into=c("Cells", "moment"), sep= "_") %>%
  mutate(Cells = factor(Cells),
         moment = factor(moment)) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "PostNAT"))) %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%LDN CXCR2- CXCR4-")+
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

ggarrange(A, B, C, D, E, 
          labels = c("A", "B", "C", "D", "E"),
          ncol = 2, nrow = 3, common.legend = TRUE, legend = "top")

#Test Friedman -------

Friedman_GR <- cytometry_wide_3 %>% 
  drop_na(Post_NAT, Basal, Fin_RT) %>% 
  filter(response == "Good response") %>% 
  group_by(Cells) %>% 
  summarise(
    test = list(
      friedman.test(cbind(Basal, Fin_RT, Post_NAT)))
  ) %>% 
  mutate(p_value = map_dbl(test, ~ .x$p.value)) %>% 
  filter(p_value < 0.1) %>% 
  arrange(p_value) %>% 
  print(n = 11)

Friedman_BR <- cytometry_wide_3 %>% 
  drop_na(Post_NAT, Basal, Fin_RT) %>% 
  filter(response == "Bad response") %>% 
  group_by(Cells) %>% 
  summarise(
    test = list(
      friedman.test(cbind(Basal, Fin_RT, Post_NAT)))
  ) %>% 
  mutate(p_value = purrr::map_dbl(test, ~ .x$p.value)) %>% 
  filter(p_value < 0.1) %>% 
  arrange(p_value) %>% 
  print(n = 11)


df_Friedman <- cytometry_wide_3 %>% 
  drop_na(Post_NAT, Basal, Fin_RT) %>% 
  pivot_longer(cols = c("Post_NAT", "Basal", "Fin_RT"), names_to = "moment", values_to = "per") %>% 
  mutate(moment = factor(moment, levels = c("Basal", "Fin_RT", "Post_NAT")))

comparisons_Friedman <- df_Friedman %>% 
  filter(response == "Good response") %>% 
  pivot_wider(names_from = "Cells", values_from = per)

comparisons_Friedman1 <- df_Friedman %>% 
  filter(response == "Bad response") %>% 
  pivot_wider(names_from = "Cells", values_from = per)

pairwise.wilcox.test(
  comparisons_Friedman$P2_cd8pos_cd4neg,
  comparisons_Friedman$moment,
  paired = TRUE, 
  p.adjust.method = "bonferroni")

##Graphs--------

df_Friedman %>% 
  drop_na(mandard) %>% 
  filter(Cells == "cd3pos_tcrgdpos") %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  labs(title = "", x= "", y = "%CD3+TCRgd+")+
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


A <- df_Friedman %>% 
  drop_na(mandard) %>% 
  filter(Cells == "P2_cd8pos_cd4neg") %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  labs(title = "", x= "", y = "%CD8+CD4-")+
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

B <- df_Friedman %>% 
  drop_na(mandard) %>% 
  filter(Cells == "cd4pos_pd1pos") %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  labs(title = "", x= "", y = "%CD4+PD1+")+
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
  
C <- df_Friedman %>% 
  drop_na(mandard) %>% 
  filter(Cells == "LDN_cxcr2pos_cxcr4neg") %>% 
  ggboxplot(x= "moment", y= "per", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  labs(title = "", x= "", y = "%LDN CXCR2+CXCR4-")+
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



#AJUSTES--------

##Basal-----


citometria_significativas_basal <- cytometry_long %>%
  filter(moment == "Basal") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate(moment = "Basal") %>% 
  relocate(moment)
citometria_significativas_basal

citometria_significativas_sexo_basal <- cytometry_long %>%
  filter(moment == "Basal") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~sexo, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate(moment = "Basal_sexo") %>% 
  relocate(moment)
citometria_significativas_sexo_basal

citometria_significativas_basal_ajustado_sexo <- cytometry_long %>% 
  mutate(sexo = factor(sexo, levels = c("Male", "Female")),
         response = factor(response, levels = c("Bad response", "Good response")),
         per = as.numeric(per)) %>% 
  filter(moment == "Basal") %>% 
  drop_na(response) %>% 
  nest(data = -Cells) %>% 
  mutate(test = purrr::map(data, 
                    ~ {
                      test <- wilcox_test(
                        per ~ response | sexo, 
                        data = .x, 
                        distribution = "approximate") 
  tibble(
    p.value   = as.numeric(pvalue(test)),
    statistic = as.numeric(statistic(test))  # estadístico de prueba (Z o T según tipo)
  )
                    })) %>%
  unnest(test) %>%
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>%
  arrange(p.value) %>%
  mutate(moment = "Basal_adj_sexovE") %>%
  relocate(moment)
citometria_significativas_basal_ajustado_sexo


library(quantreg)

tau_val <- 0.5   # cuantil deseado (0.5 = mediana)


set.seed(123)

citometria_significativas_basal_ajuste_regquant <- cytometry_long %>%
  filter(moment == "Basal") %>%
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  nest(data = -Cells) %>%
  mutate(
    test = map(
      data,
      ~ {
        modelo <- rq(per ~ response + sexo, data = .x, tau = tau_val)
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
  select(Cells, coef_name, estimate, p.value) %>%
  pivot_wider(
    names_from = coef_name,
    values_from = c(estimate, p.value),
    names_sep = "_"
  ) %>%
  # ajustar p únicamente del efecto de response
  mutate(
    p.adjust = p.adjust(p.value_response, method = "BH"),
    moment = "Basal_adj_sexo_regcuant"
  ) %>%
  filter(p.value_response < 0.5) %>%
  arrange(p.value_response) %>%
  relocate(moment)


citometria_significativas_basal_ajuste_regquant_b <- citometria_significativas_basal_ajuste_regquant %>% 
  select(moment, Cells, p.value_response, p.adjust) %>% 
  rename(p.value = p.value_response)

#quité en filter estimate, statistic, 


citometria_significativas_basal <- rbind(citometria_significativas_basal, citometria_significativas_sexo_basal)
citometria_significativas_basal <- rbind(citometria_significativas_basal, citometria_significativas_basal_ajustado_sexo)
citometria_significativas_basal <- rbind(citometria_significativas_basal, citometria_significativas_basal_ajuste_regquant_b)



Adjusted_basal <- cytometry_long %>% 
  filter(moment == "Basal") %>% 
  select(-moment) %>% 
  drop_na(response) %>% 
  inner_join(citometria_significativas_basal_ajuste_regquant, by = "Cells") %>% 
  mutate(
    per_adj = per - if_else(sexo == "Female",
                            estimate_sexo,
                            0)
  )

#Hice otro intento, que fue hacer la regresión por sexo, para calcular el valor ajustado por sexo y hacer el 
#Wilcoxon sobre ese valor ajustado, pero creo que es menos correcto. Es mejor hacer tod en un paso, la regresión cuantílica, 
#Para ajustar por sexo. 

# Filtrar solo Basal y eliminar NA de sexo o response
# cyto_basal_modeled <- cytometry_long %>%
#   filter(moment == "Basal") %>%
#   drop_na(sexo, response) %>%
#   mutate(
#     response = factor(response, levels = c("Bad response", "Good response")),
#     sexo = factor(sexo,    levels = c("Male", "Female"))
#   ) %>%
#   nest(data = -Cells) %>% 
#   mutate(
#     model = map(data, ~ rq(per ~ sexo, tau = 0.5, data = .x)),
#     preds = map2(model, data, ~ {
#       tibble(
#         pred_sexo = predict(.x, newdata = .y)
#       )
#     })
#   )
# 
# cyto_results <- cyto_basal_modeled %>%
#   mutate(
#     data = map2(data, preds, bind_cols)   # añade pred_sexo a cada dataset
#   ) %>%
#   select(Cells, data) %>%
#   unnest(data) %>%
#   mutate(
#     per_ajustado_sexo = per - pred_sexo
#   )
# 
# 
# 
# cyto_significativas_sexo_basal <- cyto_results %>%
#   nest(data = -Cells) %>%
#   mutate(test = map(.x=data, ~wilcox.test(per_ajustado_sexo~response, data=.x) %>% tidy))%>%
#   unnest(test) %>% 
#   mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
#   dplyr::filter(p.value < 0.2) %>%
#   select(Cells, p.value, p.adjust) %>% 
#   arrange(p.value) %>% 
#   mutate(moment = "Basal_ajustado_sexo") %>% 
#   relocate(moment)
# cyto_significativas_sexo_basal



##Post-NAT-----

momento_basal <- cytometry_long %>% 
  filter(moment == "Basal") %>% 
  rename(Num_cells_Basal = Num_cells,
         per_basal = per) %>% 
  select(-moment, -response, -sexo, -esquema, -esquema2)

momento_PT <- cytometry_long %>%
  filter(moment == "Post_NAT") %>% 
  left_join(momento_basal, by = c("codigo_BB", "Cells")) %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) 


###Todos los esquemas------

citometria_significativas_PT <- momento_PT %>%
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate (moment = "Post_NAT") %>% 
  relocate(moment)


citometria_significativas_sexo_PT <- momento_PT %>%
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~sexo, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate (moment = "Post_NAT_sexo") %>% 
  relocate(moment)


citometria_significativas_PT_ajustado <- momento_PT %>% 
  nest(data = -Cells) %>% 
  mutate(test = map(data, 
                    ~ {
                      test <- wilcox_test(
                        per ~ response | sexo, 
                        data = .x, 
                        distribution = "approximate") 
                      tibble(
                        p.value   = as.numeric(pvalue(test)),
                        statistic = as.numeric(statistic(test))  # estadístico de prueba (Z o T según tipo)
                      )
                    })) %>%
  unnest(test) %>%
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>%
  arrange(p.value) %>%
  mutate(moment = "Post_NAT_adj_sexovE") %>%
  relocate(moment)

set.seed(123)

citometria_significativas_PT_ajuste_regquant <- momento_PT %>%
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  nest(data = -Cells) %>%
  mutate(
    test = map(
      data,
      ~ {
        modelo <- rq(per ~ response + sexo, data = .x, tau = tau_val)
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
  select(Cells, coef_name, estimate, p.value) %>%
  pivot_wider(
    names_from = coef_name,
    values_from = c(estimate, p.value),
    names_sep = "_"
  ) %>%
  # ajustar p únicamente del efecto de response
  mutate(
    p.adjust = p.adjust(p.value_response, method = "BH"),
    moment = "PT_adj_sexo_regcuant"
  ) %>%
  filter(p.value_response < 0.1) %>%
  arrange(p.value_response) %>%
  relocate(moment)


#Ajustando por sexo y momento basal

citometria_significativas_PT_ajuste_regquant_2 <- momento_PT %>%
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  nest(data = -Cells) %>%
  mutate(
    test = map(
      data,
      ~ {
        modelo <- rq(per ~ response + sexo + per_basal, data = .x, tau = tau_val)
        tidy(modelo,
             se.type = "boot",
             R = 1000      # <<--- fija las 1000 repeticiones bootstrap
        )
      }
    )
  ) %>%
  unnest(test) %>%
  filter(term %in% c("responseGood response", "sexoFemale" , "per_basal")) %>%
  mutate(
    coef_name = case_when(
      term == "responseGood response" ~ "response",
      term == "sexoFemale" ~ "sexo",
      term == "per_basal" ~ "per_basal"
    )
  )%>% 
  select(Cells, coef_name, estimate, p.value) %>%
  pivot_wider(
    names_from = coef_name,
    values_from = c(estimate, p.value),
    names_sep = "_"
  ) %>%
  # ajustar p únicamente del efecto de response
  mutate(
    p.adjust = p.adjust(p.value_response, method = "BH"),
    moment = "PT_adj_sexo_perBasal_regcuant"
  ) %>%
  filter(p.value_response < 0.1) %>%
  arrange(p.value_response) %>%
  relocate(moment)

#Ajustando por sexo y esquema de tratamiento

tau_val <- 0.5

set.seed(123)

citometria_significativas_PT_ajuste_regquant_3 <- momento_PT %>%
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female")),
         esquema2 = factor(esquema2)) %>% 
  drop_na(response) %>% 
  nest(data = -Cells) %>%
  mutate(
    test = map(
      data,
      ~ {
        modelo <- rq(per ~ response + sexo + esquema2, data = .x, tau = tau_val)
        tidy(modelo,
             se.type = "boot",
             R = 1000      # <<--- fija las 1000 repeticiones bootstrap
        )
      }
    )
  ) %>%
  unnest(test) %>%
  filter(term %in% c("responseGood response", "sexoFemale" , "esquema22.Otros TTD")) %>%
  mutate(
    coef_name = case_when(
      term == "responseGood response" ~ "response",
      term == "sexoFemale" ~ "sexo",
      term == "esquema22.Otros TTD" ~ "esquema_TTO"
    )
  )%>% 
  select(Cells, coef_name, estimate, p.value) %>%
  pivot_wider(
    names_from = coef_name,
    values_from = c(estimate, p.value),
    names_sep = "_"
  ) %>%
  # ajustar p únicamente del efecto de response
  mutate(
    p.adjust = p.adjust(p.value_response, method = "BH"),
    moment = "PT_adj_sexo_TTO_regcuant"
  ) %>%
  filter(p.value_response < 0.1) %>%
  arrange(p.value_response) %>%
  relocate(moment)


#quité en filter estimate, statistic, 

citometria_significativas_PT_ajuste_regquant_3_b <- citometria_significativas_PT_ajuste_regquant_3 %>% 
  select(moment, Cells, p.value_response, p.adjust) %>% 
  rename(p.value = p.value_response)



citometria_significativas_PT2 <- rbind(citometria_significativas_PT, citometria_significativas_sexo_PT)
citometria_significativas_PT2 <- rbind(citometria_significativas_PT2, citometria_significativas_PT_ajustado)
citometria_significativas_PT2 <- rbind(citometria_significativas_PT2, citometria_significativas_PT_ajuste_regquant_3_b)
citometria_significativas_PT2 


Adjusted_PT_sexo_TTO <- cytometry_long %>% 
  filter(moment == "Post_NAT") %>% 
  select(-moment) %>% 
  drop_na(response) %>% 
  inner_join(citometria_significativas_PT_ajuste_regquant_3, by = "Cells") %>% 
  mutate(
  per_adj =
    per -
    if_else(sexo == "Female", estimate_sexo, 0) -
    if_else(esquema2 == "2.Otros TTD", estimate_esquema_TTO, 0)
)


###RAPIDO------

citometria_RAPIDO_PT <- momento_PT %>%
  filter(esquema == "1.RAPIDO") %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate (moment = "Post_NAT_RAPIDO") %>% 
  relocate(moment)

citometria_RAPIDO_PT_sexo <- momento_PT %>%
  filter(esquema == "1.RAPIDO") %>% 
  nest(data = -Cells) %>%
  mutate(test = map(.x=data, ~wilcox.test(per~sexo, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>% 
  arrange(p.value) %>% 
  mutate (moment = "Post_NAT_sexo_RAPIDO") %>% 
  relocate(moment) #No hay nada por debajo de p<0.1



citometria_RAPIDO_PT_ajustado <- momento_PT %>% 
  filter(esquema == "1.RAPIDO") %>% 
  nest(data = -Cells) %>% 
  mutate(test = map(data, 
                    ~ {
                      test <- wilcox_test(
                        per ~ response | sexo, 
                        data = .x, 
                        distribution = "approximate") 
                      tibble(
                        p.value   = as.numeric(pvalue(test)),
                        statistic = as.numeric(statistic(test))  # estadístico de prueba (Z o T según tipo)
                      )
                    })) %>%
  unnest(test) %>%
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value < 0.1) %>%
  select(Cells, p.value, p.adjust) %>%
  arrange(p.value) %>%
  mutate(moment = "PostNAT_adj_sexovE_RAPIDO") %>%
  relocate(moment)



set.seed(123)

citometria_RAPIDO_PT_regquant <- momento_PT %>%
  filter(esquema == "1.RAPIDO") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  nest(data = -Cells) %>%
  mutate(
    test = map(
      data,
      ~ {
        modelo <- rq(per ~ response + sexo, data = .x, tau = tau_val)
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
  select(Cells, coef_name, estimate, p.value) %>%
  pivot_wider(
    names_from = coef_name,
    values_from = c(estimate, p.value),
    names_sep = "_"
  ) %>%
  # ajustar p únicamente del efecto de response
  mutate(
    p.adjust = p.adjust(p.value_response, method = "BH"),
    moment = "PT_adj_sexo_regcuant_RAPIDO"
  ) %>%
  filter(p.value_response < 0.1) %>%
  arrange(p.value_response) %>%
  relocate(moment)

citometria_RAPIDO_PT_regquant_b <- citometria_RAPIDO_PT_regquant %>% 
  select(moment, Cells, p.value_response, p.adjust) %>% 
  rename(p.value = p.value_response)


set.seed(123)

citometria_RAPIDO_PT_regquant2 <- momento_PT %>%
  filter(esquema == "1.RAPIDO") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  nest(data = -Cells) %>%
  mutate(
    test = map(
      data,
      ~ {
        modelo <- rq(per ~ response + sexo + per_basal, data = .x, tau = tau_val)
        tidy(modelo,
             se.type = "boot",
             R = 1000      # <<--- fija las 1000 repeticiones bootstrap
        )
      }
    )
  ) %>%
  unnest(test) %>%
  filter(term %in% c("responseGood response", "sexoFemale" , "per_basal")) %>%
  mutate(
    coef_name = case_when(
      term == "responseGood response" ~ "response",
      term == "sexoFemale" ~ "sexo",
      term == "per_basal" ~ "per_basal"
    )
  )%>% 
  select(Cells, coef_name, estimate, p.value) %>%
  pivot_wider(
    names_from = coef_name,
    values_from = c(estimate, p.value),
    names_sep = "_"
  ) %>%
  # ajustar p únicamente del efecto de response
  mutate(
    p.adjust = p.adjust(p.value_response, method = "BH"),
    moment = "PT_adj_sexo_perBasal_regcuant"
  ) %>%
  filter(p.value_response < 0.1) %>%
  arrange(p.value_response) %>%
  relocate(moment)


citometria_RAPIDO_PT_regquant2_b <- citometria_RAPIDO_PT_regquant2 %>% 
  select(moment, Cells, p.value_response, p.adjust) %>% 
  rename(p.value = p.value_response)


citometria_sig_PT <- rbind(citometria_RAPIDO_PT, citometria_RAPIDO_PT_ajustado)
citometria_sig_PT <- rbind(citometria_sig_PT, citometria_RAPIDO_PT_regquant_b)
citometria_sig_PT <- rbind(citometria_sig_PT, citometria_RAPIDO_PT_regquant2_b)

citometria_sig_PT

Adjusted_PT_RAPIDO <- momento_PT %>% 
  filter(esquema == "1.RAPIDO") %>% 
  select(-moment) %>% 
  drop_na(response) %>% 
  inner_join(citometria_RAPIDO_PT_regquant, by = "Cells") %>% 
  mutate(
    per_adj = per - if_else(sexo == "Female",
                            estimate_sexo,
                            0)
  )

#GRAFICOS ajustados----

#Grafiqué el dato ajustado y el porcentaje real

##Basal------

##klrg1neg_cd28pos------



A <- Adjusted_basal %>% 
  filter(Cells == "klrg1neg_cd28pos") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per_adj))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  labs(title = "Adjusted data (p-value modelo = 0.068)", x= "", y = "Basal %KLGR1-CD28+ \n(distribution of adjusted data by sex)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )

my_comparisons <- list(c("Bad response", "Good response"))


B <- Adjusted_basal %>% 
  filter(Cells == "klrg1neg_cd28pos") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "Basal %KLGR1-CD28+ \n(from single viable cells)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


ggarrange(A, B,
          labels = c("A", "B"),
          ncol = 2, nrow = 1, common.legend = TRUE, legend = "top")


##cd8pos_pd1pos------

A <- Adjusted_basal %>% 
  filter(Cells == "cd8pos_pd1pos") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per_adj))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  labs(title = "Adjusted data (p-value modelo = 0.042)", x= "", y = "Basal %CD8+PD1+ \n(distribution of adjusted data by sex)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


B <- Adjusted_basal %>% 
  filter(Cells == "cd8pos_pd1pos") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "Basal %CD8+PD1+ \n(from single viable cells)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


ggarrange(A, B,
          labels = c("A", "B"),
          ncol = 2, nrow = 1, common.legend = TRUE, legend = "top")

##cd4pos_pd1pos------

A <- Adjusted_basal %>% 
  filter(Cells == "cd4pos_pd1pos") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per_adj))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  labs(title = "Adjusted data (p-value modelo = 0.042)", x= "", y = "Basal %CD4+PD1+ \n(distribution of adjusted data by sex)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


B <- Adjusted_basal %>% 
  filter(Cells == "cd4pos_pd1pos") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "Basal %CD4+PD1+ \n(from single viable cells)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


ggarrange(A, B,
          labels = c("A", "B"),
          ncol = 2, nrow = 1, common.legend = TRUE, legend = "top")

##cd3pos_tcrgdpos------

cytometry_long %>% 
  filter(Cells == "cd3pos_tcrgdpos" & moment == "Basal") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "Basal %CD3+TCRgd+ \n(from single viable cells)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


##Post-NAT------

my_comparisons <- list(c("Bad response", "Good response"))

##Todos-----

A <- cytometry_long %>% 
  filter(Cells == "P3_LDN_cd11bneg" & moment == "Post_NAT") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "%Post-NAT LDN CD11b- \n(from LDN)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )

B <- cytometry_long %>% 
  filter(Cells == "cd11pos_pdl1pos" & moment == "Post_NAT") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "%Post-NAT CD11b+PDL1+ \n(from LDN)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )

ggarrange(A, B,
          labels = c("A", "B"),
          ncol = 2, nrow = 1, common.legend = TRUE, legend = "top")


##Sexo+TTO-----

A <- Adjusted_PT_sexo_TTO %>% 
  filter(Cells == "foxp3pos") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per_adj))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo, shape = esquema2), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  scale_shape_manual(values = c(16, 17)) +
  labs(title = "Adjusted data (p-value modelo = 0.08)", x= "", y = "Post NAT %FOXP3+ \n(distribution of adjusted data by sex and TTO)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )

my_comparisons <- list(c("Bad response", "Good response"))


B <- Adjusted_PT_sexo_TTO %>% 
  filter(Cells == "foxp3pos") %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo, shape = esquema2), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  scale_shape_manual(values = c(16, 17)) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "Post NAT %FOXP3+ \n(from single viable cells)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


ggarrange(A, B,
          labels = c("A", "B"),
          ncol = 2, nrow = 1, common.legend = TRUE, legend = "top")

##RAPIDO------



###cd3pos_tcrgdpos------

A <- Adjusted_PT_RAPIDO %>% 
  filter(Cells == "cd3pos_tcrgdpos") %>% 
  drop_na(per) %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per_adj))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  labs(title = "Adjusted data (p-value modelo = 0.024)", x= "", y = "POst-NAT %CD3+TCRgd+ \n(distribution of adjusted data by sex)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


B <- Adjusted_PT_RAPIDO %>% 
  filter(Cells == "cd3pos_tcrgdpos") %>% 
  drop_na(per) %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "Post-NAT %CD3+TCRgd+ \n(from single viable cells)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )

###foxp3------

C <- Adjusted_PT_RAPIDO %>% 
  filter(Cells == "foxp3pos") %>% 
  drop_na(per) %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per_adj))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  labs(title = "Adjusted data (p-value modelo = 0.072)", x= "", y = "Post-NAT %FOXP3+ \n(distribution of adjusted data by sex)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )


D <- Adjusted_PT_RAPIDO %>% 
  filter(Cells == "foxp3pos") %>% 
  drop_na(per) %>% 
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  ggplot(aes(x = response, y= per))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(aes(color =sexo), width = 0.15, size = 3, alpha = 0.7)+
  scale_color_manual(values = c("turquoise", "salmon"))+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", 
                     label = "p.format", size = 5, paired = FALSE)+
  labs(title = "Raw data", x= "", y = "Post-NAT %FOXP3+ \n(from single viable cells)")+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 14),  
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 18, face = "bold"), 
    legend.text = element_text(size = 13), 
    legend.title = element_blank(),
  )

ggarrange(A, B, C, D,
          labels = c("A", "B", "C", "D"),
          ncol = 2, nrow = 2, common.legend = TRUE, legend = "top")



# klrg1neg_cd28pos <- cytometry_long %>%
#   filter(moment == "Basal" & Cells == "klrg1neg_cd28pos") %>% 
#   mutate(response = factor(response, levels = c("Bad response", "Good response")),
#          sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
#   drop_na(response)
# 
# set.seed(123) 
# model_sexo2 <- rq(per ~ response + sexo, tau = 0.5, data = klrg1neg_cd28pos)
# 
# summary(model_sexo2, se = "boot", R = 1000)
# 
# coef(model_sexo2)
# 
# beta_sexo <- coef(model_sexo2)["sexoFemale"]
# 
# klrg1neg_cd28pos <- klrg1neg_cd28pos %>% 
#   mutate(
#     per_adj = per - 
#       if_else(sexo == "Female", 
#               beta_sexo,
#               0)
#   )





# 4) Establecer punto de corte
# 
# curva ROC
# índice de Youden
# validación cruzada si hay suficiente n
# 
# 5) Visualización final
# Plot típico para papers:
#   
#   boxplot o violinplot de valores ajustados por grupo
# forest plot de efectos ajustados
# curva ROC
# punto de corte marcado


