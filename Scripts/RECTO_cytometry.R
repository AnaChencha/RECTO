#Ana Elsa Huerta
#Creation of cytometry datasets
#Date: 22/07/2026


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

#Panel 1 ----

#Cargar los archivos y unirlos

archivos <- list.files(path = here("..", "..", "Citometría", "Panel1", "Analisis"), pattern = "\\.xls$", full.names = TRUE, ignore.case = FALSE)

datos_unidos_panel1 <- map_df(
  archivos,
  ~ read_xls(.x) %>%
    mutate(origen_archivo = basename(.x)))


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

# panel1_LDN <- panel1_cells %>% 
#   filter(Cells == "LDN") %>% 
#   select(codigo_BB, moment, Cells, Num_cells) %>% 
#   pivot_wider(names_from = c(Cells, moment), values_from = Num_cells)


#Para ver si hay duplicados

#panel1_cells_sum <- panel1_cells %>% 
#select(-c(origen_archivo, Statistic)) %>% 
#dplyr::summarise(n = dplyr::n(), .by = c(codigo_BB, Cells, moment)) |>
#dplyr::filter(n > 1L) %>%  print(n= 50)

#duplicados_revisar <- panel1_cells_sum %>% 
#select(-n) %>% 
#inner_join(panel1_cells, by = c("codigo_BB", "Cells", "moment"))

panel1_cells_long <- panel1_cells %>% 
  select(-origen_archivo, -Statistic) %>% 
  filter(!(Cells %in% c("viable_cells", "LDN_cd10neg", "LDN_cxcr2neg_cxcr4pos", "LDN_cxcr2pos_cxcr4pos"))) %>% 
  left_join(panel1_viablecells, by = "codigo_BB") %>% 
  mutate(per = case_when(
    moment == "Basal" ~ (Num_cells/viable_cells_Basal)*100,
    moment == "Fin_RT" ~ (Num_cells/viable_cells_Fin_RT)*100,
    moment == "Post_NAT" ~ (Num_cells/viable_cells_Post_NAT)*100
  )) %>% 
  select(-
           starts_with("viable"))

# panel1_cells_long_others <- panel1_cells %>% 
#   select(-origen_archivo, -Statistic) %>% 
#   filter(!(Cells %in% c("viable_cells", "LDN", "LDN_cd10neg", "LDN_cxcr2neg_cxcr4pos", "LDN_cxcr2pos_cxcr4pos"))) %>% 
#   left_join(panel1_LDN, by = "codigo_BB") %>% 
#   group_by(Cells) %>% 
#   mutate(per = case_when(
#     moment == "Basal" ~ (Num_cells/LDN_Basal)*100,
#     moment == "Fin_RT" ~ (Num_cells/LDN_Fin_RT)*100,
#     moment == "Post_NAT" ~ (Num_cells/LDN_Post_NAT)*100
#   )) %>% 
#   select(-
#            starts_with("LDN"))
# 
# panel1_cells_long <- panel1_cells_long_LDN %>% 
#   bind_rows(panel1_cells_long_others)



#Panel 2 ----

#Cargar los archivos y unirlos 

archivos2 <- list.files(path = here("..", "..", "Citometría", "Panel2", "Analisis"), pattern = "\\.xls$", full.names = TRUE, ignore.case = FALSE)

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

#Ratio CD4/CD8 (mismo panel, así que da igual hacerlo con Num_cells o con per)

panel2_ratio <- panel2_cells %>%
  filter(Cells %in% c("P2_cd8neg_cd4pos", "P2_cd8pos_cd4neg")) %>%
  select(codigo_BB, moment, Cells, Num_cells) %>%
  pivot_wider(names_from = Cells, values_from = Num_cells) %>%
  mutate(Cells = "ratio_cd4_cd8_cyt",
         Num_cells = NA_real_,
         per = P2_cd8neg_cd4pos / P2_cd8pos_cd4neg) %>% #no es un porcentaje, pero va en la columna per para que pase al dataset
  select(codigo_BB, Cells, moment, Num_cells, per)

panel2_cells_long <- panel2_cells_long %>%
  bind_rows(panel2_ratio)

# panel2_cells_wide <- panel2_cells_long %>%
#   arrange(Cells, moment, codigo_BB) %>% 
#   select(-Num_cells) %>% 
#   pivot_wider(names_from = c(Cells, moment), values_from = per)


#Panel 3 ----

#Cargar los archivos y unirlos

archivos3 <- list.files(path = here("..", "..", "Citometría", "Panel3", "Analisis"), pattern = "\\.xls$", full.names = TRUE, ignore.case = FALSE)

datos_unidos_panel3 <- map_df(
  archivos3,
  ~ read_xls(.x) %>%
    mutate(origen_archivo = basename(.x)))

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

# panel3_LDN <- panel3_cells %>% 
#   filter(Cells == "P3_LDN") %>% 
#   select(codigo_BB, moment, Cells, Num_cells) %>% 
#   pivot_wider(names_from = c(Cells, moment), values_from = Num_cells)

panel3_cells_long <- panel3_cells %>% 
  select(-origen_archivo, -Statistic) %>% 
  filter(!(Cells %in% c("viable_cells", "P3_cd45pos", "P3_LDN")))  %>% 
  left_join(panel3_viablecells, by = "codigo_BB") %>% 
  mutate(per = case_when(
    moment == "Basal" ~ (Num_cells/viable_cells_Basal)*100,
    moment == "Fin_RT" ~ (Num_cells/viable_cells_Fin_RT)*100,
    moment == "Post_NAT" ~ (Num_cells/viable_cells_Post_NAT)*100
  )) %>% 
  select(-
           starts_with("viable"))

# panel1_cells_long_LDN <- panel3_cells %>% 
#   select(-origen_archivo, -Statistic) %>% 
#   filter(Cells %in% c("P3_LDN_cd11bneg", "LDN_cd33dim_hladrneg")) %>% 
#   left_join(panel3_LDN, by = "codigo_BB") %>% 
#   group_by(Cells) %>% 
#   mutate(per = case_when(
#     moment == "Basal" ~ (Num_cells/P3_LDN_Basal)*100,
#     moment == "Fin_RT" ~ (Num_cells/P3_LDN_Fin_RT)*100,
#     moment == "Post_NAT" ~ (Num_cells/P3_LDN_Post_NAT)*100
#   )) %>% 
#   select(-
#            starts_with("P3_LDN"))

# panel3_cells_long <- panel3_cells_long_viable %>% 
#   bind_rows(panel1_cells_long_LDN)



#Panel 4 ----

#Cargar los archivos y unirlos

archivos4 <- list.files(path = here("..", "..", "Citometría", "Panel4", "Analisis"), pattern = "\\.xls$", full.names = TRUE, ignore.case = FALSE)

datos_unidos_panel4 <- map_df(
  archivos4,
  ~ read_xls(.x) %>%
    mutate(origen_archivo = basename(.x)))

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
    TRUE ~ Cells))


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


#Full cytometry panels ----
cytometry_full_long <- rbind(panel1_cells_long, panel2_cells_long)

cytometry_full_long <- rbind(cytometry_full_long, panel3_cells_long)

cytometry_full_long <- rbind(cytometry_full_long, panel4_cells_long)


##Add clinical data ----

recto_DB <- read_xlsx(
  here("Datasets_response2", "Recto_DB.xlsx"))

metadata_selected <- recto_DB %>%
  select(codigo_BB, response, sexo, esquema2)

cytometry_dataset <- cytometry_full_long %>% 
  inner_join(metadata_selected, by = "codigo_BB") 

cytometry_dataset_wide <- cytometry_dataset %>% 
  arrange(Cells, moment, codigo_BB) %>% 
  select(-Num_cells) %>% 
  pivot_wider(names_from = c(Cells, moment), values_from = per)

##Changes Post_NAT - Basal ----

cytometry_changes <- cytometry_dataset %>%
  filter(moment != "Fin_RT") %>%
  select(-Num_cells) %>%
  pivot_wider(names_from = moment, values_from = per) %>%
  drop_na(Basal, Post_NAT) %>%
  relocate(Basal, .before = Post_NAT) %>%
  mutate(change = Post_NAT - Basal,                    #diferencia en puntos de %
         change_rel = ((Post_NAT - Basal)/Basal)*100,  #cambio relativo (%) respecto al basal
         log2_ratio = log2(Post_NAT/Basal)) %>%  #cambio proporcional simétrico (+1 = duplica, -1 = la mitad)
  arrange(Cells, codigo_BB)


writexl::write_xlsx(list("cytometry_dataset" = cytometry_dataset, "cytometry_dataset_wide" = cytometry_dataset_wide,
                         "cytometry_changes" = cytometry_changes),
                    here("Datasets_response2", "RECTO_cytometry.xlsx"))


#Correlations:TILs vs CIC----

##TILs: tumor infiltrating lymphocytes; CIC: circulating immune cells

recto_DB <- read_xlsx(
  here("Datasets_response2", "Recto_DB.xlsx"), col_names = TRUE)

recto_tils <- recto_DB %>% 
  select(codigo_BB, matches("cd|ISB|infil|ratio_CD4"))

citometry_wide <- read_xlsx(
  here("Datasets_response2", "RECTO_cytometry.xlsx"), sheet = "cytometry_dataset_wide", col_names = TRUE)

##Correlation matrix------
corr_matrix <- recto_tils %>% 
  left_join(cytometry_dataset_wide, by = "codigo_BB") %>% 
  drop_na(codigo_BB) %>% 
  column_to_rownames(var = "codigo_BB") %>% 
  select(where(is.numeric)) 

corr_matrix_basal <- corr_matrix %>% 
  select(!ends_with(c("RT", "NAT")))

corr_matrix_NAT <- corr_matrix %>% 
  select(!ends_with(c("RT", "Basal")))

##Lists correlations------

# lista_final_basal <-  tabla_correlaciones_basal %>% 
#   reframe(categorias = unique(c(Variable_1, Variable_2))) %>% 
#   pull(categorias) 


tils_lista <- recto_tils %>% 
  drop_na(codigo_BB) %>% 
  column_to_rownames(var = "codigo_BB") %>% 
  select(where(is.numeric)) %>% 
  colnames() 

CIC_basal <- citometry_wide %>% 
  drop_na(codigo_BB) %>% 
  select(!ends_with(c("RT", "NAT"))) %>% 
  column_to_rownames(var = "codigo_BB") %>% 
  select(where(is.numeric)) %>%
  colnames() 

CIC_NAT <- citometry_wide %>% 
  drop_na(codigo_BB) %>% 
  select(!ends_with(c("RT", "Basal"))) %>% 
  column_to_rownames(var = "codigo_BB") %>% 
  select(where(is.numeric)) %>%
  colnames() 

saveRDS(corr_matrix_basal, here("Datasets_response2", "corr_matrix_basal.rds"))

saveRDS(corr_matrix_NAT, here("Datasets_response2", "corr_matrix_NAT.rds"))

saveRDS(CIC_basal, here("Datasets_response2", "CIC_basal.rds"))

saveRDS(CIC_NAT, here("Datasets_response2", "CIC_NAT.rds"))

saveRDS(tils_lista, here("Datasets_response2", "tils_lista.rds"))





