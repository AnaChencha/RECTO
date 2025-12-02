#Ana Elsa Huerta
#Creation of cytometry datasets
#Date: 07/11/2025


#Install packages ----
#install.packages("tidyverse")
#install.packages("Rtools")
#install.packages("ggpubr")
#install.packages(c("readxl", "ggplot2"))
#install.packages("writexl")
#install.packages("rqdatatable")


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



#PANEL 1 ----
##Load excels, recode and unify ----

Panel1_desde07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-desde07112023.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD10-" ~ "CD10neg",
                          Name == "CD66b, CD116 subset" ~ "LDN",
                          Name == "CD66b+, CD116+ (LDN)" ~ "LDN",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "Q1: CD101- , CD62l+" ~ "CD101neg_CD62lpos",
                          Name == "Q1: CXCR2- , CXCR4+" ~ "CXCR2neg_CXCR4pos",
                          Name == "Q2: CD101+ , CD62l+" ~ "CD101pos_CD62lpos",
                          Name == "Q2: CXCR2+ , CXCR4+" ~ "CXCR2pos_CXCR4pos",
                          Name == "Q3: CD101+ , CD62l-" ~ "CD101pos_CD62lneg",
                          Name == "Q3: CXCR2+ , CXCR4-" ~ "CXCR2pos_CXCR4neg",
                          Name == "Q4: CD101- , CD62l-" ~ "CD101neg_CD62lneg",
                          Name == "Q4: CXCR2- , CXCR4-" ~ "CXCR2neg_CXCR4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          Name == "Viable Cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 


Panel1_desde08112024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-Desde08112024.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD10-" ~ "CD10neg",
                          #Name == "CD66b, CD116 subset" ~ "LDN",
                          Name == "CD66b+, CD116+" ~ "LDN",
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "Q1: CD101- , CD62l+" ~ "CD101neg_CD62lpos",
                          Name == "Q1: CXCR2- , CXCR4+" ~ "CXCR2neg_CXCR4pos",
                          Name == "CD101+, CD62L+" ~ "CD101pos_CD62lpos",
                          Name == "Q2: CXCR2+ , CXCR4+" ~ "CXCR2pos_CXCR4pos",
                          Name == "Q3: CD101+ , CD62l-" ~ "CD101pos_CD62lneg",
                          Name == "CXCR2+, CXCR4-" ~ "CXCR2pos_CXCR4neg",
                          Name == "Q4: CD101- , CD62l-" ~ "CD101neg_CD62lneg",
                          Name == "Q4: CXCR2- , CXCR4-" ~ "CXCR2neg_CXCR4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 


Panel1_desde23042024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-desde23042024.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD10-" ~ "CD10neg",
                          Name == "CD66b+, CD116+ (LDN)" ~ "LDN",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "Q1: CD101- , CD62L+" ~ "CD101neg_CD62lpos",
                          Name == "Q1: CXCR2- , CXCR4+" ~ "CXCR2neg_CXCR4pos",
                          Name == "Q2: CD101+ , CD62L+" ~ "CD101pos_CD62lpos",
                          Name == "Q2: CXCR2+ , CXCR4+" ~ "CXCR2pos_CXCR4pos",
                          Name == "Q3: CD101+ , CD62L-" ~ "CD101pos_CD62lneg",
                          Name == "Q3: CXCR2+ , CXCR4-" ~ "CXCR2pos_CXCR4neg",
                          Name == "Q4: CD101- , CD62L-" ~ "CD101neg_CD62lneg",
                          Name == "Q4: CXCR2- , CXCR4-" ~ "CXCR2neg_CXCR4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)




Panel1_desde29012025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-desde29012025.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD10-" ~ "CD10neg",
                          Name == " CD10+" ~ "CD10pos",
                          Name == "CD66b+, CD116+" ~ "LDN",
                          Name == "Cells" ~ "Lymphocytes",
                          #Name == "Q1: CD101- , CD62L+" ~ "CD101neg_CD62lpos", ##Preguntar si son las CD62L+
                          Name == "Q1: CXCR2- , CXCR4+" ~ "CXCR2neg_CXCR4pos",
                          #Name == "Q2: CD101+ , CD62L+" ~ "CD101pos_CD62lpos",
                          Name == "Q2: CXCR2+ , CXCR4+" ~ "CXCR2pos_CXCR4pos",
                          #Name == "Q3: CD101+ , CD62L-" ~ "CD101pos_CD62lneg", ##Preguntar si son las CD101+
                          Name == "Q3: CXCR2+ , CXCR4-" ~ "CXCR2pos_CXCR4neg",
                          #Name == "Q4: CD101- , CD62L-" ~ "CD101neg_CD62lneg",
                          Name == "Q4: CXCR2- , CXCR4-" ~ "CXCR2neg_CXCR4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)


Panel1_hasta07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-hasta07112023.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),, 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD10-" ~ "CD10neg",
                          Name == " CD10+" ~ "CD10pos",
                          Name == "CD66b+, CD116+ (LDN)" ~ "LDN",
                          Name == "Leukocytes" ~ "Lymphocytes",
                          Name == "Q1: CD101- , CD62L+ (Ageing-Mature+)" ~ "CD101neg_CD62lpos", 
                          Name == "Q1: CXCR2- , CXCR4+ (Aged)" ~ "CXCR2neg_CXCR4pos",
                          Name == "Q2: CD101+ , CD62L+ (Ageing+Mature+)" ~ "CD101pos_CD62lpos",
                          Name == "Q2: CXCR2+ , CXCR4+ (Inmature)" ~ "CXCR2pos_CXCR4pos",
                          Name == "Q3: CD101+ , CD62L- (Ageing+Mature-)" ~ "CD101pos_CD62lneg", 
                          Name == "Q3: CXCR2+ , CXCR4- (Activated-Maduros)" ~ "CXCR2pos_CXCR4neg",
                          Name == "Q4: CD101- , CD62L- (Ageing-Mature-)" ~ "CD101neg_CD62lneg",
                          Name == "Q4: CXCR2- , CXCR4- (duda-MDSC?)" ~ "CXCR2neg_CXCR4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable Cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)


Panel1_Desde_26062025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-Desde 26062025.xls",
                                 col_names = TRUE) %>% 
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>% 
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>% 
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>% 
  mutate(Name = case_when(Name == "CD10-" ~ "CD10neg",
                          Name == " CD10+" ~ "CD10pos",
                          Name == "CD66b+, CD116+" ~ "LDN",
                          Name == "Cells" ~ "Lymphocytes",
                          #Name == "Q1: CD101- , CD62L+ (Ageing-Mature+)" ~ "CD101neg_CD62lpos", #En este panel hay CD62L+
                          Name == "Q1: CXCR2- , CXCR4+" ~ "CXCR2neg_CXCR4pos",
                          #Name == "Q2: CD101+ , CD62L+ (Ageing+Mature+)" ~ "CD101pos_CD62lpos", #En este panel hay un CD101+
                          Name == "Q2: CXCR2+ , CXCR4+" ~ "CXCR2pos_CXCR4pos",
                          Name == "Q3: CXCR2+ , CXCR4-" ~ "CXCR2pos_CXCR4neg", 
                          Name == "CXCR2+, CXCR4-" ~ "CXCR2pos_CXCR4neg",
                          #Name == "Q4: CD101- , CD62L- (Ageing-Mature-)" ~ "CD101neg_CD62lneg",
                          Name == "Q4: CXCR2- , CXCR4-" ~ "CXCR2neg_CXCR4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable Cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)
  



##Join excels ----
Panel1_citometria <- natural_join(Panel1_hasta07112023, Panel1_desde29012025,
                                  by = "codigo_BB", jointype = "FULL")
Panel1_citometria <- natural_join(Panel1_citometria, Panel1_desde23042024,
                                  by = "codigo_BB", jointype = "FULL")
Panel1_citometria <- natural_join(Panel1_citometria, Panel1_desde08112024,
                                  by = "codigo_BB", jointype = "FULL")
Panel1_citometria <- natural_join(Panel1_citometria, Panel1_desde07112023,
                                  by = "codigo_BB", jointype = "FULL")
Panel1_citometria <- natural_join(Panel1_citometria, Panel1_Desde_26062025,
                                  by = "codigo_BB", jointype = "FULL")


View(Panel1_citometria)
##Percentajes ----
Panel1_join <- Panel1_citometria %>%
  mutate(LDN_Basal_p = (LDN_Basal/viable_cells_Basal)*100,
         LDN_FinRT_p = (LDN_FinRT/viable_cells_FinRT)*100,
         LDN_Fin_neo_p = (LDN_Fin_neo/viable_cells_Fin_neo)*100) %>%
  select(codigo_BB, LDN_Basal_p, LDN_FinRT_p, LDN_Fin_neo_p)

View(Panel1_join)


#PANEL 2 ----
##Load excels, recode and unify ----



Panel2_desde07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-desde07112023.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         Statistic = replace_na(Statistic, 100), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P2_CD3",
                          Name == "FOxP3+" ~ "FOXP3",
                          Name == "KLRG1+, CD28- (senescent)" ~ "KLRG1pos_CD28neg",
                          Name == "KLRG1-, CD28+ (activation)" ~ "KLRG1neg_CD28pos",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "Q1: CD8- , CD4+" ~ "P2_CD8neg_CD4pos",
                          Name == "Q2: CD8+ , CD4+" ~ "P2_CD8pos_CD4pos",
                          Name == "Q3: CD8+ , CD4-" ~ "P2_CD8pos_CD4neg",
                          Name == "Q4: CD8- , CD4-" ~ "P2_CD8neg_CD4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viability" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 


file.choose()

Panel2_desde08112024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-Desde08112024.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P2_CD3",
                          Name == "FOXP3+" ~ "FOXP3",
                          Name == "KLRG1+, CD28-" ~ "KLRG1pos_CD28neg",
                          Name == "KLRG1-, CD28+" ~ "KLRG1neg_CD28pos",
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "CD8-, CD4+" ~ "P2_CD8neg_CD4pos",
                          #Name == "Q2: CD8+ , CD4+" ~ "P2_CD8pos_CD4pos",
                          Name == "CD8+, CD4-" ~ "P2_CD8pos_CD4neg",
                          Name == "Q4: CD8- , CD4-" ~ "P2_CD8neg_CD4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel2_desde23042024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-desde23042024.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P2_CD3",
                          Name == "FOXP3+" ~ "FOXP3",
                          Name == "KLRG1+, CD28-" ~ "KLRG1pos_CD28neg",
                          Name == "KLRG1-, CD28+" ~ "KLRG1neg_CD28pos",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "Q1: CD8- , CD4+" ~ "P2_CD8neg_CD4pos",
                          Name == "Q2: CD8+ , CD4+" ~ "P2_CD8pos_CD4pos",
                          Name == "Q3: CD8+ , CD4-" ~ "P2_CD8pos_CD4neg",
                          Name == "Q4: CD8- , CD4-" ~ "P2_CD8neg_CD4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel2_desde29012025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-desde29012025-INTRA.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"),
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P2_CD3",
                          Name == "FOXP3+" ~ "FOXP3",
                          Name == "KLRG1+, CD28-" ~ "KLRG1pos_CD28neg",
                          Name == "KLRG1-, CD28+" ~ "KLRG1neg_CD28pos",
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "Q1: CD8- , CD4+" ~ "P2_CD8neg_CD4pos",
                          Name == "Q2: CD8+ , CD4+" ~ "P2_CD8pos_CD4pos",
                          Name == "Q3: CD8+ , CD4-" ~ "P2_CD8pos_CD4neg",
                          Name == "Q4: CD8- , CD4-" ~ "P2_CD8neg_CD4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



Panel2_hasta07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-hasta07112023.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"),
         codigo_BB = str_replace_all(codigo_BB, "l_", "l"), codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P2_CD3",
                          Name == "FOXP3+" ~ "FOXP3",
                          Name == "FoxP3+" ~ "FOXP3",
                          Name == "KLRG1+, CD28- (senescence)" ~ "KLRG1pos_CD28neg",
                          Name == "KLRG1-, CD28+ (activation)" ~ "KLRG1neg_CD28pos",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "Q1: CD8- , CD4+" ~ "P2_CD8neg_CD4pos",
                          Name == "Q1: CD8- , CD4+ (CD4+, Th)" ~ "P2_CD8neg_CD4pos",
                          Name == "Q2: CD8+ , CD4+" ~ "P2_CD8pos_CD4pos",
                          Name == "Q3: CD8+ , CD4-" ~ "P2_CD8pos_CD4neg",
                          Name == "Q3: CD8+ , CD4- (CD8+, Tc)" ~ "P2_CD8pos_CD4neg",
                          Name == "Q4: CD8- , CD4-" ~ "P2_CD8neg_CD4neg",
                          Name == "Q4: CD8- , CD4- (Double neg)" ~ "P2_CD8neg_CD4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viability" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            moment == "FinalRT" ~ "FinRT",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



Panel2_desde26062025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel 2-desde 26062025.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"),
         codigo_BB = str_replace_all(codigo_BB, "l_", "l"), codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>% 
  mutate(Name = case_when(Name == "CD3+" ~ "P2_CD3",
                          Name == "FOXP3+" ~ "FOXP3",
                          Name == "FoxP3+" ~ "FOXP3",
                          Name == "KLRG1+, CD28-" ~ "KLRG1pos_CD28neg",
                          Name == "KLRG1-, CD28+" ~ "KLRG1neg_CD28pos",
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "Q1: CD8- , CD4+" ~ "P2_CD8neg_CD4pos",
                          #Name == "Q1: CD8- , CD4+ (CD4+, Th)" ~ "P2_CD8neg_CD4pos",
                          Name == "Q2: CD8+ , CD4+" ~ "P2_CD8pos_CD4pos",
                          Name == "Q3: CD8+ , CD4-" ~ "P2_CD8pos_CD4neg",
                          #Name == "Q3: CD8+ , CD4- (CD8+, Tc)" ~ "P2_CD8pos_CD4neg",
                          Name == "Q4: CD8- , CD4-" ~ "P2_CD8neg_CD4neg",
                          #Name == "Q4: CD8- , CD4- (Double neg)" ~ "P2_CD8neg_CD4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            moment == "FinalRT" ~ "FinRT",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)


Panel2_desde26062025 %>% 
  count(moment)

View(Panel2_desde26062025)

##Join excels ----
Panel2_citometria <- natural_join(Panel2_hasta07112023, Panel2_desde29012025,
                                  by = "codigo_BB", jointype = "FULL")
Panel2_citometria <- natural_join(Panel2_citometria, Panel2_desde23042024,
                                  by = "codigo_BB", jointype = "FULL")
Panel2_citometria <- natural_join(Panel2_citometria, Panel2_desde08112024,
                                  by = "codigo_BB", jointype = "FULL")
Panel2_citometria <- natural_join(Panel2_citometria, Panel2_desde07112023,
                                  by = "codigo_BB", jointype = "FULL")
Panel2_citometria <- natural_join(Panel2_citometria, Panel2_desde26062025,
                                  by = "codigo_BB", jointype = "FULL")


##Percentajes ----
Panel2_join <- Panel2_citometria %>%
  mutate(FOXP3_Basal_p = (FOXP3_Basal/viable_cells_Basal)*100,
         FOXP3_Fin_neo_p = (FOXP3_Fin_neo/viable_cells_Fin_neo)*100,
         FOXP3_FinRT_p = (FOXP3_FinRT/viable_cells_FinRT)*100,
         KLRG1neg_CD28pos_Basal_p = (KLRG1neg_CD28pos_Basal/viable_cells_Basal)*100,
         KLRG1neg_CD28pos_Fin_neo_p = (KLRG1neg_CD28pos_Fin_neo/viable_cells_Fin_neo)*100,
         KLRG1neg_CD28pos_FinRT_p = (KLRG1neg_CD28pos_FinRT/viable_cells_FinRT)*100,
         KLRG1pos_CD28neg_Basal_p = (KLRG1pos_CD28neg_Basal/viable_cells_Basal)*100,
         KLRG1pos_CD28neg_Fin_neo_p = (KLRG1pos_CD28neg_Fin_neo/viable_cells_Fin_neo)*100,
         KLRG1pos_CD28neg_FinRT_p =(KLRG1pos_CD28neg_FinRT/viable_cells_FinRT)*100,
         P2_CD3_Basal_p = (P2_CD3_Basal/viable_cells_Basal)*100,
         P2_CD3_Fin_neo_p = (P2_CD3_Fin_neo/viable_cells_Fin_neo)*100,
         P2_CD3_FinRT_p = (P2_CD3_Basal/viable_cells_FinRT)*100,
         P2_CD8neg_CD4neg_Basal_p = (P2_CD8neg_CD4neg_Basal/viable_cells_Basal)*100,
         P2_CD8neg_CD4neg_Fin_neo_p = (P2_CD8neg_CD4neg_Fin_neo/viable_cells_Fin_neo)*100,
         P2_CD8neg_CD4neg_FinRT_p = (P2_CD8neg_CD4neg_FinRT/viable_cells_FinRT)*100,
         P2_CD8neg_CD4pos_Basal_p = (P2_CD8neg_CD4pos_Basal/viable_cells_Basal)*100,
         P2_CD8neg_CD4pos_Fin_neo_p = (P2_CD8neg_CD4pos_Fin_neo/viable_cells_Fin_neo)*100,
         P2_CD8neg_CD4pos_FinRT_p = (P2_CD8neg_CD4pos_FinRT/viable_cells_FinRT)*100,
         P2_CD8pos_CD4pos_Basal_p = (P2_CD8neg_CD4pos_Basal/viable_cells_Basal)*100,
         P2_CD8pos_CD4pos_Fin_neo_p = (P2_CD8neg_CD4pos_Fin_neo/viable_cells_Fin_neo)*100,
         P2_CD8pos_CD4pos_FinRT_p = (P2_CD8neg_CD4pos_FinRT/viable_cells_FinRT)*100,
         P2_CD8pos_CD4neg_Basal_p = (P2_CD8pos_CD4neg_Basal/viable_cells_Basal)*100,
         P2_CD8pos_CD4neg_Fin_neo_p = (P2_CD8pos_CD4neg_Fin_neo/viable_cells_Fin_neo)*100,
         P2_CD8pos_CD4neg_FinRT_p = (P2_CD8pos_CD4neg_FinRT/viable_cells_FinRT)*100) %>%
  select(codigo_BB, FOXP3_Basal_p, FOXP3_Fin_neo_p, FOXP3_FinRT_p, FOXP3_Basal_p,
         KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p, KLRG1neg_CD28pos_FinRT_p,
         KLRG1pos_CD28neg_Basal_p, KLRG1pos_CD28neg_Fin_neo_p, KLRG1pos_CD28neg_FinRT_p,
         P2_CD3_Basal_p, P2_CD3_Fin_neo_p, P2_CD3_FinRT_p,
         P2_CD8neg_CD4neg_Basal_p, P2_CD8neg_CD4neg_Fin_neo_p, P2_CD8neg_CD4neg_FinRT_p,
         P2_CD8neg_CD4pos_Basal_p,  P2_CD8neg_CD4pos_Fin_neo_p, P2_CD8neg_CD4pos_FinRT_p,
         P2_CD8pos_CD4pos_Basal_p, P2_CD8pos_CD4pos_Fin_neo_p, P2_CD8pos_CD4pos_FinRT_p,
         P2_CD8pos_CD4neg_Basal_p, P2_CD8pos_CD4neg_Fin_neo_p, P2_CD8pos_CD4neg_FinRT_p)



#PANEL 3 ----
##Load excels, recode and unify ----


Panel3_desde07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-desde07112023.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD11b+" ~ "CD11pos",
                          Name == "CD14-, CD66b-" ~ "CD66neg_CD14neg",
                          Name == "CD14-, CD66b+" ~ "CD66bpos_CD14neg",
                          Name == "CD14+, CD66b-" ~ "CD66bneg_CD14pos",
                          Name == "CD14-, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD14-, CD66b+, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD14+, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          Name == "CD45+" ~ "P3_CD45",
                          Name == "CD66b-, CD14-" ~ "CD66neg_CD14neg",
                          Name == "CD66b-, CD14+" ~ "CD66bneg_CD14pos",
                          Name == "CD66b+, CD14-" ~ "CD66bpos_CD14neg",
                          Name == "CD66b-, CD14-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD66b-, CD14+, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          Name == "CD66b+, CD14-, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD33+, HLADR-" ~ "CD33pos_HLADRneg",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "PDL1+" ~ "PDL1pos",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)


Panel3_Desde08112024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-Desde08112024.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD11b+" ~ "CD11pos",
                          #Name == "CD14-, CD66b-" ~ "CD66neg_CD14neg",
                          #Name == "CD14-, CD66b+" ~ "CD66bpos_CD14neg",
                          #Name == "CD14+, CD66b-" ~ "CD66bneg_CD14pos",
                          #Name == "CD14-, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          #Name == "CD14-, CD66b+, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          #Name == "CD14+, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          Name == "CD45+" ~ "P3_CD45",
                          Name == "CD66b-, CD14-" ~ "CD66neg_CD14neg",
                          Name == "CD66b-, CD14+" ~ "CD66bneg_CD14pos",
                          Name == "CD66b+, CD14-" ~ "CD66bpos_CD14neg",
                          #Name == "CD66b-, CD14-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          #Name == "CD66b-, CD14+, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          #Name == "CD66b+, CD14-, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD33+, HLADR-" ~ "CD33pos_HLADRneg",
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "PDL1+" ~ "PDL1pos",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  filter(Name != "CD33pos_HLADRneg") %>% 
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)


Panel3_desde23042024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-desde23042024.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD11b+" ~ "CD11pos",
                          Name == "CD14-, CD66b-" ~ "CD66neg_CD14neg",
                          Name == "CD14-, CD66b+" ~ "CD66bpos_CD14neg",
                          Name == "CD14+, CD66b-" ~ "CD66bneg_CD14pos",
                          Name == "CD14-, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD14-, CD66b+, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD14+, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          Name == "CD45+" ~ "P3_CD45",
                          Name == "CD66b-, CD14-" ~ "CD66neg_CD14neg",
                          Name == "CD66b-, CD14+" ~ "CD66bneg_CD14pos",
                          Name == "CD66b+, CD14-" ~ "CD66bpos_CD14neg",
                          #Name == "CD66b-, CD14-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          #Name == "CD66b-, CD14+, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          #Name == "CD66b+, CD14-, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "PDL1+" ~ "PDL1pos",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



Panel3_desde29012025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-desde29012025.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB = str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD11b+" ~ "CD11pos",
                          #Name == "CD14-, CD66b-" ~ "CD66neg_CD14neg",
                          #Name == "CD14-, CD66b+" ~ "CD66bpos_CD14neg",
                          #Name == "CD14+, CD66b-" ~ "CD66bneg_CD14pos",
                          #Name == "CD14-, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          #Name == "CD14-, CD66b+, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          #Name == "CD14+, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          Name == "CD45+" ~ "P3_CD45",
                          Name == "CD66b-, CD14-" ~ "CD66neg_CD14neg",
                          Name == "CD66b-, CD14+" ~ "CD66bneg_CD14pos",
                          Name == "CD66b+, CD14-" ~ "CD66bpos_CD14neg",
                          #Name == "CD66b-, CD14-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          #Name == "CD66b-, CD14+, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          #Name == "CD66b+, CD14-, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "PDL1+" ~ "PDL1pos",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  filter(Name != "CD33+, HLADR-") %>% 
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



Panel3_hasta07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-hasta07112023.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD11b+" ~ "CD11pos",
                          Name == "CD14-, CD66b-" ~ "CD66neg_CD14neg",
                          Name == "CD14-, CD66b+" ~ "CD66bpos_CD14neg",
                          Name == "CD14+, CD66b-" ~ "CD66bneg_CD14pos",
                          Name == "CD14-, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD14-, CD66b+, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD14+, CD66b-, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          Name == "CD45+" ~ "P3_CD45",
                          Name == "CD66b-, CD14-" ~ "CD66neg_CD14neg",
                          Name == "CD66b-, CD14+" ~ "CD66bneg_CD14pos",
                          Name == "CD66b+, CD14-" ~ "CD66bpos_CD14neg",
                          Name == "CD66b-, CD14-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          Name == "CD66b-, CD14+, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          Name == "CD66b+, CD14-, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "PDL1+" ~ "PDL1pos",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



Panel3_desde26062025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel 3 desde 26062025.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>% 
  mutate(Name = case_when(Name == "CD11b+" ~ "CD11pos",
                          Name == "CD45+" ~ "P3_CD45",
                          Name == "CD66b-, CD14-" ~ "CD66neg_CD14neg",
                          Name == "CD66b-, CD14+" ~ "CD66bneg_CD14pos",
                          Name == "CD66b+, CD14-" ~ "CD66bpos_CD14neg",
                          #Name == "CD66b-, CD14-, CD33+, HLADR-" ~ "CD66bneg_CD14neg_CD33pos_HLADRneg", 
                          #Name == "CD66b-, CD14+, CD33+, HLADR-" ~ "CD66bneg_CD14pos_CD33pos_HLADRneg", 
                          #Name == "CD66b+, CD14-, CD33+, HLADR-" ~ "CD66bpos_CD14neg_CD33pos_HLADRneg", 
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "PDL1+" ~ "PDL1pos",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  filter(Name != "CD33+, HLADR-") %>% 
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



##Join excels ----
Panel3_citometria <- natural_join(Panel3_hasta07112023, Panel3_desde29012025,
                                  by = "codigo_BB", jointype = "FULL")
Panel3_citometria <- natural_join(Panel3_citometria, Panel3_desde23042024,
                                  by = "codigo_BB", jointype = "FULL")
Panel3_citometria <- natural_join(Panel3_citometria, Panel3_Desde08112024,
                                  by = "codigo_BB", jointype = "FULL")
Panel3_citometria <- natural_join(Panel3_citometria, Panel3_desde07112023,
                                  by = "codigo_BB", jointype = "FULL")
Panel3_citometria <- natural_join(Panel3_citometria, Panel3_desde26062025,
                                  by = "codigo_BB", jointype = "FULL")


##Percentajes ----
Panel3_join <- Panel3_citometria %>%
  mutate(CD11pos_Basal_p = (CD11pos_Basal/viable_cells_Basal)*100,
         CD11pos_FinRT_p = (CD11pos_FinRT/viable_cells_FinRT)*100,
         CD11pos_Fin_neo_p = (CD11pos_Fin_neo/viable_cells_Fin_neo)*100,
         PDL1pos_Basal_p = (PDL1pos_Basal/viable_cells_Basal)*100,
         PDL1pos_FinRT_p = (PDL1pos_FinRT/viable_cells_FinRT)*100,
         PDL1pos_Fin_neo_p = (PDL1pos_Fin_neo/total_cells_Fin_neo)*100, 
         CD66bneg_CD14pos_Basal_p = (CD66bneg_CD14pos_Basal/viable_cells_Basal)*100, 
         CD66bneg_CD14pos_FinRT_p = (CD66bneg_CD14pos_FinRT/viable_cells_FinRT)*100, 
         CD66bneg_CD14pos_Fin_neo_p = (CD66bneg_CD14pos_Fin_neo/viable_cells_Fin_neo)*100,
         CD66bpos_CD14neg_Basal_p = (CD66bpos_CD14neg_Basal/viable_cells_Basal)*100, 
         CD66bpos_CD14neg_FinRT_p = (CD66bpos_CD14neg_FinRT/viable_cells_FinRT)*100, 
         CD66bpos_CD14neg_Fin_neo_p = (CD66bpos_CD14neg_Fin_neo/viable_cells_Fin_neo)*100,
         CD66neg_CD14neg_Basal_p = (CD66neg_CD14neg_Basal/viable_cells_Basal)*100, 
         CD66neg_CD14neg_FinRT_p = (CD66neg_CD14neg_FinRT/viable_cells_FinRT)*100, 
         CD66neg_CD14neg_Fin_neo_p = (CD66neg_CD14neg_Fin_neo/viable_cells_Fin_neo)*100) %>%
  select(codigo_BB, CD11pos_Basal_p, CD11pos_FinRT_p, CD11pos_Fin_neo_p,
         PDL1pos_Basal_p, PDL1pos_FinRT_p, PDL1pos_Fin_neo_p, 
         CD66bneg_CD14pos_Basal_p,  CD66bneg_CD14pos_FinRT_p, CD66bneg_CD14pos_Fin_neo_p,
         CD66bpos_CD14neg_Basal_p, CD66bpos_CD14neg_FinRT_p, CD66bpos_CD14neg_Fin_neo_p,
         CD66neg_CD14neg_Basal_p, CD66neg_CD14neg_FinRT_p, CD66neg_CD14neg_Fin_neo_p)


#PANEL 4 ----
##Load excels, recode and unify ----



Panel4_desde08112024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-Desde08112024.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P4_CD3",
                          Name == "CD4+" ~ "P4_CD8neg_CD4pos",
                          Name == "CD8+" ~ "P4_CD8pos_CD4neg",
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "FceRIa+" ~ "FceRIa",
                          Name == "CD4+PD1+" ~ "CD4pos_PD1pos",
                          Name == "PD1+" ~ "CD8pos_PD1pos",
                          Name == "TCRgd+" ~ "TCRgd",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel4_desde23032024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-desde23032024.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P4_CD3",
                          Name == "CD45+" ~ "P4_CD45",
                          Name == "Q1: CD8- , CD4+" ~ "P4_CD8neg_CD4pos",
                          Name == "Q2: CD8+ , CD4+" ~ "P4_CD8pos_CD4pos",
                          Name == "Q3: CD8+ , CD4-" ~ "P4_CD8pos_CD4neg",
                          Name == "Q4: CD8- , CD4-" ~ "P4_CD8neg_CD4neg",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "FceRIa+" ~ "FceRIa",
                          Name == "CD4+PD1+" ~ "CD4pos_PD1pos",
                          Name == "PD1+" ~ "CD8pos_PD1pos",
                          Name == "TCRgd+" ~ "TCRgd",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQRT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel4_desde29012025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-desde29012025.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P4_CD3",
                          Name == "CD4+" ~ "P4_CD8neg_CD4pos",
                          Name == "CD8+" ~ "P4_CD8pos_CD4neg",
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "FceRIa+" ~ "FceRIa",
                          Name == "CD4+PD1+" ~ "CD4pos_PD1pos",
                          Name == "PD1+" ~ "CD8pos_PD1pos",
                          Name == "TCRgd+" ~ "TCRgd",
                          Name == "TCRyg+" ~ "TCRgd",
                          Name == "Q1: CD8- , CD4+" ~ "P4_CD8neg_CD4pos",
                          Name == "Q2: CD8+ , CD4+" ~ "P4_CD8pos_CD4pos",
                          Name == "Q3: CD8+ , CD4-" ~ "P4_CD8pos_CD4neg",
                          Name == "Q4: CD8- , CD4-" ~ "P4_CD8neg_CD4neg",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQRT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "FnQTRT" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 




Panel4_hasta07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-hasta07112023.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Final_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P4_CD3",
                          Name == "CD45+" ~ "P4_CD45",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "FceRIa+" ~ "FceRIa",
                          Name == "Q5: CD8- , CD4+" ~ "P4_CD8neg_CD4pos",
                          Name == "Q7: CD8+ , CD4-" ~ "P4_CD8pos_CD4neg",
                          Name == "Q6: CD8+ , CD4+" ~ "P4_CD8pos_CD4pos",
                          Name == "Q8: CD8- , CD4-" ~ "P4_CD8neg_CD4neg",
                          Name == "CD4+PD1+" ~ "CD4pos_PD1pos",
                          Name == "CD8+PD1+" ~ "CD8pos_PD1pos",
                          Name == "TCRgd+" ~ "TCRgd",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQRT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel4_desde07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-desde07112023.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>%
  mutate(Name = case_when(Name == "CD3+" ~ "P4_CD3",
                          Name == "CD45+" ~ "P4_CD45",
                          Name == "Lymphocytes" ~ "Lymphocytes",
                          Name == "FceRIa+" ~ "FceRIa",
                          Name == "Q1: CD8- , CD4+" ~ "P4_CD8neg_CD4pos",
                          Name == "Q3: CD8+ , CD4-" ~ "P4_CD8pos_CD4neg",
                          Name == "Q2: CD8+ , CD4+" ~ "P4_CD8pos_CD4pos",
                          Name == "Q4: CD8- , CD4-" ~ "P4_CD8neg_CD4neg",
                          Name == "PD1+" ~ "CD4pos_PD1pos",
                          Name == "PD1+, CD8+" ~ "CD8pos_PD1pos",
                          Name == "TCRgd+" ~ "TCRgd",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQRT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel4_Desde26062025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel 4 Desde26062025.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  select(-Statistic) %>% 
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"), 
         moment = str_replace_all(moment, "f", "F")) %>%
  mutate_at(c("codigo_BB", "moment", "Name"), as.factor) %>% 
  mutate(Name = case_when(Name == "CD3+" ~ "P4_CD3",
                          Name == "CD45+" ~ "P4_CD45",
                          Name == "Cells" ~ "Lymphocytes",
                          Name == "FceRIa+" ~ "FceRIa",
                          Name == "CD4+" ~ "P4_CD8neg_CD4pos",
                          Name == "CD8+" ~ "P4_CD8pos_CD4neg",
                          Name == "CD4+PD1+" ~ "CD4pos_PD1pos",
                          Name == "PD1+" ~ "CD8pos_PD1pos",
                          Name == "TCRgd+" ~ "TCRgd",
                          Name == "Single Cells" ~ "single_cells",
                          Name == "Viable cells" ~ "viable_cells",
                          TRUE ~ Name),
         moment = case_when(moment == "FinQTRT" ~ "Fin_neo",
                            moment == "FinRTQT" ~ "Fin_neo",
                            moment == "FinQRT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 
  

  


##Join excels ----
Panel4_citometria <- natural_join(Panel4_desde08112024, Panel4_desde23032024,
                                  by = "codigo_BB", jointype = "FULL")
Panel4_citometria <- natural_join(Panel4_citometria, Panel4_desde29012025,
                                  by = "codigo_BB", jointype = "FULL")
Panel4_citometria <- natural_join(Panel4_citometria, Panel4_hasta07112023,
                                  by = "codigo_BB", jointype = "FULL")
Panel4_citometria <- natural_join(Panel4_citometria, Panel4_desde07112023,
                                  by = "codigo_BB", jointype = "FULL")
Panel4_citometria <- natural_join(Panel4_citometria, Panel4_Desde26062025,
                                  by = "codigo_BB", jointype = "FULL")


##Percentajes ----
Panel4_join <- Panel4_citometria %>%
  mutate(CD4pos_PD1pos_Basal_p = (CD4pos_PD1pos_Basal/viable_cells_Basal)*100,
         CD4pos_PD1pos_FinRT_p = (CD4pos_PD1pos_FinRT/viable_cells_FinRT)*100,
         CD4pos_PD1pos_Fin_neo_p = (CD4pos_PD1pos_Fin_neo/viable_cells_Fin_neo)*100,
         CD8pos_PD1pos_Basal_p = (CD8pos_PD1pos_Basal/viable_cells_Basal)*100,
         CD8pos_PD1pos_FinRT_p = (CD8pos_PD1pos_FinRT/viable_cells_FinRT)*100,
         CD8pos_PD1pos_Fin_neo_p = (CD8pos_PD1pos_Fin_neo/viable_cells_Fin_neo)*100,
         FceRIa_Basal_p = (FceRIa_Basal/viable_cells_Basal)*100,
         FceRIa_FinRT_p = (FceRIa_FinRT/viable_cells_FinRT)*100,
         FceRIa_Fin_neo_p = (FceRIa_Fin_neo/viable_cells_Fin_neo)*100,
         TCRgd_Basal_p = (TCRgd_Basal/viable_cells_Basal)*100,
         TCRgd_FinRT_p = (TCRgd_FinRT/viable_cells_FinRT)*100,
         TCRgd_Fin_neo_p = (TCRgd_Fin_neo/viable_cells_Fin_neo)*100) %>%
  select(codigo_BB, CD4pos_PD1pos_Basal_p, CD4pos_PD1pos_FinRT_p, CD4pos_PD1pos_Fin_neo_p,
         CD8pos_PD1pos_Basal_p, CD8pos_PD1pos_FinRT_p, CD8pos_PD1pos_Fin_neo_p,
         FceRIa_Basal_p, FceRIa_FinRT_p, FceRIa_Fin_neo_p,
         TCRgd_Basal_p, TCRgd_FinRT_p, TCRgd_Fin_neo_p)


#FULL CYTOMETRY ----
cytometry_full <- Panel1_join %>%
  full_join(Panel2_join, by= "codigo_BB") %>%
  full_join(Panel3_join, by= "codigo_BB") %>%
  full_join(Panel4_join, by = "codigo_BB")


##Add clinical data ----


metadata <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Recto_analisis.xlsx", sheet = "recto_DB",
                            col_names = TRUE)

metadata_selected <- metadata %>%
  select(codigo_BB, mandard, sexo, esquema)


cytometry_selected <- cytometry_full %>% 
  inner_join(metadata_selected, by = "codigo_BB") %>% 
  select(-c("P2_CD8neg_CD4neg_Basal_p", "P2_CD8neg_CD4neg_Fin_neo_p", "P2_CD8neg_CD4neg_FinRT_p",
            "P2_CD8pos_CD4pos_Basal_p", "P2_CD8pos_CD4pos_Fin_neo_p", "P2_CD8neg_CD4neg_FinRT_p",
            "P2_CD8pos_CD4pos_FinRT_p"))

cytometry_long <- cytometry_selected %>% 
  pivot_longer(cols = -c("codigo_BB", "mandard","sexo", "esquema"), names_to = "Marker", values_to = "Percentage") %>% 
  mutate(moment = Marker) %>% 
  mutate(Marker = str_replace_all(Marker, "_Basal_p", ""),
         Marker = str_replace_all(Marker, "_Fin_neo_p", ""),
         Marker = str_replace_all(Marker, "_FinRT_p", ""),
         moment = str_replace_all(moment, "_", ""),
         moment = str_replace_all(moment, "B", "_B"),
         moment = str_replace_all(moment, "Fin", "_Fin")) %>% 
  separate(moment, into = c("Marker2", "moment", sep = "_")) %>% 
  mutate(moment = str_replace_all(moment, "p$", "")) %>% 
  select(-c("Marker2", "_")) %>% 
  mutate(moment = factor(moment, levels = c("Basal", "FinRT", "Finneo"), labels = c("Basal", "FinRT", "Fin_NAT")))

cytometry_wide <- cytometry_long  %>% 
  pivot_wider(names_from = Marker, values_from = Percentage)

cytometry_wide %>% 
  count(moment, mandard)

View(cytometry_wide)
setwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Datasets")
writexl::write_xlsx(list("cytometry_full" = cytometry_full, "cytometry_selected" = cytometry_selected,
                         "cytometry_long" = cytometry_long, "cytometry_wide" = cytometry_wide),
                    "citometria_analisis.xlsx")


#GRAPHS--------

citometria <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\citometria_analisis.xlsx",
                        sheet = "cytometry_selected", col_names = TRUE)

cytometry_long <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\citometria_analisis.xlsx",
                            sheet = "cytometry_long", col_names = TRUE)

cytometry_wide <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\citometria_analisis.xlsx",
                            sheet = "cytometry_wide", col_names = TRUE)


cytometry_long %>% 
  count(moment)
str(cytometry_long)

my_comparisons <- list(c("Bad response", "Good response"))
my_comparisons_moment <- list(c("Basal", "Post-NAT"))

cytometry_long %>%
  filter(Marker == "PDL1pos") %>% 
  filter(moment != "FinRT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "Post-NAT"))) %>% 
  ggboxplot(x= "moment", y= "Percentage", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "%PDL1+ \n(from single viable cells)")+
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

cytometry_long %>%
  filter(Marker == "KLRG1neg_CD28pos") %>% 
  filter(moment != "FinRT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "Post-NAT"))) %>% 
  ggboxplot(x= "moment", y= "Percentage", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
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
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry_long %>%
  filter(Marker == "KLRG1pos_CD28neg") %>% 
  filter(moment != "FinRT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "Post-NAT"))) %>% 
  ggboxplot(x= "moment", y= "Percentage", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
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
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry_long %>%
  filter(Marker == "P2_CD8neg_CD4pos") %>% 
  filter(moment != "FinRT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "Post-NAT"))) %>% 
  ggboxplot(x= "moment", y= "Percentage", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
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
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry_long %>%
  filter(Marker == "P2_CD8pos_CD4neg") %>% 
  filter(moment != "FinRT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "Post-NAT"))) %>% 
  ggboxplot(x= "moment", y= "Percentage", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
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
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry_long %>%
  filter(Marker == "CD8pos_PD1pos") %>% 
  filter(moment != "FinRT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "Post-NAT"))) %>% 
  ggboxplot(x= "moment", y= "Percentage", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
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
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())


cytometry_long %>%
  filter(Marker == "CD8pos_PD1pos") %>% 
  filter(moment != "FinRT") %>% 
  drop_na(mandard) %>% 
  mutate(moment = factor(moment, labels = c("Basal", "Post-NAT"))) %>% 
  ggboxplot(x= "moment", y= "Percentage", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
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
        legend.position = "none", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())


