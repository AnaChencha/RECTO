#TFM NORA
#Cytometry data analysis
#Patients included: mandard + microbiota (total=28)
#Responders (mandard I-II) vs Non-Responders (mandard III-V)
#Date: 29/04/2025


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
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         Statistic = replace_na(Statistic, 100), 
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 


Panel1_desde08112024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-Desde08112024.xls",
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 


Panel1_desde23042024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-desde23042024.xls",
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)




Panel1_desde29012025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-desde29012025.xls",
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)




Panel1_hasta07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel1\\Analisis\\Panel1-hasta07112023.xls",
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
  select(-Statistic) %>%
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

View(Panel1_citometria)
##Percentajes ----
Panel1_join <- Panel1_citometria %>%
  mutate(LDN_Basal_p = (LDN_Basal/viable_cells_Basal)*100,
         LDN_FinRT_p = (LDN_FinRT/viable_cells_FinRT)*100,
         LDN_Fin_neo_p = (LDN_Fin_neo/viable_cells_Fin_neo)*100) %>%
  select(codigo_BB, LDN_Basal_p, LDN_FinRT_p, LDN_Fin_neo_p)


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




Panel2_desde08112024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-Desde08112024.xls",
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel2_desde23042024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-desde23042024.xls",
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel2_desde29012025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-desde29012025-INTRA.xls",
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)




Panel2_hasta07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel2\\Análisis\\Panel2-hasta07112023.xls",
                                 col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB =str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"),
         codigo_BB = str_replace_all(codigo_BB, "l_", "l"), codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         Statistic = replace_na(Statistic, 100), 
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)


##Join excels ----
Panel2_citometria <- natural_join(Panel2_hasta07112023, Panel2_desde29012025,
                                  by = "codigo_BB", jointype = "FULL")
Panel2_citometria <- natural_join(Panel2_citometria, Panel2_desde23042024,
                                  by = "codigo_BB", jointype = "FULL")
Panel2_citometria <- natural_join(Panel2_citometria, Panel2_desde08112024,
                                  by = "codigo_BB", jointype = "FULL")
Panel2_citometria <- natural_join(Panel2_citometria, Panel2_desde07112023,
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
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         Statistic = replace_na(Statistic, 100), 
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



Panel3_Desde08112024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-Desde08112024.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)




Panel3_desde23042024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-desde23042024.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



Panel3_desde29012025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-desde29012025.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
  drop_na(Depth) %>%
  rename(codigo_BB = Depth, number_cells = "#Cells") %>%
  mutate(codigo_BB = str_replace_all(codigo_BB, "n_", "n"), codigo_BB = str_replace_all(codigo_BB, "T_", "T"), 
         codigo_BB = str_replace_all(codigo_BB, "Post_", "Fin")) %>%
  separate(codigo_BB, into = c("codigo_BB", "moment"), sep= "_") %>%
  drop_na(moment) %>%
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         Statistic = replace_na(Statistic, 100), 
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells)



Panel3_hasta07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel3\\Análisis\\Panel3-hasta07112023.xls",
                                 sheet = "Sheet0", col_names = TRUE) %>%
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
  select(-Statistic) %>%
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


##Percentajes ----
Panel3_join <- Panel3_citometria %>%
  mutate(CD11pos_Basal_p = (CD11pos_Basal/viable_cells_Basal)*100,
         CD11pos_FinRT_p = (CD11pos_FinRT/viable_cells_FinRT)*100,
         CD11pos_Fin_neo_p = (CD11pos_Fin_neo/viable_cells_Fin_neo)*100,
         CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p = (CD66bneg_CD14neg_CD33pos_HLADRneg_Basal/viable_cells_Basal)*100,
         CD66bneg_CD14neg_CD33pos_HLADRneg_FinRT_p = (CD66bneg_CD14neg_CD33pos_HLADRneg_FinRT/viable_cells_FinRT)*100,
         CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p = (CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo/viable_cells_Fin_neo)*100,
         CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p = (CD66bpos_CD14neg_CD33pos_HLADRneg_Basal/viable_cells_Basal)*100,
         CD66bpos_CD14neg_CD33pos_HLADRneg_FinRT_p = (CD66bpos_CD14neg_CD33pos_HLADRneg_FinRT/viable_cells_FinRT)*100,
         CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p = (CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo/viable_cells_Fin_neo)*100,
         CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p = (CD66bneg_CD14pos_CD33pos_HLADRneg_Basal/viable_cells_Basal)*100,
         CD66bneg_CD14pos_CD33pos_HLADRneg_FinRT_p = (CD66bneg_CD14pos_CD33pos_HLADRneg_FinRT/viable_cells_FinRT)*100,
         CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p = (CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo/viable_cells_Fin_neo)*100,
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
         CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14neg_CD33pos_HLADRneg_FinRT_p, CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p,
         CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bpos_CD14neg_CD33pos_HLADRneg_FinRT_p, CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p, 
         CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14pos_CD33pos_HLADRneg_FinRT_p, CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p, 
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
  mutate(moment = str_replace_all(moment, ".fcs", ""),
         Name = replace_na(Name, "total_cells"),
         Statistic = replace_na(Statistic, 100), 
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 




Panel4_desde23032024 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-desde23032024.xls",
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 



Panel4_desde29012025 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-desde29012025.xls",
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
                            moment == "FinQRT" ~ "Fin_neo",
                            moment == "FinQT" ~ "Fin_neo",
                            moment == "Final" ~ "Fin_neo",
                            TRUE ~ moment)) %>%
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 





Panel4_hasta07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-hasta07112023.xls",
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
  select(-Statistic) %>%
  pivot_wider(names_from = c(Name, moment), values_from = number_cells) 


Panel4_desde07112023 <- read_xls("M:\\Proyecto cáncer recto\\Citometría\\Panel4\\Análisis\\Panel4-desde07112023.xls",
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
  select(-Statistic) %>%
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


setwdsetwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Citometria")
writexl::write_xlsx(cytometry_full ,"cytometry_full.xlsx")

file.choose()

##Add clinical data ----
cytometry_full <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Citometria\\cytometry_full.xlsx",
                        col_names = TRUE)

metadata <- read_xlsx("M:\\Proyecto cáncer recto\\Muestras\\Pacientes GN2022-RECTO.xlsx", sheet = "BD_recto_variables",
                            col_names = TRUE)

cytometry <- cytometry_full %>%
  inner_join(metadata, by = "codigo_BB") %>%
  drop_na(mandard)


cytometry$mandard <- recode(cytometry$mandard, "1.I" = "Responders",
                                  "2.II" = "Responders",
                                  "3.III" = "Non-responders",
                                  "4.IV" = "Non-responders",
                                  "5.V" = "Non-responders")

cytometry$mandard <- factor(cytometry$mandard,
                                  levels = c("Responders", "Non-responders"))

cytometry$sexo <- recode(cytometry$sexo, "1.varon" = "Male",
                            "2.mujer" = "Female")

cytometry$sexo <- factor(cytometry$sexo, 
                         levels = c("Female", "Male"))


#ANALYSIS ----
##Normality test ----
cytometry_normality <- cytometry %>%
  summarise(n = n(), 
            LDN_Basal_n = shapiro.test(LDN_Basal_p)$p.value, 
            LDN_Fin_neo_n = shapiro.test(LDN_Fin_neo_p)$p.value,
            FOXP3_Basal_n = shapiro.test(FOXP3_Basal_p)$p.value,
            FOXP3_Fin_neo_n = shapiro.test(FOXP3_Fin_neo_p)$p.value,
            KLRG1neg_CD28pos_Basal_n = shapiro.test(KLRG1neg_CD28pos_Basal_p)$p.value,
            KLRG1neg_CD28pos_Fin_neo_n = shapiro.test(KLRG1neg_CD28pos_Fin_neo_p)$p.value,
            KLRG1pos_CD28neg_Basal_n = shapiro.test(KLRG1pos_CD28neg_Basal_p)$p.value,
            KLRG1pos_CD28neg_Fin_neo_n = shapiro.test(KLRG1pos_CD28neg_Fin_neo_p)$p.value,
            P2_CD3_Basal_n = shapiro.test(P2_CD3_Basal_p)$p.value,
            P2_CD3_Fin_neo_n = shapiro.test(P2_CD3_Fin_neo_p)$p.value,
            P2_CD8neg_CD4neg_Basal_n  = shapiro.test(P2_CD8neg_CD4neg_Basal_p)$p.value,
            P2_CD8neg_CD4neg_Fin_neo_n = shapiro.test(P2_CD8neg_CD4neg_Fin_neo_p)$p.value,
            P2_CD8neg_CD4pos_Basal_n = shapiro.test(P2_CD8neg_CD4pos_Basal_p)$p.value,
            P2_CD8neg_CD4pos_Fin_neo_n = shapiro.test(P2_CD8neg_CD4pos_Fin_neo_p)$p.value,
            P2_CD8pos_CD4pos_Basal_n = shapiro.test(P2_CD8pos_CD4pos_Basal_p)$p.value,
            P2_CD8pos_CD4pos_Fin_neo_n = shapiro.test(P2_CD8pos_CD4pos_Fin_neo_p)$p.value,
            P2_CD8pos_CD4neg_Basal_n = shapiro.test(P2_CD8pos_CD4neg_Basal_p)$p.value,
            P2_CD8pos_CD4neg_Fin_neo_n = shapiro.test(P2_CD8pos_CD4neg_Fin_neo_p)$p.value,
            CD11pos_Basal_n = shapiro.test(CD11pos_Basal_p)$p.value,
            CD11pos_Fin_neo_n = shapiro.test(CD11pos_Fin_neo_p)$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_n = shapiro.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p)$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_n = shapiro.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p)$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_n = shapiro.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p)$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_n = shapiro.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p)$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_n = shapiro.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p)$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_n = shapiro.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p)$p.value,
            PDL1pos_Basal_n = shapiro.test(PDL1pos_Basal_p)$p.value,
            PDL1pos_Fin_neo_n = shapiro.test(PDL1pos_Fin_neo_p)$p.value,
            CD4pos_PD1pos_Basal_n = shapiro.test(CD4pos_PD1pos_Basal_p)$p.value,
            CD4pos_PD1pos_Fin_neo_n = shapiro.test(CD4pos_PD1pos_Fin_neo_p)$p.value,
            CD8pos_PD1pos_Basal_n = shapiro.test(CD8pos_PD1pos_Basal_p)$p.value,
            CD8pos_PD1pos_Fin_neo_n = shapiro.test(CD8pos_PD1pos_Fin_neo_p)$p.value,
            FceRIa_Basal_n = shapiro.test(FceRIa_Basal_p)$p.value,
            FceRIa_Fin_neo_n = shapiro.test(FceRIa_Fin_neo_p)$p.value,
            TCRgd_Basal_n = shapiro.test(TCRgd_Basal_p)$p.value,
            TCRgd_Fin_neo_n = shapiro.test(TCRgd_Fin_neo_p)$p.value,
            CD66bneg_CD14pos_Basal_n = shapiro.test(CD66bneg_CD14pos_Basal_p)$p.value,
            CD66bneg_CD14pos_Fin_neo_n = shapiro.test(CD66bneg_CD14pos_Fin_neo_p)$p.value,
            CD66bpos_CD14neg_Basal_n = shapiro.test(CD66bpos_CD14neg_Basal_p)$p.value,
            CD66bpos_CD14neg_Fin_neo_n = shapiro.test(CD66bpos_CD14neg_Fin_neo_p)$p.value,
            CD66neg_CD14neg_Basal_n = shapiro.test(CD66neg_CD14neg_Basal_p)$p.value,
            CD66neg_CD14neg_Fin_neo_n = shapiro.test(CD66neg_CD14neg_Fin_neo_p)$p.value) %>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value")  %>%
  mutate(normality = case_when(p.value > 0.05 ~ "normal", 
                               p.value <= 0.05 ~ "not_normal")) %>%  print(n=50)



##Basal and Fin_QT ~ Mandard ----

CompBasal_Finneo <- cytometry %>%
  summarise(n = n(),
            LDN_Basal_p = wilcox.test(LDN_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            LDN_Fin_neo_p = wilcox.test(LDN_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            FOXP3_Basal_p = t.test(FOXP3_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            FOXP3_Fin_neo_p = t.test(FOXP3_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            KLRG1neg_CD28pos_Basal_p = wilcox.test(KLRG1neg_CD28pos_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            KLRG1neg_CD28pos_Fin_neo_p = wilcox.test(KLRG1neg_CD28pos_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            KLRG1pos_CD28neg_Basal_p = wilcox.test(KLRG1pos_CD28neg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            KLRG1pos_CD28neg_Fin_neo_p = wilcox.test(KLRG1pos_CD28neg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD3_Basal_p = t.test(P2_CD3_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD3_Fin_neo_p = t.test(P2_CD3_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD8neg_CD4neg_Basal_p = wilcox.test(P2_CD8neg_CD4neg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD8neg_CD4neg_Fin_neo_p = wilcox.test(P2_CD8neg_CD4neg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD8neg_CD4pos_Basal_p = t.test(P2_CD8neg_CD4pos_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD8neg_CD4pos_Fin_neo_p = t.test(P2_CD8neg_CD4pos_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD8pos_CD4pos_Basal_p = t.test(P2_CD8pos_CD4pos_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD8pos_CD4pos_Fin_neo_p = t.test(P2_CD8pos_CD4pos_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD8pos_CD4neg_Basal_p = t.test(P2_CD8pos_CD4neg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            P2_CD8pos_CD4neg_Fin_neo_p = t.test(P2_CD8pos_CD4neg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD11pos_Basal_p = wilcox.test(CD11pos_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD11pos_Fin_neo_p = t.test(CD11pos_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p = wilcox.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p = wilcox.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p = t.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p = wilcox.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p = wilcox.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p = wilcox.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            PDL1pos_Basal_p = wilcox.test(PDL1pos_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            PDL1pos_Fin_neo_p = wilcox.test(PDL1pos_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD4pos_PD1pos_Basal_p = wilcox.test(CD4pos_PD1pos_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD4pos_PD1pos_Fin_neo_p = wilcox.test(CD4pos_PD1pos_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD8pos_PD1pos_Basal_p = wilcox.test(CD8pos_PD1pos_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD8pos_PD1pos_Fin_neo_p = wilcox.test(CD8pos_PD1pos_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            FceRIa_Basal_p = wilcox.test(FceRIa_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            FceRIa_Fin_neo_p = wilcox.test(FceRIa_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            TCRgd_Basal_p = wilcox.test(TCRgd_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            TCRgd_Fin_neo_p = wilcox.test(TCRgd_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14pos_Basal_p = t.test(CD66bneg_CD14pos_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14pos_Fin_neo_p = t.test(CD66bneg_CD14pos_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bpos_CD14neg_Basal_p = wilcox.test(CD66bpos_CD14neg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bpos_CD14neg_Fin_neo_p = wilcox.test(CD66bpos_CD14neg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66neg_CD14neg_Basal_p = wilcox.test(CD66neg_CD14neg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66neg_CD14neg_Fin_neo_p = wilcox.test(CD66neg_CD14neg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value) %>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value")  %>% print(n=30)
  #filter(p.value <= 0.1) 


##Responders ~ Moment ----

Dyn_responders <- cytometry %>%
  filter(mandard == "Responders")%>%
  summarise(n = n(),
            LDN = wilcox.test(LDN_Basal_p, LDN_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            FOXP3 = t.test(FOXP3_Basal_p, FOXP3_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            KLRG1neg_CD28pos = wilcox.test(KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            KLRG1pos_CD28neg = wilcox.test(KLRG1pos_CD28neg_Basal_p, KLRG1pos_CD28neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8neg_CD4neg = wilcox.test(P2_CD8neg_CD4neg_Basal_p, P2_CD8neg_CD4neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8neg_CD4pos = t.test(P2_CD8neg_CD4pos_Basal_p, P2_CD8neg_CD4pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_CD4pos = t.test(P2_CD8pos_CD4pos_Basal_p, P2_CD8pos_CD4pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_CD4neg = t.test(P2_CD8pos_CD4neg_Basal_p, P2_CD8pos_CD4neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD11pos = wilcox.test(CD11pos_Basal_p, CD11pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg = wilcox.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg = wilcox.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg = wilcox.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            PDL1pos = wilcox.test(PDL1pos_Basal_p, PDL1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD3pos = t.test(P2_CD3_Basal_p, P2_CD3_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD4pos_PD1pos = wilcox.test(CD4pos_PD1pos_Basal_p, CD4pos_PD1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_PD1pos = wilcox.test(CD8pos_PD1pos_Basal_p, CD8pos_PD1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            FceRIa = wilcox.test(FceRIa_Basal_p, FceRIa_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            TCRgd = wilcox.test(TCRgd_Basal_p, TCRgd_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14pos = wilcox.test(CD66bneg_CD14pos_Basal_p, CD66bneg_CD14pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bpos_CD14neg = wilcox.test(CD66bpos_CD14neg_Basal_p, CD66bpos_CD14neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66neg_CD14neg = wilcox.test(CD66neg_CD14neg_Basal_p, CD66neg_CD14neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value)%>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  filter(p.value <= 0.1)


##Non-Responders ~ Moment ----

Dyn_nonresponders <- cytometry %>%
  filter(mandard == "Non-responders")%>%
  summarise(n = n(),
            LDN = wilcox.test(LDN_Basal_p, LDN_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            FOXP3 = t.test(FOXP3_Basal_p, FOXP3_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            KLRG1neg_CD28pos = wilcox.test(KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            KLRG1pos_CD28neg = wilcox.test(KLRG1pos_CD28neg_Basal_p, KLRG1pos_CD28neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8neg_CD4neg = wilcox.test(P2_CD8neg_CD4neg_Basal_p, P2_CD8neg_CD4neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8neg_CD4pos = t.test(P2_CD8neg_CD4pos_Basal_p, P2_CD8neg_CD4pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_CD4pos = t.test(P2_CD8pos_CD4pos_Basal_p, P2_CD8pos_CD4pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_CD4neg = t.test(P2_CD8pos_CD4neg_Basal_p, P2_CD8pos_CD4neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD11pos = wilcox.test(CD11pos_Basal_p, CD11pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg = wilcox.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg = wilcox.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg = wilcox.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            PDL1pos = wilcox.test(PDL1pos_Basal_p, PDL1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD3pos = t.test(P2_CD3_Basal_p, P2_CD3_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD4pos_PD1pos = wilcox.test(CD4pos_PD1pos_Basal_p, CD4pos_PD1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_PD1pos = wilcox.test(CD8pos_PD1pos_Basal_p, CD8pos_PD1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            FceRIa = wilcox.test(FceRIa_Basal_p, FceRIa_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            TCRgd = wilcox.test(TCRgd_Basal_p, TCRgd_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14pos = t.test(CD66bneg_CD14pos_Basal_p, CD66bneg_CD14pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bpos_CD14neg = wilcox.test(CD66bpos_CD14neg_Basal_p, CD66bpos_CD14neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66neg_CD14neg = wilcox.test(CD66neg_CD14neg_Basal_p, CD66neg_CD14neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value)%>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  filter(p.value <= 0.1)


##Basal and Fin_QT ~ Sexo ----

BasalFinneo_sexo <- cytometry %>%
  summarise(n = n(),
            LDN_Basal_p = wilcox.test(LDN_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            LDN_Fin_neo_p = wilcox.test(LDN_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            FOXP3_Basal_p = t.test(FOXP3_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            FOXP3_Fin_neo_p = t.test(FOXP3_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            KLRG1neg_CD28pos_Basal_p = wilcox.test(KLRG1neg_CD28pos_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            KLRG1neg_CD28pos_Fin_neo_p = wilcox.test(KLRG1neg_CD28pos_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            KLRG1pos_CD28neg_Basal_p = wilcox.test(KLRG1pos_CD28neg_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            KLRG1pos_CD28neg_Fin_neo_p = wilcox.test(KLRG1pos_CD28neg_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD3_Basal_p = t.test(P2_CD3_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD3_Fin_neo_p = t.test(P2_CD3_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD8neg_CD4neg_Basal_p = wilcox.test(P2_CD8neg_CD4neg_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD8neg_CD4neg_Fin_neo_p = wilcox.test(P2_CD8neg_CD4neg_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD8neg_CD4pos_Basal_p = t.test(P2_CD8neg_CD4pos_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD8neg_CD4pos_Fin_neo_p = t.test(P2_CD8neg_CD4pos_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD8pos_CD4pos_Basal_p = t.test(P2_CD8pos_CD4pos_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD8pos_CD4pos_Fin_neo_p = t.test(P2_CD8pos_CD4pos_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD8pos_CD4neg_Basal_p = t.test(P2_CD8pos_CD4neg_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            P2_CD8pos_CD4neg_Fin_neo_p = t.test(P2_CD8pos_CD4neg_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD11pos_Basal_p = wilcox.test(CD11pos_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD11pos_Fin_neo_p = t.test(CD11pos_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p = wilcox.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p = wilcox.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p = t.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p = wilcox.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p = wilcox.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p~mandard, data=cytometry, exact = TRUE)$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p = wilcox.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p~mandard, data=cytometry, exact = TRUE)$p.value,
            PDL1pos_Basal_p = wilcox.test(PDL1pos_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            PDL1pos_Fin_neo_p = wilcox.test(PDL1pos_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD4pos_PD1pos_Basal_p = wilcox.test(CD4pos_PD1pos_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD4pos_PD1pos_Fin_neo_p = wilcox.test(CD4pos_PD1pos_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD8pos_PD1pos_Basal_p = wilcox.test(CD8pos_PD1pos_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD8pos_PD1pos_Fin_neo_p = wilcox.test(CD8pos_PD1pos_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            FceRIa_Basal_p = wilcox.test(FceRIa_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            FceRIa_Fin_neo_p = wilcox.test(FceRIa_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            TCRgd_Basal_p = wilcox.test(TCRgd_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            TCRgd_Fin_neo_p = wilcox.test(TCRgd_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14pos_Basal_p = t.test(CD66bneg_CD14pos_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD66bneg_CD14pos_Fin_neo_p = t.test(CD66bneg_CD14pos_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD66bpos_CD14neg_Basal_p = wilcox.test(CD66bpos_CD14neg_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD66bpos_CD14neg_Fin_neo_p = wilcox.test(CD66bpos_CD14neg_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD66neg_CD14neg_Basal_p = wilcox.test(CD66neg_CD14neg_Basal_p~sexo, data=cytometry, exact = TRUE)$p.value,
            CD66neg_CD14neg_Fin_neo_p = wilcox.test(CD66neg_CD14neg_Fin_neo_p~sexo, data=cytometry, exact = TRUE)$p.value) %>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value")  %>%
  filter(p.value <= 0.1) 

##Female ~ Moment ----

Dyn_female <- cytometry %>%
  filter(sexo == "Female")%>%
  summarise(n = n(),
            LDN = wilcox.test(LDN_Basal_p, LDN_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            FOXP3 = t.test(FOXP3_Basal_p, FOXP3_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            KLRG1neg_CD28pos = wilcox.test(KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            KLRG1pos_CD28neg = wilcox.test(KLRG1pos_CD28neg_Basal_p, KLRG1pos_CD28neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8neg_CD4neg = wilcox.test(P2_CD8neg_CD4neg_Basal_p, P2_CD8neg_CD4neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8neg_CD4pos = t.test(P2_CD8neg_CD4pos_Basal_p, P2_CD8neg_CD4pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_CD4pos = t.test(P2_CD8pos_CD4pos_Basal_p, P2_CD8pos_CD4pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_CD4neg = t.test(P2_CD8pos_CD4neg_Basal_p, P2_CD8pos_CD4neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD11pos = wilcox.test(CD11pos_Basal_p, CD11pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg = wilcox.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg = wilcox.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg = wilcox.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            PDL1pos = wilcox.test(PDL1pos_Basal_p, PDL1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD3pos = t.test(P2_CD3_Basal_p, P2_CD3_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD4pos_PD1pos = wilcox.test(CD4pos_PD1pos_Basal_p, CD4pos_PD1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_PD1pos = wilcox.test(CD8pos_PD1pos_Basal_p, CD8pos_PD1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            FceRIa = wilcox.test(FceRIa_Basal_p, FceRIa_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            TCRgd = wilcox.test(TCRgd_Basal_p, TCRgd_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14pos = wilcox.test(CD66bneg_CD14pos_Basal_p, CD66bneg_CD14pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bpos_CD14neg = wilcox.test(CD66bpos_CD14neg_Basal_p, CD66bpos_CD14neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66neg_CD14neg = wilcox.test(CD66neg_CD14neg_Basal_p, CD66neg_CD14neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value)%>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  filter(p.value <= 0.1)


##Male ~ Moment ----

Dyn_male <- cytometry %>%
  filter(sexo == "Male")%>%
  summarise(n = n(),
            LDN = wilcox.test(LDN_Basal_p, LDN_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            FOXP3 = t.test(FOXP3_Basal_p, FOXP3_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            KLRG1neg_CD28pos = wilcox.test(KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            KLRG1pos_CD28neg = wilcox.test(KLRG1pos_CD28neg_Basal_p, KLRG1pos_CD28neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8neg_CD4neg = wilcox.test(P2_CD8neg_CD4neg_Basal_p, P2_CD8neg_CD4neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8neg_CD4pos = t.test(P2_CD8neg_CD4pos_Basal_p, P2_CD8neg_CD4pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_CD4pos = t.test(P2_CD8pos_CD4pos_Basal_p, P2_CD8pos_CD4pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_CD4neg = t.test(P2_CD8pos_CD4neg_Basal_p, P2_CD8pos_CD4neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD11pos = wilcox.test(CD11pos_Basal_p, CD11pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14pos_CD33pos_HLADRneg = wilcox.test(CD66bneg_CD14pos_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14pos_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bpos_CD14neg_CD33pos_HLADRneg = wilcox.test(CD66bpos_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bpos_CD14neg_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14neg_CD33pos_HLADRneg = wilcox.test(CD66bneg_CD14neg_CD33pos_HLADRneg_Basal_p, CD66bneg_CD14neg_CD33pos_HLADRneg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            PDL1pos = wilcox.test(PDL1pos_Basal_p, PDL1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD3pos = t.test(P2_CD3_Basal_p, P2_CD3_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD4pos_PD1pos = wilcox.test(CD4pos_PD1pos_Basal_p, CD4pos_PD1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD8pos_PD1pos = wilcox.test(CD8pos_PD1pos_Basal_p, CD8pos_PD1pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            FceRIa = wilcox.test(FceRIa_Basal_p, FceRIa_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            TCRgd = wilcox.test(TCRgd_Basal_p, TCRgd_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bneg_CD14pos = t.test(CD66bneg_CD14pos_Basal_p, CD66bneg_CD14pos_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66bpos_CD14neg = wilcox.test(CD66bpos_CD14neg_Basal_p, CD66bpos_CD14neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value,
            CD66neg_CD14neg = wilcox.test(CD66neg_CD14neg_Basal_p, CD66neg_CD14neg_Fin_neo_p, exact = TRUE, paired = TRUE, na.action(na.omit))$p.value)%>%
  pivot_longer(!n, names_to = "biomarker", values_to = "p.value") %>%
  filter(p.value <= 0.1)


#Save significant results ----


setwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Citometria/Resultados")
#dir.create("Tables/")

writexl::write_xlsx(list("CompBasal_Finneo" = CompBasal_Finneo, "Dyn_responders" = Dyn_responders, 
                         "Dyn_nonresponders" = Dyn_nonresponders, "BasalFinneo_sexo" = BasalFinneo_sexo,
                         "Dyn_female" = Dyn_female, "Dyn_male" = Dyn_male),
                    "Tables/Significant_results_normality.xlsx")


#GRAPHICS ----

setwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Citometria/Resultados")
#dir.create("Graphics/")

my_comparisons <- list(c("Responders", "Non-responders"))
my_comparisons_sexo <- list(c("Female", "Male"))
my_comparisons_moment <- list(c("Basal", "Post-NAT"))


##Basal and Fin_QT ~ Mandard ----

pdf("Graphics/Comp_mandard.pdf",width = 8, height = 6)

cytometry %>%
  drop_na(LDN_Basal_p) %>%
  drop_na(LDN_Fin_neo_p) %>%
  select(codigo_BB, mandard, LDN_Basal_p, LDN_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  labs(title = "", x= "", y = "% CD116+CD66b+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD4pos_PD1pos_Basal_p) %>%
  drop_na(CD4pos_PD1pos_Fin_neo_p) %>%
  select(codigo_BB, mandard, CD4pos_PD1pos_Basal_p, CD4pos_PD1pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_P", "P"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  labs(title = "", x= "", y = "% CD4+PD1+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD11pos_Basal_p) %>%
  drop_na(CD11pos_Fin_neo_p) %>%
  select(codigo_BB, mandard, CD11pos_Basal_p, CD11pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  labs(title = "", x= "", y = "% CD11b+ \n(from single viable cells)")+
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

dev.off()


##Response ~ Moment ----

pdf("Graphics/Dyn_response.pdf",width = 8, height = 6)

cytometry %>%
  drop_na(FceRIa_Basal_p) %>%
  drop_na(FceRIa_Fin_neo_p) %>%
  select(codigo_BB, mandard, FceRIa_Basal_p, FceRIa_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "% Fc\u03b5RI\u03b1+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(KLRG1neg_CD28pos_Basal_p)%>%
  drop_na(KLRG1neg_CD28pos_Fin_neo_p) %>%
  select(codigo_BB, mandard, KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n"),
         biomarker = str_replace_all(biomarker, "g_", "g")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% KLRG1-CD28+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(KLRG1pos_CD28neg_Basal_p)%>%
  drop_na(KLRG1pos_CD28neg_Fin_neo_p) %>%
  select(codigo_BB, mandard, KLRG1pos_CD28neg_Basal_p, KLRG1pos_CD28neg_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n"),
         biomarker = str_replace_all(biomarker, "s_", "s")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "% KLRG1+CD28- \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(P2_CD8pos_CD4neg_Basal_p)%>%
  drop_na(P2_CD8pos_CD4neg_Fin_neo_p) %>%
  select(codigo_BB, mandard, P2_CD8pos_CD4neg_Basal_p, P2_CD8pos_CD4neg_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "P2_", ""),
         biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n"),
         biomarker = str_replace_all(biomarker, "s_", "s")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD8+CD4- \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(PDL1pos_Basal_p) %>%
  drop_na(PDL1pos_Fin_neo_p) %>%
  select(codigo_BB, mandard, PDL1pos_Basal_p, PDL1pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "% PDL1+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD4pos_PD1pos_Basal_p)%>%
  drop_na(CD4pos_PD1pos_Fin_neo_p) %>%
  select(codigo_BB, mandard, CD4pos_PD1pos_Basal_p, CD4pos_PD1pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n"),
         biomarker = str_replace_all(biomarker, "_P", "P")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD4+PD1+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD8pos_PD1pos_Basal_p)%>%
  drop_na(CD8pos_PD1pos_Fin_neo_p) %>%
  select(codigo_BB, mandard, CD8pos_PD1pos_Basal_p, CD8pos_PD1pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n"),
         biomarker = str_replace_all(biomarker, "_P", "P")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD8+PD1+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD66bneg_CD14pos_Basal_p)%>%
  drop_na(CD66bneg_CD14pos_Fin_neo_p) %>%
  select(codigo_BB, mandard, CD66bneg_CD14pos_Basal_p, CD66bneg_CD14pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, mandard), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "n_", "n"),
         biomarker = str_replace_all(biomarker, "_C", "C")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "mandard", 
            width = 0.4, add = "point", color ="mandard", add.params = list(size = 3.5))+
  scale_color_manual(values = c("chartreuse4", "red"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "t.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD66b-CD14+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

dev.off()

pdf("Graphics/psignif.pdf",width = 8, height = 6)

ggplot(cytometry, aes(x=mandard, y=LDN_Basal_p, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1.4)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Basal sample", x= "", y = "% CD116+CD66b+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", size = 5,
                     paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 18, face = "bold"))

ggplot(cytometry, aes(x=mandard, y=CD11pos_Fin_neo_p, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1.4)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Post-NAT sample", x= "", y = "% CD11b+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, method = "t.test", size = 5,
                     paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 18, face = "bold"))

ggplot(cytometry, aes(x=mandard, y=CD4pos_PD1pos_Fin_neo_p, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 1.4)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title = "Post-NAT sample", x= "", y = "% CD4+PD1+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", size = 5,
                     paired = FALSE, label = "p.signif")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 18, face = "bold"))

ggboxplot(cytometry, x="mandard", y="CD4pos_PD1pos_Fin_neo_p",
          width = 0.4, add = "point", color = "mandard", 
          palette = c("chartreuse4", "red"), add.params = list(size = 3.5))+
  labs(title = "Post-NAT sample", x= "", y = "% CD4+PD1+ \n(from single viable cells)")+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", size = 5.5,
                     paired = FALSE, label = "p.signif")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 13.5),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "none",
        plot.title = element_text(size = 18, face = "bold"))

dev.off()

##Response ~ Sex ----

setwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Citometria/Resultados")
pdf("Graphics/Comparisons_sex_2.pdf",width = 8, height = 6)

cytometry %>%
  drop_na(KLRG1neg_CD28pos_Basal_p) %>%
  drop_na(KLRG1neg_CD28pos_Fin_neo_p) %>%
  select(codigo_BB, sexo, KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_C", "C"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     label = "p.signif", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% KLRG1-CD28+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(KLRG1neg_CD28pos_Basal_p) %>%
  ggboxplot(x= "sexo", y= "KLRG1neg_CD28pos_Basal_p", width = 0.4, 
            add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  xlab("") + ylab("% KLRG1-CD28+  \n(from single viable cells)") + 
  labs(title = "Basal sample") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     size = 5, paired = FALSE, label = "p.signif")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "right",
        plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 13), legend.title = element_blank())

cytometry %>%
  drop_na(P2_CD3_Basal_p) %>%
  drop_na(P2_CD3_Fin_neo_p) %>%
  select(codigo_BB, sexo, P2_CD3_Basal_p, P2_CD3_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_C", "C"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD3+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(P2_CD3_Basal_p) %>%
  ggboxplot(x= "sexo", y= "P2_CD3_Basal_p", width = 0.4, 
            add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  xlab("") + ylab("% CD3+  \n(from single viable cells)") + 
  labs(title = "Basal sample") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "t.test", 
                     size = 5, paired = FALSE, label = "..p..")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "right",
        plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 13), legend.title = element_blank())

cytometry %>%
  drop_na(P2_CD3_Fin_neo_p) %>%
  ggboxplot(x= "sexo", y= "P2_CD3_Fin_neo_p", width = 0.4, 
            add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  xlab("") + ylab("% CD3+  \n(from single viable cells)") + 
  labs(title = "Post-NAT sample") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "t.test", 
                     size = 5, paired = FALSE, label = "..p..")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "right",
        plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 13), legend.title = element_blank())

cytometry %>%
  drop_na(P2_CD8neg_CD4pos_Basal_p) %>%
  drop_na(P2_CD8neg_CD4pos_Fin_neo_p) %>%
  select(codigo_BB, sexo, P2_CD8neg_CD4pos_Basal_p, P2_CD8neg_CD4pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_C", "C"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD4+CD8- \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(P2_CD8neg_CD4pos_Basal_p) %>%
  ggboxplot(x= "sexo", y= "P2_CD8neg_CD4pos_Basal_p", width = 0.4, 
            add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  xlab("") + ylab("% CD4+CD8-  \n(from single viable cells)") + 
  labs(title = "Basal sample") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "t.test", 
                     size = 5, paired = FALSE, label = "..p..")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "right",
        plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 13), legend.title = element_blank())

cytometry %>%
  drop_na(P2_CD8neg_CD4pos_Fin_neo_p) %>%
  ggboxplot(x= "sexo", y= "P2_CD8neg_CD4pos_Fin_neo_p", width = 0.4, 
            add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  xlab("") + ylab("% CD4+CD8-  \n(from single viable cells)") + 
  labs(title = "Post-NAT sample") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "t.test", 
                     size = 5, paired = FALSE, label = "..p..")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "right",
        plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 13), legend.title = element_blank())

cytometry %>%
  drop_na(CD11pos_Basal_p) %>%
  drop_na(CD11pos_Fin_neo_p) %>%
  select(codigo_BB, sexo, CD11pos_Basal_p, CD11pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_C", "C"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD11b+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD11pos_Basal_p) %>%
  ggboxplot(x= "sexo", y= "CD11pos_Basal_p", width = 0.4, 
            add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  xlab("") + ylab("% CD11b+  \n(from single viable cells)") + 
  labs(title = "Basal sample") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     size = 5, paired = FALSE, label = "..p..")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "right",
        plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 13), legend.title = element_blank())

cytometry %>%
  drop_na(TCRgd_Basal_p) %>%
  drop_na(TCRgd_Fin_neo_p) %>%
  select(codigo_BB, sexo, TCRgd_Basal_p, TCRgd_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_C", "C"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% TCRgd+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(TCRgd_Fin_neo_p) %>%
  ggboxplot(x= "sexo", y= "TCRgd_Fin_neo_p", width = 0.4, 
            add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  xlab("") + ylab("% TCRgd+  \n(from single viable cells)") + 
  labs(title = "Post-NAT sample") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     size = 5, paired = FALSE, label = "..p..")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "right",
        plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 13), legend.title = element_blank())


cytometry %>%
  drop_na(CD66bneg_CD14pos_Basal_p) %>%
  drop_na(CD66bneg_CD14pos_Fin_neo_p) %>%
  select(codigo_BB, sexo, KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_C", "C"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "wilcox.test", 
                     label = "p.signif", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD66b-CD14+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD66bneg_CD14pos_Basal_p) %>%
  ggboxplot(x= "sexo", y= "CD66bneg_CD14pos_Basal_p", width = 0.4, 
            add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  xlab("") + ylab("% CD66b-CD14+  \n(from single viable cells)") + 
  labs(title = "Basal sample") +
  stat_compare_means(comparisons = my_comparisons_sexo, method = "t.test", 
                     size = 5, paired = FALSE, label = "p.signif")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        aspect.ratio = 1.5, legend.position = "right",
        plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 13), legend.title = element_blank())


dev.off()

##Basal and Fin_QT ~ Sex ----
setwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Citometria/Resultados")
pdf("Graphics/Dyn_sex.pdf",width = 8, height = 6)

cytometry %>%
  drop_na(KLRG1neg_CD28pos_Basal_p) %>%
  drop_na(KLRG1neg_CD28pos_Fin_neo_p) %>%
  select(codigo_BB, sexo, KLRG1neg_CD28pos_Basal_p, KLRG1neg_CD28pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_C", "C"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% KLRG1-CD28+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(KLRG1pos_CD28neg_Basal_p) %>%
  drop_na(KLRG1pos_CD28neg_Fin_neo_p) %>%
  select(codigo_BB, sexo, KLRG1pos_CD28neg_Basal_p, KLRG1pos_CD28neg_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "_C", "C"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% KLRG1+CD28- \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD4pos_PD1pos_Basal_p) %>%
  drop_na(CD4pos_PD1pos_Fin_neo_p) %>%
  select(codigo_BB, sexo, CD4pos_PD1pos_Basal_p, CD4pos_PD1pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "s_P", "s"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD4+PD1+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(CD8pos_PD1pos_Basal_p) %>%
  drop_na(CD8pos_PD1pos_Fin_neo_p) %>%
  select(codigo_BB, sexo, CD8pos_PD1pos_Basal_p, CD8pos_PD1pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "s_P", "s"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD8+PD1+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(P2_CD8pos_CD4neg_Basal_p) %>%
  drop_na(P2_CD8pos_CD4neg_Fin_neo_p) %>%
  select(codigo_BB, sexo, P2_CD8pos_CD4neg_Basal_p, P2_CD8pos_CD4neg_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "P2_", ""),
         biomarker = str_replace_all(biomarker, "s_C", "sC"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "t.test", 
                     label = "..p..", size = 5, paired = TRUE)+
  labs(title = "", x= "", y = "% CD8+CD4- \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

cytometry %>%
  drop_na(PDL1pos_Basal_p) %>%
  drop_na(PDL1pos_Fin_neo_p) %>%
  select(codigo_BB, sexo, PDL1pos_Basal_p, PDL1pos_Fin_neo_p) %>%
  pivot_longer(-c(codigo_BB, sexo), names_to = "biomarker", values_to = "value") %>%
  mutate(biomarker = str_replace_all(biomarker, "_p", ""),
         biomarker = str_replace_all(biomarker, "P2_", ""),
         biomarker = str_replace_all(biomarker, "s_C", "sC"),
         biomarker = str_replace_all(biomarker, "n_", "n")) %>%
  separate(biomarker, into=c("biomarker", "moment"), sep= "_") %>%
  mutate(biomarker = factor(biomarker),
         moment = factor(moment, levels = c("Basal", "Finneo"), labels = c("Basal", "Post-NAT"))) %>%
  ggboxplot(x= "moment", y= "value", facet.by= "sexo", 
            width = 0.4, add = "point", color ="sexo", add.params = list(size = 3.5))+
  scale_color_manual(values = c("darkorchid1", "darkorange"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.signif", size = 10, paired = TRUE)+
  labs(title = "", x= "", y = "% PDL1+ \n(from single viable cells)")+
  theme(panel.background = element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 15, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 13), 
        legend.title = element_blank(), 
        legend.position = "right", 
        panel.border = element_rect(colour = "white",), 
        strip.text.x = element_blank())

dev.off()
