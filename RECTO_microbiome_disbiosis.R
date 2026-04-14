#Este código es para quedarnos con géneros y especies de bacterias
#descritas en población healthy o respondedora a tratamiento oncológico o 
#población con cáncer o no respondedora a tratamiento oncológico

#Thomas et al., 2023, Nat Rev Clin Oncol; doi: 10.1038/s41571-023-00785-8


#Load libraries ----
library(tidyverse)
library(readxl)
library(vegan)
library(ggpubr)
library(broom)
library(ggtext)
library(ggrepel)
library(rstatix)
library(ggbreak)
library(pals)
library(here)

#Load excels, recode and unify ----

##Microbiota dataset-----

microbiota1 <- read_xlsx(
  here("Docs_extra", "Microbiota", "all_taxonomies_tanda1.xlsx"), sheet = "level_7",
  col_names = TRUE)

microbiota2 <- read_xlsx(
  here("Docs_extra", "Microbiota", "20250321_16S_all_taxonomies_tanda2.xlsx"), sheet = "level_7",
  col_names = TRUE)

microbiota3 <- read_csv(
  here("Docs_extra", "Microbiota", "level-7_tanda3.csv"),
  col_names = TRUE)

microbiota4 <- read_csv(
  here("Docs_extra", "Microbiota", "level-7_tanda4.csv"),
  col_names = TRUE)


microbiota3 <- microbiota3 %>% 
  select(-c("Index", "Project", "Sample", "Response", "Sex", "Early", "Early-tumor", "Batch")) %>% 
  pivot_longer(cols = -c(index), names_to = "taxonomy", values_to = "count") %>% 
  pivot_wider(names_from = index, values_from = count)

microbiota4 <- microbiota4 %>% 
  select(-c("Index", "Project", "Sample", "Response", "Sex", "Early", "Early-tumor", "Batch")) %>% 
  pivot_longer(cols = -c(index), names_to = "taxonomy", values_to = "count") %>% 
  pivot_wider(names_from = index, values_from = count)

microbiota <- microbiota1 %>% 
  full_join(microbiota2, by = "taxonomy") %>% 
  full_join(microbiota3, by = "taxonomy") %>% 
  full_join(microbiota4, by = "taxonomy")

microbiota <- microbiota %>%
  mutate(taxonomy2 = taxonomy) %>%
  separate(taxonomy, into=c("kingdom", "phylum", "class", "order", "family", "genus", "specie"), sep= ";") %>%
  mutate(phylum = str_replace_all(phylum, "p__", ""),
         phylum = replace(phylum, phylum == "", NA),
         class = str_replace_all(class, "c__", ""),
         class = replace(class, class == "", NA),
         order = str_replace_all(order, "o__", ""),
         order = replace(order, order == "", NA),
         family = str_replace_all(family, "f__", ""),
         family = replace(family, family == "", NA),
         genus = str_replace_all(genus, "g__", ""),
         genus = replace(genus, genus == "", NA),
         specie = str_replace_all(specie, "s__", ""),
         specie = replace(specie, specie == "", NA)) %>%
  drop_na(phylum)


microbiota <- microbiota %>% 
  mutate(order = coalesce(order, taxonomy2),
         order = str_replace_all(order,".*c__", ""),
         order = str_replace_all(order, ";o__;f__;g__;s__", "_unclassified"),
         family = coalesce(family, taxonomy2),
         family = str_replace_all(family,".*o__", ""),
         family = str_replace_all(family, ";f__;g__;s__", "_unclassified"),
         genus = coalesce(genus, taxonomy2),
         genus = str_replace_all(genus, ".*f__", ""),
         genus = str_replace_all(genus, ";g__;s__", "_unclassified"),
         specie = coalesce(specie, taxonomy2),
         specie = str_replace_all(specie, ".*g__", ""),
         specie = str_replace_all(specie, ";s__", "_unclassified"),
         family = replace(family, family == "_unclassified", NA),
         genus = replace(genus, genus == "_unclassified", NA),
         specie = replace(specie, specie == "_unclassified", NA), 
         otu = row_number()) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 

#Filtré a nivel de género las bacterias descritas en el paper

View(f_filtrado)

genus_selected <- c("Butyricicoccus", "Clostridium", "Coprococcus", "Lachnospira",
                    "Roseburia", "Oscillibacter", "Oscillospiraceae", "Peptococcaceae",
                    "Faecalibacterium", "Bifidobacterium", "Clostridia", "Candidatus",
                    "Erysipelatoclostridium", "Hungatella", "Intestinimonas", "Eisenbergiella",
                    "Enterocloster", "Lachnoclostridium", "Mediterraneibacter", "Merdimonas",
                    "Anaerotruncus", "Dysosmobacter", "Hydrogeniiclostridium", "Pseudoflavonifractor",
                    "Ruthenibacterium", "Enterococcus")


microbiota_species <- microbiota %>% 
  filter(str_starts(specie, "Pectinos"))

microbiota_filter <- microbiota %>% 
  dplyr::filter(reduce(genus_selected, 
                       ~ .x | str_starts(genus, .y),
                       .init = FALSE)) %>% 
  arrange(genus)

selected <- microbiota_filter %>%  filter(str_starts(genus, "Clostridium"))

selected %>% count(genus, specie) %>%  print(n=50)

setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")
writexl::write_xlsx(list("microbiota_disbiosis" = microbiota_filter),
                    "microbiota_disbiosis.xlsx")
         


