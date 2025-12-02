#TFM NORA
#Microbiome data analysis
#Patients included: mandard + microbiota (total=28)
#Responders (mandard I-II) vs Non-responders (mandard III-V)
#Date: 30/04/2025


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


#Load excels, recode and unify ----

microbiota1 <- read_xlsx("E:\\TFM - NavarraBiomed\\Microbiome\\Tanda1-Sec052024\\PrimerAnalisis_082024\\all_taxonomies.xlsx", sheet = "level_7",
                         col_names = TRUE)
microbiota2 <- read_xlsx("E:\\TFM - NavarraBiomed\\Microbiome\\Tanda2-Sec032025\\Analisis_032025\\20250321_16S_Ibone\\20250321_16S_all_taxonomies.xlsx", sheet = "level_7",
                         col_names = TRUE)

microbiota <- full_join(microbiota1, microbiota2, by = "Specie")

microbiota <- microbiota %>%
  rename(taxonomy = Specie) %>%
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
         otu = row_number())

microbiota_long <- microbiota %>%  select(-c(taxonomy2, kingdom)) %>%
  pivot_longer(
    cols = -c(otu, phylum, class, order, family, genus, specie), names_to= "sample", values_to = "count") 

metadata1 <- read_xlsx("E:\\TFM - NavarraBiomed\\Microbiome\\Tanda1-Sec052024\\PrimerAnalisis_082024\\all_taxonomies.xlsx", sheet = "metadata",
                       col_names = TRUE)
metadata2 <- read_xlsx("E:\\TFM - NavarraBiomed\\Microbiome\\Tanda2-Sec032025\\Analisis_032025\\20250321_16S_Ibone\\20250321_16S_all_taxonomies.xlsx", sheet = "metadata",
                       col_names = TRUE)

metadata1$repetida[is.na(metadata1$repetida)] = "no"
metadata2$repetida[is.na(metadata2$repetida)] = "no"

mandard_md2 <- read_xlsx("E:\\TFM - NavarraBiomed\\Patients and samples\\Pacientes GN2022-RECTO_Nora.xlsx", sheet = "BD_recto_variables", 
                         col_names = TRUE)

mandard_md2 <- mandard_md2 %>%
  select(codigo_BB, mandard, sexo) 

metadata2 <- full_join(metadata2, mandard_md2, by = "codigo_BB")

metadata1$mandard <- recode(metadata1$mandard, "1.I" = "Responders",
                            "2.II" = "Responders",
                            "3.III" = "Non-responders",
                            "4.IV" = "Non-responders",
                            "5.V" = "Non-responders")

metadata1$mandard <- factor(metadata1$mandard,
                            levels = c("Responders", "Non-responders"))

metadata2$mandard <- recode(metadata2$mandard, "1.I" = "Responders",
                            "2.II" = "Responders",
                            "3.III" = "Non-responders",
                            "4.IV" = "Non-responders",
                            "5.V" = "Non-responders")

metadata2$mandard <- factor(metadata2$mandard,
                            levels = c("Responders", "Non-responders"))

metadata1$sexo <- recode(metadata1$sexo, "varon" = "male", 
                         "mujer" = "female")

metadata2$sexo <- recode(metadata2$sexo, "1.varon" = "male", 
                         "2.mujer" = "female")

metadata1$sexo <- factor(metadata1$sexo, 
                         levels = c("female", "male"))

metadata2$sexo <- factor(metadata2$sexo, 
                         levels = c("female", "male"))

metadata1 <- metadata1 %>%
  select(sample, moment, mandard, sexo, repetida)

metadata2 <- metadata2 %>%
  select(sample, moment, repetida, mandard, sexo)

metadata <- rbind(metadata1, metadata2)

microbiota_long_recto <- microbiota_long %>% 
  left_join(metadata, by = "sample") %>%
  select(c(otu, phylum, class, order, family, genus, specie, sample, count, moment, mandard, sexo, repetida)) %>%
  mutate_at(c("moment", "mandard"), as.factor) %>%
  drop_na(moment) %>%
  filter(repetida == "no") 

microbiota_long_recto <- microbiota_long_recto %>%
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) %>%
  filter(count > 0)

num_otu <- microbiota_long_recto %>%
count(otu) %>%
  mutate(n = n/50*100)
num_otu

microbiota_long_recto <- microbiota_long_recto %>%
  left_join(num_otu, by = "otu") %>%
  filter(n > 10)

#19 colors
colors20 <- list("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                 "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                 "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                 "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray")

#GRAPHICS ----

setwd("E:/TFM - NavarraBiomed/Analysis/Microbiome/Results/")
#dir.create("Graphics_20052025/")

#Relative abundance: Phylum ----
pdf("Graphics_20052025/Phylum_rel_abundance.pdf",width = 8, height = 10)

phylum_graph <- microbiota_long_recto %>%
  group_by(sample, moment, phylum) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, phylum)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = reorder(phylum, rel_abund)))+
  geom_bar(stat = "identity", position = "fill")+
  scale_fill_manual(values = c("#808000", "#ffd8b1", "#e6194B", "#aaffc3", "#4363d8", 
                               "#f58231", "#911eb4", "#bfef45", "#9A6324", "#3cb44b", 
                               "#fffac8", "#000075", "#f032e6", "#42d4f4", "#ffe119", 
                               "#fabed4", "#469990"))+
  theme_classic()+
  labs(title= "Phylum relative abundance", 
       caption = "Basal n=26; Fin-neo n=24")+
  xlab("") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right", legend.title = element_blank())
phylum_graph

phylum_graph1 <- microbiota_long_recto %>%
  mutate(phylum = str_replace_all(phylum, "_.", ""),
         phylum = str_replace_all(phylum, "[1234567890]", "")) %>%
  group_by(sample, moment, phylum) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, phylum)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = reorder(phylum, rel_abund)))+
  geom_bar(stat = "identity", position = "fill")+
  scale_fill_manual(values = c("#4363d8", "#f58231", "#911eb4", "#bfef45", "#9A6324", 
                               "#3cb44b", "#fffac8", "#000075", "#f032e6", "#42d4f4", 
                               "#ffe119", "#fabed4", "#469990"))+
  theme_classic()+
  labs(title= "Phylum relative abundance", 
       caption = "Basal n=26; Fin-neo n=24")+
  xlab("") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right", legend.title = element_blank())
phylum_graph1

phylum_graph2 <- microbiota_long_recto %>%
  mutate(phylum = str_replace_all(phylum, "_.", ""),
         phylum = str_replace_all(phylum, "[1234567890]", "")) %>%
  drop_na(mandard) %>%
  group_by(sample, moment, phylum, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, phylum) %>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = reorder(phylum, rel_abund)))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  scale_fill_manual(values = c("#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990"))+
  theme_classic()+
  labs(title= "Phylum relative abundance",
       caption = "Basal n=26 (10-Responders vs 16-Non-responders) \n Fin-neo n=24 (9-Responders vs 15-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 18, face = "bold"),
        legend.position = "right", legend.title = element_blank())
phylum_graph2

dev.off()

#Relative abundance: Fam, Gen, Sp ----
pdf("Graphics_20052025/Fam_Gen_Sp_rel_abundance.pdf",width = 8, height = 10)

family_graph <- microbiota_long_recto %>%
  group_by(sample, moment, family) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, family)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  group_by(family) %>%
  mutate(repr = sum(rel_abund)) 
family_graph

family_graph %>%
  mutate(family = case_when(repr < 0.35 ~ "other", 
                            TRUE ~ family), 
         repr = case_when(family == "other" ~ 15, 
                          TRUE ~ repr)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = reorder(family, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Family relative abundance", 
       caption = "Basal n=26; Fin-neo n=24")+
  xlab("") + ylab("Relative abundance")+
  scale_fill_manual(values = c("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

family_graph %>%
  mutate(family = case_when(repr < 0.35 ~ "other", 
                            TRUE ~ family), 
         repr = case_when(family == "other" ~ 0, 
                          TRUE ~ repr)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = reorder(family, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Family relative abundance", 
       caption = "Basal n=26; Fin-neo n=24")+
  xlab("") + ylab("Relative abundance")+
  scale_fill_manual(values = c("white", "#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

family_graph_2 <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, family, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, family) %>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  group_by(family) %>%
  mutate(repr = sum(rel_abund)) 
family_graph_2

family_graph_2 %>%
  mutate(family = case_when(repr < 0.35 ~ "other", 
                            TRUE ~ family), 
         repr = case_when(family == "other" ~ 15, 
                          TRUE ~ repr)) %>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = reorder(family, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Family relative abundance",
       caption = "Basal n=26 (10-Responders vs 16-Non-responders) \n Fin-neo n=24 (9-Responders vs 15-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  scale_fill_manual(values = c("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

family_graph_2 %>%
  mutate(family = case_when(repr < 0.35 ~ "other", 
                            TRUE ~ family), 
         repr = case_when(family == "other" ~ 0, 
                          TRUE ~ repr)) %>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = reorder(family, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Family relative abundance and mandard",
       caption = "Basal n=26 (10-Responders vs 16-Non-responders) \n Fin-neo n=24 (9-Responders vs 15-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  scale_fill_manual(values = c("white", "#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

genus_graph <- microbiota_long_recto %>%
  group_by(sample, moment, genus) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, genus)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  group_by(genus) %>%
  mutate(repr = sum(rel_abund)) 
genus_graph

genus_graph %>%
  mutate(genus = case_when(repr < 0.415 ~ "other", 
                           TRUE ~ genus), 
         repr = case_when(genus == "other" ~ 15, 
                          TRUE ~ repr)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = reorder(genus, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Genus relative abundance", 
       caption = "Basal n=26; Fin-neo n=24")+
  xlab("") + ylab("Relative abundance")+
  scale_fill_manual(values = c("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

genus_graph %>%
  mutate(genus = case_when(repr < 0.415 ~ "other", 
                           TRUE ~ genus), 
         repr = case_when(genus == "other" ~ 0, 
                          TRUE ~ repr)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = reorder(genus, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Genus relative abundance", 
       caption = "Basal n=26; Fin-neo n=24")+
  xlab("") + ylab("Relative abundance")+
  scale_fill_manual(values = c("white", "#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

genus_graph_2 <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, genus, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, mandard, genus)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  group_by(genus) %>%
  mutate(repr = sum(rel_abund))
genus_graph_2

genus_graph_2 %>%
  mutate(genus = case_when(repr < 0.415 ~ "other", 
                           TRUE ~ genus), 
         repr = case_when(genus == "other" ~ 15, 
                          TRUE ~ repr))%>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = reorder(genus, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Genus relative abundance",
       caption = "Basal n=26 (10-Responders vs 16-Non-responders) \n Fin-neo n=24 (9-Responders vs 15-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  scale_fill_manual(values = c("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

genus_graph_2 %>%
  mutate(genus = case_when(repr < 0.415 ~ "other", 
                           TRUE ~ genus), 
         repr = case_when(genus == "other" ~ 0, 
                          TRUE ~ repr))%>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = reorder(genus, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Genus relative abundance",
       caption = "Basal n=26 (10-Responders vs 16-Non-responders) \n Fin-neo n=24 (9-Responders vs 15-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  scale_fill_manual(values = c("white", "#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

dev.off()

species_graph <- microbiota_long_recto %>%
  group_by(sample, moment, specie) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, specie) %>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  group_by(specie) %>%
  mutate(repr = sum(rel_abund)) %>%
  mutate(specie = case_when(repr < 0.365 ~ "other", 
                           TRUE ~ specie), 
         repr = case_when(specie == "other" ~ 15, 
                          TRUE ~ repr))
species_graph

species_graph %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = reorder(specie, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Species relative abundance", 
       caption = "Basal n=26; Fin-neo n=24")+
  xlab("") + ylab("Relative abundance")+
  scale_fill_manual(values = c("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

species_graph_2 <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, specie, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(mandard, specie) %>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  group_by(specie) %>%
  mutate(repr = sum(rel_abund)) %>%
  mutate(specie = case_when(repr < 0.365 ~ "other", 
                           TRUE ~ specie), 
         repr = case_when(specie == "other" ~ 15, 
                          TRUE ~ repr))
species_graph_2

species_graph_2 %>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = reorder(specie, repr)))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Species relative abundance",
       caption = "Basal n=26 (10-Responders vs 16-Non-responders) \n Fin-neo n=24 (9-Responders vs 15-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  scale_fill_manual(values = c("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray"))+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "right", 
        legend.title = element_blank())

dev.off()


#ALPHA DIVERSITY ----

##1. Family ----
microbiota_fdiversity <- microbiota_long_recto %>%
  select(sample, moment, family, count) %>%
  drop_na(family) %>%
  group_by(sample, moment, family) %>%
  drop_na(count) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  group_by(sample) %>%
  summarize(sobs = specnumber(count),
            simpson = diversity(count, index = "simpson"),
            invsimpson = diversity(count, index = "invsimpson"),
            shannon = diversity(count, index = "shannon"),
            n = sum(count)) %>%
  left_join(metadata, by= "sample") %>%
  drop_na(moment) %>%
  pivot_longer(cols=c(sobs, simpson, invsimpson, shannon),
               names_to = "metric")

microbiota_fdiversity$mandard <- recode(microbiota_fdiversity$mandard, "1.I" = "Responders",
                                        "2.II" = "Responders",
                                        "3.III" = "Non-responders",
                                        "4.IV" = "Non-responders",
                                        "5.V" = "Non-responders")

microbiota_fdiversity$mandard <- factor(microbiota_fdiversity$mandard,
                                        levels = c("Responders", "Non-responders"))

microbiota_fdiversity$moment <- recode(microbiota_fdiversity$moment, "basal" = "Basal",
                                       "pre_surgery" = "Fin-neo")

microbiota_fdiversity$moment <- factor(microbiota_fdiversity$moment,
                                       levels = c("Basal", "Fin-neo"))


### by Moment ----
statistics_fdiversity_1 <- microbiota_fdiversity %>%
  filter(metric == "sobs") 
statistics_fdiversity_2 <- microbiota_fdiversity %>%
  filter(metric == "simpson") 
statistics_fdiversity_3 <- microbiota_fdiversity %>%
  filter(metric == "invsimpson") 
statistics_fdiversity_4 <- microbiota_fdiversity %>%
  filter(metric == "shannon") 

wilcox.test(value~moment, data=statistics_fdiversity_1)
wilcox.test(value~moment, data=statistics_fdiversity_2)
wilcox.test(value~moment, data=statistics_fdiversity_3)
wilcox.test(value~moment, data=statistics_fdiversity_4)


### by Mandard ----
####Basal ----
statistics_fdiversity_m1 <- microbiota_fdiversity %>%
  filter(moment == "Basal" & metric == "sobs") 
statistics_fdiversity_m2 <- microbiota_fdiversity %>%
  filter(moment == "Basal" & metric == "simpson") 
statistics_fdiversity_m3 <- microbiota_fdiversity %>%
  filter(moment == "Basal" & metric == "invsimpson") 
statistics_fdiversity_m4 <- microbiota_fdiversity %>%
  filter(moment == "Basal" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_fdiversity_m1)
wilcox.test(value~mandard, data=statistics_fdiversity_m2)
wilcox.test(value~mandard, data=statistics_fdiversity_m3)
wilcox.test(value~mandard, data=statistics_fdiversity_m4)

####Fin-neo ----
statistics_fdiversity_m1b <- microbiota_fdiversity %>%
  filter(moment == "Fin-neo" & metric == "sobs") 
statistics_fdiversity_m2b <- microbiota_fdiversity %>%
  filter(moment == "Fin-neo" & metric == "simpson") 
statistics_fdiversity_m3b <- microbiota_fdiversity %>%
  filter(moment == "Fin-neo" & metric == "invsimpson") 
statistics_fdiversity_m4b <- microbiota_fdiversity %>%
  filter(moment == "Fin-neo" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_fdiversity_m1b)
wilcox.test(value~mandard, data=statistics_fdiversity_m2b)
wilcox.test(value~mandard, data=statistics_fdiversity_m3b)
wilcox.test(value~mandard, data=statistics_fdiversity_m4b)


##2. Genus ----
microbiota_gdiversity <- microbiota_long_recto %>%
  select(sample, moment, genus, count) %>%
  drop_na(genus) %>%
  group_by(sample, moment, genus) %>%
  drop_na(count) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  group_by(sample)%>%
  summarize(sobs = specnumber(count),
            simpson = diversity(count, index = "simpson"),
            invsimpson = diversity(count, index = "invsimpson"),
            shannon = diversity(count, index = "shannon"),
            n = sum(count))%>%
  left_join(metadata, by= "sample") %>%
  drop_na(moment) %>%
  pivot_longer(cols=c(sobs, simpson, invsimpson, shannon),
               names_to = "metric")
microbiota_gdiversity

microbiota_gdiversity$mandard <- recode(microbiota_gdiversity$mandard, "1.I" = "Responders",
                                        "2.II" = "Responders",
                                        "3.III" = "Non-responders",
                                        "4.IV" = "Non-responders",
                                        "5.V" = "Non-responders")

microbiota_gdiversity$mandard <- factor(microbiota_gdiversity$mandard,
                                        levels = c("Responders", "Non-responders"))

microbiota_gdiversity$moment <- recode(microbiota_gdiversity$moment, "basal" = "Basal",
                                       "pre_surgery" = "Fin-neo")

microbiota_gdiversity$moment <- factor(microbiota_gdiversity$moment,
                                       levels = c("Basal", "Fin-neo"))

microbiota_gdiversity$sexo <- recode(microbiota_gdiversity$sexo, "female" = "Female",
                                       "male" = "Male")

microbiota_gdiversity$sexo <- factor(microbiota_gdiversity$sexo,
                                       levels = c("Female", "Male"))


### by Moment ----
statistics_gdiversity_1 <- microbiota_gdiversity %>%
  filter(metric == "sobs") 
statistics_gdiversity_2 <- microbiota_gdiversity %>%
  filter(metric == "simpson") 
statistics_gdiversity_3 <- microbiota_gdiversity %>%
  filter(metric == "invsimpson") 
statistics_gdiversity_4 <- microbiota_gdiversity %>%
  filter(metric == "shannon") 

wilcox.test(value~moment, data=statistics_gdiversity_1)
wilcox.test(value~moment, data=statistics_gdiversity_2)
wilcox.test(value~moment, data=statistics_gdiversity_3)
wilcox.test(value~moment, data=statistics_gdiversity_4)


### by Mandard ----
####Basal ----
statistics_gdiversity_m1 <- microbiota_gdiversity %>%
  filter(moment == "Basal" & metric == "sobs") 
statistics_gdiversity_m2 <- microbiota_gdiversity %>%
  filter(moment == "Basal" & metric == "simpson") 
statistics_gdiversity_m3 <- microbiota_gdiversity %>%
  filter(moment == "Basal" & metric == "invsimpson") 
statistics_gdiversity_m4 <- microbiota_gdiversity %>%
  filter(moment == "Basal" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_gdiversity_m1)
wilcox.test(value~mandard, data=statistics_gdiversity_m2)
wilcox.test(value~mandard, data=statistics_gdiversity_m3)
wilcox.test(value~mandard, data=statistics_gdiversity_m4)

####Fin-neo ----
statistics_gdiversity_m1b <- microbiota_gdiversity %>%
  filter(moment == "Fin-neo" & metric == "sobs") 
statistics_gdiversity_m2b <- microbiota_gdiversity %>%
  filter(moment == "Fin-neo" & metric == "simpson") 
statistics_gdiversity_m3b <- microbiota_gdiversity %>%
  filter(moment == "Fin-neo" & metric == "invsimpson") 
statistics_gdiversity_m4b <- microbiota_gdiversity %>%
  filter(moment == "Fin-neo" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_gdiversity_m1b)
wilcox.test(value~mandard, data=statistics_gdiversity_m2b)
wilcox.test(value~mandard, data=statistics_gdiversity_m3b)
wilcox.test(value~mandard, data=statistics_gdiversity_m4b)


### by Sex ----
####Basal ----
statistics_gdiversity_s1 <- microbiota_gdiversity %>%
  filter(moment == "Basal" & metric == "sobs") 
statistics_gdiversity_s2 <- microbiota_gdiversity %>%
  filter(moment == "Basal" & metric == "simpson") 
statistics_gdiversity_s3 <- microbiota_gdiversity %>%
  filter(moment == "Basal" & metric == "invsimpson") 
statistics_gdiversity_s4 <- microbiota_gdiversity %>%
  filter(moment == "Basal" & metric == "shannon") 

wilcox.test(value~sexo, data=statistics_gdiversity_s1)
wilcox.test(value~sexo, data=statistics_gdiversity_s2)
wilcox.test(value~sexo, data=statistics_gdiversity_s3)
wilcox.test(value~sexo, data=statistics_gdiversity_s4)

####Fin-neo ----
statistics_gdiversity_s1b <- microbiota_gdiversity %>%
  filter(moment == "Fin-neo" & metric == "sobs") 
statistics_gdiversity_s2b <- microbiota_gdiversity %>%
  filter(moment == "Fin-neo" & metric == "simpson") 
statistics_gdiversity_s3b <- microbiota_gdiversity %>%
  filter(moment == "Fin-neo" & metric == "invsimpson") 
statistics_gdiversity_s4b <- microbiota_gdiversity %>%
  filter(moment == "Fin-neo" & metric == "shannon") 

wilcox.test(value~sexo, data=statistics_gdiversity_s1b)
wilcox.test(value~sexo, data=statistics_gdiversity_s2b)
wilcox.test(value~sexo, data=statistics_gdiversity_s3b)
wilcox.test(value~sexo, data=statistics_gdiversity_s4b)


##3. Specie ----
microbiota_sdiversity <- microbiota_long_recto %>%
  select(sample, moment, specie, count) %>%
  drop_na(specie) %>%
  group_by(sample)%>%
  drop_na(count) %>%
  summarize(sobs = specnumber(count),
            simpson = diversity(count, index = "simpson"),
            invsimpson = diversity(count, index = "invsimpson"),
            shannon = diversity(count, index = "shannon"),
            n = sum(count))%>%
  left_join(metadata, by= "sample") %>%
  drop_na(moment) %>%
  pivot_longer(cols=c(sobs, simpson, invsimpson, shannon),
               names_to = "metric")
microbiota_sdiversity

microbiota_sdiversity$mandard <- recode(microbiota_sdiversity$mandard, "1.I" = "Responders",
                                        "2.II" = "Responders",
                                        "3.III" = "Non-responders",
                                        "4.IV" = "Non-responders",
                                        "5.V" = "Non-responders")

microbiota_sdiversity$mandard <- factor(microbiota_sdiversity$mandard,
                                        levels = c("Responders", "Non-responders"))

microbiota_sdiversity$moment <- recode(microbiota_sdiversity$moment, "basal" = "Basal",
                                       "pre_surgery" = "Fin-neo")

microbiota_sdiversity$moment <- factor(microbiota_sdiversity$moment,
                                       levels = c("Basal", "Fin-neo"))


### by Moment ----
statistics_sdiversity_1 <- microbiota_sdiversity %>%
  filter(metric == "sobs") 
statistics_sdiversity_2 <- microbiota_sdiversity %>%
  filter(metric == "simpson") 
statistics_sdiversity_3 <- microbiota_sdiversity %>%
  filter(metric == "invsimpson") 
statistics_sdiversity_4 <- microbiota_sdiversity %>%
  filter(metric == "shannon") 

wilcox.test(value~moment, data=statistics_sdiversity_1)
wilcox.test(value~moment, data=statistics_sdiversity_2)
wilcox.test(value~moment, data=statistics_sdiversity_3)
wilcox.test(value~moment, data=statistics_sdiversity_4)


### by Mandard ----
####Basal ----
statistics_sdiversity_m1 <- microbiota_sdiversity %>%
  filter(moment == "Basal" & metric == "sobs") 
statistics_sdiversity_m2 <- microbiota_sdiversity %>%
  filter(moment == "Basal" & metric == "simpson") 
statistics_sdiversity_m3 <- microbiota_sdiversity %>%
  filter(moment == "Basal" & metric == "invsimpson") 
statistics_sdiversity_m4 <- microbiota_sdiversity %>%
  filter(moment == "Basal" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_sdiversity_m1)
wilcox.test(value~mandard, data=statistics_sdiversity_m2)
wilcox.test(value~mandard, data=statistics_sdiversity_m3)
wilcox.test(value~mandard, data=statistics_sdiversity_m4)

####Fin-neo ----
statistics_sdiversity_m1b <- microbiota_sdiversity %>%
  filter(moment == "Fin-neo" & metric == "sobs") 
statistics_sdiversity_m2b <- microbiota_sdiversity %>%
  filter(moment == "Fin-neo" & metric == "simpson") 
statistics_sdiversity_m3b <- microbiota_sdiversity %>%
  filter(moment == "Fin-neo" & metric == "invsimpson") 
statistics_sdiversity_m4b <- microbiota_sdiversity %>%
  filter(moment == "Fin-neo" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_sdiversity_m1b)
wilcox.test(value~mandard, data=statistics_sdiversity_m2b)
wilcox.test(value~mandard, data=statistics_sdiversity_m3b)
wilcox.test(value~mandard, data=statistics_sdiversity_m4b)


##GRAPHICS ----

setwd("E:/TFM - NavarraBiomed/Analysis/Microbiome/Results/")
#dir.create("Graphics/")

my_comparisons <- list(c("Responders", "Non-responders"))
my_comparisons2 <- list(c("Basal", "Fin-neo"))
my_comparisons3 <- list(c("Female", "Male"))


##Alpha diversity: Family ----

pdf("Graphics_20052025/Family_alpha_div.pdf",width = 8, height = 10)

diversity_fgraph <- ggplot(microbiota_fdiversity, aes(x=moment, y=value, color = moment, fill= moment))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Basal", "Fin-neo"),
                     values = c("#F8766D", "#00BFC4"))+
  scale_fill_manual(NULL, breaks = c("Basal", "Fin-neo"),
                    values = c("#F8766D", "#00BFC4"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(caption = "no statistical differences between groups")+
  xlab("") + ylab("Family \u03b1-diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_fgraph

diversity_fgraph1 <- microbiota_fdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "Basal") %>%
  ggplot(aes(x= mandard, y = value, color = mandard, fill = mandard))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(title= "Family: basal sample",
       caption = "no statistical differences between groups", 
       y = "\u03b1-diversity index value")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_fgraph1

diversity_fgraph2 <- microbiota_fdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "Fin-neo") %>%
  ggplot(aes(x= mandard, y = value, color = mandard, fill = mandard))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(title= "Family: fin-neo sample",
       caption = "no statistical differences between groups", 
       x = "", y = "\u03b1-diversity index value")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.title.x = element_blank(),
        strip.text = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_fgraph2

dev.off()


##Alpha diversity: Genus ----

pdf("Graphics_20052025/Genus_alpha_div.pdf",width = 8, height = 10)

diversity_ggraph <- ggplot(microbiota_gdiversity, aes(x=moment, y=value, color = moment, fill= moment))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Basal", "Fin-neo"),
                     values = c("#F8766D", "#00BFC4"))+
  scale_fill_manual(NULL, breaks = c("Basal", "Fin-neo"),
                    values = c("#F8766D", "#00BFC4"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(caption = "no statistical differences between groups")+
  xlab("") + ylab("Genus \u03b1-diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_ggraph

diversity_ggraph1 <- microbiota_gdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "Basal") %>%
  ggplot(aes(x= mandard, y = value, color = mandard, fill = mandard))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(title= "Genus: basal sample",
       caption = "no statistical differences between groups", 
       x = "", y = "\u03b1-diversity index value")+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", size = 4, 
                     paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_ggraph1

diversity_ggraph2 <- microbiota_gdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "Fin-neo") %>%
  ggplot(aes(x= mandard, y = value, color = mandard, fill = mandard))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(title= "Genus: fin-neo sample",
       caption = "no statistical differences between groups", 
       x = "", y = "\u03b1-diversity index value")+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", size = 4, 
                     paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_ggraph2

diversity_ggraph3 <- microbiota_gdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "Basal") %>%
  ggplot(aes(x= sexo, y = value, color = sexo, fill = sexo))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(title= "Genus: basal sample",
       caption = "no statistical differences between groups", 
       x = "", y = "\u03b1-diversity index value")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_ggraph3

diversity_ggraph4 <- microbiota_gdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "Fin-neo") %>%
  ggplot(aes(x= sexo, y = value, color = sexo, fill = sexo))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(title= "Genus: fin-neo sample",
       caption = "no statistical differences between groups", 
       x = "", y = "\u03b1-diversity index value")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_ggraph4

dev.off()


##Alpha diversity: Specie ----

pdf("Graphics_20052025/Specie_alpha_div.pdf",width = 8, height = 10)

diversity_sgraph <- ggplot(microbiota_sdiversity, aes(x=moment, y=value, color = moment, fill= moment))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Basal", "Fin-neo"),
                     values = c("#F8766D", "#00BFC4"))+
  scale_fill_manual(NULL, breaks = c("Basal", "Fin-neo"),
                    values = c("#F8766D", "#00BFC4"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(caption = "no statistical differences between groups")+
  labs(caption = "no statistical differences between groups")+
  xlab("") + ylab("Specie \u03b1-diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 16),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 18, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph

diversity_sgraph1 <- microbiota_sdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "Basal") %>%
  ggplot(aes(x= mandard, y = value, color = mandard, fill = mandard))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(title= "Specie: basal sample",
       caption = "no statistical differences between groups", 
       x = "Mandard", y = "\u03b1-diversity index value")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 18, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph1

diversity_sgraph2 <- microbiota_sdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "Fin-neo") %>%
  ggplot(aes(x= mandard, y = value, color = mandard, fill = mandard))+
  geom_point(position = position_dodge(width = 1), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.5), width = 0.3, 
               outlier.color = "NA", fill = "NA") +
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 2, scales = "free")+
  labs(title= "Specie: fin-neo sample",
       caption = "statistically significant diferences with shannon index", 
       x = "Mandard", y = "\u03b1-diversity index value")+
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", size = 4, 
                     paired = FALSE)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 18, face = "bold"),
        axis.title.x = element_blank(), 
        strip.text = element_text(size = 16, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph2

dev.off()


#BETA DIVERSITY ----

#Rarefraction curves

my_rarefy <- function(x, sample){
  x<- x[x>0]
  sum(1-exp(lchoose(sum(x)- x, sample) - lchoose(sum(X), sample)))
}

min_n_seqs <- microbiota_long_recto %>%
  group_by(sample) %>% 
  summarize(n_seqs = sum(count)) %>%
  summarize(min = min(n_seqs), 
            min2 = min(n_seqs[n_seqs!=min(n_seqs)]), 
            min3 = -sort(-n_seqs, TRUE)[3])
min_n_seqs

setwd("E:/TFM - NavarraBiomed/Analysis/Microbiome/Results/")
png("Graphics_20052025/Rarefraction_curves_prueba.png")

#MIN
otu_rarefied <- rrarefy(b_diversity_genus, sample = min_n_seqs$min)%>%
  as_tibble(rownames= "sample") %>% 
  pivot_longer(-sample) 

rarecurve_data <- rarecurve(b_diversity_genus, step=100)

map_dfr(rarecurve_data, bind_rows) %>% 
  bind_cols(sample= rownames(b_diversity_genus),.) %>% 
  pivot_longer(-sample) %>% 
  drop_na() %>% 
  mutate(n_seqs = as.numeric(str_replace(name, "N", ""))) %>% 
  select(-name) %>%
  ggplot(aes(x=n_seqs, y=value, group=sample))+
  geom_vline(xintercept = min_n_seqs$min, color= "gray")+
  geom_line()+
  labs(title = "min = 108708 seqs (BT 871.D1)")+
  theme_classic()

#MIN2
otu_rarefied <- rrarefy(b_diversity_genus, sample = min_n_seqs$min2)%>%
  as_tibble(rownames= "sample") %>% 
  pivot_longer(-sample) 

rarecurve_data <- rarecurve(b_diversity_genus, step=100)

map_dfr(rarecurve_data, bind_rows) %>% 
  bind_cols(sample= rownames(b_diversity_genus),.) %>% 
  pivot_longer(-sample) %>% 
  drop_na() %>% 
  mutate(n_seqs = as.numeric(str_replace(name, "N", ""))) %>% 
  select(-name) %>%
  ggplot(aes(x=n_seqs, y=value, group=sample))+
  geom_vline(xintercept = min_n_seqs$min2, color= "gray")+
  geom_line()+
  labs(title = "min2 = 196805 seqs (BT 892.D1)")+
  theme_classic()

dev.off()

microbiota_gdiversity_r <- otu_rarefied %>%
  group_by(sample)%>%
  summarize(sobs = specnumber(value),
            simpson = diversity(value, index = "simpson"),
            invsimpson = diversity(value, index = "invsimpson"),
            shannon = diversity(value, index = "shannon"),
            n = sum(value))%>%
  left_join(metadata, by= "sample") %>%
  drop_na(moment) %>%
  pivot_longer(cols=c(sobs, simpson, invsimpson, shannon),
               names_to = "metric")
microbiota_gdiversity_r


##1. Genus ----

### by Moment ----
b_diversity_genus <- microbiota_long_recto %>%
  select(sample, genus, count, moment) %>%
  drop_na(genus) %>%
  group_by(sample, moment, genus) %>%
  summarize(count = sum(count), .groups = "drop")  %>%
  select(genus, sample, count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total >= 108708) %>%
  group_by(genus) %>%
  mutate(total = sum(count))%>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>%
  pivot_wider(names_from = genus, values_from = count) %>%
  as.data.frame() %>%
  mutate_if(is.numeric, ~replace(., is.na(.), 0))
b_diversity_genus

rownames(b_diversity_genus)<-b_diversity_genus$sample
b_diversity_genus <- b_diversity_genus[,-1]
b_diversity_genus <- as.matrix(b_diversity_genus)


#Bray distances with rarefraction
set.seed(19082017)
bray_distance_genus <- avgdist(b_diversity_genus, dmethod= "bray", sample = 108708)

set.seed(1)
nmds_genus <- metaMDS(bray_distance_genus) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_genus <- inner_join(metadata, nmds_genus)

metadata_nmds_genus <- metadata_nmds_genus %>% select(-c("mandard"))
metadata_nmds_genus$moment <- as.factor(metadata_nmds_genus$moment)

centroid_genus <- metadata_nmds_genus %>%
  group_by(moment) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#Permanova analysis
test1 <- adonis2(bray_distance_genus~metadata_nmds_genus$moment)
test1

#To see if there is differences in the dispersion of our data -> NO
bd1 <- betadisper(bray_distance_genus, metadata_nmds_genus$moment)
anova(bd1)
permutest(bd1)


### by Mandard ----
####Basal ----
b_diversity_genus_b <- microbiota_long_recto %>%
  filter(moment == "basal") %>%
  select(sample, genus, count) %>%
  drop_na(genus) %>%
  group_by(sample, genus) %>%
  summarize(count = sum(count), .groups = "drop")  %>%
  select(genus, sample, count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total > 108708) %>%
  group_by(genus) %>%
  mutate(total = sum(count))%>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>%
  pivot_wider(names_from = genus, values_from = count) %>%
  as.data.frame() %>%
  mutate_if(is.numeric, ~replace(., is.na(.), 0))
b_diversity_genus_b

rownames(b_diversity_genus_b)<-b_diversity_genus_b$sample
b_diversity_genus_b <- b_diversity_genus_b[,-1]
b_diversity_genus_b <- as.matrix(b_diversity_genus_b)

#Bray distances with rarefraction
set.seed(19082017)
bray_distance_genus_b <- avgdist(b_diversity_genus_b, dmethod= "bray", sample = 108708)

set.seed(1)
nmds_genus_b <- metaMDS(bray_distance_genus_b) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_genus_b <- inner_join(metadata, nmds_genus_b)

metadata_nmds_genus_b <- metadata_nmds_genus_b %>% 
  select(-c("moment")) %>%
  drop_na(mandard)

metadata_nmds_genus_b$mandard <- as.character(metadata_nmds_genus_b$mandard)

metadata_nmds_genus_b$mandard <- factor(metadata_nmds_genus_b$mandard, 
                                       levels = c("Responders", "Non-responders"))

centroid_genus_b <- metadata_nmds_genus_b %>%
  group_by(mandard) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

metadata_nmds_genus_b$sexo <- as.factor(metadata_nmds_genus_b$sexo)

metadata_nmds_genus_b$sexo <- recode(metadata_nmds_genus_b$sexo, "mujer" = "female",
                                    "varon" = "male")

centroid_genus_b_sexo <- metadata_nmds_genus_b %>%
  group_by(sexo) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#Permanova analysis
test2 <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$mandard)
test2 

#Mandard*Sexo interaction
test2_int <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$mandard*metadata_nmds_genus_b$sexo)
test2_int

#Adjusting by sex
test2_sex <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$mandard+metadata_nmds_genus_b$sexo)
test2_sex

#To see if there is differences in the dispersion of our data -> NO
bd2 <- betadisper(bray_distance_genus_b, metadata_nmds_genus_b$mandard)
anova(bd2)
permutest(bd2)

####Fin-neo ----
b_diversity_genus_f <- microbiota_long_recto %>%
  filter(moment == "pre_surgery") %>%
  select(sample, genus, count) %>%
  drop_na(genus) %>%
  group_by(sample, genus) %>%
  summarize(count = sum(count), .groups = "drop")  %>%
  select(genus, sample, count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total > 108708) %>%
  group_by(genus) %>%
  mutate(total = sum(count))%>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>%
  pivot_wider(names_from = genus, values_from = count) %>%
  as.data.frame() %>%
  mutate_if(is.numeric, ~replace(., is.na(.), 0))
b_diversity_genus_f

rownames(b_diversity_genus_f)<-b_diversity_genus_f$sample
b_diversity_genus_f <- b_diversity_genus_f[,-1]
b_diversity_genus_f <- as.matrix(b_diversity_genus_f)

#Bray distances with rarefraction
set.seed(19082017)
bray_distance_genus_f <- avgdist(b_diversity_genus_f, dmethod= "bray", sample = 108708)

set.seed(1)
nmds_genus_f <- metaMDS(bray_distance_genus_f) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_genus_f <- inner_join(metadata, nmds_genus_f)

metadata_nmds_genus_f <- metadata_nmds_genus_f %>% 
  select(-c("moment")) %>%
  drop_na(mandard)

metadata_nmds_genus_f$mandard <- as.character(metadata_nmds_genus_f$mandard)

metadata_nmds_genus_f$mandard <- factor(metadata_nmds_genus_f$mandard, 
                                       levels = c("Responders", "Non-responders"))

centroid_genus_f <- metadata_nmds_genus_f %>%
  group_by(mandard) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

metadata_nmds_genus_f$sexo <- as.factor(metadata_nmds_genus_f$sexo)

metadata_nmds_genus_f$sexo <- recode(metadata_nmds_genus_f$sexo, "mujer" = "female",
                                    "varon" = "male")

centroid_genus_f_sexo <- metadata_nmds_genus_f %>%
  group_by(sexo) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#Permanova analysis
test3 <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$mandard)
test3 

#Mandard*Sexo interaction
test3_int <- adonis2(b_diversity_genus_f~metadata_nmds_genus_f$mandard*metadata_nmds_genus_f$sexo)
test3_int

#Adjusting by sex
test3_sex <- adonis2(b_diversity_genus_f~metadata_nmds_genus_f$mandard+metadata_nmds_genus_f$sexo)
test3_sex

#To see if there is differences in the dispersion of our data -> NO
bd3 <- betadisper(bray_distance_genus_f, metadata_nmds_genus_f$mandard)
anova(bd3)
permutest(bd3)


##2. Specie ----

### by Moment ----
b_diversity_species <- microbiota_long_recto %>%
  select(sample,otu,count) %>%
  group_by(sample) %>%
  drop_na(count) %>%
  mutate(total = sum(count)) %>%
  filter(total >= 108708) %>%
  group_by(otu) %>%
  mutate(total = sum(count)) %>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>% 
  pivot_wider(names_from = otu, values_from = count, names_prefix = "otu") %>%
  as.data.frame() %>%
  mutate_if(is.numeric, ~replace(., is.na(.), 0))
b_diversity_species

rownames(b_diversity_species)<-b_diversity_species$sample
b_diversity_species <- b_diversity_species[,-1]
b_diversity_species <- as.matrix(b_diversity_species)

#Bray distances with rarefraction
set.seed(19082017)
bray_distance_species <- avgdist(b_diversity_species, dmethod= "bray", sample = 108708)

set.seed(1)
nmds_species <- metaMDS(bray_distance_species) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_species <- inner_join(metadata, nmds_species)

metadata_nmds_species <- metadata_nmds_species %>% select(-c("mandard"))
metadata_nmds_species$moment <- as.factor(metadata_nmds_species$moment)

centroid_species <- metadata_nmds_species %>%
  group_by(moment) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#Permanova analysis
test4 <- adonis2(bray_distance_species~metadata_nmds_species$moment)
test4

#To see if there is differences in the dispersion of our data -> NO
bd4 <- betadisper(bray_distance_species, metadata_nmds_species$moment)
anova(bd4)
permutest(bd4)


### by Mandard ----
####Basal ----
b_diversity_species_b <- microbiota_long_recto %>%
  filter(moment == "basal") %>% 
  drop_na(mandard)%>%
  select(sample,otu,count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total >= 108708) %>%
  group_by(otu) %>%
  mutate(total = sum(count)) %>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>% 
  pivot_wider(names_from = otu, values_from = count, names_prefix = "otu") %>%
  as.data.frame() %>%
  mutate_if(is.numeric, ~replace(., is.na(.), 0))
b_diversity_species_b

rownames(b_diversity_species_b)<-b_diversity_species_b$sample
b_diversity_species_b <- b_diversity_species_b[,-1]
b_diversity_species_b <- as.matrix(b_diversity_species_b)

#Bray distances with rarefraction
set.seed(19082017)
bray_distance_species_b <- avgdist(b_diversity_species_b, dmethod= "bray", sample = 108708)

set.seed(1)
nmds_species_b <- metaMDS(bray_distance_species_b) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_species_b <- inner_join(metadata, nmds_species_b)

metadata_nmds_species_b <- metadata_nmds_species_b %>% 
  select(-c("moment")) %>%
  drop_na(mandard)

metadata_nmds_species_b$mandard <- as.character(metadata_nmds_species_b$mandard)

metadata_nmds_species_b$mandard <- recode(metadata_nmds_species_b$mandard, "1.I" = "Responders",
                            "2.II" = "Responders",
                            "3.III" = "Non-responders",
                            "4.IV" = "Non-responders",
                            "5.V" = "Non-responders")

metadata_nmds_species_b$mandard <- factor(metadata_nmds_species_b$mandard,
                            levels = c("Responders", "Non-responders"))

centroid_b_species <- metadata_nmds_species_b %>%
  group_by(mandard) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

metadata_nmds_species_b$sexo <- as.factor(metadata_nmds_species_b$sexo)

metadata_nmds_species_b$sexo <- recode(metadata_nmds_species_b$sexo, "female" = "female",
                                      "male" = "male")

centroid_b_species_sexo <- metadata_nmds_species_b %>%
  group_by(sexo) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#Permanova analysis
test5 <- adonis2(b_diversity_species_b~metadata_nmds_species_b$mandard)
test5 

#Mandard*Sexo interaction
test5_int <- adonis2(b_diversity_species_b~metadata_nmds_species_b$mandard*metadata_nmds_species_b$sexo)
test5_int

#Adjusting by sex
test5_sex <- adonis2(b_diversity_species_b~metadata_nmds_species_b$mandard+metadata_nmds_species_b$sexo)
test5_sex

#To see if there is differences in the dispersion of our data -> NO
bd5 <- betadisper(bray_distance_species_b, metadata_nmds_species_b$mandard)
anova(bd5)
permutest(bd5)

####Fin-neo ----
b_diversity_species_f <- microbiota_long_recto %>%
  filter(moment == "pre_surgery") %>% 
  select(sample,otu,count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total >= 108708) %>%
  group_by(otu) %>%
  mutate(total = sum(count)) %>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>% 
  pivot_wider(names_from = otu, values_from = count, names_prefix = "otu") %>%
  as.data.frame() %>%
  mutate_if(is.numeric, ~replace(., is.na(.), 0))
b_diversity_species_f

rownames(b_diversity_species_f)<-b_diversity_species_f$sample
b_diversity_species_f <- b_diversity_species_f[,-1]
b_diversity_species_f <- as.matrix(b_diversity_species_f)


#Calcular distancias con refracción
set.seed(19082017)
bray_distance_species_f <- avgdist(b_diversity_species_f, dmethod= "bray", sample = 108708)

set.seed(1)
nmds_species_f <- metaMDS(bray_distance_species_f) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_species_f <- inner_join(metadata, nmds_species_f)

metadata_nmds_species_f <- metadata_nmds_species_f %>% 
  select(-c("moment")) %>%
  drop_na(mandard)

metadata_nmds_species_f$mandard <- as.character(metadata_nmds_species_f$mandard)

metadata_nmds_species_b$mandard <- as.character(metadata_nmds_species_b$mandard)

metadata_nmds_species_b$mandard <- recode(metadata_nmds_species_b$mandard, "1.I" = "Responders",
                                          "2.II" = "Responders",
                                          "3.III" = "Non-responders",
                                          "4.IV" = "Non-responders",
                                          "5.V" = "Non-responders")

metadata_nmds_species_b$mandard <- factor(metadata_nmds_species_b$mandard,
                                          levels = c("Responders", "Non-responders"))

centroid_f_species <- metadata_nmds_species_f %>%
  group_by(mandard) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

metadata_nmds_species_b$sexo <- as.factor(metadata_nmds_species_b$sexo)

metadata_nmds_species_b$sexo <- recode(metadata_nmds_species_b$sexo, "female" = "female",
                                       "male" = "male")

centroid_f_species_sexo <- metadata_nmds_species_f %>%
  group_by(sexo) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#Permanova analysis
test6 <- adonis2(b_diversity_species_f~metadata_nmds_species_f$mandard)
test6 

#Mandard*Sexo interaction
test6_int <- adonis2(b_diversity_species_f~metadata_nmds_species_f$mandard*metadata_nmds_species_f$sexo)
test6_int

#Adjusting by sex
test6_sex <- adonis2(b_diversity_species_f~metadata_nmds_species_f$mandard+metadata_nmds_species_f$sexo)
test6_sex

#To see if there is differences in the dispersion of our data -> YES
bd6 <- betadisper(bray_distance_species_f, metadata_nmds_species_f$mandard)
anova(bd6)
permutest(bd6)



##GRAPHICS ----

setwd("E:/TFM - NavarraBiomed/Analysis/Microbiome/Results/")
#dir.create("Graphics/")

##NMDS Beta diversity: Genus ----

pdf("Graphics_20052025/Genus_beta_div_NMDS.pdf",width = 8, height = 6)

metadata_nmds_genus %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= moment))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus, size=5, shape =21, color="black",
             aes(fill=moment), show.legend = FALSE) +
  labs(title= "NMDS: Genus b-diversity by moment", caption = "Permanova test p = 0.004")+
  scale_color_manual(values = c("#F8766D", "#00BFC4"), labels = c("Basal", "Fin-neo"))+  
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_blank(),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15), 
        plot.caption = element_text(size = 12, face= "bold"))

metadata_nmds_genus_b %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= sexo))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus_b_sexo, size=5, shape =21, color="black",
             aes(fill=sexo), show.legend = FALSE) +
  labs(title= "NMDS: Genus b-diversity in basal sample")+
  scale_color_manual(values = c("darkorchid1", "darkorange"), labels = c("Female", "Male"))+
  scale_fill_manual(values = c("darkorchid1", "darkorange"))+  
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_blank(),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

metadata_nmds_genus_f %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= sexo))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus_f_sexo, size=5, shape =21, color="black",
             aes(fill=sexo), show.legend = FALSE) +
  labs(title= "NMDS: Genus b-diversity in fin-neo sample")+
  scale_color_manual(values = c("darkorchid1", "darkorange"), labels = c("Female", "Male"))+
  scale_fill_manual(values = c("darkorchid1", "darkorange"))+  
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_blank(),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

metadata_nmds_genus_b %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= mandard))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus_b, size=5, shape =21, color="black",
             aes(fill=mandard), show.legend = FALSE) +
  scale_color_manual(values = c("chartreuse4", "red"))+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title= "NMDS: Genus b-diversity in basal sample")+
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_blank(),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

metadata_nmds_genus_f %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= mandard))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus_f, size=5, shape =21, color="black",
             aes(fill=mandard), show.legend = FALSE) +
  scale_color_manual(values = c("chartreuse4", "red"))+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title= "NMDS: Genus b-diversity in fin-neo sample")+
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_blank(),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

dev.off()


##MNDS Beta diversity: Specie ----

pdf("Graphics/Specie_beta_div_NMDS.pdf",width = 8, height = 6)

metadata_nmds_species %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= moment))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_species, size=5, shape =21, color="black",
             aes(fill=moment), show.legend = FALSE) +
  labs(title= "NMDS: Genus b-diversity by moment", color = "Moment")+
  scale_color_manual(values = c("#F8766D", "#00BFC4"), labels = c("Basal", "Fin-neo"))+  
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_text(size = 14),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

metadata_nmds_species_b %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= sexo))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_b_species_sexo, size=5, shape =21, color="black",
             aes(fill=sexo), show.legend = FALSE) +
  labs(title= "NMDS: Genus b-diversity in basal sample", color = "Sex")+
  scale_color_manual(values = c("#CD6889", "#698B22"), labels = c("Female", "Male"))+
  scale_fill_manual(values = c("#CD6889", "#698B22"))+  
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_text(size = 14),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

metadata_nmds_species_f %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= sexo))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_f_species_sexo, size=5, shape =21, color="black",
             aes(fill=sexo), show.legend = FALSE) +
  labs(title= "NMDS: Genus b-diversity in fin-neo sample", color = "Sex")+
  scale_color_manual(values = c("#CD6889", "#698B22"), labels = c("Female", "Male"))+
  scale_fill_manual(values = c("#CD6889", "#698B22"))+  
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_text(size = 14),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

metadata_nmds_species_b %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= mandard))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_b_species, size=5, shape =21, color="black",
             aes(fill=mandard), show.legend = FALSE) +
  scale_color_manual(values = c("chartreuse4", "red"))+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title= "NMDS: Genus b-diversity in basal sample", color = "Mandard")+
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_text(size = 14),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

metadata_nmds_species_f %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= mandard))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_f_species, size=5, shape =21, color="black",
             aes(fill=mandard), show.legend = FALSE) +
  scale_color_manual(values = c("chartreuse4", "red"))+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title= "NMDS: Genus b-diversity in fin-neo sample", color = "Mandard")+
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_text(size = 14),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15))

dev.off()


#GENUS COMPARISONS ----

## by Moment ----
genus_composite_moment <- microbiota_long_recto %>%
  group_by(sample, moment, genus) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count))

sig_genus_moment <- genus_composite_moment %>%
  group_by(genus) %>%
  filter(all(levels(moment) %in% moment)) %>%
  ungroup() %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~moment, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value<= 0.01) %>%
  select(genus, p.value, p.adjust) 
sig_genus_moment


## by Mandard ----
####Basal ----
genus_composite_mandard_b <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, genus, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count))

sig_genus_mandard_b <- genus_composite_mandard_b %>%
  filter(moment == "basal") %>%
  group_by(genus) %>%
  filter(all(levels(mandard) %in% mandard)) %>%
  ungroup() %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value <= 0.01) %>%
  select(genus, p.value, p.adjust)
sig_genus_mandard_b

####Fin-neo ----
genus_composite_mandard_f <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, genus, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count))

sig_genus_mandard_f <- genus_composite_mandard_f %>%
  filter(moment == "pre_surgery") %>%
  group_by(genus) %>%
  filter(all(levels(mandard) %in% mandard)) %>%
  ungroup() %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value <= 0.01) %>%
  select(genus, p.value, p.adjust)
sig_genus_mandard_f

## by Sex ----
####Basal ----
genus_composite_sex_b <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, genus, sexo) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, sexo) %>%
  mutate(rel_abund = count/sum(count))

sig_genus_sex_b <- genus_composite_sex_b %>%
  filter(moment == "basal") %>%
  group_by(genus) %>%
  filter(all(levels(sexo) %in% sexo)) %>%
  ungroup() %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~sexo, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value <= 0.01) %>%
  select(genus, p.value, p.adjust)
sig_genus_sex_b

####Fin-neo ----
genus_composite_sex_f <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, genus, sexo) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, sexo) %>%
  mutate(rel_abund = count/sum(count))

sig_genus_sex_f <- genus_composite_sex_f %>%
  filter(moment == "pre_surgery") %>%
  group_by(genus) %>%
  filter(all(levels(sexo) %in% sexo)) %>%
  ungroup() %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~sexo, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value <= 0.01) %>%
  select(genus, p.value, p.adjust)
sig_genus_sex_f

##GRAPHICS ----

setwd("E:/TFM - NavarraBiomed/Analysis/Microbiome/Results/")
#dir.create("Graphics/")

pdf("Graphics_20052025/Genus_comparisons_moment.pdf", width = 10, height = 6)

genus_composite_moment %>%
  inner_join(sig_genus_moment, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"), 
         moment = case_when(moment == "basal" ~ "Basal", 
                            moment == "pre_surgery" ~ "Fin-neo")) %>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= moment, fill= moment)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  #facet_wrap(~genus, scales ="free", ncol = 6)+
    labs(title= "Distinctive genus by moment",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Basal", "Fin-neo"),
                     values = c("#F8766D", "#00BFC4"))+
  scale_fill_manual(NULL, breaks = c("Basal", "Fin-neo"),
                    values = c("#F8766D", "#00BFC4"))+
  labs(x = NULL, y= "Relative abundance")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = 0.6) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_moment %>%
  inner_join(sig_genus_moment, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"), 
         moment = case_when(moment == "basal" ~ "Basal", 
                            moment == "pre_surgery" ~ "Fin-neo")) %>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= moment, fill= moment)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  #facet_wrap(~genus, scales ="free", ncol = 6)+
  labs(title= "Distinctive genus by moment",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Basal", "Fin-neo"),
                     values = c("#F8766D", "#00BFC4"))+
  scale_fill_manual(NULL, breaks = c("Basal", "Fin-neo"),
                    values = c("#F8766D", "#00BFC4"))+
  labs(x = NULL, y= "Relative abundance")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = c(0.6, 0.3, 0.5)) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_mandard_b %>%
  filter(moment == "basal") %>%
  inner_join(sig_genus_mandard_b, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"))%>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= mandard, fill= mandard)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive genus by mandard: Basal sample",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  labs(x = NULL, y="Relative abundance")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = 1) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_mandard_f %>%
  filter(moment == "pre_surgery") %>%
  inner_join(sig_genus_mandard_f, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"))%>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= mandard, fill= mandard)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive genus by mandard: Fin-neo sample",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  labs(x = NULL, y="Relative abundance")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = 0.9) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_mandard_f %>%
  filter(moment == "pre_surgery") %>%
  inner_join(sig_genus_mandard_f, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"))%>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= mandard, fill= mandard)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive genus by mandard: Fin-neo sample",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  labs(x = NULL, y="Relative abundance")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = c(0.9, -0.4)) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_sex_b %>%
  filter(moment == "basal") %>%
  inner_join(sig_genus_sex_b, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"), 
         sexo = case_when(sexo == "female" ~ "Female", 
                          sexo == "male" ~ "Male"))%>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= sexo, fill= sexo)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive genus by sex: Basal sample",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  labs(x = NULL, y="Relative abundance")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = 1.5) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_sex_b %>%
  filter(moment == "basal") %>%
  inner_join(sig_genus_sex_b, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"), 
         sexo = case_when(sexo == "female" ~ "Female", 
                          sexo == "male" ~ "Male"))%>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= sexo, fill= sexo)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive genus by sex: Basal sample",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  labs(x = NULL, y="Relative abundance")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = c(-0.1, 1.5)) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_sex_f %>%
  filter(moment == "pre_surgery") %>%
  inner_join(sig_genus_sex_f, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"), 
         sexo = case_when(sexo == "female" ~ "Female", 
                          sexo == "male" ~ "Male"))%>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= sexo, fill= sexo)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive genus by sex: Fin-neo sample",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  labs(x = NULL, y="Relative abundance (%)")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = 1.1) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12, angle = 15, vjust = 0.65),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_sex_f %>%
  filter(moment == "pre_surgery") %>%
  inner_join(sig_genus_sex_f, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"), 
         sexo = case_when(sexo == "female" ~ "Female", 
                          sexo == "male" ~ "Male"))%>%
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= sexo, fill= sexo)) +
  geom_point(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive genus by sex: Fin-neo sample",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Female", "Male"),
                     values = c("darkorchid1", "darkorange"))+
  scale_fill_manual(NULL, breaks = c("Female", "Male"),
                    values = c("darkorchid1", "darkorange"))+
  labs(x = NULL, y="Relative abundance (%)")+
  stat_compare_means(method = "wilcox.test", paired = FALSE, size = 5, 
                     label = "p.signif", label.y = c(0.3, 0.2, 1.1, 0.7)) +
  theme_classic()+
  theme(axis.text.x = element_markdown(size= 12, angle = 15, vjust = 0.65),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

dev.off()
