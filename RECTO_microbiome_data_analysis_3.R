#ANÁLISIS DE ANA ELSA
#Microbiome data analysis
#Patients included: mandard + microbiota 
#Good response (mandard I y pacientes con seguimiento >2a sin recaída) vs Bad response (mandard II-V y pacientes con recaida
#o mala respuesta)
#Date: 10/24/2025

#install.packages("data.table")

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
library(gtsummary)
library(data.table)
library(purrr)
library(here)



#Load excels, recode and unify ----

##Microbiota dataset-----

microbiota_long_nofilter <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "microbiota_long_nofilter", col_names = TRUE)


microbiota1 <- read_xlsx(
  here("Docs_extra", "Microbiota", "all_taxonomies_tanda1.xlsx"), sheet = "level_6",
                         col_names = TRUE)

microbiota2 <- read_xlsx(
  here("Docs_extra", "Microbiota", "20250321_16S_all_taxonomies_tanda2.xlsx"), sheet = "level_6",
                         col_names = TRUE)

microbiota3 <- read_csv(
  here("Docs_extra", "Microbiota", "level-6_tanda3.csv"),
                        col_names = TRUE)

microbiota3 <- microbiota3 %>% 
  select(-c("Index", "Project", "Sample", "Response", "Sex", "Early", "Early-tumor", "Batch")) %>% 
  pivot_longer(cols = -c(index), names_to = "taxonomy", values_to = "count") %>% 
  pivot_wider(names_from = index, values_from = count)



microbiota <- microbiota1 %>% 
  full_join(microbiota2, by = "taxonomy") %>% 
  full_join(microbiota3, by = "taxonomy")

microbiota <- microbiota %>%
  mutate(taxonomy2 = taxonomy) %>%
  separate(taxonomy, into=c("kingdom", "phylum", "class", "order", "family", "genus"), sep= ";") %>%
  mutate(phylum = str_replace_all(phylum, "p__", ""),
         phylum = replace(phylum, phylum == "", NA),
         class = str_replace_all(class, "c__", ""),
         class = replace(class, class == "", NA),
         order = str_replace_all(order, "o__", ""),
         order = replace(order, order == "", NA),
         family = str_replace_all(family, "f__", ""),
         family = replace(family, family == "", NA),
         genus = str_replace_all(genus, "g__", ""),
         genus = replace(genus, genus == "", NA)) %>%
  drop_na(phylum)

microbiota <- microbiota %>% 
  mutate(order = coalesce(order, taxonomy2),
         order = str_replace_all(order,".*c__", ""),
         order = str_replace_all(order, ";o__;f__;g__", "_unclassified"),
         family = coalesce(family, taxonomy2),
         family = str_replace_all(family,".*o__", ""),
         family = str_replace_all(family, ";f__;g__", "_unclassified"),
         genus = coalesce(genus, taxonomy2),
         genus = str_replace_all(genus, ".*f__", ""),
         genus = str_replace_all(genus, ";g__", "_unclassified"),
         family = replace(family, family == "_unclassified", NA),
         genus = replace(genus, genus == "_unclassified", NA),
         otu = row_number()) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 

##Metadata dataset----


metadata <- read_xlsx(
  here("Docs_extra", "Microbiota", "Metadata_microbiome.xlsx"), sheet = "Metadata",
                       col_names = TRUE)

metadata$repetida[is.na(metadata$repetida)] = "no"


metadata_clinicas <- read_xlsx(
  here("Datasets", "Recto_analisis.xlsx"), sheet = "recto_DB", col_names = TRUE)



metadata_clinicas <- metadata_clinicas %>%
  select(codigo_BB, mandard, sexo) 

metadata <- metadata %>% 
  filter(repetida != "si") %>%
  drop_na(codigo_BB) %>% 
  select(-c(record_id, repetida)) %>% 
  inner_join(metadata_clinicas, by = "codigo_BB") %>% 
  drop_na(mandard)

metadata %>% 
  count(moment, mandard)

##Microbiota full dataset----

microbiota_long <- 
  microbiota %>%  
  select(-c(taxonomy2, kingdom)) %>%
  pivot_longer(
    cols = -c(otu, phylum, class, order, family, genus), names_to= "sample", values_to = "count") %>% 
  inner_join(metadata, by = "sample")


microbiota_long_nofilter <-
  microbiota_long %>%
  drop_na(genus) %>% 
  drop_na(mandard) %>% 
  #mutate_if(is.numeric, ~replace(., is.na(.), 0)) %>% 
  group_by(moment, otu) %>% 
  mutate(count2 = sum(count)) %>% 
  filter(count2 > 0) %>% 
  ungroup() %>%
  arrange(count2)

microbiota_long_nofilter_wide_basal <- microbiota_long_nofilter %>% 
  filter(moment == "basal") %>% 
  select(phylum, class, order, family, genus, sample, count) %>% 
  pivot_wider(names_from = sample, values_from = count) 

microbiota_long_nofilter_wide_PT <- microbiota_long_nofilter %>% 
  filter(moment == "pre_surgery") %>% 
  select(phylum, class, order, family, genus, sample, count) %>% 
  pivot_wider(names_from = sample, values_from = count)


quitadas <-
  microbiota_long %>%
  drop_na(genus) %>% 
  drop_na(mandard) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) %>% 
  group_by(moment, otu) %>% 
  mutate(count2 = sum(count)) %>% 
  filter(count2 == 0) %>% 
  ungroup() 



#Con los filtros aplicados basales tenemos una n=32 y pre-surgery n=28

count_genus <-
  microbiota_long_nofilter %>%
  filter(count > 0) %>% 
  group_by(moment, genus) %>% 
  summarise(repeated = n()) %>% 
  mutate(repeated_per = case_when(moment == "basal" ~ (repeated/32)*100,
                                  moment == "pre_surgery" ~ (repeated/28)*100)) %>% 
  mutate(repeated_per = round(repeated_per, digits = 2)) %>% 
  select(-c(repeated)) 


##MIcrobiota filtrada-------

microbiota_long_filter <- 
  microbiota_long_nofilter %>% 
  left_join(count_genus, by = c("moment", "genus")) %>% 
  filter(repeated_per > 10)


microbiota_long_menos10por <- 
  microbiota_long_nofilter %>% 
  left_join(count_genus, by = c("moment", "genus")) %>% 
  filter(repeated_per < 10)


microbiota_long_filter_wide_basal <- microbiota_long_filter %>% 
  filter(moment == "basal") %>% 
  select(phylum, class, order, family, genus, otu, sample, count) %>% 
  pivot_wider(names_from = sample, values_from = count) 

microbiota_long_filter_wide_PT <- microbiota_long_filter %>% 
  filter(moment == "pre_surgery") %>% 
  select(phylum, class, order, family, genus, otu, sample, count) %>% 
  pivot_wider(names_from = sample, values_from = count) 

microbiota_long_menos10por_wide_basal <- microbiota_long_menos10por %>% 
  filter(moment == "basal") %>% 
  select(phylum, class, order, family, genus, otu, sample, count) %>% 
  pivot_wider(names_from = sample, values_from = count) 

microbiota_long_menos10por_wide_PT <- microbiota_long_menos10por %>% 
  filter(moment == "pre_surgery") %>% 
  select(phylum, class, order, family, genus, otu, sample, count) %>% 
  pivot_wider(names_from = sample, values_from = count) 


##Basal_presurgery------

###Este código es para guardar solo aquellas muestras que tienen secuenciadas las dos muestras. 


repeated <- metadata %>% 
  drop_na(mandard) %>% 
  count(codigo_BB, mandard) %>% 
  filter(n== 2) %>% 
  print(n=50)

microbiota_response <- microbiota_long %>% 
  drop_na(genus) %>% 
  drop_na(mandard) %>% 
  group_by(otu) %>% 
  mutate(count2 = sum(count)) %>% 
  filter(count2 > 0) %>% 
  ungroup() %>%
  arrange(count2)

Response_nofilter <-
  microbiota_response %>%
  inner_join(repeated, by = "codigo_BB") %>% 
  select(-mandard.y) %>% 
  rename(mandard = mandard.x)

Response_nofilter_wide <- Response_nofilter %>% 
  select(-c(codigo_BB, moment, mandard, sexo, count2, n)) %>% 
  pivot_wider(names_from = sample, values_from = count) 
  

#Con los filtros aplicados tenemos una n de 60 muestras secuenciadas (basales = 32 y post-tratamiento = 28)

count_genus_response <-
  microbiota_response  %>%
  filter(count > 0) %>% 
  group_by(genus) %>% 
  summarise(repeated = n()) %>% 
  mutate(repeated_per = (repeated/60)*100) %>% 
  mutate(repeated_per = round(repeated_per, digits = 2)) %>% 
  select(-c(repeated)) 

##MIcrobiota filtrada-------

microbiota_long_filter_response <- 
  microbiota_response %>% 
  left_join(count_genus_response, by = "genus") %>% 
  filter(repeated_per > 10)

Response_filter <- microbiota_long_filter_response %>% 
  inner_join(repeated, by = "codigo_BB") %>% 
  select(-mandard.y) %>% 
  rename(mandard = mandard.x)

Response_filter_wide <- Response_filter %>% 
  select(-c(codigo_BB, moment, mandard, sexo, count2, n, repeated_per)) %>% 
  pivot_wider(names_from = sample, values_from = count)

#ANALISYS--------

##Curvas rarefacción----

#En filtrando aquellas muestras con menos de 1M de lecturas

b_diversity_genus <- microbiota_long_nofilter %>%
  select(sample,otu,count) %>%
  group_by(sample) %>% 
  mutate(total_count = sum(count)) %>% 
  filter(total_count <= 1000000) %>% 
  group_by(otu) %>%
  mutate(total = sum(count)) %>% 
  filter(total != 0) %>%
  ungroup() %>%
  select(-c(total, total_count)) %>% 
  pivot_wider(names_from = otu, values_from = count, names_prefix = "otu", values_fill = 0) %>%
  as.data.frame()


rownames(b_diversity_genus)<-b_diversity_genus$sample
b_diversity_genus <- b_diversity_genus[,-1]
b_diversity_genus <- as.matrix(b_diversity_genus)

min_n_seqs <- microbiota_long_nofilter %>%
  group_by(sample) %>% 
  dplyr::summarize(n_seqs = sum(count)) %>% 
  dplyr::summarize(min = min(n_seqs)) %>% 
  pull(min)

otu_rarefied <- rrarefy(b_diversity_genus, sample = min_n_seqs)%>%
  as_tibble(rownames= "sample") %>% 
  pivot_longer(-sample) 

rarecurve(b_diversity_genus, step=100)

#BETA DIVERSITY DATASETS----------

n_seqs <- microbiota_long_nofilter %>%
  group_by(sample) %>% 
  dplyr::summarize(n_seqs = sum(count)) %>% 
  arrange(n_seqs)%>% 
  print(n=57)

#118455 --- basal; 378896 ---- pre-surgery

##Basal -------

b_diversity_genus_b <- microbiota_long_nofilter %>%
  filter(moment == "basal") %>%
  ungroup() %>% 
  select(sample, genus, count) %>%
  pivot_wider(names_from = genus, values_from = count, names_prefix = "otu", values_fill = 0) %>% 
  as.data.frame()

rownames(b_diversity_genus_b)<-b_diversity_genus_b$sample
b_diversity_genus_b <- b_diversity_genus_b[,-1]
b_diversity_genus_b <- as.matrix(b_diversity_genus_b)

#Bray distances with rarefraction: el número de lecturas mínimo es 118455 (BT871_D1)
set.seed(190817)
bray_distance_genus_b <- avgdist(b_diversity_genus_b, dmethod= "bray", sample = 118455)

set.seed(1)
nmds_genus_b <- metaMDS(bray_distance_genus_b) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_genus_b <- 
  nmds_genus_b %>% 
  inner_join(metadata, by = "sample")


##Post-treatment --------

b_diversity_genus_PT <- microbiota_long_nofilter %>%
  filter(moment == "pre_surgery") %>%
  ungroup() %>% 
  select(sample, genus, count) %>%
  pivot_wider(names_from = genus, values_from = count, names_prefix = "otu", values_fill = 0) %>% 
  as.data.frame()

rownames(b_diversity_genus_PT)<- b_diversity_genus_PT$sample
b_diversity_genus_PT <- b_diversity_genus_PT[,-1]
b_diversity_genus_PT <- as.matrix(b_diversity_genus_PT)

#Bray distances with rarefraction: el número de lecturas mínimo es 378896 (BT1141.D3)
set.seed(190817)
bray_distance_genus_PT <- avgdist(b_diversity_genus_PT, dmethod= "bray", sample = 378896)

set.seed(1)
nmds_genus_PT <- metaMDS(bray_distance_genus_PT ) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_genus_PT <- 
  nmds_genus_PT %>% 
  inner_join(metadata, by = "sample")


setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")

writexl::write_xlsx(list("microbiota_wide" = microbiota,
                         "microbiota_long" = microbiota_long, "microbiota_long_nofilter" = microbiota_long_nofilter,
                         "microbiota_long_filter_mas10por" = microbiota_long_filter, "microbiota_long_menos10por" = microbiota_long_menos10por,
                         "nmds_genus_b" = metadata_nmds_genus_b, "nmds_genus_PT" = metadata_nmds_genus_PT,"metadata" = metadata,
                         "Response_nofilter" = Response_nofilter, "Response_filter" = Response_filter,"quitadas" = quitadas), "Microbiota_join.xlsx")

writexl::write_xlsx(list("microbiota_nofilter_basal" = microbiota_long_nofilter_wide_basal,
                          "microbiota_nofilter_PT" = microbiota_long_nofilter_wide_PT,
                        "microbiota_filter_basal" = microbiota_long_filter_wide_basal,
                        "microbiota_filter_PT" = microbiota_long_filter_wide_PT,
                        "microbiota_menos10por_basal" = microbiota_long_menos10por_wide_basal,
                        "microbiota_menos10por_PT" = microbiota_long_menos10por_wide_PT,
                        "Response_nofilter_wide" = Response_nofilter_wide,
                        "Response_filter_wide" = Response_filter_wide), "Microbiota_join_ANCOMBC.xlsx")



#PERMANOVA-----

##Basal --------

#Basal: according with mandard
set.seed(1)
test_basal <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$mandard)
test_basal 

#Adjusting by sex
test_adjust_sex <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$mandard+metadata_nmds_genus_b$sexo)
test_adjust_sex

#Mandard*Sexo interaction
test_int <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$mandard*metadata_nmds_genus_b$sexo)
test_int


#To see if there is differences in the dispersion of our data -> NO
bd2 <- betadisper(bray_distance_genus_b, metadata_nmds_genus_b$mandard)
anova(bd2)
permutest(bd2)


##Post-treatment-----

#Post-treatment: according with mandard
set.seed(1)
test_PT <- adonis2(b_diversity_genus_PT~metadata_nmds_genus_PT$mandard)
test_PT 

#Adjusting by sex
test_adjust_sex_PT <- adonis2(b_diversity_genus_PT~metadata_nmds_genus_PT$mandard+metadata_nmds_genus_PT$sexo)
test_adjust_sex_PT

#Mandard*Sexo interaction
test_int_PT <- adonis2(b_diversity_genus_PT~metadata_nmds_genus_PT$mandard*metadata_nmds_genus_PT$sexo)
test_int_PT


#To see if there is differences in the dispersion of our data -> NO
bd3 <- betadisper(bray_distance_genus_PT, metadata_nmds_genus_PT$mandard)
anova(bd3)
permutest(bd3)

#ANÁLISIS RARE-GENUS------

##Ausencia-presencia------

#En aquellas bacterias que a nivel de género, están en menos del 10%, se hizo un análisis de ausencia/presencia para ver el porcentaje en el que están
#o no están en los pacientes

Presencia_ausencia <- microbiota_long_menos10por %>% 
  mutate(Presente_genus = case_when(count == 0 ~ "no",
                              count >0 ~ "si")) %>% 
  select(codigo_BB, moment, mandard, genus, Presente_genus) %>% 
  count(moment, mandard, genus, Presente_genus)

genus_list_basal <- Presencia_ausencia %>%
  filter(moment == "basal") %>% 
  split(.$genus)


tables_basal <- map(genus_list_basal, ~xtabs(n ~ mandard + Presente_genus, data = .))


output_basal <- map_dfr(tables_basal,
                  ~fisher.test(.) %>% tidy(), .id = "genus") %>%
  select(genus, p.value) %>% 
  mutate(p.adj = p.adjust(p.value, "fdr")) %>% 
  filter(p.value <= 0.9)
output_basal

genus_list_PT <- Presencia_ausencia %>%
  filter(moment == "pre_surgery") %>% 
  split(.$genus)

tables_PT <- map(genus_list_PT, ~xtabs(n ~ mandard + Presente_genus, data = .))


output_PT <- map_dfr(tables_PT,
                        ~fisher.test(.) %>% tidy(), .id = "genus") %>%
  select(genus, p.value) %>% 
  mutate(p.adj = p.adjust(p.value, "fdr")) %>% 
  filter(p.value <= 0.05)
output_PT

tables_PT$Basfia_A_733578

##Comparisons-------

phylum_composite_basal_nofrequent <- 
  microbiota_long_menos10por %>%
  filter(moment == "basal") %>%
  group_by(codigo_BB, mandard, phylum) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count))


sig_phylum_basal_nofrequent <- phylum_composite_basal_nofrequent %>%
  nest(data = -phylum) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(phylum, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)

family_composite_basal_nofrequent <- 
  microbiota_long_menos10por %>%
  filter(moment == "basal") %>%
  group_by(codigo_BB, mandard, family) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count))

sig_family_basal_nofrequent <- family_composite_basal_nofrequent %>%
  nest(data = -family) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(family, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)

family_composite_basal_nofrequent %>%
  inner_join(sig_family_basal_nofrequent, by = "family") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000))%>%
  mutate(mandard = factor(mandard)) %>% 
  ggplot(aes(x=reorder(family, p.value), y=rel_abund, color= mandard, fill= mandard)) +
  geom_jitter(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive family by response: basal",
       caption = "")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Bad response", "Good response"),
                     values = c("red", "chartreuse4"))+
  scale_fill_manual(NULL, breaks = c("Bad response", "Good response"),
                    values = c("red", "chartreuse4"))+
  labs(x = NULL, y="Log 10 Relative abundance %")+
  theme_classic()+
  theme(axis.text.x = element_text(size= 11, angle = 45, hjust = 1, face = "italic"),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

genus_composite_basal_nofrequent <- 
  microbiota_long_menos10por %>%
  filter(moment == "basal") %>%
  group_by(codigo_BB, mandard, genus) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count)) 


sig_genus_basal_nofrequent <- genus_composite_basal_nofrequent %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(genus, p.value, p.adjust) %>% 
  arrange(p.value) %>%  print(n=50)

genus_composite_basal_nofrequent %>%
  inner_join(sig_genus_basal_nofrequent, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000))%>%
  mutate(mandard = factor(mandard)) %>% 
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= mandard, fill= mandard)) +
  geom_jitter(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Distinctive genus by response: basal",
       caption = "")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Bad response", "Good response"),
                     values = c("red", "chartreuse4"))+
  scale_fill_manual(NULL, breaks = c("Bad response", "Good response"),
                    values = c("red", "chartreuse4"))+
  labs(x = NULL, y="Relative abundance")+
  theme_classic()+
  theme(axis.text.x = element_text(size= 11, angle = 45, hjust = 1, face = "italic"),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

#20 colors
colors20 <- list("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                 "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                 "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                 "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray")





