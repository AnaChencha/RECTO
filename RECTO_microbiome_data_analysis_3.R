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


#Load excels, recode and unify ----

##Microbiota dataset-----


microbiota1 <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Docs_extra\\Microbiota\\all_taxonomies_tanda1.xlsx", sheet = "level_6",
                         col_names = TRUE)

microbiota2 <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Docs_extra\\Microbiota\\20250321_16S_all_taxonomies_tanda2.xlsx", sheet = "level_6",
                         col_names = TRUE)

microbiota3 <- read_csv("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Docs_extra\\Microbiota\\level-6_tanda3.csv",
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


metadata <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Docs_extra\\Microbiota\\Metadata_microbiome.xlsx", sheet = "Metadata",
                       col_names = TRUE)

metadata$repetida[is.na(metadata$repetida)] = "no"


metadata_clinicas <- read_xlsx("M:\\Proyecto cáncer recto\\Muestras\\Pacientes GN2022-RECTO_versionBUENA_ 9sep25.xlsx", sheet = "BD_recto_variables", 
                               col_names = TRUE)



metadata_clinicas <- metadata_clinicas %>%
  select(codigo_BB, mandard, sexo) 

metadata <- metadata %>% 
  filter(repetida != "si") %>%
  drop_na(codigo_BB) %>% 
  select(-c(record_id, repetida)) %>% 
  inner_join(metadata_clinicas, by = "codigo_BB") %>% 
  mutate(mandard = case_when(mandard == "1.I" ~ "Good response",
                             mandard == "2.II" ~ "Bad response",
                             mandard == "3.III" ~ "Bad response",
                             mandard == "4.IV" ~ "Bad response",
                             mandard == "5.V" ~ "Bad response",
                             codigo_BB == "BT1150" | codigo_BB == "BT606" ~ "Bad response", 
                             codigo_BB == "BT582" ~ "Good response", #BT1150 no se operó pero decidimos incluirlo en Bad response
                             TRUE ~ mandard),
         mandard = if_else(codigo_BB == "BT617" | codigo_BB == "BT1013" | codigo_BB == "BB16390", 
                           NA_character_, mandard), #Quitamos estos porque solo han tenido 1 o 2 ciclos. BT617 fue Good response con RAPIDO
         mandard = 
           factor(mandard, levels = c("Good response", "Bad response")),
         sexo = 
           case_when(sexo == "1.varon" ~ "Male",
                    sexo == "2.mujer" ~ "Female"),
         sexo =
           factor(sexo, levels = c("Female", "Male"))) %>% 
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


setwd("M:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Datasets")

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







#20 colors
colors20 <- list("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                 "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                 "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                 "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray")


#OTROS------

genus_graph_basal_2 <- microbiota_long_filter %>%
  filter(moment == "basal") %>% 
  drop_na(genus) %>% 
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count), .groups = "drop") %>%
  group_by(genus) %>% 
  mutate(rel_abund_total = sum(rel_abund)) %>% #corte 0.297 
  mutate(genus = case_when(rel_abund_total < 0.297 ~ "other", 
                            TRUE ~ genus), 
         rel_abund_total = case_when(genus == "other" ~ 15, 
                                     TRUE ~ rel_abund_total)) %>%
  ggplot(aes(x= mandard, y = rel_abund, fill = reorder(genus, rel_abund_total)))+
  geom_bar(stat = "identity", position = "fill")+
  scale_y_continuous(labels = scales::percent_format(scale = 100))+
  scale_fill_manual(values = c("#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990", "gray"))+
  theme_classic()+
  labs(title= "Genus relative abundance")+
  xlab("") + ylab("Relative abundance (%)")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right", legend.title = element_blank())
genus_graph_basal_2

genus_graph_basal <- microbiota_long_filter %>%
  filter(moment == "basal") %>% 
  drop_na(genus) %>% 
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count), .groups = "drop") %>%
  group_by(genus) %>% 
  mutate(rel_abund_total = sum(rel_abund)) %>% #corte 0.297 
  mutate(genus = case_when(rel_abund_total < 0.297 ~ "other", 
                           TRUE ~ genus), 
         rel_abund_total = case_when(genus == "other" ~ 0, 
                                     TRUE ~ rel_abund_total)) %>%
  ggplot(aes(x= mandard, y = rel_abund, fill = reorder(genus, rel_abund_total)))+
  geom_bar(stat = "identity", position = "fill")+
  scale_y_continuous(labels = scales::percent_format(scale = 100))+
  scale_fill_manual(values = c("white", "#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990"))+
  theme_classic()+
  labs(title= "Genus relative abundance")+
  xlab("") + ylab("Relative abundance (%)")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right", legend.title = element_blank())
genus_graph_basal

View(family_graph_basal)

genus_graph_PT <- microbiota_long_filter %>%
  filter(moment == "pre_surgery") %>% 
  drop_na(genus) %>% 
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count), .groups = "drop") %>%
  group_by(genus) %>% 
  mutate(rel_abund_total = sum(rel_abund)) %>% #corte 0.258 
  mutate(genus = case_when(rel_abund_total < 0.258 ~ "other", 
                           TRUE ~ genus), 
         rel_abund_total = case_when(genus == "other" ~ 0, 
                                     TRUE ~ rel_abund_total)) %>%
  ggplot(aes(x= mandard, y = rel_abund, fill = reorder(genus, rel_abund_total)))+
  geom_bar(stat = "identity", position = "fill")+
  scale_y_continuous(labels = scales::percent_format(scale = 100))+
  scale_fill_manual(values = c("gray", "#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990"))+
  theme_classic()+
  labs(title= "Genus relative abundance: post-treatment")+
  xlab("") + ylab("Relative abundance (%)")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right", legend.title = element_blank())
genus_graph_PT

##Análisis complementario especies raras-------

genus_graph_basal <- microbiota_long_filter %>%
  filter(moment == "basal") %>% 
  drop_na(genus) %>% 
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count), .groups = "drop") %>%
  group_by(genus) %>% 
  mutate(rel_abund_total = sum(rel_abund))




##Wilcox-test ---- 

Response_nofilter <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx", 
                               sheet = "Response_nofilter", col_names = TRUE)

Response_filter <- read_xlsx("M:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx", 
                             sheet = "Response_filter", col_names = TRUE)



family_composite_BvsPT_GR <- 
  Response_nofilter  %>%
  filter(mandard == "Good response") %>%
  group_by(codigo_BB, moment, family) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, moment) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = moment, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


sig_family_BvsPT_GR <- family_composite_BvsPT_GR %>%
  nest(data = -family) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(family, p.value, p.adjust) %>% 
  arrange(p.value)
sig_family_BvsPT_GR

family_composite_BvsPT_BR <- 
  Response_nofilter  %>%
  filter(mandard == "Bad response") %>%
  group_by(codigo_BB, moment, family) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, moment) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = moment, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


sig_family_BvsPT_BR <- family_composite_BvsPT_BR %>%
  nest(data = -family) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(family, p.value, p.adjust) %>% 
  arrange(p.value) %>%  print(n=50)

family_composite_BvsPT_GR_filter <- 
  Response_filter  %>%
  filter(mandard == "Good response") %>%
  group_by(codigo_BB, moment, family) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, moment) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = moment, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


sig_family_BvsPT_GR_filter <- family_composite_BvsPT_GR_filter %>%
  nest(data = -family) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(family, p.value, p.adjust) %>% 
  arrange(p.value)
sig_family_BvsPT_GR_filter

family_composite_BvsPT_BR_filter <- 
  Response_filter  %>%
  filter(mandard == "Bad response") %>%
  group_by(codigo_BB, moment, family) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, moment) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = moment, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


sig_family_BvsPT_BR_filter <- family_composite_BvsPT_BR_filter %>%
  nest(data = -family) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(family, p.value, p.adjust) %>% 
  arrange(p.value) %>%  print(n=50)

family_composite_BvsPT_GR_filter %>% 
  pivot_longer(cols = -c(codigo_BB, family), names_to = "moment", values_to = "rel_abund") %>%
  inner_join(sig_family_BvsPT_BR_filter, by = "family") %>% 
  mutate(rel_abund = 100* (rel_abund + 1/20000))%>%
  mutate(moment = factor(moment, levels = c("basal", "pre_surgery"), labels = c("Basal", "Post-treatment"))) %>% 
  ggplot(aes(x=reorder(family, p.value), y=rel_abund, color= moment, fill= moment)) +
  geom_jitter(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Basal vs post-treatment: Good responders",
       caption = "Family level, filter")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Basal", "Post-treatment"),
                     values = c("burlywood4", "burlywood2"))+
  scale_fill_manual(NULL, breaks = c("Basal", "Post-treatment"),
                    values = c("burlywood4", "burlywood2"))+
  labs(x = NULL, y="Relative abundance")+
  theme_classic()+
  theme(axis.text.x = element_text(size= 11, angle = 45, hjust = 1, face = "italic"),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 14, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

#Genus------

genus_composite_BvsPT_GR <- 
  Response_nofilter  %>%
  filter(mandard == "Good response") %>%
  group_by(codigo_BB, moment, genus) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, moment) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = moment, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


sig_genus_BvsPT_GR <- genus_composite_BvsPT_GR %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(genus, p.value, p.adjust) %>% 
  arrange(p.value)
sig_genus_BvsPT_GR

genus_composite_BvsPT_GR_filter <- 
  Response_filter  %>%
  filter(mandard == "Good response") %>%
  group_by(codigo_BB, moment, genus) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, moment) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = moment, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


sig_genus_BvsPT_GR_filter <- genus_composite_BvsPT_GR_filter %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(genus, p.value, p.adjust) %>% 
  arrange(p.value)
sig_genus_BvsPT_GR_filter



genus_composite_BvsPT_BR_filter <- 
  Response_filter  %>%
  filter(mandard == "Bad response") %>%
  group_by(codigo_BB, moment, genus) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, moment) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = moment, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


genus_composite_BvsPT_BR <- 
  Response_nofilter  %>%
  filter(mandard == "Bad response") %>%
  group_by(codigo_BB, moment, genus) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, moment) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = moment, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


sig_genus_BvsPT_BR <- genus_composite_BvsPT_BR %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(genus, p.value, p.adjust) %>% 
  arrange(p.value) 
sig_genus_BvsPT_BR




sig_genus_BvsPT_BR_filter <- genus_composite_BvsPT_BR_filter %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(genus, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)
sig_genus_BvsPT_BR_filter

fold_change_genus_BvsPT_BR <- genus_composite_BvsPT_BR %>%
  inner_join(sig_genus_BvsPT_BR, by = "genus") %>% 
  group_by(genus) %>%
  dplyr::summarize(mean_basal = mean(basal), 
                   mean_pre_surgery = mean(pre_surgery), .groups = "drop") %>%
  mutate(log2FC = log2(mean_pre_surgery / mean_basal)) %>%  print(n=50)

genus_composite_BvsPT_BR %>% 
  pivot_longer(cols = -c(codigo_BB, genus), names_to = "moment", values_to = "rel_abund") %>%
  inner_join(sig_genus_BvsPT_BR, by = "genus") %>% 
  mutate(rel_abund = 100* (rel_abund + 1/20000))%>%
  mutate(moment = factor(moment, levels = c("basal", "pre_surgery"), labels = c("Basal", "Post-treatment"))) %>% 
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= moment, fill= moment)) +
  geom_jitter(position = position_dodge(width = 0.9), size= 2.5, shape=21)+
  geom_boxplot(position = position_dodge(0.9), width = 0.5, 
               outlier.color = "NA", fill = "NA") +
  labs(title= "Basal vs post-treatment: Bad responders",
       caption = "Genus level, no filter")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Basal", "Post-treatment"),
                     values = c("burlywood4", "burlywood2"))+
  scale_fill_manual(NULL, breaks = c("Basal", "Post-treatment"),
                    values = c("burlywood4", "burlywood2"))+
  labs(x = NULL, y="Relative abundance")+
  #stat_compare_means(method = "wilcox.test", paired = TRUE, size = 5, 
  #label = "p.signif", label.y = c(0, 0.7, 1, 1), na.rm = TRUE) +
  theme_classic()+
  theme(axis.text.x = element_text(size= 11, angle = 45, hjust = 1, face = "italic"),
        axis.text.y = element_text(size = 14),
        plot.title = element_text(size = 18, face = "bold"),
        axis.title = element_text(size= 14),
        legend.position = "right",
        legend.text = element_text(size = 12), 
        plot.caption = element_text(size = 12, face= "bold"))

fold_change_genus_BvsPT_BR %>% 
  ggplot(aes(x = log2FC, y = reorder(genus, -log2FC)))+
  geom_bar(stat = "identity") +
  theme_classic()+
  geom_vline(xintercept = 0)+
  labs(title= "Log 2FC of basal vs post-treatment: Bad responders",
       caption = "Genus level")+
  theme(axis.text.y = element_text(size= 11, face = "italic"),
        axis.text.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_blank(), 
        axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 14, face = "bold"), 
        axis.line.y = element_blank())

genus_composite_basal <- 
  microbiota_long_filter %>%
  filter(moment == "basal") %>%
  group_by(codigo_BB, mandard, genus) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count)) 


sig_genus_basal <- genus_composite_basal %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>% 
  select(genus, p.value, p.adjust) %>% 
  arrange(p.value) %>%  print(n= 50)
sig_genus_basal


genus_composite_PT <- 
  microbiota_long_filter %>%
  filter(moment == "pre_surgery") %>%
  group_by(codigo_BB, mandard, genus) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count)) 


sig_genus_PT <- genus_composite_PT %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(genus, p.value, p.adjust) %>% 
  arrange(p.value)
sig_genus_PT

fold_change_genus_PT <- genus_composite_PT %>%
  inner_join(sig_genus_PT, by = "genus") %>% 
  group_by(genus, mandard) %>%
  dplyr::summarize(mean = mean(rel_abund), .groups = "drop") %>%
  pivot_wider(names_from = mandard, values_from = mean) %>% 
  mutate(log2FC = log2(`Good response` / `Bad response`))

fold_change_genus_PT_2 <- genus_composite_PT %>%
  inner_join(sig_genus_PT, by = "genus") %>% 
  group_by(genus, mandard) %>%
  dplyr::summarize(mean = mean(rel_abund), .groups = "drop") %>%
  pivot_wider(names_from = mandard, values_from = mean) %>% 
  mutate(log2FC = log2((`Good response`+1/1000000) / (`Bad response`+1/1000000)))
