#ANÁLISIS DE ANA ELSA
#Microbiome data analysis
#Patients included: mandard + microbiota 
#Good response (mandard I y pacientes con seguimiento de al menos 1 año sin recaida) vs Bad response (mandard II-V y pacientes con recaida
#o mala respuesta)
#Date: 10/02/2026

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
library(coin)


#Load excels, recode and unify ----

##Microbiota dataset-----


microbiota1 <- read_xlsx(
  here("Docs_extra", "Microbiota", "all_taxonomies_tanda1.xlsx"), sheet = "level_6",
                         col_names = TRUE)

microbiota2 <- read_xlsx(
  here("Docs_extra", "Microbiota", "20250321_16S_all_taxonomies_tanda2.xlsx"), sheet = "level_6",
                         col_names = TRUE)

microbiota3 <- read_csv(
  here("Docs_extra", "Microbiota", "level-6_tanda3.csv"),
                        col_names = TRUE)

microbiota4 <- read_csv(
  here("Docs_extra", "Microbiota", "level-6_tanda4.csv"),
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
  select(codigo_BB, response, sexo, esquema, esquema2) 

metadata <- metadata %>% 
  filter(repetida != "si") %>%
  drop_na(codigo_BB) %>% 
  select(-c(record_id, repetida)) %>% 
  inner_join(metadata_clinicas, by = "codigo_BB") %>% 
  drop_na(response)

metadata %>% 
  count(Sample, sexo, response)

metadata %>% 
  count(Sample, response)


##Microbiota full dataset----

microbiota_long <- 
  microbiota %>%  
  select(-c(taxonomy2, kingdom)) %>%
  pivot_longer(
    cols = -c(otu, phylum, class, order, family, genus), names_to= "sample.id", values_to = "count") %>% 
  inner_join(metadata, by = "sample.id")

microbiota_long_nofilter <-
  microbiota_long %>%
  drop_na(genus) %>% 
  group_by(Sample, otu) %>% 
  mutate(count2 = sum(count)) %>% 
  filter(count2 > 0) %>% 
  ungroup() %>%
  arrange(count2)

microbiota_long_nofilter_wide_basal <- microbiota_long_nofilter %>% 
  filter(Sample == "basal") %>% 
  select(phylum, class, order, family, genus, sample.id, count) %>% 
  pivot_wider(names_from = sample.id, values_from = count) 

microbiota_long_nofilter_wide_PT <- microbiota_long_nofilter %>% 
  filter(Sample == "pre_surgery") %>% 
  select(phylum, class, order, family, genus, sample.id, count) %>% 
  pivot_wider(names_from = sample.id, values_from = count)

quitadas <-
  microbiota_long %>%
  drop_na(genus) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) %>% 
  group_by(Sample, otu) %>% 
  mutate(count2 = sum(count)) %>% 
  filter(count2 == 0) %>% 
  ungroup() 



#Muestras basales n = 47 --- Bad response: 36 -- 11 Females y 25 Males  | Good response: 10 -- 3 Females y 8 Males
##Muestas pre_surgery n = 44 --- Bad response: 32 -- 10 Females y 22 Males | Good response: 12 -- 2 Females y 10 Males

count_genus <-
  microbiota_long_nofilter %>%
  filter(count > 0) %>% 
  group_by(Sample, genus) %>% 
  summarise(repeated = n(), .groups = 'drop') %>% 
  mutate(repeated_per = case_when(Sample == "basal" ~ (repeated/47)*100,
                                  Sample == "pre_surgery" ~ (repeated/44)*100)) %>% 
  mutate(repeated_per = round(repeated_per, digits = 2)) %>% 
  select(-c(repeated)) 


##MIcrobiota filtrada-------

microbiota_long_filter <- 
  microbiota_long_nofilter %>% 
  left_join(count_genus, by = c("Sample", "genus")) %>% 
  filter(repeated_per >= 10)


microbiota_long_menos10por <- 
  microbiota_long_nofilter %>% 
  left_join(count_genus, by = c("Sample", "genus")) %>% 
  filter(repeated_per < 10)


microbiota_long_filter_wide_basal <- microbiota_long_filter %>% 
  filter(Sample == "basal") %>% 
  select(phylum, class, order, family, genus, sample.id, count) %>% 
  pivot_wider(names_from = sample.id, values_from = count)

microbiota_long_filter_wide_PT <- microbiota_long_filter %>% 
  filter(Sample == "pre_surgery") %>% 
  select(phylum, class, order, family, genus, sample.id, count) %>% 
  pivot_wider(names_from = sample.id, values_from = count)

microbiota_long_menos10por_wide_basal <- microbiota_long_menos10por %>% 
  filter(Sample == "basal") %>% 
  select(phylum, class, order, family, genus, otu, sample.id, count) %>% 
  pivot_wider(names_from = sample.id, values_from = count) 

microbiota_long_menos10por_wide_PT <- microbiota_long_menos10por %>% 
  filter(Sample == "pre_surgery") %>% 
  select(phylum, class, order, family, genus, otu, sample.id, count) %>% 
  pivot_wider(names_from = sample.id, values_from = count) 


##Basal_presurgery------

###Este código es para guardar solo aquellas muestras que tienen secuenciadas las dos muestras. 


repeated <- metadata %>% 
  group_by(codigo_BB) %>% 
  filter(n_distinct(Sample) == 2) %>% 
  ungroup() %>% 
  arrange(codigo_BB, Sample) 

repeated %>%  count(Sample, response, sexo)


Response_nofilter <- microbiota_long %>% 
  drop_na(genus) %>% 
  group_by(otu) %>% 
  mutate(count2 = sum(count)) %>% 
  filter(count2 > 0) %>% 
  ungroup() %>%
  arrange(count2) %>% 
  filter(sample.id %in% repeated$sample.id) %>% 
  arrange(genus,codigo_BB, response)

Response_nofilter_wide <- Response_nofilter %>% 
  select(-c(codigo_BB, Sample, response, sexo, count2, Batch, Project, ...8)) %>% 
  pivot_wider(names_from = sample.id, values_from = count) 
  

#Con los filtros aplicados tenemos una n de 78 muestras secuenciadas, de 39 pacientes (29 bad response y 10 good response)
##Bad response 29 -- 20 Males y 9 Females | Good response 10 -- 8 Males y 2 Females

count_genus_response <-
  Response_nofilter  %>%
  filter(count > 0) %>% 
  group_by(genus) %>% 
  summarise(repeated = n()) %>% 
  mutate(repeated_per = (repeated/78)*100) %>% 
  mutate(repeated_per = round(repeated_per, digits = 2)) %>% 
  select(-c(repeated)) 


##MIcrobiota filtrada-------

Response_filter <- 
  Response_nofilter %>% 
  left_join(count_genus_response, by = "genus") %>% 
  filter(repeated_per >= 10)


Response_filter_wide <- Response_filter %>% 
  select(-c(codigo_BB, Sample, response, sexo, count2, Batch, Project, ...8)) %>% 
  pivot_wider(names_from = sample.id, values_from = count)

#ANALISYS--------

##Curvas rarefacción en aquellas muestras con menos de 1M de lecturas

b_diversity_genus <- microbiota_long %>%
  select(sample.id,otu,count) %>%
  group_by(sample.id) %>% 
  mutate(total_count = sum(count)) %>% 
  filter(total_count < 1000000) %>% 
  group_by(otu) %>%
  mutate(total = sum(count)) %>% 
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>% 
  pivot_wider(names_from = otu, values_from = count, names_prefix = "otu", values_fill = 0) %>%
  as.data.frame()


rownames(b_diversity_genus)<-b_diversity_genus$sample.id
b_diversity_genus <- b_diversity_genus[,-1]
b_diversity_genus <- as.matrix(b_diversity_genus)

rarecurve(b_diversity_genus, step=100)


# otu_rarefied <- rrarefy(b_diversity_genus, sample = min_n_seqs)%>%
#   as_tibble(rownames= "sample") %>% 
#   pivot_longer(-sample) 



#BETA DIVERSITY DATASETS----------

n_seqs <- microbiota_long_nofilter %>%
  group_by(sample.id, Sample) %>% 
  dplyr::summarize(n_seqs = sum(count)) %>% 
  arrange(n_seqs)%>% 
  print(n=57)

#136662 --- basal; 159461 ---- pre-surgery

##Basal -------


min_n_seqs_basal <- microbiota_long_nofilter %>%
  filter(Sample == "basal") %>% 
  group_by(sample.id) %>% 
  dplyr::summarize(n_seqs = sum(count)) %>% 
  dplyr::summarize(min = min(n_seqs)) %>% 
  pull(min)



b_diversity_genus_b <- microbiota_long_nofilter %>%
  filter(Sample == "basal") %>%
  ungroup() %>% 
  select(sample.id, genus, count) %>%
  pivot_wider(names_from = genus, values_from = count, names_prefix = "otu", values_fill = 0) %>% 
  as.data.frame()

rownames(b_diversity_genus_b)<-b_diversity_genus_b$sample.id
b_diversity_genus_b <- b_diversity_genus_b[,-1]
b_diversity_genus_b <- as.matrix(b_diversity_genus_b)


#Bray distances with rarefraction: el número de lecturas mínimo es 136640 (BT1259_D1_HUN_83)
set.seed(123)
bray_distance_genus_b <- avgdist(b_diversity_genus_b, dmethod= "bray", sample = min_n_seqs_basal)

set.seed(1)
nmds_genus_b <- metaMDS(bray_distance_genus_b) %>%
  scores()%>%
  as_tibble(rownames = "sample.id")

metadata_nmds_genus_b <- 
  nmds_genus_b %>% 
  inner_join(metadata, by = "sample.id")


##Post-treatment --------

min_n_seqs_PT <- microbiota_long_nofilter %>%
  filter(Sample == "pre_surgery") %>% 
  group_by(sample.id) %>% 
  dplyr::summarize(n_seqs = sum(count)) %>% 
  dplyr::summarize(min = min(n_seqs)) %>% 
  pull(min)

b_diversity_genus_PT <- microbiota_long_nofilter %>%
  filter(Sample == "pre_surgery") %>%
  ungroup() %>% 
  select(sample.id, genus, count) %>%
  pivot_wider(names_from = genus, values_from = count, names_prefix = "otu", values_fill = 0) %>% 
  as.data.frame()

rownames(b_diversity_genus_PT)<- b_diversity_genus_PT$sample.id
b_diversity_genus_PT <- b_diversity_genus_PT[,-1]
b_diversity_genus_PT <- as.matrix(b_diversity_genus_PT)

#Bray distances with rarefraction: el número de lecturas mínimo es 159377 (BT1225_D2)
set.seed(123)
bray_distance_genus_PT <- avgdist(b_diversity_genus_PT, dmethod= "bray", sample = min_n_seqs_PT)

set.seed(1)
nmds_genus_PT <- metaMDS(bray_distance_genus_PT ) %>%
  scores()%>%
  as_tibble(rownames = "sample.id")

metadata_nmds_genus_PT <- 
  nmds_genus_PT %>% 
  inner_join(metadata, by = "sample.id")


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


family_graph_PT <- microbiota_long_filter %>%
  filter(Sample == "pre_surgery") %>% 
  drop_na(family) %>% 
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count), .groups = "drop") %>%
  group_by(family) %>% 
  mutate(rel_abund_total = sum(rel_abund)) %>% 
  count(rel_abund_total) %>% 
  arrange(desc(rel_abund_total)) %>% print(n=20)


family_graph_basal %>% count(family, rel_abund_total) %>% print(n=25)


family_graph_PT <- microbiota_long_filter %>%
  filter(Sample == "pre_surgery") %>% 
  drop_na(family) %>% 
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count), .groups = "drop") %>%
  group_by(family) %>% 
  mutate(rel_abund_total = sum(rel_abund)) %>% #corte 0.348 
  mutate(family = case_when(rel_abund_total < 0.348 ~ "other", 
                            TRUE ~ family), 
         rel_abund_total = case_when(family == "other" ~ 0, 
                                     TRUE ~ rel_abund_total)) %>%
  ggplot(aes(x= response, y = rel_abund, fill = reorder(family, rel_abund_total)))+
  geom_bar(stat = "identity", position = "fill")+
  scale_y_continuous(labels = scales::percent_format(scale = 100))+
  scale_fill_manual(values = c("gray", "#800000", "#dcbeff", "#808000", "#ffd8b1", "#e6194B", 
                               "#aaffc3", "#4363d8", "#f58231", "#911eb4", "#bfef45", 
                               "#9A6324", "#3cb44b", "#fffac8", "#000075", "#f032e6", 
                               "#42d4f4", "#ffe119", "#fabed4", "#469990"))+
  theme_classic()+
  labs(title= "Family relative abundance: post-treatment")+
  xlab("") + ylab("Relative abundance (%)")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right", legend.title = element_blank())
family_graph_PT

#PERMANOVA-----

##Basal --------

#Basal: according with response
set.seed(1)
test_basal <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$response)
test_basal 

#According with sex
set.seed(1)
test_basal_sexo <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$sexo)
test_basal_sexo 

#Adjusting by sex
test_adjust_sex <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$response+metadata_nmds_genus_b$sexo)
test_adjust_sex

#Response*Sexo interaction
test_int <- adonis2(b_diversity_genus_b~metadata_nmds_genus_b$response*metadata_nmds_genus_b$sexo)
test_int


#To see if there is differences in the dispersion of our data -> NO
bd2 <- betadisper(bray_distance_genus_b, metadata_nmds_genus_b$response)
anova(bd2)
permutest(bd2)

bd <- betadisper(bray_distance_genus_b, metadata_nmds_genus_b$sexo)
anova(bd)
permutest(bd)


##Post-treatment-----

#Post-treatment: according with response
set.seed(1)
test_PT <- adonis2(b_diversity_genus_PT~metadata_nmds_genus_PT$response)
test_PT 

#According with sex

set.seed(1)
test_PT_sexo <- adonis2(b_diversity_genus_PT~metadata_nmds_genus_PT$sexo)
test_PT_sexo 

#Adjusting by sex
test_adjust_sex_PT <- adonis2(b_diversity_genus_PT~metadata_nmds_genus_PT$response+metadata_nmds_genus_PT$sexo)
test_adjust_sex_PT

#Response*Sexo interaction
test_int_PT <- adonis2(b_diversity_genus_PT~metadata_nmds_genus_PT$response*metadata_nmds_genus_PT$sexo)
test_int_PT


#To see if there is differences in the dispersion of our data -> NO
bd3 <- betadisper(bray_distance_genus_PT, metadata_nmds_genus_PT$response)
anova(bd3)
permutest(bd3)

bd1 <- betadisper(bray_distance_genus_PT, metadata_nmds_genus_PT$sexo)
anova(bd1)
permutest(bd1)

#ANÁLISIS RARE-GENUS------

##Ausencia-presencia------

#En aquellas bacterias que a nivel de género, están en menos del 10%, se hizo un análisis de ausencia/presencia para ver el porcentaje en el que están
#o no están en los pacientes

Presencia_ausencia <- microbiota_long_menos10por %>% 
  mutate(Presente_genus = case_when(count == 0 ~ "no",
                              count >0 ~ "si")) %>% 
  select(codigo_BB, Sample, response, genus, Presente_genus) %>% 
  count(Sample, response, genus, Presente_genus)

genus_list_basal <- Presencia_ausencia %>%
  filter(Sample == "basal") %>% 
  split(.$genus)


tables_basal <- map(genus_list_basal, ~xtabs(n ~ response + Presente_genus, data = .))


output_basal <- map_dfr(tables_basal,
                  ~fisher.test(.) %>% tidy(), .id = "genus") %>%
  select(genus, p.value) %>% 
  mutate(p.adj = p.adjust(p.value, "fdr")) %>% 
  filter(p.value <= 0.05) %>% 
  arrange(p.value)
output_basal

genus_list_PT <- Presencia_ausencia %>%
  filter(Sample == "pre_surgery") %>% 
  split(.$genus)

tables_PT <- map(genus_list_PT, ~xtabs(n ~ response + Presente_genus, data = .))


output_PT <- map_dfr(tables_PT,
                        ~fisher.test(.) %>% tidy(), .id = "genus") %>%
  select(genus, p.value) %>% 
  mutate(p.adj = p.adjust(p.value, "fdr")) %>% 
  filter(p.value <= 0.05) %>% 
  arrange(p.value)
output_PT

tables_basal$Olsenella_H_404968
tables_basal$Staphylococcus


##Comparisons-------

phylum_composite_basal_nofrequent <- 
  microbiota_long_menos10por %>%
  filter(Sample == "basal") %>%
  group_by(codigo_BB, response, phylum) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count))


sig_phylum_basal_nofrequent <- phylum_composite_basal_nofrequent %>%
  nest(data = -phylum) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(phylum, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)

family_composite_basal_nofrequent <- 
  microbiota_long_menos10por %>%
  filter(Sample == "basal") %>%
  group_by(codigo_BB, response, family) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count))

sig_family_basal_nofrequent <- family_composite_basal_nofrequent %>%
  nest(data = -family) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(family, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)

family_composite_basal_nofrequent %>%
  inner_join(sig_family_basal_nofrequent, by = "family") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000))%>%
  mutate(response = factor(response)) %>% 
  ggplot(aes(x=reorder(family, p.value), y=rel_abund, color= response, fill= response)) +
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
  filter(Sample == "basal") %>%
  group_by(codigo_BB, response, genus) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count)) 


sig_genus_basal_nofrequent <- genus_composite_basal_nofrequent %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(genus, p.value, p.adjust) %>% 
  arrange(p.value) %>%  print(n=50)

genus_composite_basal_nofrequent %>%
  inner_join(sig_genus_basal_nofrequent, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000))%>%
  mutate(response = factor(response)) %>% 
  ggplot(aes(x=reorder(genus, p.value), y=rel_abund, color= response, fill= response)) +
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














#PRUEBAS-----

recto_DB <- read_xlsx(
  here("Datasets", "Recto_analisis.xlsx"), sheet = "recto_DB", col_names = TRUE)

microbiota_long_nofilter <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "microbiota_long_nofilter", col_names = TRUE)

microbiota_long_filter <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "microbiota_long_filter_mas10por", col_names = TRUE)

microbiota_long_menos10por <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "microbiota_long_menos10por", col_names = TRUE)

metadata <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "metadata", col_names = TRUE)

nmds_genus_b <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "nmds_genus_b", col_names = TRUE)

nmds_genus_PT <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "nmds_genus_PT", col_names = TRUE)

Response_nofilter <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "Response_nofilter", col_names = TRUE)

Response_filter <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "Response_filter", col_names = TRUE)

phylum_composite_basal <- 
  microbiota_long_filter %>%
  filter(Sample == "basal") %>%
  group_by(codigo_BB, response, sexo, phylum) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count))

sig_phylum_basal_sexo <- phylum_composite_basal %>%
  nest(data = -phylum) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~sexo, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(phylum, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)


sig_phylum_basal <- phylum_composite_basal %>%
  nest(data = -phylum) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(phylum, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)

sig_phylum_basal_VE <- phylum_composite_basal %>% 
  mutate(sexo = factor(sexo, levels = c("Male", "Female")),
         response = factor(response, levels = c("Bad response", "Good response"))) %>% 
  drop_na(response) %>% 
  nest(data = -phylum) %>% 
  mutate(test = map(data, 
                    ~ {
                      test <- wilcox_test(
                        rel_abund ~ response | sexo, 
                        data = .x, 
                        distribution = "approximate") 
                      tibble(
                        p.value   = as.numeric(pvalue(test)),
                        statistic = as.numeric(statistic(test))  # estadístico de prueba (Z o T según tipo)
                      )
                    })) %>%
  unnest(test) %>%
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  filter(p.value < 0.05) %>%
  select(phylum, p.value, p.adjust) %>%
  arrange(p.value) %>%
  mutate(moment = "Basal_adj_sexovE") %>%
  relocate(moment)


tau_val <- 0.5   # cuantil deseado (0.5 = mediana)


set.seed(123)

sig_phylum_basal_regcuant <- phylum_composite_basal %>%
  mutate(response = factor(response, levels = c("Bad response", "Good response")),
         sexo = factor(sexo, levels = c("Male", "Female"))) %>% 
  drop_na(response) %>% 
  nest(data = -phylum) %>%
  mutate(
    test = map(
      data,
      ~ {
        modelo <- rq(rel_abund ~ response + sexo, data = .x, tau = tau_val)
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
  select(phylum, coef_name, estimate, p.value) %>%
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


fold_change_phylum <- phylum_composite_basal %>%
  inner_join(sig_phylum_basal, by = "phylum") %>% 
  group_by(phylum, response) %>%
  dplyr::summarize(median = median(rel_abund), .groups = "drop") %>%
  pivot_wider(names_from = response, values_from = median) %>% 
  mutate(log2FC = log2((`Good response`+1/1000000) / (`Bad response`+1/1000000)))

centroid_genus_b <- nmds_genus_b %>%
  group_by(response) %>%
  dplyr::summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

nmds_genus_b %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= response))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus_b, size=5, shape =21, color="black",
             aes(fill=response), show.legend = FALSE) +
  scale_color_manual(values = c("red", "chartreuse4"))+
  scale_fill_manual(values = c("red", "chartreuse4"))+
  labs(title= "NMDS: Genus b-diversity in basal sample")+
  theme_classic()+
  theme(plot.title = element_text(size = 18, face = "bold"), 
        legend.text = element_text(size = 12), 
        legend.title = element_blank(),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 15),
        legend.position = "right")



Firmicutes_bacteroidetes <- microbiota_long_nofilter %>% 
  mutate(phylum = str_replace_all(phylum, "_[ABCDG]", ""),
         phylum = str_replace_all(phylum, "_370539", ""),
         phylum = str_replace_all(phylum, "_370541", "")) %>% 
  select(phylum, count, codigo_BB, Sample, response) %>% 
  group_by(codigo_BB, Sample, response, phylum) %>% 
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>% 
  group_by(codigo_BB, Sample) %>% 
  mutate(rel_abund = count/sum(count)) %>% 
  ungroup() %>% 
  filter(phylum == "Firmicutes" | phylum == "Bacteroidota") %>% 
  pivot_wider(names_from = phylum, values_from = c(count, rel_abund)) %>% 
  mutate(F_B_ratio = rel_abund_Firmicutes / rel_abund_Bacteroidota)

my_comparisons_moment <- list(c("basal", "pre_surgery"))

my_comparisons_response <- list(c("Bad response", "Good response"))

A <- Firmicutes_bacteroidetes %>% 
  filter(Sample == "basal") %>% 
  ggboxplot(x= "response", y= "F_B_ratio",
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons_response, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = FALSE)+
  labs(title = "", x= "", y = "Basal Firmicutes_Bacteroidetes ratio")+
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
        panel.border = element_rect(colour = "white"))

B <- Firmicutes_bacteroidetes %>% 
  filter(Sample == "basal") %>% 
  ggboxplot(x= "response", y= "rel_abund_Firmicutes",
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons_response, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = FALSE)+
  labs(title = "", x= "", y = "Basal Firmicutes relative abundance")+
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
        panel.border = element_rect(colour = "white"))

C <- Firmicutes_bacteroidetes %>% 
  filter(Sample == "pre_surgery") %>% 
  ggboxplot(x= "response", y= "F_B_ratio",
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons_response, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = FALSE)+
  labs(title = "", x= "", y = "Basal Firmicutes_Bacteroidetes ratio")+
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
        panel.border = element_rect(colour = "white"))

D <- Firmicutes_bacteroidetes %>% 
  filter(Sample == "pre_surgery") %>% 
  ggboxplot(x= "response", y= "rel_abund_Firmicutes",
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  stat_compare_means(comparisons = my_comparisons_response, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = FALSE)+
  labs(title = "", x= "", y = "Post-treatment Firmicutes relative abundance")+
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
        panel.border = element_rect(colour = "white"))

ggarrange(A, B, C, D, 
          labels = c("A", "B", "C", "D"),
          ncol = 2, nrow = 2)


datos_pareados_m <- Firmicutes_bacteroidetes %>% 
  group_by(codigo_BB) %>%
  filter(n_distinct(Sample) == 2) %>% 
  ungroup() %>% 
  arrange(codigo_BB, Sample)

my_comparisons_moment <- list(c("basal", "pre_surgery"))


A <- Firmicutes_bacteroidetes %>% 
  filter(codigo_BB %in% datos_pareados_m$codigo_BB) %>% 
  ggboxplot(x= "Sample", y= "F_B_ratio", facet.by= "response", 
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "Firmicutes_bacteroidetes ratio")+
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
        panel.border = element_rect(colour = "white"))

B <- Firmicutes_bacteroidetes %>% 
  filter(codigo_BB %in% datos_pareados_m$codigo_BB) %>% 
  ggboxplot(x= "Sample", y= "rel_abund_Firmicutes", facet.by= "response", 
            width = 0.4, add = "point", color ="response", add.params = list(size = 3.5))+
  scale_color_manual(values = c("red", "chartreuse4"))+
  geom_line(aes(group = codigo_BB), color = "gray70") +
  stat_compare_means(comparisons = my_comparisons_moment, method = "wilcox.test", 
                     label = "p.format", size = 5.5, paired = TRUE)+
  labs(title = "", x= "", y = "Firmicutes relative abundance")+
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
        panel.border = element_rect(colour = "white"))


ggarrange(A, B, 
          labels = c("A", "B"),
          ncol = 1, nrow = 2)


phylum_composite_PT <- 
  microbiota_long_filter %>%
  filter(Sample == "pre_surgery") %>%
  group_by(codigo_BB, response, phylum) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count))


sig_phylum_PT <- phylum_composite_PT %>%
  nest(data = -phylum) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.1) %>%
  select(phylum, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)

phylum_composite_BvsPT_GR <- 
  Response_nofilter  %>%
  filter(response == "Good response") %>%
  group_by(codigo_BB, Sample, phylum) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB, Sample) %>%
  mutate(rel_abund = count/sum(count)) %>% 
  select(-count) %>% 
  pivot_wider(names_from = Sample, values_from = rel_abund) %>% 
  mutate_if(is.numeric, ~replace(., is.na(.), 0)) 


sig_phylum_BvsPT_GR <- phylum_composite_BvsPT_GR %>%
  nest(data = -phylum) %>%
  mutate(test = map(.x=data, ~wilcox.test(Pair(basal, pre_surgery)~1, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(phylum, p.value, p.adjust) %>% 
  arrange(p.value)
sig_phylum_BvsPT_BR
