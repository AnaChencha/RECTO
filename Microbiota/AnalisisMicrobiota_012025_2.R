#ANÁLISIS MICROBIOTA PROYECTO RECTO
#última actualización: 11/02/2025
#elaborado por: Ana Elsa Huerta


##CARGAR PAQUETES ----------

library(tidyverse)
library(readxl)
library(vegan)
library(ggpubr)

# REESTRUCTURAR DATABASE -------

file.choose()

View(microbiota)

microbiota <- read_xlsx("M:\\Proyecto cáncer recto\\Microbiota\\Tanda1-Sec052024\\PrimerAnalisis_082024\\all_taxonomies.xlsx", sheet = "level_7",
                              col_names = TRUE) %>%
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
microbiota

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
         specie = replace(specie, specie == "_unclassified", NA)
         )
microbiota

#View(microbiota)

#Ahora tenemos cada bacteria clasificada hasta la especie
  
##Convertir a long + metadata -----

microbiota_long <- microbiota %>%  select(-c(taxonomy2, kingdom)) %>%
    pivot_longer(
    cols = -c(otu, phylum, class, order, family, genus, specie), names_to= "sample", values_to = "count")
microbiota_long

metadata <- read_xlsx("M:\\Proyecto cáncer recto\\Microbiota\\Tanda1-Sec052024\\PrimerAnalisis_082024\\all_taxonomies.xlsx", sheet = "metadata",
                              col_names = TRUE)

metadata$repetida[is.na(metadata$repetida)] = "no"

metadata%>%
  count(mandard)

metadata$mandard <- recode(metadata$mandard, "1.I" = "Responders",
                           "2.II" = "Responders",
                           "3.III" = "Non-responders",
                           "4.IV" = "Non-responders",
                           "5.V" = "Non-responders")

metadata$mandard <- factor(metadata$mandard,
                                levels = c("Responders", "Non-responders"))


microbiota_long_recto <- microbiota_long %>% 
  left_join(metadata, by = "sample") %>%
  select(c(otu, phylum, class, order, family, genus, specie, sample, count, moment, mandard, sexo, repetida)) %>%
  mutate_at(c("moment", "mandard"), as.factor) %>%
  drop_na(moment) %>%
  filter(repetida == "no") 
microbiota_long_recto



n_mandard <-  metadata %>% 
  filter(repetida == "no") %>%
  count(moment, mandard) 
n_mandard

n_moment <-  metadata %>% 
  filter(repetida == "no") %>%
  count(moment) 
n_moment

n_mandard <-  metadata %>% 
  filter(repetida == "no") %>%
  count(moment, sexo) 
n_mandard

#GRÁFICOS ABUNDANCIA RELATIVA: PHYLUM ------
##Set working directory para generar una carpeta y guardar gráficos: 
setwd("M:/Proyecto cáncer recto/Microbiota/Analisis_022025")

#dir.create("Graficos/")

pdf("Graficos/Phylum_AR.pdf",width = 8, height = 10)


phylum_graph <- microbiota_long_recto %>%
  group_by(sample, moment, phylum) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, phylum)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = phylum))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Phylum relative abundance", 
       caption = "basal n=23; pre-surgery n=10")+
  xlab("") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right")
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
  ggplot(aes(x= moment, y = mean_rel_abund, fill = phylum))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Phylum relative abundance", 
       caption = "basal n=23; pre-surgery n=10")+
  xlab("") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right")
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
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = phylum))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Phylum relative abundance and mandard",
       caption = "Basal n= 20 (9-Responders vs 11-Non-responders) \n Pre-surgery n= 8 (3-Responders vs 5-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 18, face = "bold"),
        legend.position = "right")
phylum_graph2

dev.off()

#GRÁFICOS ABUNDANCIA RELATIVA RECTO ------
##Set working directory para generar una carpeta y guardar gráficos: 
setwd("M:/Proyecto cáncer recto/Microbiota/Analisis_022025")
#dir.create("Graficos/")

pdf("Graficos/abundancia_relativa.pdf",width = 8, height = 10)


family_graph <- microbiota_long_recto %>%
  group_by(sample, moment, family) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, family)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = family))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Family relative abundance", 
       caption = "basal n=23; pre-surgery n=10")+
  xlab("") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none")
family_graph


family_graph_2 <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, family, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, family) %>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = family))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Family relative abundance and mandard",
       caption = "Basal n= 20 (9-Responders vs 11-Non-responders) \n Pre-surgery n= 8 (3-Responders vs 5-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 18, face = "bold"),
        legend.position = "none")
family_graph_2

genus_graph <- microbiota_long_recto %>%
  group_by(sample, moment, genus) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, genus)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = genus))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Genus relative abundance", 
       caption = "basal n=23; pre-surgery n=10")+
  xlab("") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none")
genus_graph

genus_graph_2 <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, genus, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, mandard, genus)%>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = genus))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Genus relative abundance and mandard",
       "Basal n= 20 (9-Responders vs 11-Non-responders) \n Pre-surgery n= 8 (3-Responders vs 5-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none")
genus_graph_2

species_graph <- microbiota_long_recto %>%
  group_by(sample, moment, specie) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(moment, specie) %>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= moment, y = mean_rel_abund, fill = specie))+
  geom_bar(stat = "identity", position = "fill")+
  theme_classic()+
  labs(title= "Species relative abundance", 
       caption = "basal n=23; pre-surgery n=10")+
  xlab("") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none")
species_graph

#View(species_graph)
species_graph_2 <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, specie, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count)) %>%
  group_by(mandard, specie) %>%
  mutate(mean_rel_abund = mean(rel_abund)) %>%
  ggplot(aes(x= mandard, y = mean_rel_abund, fill = specie))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Species relative abundance and mandard",
       caption = "Basal n= 20 (9-Responders vs 11-Non-responders) \n Pre-surgery n= 8 (3-Responders vs 5-Non-responders)")+
  xlab("Mandard") + ylab("Relative abundance")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none")
species_graph_2


dev.off()

#DIVERSIDAD ALFA-------

##Family diversity -------

microbiota_fdiversity <- microbiota_long_recto %>%
  select(sample, moment, family, count) %>%
  drop_na(family) %>%
  group_by(sample, moment, family) %>%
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
microbiota_fdiversity


microbiota_fdiversity$mandard <- recode(microbiota_fdiversity$mandard, "1.I" = "Responders",
                                        "2.II" = "Responders",
                                        "3.III" = "Non-responders",
                                        "4.IV" = "Non-responders",
                                        "5.V" = "Non-responders")

microbiota_fdiversity$mandard <- factor(microbiota_fdiversity$mandard,
                           levels = c("Responders", "Non-responders"))


###Comparaciones moment ------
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


###Comparaciones mandard ------
statistics_fdiversity_m1 <- microbiota_fdiversity %>%
  filter(moment == "basal" & metric == "sobs") 

statistics_fdiversity_m2 <- microbiota_fdiversity %>%
  filter(moment == "basal" & metric == "simpson") 

statistics_fdiversity_m3 <- microbiota_fdiversity %>%
  filter(moment == "basal" & metric == "invsimpson") 

statistics_fdiversity_m4 <- microbiota_fdiversity %>%
  filter(moment == "basal" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_fdiversity_m1)

wilcox.test(value~mandard, data=statistics_fdiversity_m2)

wilcox.test(value~mandard, data=statistics_fdiversity_m3)

wilcox.test(value~mandard, data=statistics_fdiversity_m4)

statistics_fdiversity_m1b <- microbiota_fdiversity %>%
  filter(moment == "pre_surgery" & metric == "sobs") 

statistics_fdiversity_m2b <- microbiota_fdiversity %>%
  filter(moment == "pre_surgery" & metric == "simpson") 

statistics_fdiversity_m3b <- microbiota_fdiversity %>%
  filter(moment == "pre_surgery" & metric == "invsimpson") 

statistics_fdiversity_m4b <- microbiota_fdiversity %>%
  filter(moment == "pre_surgery" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_fdiversity_m1b)

wilcox.test(value~mandard, data=statistics_fdiversity_m2b)

wilcox.test(value~mandard, data=statistics_fdiversity_m3b)

wilcox.test(value~mandard, data=statistics_fdiversity_m4b)

##Genus diversity -------

microbiota_gdiversity <- microbiota_long_recto %>%
  select(sample, moment, genus, count) %>%
  drop_na(genus) %>%
  group_by(sample, moment, genus) %>%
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

microbiota_gdiversity$mandard <- recode(microbiota_fdiversity$mandard, "1.I" = "Responders",
                                        "2.II" = "Responders",
                                        "3.III" = "Non-responders",
                                        "4.IV" = "Non-responders",
                                        "5.V" = "Non-responders")

microbiota_gdiversity$mandard <- factor(microbiota_gdiversity$mandard,
                                        levels = c("Responders", "Non-responders"))



###Comparaciones moment ------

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


###Comparaciones mandard ------
statistics_gdiversity_m1 <- microbiota_gdiversity %>%
  filter(moment == "basal" & metric == "sobs") 

statistics_gdiversity_m2 <- microbiota_gdiversity %>%
  filter(moment == "basal" & metric == "simpson") 

statistics_gdiversity_m3 <- microbiota_gdiversity %>%
  filter(moment == "basal" & metric == "invsimpson") 

statistics_gdiversity_m4 <- microbiota_gdiversity %>%
  filter(moment == "basal" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_gdiversity_m1)

wilcox.test(value~mandard, data=statistics_gdiversity_m2)

wilcox.test(value~mandard, data=statistics_gdiversity_m3)

wilcox.test(value~mandard, data=statistics_gdiversity_m4)


statistics_gdiversity_m1b <- microbiota_gdiversity %>%
  filter(moment == "pre_surgery" & metric == "sobs") 

statistics_gdiversity_m2b <- microbiota_gdiversity %>%
  filter(moment == "pre_surgery" & metric == "simpson") 

statistics_gdiversity_m3b <- microbiota_gdiversity %>%
  filter(moment == "pre_surgery" & metric == "invsimpson") 

statistics_gdiversity_m4b <- microbiota_gdiversity %>%
  filter(moment == "pre_surgery" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_gdiversity_m1b)

wilcox.test(value~mandard, data=statistics_gdiversity_m2b)

wilcox.test(value~mandard, data=statistics_gdiversity_m3b)

wilcox.test(value~mandard, data=statistics_gdiversity_m4b)


##Specie diversity -------

microbiota_sdiversity <- microbiota_long_recto %>%
  select(sample, moment, specie, count) %>%
  drop_na(specie) %>%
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
microbiota_sdiversity

microbiota_sdiversity$mandard <- recode(microbiota_sdiversity$mandard, "1.I" = "Responders",
                                        "2.II" = "Responders",
                                        "3.III" = "Non-responders",
                                        "4.IV" = "Non-responders",
                                        "5.V" = "Non-responders")

microbiota_sdiversity$mandard <- factor(microbiota_sdiversity$mandard,
                                        levels = c("Responders", "Non-responders"))



###Comparaciones moment ------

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


###Comparaciones mandard ------

statistics_sdiversity_m1 <- microbiota_sdiversity %>%
  filter(moment == "basal" & metric == "sobs") 

statistics_sdiversity_m2 <- microbiota_sdiversity %>%
  filter(moment == "basal" & metric == "simpson") 

statistics_sdiversity_m3 <- microbiota_sdiversity %>%
  filter(moment == "basal" & metric == "invsimpson") 

statistics_sdiversity_m4 <- microbiota_sdiversity %>%
  filter(moment == "basal" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_sdiversity_m1)

wilcox.test(value~mandard, data=statistics_sdiversity_m2)

wilcox.test(value~mandard, data=statistics_sdiversity_m3)

wilcox.test(value~mandard, data=statistics_sdiversity_m4)

statistics_sdiversity_m1b <- microbiota_sdiversity %>%
  filter(moment == "pre_surgery" & metric == "sobs") 

statistics_sdiversity_m2b <- microbiota_sdiversity %>%
  filter(moment == "pre_surgery" & metric == "simpson") 

statistics_sdiversity_m3b <- microbiota_sdiversity %>%
  filter(moment == "pre_surgery" & metric == "invsimpson") 

statistics_sdiversity_m4b <- microbiota_sdiversity %>%
  filter(moment == "pre_surgery" & metric == "shannon") 

wilcox.test(value~mandard, data=statistics_sdiversity_m1b)

wilcox.test(value~mandard, data=statistics_sdiversity_m2b)

wilcox.test(value~mandard, data=statistics_sdiversity_m3b)

wilcox.test(value~mandard, data=statistics_sdiversity_m4b)

my_comparisons <- list(c("Responders", "Non-responders"))

my_comparisons2 <- list(c("basal", "pre_surgery"))

#GRÁFICOS DIVERSIDAD ALFA ------
##Set working directory para generar una carpeta y guardar gráficos: 
setwd("M:/Proyecto cáncer recto/Microbiota/Analisis_022025")
#dir.create("Graficos/")

#Diversidad alfa: familia -------

pdf("Graficos/diversidad_alfa_familia.pdf",width = 10, height = 15)



diversity_fgraph <- ggplot(microbiota_fdiversity, aes(x=moment, y=value, fill= moment))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("#F8766D", "#00BFC4"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  #stat_compare_means(comparisons = my_comparisons2, size = 4, paired = FALSE)+
  labs(caption = "no statistical differences between groups")+
  xlab("") + ylab("Family alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 16, face = "bold"), 
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_fgraph


diversity_fgraph1 <- microbiota_fdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "basal") %>%
  ggplot(aes(x= mandard, y = value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(title= "Diversity in basal sample (family)",
       caption = "no statistical differences between groups")+
  xlab("Mandard") + ylab("Family alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_fgraph1

diversity_fgraph2 <- microbiota_fdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "pre_surgery") %>%
  ggplot(aes(x= mandard, y = value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(title= "Diversity in pre-surgery sample (family)",
       caption = "no statistical differences between groups")+
  xlab("Mandard") + ylab("Family alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_fgraph2


dev.off()


#Diversidad alfa: género -------

pdf("Graficos/diversidad_alfa_genero.pdf",width = 10, height = 15)

diversity_ggraph <- ggplot(microbiota_gdiversity, aes(x=moment, y=value, fill= moment))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("#F8766D", "#00BFC4"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(caption = "no statistical differences between groups")+
  xlab("") + ylab("Genus alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"), 
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_ggraph


diversity_ggraph1 <- microbiota_gdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "basal") %>%
  ggplot(aes(x= mandard, y = value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(title= "Diversity in basal sample (genus)",
       caption = "no statistical differences between groups")+
  xlab("Mandard") + ylab("Genus alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_ggraph1

diversity_ggraph2 <- microbiota_gdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "pre_surgery") %>%
  ggplot(aes(x= mandard, y = value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(title= "Diversity in pre-surgery sample (genus)",
       caption = "no statistical differences between groups")+
  xlab("Mandard") + ylab("Genus alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_ggraph2

dev.off()


#Diversidad alfa: especie -------

pdf("Graficos/diversidad_alfa_especie.pdf",width = 10, height = 15)

diversity_sgraph <- ggplot(microbiota_sdiversity, aes(x=moment, y=value, fill= moment))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("#F8766D", "#00BFC4"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(caption = "no statistical differences between groups")+
  xlab("") + ylab("Specie alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"), 
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph


diversity_sgraph1 <- microbiota_sdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "basal") %>%
  ggplot(aes(x= mandard, y = value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(title= "Diversity in basal sample (specie)",
       caption = "no statistical differences between groups")+
  xlab("Mandard") + ylab("Specie alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph1

diversity_sgraph2 <- microbiota_sdiversity %>%
  drop_na(mandard)%>%
  filter(moment == "pre_surgery") %>%
  ggplot(aes(x= mandard, y = value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(title= "Diversity in pre-surgery sample (specie)",
       caption = "no statistical differences between groups")+
  xlab("Mandard") + ylab("Specie alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph2

dev.off()

#DIVERSIDAD BETA -----

#Specie -------

###Basal y pre-surgery (species) ----

b_diversity_species <- microbiota_long_recto %>%
  select(sample,otu,count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total >= 118486) %>%
  group_by(otu) %>%
  mutate(total = sum(count)) %>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>% 
  pivot_wider(names_from = otu, values_from = count, names_prefix = "otu", values_fill = 0) %>%
  as.data.frame()
b_diversity_species

View(b_diversity_species)

rownames(b_diversity_species)<-b_diversity_species$sample
b_diversity_species <- b_diversity_species[,-1]
b_diversity_species <- as.matrix(b_diversity_species)
#View(b_diversity)

#rarefraction ------

##Cálculo: diversidad alfa con rarefraction------

my_rarefy <- function(x, sample){
  x<- x[x>0]
  sum(1-exp(lchoose(sum(x)- x, sample) - lchoose(sum(X), sample)))
}

min_n_seqs <- microbiota_long_recto %>%
  group_by(sample) %>% 
  summarize(n_seqs = sum(count)) %>% 
  summarize(min = min(n_seqs)) %>% 
  pull(min)



#la muestra con menor número de lecturas es 118486

#View(b_diversity_species)


set.seed(123)

#rarefy(b_diversity_species, min_n_seqs)

otu_rarefied <- rrarefy(b_diversity_species, sample = min_n_seqs)%>%
  as_tibble(rownames= "sample") %>% 
  pivot_longer(-sample) 

rarecurve_data <- rarecurve(b_diversity_species, step=100)

map_dfr(rarecurve_data, bind_rows) %>% 
  bind_cols(sample= rownames(b_diversity_species),.) %>% 
  pivot_longer(-sample) %>% 
  drop_na() %>% 
  mutate(n_seqs = as.numeric(str_replace(name, "N", ""))) %>% 
  select(-name) %>%
  ggplot(aes(x=n_seqs, y=value, group=sample))+
  geom_vline(xintercept = min_n_seqs, color= "gray")+
  geom_line()+
  theme_classic()

microbiota_sdiversity_r <- otu_rarefied %>%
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
microbiota_sdiversity_r

#Diversidad alfa: especie-rarefraction -------

setwd("M:/Proyecto cáncer recto/Microbiota/Tanda1-Sec052024/Analisis_022025")

my_comparisons <- list(c("Responders", "Non-responders"))

my_comparisons2 <- list(c("basal", "pre_surgery"))

pdf("Graficos/diversidad_alfa_especie_rarefraction.pdf",width = 10, height = 15)

diversity_sgraph <- ggplot(microbiota_sdiversity_r, aes(x=moment, y=value, fill= moment))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  scale_fill_manual(values = c("#F8766D", "#00BFC4"))+
  stat_compare_means(comparisons = my_comparisons2, size = 4, paired = FALSE)+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(caption = "no statistical differences between groups")+
  xlab("") + ylab("Specie alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"), 
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph


diversity_sgraph1 <- microbiota_sdiversity_r %>%
  drop_na(mandard)%>%
  filter(moment == "basal") %>%
  ggplot(aes(x= mandard, y = value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  stat_compare_means(comparisons = my_comparisons, size = 4, paired = FALSE)+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(title= "Diversity in basal sample (specie)",
       caption = "no statistical differences between groups")+
  xlab("Mandard") + ylab("Specie alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph1

diversity_sgraph2 <- microbiota_sdiversity_r %>%
  drop_na(mandard)%>%
  filter(moment == "pre_surgery") %>%
  ggplot(aes(x= mandard, y = value, fill = mandard))+
  geom_dotplot(binaxis="y", stackdir = "center", dotsize = 2)+
  geom_boxplot(width = 0.6, fill = "NA", outlier.color = "NA")+
  stat_compare_means(comparisons = my_comparisons, size = 4, paired = FALSE)+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  facet_wrap(~metric, nrow = 4, scales = "free")+
  labs(title= "Diversity in pre-surgery sample (specie)",
       caption = "no statistical differences between groups")+
  xlab("Mandard") + ylab("Specie alpha diversity index value") + 
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 18),  
        axis.text.y = element_text(size = 18),
        axis.title = element_text(size = 18, face = "bold"),
        strip.text = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "none", plot.caption = element_text(size = 12, face= "bold"))
diversity_sgraph2

dev.off()


#calcular las distancias con rarefraction (Pone la misma cantidad de secuencias en cada muestra)

set.seed(19082017)
bray_distance1_species <- avgdist(b_diversity_species, dmethod= "bray", sample = 118486)

set.seed(1)
nmds1_species <- metaMDS(bray_distance1_species) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds1_species <- inner_join(metadata, nmds1_species)

metadata_nmds1_species <- metadata_nmds1_species %>% select(-c("sample_teogic", "mandard"))
metadata_nmds1_species$moment <- as.factor(metadata_nmds1_species$moment)

centroid1_species <- metadata_nmds1_species %>%
  group_by(moment) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#Permanova analysis ------
## Se puede incrementar el número de permutaciones para obtener un valor de p más exacto por ejemplo
#poner después de moment, permutations =1e3 - he probado y da igual. 
test1 <- adonis2(bray_distance1_species~metadata_nmds1_species$moment)

#para ver si hay diferencia en la dispersión de los datos 

bd<- betadisper(bray_distance1_species, metadata_nmds1_species$moment)

#para tener la p-value, estas dos opciones son posibles: 
anova(bd)
permutest(bd)

#También se puede evaluar la interacción ~ metadata_nmds1_species$moment*metadata_nmds1_specie$sexo
#str(test1)
p-value <- test1$`Pr(>F)`[1]

#https://www.youtube.com/watch?v=oLf0EpMJ4yA

###Basal species ----

b_diversity_species1 <- microbiota_long_recto %>%
  filter(moment == "basal") %>% 
  drop_na(mandard)%>%
  select(sample,otu,count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total >= 118486) %>%
  group_by(otu) %>%
  mutate(total = sum(count)) %>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>% 
  pivot_wider(names_from = otu, values_from = count, names_prefix = "otu") %>%
  as.data.frame()
b_diversity_species1


rownames(b_diversity_species1)<-b_diversity_species1$sample
b_diversity_species1 <- b_diversity_species1[,-1]
b_diversity_species1 <- as.matrix(b_diversity_species1)
#View(b_diversity_species1)

#calcular las distancias con refracción (Pone la misma cantidad de secuencias en cada muestra)

set.seed(19082017)
bray_distance_species1 <- avgdist(b_diversity_species1, dmethod= "bray", sample = min_n_seqs)

set.seed(1)
nmds_species1 <- metaMDS(bray_distance_species1) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_species1 <- inner_join(metadata, nmds_species1)

metadata_nmds_species1 <- metadata_nmds_species1 %>% 
  select(-c("sample_teogic", "moment")) %>%
  drop_na(mandard)


#metadata_nmds_species1$mandard <- recode(metadata_nmds_species1$mandard, "1.I" = "I-II",
                                        #"2.II" = "I-II",
                                        #"3.III" = "III-IV",
                                        #"4.IV" = "III-IV")

metadata_nmds_species1$mandard <- as.character(metadata_nmds_species1$mandard)

#metadata_nmds_species1 <- metadata_nmds_species1 %>%
  #mutate(mandard = replace_na(mandard, "unknown"))

metadata_nmds_species1$mandard <- factor(metadata_nmds_species1$mandard, 
                                            levels = c("Responders", "Non-responders"))

centroid2_species <- metadata_nmds_species1 %>%
  group_by(mandard) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))


metadata_nmds_species1$sexo <- as.factor(metadata_nmds_species1$sexo)

metadata_nmds_species1$sexo <- recode(metadata_nmds_species1$sexo, "mujer" = "female",
                                      "varon" = "male")

centroid2_species_sexo <- metadata_nmds_species1 %>%
  group_by(sexo) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))


#Permanova analysis ------
## Se puede incrementar el número de permutaciones para obtener un valor de p más exacto por ejemplo
#poner después de moment, permutations =1e3 - he probado y da igual. 
test2 <- adonis2(bray_distance_species1~metadata_nmds_species1$mandard)

#para evaluar la interacción mandard*sexo

test3 <- adonis2(bray_distance_species1~metadata_nmds_species1$mandard*metadata_nmds_species1$sexo)

#ajustando por sexo

test4 <- adonis2(bray_distance_species1~metadata_nmds_species1$mandard+metadata_nmds_species1$sexo)

str(test2)

#para ver si hay diferencia en la dispersión de los datos 

bd2 <- betadisper(bray_distance_species1, metadata_nmds_species1$mandard)



#para tener la p-value, estas dos opciones son posibles: 
anova(bd2)
permutest(bd2)

#También se puede evaluar la interacción ~ metadata_nmds1_species$moment*metadata_nmds1_specie$sexo
#str(test1)
p_value <- test2$`Pr(>F)`[1]


#str(metadata_nmds_species1)


###Presurgery species ----

b_diversity_species2 <- microbiota_long_recto %>%
  filter(moment == "pre_surgery") %>% 
  select(sample,otu,count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total >= 118486) %>%
  group_by(otu) %>%
  mutate(total = sum(count)) %>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>% 
  pivot_wider(names_from = otu, values_from = count, names_prefix = "otu") %>%
  as.data.frame()
b_diversity_species2


rownames(b_diversity_species2)<-b_diversity_species2$sample
b_diversity_species2 <- b_diversity_species2[,-1]
b_diversity_species2 <- as.matrix(b_diversity_species2)
#View(b_diversity_species2)

#calcular las distancias con refracción (Pone la misma cantidad de secuencias en cada muestra)

set.seed(19082017)
bray_distance_species2 <- avgdist(b_diversity_species2, dmethod= "bray", sample = 118486)

set.seed(1)
nmds_species2 <- metaMDS(bray_distance_species2) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_species2 <- inner_join(metadata, nmds_species2)

metadata_nmds_species2 <- metadata_nmds_species2 %>% 
  select(-c("sample_teogic", "moment")) %>%
  drop_na(mandard)


#metadata_nmds_species2$mandard <- recode(metadata_nmds_species2$mandard, "1.I" = "I-II",
                                        # "2.II" = "I-II",
                                         #"3.III" = "III-IV",
                                         #"4.IV" = "III-IV")
metadata_nmds_species2$mandard <- as.character(metadata_nmds_species2$mandard)

#metadata_nmds_species2 <- metadata_nmds_species2 %>%
  #mutate(mandard = replace_na(mandard, "unknown"))

metadata_nmds_species2$mandard <- factor(metadata_nmds_species2$mandard, 
                                         levels = c("Responders", "Non-responders"))


metadata_nmds_species2$mandard <- as.factor(metadata_nmds_species2$mandard)

centroid3_species <- metadata_nmds_species2 %>%
  group_by(mandard) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

metadata_nmds_species2$sexo <- as.factor(metadata_nmds_species2$sexo)

metadata_nmds_species2$sexo <- recode(metadata_nmds_species2$sexo, "mujer" = "female",
                                      "varon" = "male")

centroid3_species_sexo <- metadata_nmds_species2 %>%
  group_by(sexo) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))


#View(metadata_nmds)

##Genus-------

###Basal y pre-surgery (genus) -----


b_diversity_genus <- microbiota_long_recto %>%
  select(sample, genus, count, moment) %>%
  drop_na(genus) %>%
  group_by(sample, moment, genus) %>%
  summarize(count = sum(count), .groups = "drop")  %>%
  select(genus, sample, count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total >= 118486) %>%
  group_by(genus) %>%
  mutate(total = sum(count))%>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>%
  pivot_wider(names_from = genus, values_from = count) %>%
  as.data.frame()
b_diversity_genus


rownames(b_diversity_genus)<-b_diversity_genus$sample
b_diversity_genus <- b_diversity_genus[,-1]
b_diversity_genus <- as.matrix(b_diversity_genus)

#View(b_diversity_genus)

#calcular las distancias con rarefraction (Pone la misma cantidad de secuencias en cada muestra)

set.seed(19082017)
bray_distance_genus <- avgdist(b_diversity_genus, dmethod= "bray", sample = 118486)

set.seed(1)
nmds_genus <- metaMDS(bray_distance_genus) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_genus <- inner_join(metadata, nmds_genus)

metadata_nmds_genus <- metadata_nmds_genus %>% select(-c("sample_teogic", "mandard"))
metadata_nmds_genus$moment <- as.factor(metadata_nmds_genus$moment)

centroid_genus <- metadata_nmds_genus %>%
  group_by(moment) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#adonis(as.dist(bray_distance_genus)~metadata_nmds_genus$moment)

###Basal genus -----
b_diversity_genus1 <- microbiota_long_recto %>%
  filter(moment == "basal") %>%
  select(sample, genus, count) %>%
  drop_na(genus) %>%
  group_by(sample, genus) %>%
  summarize(count = sum(count), .groups = "drop")  %>%
  select(genus, sample, count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total > 118486) %>%
  group_by(genus) %>%
  mutate(total = sum(count))%>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>%
  pivot_wider(names_from = genus, values_from = count) %>%
  as.data.frame()
b_diversity_genus1


rownames(b_diversity_genus1)<-b_diversity_genus1$sample
b_diversity_genus1 <- b_diversity_genus1[,-1]
b_diversity_genus1 <- as.matrix(b_diversity_genus1)

#View(b_diversity_genus1)

#calcular las distancias con refracción (Pone la misma cantidad de secuencias en cada muestra)

set.seed(19082017)
bray_distance_genus1 <- avgdist(b_diversity_genus1, dmethod= "bray", sample = 118486)

set.seed(1)
nmds_genus1 <- metaMDS(bray_distance_genus1) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_genus1 <- inner_join(metadata, nmds_genus1)

metadata_nmds_genus1 <- metadata_nmds_genus1 %>% 
  select(-c("sample_teogic", "moment")) %>%
  drop_na(mandard)

metadata_nmds_genus1$mandard <- as.character(metadata_nmds_genus1$mandard)

#metadata_nmds_genus1 <- metadata_nmds_genus1 %>%
#mutate(mandard = replace_na(mandard, "unknown"))

metadata_nmds_genus1$mandard <- factor(metadata_nmds_genus1$mandard, 
                                       levels = c("Responders", "Non-responders"))


centroid_genus1 <- metadata_nmds_genus1 %>%
  group_by(mandard) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

metadata_nmds_genus1$sexo <- as.factor(metadata_nmds_genus1$sexo)

metadata_nmds_genus1$sexo <- recode(metadata_nmds_genus1$sexo, "mujer" = "female",
                                    "varon" = "male")


centroid_genus1_sexo <- metadata_nmds_genus1 %>%
  group_by(sexo) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

###Presurgery genus ------

b_diversity_genus2 <- microbiota_long_recto %>%
  filter(moment == "pre_surgery") %>%
  select(sample, genus, count) %>%
  drop_na(genus) %>%
  group_by(sample, genus) %>%
  summarize(count = sum(count), .groups = "drop")  %>%
  select(genus, sample, count) %>%
  group_by(sample) %>%
  mutate(total = sum(count)) %>%
  filter(total > 118486) %>%
  group_by(genus) %>%
  mutate(total = sum(count))%>%
  filter(total != 0) %>%
  ungroup() %>%
  select(-total) %>%
  pivot_wider(names_from = genus, values_from = count) %>%
  as.data.frame()
b_diversity_genus2


rownames(b_diversity_genus2)<-b_diversity_genus2$sample
b_diversity_genus2 <- b_diversity_genus2[,-1]
b_diversity_genus2 <- as.matrix(b_diversity_genus2)

#View(b_diversity_genus2)

#calcular las distancias con refracción (Pone la misma cantidad de secuencias en cada muestra)

set.seed(19082017)
bray_distance_genus2 <- avgdist(b_diversity_genus2, dmethod= "bray", sample = 118486)

set.seed(1)
nmds_genus2 <- metaMDS(bray_distance_genus2) %>%
  scores()%>%
  as_tibble(rownames = "sample")

metadata_nmds_genus2 <- inner_join(metadata, nmds_genus2)

metadata_nmds_genus2 <- metadata_nmds_genus2 %>% 
  select(-c("sample_teogic", "moment")) %>%
  drop_na(mandard)

metadata_nmds_genus2$mandard <- as.character(metadata_nmds_genus2$mandard)

#metadata_nmds_genus2 <- metadata_nmds_genus2 %>%
#mutate(mandard = replace_na(mandard, "unknown"))

metadata_nmds_genus2$mandard <- factor(metadata_nmds_genus2$mandard, 
                                       levels = c("Responders", "Non-responders"))



centroid_genus2 <- metadata_nmds_genus2 %>%
  group_by(mandard) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

metadata_nmds_genus2$sexo <- as.factor(metadata_nmds_genus2$sexo)

metadata_nmds_genus2$sexo <- recode(metadata_nmds_genus2$sexo, "mujer" = "female",
                                    "varon" = "male")

centroid_genus2_sexo <- metadata_nmds_genus2 %>%
  group_by(sexo) %>%
  summarize(NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))

#GRAFICOS DIVERSIDAD BETA ----------

setwd("M:/Proyecto cáncer recto/Microbiota/Analisis_022025")
#dir.create("Graficos/")


##Gráficos Bray-Curtis: specie

#table_bray_distance <- bray_distance1_species %>%
  #as.matrix() %>%
  #as.tibble(rownames = "sample") %>%
  #pivot_longer(-sample) %>%
  #filter((value != 0))


#View(table_bray_distance)

##Gráficos NMDS: specie -------

pdf("Graficos/nmdsBasalPresurgery_specie.pdf",width = 8, height = 6)


metadata_nmds1_species %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= moment))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid1_species, size=5, shape =21, color="black",
             aes(fill=moment), show.legend = FALSE) +
  labs(title= "NMDS diversity species by moment", color = "Moment")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))

metadata_nmds_species1  %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= sexo))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid2_species_sexo, size=5, shape =21, color="black",
             aes(fill=sexo), show.legend = FALSE) +
  labs(title= "NMDS diversity species in basal sample", color = "Sex")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))

metadata_nmds_species2  %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= sexo))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid3_species_sexo, size=5, shape =21, color="black",
             aes(fill=sexo), show.legend = FALSE) +
  labs(title= "NMDS diversity species in pre-surgery sample", color = "Sex")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))

metadata_nmds_species1 %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= mandard))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid2_species, size=5, shape =21, color="black",
             aes(fill=mandard), show.legend = FALSE) +
  scale_color_manual(values = c("chartreuse4", "red"))+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title= "NMDS diversity species in basal sample", color = "Mandard")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))

metadata_nmds_species2 %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= mandard))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid3_species, size=5, shape =21, color="black",
             aes(fill=mandard), show.legend = FALSE) +
  scale_color_manual(values = c("chartreuse4", "red"))+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title= "NMDS diversity species in pre-surgery sample", color = "Mandard")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))

dev.off()




#Prueba: sin refraction
#set.seed(19082017)
#bray_distance <- vegdist(b_diversity, method= "bray")
#nmds <- metaMDS(bray_distance)

#scores(nmds) %>%
  #as_tibble(rownames = "sample") %>%
  #ggplot(aes(x=NMDS1, y=NMDS2))+
  #geom_point()




##Gráficos NMDS:genus ----

pdf("Graficos/nmdsBasalPresurgery_genus.pdf",width = 8, height = 6)


metadata_nmds_genus %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= moment))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus, size=5, shape =21, color="black",
             aes(fill=moment), show.legend = FALSE) +
  labs(title= "NMDS diversity genus by moment", color = "Moment")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))

metadata_nmds_genus1 %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= sexo))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus1_sexo, size=5, shape =21, color="black",
             aes(fill=sexo), show.legend = FALSE) +
  labs(title= "NMDS diversity genus in basal sample", color = "Sex")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))

metadata_nmds_genus2 %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= sexo))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus2_sexo, size=5, shape =21, color="black",
             aes(fill=sexo), show.legend = FALSE) +
  labs(title= "NMDS diversity genus in pre-surgery sample", color = "Sex")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))



metadata_nmds_genus1 %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= mandard))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus1, size=5, shape =21, color="black",
             aes(fill=mandard), show.legend = FALSE) +
  scale_color_manual(values = c("chartreuse4", "red"))+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title= "NMDS diversity genus in basal sample", color = "Mandard")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))



metadata_nmds_genus2 %>%
  ggplot(aes(x=NMDS1, y=NMDS2, color= mandard))+
  geom_point(size = 4)+
  stat_ellipse(show.legend = FALSE)+
  geom_point(data=centroid_genus2, size=5, shape =21, color="black",
             aes(fill=mandard), show.legend = FALSE) +
  scale_color_manual(values = c("chartreuse4", "red"))+
  scale_fill_manual(values = c("chartreuse4", "red"))+
  labs(title= "NMDS diversity genus in pre-surgery sample", color = "Mandard")+
  theme_classic()+
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5), 
        legend.text = element_text(size = 14), 
        legend.title = element_text(size = 16),
        axis.text.x = element_text(size = 14),  
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16))


dev.off()


#COMPARISONS IN GENUS ----

library(broom)
library(ggtext)
library(ggrepel)
library(ggpubr)
library(rstatix)

##Basal vs pre-surgery ----

genus_composite <- microbiota_long_recto %>%
  group_by(sample, moment, genus) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment) %>%
  mutate(rel_abund = count/sum(count))

sig_genus2 <- genus_composite %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~moment, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value <= 0.01) %>%
  select(genus, p.value, p.adjust)
sig_genus2


##Basal ~Mandard-----

genus_composite_2 <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, genus, mandard) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, mandard) %>%
  mutate(rel_abund = count/sum(count))


sig_genus <- genus_composite_2 %>%
  filter(moment == "basal") %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~mandard, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value <= 0.04) %>%
  select(genus, p.value, p.adjust)
sig_genus


##Basal ~sexo-----



genus_composite_3 <- microbiota_long_recto %>%
  drop_na(mandard) %>%
  group_by(sample, moment, genus, sexo) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample, moment, sexo) %>%
  mutate(rel_abund = count/sum(count))

genus_composite_3$sexo <- recode(genus_composite_3$sexo, "varon" = "male",
                                 "mujer" = "female")

genus_composite_3$sexo <- factor(genus_composite_3$sexo,
                                 levels = c("female", "male"))

sig_genus3 <- genus_composite_3 %>%
  filter(moment == "basal") %>%
  nest(data = -genus) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~sexo, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value <= 0.02) %>%
  select(genus, p.value, p.adjust)
sig_genus3


##Gráficos comparisons ------

setwd("M:/Proyecto cáncer recto/Microbiota/Analisis_022025")

pdf("Graficos/Comparisons_genus.pdf",width = 8, height = 6)



genus_composite %>%
  inner_join(sig_genus2, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"),
         moment = factor(moment, levels = c("pre_surgery", "basal")))%>%
  ggplot(aes(x=rel_abund, y=genus, color= moment, fill= moment))+
  geom_jitter(position = position_jitterdodge(dodge.width = 0.8,
                                              jitter.width = 0.5), size= 3, shape=21)+
  stat_summary(fun.data = median_hilow, fun.args = list(conf.int = 0.5),
               geom = "pointrange",
               position = position_dodge(width = 0.8),
               color = "black", show.legend = FALSE)+
  labs(title= "Genus according with moment",
       caption = "Comparisons with p.value <= 0.01")+
  scale_x_log10()+
  scale_color_manual(NULL, breaks = c("basal", "pre_surgery"),
                     values = c("#F8766D", "#00BFC4"))+
  scale_fill_manual(NULL, breaks = c("basal", "pre_surgery"),
                    values = c("#F8766D", "#00BFC4"))+
  labs(x = "Relative abundance (%)", y=NULL)+
  theme_classic()+
  theme(
    axis.text.y = element_markdown(size= 12),
    axis.text.x = element_text(size =14),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    axis.title = element_text(size= 16),
    legend.position = "right",
    legend.text = element_text(size = 14), plot.caption = element_text(size = 12, face= "bold", hjust = -0.9)
  )

genus_composite %>%
  inner_join(sig_genus2, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"))%>%
  ggplot(aes(x=genus, y=rel_abund, color= moment, fill= moment))+
  geom_jitter(position = position_jitterdodge(dodge.width = 0.8,
                                              jitter.width = 0.5), size= 3, shape=21)+
  stat_summary(fun.data = median_hilow, fun.args = list(conf.int = 0.5),
               geom = "pointrange",
               position = position_dodge(width = 0.8),
               color = "black", show.legend = FALSE)+
  labs(title= "Genus according with moment",
       caption = "Comparisons with p.value <= 0.01")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("basal", "pre_surgery"),
                     values = c("#F8766D", "#00BFC4"))+
  scale_fill_manual(NULL, breaks = c("basal", "pre_surgery"),
                    values = c("#F8766D", "#00BFC4"))+
  labs(x = NULL, y= "Relative abundance (%)")+
  theme_classic()+
  theme(
    axis.text.x = element_markdown(size= 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size =14),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    axis.title = element_text(size= 16),
    legend.position = "right",
    legend.text = element_text(size = 14), plot.caption = element_text(size = 12, hjust = +1.2, face= "bold")
  )



genus_composite_2 %>%
  filter(moment == "basal") %>%
  inner_join(sig_genus, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"),
         mandard = factor(mandard, levels = c("Non-responders", "Responders")))%>%
  ggplot(aes(x=rel_abund, y=genus, color= mandard, fill= mandard))+
  geom_jitter(position = position_jitterdodge(dodge.width = 1,
                                              jitter.width = 0.5), size= 3, shape=21)+
  stat_summary(fun.data = median_hilow, fun.args = list(conf.int = 0.5),
               geom = "pointrange",
               position = position_dodge(width = 0.8),
               color = "black", show.legend = FALSE)+
  labs(title= "Genus in basal sample: by Mandard",
       caption = "Comparisons with p.value <= 0.05")+
  scale_x_log10()+
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  labs(x = "Relative abundance (%)", y=NULL)+
  theme_classic()+
  theme(
    axis.text.y = element_markdown(size= 12),
    axis.text.x = element_text(size =14),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    axis.title = element_text(size= 16),
    legend.position = "right",
    legend.text = element_text(size = 14), plot.caption = element_text(size = 12, face= "bold", hjust = -0.9)
  )



genus_composite_2 %>%
  filter(moment == "basal") %>%
  inner_join(sig_genus, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"))%>%
  ggplot(aes(x=genus, y=rel_abund, color= mandard, fill= mandard))+
  geom_jitter(position = position_jitterdodge(dodge.width = 1,
                                              jitter.width = 0.5), size= 3, shape=21)+
  stat_summary(fun.data = median_hilow, fun.args = list(conf.int = 0.5),
               geom = "pointrange",
               position = position_dodge(width = 0.8),
               color = "black", show.legend = FALSE)+
  labs(title= "Genus in basal sample: by Mandard",
       caption = "Comparisons with p.value <= 0.05")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("Responders", "Non-responders"),
                     values = c("chartreuse4", "red"))+
  scale_fill_manual(NULL, breaks = c("Responders", "Non-responders"),
                    values = c("chartreuse4", "red"))+
  labs(x = NULL, y="Relative abundance (%)")+
  theme_classic()+
  theme(
    axis.text.x = element_markdown(size= 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size =14),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    axis.title = element_text(size= 16),
    legend.position = "right",
    legend.text = element_text(size = 14), plot.caption = element_text(size = 12, hjust = +1.2, face= "bold")
  )

genus_composite_3 %>%
  inner_join(sig_genus3, by = "genus") %>%
  mutate(rel_abund = 100* (rel_abund + 1/20000),
         genus =str_replace(genus, "(.*)", "*\\1*"))%>%
  ggplot(aes(x=genus, y=rel_abund, color= sexo, fill= sexo))+
  geom_jitter(position = position_jitterdodge(dodge.width = 0.8,
                                              jitter.width = 0.5), size= 3, shape=21)+
  stat_summary(fun.data = median_hilow, fun.args = list(conf.int = 0.5),
               geom = "pointrange",
               position = position_dodge(width = 0.8),
               color = "black", show.legend = FALSE)+
  labs(title= "Genus according with sex",
       caption = "Comparisons with p.value <= 0.02")+
  scale_y_log10()+
  scale_color_manual(NULL, breaks = c("female", "male"),
                     values = c("#F8766D", "#00BFC4"))+
  scale_fill_manual(NULL, breaks = c("female", "male"),
                    values = c("#F8766D", "#00BFC4"))+
  labs(x = NULL, y= "Relative abundance (%)")+
  theme_classic()+
  theme(
    axis.text.x = element_markdown(size= 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size =14),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    axis.title = element_text(size= 16),
    legend.position = "right",
    legend.text = element_text(size = 14), plot.caption = element_text(size = 12, hjust = +1.2, face= "bold")
  )

dev.off()

##REPETIDAS----

repetidas <- microbiota_long_recto %>%
  drop_na(repetida) %>%
  group_by(sample, moment, family) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  ggplot(aes(x= sample, y = rel_abund, fill = family))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Family relative abundance and duplicated")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 18, face = "bold"),
        legend.position = "none")
repetidas 


repetidas2 <- microbiota_long_recto %>%
  drop_na(repetida) %>%
  group_by(sample, moment, genus) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  ggplot(aes(x= sample, y = rel_abund, fill = genus))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Genus relative abundance and duplicated")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 18, face = "bold"),
        legend.position = "none")
repetidas2

repetidas3 <- microbiota_long_recto %>%
  drop_na(repetida) %>%
  group_by(sample, moment, specie) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(moment) %>%
  mutate(rel_abund = count/sum(count)) %>%
  ggplot(aes(x= sample, y = rel_abund, fill = specie))+
  geom_bar(stat = "identity", position = "fill")+
  facet_wrap(~moment, ncol=1)+
  theme_classic()+
  labs(title= "Species relative abundance and duplicated")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 18, face = "bold"), 
        legend.position = "none")
repetidas3

tabla_repetidas <- microbiota_long_recto %>%
  drop_na(repetida) %>%
  group_by(sample, family) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample) %>%
  mutate(rel_abund = count/sum(count)) %>%
  pivot_wider(names_from = sample, values_from = c(count, rel_abund))
tabla_repetidas

tabla_repetidas2 <- microbiota_long_recto %>%
  drop_na(repetida) %>%
  group_by(sample, genus) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample) %>%
  mutate(rel_abund = count/sum(count)) %>%
  pivot_wider(names_from = sample, values_from = c(count, rel_abund))
tabla_repetidas2

tabla_repetidas3 <- microbiota_long_recto %>%
  drop_na(repetida) %>%
  group_by(sample, specie) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(sample) %>%
  mutate(rel_abund = count/sum(count)) %>%
  pivot_wider(names_from = sample, values_from = c(count, rel_abund))
tabla_repetidas3



setwd("M:/Proyecto cáncer recto/Microbiota/PrimerAnalisis_082024")
dir.create("Repetidas/")


writexl::write_xlsx(list("family" = tabla_repetidas, "genus" = tabla_repetidas2, "specie" = tabla_repetidas3),
                    "Repetidas/Comparacion_repetidas.xlsx")