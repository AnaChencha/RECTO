#Código de las comparaciones usando Wilcoxon 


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

##Comparisons-------

##En 10% o más--------

### Basal

#### Phylum

```{r}
phylum_composite_basal <- 
  microbiota_long_filter %>%
  filter(Sample == "basal") %>%
  group_by(codigo_BB, response, phylum) %>%
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count))


sig_phylum_basal <- phylum_composite_basal %>%
  nest(data = -phylum) %>%
  mutate(test = map(.x=data, ~wilcox.test(rel_abund~response, data=.x) %>% tidy))%>%
  unnest(test) %>% 
  mutate(p.adjust = p.adjust(p.value, method = "BH")) %>%
  dplyr::filter(p.value < 0.05) %>%
  select(phylum, p.value, p.adjust) %>% 
  arrange(p.value) %>% print(n=50)







###Poco frecuentes ------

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