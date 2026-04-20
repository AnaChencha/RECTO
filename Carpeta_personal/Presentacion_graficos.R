library(ggplot2)
library(gtsummary)
library(car)
library(rstatix)
library(cutpointr)
library(vegan)
library(ggtext)
library(ggrepel)
library(ggbreak)
library(pals) 
library(dplyr)
library(data.table)
library(readr)
library(utils)
library(maftools)
library(coin)
library(irr)
library(epiR)
library(here)
library(writexl)
library(readxl)
library(colorspace)

ctDNA_QC <- read_xlsx(
  here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "ctDNA_QC", col_names = TRUE)

res4 <- cor.test(
  log10(ctDNA_QC$CFDNA_percentage), 
  log10(ctDNA_QC$ng_total),
  use = "complete.obs",
  method = "pearson"
)

r4 <- res4$estimate
p4 <- res4$p.value

text_label4 <- paste0("r = ", round(r4,2), "\np = ", signif(p4, 3))

D <- ctDNA_QC %>% 
  ggplot(aes(x=log10(CFDNA_percentage), y=log10(ng_total), color = detection_class)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, color = "black")+
  scale_color_manual(
    values = c("selected" = "black",
               "quitadas" = "red")
  )+
  annotate("text", 
           x= 1.8,
           y= 2.5,
           label = text_label4,
           hjust = 0,
           vjust = 0,
           size = 5
  ) +
  theme(
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    panel.background = element_blank(),
    axis.text = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 16, face = "bold")
  )



microbiota_long_filter <- read_xlsx(
  here("Datasets", "Microbiota_join.xlsx"), sheet = "microbiota_long_filter_mas10por", col_names = TRUE)

Firmicutes_bacteroidetes <- microbiota_long_filter %>% 
  mutate(phylum = str_replace_all(phylum, "_[ABCDG]", ""),
         phylum = str_replace_all(phylum, "_370539", ""),
         phylum = str_replace_all(phylum, "_370541", "")) %>% 
  select(phylum, count, codigo_BB, Sample, response) %>% 
  group_by(codigo_BB, Sample, response, phylum) %>% 
  dplyr::summarize(count = sum(count), .groups = "drop") %>%
  drop_na() %>% 
  group_by(codigo_BB, Sample) %>% 
  mutate(rel_abund = count/sum(count)) 

Firmicutes_bacteroidetes %>%  count(Sample)

phylum_graph_basal <- Firmicutes_bacteroidetes %>%
  filter(Sample == "basal") %>% 
  drop_na(phylum) %>% 
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count), .groups = "drop") %>%
  group_by(phylum) %>% 
  mutate(rel_abund_total = sum(rel_abund)) %>%
  ggplot(aes(x= response, y = rel_abund, fill = reorder(phylum, rel_abund_total)))+
  geom_bar(stat = "identity", position = "fill")+
  scale_y_continuous(labels = scales::percent_format(scale = 100))+
  scale_fill_manual(values = c("#808000", "#ffd8b1", "#e6194B", "#aaffc3", "#4363d8", 
                               "#f58231", "#911eb4", "#bfef45", "#9A6324", "#3cb44b", 
                               "#ffe119", "#469990", "#f032e6"))+
  theme_classic()+
  labs(title= "Phylum relative abundance: basal")+
  xlab("") + ylab("Relative abundance (%)")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right", legend.title = element_blank())
phylum_graph_basal



phylum_graph_PT <- Firmicutes_bacteroidetes %>%
  filter(Sample == "pre_surgery") %>% 
  drop_na(phylum) %>% 
  group_by(codigo_BB) %>%
  mutate(rel_abund = count/sum(count), .groups = "drop") %>%
  group_by(phylum) %>% 
  mutate(rel_abund_total = sum(rel_abund)) %>%
  ggplot(aes(x= response, y = rel_abund, fill = reorder(phylum, rel_abund_total)))+
  geom_bar(stat = "identity", position = "fill")+
  scale_y_continuous(labels = scales::percent_format(scale = 100))+
  scale_fill_manual(values = c("#f032e6", "#808000", "#ffd8b1", "#e6194B", "#aaffc3", "#4363d8", 
                               "#f58231", "#911eb4", "#bfef45", "#9A6324", "#3cb44b", 
                               "#ffe119", "#469990"))+
  theme_classic()+
  labs(title= "Phylum relative abundance: post-NAT")+
  xlab("") + ylab("Relative abundance (%)")+
  theme(axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 14),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        legend.position = "right", legend.title = element_blank())
phylum_graph_PT

str(microbiota_long_filter)

labels <- c("basal" = "Basal", "pre_surgery" = "Post_NAT")

genus_graph_2 <-
  microbiota_long_filter %>%
  drop_na(genus) %>%
  group_by(codigo_BB) %>%
  mutate(rel_abund = count / sum(count), .groups = "drop") %>%
  ggplot(aes(x = response, y = rel_abund, fill = genus)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent_format(scale = 100))+
  theme_classic() +
  xlab("") +
  facet_wrap(~Sample, labeller = as_labeller(labels))+
  ylab("Relative abundance") +
  theme(
    axis.title = element_text(face = "bold", size = 16),
    axis.text = element_text(face = "bold", size = 12),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    legend.position = "none",
    aspect.ratio = 25 / 9, strip.text = element_text(face = "bold", size = 14)
  )



ctDNA_selected <- read_xlsx(
  here("Docs_extra", "ctDNA", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_selected", col_names = TRUE)


ctDNA_selected_2 <- ctDNA_selected %>% 
  mutate(
    VAF = 
      case_when(
        ClinGen_CGC_VICC %in% c("Likely_Benign", "Benign", "Low_oncogenic_support", "Uncertain") ~ 0,
        TRUE ~ VAF)
  ) %>% 
  group_by(Sample.ID) %>% 
  mutate(VAF_2 = sum(VAF)) %>% 
  ungroup()



df_max <- ctDNA_selected_2 %>%
  group_by(Sample.ID) %>%
  slice_max(order_by = VAF, n = 1, with_ties = FALSE) %>%
  ungroup() %>% 
  rename(VAF_3 = VAF) %>% 
  select(Sample.ID, VAF_3)


ctDNA_selected_2 <- ctDNA_selected_2 %>% 
  left_join(df_max, by = "Sample.ID")

df_mostfreq <- ctDNA_selected_2 %>%
  group_by(Sample.ID) %>%
  slice_max(order_by = VAF, n = 1, with_ties = FALSE) %>%
  ungroup() %>% 
  drop_na(response) %>% 
  mutate(
    ClinGen_CGC_VICC = 
      case_when(
        is.na(ClinGen_CGC_VICC) ~ "no mutation", 
        ClinGen_CGC_VICC == "Uncertain" ~ "no mutation",
        TRUE ~ ClinGen_CGC_VICC),
    Genes = 
      case_when(
        ClinGen_CGC_VICC == "no mutation" ~ NA,
        TRUE ~ Genes),
    ClinGen_CGC_VICC = 
      factor(ClinGen_CGC_VICC,
             levels = c("Oncogenic", "Likely_Oncogenic", "Moderate_Oncogenic_Support", "no mutation"))
  )


str(df_mostfreq)

A <- df_mostfreq %>% 
  select(codigo_BB, Sample.Type, response, Genes, Coding, ClinGen_CGC_VICC) %>% 
  filter(Sample.Type == "basal") %>% 
  arrange(Genes)

B <- df_mostfreq %>% 
  select(codigo_BB, Sample.Type, response, Genes, Coding, ClinGen_CGC_VICC) %>% 
  filter(Sample.Type == "post_NAT") %>% 
  arrange(Genes)


setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Docs_extra/ctDNA")
writexl::write_xlsx(list("basal" = A, "post_NAT" = B),
                    "VAF_mostfrequent.xlsx")

View(B)

