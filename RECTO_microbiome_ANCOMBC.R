#ANÁLISIS IRENE
#Microbiome data analysis - Package: ANCOMBC
#Date: 29/10/2025

#Install packages----

if(!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("ANCOMBC")

#Load packages----
library("ANCOMBC")
library("phyloseq")
library("tidyverse")
library("readxl")
library("ape")

#GENUS----

##Basal no filter----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_nofilter_basal_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                    sheet = "microbiota_nofilter_basal")
         
OTU_mat_nofilter_basal_genus <- OTU_mat_nofilter_basal_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(-c(phylum, class, order, family, genus))

OTU_mat_nofilter_basal_genus <- as.matrix(OTU_mat_nofilter_basal_genus)
#class(OTU_mat_nofilter_basal_genus)
  
#Taxonomy table (TAX)
TAX_mat_nofilter_basal_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                    sheet = "microbiota_nofilter_basal")

TAX_mat_nofilter_basal_genus <- TAX_mat_nofilter_basal_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(c(phylum, class, order, family, genus))

TAX_mat_nofilter_basal_genus <- as.matrix(TAX_mat_nofilter_basal_genus)
#class(TAX_mat)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_basal_genus <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "basal")

#Create the phyloseq object
OTU_nofilter_basal_genus = otu_table(OTU_mat_nofilter_basal_genus, taxa_are_rows = TRUE)
TAX_nofilter_basal_genus = tax_table(TAX_mat_nofilter_basal_genus)
samples_basal_genus = sample_data(Sample_mat_basal_genus)
physeq_nofilter_basal_genus = phyloseq(OTU_nofilter_basal_genus, TAX_nofilter_basal_genus, samples_basal_genus)

#Phylogenetic tree
random_tree_nofilter_basal_genus = rtree(ntaxa(physeq_nofilter_basal_genus), rooted = TRUE, tip.label=taxa_names(physeq_nofilter_basal_genus))

#Merge the phyloseq object
physeq_nofilter_basal_genus = phyloseq(OTU_nofilter_basal_genus, TAX_nofilter_basal_genus, samples_basal_genus, random_tree_nofilter_basal_genus)
physeq_nofilter_basal_genus



#Run ANCOMBC function using the phyloseq object
out_nofilter_basal_genus = ancombc(data=physeq_nofilter_basal_genus, 
              taxa_are_rows = TRUE,
              tax_leve = "genus",
              pseudo = 1,
              formula = "mandard",
              p_adj_method = "hochberg",
              prv_cut = 0,
              lib_cut = 0,
              group = "mandard",
              struc_zero = TRUE,
              neg_lb = TRUE,
              conserve = TRUE,
              alpha = 0.05,
              verbose = TRUE)

res_nofilter_basal_genus = out_nofilter_basal_genus$res

#Log Fold Changes
lfc_nofilter_basal_genus = res_nofilter_basal_genus$lfc

  col_name_lfc_nofilter_basal_genus <- c("Genus", "Intercept", "lfc_GoodResponse")
  colnames(lfc_nofilter_basal_genus) = col_name_lfc_nofilter_basal_genus
  lfc_nofilter_basal_genus <- lfc_nofilter_basal_genus %>%
    select(-c(Intercept))

  lfc_nofilter_basal_genus <- as.data.frame(lfc_nofilter_basal_genus)

#Standard Errors
se_nofilter_basal_genus = res_nofilter_basal_genus$se

  col_name_se_nofilter_basal_genus <- c("Genus", "Intercept", "se_GoodResponse")
  colnames(se_nofilter_basal_genus) = col_name_se_nofilter_basal_genus
  se_nofilter_basal_genus <- se_nofilter_basal_genus%>%
    select(-c(Intercept))
  
  se_nofilter_basal_genus <- as.data.frame(se_nofilter_basal_genus)

#Test statistic
W_nofilter_basal_genus = res_nofilter_basal_genus$W

  col_name_W_nofilter_basal_genus <- c("Genus", "Intercept", "W_GoodResponse")
  colnames(W_nofilter_basal_genus) = col_name_W_nofilter_basal_genus
  W_nofilter_basal_genus<- W_nofilter_basal_genus%>%
    select(-Intercept)
  
  W_nofilter_basal_genus <- as.data.frame(W_nofilter_basal_genus)
  
#P values
p_nofilter_basal_genus = res_nofilter_basal_genus$p_val

  col_name_p_nofilter_basal_genus <- c("Genus", "Intercept", "p_GoodResponse")
  colnames(p_nofilter_basal_genus) = col_name_p_nofilter_basal_genus
  p_nofilter_basal_genus<- p_nofilter_basal_genus%>%
    select(-Intercept)
  
  p_nofilter_basal_genus <- as.data.frame(p_nofilter_basal_genus)

#Q values
q_nofilter_basal_genus = res_nofilter_basal_genus$q_val

  col_name_q_nofilter_basal_genus <- c("Genus", "Intercept", "q_GoodResponse")
  colnames(q_nofilter_basal_genus) = col_name_q_nofilter_basal_genus
  q_nofilter_basal_genus<- q_nofilter_basal_genus%>%
    select(-Intercept)

  q_nofilter_basal_genus <- as.data.frame(q_nofilter_basal_genus)

#Diferentially abundant taxa
diff_abn_nofilter_basal_genus = res_nofilter_basal_genus$diff_abn

  col_name_diff_abn_nofilter_basal_genus <- c("Genus", "Intercept", "diff_abn_GoodResponse")
  colnames(diff_abn_nofilter_basal_genus) = col_name_diff_abn_nofilter_basal_genus
  diff_abn_nofilter_basal_genus<- diff_abn_nofilter_basal_genus%>%
    select(-Intercept)

  diff_abn_nofilter_basal_genus <- as.data.frame(diff_abn_nofilter_basal_genus)


#Bias-corrected abundances


#Results df
results_nofilter_basal_genus <- lfc_nofilter_basal_genus %>%
  left_join(se_nofilter_basal_genus, by = "Genus")
results_nofilter_basal_genus <- results_nofilter_basal_genus %>%
  left_join(W_nofilter_basal_genus, by = "Genus")
results_nofilter_basal_genus <- results_nofilter_basal_genus %>%
  left_join(p_nofilter_basal_genus, by = "Genus")
results_nofilter_basal_genus <- results_nofilter_basal_genus %>%
  left_join(q_nofilter_basal_genus, by = "Genus")
results_nofilter_basal_genus <- results_nofilter_basal_genus %>%
  left_join(diff_abn_nofilter_basal_genus, by = "Genus")
 
 
#Visualization for mandard
df_nofilter_basal_genus <-  results_nofilter_basal_genus %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Genus=fct_reorder(Genus, lfc_GoodResponse))

plot_nofilter_basal_genus <- df_nofilter_basal_genus %>%
  ggplot(aes(x=Genus, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes No filter Basal - Genus")
plot_nofilter_basal_genus

##Basal filter----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_filter_basal_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                    sheet = "microbiota_filter_basal")

OTU_mat_filter_basal_genus <- OTU_mat_filter_basal_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(-c(phylum, class, order, family, genus))

OTU_mat_filter_basal_genus <- as.matrix(OTU_mat_filter_basal_genus)
#class(OTU_mat_filter_basal_genus)

#Taxonomy table (TAX)
TAX_mat_filter_basal_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                    sheet = "microbiota_filter_basal")

TAX_mat_filter_basal_genus <- TAX_mat_filter_basal_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(c(phylum, class, order, family, genus))

TAX_mat_filter_basal_genus <- as.matrix(TAX_mat_filter_basal_genus)
#class(TAX_mat)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_basal_genus <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "basal")

#Create the phyloseq object
OTU_filter_basal_genus = otu_table(OTU_mat_filter_basal_genus, taxa_are_rows = TRUE)
TAX_filter_basal_genus = tax_table(TAX_mat_filter_basal_genus)
samples_basal_genus = sample_data(Sample_mat_basal_genus)
physeq_filter_basal_genus = phyloseq(OTU_filter_basal_genus, TAX_filter_basal_genus, samples_basal_genus)

#Phylogenetic tree
random_tree_filter_basal_genus = rtree(ntaxa(physeq_filter_basal_genus), rooted = TRUE, tip.label=taxa_names(physeq_filter_basal_genus))

#Merge the phyloseq object
physeq_filter_basal_genus = phyloseq(OTU_filter_basal_genus, TAX_filter_basal_genus, samples_basal_genus, random_tree_filter_basal_genus)
physeq_filter_basal_genus



#Run ANCOMBC function using the phyloseq object
out_filter_basal_genus = ancombc(data=physeq_filter_basal_genus, 
                             taxa_are_rows = TRUE,
                             tax_leve = "genus",
                             pseudo = 1,
                             formula = "mandard",
                             p_adj_method = "hochberg",
                             prv_cut = 0,
                             lib_cut = 0,
                             group = "mandard",
                             struc_zero = TRUE,
                             neg_lb = TRUE,
                             conserve = TRUE,
                             alpha = 0.05,
                             verbose = TRUE)

res_filter_basal_genus = out_filter_basal_genus$res

#Log Fold Changes
lfc_filter_basal_genus = res_filter_basal_genus$lfc

col_name_lfc_filter_basal_genus <- c("Genus", "Intercept", "lfc_GoodResponse")
colnames(lfc_filter_basal_genus) = col_name_lfc_filter_basal_genus
lfc_filter_basal_genus <- lfc_filter_basal_genus %>%
  select(-c(Intercept))

lfc_filter_basal_genus <- as.data.frame(lfc_filter_basal_genus)

#Standard Errors
se_filter_basal_genus = res_filter_basal_genus$se

col_name_se_filter_basal_genus <- c("Genus", "Intercept", "se_GoodResponse")
colnames(se_filter_basal_genus) = col_name_se_filter_basal_genus
se_filter_basal_genus <- se_filter_basal_genus%>%
  select(-c(Intercept))

se_filter_basal_genus <- as.data.frame(se_filter_basal_genus)

#Test statistic
W_filter_basal_genus = res_filter_basal_genus$W

col_name_W_filter_basal_genus <- c("Genus", "Intercept", "W_GoodResponse")
colnames(W_filter_basal_genus) = col_name_W_filter_basal_genus
W_filter_basal_genus<- W_filter_basal_genus%>%
  select(-Intercept)

W_filter_basal_genus <- as.data.frame(W_filter_basal_genus)

#P values
p_filter_basal_genus = res_filter_basal_genus$p_val

col_name_p_filter_basal_genus <- c("Genus", "Intercept", "p_GoodResponse")
colnames(p_filter_basal_genus) = col_name_p_filter_basal_genus
p_filter_basal_genus<- p_filter_basal_genus%>%
  select(-Intercept)

p_filter_basal_genus <- as.data.frame(p_filter_basal_genus)

#Q values
q_filter_basal_genus = res_filter_basal_genus$q_val

col_name_q_filter_basal_genus <- c("Genus", "Intercept", "q_GoodResponse")
colnames(q_filter_basal_genus) = col_name_q_filter_basal_genus
q_filter_basal_genus<- q_filter_basal_genus%>%
  select(-Intercept)

q_filter_basal_genus <- as.data.frame(q_filter_basal_genus)

#Diferentially abundant taxa
diff_abn_filter_basal_genus = res_filter_basal_genus$diff_abn

col_name_diff_abn_filter_basal_genus <- c("Genus", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_filter_basal_genus) = col_name_diff_abn_filter_basal_genus
diff_abn_filter_basal_genus<- diff_abn_filter_basal_genus%>%
  select(-Intercept)

diff_abn_filter_basal_genus <- as.data.frame(diff_abn_filter_basal_genus)


#Bias-corrected abundances


#Results df
results_filter_basal_genus <- lfc_filter_basal_genus %>%
  left_join(se_filter_basal_genus, by = "Genus")
results_filter_basal_genus <- results_filter_basal_genus %>%
  left_join(W_filter_basal_genus, by = "Genus")
results_filter_basal_genus <- results_filter_basal_genus %>%
  left_join(p_filter_basal_genus, by = "Genus")
results_filter_basal_genus <- results_filter_basal_genus %>%
  left_join(q_filter_basal_genus, by = "Genus")
results_filter_basal_genus <- results_filter_basal_genus %>%
  left_join(diff_abn_filter_basal_genus, by = "Genus")


#Visualization for mandard
df_filter_basal_genus <-  results_filter_basal_genus %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Genus=fct_reorder(Genus, lfc_GoodResponse))

plot_filter_basal_genus <- df_filter_basal_genus %>%
  ggplot(aes(x=Genus, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes Filter Basal - Genus")
plot_filter_basal_genus


##Basal Menos 10 ----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_menos10por_basal_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                 sheet = "microbiota_menos10por_basal")

OTU_mat_menos10por_basal_genus <- OTU_mat_menos10por_basal_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(-c(phylum, class, order, family, genus))

OTU_mat_menos10por_basal_genus <- as.matrix(OTU_mat_menos10por_basal_genus)
#class(OTU_mat_menos10por_basal_genus)

#Taxonomy table (TAX)
TAX_mat_menos10por_basal_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                 sheet = "microbiota_menos10por_basal")

TAX_mat_menos10por_basal_genus <- TAX_mat_menos10por_basal_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(c(phylum, class, order, family, genus))

TAX_mat_menos10por_basal_genus <- as.matrix(TAX_mat_menos10por_basal_genus)
#class(TAX_mat_menos10por_basal_genus)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_basal_genus <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "basal")

#Create the phyloseq object
OTU_menos10por_basal_genus = otu_table(OTU_mat_menos10por_basal_genus, taxa_are_rows = TRUE)
TAX_menos10por_basal_genus = tax_table(TAX_mat_menos10por_basal_genus)
samples_basal_genus = sample_data(Sample_mat_basal_genus)
physeq_menos10por_basal_genus = phyloseq(OTU_menos10por_basal_genus, TAX_menos10por_basal_genus, samples_basal_genus)

#Phylogenetic tree
random_tree_menos10por_basal_genus = rtree(ntaxa(physeq_menos10por_basal_genus), rooted = TRUE, tip.label=taxa_names(physeq_menos10por_basal_genus))

#Merge the phyloseq object
physeq_menos10por_basal_genus = phyloseq(OTU_menos10por_basal_genus, TAX_menos10por_basal_genus, samples_basal_genus, random_tree_menos10por_basal_genus)
physeq_menos10por_basal_genus



#Run ANCOMBC function using the phyloseq object
out_menos10por_basal_genus = ancombc(data=physeq_menos10por_basal_genus, 
                          taxa_are_rows = TRUE,
                          tax_leve = "genus",
                          pseudo = 1,
                          formula = "mandard",
                          p_adj_method = "hochberg",
                          prv_cut = 0,
                          lib_cut = 0,
                          group = "mandard",
                          struc_zero = TRUE,
                          neg_lb = TRUE,
                          conserve = TRUE,
                          alpha = 0.05,
                          verbose = TRUE)

res_menos10por_basal_genus = out_menos10por_basal_genus$res

#Log Fold Changes
lfc_menos10por_basal_genus = res_menos10por_basal_genus$lfc

col_name_lfc_menos10por_basal_genus <- c("Genus", "Intercept", "lfc_GoodResponse")
colnames(lfc_menos10por_basal_genus) = col_name_lfc_menos10por_basal_genus
lfc_menos10por_basal_genus <- lfc_menos10por_basal_genus %>%
  select(-c(Intercept))

lfc_menos10por_basal_genus <- as.data.frame(lfc_menos10por_basal_genus)

#Standard Errors
se_menos10por_basal_genus = res_menos10por_basal_genus$se

col_name_se_menos10por_basal_genus <- c("Genus", "Intercept", "se_GoodResponse")
colnames(se_menos10por_basal_genus) = col_name_se_menos10por_basal_genus
se_menos10por_basal_genus <- se_menos10por_basal_genus%>%
  select(-c(Intercept))

se_menos10por_basal_genus <- as.data.frame(se_menos10por_basal_genus)

#Test statistic
W_menos10por_basal_genus = res_menos10por_basal_genus$W

col_name_W_menos10por_basal_genus <- c("Genus", "Intercept", "W_GoodResponse")
colnames(W_menos10por_basal_genus) = col_name_W_menos10por_basal_genus
W_menos10por_basal_genus<- W_menos10por_basal_genus%>%
  select(-Intercept)

W_menos10por_basal_genus <- as.data.frame(W_menos10por_basal_genus)

#P values
p_menos10por_basal_genus = res_menos10por_basal_genus$p_val

col_name_p_menos10por_basal_genus <- c("Genus", "Intercept", "p_GoodResponse")
colnames(p_menos10por_basal_genus) = col_name_p_menos10por_basal_genus
p_menos10por_basal_genus<- p_menos10por_basal_genus%>%
  select(-Intercept)

p_menos10por_basal_genus <- as.data.frame(p_menos10por_basal_genus)

#Q values
q_menos10por_basal_genus = res_menos10por_basal_genus$q_val

col_name_q_menos10por_basal_genus <- c("Genus", "Intercept", "q_GoodResponse")
colnames(q_menos10por_basal_genus) = col_name_q_menos10por_basal_genus
q_menos10por_basal_genus<- q_menos10por_basal_genus%>%
  select(-Intercept)

q_menos10por_basal_genus <- as.data.frame(q_menos10por_basal_genus)

#Diferentially abundant taxa
diff_abn_menos10por_basal_genus = res_menos10por_basal_genus$diff_abn

col_name_diff_abn_menos10por_basal_genus <- c("Genus", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_menos10por_basal_genus) = col_name_diff_abn_menos10por_basal_genus
diff_abn_menos10por_basal_genus<- diff_abn_menos10por_basal_genus%>%
  select(-Intercept)

diff_abn_menos10por_basal_genus <- as.data.frame(diff_abn_menos10por_basal_genus)


#Bias-corrected abundances


#Results df
results_menos10por_basal_genus <- lfc_menos10por_basal_genus %>%
  left_join(se_menos10por_basal_genus, by = "Genus")
results_menos10por_basal_genus <- results_menos10por_basal_genus %>%
  left_join(W_menos10por_basal_genus, by = "Genus")
results_menos10por_basal_genus <- results_menos10por_basal_genus %>%
  left_join(p_menos10por_basal_genus, by = "Genus")
results_menos10por_basal_genus <- results_menos10por_basal_genus %>%
  left_join(q_menos10por_basal_genus, by = "Genus")
results_menos10por_basal_genus <- results_menos10por_basal_genus %>%
  left_join(diff_abn_menos10por_basal_genus, by = "Genus")


#Visualization for mandard
df_menos10por_basal_genus <-  results_menos10por_basal_genus %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Genus=fct_reorder(Genus, lfc_GoodResponse))

plot_menos10por_basal_genus <- df_menos10por_basal_genus %>%
  ggplot(aes(x=Genus, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes Menos 10 basal - Genus")
plot_menos10por_basal_genus




##Post Treatment No filter ----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_nofilter_PT_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                    sheet = "microbiota_nofilter_PT")

OTU_mat_nofilter_PT_genus <- OTU_mat_nofilter_PT_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(-c(phylum, class, order, family, genus))

OTU_mat_nofilter_PT_genus <- as.matrix(OTU_mat_nofilter_PT_genus)
#class(OTU_mat_nofilter_PT_genus)

#Taxonomy table (TAX)
TAX_mat_nofilter_PT_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                    sheet = "microbiota_nofilter_PT")

TAX_mat_nofilter_PT_genus <- TAX_mat_nofilter_PT_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(c(phylum, class, order, family, genus))

TAX_mat_nofilter_PT_genus <- as.matrix(TAX_mat_nofilter_PT_genus)
#class(TAX_mat_nofilter_PT_genus)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_PT_genus <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_nofilter_PT_genus = otu_table(OTU_mat_nofilter_PT_genus, taxa_are_rows = TRUE)
TAX_nofilter_PT_genus = tax_table(TAX_mat_nofilter_PT_genus)
samples_PT_genus = sample_data(Sample_mat_PT_genus)
physeq_nofilter_PT_genus = phyloseq(OTU_nofilter_PT_genus, TAX_nofilter_PT_genus, samples_PT_genus)

#Phylogenetic tree
random_tree_nofilter_PT_genus = rtree(ntaxa(physeq_nofilter_PT_genus), rooted = TRUE, tip.label=taxa_names(physeq_nofilter_PT_genus))

#Merge the phyloseq object
physeq_nofilter_PT_genus = phyloseq(OTU_nofilter_PT_genus, TAX_nofilter_PT_genus, samples_PT_genus, random_tree_nofilter_PT_genus)
physeq_nofilter_PT_genus



#Run ANCOMBC function using the phyloseq object
out_nofilter_PT_genus = ancombc(data=physeq_nofilter_PT_genus, 
                             taxa_are_rows = TRUE,
                             tax_leve = "genus",
                             pseudo = 1,
                             formula = "mandard",
                             p_adj_method = "hochberg",
                             prv_cut = 0,
                             lib_cut = 0,
                             group = "mandard",
                             struc_zero = TRUE,
                             neg_lb = TRUE,
                             conserve = TRUE,
                             alpha = 0.05,
                             verbose = TRUE)

res_nofilter_PT_genus = out_nofilter_PT_genus$res

#Log Fold Changes
lfc_nofilter_PT_genus = res_nofilter_PT_genus$lfc

col_name_lfc_nofilter_PT_genus <- c("Genus", "Intercept", "lfc_GoodResponse")
colnames(lfc_nofilter_PT_genus) = col_name_lfc_nofilter_PT_genus
lfc_nofilter_PT_genus <- lfc_nofilter_PT_genus %>%
  select(-c(Intercept))

lfc_nofilter_PT_genus <- as.data.frame(lfc_nofilter_PT_genus)

#Standard Errors
se_nofilter_PT_genus = res_nofilter_PT_genus$se

col_name_se_nofilter_PT_genus <- c("Genus", "Intercept", "se_GoodResponse")
colnames(se_nofilter_PT_genus) = col_name_se_nofilter_PT_genus
se_nofilter_PT_genus <- se_nofilter_PT_genus%>%
  select(-c(Intercept))

se_nofilter_PT_genus <- as.data.frame(se_nofilter_PT_genus)

#Test statistic
W_nofilter_PT_genus = res_nofilter_PT_genus$W

col_name_W_nofilter_PT_genus <- c("Genus", "Intercept", "W_GoodResponse")
colnames(W_nofilter_PT_genus) = col_name_W_nofilter_PT_genus
W_nofilter_PT_genus<- W_nofilter_PT_genus%>%
  select(-Intercept)

W_nofilter_PT_genus <- as.data.frame(W_nofilter_PT_genus)

#P values
p_nofilter_PT_genus = res_nofilter_PT_genus$p_val

col_name_p_nofilter_PT_genus <- c("Genus", "Intercept", "p_GoodResponse")
colnames(p_nofilter_PT_genus) = col_name_p_nofilter_PT_genus
p_nofilter_PT_genus<- p_nofilter_PT_genus%>%
  select(-Intercept)

p_nofilter_PT_genus <- as.data.frame(p_nofilter_PT_genus)

#Q values
q_nofilter_PT_genus = res_nofilter_PT_genus$q_val

col_name_q_nofilter_PT_genus <- c("Genus", "Intercept", "q_GoodResponse")
colnames(q_nofilter_PT_genus) = col_name_q_nofilter_PT_genus
q_nofilter_PT_genus<- q_nofilter_PT_genus%>%
  select(-Intercept)

q_nofilter_PT_genus <- as.data.frame(q_nofilter_PT_genus)

#Diferentially abundant taxa
diff_abn_nofilter_PT_genus = res_nofilter_PT_genus$diff_abn

col_name_diff_abn_nofilter_PT_genus <- c("Genus", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_nofilter_PT_genus) = col_name_diff_abn_nofilter_PT_genus
diff_abn_nofilter_PT_genus<- diff_abn_nofilter_PT_genus%>%
  select(-Intercept)

diff_abn_nofilter_PT_genus <- as.data.frame(diff_abn_nofilter_PT_genus)


#Bias-corrected abundances


#Results df
results_nofilter_PT_genus <- lfc_nofilter_PT_genus %>%
  left_join(se_nofilter_PT_genus, by = "Genus")
results_nofilter_PT_genus <- results_nofilter_PT_genus %>%
  left_join(W_nofilter_PT_genus, by = "Genus")
results_nofilter_PT_genus <- results_nofilter_PT_genus %>%
  left_join(p_nofilter_PT_genus, by = "Genus")
results_nofilter_PT_genus <- results_nofilter_PT_genus %>%
  left_join(q_nofilter_PT_genus, by = "Genus")
results_nofilter_PT_genus <- results_nofilter_PT_genus %>%
  left_join(diff_abn_nofilter_PT_genus, by = "Genus")


#Visualization for mandard
df_nofilter_PT_genus <-  results_nofilter_PT_genus %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Genus=fct_reorder(Genus, lfc_GoodResponse))

plot_nofilter_PT_genus <- df_nofilter_PT_genus %>%
  ggplot(aes(x=Genus, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes No filter PT Genus")
plot_nofilter_PT_genus




##Post Treatment Filter ----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_filter_PT_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                 sheet = "microbiota_filter_PT")

OTU_mat_filter_PT_genus <- OTU_mat_filter_PT_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(-c(phylum, class, order, family, genus))

OTU_mat_filter_PT_genus <- as.matrix(OTU_mat_filter_PT_genus)
#class(OTU_mat_filter_PT_genus)

#Taxonomy table (TAX)
TAX_mat_filter_PT_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                 sheet = "microbiota_filter_PT")

TAX_mat_filter_PT_genus <- TAX_mat_filter_PT_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(c(phylum, class, order, family, genus))

TAX_mat_filter_PT_genus <- as.matrix(TAX_mat_filter_PT_genus)
#class(TAX_mat_filter_PT_genus)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_PT_genus <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_filter_PT_genus = otu_table(OTU_mat_filter_PT_genus, taxa_are_rows = TRUE)
TAX_filter_PT_genus = tax_table(TAX_mat_filter_PT_genus)
samples_PT_genus = sample_data(Sample_mat_PT_genus)
physeq_filter_PT_genus = phyloseq(OTU_filter_PT_genus, TAX_filter_PT_genus, samples_PT_genus)

#Phylogenetic tree
random_tree_filter_PT_genus = rtree(ntaxa(physeq_filter_PT_genus), rooted = TRUE, tip.label=taxa_names(physeq_filter_PT_genus))

#Merge the phyloseq object
physeq_filter_PT_genus = phyloseq(OTU_filter_PT_genus, TAX_filter_PT_genus, samples_PT_genus, random_tree_filter_PT_genus)
physeq_filter_PT_genus



#Run ANCOMBC function using the phyloseq object
out_filter_PT_genus = ancombc(data=physeq_filter_PT_genus, 
                          taxa_are_rows = TRUE,
                          tax_leve = "genus",
                          pseudo = 1,
                          formula = "mandard",
                          p_adj_method = "hochberg",
                          prv_cut = 0,
                          lib_cut = 0,
                          group = "mandard",
                          struc_zero = TRUE,
                          neg_lb = TRUE,
                          conserve = TRUE,
                          alpha = 0.05,
                          verbose = TRUE)

res_filter_PT_genus = out_filter_PT_genus$res

#Log Fold Changes
lfc_filter_PT_genus = res_filter_PT_genus$lfc

col_name_lfc_filter_PT_genus <- c("Genus", "Intercept", "lfc_GoodResponse")
colnames(lfc_filter_PT_genus) = col_name_lfc_filter_PT_genus
lfc_filter_PT_genus <- lfc_filter_PT_genus %>%
  select(-c(Intercept))

lfc_filter_PT_genus <- as.data.frame(lfc_filter_PT_genus)

#Standard Errors
se_filter_PT_genus = res_filter_PT_genus$se

col_name_se_filter_PT_genus <- c("Genus", "Intercept", "se_GoodResponse")
colnames(se_filter_PT_genus) = col_name_se_filter_PT_genus
se_filter_PT_genus <- se_filter_PT_genus%>%
  select(-c(Intercept))

se_filter_PT_genus <- as.data.frame(se_filter_PT_genus)

#Test statistic
W_filter_PT_genus = res_filter_PT_genus$W

col_name_W_filter_PT_genus <- c("Genus", "Intercept", "W_GoodResponse")
colnames(W_filter_PT_genus) = col_name_W_filter_PT_genus
W_filter_PT_genus<- W_filter_PT_genus%>%
  select(-Intercept)

W_filter_PT_genus <- as.data.frame(W_filter_PT_genus)

#P values
p_filter_PT_genus = res_filter_PT_genus$p_val

col_name_p_filter_PT_genus <- c("Genus", "Intercept", "p_GoodResponse")
colnames(p_filter_PT_genus) = col_name_p_filter_PT_genus
p_filter_PT_genus<- p_filter_PT_genus%>%
  select(-Intercept)

p_filter_PT_genus <- as.data.frame(p_filter_PT_genus)

#Q values
q_filter_PT_genus = res_filter_PT_genus$q_val

col_name_q_filter_PT_genus <- c("Genus", "Intercept", "q_GoodResponse")
colnames(q_filter_PT_genus) = col_name_q_filter_PT_genus
q_filter_PT_genus<- q_filter_PT_genus%>%
  select(-Intercept)

q_filter_PT_genus <- as.data.frame(q_filter_PT_genus)

#Diferentially abundant taxa
diff_abn_filter_PT_genus = res_filter_PT_genus$diff_abn

col_name_diff_abn_filter_PT_genus <- c("Genus", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_filter_PT_genus) = col_name_diff_abn_filter_PT_genus
diff_abn_filter_PT_genus<- diff_abn_filter_PT_genus%>%
  select(-Intercept)

diff_abn_filter_PT_genus <- as.data.frame(diff_abn_filter_PT_genus)


#Bias-corrected abundances


#Results df
results_filter_PT_genus <- lfc_filter_PT_genus %>%
  left_join(se_filter_PT_genus, by = "Genus")
results_filter_PT_genus <- results_filter_PT_genus %>%
  left_join(W_filter_PT_genus, by = "Genus")
results_filter_PT_genus <- results_filter_PT_genus %>%
  left_join(p_filter_PT_genus, by = "Genus")
results_filter_PT_genus <- results_filter_PT_genus %>%
  left_join(q_filter_PT_genus, by = "Genus")
results_filter_PT_genus <- results_filter_PT_genus %>%
  left_join(diff_abn_filter_PT_genus, by = "Genus")


#Visualization for mandard
df_filter_PT_genus <-  results_filter_PT_genus %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Genus=fct_reorder(Genus, lfc_GoodResponse))

plot_filter_PT_genus <- df_filter_PT_genus %>%
  ggplot(aes(x=Genus, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes Filter PT Genus")
plot_filter_PT_genus


##Post Treatment Menos 10 ----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_menos10por_PT_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                      sheet = "microbiota_menos10por_PT")

OTU_mat_menos10por_PT_genus <- OTU_mat_menos10por_PT_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(-c(phylum, class, order, family, genus))

OTU_mat_menos10por_PT_genus <- as.matrix(OTU_mat_menos10por_PT_genus)
#class(OTU_mat_menos10por_PT_genus)

#Taxonomy table (TAX)
TAX_mat_menos10por_PT_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                      sheet = "microbiota_menos10por_PT")

TAX_mat_menos10por_PT_genus <- TAX_mat_menos10por_PT_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(c(phylum, class, order, family, genus))

TAX_mat_menos10por_PT_genus <- as.matrix(TAX_mat_menos10por_PT_genus)
#class(TAX_mat_menos10por_PT_genus)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_PT_genus <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_menos10por_PT_genus = otu_table(OTU_mat_menos10por_PT_genus, taxa_are_rows = TRUE)
TAX_menos10por_PT_genus = tax_table(TAX_mat_menos10por_PT_genus)
samples_PT_genus = sample_data(Sample_mat_PT_genus)
physeq_menos10por_PT_genus = phyloseq(OTU_menos10por_PT_genus, TAX_menos10por_PT_genus, samples_PT_genus)

#Phylogenetic tree
random_tree_menos10por_PT_genus = rtree(ntaxa(physeq_menos10por_PT_genus), rooted = TRUE, tip.label=taxa_names(physeq_menos10por_PT_genus))

#Merge the phyloseq object
physeq_menos10por_PT_genus = phyloseq(OTU_menos10por_PT_genus, TAX_menos10por_PT_genus, samples_PT_genus, random_tree_menos10por_PT_genus)
physeq_menos10por_PT_genus



#Run ANCOMBC function using the phyloseq object
out_menos10por_PT_genus = ancombc(data=physeq_menos10por_PT_genus, 
                               taxa_are_rows = TRUE,
                               tax_leve = "genus",
                               pseudo = 1,
                               formula = "mandard",
                               p_adj_method = "hochberg",
                               prv_cut = 0,
                               lib_cut = 0,
                               group = "mandard",
                               struc_zero = TRUE,
                               neg_lb = TRUE,
                               conserve = TRUE,
                               alpha = 0.05,
                               verbose = TRUE)

res_menos10por_PT_genus = out_menos10por_PT_genus$res

#Log Fold Changes
lfc_menos10por_PT_genus = res_menos10por_PT_genus$lfc

col_name_lfc_menos10por_PT_genus <- c("Genus", "Intercept", "lfc_GoodResponse")
colnames(lfc_menos10por_PT_genus) = col_name_lfc_menos10por_PT_genus
lfc_menos10por_PT_genus <- lfc_menos10por_PT_genus %>%
  select(-c(Intercept))

lfc_menos10por_PT_genus <- as.data.frame(lfc_menos10por_PT_genus)

#Standard Errors
se_menos10por_PT_genus = res_menos10por_PT_genus$se

col_name_se_menos10por_PT_genus <- c("Genus", "Intercept", "se_GoodResponse")
colnames(se_menos10por_PT_genus) = col_name_se_menos10por_PT_genus
se_menos10por_PT_genus <- se_menos10por_PT_genus%>%
  select(-c(Intercept))

se_menos10por_PT_genus <- as.data.frame(se_menos10por_PT_genus)

#Test statistic
W_menos10por_PT_genus = res_menos10por_PT_genus$W

col_name_W_menos10por_PT_genus <- c("Genus", "Intercept", "W_GoodResponse")
colnames(W_menos10por_PT_genus) = col_name_W_menos10por_PT_genus
W_menos10por_PT_genus<- W_menos10por_PT_genus%>%
  select(-Intercept)

W_menos10por_PT_genus <- as.data.frame(W_menos10por_PT_genus)

#P values
p_menos10por_PT_genus = res_menos10por_PT_genus$p_val

col_name_p_menos10por_PT_genus <- c("Genus", "Intercept", "p_GoodResponse")
colnames(p_menos10por_PT_genus) = col_name_p_menos10por_PT_genus
p_menos10por_PT_genus<- p_menos10por_PT_genus%>%
  select(-Intercept)

p_menos10por_PT_genus <- as.data.frame(p_menos10por_PT_genus)

#Q values
q_menos10por_PT_genus = res_menos10por_PT_genus$q_val

col_name_q_menos10por_PT_genus <- c("Genus", "Intercept", "q_GoodResponse")
colnames(q_menos10por_PT_genus) = col_name_q_menos10por_PT_genus
q_menos10por_PT_genus<- q_menos10por_PT_genus%>%
  select(-Intercept)

q_menos10por_PT_genus <- as.data.frame(q_menos10por_PT_genus)

#Diferentially abundant taxa
diff_abn_menos10por_PT_genus = res_menos10por_PT_genus$diff_abn

col_name_diff_abn_menos10por_PT_genus <- c("Genus", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_menos10por_PT_genus) = col_name_diff_abn_menos10por_PT_genus
diff_abn_menos10por_PT_genus<- diff_abn_menos10por_PT_genus%>%
  select(-Intercept)

diff_abn_menos10por_PT_genus <- as.data.frame(diff_abn_menos10por_PT_genus)


#Bias-corrected abundances


#Results df
results_menos10por_PT_genus <- lfc_menos10por_PT_genus %>%
  left_join(se_menos10por_PT_genus, by = "Genus")
results_menos10por_PT_genus <- results_menos10por_PT_genus %>%
  left_join(W_menos10por_PT_genus, by = "Genus")
results_menos10por_PT_genus <- results_menos10por_PT_genus %>%
  left_join(p_menos10por_PT_genus, by = "Genus")
results_menos10por_PT_genus <- results_menos10por_PT_genus %>%
  left_join(q_menos10por_PT_genus, by = "Genus")
results_menos10por_PT_genus <- results_menos10por_PT_genus %>%
  left_join(diff_abn_menos10por_PT_genus, by = "Genus")


#Visualization for mandard
df_menos10por_PT_genus <-  results_menos10por_PT_genus %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Genus=fct_reorder(Genus, lfc_GoodResponse))

plot_menos10por_PT_genus <- df_menos10por_PT_genus %>%
  ggplot(aes(x=Genus, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes Menos 10 PT Genus")
plot_menos10por_PT_genus

##Response no filter----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_nofilter_response_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                    sheet = "Response_nofilter_wide")

OTU_mat_nofilter_response_genus <- OTU_mat_nofilter_response_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(-c(phylum, class, order, family, genus))

OTU_mat_nofilter_response_genus <- as.matrix(OTU_mat_nofilter_response_genus)
#class(OTU_mat_nofilter_response_genus)

#Taxonomy table (TAX)
TAX_mat_nofilter_response_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                    sheet = "Response_nofilter_wide")

TAX_mat_nofilter_response_genus <- TAX_mat_nofilter_response_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(c(phylum, class, order, family, genus))

TAX_mat_nofilter_response_genus <- as.matrix(TAX_mat_nofilter_response_genus)
#class(TAX_mat)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_response_genus <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_nofilter_response_genus = otu_table(OTU_mat_nofilter_response_genus, taxa_are_rows = TRUE)
TAX_nofilter_response_genus = tax_table(TAX_mat_nofilter_response_genus)
samples_response_genus = sample_data(Sample_mat_response_genus)
physeq_nofilter_response_genus = phyloseq(OTU_nofilter_response_genus, TAX_nofilter_response_genus, samples_response_genus)

#Phylogenetic tree
random_tree_nofilter_response_genus = rtree(ntaxa(physeq_nofilter_response_genus), rooted = TRUE, tip.label=taxa_names(physeq_nofilter_response_genus))

#Merge the phyloseq object
physeq_nofilter_response_genus = phyloseq(OTU_nofilter_response_genus, TAX_nofilter_response_genus, samples_response_genus, random_tree_nofilter_response_genus)
physeq_nofilter_response_genus



#Run ANCOMBC function using the phyloseq object
out_nofilter_response_genus = ancombc(data=physeq_nofilter_response_genus, 
                             taxa_are_rows = TRUE,
                             tax_leve = "genus",
                             pseudo = 1,
                             formula = "mandard",
                             p_adj_method = "hochberg",
                             prv_cut = 0,
                             lib_cut = 0,
                             group = "mandard",
                             struc_zero = TRUE,
                             neg_lb = TRUE,
                             conserve = TRUE,
                             alpha = 0.05,
                             verbose = TRUE)

res_nofilter_response_genus = out_nofilter_response_genus$res

#Log Fold Changes
lfc_nofilter_response_genus = res_nofilter_response_genus$lfc

col_name_lfc_nofilter_response_genus <- c("Genus", "Intercept", "lfc_GoodResponse")
colnames(lfc_nofilter_response_genus) = col_name_lfc_nofilter_response_genus
lfc_nofilter_response_genus <- lfc_nofilter_response_genus %>%
  select(-c(Intercept))

lfc_nofilter_response_genus <- as.data.frame(lfc_nofilter_response_genus)

#Standard Errors
se_nofilter_response_genus = res_nofilter_response_genus$se

col_name_se_nofilter_response_genus <- c("Genus", "Intercept", "se_GoodResponse")
colnames(se_nofilter_response_genus) = col_name_se_nofilter_response_genus
se_nofilter_response_genus <- se_nofilter_response_genus%>%
  select(-c(Intercept))

se_nofilter_response_genus <- as.data.frame(se_nofilter_response_genus)

#Test statistic
W_nofilter_response_genus = res_nofilter_response_genus$W

col_name_W_nofilter_response_genus <- c("Genus", "Intercept", "W_GoodResponse")
colnames(W_nofilter_response_genus) = col_name_W_nofilter_response_genus
W_nofilter_response_genus<- W_nofilter_response_genus%>%
  select(-Intercept)

W_nofilter_response_genus <- as.data.frame(W_nofilter_response_genus)

#P values
p_nofilter_response_genus = res_nofilter_response_genus$p_val

col_name_p_nofilter_response_genus <- c("Genus", "Intercept", "p_GoodResponse")
colnames(p_nofilter_response_genus) = col_name_p_nofilter_response_genus
p_nofilter_response_genus<- p_nofilter_response_genus%>%
  select(-Intercept)

p_nofilter_response_genus <- as.data.frame(p_nofilter_response_genus)

#Q values
q_nofilter_response_genus = res_nofilter_response_genus$q_val

col_name_q_nofilter_response_genus <- c("Genus", "Intercept", "q_GoodResponse")
colnames(q_nofilter_response_genus) = col_name_q_nofilter_response_genus
q_nofilter_response_genus<- q_nofilter_response_genus%>%
  select(-Intercept)

q_nofilter_response_genus <- as.data.frame(q_nofilter_response_genus)

#Diferentially abundant taxa
diff_abn_nofilter_response_genus = res_nofilter_response_genus$diff_abn

col_name_diff_abn_nofilter_response_genus <- c("Genus", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_nofilter_response_genus) = col_name_diff_abn_nofilter_response_genus
diff_abn_nofilter_response_genus<- diff_abn_nofilter_response_genus%>%
  select(-Intercept)

diff_abn_nofilter_response_genus <- as.data.frame(diff_abn_nofilter_response_genus)


#Bias-corrected abundances


#Results df
results_nofilter_response_genus <- lfc_nofilter_response_genus %>%
  left_join(se_nofilter_response_genus, by = "Genus")
results_nofilter_response_genus <- results_nofilter_response_genus %>%
  left_join(W_nofilter_response_genus, by = "Genus")
results_nofilter_response_genus <- results_nofilter_response_genus %>%
  left_join(p_nofilter_response_genus, by = "Genus")
results_nofilter_response_genus <- results_nofilter_response_genus %>%
  left_join(q_nofilter_response_genus, by = "Genus")
results_nofilter_response_genus <- results_nofilter_response_genus %>%
  left_join(diff_abn_nofilter_response_genus, by = "Genus")


#Visualization for mandard
df_nofilter_response_genus <-  results_nofilter_response_genus %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Genus=fct_reorder(Genus, lfc_GoodResponse))

plot_nofilter_response_genus <- df_nofilter_response_genus %>%
  ggplot(aes(x=Genus, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes No filter response Genus")
plot_nofilter_response_genus


##Response filter----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_filter_response_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                       sheet = "Response_filter_wide")

OTU_mat_filter_response_genus <- OTU_mat_filter_response_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(-c(phylum, class, order, family, genus))

OTU_mat_filter_response_genus <- as.matrix(OTU_mat_filter_response_genus)
#class(OTU_mat_filter_response_genus)

#Taxonomy table (TAX)
TAX_mat_filter_response_genus <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                       sheet = "Response_filter_wide")

TAX_mat_filter_response_genus <- TAX_mat_filter_response_genus %>%
  mutate(taxon= paste (genus))%>%
  column_to_rownames(var='taxon')%>%
  select(c(phylum, class, order, family, genus))

TAX_mat_filter_response_genus <- as.matrix(TAX_mat_filter_response_genus)
#class(TAX_mat)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_response_genus <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_filter_response_genus = otu_table(OTU_mat_filter_response_genus, taxa_are_rows = TRUE)
TAX_filter_response_genus = tax_table(TAX_mat_filter_response_genus)
samples_response_genus = sample_data(Sample_mat_response_genus)
physeq_filter_response_genus = phyloseq(OTU_filter_response_genus, TAX_filter_response_genus, samples_response_genus)

#Phylogenetic tree
random_tree_filter_response_genus = rtree(ntaxa(physeq_filter_response_genus), rooted = TRUE, tip.label=taxa_names(physeq_filter_response_genus))

#Merge the phyloseq object
physeq_filter_response_genus = phyloseq(OTU_filter_response_genus, TAX_filter_response_genus, samples_response_genus, random_tree_filter_response_genus)
physeq_filter_response_genus



#Run ANCOMBC function using the phyloseq object
out_filter_response_genus = ancombc(data=physeq_filter_response_genus, 
                                taxa_are_rows = TRUE,
                                tax_leve = "genus",
                                pseudo = 1,
                                formula = "mandard",
                                p_adj_method = "hochberg",
                                prv_cut = 0,
                                lib_cut = 0,
                                group = "mandard",
                                struc_zero = TRUE,
                                neg_lb = TRUE,
                                conserve = TRUE,
                                alpha = 0.05,
                                verbose = TRUE)

res_filter_response_genus = out_filter_response_genus$res

#Log Fold Changes
lfc_filter_response_genus = res_filter_response_genus$lfc

col_name_lfc_filter_response_genus <- c("Genus", "Intercept", "lfc_GoodResponse")
colnames(lfc_filter_response_genus) = col_name_lfc_filter_response_genus
lfc_filter_response_genus <- lfc_filter_response_genus %>%
  select(-c(Intercept))

lfc_filter_response_genus <- as.data.frame(lfc_filter_response_genus)

#Standard Errors
se_filter_response_genus = res_filter_response_genus$se

col_name_se_filter_response_genus <- c("Genus", "Intercept", "se_GoodResponse")
colnames(se_filter_response_genus) = col_name_se_filter_response_genus
se_filter_response_genus <- se_filter_response_genus%>%
  select(-c(Intercept))

se_filter_response_genus <- as.data.frame(se_filter_response_genus)

#Test statistic
W_filter_response_genus = res_filter_response_genus$W

col_name_W_filter_response_genus <- c("Genus", "Intercept", "W_GoodResponse")
colnames(W_filter_response_genus) = col_name_W_filter_response_genus
W_filter_response_genus<- W_filter_response_genus%>%
  select(-Intercept)

W_filter_response_genus <- as.data.frame(W_filter_response_genus)

#P values
p_filter_response_genus = res_filter_response_genus$p_val

col_name_p_filter_response_genus <- c("Genus", "Intercept", "p_GoodResponse")
colnames(p_filter_response_genus) = col_name_p_filter_response_genus
p_filter_response_genus<- p_filter_response_genus%>%
  select(-Intercept)

p_filter_response_genus <- as.data.frame(p_filter_response_genus)

#Q values
q_filter_response_genus = res_filter_response_genus$q_val

col_name_q_filter_response_genus <- c("Genus", "Intercept", "q_GoodResponse")
colnames(q_filter_response_genus) = col_name_q_filter_response_genus
q_filter_response_genus<- q_filter_response_genus%>%
  select(-Intercept)

q_filter_response_genus <- as.data.frame(q_filter_response_genus)

#Diferentially abundant taxa
diff_abn_filter_response_genus = res_filter_response_genus$diff_abn

col_name_diff_abn_filter_response_genus <- c("Genus", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_filter_response_genus) = col_name_diff_abn_filter_response_genus
diff_abn_filter_response_genus<- diff_abn_filter_response_genus%>%
  select(-Intercept)

diff_abn_filter_response_genus <- as.data.frame(diff_abn_filter_response_genus)


#Bias-corrected abundances


#Results df
results_filter_response_genus <- lfc_filter_response_genus %>%
  left_join(se_filter_response_genus, by = "Genus")
results_filter_response_genus <- results_filter_response_genus %>%
  left_join(W_filter_response_genus, by = "Genus")
results_filter_response_genus <- results_filter_response_genus %>%
  left_join(p_filter_response_genus, by = "Genus")
results_filter_response_genus <- results_filter_response_genus %>%
  left_join(q_filter_response_genus, by = "Genus")
results_filter_response_genus <- results_filter_response_genus %>%
  left_join(diff_abn_filter_response_genus, by = "Genus")


#Visualization for mandard
df_filter_response_genus <-  results_filter_response_genus %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Genus=fct_reorder(Genus, lfc_GoodResponse))

plot_filter_response_genus <- df_filter_response_genus %>%
  ggplot(aes(x=Genus, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes filter response Genus")
plot_filter_response_genus



#FAMILY ----

##Basal no filter----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_nofilter_basal_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                          sheet = "microbiota_nofilter_basal")

OTU_mat_nofilter_basal_family <- OTU_mat_nofilter_basal_family %>%
  select(-c(phylum, class, order, genus))%>%
  group_by(family)%>%
  summarise(across(everything(), sum))%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='taxon')%>%
  select(-family)

OTU_mat_nofilter_basal_family <- as.matrix(OTU_mat_nofilter_basal_family)
#class(OTU_mat_nofilter_basal_family)

#Taxonomy table (TAX)
TAX_mat_nofilter_basal_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                          sheet = "microbiota_nofilter_basal")

TAX_mat_nofilter_basal_family <- TAX_mat_nofilter_basal_family %>%
  select(c(phylum, class, order, family))%>%
  group_by(phylum, class, order, family)%>%
  summarise()%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='family')

TAX_mat_nofilter_basal_family <- as.matrix(TAX_mat_nofilter_basal_family)
#class(TAX_mat)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_basal_family <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "basal")

#Create the phyloseq object
OTU_nofilter_basal_family = otu_table(OTU_mat_nofilter_basal_family, taxa_are_rows = TRUE)
TAX_nofilter_basal_family = tax_table(TAX_mat_nofilter_basal_family)
samples_basal_family = sample_data(Sample_mat_basal_family)
physeq_nofilter_basal_family = phyloseq(OTU_nofilter_basal_family, TAX_nofilter_basal_family, samples_basal_family)


#Phylogenetic tree
random_tree_nofilter_basal_family = rtree(ntaxa(physeq_nofilter_basal_family), rooted = TRUE, tip.label=taxa_names(physeq_nofilter_basal_family))

#Merge the phyloseq object
physeq_nofilter_basal_family = phyloseq(OTU_nofilter_basal_family, TAX_nofilter_basal_family, samples_basal_family, random_tree_nofilter_basal_family)
physeq_nofilter_basal_family



#Run ANCOMBC function using the phyloseq object
out_nofilter_basal_family = ancombc(data=physeq_nofilter_basal_family, 
                                   taxa_are_rows = TRUE,
                                   tax_leve = "taxon",
                                   pseudo = 1,
                                   formula = "mandard",
                                   p_adj_method = "hochberg",
                                   prv_cut = 0,
                                   lib_cut = 0,
                                   group = "mandard",
                                   struc_zero = TRUE,
                                   neg_lb = TRUE,
                                   conserve = TRUE,
                                   alpha = 0.05,
                                   verbose = TRUE)

res_nofilter_basal_family = out_nofilter_basal_family$res

#Log Fold Changes
lfc_nofilter_basal_family = res_nofilter_basal_family$lfc

col_name_lfc_nofilter_basal_family <- c("Family", "Intercept", "lfc_GoodResponse")
colnames(lfc_nofilter_basal_family) = col_name_lfc_nofilter_basal_family
lfc_nofilter_basal_family <- lfc_nofilter_basal_family %>%
  select(-c(Intercept))

lfc_nofilter_basal_family <- as.data.frame(lfc_nofilter_basal_family)

#Standard Errors
se_nofilter_basal_family = res_nofilter_basal_family$se

col_name_se_nofilter_basal_family <- c("Family", "Intercept", "se_GoodResponse")
colnames(se_nofilter_basal_family) = col_name_se_nofilter_basal_family
se_nofilter_basal_family <- se_nofilter_basal_family%>%
  select(-c(Intercept))

se_nofilter_basal_family <- as.data.frame(se_nofilter_basal_family)

#Test statistic
W_nofilter_basal_family = res_nofilter_basal_family$W

col_name_W_nofilter_basal_family <- c("Family", "Intercept", "W_GoodResponse")
colnames(W_nofilter_basal_family) = col_name_W_nofilter_basal_family
W_nofilter_basal_family<- W_nofilter_basal_family%>%
  select(-Intercept)

W_nofilter_basal_family <- as.data.frame(W_nofilter_basal_family)

#P values
p_nofilter_basal_family = res_nofilter_basal_family$p_val

col_name_p_nofilter_basal_family <- c("Family", "Intercept", "p_GoodResponse")
colnames(p_nofilter_basal_family) = col_name_p_nofilter_basal_family
p_nofilter_basal_family<- p_nofilter_basal_family%>%
  select(-Intercept)

p_nofilter_basal_family <- as.data.frame(p_nofilter_basal_family)

#Q values
q_nofilter_basal_family = res_nofilter_basal_family$q_val

col_name_q_nofilter_basal_family <- c("Family", "Intercept", "q_GoodResponse")
colnames(q_nofilter_basal_family) = col_name_q_nofilter_basal_family
q_nofilter_basal_family<- q_nofilter_basal_family%>%
  select(-Intercept)

q_nofilter_basal_family <- as.data.frame(q_nofilter_basal_family)

#Diferentially abundant taxa
diff_abn_nofilter_basal_family = res_nofilter_basal_family$diff_abn

col_name_diff_abn_nofilter_basal_family <- c("Family", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_nofilter_basal_family) = col_name_diff_abn_nofilter_basal_family
diff_abn_nofilter_basal_family<- diff_abn_nofilter_basal_family%>%
  select(-Intercept)

diff_abn_nofilter_basal_family <- as.data.frame(diff_abn_nofilter_basal_family)


#Bias-corrected abundances


#Results df
results_nofilter_basal_family <- lfc_nofilter_basal_family %>%
  left_join(se_nofilter_basal_family, by = "Family")
results_nofilter_basal_family <- results_nofilter_basal_family %>%
  left_join(W_nofilter_basal_family, by = "Family")
results_nofilter_basal_family <- results_nofilter_basal_family %>%
  left_join(p_nofilter_basal_family, by = "Family")
results_nofilter_basal_family <- results_nofilter_basal_family %>%
  left_join(q_nofilter_basal_family, by = "Family")
results_nofilter_basal_family <- results_nofilter_basal_family %>%
  left_join(diff_abn_nofilter_basal_family, by = "Family")


#Visualization for mandard
df_nofilter_basal_family <-  results_nofilter_basal_family %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Family=fct_reorder(Family, lfc_GoodResponse))

plot_nofilter_basal_family <- df_nofilter_basal_family %>%
  ggplot(aes(x=Family, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes No filter Basal - Family")
plot_nofilter_basal_family

##Basal filter----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_filter_basal_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                        sheet = "microbiota_filter_basal")


OTU_mat_filter_basal_family <- OTU_mat_filter_basal_family %>%
  select(-c(phylum, class, order, genus))%>%
  group_by(family)%>%
  summarise(across(everything(), sum))%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='taxon')%>%
  select(-family)

OTU_mat_filter_basal_family <- as.matrix(OTU_mat_filter_basal_family)
#class(OTU_mat_filter_basal_family)

#Taxonomy table (TAX)
TAX_mat_filter_basal_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                        sheet = "microbiota_filter_basal")

TAX_mat_filter_basal_family <- TAX_mat_filter_basal_family %>%
  select(c(phylum, class, order, family))%>%
  group_by(phylum, class, order, family)%>%
  summarise()%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='family')

TAX_mat_filter_basal_family <- as.matrix(TAX_mat_filter_basal_family)
#class(TAX_mat)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_basal_family <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "basal")

#Create the phyloseq object
OTU_filter_basal_family = otu_table(OTU_mat_filter_basal_family, taxa_are_rows = TRUE)
TAX_filter_basal_family = tax_table(TAX_mat_filter_basal_family)
samples_basal_family = sample_data(Sample_mat_basal_family)
physeq_filter_basal_family = phyloseq(OTU_filter_basal_family, TAX_filter_basal_family, samples_basal_family)

#Phylogenetic tree
random_tree_filter_basal_family = rtree(ntaxa(physeq_filter_basal_family), rooted = TRUE, tip.label=taxa_names(physeq_filter_basal_family))

#Merge the phyloseq object
physeq_filter_basal_family = phyloseq(OTU_filter_basal_family, TAX_filter_basal_family, samples_basal_family, random_tree_filter_basal_family)
physeq_filter_basal_family



#Run ANCOMBC function using the phyloseq object
out_filter_basal_family = ancombc(data=physeq_filter_basal_family, 
                                 taxa_are_rows = TRUE,
                                 tax_leve = "taxon",
                                 pseudo = 1,
                                 formula = "mandard",
                                 p_adj_method = "hochberg",
                                 prv_cut = 0,
                                 lib_cut = 0,
                                 group = "mandard",
                                 struc_zero = TRUE,
                                 neg_lb = TRUE,
                                 conserve = TRUE,
                                 alpha = 0.05,
                                 verbose = TRUE)

res_filter_basal_family = out_filter_basal_family$res

#Log Fold Changes
lfc_filter_basal_family = res_filter_basal_family$lfc

col_name_lfc_filter_basal_family <- c("Family", "Intercept", "lfc_GoodResponse")
colnames(lfc_filter_basal_family) = col_name_lfc_filter_basal_family
lfc_filter_basal_family <- lfc_filter_basal_family %>%
  select(-c(Intercept))

lfc_filter_basal_family <- as.data.frame(lfc_filter_basal_family)

#Standard Errors
se_filter_basal_family = res_filter_basal_family$se

col_name_se_filter_basal_family <- c("Family", "Intercept", "se_GoodResponse")
colnames(se_filter_basal_family) = col_name_se_filter_basal_family
se_filter_basal_family <- se_filter_basal_family%>%
  select(-c(Intercept))

se_filter_basal_family <- as.data.frame(se_filter_basal_family)

#Test statistic
W_filter_basal_family = res_filter_basal_family$W

col_name_W_filter_basal_family <- c("Family", "Intercept", "W_GoodResponse")
colnames(W_filter_basal_family) = col_name_W_filter_basal_family
W_filter_basal_family<- W_filter_basal_family%>%
  select(-Intercept)

W_filter_basal_family <- as.data.frame(W_filter_basal_family)

#P values
p_filter_basal_family = res_filter_basal_family$p_val

col_name_p_filter_basal_family <- c("Family", "Intercept", "p_GoodResponse")
colnames(p_filter_basal_family) = col_name_p_filter_basal_family
p_filter_basal_family<- p_filter_basal_family%>%
  select(-Intercept)

p_filter_basal_family <- as.data.frame(p_filter_basal_family)

#Q values
q_filter_basal_family = res_filter_basal_family$q_val

col_name_q_filter_basal_family <- c("Family", "Intercept", "q_GoodResponse")
colnames(q_filter_basal_family) = col_name_q_filter_basal_family
q_filter_basal_family<- q_filter_basal_family%>%
  select(-Intercept)

q_filter_basal_family <- as.data.frame(q_filter_basal_family)

#Diferentially abundant taxa
diff_abn_filter_basal_family = res_filter_basal_family$diff_abn

col_name_diff_abn_filter_basal_family <- c("Family", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_filter_basal_family) = col_name_diff_abn_filter_basal_family
diff_abn_filter_basal_family<- diff_abn_filter_basal_family%>%
  select(-Intercept)

diff_abn_filter_basal_family <- as.data.frame(diff_abn_filter_basal_family)


#Bias-corrected abundances


#Results df
results_filter_basal_family <- lfc_filter_basal_family %>%
  left_join(se_filter_basal_family, by = "Family")
results_filter_basal_family <- results_filter_basal_family %>%
  left_join(W_filter_basal_family, by = "Family")
results_filter_basal_family <- results_filter_basal_family %>%
  left_join(p_filter_basal_family, by = "Family")
results_filter_basal_family <- results_filter_basal_family %>%
  left_join(q_filter_basal_family, by = "Family")
results_filter_basal_family <- results_filter_basal_family %>%
  left_join(diff_abn_filter_basal_family, by = "Family")


#Visualization for mandard
df_filter_basal_family <-  results_filter_basal_family %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Family=fct_reorder(Family, lfc_GoodResponse))

plot_filter_basal_family <- df_filter_basal_family %>%
  ggplot(aes(x=Family, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes Filter Basal - Family")
plot_filter_basal_family


##Basal Menos 10 ----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_menos10por_basal_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                            sheet = "microbiota_menos10por_basal")

OTU_mat_menos10por_basal_family <- OTU_mat_menos10por_basal_family %>%
  select(-c(phylum, class, order, genus))%>%
  group_by(family)%>%
  summarise(across(everything(), sum))%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='taxon')%>%
  select(-family)

OTU_mat_menos10por_basal_family <- as.matrix(OTU_mat_menos10por_basal_family)
#class(OTU_mat_menos10por_basal_family)

#Taxonomy table (TAX)
TAX_mat_menos10por_basal_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                            sheet = "microbiota_menos10por_basal")

TAX_mat_menos10por_basal_family <- TAX_mat_menos10por_basal_family %>%
  select(c(phylum, class, order, family))%>%
  group_by(phylum, class, order, family)%>%
  summarise()%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='family')

TAX_mat_menos10por_basal_family <- as.matrix(TAX_mat_menos10por_basal_family)
#class(TAX_mat_menos10por_basal_family)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_basal_family <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "basal")

#Create the phyloseq object
OTU_menos10por_basal_family = otu_table(OTU_mat_menos10por_basal_family, taxa_are_rows = TRUE)
TAX_menos10por_basal_family = tax_table(TAX_mat_menos10por_basal_family)
samples_basal_family = sample_data(Sample_mat_basal_family)
physeq_menos10por_basal_family = phyloseq(OTU_menos10por_basal_family, TAX_menos10por_basal_family, samples_basal_family)

#Phylogenetic tree
random_tree_menos10por_basal_family = rtree(ntaxa(physeq_menos10por_basal_family), rooted = TRUE, tip.label=taxa_names(physeq_menos10por_basal_family))

#Merge the phyloseq object
physeq_menos10por_basal_family = phyloseq(OTU_menos10por_basal_family, TAX_menos10por_basal_family, samples_basal_family, random_tree_menos10por_basal_family)
physeq_menos10por_basal_family



#Run ANCOMBC function using the phyloseq object
out_menos10por_basal_family = ancombc(data=physeq_menos10por_basal_family, 
                                     taxa_are_rows = TRUE,
                                     tax_leve = "taxon",
                                     pseudo = 1,
                                     formula = "mandard",
                                     p_adj_method = "hochberg",
                                     prv_cut = 0,
                                     lib_cut = 0,
                                     group = "mandard",
                                     struc_zero = TRUE,
                                     neg_lb = TRUE,
                                     conserve = TRUE,
                                     alpha = 0.05,
                                     verbose = TRUE)

res_menos10por_basal_family = out_menos10por_basal_family$res

#Log Fold Changes
lfc_menos10por_basal_family = res_menos10por_basal_family$lfc

col_name_lfc_menos10por_basal_family <- c("Family", "Intercept", "lfc_GoodResponse")
colnames(lfc_menos10por_basal_family) = col_name_lfc_menos10por_basal_family
lfc_menos10por_basal_family <- lfc_menos10por_basal_family %>%
  select(-c(Intercept))

lfc_menos10por_basal_family <- as.data.frame(lfc_menos10por_basal_family)

#Standard Errors
se_menos10por_basal_family = res_menos10por_basal_family$se

col_name_se_menos10por_basal_family <- c("Family", "Intercept", "se_GoodResponse")
colnames(se_menos10por_basal_family) = col_name_se_menos10por_basal_family
se_menos10por_basal_family <- se_menos10por_basal_family%>%
  select(-c(Intercept))

se_menos10por_basal_family <- as.data.frame(se_menos10por_basal_family)

#Test statistic
W_menos10por_basal_family = res_menos10por_basal_family$W

col_name_W_menos10por_basal_family <- c("Family", "Intercept", "W_GoodResponse")
colnames(W_menos10por_basal_family) = col_name_W_menos10por_basal_family
W_menos10por_basal_family<- W_menos10por_basal_family%>%
  select(-Intercept)

W_menos10por_basal_family <- as.data.frame(W_menos10por_basal_family)

#P values
p_menos10por_basal_family = res_menos10por_basal_family$p_val

col_name_p_menos10por_basal_family <- c("Family", "Intercept", "p_GoodResponse")
colnames(p_menos10por_basal_family) = col_name_p_menos10por_basal_family
p_menos10por_basal_family<- p_menos10por_basal_family%>%
  select(-Intercept)

p_menos10por_basal_family <- as.data.frame(p_menos10por_basal_family)

#Q values
q_menos10por_basal_family = res_menos10por_basal_family$q_val

col_name_q_menos10por_basal_family <- c("Family", "Intercept", "q_GoodResponse")
colnames(q_menos10por_basal_family) = col_name_q_menos10por_basal_family
q_menos10por_basal_family<- q_menos10por_basal_family%>%
  select(-Intercept)

q_menos10por_basal_family <- as.data.frame(q_menos10por_basal_family)

#Diferentially abundant taxa
diff_abn_menos10por_basal_family = res_menos10por_basal_family$diff_abn

col_name_diff_abn_menos10por_basal_family <- c("Family", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_menos10por_basal_family) = col_name_diff_abn_menos10por_basal_family
diff_abn_menos10por_basal_family<- diff_abn_menos10por_basal_family%>%
  select(-Intercept)

diff_abn_menos10por_basal_family <- as.data.frame(diff_abn_menos10por_basal_family)


#Bias-corrected abundances


#Results df
results_menos10por_basal_family <- lfc_menos10por_basal_family %>%
  left_join(se_menos10por_basal_family, by = "Family")
results_menos10por_basal_family <- results_menos10por_basal_family %>%
  left_join(W_menos10por_basal_family, by = "Family")
results_menos10por_basal_family <- results_menos10por_basal_family %>%
  left_join(p_menos10por_basal_family, by = "Family")
results_menos10por_basal_family <- results_menos10por_basal_family %>%
  left_join(q_menos10por_basal_family, by = "Family")
results_menos10por_basal_family <- results_menos10por_basal_family %>%
  left_join(diff_abn_menos10por_basal_family, by = "Family")


#Visualization for mandard
df_menos10por_basal_family <-  results_menos10por_basal_family %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Family=fct_reorder(Family, lfc_GoodResponse))

plot_menos10por_basal_family <- df_menos10por_basal_family %>%
  ggplot(aes(x=Family, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes Menos 10 basal - Family")
plot_menos10por_basal_family




##Post Treatment No filter ----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_nofilter_PT_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                       sheet = "microbiota_nofilter_PT")

OTU_mat_nofilter_PT_family <- OTU_mat_nofilter_PT_family %>%
  select(-c(phylum, class, order, genus))%>%
  group_by(family)%>%
  summarise(across(everything(), sum))%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='taxon')%>%
  select(-family)

OTU_mat_nofilter_PT_family <- as.matrix(OTU_mat_nofilter_PT_family)
#class(OTU_mat_nofilter_PT_family)

#Taxonomy table (TAX)
TAX_mat_nofilter_PT_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                       sheet = "microbiota_nofilter_PT")

TAX_mat_nofilter_PT_family <- TAX_mat_nofilter_PT_family %>%
  select(c(phylum, class, order, family))%>%
  group_by(phylum, class, order, family)%>%
  summarise()%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='family')

TAX_mat_nofilter_PT_family <- as.matrix(TAX_mat_nofilter_PT_family)
#class(TAX_mat_nofilter_PT_family)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_PT_family <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_nofilter_PT_family = otu_table(OTU_mat_nofilter_PT_family, taxa_are_rows = TRUE)
TAX_nofilter_PT_family = tax_table(TAX_mat_nofilter_PT_family)
samples_PT_family = sample_data(Sample_mat_PT_family)
physeq_nofilter_PT_family = phyloseq(OTU_nofilter_PT_family, TAX_nofilter_PT_family, samples_PT_family)

#Phylogenetic tree
random_tree_nofilter_PT_family = rtree(ntaxa(physeq_nofilter_PT_family), rooted = TRUE, tip.label=taxa_names(physeq_nofilter_PT_family))

#Merge the phyloseq object
physeq_nofilter_PT_family = phyloseq(OTU_nofilter_PT_family, TAX_nofilter_PT_family, samples_PT_family, random_tree_nofilter_PT_family)
physeq_nofilter_PT_family



#Run ANCOMBC function using the phyloseq object
out_nofilter_PT_family = ancombc(data=physeq_nofilter_PT_family, 
                                taxa_are_rows = TRUE,
                                tax_leve = "taxon",
                                pseudo = 1,
                                formula = "mandard",
                                p_adj_method = "hochberg",
                                prv_cut = 0,
                                lib_cut = 0,
                                group = "mandard",
                                struc_zero = TRUE,
                                neg_lb = TRUE,
                                conserve = TRUE,
                                alpha = 0.05,
                                verbose = TRUE)

res_nofilter_PT_family = out_nofilter_PT_family$res

#Log Fold Changes
lfc_nofilter_PT_family = res_nofilter_PT_family$lfc

col_name_lfc_nofilter_PT_family <- c("Family", "Intercept", "lfc_GoodResponse")
colnames(lfc_nofilter_PT_family) = col_name_lfc_nofilter_PT_family
lfc_nofilter_PT_family <- lfc_nofilter_PT_family %>%
  select(-c(Intercept))

lfc_nofilter_PT_family <- as.data.frame(lfc_nofilter_PT_family)

#Standard Errors
se_nofilter_PT_family = res_nofilter_PT_family$se

col_name_se_nofilter_PT_family <- c("Family", "Intercept", "se_GoodResponse")
colnames(se_nofilter_PT_family) = col_name_se_nofilter_PT_family
se_nofilter_PT_family <- se_nofilter_PT_family%>%
  select(-c(Intercept))

se_nofilter_PT_family <- as.data.frame(se_nofilter_PT_family)

#Test statistic
W_nofilter_PT_family = res_nofilter_PT_family$W

col_name_W_nofilter_PT_family <- c("Family", "Intercept", "W_GoodResponse")
colnames(W_nofilter_PT_family) = col_name_W_nofilter_PT_family
W_nofilter_PT_family<- W_nofilter_PT_family%>%
  select(-Intercept)

W_nofilter_PT_family <- as.data.frame(W_nofilter_PT_family)

#P values
p_nofilter_PT_family = res_nofilter_PT_family$p_val

col_name_p_nofilter_PT_family <- c("Family", "Intercept", "p_GoodResponse")
colnames(p_nofilter_PT_family) = col_name_p_nofilter_PT_family
p_nofilter_PT_family<- p_nofilter_PT_family%>%
  select(-Intercept)

p_nofilter_PT_family <- as.data.frame(p_nofilter_PT_family)

#Q values
q_nofilter_PT_family = res_nofilter_PT_family$q_val

col_name_q_nofilter_PT_family <- c("Family", "Intercept", "q_GoodResponse")
colnames(q_nofilter_PT_family) = col_name_q_nofilter_PT_family
q_nofilter_PT_family<- q_nofilter_PT_family%>%
  select(-Intercept)

q_nofilter_PT_family <- as.data.frame(q_nofilter_PT_family)

#Diferentially abundant taxa
diff_abn_nofilter_PT_family = res_nofilter_PT_family$diff_abn

col_name_diff_abn_nofilter_PT_family <- c("Family", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_nofilter_PT_family) = col_name_diff_abn_nofilter_PT_family
diff_abn_nofilter_PT_family<- diff_abn_nofilter_PT_family%>%
  select(-Intercept)

diff_abn_nofilter_PT_family <- as.data.frame(diff_abn_nofilter_PT_family)


#Bias-corrected abundances


#Results df
results_nofilter_PT_family <- lfc_nofilter_PT_family %>%
  left_join(se_nofilter_PT_family, by = "Family")
results_nofilter_PT_family <- results_nofilter_PT_family %>%
  left_join(W_nofilter_PT_family, by = "Family")
results_nofilter_PT_family <- results_nofilter_PT_family %>%
  left_join(p_nofilter_PT_family, by = "Family")
results_nofilter_PT_family <- results_nofilter_PT_family %>%
  left_join(q_nofilter_PT_family, by = "Family")
results_nofilter_PT_family <- results_nofilter_PT_family %>%
  left_join(diff_abn_nofilter_PT_family, by = "Family")


#Visualization for mandard
df_nofilter_PT_family <-  results_nofilter_PT_family %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Family=fct_reorder(Family, lfc_GoodResponse))

plot_nofilter_PT_family <- df_nofilter_PT_family %>%
  ggplot(aes(x=Family, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes No filter PT Family")
plot_nofilter_PT_family




##Post Treatment Filter ----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_filter_PT_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                     sheet = "microbiota_filter_PT")

OTU_mat_filter_PT_family <- OTU_mat_filter_PT_family %>%
  select(-c(phylum, class, order, genus))%>%
  group_by(family)%>%
  summarise(across(everything(), sum))%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='taxon')%>%
  select(-family)

OTU_mat_filter_PT_family <- as.matrix(OTU_mat_filter_PT_family)
#class(OTU_mat_filter_PT_family)

#Taxonomy table (TAX)
TAX_mat_filter_PT_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                     sheet = "microbiota_filter_PT")

TAX_mat_filter_PT_family <- TAX_mat_filter_PT_family %>%
  select(c(phylum, class, order, family))%>%
  group_by(phylum, class, order, family)%>%
  summarise()%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='family')


TAX_mat_filter_PT_family <- as.matrix(TAX_mat_filter_PT_family)
#class(TAX_mat_filter_PT_family)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_PT_family <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_filter_PT_family = otu_table(OTU_mat_filter_PT_family, taxa_are_rows = TRUE)
TAX_filter_PT_family = tax_table(TAX_mat_filter_PT_family)
samples_PT_family = sample_data(Sample_mat_PT_family)
physeq_filter_PT_family = phyloseq(OTU_filter_PT_family, TAX_filter_PT_family, samples_PT_family)

#Phylogenetic tree
random_tree_filter_PT_family = rtree(ntaxa(physeq_filter_PT_family), rooted = TRUE, tip.label=taxa_names(physeq_filter_PT_family))

#Merge the phyloseq object
physeq_filter_PT_family = phyloseq(OTU_filter_PT_family, TAX_filter_PT_family, samples_PT_family, random_tree_filter_PT_family)
physeq_filter_PT_family



#Run ANCOMBC function using the phyloseq object
out_filter_PT_family = ancombc(data=physeq_filter_PT_family, 
                              taxa_are_rows = TRUE,
                              tax_leve = "taxon",
                              pseudo = 1,
                              formula = "mandard",
                              p_adj_method = "hochberg",
                              prv_cut = 0,
                              lib_cut = 0,
                              group = "mandard",
                              struc_zero = TRUE,
                              neg_lb = TRUE,
                              conserve = TRUE,
                              alpha = 0.05,
                              verbose = TRUE)

res_filter_PT_family = out_filter_PT_family$res

#Log Fold Changes
lfc_filter_PT_family = res_filter_PT_family$lfc

col_name_lfc_filter_PT_family <- c("Family", "Intercept", "lfc_GoodResponse")
colnames(lfc_filter_PT_family) = col_name_lfc_filter_PT_family
lfc_filter_PT_family <- lfc_filter_PT_family %>%
  select(-c(Intercept))

lfc_filter_PT_family <- as.data.frame(lfc_filter_PT_family)

#Standard Errors
se_filter_PT_family = res_filter_PT_family$se

col_name_se_filter_PT_family <- c("Family", "Intercept", "se_GoodResponse")
colnames(se_filter_PT_family) = col_name_se_filter_PT_family
se_filter_PT_family <- se_filter_PT_family%>%
  select(-c(Intercept))

se_filter_PT_family <- as.data.frame(se_filter_PT_family)

#Test statistic
W_filter_PT_family = res_filter_PT_family$W

col_name_W_filter_PT_family <- c("Family", "Intercept", "W_GoodResponse")
colnames(W_filter_PT_family) = col_name_W_filter_PT_family
W_filter_PT_family<- W_filter_PT_family%>%
  select(-Intercept)

W_filter_PT_family <- as.data.frame(W_filter_PT_family)

#P values
p_filter_PT_family = res_filter_PT_family$p_val

col_name_p_filter_PT_family <- c("Family", "Intercept", "p_GoodResponse")
colnames(p_filter_PT_family) = col_name_p_filter_PT_family
p_filter_PT_family<- p_filter_PT_family%>%
  select(-Intercept)

p_filter_PT_family <- as.data.frame(p_filter_PT_family)

#Q values
q_filter_PT_family = res_filter_PT_family$q_val

col_name_q_filter_PT_family <- c("Family", "Intercept", "q_GoodResponse")
colnames(q_filter_PT_family) = col_name_q_filter_PT_family
q_filter_PT_family<- q_filter_PT_family%>%
  select(-Intercept)

q_filter_PT_family <- as.data.frame(q_filter_PT_family)

#Diferentially abundant taxa
diff_abn_filter_PT_family = res_filter_PT_family$diff_abn

col_name_diff_abn_filter_PT_family <- c("Family", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_filter_PT_family) = col_name_diff_abn_filter_PT_family
diff_abn_filter_PT_family<- diff_abn_filter_PT_family%>%
  select(-Intercept)

diff_abn_filter_PT_family <- as.data.frame(diff_abn_filter_PT_family)


#Bias-corrected abundances


#Results df
results_filter_PT_family <- lfc_filter_PT_family %>%
  left_join(se_filter_PT_family, by = "Family")
results_filter_PT_family <- results_filter_PT_family %>%
  left_join(W_filter_PT_family, by = "Family")
results_filter_PT_family <- results_filter_PT_family %>%
  left_join(p_filter_PT_family, by = "Family")
results_filter_PT_family <- results_filter_PT_family %>%
  left_join(q_filter_PT_family, by = "Family")
results_filter_PT_family <- results_filter_PT_family %>%
  left_join(diff_abn_filter_PT_family, by = "Family")


#Visualization for mandard
df_filter_PT_family <-  results_filter_PT_family %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Family=fct_reorder(Family, lfc_GoodResponse))

plot_filter_PT_family <- df_filter_PT_family %>%
  ggplot(aes(x=Family, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes Filter PT Family")
plot_filter_PT_family


##Post Treatment Menos 10 ----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_menos10por_PT_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                         sheet = "microbiota_menos10por_PT")

OTU_mat_menos10por_PT_family <- OTU_mat_menos10por_PT_family %>%
  select(-c(phylum, class, order, genus))%>%
  group_by(family)%>%
  summarise(across(everything(), sum))%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='taxon')%>%
  select(-family)


OTU_mat_menos10por_PT_family <- as.matrix(OTU_mat_menos10por_PT_family)
#class(OTU_mat_menos10por_PT_family)

#Taxonomy table (TAX)
TAX_mat_menos10por_PT_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                         sheet = "microbiota_menos10por_PT")

TAX_mat_menos10por_PT_family <- TAX_mat_menos10por_PT_family %>%
  select(c(phylum, class, order, family))%>%
  group_by(phylum, class, order, family)%>%
  summarise()%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='family')

TAX_mat_menos10por_PT_family <- as.matrix(TAX_mat_menos10por_PT_family)
#class(TAX_mat_menos10por_PT_family)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_PT_family <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_menos10por_PT_family = otu_table(OTU_mat_menos10por_PT_family, taxa_are_rows = TRUE)
TAX_menos10por_PT_family = tax_table(TAX_mat_menos10por_PT_family)
samples_PT_family = sample_data(Sample_mat_PT_family)
physeq_menos10por_PT_family = phyloseq(OTU_menos10por_PT_family, TAX_menos10por_PT_family, samples_PT_family)

#Phylogenetic tree
random_tree_menos10por_PT_family = rtree(ntaxa(physeq_menos10por_PT_family), rooted = TRUE, tip.label=taxa_names(physeq_menos10por_PT_family))

#Merge the phyloseq object
physeq_menos10por_PT_family = phyloseq(OTU_menos10por_PT_family, TAX_menos10por_PT_family, samples_PT_family, random_tree_menos10por_PT_family)
physeq_menos10por_PT_family



#Run ANCOMBC function using the phyloseq object
out_menos10por_PT_family = ancombc(data=physeq_menos10por_PT_family, 
                                  taxa_are_rows = TRUE,
                                  tax_leve = "taxon",
                                  pseudo = 1,
                                  formula = "mandard",
                                  p_adj_method = "hochberg",
                                  prv_cut = 0,
                                  lib_cut = 0,
                                  group = "mandard",
                                  struc_zero = TRUE,
                                  neg_lb = TRUE,
                                  conserve = TRUE,
                                  alpha = 0.05,
                                  verbose = TRUE)

res_menos10por_PT_family = out_menos10por_PT_family$res

#Log Fold Changes
lfc_menos10por_PT_family = res_menos10por_PT_family$lfc

col_name_lfc_menos10por_PT_family <- c("Family", "Intercept", "lfc_GoodResponse")
colnames(lfc_menos10por_PT_family) = col_name_lfc_menos10por_PT_family
lfc_menos10por_PT_family <- lfc_menos10por_PT_family %>%
  select(-c(Intercept))

lfc_menos10por_PT_family <- as.data.frame(lfc_menos10por_PT_family)

#Standard Errors
se_menos10por_PT_family = res_menos10por_PT_family$se

col_name_se_menos10por_PT_family <- c("Family", "Intercept", "se_GoodResponse")
colnames(se_menos10por_PT_family) = col_name_se_menos10por_PT_family
se_menos10por_PT_family <- se_menos10por_PT_family%>%
  select(-c(Intercept))

se_menos10por_PT_family <- as.data.frame(se_menos10por_PT_family)

#Test statistic
W_menos10por_PT_family = res_menos10por_PT_family$W

col_name_W_menos10por_PT_family <- c("Family", "Intercept", "W_GoodResponse")
colnames(W_menos10por_PT_family) = col_name_W_menos10por_PT_family
W_menos10por_PT_family<- W_menos10por_PT_family%>%
  select(-Intercept)

W_menos10por_PT_family <- as.data.frame(W_menos10por_PT_family)

#P values
p_menos10por_PT_family = res_menos10por_PT_family$p_val

col_name_p_menos10por_PT_family <- c("Family", "Intercept", "p_GoodResponse")
colnames(p_menos10por_PT_family) = col_name_p_menos10por_PT_family
p_menos10por_PT_family<- p_menos10por_PT_family%>%
  select(-Intercept)

p_menos10por_PT_family <- as.data.frame(p_menos10por_PT_family)

#Q values
q_menos10por_PT_family = res_menos10por_PT_family$q_val

col_name_q_menos10por_PT_family <- c("Family", "Intercept", "q_GoodResponse")
colnames(q_menos10por_PT_family) = col_name_q_menos10por_PT_family
q_menos10por_PT_family<- q_menos10por_PT_family%>%
  select(-Intercept)

q_menos10por_PT_family <- as.data.frame(q_menos10por_PT_family)

#Diferentially abundant taxa
diff_abn_menos10por_PT_family = res_menos10por_PT_family$diff_abn

col_name_diff_abn_menos10por_PT_family <- c("Family", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_menos10por_PT_family) = col_name_diff_abn_menos10por_PT_family
diff_abn_menos10por_PT_family<- diff_abn_menos10por_PT_family%>%
  select(-Intercept)

diff_abn_menos10por_PT_family <- as.data.frame(diff_abn_menos10por_PT_family)


#Bias-corrected abundances


#Results df
results_menos10por_PT_family <- lfc_menos10por_PT_family %>%
  left_join(se_menos10por_PT_family, by = "Family")
results_menos10por_PT_family <- results_menos10por_PT_family %>%
  left_join(W_menos10por_PT_family, by = "Family")
results_menos10por_PT_family <- results_menos10por_PT_family %>%
  left_join(p_menos10por_PT_family, by = "Family")
results_menos10por_PT_family <- results_menos10por_PT_family %>%
  left_join(q_menos10por_PT_family, by = "Family")
results_menos10por_PT_family <- results_menos10por_PT_family %>%
  left_join(diff_abn_menos10por_PT_family, by = "Family")


#Visualization for mandard
df_menos10por_PT_family <-  results_menos10por_PT_family %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Family=fct_reorder(Family, lfc_GoodResponse))

plot_menos10por_PT_family <- df_menos10por_PT_family %>%
  ggplot(aes(x=Family, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes Menos 10 PT Family")
plot_menos10por_PT_family

##Response no filter----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_nofilter_response_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                             sheet = "Response_nofilter_wide")

OTU_mat_nofilter_response_family <- OTU_mat_nofilter_response_family %>%
  select(-c(phylum, class, order, genus))%>%
  group_by(family)%>%
  summarise(across(everything(), sum))%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='taxon')%>%
  select(-family)

OTU_mat_nofilter_response_family <- as.matrix(OTU_mat_nofilter_response_family)
#class(OTU_mat_nofilter_response_family)

#Taxonomy table (TAX)
TAX_mat_nofilter_response_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                             sheet = "Response_nofilter_wide")


TAX_mat_nofilter_response_family <- TAX_mat_nofilter_response_family %>%
  select(c(phylum, class, order, family))%>%
  group_by(phylum, class, order, family)%>%
  summarise()%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='family')

TAX_mat_nofilter_response_family <- as.matrix(TAX_mat_nofilter_response_family)
#class(TAX_mat)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_response_family <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_nofilter_response_family = otu_table(OTU_mat_nofilter_response_family, taxa_are_rows = TRUE)
TAX_nofilter_response_family = tax_table(TAX_mat_nofilter_response_family)
samples_response_family = sample_data(Sample_mat_response_family)
physeq_nofilter_response_family = phyloseq(OTU_nofilter_response_family, TAX_nofilter_response_family, samples_response_family)

#Phylogenetic tree
random_tree_nofilter_response_family = rtree(ntaxa(physeq_nofilter_response_family), rooted = TRUE, tip.label=taxa_names(physeq_nofilter_response_family))

#Merge the phyloseq object
physeq_nofilter_response_family = phyloseq(OTU_nofilter_response_family, TAX_nofilter_response_family, samples_response_family, random_tree_nofilter_response_family)
physeq_nofilter_response_family



#Run ANCOMBC function using the phyloseq object
out_nofilter_response_family = ancombc(data=physeq_nofilter_response_family, 
                                      taxa_are_rows = TRUE,
                                      tax_leve = "taxon",
                                      pseudo = 1,
                                      formula = "mandard",
                                      p_adj_method = "hochberg",
                                      prv_cut = 0,
                                      lib_cut = 0,
                                      group = "mandard",
                                      struc_zero = TRUE,
                                      neg_lb = TRUE,
                                      conserve = TRUE,
                                      alpha = 0.05,
                                      verbose = TRUE)

res_nofilter_response_family = out_nofilter_response_family$res

#Log Fold Changes
lfc_nofilter_response_family = res_nofilter_response_family$lfc

col_name_lfc_nofilter_response_family <- c("Family", "Intercept", "lfc_GoodResponse")
colnames(lfc_nofilter_response_family) = col_name_lfc_nofilter_response_family
lfc_nofilter_response_family <- lfc_nofilter_response_family %>%
  select(-c(Intercept))

lfc_nofilter_response_family <- as.data.frame(lfc_nofilter_response_family)

#Standard Errors
se_nofilter_response_family = res_nofilter_response_family$se

col_name_se_nofilter_response_family <- c("Family", "Intercept", "se_GoodResponse")
colnames(se_nofilter_response_family) = col_name_se_nofilter_response_family
se_nofilter_response_family <- se_nofilter_response_family%>%
  select(-c(Intercept))

se_nofilter_response_family <- as.data.frame(se_nofilter_response_family)

#Test statistic
W_nofilter_response_family = res_nofilter_response_family$W

col_name_W_nofilter_response_family <- c("Family", "Intercept", "W_GoodResponse")
colnames(W_nofilter_response_family) = col_name_W_nofilter_response_family
W_nofilter_response_family<- W_nofilter_response_family%>%
  select(-Intercept)

W_nofilter_response_family <- as.data.frame(W_nofilter_response_family)

#P values
p_nofilter_response_family = res_nofilter_response_family$p_val

col_name_p_nofilter_response_family <- c("Family", "Intercept", "p_GoodResponse")
colnames(p_nofilter_response_family) = col_name_p_nofilter_response_family
p_nofilter_response_family<- p_nofilter_response_family%>%
  select(-Intercept)

p_nofilter_response_family <- as.data.frame(p_nofilter_response_family)

#Q values
q_nofilter_response_family = res_nofilter_response_family$q_val

col_name_q_nofilter_response_family <- c("Family", "Intercept", "q_GoodResponse")
colnames(q_nofilter_response_family) = col_name_q_nofilter_response_family
q_nofilter_response_family<- q_nofilter_response_family%>%
  select(-Intercept)

q_nofilter_response_family <- as.data.frame(q_nofilter_response_family)

#Diferentially abundant taxa
diff_abn_nofilter_response_family = res_nofilter_response_family$diff_abn

col_name_diff_abn_nofilter_response_family <- c("Family", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_nofilter_response_family) = col_name_diff_abn_nofilter_response_family
diff_abn_nofilter_response_family<- diff_abn_nofilter_response_family%>%
  select(-Intercept)

diff_abn_nofilter_response_family <- as.data.frame(diff_abn_nofilter_response_family)


#Bias-corrected abundances


#Results df
results_nofilter_response_family <- lfc_nofilter_response_family %>%
  left_join(se_nofilter_response_family, by = "Family")
results_nofilter_response_family <- results_nofilter_response_family %>%
  left_join(W_nofilter_response_family, by = "Family")
results_nofilter_response_family <- results_nofilter_response_family %>%
  left_join(p_nofilter_response_family, by = "Family")
results_nofilter_response_family <- results_nofilter_response_family %>%
  left_join(q_nofilter_response_family, by = "Family")
results_nofilter_response_family <- results_nofilter_response_family %>%
  left_join(diff_abn_nofilter_response_family, by = "Family")


#Visualization for mandard
df_nofilter_response_family <-  results_nofilter_response_family %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Family=fct_reorder(Family, lfc_GoodResponse))

plot_nofilter_response_family <- df_nofilter_response_family %>%
  ggplot(aes(x=Family, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes No filter response Family")
plot_nofilter_response_family


##Response filter----
#Phyloseq object
#file.choose()
#Feature table (Microbial count table) (OTU)
OTU_mat_filter_response_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                           sheet = "Response_filter_wide")

OTU_mat_filter_response_family <- OTU_mat_filter_response_family %>%
  select(-c(phylum, class, order, genus))%>%
  group_by(family)%>%
  summarise(across(everything(), sum))%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='taxon')%>%
  select(-family)

OTU_mat_filter_response_family <- as.matrix(OTU_mat_filter_response_family)
#class(OTU_mat_filter_response_family)

#Taxonomy table (TAX)
TAX_mat_filter_response_family <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join_ANCOMBC.xlsx",
                                           sheet = "Response_filter_wide")

TAX_mat_filter_response_family <- TAX_mat_filter_response_family %>%
  select(c(phylum, class, order, family))%>%
  group_by(phylum, class, order, family)%>%
  summarise()%>%
  mutate(taxon= paste (family))%>%
  column_to_rownames(var='family')

TAX_mat_filter_response_family <- as.matrix(TAX_mat_filter_response_family)
#class(TAX_mat)

#Sample metadata table (Metadata) (samples)
#Group 1: Bad Response - Reference group
#Group 2: Good Response
Sample_mat <- read_xlsx("I:\\Proyecto cáncer recto\\Codigo_analisisR\\RECTO\\Datasets\\Microbiota_join.xlsx",
                        sheet = "metadata")
Sample_mat_response_family <- Sample_mat %>%
  select(-c(codigo_BB))%>%
  column_to_rownames("sample")%>%
  filter(moment == "pre_surgery")

#Create the phyloseq object
OTU_filter_response_family = otu_table(OTU_mat_filter_response_family, taxa_are_rows = TRUE)
TAX_filter_response_family = tax_table(TAX_mat_filter_response_family)
samples_response_family = sample_data(Sample_mat_response_family)
physeq_filter_response_family = phyloseq(OTU_filter_response_family, TAX_filter_response_family, samples_response_family)

#Phylogenetic tree
random_tree_filter_response_family = rtree(ntaxa(physeq_filter_response_family), rooted = TRUE, tip.label=taxa_names(physeq_filter_response_family))

#Merge the phyloseq object
physeq_filter_response_family = phyloseq(OTU_filter_response_family, TAX_filter_response_family, samples_response_family, random_tree_filter_response_family)
physeq_filter_response_family



#Run ANCOMBC function using the phyloseq object
out_filter_response_family = ancombc(data=physeq_filter_response_family, 
                                    taxa_are_rows = TRUE,
                                    tax_leve = "taxon",
                                    pseudo = 1,
                                    formula = "mandard",
                                    p_adj_method = "hochberg",
                                    prv_cut = 0,
                                    lib_cut = 0,
                                    group = "mandard",
                                    struc_zero = TRUE,
                                    neg_lb = TRUE,
                                    conserve = TRUE,
                                    alpha = 0.05,
                                    verbose = TRUE)

res_filter_response_family = out_filter_response_family$res

#Log Fold Changes
lfc_filter_response_family = res_filter_response_family$lfc

col_name_lfc_filter_response_family <- c("Family", "Intercept", "lfc_GoodResponse")
colnames(lfc_filter_response_family) = col_name_lfc_filter_response_family
lfc_filter_response_family <- lfc_filter_response_family %>%
  select(-c(Intercept))

lfc_filter_response_family <- as.data.frame(lfc_filter_response_family)

#Standard Errors
se_filter_response_family = res_filter_response_family$se

col_name_se_filter_response_family <- c("Family", "Intercept", "se_GoodResponse")
colnames(se_filter_response_family) = col_name_se_filter_response_family
se_filter_response_family <- se_filter_response_family%>%
  select(-c(Intercept))

se_filter_response_family <- as.data.frame(se_filter_response_family)

#Test statistic
W_filter_response_family = res_filter_response_family$W

col_name_W_filter_response_family <- c("Family", "Intercept", "W_GoodResponse")
colnames(W_filter_response_family) = col_name_W_filter_response_family
W_filter_response_family<- W_filter_response_family%>%
  select(-Intercept)

W_filter_response_family <- as.data.frame(W_filter_response_family)

#P values
p_filter_response_family = res_filter_response_family$p_val

col_name_p_filter_response_family <- c("Family", "Intercept", "p_GoodResponse")
colnames(p_filter_response_family) = col_name_p_filter_response_family
p_filter_response_family<- p_filter_response_family%>%
  select(-Intercept)

p_filter_response_family <- as.data.frame(p_filter_response_family)

#Q values
q_filter_response_family = res_filter_response_family$q_val

col_name_q_filter_response_family <- c("Family", "Intercept", "q_GoodResponse")
colnames(q_filter_response_family) = col_name_q_filter_response_family
q_filter_response_family<- q_filter_response_family%>%
  select(-Intercept)

q_filter_response_family <- as.data.frame(q_filter_response_family)

#Diferentially abundant taxa
diff_abn_filter_response_family = res_filter_response_family$diff_abn

col_name_diff_abn_filter_response_family <- c("Family", "Intercept", "diff_abn_GoodResponse")
colnames(diff_abn_filter_response_family) = col_name_diff_abn_filter_response_family
diff_abn_filter_response_family<- diff_abn_filter_response_family%>%
  select(-Intercept)

diff_abn_filter_response_family <- as.data.frame(diff_abn_filter_response_family)


#Bias-corrected abundances


#Results df
results_filter_response_family <- lfc_filter_response_family %>%
  left_join(se_filter_response_family, by = "Family")
results_filter_response_family <- results_filter_response_family %>%
  left_join(W_filter_response_family, by = "Family")
results_filter_response_family <- results_filter_response_family %>%
  left_join(p_filter_response_family, by = "Family")
results_filter_response_family <- results_filter_response_family %>%
  left_join(q_filter_response_family, by = "Family")
results_filter_response_family <- results_filter_response_family %>%
  left_join(diff_abn_filter_response_family, by = "Family")


#Visualization for mandard
df_filter_response_family <-  results_filter_response_family %>%
  filter(diff_abn_GoodResponse == TRUE)%>%
  mutate(direct = ifelse(lfc_GoodResponse > 0, "Positive LFC", "Negative LFC"))%>%
  mutate(Family=fct_reorder(Family, lfc_GoodResponse))

plot_filter_response_family <- df_filter_response_family %>%
  ggplot(aes(x=Family, y=lfc_GoodResponse, fill= direct, color = direct))+
  geom_bar(stat="identity", width = 0.7, position = position_dodge(width = 0.4))+
  geom_errorbar(aes(ymin = lfc_GoodResponse - se_GoodResponse, ymax = lfc_GoodResponse + se_GoodResponse), width=0.2,
                position=position_dodge(0.05), color="black")+
  labs(x=NULL, y="Log fold change")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90))+
  labs(title = "Log fold changes filter response Family")
plot_filter_response_family




##Save dataframes ----
setwd("I:/Proyecto cáncer recto/Codigo_analisisR/RECTO/Analisis/ANCOMBC")

writexl::write_xlsx(list("Basal_nofilter_genus" = df_nofilter_basal_genus,
                         "Basal_filter_genus" = df_filter_basal_genus,
                         "Basal_menos10_genus" = df_menos10por_basal_genus,
                         "PT_nofilter_genus" = df_nofilter_PT_genus,
                         "PT_filter_genus" = df_filter_PT_genus,
                         "PT_menos10_genus" = df_menos10por_PT_genus,
                         "Response_nofilter_genus" = df_nofilter_response_genus,
                         "Response_filter_genus" = df_filter_response_genus,
                         "Basal_nofilter_family" = df_nofilter_basal_family,
                         "Basal_filter_family" = df_filter_basal_family,
                         "Basal_menos10_family" = df_menos10por_basal_family,
                         "PT_nofilter_family" = df_nofilter_PT_family,
                         "PT_filter_family" = df_filter_PT_family,
                         "PT_menos10_family" = df_menos10por_PT_family,
                         "Response_nofilter_family" = df_nofilter_response_family,
                         "Response_filter_family" = df_filter_response_family), "Microbiota_ANCOMBC.xlsx")


#ANCOMBC2----



