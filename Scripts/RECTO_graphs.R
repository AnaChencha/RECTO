#GRÁFICOS DEL PROYECTO RECTO EN PNG
#última actualización: 14/12/2026


source(here::here("RECTO_dependencies.R"))
source(here::here("functions", "RECTO_functions.R"))

#Carpetas de salida de los gráficos
dir.create(here("Analisis", "graphs"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("Analisis", "graphs", "graphs_diversity_alpha"), showWarnings = FALSE, recursive = TRUE)


#Cargar datasets-----

ctDNA_selected <- read_xlsx(
  here("Datasets", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_selected", col_names = TRUE)
MAF_clinical_variables_basal <- read_xlsx(
  here("Datasets", "MAF_clinical_variables.xlsx"), sheet = "MAF_clinical_variables_basal")
MAF_clinical_variables_postNAT <- read_xlsx(
  here("Datasets", "MAF_clinical_variables.xlsx"), sheet = "MAF_clinical_variables_postNAT")
MAF_clinical_variables_paired <- read_xlsx(
  here("Datasets", "MAF_clinical_variables.xlsx"), sheet = "MAF_clinical_variables_paired")
onco_maf_pareado <- read.maf(here("Datasets", "maf_dataset_pareada.maf"),
                              vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"),
                              clinicalData = MAF_clinical_variables_paired)


#Oncoplots - Oncogenic and non M-CHIP filter for TP53 and GNAS-----
#(misma clasificación que en RECTO_report_final.qmd)

##Orden de las muestras pareadas-----

clin <- onco_maf_pareado@clinical.data

# Ordenar por Response y luego por código_BB
clin <- clin[order(clin$Response, clin$codigo_BB), ]

sample_order <- clin$Tumor_Sample_Barcode


##Colores y anotaciones-----

annotation_col <- list(
  Response =c('Non-responders' = "red", 'Responders' = "chartreuse4"),
  TNM_cT = c("T2" = "steelblue","T3" = "steelblue2", "T4" = "royalblue4"),
  TNM_cN = c("N0" = "turquoise1", "N1" = "turquoise3", "N2" = "turquoise4", "Nx" = "turquoise"),
  Sex = c("Male" = "goldenrod1", "Female" = "orange"),
  BMI_cat = c("underweight" = "magenta4", "normalweight" = "magenta3", "overweight" = "magenta2", "obesity" = "hotpink2"),
  Scheme = c("RAPIDO" = "lightsalmon1", "CONCOMITANT" = "coral3"))

col2 = c("orange", "orchid3", "indianred2", "gray92", "brown4")

names(col2) = c('Likely_Oncogenic', 'Moderate_Oncogenic_Support', 'Oncogenic', 'Silent', 'Multi_Hit')

#Copia de oncoplot() de maftools cambiando la etiqueta de la barra superior "TMB" por "Mutation count"
#(la barra es el número de variantes por muestra; maftools 2.26.0 no tiene argumento para cambiar esta etiqueta).
oncoplot_mutcount <- eval(parse(text = gsub('"TMB"', '"Mutation count"', deparse(maftools::oncoplot))))
environment(oncoplot_mutcount) <- asNamespace("maftools")


##MAF-----

#En TP53 y GNAS solo se mantienen las variantes "Oncogenic" y no M-CHIP (sin tener en cuenta BoostDM).
#El resto de variantes de TP53 y GNAS (y las benignas/inciertas de todos los genes) pasan a "Silent".
#Las muestras que se quedan sin variantes se dejan con una sola fila NO_VARIANTS para que aparezcan en el oncoplot.

maf_oncogenic <- ctDNA_selected %>%
  drop_na(response) %>%
  separate(Locus, into=c("Chromosome", "Start_Position"), sep= ":") %>%
  rename(Tumor_Sample_Barcode = Sample.ID,
         Hugo_Symbol = Genes,
         Reference_Allele = Ref,
         Tumor_Seq_Allele2 = Observed.Allele,
         Variant_Type = Type,
         Variant_Classification = ClinGen_CGC_VICC) %>%
  select(Tumor_Sample_Barcode, codigo_BB, Sample.Type, Hugo_Symbol, Chromosome, Start_Position, Reference_Allele,
         Tumor_Seq_Allele2, Variant_Classification, Variant_Type, Variant.Effect, BoostDM_CH, BoostDM, Present_PMID_34663986, response, VAF) %>%
  mutate(Start_Position = as.numeric(Start_Position),
         End_Position = Start_Position, .after = Start_Position) %>%
  mutate(
    Variant_Type = case_when(
      Variant_Type == "SNV" ~ "SNP",
      Variant.Effect == "frameshiftDeletion" ~ "DEL",
      Variant.Effect == "frameshiftInsertion" ~ "INS",
      Variant_Type == "MNV" ~ "DNP",
      is.na(Variant_Type) ~ "SNP"),
    Variant_Classification = case_when(
      is.na(Variant_Classification) ~ "Silent",
      Variant_Classification %in% c("Likely_Benign", "Low_oncogenic_support", "Uncertain", "Benign") ~ "Silent",
      Hugo_Symbol %in% c("TP53", "GNAS") &
        !(Variant_Classification == "Oncogenic" & !Present_PMID_34663986 %in% "M-CHIP") ~ "Silent",
      TRUE ~ Variant_Classification)) %>%
  group_by(Tumor_Sample_Barcode) %>%
  mutate(n_variants = sum(Variant_Classification != "Silent")) %>%
  filter(Variant_Classification != "Silent" | (n_variants == 0 & row_number() == 1)) %>%
  ungroup() %>%
  mutate(
    Hugo_Symbol = case_when(n_variants == 0 ~ "NO_VARIANTS",
                            TRUE ~ Hugo_Symbol),
    Chromosome = case_when(n_variants == 0 ~ "chr1",
                           TRUE ~ Chromosome),
    Start_Position = case_when(n_variants == 0 ~ 100000,
                               TRUE ~ Start_Position),
    End_Position = case_when(n_variants == 0 ~ 100000,
                             TRUE ~ End_Position),
    Reference_Allele = case_when(n_variants == 0 ~ NA,
                                 TRUE ~ Reference_Allele),
    Tumor_Seq_Allele2 = case_when(n_variants == 0 ~ NA,
                                  TRUE ~ Tumor_Seq_Allele2),
    Variant_Type = case_when(n_variants == 0 ~ "SNP",
                             TRUE ~ Variant_Type))

maf_oncogenic_basal <- maf_oncogenic %>%
  filter(Sample.Type == "basal") %>%
  select(Tumor_Sample_Barcode:Variant_Type, -codigo_BB, -Sample.Type)

maf_oncogenic_postNAT <- maf_oncogenic %>%
  filter(Sample.Type == "post_NAT") %>%
  select(Tumor_Sample_Barcode:Variant_Type, -codigo_BB, -Sample.Type)

maf_oncogenic_pareada <- maf_oncogenic %>%
  group_by(codigo_BB) %>%
  filter(n_distinct(Sample.Type) == 2) %>%
  ungroup() %>%
  select(Tumor_Sample_Barcode:Variant_Type, -codigo_BB, -Sample.Type) %>%
  mutate(Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D3", ".D2"),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, "-segunda tanda", ""),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D4", ".D2")) %>%
  arrange(Tumor_Sample_Barcode)

onco_maf_oncogenic_basal <- read.maf(maf_oncogenic_basal,
                                       vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"),
                                       clinicalData = MAF_clinical_variables_basal, verbose = FALSE)
onco_maf_oncogenic_postNAT <- read.maf(maf_oncogenic_postNAT,
                                         vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"),
                                         clinicalData = MAF_clinical_variables_postNAT, verbose = FALSE)
onco_maf_oncogenic_pareado <- read.maf(maf_oncogenic_pareada,
                                         vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"),
                                         clinicalData = MAF_clinical_variables_paired, verbose = FALSE)


##Oncoplot basal-----

png(here("Analisis", "graphs", "Oncoplot_basal_oncogenic_nonMCHIP.png"), width = 12, height = 11, units = "in", res = 300)

oncoplot_mutcount(
  onco_maf_oncogenic_basal,
  legendFontSize = 1.3,
  showTumorSampleBarcodes =FALSE,
  drawColBar = TRUE,
  colors = col2,
  clinicalFeatures = c("Response", "TNM_cT",
                       "TNM_cN", "Sex",
                       "BMI_cat", "Scheme"),
  sortByAnnotation = TRUE,
  annotationColor = annotation_col,
  anno_height = 2.5)

dev.off()


##Oncoplot post-NAT-----

png(here("Analisis", "graphs", "Oncoplot_postNAT_oncogenic_nonMCHIP.png"), width = 12, height = 11, units = "in", res = 300)

oncoplot_mutcount(
  onco_maf_oncogenic_postNAT,
  legendFontSize = 1.3,
  showTumorSampleBarcodes = FALSE,
  drawColBar = TRUE, colors = col2,
  clinicalFeatures = c("Response", "TNM_cT",
                       "TNM_cN", "Sex",
                       "BMI_cat", "Scheme"),
  sortByAnnotation = TRUE,
  annotationColor = annotation_col,
  anno_height = 2.5)

dev.off()


##Oncoplot pareadas-----

png(here("Analisis", "graphs", "Oncoplot_paired_oncogenic_nonMCHIP.png"), width = 12, height = 11, units = "in", res = 300)

oncoplot_mutcount(
  onco_maf_oncogenic_pareado,
  sampleOrder = sample_order,
  legendFontSize = 1.3,
  showTumorSampleBarcodes = TRUE,
  drawColBar = TRUE,
  colors = col2,
  clinicalFeatures = c("Response"),
  sortByAnnotation = FALSE,
  annotationColor = annotation_col,
  anno_height = 0.5)

dev.off()


#Microbiota-----
#(mismas funciones y datos que en RECTO_report_final.qmd)

##Cargar datasets-----

ps_ASVs_basal_rarefied <- readRDS(
  here("Datasets", "ps_ASVs_basal_rarefied.rds"))
ps_ASVs_pre_surgery_rarefied <- readRDS(
  here("Datasets", "ps_ASVs_pre_surgery_rarefied.rds"))
ps_ASVs_paired_rarefied <- readRDS(
  here("Datasets", "ps_ASVs_paired_rarefied.rds"))

ps_genus_basal <- readRDS(
  here("Datasets", "ps_genus_basal.rds"))
ps_genus_pre_surgery <- readRDS(
  here("Datasets", "ps_genus_pre_surgery.rds"))

ps_phylum_basal <- readRDS(
  here("Datasets", "ps_phylum_basal.rds"))
ps_phylum_pre_surgery <- readRDS(
  here("Datasets", "ps_phylum_pre_surgery.rds"))


##Árboles filogenéticos coloreados por phylum-----

phylogenetic_tree_no_colors_genus_basal <- tree_no_colors(ps_genus_basal, title = "Basal")
phylogenetic_tree_no_colors_genus_pre_surgery <- tree_no_colors(ps_genus_pre_surgery, title = "Post-NAT")

ggsave(here("Analisis", "graphs", "Tree_phylum_basal.png"),
       phylogenetic_tree_no_colors_genus_basal + theme(legend.position = "bottom"),
       width = 7, height = 7.5, dpi = 300, bg = "white")
ggsave(here("Analisis", "graphs", "Tree_phylum_postNAT.png"),
       phylogenetic_tree_no_colors_genus_pre_surgery + theme(legend.position = "bottom"),
       width = 7, height = 7.5, dpi = 300, bg = "white")


##Firmicutes y Bacteroidetes-----

firmicutes_bacteroidetes_ratio_basal_df <- firmicutes_bacteroidetes_ratio(ps_phylum_basal)
plot_firmicutes_bacteroidetes_ratio_basal <- plot_firmicutes_bacteroidetes_ratio(firmicutes_bacteroidetes_ratio_basal_df, moment = "basal", adjust = "Sex", title = "F/B ratio - Basal")
plot_firmicutes_basal <- plot_dysbiosis_taxon(firmicutes_bacteroidetes_ratio_basal_df, taxon = "Firmicutes", moment = "basal", adjust = "Sex", title = "Firmicutes - Basal")
plot_bacteroidetes_basal <- plot_dysbiosis_taxon(firmicutes_bacteroidetes_ratio_basal_df, taxon = "Bacteroidetes", moment = "basal", adjust = "Sex", title = "Bacteroidetes - Basal")

firmicutes_bacteroidetes_ratio_pre_surgery_df <- firmicutes_bacteroidetes_ratio(ps_phylum_pre_surgery)
plot_firmicutes_bacteroidetes_ratio_pre_surgery <- plot_firmicutes_bacteroidetes_ratio(firmicutes_bacteroidetes_ratio_pre_surgery_df, moment = "pre_surgery", adjust = "Sex", title = "F/B ratio - Post-NAT")
plot_firmicutes_pre_surgery <- plot_dysbiosis_taxon(firmicutes_bacteroidetes_ratio_pre_surgery_df, taxon = "Firmicutes", moment = "pre_surgery", adjust = "Sex", title = "Firmicutes - Post-NAT")
plot_bacteroidetes_pre_surgery <- plot_dysbiosis_taxon(firmicutes_bacteroidetes_ratio_pre_surgery_df, taxon = "Bacteroidetes", moment = "pre_surgery", adjust = "Sex", title = "Bacteroidetes - Post-NAT")

graphs_firmicutes_bacteroidetes <- list(
  Firmicutes_basal = plot_firmicutes_basal,
  Bacteroidetes_basal = plot_bacteroidetes_basal,
  FB_ratio_basal = plot_firmicutes_bacteroidetes_ratio_basal,
  Firmicutes_postNAT = plot_firmicutes_pre_surgery,
  Bacteroidetes_postNAT = plot_bacteroidetes_pre_surgery,
  FB_ratio_postNAT = plot_firmicutes_bacteroidetes_ratio_pre_surgery)

iwalk(graphs_firmicutes_bacteroidetes, ~ ggsave(
  here("Analisis", "graphs", paste0(.y, ".png")), .x,
  width = 5.5, height = 6, dpi = 300, bg = "white"))


##Diversidad alfa-----

alpha_diversity_observed_features_R_ASVs_basal <- alpha_diversity_observed_features_R(ps_ASVs_basal_rarefied, adjust = "Sex", title = "Basal")
alpha_diversity_observed_features_R_ASVs_pre_surgery <- alpha_diversity_observed_features_R(ps_ASVs_pre_surgery_rarefied, adjust = "Sex", title = "Post-NAT")
alpha_diversity_observed_features_R_ASVs_change <- alpha_diversity_change_R(ps_ASVs_paired_rarefied, metric = "Observed", title = "Change")

alpha_diversity_chao1_R_ASVs_basal <- alpha_diversity_chao1_R(ps_ASVs_basal_rarefied, adjust = "Sex", title = "Basal")
alpha_diversity_chao1_R_ASVs_pre_surgery <- alpha_diversity_chao1_R(ps_ASVs_pre_surgery_rarefied, adjust = "Sex", title = "Post-NAT")
alpha_diversity_chao1_R_ASVs_change <- alpha_diversity_change_R(ps_ASVs_paired_rarefied, metric = "Chao1", title = "Change")

alpha_diversity_shannon_R_ASVs_basal <- alpha_diversity_shannon_R(ps_ASVs_basal_rarefied, adjust = "Sex", title = "Basal")
alpha_diversity_shannon_R_ASVs_pre_surgery <- alpha_diversity_shannon_R(ps_ASVs_pre_surgery_rarefied, adjust = "Sex", title = "Post-NAT")
alpha_diversity_shannon_R_ASVs_change <- alpha_diversity_change_R(ps_ASVs_paired_rarefied, metric = "Shannon", title = "Change")

alpha_diversity_simpson_R_ASVs_basal <- alpha_diversity_simpson_R(ps_ASVs_basal_rarefied, adjust = "Sex", title = "Basal")
alpha_diversity_simpson_R_ASVs_pre_surgery <- alpha_diversity_simpson_R(ps_ASVs_pre_surgery_rarefied, adjust = "Sex", title = "Post-NAT")
alpha_diversity_simpson_R_ASVs_change <- alpha_diversity_change_R(ps_ASVs_paired_rarefied, metric = "Simpson", title = "Change")

filogenetic_diversity_faith_R_ASVs_basal <- filogenetic_diversity_faith_R(ps_ASVs_basal_rarefied, adjust = "Sex", title = "Basal")
filogenetic_diversity_faith_R_ASVs_pre_surgery <- filogenetic_diversity_faith_R(ps_ASVs_pre_surgery_rarefied, adjust = "Sex", title = "Post-NAT")
filogenetic_diversity_faith_R_ASVs_change <- alpha_diversity_change_R(ps_ASVs_paired_rarefied, metric = "Faith_PD", title = "Change")

graphs_diversity_alpha <- list(
  Observed_features_basal = alpha_diversity_observed_features_R_ASVs_basal,
  Observed_features_postNAT = alpha_diversity_observed_features_R_ASVs_pre_surgery,
  Observed_features_change = alpha_diversity_observed_features_R_ASVs_change,
  Chao1_basal = alpha_diversity_chao1_R_ASVs_basal,
  Chao1_postNAT = alpha_diversity_chao1_R_ASVs_pre_surgery,
  Chao1_change = alpha_diversity_chao1_R_ASVs_change,
  Shannon_basal = alpha_diversity_shannon_R_ASVs_basal,
  Shannon_postNAT = alpha_diversity_shannon_R_ASVs_pre_surgery,
  Shannon_change = alpha_diversity_shannon_R_ASVs_change,
  Simpson_basal = alpha_diversity_simpson_R_ASVs_basal,
  Simpson_postNAT = alpha_diversity_simpson_R_ASVs_pre_surgery,
  Simpson_change = alpha_diversity_simpson_R_ASVs_change,
  Faith_PD_basal = filogenetic_diversity_faith_R_ASVs_basal,
  Faith_PD_postNAT = filogenetic_diversity_faith_R_ASVs_pre_surgery,
  Faith_PD_change = filogenetic_diversity_faith_R_ASVs_change)

iwalk(graphs_diversity_alpha, ~ ggsave(
  here("Analisis", "graphs", "graphs_diversity_alpha", paste0(.y, ".png")), .x,
  width = 5, height = 5.5, dpi = 300, bg = "white"))


#Anotación de p en los gráficos de cajas - Response2-----
#(se usa en diversidad alfa, TILs y citometría)

#Línea horizontal entre Non-responders y Responders y, encima, "p" y "p-adjusted" con la p en cursiva (plotmath).
#linetype: "dashed" (discontinua) o "solid" (continua)
#y_line es la altura de la línea, y_gap la separación entre la línea y "p-adjusted" e y_text la separación entre las dos
#filas de texto (en unidades del eje; para el eje logarítmico se pasan los valores ya transformados y se vuelven
#a la escala original con trans_inv)
#x_start y x_end son los extremos de la línea (por defecto de la caja de Non-responders a la de Responders);
#con p_adj = NULL solo se escribe "p" (gráficos de cambio de citometría).
p_annot_line <- function(p, p_adj, y_line, y_gap, y_text, trans_inv = identity, linetype = "dashed",
                         x_start = 1, x_end = 2){
  x_mid <- (x_start + x_end) / 2
  label_p <- annotate("text", x = x_mid, y = trans_inv(y_line + y_gap + if (is.null(p_adj)) 0 else y_text), vjust = 0,
                      parse = TRUE, size = 5, family = "Avenir Next", label = paste0('italic(p)~"= ', sprintf("%.3f", p), '"'))
  list(
    annotate("segment", x = x_start, xend = x_end, y = trans_inv(y_line), yend = trans_inv(y_line), linewidth = 0.5, color = "grey20", linetype = linetype),
    if (!is.null(p_adj)) annotate("text", x = x_mid, y = trans_inv(y_line + y_gap), vjust = 0, parse = TRUE, size = 5, family = "Avenir Next",
                                  label = paste0('italic(p)*"-adjusted = ', sprintf("%.3f", p_adj), '"')),
    label_p)}


#Microbiota - Response2-----
#(misma agrupación y datos que en RECTO_report_response2.qmd)

#dir.create(here("Analisis", "graphs", "graphs_response2"), showWarnings = FALSE, recursive = TRUE)


##Cargar datasets-----

ps_genus_basal_response2 <- readRDS(
  here("Datasets_response2", "ps_genus_basal.rds"))
ps_genus_pre_surgery_response2 <- readRDS(
  here("Datasets_response2", "ps_genus_pre_surgery.rds"))

ps_ASVs_basal_rarefied_response2 <- readRDS(
  here("Datasets_response2", "ps_ASVs_basal_rarefied.rds"))
ps_ASVs_pre_surgery_rarefied_response2 <- readRDS(
  here("Datasets_response2", "ps_ASVs_pre_surgery_rarefied.rds"))
ps_ASVs_paired_rarefied_response2 <- readRDS(
  here("Datasets_response2", "ps_ASVs_paired_rarefied.rds"))

ancombc2_genus_basal_response2 <- readRDS(
  here("Datasets_response2", "ancombc2_genus_basal.rds"))
ancombc2_genus_pre_surgery_response2 <- readRDS(
  here("Datasets_response2", "ancombc2_genus_pre_surgery.rds"))
ancombc2_genus_basal_batch_response2 <- readRDS(
  here("Datasets_response2", "ancombc2_genus_basal_batch.rds"))
ancombc2_genus_pre_surgery_batch_response2 <- readRDS(
  here("Datasets_response2", "ancombc2_genus_pre_surgery_batch.rds"))
ancombc2_df_genus_basal_batch_response2 <- readRDS(
  here("Datasets_response2", "ancombc2_df_genus_basal_batch.rds"))
ancombc2_df_genus_pre_surgery_batch_response2 <- readRDS(
  here("Datasets_response2", "ancombc2_df_genus_pre_surgery_batch.rds"))


##LFC ANCOM-BC2 - géneros significativos ajustando por sexo y por sexo + batch-----

ancombc2_lfc_graph_batch_basal <- ancombc2_lfc_graph_batch(ancombc2_genus_basal_response2, ancombc2_genus_basal_batch_response2, ps_genus_basal_response2, title = "Basal")
ancombc2_lfc_graph_batch_pre_surgery <- ancombc2_lfc_graph_batch(ancombc2_genus_pre_surgery_response2, ancombc2_genus_pre_surgery_batch_response2, ps_genus_pre_surgery_response2, title = "Post-NAT")

ggsave(here("Analisis", "graphs", "graphs_response2", "LFC_ANCOMBC2_sex_batch_basal.png"),
       ancombc2_lfc_graph_batch_basal,
       width = 7, height = 2.5 + 0.25 * nrow(ancombc2_lfc_graph_batch_basal$data), dpi = 300, bg = "white")
ggsave(here("Analisis", "graphs", "graphs_response2", "LFC_ANCOMBC2_sex_batch_postNAT.png"),
       ancombc2_lfc_graph_batch_pre_surgery,
       width = 7, height = 2.5 + 0.25 * nrow(ancombc2_lfc_graph_batch_pre_surgery$data), dpi = 300, bg = "white")


##LFC ANCOM-BC2 - géneros significativos ajustando por sexo + batch (análisis elegido)-----

dir.create(here("Analisis", "graphs", "graphs_response2", "microbiome"), showWarnings = FALSE, recursive = TRUE)

#Nombres de los géneros: negrita si la prevalencia (presencia > 0) difiere entre grupos (Fisher p < 0.05) y rojo si el LFC
#y la prevalencia son discordantes (como las columnas "Fisher p (prevalence)" y "LFC vs prevalence" de las tablas de
#ANCOM-BC2 ajustado por sexo + batch del informe)
ancombc2_lfc_graph_batch_only_basal <- ancombc2_lfc_graph_batch(ancombc2_genus_basal_response2, ancombc2_genus_basal_batch_response2, ps_genus_basal_response2, model = "batch", df_sig = ancombc2_df_genus_basal_batch_response2, title = "Basal")
ancombc2_lfc_graph_batch_only_pre_surgery <- ancombc2_lfc_graph_batch(ancombc2_genus_pre_surgery_response2, ancombc2_genus_pre_surgery_batch_response2, ps_genus_pre_surgery_response2, model = "batch", df_sig = ancombc2_df_genus_pre_surgery_batch_response2, title = "Post-NAT")

ggsave(here("Analisis", "graphs", "graphs_response2", "microbiome", "LFC_ANCOMBC2_batch_basal.png"),
       ancombc2_lfc_graph_batch_only_basal,
       width = 7, height = 2.5 + 0.25 * nrow(ancombc2_lfc_graph_batch_only_basal$data), dpi = 300, bg = "white")
ggsave(here("Analisis", "graphs", "graphs_response2", "microbiome", "LFC_ANCOMBC2_batch_postNAT.png"),
       ancombc2_lfc_graph_batch_only_pre_surgery,
       width = 7, height = 2.5 + 0.25 * nrow(ancombc2_lfc_graph_batch_only_pre_surgery$data), dpi = 300, bg = "white")


##LFC ANCOM-BC2 - géneros significativos entre sexos (RECTO_report_sexdifferences)-----
#Las funciones de sexo se cargan en un entorno aparte porque algunas tienen el mismo nombre que en RECTO_functions.R

funciones_sexo <- new.env()
source(here::here("functions", "RECTO_functions_sexo.R"), local = funciones_sexo)

ancombc2_df_genus_basal_sex <- readRDS(
  here("Datasets", "ancombc2_df_genus_basal_sex.rds"))
ancombc2_df_genus_pre_surgery_sex <- readRDS(
  here("Datasets", "ancombc2_df_genus_pre_surgery_sex.rds"))

ancombc2_lfc_graph_sex_basal <- funciones_sexo$ancombc2_lfc_graph(ancombc2_df_genus_basal_sex, order = "LFC", title = "Basal")
ancombc2_lfc_graph_sex_pre_surgery <- funciones_sexo$ancombc2_lfc_graph(ancombc2_df_genus_pre_surgery_sex, order = "LFC", title = "Post-NAT")

ggsave(here("Analisis", "graphs", "graphs_response2", "microbiome", "LFC_ANCOMBC_sex_basal.png"),
       ancombc2_lfc_graph_sex_basal,
       width = 7, height = 2.5 + 0.25 * nrow(ancombc2_lfc_graph_sex_basal$data), dpi = 300, bg = "white")
ggsave(here("Analisis", "graphs", "graphs_response2", "microbiome", "LFC_ANCOMBC_sex_postNAT.png"),
       ancombc2_lfc_graph_sex_pre_surgery,
       width = 7, height = 2.5 + 0.25 * nrow(ancombc2_lfc_graph_sex_pre_surgery$data), dpi = 300, bg = "white")


##Árboles filogenéticos coloreados por phylum-----
#(no dependen de ANCOM-BC2, por lo que no cambian con el ajuste)

phylogenetic_tree_no_colors_genus_basal_response2 <- tree_no_colors(ps_genus_basal_response2, title = "Basal")
phylogenetic_tree_no_colors_genus_pre_surgery_response2 <- tree_no_colors(ps_genus_pre_surgery_response2, title = "Post-NAT")

ggsave(here("Analisis", "graphs", "graphs_response2", "microbiome", "Tree_phylum_basal.png"),
       phylogenetic_tree_no_colors_genus_basal_response2 + theme(legend.position = "bottom"),
       width = 7, height = 7.5, dpi = 300, bg = "white")
ggsave(here("Analisis", "graphs", "graphs_response2", "microbiome", "Tree_phylum_postNAT.png"),
       phylogenetic_tree_no_colors_genus_pre_surgery_response2 + theme(legend.position = "bottom"),
       width = 7, height = 7.5, dpi = 300, bg = "white")


##Diversidad alfa (ASVs, rarefacción a 92.637 lecturas)-----
#Mismo formato que los gráficos de citometría (cytometry_response_plot)
#p - Wilcoxon sin ajustar; p-adjusted (análisis principal):
#Basal/Post-NAT: p-adjusted - Wilcoxon estratificado por sexo + batch (coin, 10.000 permutaciones;
#se quitan los estratos con un solo grupo de respuesta), mismo código que el chunk de sensibilidad por batch del informe
#Cambio: log2(Post-NAT/Basal) para Observed, Chao1 y Faith's PD; Post-NAT - Basal para Shannon y Simpson
#(igual que alpha_diversity_change_R); p-adjusted - Wilcoxon estratificado por la combinación de batch de cada paciente
#(basal -> post-NAT; el batch puede cambiar entre las dos muestras, así que no se cancela; el sexo sí se cancela)

alpha_datos_response2 <- purrr::imap_dfr(
  list(Basal = ps_ASVs_basal_rarefied_response2, `Post-NAT` = ps_ASVs_pre_surgery_rarefied_response2),
  ~ {
    otu_alpha <- as(otu_table(.x), "matrix")
    if (taxa_are_rows(.x)) {
      otu_alpha <- t(otu_alpha)}
    estimate_richness(.x, measures = c("Observed", "Chao1", "Shannon", "Simpson")) %>%
      select(Observed, Chao1, Shannon, Simpson) %>%
      mutate(Faith_PD = picante::pd(otu_alpha, phy_tree(.x), include.root = TRUE)$PD) %>%
      bind_cols(data.frame(sample_data(.x)) %>% select(response, Sex, Batch)) %>%
      drop_na(response) %>%
      mutate(moment = .y)}) %>%
  mutate(response = factor(response, levels = c("Non-responders", "Responders")),
         moment = factor(moment, levels = c("Basal", "Post-NAT")),
         Batch = factor(Batch)) %>%
  pivot_longer(c(Observed, Chao1, Shannon, Simpson, Faith_PD), names_to = "Cells", values_to = "value")

alpha_p_response2 <- alpha_datos_response2 %>%
  nest(data = -c(moment, Cells)) %>%
  mutate(
    p.value = purrr::map_dbl(data, ~ wilcox.test(value ~ response, data = .x)$p.value),
    p.value_sex_batch = purrr::map_dbl(data, ~ {set.seed(123)
      #Los estratos sexo x batch con un solo grupo de respuesta no aportan a la comparación y se quitan
      data_sex_batch <- .x %>%
        mutate(Sex_Batch = interaction(Sex, Batch, drop = TRUE)) %>%
        group_by(Sex_Batch) %>%
        filter(n_distinct(response) == 2) %>%
        ungroup() %>%
        mutate(Sex_Batch = droplevels(Sex_Batch))
      coin::wilcox_test(value ~ response | Sex_Batch, data = data_sex_batch,
                        distribution = coin::approximate(nresample = 10000)) %>%
        coin::pvalue() %>%
        as.numeric()})) %>%
  select(moment, Cells, p.value, p.value_sex_batch)

alpha_change_response2 <- purrr::map_dfr(
  c("Observed", "Chao1", "Shannon", "Simpson", "Faith_PD"),
  ~ {
    if(.x == "Faith_PD"){
      otu_alpha <- as(otu_table(ps_ASVs_paired_rarefied_response2), "matrix")
      if (taxa_are_rows(ps_ASVs_paired_rarefied_response2)) {
        otu_alpha <- t(otu_alpha)}
      alpha_df <- picante::pd(samp = otu_alpha, tree = phy_tree(ps_ASVs_paired_rarefied_response2), include.root = TRUE) %>%
        rownames_to_column("sample") %>%
        select(sample, value = PD)}
    else {
      alpha_df <- estimate_richness(ps_ASVs_paired_rarefied_response2, measures = .x) %>%
        rownames_to_column("sample") %>%
        select(sample, value = all_of(.x))}
    alpha_df %>%
      left_join(data.frame(sample_data(ps_ASVs_paired_rarefied_response2)) %>% rownames_to_column("sample"), by = "sample") %>%
      drop_na(response) %>%
      group_by(patient_id) %>%
      filter(n_distinct(moment) == 2) %>%
      ungroup() %>%
      select(patient_id, response, moment, value) %>%
      pivot_wider(names_from = moment, values_from = value) %>%
      mutate(change = if (.x %in% c("Shannon", "Simpson")) pre_surgery - basal else log2(pre_surgery / basal),
             Cells = .x)}) %>%
  mutate(response = factor(response, levels = c("Non-responders", "Responders")))

#Combinación de batch de cada paciente (basal -> post-NAT), igual que alpha_diversity_change_R(adjust_batch = "Batch")
batch_paired_response2 <- data.frame(sample_data(ps_ASVs_paired_rarefied_response2)) %>%
  drop_na(response) %>%
  distinct(patient_id, moment, .keep_all = TRUE) %>%
  select(patient_id, moment, Batch) %>%
  pivot_wider(names_from = moment, values_from = Batch) %>%
  mutate(Strata = paste(basal, pre_surgery, sep = "->")) %>%
  select(patient_id, Strata)

alpha_change_p_response2 <- alpha_change_response2 %>%
  left_join(batch_paired_response2, by = "patient_id") %>%
  nest(data = -Cells) %>%
  mutate(p.value = purrr::map_dbl(data, ~ wilcox.test(change ~ response, data = .x)$p.value),
         p.value_batch = purrr::map_dbl(data, ~ {set.seed(123)
           #Los estratos con un solo grupo de respuesta no aportan a la comparación y se quitan
           coin::wilcox_test(change ~ response | Strata,
                             data = .x %>%
                               group_by(Strata) %>%
                               filter(n_distinct(response) == 2) %>%
                               ungroup() %>%
                               mutate(Strata = factor(Strata)),
                             distribution = coin::approximate(nresample = 10000)) %>%
             coin::pvalue() %>%
             as.numeric()})) %>%
  select(Cells, p.value, p.value_batch)

p_moment_alpha <- function(metric, mom){
  alpha_p_response2 %>% filter(Cells == metric, moment == mom)}

p_change_alpha <- function(metric){
  alpha_change_p_response2 %>% filter(Cells == metric)}

metricas_alpha <- c("Observed" = "Observed features",
                    "Chao1"    = "Chao1",
                    "Shannon"  = "Shannon index",
                    "Simpson"  = "Simpson index",
                    "Faith_PD" = "Faith's PD")

#Sin título ni leyenda (la leyenda se recorta de TILs_legend_horizontal/vertical.png de CIC_TILs)
#Línea discontinua entre Non-responders y Responders con "p" y "p-adjusted" en cursiva encima (p_annot_line);
#en basal/post-NAT una línea en cada momento, entre los centros de las dos cajas (position_dodge 0.8 -> +-0.2)
graphs_alpha_B_PT <- purrr::imap(metricas_alpha, ~ {
  y_range <- range(alpha_datos_response2$value[alpha_datos_response2$Cells == .y], na.rm = TRUE)
  annot_moment <- function(mom, x_pos){
    p_annot_line(p_moment_alpha(.y, mom)$p.value, p_moment_alpha(.y, mom)$p.value_sex_batch,
                 y_line = y_range[2] + 0.12 * diff(y_range), y_gap = 0.025 * diff(y_range), y_text = 0.085 * diff(y_range),
                 x_start = x_pos - 0.2, x_end = x_pos + 0.2)}
  cytometry_response_plot(
    df       = alpha_datos_response2,
    cells    = .y,
    x        = "moment",
    per      = "value",
    p_labels = NULL,
    title    = NULL,
    y_lab    = .x) +
    annot_moment("Basal", 1) +
    annot_moment("Post-NAT", 2) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.31))) +
    theme(legend.position = "none")})

graphs_alpha_change <- purrr::imap(metricas_alpha, ~ {
  y_range <- range(alpha_change_response2$change[alpha_change_response2$Cells == .y], na.rm = TRUE)
  cytometry_response_plot(
    df       = alpha_change_response2,
    cells    = .y,
    x        = "response",
    per      = "change",
    p_labels = NULL,
    title    = NULL,
    y_lab    = paste0(.x, "\n", if (.y %in% c("Shannon", "Simpson")) "Post-NAT - Basal" else "log2(Post-NAT/Basal)")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    p_annot_line(p_change_alpha(.y)$p.value, p_change_alpha(.y)$p.value_batch,
                 y_line = y_range[2] + 0.12 * diff(y_range), y_gap = 0.025 * diff(y_range), y_text = 0.085 * diff(y_range)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.31))) +
    scale_x_discrete(labels = c("Non-responders" = "Non-\nresponders", "Responders" = "Responders")) +
    theme(legend.position = "none")})

iwalk(graphs_alpha_B_PT, ~ ggsave(
  here("Analisis", "graphs", "graphs_response2", "microbiome", paste0("alpha_", .y, "_basal_postNAT.png")), .x,
  width = 6, height = 5.5, dpi = 300, bg = "white"))
iwalk(graphs_alpha_change, ~ ggsave(
  here("Analisis", "graphs", "graphs_response2", "microbiome", paste0("alpha_", .y, "_change.png")), .x,
  width = 3.5, height = 5.5, dpi = 300, bg = "white"))


##Diversidad beta (ASVs, rarefacción a 92.637 lecturas)-----
#PCoA basal y post-NAT: mismo gráfico que plot_pcoa del informe, con R² y p del PERMANOVA sin ajustar ("PERMANOVA") y
#ajustado por sexo + batch ("PERMANOVA adjusted", test marginal; análisis principal), mismo código y semilla que el chunk
#Diversity-sensitivity-batch del informe. Subtítulo en cursiva y en negro
#Cambio: distancia entre la muestra basal y la post-NAT de cada paciente (como plot_paired_distance), con el formato de
#los gráficos de citometría (sin título ni subtítulo, para que las cajas queden alineadas con las de citometría):
#p - Wilcoxon (línea discontinua, p_annot_line). El PERMANOVA pareado (basal vs post-NAT, permutaciones dentro de
#cada paciente) no se muestra en el gráfico (va en el pie de figura); se imprime en la consola (p_paired_beta_response2)

metricas_beta <- c("Jaccard"     = "Jaccard distance",
                   "Bray_Curtis" = "Bray Curtis distance",
                   "wUniFrac"    = "Unifrac weighted",
                   "uUniFrac"    = "Unifrac unweighted")

matriz_beta <- function(metric, ps){
  switch(metric,
         "Jaccard"     = beta_diversity_jaccard_matrix_R(ps),
         "Bray_Curtis" = beta_diversity_bray_curtis_matrix_R(ps),
         "wUniFrac"    = filogenetic_diversity_unifrac_matrix_R(ps, method = "wunifrac"),
         "uUniFrac"    = filogenetic_diversity_unifrac_matrix_R(ps, method = "unifrac"))}

subtitulo_negro <- theme(plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5, colour = "black"))

ps_beta_response2 <- list(basal = ps_ASVs_basal_rarefied_response2, postNAT = ps_ASVs_pre_surgery_rarefied_response2)
momentos_beta <- c(basal = "Basal", postNAT = "Post-NAT")

graphs_beta_PCoA <- list()
for (metric in names(metricas_beta)) {
  for (mom in names(ps_beta_response2)) {
    beta_matrix <- matriz_beta(metric, ps_beta_response2[[mom]])
    metadata_beta <- data.frame(sample_data(ps_beta_response2[[mom]]))[labels(beta_matrix$matrix), ] %>%
      mutate(Batch = factor(Batch))
    matriz_permanova <- beta_matrix$matrix
    set.seed(123)
    permanova_unadjusted <- adonis2(matriz_permanova ~ response, data = metadata_beta)
    set.seed(123)
    permanova_sex_batch <- adonis2(matriz_permanova ~ Sex + Batch + response, data = metadata_beta, by = "margin")
    subtitulo_beta <- paste0("PERMANOVA, R² = ", sprintf("%.3f", permanova_unadjusted[1, "R2"]),
                             ", p = ", sprintf("%.3f", permanova_unadjusted[1, "Pr(>F)"]),
                             "\nPERMANOVA adjusted, R² = ", sprintf("%.3f", permanova_sex_batch["response", "R2"]),
                             ", p = ", sprintf("%.3f", permanova_sex_batch["response", "Pr(>F)"]))
    graphs_beta_PCoA[[paste0(metric, "_", mom)]] <- plot_pcoa(
      beta_diversity_matrix = beta_matrix,
      ps = ps_beta_response2[[mom]],
      title = paste0(metricas_beta[[metric]], " - ", momentos_beta[[mom]])) +
      labs(subtitle = subtitulo_beta) +
      subtitulo_negro}}

iwalk(graphs_beta_PCoA, ~ ggsave(
  here("Analisis", "graphs", "graphs_response2", "microbiome", paste0("beta_", .y, ".png")), .x,
  width = 5, height = 5, dpi = 300, bg = "white"))

#Cambio: distancia basal - post-NAT de cada paciente (mismo código que plot_paired_distance)
beta_change_response2 <- purrr::imap(metricas_beta, ~ {
  beta_matrix <- matriz_beta(.y, ps_ASVs_paired_rarefied_response2)
  distance_matrix <- as.matrix(beta_matrix$matrix)
  df <- tibble(sample = rownames(distance_matrix)) %>%
    left_join(data.frame(sample_data(ps_ASVs_paired_rarefied_response2)) %>% rownames_to_column("sample"), by = "sample") %>%
    drop_na(response) %>%
    column_to_rownames("sample")
  df_clean <- as.dist(distance_matrix[rownames(df), rownames(df)])
  set.seed(123)
  p_paired <- adonis2(df_clean ~ moment, data = df, strata = df$patient_id)[1, "Pr(>F)"]
  df_distance <- df %>%
    rownames_to_column("sample") %>%
    group_by(patient_id) %>%
    filter(n_distinct(moment) == 2) %>%
    summarize(
      distance = distance_matrix[sample[moment == "basal"], sample[moment == "pre_surgery"]],
      response = dplyr::first(response),
      .groups = "drop") %>%
    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
           Cells = .y)
  list(df = df_distance,
       p_paired = p_paired,
       p_wilcox = wilcox.test(distance ~ response, data = df_distance)$p.value)})

graphs_beta_change <- purrr::imap(metricas_beta, ~ {
  df_distance <- beta_change_response2[[.y]]$df
  y_range <- range(df_distance$distance, na.rm = TRUE)
  cytometry_response_plot(
    df       = df_distance,
    cells    = .y,
    x        = "response",
    per      = "distance",
    p_labels = NULL,
    title    = NULL,
    y_lab    = paste0(.x, "\n(basal vs post-NAT)")) +
    p_annot_line(beta_change_response2[[.y]]$p_wilcox, NULL,
                 y_line = y_range[2] + 0.12 * diff(y_range), y_gap = 0.025 * diff(y_range), y_text = 0.085 * diff(y_range)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    scale_x_discrete(labels = c("Non-responders" = "Non-\nresponders", "Responders" = "Responders")) +
    theme(legend.position = "none")})

#p del PERMANOVA pareado (basal vs post-NAT) de cada métrica, para el pie de figura
p_paired_beta_response2 <- purrr::map_dbl(beta_change_response2, "p_paired")
p_paired_beta_response2

iwalk(graphs_beta_change, ~ ggsave(
  here("Analisis", "graphs", "graphs_response2", "microbiome", paste0("beta_", .y, "_change.png")), .x,
  width = 3.5, height = 5.5, dpi = 300, bg = "white"))


#TILs - Response2-----
#(misma agrupación, datos y tests que en RECTO_report_response2.qmd)
#p - Wilcoxon; p-adjusted - Wilcoxon estratificado por sexo (coin, 10.000 permutaciones)
#ISB category: p - test de la tabla de TILs (add_p, 3 categorías); p-adjusted - Cochran-Mantel-Haenszel exacto (ISB low vs intermediate/high) estratificado por sexo

dir.create(here("Analisis", "graphs", "graphs_response2", "CIC_TILs"), showWarnings = FALSE, recursive = TRUE)


##Cargar datasets-----

recto_DB_response2 <- read_xlsx(
  here("Datasets_response2", "Recto_DB.xlsx"), col_names = TRUE)


##Tests-----

#Mismo código que el chunk stratified-TILs (mismo orden de variables y semilla, para obtener los mismos p-strat)
set.seed(123)

TILs_ajustes_response2 <- recto_DB_response2 %>%
  select(codigo_BB, cd3_density, cd4_density, cd8_density, cd15_density, ratio_CD4_CD8, response, sexo) %>%
  drop_na(response) %>%
  mutate(across(c(cd3_density, cd4_density, cd8_density, cd15_density, ratio_CD4_CD8), as.numeric)) %>%
  pivot_longer(!c("codigo_BB", "response", "sexo"), names_to = "parameter", values_to = "value") %>%
  drop_na(value) %>%
  mutate(sexo = factor(sexo, levels = c("Male", "Female")),
         response = factor(response, levels = c("Non-responders", "Responders"))) %>%
  nest(data = -parameter) %>%
  mutate(test = purrr::map(.x = data, ~ wilcox.test(value ~ response, data = .x) %>% tidy),
         p.value_strat = purrr::map_dbl(.x = data, ~ coin::pvalue(coin::wilcox_test(value ~ response | sexo, data = .x %>% drop_na(sexo),
                                                                                    distribution = coin::approximate(nresample = 10000))))) %>%
  unnest(test) %>%
  select(parameter, p.value, p.value_strat)

TILs_datos_response2 <- recto_DB_response2 %>%
  select(codigo_BB, cd3_density, cd4_density, cd8_density, cd15_density, ratio_CD4_CD8, response) %>%
  drop_na(response) %>%
  mutate(across(c(cd3_density, cd4_density, cd8_density, cd15_density, ratio_CD4_CD8), as.numeric)) %>%
  pivot_longer(!c("codigo_BB", "response"), names_to = "Cells", values_to = "value") %>%
  drop_na(value)

p_TILs <- function(parameter){
  TILs_ajustes_response2 %>% filter(parameter == !!parameter)}


##Gráficos de densidades y ratio CD4/CD8-----

poblaciones_TILs <- c("cd3_density"  = "CD3 density (cells/mm²)",
                      "cd4_density"  = "CD4 density (cells/mm²)",
                      "cd8_density"  = "CD8 density (cells/mm²)",
                      "cd15_density" = "CD15 density (cells/mm²)")

#Sin título (title = NULL, para que no quede el espacio en blanco) y sin leyenda
graphs_TILs <- purrr::imap(poblaciones_TILs, ~ {
  y_range <- range(TILs_datos_response2$value[TILs_datos_response2$Cells == .y])
  cytometry_response_plot(
    df       = TILs_datos_response2,
    cells    = .y,
    x        = "response",
    per      = "value",
    p_labels = NULL,
    title    = NULL,
    y_lab    = .x) +
    p_annot_line(p_TILs(.y)$p.value, p_TILs(.y)$p.value_strat,
                 y_line = y_range[2] + 0.12 * diff(y_range), y_gap = 0.025 * diff(y_range), y_text = 0.085 * diff(y_range)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.31))) +
    theme(legend.position = "none")})

#Ratio CD4/CD8 en escala logarítmica (valores muy asimétricos, máximo ~39)
y_range_ratio <- log10(range(TILs_datos_response2$value[TILs_datos_response2$Cells == "ratio_CD4_CD8"]))

graphs_TILs$ratio_CD4_CD8 <- cytometry_response_plot(
  df       = TILs_datos_response2,
  cells    = "ratio_CD4_CD8",
  x        = "response",
  per      = "value",
  p_labels = NULL,
  title    = NULL,
  y_lab    = "CD4/CD8 ratio (log scale)") +
  p_annot_line(p_TILs("ratio_CD4_CD8")$p.value, p_TILs("ratio_CD4_CD8")$p.value_strat,
               y_line = y_range_ratio[2] + 0.12 * diff(y_range_ratio), y_gap = 0.025 * diff(y_range_ratio),
               y_text = 0.085 * diff(y_range_ratio), trans_inv = function(y) 10^y) +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.31))) +
  theme(legend.position = "none")

iwalk(graphs_TILs, ~ ggsave(
  here("Analisis", "graphs", "graphs_response2", "CIC_TILs", paste0("TILs_", .y, ".png")), .x,
  width = 5, height = 5.5, dpi = 300, bg = "white"))

#Copias con la leyenda (la misma para todos los gráficos de cajas), para recortarla al montar la figura:
#horizontal en una línea y vertical en dos líneas
ggsave(here("Analisis", "graphs", "graphs_response2", "CIC_TILs", "TILs_legend_horizontal.png"),
       graphs_TILs$cd8_density + theme(legend.position = "bottom", legend.direction = "horizontal"),
       width = 5, height = 6, dpi = 300, bg = "white")

ggsave(here("Analisis", "graphs", "graphs_response2", "CIC_TILs", "TILs_legend_vertical.png"),
       graphs_TILs$cd8_density + theme(legend.position = "right", legend.direction = "vertical"),
       width = 7, height = 5.5, dpi = 300, bg = "white")


##ISB category-----

#Mismo test que la tabla de TILs (add_p de tbl_summary) y que el chunk CMH-ISB
ISB_p_response2 <- recto_DB_response2 %>%
  drop_na(response) %>%
  select(response, ISB_category) %>%
  tbl_summary(by = response) %>%
  add_p() %>%
  .$table_body %>%
  filter(variable == "ISB_category", row_type == "label") %>%
  pull(p.value)

ISB_datos_response2 <- recto_DB_response2 %>%
  drop_na(response, ISB_category, sexo) %>%
  mutate(ISB_low = factor(ISB_category == "ISB low", levels = c(FALSE, TRUE), labels = c("ISB intermediate/high", "ISB low")),
         sexo = factor(sexo, levels = c("Male", "Female")),
         response = factor(response, levels = c("Non-responders", "Responders")))

ISB_cmh_response2 <- mantelhaen.test(table(ISB_datos_response2$response, ISB_datos_response2$ISB_low, ISB_datos_response2$sexo), exact = TRUE)

ISB_graph_datos <- recto_DB_response2 %>%
  drop_na(response, ISB_category) %>%
  mutate(response = factor(response, levels = c("Non-responders", "Responders")),
         ISB_category = factor(ISB_category, levels = c("ISB high", "ISB intermediate", "ISB low"))) %>%
  count(response, ISB_category) %>%
  group_by(response) %>%
  mutate(per = n / sum(n) * 100) %>%
  ungroup()

graph_ISB_category <- ggplot(ISB_graph_datos, aes(x = response, y = per, fill = ISB_category)) +
  geom_col(width = 0.75, color = "grey30", linewidth = 0.4) +
  geom_text(aes(label = paste0(sprintf("%.1f", per), "% (n = ", n, ")")), position = position_stack(vjust = 0.5), size = 4.2, family = "Avenir Next") +
  p_annot_line(ISB_p_response2, ISB_cmh_response2$p.value, y_line = 104, y_gap = 2.5, y_text = 7) +
  scale_fill_manual(values = c("ISB low" = "#C6DBEF", "ISB intermediate" = "#6BAED6", "ISB high" = "#08519C"),
                    breaks = c("ISB low", "ISB intermediate", "ISB high"),
                    labels = c(expression(IS[B]~low), expression(IS[B]~intermediate), expression(IS[B]~high))) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 122), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "", y = expression(bold(IS[B]~"category (% of patients)"))) +
  theme_classic() +
  theme(
    axis.text.x     = element_text(family = "Avenir Next", size = 14),
    axis.text.y     = element_text(family = "Avenir Next", size = 15),
    axis.title      = element_text(family = "Avenir Next", size = 15, face = "bold"),
    legend.text     = element_text(family = "Avenir Next", size = 13),
    legend.title    = element_blank(),
    legend.position = "none")

ggsave(here("Analisis", "graphs", "graphs_response2", "CIC_TILs", "TILs_ISB_category.png"),
       graph_ISB_category,
       width = 5, height = 5.5, dpi = 300, bg = "white")

#Copias con la leyenda, para recortarla al montar la figura: horizontal en una línea y vertical
ggsave(here("Analisis", "graphs", "graphs_response2", "CIC_TILs", "TILs_ISB_category_legend_horizontal.png"),
       graph_ISB_category + theme(legend.position = "bottom", legend.direction = "horizontal"),
       width = 6, height = 6, dpi = 300, bg = "white")

ggsave(here("Analisis", "graphs", "graphs_response2", "CIC_TILs", "TILs_ISB_category_legend_vertical.png"),
       graph_ISB_category + theme(legend.position = "right", legend.direction = "vertical"),
       width = 7.5, height = 5.5, dpi = 300, bg = "white")


#Cytometry - Response2-----
#(misma agrupación, datos y tests que en RECTO_report_response2.qmd)
#Basal/Post-NAT: p - Wilcoxon; p-adjusted - Wilcoxon estratificado por sexo (coin, 10.000 permutaciones)
#Cambio log2(Post-NAT/Basal): p - Wilcoxon (el cambio no se ajusta por sexo)
#No se incluye LDN CXCR2-CXCR4- (subanálisis de LDN no significativo, no se reporta)

dir.create(here("Analisis", "graphs", "graphs_response2", "cytometry"), showWarnings = FALSE, recursive = TRUE)


##Cargar datasets-----

cytometry_long_response2 <- read_xlsx(
  here("Datasets_response2", "RECTO_cytometry.xlsx"), sheet = "cytometry_dataset", col_names = TRUE)
cytometry_changes_response2 <- read_xlsx(
  here("Datasets_response2", "RECTO_cytometry.xlsx"), sheet = "cytometry_changes", col_names = TRUE)


##Tests-----

#Mismo código que el chunk Table-cytometry (mismo orden de poblaciones y semilla, para obtener los mismos p-strat)
set.seed(123)

cytometry_B_PT_response2 <- cytometry_long_response2 %>%
  filter(moment %in% c("Basal", "Post_NAT")) %>%
  drop_na(response, per) %>%
  mutate(response = factor(response, levels = c("Non-responders", "Responders")),
         sexo = factor(sexo, levels = c("Male", "Female")))

cytometry_wilcox_response2 <- cytometry_B_PT_response2 %>%
  nest(data = -c(moment, Cells)) %>%
  arrange(moment, Cells) %>%
  mutate(test = purrr::map(.x = data, ~ wilcox.test(per ~ response, data = .x) %>% tidy),
         p.value_strat = purrr::map_dbl(.x = data, ~ coin::pvalue(coin::wilcox_test(per ~ response | sexo, data = .x %>% drop_na(sexo),
                                                                                    distribution = coin::approximate(nresample = 10000))))) %>%
  unnest(test) %>%
  select(moment, Cells, p.value, p.value_strat)

#Mismo código que el chunk Cytometry-populations-changes-basal-postNAT
changes_BvsPT_response2 <- cytometry_changes_response2 %>%
  drop_na(response, log2_ratio) %>%
  mutate(response = factor(response, levels = c("Non-responders", "Responders")),
         sexo = factor(sexo, levels = c("Male", "Female")))

citometria_cambios_BvsPT_response2 <- changes_BvsPT_response2 %>%
  nest(data = -Cells) %>%
  mutate(test = purrr::map(.x=data, ~wilcox.test(log2_ratio~response, data=.x) %>% tidy))%>%
  unnest(test) %>%
  select(Cells, p.value)

p_moment_cyt <- function(cells, mom){
  cytometry_wilcox_response2 %>% filter(Cells == cells, moment == mom)}

p_change_cyt <- function(cells){
  citometria_cambios_BvsPT_response2$p.value[citometria_cambios_BvsPT_response2$Cells == cells]}


##Gráficos basal/post-NAT y cambio log2(Post-NAT/Basal)-----
#Sin título ni leyenda (la leyenda se recorta de TILs_legend_horizontal/vertical.png de CIC_TILs)
#Línea discontinua entre Non-responders y Responders con "p" en cursiva encima (p_annot_line);
#en basal/post-NAT una línea en cada momento, entre los centros de las dos cajas (position_dodge 0.8 -> +-0.2)

graphs_B_PT_response2 <- cytometry_B_PT_response2 %>%
  mutate(moment = factor(moment, levels = c("Basal", "Post_NAT"), labels = c("Basal", "Post-NAT")))

poblaciones_cytometry <- c("klrg1pos_cd28neg" = "KLRG1+CD28-",
                           "klrg1neg_cd28pos" = "KLRG1-CD28+",
                           "cd11pos_pdl1pos"  = "CD11b+PDL1+")

graphs_cytometry_B_PT <- purrr::imap(poblaciones_cytometry, ~ {
  y_range <- range(graphs_B_PT_response2$per[graphs_B_PT_response2$Cells == .y])
  annot_moment <- function(mom, x_pos){
    p_annot_line(p_moment_cyt(.y, mom)$p.value, p_moment_cyt(.y, mom)$p.value_strat,
                 y_line = y_range[2] + 0.12 * diff(y_range), y_gap = 0.025 * diff(y_range), y_text = 0.085 * diff(y_range),
                 x_start = x_pos - 0.2, x_end = x_pos + 0.2)}
  cytometry_response_plot(
    df       = graphs_B_PT_response2,
    cells    = .y,
    x        = "moment",
    per      = "per",
    p_labels = NULL,
    title    = NULL,
    y_lab    = paste0("%", .x, " \n(from single viable cells)")) +
    annot_moment("Basal", 1) +
    annot_moment("Post_NAT", 2) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.31))) +
    theme(legend.position = "none")})

graphs_cytometry_change <- purrr::imap(poblaciones_cytometry, ~ {
  y_range <- range(changes_BvsPT_response2$log2_ratio[changes_BvsPT_response2$Cells == .y])
  cytometry_response_plot(
    df       = changes_BvsPT_response2,
    cells    = .y,
    x        = "response",
    per      = "log2_ratio",
    p_labels = NULL,
    title    = NULL,
    y_lab    = paste0("%", .x, "\nlog2(Post-NAT/Basal)")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    p_annot_line(p_change_cyt(.y), NULL,
                 y_line = y_range[2] + 0.12 * diff(y_range), y_gap = 0.025 * diff(y_range), y_text = 0.085 * diff(y_range)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    scale_x_discrete(labels = c("Non-responders" = "Non-\nresponders", "Responders" = "Responders")) +
    theme(legend.position = "none")})

iwalk(graphs_cytometry_B_PT, ~ ggsave(
  here("Analisis", "graphs", "graphs_response2", "cytometry", paste0("cytometry_", .y, "_basal_postNAT.png")), .x,
  width = 6, height = 5.5, dpi = 300, bg = "white"))
iwalk(graphs_cytometry_change, ~ ggsave(
  here("Analisis", "graphs", "graphs_response2", "cytometry", paste0("cytometry_", .y, "_change.png")), .x,
  width = 3.5, height = 5.5, dpi = 300, bg = "white"))


#ctDNA - Response2-----
#(misma agrupación, datos y filtro que en RECTO_report_response2.qmd: Oncogenic y no M-CHIP para TP53 y GNAS)
#Usa annotation_col, col2 y oncoplot_mutcount de la sección de oncoplots del principio del script

dir.create(here("Analisis", "graphs", "graphs_response2", "ctDNA"), showWarnings = FALSE, recursive = TRUE)


##Cargar datasets-----

ctDNA_selected_response2 <- read_xlsx(
  here("Datasets_response2", "RECTO_ctDNA_datosunidos.xlsx"), sheet = "datos_selected", col_names = TRUE)
MAF_clinical_variables_basal_response2 <- read_xlsx(
  here("Datasets_response2", "MAF_clinical_variables.xlsx"), sheet = "MAF_clinical_variables_basal")
MAF_clinical_variables_postNAT_response2 <- read_xlsx(
  here("Datasets_response2", "MAF_clinical_variables.xlsx"), sheet = "MAF_clinical_variables_postNAT")
MAF_clinical_variables_paired_response2 <- read_xlsx(
  here("Datasets_response2", "MAF_clinical_variables.xlsx"), sheet = "MAF_clinical_variables_paired")
onco_maf_pareado_response2 <- read.maf(here("Datasets_response2", "maf_dataset_pareada.maf"),
                                       vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"),
                                       clinicalData = MAF_clinical_variables_paired_response2)


##Orden de las muestras pareadas-----

clin_response2 <- onco_maf_pareado_response2@clinical.data

# Ordenar por Response y luego por código_BB
clin_response2 <- clin_response2[order(clin_response2$Response, clin_response2$codigo_BB), ]

sample_order_response2 <- clin_response2$Tumor_Sample_Barcode


##Gráfico de barras ctDNA positivo/negativo-----

#Gráfico de barras apiladas de muestras positivas (alguna variante graficada en el oncoplot) y negativas por respuesta,
#con el p del test exacto de Fisher (mismo código que en RECTO_report_response2.qmd).
ctDNA_status_barplot <- function(maf_object) {

  samples_all <- unique(c(as.character(maf_object@data$Tumor_Sample_Barcode),
                          as.character(maf_object@maf.silent$Tumor_Sample_Barcode)))
  samples_variants <- unique(as.character(maf_object@data$Tumor_Sample_Barcode))

  df_status <- data.frame(maf_object@clinical.data) %>%
    filter(Tumor_Sample_Barcode %in% samples_all) %>%
    mutate(ctDNA = if_else(Tumor_Sample_Barcode %in% samples_variants, "Positive", "Negative"),
           ctDNA = factor(ctDNA, levels = c("Positive", "Negative")),
           Response = factor(Response, levels = c("Non-responders", "Responders")))

  p_fisher <- fisher.test(table(df_status$Response, df_status$ctDNA))$p.value

  df_status %>%
    count(Response, ctDNA) %>%
    group_by(Response) %>%
    mutate(percentage = n / sum(n) * 100) %>%
    ungroup() %>%
    ggplot(aes(x = Response, y = percentage, fill = ctDNA)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = paste0(n, " (", round(percentage), "%)")),
              position = position_stack(vjust = 0.5), size = 5) +
    scale_fill_manual(values = c("Positive" = "darkorange", "Negative" = "gray70")) +
    labs(x = "", y = "Samples (%)", fill = "ctDNA",
         title = paste0("Fisher's exact test p = ", signif(p_fisher, 2))) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 13),
      axis.title = element_text(size = 14, face = "bold"),
      plot.title = element_text(size = 14, hjust = 0.5),
      legend.text = element_text(size = 13),
      legend.title = element_text(size = 13, face = "bold"))
}


##MAF-----

#En TP53 y GNAS solo se mantienen las variantes "Oncogenic" y no M-CHIP (sin tener en cuenta BoostDM).
#El resto de variantes de TP53 y GNAS (y las benignas/inciertas de todos los genes) pasan a "Silent".
#Las muestras que se quedan sin variantes se dejan con una sola fila NO_VARIANTS para que aparezcan en el oncoplot.

maf_oncogenic_response2 <- ctDNA_selected_response2 %>%
  drop_na(response) %>%
  separate(Locus, into=c("Chromosome", "Start_Position"), sep= ":") %>%
  rename(Tumor_Sample_Barcode = Sample.ID,
         Hugo_Symbol = Genes,
         Reference_Allele = Ref,
         Tumor_Seq_Allele2 = Observed.Allele,
         Variant_Type = Type,
         Variant_Classification = ClinGen_CGC_VICC) %>%
  select(Tumor_Sample_Barcode, codigo_BB, Sample.Type, Hugo_Symbol, Chromosome, Start_Position, Reference_Allele,
         Tumor_Seq_Allele2, Variant_Classification, Variant_Type, Variant.Effect, BoostDM_CH, BoostDM, Present_PMID_34663986, response, VAF) %>%
  mutate(Start_Position = as.numeric(Start_Position),
         End_Position = Start_Position, .after = Start_Position) %>%
  mutate(
    Variant_Type = case_when(
      Variant_Type == "SNV" ~ "SNP",
      Variant.Effect == "frameshiftDeletion" ~ "DEL",
      Variant.Effect == "frameshiftInsertion" ~ "INS",
      Variant_Type == "MNV" ~ "DNP",
      is.na(Variant_Type) ~ "SNP"),
    Variant_Classification = case_when(
      is.na(Variant_Classification) ~ "Silent",
      Variant_Classification %in% c("Likely_Benign", "Low_oncogenic_support", "Uncertain", "Benign") ~ "Silent",
      Hugo_Symbol %in% c("TP53", "GNAS") &
        !(Variant_Classification == "Oncogenic" & !Present_PMID_34663986 %in% "M-CHIP") ~ "Silent",
      TRUE ~ Variant_Classification)) %>%
  group_by(Tumor_Sample_Barcode) %>%
  mutate(n_variants = sum(Variant_Classification != "Silent")) %>%
  filter(Variant_Classification != "Silent" | (n_variants == 0 & row_number() == 1)) %>%
  ungroup() %>%
  mutate(
    Hugo_Symbol = case_when(n_variants == 0 ~ "NO_VARIANTS",
                            TRUE ~ Hugo_Symbol),
    Chromosome = case_when(n_variants == 0 ~ "chr1",
                           TRUE ~ Chromosome),
    Start_Position = case_when(n_variants == 0 ~ 100000,
                               TRUE ~ Start_Position),
    End_Position = case_when(n_variants == 0 ~ 100000,
                             TRUE ~ End_Position),
    Reference_Allele = case_when(n_variants == 0 ~ NA,
                                 TRUE ~ Reference_Allele),
    Tumor_Seq_Allele2 = case_when(n_variants == 0 ~ NA,
                                  TRUE ~ Tumor_Seq_Allele2),
    Variant_Type = case_when(n_variants == 0 ~ "SNP",
                             TRUE ~ Variant_Type))

maf_oncogenic_basal_response2 <- maf_oncogenic_response2 %>%
  filter(Sample.Type == "basal") %>%
  select(Tumor_Sample_Barcode:Variant_Type, -codigo_BB, -Sample.Type)

maf_oncogenic_postNAT_response2 <- maf_oncogenic_response2 %>%
  filter(Sample.Type == "post_NAT") %>%
  select(Tumor_Sample_Barcode:Variant_Type, -codigo_BB, -Sample.Type)

maf_oncogenic_pareada_response2 <- maf_oncogenic_response2 %>%
  group_by(codigo_BB) %>%
  filter(n_distinct(Sample.Type) == 2) %>%
  ungroup() %>%
  select(Tumor_Sample_Barcode:Variant_Type, -codigo_BB, -Sample.Type) %>%
  mutate(Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D3", ".D2"),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, "-segunda tanda", ""),
         Tumor_Sample_Barcode = str_replace_all(Tumor_Sample_Barcode, ".D4", ".D2")) %>%
  arrange(Tumor_Sample_Barcode)

onco_maf_oncogenic_basal_response2 <- read.maf(maf_oncogenic_basal_response2,
                                               vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"),
                                               clinicalData = MAF_clinical_variables_basal_response2, verbose = FALSE)
onco_maf_oncogenic_postNAT_response2 <- read.maf(maf_oncogenic_postNAT_response2,
                                                 vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"),
                                                 clinicalData = MAF_clinical_variables_postNAT_response2, verbose = FALSE)
onco_maf_oncogenic_pareado_response2 <- read.maf(maf_oncogenic_pareada_response2,
                                                 vc_nonSyn = c("Likely_Oncogenic", "Moderate_Oncogenic_Support", "Oncogenic"),
                                                 clinicalData = MAF_clinical_variables_paired_response2, verbose = FALSE)


##Gráficos de barras ctDNA positivo/negativo (test de Fisher)-----

ggsave(here("Analisis", "graphs", "graphs_response2", "ctDNA", "ctDNA_status_basal_Fisher.png"),
       ctDNA_status_barplot(onco_maf_oncogenic_basal_response2),
       width = 7, height = 5, dpi = 300, bg = "white")
ggsave(here("Analisis", "graphs", "graphs_response2", "ctDNA", "ctDNA_status_postNAT_Fisher.png"),
       ctDNA_status_barplot(onco_maf_oncogenic_postNAT_response2),
       width = 7, height = 5, dpi = 300, bg = "white")


##Oncoplot basal-----

png(here("Analisis", "graphs", "graphs_response2", "ctDNA", "Oncoplot_basal_oncogenic_nonMCHIP.png"), width = 12, height = 11, units = "in", res = 300)

oncoplot_mutcount(
  onco_maf_oncogenic_basal_response2,
  legendFontSize = 1.3,
  showTumorSampleBarcodes =FALSE,
  drawColBar = TRUE,
  colors = col2,
  clinicalFeatures = c("Response", "TNM_cT",
                       "TNM_cN", "Sex",
                       "BMI_cat", "Scheme"),
  sortByAnnotation = TRUE,
  annotationColor = annotation_col,
  anno_height = 2.5)

dev.off()


##Oncoplot post-NAT-----

png(here("Analisis", "graphs", "graphs_response2", "ctDNA", "Oncoplot_postNAT_oncogenic_nonMCHIP.png"), width = 12, height = 11, units = "in", res = 300)

oncoplot_mutcount(
  onco_maf_oncogenic_postNAT_response2,
  legendFontSize = 1.3,
  showTumorSampleBarcodes = FALSE,
  drawColBar = TRUE, colors = col2,
  clinicalFeatures = c("Response", "TNM_cT",
                       "TNM_cN", "Sex",
                       "BMI_cat", "Scheme"),
  sortByAnnotation = TRUE,
  annotationColor = annotation_col,
  anno_height = 2.5)

dev.off()


##Oncoplot pareadas-----

png(here("Analisis", "graphs", "graphs_response2", "ctDNA", "Oncoplot_paired_oncogenic_nonMCHIP.png"), width = 12, height = 11, units = "in", res = 300)

oncoplot_mutcount(
  onco_maf_oncogenic_pareado_response2,
  sampleOrder = sample_order_response2,
  legendFontSize = 1.3,
  showTumorSampleBarcodes = TRUE,
  barcode_mar = 8, #más margen para que los nombres de las muestras no queden cortados por la barra de Response
  drawColBar = TRUE,
  colors = col2,
  clinicalFeatures = c("Response"),
  sortByAnnotation = FALSE,
  annotationColor = annotation_col,
  anno_height = 0.5)

dev.off()


#Data integration - Response2-----
#(mismas variables, modelos y funciones que en RECTO_report_response2.qmd, secciones Supplementary table y Selected models)
#Una curva ROC por candidata (p < 0.05 en la regresión de Firth univariante): composite response sola (gris) y
#composite response + candidata (verde) en los mismos pacientes, con el AUC optimism-corrected (o-c AUC, 500 bootstrap)
#y la sensibilidad y especificidad en el punto de corte de Youden (cutpointr, 1.000 bootstrap estratificados, semilla 123)
#IC 95% del o-c AUC: IC bootstrap del AUC (1.000 muestras estratificadas) menos el optimism (auc_optcorr_ci de compare_firth_models)
#Las figuras se guardan sin leyenda; ROC_legend.png es la de CD8+ density con la leyenda (común a todas)

dir.create(here("Analisis", "graphs", "graphs_response2", "ROC_curves"), showWarnings = FALSE, recursive = TRUE)


##Datos-----
#Mismo código que el chunk data-integration-df (usa recto_DB_response2, cytometry_long_response2,
#cytometry_changes_response2, ps_genus_basal_response2 y ps_genus_pre_surgery_response2 de las secciones anteriores)

var_labels_integration <- c(
  emvi               = "EMVI",
  difusion_curtosis1 = "MRI diffusion kurtosis",
  cd8_density        = "CD8+ density (per 100 cells/mm2)",
  log_ratio_CD4_CD8  = "log(CD4/CD8 ratio)",
  ISB_low            = "ISB low (vs intermediate-high)",
  klrg1_basal        = "KLRG1-CD28+ basal (%)",
  klrg1pos_basal     = "KLRG1+CD28- basal (%)",
  blautia_basal      = "Blautia_A present (basal)",
  composite          = "Composite response (MRI and endoscopy)",
  log_volume_2       = "log(MRI tumour volume post-NAT, cm3)",
  volume_change      = "MRI volume change (per 10%)",
  dif_median_por     = "MRI diffusion median change (per 10%)",
  cd11_change        = "CD11b+PDL1+ change (log2 ratio)",
  cag302_post        = "CAG-302 present (post-NAT)",
  coprococcus_post   = "Coprococcus_A present (post-NAT)")

vars_basal_integration <- names(var_labels_integration)[1:8]
vars_postNAT_integration <- names(var_labels_integration)[9:15]

cytometry_integration_response2 <- cytometry_long_response2 %>%
  filter(Cells %in% c("klrg1neg_cd28pos", "klrg1pos_cd28neg"), moment == "Basal") %>%
  mutate(variable = if_else(Cells == "klrg1neg_cd28pos", "klrg1_basal", "klrg1pos_basal")) %>%
  select(codigo_BB, variable, per) %>%
  pivot_wider(names_from = variable, values_from = per) %>%
  full_join(cytometry_changes_response2 %>%
              filter(Cells == "cd11pos_pdl1pos") %>%
              select(codigo_BB, cd11_change = log2_ratio),
            by = "codigo_BB")

blautia_taxa_response2 <- taxa_names(ps_genus_basal_response2)[tax_table(ps_genus_basal_response2)[, "Genus"] == "Blautia_A_141780"]

microbiota_integration_response2 <- data.frame(
  codigo_BB     = sample_data(ps_genus_basal_response2)$patient_id,
  blautia_basal = as.integer(colSums(abundances(ps_genus_basal_response2)[blautia_taxa_response2, , drop = FALSE]) > 0))

#Géneros post-NAT enriquecidos en Responders (ANCOM-BC2 ajustado por sexo + batch)
cag302_taxa_response2 <- taxa_names(ps_genus_pre_surgery_response2)[tax_table(ps_genus_pre_surgery_response2)[, "Genus"] == "CAG-302"]
coprococcus_taxa_response2 <- taxa_names(ps_genus_pre_surgery_response2)[tax_table(ps_genus_pre_surgery_response2)[, "Genus"] == "Coprococcus_A_121497"]

microbiota_integration_post_response2 <- data.frame(
  codigo_BB        = sample_data(ps_genus_pre_surgery_response2)$patient_id,
  cag302_post      = as.integer(colSums(abundances(ps_genus_pre_surgery_response2)[cag302_taxa_response2, , drop = FALSE]) > 0),
  coprococcus_post = as.integer(colSums(abundances(ps_genus_pre_surgery_response2)[coprococcus_taxa_response2, , drop = FALSE]) > 0))

data_integration_response2 <- recto_DB_response2 %>%
  drop_na(response) %>%
  transmute(
    codigo_BB, response,
    good          = as.integer(response == "Responders"),
    emvi          = case_when(EMVI == "1.si" ~ 1, !is.na(EMVI) ~ 0),
    difusion_curtosis1,
    cd8_density   = cd8_density / 100,
    log_ratio_CD4_CD8 = log(ratio_CD4_CD8),
    ISB_low       = case_when(ISB_category == "ISB low" ~ 1, !is.na(ISB_category) ~ 0),
    composite     = case_when(response_composite == "Responders" ~ 1, !is.na(response_composite) ~ 0),
    log_volume_2  = log(as.numeric(volumen_cm3_2)),
    volume_change = as.numeric(diferencia_volumen) / 10,
    dif_median_por = dif_median_por / 10) %>%
  left_join(cytometry_integration_response2, by = "codigo_BB") %>%
  left_join(microbiota_integration_response2, by = "codigo_BB") %>%
  left_join(microbiota_integration_post_response2, by = "codigo_BB")


##Modelos-----

#Candidatas: variables con p < 0.05 en la regresión de Firth univariante (como candidates_integration en el informe)
univariate_integration_response2 <- bind_rows(
  firth_univariate(data_integration_response2, vars_basal_integration),
  firth_univariate(data_integration_response2, vars_postNAT_integration))

selected_vars_response2 <- univariate_integration_response2 %>%
  filter(P_val < 0.05, Variable != "composite") %>%
  pull(Variable)

#Cada candidata combinada con la composite, comparada con la composite sola en los mismos pacientes
comparison_results_response2 <- map(set_names(selected_vars_response2), ~ compare_firth_models(data_integration_response2, list(
  "Composite response" = "composite",
  "Composite response + selected variable" = c("composite", .x))))


##Curvas ROC-----

#Títulos de cada gráfico (géneros en cursiva, ISB con la B en subíndice)
titulos_ROC <- list(
  difusion_curtosis1 = expression(bold("MRI diffusion kurtosis")),
  cd8_density        = expression(bold("CD8+ density")),
  log_ratio_CD4_CD8  = expression(bold("CD4/CD8 ratio")),
  ISB_low            = expression(bold(IS[B]~"low")),
  blautia_basal      = expression(bolditalic("Blautia_A")),
  volume_change      = expression(bold("MRI volume change")),
  cd11_change        = expression(bold("CD11b+PDL1+ change")),
  cag302_post        = expression(bolditalic("CAG-302")),
  coprococcus_post   = expression(bolditalic("Coprococcus_A")))

#o-c AUC con IC 95% (auc_optcorr_ci de compare_firth_models, igual que en la tabla del informe)
oc_auc_text <- function(res, model) {
  res$auc_optcorr_ci[[model]]}

roc_plot_selected <- function(res, title) {
  y <- res$y
  #Puntos de la curva ROC de cada modelo (mismo cálculo que plot_roc_models)
  df_roc <- imap_dfr(res$scores, function(score, name) {
    thr <- sort(unique(c(Inf, score, -Inf)), decreasing = TRUE)
    data.frame(
      Model = name,
      fpr   = sapply(thr, function(t) mean(score[y == 0] >= t)),
      tpr   = sapply(thr, function(t) mean(score[y == 1] >= t)))}) %>%
    mutate(Model = factor(Model, levels = c("Composite response", "Composite response + selected variable")))

  #Punto de corte óptimo (Youden) del modelo con la candidata
  youden_sel <- youden_cutpointr(res$scores[["Composite response + selected variable"]], y)
  youden_point <- data.frame(
    fpr = 1 - as.numeric(sub(" .*", "", youden_sel[["spec"]])),
    tpr = as.numeric(sub(" .*", "", youden_sel[["sens"]])))

  ggplot(df_roc, aes(x = fpr, y = tpr, color = Model)) +
    geom_abline(linetype = "dashed", color = "grey60") +
    geom_path(linewidth = 1) +
    geom_point(data = youden_point, aes(x = fpr, y = tpr), inherit.aes = FALSE, size = 3.5, color = "#147659") +
    annotate("text", x = 0.40, y = 0.04, hjust = 0, vjust = 0,
             label = paste0("o-c AUC = ", oc_auc_text(res, "Composite response + selected variable"),
                            "\nSensitivity = ", youden_sel[["sens"]],
                            "\nSpecificity = ", youden_sel[["spec"]]),
             size = 4.2, family = "Avenir Next", color = "#147659") +
    scale_color_manual(values = c("Composite response" = "grey40", "Composite response + selected variable" = "#1b9e77")) +
    coord_equal() +
    labs(title = title, x = "1 - Specificity", y = "Sensitivity",
         caption = paste0("n = ", length(y), " (", sum(y), " Responders); composite response o-c AUC = ",
                          oc_auc_text(res, "Composite response"))) +
    theme_classic() +
    theme(
      axis.text    = element_text(family = "Avenir Next", size = 13),
      axis.title   = element_text(family = "Avenir Next", size = 14, face = "bold"),
      plot.title   = element_text(family = "Avenir Next", size = 16, hjust = 0.5),
      plot.caption = element_text(family = "Avenir Next", size = 11, hjust = 0.5),
      plot.caption.position = "plot",
      legend.text  = element_text(family = "Avenir Next", size = 13, margin = margin(r = 15)),
      legend.title = element_blank(),
      legend.position = "none")}

graphs_ROC_response2 <- imap(comparison_results_response2, ~ roc_plot_selected(.x, titulos_ROC[[.y]]))

iwalk(graphs_ROC_response2, ~ ggsave(
  here("Analisis", "graphs", "graphs_response2", "ROC_curves", paste0("ROC_", .y, ".png")), .x,
  width = 6.5, height = 6.5, dpi = 300, bg = "white"))

#Copia de CD8+ density con la leyenda en una sola línea, para recortarla al montar la figura
ggsave(here("Analisis", "graphs", "graphs_response2", "ROC_curves", "ROC_legend.png"),
       graphs_ROC_response2$cd8_density +
         guides(color = guide_legend(nrow = 1)) +
         theme(legend.position = "bottom", legend.direction = "horizontal"),
       width = 8, height = 7, dpi = 300, bg = "white")
