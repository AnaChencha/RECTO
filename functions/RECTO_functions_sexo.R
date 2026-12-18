# Libraries
library(tidyverse)
library(phyloseq)
library(ape)
library(vegan) 
library(ggplot2) 
library(ggpubr)

# Definimos tus listas fijas de comparaciones fuera de la función
my_comparisons <- list(c("Non-responders", "Responders"))
my_comparisons_2 <- list(c("Female", "Male"))


# Function: índices de alpha-diversity (mismos que en RECTO_report_response2)
# Observed, Chao1, Shannon y Simpson con estimate_richness; Faith_PD con picante::pd (igual que en RECTO_functions.R)

alpha_diversity_indices <- function(physeq, measures = c("Observed", "Chao1", "Shannon", "Simpson", "Faith_PD")) {
  
  alpha_df <- estimate_richness(physeq, measures = setdiff(measures, "Faith_PD")) %>%
    rownames_to_column("sample") %>% 
    select(sample, all_of(setdiff(measures, "Faith_PD")))
  
  if ("Faith_PD" %in% measures) {
    otu_table_ps <- as(otu_table(physeq), "matrix")
    if (taxa_are_rows(physeq)) {
      otu_table_ps <- t(otu_table_ps)}
    faith_df <- picante::pd(samp = otu_table_ps, tree = phy_tree(physeq), include.root = TRUE) %>%
      rownames_to_column("sample") %>%
      select(sample, Faith_PD = PD)
    alpha_df <- alpha_df %>% 
      left_join(faith_df, by = "sample")}
  
  return(alpha_df)
}


plot_alpha_diversity <- function(physeq, 
                                 x_var = "Sex", 
                                 color_var = "response", 
                                 comparisons = my_comparisons, # Por defecto usa Female vs Male
                                 color_values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77"),
                                 measures = c("Observed", "Chao1", "Shannon", "Simpson", "Faith_PD")) {
  
  # 1. Calcular índices de diversidad alfa
  alpha_df <- alpha_diversity_indices(physeq, measures = measures)
  
  # 2. Extraer metadatos y unirlos
  metadata <- data.frame(sample_data(physeq)) %>% 
    rownames_to_column("sample")
  
  alpha_extended <- alpha_df %>%
    left_join(metadata, by = "sample") %>%
    drop_na(all_of(color_var), all_of(x_var)) %>% 
    pivot_longer(
      cols = all_of(measures),
      names_to = "alpha_index", 
      values_to = "value"
    ) %>% 
    mutate(alpha_index = factor(alpha_index, levels = measures))
  
  # 3. Generar el gráfico
  p <- ggplot(alpha_extended, aes(x = .data[[x_var]], y = value, color = .data[[color_var]])) + 
    geom_boxplot(outlier.shape = NA, color = "grey30", size = 0.4) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.6) +
    scale_color_manual(values = color_values) +
    facet_wrap(~ alpha_index, scales = "free_y") +
    stat_compare_means(
      comparisons = comparisons, # Aplica la lista que tú le digas
      method = "wilcox.test",
      label = "p.format",
      size = 3, 
      paired = FALSE
    ) +
    theme_bw()
  
  return(p)
}


# Function: tabla alpha-diversity (mediana (Q1, Q3) y p de Wilcoxon)
# Usa las mismas muestras y el mismo test que plot_alpha_diversity

table_alpha_diversity <- function(physeq,
                                  x_var = "Sex",
                                  color_var = "response",
                                  measures = c("Observed", "Chao1", "Shannon", "Simpson", "Faith_PD")) {

  # 1. Calcular índices de diversidad alfa
  alpha_df <- alpha_diversity_indices(physeq, measures = measures)

  # 2. Extraer metadatos y unirlos
  metadata <- data.frame(sample_data(physeq)) %>%
    rownames_to_column("sample")

  alpha_extended <- alpha_df %>%
    left_join(metadata, by = "sample") %>%
    drop_na(all_of(color_var), all_of(x_var)) %>%
    select(all_of(x_var), all_of(measures))

  # 3. Generar la tabla
  alpha_table <- alpha_extended %>%
    tbl_summary(by = all_of(x_var),
                type = list(where(is.numeric) ~ "continuous"),
                statistic = list(all_continuous() ~ "{median} ({p25}, {p75})"),
                digits = list(all_continuous() ~ 2)) %>%
    add_p(test = list(all_continuous() ~ "wilcox.test"))

  return(alpha_table)
}


# Function: tabla del cambio de alpha-diversity entre basal y pre_surgery (mediana (Q1, Q3) y p de Wilcoxon)
# Mismo cálculo que alpha_diversity_change_R (RECTO_functions.R):
# Shannon y Simpson: pre_surgery - basal; resto (Observed, Chao1, Faith_PD): log2(pre_surgery / basal)

table_alpha_diversity_change <- function(physeq,
                                         x_var = "Sex",
                                         color_var = "response",
                                         measures = c("Observed", "Chao1", "Shannon", "Simpson", "Faith_PD")) {

  # 1. Calcular índices de diversidad alfa
  alpha_df <- alpha_diversity_indices(physeq, measures = measures)

  # 2. Extraer metadatos, unirlos y quedarse con los pacientes con las dos muestras
  metadata <- data.frame(sample_data(physeq)) %>%
    rownames_to_column("sample")

  alpha_paired <- alpha_df %>%
    left_join(metadata, by = "sample") %>%
    drop_na(all_of(color_var), all_of(x_var), moment) %>%
    group_by(patient_id) %>%
    filter(n_distinct(moment) == 2) %>%
    ungroup() %>%
    select(patient_id, all_of(x_var), moment, all_of(measures)) %>%
    pivot_longer(cols = all_of(measures), names_to = "alpha_index", values_to = "value") %>%
    pivot_wider(names_from = moment, values_from = value)

  # 3. Calcular el cambio de cada índice
  alpha_change <- alpha_paired %>%
    mutate(change = if_else(alpha_index %in% c("Shannon", "Simpson"),
                            pre_surgery - basal,
                            log2(pre_surgery / basal)),
           alpha_index = if_else(alpha_index %in% c("Shannon", "Simpson"),
                                 paste0(alpha_index, " (Post-NAT - Basal)"),
                                 paste0(alpha_index, " log2(Post-NAT / Basal)")),
           alpha_index = factor(alpha_index, levels = unique(alpha_index))) %>%
    select(patient_id, all_of(x_var), alpha_index, change) %>%
    pivot_wider(names_from = alpha_index, values_from = change) %>%
    select(-patient_id)

  # 4. Generar la tabla
  alpha_change_table <- alpha_change %>%
    tbl_summary(by = all_of(x_var),
                type = list(where(is.numeric) ~ "continuous"),
                statistic = list(all_continuous() ~ "{median} ({p25}, {p75})"),
                digits = list(all_continuous() ~ 2)) %>%
    add_p(test = list(all_continuous() ~ "wilcox.test"))

  return(alpha_change_table)
}


# Function: beta-divesity

## Jaccard distance

beta_diversity_jaccard_matrix_R <- function(ps) {
  metadata_selected <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample") %>%
    drop_na(response)
  
  ps_clean <- prune_samples(metadata_selected$sample, ps)
  ps_clean <- prune_taxa(taxa_sums(ps_clean) > 0, ps_clean)
  
  jaccard_matrix_R <- distance(ps_clean, method = "jaccard", binary = TRUE)
  pcoa_R <- pcoa(jaccard_matrix_R, correction = "lingoes")
  
  eigvals <- if ("Corr_eig" %in% colnames(pcoa_R$values)) {
    pcoa_R$values$Corr_eig}
  else {
    pcoa_R$values$Eigenvalues}
  
  var_explained <- round((eigvals / sum(eigvals)) * 100, 2)
  
  jaccard_output <- list(
    matrix = jaccard_matrix_R,
    pcoa = list(
      data = list(
        Vectors = data.frame(pcoa_R$vectors) %>%
          rownames_to_column("SampleID") %>%
          rename(PC1 = Axis.1, PC2 = Axis.2),
        Eigvals = eigvals,
        VarExplained = var_explained)))
  
  return(jaccard_output)}

## Bray-curtis

beta_diversity_bray_curtis_matrix_R <- function(ps) {
  metadata_selected <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample") %>%
    drop_na(response)
  
  ps_clean <- prune_samples(metadata_selected$sample, ps)
  ps_clean <- prune_taxa(taxa_sums(ps_clean) > 0, ps_clean)
  
  bray_matrix_R <- distance(ps_clean, method = "bray")
  pcoa_R <- pcoa(bray_matrix_R, correction = "lingoes")
  
  eigvals <- if ("Corr_eig" %in% colnames(pcoa_R$values)) {
    pcoa_R$values$Corr_eig} 
  else {
    pcoa_R$values$Eigenvalues}
  
  var_explained <- round((eigvals / sum(eigvals)) * 100, 2)
  
  bray_output <- list(
    matrix = bray_matrix_R,
    pcoa = list(
      data = list(
        Vectors = data.frame(pcoa_R$vectors) %>%
          rownames_to_column("SampleID") %>%
          rename(PC1 = Axis.1, PC2 = Axis.2),
        Eigvals = eigvals,
        VarExplained = var_explained)))
  
  return(bray_output)}

## Unifrac (weighted: method = "wunifrac"; unweighted: method = "unifrac")

beta_diversity_unifrac_matrix_R <- function(ps, method = "") {
  metadata_selected <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample") %>%
    drop_na(response)

  ps_clean <- prune_samples(metadata_selected$sample, ps)
  ps_clean <- prune_taxa(taxa_sums(ps_clean) > 0, ps_clean)

  unifrac_matrix_R <- distance(ps_clean, method = method)
  pcoa_R <- pcoa(unifrac_matrix_R, correction = "lingoes")

  eigvals <- if ("Corr_eig" %in% colnames(pcoa_R$values)) {
    pcoa_R$values$Corr_eig}
  else {
    pcoa_R$values$Eigenvalues}

  var_explained <- round((eigvals / sum(eigvals)) * 100, 2)

  unifrac_output <- list(
    matrix = unifrac_matrix_R,
    pcoa = list(
      data = list(
        Vectors = data.frame(pcoa_R$vectors) %>%
          rownames_to_column("SampleID") %>%
          rename(PC1 = Axis.1, PC2 = Axis.2),
        Eigvals = eigvals,
        VarExplained = var_explained)))

  return(unifrac_output)}


## Plot PCoA--------

plot_pcoa_sex <- function(beta_diversity_matrix, ps, title = "", columna_sexo = "Sex") {
  
  distance_matrix <- beta_diversity_matrix$matrix
  pcoa_obj <- beta_diversity_matrix$pcoa
  metadata <- data.frame(sample_data(ps))
  
  # 1. Alinear metadatos con la matriz y limpiar filas sin datos de sexo
  df <- tibble(sample = rownames(as.matrix(distance_matrix))) %>%
    left_join(
      metadata %>% rownames_to_column("sample"),
      by = "sample") %>%
    drop_na(all_of(columna_sexo)) %>%
    column_to_rownames("sample")
  
  samples <- rownames(df)
  df_clean <- as.dist(as.matrix(distance_matrix)[samples, samples])
  pcoa_coordinates <- pcoa_obj$data$Vectors
  pcoa_values <- pcoa_obj$data$Eigvals
  
  # 2. Calcular varianza explicada corrigiendo autovalores negativos si existen
  pos_eig <- pcoa_values[pcoa_values > 0]
  var_pc1 <- round((pcoa_values[1] / sum(pos_eig)) * 100, 1)
  var_pc2 <- round((pcoa_values[2] / sum(pos_eig)) * 100, 1)
  
  # 3. Unir coordenadas de la PCoA con metadatos limpios
  pcoa_plot_data <- pcoa_coordinates %>%
    select(sample = SampleID, PC1, PC2) %>%
    left_join(df %>% rownames_to_column("sample"), by = "sample")
  
  # 4. Calcular PERMANOVA basada en la columna de sexo
  formula_permanova <- as.formula(paste("df_clean ~", columna_sexo))
  p_val <- adonis2(formula_permanova, data = df)
  p_format <- round(p_val[1, "Pr(>F)"], 3)
  r2_format <- round(p_val[1, "R2"], 3)

  # 5. Calcular los centroides por sexo
  centroids <- pcoa_plot_data %>%
    group_by(.data[[columna_sexo]]) %>%
    summarize(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")
  
  # 6. Generar el gráfico personalizado por sexo y sus colores
  pcoa_plot <- ggplot(pcoa_plot_data, aes(x = PC1, y = PC2, color = .data[[columna_sexo]])) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey85", linewidth = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey85", linewidth = 0.4) +
    geom_point(size = 2.5, alpha = 0.8) +
    stat_ellipse(show.legend = FALSE, linetype = "solid", linewidth = 0.5) +
    # Centroides con bordes negros
    geom_point(data = centroids, aes(fill = .data[[columna_sexo]]), 
               size = 5.5, shape = 21, color = "black", show.legend = FALSE) +
    # Paleta manual de colores solicitada
    scale_color_manual(values = c("Male" = "darkorange", "Female" = "magenta4")) +
    scale_fill_manual(values = c("Male" = "darkorange", "Female" = "magenta4")) +
    labs(
      x = paste0("PC1 (", var_pc1, "%)"), 
      y = paste0("PC2 (", var_pc2, "%)"),
      subtitle = paste0("PERMANOVA test, R² = ", r2_format, ", p = ", p_format),
      color = "Sexo") +
    ggtitle(title) +
    theme_classic() +
    theme(
      plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
      plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
      axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
      axis.text     = element_text(family = "Avenir Next", size = 9),
      legend.title  = element_text(family = "Avenir Next", face = "bold", size = 10),
      legend.text   = element_text(family = "Avenir Next", size = 9),
      legend.position = "right" # Activada a la derecha para identificar Male/Female
    )
  
  return(pcoa_plot)
}


ancombc2_lfc_table <- function(df_sig) {
  if (is.null(df_sig) || nrow(df_sig) == 0) {
    return(knitr::asis_output("*No statistically significant results*"))}
  
  df <- df_sig %>%
    filter(!is.na(LFC)) %>%
    select(Taxon, Biomarker = Biomarker_Status, LFC, `Q-value` = Q_val) %>%
    arrange(desc(abs(LFC)))
  
  if (nrow(df) == 0) {
    return(knitr::asis_output("*No statistically significant LFC results*"))}
  
  df %>% 
    knitr::kable(digits = 4, booktabs = TRUE, format = "html") %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE,
      position = "center",
      font_size = 11)}


# order = "abs": ordena por |LFC|; order = "LFC": ordena por el valor del LFC (de Female a Male)
# Colores iguales que en la beta-diversidad: Female = magenta4 (LFC < 0), Male = darkorange (LFC > 0)
ancombc2_lfc_graph <- function(df_sig, order = "abs", title = "") {
  if (is.null(df_sig) || nrow(df_sig) == 0) {
    return(ggplot() + theme_void() + labs(subtitle = "No statistically significant results"))}

  df_plot <- df_sig %>%
    filter(!is.na(LFC)) %>%
    mutate(
      direct = ifelse(LFC > 0, "Enriched in Male", "Enriched in Female"),
      Taxon = if (order == "LFC") fct_reorder(Taxon, LFC) else fct_reorder(Taxon, abs(LFC), .desc = FALSE))

  if (nrow(df_plot) == 0) {
    return(ggplot() + theme_void() + labs(subtitle = "No statistically significant results"))}

  ggplot(df_plot, aes(x = Taxon, y = LFC, fill = direct)) +
    geom_bar(stat = "identity", width = 0.65, color = "black", alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
    coord_flip() +
    scale_fill_manual(values = c("Enriched in Female" = "magenta4", "Enriched in Male" = "darkorange")) +
    theme_classic() +
    ggtitle(title) +
    labs(
      x = "Taxon",
      y = "Log Fold Change (LFC)",
      fill = "Direction of change") +
    theme(
      plot.title      = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
      plot.subtitle   = element_text(family = "Avenir Next", face = "italic", size = 9, color = "grey40"),
      axis.title      = element_text(family = "Avenir Next", face = "bold", size = 10),
      axis.text.x     = element_text(family = "Avenir Next", size = 9),
      axis.text.y     = element_text(family = "Avenir Next", face = "italic", size = 9, color = "black"),
      legend.title    = element_text(family = "Avenir Next", face = "bold", size = 9),
      legend.text     = element_text(family = "Avenir Next", size = 8),
      legend.position = "bottom")}