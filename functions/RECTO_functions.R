

#Cytometry----
cytometry_plot <- function(df, cells = "", per = "", title = "", y_lab = "", moment = NULL, add_stats = FALSE){
  df_plot <- df %>%
    filter(Cells == cells)
  if (!is.null(moment)) {
    df_plot <- df_plot %>% 
      filter(moment == !!moment)}
  df_plot <- df_plot %>%
    mutate(
      response = factor(response, levels = c("Non-responders", "Responders")),
      sexo     = factor(sexo, levels = c("Male", "Female"))) %>%
    drop_na(response)
  p <- ggplot(df_plot, aes(x = response, y = .data[[per]])) +
    geom_boxplot(outlier.shape = NA, color = "grey30", size = 0.4) +
    geom_jitter(aes(color = sexo), width = 0.15, size = 3, alpha = 0.7) +
    scale_color_manual(values = c("Male" = "darkorange", "Female" = "magenta4")) +
    labs(title = title, x = "", y = y_lab) +
    theme_classic() +
    theme(
      axis.text.x     = element_text(family = "Avenir Next", size = 14),  
      axis.text.y     = element_text(family = "Avenir Next", size = 15),
      axis.title      = element_text(family = "Avenir Next", size = 15, face = "bold"),
      plot.title      = element_text(family = "Avenir Next", size = 18, face = "bold"), 
      legend.text     = element_text(family = "Avenir Next", size = 13), 
      legend.title    = element_blank())
  if (add_stats) {
    my_comparisons <- list(c("Non-responders", "Responders"))
    p <- p + stat_compare_means(
      comparisons = my_comparisons, 
      method      = "wilcox.test", 
      label       = "p.format", 
      size        = 5, 
      paired      = FALSE)}
  return(p)}


cytometry_response_plot <- function(df, cells = "", x = "", per = "", p_labels = NULL, title = "", y_lab = ""){
  df_plot <- df %>%
    filter(Cells == cells) %>%
    drop_na(response, all_of(per)) %>%
    mutate(response = factor(response, levels = c("Non-responders", "Responders")))
  p <- ggplot(df_plot, aes(x = .data[[x]], y = .data[[per]], fill = response)) +
    geom_boxplot(outlier.shape = NA, color = "grey30", size = 0.4, alpha = 0.5,
                 position = position_dodge(width = 0.8)) +
    geom_point(aes(color = response), size = 2.5, alpha = 0.7,
               position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = 123)) +
    scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
    scale_color_manual(values = c("Responders" = "#147659", "Non-responders" = "#7C1010")) +
    labs(title = title, x = "", y = y_lab) +
    theme_classic() +
    theme(
      axis.text.x     = element_text(family = "Avenir Next", size = 14),
      axis.text.y     = element_text(family = "Avenir Next", size = 15),
      axis.title      = element_text(family = "Avenir Next", size = 15, face = "bold"),
      plot.title      = element_text(family = "Avenir Next", size = 18, face = "bold"),
      legend.text     = element_text(family = "Avenir Next", size = 13, margin = margin(r = 15)),
      legend.title    = element_blank())
  if (!is.null(p_labels)) {
    y_range <- range(df_plot[[per]], na.rm = TRUE)
    p <- p +
      annotate("text",
               x      = p_labels$x_pos,
               y      = y_range[2] + 0.12 * diff(y_range),
               label  = p_labels$label,
               size   = 5,
               family = "Avenir Next") +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))}
  return(p)}


#Tables: highlight significant p-values (p < 0.05) in green
p_color <- function(p, alpha = 0.05, color = "#C7E9C0"){
  p <- suppressWarnings(ifelse(p == "<0.001", 0, as.numeric(p)))
  ifelse(!is.na(p) & p < alpha, color, "transparent")}



#Correlations----

calcular_cor <- function(df, variables_x, variables_y, metodo) {
  
  # Generar todas las combinaciones posibles de pares de variables
  combinaciones <- expand.grid(CIC = variables_x, TILS = variables_y, stringsAsFactors = FALSE)
  
  # Calcular coeficiente y p-valor crudo para cada par
  resultados <- combinaciones %>%
    rowwise() %>%
    mutate(
      # Ejecuta el test estadístico nativo de R para cada par
      test = list(cor.test(df[[CIC]], df[[TILS]], method = metodo, exact = FALSE)),
      # Extrae el coeficiente (r o rho)
      Coeficiente = test$estimate,
      # Extrae el p-valor SIN AJUSTAR
      p_original = test$p.value
    ) %>%
    ungroup() %>%
    select(-test)
  
  # 3. APLICAR AJUSTE FDR DE FORMA GLOBAL SOBRE TODOS LOS TEST REALIZADOS
  resultados <- resultados %>%
    mutate(p_ajustado_FDR = p.adjust(p_original, method = "fdr"))
  
  return(resultados)
}

##Modify matrix-----

aplanar_matriz_rcorr <- function(matriz_rcorr) {
  r <- matriz_rcorr$r
  p <- matriz_rcorr$P

  # Nos quedamos solo con la mitad inferior para evitar duplicar pares (A-B y B-A)
  inferior <- lower.tri(p)
  
  tibble(
    Variable_1  = rownames(p)[row(p)[inferior]],
    Variable_2  = colnames(p)[col(p)[inferior]],
    Coeficiente = r[inferior],
    p_valor     = p[inferior]
  )
}
  
#Microbiota----
## 1.Phylogenetic tree (MAFFT + FastTree)----

tree_no_colors <- function(ps, title = "") {
  
  ps_clean <- subset_samples(ps, !is.na(response))
  ps_clean <- prune_taxa(taxa_sums(ps_clean) > 0, ps_clean)
  
  #Colores fijos para los filos principales (iguales en todos los árboles)
  phylum_colors <- c(
    "Bacillota_A_368345" = "#E66101",
    "Bacillota_I" = "#8C510A",
    "Actinomycetota" = "#DFC27D",
    "Pseudomonadota" = "#F4A582",
    "Bacteroidota" = "#C51B7D",
    "Bacillota_C" = "#808000",
    "Other" = "grey60")
  
  tax_phylum <- data.frame(tax_table(ps_clean)) %>%
    rownames_to_column("label") %>%
    mutate(Phylum_group = ifelse(Phylum %in% names(phylum_colors), Phylum, "Other"))
  
  phylum_list <- split(tax_phylum$label, tax_phylum$Phylum_group)
  tree_phylum <- groupOTU(phy_tree(ps_clean), phylum_list, group_name = "Phylum")
  
  tree <- ggtree(
    tr = tree_phylum, 
    aes(color = Phylum),
    layout = "circular",  
    ladderize = TRUE, 
    branch.length = "none") +
    scale_color_manual(
      values = c(phylum_colors, "0" = "grey30"),
      breaks = names(phylum_colors)) +
    guides(color = guide_legend(override.aes = list(linewidth = 2))) +
    labs(title = title, color = "Phylum") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "bottom")
  return(tree)}

tree_colors_response <- function(ps, title = "") {
  
  ps_clean <- subset_samples(ps, !is.na(response))
  ps_clean <- prune_taxa(taxa_sums(ps_clean) > 0, ps_clean)

  table_plot <- psmelt(ps_clean) %>%
    filter(Abundance > 0) %>%
    group_by(OTU) %>%
    summarise(
      Good = any(response == "Responders", na.rm = TRUE),
      Bad = any(response == "Non-responders", na.rm = TRUE),
      .groups = "drop") %>%
    mutate(Response_group = case_when(
      Good & Bad ~ "Both",
      Good & !Bad ~ "Responders",
      !Good & Bad ~ "Non-responders",
      TRUE ~ NA_character_)) %>%
    filter(!is.na(Response_group)) %>%
    rename(label = OTU)
  
  tree <- ggtree(
    phy_tree(ps_clean), 
    layout = "circular",
    ladderize = TRUE, 
    branch.length = "none") %<+%
    table_plot + 
    geom_tree(size = 0.3, color = "grey40") +
    geom_tippoint(aes(color = Response_group), size = 1.5, alpha = 0.7) +
    scale_color_manual(values = c(
      "Responders" = "#1b9e77",
      "Non-responders" = "#A51515",
      "Both" = "#3182BD")) +
    ggtitle(title) +
    labs(color = "Response")+
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "bottom")
  
  return(tree)}

tree_colors_moment <- function(ps, response_group, title = "") {
  
  samples_group <- data.frame(sample_data(ps))$response %in% response_group
  ps_clean <- prune_samples(samples_group, ps)
  ps_clean <- prune_taxa(taxa_sums(ps_clean) > 0, ps_clean)
  
  table_plot <- psmelt(ps_clean) %>%
    filter(Abundance > 0) %>%
    group_by(OTU) %>%
    summarise(
      Basal = any(moment == "basal", na.rm = TRUE),
      Pre_surgery = any(moment == "pre_surgery", na.rm = TRUE),
      .groups = "drop") %>%
    mutate(Moment_group = case_when(
      Basal & Pre_surgery ~ "Both",
      Basal & !Pre_surgery ~ "Basal only",
      !Basal & Pre_surgery ~ "Post-NAT only",
      TRUE ~ NA_character_)) %>%
    filter(!is.na(Moment_group)) %>%
    rename(label = OTU)
  
  tree <- ggtree(
    phy_tree(ps_clean), 
    layout = "circular",
    ladderize = TRUE, 
    branch.length = "none") %<+%
    table_plot + 
    geom_tree(size = 0.3, color = "grey40") +
    geom_tippoint(aes(color = Moment_group), size = 1.5, alpha = 0.7) +
    scale_color_manual(values = c(
      "Basal only" = "#E6A817",
      "Post-NAT only" = "#7B3294",
      "Both" = "#3182BD")) +
    ggtitle(title) +
    labs(color = "Moment")+
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "bottom")
  
  return(tree)}

tree_prevalence <- function(ps, title = "") {
  
  ps_clean <- subset_samples(ps, !is.na(response))
  ps_clean <- prune_taxa(taxa_sums(ps_clean) > 0, ps_clean)
  
  table_prev <- psmelt(ps_clean) %>%
    group_by(OTU) %>%
    summarise(
      Prev_good = 100 * mean(Abundance[response == "Responders"] > 0),
      Prev_bad = 100 * mean(Abundance[response == "Non-responders"] > 0),
      .groups = "drop") %>%
    mutate(Prev_diff = Prev_good - Prev_bad) %>%
    column_to_rownames("OTU") %>%
    select(Prev_diff)
  
  tree <- ggtree(
    phy_tree(ps_clean), 
    layout = "circular",
    ladderize = TRUE, 
    branch.length = "none",
    color = "grey40",
    size = 0.3)
  
  tree <- gheatmap(tree, table_prev, offset = 0.2, width = 0.15, colnames = FALSE, color = NA) +
    scale_fill_gradient2(
      low = "#A51515", mid = "white", high = "#1b9e77", midpoint = 0, limits = c(-50, 50), oob = scales::squish,
      name = "Prevalence difference\n(% Responders - % Non-responders)") +
    xlim(NA, max(tree$data$x) * 1.75) +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  return(tree)}

tree_biomarkers <- function(ps, ancom_df, rank = "Species", title = "", min_sep = 7) {
  
  tax_sig <- data.frame(tax_table(ps)) %>%
    rownames_to_column("label") %>%
    select(label, Taxon = all_of(rank)) %>%
    inner_join(ancom_df %>% select(Taxon, Biomarker_Status), by = "Taxon") %>%
    mutate(Enrichment = sub("Enriched in ", "", Biomarker_Status)) %>%
    #Nombres limpios (sin sufijos GTDB/GG2) solo para las etiquetas, como en ancombc2_box_plot
    mutate(
      Taxon_Label = Taxon %>%
        str_remove_all("\\s*\\([^\\)]+\\)") %>%
        str_remove_all("_[A-Z]{1,2}(_[0-9]+)?(?=\\s|$)") %>%
        str_squish(),
      Taxon_Label = ifelse(duplicated(Taxon_Label) | duplicated(Taxon_Label, fromLast = TRUE), Taxon, Taxon_Label))
  
  tree <- tree_no_colors(ps, title = title) %<+%
    tax_sig
  
  #Posición de las etiquetas: se reparten alrededor del círculo con una separación mínima (min_sep, en grados)
  n_tips <- sum(tree$data$isTip)
  x_max <- max(tree$data$x)
  sep <- min_sep * n_tips / 360
  
  labels_sig <- tree$data %>%
    filter(isTip, !is.na(Enrichment)) %>%
    select(x, y, Taxon, Taxon_Label) %>%
    arrange(y) %>%
    mutate(y_label = y)
  
  #Separa las etiquetas demasiado próximas y las mantiene entre los límites del círculo (sin cruzar 0/360 grados)
  for (k in 1:100) {
    for (j in seq_len(nrow(labels_sig))[-1]) {
      d <- labels_sig$y_label[j] - labels_sig$y_label[j - 1]
      if (d < sep) {
        labels_sig$y_label[j - 1] <- labels_sig$y_label[j - 1] - (sep - d) / 2
        labels_sig$y_label[j] <- labels_sig$y_label[j] + (sep - d) / 2}}
    labels_sig$y_label <- pmin(pmax(labels_sig$y_label, 1 + sep / 2), n_tips - sep / 2)}
  
  labels_sig <- labels_sig %>%
    mutate(
      angle_label = (360 * (y_label - 1) / n_tips),
      flip = angle_label > 90 & angle_label < 270,
      angle_text = ifelse(flip, angle_label + 180, angle_label),
      hjust = ifelse(flip, 1, 0))
  
  #Líneas guía de cada punto a su etiqueta (como trazos de varios puntos para que se curven bien en el círculo)
  leader_lines <- labels_sig %>%
    select(Taxon, x, y, y_label) %>%
    crossing(t = seq(0, 1, length.out = 20)) %>%
    mutate(x_path = (x + 0.3) + t * (x_max * 1.12 - (x + 0.3)),
           y_path = y + t * (y_label - y))
  
  tree <- tree +
    geom_path(data = leader_lines, aes(x = x_path, y = y_path, group = Taxon),
              inherit.aes = FALSE, color = "grey50", linewidth = 0.2) +
    geom_text(data = labels_sig, aes(x = x_max * 1.14, y = y_label, label = Taxon_Label, angle = angle_text, hjust = hjust),
              inherit.aes = FALSE, size = 2.3, fontface = "italic") +
    geom_tippoint(aes(fill = Enrichment, subset = !is.na(Enrichment)), shape = 21, color = "white", stroke = 0.2, size = 2.5) +
    scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515"), name = "ANCOM-BC2") +
    xlim(NA, x_max * 1.65)
  
  return(tree)}

filogenetic_diversity_faith_R <- function(ps, type = NULL, adjust = NULL, adjust_method = "rq", adjust_batch = NULL, title = "") {
  otu_table_ps <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) {
    otu_table_ps <- t(otu_table_ps)}
  
  metadata_ps <- data.frame(sample_data(ps))
  phylogenetic_tree <- phy_tree(ps)
  
  faith <- picante::pd(
    samp = otu_table_ps,
    tree = phylogenetic_tree,
    include.root = TRUE)
  
  faith_metadata <- faith %>%
    rownames_to_column("sample") %>%
    select(sample, Faith_PD = PD) %>%
    left_join(
      metadata_ps %>% 
        rownames_to_column("sample"),
      by = "sample") %>%
    drop_na(response) %>%
    mutate(moment = factor(moment, levels = c("basal", "pre_surgery")))
  
  if(is.null(type)){
    faith_test <- wilcox.test(Faith_PD ~ response, data = faith_metadata)
    faith_test_p_val <- round(faith_test$p.value, 3)
    faith_subtitle <- paste0("Wilcoxon test, p = ", faith_test_p_val)

    if(!is.null(adjust)){
      if(adjust_method == "stratified"){
        set.seed(123)
        faith_strat_p_val <- coin::pvalue(coin::wilcox_test(as.formula(paste("Faith_PD ~ response |", adjust)),
                                                            data = faith_metadata %>%
                                                              drop_na(all_of(adjust)) %>%
                                                              mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                     across(all_of(adjust), factor)),
                                                            distribution = coin::approximate(nresample = 10000))) %>%
          as.numeric() %>%
          round(3)
        faith_subtitle <- paste0(faith_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), ", p = ", faith_strat_p_val)
        if(!is.null(adjust_batch)){
          #Los estratos (adjust x adjust_batch) con un solo grupo de respuesta no aportan a la comparación y se quitan
          set.seed(123)
          faith_strat_batch_p_val <- coin::pvalue(coin::wilcox_test(Faith_PD ~ response | Strata,
                                                                  data = faith_metadata %>%
                                                                    drop_na(all_of(c(adjust, adjust_batch))) %>%
                                                                    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                           Strata = interaction(factor(.data[[adjust]]), factor(.data[[adjust_batch]]), drop = TRUE)) %>%
                                                                    group_by(Strata) %>%
                                                                    filter(n_distinct(response) == 2) %>%
                                                                    ungroup() %>%
                                                                    mutate(Strata = droplevels(Strata)),
                                                                  distribution = coin::approximate(nresample = 10000))) %>%
            as.numeric() %>%
            round(3)
          faith_subtitle <- paste0(faith_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), " + ", tolower(adjust_batch), ", p = ", faith_strat_batch_p_val)}}
      else {
        set.seed(123)
        faith_rq <- rq(as.formula(paste("Faith_PD ~ response +", adjust)),
                       data = faith_metadata %>%
                         drop_na(all_of(adjust)) %>%
                         mutate(response = factor(response, levels = c("Non-responders", "Responders"))),
                       tau = 0.5)
        faith_rq_p_val <- tidy(faith_rq, se.type = "boot", R = 1000) %>%
          filter(term == "responseResponders") %>%
          pull(p.value) %>%
          round(3)
        faith_subtitle <- paste0(faith_subtitle, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", faith_rq_p_val)}}

    faith_boxplot <- ggplot(faith_metadata, aes(x = response, y = Faith_PD, fill = response)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") + 
      geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
      scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      ggtitle(title) +
      labs(
        x = "Treatment Response", 
        y = "Phylogenetic Diversity (PD)",
        subtitle = faith_subtitle) +
      theme_classic() +
      theme(
        plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
        plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
        axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
        axis.text     = element_text(family = "Avenir Next", size = 9),
        legend.position = "none")}
  
  if(!is.null(type) && type == "paired"){
    
    df_paired <- faith_metadata %>% 
      group_by(patient_id) %>%
      filter(n_distinct(moment) == 2) %>%
      ungroup() %>%
      arrange(patient_id, moment)
    
    calc_paired_p <- function(df_sub) {
      
      wide_df <- df_sub %>%
        select(patient_id, moment, Faith_PD) %>%
        pivot_wider(names_from = moment, values_from = Faith_PD) %>%
        drop_na(basal, pre_surgery)
      
      p_val <- wilcox.test(wide_df$basal, wide_df$pre_surgery, paired = TRUE)$p.value
      return(round(p_val, 3))}
    
    p_val_bad  <- calc_paired_p(df_paired %>% filter(response == "Non-responders"))
    p_val_good <- calc_paired_p(df_paired %>% filter(response == "Responders"))
    
    p_labels <- data.frame(
      response = c("Non-responders", "Responders"),
      label = c(paste0("Paired Wilcoxon, p = ", p_val_bad), paste0("Paired Wilcoxon, p = ", p_val_good)))

    max_y <- max(df_paired$Faith_PD, na.rm = TRUE) * 1.08
    
    faith_boxplot <- ggplot(df_paired, aes(x = moment, y = Faith_PD, group = patient_id)) +
      geom_line(color = "grey75", linewidth = 0.4, alpha = 0.6) +
      geom_boxplot(aes(group = moment), outlier.shape = NA, fill = "whitesmoke", alpha = 0.5, width = 0.3, color = "grey40") +
      geom_point(aes(color = response), size = 2, alpha = 0.8) +
      scale_color_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      ggtitle(title) +
      labs(
        x = "Timeline", 
        y = "Phylogenetic Diversity (PD)", 
        color = "Response") +
      facet_wrap(~response, ncol = 2) +
      geom_text(data = p_labels, aes(x = 1.5, y = max_y, label = label),
                inherit.aes = FALSE, size = 3.5, fontface = "italic", hjust = 0.5) +
      theme_classic() +
      theme(
        plot.title   = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 9, hjust = 0.5, color = "grey30"),
        axis.title   = element_text(family = "Avenir Next", face = "bold", size = 10),
        legend.title = element_text(family = "Avenir Next", face = "bold", size = 9),
        legend.text  = element_text(family = "Avenir Next", size = 8),
        legend.position = "bottom",
        strip.text    = element_text(family = "Avenir Next", face = "bold", size = 11),
        strip.background = element_rect(fill = "whitesmoke", color = "grey80"))}
  return(faith_boxplot)}

filogenetic_diversity_unifrac_matrix_R <- function(ps, method = "") {
  metadata_selected <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample") %>%
    drop_na(response)
  ps_clean <- prune_samples(metadata_selected$sample, ps)
  unifrac_matrix_R <- distance(ps_clean, method = method)
  pcoa_R <- pcoa(unifrac_matrix_R)
  var_explained <- round(100 * (pcoa_R$values$Relative_eig[1:2]), 2)
  
  unifrac_R_output <- list(
    matrix= unifrac_matrix_R,
    pcoa = list(
      data = list(
        Vectors = data.frame(pcoa_R$vectors) %>%
          rownames_to_column("SampleID") %>%
          rename(PC1 = Axis.1, PC2 = Axis.2),
        Eigvals = pcoa_R$values$Relative_eig,
        Prop_Explained = var_explained)))
  return(unifrac_R_output)}

plot_pcoa <- function(beta_diversity_matrix, ps, type = NULL, adjust = NULL, adjust_batch = NULL, title = ""){
  
  distance_matrix <- beta_diversity_matrix$matrix
  pcoa_obj <- beta_diversity_matrix$pcoa
  metadata <- data.frame(sample_data(ps))
  
  df <- tibble(
    sample = rownames(as.matrix(distance_matrix))) %>%
    left_join(
      metadata %>% rownames_to_column("sample"),
      by = "sample") %>%
    drop_na(response) %>%
    column_to_rownames("sample")
  
  samples <- rownames(df)
  df_clean <- as.dist(as.matrix(distance_matrix)[samples, samples])
  pcoa_coordinates <- pcoa_obj$data$Vectors
  pcoa_values <- pcoa_obj$data$Eigvals
  
  pos_eig <- pcoa_values[pcoa_values > 0]
  var_pc1 <- round((pcoa_values[1] / sum(pos_eig)) * 100, 1)
  var_pc2 <- round((pcoa_values[2] / sum(pos_eig)) * 100, 1)
  
  pcoa_plot_data <- pcoa_coordinates %>%
    select(sample = SampleID, PC1, PC2) %>%
    left_join(df %>% rownames_to_column("sample"), by = "sample")
  
  if(is.null(type)){
    set.seed(123)
    p_val <- adonis2(df_clean ~ response, data = df)

    p_format <- round(p_val[1, "Pr(>F)"], 3)
    r2_format <- round(p_val[1, "R2"], 3)
    pcoa_subtitle <- paste0("PERMANOVA test, R² = ", r2_format, ", p = ", p_format)

    if(!is.null(adjust)){
      df_adj <- df %>% drop_na(all_of(adjust))
      df_clean_adj <- as.dist(as.matrix(distance_matrix)[rownames(df_adj), rownames(df_adj)])
      set.seed(123)
      p_val_adj <- adonis2(as.formula(paste("df_clean_adj ~", adjust, "+ response")), data = df_adj, by = "margin")
      p_format_adj <- round(p_val_adj["response", "Pr(>F)"], 3)
      r2_format_adj <- round(p_val_adj["response", "R2"], 3)
      pcoa_subtitle <- paste0(pcoa_subtitle, "\nPERMANOVA adj. by ", tolower(adjust), ", R² = ", r2_format_adj, ", p = ", p_format_adj)

      if(!is.null(adjust_batch)){
        df_adj_batch <- df %>%
          drop_na(all_of(c(adjust, adjust_batch))) %>%
          mutate(across(all_of(adjust_batch), factor))
        df_clean_adj_batch <- as.dist(as.matrix(distance_matrix)[rownames(df_adj_batch), rownames(df_adj_batch)])
        set.seed(123)
        p_val_adj_batch <- adonis2(as.formula(paste("df_clean_adj_batch ~", adjust, "+", adjust_batch, "+ response")), data = df_adj_batch, by = "margin")
        p_format_adj_batch <- round(p_val_adj_batch["response", "Pr(>F)"], 3)
        r2_format_adj_batch <- round(p_val_adj_batch["response", "R2"], 3)
        pcoa_subtitle <- paste0(pcoa_subtitle, "\nPERMANOVA adj. by ", tolower(adjust), " + ", tolower(adjust_batch), ", R² = ", r2_format_adj_batch, ", p = ", p_format_adj_batch)}}

    centroids <- pcoa_plot_data %>%
      group_by(response) %>%
      summarize(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")
    
    pcoa_plot <- ggplot(pcoa_plot_data, aes(x = PC1, y = PC2, color = response)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey85", linewidth = 0.4) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey85", linewidth = 0.4) +
      geom_point(size = 2.5, alpha = 0.8) +
      stat_ellipse(show.legend = FALSE, linetype = "solid", linewidth = 0.5)+
      geom_point(data = centroids, aes(fill = response), size = 5.5, shape = 21, color = "black", show.legend = FALSE) +
      scale_color_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      scale_fill_manual(values = c("Responders" = "#147659", "Non-responders" = "#7C1010")) +
      labs(
        x = paste0("PC1 (", var_pc1, "%)"), 
        y = paste0("PC2 (", var_pc2, "%)"),
        subtitle = pcoa_subtitle,
        color = "Response") +
      ggtitle(title) +
      theme_classic() +
      theme(
        plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
        plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
        axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
        axis.text     = element_text(family = "Avenir Next", size = 9),
        legend.position = "none")}
  
  if(!is.null(type) && type == "paired"){
    
    p_val_paired <- vegan::adonis2(df_clean ~ moment, data = df, strata = df$patient_id)
    p_format_paired <- round(p_val_paired[1, "Pr(>F)"], 3)
    
    centroids_paired <- pcoa_plot_data %>%
      group_by(moment) %>%
      summarize(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")
    
    pcoa_plot <- ggplot(pcoa_plot_data, aes(x = PC1, y = PC2, group = patient_id, color = response)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey85", linewidth = 0.4) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey85", linewidth = 0.4) +
      geom_line(color = "grey75", linewidth = 0.4, alpha = 0.5) +
      geom_point(aes(shape = moment), size = 2.5, alpha = 0.8) +
      stat_ellipse(aes(group = moment), show.legend = FALSE, linetype = "solid", linewidth = 0.5, color = "grey50") +
      geom_point(data = centroids_paired, aes(x = PC1, y = PC2, shape = moment), 
                 size = 4, color = "black", inherit.aes = FALSE, show.legend = FALSE) +
      scale_color_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      scale_fill_manual(values = c("Responders" = "#147659", "Non-responders" = "#7C1010"), guide = "none") +
      labs(
        x = paste0("PC1 (", var_pc1, "%)"), 
        y = paste0("PC2 (", var_pc2, "%)"), 
        subtitle = paste0("Paired PERMANOVA, p = ", p_format_paired),
        color = "Response", 
        shape = "Timeline") +
      ggtitle(title) +
      theme_classic() +
      theme(
        plot.title   = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
        axis.title   = element_text(family = "Avenir Next", face = "bold", size = 10),
        legend.title = element_text(family = "Avenir Next", face = "bold", size = 9),
        legend.text  = element_text(family = "Avenir Next", size = 8),
        legend.position = "bottom")}
  
  return(pcoa_plot)}

#PCoA de todas las muestras (basales y post-NAT) coloreadas por batch y con la forma según el momento
#PERMANOVA ~ moment + batch (margin), permutando dentro de cada paciente (las muestras del mismo paciente no son independientes)
#batch_var: "Batch" (5 batches) o "Batch_group" (Batch 1 vs Batches 2-5)
plot_pcoa_batch <- function(beta_diversity_matrix, ps, batch_var = "Batch", title = ""){

  distance_matrix <- beta_diversity_matrix$matrix
  pcoa_obj <- beta_diversity_matrix$pcoa
  metadata <- data.frame(sample_data(ps))

  df <- tibble(
    sample = labels(distance_matrix)) %>%
    left_join(
      metadata %>% rownames_to_column("sample"),
      by = "sample") %>%
    drop_na(moment, all_of(batch_var)) %>%
    mutate(Batch = factor(.data[[batch_var]]),
           moment = factor(moment, levels = c("basal", "pre_surgery"), labels = c("Basal", "Post-NAT"))) %>%
    column_to_rownames("sample")

  df_clean <- as.dist(as.matrix(distance_matrix)[rownames(df), rownames(df)])
  pcoa_values <- pcoa_obj$data$Eigvals

  pos_eig <- pcoa_values[pcoa_values > 0]
  var_pc1 <- round((pcoa_values[1] / sum(pos_eig)) * 100, 1)
  var_pc2 <- round((pcoa_values[2] / sum(pos_eig)) * 100, 1)

  pcoa_plot_data <- pcoa_obj$data$Vectors %>%
    select(sample = SampleID, PC1, PC2) %>%
    inner_join(df %>% rownames_to_column("sample"), by = "sample")

  set.seed(123)
  p_val <- adonis2(df_clean ~ moment + Batch, data = df, by = "margin",
                   permutations = permute::how(blocks = factor(df$patient_id), nperm = 999))
  p_format <- round(p_val["Batch", "Pr(>F)"], 3)
  r2_format <- round(p_val["Batch", "R2"], 3)
  pcoa_subtitle <- paste0("PERMANOVA batch adj. by moment, R² = ", r2_format, ", p = ", p_format)

  centroids <- pcoa_plot_data %>%
    group_by(Batch) %>%
    summarize(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

  pcoa_plot <- ggplot(pcoa_plot_data, aes(x = PC1, y = PC2, color = Batch)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey85", linewidth = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey85", linewidth = 0.4) +
    geom_point(aes(shape = moment), size = 2.5, alpha = 0.8) +
    stat_ellipse(show.legend = FALSE, linetype = "solid", linewidth = 0.5) +
    geom_point(data = centroids, aes(fill = Batch), size = 5.5, shape = 21, color = "black", show.legend = FALSE) +
    scale_color_manual(values = c("1" = "#1F78B4", "2" = "#FF7F00", "3" = "#6A3D9A", "4" = "#B15928", "5" = "#E7298A",
                                  "Batch 1" = "#1F78B4", "Batches 2-5" = "#B15928")) +
    scale_fill_manual(values = c("1" = "#1F78B4", "2" = "#FF7F00", "3" = "#6A3D9A", "4" = "#B15928", "5" = "#E7298A",
                                 "Batch 1" = "#1F78B4", "Batches 2-5" = "#B15928")) +
    scale_shape_manual(values = c("Basal" = 16, "Post-NAT" = 17)) +
    labs(
      x = paste0("PC1 (", var_pc1, "%)"),
      y = paste0("PC2 (", var_pc2, "%)"),
      subtitle = pcoa_subtitle,
      color = "Batch",
      shape = "Timeline") +
    ggtitle(title) +
    theme_classic() +
    theme(
      plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
      plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
      axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
      axis.text     = element_text(family = "Avenir Next", size = 9),
      legend.title  = element_text(family = "Avenir Next", face = "bold", size = 9),
      legend.text   = element_text(family = "Avenir Next", size = 8),
      legend.position = "bottom")

  return(pcoa_plot)}


plot_paired_distance <- function(beta_diversity_matrix, ps, adjust = NULL, title = ""){
  
  distance_matrix <- as.matrix(beta_diversity_matrix$matrix)
  metadata <- data.frame(sample_data(ps))
  
  df <- tibble(
    sample = rownames(distance_matrix)) %>%
    left_join(
      metadata %>% rownames_to_column("sample"),
      by = "sample") %>%
    drop_na(response) %>%
    column_to_rownames("sample")
  
  samples <- rownames(df)
  df_clean <- as.dist(distance_matrix[samples, samples])
  
  set.seed(123)
  p_val_paired <- adonis2(df_clean ~ moment, data = df, strata = df$patient_id)
  p_format_paired <- round(p_val_paired[1, "Pr(>F)"], 3)
  
  df_distance <- df %>%
    rownames_to_column("sample") %>%
    group_by(patient_id) %>%
    filter(n_distinct(moment) == 2) %>%
    summarize(
      distance = distance_matrix[sample[moment == "basal"], sample[moment == "pre_surgery"]],
      response = dplyr::first(response),
      across(any_of(adjust), dplyr::first),
      .groups = "drop") %>%
    mutate(response = factor(response, levels = c("Non-responders", "Responders")))
  
  p_val <- round(wilcox.test(distance ~ response, data = df_distance)$p.value, 3)
  distance_subtitle <- paste0("Paired PERMANOVA (basal vs post-NAT), p = ", p_format_paired,
                              "\nWilcoxon test, p = ", p_val)
  
  if(!is.null(adjust)){
    set.seed(123)
    distance_rq <- rq(as.formula(paste("distance ~ response +", adjust)),
                      data = df_distance %>% drop_na(all_of(adjust)),
                      tau = 0.5)
    distance_rq_p_val <- tidy(distance_rq, se.type = "boot", R = 1000) %>%
      filter(term == "responseResponders") %>%
      pull(p.value) %>%
      round(3)
    distance_subtitle <- paste0(distance_subtitle, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", distance_rq_p_val)}
  
  distance_boxplot <- ggplot(df_distance, aes(x = response, y = distance, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") + 
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
    scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515"), guide = "none") +
    ggtitle(title) +
    labs(
      x = "Treatment Response", 
      y = "Within-patient distance (basal vs post-NAT)", 
      subtitle = distance_subtitle) +
    theme_classic() +
    theme(
      plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
      plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
      axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
      axis.text     = element_text(family = "Avenir Next", size = 9),
      legend.position = "none")
  
  return(distance_boxplot)}


## 3.Core diversity metrics----

## a)Alpha-diversity----

alpha_diversity_observed_features_R <- function(ps, type = NULL, adjust = NULL, adjust_method = "rq", adjust_batch = NULL, title = "") {
  df <- estimate_richness(ps, measures = "Observed") %>%
    rownames_to_column("sample") %>%
    left_join(data.frame(sample_data(ps)) %>% rownames_to_column("sample"), by = "sample") %>%
    drop_na(response) %>%
    mutate(moment = factor(moment, levels = c("basal", "pre_surgery")))
  if(is.null(type)){
    p_val <- round(wilcox.test(Observed ~ response, data = df)$p.value, 3)
    alpha_subtitle <- paste0("Wilcoxon test, p = ", p_val)
    
    if(!is.null(adjust)){
      if(adjust_method == "stratified"){
        set.seed(123)
        alpha_strat_p_val <- coin::pvalue(coin::wilcox_test(as.formula(paste("Observed ~ response |", adjust)),
                                                            data = df %>%
                                                              drop_na(all_of(adjust)) %>%
                                                              mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                     across(all_of(adjust), factor)),
                                                            distribution = coin::approximate(nresample = 10000))) %>%
          as.numeric() %>%
          round(3)
        alpha_subtitle <- paste0(alpha_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), ", p = ", alpha_strat_p_val)
        if(!is.null(adjust_batch)){
          #Los estratos (adjust x adjust_batch) con un solo grupo de respuesta no aportan a la comparación y se quitan
          set.seed(123)
          alpha_strat_batch_p_val <- coin::pvalue(coin::wilcox_test(Observed ~ response | Strata,
                                                                  data = df %>%
                                                                    drop_na(all_of(c(adjust, adjust_batch))) %>%
                                                                    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                           Strata = interaction(factor(.data[[adjust]]), factor(.data[[adjust_batch]]), drop = TRUE)) %>%
                                                                    group_by(Strata) %>%
                                                                    filter(n_distinct(response) == 2) %>%
                                                                    ungroup() %>%
                                                                    mutate(Strata = droplevels(Strata)),
                                                                  distribution = coin::approximate(nresample = 10000))) %>%
            as.numeric() %>%
            round(3)
          alpha_subtitle <- paste0(alpha_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), " + ", tolower(adjust_batch), ", p = ", alpha_strat_batch_p_val)}}
      else {
        set.seed(123)
        alpha_rq <- rq(as.formula(paste("Observed ~ response +", adjust)),
                       data = df %>% 
                         drop_na(all_of(adjust)) %>% 
                         mutate(response = factor(response, levels = c("Non-responders", "Responders"))),
                       tau = 0.5)
        alpha_rq_p_val <- tidy(alpha_rq, se.type = "boot", R = 1000) %>%
          filter(term == "responseResponders") %>%
          pull(p.value) %>%
          round(3)
        alpha_subtitle <- paste0(alpha_subtitle, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", alpha_rq_p_val)}}
    
    plot <- ggplot(df,aes (x = response, y = Observed, fill = response)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
      geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
      scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      labs(x = "Treatment Response", y = "Observed Richness", subtitle = alpha_subtitle) +
      ggtitle(title) +
      theme_classic() +
      theme(plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
            plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
            axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
            axis.text     = element_text(family = "Avenir Next", size = 9),
            legend.position = "none")}
  if(!is.null(type) && type == "paired"){
    df_paired <- df %>%
      distinct(patient_id, moment, .keep_all = TRUE) %>%
      group_by(patient_id) %>%
      filter(n_distinct(moment) == 2) %>%
      ungroup() %>%
      arrange(patient_id, moment)
    
    calc_paired_p <- function(df_sub) {
      
      wide_df <- df_sub %>%
        select(patient_id, moment, Observed) %>%
        pivot_wider(names_from = moment, values_from = Observed) %>%
        drop_na(basal, pre_surgery)
      
      p_val <- wilcox.test(wide_df$basal, wide_df$pre_surgery, paired = TRUE)$p.value
      return(round(p_val, 3))}
    
    p_val_bad  <- calc_paired_p(df_paired %>% filter(response == "Non-responders"))
    p_val_good <- calc_paired_p(df_paired %>% filter(response == "Responders"))
    
    p_labels <- data.frame(
      response = c("Non-responders", "Responders"),
      label = c(paste0("Paired Wilcoxon, p = ", p_val_bad), paste0("Paired Wilcoxon, p = ", p_val_good)))
    
    max_y <- max(df_paired$Observed, na.rm = TRUE) * 1.08
    
    plot <- ggplot(df_paired, aes(x = moment, y = Observed, group = patient_id)) +
      geom_line(color = "grey75", linewidth = 0.4, alpha = 0.6) +
      geom_boxplot(aes(group = moment), outlier.shape = NA, fill = "whitesmoke", alpha = 0.5, width = 0.3, color = "grey40") +
      geom_point(aes(color = response), size = 2, alpha = 0.8) +
      scale_color_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      ggtitle(title) +
      labs(
        x = "Timeline", 
        y = "Observed Richness", 
        color = "Response") +
      facet_wrap(~response, ncol = 2) +
      geom_text(data = p_labels, aes(x = 1.5, y = max_y, label = label),
                inherit.aes = FALSE, size = 3.5, fontface = "italic", hjust = 0.5) +
      theme_classic() +
      theme(
        plot.title   = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
        axis.title   = element_text(family = "Avenir Next", face = "bold", size = 10),
        legend.title = element_text(family = "Avenir Next", face = "bold", size = 9),
        legend.text  = element_text(family = "Avenir Next", size = 8),
        legend.position = "bottom",
        strip.text    = element_text(family = "Avenir Next", face = "bold", size = 11),
        strip.background = element_rect(fill = "whitesmoke", color = "grey80"))}
  return(plot)}
  
  
alpha_diversity_observed_features_QIIME2 <- function(qza_path, ps, type = NULL, title = "") {
  qza_obj <- read_qza(qza_path)$data
  if("SampleID" %in% colnames(qza_obj)) {
    df_qza <- qza_obj %>% rename(sample = SampleID, observed_features = 2)} 
  else {
    df_qza <- qza_obj %>% rownames_to_column("sample") %>% rename(observed_features = 2)}
  df_metadata <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample")
  df <- df_qza %>%
    left_join(df_metadata, by = "sample") %>%
    drop_na(response)
  p_val <- round(wilcox.test(observed_features ~ response, data = df)$p.value, 3)
  plot <- ggplot(df,aes (x = response, y = observed_features, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
    scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
    labs(x = "Treatment Response", y = "Observed Richness", subtitle = paste0("Wilcoxon test, p = ", p_val)) +
    ggtitle(title) +
    theme_classic() +
    theme(plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
          plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
          axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
          axis.text     = element_text(family = "Avenir Next", size = 9),
          legend.position = "none")
  return(plot)}


alpha_diversity_chao1_R <- function(ps, type = NULL, adjust = NULL, adjust_method = "rq", adjust_batch = NULL, title = "") {
  
  df <- estimate_richness(ps, measures = "Chao1") %>%
    rownames_to_column("sample") %>%
    left_join(data.frame(sample_data(ps)) %>% rownames_to_column("sample"), by = "sample") %>%
    drop_na(response) %>%
    mutate(moment = factor(moment, levels = c("basal", "pre_surgery")))
  
  if(is.null(type)){
    p_val <- round(wilcox.test(Chao1 ~ response, data = df)$p.value, 3)
    alpha_subtitle <- paste0("Wilcoxon test, p = ", p_val)
    
    if(!is.null(adjust)){
      if(adjust_method == "stratified"){
        set.seed(123)
        alpha_strat_p_val <- coin::pvalue(coin::wilcox_test(as.formula(paste("Chao1 ~ response |", adjust)),
                                                            data = df %>%
                                                              drop_na(all_of(adjust)) %>%
                                                              mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                     across(all_of(adjust), factor)),
                                                            distribution = coin::approximate(nresample = 10000))) %>%
          as.numeric() %>%
          round(3)
        alpha_subtitle <- paste0(alpha_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), ", p = ", alpha_strat_p_val)
        if(!is.null(adjust_batch)){
          #Los estratos (adjust x adjust_batch) con un solo grupo de respuesta no aportan a la comparación y se quitan
          set.seed(123)
          alpha_strat_batch_p_val <- coin::pvalue(coin::wilcox_test(Chao1 ~ response | Strata,
                                                                  data = df %>%
                                                                    drop_na(all_of(c(adjust, adjust_batch))) %>%
                                                                    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                           Strata = interaction(factor(.data[[adjust]]), factor(.data[[adjust_batch]]), drop = TRUE)) %>%
                                                                    group_by(Strata) %>%
                                                                    filter(n_distinct(response) == 2) %>%
                                                                    ungroup() %>%
                                                                    mutate(Strata = droplevels(Strata)),
                                                                  distribution = coin::approximate(nresample = 10000))) %>%
            as.numeric() %>%
            round(3)
          alpha_subtitle <- paste0(alpha_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), " + ", tolower(adjust_batch), ", p = ", alpha_strat_batch_p_val)}}
      else {
        set.seed(123)
        alpha_rq <- rq(as.formula(paste("Chao1 ~ response +", adjust)),
                       data = df %>% 
                         drop_na(all_of(adjust)) %>% 
                         mutate(response = factor(response, levels = c("Non-responders", "Responders"))),
                       tau = 0.5)
        alpha_rq_p_val <- tidy(alpha_rq, se.type = "boot", R = 1000) %>%
          filter(term == "responseResponders") %>%
          pull(p.value) %>%
          round(3)
        alpha_subtitle <- paste0(alpha_subtitle, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", alpha_rq_p_val)}}
    
    
    plot <- ggplot(df, aes(x = response, y = Chao1, fill = response)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
      geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
      scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      labs(x = "Treatment Response", y = "Chao1 Estimator", subtitle = alpha_subtitle) +
      ggtitle(title) +
      theme_classic() +
      theme(plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
            plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
            axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
            axis.text     = element_text(family = "Avenir Next", size = 9),
            legend.position = "none")}
  
  if(!is.null(type) && type == "paired"){
    df_paired <- df %>%
      distinct(patient_id, moment, .keep_all = TRUE) %>%
      group_by(patient_id) %>%
      filter(n_distinct(moment) == 2) %>%
      ungroup() %>%
      arrange(patient_id, moment)
    
    calc_paired_p <- function(df_sub) {
      
      wide_df <- df_sub %>%
        select(patient_id, moment, Chao1) %>%
        pivot_wider(names_from = moment, values_from = Chao1) %>%
        drop_na(basal, pre_surgery)
      
      p_val <- wilcox.test(wide_df$basal, wide_df$pre_surgery, paired = TRUE)$p.value
      return(round(p_val, 3))}
    
    p_val_bad  <- calc_paired_p(df_paired %>% filter(response == "Non-responders"))
    p_val_good <- calc_paired_p(df_paired %>% filter(response == "Responders"))
    
    p_labels <- data.frame(
      response = c("Non-responders", "Responders"),
      label = c(paste0("Paired Wilcoxon, p = ", p_val_bad), paste0("Paired Wilcoxon, p = ", p_val_good)))
    
    max_y <- max(df_paired$Chao1, na.rm = TRUE) * 1.08
    
    plot <- ggplot(df_paired, aes(x = moment, y = Chao1, group = patient_id)) +
      geom_line(color = "grey75", linewidth = 0.4, alpha = 0.6) +
      geom_boxplot(aes(group = moment), outlier.shape = NA, fill = "whitesmoke", alpha = 0.5, width = 0.3, color = "grey40") +
      geom_point(aes(color = response), size = 2, alpha = 0.8) +
      scale_color_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      ggtitle(title) +
      labs(
        x = "Timeline", 
        y = "Chao1 Estimator", 
        color = "Response") +
      facet_wrap(~response, ncol = 2) +
      geom_text(data = p_labels, aes(x = 1.5, y = max_y, label = label),
                inherit.aes = FALSE, size = 3.5, fontface = "italic", hjust = 0.5) +
      theme_classic() +
      theme(
        plot.title   = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
        axis.title   = element_text(family = "Avenir Next", face = "bold", size = 10),
        legend.title = element_text(family = "Avenir Next", face = "bold", size = 9),
        legend.text  = element_text(family = "Avenir Next", size = 8),
        legend.position = "bottom",
        strip.text    = element_text(family = "Avenir Next", face = "bold", size = 11),
        strip.background = element_rect(fill = "whitesmoke", color = "grey80"))}
  return(plot)}

alpha_diversity_chao1_QIIME2 <- function(qza_path, ps, title = "") {
  
  qza_obj <- read_qza(qza_path)$data
  
  if("SampleID" %in% colnames(qza_obj)) {
    df_qza <- qza_obj %>% rename(sample = SampleID, chao1 = 2)} 
  else {
    df_qza <- qza_obj %>% rownames_to_column("sample") %>% rename(chao1 = 2)}
  
  df_metadata <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample")
  
  df <- df_qza %>%
    left_join(df_metadata, by = "sample") %>%
    drop_na(response)
  
  p_val <- round(wilcox.test(chao1 ~ response, data = df)$p.value, 3)
  
  plot <- ggplot(df, aes(x = response, y = chao1, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
    scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
    labs(x = "Treatment Response", y = "Chao1 Estimator", subtitle = paste0("Wilcoxon test, p = ", p_val)) +
    ggtitle(title) +
    theme_classic() +
    theme(plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
          plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
          axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
          axis.text     = element_text(family = "Avenir Next", size = 9),
          legend.position = "none")
  
  return(plot)}


alpha_diversity_shannon_R <- function(ps, type = NULL, adjust = NULL, adjust_method = "rq", adjust_batch = NULL, title = "") {
  
  df <- estimate_richness(ps, measures = "Shannon") %>%
    rownames_to_column("sample") %>%
    left_join(data.frame(sample_data(ps)) %>% rownames_to_column("sample"), by = "sample") %>%
    drop_na(response) %>%
    mutate(moment = factor(moment, levels = c("basal", "pre_surgery")))
  
  if(is.null(type)){
    p_val <- round(wilcox.test(Shannon ~ response, data = df)$p.value, 3)
    alpha_subtitle <- paste0("Wilcoxon test, p = ", p_val)
    
    if(!is.null(adjust)){
      if(adjust_method == "stratified"){
        set.seed(123)
        alpha_strat_p_val <- coin::pvalue(coin::wilcox_test(as.formula(paste("Shannon ~ response |", adjust)),
                                                            data = df %>%
                                                              drop_na(all_of(adjust)) %>%
                                                              mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                     across(all_of(adjust), factor)),
                                                            distribution = coin::approximate(nresample = 10000))) %>%
          as.numeric() %>%
          round(3)
        alpha_subtitle <- paste0(alpha_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), ", p = ", alpha_strat_p_val)
        if(!is.null(adjust_batch)){
          #Los estratos (adjust x adjust_batch) con un solo grupo de respuesta no aportan a la comparación y se quitan
          set.seed(123)
          alpha_strat_batch_p_val <- coin::pvalue(coin::wilcox_test(Shannon ~ response | Strata,
                                                                  data = df %>%
                                                                    drop_na(all_of(c(adjust, adjust_batch))) %>%
                                                                    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                           Strata = interaction(factor(.data[[adjust]]), factor(.data[[adjust_batch]]), drop = TRUE)) %>%
                                                                    group_by(Strata) %>%
                                                                    filter(n_distinct(response) == 2) %>%
                                                                    ungroup() %>%
                                                                    mutate(Strata = droplevels(Strata)),
                                                                  distribution = coin::approximate(nresample = 10000))) %>%
            as.numeric() %>%
            round(3)
          alpha_subtitle <- paste0(alpha_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), " + ", tolower(adjust_batch), ", p = ", alpha_strat_batch_p_val)}}
      else {
        set.seed(123)
        alpha_rq <- rq(as.formula(paste("Shannon ~ response +", adjust)),
                       data = df %>% 
                         drop_na(all_of(adjust)) %>% 
                         mutate(response = factor(response, levels = c("Non-responders", "Responders"))),
                       tau = 0.5)
        alpha_rq_p_val <- tidy(alpha_rq, se.type = "boot", R = 1000) %>%
          filter(term == "responseResponders") %>%
          pull(p.value) %>%
          round(3)
        alpha_subtitle <- paste0(alpha_subtitle, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", alpha_rq_p_val)}}
    
    
    plot <- ggplot(df, aes(x = response, y = Shannon, fill = response)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
      geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
      scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      labs(x = "Treatment Response", y = "Shannon Index", subtitle = alpha_subtitle) +
      ggtitle(title) +
      theme_classic() +
      theme(
        plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
        plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
        axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
        axis.text     = element_text(family = "Avenir Next", size = 9),
        legend.position = "none")}
  
  if(!is.null(type) && type == "paired"){
    df_paired <- df %>%
      distinct(patient_id, moment, .keep_all = TRUE) %>%
      group_by(patient_id) %>%
      filter(n_distinct(moment) == 2) %>%
      ungroup() %>%
      arrange(patient_id, moment)
    
    calc_paired_p <- function(df_sub) {
      
      wide_df <- df_sub %>%
        select(patient_id, moment, Shannon) %>%
        pivot_wider(names_from = moment, values_from = Shannon) %>%
        drop_na(basal, pre_surgery)
      
      p_val <- wilcox.test(wide_df$basal, wide_df$pre_surgery, paired = TRUE)$p.value
      return(round(p_val, 3))}
    
    p_val_bad  <- calc_paired_p(df_paired %>% filter(response == "Non-responders"))
    p_val_good <- calc_paired_p(df_paired %>% filter(response == "Responders"))
    
    p_labels <- data.frame(
      response = c("Non-responders", "Responders"),
      label = c(paste0("Paired Wilcoxon, p = ", p_val_bad), paste0("Paired Wilcoxon, p = ", p_val_good)))
    
    max_y <- max(df_paired$Shannon, na.rm = TRUE) * 1.08
    
    plot <- ggplot(df_paired, aes(x = moment, y = Shannon, group = patient_id)) +
      geom_line(color = "grey75", linewidth = 0.4, alpha = 0.6) +
      geom_boxplot(aes(group = moment), outlier.shape = NA, fill = "whitesmoke", alpha = 0.5, width = 0.3, color = "grey40") +
      geom_point(aes(color = response), size = 2, alpha = 0.8) +
      scale_color_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      ggtitle(title) +
      labs(
        x = "Timeline", 
        y = "Shannon Index", 
        color = "Response") +
      facet_wrap(~response, ncol = 2) +
      geom_text(data = p_labels, aes(x = 1.5, y = max_y, label = label),
                inherit.aes = FALSE, size = 3.5, fontface = "italic", hjust = 0.5) +
      theme_classic() +
      theme(
        plot.title   = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
        axis.title   = element_text(family = "Avenir Next", face = "bold", size = 10),
        legend.title = element_text(family = "Avenir Next", face = "bold", size = 9),
        legend.text  = element_text(family = "Avenir Next", size = 8),
        legend.position = "bottom",
        strip.text    = element_text(family = "Avenir Next", face = "bold", size = 11),
        strip.background = element_rect(fill = "whitesmoke", color = "grey80"))}
  return(plot)}


alpha_diversity_shannon_QIIME2 <- function(qza_path, ps, title = "") {
  
  qza_obj <- read_qza(qza_path)$data
  
  if("SampleID" %in% colnames(qza_obj)) {
    df_qza <- qza_obj %>% rename(sample = SampleID, shannon = 2)} 
  else {
    df_qza <- qza_obj %>% rownames_to_column("sample") %>% rename(shannon = 2)}
  
  df_metadata <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample")
  
  df <- df_qza %>%
    left_join(df_metadata, by = "sample") %>%
    drop_na(response)
  
  p_val <- round(wilcox.test(shannon ~ response, data = df)$p.value, 3)
  
  plot <- ggplot(df, aes(x = response, y = shannon, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
    scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
    labs(x = "Treatment Response", y = "Shannon Index", subtitle = paste0("Wilcoxon test, p = ", p_val)) +
    ggtitle(title) +
    theme_classic() +
    theme(
      plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
      plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
      axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
      axis.text     = element_text(family = "Avenir Next", size = 9),
      legend.position = "none")
  
  return(plot)}


alpha_diversity_simpson_R <- function(ps, type = NULL, adjust = NULL, adjust_method = "rq", adjust_batch = NULL, title = "") {
  
  df <- estimate_richness(ps, measures = "Simpson") %>%
    rownames_to_column("sample") %>%
    left_join(data.frame(sample_data(ps)) %>% rownames_to_column("sample"), by = "sample") %>%
    drop_na(response) %>%
    mutate(moment = factor(moment, levels = c("basal", "pre_surgery")))
  
  if(is.null(type)){
    p_val <- round(wilcox.test(Simpson ~ response, data = df)$p.value, 3)
    alpha_subtitle <- paste0("Wilcoxon test, p = ", p_val)
    
    if(!is.null(adjust)){
      if(adjust_method == "stratified"){
        set.seed(123)
        alpha_strat_p_val <- coin::pvalue(coin::wilcox_test(as.formula(paste("Simpson ~ response |", adjust)),
                                                            data = df %>%
                                                              drop_na(all_of(adjust)) %>%
                                                              mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                     across(all_of(adjust), factor)),
                                                            distribution = coin::approximate(nresample = 10000))) %>%
          as.numeric() %>%
          round(3)
        alpha_subtitle <- paste0(alpha_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), ", p = ", alpha_strat_p_val)
        if(!is.null(adjust_batch)){
          #Los estratos (adjust x adjust_batch) con un solo grupo de respuesta no aportan a la comparación y se quitan
          set.seed(123)
          alpha_strat_batch_p_val <- coin::pvalue(coin::wilcox_test(Simpson ~ response | Strata,
                                                                  data = df %>%
                                                                    drop_na(all_of(c(adjust, adjust_batch))) %>%
                                                                    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                           Strata = interaction(factor(.data[[adjust]]), factor(.data[[adjust_batch]]), drop = TRUE)) %>%
                                                                    group_by(Strata) %>%
                                                                    filter(n_distinct(response) == 2) %>%
                                                                    ungroup() %>%
                                                                    mutate(Strata = droplevels(Strata)),
                                                                  distribution = coin::approximate(nresample = 10000))) %>%
            as.numeric() %>%
            round(3)
          alpha_subtitle <- paste0(alpha_subtitle, "\nWilcoxon test stratified by ", tolower(adjust), " + ", tolower(adjust_batch), ", p = ", alpha_strat_batch_p_val)}}
      else {
        set.seed(123)
        alpha_rq <- rq(as.formula(paste("Simpson ~ response +", adjust)),
                       data = df %>% 
                         drop_na(all_of(adjust)) %>% 
                         mutate(response = factor(response, levels = c("Non-responders", "Responders"))),
                       tau = 0.5)
        alpha_rq_p_val <- tidy(alpha_rq, se.type = "boot", R = 1000) %>%
          filter(term == "responseResponders") %>%
          pull(p.value) %>%
          round(3)
        alpha_subtitle <- paste0(alpha_subtitle, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", alpha_rq_p_val)}}
    
    
    plot <- ggplot(df, aes(x = response, y = Simpson, fill = response)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
      geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
      scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      labs(x = "Treatment Response", y = "Simpson Index", subtitle = alpha_subtitle) +
      ggtitle(title) +
      theme_classic() +
      theme(plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
            plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
            axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
            axis.text     = element_text(family = "Avenir Next", size = 9),
            legend.position = "none")}
  
  if(!is.null(type) && type == "paired"){
    df_paired <- df %>%
      distinct(patient_id, moment, .keep_all = TRUE) %>%
      group_by(patient_id) %>%
      filter(n_distinct(moment) == 2) %>%
      ungroup() %>%
      arrange(patient_id, moment)
    
    calc_paired_p <- function(df_sub) {
      
      wide_df <- df_sub %>%
        select(patient_id, moment, Simpson) %>%
        pivot_wider(names_from = moment, values_from = Simpson) %>%
        drop_na(basal, pre_surgery)
      
      p_val <- wilcox.test(wide_df$basal, wide_df$pre_surgery, paired = TRUE)$p.value
      return(round(p_val, 3))}
    
    p_val_bad  <- calc_paired_p(df_paired %>% filter(response == "Non-responders"))
    p_val_good <- calc_paired_p(df_paired %>% filter(response == "Responders"))
    
    p_labels <- data.frame(
      response = c("Non-responders", "Responders"),
      label = c(paste0("Paired Wilcoxon, p = ", p_val_bad), paste0("Paired Wilcoxon, p = ", p_val_good)))
    
    max_y <- max(df_paired$Simpson, na.rm = TRUE) * 1.08
    
    plot <- ggplot(df_paired, aes(x = moment, y = Simpson, group = patient_id)) +
      geom_line(color = "grey75", linewidth = 0.4, alpha = 0.6) +
      geom_boxplot(aes(group = moment), outlier.shape = NA, fill = "whitesmoke", alpha = 0.5, width = 0.3, color = "grey40") +
      geom_point(aes(color = response), size = 2, alpha = 0.8) +
      scale_color_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
      ggtitle(title) +
      labs(
        x = "Timeline", 
        y = "Simpson Index", 
        color = "Response") +
      facet_wrap(~response, ncol = 2) +
      geom_text(data = p_labels, aes(x = 1.5, y = max_y, label = label),
                inherit.aes = FALSE, size = 3.5, fontface = "italic", hjust = 0.5) +
      theme_classic() +
      theme(
        plot.title   = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
        axis.title   = element_text(family = "Avenir Next", face = "bold", size = 10),
        legend.title = element_text(family = "Avenir Next", face = "bold", size = 9),
        legend.text  = element_text(family = "Avenir Next", size = 8),
        legend.position = "bottom",
        strip.text    = element_text(family = "Avenir Next", face = "bold", size = 11),
        strip.background = element_rect(fill = "whitesmoke", color = "grey80"))}
  return(plot)}


alpha_diversity_simpson_QIIME2 <- function(qza_path, ps, title = "") {
  
  qza_obj <- read_qza(qza_path)$data
  
  if("SampleID" %in% colnames(qza_obj)) {
    df_qza <- qza_obj %>% rename(sample = SampleID, simpson = 2)} 
  else {
    df_qza <- qza_obj %>% rownames_to_column("sample") %>% rename(simpson = 2)}
  
  df_metadata <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample")
  
  df <- df_qza %>%
    left_join(df_metadata, by = "sample") %>%
    drop_na(response)
  
  p_val <- round(wilcox.test(simpson ~ response, data = df)$p.value, 3)
  
  plot <- ggplot(df, aes(x = response, y = simpson, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
    scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
    labs(x = "Treatment Response", y = "Simpson Index", subtitle = paste0("Wilcoxon test, p = ", p_val)) +
    ggtitle(title) +
    theme_classic() +
    theme(plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
          plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
          axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
          axis.text     = element_text(family = "Avenir Next", size = 9),
          legend.position = "none")

  return(plot)}


#Cambio de diversidad alfa entre basal y pre_surgery en cada paciente, comparado entre grupos de respuesta (Wilcoxon, sin ajuste por sexo)
#Observed, Chao1 y Faith_PD: log2(pre_surgery / basal); Shannon y Simpson: pre_surgery - basal (Shannon ya es logarítmico y Simpson está acotado entre 0 y 1)
alpha_diversity_change_R <- function(ps, metric = "", adjust_batch = NULL, title = "") {

  if(metric == "Faith_PD"){
    otu_table_ps <- as(otu_table(ps), "matrix")
    if (taxa_are_rows(ps)) {
      otu_table_ps <- t(otu_table_ps)}
    alpha_df <- picante::pd(samp = otu_table_ps, tree = phy_tree(ps), include.root = TRUE) %>%
      rownames_to_column("sample") %>%
      select(sample, value = PD)}
  else {
    alpha_df <- estimate_richness(ps, measures = metric) %>%
      rownames_to_column("sample") %>%
      select(sample, value = all_of(metric))}

  df_paired <- alpha_df %>%
    left_join(data.frame(sample_data(ps)) %>% rownames_to_column("sample"), by = "sample") %>%
    drop_na(response) %>%
    group_by(patient_id) %>%
    filter(n_distinct(moment) == 2) %>%
    ungroup() %>%
    select(patient_id, response, moment, value) %>%
    pivot_wider(names_from = moment, values_from = value) %>%
    mutate(response = factor(response, levels = c("Non-responders", "Responders")))

  if(metric %in% c("Shannon", "Simpson")){
    df_paired <- df_paired %>% mutate(change = pre_surgery - basal)
    change_label <- "Post-NAT - Basal"}
  else {
    df_paired <- df_paired %>% mutate(change = log2(pre_surgery / basal))
    change_label <- "log2(Post-NAT / Basal)"}

  p_val <- round(wilcox.test(change ~ response, data = df_paired)$p.value, 3)
  change_subtitle <- paste0("Wilcoxon test, p = ", p_val)

  if(!is.null(adjust_batch)){
    #El batch puede cambiar entre la muestra basal y la post-NAT de un mismo paciente, por lo que no se cancela en el cambio:
    #se estratifica por la combinación de batch (basal -> post-NAT) y se quitan los estratos con un solo grupo de respuesta
    batch_paired <- data.frame(sample_data(ps)) %>%
      drop_na(response) %>%
      distinct(patient_id, moment, .keep_all = TRUE) %>%
      select(patient_id, moment, all_of(adjust_batch)) %>%
      pivot_wider(names_from = moment, values_from = all_of(adjust_batch)) %>%
      mutate(Strata = paste(basal, pre_surgery, sep = "->")) %>%
      select(patient_id, Strata)
    set.seed(123)
    p_val_batch <- coin::pvalue(coin::wilcox_test(change ~ response | Strata,
                                                  data = df_paired %>%
                                                    left_join(batch_paired, by = "patient_id") %>%
                                                    group_by(Strata) %>%
                                                    filter(n_distinct(response) == 2) %>%
                                                    ungroup() %>%
                                                    mutate(Strata = factor(Strata)),
                                                  distribution = coin::approximate(nresample = 10000))) %>%
      as.numeric() %>%
      round(3)
    change_subtitle <- paste0(change_subtitle, "\nWilcoxon test stratified by ", tolower(adjust_batch), " (basal -> post-NAT), p = ", p_val_batch)}

  plot <- ggplot(df_paired, aes(x = response, y = change, fill = response)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.8, color = "grey10") +
    scale_fill_manual(values = c("Responders" = "#1b9e77", "Non-responders" = "#A51515")) +
    labs(x = "Treatment Response", y = change_label, subtitle = change_subtitle) +
    ggtitle(title) +
    theme_classic() +
    theme(plot.title    = element_text(family = "Avenir Next", face = "bold", size = 13, hjust = 0.5),
          plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 10, hjust = 0.5),
          axis.title    = element_text(family = "Avenir Next", face = "bold", size = 11),
          axis.text     = element_text(family = "Avenir Next", size = 9),
          legend.position = "none")

  return(plot)}


## b)Beta-diversity----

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


beta_diversity_jaccard_matrix_QIIME2 <- function(qza_path) {
  jaccard_matrix_QIIME2 <- read_qza(qza_path)$data
  if (!inherits(jaccard_matrix_QIIME2, "dist")) {
    jaccard_matrix_QIIME2 <- as.dist(jaccard_matrix_QIIME2)}
  
  pcoa_QIIME2 <- pcoa(jaccard_matrix_QIIME2, correction = "lingoes")
  
  eigvals <- if ("Corr_eig" %in% colnames(pcoa_QIIME2$values)) {
    pcoa_QIIME2$values$Corr_eig}
  else {
    pcoa_QIIME2$values$Eigenvalues}
  
  var_explained <- round((eigvals / sum(eigvals)) * 100, 2)
  
  jaccard_output <- list(
    matrix = jaccard_matrix_QIIME2,
    pcoa = list(
      data = list(
        Vectors = data.frame(pcoa_QIIME2$vectors) %>%
          rownames_to_column("SampleID") %>%
          rename(PC1 = Axis.1, PC2 = Axis.2),
        Eigvals = eigvals,
        VarExplained = var_explained)))
  
  return(jaccard_output)}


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


beta_diversity_bray_curtis_matrix_QIIME2 <- function(qza_path) {
  bray_curtis_matrix_QIIME2 <- read_qza(qza_path)$data
  if (!inherits(bray_curtis_matrix_QIIME2, "dist")) {
    bray_curtis_matrix_QIIME2 <- as.dist(bray_curtis_matrix_QIIME2)}
  
  pcoa_QIIME2 <- pcoa(bray_curtis_matrix_QIIME2, correction = "lingoes")
  
  eigvals <- if ("Corr_eig" %in% colnames(pcoa_QIIME2$values)) {
    pcoa_QIIME2$values$Corr_eig}
  else {
    pcoa_QIIME2$values$Eigenvalues}
  
  var_explained <- round((eigvals / sum(eigvals)) * 100, 2)
  
  bray_curtis_output <- list(
    matrix = bray_curtis_matrix_QIIME2,
    pcoa = list(
      data = list(
        Vectors = data.frame(pcoa_QIIME2$vectors) %>%
          rownames_to_column("SampleID") %>%
          rename(PC1 = Axis.1, PC2 = Axis.2),
        Eigvals = eigvals,
        VarExplained = var_explained)))
  
  return(bray_curtis_output)}


## 4.Core microbiome analysis----

core_microbiome <- function(ps, prevalence_filter = 0.70, abundance_filter = 0.001, exclusivity_filter = 0.30, min_prevalence = 0.10, type = NULL) {
  
  ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
  
  taxonomy_table <- data.frame(tax_table(ps)) %>%
    rownames_to_column("OTU")
  
  col_especie <- colnames(taxonomy_table)[grep("^species$", colnames(taxonomy_table), ignore.case = TRUE)]
  col_genero  <- colnames(taxonomy_table)[grep("^genus$", colnames(taxonomy_table), ignore.case = TRUE)]
  col_familia <- colnames(taxonomy_table)[grep("^family$", colnames(taxonomy_table), ignore.case = TRUE)]
  
  taxonomy_table <- taxonomy_table %>%
    mutate(Taxon_Base = case_when(
      length(col_especie) > 0 & !is.na(.data[[col_especie[1]]]) ~ .data[[col_especie[1]]],
      length(col_genero) > 0  & !is.na(.data[[col_genero[1]]])  ~ .data[[col_genero[1]]],
      length(col_familia) > 0 & !is.na(.data[[col_familia[1]]]) ~ .data[[col_familia[1]]],
      TRUE ~ OTU)) %>%
    mutate(Taxon_Clean = Taxon_Base %>%
             str_remove_all("\\s*\\([^\\)]+\\)") %>%
             str_squish(),
           Taxon_Limpio = paste0(Taxon_Clean, " (", OTU, ")"))
  
  umbral_pct <- prevalence_filter * 100
  excl_pct   <- exclusivity_filter * 100
  
  calc_stats <- function(ps_sub) {
    if (nsamples(ps_sub) == 0) {
      return(data.frame(OTU = character(), prevalence = numeric(), mean_abundance = numeric()))}
    
    otu_mat <- as(otu_table(ps_sub), "matrix")
    if (!taxa_are_rows(ps_sub)) otu_mat <- t(otu_mat)
    n_samples <- ncol(otu_mat)
    
    prev <- round((rowSums(otu_mat > abundance_filter) / n_samples) * 100, 1)
    mean_ab <- round(rowMeans(otu_mat) * 100, 3)
    
    data.frame(OTU = rownames(otu_mat), prevalence = prev, mean_abundance = mean_ab)}
  
  
  if (is.null(type)) {
    ps_good <- subset_samples(ps_rel, response == "Responders")
    ps_bad  <- subset_samples(ps_rel, response == "Non-responders")
    
    df_good <- calc_stats(ps_good) %>% rename(prevalence_good = prevalence, mean_abundance_good = mean_abundance)
    df_bad  <- calc_stats(ps_bad)  %>% rename(prevalence_bad = prevalence, mean_abundance_bad = mean_abundance)

    n_good <- nsamples(ps_good)
    n_bad  <- nsamples(ps_bad)

    #Test de Fisher sobre la prevalencia (n de muestras con abundancia > abundance_filter) entre Responders y Non-responders
    #Solo se testan los taxones con abundancia > abundance_filter en al menos min_prevalence de las muestras (mismo filtro de prevalencia que ANCOMBC2, prv_cut = 0.10)
    #El ajuste por comparaciones múltiples (BH) se hace sobre todos esos taxones, antes de filtrar por core
    df <- full_join(df_good, df_bad, by = "OTU") %>%
      left_join(taxonomy_table, by = "OTU") %>%
      select(Taxon = Taxon_Clean, Taxon_Full = Taxon_Limpio, OTU, everything()) %>%
      mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
      mutate(n_present_good = round(prevalence_good * n_good / 100),
             n_present_bad  = round(prevalence_bad * n_bad / 100)) %>%
      filter((n_present_good + n_present_bad) / (n_good + n_bad) >= min_prevalence) %>%
      mutate(fisher_p = map2_dbl(n_present_good, n_present_bad, function(a, b) {
               fisher.test(matrix(c(a, n_good - a, b, n_bad - b), nrow = 2))$p.value}),
             fisher_p_adj = p.adjust(fisher_p, method = "BH")) %>%
      filter(prevalence_good >= umbral_pct | prevalence_bad >= umbral_pct) %>%
      mutate(core = case_when(
        prevalence_good >= umbral_pct & prevalence_bad >= umbral_pct ~ "Shared Core",
        prevalence_good >= umbral_pct & prevalence_bad < excl_pct ~ "Responders Exclusive",
        prevalence_bad >= umbral_pct & prevalence_good < excl_pct ~ "Non-responders Exclusive",
        prevalence_good >= umbral_pct ~ "Core in Responders only",
        TRUE ~ "Core in Non-responders only")) %>%
      arrange(desc(core), desc(prevalence_good))}
  
  if (!is.null(type) && type == "paired") {
    meta <- data.frame(sample_data(ps_rel)) %>%
      rownames_to_column("sample") %>%
      distinct(patient_id, moment, .keep_all = TRUE) %>%
      group_by(patient_id) %>%
      filter(n_distinct(moment) == 2) %>%
      ungroup()
    
    ps_paired <- prune_samples(meta$sample, ps_rel)
    
    ps_basal <- subset_samples(ps_paired, moment == "basal")
    ps_pre   <- subset_samples(ps_paired, moment == "pre_surgery")
    
    df_basal <- calc_stats(ps_basal) %>% rename(prevalence_basal = prevalence, mean_abundance_basal = mean_abundance)
    df_pre   <- calc_stats(ps_pre)   %>% rename(prevalence_pre_surgery = prevalence, mean_abundance_pre_surgery = mean_abundance)
    
    df <- full_join(df_basal, df_pre, by = "OTU") %>%
      left_join(taxonomy_table, by = "OTU") %>%
      select(Taxon = Taxon_Clean, Taxon_Full = Taxon_Limpio, OTU, everything()) %>%
      mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
      filter(prevalence_basal >= umbral_pct | prevalence_pre_surgery >= umbral_pct) %>%
      mutate(core = case_when(
        prevalence_basal >= umbral_pct & prevalence_pre_surgery >= umbral_pct ~ "Shared Core",
        prevalence_basal >= umbral_pct & prevalence_pre_surgery < excl_pct ~ "Baseline Exclusive Core",
        prevalence_pre_surgery >= umbral_pct & prevalence_basal < excl_pct ~ "Pre-surgery Exclusive Core",
        TRUE ~ "Persistent Variable Core")) %>%
      arrange(desc(core), desc(prevalence_basal))}
  
  return(df)}



plot_core_microbiome <- function(ps, prevalence_filter = 0.70, abundance_filter = 0.001, exclusivity_filter = 0.30, type = NULL, title = "") {
  
  df_core <- core_microbiome(ps, prevalence_filter = prevalence_filter, abundance_filter = abundance_filter, exclusivity_filter = exclusivity_filter, type = type)
  umbral_pct <- prevalence_filter * 100
  
  if (is.null(type)) {
    list_venn <- list(
      `Responders` = df_core %>% filter(prevalence_good >= umbral_pct) %>% pull(Taxon) %>% unique(),
      `Non-responders`  = df_core %>% filter(prevalence_bad >= umbral_pct) %>% pull(Taxon) %>% unique())
    color_palette <- c("#1b9e77", "#A51515")} 
  
  if (!is.null(type) && type == "paired") {
    list_venn <- list(
      `Baseline (Day 0)` = df_core %>% filter(prevalence_basal >= umbral_pct) %>% pull(Taxon) %>% unique(),
      `Pre-surgery`      = df_core %>% filter(prevalence_pre_surgery >= umbral_pct) %>% pull(Taxon) %>% unique())
    color_palette <- c("#2b5c8f", "#d95f02")}
  
  subtitle_str <- paste0("Core Microbiome Overlap (Prevalence >= ", umbral_pct, "%, Min. Abundance >= ", abundance_filter * 100, "%)\n",
                         "Overlap: Shared Core taxa. Taxa outside the overlap reach the core threshold in one group only,\n",
                         "but they may still be present in the other group")
  
  plot <- ggvenn(
    list_venn, 
    fill_color = color_palette,
    stroke_size = 0.4, 
    stroke_alpha = 0.6,
    fill_alpha = 0.35,
    text_size = 3.8,
    text_color = "black",
    set_name_size = 4.2) +
    labs(
      title = title,
      subtitle = subtitle_str) +
    theme(
      plot.title    = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
      plot.subtitle = element_text(family = "Avenir Next", face = "italic", size = 8.5, color = "grey40", hjust = 0.5))
  
  return(plot)}


## 5.Dysbiosis analysis ----

firmicutes_bacteroidetes_ratio <- function(ps, pseudocount = 1e-6) {
  
  ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
  
  tax_df <- data.frame(tax_table(ps_rel)) %>% rownames_to_column("OTU")
  otu_mat <- as(otu_table(ps_rel), "matrix")
  if (!taxa_are_rows(ps_rel)) otu_mat <- t(otu_mat)
  
  fb_genes <- tax_df %>%
    filter(grepl("^Bacillota|^Firmicutes|^Bacteroidota|^Bacteroidetes", Phylum, ignore.case = TRUE)) %>%
    mutate(Phylum_clean = ifelse(grepl("^Bacillota|^Firmicutes", Phylum, ignore.case = TRUE), "Firmicutes", "Bacteroidetes")) %>%
    select(OTU, Phylum_clean)
  
  if (nrow(fb_genes) == 0) {
    stop("No Firmicutes/Bacteroidetes phyla found in tax_table")}
  
  df_ratio <- otu_mat[fb_genes$OTU, , drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("OTU") %>%
    left_join(fb_genes, by = "OTU") %>%
    pivot_longer(cols = -c(OTU, Phylum_clean), names_to = "sample", values_to = "Abund") %>%
    group_by(sample, Phylum_clean) %>%
    summarise(Abund = sum(Abund), .groups = "drop") %>%
    pivot_wider(names_from = Phylum_clean, values_from = Abund, values_fill = list(Abund = 0))
  
  if (!"Firmicutes" %in% colnames(df_ratio)) df_ratio$Firmicutes <- 0
  if (!"Bacteroidetes" %in% colnames(df_ratio)) df_ratio$Bacteroidetes <- 0
  
  df_ratio <- df_ratio %>%
    mutate(
      Firmicutes = replace_na(Firmicutes, 0),
      Bacteroidetes = replace_na(Bacteroidetes, 0),
      F_B_ratio = (Firmicutes + pseudocount) / (Bacteroidetes + pseudocount),
      log10_F_B_ratio = log10(F_B_ratio))
  
  df_metadata <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample") %>%
    filter(!is.na(response))
  
  df_final <- df_metadata %>%
    left_join(df_ratio, by = "sample")
  
  return(df_final)}


plot_firmicutes_bacteroidetes_ratio <- function(df, moment = NULL, adjust = NULL, adjust_method = "rq", adjust_batch = NULL, title = "Firmicutes / Bacteroidetes Ratio") {
  df_plot <- df
  
  if (!is.null(moment) && "moment" %in% colnames(df) && moment %in% df$moment) {
    df_plot <- df %>% filter(moment == !!moment)}
  
  v_bad  <- na.omit(df_plot %>% filter(response == "Non-responders") %>% pull(log10_F_B_ratio))
  v_good <- na.omit(df_plot %>% filter(response == "Responders") %>% pull(log10_F_B_ratio))
  
  if (length(v_bad) > 0 && length(v_good) > 0) {
    wilcoxon <- wilcox.test(v_bad, v_good, paired = FALSE)
    p_format <- round(wilcoxon$p.value, 3)
    p_text <- paste0("Wilcoxon test, p = ", p_format)} 
  else {
    p_text <- "Wilcoxon test: N/A"}
  
  if(!is.null(adjust)){
    if(adjust_method == "stratified"){
      set.seed(123)
      ratio_strat_p_val <- coin::pvalue(coin::wilcox_test(as.formula(paste("log10_F_B_ratio ~ response |", adjust)),
                                                          data = df_plot %>%
                                                            drop_na(log10_F_B_ratio, all_of(adjust)) %>%
                                                            mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                   across(all_of(adjust), factor)),
                                                          distribution = coin::approximate(nresample = 10000))) %>%
        as.numeric() %>%
        round(3)
      p_text <- paste0(p_text, "\nWilcoxon test stratified by ", tolower(adjust), ", p = ", ratio_strat_p_val)
      if(!is.null(adjust_batch)){
        #Los estratos (adjust x adjust_batch) con un solo grupo de respuesta no aportan a la comparación y se quitan
        set.seed(123)
        ratio_strat_batch_p_val <- coin::pvalue(coin::wilcox_test(log10_F_B_ratio ~ response | Strata,
                                                                  data = df_plot %>%
                                                                    drop_na(log10_F_B_ratio, all_of(c(adjust, adjust_batch))) %>%
                                                                    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                           Strata = interaction(factor(.data[[adjust]]), factor(.data[[adjust_batch]]), drop = TRUE)) %>%
                                                                    group_by(Strata) %>%
                                                                    filter(n_distinct(response) == 2) %>%
                                                                    ungroup() %>%
                                                                    mutate(Strata = droplevels(Strata)),
                                                                  distribution = coin::approximate(nresample = 10000))) %>%
          as.numeric() %>%
          round(3)
        p_text <- paste0(p_text, "\nWilcoxon test stratified by ", tolower(adjust), " + ", tolower(adjust_batch), ", p = ", ratio_strat_batch_p_val)}}
    else {
      set.seed(123)
      ratio_rq <- rq(as.formula(paste("log10_F_B_ratio ~ response +", adjust)),
                     data = df_plot %>% 
                       drop_na(log10_F_B_ratio, all_of(adjust)) %>% 
                       mutate(response = factor(response, levels = c("Non-responders", "Responders"))),
                     tau = 0.5)
      ratio_rq_p_val <- tidy(ratio_rq, se.type = "boot", R = 1000) %>%
        filter(term == "responseResponders") %>%
        pull(p.value) %>%
        round(3)
      p_text <- paste0(p_text, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", ratio_rq_p_val)}}
  
  plot <- ggplot(df_plot, aes(x = response, y = log10_F_B_ratio, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = "grey10") +
    scale_fill_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    labs(
      title = title, 
      x = "", 
      y = "log10(Firmicutes / Bacteroidetes)", 
      subtitle = p_text) +
    theme_classic() +
    theme(
      plot.title      = element_text(family = "Avenir Next", face = "bold", size = 15, hjust = 0.5),
      plot.subtitle   = element_text(family = "Avenir Next", face = "italic", size = 12, color = "grey40", hjust = 0.5),
      axis.title      = element_text(family = "Avenir Next", face = "bold", size = 13),
      axis.text.x     = element_text(family = "Avenir Next", size = 12, face = "bold"),
      axis.text.y     = element_text(family = "Avenir Next", size = 12),
      legend.position = "none")
  
  return(plot)}



bacteroides_prevotella_ratio <- function(ps, pseudocount = 1e-6) {
  ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
  
  tax_df <- data.frame(tax_table(ps_rel)) %>% rownames_to_column("OTU")
  otu_mat <- as(otu_table(ps_rel), "matrix")
  if (!taxa_are_rows(ps_rel)) otu_mat <- t(otu_mat)
  
  bp_genes <- tax_df %>%
    filter((grepl("^Bacteroides|^Phocaeicola", Genus, ignore.case = TRUE) & Family == "Bacteroidaceae") |
             grepl("^Prevotella($|_)", Genus, ignore.case = TRUE)) %>%
    mutate(Genus_clean = ifelse(grepl("^Bacteroides|^Phocaeicola", Genus, ignore.case = TRUE), "Bacteroides", "Prevotella")) %>%
    select(OTU, Genus_clean)
  
  if (nrow(bp_genes) == 0) {
    stop("No Bacteroides/Prevotella genera found in tax_table")}
  
  df_ratio <- otu_mat[bp_genes$OTU, , drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("OTU") %>%
    left_join(bp_genes, by = "OTU") %>%
    pivot_longer(cols = -c(OTU, Genus_clean), names_to = "sample", values_to = "Abund") %>%
    group_by(sample, Genus_clean) %>%
    summarise(Abund = sum(Abund), .groups = "drop") %>%
    pivot_wider(names_from = Genus_clean, values_from = Abund, values_fill = list(Abund = 0))

  if (!"Bacteroides" %in% colnames(df_ratio)) df_ratio$Bacteroides <- 0
  if (!"Prevotella" %in% colnames(df_ratio)) df_ratio$Prevotella <- 0
  
  df_ratio <- df_ratio %>%
    mutate(
      Bacteroides = replace_na(Bacteroides, 0),
      Prevotella = replace_na(Prevotella, 0),
      B_P_ratio = (Bacteroides + pseudocount) / (Prevotella + pseudocount),
      log10_B_P_ratio = log10(B_P_ratio))
  
  df_metadata <- data.frame(sample_data(ps)) %>%
    rownames_to_column("sample") %>%
    filter(!is.na(response))
  
  df_final <- df_metadata %>%
    left_join(df_ratio, by = "sample")
  
  return(df_final)}


#Abundancia relativa (%) de uno de los grupos del ratio (Firmicutes, Bacteroidetes, Bacteroides o Prevotella), a partir del df de firmicutes_bacteroidetes_ratio o bacteroides_prevotella_ratio
plot_dysbiosis_taxon <- function(df, taxon = "", moment = NULL, adjust = NULL, adjust_method = "rq", adjust_batch = NULL, title = "") {
  df_plot <- df %>%
    mutate(abundance = 100 * .data[[taxon]])

  if (!is.null(moment) && "moment" %in% colnames(df) && moment %in% df$moment) {
    df_plot <- df_plot %>% filter(moment == !!moment)}

  v_bad  <- na.omit(df_plot %>% filter(response == "Non-responders") %>% pull(abundance))
  v_good <- na.omit(df_plot %>% filter(response == "Responders") %>% pull(abundance))

  if (length(v_bad) > 0 && length(v_good) > 0) {
    wilcoxon <- wilcox.test(v_bad, v_good, paired = FALSE)
    p_format <- round(wilcoxon$p.value, 3)
    p_text <- paste0("Wilcoxon test, p = ", p_format)}
  else {
    p_text <- "Wilcoxon test: N/A"}

  if(!is.null(adjust)){
    if(adjust_method == "stratified"){
      set.seed(123)
      taxon_strat_p_val <- coin::pvalue(coin::wilcox_test(as.formula(paste("abundance ~ response |", adjust)),
                                                          data = df_plot %>%
                                                            drop_na(abundance, all_of(adjust)) %>%
                                                            mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                   across(all_of(adjust), factor)),
                                                          distribution = coin::approximate(nresample = 10000))) %>%
        as.numeric() %>%
        round(3)
      p_text <- paste0(p_text, "\nWilcoxon test stratified by ", tolower(adjust), ", p = ", taxon_strat_p_val)
      if(!is.null(adjust_batch)){
        #Los estratos (adjust x adjust_batch) con un solo grupo de respuesta no aportan a la comparación y se quitan
        set.seed(123)
        taxon_strat_batch_p_val <- coin::pvalue(coin::wilcox_test(abundance ~ response | Strata,
                                                                  data = df_plot %>%
                                                                    drop_na(abundance, all_of(c(adjust, adjust_batch))) %>%
                                                                    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                           Strata = interaction(factor(.data[[adjust]]), factor(.data[[adjust_batch]]), drop = TRUE)) %>%
                                                                    group_by(Strata) %>%
                                                                    filter(n_distinct(response) == 2) %>%
                                                                    ungroup() %>%
                                                                    mutate(Strata = droplevels(Strata)),
                                                                  distribution = coin::approximate(nresample = 10000))) %>%
          as.numeric() %>%
          round(3)
        p_text <- paste0(p_text, "\nWilcoxon test stratified by ", tolower(adjust), " + ", tolower(adjust_batch), ", p = ", taxon_strat_batch_p_val)}}
    else {
      set.seed(123)
      taxon_rq <- rq(as.formula(paste("abundance ~ response +", adjust)),
                     data = df_plot %>%
                       drop_na(abundance, all_of(adjust)) %>%
                       mutate(response = factor(response, levels = c("Non-responders", "Responders"))),
                     tau = 0.5)
      taxon_rq_p_val <- tidy(taxon_rq, se.type = "boot", R = 1000) %>%
        filter(term == "responseResponders") %>%
        pull(p.value) %>%
        round(3)
      p_text <- paste0(p_text, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", taxon_rq_p_val)}}

  plot <- ggplot(df_plot, aes(x = response, y = abundance, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = "grey10") +
    scale_fill_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    labs(
      title = title,
      x = "",
      y = paste0(taxon, " relative abundance (%)"),
      subtitle = p_text) +
    theme_classic() +
    theme(
      plot.title      = element_text(family = "Avenir Next", face = "bold", size = 15, hjust = 0.5),
      plot.subtitle   = element_text(family = "Avenir Next", face = "italic", size = 12, color = "grey40", hjust = 0.5),
      axis.title      = element_text(family = "Avenir Next", face = "bold", size = 13),
      axis.text.x     = element_text(family = "Avenir Next", size = 12, face = "bold"),
      axis.text.y     = element_text(family = "Avenir Next", size = 12),
      legend.position = "none")

  return(plot)}



#Cambio entre basal y pre_surgery en cada paciente (post-NAT - basal) de la abundancia relativa (%) de un grupo o del log10 del ratio,
#a partir de los df de firmicutes_bacteroidetes_ratio o bacteroides_prevotella_ratio de cada momento (Wilcoxon, sin ajuste por sexo)
plot_dysbiosis_change <- function(df_basal, df_pre_surgery, variable = "", adjust_batch = NULL, title = "", y_label = "") {
  df_change <- bind_rows(df_basal, df_pre_surgery) %>%
    drop_na(response)
  if(variable %in% c("log10_F_B_ratio", "log10_B_P_ratio")){
    df_change <- df_change %>% mutate(value = .data[[variable]])}
  else {
    df_change <- df_change %>% mutate(value = 100 * .data[[variable]])}

  df_paired <- df_change %>%
    group_by(patient_id) %>%
    filter(n_distinct(moment) == 2) %>%
    ungroup() %>%
    select(patient_id, response, moment, value) %>%
    pivot_wider(names_from = moment, values_from = value) %>%
    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
           change = pre_surgery - basal)

  p_val <- round(wilcox.test(change ~ response, data = df_paired)$p.value, 3)
  change_subtitle <- paste0("Wilcoxon test, p = ", p_val)

  if(!is.null(adjust_batch)){
    #El batch puede cambiar entre la muestra basal y la post-NAT de un mismo paciente, por lo que no se cancela en el cambio:
    #se estratifica por la combinación de batch (basal -> post-NAT) y se quitan los estratos con un solo grupo de respuesta
    batch_paired <- df_change %>%
      distinct(patient_id, moment, .keep_all = TRUE) %>%
      select(patient_id, moment, all_of(adjust_batch)) %>%
      mutate(across(all_of(adjust_batch), as.character)) %>%
      pivot_wider(names_from = moment, values_from = all_of(adjust_batch)) %>%
      mutate(Strata = paste(basal, pre_surgery, sep = "->")) %>%
      select(patient_id, Strata)
    set.seed(123)
    p_val_batch <- coin::pvalue(coin::wilcox_test(change ~ response | Strata,
                                                  data = df_paired %>%
                                                    left_join(batch_paired, by = "patient_id") %>%
                                                    group_by(Strata) %>%
                                                    filter(n_distinct(response) == 2) %>%
                                                    ungroup() %>%
                                                    mutate(Strata = factor(Strata)),
                                                  distribution = coin::approximate(nresample = 10000))) %>%
      as.numeric() %>%
      round(3)
    change_subtitle <- paste0(change_subtitle, "\nWilcoxon test stratified by ", tolower(adjust_batch), " (basal -> post-NAT), p = ", p_val_batch)}

  plot <- ggplot(df_paired, aes(x = response, y = change, fill = response)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = "grey10") +
    scale_fill_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    labs(
      title = title,
      x = "",
      y = y_label,
      subtitle = change_subtitle) +
    theme_classic() +
    theme(
      plot.title      = element_text(family = "Avenir Next", face = "bold", size = 15, hjust = 0.5),
      plot.subtitle   = element_text(family = "Avenir Next", face = "italic", size = 12, color = "grey40", hjust = 0.5),
      axis.title      = element_text(family = "Avenir Next", face = "bold", size = 13),
      axis.text.x     = element_text(family = "Avenir Next", size = 12, face = "bold"),
      axis.text.y     = element_text(family = "Avenir Next", size = 12),
      legend.position = "none")

  return(plot)}


plot_bacteroides_prevotella_ratio <- function(df, moment = NULL, adjust = NULL, adjust_method = "rq", adjust_batch = NULL, title = "Bacteroides / Prevotella Ratio") {
  df_plot <- df
  
  if (!is.null(moment) && "moment" %in% colnames(df) && moment %in% df$moment) {
    df_plot <- df %>% filter(moment == !!moment)}
  
  v_bad  <- na.omit(df_plot %>% filter(response == "Non-responders") %>% pull(log10_B_P_ratio))
  v_good <- na.omit(df_plot %>% filter(response == "Responders") %>% pull(log10_B_P_ratio))
  
  if (length(v_bad) > 0 && length(v_good) > 0) {
    wilcoxon <- wilcox.test(v_bad, v_good, paired = FALSE)
    p_format <- round(wilcoxon$p.value, 3)
    p_text <- paste0("Wilcoxon test, p = ", p_format)} 
  else {
    p_text <- "Wilcoxon test: N/A"}
  
  if(!is.null(adjust)){
    if(adjust_method == "stratified"){
      set.seed(123)
      ratio_strat_p_val <- coin::pvalue(coin::wilcox_test(as.formula(paste("log10_B_P_ratio ~ response |", adjust)),
                                                          data = df_plot %>%
                                                            drop_na(log10_B_P_ratio, all_of(adjust)) %>%
                                                            mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                   across(all_of(adjust), factor)),
                                                          distribution = coin::approximate(nresample = 10000))) %>%
        as.numeric() %>%
        round(3)
      p_text <- paste0(p_text, "\nWilcoxon test stratified by ", tolower(adjust), ", p = ", ratio_strat_p_val)
      if(!is.null(adjust_batch)){
        #Los estratos (adjust x adjust_batch) con un solo grupo de respuesta no aportan a la comparación y se quitan
        set.seed(123)
        ratio_strat_batch_p_val <- coin::pvalue(coin::wilcox_test(log10_B_P_ratio ~ response | Strata,
                                                                  data = df_plot %>%
                                                                    drop_na(log10_B_P_ratio, all_of(c(adjust, adjust_batch))) %>%
                                                                    mutate(response = factor(response, levels = c("Non-responders", "Responders")),
                                                                           Strata = interaction(factor(.data[[adjust]]), factor(.data[[adjust_batch]]), drop = TRUE)) %>%
                                                                    group_by(Strata) %>%
                                                                    filter(n_distinct(response) == 2) %>%
                                                                    ungroup() %>%
                                                                    mutate(Strata = droplevels(Strata)),
                                                                  distribution = coin::approximate(nresample = 10000))) %>%
          as.numeric() %>%
          round(3)
        p_text <- paste0(p_text, "\nWilcoxon test stratified by ", tolower(adjust), " + ", tolower(adjust_batch), ", p = ", ratio_strat_batch_p_val)}}
    else {
      set.seed(123)
      ratio_rq <- rq(as.formula(paste("log10_B_P_ratio ~ response +", adjust)),
                     data = df_plot %>% 
                       drop_na(log10_B_P_ratio, all_of(adjust)) %>% 
                       mutate(response = factor(response, levels = c("Non-responders", "Responders"))),
                     tau = 0.5)
      ratio_rq_p_val <- tidy(ratio_rq, se.type = "boot", R = 1000) %>%
        filter(term == "responseResponders") %>%
        pull(p.value) %>%
        round(3)
      p_text <- paste0(p_text, "\nQuantile regression adj. by ", tolower(adjust), ", p = ", ratio_rq_p_val)}}
  
  plot <- ggplot(df_plot, aes(x = response, y = log10_B_P_ratio, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4, color = "grey30") +
    geom_jitter(width = 0.15, alpha = 0.5, size = 2, color = "grey10") +
    scale_fill_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    labs(
      title = title, 
      x = "", 
      y = "log10(Bacteroides / Prevotella)", 
      subtitle = p_text) +
    theme_classic() +
    theme(
      plot.title      = element_text(family = "Avenir Next", face = "bold", size = 15, hjust = 0.5),
      plot.subtitle   = element_text(family = "Avenir Next", face = "italic", size = 12, color = "grey40", hjust = 0.5),
      axis.title      = element_text(family = "Avenir Next", face = "bold", size = 13),
      axis.text.x     = element_text(family = "Avenir Next", size = 12, face = "bold"),
      axis.text.y     = element_text(family = "Avenir Next", size = 12),
      legend.position = "none")
  
  return(plot)}



## 6.Differential Abundance Analysis - ANCOMBC2----

ancombc2_lfc_table <- function(df_sig, ps = NULL, group = "response", rank = "Genus") {
  if (is.null(df_sig) || nrow(df_sig) == 0) {
    return(knitr::asis_output("*No statistically significant results*"))}

  prev_cols <- grep("^Prev_Pct_", colnames(df_sig), value = TRUE)

  df <- df_sig %>%
    filter(!is.na(LFC)) %>%
    mutate(
      enriched_group = str_remove(Biomarker_Status, "^Enriched in "),
      prev_enriched = ifelse(enriched_group == str_remove(prev_cols[1], "^Prev_Pct_"), .data[[prev_cols[1]]], .data[[prev_cols[2]]]),
      prev_other    = ifelse(enriched_group == str_remove(prev_cols[1], "^Prev_Pct_"), .data[[prev_cols[2]]], .data[[prev_cols[1]]]),
      `LFC vs prevalence` = ifelse(prev_enriched >= prev_other, "Concordant", "Discordant"))

  #Fisher's exact test of the prevalence (presence > 0) between groups, only if the phyloseq object is given
  fisher_col <- NULL
  if (!is.null(ps)) {
    grupos <- str_remove(prev_cols, "^Prev_Pct_")
    sd_ps <- data.frame(sample_data(ps))
    otu_ps <- as(otu_table(ps), "matrix")
    if (!taxa_are_rows(ps)) otu_ps <- t(otu_ps)
    taxon_ps <- as.character(tax_table(ps)[, rank])
    df <- df %>%
      mutate(`Fisher p (prevalence)` = map_dbl(Taxon, function(tx) {
        presente <- colSums(otu_ps[taxon_ps %in% tx, , drop = FALSE]) > 0
        grupo <- sd_ps[colnames(otu_ps), group]
        keep <- grupo %in% grupos
        tabla <- table(factor(grupo[keep], levels = grupos), factor(presente[keep], levels = c(FALSE, TRUE)))
        fisher.test(tabla)$p.value}))
    fisher_col <- "Fisher p (prevalence)"}

  df <- df %>%
    select(Taxon, Biomarker = Biomarker_Status, LFC, `Q-value` = Q_val, all_of(prev_cols), all_of(fisher_col), `LFC vs prevalence`) %>%
    rename_with(~ paste0("Prevalence ", str_remove(.x, "^Prev_Pct_"), " (%)"), all_of(prev_cols)) %>%
    arrange(desc(abs(LFC)))
  
  if (nrow(df) == 0) {
    return(knitr::asis_output("*No statistically significant LFC results*"))}
  
  discordant_rows <- which(df$`LFC vs prevalence` == "Discordant")
  
  lfc_table <- df %>% 
    knitr::kable(digits = 4, booktabs = TRUE, format = "html") %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE,
      position = "center",
      font_size = 11)
  
  if (length(discordant_rows) > 0) {
    lfc_table <- lfc_table %>% 
      kableExtra::row_spec(discordant_rows, background = "#FCEFD2")}
  
  return(lfc_table)}


ancombc2_lfc_graph <- function(df_sig) {
  if (is.null(df_sig) || nrow(df_sig) == 0) {
    return(ggplot() + theme_void() + labs(subtitle = "No statistically significant results"))}
  
  df_plot <- df_sig %>%
    filter(!is.na(LFC)) %>%
    mutate(
      direct = ifelse(LFC > 0, "Positive LFC", "Negative LFC"),
      Taxon = fct_reorder(Taxon, abs(LFC), .desc = FALSE))
  
  if (nrow(df_plot) == 0) {
    return(ggplot() + theme_void() + labs(subtitle = "No statistically significant results"))}
  
  ggplot(df_plot, aes(x = Taxon, y = LFC, fill = direct)) +
    geom_bar(stat = "identity", width = 0.65, color = "black", alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
    coord_flip() + 
    scale_fill_manual(values = c("Negative LFC" = "#A51515", "Positive LFC" = "#1b9e77")) +
    theme_classic() +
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



ancombc2_str_zero_table <- function(df_sig) {
  if (is.null(df_sig) || nrow(df_sig) == 0) return(invisible())
  
  df <- df_sig %>% filter(is.na(LFC))
  
  if (nrow(df) == 0) {
    return(knitr::asis_output("*No structural zeros in this specific subset*"))}
  
  cols_to_select <- intersect(
    c("Taxon", "Biomarker_Status", "prevalence_good", "prevalence_bad", "prevalence_basal", "prevalence_pre_surgery"),
    colnames(df))
  
  df_clean <- df %>% select(all_of(cols_to_select))
  
  df_clean %>%
    knitr::kable(digits = 1, booktabs = TRUE, format = "html") %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE,
      position = "center",
      font_size = 11)}

#Comparación del modelo ajustado por sexo (principal) con el ajustado por sexo + batch (sensibilidad)
#Se muestran los taxones significativos (diff) en al menos uno de los dos modelos
#Las filas significativas solo en uno de los modelos se resaltan
ancombc2_batch_table <- function(ancom_sex, ancom_batch, ps, rank = "Genus", target = "responseResponders") {

  tax_df <- data.frame(tax_table(ps)) %>%
    rownames_to_column("taxon") %>%
    select(taxon, Taxon = all_of(rank))

  df <- inner_join(
    ancom_sex$res %>% select(taxon, lfc_sex = all_of(paste0("lfc_", target)), q_sex = all_of(paste0("q_", target)), diff_sex = all_of(paste0("diff_", target))),
    ancom_batch$res %>% select(taxon, lfc_batch = all_of(paste0("lfc_", target)), q_batch = all_of(paste0("q_", target)), diff_batch = all_of(paste0("diff_", target))),
    by = "taxon") %>%
    left_join(tax_df, by = "taxon") %>%
    filter(diff_sex | diff_batch) %>%
    mutate(`Significant in` = case_when(
      diff_sex & diff_batch ~ "Both",
      diff_sex ~ "Sex only",
      TRUE ~ "Sex + Batch only"),
      `Significant in` = factor(`Significant in`, levels = c("Both", "Sex only", "Sex + Batch only"))) %>%
    arrange(`Significant in`, desc(abs(lfc_sex))) %>%
    select(Taxon, `LFC` = lfc_sex, `Q-value` = q_sex, `LFC ` = lfc_batch, `Q-value ` = q_batch, `Significant in`)

  if (nrow(df) == 0) {
    return(knitr::asis_output("*No statistically significant results*"))}

  rows_one_model <- which(df$`Significant in` != "Both")

  batch_table <- df %>%
    knitr::kable(digits = 4, booktabs = TRUE, format = "html") %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE,
      position = "center",
      font_size = 11) %>%
    kableExtra::add_header_above(c(" " = 1, "Adjusted by sex" = 2, "Adjusted by sex + batch" = 2, " " = 1))

  if (length(rows_one_model) > 0) {
    batch_table <- batch_table %>%
      kableExtra::row_spec(rows_one_model, background = "#FCEFD2")}

  return(batch_table)}

#Gráfico de LFC de ANCOM-BC2 con el modelo ajustado por sexo + batch
#model = "both": taxones significativos (diff) en los dos modelos (sexo y sexo + batch); se muestra el LFC del modelo ajustado por sexo + batch
#model = "batch": taxones significativos en el modelo ajustado por sexo + batch; se muestra su LFC
#Ordenados por LFC: primero los positivos (el mayor arriba) y después los negativos
ancombc2_lfc_graph_batch <- function(ancom_sex, ancom_batch, ps, model = "both", rank = "Genus", target = "responseResponders", df_sig = NULL, group = "response", title = "") {

  tax_df <- data.frame(tax_table(ps)) %>%
    rownames_to_column("taxon") %>%
    select(taxon, Taxon = all_of(rank))

  df_plot <- inner_join(
    ancom_sex$res %>% select(taxon, lfc_sex = all_of(paste0("lfc_", target)), diff_sex = all_of(paste0("diff_", target))),
    ancom_batch$res %>% select(taxon, lfc_batch = all_of(paste0("lfc_", target)), diff_batch = all_of(paste0("diff_", target))),
    by = "taxon") %>%
    left_join(tax_df, by = "taxon")

  if (model == "both") {
    df_plot <- df_plot %>%
      filter(diff_sex & diff_batch) %>%
      mutate(LFC = lfc_batch)
    subtitle_text <- "Significant adjusting by sex and by sex + batch\nLFC adjusted by sex + batch"
  } else {
    df_plot <- df_plot %>%
      filter(diff_batch) %>%
      mutate(LFC = lfc_batch)
    subtitle_text <- "Significant adjusting by sex + batch"}

  #Con df_sig (process_ancombc2 del modelo sexo + batch): mismo cálculo que ancombc2_lfc_table.
  #Negrita: prevalencia (presencia > 0) distinta entre grupos (Fisher p < 0.05)
  #Rojo: LFC y prevalencia discordantes (el grupo enriquecido según el LFC no es el de mayor prevalencia)
  if (!is.null(df_sig)) {
    prev_cols <- grep("^Prev_Pct_", colnames(df_sig), value = TRUE)
    grupos <- str_remove(prev_cols, "^Prev_Pct_")
    sd_ps <- data.frame(sample_data(ps))
    otu_ps <- as(otu_table(ps), "matrix")
    if (!taxa_are_rows(ps)) otu_ps <- t(otu_ps)
    taxon_ps <- as.character(tax_table(ps)[, rank])
    prev_df <- df_sig %>%
      filter(!is.na(LFC)) %>%
      mutate(
        enriched_group = str_remove(Biomarker_Status, "^Enriched in "),
        prev_enriched = ifelse(enriched_group == grupos[1], .data[[prev_cols[1]]], .data[[prev_cols[2]]]),
        prev_other    = ifelse(enriched_group == grupos[1], .data[[prev_cols[2]]], .data[[prev_cols[1]]]),
        concordance   = ifelse(prev_enriched >= prev_other, "Concordant", "Discordant"),
        fisher_p = map_dbl(Taxon, function(tx) {
          presente <- colSums(otu_ps[taxon_ps %in% tx, , drop = FALSE]) > 0
          grupo <- sd_ps[colnames(otu_ps), group]
          keep <- grupo %in% grupos
          tabla <- table(factor(grupo[keep], levels = grupos), factor(presente[keep], levels = c(FALSE, TRUE)))
          fisher.test(tabla)$p.value})) %>%
      select(Taxon, concordance, fisher_p)
    df_plot <- df_plot %>% left_join(prev_df, by = "Taxon")}

  df_plot <- df_plot %>%
    arrange(LFC) %>%
    mutate(
      direct = factor(ifelse(LFC > 0, "Positive LFC", "Negative LFC"), levels = c("Positive LFC", "Negative LFC")),
      Taxon = factor(Taxon, levels = unique(Taxon)))

  if (nrow(df_plot) == 0) {
    return(ggplot() + theme_void() + labs(subtitle = "No statistically significant results"))}

  lfc_plot <- ggplot(df_plot, aes(x = Taxon, y = LFC, fill = direct)) +
    geom_bar(stat = "identity", width = 0.65, color = "black", alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
    coord_flip() +
    scale_fill_manual(values = c("Positive LFC" = "#E69F00", "Negative LFC" = "#0072B2")) +
    theme_classic() +
    labs(
      title = title,
      subtitle = subtitle_text,
      x = "Taxon",
      y = "Log Fold Change (LFC)",
      fill = "Direction of change") +
    theme(
      plot.title      = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
      plot.subtitle   = element_text(family = "Avenir Next", face = "italic", size = 9, color = "grey40", hjust = 0.5),
      axis.title      = element_text(family = "Avenir Next", face = "bold", size = 10),
      axis.text.x     = element_text(family = "Avenir Next", size = 9),
      axis.text.y     = element_text(family = "Avenir Next", face = "italic", size = 9, color = "black"),
      legend.title    = element_text(family = "Avenir Next", face = "bold", size = 9),
      legend.text     = element_text(family = "Avenir Next", size = 8),
      legend.position = "bottom")

  if (!is.null(df_sig)) {
    #Etiquetas en HTML (ggtext): cursiva siempre, negrita si Fisher p < 0.05, rojo si es discordante
    etiquetas <- df_plot %>%
      mutate(label = paste0("<i>", Taxon, "</i>"),
             label = ifelse(!is.na(fisher_p) & fisher_p < 0.05, paste0("<b>", label, "</b>"), label),
             label = ifelse(!is.na(concordance) & concordance == "Discordant", paste0("<span style='color:#D7191C'>", label, "</span>"), label))
    lfc_plot <- lfc_plot +
      scale_x_discrete(labels = setNames(etiquetas$label, as.character(etiquetas$Taxon))) +
      theme(axis.text.y = ggtext::element_markdown(family = "Avenir Next", face = "plain", size = 9, color = "black"))}

  return(lfc_plot)}



ancombc2_box_plot <- function(ancom_obj, df_sig, ps_obj, values = "relative", title = "") {
  if (is.null(df_sig) || !is.data.frame(df_sig) || nrow(df_sig) == 0) return(invisible())
  
  df_sig_clean <- df_sig %>% filter(!is.na(Taxon))
  if (nrow(df_sig_clean) == 0) return(invisible())
  
  if (!"LFC" %in% colnames(df_sig_clean)) {
    df_sig_clean$LFC <- 0}
  
  tax_df <- data.frame(tax_table(ps_obj)) %>% 
    rownames_to_column("OTU")
  
  col_especie <- colnames(tax_df)[grep("^species$", colnames(tax_df), ignore.case = TRUE)]
  col_genero  <- colnames(tax_df)[grep("^genus$", colnames(tax_df), ignore.case = TRUE)]
  col_familia <- colnames(tax_df)[grep("^family$", colnames(tax_df), ignore.case = TRUE)]
  col_orden   <- colnames(tax_df)[grep("^order$", colnames(tax_df), ignore.case = TRUE)]
  col_clase   <- colnames(tax_df)[grep("^class$", colnames(tax_df), ignore.case = TRUE)]
  col_filo    <- colnames(tax_df)[grep("^phylum$", colnames(tax_df), ignore.case = TRUE)]
  
  # 1. Unir primero los significativos (nombre completo con sufijo, como en df_sig) con su OTU y LFC
  sig_taxa <- tax_df %>%
    mutate(Taxon_Base = case_when(
      length(col_especie) > 0 & !is.na(.data[[col_especie[1]]]) ~ .data[[col_especie[1]]],
      length(col_genero) > 0  & !is.na(.data[[col_genero[1]]])  ~ .data[[col_genero[1]]],
      length(col_familia) > 0 & !is.na(.data[[col_familia[1]]]) ~ .data[[col_familia[1]]],
      length(col_orden) > 0   & !is.na(.data[[col_orden[1]]])   ~ .data[[col_orden[1]]],
      length(col_clase) > 0   & !is.na(.data[[col_clase[1]]])   ~ .data[[col_clase[1]]],
      length(col_filo) > 0    & !is.na(.data[[col_filo[1]]])    ~ .data[[col_filo[1]]],
      TRUE ~ OTU)) %>%
    select(OTU, Taxon_Base) %>%
    inner_join(df_sig_clean %>% select(Taxon, LFC) %>% distinct(Taxon, .keep_all = TRUE), 
               by = c("Taxon_Base" = "Taxon")) %>%
    bind_rows(
      tax_df %>% 
        select(OTU) %>%
        inner_join(df_sig_clean %>% select(Taxon, LFC) %>% distinct(Taxon, .keep_all = TRUE), 
                   by = c("OTU" = "Taxon")) %>%
        mutate(Taxon_Base = OTU)) %>%
    distinct(OTU, .keep_all = TRUE)
  
  # 2. Limpiar los nombres después, solo para el título de cada panel
  sig_taxa <- sig_taxa %>%
    mutate(
      Taxon_Clean = Taxon_Base %>%
        str_remove_all("\\s*\\([^\\)]+\\)") %>%
        str_remove_all("_[A-Z]{1,2}(_[0-9]+)?(?=\\s|$)") %>%
        str_squish(),
      Taxon_Clean = ifelse(duplicated(Taxon_Clean) | duplicated(Taxon_Clean, fromLast = TRUE), Taxon_Base, Taxon_Clean),
      LFC_Orden = replace_na(LFC, 0),
      Taxon_Label = ifelse(is.na(LFC), Taxon_Clean, paste0(Taxon_Clean, "\nLFC = ", sprintf("%+.2f", LFC))))
  
  # 3. Valores a graficar de los significativos en todas las muestras:
  #    "relative": abundancia relativa (%), incluidos los ceros
  #    "bias_corrected": log-abundancia corregida por sesgo de ANCOMBC2 (valores en los que se basa el modelo; NA cuando la cuenta es 0)
  if (values == "bias_corrected") {
    otu_mat <- as.matrix(ancom_obj$bias_correct_log_table)
  } else {
    ps_rel <- transform_sample_counts(ps_obj, function(x) 100 * x / sum(x))
    otu_mat <- as(otu_table(ps_rel), "matrix")
    if (!taxa_are_rows(ps_rel)) otu_mat <- t(otu_mat)}
  
  metadata <- data.frame(sample_data(ps_obj)) %>% rownames_to_column("sample.id")
  
  df_plot <- otu_mat[intersect(sig_taxa$OTU, rownames(otu_mat)), , drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("OTU") %>%
    pivot_longer(-OTU, names_to = "sample.id", values_to = "Abundance") %>%
    left_join(sig_taxa %>% select(OTU, Taxon_Label, LFC_Orden), by = "OTU") %>%
    left_join(metadata, by = "sample.id") %>%
    filter(!is.na(response)) %>%
    mutate(
      Taxon = forcats::fct_reorder(Taxon_Label, abs(LFC_Orden), .desc = TRUE),
      response = as.factor(response))
  
  if (nrow(df_plot) == 0) {
    message(paste("[ANCOMBC2 Boxplot]", title))
    return(
      ggplot() + 
        annotate("text", x = 0.5, y = 0.5, 
                 label = paste("No hay abundancias para mostrar en:", title),
                 size = 4, fontface = "italic", color = "gray30") +
        theme_void())}
  
  # 4. Prevalencia por grupo (muestras con la bacteria / total del grupo), encima de cada caja
  df_prev <- df_plot %>%
    group_by(Taxon, response) %>%
    summarize(
      n_present = if (values == "bias_corrected") sum(!is.na(Abundance)) else sum(Abundance > 0),
      n_total = n(),
      .groups = "drop") %>%
    mutate(label = paste0(n_present, "/", n_total, " (", round(100 * n_present / n_total), "%)"))
  
  if (values == "bias_corrected") {
    y_scale <- scale_y_continuous(labels = scales::label_number(style_negative = "hyphen"), expand = expansion(mult = c(0.05, 0.2)))
    plot_subtitle <- "ANCOMBC2 bias-corrected log abundances (values used by the model; samples without the taxon are not shown)\nNumbers above each box: samples in which the taxon is present / total samples of the group"
    y_title <- "Bias-corrected log abundance"
  } else {
    y_scale <- scale_y_continuous(
      trans = scales::pseudo_log_trans(sigma = 1e-3, base = 10),
      breaks = c(0, 0.001, 0.01, 0.1, 1, 10, 100),
      labels = c("0", "0.001", "0.01", "0.1", "1", "10", "100"),
      expand = expansion(mult = c(0.05, 0.2)))
    plot_subtitle <- "Relative abundance (%) across individual samples, pseudo-log scale\nNumbers above each box: samples in which the taxon is present / total samples of the group"
    y_title <- "Relative abundance (%)"}
  
  ggplot(df_plot %>% filter(!is.na(Abundance)), aes(x = response, y = Abundance, fill = response)) +
    geom_boxplot(alpha = 0.4, outlier.shape = NA, color = "grey30", linewidth = 0.4) +
    geom_jitter(aes(color = response), width = 0.18, height = 0, alpha = 0.5, size = 1.2) +
    geom_text(data = df_prev, aes(x = response, y = Inf, label = label, color = response),
              inherit.aes = FALSE, vjust = 1.4, size = 2.4, family = "Avenir Next", fontface = "bold", show.legend = FALSE) +
    facet_wrap(~Taxon, scales = "free_y", ncol = 4) + 
    y_scale +
    theme_bw() +
    scale_fill_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    scale_color_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    labs(
      title = paste("Abundance Validation:", title),
      subtitle = plot_subtitle,
      x = NULL, 
      y = y_title) +
    theme(
      plot.title        = element_text(family = "Avenir Next", face = "bold", size = 12),
      plot.subtitle     = element_text(family = "Avenir Next", face = "italic", size = 9, color = "grey40"),
      strip.text        = element_text(family = "Avenir Next", face = "bold.italic", size = 8, color = "grey10"),
      strip.background  = element_rect(fill = "whitesmoke", color = "grey80"),
      axis.text.x       = element_text(family = "Avenir Next", angle = 45, hjust = 1, size = 8, color = "black"),
      axis.text.y       = element_text(family = "Avenir Next", size = 8),
      panel.grid.minor  = element_blank(),
      legend.position   = "bottom")}
ancombc2_heatmap <- function(ancom_obj, df_sig, ps_obj, title = "") {
  if (is.null(df_sig) || nrow(df_sig) == 0) return(invisible())
  
  mat_log <- as.data.frame(ancom_obj$bias_correct_log_table) %>% rownames_to_column("OTU")
  
  tax_df <- data.frame(tax_table(ps_obj)) %>% rownames_to_column("OTU")
  col_especie <- colnames(tax_df)[grep("^species$", colnames(tax_df), ignore.case = TRUE)]
  col_genero  <- colnames(tax_df)[grep("^genus$", colnames(tax_df), ignore.case = TRUE)]
  col_familia <- colnames(tax_df)[grep("^family$", colnames(tax_df), ignore.case = TRUE)]
  
  tax_df <- tax_df %>%
    mutate(Taxon_Base = case_when(
      length(col_especie) > 0 & !is.na(.data[[col_especie[1]]]) ~ .data[[col_especie[1]]],
      length(col_genero) > 0  & !is.na(.data[[col_genero[1]]])  ~ .data[[col_genero[1]]],
      length(col_familia) > 0 & !is.na(.data[[col_familia[1]]]) ~ .data[[col_familia[1]]],
      TRUE ~ OTU)) %>%
    mutate(Taxon = paste0(Taxon_Base, " (", OTU, ")"))
  
  metadata <- data.frame(sample_data(ps_obj)) %>% rownames_to_column("sample.id")
  
  df_heatmap <- mat_log %>%
    left_join(tax_df %>% select(OTU, Taxon), by = "OTU") %>%
    filter(Taxon %in% df_sig$Taxon) %>%
    select(-OTU) %>%
    pivot_longer(-Taxon, names_to = "sample.id", values_to = "LogAbund") %>%
    left_join(metadata %>% select(sample.id, response), by = "sample.id") %>%
    filter(!is.na(response)) %>%
    group_by(Taxon) %>%
    mutate(Z_score = (LogAbund - mean(LogAbund, na.rm = TRUE)) / sd(LogAbund, na.rm = TRUE)) %>%
    ungroup()
  
  ggplot(df_heatmap, aes(x = sample.id, y = Taxon, fill = Z_score)) +
    geom_tile(color = "white", linewidth = 0.1) +
    scale_fill_gradient2(
      low = "#2b5c8f", mid = "white", high = "#A51515", 
      midpoint = 0, name = "Z-score") +
    facet_grid(~response, scales = "free_x", space = "free_x") +
    labs(
      title = paste("Heatmap de Marcadores ANCOM-BC2:", title),
      subtitle = "Abundancias corregidas estandarizadas por taxón (Z-score)",
      x = "Muestras", y = NULL) +
    theme_minimal() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(family = "Avenir Next", size = 8, face = "italic"),
      strip.text = element_text(family = "Avenir Next", face = "bold", size = 9),
      panel.grid = element_blank())}


## 7.PICRUSt2 functional metagenome prediction----

picrust_table <- function(df_picrust_sig) {
  if (is.null(df_picrust_sig) || nrow(df_picrust_sig) == 0) {
    return(knitr::asis_output("*No statistically significant metabolic pathways found*"))}
  
  df_clean <- df_picrust_sig %>%
    filter(!is.na(LFC)) %>%
    select(
      `Predicted MetaCyc Pathway` = Description,
      `Functional Status` = Biomarker_Status,
      LFC,
      `Q-value` = Q_val) %>%
    arrange(desc(abs(LFC)))
  
  if (nrow(df_clean) == 0) {
    return(knitr::asis_output("*No statistically significant metabolic pathways found*"))}
  
  df_clean %>% 
    kable(digits = 4, booktabs = TRUE, format = "html", align = "llcc") %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE, position = "center", font_size = 11) %>%
    kableExtra::row_spec(0, bold = TRUE, background = "whitesmoke")}


kegg_table <- function(df_kegg_sig, level = "KO") {
  if (is.null(df_kegg_sig) || nrow(df_kegg_sig) == 0) {
    return(knitr::asis_output("*No statistically significant KEGG functions found*"))}
  
  if (level == "KO") {
    df_clean <- df_kegg_sig %>%
      filter(!is.na(LFC)) %>%
      select(
        `KO Code` = KO_Id,
        `KO Description` = Description,
        `KEGG Level 1` = Kingdom,
        `Functional Status` = Biomarker_Status,
        LFC,
        `Q-value` = Q_val)}
  
  if (level == "level2") {
    df_clean <- df_kegg_sig %>%
      filter(!is.na(LFC)) %>%
      select(
        `KEGG Level 2` = Phylum,
        `Functional Status` = Biomarker_Status,
        LFC,
        `Q-value` = Q_val)}
  
  if (level == "level3") {
    df_clean <- df_kegg_sig %>%
      filter(!is.na(LFC)) %>%
      select(
        `KEGG Level 2` = Phylum,
        `KEGG Level 3` = Class,
        `Functional Status` = Biomarker_Status,
        LFC,
        `Q-value` = Q_val)}
  
  df_clean <- df_clean %>%
    arrange(desc(abs(LFC)))
  
  if (nrow(df_clean) == 0) {
    return(knitr::asis_output("*No statistically significant KEGG functions found*"))}
  
  df_clean %>% 
    kable(digits = 4, booktabs = TRUE, format = "html") %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE, position = "center", font_size = 11) %>%
    kableExtra::row_spec(0, bold = TRUE, background = "whitesmoke")}


#Tabla exploratoria: funciones con menor p nominal, para cuando ninguna es significativa tras FDR
picrust_top_table <- function(ancom_picrust_obj, ps_picrust_obj, desc_rank = "Species", feature_label = "Predicted MetaCyc Pathway", show_id = FALSE, n = 10, caption = "") {
  df_res <- ancom_picrust_obj$res

  col_lfc <- colnames(df_res)[grepl("^lfc_response", colnames(df_res)) & !grepl("Sex", colnames(df_res))][1]
  suffix  <- sub("^lfc_", "", col_lfc)

  dictionaire <- data.frame(tax_table(ps_picrust_obj)) %>%
    rownames_to_column("Feature_ID") %>%
    select(Feature_ID, Description = !!sym(desc_rank))

  df_clean <- df_res %>%
    select(
      Feature_ID = taxon,
      LFC = !!sym(col_lfc),
      SE = !!sym(paste0("se_", suffix)),
      P_val = !!sym(paste0("p_", suffix)),
      Q_val = !!sym(paste0("q_", suffix))) %>%
    left_join(dictionaire, by = "Feature_ID") %>%
    mutate(
      Description = ifelse(Description == "NA" | is.na(Description), Feature_ID, Description),
      Description = ifelse(show_id & Description != Feature_ID, paste0(Feature_ID, ": ", Description), Description),
      Direction =ifelse(LFC > 0, "Higher in Responders", "Higher in Non-responders")) %>%
    arrange(P_val) %>%
    slice_head(n = n) %>%
    select(
      !!feature_label := Description,
      Direction,
      LFC,
      SE,
      `P-value` = P_val,
      `Q-value` = Q_val)

  df_clean %>%
    kable(digits = 4, booktabs = TRUE, format = "html", align = "llcccc", caption = caption) %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE, position = "center", font_size = 11) %>%
    kableExtra::row_spec(0, bold = TRUE, background = "whitesmoke")}


picrust_table_supercategory <- function(df_picrust_sig) {
  if (is.null(df_picrust_sig) || nrow(df_picrust_sig) == 0) {
    return(knitr::asis_output("*No statistically significant metabolic pathways found*"))}
  
  if (!"Supercategory" %in% colnames(df_picrust_sig)) {
    df_picrust_sig$Supercategory <- "Unclassified Supercategory"}
  
  df_clean <- df_picrust_sig %>%
    filter(!is.na(LFC)) %>%
    select(
      `MetaCyc Supercategory`  = Supercategory,
      `Predicted Pathway Name` = Description,
      `MetaCyc Code`           = Pathway,
      `Functional Status`      = Biomarker_Status,
      LFC,
      `Q-value`                = Q_val) %>%
    arrange(`MetaCyc Supercategory`, desc(abs(LFC)))
  
  if (nrow(df_clean) == 0) {
    return(knitr::asis_output("*No statistically significant metabolic pathways found*"))}
  
  df_clean %>% 
    kable(digits = 4, booktabs = TRUE, format = "html", align = "lllcc") %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE, position = "center", font_size = 11) %>%
    kableExtra::collapse_rows(columns = 1, valign = "middle") %>%
    kableExtra::row_spec(0, bold = TRUE, background = "whitesmoke")}



plot_picrust_lfc <- function(df_picrust_sig, title = "") {
  if (is.null(df_picrust_sig) || nrow(df_picrust_sig) == 0) return(invisible())
  
  df_plot <- df_picrust_sig %>%
    filter(!is.na(LFC)) %>%
    mutate(
      Enrichment = ifelse(LFC > 0, "Responders", "Non-responders"),
      Description = forcats::fct_reorder(Description, LFC, .desc = FALSE))
  
  if (nrow(df_plot) == 0) return(invisible())
  
  ggplot(df_plot, aes(x = LFC, y = Description, fill = Enrichment)) +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40", linewidth = 0.5) +
    geom_bar(stat = "identity", width = 0.75, color = "grey30", linewidth = 0.2) +
    scale_fill_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    labs(
      title = title,
      subtitle = "MetaCyc predicted pathways ranked by Log-Fold Change effect size (FDR q < 0.05)",
      x = "Log-Fold Change (LFC)",
      y = NULL,
      fill = "Enriched in:") +
    theme_minimal() +
    theme(
      plot.title       = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
      plot.subtitle    = element_text(family = "Avenir Next", face = "italic", size = 9, color = "grey40", hjust = 0.5),
      axis.text.y      = element_text(family = "Avenir Next", face = "bold", size = 8, color = "black"),
      axis.text.x      = element_text(family = "Avenir Next", size = 9),
      axis.title.x     = element_text(family = "Avenir Next", face = "bold", size = 10),
      panel.grid.minor = element_blank(),
      legend.text      = element_text(family = "Avenir Next", size = 9),
      legend.title     = element_text(family = "Avenir Next", face = "bold", size = 9),
      legend.position  = "bottom")}



plot_picrust_lfc_supercategory <- function(df_picrust_sig, title = "") {
  if (is.null(df_picrust_sig) || nrow(df_picrust_sig) == 0) return(invisible())
  
  if (!"Supercategory" %in% colnames(df_picrust_sig)) return(invisible())
  
  df_plot <- df_picrust_sig %>%
    filter(!is.na(LFC)) %>%
    filter(Supercategory != "Unclassified Function" & !is.na(Supercategory)) %>%
    mutate(
      Enrichment = ifelse(LFC > 0, "Responders", "Non-responders"),
      Description = forcats::fct_reorder(Description, LFC, .desc = FALSE))
  
  if (nrow(df_plot) == 0) return(invisible())
  
  ggplot(df_plot, aes(x = LFC, y = Description, fill = Enrichment)) +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40", linewidth = 0.5) +
    geom_bar(stat = "identity", width = 0.75, color = "grey30", linewidth = 0.2) +
    facet_grid(Supercategory ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    labs(
      title = title,
      subtitle = "MetaCyc predicted pathways grouped by Supercategory",
      x = "Log-Fold Change (LFC)",
      y = NULL,
      fill = "Enriched in:") +
    theme_minimal() +
    theme(
      plot.title       = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
      plot.subtitle    = element_text(family = "Avenir Next", face = "italic", size = 9, color = "grey40", hjust = 0.5),
      strip.text.y     = element_text(family = "Avenir Next", face = "bold", size = 7, angle = 0),
      strip.background = element_rect(fill = "whitesmoke", color = "grey80"),
      axis.text.y      = element_text(family = "Avenir Next", size = 8, color = "black"),
      axis.text.x      = element_text(family = "Avenir Next", size = 9),
      axis.title.x     = element_text(family = "Avenir Next", face = "bold", size = 10),
      panel.grid.minor = element_blank(),
      legend.position  = "bottom")}




plot_picrust_boxplots <- function(ancom_picrust_obj, df_picrust_sig, ps_picrust_obj, title = "") {
  if (is.null(df_picrust_sig) || nrow(df_picrust_sig) == 0) return(invisible())
  
  otu_mat <- as.data.frame(ancom_picrust_obj$bias_correct_log_table) %>% 
    rownames_to_column("Feature_ID")
  
  metadata <- data.frame(sample_data(ps_picrust_obj)) %>% 
    rownames_to_column("sample.id")
  
  map_df <- df_picrust_sig %>%
    mutate(Feature_ID = if("Pathway" %in% colnames(.)) Pathway else KO_Id) %>%
    select(Feature_ID, Description, LFC) %>%
    distinct()
  
  df_plot <- otu_mat %>%
    filter(Feature_ID %in% map_df$Feature_ID) %>%
    left_join(map_df, by = "Feature_ID") %>%
    select(-Feature_ID) %>%
    pivot_longer(-c(Description, LFC), names_to = "sample.id", values_to = "Abundance") %>%
    left_join(metadata, by = "sample.id") %>%
    filter(!is.na(response)) %>%
    mutate(
      LFC_Orden = replace_na(LFC, 0),
      Description = forcats::fct_reorder(Description, abs(LFC_Orden), .desc = TRUE),
      response = as.factor(response))
  
  if (nrow(df_plot) == 0) return(invisible())
  
  ggplot(df_plot, aes(x = response, y = Abundance, fill = response)) +
    geom_boxplot(alpha = 0.4, outlier.shape = NA, color = "grey30", linewidth = 0.4) +
    geom_jitter(aes(color = response), width = 0.18, alpha = 0.5, size = 1.2) +
    facet_wrap(~Description, scales = "free_y", ncol = 3) + 
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
    theme_bw() +
    scale_fill_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    scale_color_manual(values = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")) +
    labs(
      title = paste("Functional Description Validation:", title),
      subtitle = "Bias-corrected predicted pathways abundances | Ranked by effect size",
      x = NULL, y = "Bias-Corrected Abundance") +
    theme(
      plot.title       = element_text(family = "Avenir Next", face = "bold", size = 12, hjust = 0.5),
      plot.subtitle    = element_text(family = "Avenir Next", face = "italic", size = 9, color = "grey40", hjust = 0.5),
      strip.text       = element_text(family = "Avenir Next", face = "bold", size = 8, color = "grey10"),
      strip.background = element_rect(fill = "whitesmoke", color = "grey80"),
      axis.text.x      = element_text(family = "Avenir Next", size = 9, color = "black"),
      axis.text.y      = element_text(family = "Avenir Next", size = 8),
      panel.grid.minor = element_blank(),
      legend.position  = "none")}



plot_picrust_heatmap <- function(ps_picrust_obj, title = "") {
  otu_mat_raw <- as.matrix(otu_table(ps_picrust_obj))
  if (!taxa_are_rows(ps_picrust_obj)) otu_mat_raw <- t(otu_mat_raw)
  
  otu_mat_raw[!is.finite(otu_mat_raw)] <- 0
  
  row_vars <- apply(otu_mat_raw, 1, var, na.rm = TRUE)
  otu_mat_clean <- otu_mat_raw[row_vars > 0, , drop = FALSE]
  
  if (nrow(otu_mat_clean) == 0) return(invisible())
  
  metadata <- data.frame(sample_data(ps_picrust_obj))
  annot_col <- metadata %>% 
    select(Response = response) %>% 
    filter(Response %in% c("Responders", "Non-responders"))
  
  otu_mat_clean <- otu_mat_clean[, rownames(annot_col), drop = FALSE]
  
  pheatmap(
    mat           = otu_mat_clean,
    cluster_rows  = TRUE, 
    cluster_cols  = TRUE,
    scale         = "row", 
    annotation_col = annot_col,
    annotation_colors = list(Response = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")),
    show_colnames = FALSE,         
    show_rownames = FALSE,        
    color         = colorRampPalette(c("#313695", "#f4f4f4", "#a50026"))(100), 
    main          = paste("Global Functional Metagenome (All Pathways):", title),
    fontfamily    = "Avenir Next")}



plot_picrust_sig_heatmap <- function(ancom_picrust_obj, df_picrust_sig, ps_picrust_obj, title = "") {
  if (is.null(df_picrust_sig) || nrow(df_picrust_sig) == 0) return(invisible())
  
  otu_mat <- as.data.frame(ancom_picrust_obj$bias_correct_log_table) %>% 
    rownames_to_column("Feature_ID")
  
  map_df <- df_picrust_sig %>%
    mutate(Feature_ID = if("Pathway" %in% colnames(.)) Pathway else KO_Id) %>%
    select(Feature_ID, Description) %>%
    distinct()
  
  df_filtered <- otu_mat %>%
    filter(Feature_ID %in% map_df$Feature_ID) %>%
    left_join(map_df, by = "Feature_ID") %>%
    select(-Feature_ID) %>%
    column_to_rownames("Description")
  
  if (nrow(df_filtered) == 0) return(invisible())
  
  mat_data <- as.matrix(df_filtered)
  mat_data[!is.finite(mat_data)] <- 0
  
  mat_data <- mat_data[apply(mat_data, 1, var, na.rm = TRUE) > 0, , drop = FALSE]
  if (nrow(mat_data) == 0) return(invisible())
  
  metadata <- data.frame(sample_data(ps_picrust_obj))
  annot_col <- metadata %>% 
    select(Response = response) %>% 
    filter(Response %in% c("Responders", "Non-responders"))
  
  cols_validas <- intersect(colnames(mat_data), rownames(annot_col))
  mat_data <- mat_data[, cols_validas, drop = FALSE]
  annot_col <- annot_col[cols_validas, , drop = FALSE]
  
  pheatmap(
    mat           = mat_data,
    cluster_rows  = TRUE,
    cluster_cols  = TRUE,         
    scale         = "row", 
    annotation_col = annot_col,
    annotation_colors = list(Response = c("Non-responders" = "#A51515", "Responders" = "#1b9e77")),
    show_colnames = FALSE,         
    show_rownames = TRUE,         
    color         = colorRampPalette(c("#313695", "#f4f4f4", "#a50026"))(100), 
    main          = paste("Significant Predicted Pathways:", title),
    fontsize_row  = 7.5,          
    fontfamily    = "Avenir Next")}




#Data integration----
#AUC (Mann-Whitney) de una puntuación frente a un resultado 0/1
auc_value <- function(score, y) {
  r  <- rank(score)
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)}


#Predictor lineal de un modelo logistf en datos nuevos
firth_lp <- function(model, newdata) {
  X <- model.matrix(delete.response(terms(model$formula)), newdata)
  rowSums(sweep(X, 2, coef(model), "*"))}


#Regresión logística de Firth + validación interna (LOOCV y optimismo por bootstrap)
firth_model_eval <- function(df, vars, outcome = "good", time_point = "", B = 500, seed = 123) {
  df_model <- df %>% 
    drop_na(all_of(c(outcome, vars))) %>% 
    as.data.frame()
  formula_model <- reformulate(vars, outcome)
  y <- df_model[[outcome]]
  
  model <- logistf(formula_model, data = df_model)
  model_null <- logistf(reformulate("1", outcome), data = df_model)
  auc_app <- auc_value(firth_lp(model, df_model), y)
  
  lp_loocv <- sapply(seq_len(nrow(df_model)), function(i) {
    model_i <- logistf(formula_model, data = df_model[-i, ], pl = FALSE)
    firth_lp(model_i, df_model[i, , drop = FALSE])})
  
  #Las muestras bootstrap en las que el modelo no se puede ajustar (p. ej. una variable binaria constante) se excluyen (NA)
  set.seed(seed)
  optimism <- replicate(B, {
    idx <- sample(nrow(df_model), replace = TRUE)
    tryCatch({
      model_b <- logistf(formula_model, data = df_model[idx, ], pl = FALSE)
      auc_value(firth_lp(model_b, df_model[idx, ]), y[idx]) - auc_value(firth_lp(model_b, df_model), y)},
      error = function(e) NA)})
  
  coefs <- data.frame(
    Variable = names(coef(model))[-1],
    OR       = exp(coef(model)[-1]),
    OR_low   = exp(model$ci.lower[-1]),
    OR_high  = exp(model$ci.upper[-1]),
    P_val    = model$prob[-1])
  
  list(
    model       = model,
    data        = df_model,
    lp          = firth_lp(model, df_model),
    time_point  = time_point,
    vars        = vars,
    n           = nrow(df_model),
    n_good      = sum(y),
    coefs       = coefs,
    p_lr        = anova(model_null, model)$pval,
    auc         = auc_app,
    auc_loocv   = auc_value(lp_loocv, y),
    auc_optcorr = auc_app - mean(optimism, na.rm = TRUE),
    n_boot_failed = sum(is.na(optimism)))}


#Tabla de modelos de Firth (una fila por variable)
#auc_min: si no es NULL, resalta en verde los modelos con AUC optimism-corrected > auc_min y todas las variables con p < 0.05
firth_models_table <- function(models_list, var_labels, caption = "", auc_min = NULL) {
  df_table <- map_dfr(models_list, function(m) {
    m$coefs %>%
      mutate(
        selected     = !is.null(auc_min) && m$auc_optcorr > auc_min && all(m$coefs$P_val < 0.05),
        `Candidate set` = m$time_point,
        Model        = paste(var_labels[m$vars], collapse = " + "),
        `n (Responders)`   = paste0(m$n, " (", m$n_good, ")"),
        Variable     = var_labels[Variable],
        `OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", OR, OR_low, OR_high),
        `P-value`    = signif(P_val, 2),
        `LR test p`  = signif(m$p_lr, 2),
        AUC          = round(m$auc, 2),
        `AUC LOOCV`  = round(m$auc_loocv, 2),
        `AUC optimism-corrected` = round(m$auc_optcorr, 2))}) %>% 
    select(`Candidate set`, Model, `n (Responders)`, Variable, `OR (95% CI)`, `P-value`, `LR test p`, AUC, `AUC LOOCV`, `AUC optimism-corrected`, selected)
  
  #El candidate set va como cabecera de grupo y las columnas de cada modelo se fusionan por modelo (target = 1),
  #para que no se unan celdas con el mismo valor de modelos distintos
  df_table %>%
    select(-`Candidate set`, -selected) %>%
    kable(booktabs = TRUE, format = "html", align = "llllccccc", caption = caption, row.names = FALSE) %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE, position = "center", font_size = 11) %>%
    kableExtra::row_spec(0, bold = TRUE, background = "whitesmoke") %>% 
    {if (any(df_table$selected)) kableExtra::row_spec(., which(df_table$selected), background = "#C7E9C0") else .} %>% 
    kableExtra::collapse_rows(columns = c(1:2, 6:9), target = 1, valign = "middle") %>%
    kableExtra::pack_rows(index = table(factor(df_table$`Candidate set`, levels = unique(df_table$`Candidate set`))), indent = FALSE)}


#Curvas ROC de varias puntuaciones sobre los mismos pacientes
plot_roc_models <- function(scores, y, title = "") {
  df_roc <- map_dfr(names(scores), function(name) {
    score <- scores[[name]]
    thr <- sort(unique(c(Inf, score, -Inf)), decreasing = TRUE)
    data.frame(
      Model = sprintf("%s (AUC = %.2f)", name, auc_value(score, y)),
      fpr   = sapply(thr, function(t) mean(score[y == 0] >= t)),
      tpr   = sapply(thr, function(t) mean(score[y == 1] >= t)))})
  
  ggplot(df_roc, aes(x = fpr, y = tpr, color = Model)) +
    geom_abline(linetype = "dashed", color = "grey60") +
    geom_path(linewidth = 1) +
    scale_color_manual(values = c("grey40", "#1b9e77", "#E66101", "#2166AC", "#7B3294")[seq_along(scores)]) +
    coord_equal() +
    labs(title = title, x = "1 - Specificity", y = "Sensitivity") +
    theme_classic() +
    theme(
      axis.text    = element_text(family = "Avenir Next", size = 13),
      axis.title   = element_text(family = "Avenir Next", size = 14, face = "bold"),
      plot.title   = element_text(family = "Avenir Next", size = 15, face = "bold"),
      legend.text  = element_text(family = "Avenir Next", size = 12),
      legend.title = element_blank(),
      legend.position = "bottom",
      legend.direction = "vertical")}


#Regresión de Firth univariante para una lista de variables
firth_univariate <- function(df, vars, outcome = "good") {
  map_dfr(vars, function(v) {
    df_model <- df %>% 
      select(all_of(c(outcome, v))) %>% 
      drop_na() %>% 
      as.data.frame()
    model <- logistf(reformulate(v, outcome), data = df_model)
    auc <- auc_value(df_model[[v]], df_model[[outcome]])
    data.frame(
      Variable = v,
      n        = nrow(df_model),
      n_good   = sum(df_model[[outcome]]),
      OR       = exp(coef(model)[2]),
      OR_low   = exp(model$ci.lower[2]),
      OR_high  = exp(model$ci.upper[2]),
      P_val    = model$prob[2],
      AUC      = max(auc, 1 - auc))})}


#IC 95% del AUC y de la diferencia de AUC por bootstrap estratificado
auc_boot <- function(scores, y, B = 1000, seed = 123) {
  set.seed(seed)
  replicate(B, {
    idx <- c(sample(which(y == 1), replace = TRUE), sample(which(y == 0), replace = TRUE))
    sapply(scores, function(s) auc_value(s[idx], y[idx]))})}


#Punto de corte óptimo (índice de Youden) con su sensibilidad y especificidad
youden_cutoff <- function(score, y) {
  thr <- sort(unique(score))
  youden <- sapply(thr, function(t) mean(score[y == 1] >= t) + mean(score[y == 0] < t) - 1)
  cut <- thr[which.max(youden)]
  c(cutoff = cut, sens = mean(score[y == 1] >= cut), spec = mean(score[y == 0] < cut))}


#IC 95% del punto de corte por bootstrap estratificado (corte re-estimado en cada muestra)
#y de la sensibilidad y especificidad en ese corte con el método exacto de Clopper-Pearson
youden_boot <- function(score, y, B = 1000, seed = 123) {
  set.seed(seed)
  cut_boot <- replicate(B, {
    idx <- c(sample(which(y == 1), replace = TRUE), sample(which(y == 0), replace = TRUE))
    youden_cutoff(score[idx], y[idx])[["cutoff"]]})
  cut <- youden_cutoff(score, y)[["cutoff"]]
  tp <- sum(score[y == 1] >= cut)
  tn <- sum(score[y == 0] < cut)
  fp <- sum(score[y == 0] >= cut)
  fn <- sum(score[y == 1] < cut)
  prop_ci <- function(x, n) {
    ci <- binom.test(x, n)$conf.int
    sprintf("%.2f (%.2f–%.2f)", x / n, ci[1], ci[2])}
  c(cutoff = sprintf("%.2f (%.2f–%.2f)", cut, quantile(cut_boot, 0.025), quantile(cut_boot, 0.975)),
    sens   = prop_ci(tp, tp + fn),
    spec   = prop_ci(tn, tn + fp),
    ppv    = prop_ci(tp, tp + fp),
    npv    = prop_ci(tn, tn + fn))}


#AUC y punto de corte óptimo (índice de Youden, cutpointr) con IC 95% del AUC, el corte, la sensibilidad y la especificidad
#por bootstrap estratificado (corte re-estimado en cada muestra, IC de percentiles in-bag)
#El score se expresa como probabilidad predicha; en las variables binarias el corte no se muestra
youden_cutpointr <- function(score, y, B = 1000, seed = 123) {
  df_cp <- data.frame(score = plogis(score), y = y)
  set.seed(seed)
  cp <- cutpointr(df_cp, score, y, pos_class = 1, direction = ">=",
                  method = maximize_metric, metric = youden, break_ties = mean,
                  boot_runs = B, boot_stratify = TRUE, silent = TRUE)
  ci_text <- function(metric) {
    ci <- boot_ci(cp, !!sym(metric), in_bag = TRUE, alpha = 0.05)$values
    sprintf("%.2f (%.2f–%.2f)", cp[[metric]][1], ci[1], ci[2])}
  c(auc    = ci_text("AUC"),
    cutoff = if (n_distinct(score) == 2) "Binary" else ci_text("optimal_cutpoint"),
    sens   = ci_text("sensitivity"),
    spec   = ci_text("specificity"),
    youden = sprintf("%.2f", cp$youden[1]))}


#Comparación de modelos de Firth en los mismos pacientes (AUC, validación interna y diferencias de AUC)
compare_firth_models <- function(df, models_vars, outcome = "good", B = 1000, seed = 123) {
  df_cmp <- df %>% 
    drop_na(all_of(unique(c(outcome, unlist(models_vars))))) %>% 
    as.data.frame()
  models <- map(models_vars, ~ firth_model_eval(df_cmp, .x, outcome = outcome))
  scores <- map(models, "lp")
  y <- df_cmp[[outcome]]
  boot <- auc_boot(scores, y, B = B, seed = seed)
  auc_ci <- function(i) sprintf("%.2f (%.2f–%.2f)", models[[i]]$auc, quantile(boot[i, ], 0.025), quantile(boot[i, ], 0.975))
  diff_ci <- function(i, ref) {
    if (i <= ref) return("")
    dif <- boot[i, ] - boot[ref, ]
    sprintf("%+.2f (%+.2f to %+.2f)", models[[i]]$auc - models[[ref]]$auc, quantile(dif, 0.025), quantile(dif, 0.975))}
  table <- data.frame(
    Model = names(models_vars),
    `n (Responders)` = paste0(nrow(df_cmp), " (", sum(y), ")"),
    `AUC (95% CI)` = sapply(seq_along(models), auc_ci),
    `AUC LOOCV` = round(sapply(models, `[[`, "auc_loocv"), 2),
    `AUC optimism-corrected` = round(sapply(models, `[[`, "auc_optcorr"), 2),
    `AUC difference vs model 1 (95% CI)` = sapply(seq_along(models), diff_ci, ref = 1),
    `AUC difference vs model 2 (95% CI)` = sapply(seq_along(models), diff_ci, ref = 2),
    check.names = FALSE, row.names = NULL)
  #IC 95% del AUC optimism-corrected: IC bootstrap del AUC desplazado por el optimismo medio de cada modelo
  auc_optcorr_ci <- sapply(seq_along(models), function(i) {
    optimism <- models[[i]]$auc - models[[i]]$auc_optcorr
    sprintf("%.2f (%.2f–%.2f)", models[[i]]$auc_optcorr, quantile(boot[i, ], 0.025) - optimism, quantile(boot[i, ], 0.975) - optimism)})
  names(auc_optcorr_ci) <- names(models_vars)
  youden <- map(scores, ~ youden_boot(plogis(.x), y, B = B, seed = seed))
  table_cutoff <- data.frame(
    Model = names(models_vars),
    `n (Responders)` = paste0(nrow(df_cmp), " (", sum(y), ")"),
    `Optimal cut-off (95% CI)` = map_chr(youden, "cutoff"),
    `Sensitivity (95% CI)` = map_chr(youden, "sens"),
    `Specificity (95% CI)` = map_chr(youden, "spec"),
    `PPV (95% CI)` = map_chr(youden, "ppv"),
    `NPV (95% CI)` = map_chr(youden, "npv"),
    check.names = FALSE, row.names = NULL)
  list(table = table, table_cutoff = table_cutoff, auc_optcorr_ci = auc_optcorr_ci, models = models, scores = scores, y = y, data = df_cmp)}


#Diferencia de sensibilidad y especificidad en el punto de corte óptimo (índice de Youden, cutpointr) entre dos modelos
#en los mismos pacientes: bootstrap pareado estratificado (mismas muestras para los dos modelos), con el corte de cada
#modelo re-estimado en cada muestra (in-bag) e IC 95% de percentiles
youden_diff_boot <- function(score, score_ref, y, B = 1000, seed = 123) {
  cp_metrics <- function(s, y) {
    cp <- cutpointr(data.frame(score = plogis(s), y = y), score, y, pos_class = 1, direction = ">=",
                    method = maximize_metric, metric = youden, break_ties = mean, silent = TRUE)
    c(sens = unlist(cp$sensitivity)[1], spec = unlist(cp$specificity)[1]) %>% unname() %>% set_names(c("sens", "spec"))}
  dif <- cp_metrics(score, y) - cp_metrics(score_ref, y)
  set.seed(seed)
  dif_boot <- replicate(B, {
    idx <- c(sample(which(y == 1), replace = TRUE), sample(which(y == 0), replace = TRUE))
    cp_metrics(score[idx], y[idx]) - cp_metrics(score_ref[idx], y[idx])})
  diff_ci <- function(metric) sprintf("%+.2f (%+.2f to %+.2f)", dif[[metric]], quantile(dif_boot[metric, ], 0.025), quantile(dif_boot[metric, ], 0.975))
  c(sens = diff_ci("sens"), spec = diff_ci("spec"))}
