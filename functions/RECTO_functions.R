
library(corrplot)
library(grid)

# Función para calcular p-values
cor_mtest <- function(mat, method = "pearson", conf.level = 0.95) {
  mat <- as.matrix(mat)
  n <- ncol(mat)
  p.mat <- matrix(NA, n, n)
  diag(p.mat) <- 0
  
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      tmp <- cor.test(mat[, i], mat[, j],
                      method = method,
                      conf.level = conf.level,
                      exact = FALSE)  # importante para Spearman
      p.mat[i, j] <- p.mat[j, i] <- tmp$p.value
    }
  }
  
  colnames(p.mat) <- rownames(p.mat) <- colnames(mat)
  return(list(p = p.mat))
}


# Función principal
plot_corr <- function(data,
                      method = "pearson", 
                      title = "Correlación",
                      conf.level = 0.95,
                      order = "alphabet") {
  
  matriz_corr <- cor(data, method = method, use = "pairwise.complete.obs")
  testRes <- cor_mtest(data, method = method, conf.level = conf.level)
  
  # Crear el gráfico
  corrplot(matriz_corr,
           p.mat = testRes$p,
           method = "circle",
           type = "lower",
           insig = "label_sig",
           pch.cex = 2,
           title = title,
           mar = c(0, 0, 0, 0),
           diag = FALSE,
           order = order)
  
  # Devuelve resultados
  return(list(
    matriz = matriz_corr,
    p_values = testRes$p
  ))
}
  
  # Capturarlo correctamente
#   g <- recordPlot()
#   
#   return(g)
# }


#Función para calcular la divergencia media según respuesta
calcular_div_respuesta <- function(ps) {
  ps_good <- subset_samples(ps, response == "Good response")
  ps_bad  <- subset_samples(ps, response == "Bad response")
  ref_good <- rowMeans(microbiome::abundances(ps_good))
  div_good <- microbiome::divergence(ps_good, ref_good)
  ref_bad <- rowMeans(microbiome::abundances(ps_bad))
  div_bad  <- microbiome::divergence(ps_bad, ref_bad)
  test_res <- wilcox.test(div_good, div_bad)
  return(data.frame(
    Media_Good = mean(div_good),
    Media_Bad  = mean(div_bad),
    Diff_Medias = mean(div_bad) - mean(div_good),
    P_val_divergencia = test_res$p.value))}

#Mostrar tablas LFC ordenadas por p-valor

tablas_lfc_ordenada <- function(df_sig) {
  if(is.null(df_sig) || nrow(df_sig) == 0){
    return(knitr::asis_output("*Sin resultados significativos*"))}
  df <- df_sig %>%
    filter(Q_val < 0.05) %>%
    arrange(Q_val, desc(abs(LFC))) %>%
    dplyr::select(Taxón = taxon, LFC, `P-val` = P_val, `Q-val` = Q_val)
  tabla_final <- df %>% 
    knitr::kable(digits = 4, booktabs = TRUE, format = "html") %>%
    kableExtra:: kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE,
      position = "center",
      font_size = 11)
  return(tabla_final)}

#Graficar LFC
graficar_ancom <- function(df_sig, titulo = "") {
  if (is.null(df_sig) || nrow(df_sig) == 0) {
    return(ggplot() + 
             theme_void() + 
             labs(subtitle = "No hay resultados significativos para mostrar"))}
  df_plot <- df_sig %>%
    mutate(direct = ifelse(LFC > 0, "Aumento (Positive LFC)", "Disminución (Negative LFC)"),
           taxon = fct_reorder(taxon, Q_val - abs(LFC)/1e6, .desc = TRUE))
  ggplot(df_plot, aes(x = taxon, y = LFC, fill = direct)) +
    geom_bar(stat = "identity", width = 0.7, color = "black", alpha = 0.8) +
    geom_errorbar(aes(ymin = LFC - SE, ymax = LFC + SE), 
                  width = 0.2, color = "black") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    coord_flip() + 
    scale_fill_manual(values = c("Disminución (Negative LFC)" = "#A51515", 
                                 "Aumento (Positive LFC)" = "#1b9e77")) +
    theme_bw() +
    labs(title = titulo, 
         x = "Taxones", 
         y = "Log Fold Change (LFC)",
         fill = "Dirección del cambio") +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 12),
          axis.text.y = element_text(size = 9, color = "black"),
          panel.grid.minor = element_blank())}



#Box Plots
graficar_box_plot <- function(ancom_obj, df_sig, ps_obj, titulo) {
  if (is.null(df_sig) || nrow(df_sig) == 0) return(NULL)
  otu_mat <- as.data.frame(ancom_obj$bias_correct_log_table) %>%
    rownames_to_column("taxon")
  metadata <- as.data.frame(as(sample_data(ps_obj), "data.frame")) %>%
    rownames_to_column("sample.id")
  df_plot <- otu_mat %>%
    filter(taxon %in% df_sig$taxon) %>%
    pivot_longer(-taxon, names_to = "sample.id", values_to = "Abundance") %>%
    left_join(metadata, by = "sample.id") %>%
    left_join(df_sig %>% 
                dplyr::select(taxon, LFC, Q_val), by = "taxon") %>%
    mutate(taxon = forcats::fct_reorder(taxon, Q_val - (abs(LFC)/1e6), .desc = TRUE),
           response = as.factor(response))
  p <- ggplot(df_plot, aes(x = response, y = Abundance, fill = response)) +
    geom_boxplot(alpha = 0.4, outlier.shape = NA) +
    geom_jitter(aes(color = response), width = 0.2, alpha = 0.5, size = 1.2) +
    facet_wrap(~taxon, scales = "free_y", ncol = 4) + 
    scale_y_log10(labels = scales::label_log(), 
                  breaks = scales::log_breaks(n = 5))+
    theme_bw() +
    scale_fill_manual(values = c("Bad response" = "#A51515", "Good response" = "#1b9e77")) +
    scale_color_manual(values = c("Bad response" = "#A51515", "Good response" = "#1b9e77")) +
    labs(
      title = paste("Validación de Abundancias:", titulo),
      subtitle = "Taxones significativos ordenados por Q-val | Abundancia Relativa (%)",
      x = NULL, 
      y = "Abundancia Relativa (%)") +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold.italic", size = 8),
      axis.text.x = element_text(angle = 45, hjust = 1))
  return(p)}



