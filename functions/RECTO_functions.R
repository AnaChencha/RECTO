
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



