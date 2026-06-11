#Ana Elsa Huerta
#Evaluation of correlations, colinearity and normality
#Date: 22/05/2026

install.packages("GGally")

#Load libraries ----
library(readxl)
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(rqdatatable)
library(gtsummary)
library(broom)
library(car)
library(rstatix)
library(purrr)
library(here)
library(coin)
library(GGally)
library(corrplot)

#Load packages ----

recto_DB <- read_xlsx(
  here("Datasets", "Recto_analisis.xlsx"), sheet = "recto_DB", col_names = TRUE)

citometry_wide <- read_xlsx(
  here("Datasets", "citometria_analisis.xlsx"), sheet = "cytometry_dataset_wide", col_names = TRUE)

str(recto_DB)

str(citometry_wide)

recto_tils <- recto_DB %>% 
  select(codigo_BB, starts_with("cd"))

corr_matrix <- recto_tils %>% 
  left_join(citometry_wide, by = "codigo_BB") %>% 
  select(where(is.numeric)) 



corr_matrix_basal <- corr_matrix %>% 
  select(!ends_with(c("RT", "NAT")))

corr_matrix_basal_LDN <- corr_matrix_basal %>% 
  select(ends_with("density"), starts_with("LDN"))

corr_matrix_basal_cd11b <- corr_matrix_basal %>% 
  select(ends_with("density"), starts_with("cd11"))

corr_matrix_basal_linfocitos <- corr_matrix_basal %>% 
  select(ends_with("density"), contains(c("cd3", "cd8", "cd4")))

corr_matrix_basal_otros <- corr_matrix_basal %>% 
  select(ends_with("density"), contains(c("Fce", "fox", "klrg")))
  

corr_matrix_NAT <- corr_matrix %>% 
  select(!ends_with(c("RT", "Basal")))

corr_matrix_NAT_LDN <- corr_matrix_NAT %>% 
  select(ends_with("density"), starts_with("LDN"))

corr_matrix_NAT_cd11b <- corr_matrix_NAT %>% 
  select(ends_with("density"), starts_with("cd11"))

corr_matrix_NAT_linfocitos <- corr_matrix_NAT %>% 
  select(ends_with("density"), contains(c("cd3", "cd8", "cd4")))

corr_matrix_NAT_otros <- corr_matrix_NAT %>% 
  select(ends_with("density"), contains(c("Fce", "fox", "klrg")))


setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")
writexl::write_xlsx(list("corr_matrix_basal" = corr_matrix_basal, "corr_matrix_NAT" = corr_matrix_NAT,
                         "corr_matrix_basal_otros" = corr_matrix_basal_otros),
                    "corr_matrix.xlsx")



# Dividir la pantalla en 1 fila y 2 columnas
par(mfrow = c(1, 2))

# Graficar Pearson

matriz_pearson_otros <- cor(corr_matrix_basal_otros, method = "pearson", use = "pairwise.complete.obs") 


testRes = cor.mtest(corr_matrix_basal_otros, conf.level = 0.95)

corrplot(matriz_pearson_otros, p.mat = testRes$p, method = "circle", type = "lower", insig = "label_sig",
         pch.cex = 2, title = "Pearson (Lineal)", mar = c(0,0,2,0), 
         diag = FALSE, order = 'alphabet')

corrplot(matriz_pearson_otros, method = "number", type = "lower",
         title = "Pearson (Lineal)", mar = c(0,0,2,0), 
         diag = FALSE, order = 'alphabet')


#addCoef.col = "black", number.cex = 0.8, 

# Grafica Spearman

matriz_spearman_otros <- cor(corr_matrix_basal_otros, method = "spearman", use = "pairwise.complete.obs")

testRes_2 = cor.mtest(corr_matrix_basal_otros, conf.level = 0.95, method = "spearman")

corrplot(matriz_spearman_otros, p.mat = testRes_2$p, method = "circle", type = "lower", insig = "label_sig",
         pch.cex = 2, title = "Spearman (rangos)", mar = c(0,0,2,0), 
         diag = FALSE, order = 'alphabet')

corrplot(matriz_spearman_otros, method = "number", type = "lower",
         title = "Spearman", mar = c(0,0,2,0), 
         diag = FALSE, order = 'alphabet')

par(mfrow = c(1, 1))



# Una matriz con la diferencia absoluta
matriz_diferencia_otros <- matriz_pearson_otros - matriz_spearman_otros

# Visualizar la diferencia (valores cercanos a 0 significan que ambos métodos coinciden)
corrplot(matriz_diferencia_otros, method = "number", type = "upper",
         title = "Diferencia (Pearson - Spearman)", mar = c(0,0,2,0), order = 'alphabet')


plot(x, y)
abline(lm(y ~ x), col = "red")

