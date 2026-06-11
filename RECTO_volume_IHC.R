#CÓDIGO PARA JUNTAR TODOS LOS ARCHIVOS DE JOKIN Y COGER EL DATO DEL VOLUMEN

#Load libraries ----
library(data.table)
library(readr)
library(purrr)
library(utils)
library(here)
library(readxl)
library(tidyr)
library(gtsummary)
library(ggplot2)
library(tidyverse)
library(ggpubr)

#Ruta archivos

ruta <- "M:/Proyecto_recto/RMN Jokin/Archivos_RM"

archivos <- list.files(path = ruta, pattern = "\\.csv$", full.names = TRUE, ignore.case = FALSE)

nombre_cols <- c("descripcion", "hemograma_2", "hemograma_1", "diferencia")

#Leer, renombrar y juntar

df_final <- archivos %>% 
  lapply(function(archivo) {
    df <- read_delim(
      archivo, 
      delim = ";", 
      n_max = 12, 
      col_names = TRUE, 
      show_col_types = FALSE,
      col_types = cols(.default = col_character())
      )
    
    #Renombrar columnas (asumiendo que siempre hay 4)
    colnames(df) <- nombre_cols
    
    #Añadir columna con nombre del archivo
    df$archivo <- basename(archivo)
    
    return(df)
  }) %>% 
  bind_rows()

lista_lineas <- lapply(archivos, function(archivo) {
  read_lines(archivo, n_max = 12)
})

#Renombrar columnas para guardar DF

df_final_1 <- df_final %>% 
  select(-...5, -...6) %>% 
  filter(str_detect(descripcion, "^Vol")) %>% 
  mutate(descripcion = case_when(
    grepl("Vol", descripcion) ~ "Volume_cm3",
    TRUE ~ descripcion
    ),
    archivo = str_replace_all(archivo, "\\.csv$", ""),
    diferencia = str_replace_all (diferencia, "%", "")
    ) %>% 
  mutate(across(everything(), ~str_replace_all(.x, ",", "."))) %>% 
  mutate_at(c("hemograma_2", "hemograma_1", "diferencia"), as.numeric) %>% 
  rename(
    volumen_cm3_2 = hemograma_2,
    volumen_cm3_1 = hemograma_1,
    NHC = archivo,
    diferencia_volumen = diferencia
  ) %>% 
  select(-descripcion)


setwd("M:/Proyecto_recto/Codigo_analisisR/RECTO/Datasets")
writexl::write_xlsx(list("Volumen_RM" = df_final_1),
                    "Volumen_RM.xlsx")






length(archivos)
head(archivos)
