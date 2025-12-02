library(tidyverse)
library(readxl)
library(vegan)

file.choose()

metadata <- read_excel(path="M:\\VARIOS\\Ana\\Prueba_microbiota\\minimalR-raw_data-0.3\\schubert.metadata.xlsx")

distance <- read_tsv("M:\\VARIOS\\Ana\\Prueba_microbiota\\minimalR-raw_data-0.3\\schubert.braycurtis.dist", skip= 1, col_names=FALSE)
distance

colnames(distance) <- c("sample_id", distance$X1)

meta_distance <- inner_join(metadata, distance, by="sample_id")

all_dist <- meta_distance %>%
  select(all_of(.[["sample_id"]])) %>%
  as.dist()

#Por default adonis realiza 999 permutaciones

permutations <- 10000
all_test <- adonis2(all_dist~disease_stat, 
                    data=meta_distance, 
                    permutations =permutations)
all_test
str(all_test)

all_p <- all_test[["Pr(>F)"]][1]

#Aquí observamos que la p de acuerdo al estado de la enfermedad es significativa
#Entonces tendríamos que ver entre qué grupos es significativo:

meta_distance %>% count(disease_stat)

pairwise_p <- numeric()

# Case vs NonDiarrhealControl
case_health <- meta_distance %>%
  filter(disease_stat == "Case" | disease_stat == "NonDiarrhealControl")

case_health_dist <- case_health %>%
  select(all_of(.[["sample_id"]])) %>%
  as.dist()

case_health_test <- adonis2(case_health_dist~disease_stat, 
                              data= case_health, 
                              permutations=permutations)
case_health_test

pairwise_p["case_health"] <- case_health_test[["Pr(>F)"]][1]
pairwise_p

# Case vs DiarrhealControl
case_diarrhea <- meta_distance %>%
  filter(disease_stat == "Case" | disease_stat == "DiarrhealControl")

case_diarrhea_dist <- case_diarrhea %>%
  select(all_of(.[["sample_id"]])) %>%
  as.dist()

case_diarrhea_test <- adonis2(case_diarrhea_dist~disease_stat, 
                              data= case_diarrhea, 
                              permutations=permutations)
case_diarrhea_test

pairwise_p["case_diarrhea"] <- case_diarrhea_test[["Pr(>F)"]][1]
pairwise_p

# DiarrhealControl vs NonDiarrhealControl
diarrhea_health <- meta_distance %>%
  filter(disease_stat == "DiarrhealControl" | disease_stat == "NonDiarrhealControl")

diarrhea_health_dist <- case_diarrhea %>%
  select(all_of(.[["sample_id"]])) %>%
  as.dist()

diarrhea_health_test <- adonis2(case_diarrhea_dist~disease_stat, 
                              data= case_diarrhea, 
                              permutations=permutations)
diarrhea_health_test

pairwise_p["diarrhea_health"] <- diarrhea_health_test[["Pr(>F)"]][1]
pairwise_p

p.adjust(pairwise_p, method="BH")

#to confirm that those adjuted p-value are less than 0,05

p.adjust(pairwise_p, method="BH") < 0.05

#si queremos asegurarnos que nuestro análisis es verdaderamente significativo: 
stopifnot(all(p.adjust(pairwise_p, method = "BH") < 0.05))

#Aquí añadimos una covariable y te sale una p de interacción, se pueden añadir más covariables al modelo.
adonis2(all_dist~disease_stat*gender, 
        data=meta_distance, 
        permutations =permutations)


#https://www.youtube.com/watch?v=wq1SXGQYgCs Aquí pone este ejemplo, pero
#en este caso lo que te propone es crear tus propias funciones de "richness, shannon, simpson; y
#después compara estas mismas funciones con el programa "vegan" que las trae por defecto: 

shared %>%
  group_by(Group) %>%
  summarize(sobs = richness(value),
            shannon = shannon(value),
            simpson = simpson(value),
            invsimpson = 1/simpson, 
            n = sum(value))

#programación de "richness"

richness <- function(x){
  
  sum(x > 0)
  
}

#podría ser también: 

richness <- function(x){
  
  r <- sum(x > 0)
  return(r)
  
}

#programación índice Shannon: resume la diversidad en la población mientras asume que todas las especies están
#representadas en la muestra. El índice incrementa con la riqueza y la homogeneidad de la comunidad

shannon <- function(x){
  
  rabund <- x[X>0]/sum(x)
  -sum(rabund * log(rabund))
  
}

#programación índice simpson:calcula la diversidad tomando en cuenta el número de taxa así como la abundancia
#da más peso a especies más comunes o más dominantes, especies raras no afectan la diversidad de la muestra

simpson <- function(x){
  
  n <- sum(x)
  sum(x * (x-1) / (n * (n-1)))
  
}