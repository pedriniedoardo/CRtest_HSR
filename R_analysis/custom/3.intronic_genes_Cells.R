# Qui stiamo andando a valutare i geni per ogni BARCODE che sono comuni a tutti e 
# quattro i dataset e che hanno al 100% reads introniche, oppure che ne hanno più
# del 50%

# Lavorando sui barcodes vuol dire che sto considerando quei geni che ho trovato 
# in comune nei dataset: exon+intron, solo exon e solo intron. 
# L’intersezione di questi non è detto che siano tutte cellule perchè potrebbero 
# essere artefatti tecnici. Ed è per questo che poi rifaremo la stessa cosa 
# considerando invece solo le cellule (quindi una sorta di subset dei barcodes)

# Partiamo dal dataset già preparato da Edo per valtare i geni con 
# intronic reads > 50%

# Vado a recuperare tutti i 7316 geni trovati da Edo che sono comuni 
# a tutti i dataset usati e che risultano avere la maggior parte di reads 
# introniche (dal 50% in su)

setwd("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/data/")

library(enrichR)
library(dplyr)
library(openxlsx)

#importo la tabella creata da Edo
genes <- read.table("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/out/table/02_df_intersection_seurat.tsv", header = T)

# qui sono già segnati i geni comuni a tutti i dataset
unique(genes$int)

# [1] "BSedo"                 "BSedo|K16"             "BSedo|K16|S1"          "BSedo|K16|S1|Unsorted" "BSedo|K16|Unsorted"   
# [6] "BSedo|S1"              "BSedo|S1|Unsorted"     "BSedo|Unsorted"        "K16"                   "K16|S1"               
# [11] "K16|S1|Unsorted"       "K16|Unsorted"          "S1"                    "S1|Unsorted"           "Unsorted"

# sono quelli con "BSedo|K16|S1|Unsorted" 
# li estraggo dal dataset 

comm.genes <- filter(genes, genes$int == "BSedo|K16|S1|Unsorted")

# ok mi torna che sono 6096

# faccio enrichment

# choose my database
enrich.databases <- c("GO_Biological_Process_2023")

comm.genes <- comm.genes$gene

# faccio l'enrichment
my_enrichr <- enrichR::enrichr(genes=comm.genes, databases=enrich.databases)

# guardo i risultati
results <- my_enrichr[["GO_Biological_Process_2023"]]

# salvo la tabella
write.xlsx(x = my_enrichr, file = "./2.Enrichment_common_genes_mainly_intronic_CELLS.xlsx")



# Ora voglio vedere anche i geni con il 100% di reads introniche
# Li devo prima recuperare con lo script fatto da Edo perchè in questo caso non 
# ho il dataset già pronto e devo considerare 
# quelli che sono comuni a tutti e 4 i dataset usati e che risultano avere il 100% 
# di reads introniche

########################### SCRIPT EDO ########################################

# AIM ---------------------------------------------------------------------
# given the summarized features extracted from each dataset calculate the intronic metric.
# filter out the features that have more than 50% of intronic reads

# libraries ---------------------------------------------------------------
library(tidyverse)
library(UpSetR)

# read in the data --------------------------------------------------------
list_df_tot <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/out/object/list_intronic_metrics_seurat.rds")

# wrangling ---------------------------------------------------------------
# pull the genes that have at least 50% of intronic reads
list_feature_high_intron <- lapply(list_df_tot,function(x){
  x %>%
    filter(prop_intron == 1) %>%
    pull(symbol) %>%
    unique()
})

# try the upset plot version
pdf("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/out/plot/03_upset_intronic100_seurat.pdf",width = 6,height = 4,onefile=FALSE)
upset(fromList(list_feature_high_intron), order.by = "freq")
dev.off()

# save the intersections
df1 <- lapply(list_feature_high_intron,function(x){
  data.frame(gene = x)
}) %>%
  bind_rows(.id = "path")
head(df1)

df2 <- data.frame(gene = unique(unlist(list_feature_high_intron)))
head(df2)

# now loop through each individual gene and pick the list of all the intersections they belong to
df_int <- lapply(df2$gene,function(x){
  # pull the name of the intersections
  intersection <- df1 %>%
    dplyr::filter(gene==x) %>%
    arrange(path) %>%
    pull("path") %>%
    paste0(collapse = "|")
  
  # build the dataframe
  data.frame(gene = x,int = intersection)
}) %>%
  bind_rows() %>%
  arrange(int)
head(df_int,n=20)

# confirm the data and the list are congruent
df_int %>%
  group_by(int) %>%
  summarise(n=n()) %>%
  arrange(desc(n))

# save the table of intersections
df_int %>%
  write_tsv("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/out/table/03_df_intersection_seurat.tsv")

###############################################################################

# Ora faccio enrichment

#importo la tabella creata da Edo
genes <- read.table("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/out/table/03_df_intersection_seurat.tsv", header = T)

# qui sono già segnati i geni comuni a tutti i dataset
unique(genes$int)

# [1] "BSedo"                 "BSedo|K16"             "BSedo|K16|S1"          "BSedo|K16|S1|Unsorted" "BSedo|K16|Unsorted"   
# [6] "BSedo|S1"              "BSedo|S1|Unsorted"     "BSedo|Unsorted"        "K16"                   "K16|S1"               
# [11] "K16|S1|Unsorted"       "K16|Unsorted"          "S1"                    "S1|Unsorted"           "Unsorted"

# sono quelli con "BSedo|K16|S1|Unsorted" 
# li estraggo dal dataset 

comm.genes <- filter(genes, genes$int == "BSedo|K16|S1|Unsorted")

# ok mi torna che sono 327 come avevo visto dal plot

# faccio enrichment

# choose my database
enrich.databases <- c("GO_Biological_Process_2023")

comm.genes <- comm.genes$gene

# faccio l'enrichment
my_enrichr <- enrichR::enrichr(genes=comm.genes, databases=enrich.databases)

# guardo i risultati
results <- my_enrichr[["GO_Biological_Process_2023"]]

# salvo la tabella
write.xlsx(x = my_enrichr, file = "./3.Enrichment_common_genes_ALL_intronic_CELLS.xlsx")



