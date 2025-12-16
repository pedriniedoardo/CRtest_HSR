# nel dataset di Edo già analizzato con intron + exon (pipeline standard di cell ranger) e solo exon (include intron = false) 
# sono stati ricavati i geni la cui espressione viene incrementata dalle counts introniche. 
# Edo ha calcolato la seguente proporzione: intronic counts / intronic + exonic counts e abbiamo preparato due tabelle: 
# Tabella contenente i geni con il 100% di counts introniche: questa verrà usata per fare enrichment su questi geni
# Tabella contenente i geni con intronic counts / intronic + exonic counts > 50%: 
# questa verrà usata per intersecare questi geni con gli stessi ottenuti anche negli altri dataset 
# e vedere se ci sono geni comuni la cui espressione è determinata principalmente da counts introniche

# Partiamo dall'enrichment sui geni con il 100% di counts introniche

setwd("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/data/")

library(enrichR)
library(dplyr)
library(openxlsx)

# available databases
dbs <- listEnrichrDbs()

# choose my database
enrich.databases <- c("GO_Biological_Process_2023")

# importo la tabella con i geni:
genes_all_intronic <- read.table("../../sharespace/df_prop_intron_shortlist_BS05.tsv", 
                                 sep = "\t", header = T)

genes_all_intronic <- genes_all_intronic$symbol

# faccio l'enrichment
my_enrichr <- enrichR::enrichr(genes=genes_all_intronic, databases=enrich.databases)

# guardo i risultati
results <- my_enrichr[["GO_Biological_Process_2023"]]

# salvo la tabella
write.xlsx(x = my_enrichr, file = "./1.Enrichment_genes_all_intronic.xlsx")









