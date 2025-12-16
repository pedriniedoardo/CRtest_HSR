# # AIM ---------------------------------------------------------------------
# # I have noticed that in the first version of the file, the cell_barcode* files have replicated the barcodes ids.
# # the aim now is to make sure the running the sort step is not prducing a different result for the extraction of the summarized features.
# # explore the barcodes and provide a consensus file for both
# # this is the output after running
# # 01_test_all_testSort.sh
# # 01_test_exon_testSort.sh
# # 01_test_intron_testSort.sh
# 
# # lirbaries ---------------------------------------------------------------
# library(tidyverse)
# library(UpSetR)
# 
# # read in the data --------------------------------------------------------
# # define the main folder of the dataset
# folder <- "../../cellranger/cellranger7/output/Unsorted/outs/"
# 
# # read in the barcodes extracted from the bam files (pure intronic, pure exonic and exonic+intronic)
# barcodes_exon <- read_tsv(paste0(folder,"cell_barcodes_exon_testSort.txt"),col_names = F)
# barcodes_intron <- read_tsv(paste0(folder,"cell_barcodes_intron_testSort.txt"),col_names = F)
# barcodes_all <- read_tsv(paste0(folder,"cell_barcodes_all_testSort.txt"),col_names = F)
# 
# # Francesca also provided the cleaned object from this dataset.
# # extract the list of barcodes also from the pure objects
# sobj <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/raw_data/seu_obj/Unsorted.rds")
# 
# # wrangling ---------------------------------------------------------------
# # set up a list of the barocdes
# list_barcodes <- list(exon = barcodes_exon$X1,
#                       intron = barcodes_intron$X1,
#                       all = barcodes_all$X1)
# 
# # show the intersections of the barcodes
# pdf("../out/plot/UpSet_common_barcodes_Unsorted_testSort.pdf", onefile=FALSE)
# upset(fromList(list_barcodes), order.by = "freq")
# dev.off()
# 
# # barcodes_common <- intersect(barcodes_exon$X1,barcodes_intron$X1)
# # reduce(list(letters,letters[1:10],letters[5:15]),intersect)
# barcodes_common <- reduce(list_barcodes,intersect)
# 
# # save the barcodes in common in a file
# data.frame(barcodes_common) %>%
#   write_tsv(paste0(folder,"cell_barcodes_common_testSort.txt"),col_names = F)
# 
# # save the table also in the project output folder as reference
# data.frame(barcodes_common) %>%
#   write_tsv("../out/table/cell_barcodes_common_Unsorted_testSort.txt",col_names = F)
# 
# # confirm the structure of the output
# # readLines(paste0(folder,"cell_barcodes_intron.txt"),n = 10)
# # readLines("../out/table/cell_barcodes_common_Unsorted.txt",n = 10)