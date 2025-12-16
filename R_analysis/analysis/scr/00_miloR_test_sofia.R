# libraries ---------------------------------------------------------------
library(miloR)
library(Seurat)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(patchwork)

# 01 graph object processing ----------------------------------------------
# load the graph object
# graph_obj <- readRDS("../../sharespace/graph_obj.rds")
# graph_obj.size <- object.size(graph_obj)
# print(graph_obj.size,units = "Mb")

# build the adiacency matrix
# test <- buildFromAdjacency(graph_obj, k=10,is.binary = F)
# test.size <- object.size(test)
# print(test.size,units = "Mb")
# 
# saveRDS(test,"../out/object/Adjacency_graph_obj.rds")

# 02 Load data ------------------------------------------------------------
# read in the processed object
test <- readRDS("../out/object/Adjacency_graph_obj.rds")

# load the original reference dataset
ref <- readRDS(file = "/beegfs/scratch/ric.cosr/ric.cosr/ric.brunelli/BrunelliS_1810_scRNA_wt_mut_mice/data/R_out/RDS/harmonyHO.rds")


# 02 processing -----------------------------------------------------------
# build the milo object
sce3 <- as.SingleCellExperiment(ref)
milo3 <- Milo(sce3)

DefaultAssay(ref)

# buildFromAdjacency(test@graphs$RNA_snn, k=10)
# add the graph to the object
miloR::graph(milo3) <- miloR::graph(test)

plotUMAP(milo3)
colData(milo3)
plotUMAP(milo3,colour_by="ident")

class(ref@graphs$RNA_snn)

# save the milo object
saveRDS(milo3,file = "../out/object/harmonyHO.milo.rds")
# milo3 <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/out/object/harmonyHO.milo.rds")

# milo processing ---------------------------------------------------------
milo3 <- makeNhoods(milo3, prop = 0.1, k = 10, d=30, refined = TRUE)
plotNhoodSizeHist(milo3)
