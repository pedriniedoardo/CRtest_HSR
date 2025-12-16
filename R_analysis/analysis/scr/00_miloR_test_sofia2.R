# libraries ---------------------------------------------------------------
library(miloR)
library(Seurat)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(patchwork)

# 01 graph object processing ----------------------------------------------
# sample fix for the processing
# load the graph object
graph_obj <- readRDS("../../sharespace/graph_obj.rds")
str(graph_obj)

# make it as a sparse matrix
graph_obj_fix <- as(graph_obj, "dgCMatrix")

min(graph_obj_fix)
max(graph_obj_fix)
sum(is.na(graph_obj_fix))

sum(graph_obj_fix)

# make it as a binary matrix
graph_obj_fix2 <- graph_obj_fix
graph_obj_fix2@x <- rep(x = 1,length(graph_obj_fix2@x))

# make the sparse matrix as binary (generate the Adjacency matrix)
graph_obj_fix.size <- object.size(graph_obj_fix2)
print(graph_obj_fix.size,units = "Mb")

# build the adiacency matrix using binary as T
test <- buildFromAdjacency(graph_obj_fix2, k=10,is.binary = T)
test.size <- object.size(test)
print(test.size,units = "Mb")

# 
saveRDS(test,"../out/object/Adjacency_graph_obj_fix.rds")

# 02 Load data ------------------------------------------------------------
# read in the processed object
test <- readRDS("../out/object/Adjacency_graph_obj_fix.rds")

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

# milo processing ---------------------------------------------------------
milo3 <- makeNhoods(milo3, prop = 0.1, k = 10, d=30, refined = TRUE)
plotNhoodSizeHist(milo3)
