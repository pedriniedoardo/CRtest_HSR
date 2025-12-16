# libraries ---------------------------------------------------------------
library(miloR)
library(Seurat)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(patchwork)
library(igraph)

# 01 graph object processing ----------------------------------------------
# sample fix for the processing
# load the graph object
graph_obj <- readRDS("../../sharespace/graph_obj.rds")
str(graph_obj)
graph_obj.size <- object.size(graph_obj)
print(graph_obj.size,units = "Mb")

# chance the class of the graph object
test_sparse <- as(graph_obj, "TsparseMatrix")
str(test_sparse)
# save the sparse matrix
saveRDS(test_sparse,"../out/object/test_sparse.rds")

# sample print show that it is a sparse matrix
test_sparse

# this is not a binary Adjacency matrix
is.binary <- F

# follow the processing internal to buildFromAdjacency
# check if square
is.square <- ifelse(nrow(test_sparse) == ncol(test_sparse), TRUE, FALSE)

# generate the graph
nn.graph <- graph_from_adjacency_matrix(test_sparse, mode="max",
                                        weighted=NULL,
                                        diag=FALSE)

# show the structure
str(nn.graph)
nn.graph

# build the milo slot
mylo <- Milo()
graph(mylo) <- nn.graph

# if the matrix contains distances then also population the nhoodDistances slot
if(!is.binary & is.square){
  message("Adding nhoodDistances to Milo object")
  nhoodDistances(mylo) <- NULL
}

# set internal k slot
mylo@.k <- 10

# save the graph object
saveRDS(mylo,"../out/object/Adjacency_graph_obj_fix.rds")


# try to build the final mylo object --------------------------------------

# read in the processed object
test <- readRDS("../out/object/Adjacency_graph_obj_fix.rds")
# test2 <- readRDS("../out/object/Adjacency_graph_obj.rds")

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
DimPlot(ref)

# save the milo object
# saveRDS(milo3,file = "../out/object/harmonyHO.milo.rds")

# milo processing ---------------------------------------------------------
milo3 <- makeNhoods(milo3, prop = 0.1, k = 10, d=30, refined = TRUE)
plotNhoodSizeHist(milo3)
