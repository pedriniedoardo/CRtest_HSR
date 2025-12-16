# AIM ---------------------------------------------------------------------
# run the label transfer of the currect subcluster to the WM subset from Martina

# libraries ---------------------------------------------------------------
library(tidyverse)
library(Seurat)
# library(SeuratData)
library(ggridges)
library(ComplexHeatmap)
# library(SeuratWrappers)
library(cowplot)

# read in the data --------------------------------------------------------
# in this case I want to use the subset of martina's MG cells from her Nature paper 2019
# read in the reference dataset for the leng dataset
ref_WM <- readRDS("../out/object/00_test_ref.rds")
Idents(ref_WM) <- "RNA_snn_res.0.3"
DimPlot(ref_WM,label = T)

# read in the query dataset this is the clean3 version of the dataset
query <- readRDS("../out/object/00_testSample.rds")
Idents(query) <- "RNA_snn_res.0.9"
DimPlot(query,label = T,raster = T,group.by = "RNA_snn_res.0.9")


# fix the meta to add the general cell annotation
query$seurat_clusters_fix1 <- paste0("cluster_",query$RNA_snn_res.0.9)

query@meta.data

# run the label transfer ref IMM on BS MG ---------------------------------
# use the RNA slot to avoid issue in the FindTransferAnchors call
DefaultAssay(ref_WM)<-"RNA"
# the RNA slot do not work due to the missing variable features
# DefaultAssay(ref_WM)<-"RNA"
dim(ref_WM)
ref_WM@meta.data

# in the vignetted the query isn the RNA slot
# DefaultAssay(query) <- "integrated"
DefaultAssay(query) <- "RNA"
dim(query)

test.anchors_0 <- FindTransferAnchors(reference = ref_WM,
                                      # k.filter = NA,
                                      query = query,
                                      dims = 1:30,
                                      reference.reduction = "pca")

predictions_0 <- TransferData(anchorset = test.anchors_0,
                              refdata = ref_WM$RNA_snn_res.0.3,
                              dims = 1:30)

# show the distribution of the max scores
predictions_0 %>%
  ggplot(aes(x=prediction.score.max))+geom_histogram()+theme_bw()
ggsave("../out/plot/00_histogram_labelTransfer_score.pdf",width = 5,height = 4)

dim(predictions_0)
# add the predictions ot the query dataset
query_transfer <- AddMetaData(query, metadata = predictions_0)

# add the meta to the coordinates
data_transfer <- left_join(
  # get the coordinates of the query dataset
  query_transfer@reductions$umap@cell.embeddings %>%
    data.frame() %>%
    rownames_to_column(var = "barcodes"),
  
  # get the metadata from the query dataset, after adding the prediciton information. use a threshold for the score
  query_transfer@meta.data %>%
    rownames_to_column(var = "barcodes") %>%
    # this is based on martina's table, I need to ask her how she provided the accuracy of the imputation
    mutate(robust_score = case_when(prediction.score.max>0.70~predicted.id,
                                    T ~ "uncertain"))
  ,"barcodes")

# notice that basically all the oligos in the braak0 dataset are not correctly mapped 
table(data_transfer$robust_score)

# average the position of the clusters
data_transfer_avg_raw <- data_transfer %>% group_by(predicted.id) %>% select(umap_1, umap_2) %>% summarize_all(mean)

# plot the raw prediction based on the reference dataset
ggplot(label= TRUE)+
  geom_point(data = data_transfer,aes(x = umap_1,y = umap_2, col = predicted.id),size=0.3,alpha=0.8) +
  # labs(color= "Clusters") +
  ggrepel::geom_text_repel(data = data_transfer_avg_raw,aes(x = umap_1,y = umap_2,label = predicted.id),col="black")+theme_cowplot()+
  guides(colour = guide_legend(override.aes = list(size=5)))
ggsave("../out/plot/00_UMAP_labelTransfer_raw.pdf",width = 5,height = 4)

# plot the raw prediction based on the reference dataset robust
data_transfer_unc <- data_transfer %>% 
  mutate(robust_score = case_when(prediction.score.max>0.70~predicted.id,
                                  T ~ "uncertain")) %>% 
  filter(robust_score == "uncertain")
#
data_transfer_defined <- data_transfer %>% 
  mutate(robust_score = case_when(prediction.score.max>0.70~predicted.id,
                                  T ~ "uncertain")) %>% 
  filter(robust_score != "uncertain")

data_transfer_avg_robust <- data_transfer_defined %>% group_by(predicted.id) %>% select(umap_1, umap_2) %>% summarize_all(mean)

ggplot(label= TRUE)+
  geom_point(data = data_transfer,aes(x = umap_1,y = umap_2),size=0.1,alpha=0.5,col="gray") +
  geom_point(data = data_transfer_defined,aes(x = umap_1,y = umap_2, col = predicted.id),size=0.3,alpha=0.8) +
  # labs(color= "Clusters") +
  ggrepel::geom_text_repel(data = data_transfer_avg_robust,aes(x = umap_1,y = umap_2,label = predicted.id),col="black")+theme_cowplot()+
  guides(colour = guide_legend(override.aes = list(size=5)))
ggsave("../out/plot/00_UMAP_labelTransfer_raw.pdf",width = 5,height = 4)

# plot the predicted score per per cell type
# since I am placing my cells on a reference it makes sense to me to show the score of how well each of my cells i mappe on the reference

id_factor <- query_transfer@meta.data %>% 
  group_by(seurat_clusters_fix1) %>% 
  summarise(med = median(prediction.score.max)) %>% 
  arrange(med) %>% 
  pull(seurat_clusters_fix1)

query_transfer@meta.data %>%
  mutate(seurat_clusters_fix1= factor(seurat_clusters_fix1,levels = id_factor)) %>% 
  ggplot(aes(x=prediction.score.max,y=seurat_clusters_fix1)) +
  geom_density_ridges(scale = 0.9) +
  theme_bw() +
  geom_vline(xintercept = 0.70,linetype="dashed",col="red",alpha=0.5)
ggsave("../out/plot/00_histogram_labelTransfer_score2.pdf",width = 3,height = 5)

# heatmap for the assignament ---------------------------------------------
prop_table_tot <- query_transfer@meta.data %>%
  mutate(robust_score = case_when(prediction.score.max>0.70~predicted.id,
                                  T ~ "uncertain")) %>% 
  # filter(robust_score_subclass != "uncertain") %>%
  # filter(robust_score_subclass != "uncertain") %>%
  group_by(seurat_clusters_fix1,predicted.id) %>%
  summarise(n = n()) %>%
  mutate(tot = sum(n)) %>%
  mutate(prop = n/tot) %>%
  select(seurat_clusters_fix1,predicted.id,prop) %>%
  pivot_wider(names_from = predicted.id,values_from = prop,values_fill=0) %>%
  column_to_rownames("seurat_clusters_fix1") %>%
  as.matrix()

rowSums(prop_table_tot)

prop_table_robust <- query_transfer@meta.data %>%
  mutate(robust_score = case_when(prediction.score.max>0.70~predicted.id,
                                  T ~ "uncertain")) %>% 
  filter(robust_score != "uncertain") %>%
  group_by(seurat_clusters_fix1,predicted.id) %>%
  summarise(n = n()) %>%
  mutate(tot = sum(n)) %>%
  mutate(prop = n/tot) %>%
  select(seurat_clusters_fix1,predicted.id,prop) %>%
  pivot_wider(names_from = predicted.id,values_from = prop,values_fill=0) %>%
  column_to_rownames("seurat_clusters_fix1") %>%
  as.matrix()

pdf("../out/plot/00_heatmap_lbelTransfer_raw.pdf",height = 6,width = 4)
Heatmap(prop_table_tot,
        name = "prop", 
        column_title = "predicted ref id raw",
        cluster_rows = T,cluster_columns = T,col = viridis::turbo(11))
dev.off()

pdf("../out/plot/00_heatmap_lbelTransfer_robust.pdf",height = 6,width = 4)
Heatmap(prop_table_robust,
        name = "prop", 
        column_title = "predicted ref id robust",
        cluster_rows = T,cluster_columns = T,col = viridis::turbo(11))
dev.off()

# label transfer inverse IMM+LYM subset over WM IMM -----------------------
# Unimodal UMAP Projection
# In Seurat v4, we also enable projection of a query onto the reference UMAP structure. This can be achieved by computing the reference UMAP model and then calling MapQuery() instead of TransferData().
# this one run on the subset will overwrite the model
# if I don't run it the result fo the mapping looks weird
# ref_WM <- RunUMAP(ref_WM,
#                   dims = 1:30,
#                   reduction = "pca",
#                   return.model = TRUE)
query_transfer <- MapQuery(anchorset = test.anchors_0,
                           reference = ref_WM,
                           query = query_transfer,
                           refdata = list(celltype = "RNA_snn_res.0.3"),
                           reference.reduction = "pca", reduction.model = "umap")
# save the object
saveRDS(query_transfer,"../out/object/00_query_transfer_Nicola.rds")

# We can now visualize the query cells alongside our reference.
# add the meta to the coordinates
data2_transfer <- left_join(
  # get the coordinates of the query dataset
  query_transfer@reductions$ref.umap@cell.embeddings %>%
    data.frame() %>%
    rownames_to_column(var = "barcodes"),
  
  # get the metadata from the query dataset, after adding the prediciton information. use a threshold for the score
  query_transfer@meta.data %>%
    rownames_to_column(var = "barcodes") %>%
    # this is based on martina's table, I need to ask her how she provided the accuracy of the imputation
    mutate(robust_score = case_when(prediction.score.max>0.70~predicted.id,
                                    T ~ "uncertain"))
  ,"barcodes")

# average the position of the clusters
data2_transfer_avg_raw <- data2_transfer %>% group_by(seurat_clusters_fix1) %>% select(refUMAP_1, refUMAP_2) %>% summarize_all(mean)

# plot the raw prediction based on the reference dataset
# save the reference UMAPS
UMAP_ref_WM <- DimPlot(ref_WM,group.by = "RNA_snn_res.0.3",label = T)
UMAP_ref_WM$data %>%
  ggplot(label= TRUE)+
  UMAP_ref_WM$layers[[1]]+
  UMAP_ref_WM$layers[[2]]+
  theme_cowplot()+
  guides(colour = guide_legend(override.aes = list(size=5)))

# save the image with no label and no legend
UMAP_ref_WM$data %>%
  ggplot(label= F)+
  UMAP_ref_WM$layers[[1]]+
  # UMAP_ref_WM$layers[[2]]+
  theme_cowplot()+
  theme(legend.position = "none") +
  guides(colour = guide_legend(override.aes = list(size=5)))

ggplot(label= TRUE)+
  # geom_point(data = ref_WM@reductions$umap@cell.embeddings %>%
  #              data.frame(),aes(x=umap_1,y=umap_2),col="gray",alpha=0.3,size=0.1) +
  geom_point(data = data2_transfer,aes(x = refUMAP_1,y = refUMAP_2, col = seurat_clusters_fix1),size=0.3,alpha=0.8) +
  # labs(color= "Clusters") +
  ggrepel::geom_text_repel(data = data2_transfer_avg_raw,aes(x = refUMAP_1,y = refUMAP_2,label = seurat_clusters_fix1),col="black")+theme_cowplot()+
  guides(colour = guide_legend(override.aes = list(size=5),ncol = 1))

ggsave("../../out/image/129_UMAP_label_transfer_refWMImmune_queryIMMLYMsubset_raw_inverse.pdf",width = 6,height = 4)

# divide the dataset into uncertain and not
data2_transfer_unc <- data2_transfer %>%
  filter(robust_score == "uncertain")
#
data2_transfer_defined <- data2_transfer %>%
  filter(robust_score != "uncertain")
# # focus only on cluster with more than 20 cells with robust prediction
# group_by(seurat_clusters_fix1,robust_score) %>% 
# mutate(tot_n = n()) %>% 
# filter(tot_n>20)

# # focus only on cluster with more than 20 cells with robust prediction
# data2_transfer_defined  %>% 
#   group_by(seurat_clusters_fix1,robust_score) %>% 
#   summarise(tot_n = n()) %>% 
#   filter(seurat_clusters=="cluster_10")

# average the position of the clusters
data2_transfer_avg <- data2_transfer_defined %>% group_by(seurat_clusters_fix1) %>% select(refUMAP_1, refUMAP_2) %>% summarize_all(mean)

# build the plot using both info
ggplot(label= TRUE) +
  geom_point(data = ref_WM@reductions$umap@cell.embeddings %>%
               data.frame(),aes(x=umap_1,y=umap_2),col="gray",alpha=0.3,size=0.1) +
  # geom_point(data = data2_transfer_unc,aes(x = refUMAP_1,y = refUMAP_2),size=0.3,alpha=0.1,col="gray") +
  geom_point(data = data2_transfer_defined,aes(x = refUMAP_1,y = refUMAP_2, col = seurat_clusters_fix1),size=0.3,alpha=0.8) +
  # labs(color= "Clusters") +
  ggrepel::geom_text_repel(data = data2_transfer_avg,aes(x = refUMAP_1,y = refUMAP_2,label = seurat_clusters_fix1),col="black")+theme_cowplot()+
  guides(colour = guide_legend(override.aes = list(size=5),ncol = 1))

ggsave("../../out/image/129_UMAP_label_transfer_refWMImmune_queryIMMLYMsubset_robust_inverse.pdf",width = 6,height = 4)

# see how much of each cell fall in a specific cluster
mat <- data2_transfer %>%
  group_by(seurat_clusters_fix1,predicted.celltype) %>%
  summarise(n = n()) %>%
  ungroup() %>%
  group_by(predicted.celltype) %>%
  mutate(tot = sum(n)) %>%
  ungroup() %>%
  mutate(prop = n/tot) %>%
  select(seurat_clusters_fix1,predicted.celltype,prop) %>%
  pivot_wider(names_from = seurat_clusters_fix1,values_from = prop,values_fill = 0) %>%
  column_to_rownames("predicted.celltype")
rowSums(mat)
Heatmap(mat)

mat2 <- data2_transfer %>%
  group_by(seurat_clusters_fix1,predicted.celltype) %>%
  summarise(n = n()) %>%
  ungroup() %>%
  group_by(seurat_clusters_fix1) %>%
  mutate(tot = sum(n)) %>%
  ungroup() %>%
  mutate(prop = n/tot) %>%
  select(seurat_clusters_fix1,predicted.celltype,prop) %>%
  pivot_wider(names_from = predicted.celltype,values_from = prop,values_fill = 0) %>%
  column_to_rownames("seurat_clusters_fix1")
rowSums(mat2)
Heatmap(mat2)

# see where the cells are falling -----------------------------------------
# simulate the removal of cells up to 1000 nCount. what clusters are going to be affected?
left_join(data2_transfer %>%
            group_by(predicted.celltype) %>%
            summarise(n_tot = n()),
          
          data2_transfer %>%
            filter(nFeature_RNA>1000) %>%
            group_by(predicted.celltype) %>%
            summarise(n_filter = n()),by = "predicted.celltype") %>%
  mutate(delta = n_tot - n_filter) %>%
  mutate(prop = delta/n_tot) %>%
  arrange(prop)
  
summary(data)

# compare methods ---------------------------------------------------------
# check if the call from direct or inverse transfer produce the same annotation per cell

# inverse transfer
data2_transfer$predicted.celltype

# direct transfer
data_transfer$predicted.id

# comapre
table(data2_transfer$predicted.celltype,data_transfer$predicted.id)


# -------------------------------------------------------------------------

test <- list(CD8_NAIVE  = c("CCR7", "SELL", "PECAM1", "CD27", "CD28", "TCF7"),
     Tscm = c("BCL2", "MCL1", "ITGAL"),
     CM = c("FAS", "IL2", "GPR183"))

DotPlot(ref_WM,features = test)


test2 <- AddModuleScore(object = ref_WM,features = test,name = names(test))
ref_WM@meta.data
test2@meta.data
