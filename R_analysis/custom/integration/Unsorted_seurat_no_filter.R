
## Here we integrate the data coming from sample Unsorted (cellule satellite di muscolo) based on cell information ##
# In questo caso, per l'oggetto only introns, abbiamo considerato quello non filtrato

setwd("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/data/integration/Unsorted_seurat_no_filter/")

library(spatstat.explore)
library(Seurat)
library(ggplot2)
library(dplyr)
library(Matrix)
library(gplots)
library(openxlsx)
library(SingleR)

# Seurat vs 5.0.3
# SeuratObject vs 5.0.1

sample_name <- "Unsorted"

# importo i miei seurat objects

# Unsorted: ALL
Unsorted_all <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/data/campioni_singoli/Unsorted_all_seurat/Unsorted_all_seurat.rds")

# Unsorted: INTRONS 
Unsorted_introns <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/data/campioni_singoli/Unsorted_intron_seurat_no_filter/Unsorted_introns_seurat.rds")

# Unsorted: EXONS
Unsorted_exons <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/data/campioni_singoli/Unsorted_exon_seurat/Unsorted_exons_seurat.rds") 

#### prepare all samples - add metadata ####
# reads 
Unsorted_all$Reads = "All"
Unsorted_introns$Reads = "Intronic"
Unsorted_exons$Reads = "Exonic"

# rinomino le cellule
Unsorted_all <- RenameCells(Unsorted_all, add.cell.id = 'Unsorted_All')
Unsorted_introns <- RenameCells(Unsorted_introns, add.cell.id = 'Unsorted_Intronic')
Unsorted_exons <- RenameCells(Unsorted_exons, add.cell.id = 'Unsorted_Exonic')

# To perform the integration, we will consider each single sample, creating a list 
# with each sample as an element. Since we load the seu object we obtained with 
# the analysis on each sample, the standard preprocessing (log-normalization), 
# and the identification of the variable features were already performed 
# individually for each dataset based on a variance stabilizing transformation ("vst").

seu.list <- c(Unsorted_all, Unsorted_introns, Unsorted_exons)

rm(Unsorted_all)
rm(Unsorted_introns)
rm(Unsorted_exons)

save.image(paste0(sample_name, "_seurat_integration.RData"))

# So we just have to prepare the integration by selecting integration anchors:
for (S in seu.list) {DefaultAssay(S) <- "RNA"}
features <- SelectIntegrationFeatures(object.list = seu.list)
anchors <- FindIntegrationAnchors(object.list = seu.list, anchor.features = features, dims = 1:30)

# And finally perform the integration:
seu_int <- Seurat::IntegrateData(anchorset = anchors, dims = 1:30)

cell_count_by_sample <- as.data.frame(table(seu_int$Reads))

# Qui mi conferma che ho 15.734 per tutti

# After running IntegrateData, the Seurat object will contain an additional element 
# of class Assay with the integrated (or ‘batch-corrected’) expression matrix. 
# This new Assay is called integrated, and exists next to the already existing RNA 
# element with class Assay.

# Use the Assay integrated only for clustering and visualisation. It will give 
# unexpected results during e.g. differential gene expression analysis. Therefore, 
# use the RNA element for other analyses.

# We can then use this new integrated matrix for clustering and visualization. 
# Now, we can scale the integrated data, run PCA, and visualize the results with UMAP.
# Before proceding with the analysis on the integrated dataset, I assign the cell cycle scores 
# using the not-integrated RNA assay 

rm(S)
rm(seu.list)

save.image(paste0(sample_name, "_seurat_integration.RData"))

##################################
######## Join layers ############# 
##################################

# (questo passaggio è stato aggiunto nella vs 5 per poter 
# settare il default assay su RNA. Altrimenti si ottirne l'errore:
# Error in `GetAssayData()`:
# ! GetAssayData doesn't work for multiple layers in v5 assay.
# Run `rlang::last_trace()` to see where the error occurred.
# Warning message:
# The `slot` argument of `GetAssayData()` is deprecated as of SeuratObject 5.0.0.
# ℹ Please use the `layer` argument instead.)

Seurat::DefaultAssay(seu_int) <- "RNA"

seu_int <- JoinLayers(seu_int, overwrite = TRUE)

GetAssayData(seu_int, assay = "RNA", slot = "data")

s.genes <- Seurat::cc.genes.updated.2019$s.genes
g2m.genes <- Seurat::cc.genes.updated.2019$g2m.genes

# Now we run the function:
seu_int <- Seurat::CellCycleScoring(seu_int,
                                    s.features = s.genes,
                                    g2m.features = g2m.genes)

# Now we switch to the integration
Seurat::DefaultAssay(seu_int) <- "integrated"

# Performing the scaling, PCA and UMAP:
# scaling and regressing out 
seu_int <- Seurat::ScaleData(seu_int, vars.to.regress=c("percent.mito","nCount_RNA"), 
                             features=rownames(seu_int))

# Faccio un backup

rm(anchors)
rm(features)

save.image(paste0(sample_name, "_seurat_integration.RData")) 
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds")) 

# Performing the scaling, PCA and UMAP:
# PCA on variable genes

Seurat::DefaultAssay(seu_int) <- "integrated"

# scalo ancora i dati
seu_int <- Seurat::ScaleData(seu_int, assay = "integrated")

seu_int <- Seurat::RunPCA(seu_int, npcs = 30) 
Seurat::DimPlot(seu_int, reduction = "pca", group.by = "Reads",
                cols = c("purple3", "royalblue", "mediumseagreen",
                         "orchid"  ,"steelblue1", "aquamarine3",
                         "thistle1", "slategray1", "darkseagreen1"))

# salvo palette
mycol <- c("purple3", "royalblue", "mediumseagreen",
           "orchid"  ,"steelblue1", "aquamarine3",
           "thistle1", "slategray1", "darkseagreen1")


#raggruppano bene

dir.create("./1.PCA")

ggsave(filename = "./1.PCA/1.PCA_variableGenes_Reads.png", 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

# Checking the cell cycle effect
seu_int <- Seurat::RunPCA(seu_int, npcs = 30, features=c(s.genes, g2m.genes))
Seurat::DimPlot(seu_int, group.by = "Phase")

# Ora guardo come il ciclo cellulare influisce sui variable genes
seu_int <- Seurat::RunPCA(seu_int)
Seurat::DimPlot(seu_int, group.by = "Phase")
ggsave(filename = "./1.PCA/2.PCA_on_Cellcycle.png", 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

# Now, basing on the plot I created, I have to decide if I want to regress out the cell cycling 
# features as they could affect the data, or if I don't care. 
# Reasons for regressing out could be:
#   
# Merging cycling and non-cycling cells of the same type in one cluster
# Merging G2/M and S phase in one cluster

# Note that correcting for cell cycling is performed at the scaling step. 
# It will therefore only influence analyses that use scaled data, like 
# dimensionality reduction and clustering. For e.g. differential gene expression 
# testing, we use the raw original counts (not scaled).

# Here I decide NOT to regress them out BECAUSE WE WANT TO KEEP THE 
# INFORMATION IN THIS STEP OF TEST.

# scaling and regressing out only on mito and count
seu_int <- Seurat::ScaleData(seu_int, vars.to.regress=c("percent.mito","nCount_RNA"),
                             features=rownames(seu_int))


# Faccio un backup

save.image(paste0(sample_name, "_seurat_integration.RData"))
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds"))


############## se avessi deciso di fare il regress out per il ciclo cellulare #####

# seu_int <- ScaleData(object=seu_int, vars.to.regress=c("S.Score", "G2M.Score", "nCount_RNA", "percent.mito"), 
#                      features=rownames(seu_int)) #rownames(seu) è come dire di considerare tutti i geni

# Backup
# save.image("integration.RData")
# saveRDS(seu_int, "seu_int.rds")

# And now I check again for the cell cycle effect on variable genes
# seu_int <- Seurat::RunPCA(seu_int)
# Seurat::DimPlot(seu_int, group.by = "Phase")
# molto meglio

# ggsave(filename = "./1.PCA/3.PCA_on_VariableGenes_gropup_by_phase_after_regr.out_nCount_percent.mito_CellCycle.png",
#        device = "png", width = 210, height = 190, units = "mm", dpi = 300)

################################################################################

# Before proceding with the UMAP I want to evaluate the nPCs to consider
# The elbow plot can help you in determining how many nPCs to use for downstream 
# analysis such as UMAP
Seurat::ElbowPlot(seu_int, ndims=50)

dir.create("./2.UMAP")
ggsave(filename = "./2.UMAP/1.ElbowPlot.png", device = "png", 
       width = 210, height = 190, units = "mm", dpi = 300)
# A 20 PCs si vede abbastanza bene il gomito ma considero 30 per essere più precisa

# UMAP
seu_int <- Seurat::RunUMAP(seu_int, reduction = "pca", dims = 1:30)

# by Reads
Seurat::DimPlot(seu_int, reduction = "umap", group.by = "Reads",
                cols = mycol, raster = F) # raster = F è per non restringere troppo i punti e ridurre la risoluzione

ggsave(filename = "./2.UMAP/2.UMAP_bf_clustering_Reads.png", device = "png", 
       width = 310, height = 290, units = "mm", dpi = 300)


# Ora splittiamo
# by Reads

Seurat::DimPlot(seu_int, reduction = "umap", split.by = "Reads", group.by = "Reads",
                ncol = 3,
                cols = mycol, raster = F)

ggsave(filename = "./2.UMAP/2b.UMAP_bf_clustering_split_Reads.png", device = "png", 
       width = 490, height = 310, units = "mm", dpi = 300)


# And we can visualize the CellCycle annotations:
Seurat::DimPlot(seu_int, group.by = "Phase", raster = F)
ggsave(filename = "./2.UMAP/2c.UMAP_bf_clustering_cellCycle.png", device = "png", 
       width = 310, height = 290, units = "mm", dpi = 300)

# Faccio un backup
save.image(paste0(sample_name, "_seurat_integration.RData")) 
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds")) 


########## CLUSTERING ########
seu_int <- Seurat::FindNeighbors(seu_int, dims = 1:30)
seu_int <- Seurat::FindClusters(seu_int, resolution = seq(0.1, 0.8, by=0.1))

# To view how clusters sub-divide at increasing resolution:
library(clustree)
clustree::clustree(seu_int@meta.data[,grep("integrated_snn_res", colnames(seu_int@meta.data))],
                   prefix = "integrated_snn_res.")

ggsave(filename = "./2.UMAP/3.Clustree.png", device = "png", 
       width = 280, height = 280, units = "mm", dpi = 300)

# You can view the UMAP coloring each cell according to a cluster id like this:
Seurat::DimPlot(seu_int, group.by = "integrated_snn_res.0.2", label = T, raster = F) # qui posso cambiare e vedere come viene


# # provo con 
# seu_int <- Seurat::FindClusters(seu_int, resolution = 0.15)
# Seurat::DimPlot(seu_int, group.by = "integrated_snn_res.0.15", label = T, raster = F)
# 
# seu_int <- Seurat::FindClusters(seu_int, resolution = 0.25)
# Seurat::DimPlot(seu_int, group.by = "integrated_snn_res.0.25", label = T, raster = F)
# 
# # quelle che mi interessano sono:
# UMAP015 <- Seurat::DimPlot(seu_int, group.by = "integrated_snn_res.0.15", label = TRUE, raster = F)
# UMAP02 <- Seurat::DimPlot(seu_int, group.by = "integrated_snn_res.0.2", label = TRUE, raster = F)
# UMAP025 <- Seurat::DimPlot(seu_int, group.by = "integrated_snn_res.0.25", label = TRUE, raster = F)
# UMAP03 <- Seurat::DimPlot(seu_int, group.by = "integrated_snn_res.0.3", label = TRUE, raster = F)

# library(patchwork)
# UMAP_res_oi <- (UMAP015 | UMAP02) / (UMAP025 | UMAP03)
# ggsave(filename = "./2.UMAP/4.UMAP_resolutions_of_interest.png", plot = UMAP_res_oi,
#        device = "png", width = 380, height = 210, units = "mm", dpi = 300)

# rm(UMAP_res_oi)
# rm(UMAP015)
# rm(UMAP02)
# rm(UMAP025)
# rm(UMAP03)
rm(cell_count_by_sample)

# I can also check for the percent.mito
Seurat::FeaturePlot(seu_int, features = c("percent.mito"), raster = F)
ggsave(filename = "./2.UMAP/5.UMAP_percent.mito.png",  
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

Seurat::FeaturePlot(seu_int, reduction = "umap", features = "percent.ribo", raster = F)
ggsave(filename = "./2.UMAP/6.UMAP_percent.ribo.png", 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

# And also for the cells expressing a high number of genes 
Seurat::FeaturePlot(seu_int, features = c("nFeature_RNA"), raster = F)
ggsave(filename = "./2.UMAP/7.UMAP_nFeature.png", 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

# or specific genes
#Seurat::FeaturePlot(seu_int, features = c("Apoe"))
# or both
#Seurat::FeaturePlot(seu_int, features = c("Apoe", "percent.mito"))

# or again for the Cell cycle phase
Seurat::DimPlot(seu_int, group.by = "Phase", raster = F)
ggsave(filename = "./2.UMAP/8.UMAP_CellCyclePhase.png", 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

# Mi sembra che con la resolution 0.2 abbia più senso quindi scelgo quella e poi vado a vedermi i marcatori

res <- "0.2"

Seurat::DimPlot(seu_int, group.by = paste0("integrated_snn_res.", res), label = T, raster = F) 
ggsave(filename = paste0("./2.UMAP/9.UMAP_res", res, "_nPCs0.30.png"), device = "png", 
       width = 210, height = 190, units = "mm", dpi = 300)

# Let’s therefore set the default identity of 
# each cell based on the clustering with resolution 0.2:
seu_int <- Seurat::SetIdent(seu_int, value = seu_int$integrated_snn_res.0.2)

# Faccio un backup
save.image(paste0(sample_name, "_seurat_integration.RData")) 
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds"))

############## MANUAL SELECTION OF CLUSTER #########################

# creo una tabella in cui estraggo solo le cellule del cluster 10 dalla tabella di seurat

# CL10 <- seu_int@meta.data
# dim(CL10)
# # 55701
# CL10 <- filter(CL10, integrated_snn_res.0.2 == "10")
# dim(CL10)
# # 460
# CL10 <- row.names(CL10)
# 
# # ora recupero le coordinate UMAP di tutte le cellule
# CL10_coord <- seu_int[["umap"]]@cell.embeddings
# CL10_coord <- cbind(cells = rownames(CL10_coord), CL10_coord)
# CL10_coord <- as.data.frame(CL10_coord)
# # da cui estraggo le coordinate per le Neural progenitor cells
# CL10_coord <- filter(CL10_coord, cells %in% CL10)
# dim(CL10_coord)
# # 460
# 
# # A questo punto ricavo le cellule di mio interesse, che saranno quelle del 
# # cluster 10 con UMAP_2 < 0
# 
# CL10_coord <- filter(CL10_coord, UMAP_2 < 0)
# dim(CL10_coord)
# # 138
# 
# # tengo solo il vettore
# CL10_coord <- CL10_coord$cells
# 
# # A questo punto mi creo una nuova colonna nel meta data di seu_int in cui 
# # ricopierò l'annotazione che avevo già (quindi quella integrated_snn_res.0.2),
# # e con un "ifelse" gli dirò poi di sostituire la nomenclatura alle cellule dei 
# # miei cluster selezionati manualmente.
# 
# # chiamo la nuova colonna "manual_0.2 e ci copio i valori di integrated_snn_res.0.2:
# seu_int@meta.data$manual_0.2 <- seu_int@meta.data$integrated_snn_res.0.2
# head(seu_int@meta.data)
# 
# # A questo punto gli dico che, in questa nuova colonna, deve sostituire con un 
# # nuovo nome le cellule che ho manualmente selezionato:
# 
# seu_int$manual_0.2 <- as.character(seu_int$manual_0.2)
# 
# seu_int$manual_0.2[rownames(seu_int@meta.data) %in% CL10_coord] <- "16"
# 
# head(seu_int@meta.data)
# 
# # Guardo ora la UMAP cpme viene:
# 
# # i colori cambiano poichè ho messo la colonna manual_0.15 come character quindi
# # me li mette in ordine alfabetico e devo riordinare i colori.
# 
# # mycol2 <- c("grey", "pink2", "darkolivegreen", "darkolivegreen", "palevioletred",
# #             "palevioletred", "#B3E5FC", "#B3E5FC", "royalblue", "#4DD0E1",
# #             "darkseagreen3", "forestgreen")
# 
# seu_int$manual_0.2 <- as.numeric(seu_int$manual_0.2)
# 
# Seurat::DimPlot(seu_int, group.by = "manual_0.2", label = TRUE,
#                 #cols = mycol2, 
#                 label.box = T, label.color = "black",
#                 repel = T)
# 
# 
# ggsave(filename = "./2.UMAP/8.UMAP_manual_0.2.png",
#        device = "png", width = 420, height = 310, units = "mm", dpi = 300)
# 
# # l'unica cosa è che avendo messo la colonna manual0.2 come "as.numeric", non mi 
# # prende più lo zero. Quindi i cluster sono numerati dall'1 al 17.
# # Devo ricordarmi di questa cosa

# Here the UMAP splitted by Reads

Seurat::DimPlot(seu_int, group.by = paste0("integrated_snn_res.", res), reduction = "umap",
                raster = F,
                #cols = mycol,
                split.by = "Reads",
                ncol = 3)

ggsave(filename = paste0("./2.UMAP/10.UMAP_res", res, "_byReads.png"),
       device = "png", width = 490, height = 280, units = "mm", dpi = 300)


# con le labels
Seurat::DimPlot(seu_int, group.by = paste0("integrated_snn_res.", res), reduction = "umap",
                raster = F,
                split.by = "Reads",
                ncol = 3,
                label = T)

ggsave(filename = paste0("./2.UMAP/10b.UMAP_res", res, "_byReads_labels.png"),
       device = "png", width = 490, height = 280, units = "mm", dpi = 300)


# Faccio ora un grafico sulla composizione dei cluster in base al campione
head(seu_int@meta.data)
meta <- seu_int@meta.data

# impostare la res!
meta %>%
  group_by(integrated_snn_res.0.2, Reads) %>%
  tally() %>%
  ggplot(data = ., aes(x = Reads, y = n, fill = integrated_snn_res.0.2)) +
  geom_bar(stat = "identity", color = "black", position = "fill") +
  ggtitle("Clusters in each Sample") +
  theme_classic() +
  labs(x = "", y = "fraction of cells")

ggsave(filename = "./2.UMAP/11.barplot_clusters_Reads.png", 
       device = "png", width = 480, height = 210, units = "mm", dpi = 300)


# Here I inspect cell cycle phases across clusters with the UMAP

DefaultAssay(seu_int) <- "integrated"
seu_int <- CellCycleScoring(seu_int,
                            s.features = s.genes,
                            g2m.features = g2m.genes,
                            set.ident = TRUE,
                            verbose = FALSE)



Seurat::DimPlot(seu_int, group.by = "Phase", split.by = "Reads",
                raster = F,
                ncol = 3)

ggsave(filename = "./2.UMAP/12.UMAP_CellCycle_byReads.png",    
       device = "png", width = 510, height = 280, units = "mm", dpi = 300)


# # Cell cycle phase by cluster
# meta %>%
#   group_by(integrated_snn_res.0.15, Phase)  %>%
#   tally() %>%
#   ggplot(data=., aes(x=integrated_snn_res.0.15, y=n, fill=Phase)) +
#   geom_bar(stat="identity",  color="black", position="fill") +
#   # scale_fill_manual(values = met.brewer("Egypt", 3)) +
#   ggtitle("Cell cycle phase by cluster") +
#   theme(plot.title = element_text(color="black", size=16, face="bold.italic"),
#         axis.text.x = element_text(angle = 0, face = "bold", color = "black", size=12, hjust =.5),
#         axis.title.x = element_text(face = "bold", color = "black", size = 14),
#         axis.text.y = element_text(angle = 0, face = "bold", color = "black", size=12),
#         axis.title.y = element_text(face = "bold", color = "black", size = 14),
#         legend.title = element_text(size = 0),
#         legend.text = element_text(face = "bold", color = "black", size = 12),
#         legend.position = "right",
#         panel.background = element_rect(fill = "white",colour = "black", size = 1, linetype = "solid")) +
#   labs(x = "", y = "fraction of cells")
# 
# ggsave(filename = "./2.UMAP/10.barplot_cellcycle_cluster.png", plot = plot12, 
#        device = "png", width = 280, height = 210, units = "mm", dpi = 300)

# Faccio un altro backup

rm(meta)
# rm(UMAP_res_oi)
# rm(UMAP015)
# rm(UMAP02)
# rm(UMAP025)
# rm(UMAP03)

save.image(paste0(sample_name, "_seurat_integration.RData")) 
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds")) 


##########################################################################
###################### DGE among samples ################################  
##########################################################################

# QUESTA PER ORA NON MI INTERESSA, 
# MA POTREBBE ESSERE INTERESSANTE DA FARE PER VEDERE QUEI CLUSTER

# The function FindAllMarkers performs a Wilcoxon plot to determine the genes differentially expressed between each cluster 
# and the rest of the cells. Other types of tests than the Wilcoxon test are available. 
# Check it out by running ?Seurat::FindAllMarkers.

# Prima di iniziare con la DGE mi devo assicurare di tornare a RNA Assay 
# Since we will start with differential gene expression, we set the default 
# assay back to “RNA”. 
# Also, we set the default identity to the cell type:
# Seurat::DefaultAssay(seu_int) <- "RNA"
# Seurat::Idents(seu_int) <- seu_int$condition
# 
# de_genes <- Seurat::FindAllMarkers(seu_int,  min.pct = 0.25,
#                                    logfc.threshold = 0.25,
#                                    min.diff.pct = -Inf,
#                                    only.pos = TRUE)
# 
# write.table(de_genes, file = "./3.DGE/1.DGE_ALLmarkers_bySample_nPCs30_man0.2.txt", 
#             row.names=F, col.names=T, quote=F, sep="\t")
# 
# # Subset the table to only keep the significant genes (PAdj<0.05), and you can save it as 
# # a csv file if you wish to explore it further. 
# de_genes_padj0.05 <- subset(de_genes, de_genes$p_val_adj<0.05)
# write.table(de_genes_padj0.05, file = "./3.DGE/2.DGE_ALLmarkers_bySample_nPCs30_res0.15_pAdj0.05.txt", 
#             row.names=F, col.names=T, quote=F, sep="\t")
# 
# 
# # extract the top 25/10/5 markers per cluster:
# library(dplyr)
# top25specific_markers <- de_genes_padj0.05 %>%
#   group_by(cluster) %>%
#   top_n(25, avg_log2FC)
# 
# top10specific_markers <- de_genes_padj0.05 %>%
#   group_by(cluster) %>%
#   top_n(10, avg_log2FC)
# 
# top5specific_markers <- de_genes_padj0.05 %>%
#   group_by(cluster) %>%
#   top_n(5, avg_log2FC)
# 
# # salvo quella con i 10 markers così poi gliela metto nel report
# write.table(top10specific_markers, file = "./3.DGE/3.top10markersforeachsample.txt",
#             sep = "\t", dec = ".", row.names = F)
# 
# # And generate e.g. a dotplot:
# library(dittoSeq)
# dittoSeq::dittoDotPlot(seu_int, vars = unique(top10specific_markers$gene), 
#                        group.by = "condition")
# 
# ditto_plot <- dittoSeq::dittoDotPlot(seu_int, vars = unique(top10specific_markers$gene), 
#                                      group.by = "condition")
# 
# 
# ggsave(filename = "./3.DGE/4.top10markers_foreachsample.png", plot = ditto_plot, 
#        device = "png", width = 380, height = 210, units = "mm", dpi = 300)
# 
# ## Heatmap sui top10
# 
# Seurat::DefaultAssay(seu_int) <- "integrated"
# 
# dge_heatmap <- DoHeatmap(seu_int, unique(top10specific_markers$gene))
# 
# ggsave(filename = "./3.DGE/5.top5Heatmap_bysample.png",
#        plot = dge_heatmap, device = "png", width = 580, height = 210,
#        units = "mm", dpi = 300)
# 
# 
# # Faccio un altro backup
# save.image("integration.RData") 
# saveRDS(seu_int, "seu_int.rds") 

##########################################################################
###################### DGE among clusters ################################  
##########################################################################

Seurat::DefaultAssay(seu_int) <- "RNA"
Seurat::Idents(seu_int) <- seu_int$integrated_snn_res.0.2


# For a (much!) faster implementation of the Wilcoxon Rank Sum Test,
# (default method for FindMarkers) please install the presto package
# --------------------------------------------
install.packages('devtools')
devtools::install_github('immunogenomics/presto')
# --------------------------------------------
#   After installation of presto, Seurat will automatically use the more 
# efficient implementation (no further action necessary).

de_genes <- Seurat::FindAllMarkers(seu_int,  min.pct = 0.25,
                                   logfc.threshold = 0.25,
                                   min.diff.pct = -Inf,
                                   only.pos = TRUE)

dir.create("./3.DGE")

write.table(de_genes, file = paste0("./3.DGE/1.DGE_ALLmarkers_byCluster_nPCs30_res", 
                                    res, ".txt"), 
            row.names=F, col.names=T, quote=F, sep="\t")

# Subset the table to only keep the significant genes (PAdj<0.05), and you can save it as 
# a csv file if you wish to explore it further. 
de_genes_padj0.05 <- subset(de_genes, de_genes$p_val_adj<0.05)
write.table(de_genes_padj0.05, file = paste0("./3.DGE/2.DGE_ALLmarkers_byCluster_nPCs30_res", 
                                             res, "_pAdj0.05.txt"), 
            row.names=F, col.names=T, quote=F, sep="\t")


# Faccio un altro backup
save.image(paste0(sample_name, "_seurat_integration.RData"))
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds")) 

# extract the top 25/10/5 markers per cluster:
library(dplyr)
top25specific_markers <- de_genes_padj0.05 %>%
  group_by(cluster) %>%
  top_n(25, avg_log2FC)

top10specific_markers <- de_genes_padj0.05 %>%
  group_by(cluster) %>%
  top_n(10, avg_log2FC)

top5specific_markers <- de_genes_padj0.05 %>%
  group_by(cluster) %>%
  top_n(5, avg_log2FC)

# salvo quella con i 10 markers così poi gliela metto nel report
write.table(top10specific_markers, file = "./3.DGE/3.top10markersforeachcluster.txt",
            sep = "\t", dec = ".", row.names = F)

# And generate e.g. a dotplot:
library(dittoSeq)

# class(seu_int$integrated_snn_res.0.2)
# 
# # La tabella a cui mi riferisco per il dittoplot è messa con i cluster
# # in ordine random. Devo quindi prima aggiustare quello.
# 
# class(top5specific_markers$cluster)
# top5specific_markers$cluster <- as.numeric(top5specific_markers$cluster)
# 
# top5specific_markers <- top5specific_markers %>%
#   arrange(cluster)
# 
# 
# top5specific_markers
# 
# manual_0.2_order <- c("1", "2", "3", "4", "5", "6", "7",
#                       "8", "9", "10", "11", "12", "13",
#                       "14", "15", "16", "17")  # Specify the desired order
# 
# # Convert "manual_0.2" to a factor with the custom order
# seu_int$manual_0.2 <- factor(seu_int$manual_0.2, levels = manual_0.2_order)

dittoSeq::dittoDotPlot(seu_int, vars = unique(top5specific_markers$gene), 
                       group.by = paste0("integrated_snn_res.", res))

ggsave(filename = "./3.DGE/4.top5markers_foreachcluster.png", 
       device = "png", width = 480, height = 210, units = "mm", dpi = 300)

# ## Heatmap sui top5

DefaultAssay(seu_int) <- "RNA"
DoHeatmap(seu_int, top5specific_markers$gene)


ggsave(filename = "./3.DGE/5.top5Heatmap.png",
       device = "png", width = 580, height = 210,
       units = "mm", dpi = 300)

# A volte la heatmap non funziona perchè ggplot ha una limitazione sulla resa dei plot e
# se ho più di 30k cellule non le plotta. Vedi --> https://github.com/satijalab/seurat/issues/2724
# La soluzione è quindi fare un downsampling e poi plottare

DoHeatmap(subset(seu_int, downsample = 2000), top5specific_markers$gene)

ggsave(filename = "./3.DGE/5.top5Heatmap.png",
       device = "png", width = 580, height = 210,
       units = "mm", dpi = 300)


# Faccio un altro backup
save.image(paste0(sample_name, "_seurat_integration.RData")) 
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds")) 

# ulteriore verifica 

VlnPlot(seu_int, features = c("nFeature_RNA",
                              "nCount_RNA",
                              "percent.mito",
                              "percent.ribo"), ncol = 2, pt.size = 0)

ggsave(filename = "./3.DGE/6.vln_plot_final.png", 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)


# Li guardo per campione. Prima nfeature

VlnPlot(seu_int, features = "nFeature_RNA",
        split.by = "Reads",
        pt.size = 0,
        cols = mycol)

ggsave(filename = "./3.DGE/7.vln_plot_final_byReads.png", 
       device = "png", width = 380, height = 210, 
       units = "mm", dpi = 300)


# e anche nCount

VlnPlot(seu_int, features = "nCount_RNA",
        split.by = "Reads",
        pt.size = 0,
        cols = mycol)

ggsave(filename = "./3.DGE/8.vln_plot_final_byReads2.png", 
       device = "png", width = 380, height = 210, 
       units = "mm", dpi = 300)


################ ANNOTATION #####################

# Utilizziamo Human Atlas
# Cell type annotation using SingleR

library(SingleR)
library(celldex)

# To do a fully automated annoation, we need a reference dataset of primary cells. 
# Any reference could be used. The package scRNAseq in Bioconductor includes several 
# scRNAseq datasets that can be used as reference to SingleR.


#################################################################################
##################   HPA annotation           ###################################
#################################################################################


# provo anche l'annotazione normale perchè dai feature plot mi sembra che 
# ci siano soprattutto altre cellule oltre a quelle immunitarie

DefaultAssay(seu_int) <- "integrated"
ref <- HumanPrimaryCellAtlasData()
class(ref)
table(ref$label.main)

# Now SingleR compares our normalized count data to a reference set, and finds the 
# most probable annation:
seu_int_SingleR_HPA <- SingleR::SingleR(test = Seurat::GetAssayData(seu_int, slot = "data"),
                                        ref = ref,
                                        labels = ref$label.main)


# See what’s in there by using head:
head(seu_int_SingleR_HPA)

# There are some annotations that contain only a few cells. They are usually not 
# of interest, and they clogg our plots. Therefore we remove them from the annotation:
labels <- seu_int_SingleR_HPA$labels
t <- table(labels)
other <- names(t)[t < 10]
labels[labels %in% other] <- NA

# In order to visualize it in our UMAP, we have to add the annotation to 
# seu_int@meta.data:
seu_int$HPA_annot <- labels

# We can plot the annotations in the UMAP. Here, we use a different package for 
# plotting (dittoSeq) as it has a bit better default coloring, and some other 
# plotting functionality we will use later on.

dittoSeq::dittoDimPlot(seu_int, var = "HPA_annot", 
                       size = 0.5, #do.label = T, labels.highlight = F
)

dir.create("./4.Annotation")

ggsave(filename = "./4.Annotation/1.UMAP_HPA_annot.png",  
       device = "png", width = 280, height = 210, units = "mm", dpi = 300)


rm(ref)
rm(seu_int_SingleR_HPA)

# Posso completare con quello sotto ma ci interessa più vedere le differenze che
# l'annotazione

# Ora guardo la UMAP per Reads 
Seurat::DimPlot(seu_int, group.by = "HPA_annot", #label = T,
                raster = F,
                pt.size = 0.9,
                #label.color = "white",
                #cols = mycol2,
                ncol = 3,
                split.by = "Reads")

ggsave(filename = "./4.Annotation/2.UMAP_by_Reads.png", 
       device = "png", width = 520, height = 410, units = "mm", dpi = 300)


# Check the cell type per Reads
dittoSeq::dittoBarPlot(seu_int, var = "HPA_annot", group.by = "Reads", 
                       #color.panel = mycol2
)

ggsave(filename = "./4.Annotation/3.CellType_per_Reads.png", 
       device = "png", width = 280, height = 210, units = "mm", dpi = 300)


#################################################################################


rm(labels)
rm(other)
rm(t)

########### salvo tutto ##############
save.image(paste0(sample_name, "_seurat_integration.RData"))
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds")) 


# USO ANNOTAZIONE FINE


DefaultAssay(seu_int) <- "integrated"
ref <- HumanPrimaryCellAtlasData()
class(ref)
table(ref$label.fine)

# Now SingleR compares our normalized count data to a reference set, and finds the 
# most probable annation:
seu_int_SingleR_HPA <- SingleR::SingleR(test = Seurat::GetAssayData(seu_int, slot = "data"),
                                        ref = ref,
                                        labels = ref$label.fine)

# There are some annotations that contain only a few cells. They are usually not 
# of interest, and they clogg our plots. Therefore we remove them from the annotation:
labels <- seu_int_SingleR_HPA$labels
t <- table(labels)
other <- names(t)[t < 10]
labels[labels %in% other] <- NA

# In order to visualize it in our UMAP, we have to add the annotation to 
# seu_int@meta.data:
seu_int$HPA_annot_fine <- labels

# We can plot the annotations in the UMAP. Here, we use a different package for 
# plotting (dittoSeq) as it has a bit better default coloring, and some other 
# plotting functionality we will use later on.

dittoSeq::dittoDimPlot(seu_int, var = "HPA_annot_fine", 
                       size = 0.5, #do.label = T, labels.highlight = F
)

ggsave(filename = "./4.Annotation/4.UMAP_HPA_annot_fine.png",  
       device = "png", width = 280, height = 210, units = "mm", dpi = 300)


# Posso completare con quello sotto ma ci interessa più vedere le differenze che
# l'annotazione

# Ora guardo la UMAP per Reads 
Seurat::DimPlot(seu_int, group.by = "HPA_annot_fine", #label = T,
                raster = F,
                pt.size = 0.9,
                #label.color = "white",
                #cols = mycol2,
                ncol = 3,
                split.by = "Reads")

ggsave(filename = "./4.Annotation/5.UMAP_by_Reads_fine.png", 
       device = "png", width = 820, height = 410, units = "mm", dpi = 300)


# Check the cell type per Reads
dittoSeq::dittoBarPlot(seu_int, var = "HPA_annot_fine", group.by = "Reads", 
                       #color.panel = mycol2
)

ggsave(filename = "./4.Annotation/6.CellType_per_Reads_fine.png", 
       device = "png", width = 280, height = 210, units = "mm", dpi = 300)


#################################################################################


rm(labels)
rm(other)
rm(t)
rm(ref)
rm(seu_int_SingleR_HPA)

########### salvo tutto ##############
save.image(paste0(sample_name, "_seurat_integration.RData"))
saveRDS(seu_int, paste0(sample_name, "_seu_int.rds")) 






