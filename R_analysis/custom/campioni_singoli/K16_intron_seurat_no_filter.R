setwd("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/data/campioni_singoli/K16_intron_seurat_no_filter/")

####### scRNAseq ######

library(spatstat.explore)
library(Seurat)
library(ggplot2)
library(dplyr)
library(Matrix)
library(gplots)
library(openxlsx)

#################################################################################
### Importing data matrix and creating Seurat object
#################################################################################

counts <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/out/object/sparse_matrix_intron_K16_seurat.rds")
sample_name = "K16"

# qui NON FILTRIAMO! Così ci rimane lo stesso numero di cellule degli altri due campioni!

# To generate a Seurat object, we will run CreateSeuratObject:  
# I'm going to filter and to keep
# 1. cells having at least 200 genes
# 2. Genes expressed in at least 5 cells
seu <- Seurat::CreateSeuratObject(counts = counts,
                                  project = sample_name,
                                  #min.cells=5,
                                  #min.features=200
                                  )


#########################################################################
# Visualizing QC per cell and gene
#########################################################################

# mitochondrial genes
seu <- Seurat::PercentageFeatureSet(seu, 
                                    pattern = "^MT-", 
                                    col.name = "percent.mito")
# ribosomal genes
seu <- Seurat::PercentageFeatureSet(seu, 
                                    pattern = "^RP[SL]",      
                                    col.name = "percent.ribo")

# hemoglobin genes (but not HBP)
seu <- Seurat::PercentageFeatureSet(seu,
                                    pattern = "^HB[^(P)]",
                                    col.name = "percent.globin")

#Now we can plot the distribution of these percentages in a violin plot:
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mito", 
                          "percent.ribo"), 
        ncol=4) #pt.size = 0)

ggsave(filename = paste0("./1.QC/2.", sample_name, "_summary_features.png"), 
       device = "png", width = 210, height = 190, units = "mm", 
       dpi = 300)

# Anche qui non ci sono reads mitocondriali

# We can also evaluate the relative expression of other genes in our dataset, for 
# example, the ones that are most highly expressed. Some very highly expressed 
# genes might point to a technical cause, and we might consider to remove them. 
# Below you will find a simple function to generate a boxplot of relative counts 
# per gene per cell. Load it into your environment and run it on your seu object:
library(ggplot2)
library(Matrix)
library(Seurat)

most_expressed_boxplot <- function(object, ngenes = 20){
  
  # matrix of raw counts
  cts <- Seurat::GetAssayData(object, assay = "RNA", slot = "counts")
  
  # get percentage/cell
  cts <- t(cts)/colSums(cts)*100
  medians <- apply(cts, 2, median)
  
  # get top n genes
  most_expressed <- order(medians, decreasing = T)[ngenes:1]
  most_exp_matrix <- as.matrix((cts[,most_expressed]))
  
  # prepare for plotting
  most_exp_df <- stack(as.data.frame(most_exp_matrix))
  colnames(most_exp_df) <- c("perc_total", "gene")
  
  # boxplot with ggplot2
  boxplot <- ggplot(most_exp_df, aes(x=gene, y=perc_total)) +
    geom_boxplot() +
    coord_flip()
  return(boxplot)
}

most_expressed_boxplot(seu, 20)

# Obviously we have mitochondrial genes but we are going to remove them.
# As for most 10X based poly-A enriched single cell datasets, we find a relatively 
# high expression of MALAT1. Many researchers choose to remove it, but it can have 
# biological relevance (e.g. Shaat et al. 2021). 

ggsave(filename = paste0("./1.QC/3.", sample_name, "_most_expressed_genes.png"), 
       device = "png", width = 210, height = 190, units = "mm", 
       dpi = 300)


#####################################################

# sulla base dei violin plots filtro come segue:

# seu <- subset(seu, subset = nFeature_RNA > 200 & 
#                 nFeature_RNA < 4000 &             
#                 percent.mito < 25)

# NON FILTRO

# To evaluate this did the trick we can visualize those parameters again in a 
# violin plot:
# Seurat::VlnPlot(seu, features = c("nFeature_RNA",
#                                            "nCount_RNA",
#                                            "percent.mito",
#                                            "percent.ribo"), ncol = 4) #pt.size = 0)
# 
# ggsave(filename = paste0("./1.QC/4.", sample_name, "_summary_features_after_filtering.png"), 
#        device = "png", width = 210, height = 190, units = "mm", dpi = 300)

#########################################################################
# NORMALIZATION AND DETECTION OF VARIABLE FEATURES
#########################################################################

seu <- Seurat::NormalizeData(seu,
                             normalization.method = "LogNormalize",
                             scale.factor = 10000)

seu <- Seurat::FindVariableFeatures(seu,
                                    selection.method = "vst",
                                    nfeatures = 2000)

# Let’s have a look at the 10 most variable genes:
# Identify the 10 most highly variable genes
# I can also take a look at the top 20 or whatever I want 
top10 <- head(Seurat::VariableFeatures(seu), 10)
top10

# We can plot them in a nicely labeled scatterplot:
vf_plot <- Seurat::VariableFeaturePlot(seu)

plot5 <- LabelPoints(plot=vf_plot, points=top10, repel=TRUE)

ggsave(filename = paste0("./1.QC/5.", sample_name, "_top10variableGenes_after_normalization.png"), 
       plot = plot5, device = "png", width = 210, height = 190, units = "mm", dpi = 300)

rm(plot5)
rm(vf_plot)

#########################################################################
# SCALING
#########################################################################

# The first scaling is performed without specifying the variants we want to regress out
seu <- Seurat::ScaleData(seu,
                         features = rownames(seu)) # rownames(seu) per dire che voglio all genes


seu <- Seurat::RunPCA(seu)  # Here, if not specified through "features", PCA is performed only on variable features
# so taking into account only genes which varies and not all the genes.

# To view the PCA plot:
Seurat::DimPlot(seu, reduction = "pca")

# Faccio backup
save.image("K16_introns_seurat.RData")
saveRDS(seu, "K16_introns_seurat.rds")

########################################################################################

# Now we want to regress out for the features that could affect the analysis
# This features are the number of features nFeature_RNA and the percent.mito

# Prima però voglio sapere se nella regressione devo includere il ciclo cellulare:

# We want to investigate if cell cycle has some kind of effect on our data
# but first we need to annotate cells according to cycling phase

# First we extract the built-in genes for cell cycling:

s.genes <- Seurat::cc.genes.updated.2019$s.genes
g2m.genes <- Seurat::cc.genes.updated.2019$g2m.genes

# Now we run the function:
seu <- Seurat::CellCycleScoring(seu,
                                s.features = s.genes,
                                g2m.features = g2m.genes)

# And we can visualize the annotations:
# guardo prima come viene la PCA sui geni del ciclo cellulare
seu <- Seurat::RunPCA(seu, features=c(s.genes, g2m.genes))
Seurat::DimPlot(seu)
Seurat::DimPlot(seu, group.by = "Phase")

# Ora guardo come il ciclo cellulare influisce sui variable genes
seu <- Seurat::RunPCA(seu, features = VariableFeatures(seu))
Seurat::DimPlot(seu)
Seurat::DimPlot(seu, group.by = "Phase")

ggsave(filename = paste0("./2.PCA/1.", sample_name, "_PCA_on_VariableGenes_gropup_by_phase.png"), 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

# Now, basing on the plot I created, I have to decide if I want to regress out the cell cycling 
# features as they could affect the data, or if I don't care. 

# Here I decide not to regress them out since the distribution of the variable genes 
# in the PCA is not affected by the Cell Cycle phase (see plot)


seu <- Seurat::ScaleData(seu,
                         vars.to.regress=c("nFeature_RNA", "percent.mito"),
                         features = rownames(seu)) # rownames(seu) per dire che voglio all genes

# if I want to regress for cell cycle too

#seu <- ScaleData(object=seu, vars.to.regress=c("S.Score", "G2M.Score", "nFeature_RNA", "percent.mito"), 
#                 features=rownames(seu)) #rownames(seu) è come dire di considerare tutti i geni

# Faccio backup
save.image("K16_introns_seurat.RData")
saveRDS(seu, "K16_introns_seurat.rds")

# and we perform the PCA again
seu <- Seurat::RunPCA(seu)  
# To view the PCA plot:
Seurat::DimPlot(seu, reduction = "pca")

seu <- Seurat::RunPCA(seu, features = VariableFeatures(seu))
Seurat::DimPlot(seu)
ggsave(filename = paste0("./2.PCA/2.", sample_name, 
                         "_PCA_on_VariableGenes_after_regr.out_nFeature_percent.mito.png"), 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

################################################################################

# We can generate heatmaps according to the correlations with the different dimensions of our PCA:
Seurat::DimHeatmap(seu, dims = 1:12, cells = 500, balanced = TRUE)

# Ho scelto PC1
Seurat::DimHeatmap(seu, dims = 1:1, cells = 500, balanced = TRUE)
# ggsave(filename = paste0("./2.PCA/3.", sample_name, "_Heatmap_PC1.png"), 
#        device = "png", width = 210, height = 190, units = "mm", dpi = 300)

# 3. The elbow plot can help you in determining how many nPCs to use for downstream analysis such as UMAP
plot11 <- Seurat::ElbowPlot(seu, ndims=40)
ggsave(filename = paste0("./2.PCA/4.", sample_name, "_ElbowPlot.png"), 
       plot = plot11, device = "png", width = 210, height = 190, units = "mm", dpi = 300)

rm(plot11)

seu <- Seurat::RunUMAP(seu, dims = 1:30)   # proviamo con nPCs=30
Seurat::DimPlot(seu, reduction = "umap")
ggsave(filename = paste0("./3.UMAP/1.", sample_name, "_UMAP_bfClustering.png"), 
       device = "png", width = 210, height = 190, units = "mm", 
       dpi = 300)

rm(counts)

# FACCIO BACKUP
save.image("K16_introns_seurat.RData")
saveRDS(seu, "K16_introns_seurat.rds")


#########################################################################
# CLUSTERING
#########################################################################

seu <- Seurat::FindNeighbors(seu, dims = 1:30)
seu <- Seurat::FindClusters(seu, resolution = seq(0.1, 0.8, by=0.1))

# Cluster id of each cell is added to the metadata object, as a new column for 
# each resolution tested:

# To view how clusters sub-divide at increasing resolution:
library(clustree)
clustree::clustree(seu@meta.data[,grep("RNA_snn_res", colnames(seu@meta.data))],
                   prefix = "RNA_snn_res.")

ggsave(filename = paste0("./3.UMAP/2.", sample_name, "_Clustree.png"), 
       device = "png", width = 280, height = 280, units = "mm", 
       dpi = 300)

# You can view the UMAP coloring each cell according to a cluster id like this:
Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.2", label = TRUE) 
# qui posso cambiare e vedere come viene

# seu <- Seurat::FindClusters(seu, resolution = 0.25)
# Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.25", label = TRUE)

# Per ora mi convince di più la 0.2 


# FACCIO BACKUP
save.image("K16_introns_seurat.RData")
saveRDS(seu, "K16_introns_seurat.rds")

Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.2", label = TRUE)

ggsave(filename = paste("./3.UMAP/3.", sample_name, "_UMAP_res0.2_nPC30_.png"), 
       device = "png", width = 280, height = 210, units = "mm", 
       dpi = 300)


# I can also check for the other features

Seurat::FeaturePlot(seu, features = c("percent.mito"),
                    pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/4.", sample_name, "_UMAP_res0.2_percent.mito.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)

Seurat::FeaturePlot(seu, features = c("percent.ribo"),
                    pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/5.", sample_name, "_UMAP_res0.2_percent.ribo.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)

Seurat::FeaturePlot(seu, features = c("nFeature_RNA"),
                    pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/6.", sample_name, "_UMAP_res0.2_nFeature.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)

Seurat::FeaturePlot(seu, features = c("nCount_RNA"),
                    pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/7.", sample_name, "_UMAP_res0.2_nCount.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)

# or again for the Cell cycle phase
Seurat::DimPlot(seu, group.by = "Phase",
                pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/8.", sample_name, "_UMAP_res0.2_nPCs30_CellCyclePhase.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)


# Let’s therefore set the default identity of 
# each cell based on the clustering with resolution 0.2:
seu <- Seurat::SetIdent(seu, value = seu$RNA_snn_res.0.2)

# FACCIO BACKUP
saveRDS(seu, "K16_introns_seurat.rds") 
save.image("K16_introns_seurat.RData")

# Adesso inizio a fare la DGE con i cluster che ho 

#########################################################################
# DGE AMONG CLUSTERS
#########################################################################

# The function FindAllMarkers performs a Wilcoxon plot to determine the genes differentially expressed between each cluster 
# and the rest of the cells. Other types of tests than the Wilcoxon test are available. 
# Check it out by running ?Seurat::FindAllMarkers.
# Now run analysis:
de_genes <- Seurat::FindAllMarkers(seu,  min.pct = 0.25,
                                   logfc.threshold = 0.25,
                                   min.diff.pct = -Inf,
                                   only.pos = TRUE)

write.table(de_genes, paste("./4.DGE/1.",sample_name,"_DGE_markers_nPCs30_res0.2.txt", 
                            sep=""), 
            row.names=F, col.names=T, quote=F, sep="\t")

# Subset the table to only keep the significant genes (PAdj<0.05), and you can save it as 
# a csv file if you wish to explore it further. 
de_genes_padj0.05 <- subset(de_genes, de_genes$p_val_adj<0.05)
write.table(de_genes_padj0.05, paste("./4.DGE/2.",sample_name,"_DGE_markers_nPCs30_res0.2_filteredPAdj0.05.txt",sep=""), 
            row.names=F, col.names=T, quote=F, sep="\t")

#################### the following is nice but doesn't run on R 4.0 ################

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

write.table(top10specific_markers, file = "./4.DGE/3.top10markers.txt",
            sep = "\t", dec = ".", row.names = F)

# And generate e.g. a dotplot:
library(dittoSeq)
dittoSeq::dittoDotPlot(seu, vars = unique(top5specific_markers$gene), 
                       group.by = "RNA_snn_res.0.1")


ggsave(filename = paste("./4.DGE/4.", sample_name, "_top5markers.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)

##############################################################################


# Faccio un altro backup
save.image("K16_introns_seurat.RData") 
saveRDS(seu, "K16_introns_seurat.rds") 

################ ANNOTAZIONE CON SINGLER #########################

library(SingleR)
library(celldex)

# To do a fully automated annoation, we need a reference dataset of primary cells. 
# Any reference could be used. The package scRNAseq in Bioconductor includes several 
# scRNAseq datasets that can be used as reference to SingleR.

ref <- MonacoImmuneData()
class(ref)
table(ref$label.main)

# Now SingleR compares our normalized count data to a reference set, and finds the 
# most probable annation:
seu_int_SingleR_Monaco <- SingleR::SingleR(test = Seurat::GetAssayData(seu, slot = "data"),
                                           ref = ref,
                                           labels = ref$label.main)

# There are some annotations that contain only a few cells. They are usually not 
# of interest, and they clogg our plots. Therefore we remove them from the annotation:
labels <- seu_int_SingleR_Monaco$labels
t <- table(labels)
other <- names(t)[t < 10]
labels[labels %in% other] <- NA

# In order to visualize it in our UMAP, we have to add the annotation to 
# seu_int@meta.data:
seu$M_annot <- labels

# We can plot the annotations in the UMAP. 

dittoSeq::dittoDimPlot(seu, var = "M_annot", 
                       size = 1, 
                       #do.label = T, 
                       labels.highlight = F
)

ggsave(filename = "./5.Annotation/1.UMAP_Mon_annot.png", 
       device = "png", width = 280, height = 210, units = "mm", dpi = 300)


rm(seu_int_SingleR_Monaco)
rm(ref)

# Faccio un altro backup
save.image("K16_introns_seurat.RData") 
saveRDS(seu, "K16_introns_seurat.rds") 


########################## HPA annotation #####################################

ref <- HumanPrimaryCellAtlasData()

seu_int_SingleR_HPA <- SingleR::SingleR(test = Seurat::GetAssayData(seu, slot = "data"),
                                           ref = ref,
                                           labels = ref$label.main)

# There are some annotations that contain only a few cells. They are usually not 
# of interest, and they clogg our plots. Therefore we remove them from the annotation:
labels <- seu_int_SingleR_HPA$labels
t <- table(labels)
other <- names(t)[t < 10]
labels[labels %in% other] <- NA

# In order to visualize it in our UMAP, we have to add the annotation to 
# seu_int@meta.data:
seu$HPA <- labels

# We can plot the annotations in the UMAP. 

dittoSeq::dittoDimPlot(seu, var = "HPA", 
                       size = 1, 
                       #do.label = T, 
                       labels.highlight = F
)

ggsave(filename = "./5.Annotation/2.UMAP_HPA_annot.png", 
       device = "png", width = 280, height = 210, units = "mm", dpi = 300)


rm(seu_int_SingleR_HPA)
rm(ref)

# Faccio un altro backup
save.image("K16_introns_seurat.RData") 
saveRDS(seu, "K16_introns_seurat.rds") 


