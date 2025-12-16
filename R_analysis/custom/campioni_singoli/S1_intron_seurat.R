setwd("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/data/campioni_singoli/S1_intron_seurat/")

####### scRNAseq ######

library(Seurat)
library(Matrix)
library(ggplot2)
library(dplyr)
library(gplots)
library(openxlsx)

#################################################################################
### Importing data matrix and creating Seurat object
#################################################################################

counts <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/R_analysis/out/object/sparse_matrix_intron_S1_seurat.rds")
sample_name = "S1_introns"

# To generate a Seurat object, we will run CreateSeuratObject:  
# I'm going to filter and to keep
# 1. cells having at least 200 genes
# 2. Genes expressed in at least 5 cells
seu <- Seurat::CreateSeuratObject(counts = counts,
                                  project = sample_name,
                                  min.cells=5,
                                  min.features=200)

# Rimangono 647 cellule

# Have a look at the counts
seu@meta.data
# I can make an histogram of the counts
hist(seu$nCount_RNA)
Seurat::FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

#########################################################################
# Visualizing QC per cell and gene
#########################################################################

# While generating the Seurat object, there were already some quality measures 
# calculated for each cell, namely the total UMI counts per cell (nCount_RNA) and 
# the total number of detected features per cell (nFeature_RNA). We can plot those 
# and evaluate their distribution per sample:
Seurat::VlnPlot(seu, features = c("nCount_RNA",
                                  "nFeature_RNA"))
# Non lo salvo perchè salvo direttamente quello dopo con la percent.mito

# Single cells have often undergone sampling and/or dissociation and/or sorting. 
# Therefore, there are often cells and genes in your dataset that cause variation 
# due to technical reasons. In the following steps, we will visualize those and 
# make decisions on whether or not to remove cells or genes with extreme values.
# 
# We will start with calculating the percentage of counts coming from transcript 
# types:
#   
# Mitochondrial genes: If a cell membrane is damaged, it looses free RNA quicker 
# compared to mitochondrial RNA, because the latter is part of the mitochondrion. 
# A high relative amount of mitochondrial counts can therefore point to damaged 
# cells (Lun et al. 2016).
# 
# Ribosomal genes: Although rRNA transcripts are depleted due to poly-A enrichment, 
# they are often abundant. They do not point to specific issues, but it can be good 
# to have a look at their relative abundance. Sometimes, they might even have a 
# biological relevance (e.g. Caron et al. 2020).
# 
# Hemoglobin genes: these transcripts are very abundant in erythrocytes. Depending 
# on your application, you can expect ‘contamination’ of erythrocytes and select 
# against it.

# In order to have an idea about the relative counts of these type of genes in our 
# dataset, we can calculate their expression as relative counts in each cell. We 
# do that by selecting genes based on patterns (e.g. ^MT- matches with all gene 
# names starting with MT, i.e. mitochondrial genes):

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

# the function PercentageFeatureSet adds a column to meta.data, specifying the 
# percentage of counts for the specified gene sets.

# Now I can check the metadata again to see the new information:
head(seu@meta.data)

#Now we can plot the distribution of these percentages in a violin plot:
Seurat::VlnPlot(seu, features = c("percent.mito",
                                  "percent.ribo",
                                  "percent.globin"
))


# posso fare anche questo grafico riassuntivo
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mito",
                          "percent.ribo"), 
        ncol=4) #pt.size = 0)

ggsave(filename = paste0("./1.QC/1.", sample_name, "_summary_features.png"), 
       device = "png", width = 210, height = 190, units = "mm", 
       dpi = 300)

# Mi sembrano dati molto buoni

# I can also plot one feature against the other to check for some correlation. 
Seurat::FeatureScatter(seu, 
                       feature1 = "percent.mito", 
                       feature2 = "percent.ribo")  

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

ggsave(filename = paste0("./1.QC/2.", sample_name, "_most_expressed_genes.png"), 
       device = "png", width = 210, height = 190, units = "mm", 
       dpi = 300)


#####################################################

# qui non filtro ma tengo tutte le cellule

# sulla base dei violin plots filtro come segue:

# seu <- subset(seu, subset = nFeature_RNA > 200 & 
#                 nFeature_RNA < 7500 &             
#                 percent.mito < 10)


# To evaluate this did the trick we can visualize those parameters again in a 
# violin plot:
# Seurat::VlnPlot(seu, features = c("nFeature_RNA",
#                                   "nCount_RNA",
#                                   "percent.mito",
#                                   "percent.ribo"), ncol = 4) #pt.size = 0)
# 
# ggsave(filename = paste0("./1.QC/3.", sample_name, "_summary_features_after_filtering.png"), 
#        device = "png", width = 210, height = 190, units = "mm", dpi = 300)

#########################################################################
# NORMALIZATION AND DETECTION OF VARIABLE FEATURES
#########################################################################

# After removing unwanted cells from the dataset, the next step is to normalize the data. 
# By default, Seurat employs a global-scaling normalization method "LogNormalize" that 
# normalizes the feature expression measurements for each cell by the total expression, 
# multiplies this by a scale factor (10,000 by default), and log-transforms the result. 
# Normalized values are stored in the “RNA” assay (as item of the @assay slot) of the 
# seu object.

seu <- Seurat::NormalizeData(seu,
                             normalization.method = "LogNormalize",
                             scale.factor = 10000)

# As you might have noticed, this function takes the object seu as input, and it returns it to an object named seu. 
# We can do this because the output of such calculations are added to the object, without loosing information.

# We next calculate a subset of features that exhibit high cell-to-cell variation in the dataset 
# (i.e, they are highly expressed in some cells, and lowly expressed in others). Focusing on these genes in 
# downstream analysis helps to highlight biological signal in single-cell datasets. The procedure in Seurat models 
# the mean-variance relationship inherent in single-cell data, and is implemented in the FindVariableFeatures() function. 
# By default, 2,000 genes (features) per dataset are returned and these will be used in downstream analysis, like PCA.
# 2000 ~ 10% of total genes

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

vf_plot <- LabelPoints(plot=vf_plot, points=top10, repel=TRUE)

ggsave(filename = paste0("./1.QC/4.", sample_name, "_top10variableGenes_after_normalization.png"), 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

rm(vf_plot)

#########################################################################
# SCALING
#########################################################################

# Next, we apply scaling, a linear transformation that is a standard pre-processing step 
# prior to dimensional reduction techniques like PCA. The ScaleData() function 
# 1. shifts the expression of each gene, so that the mean expression across cells is 0
# 2. scales the expression of each gene, so that the variance across cells is 1
# This step gives equal weight in downstream analyses, so that highly-expressed genes do 
# not dominate. 
# The results of this are stored in seu$RNA@scale.data

# The first scaling is performed without specifying the variants we want to regress out
seu <- Seurat::ScaleData(seu,
                         features = rownames(seu)) # rownames(seu) per dire che voglio all genes


###### PCA #####
# Once the data is normalized, scaled and variable features have been identified, 
# we can start to reduce the dimensionality of the data. For the PCA, by default, 
# only the previously determined variable features are used as input, but can be 
# defined using features argument if you wish to specify a vector of genes. 
# The PCA will only be run on the variable features, that you can check with 
# VariableFeatures(seu).

seu <- Seurat::RunPCA(seu)  # Here, if not specified through "features", PCA is performed only on variable features
# so taking into account only genes which varies and not all the genes.

# To view the PCA plot:
Seurat::DimPlot(seu, reduction = "pca")

######### The following is optional and it depends on the type of analysis ############
#' We can colour the PCA plot according to any factor that is present in 
#' @meta.data, or for any gene. For example we can take the column percent.mito:

Seurat::FeaturePlot(seu, reduction = "pca", features = "percent.mito")
Seurat::FeaturePlot(seu, reduction = "pca", features = "percent.ribo")

# It is also possible to generate a PCA plot where color is according to counts of a gene 
# (i.e. gene expression). For example one of the most variable genes (e.g. APOE).
# Seurat::FeaturePlot(seu, reduction = "pca", features = "APOE")

# Faccio backup
save.image("S1_intron_seurat.RData")
saveRDS(seu, "S1_intron_seurat.rds")

########################################################################################

# Now we want to regress out for the features that could affect the analysis
# This features are the number of features nFeature_RNA and the percent.mito

# Prima però voglio sapere se nella regressione devo includere il ciclo cellulare:

# We want to investigate if cell cycle has some kind of effect on our data
# but first we need to annotate cells according to cycling phase

# The function CellCycleScore uses AddModuleScore to get a score for the G2/M and 
# S phase (the mitotic phases in which cell is cycling). In addition, 
# CellCycleScore assigns each cell to either the G2/M, S or G1 phase.
# 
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
# Reasons for regressing out could be:
#   
# Merging cycling and non-cycling cells of the same type in one cluster
# Merging G2/M and S phase in one cluster

# Note that correcting for cell cycling is performed at the scaling step. 
# It will therefore only influence analyses that use scaled data, like 
# dimensionality reduction and clustering. For e.g. differential gene expression 
# testing, we use the raw original counts (not scaled).

# Here I decide NOT to regress them out since the distribution of the variable genes 
# in the PCA is not affected by the Cell Cycle phase (see plot). Moreover, I regressed the cell cycle
# also in the previous samples and I want to be consistent before the integration

# If I do not want to regress for cell cycle

# seu <- Seurat::ScaleData(seu,
#                          vars.to.regress=c("nFeature_RNA", "percent.mito"),
#                          features = rownames(seu)) # rownames(seu) per dire che voglio all genes

# if I want to regress for cell cycle too

seu <- Seurat::ScaleData(seu, 
                         vars.to.regress=c("S.Score", "G2M.Score", "nFeature_RNA", "percent.mito"), 
                         features=rownames(seu)) #rownames(seu) è come dire di considerare tutti i geni


# Faccio backup

rm(counts)
rm(vf_plot)
rm(most_expressed_boxplot)

save.image("S1_intron_seurat.RData")
saveRDS(seu, "S1_intron_seurat.rds")


# and we perform the PCA again
seu <- Seurat::RunPCA(seu)  # Here, if not specified through "features", PCA is performed only on variable features
# so taking into account only genes which varies and not all the genes.
# To view the PCA plot:
Seurat::DimPlot(seu, reduction = "pca")

seu <- Seurat::RunPCA(seu, features = VariableFeatures(seu))
Seurat::DimPlot(seu)
Seurat::DimPlot(seu, group.by = "Phase")
ggsave(filename = paste0("./2.PCA/2.", sample_name, 
                         "_PCA_on_VariableGenes_after_regr.out_nFeature_percent.mito_cellcycle.png"), 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

################################################################################

# Once I have decided the best way to scale my data with the features I want to regress out, I can:
# 1. Run the PCA on the variable genes and see how the cell cycle regression has changed the data
# 2. Produce the heatmaps
# 3. Create the elbow plot in order to choose the number of components (nPCs) I want to use

# 1. Run PCA on variable genes and save it
seu <- Seurat::RunPCA(seu) # if not specified, features will be = VariableFeatures(seu)
plot7 <- Seurat::DimPlot(seu, reduction="pca")

# 2. We can generate heatmaps according to the correlations with the different dimensions of our PCA:
Seurat::DimHeatmap(seu, dims = 1:12, cells = 500, balanced = TRUE)

# Ho scelto PC2
Seurat::DimHeatmap(seu, dims = 1:2, cells = 500, balanced = TRUE)
ggsave(filename = paste0("./2.PCA/3.", sample_name, "_Heatmap_PC2.png"), 
       device = "png", width = 210, height = 190, units = "mm", dpi = 300)

# 3. The elbow plot can help you in determining how many nPCs to use for downstream analysis such as UMAP
plot11 <- Seurat::ElbowPlot(seu, ndims=40)
ggsave(filename = paste0("./2.PCA/4.", sample_name, "_ElbowPlot.png"), 
       plot = plot11, device = "png", width = 210, height = 190, units = "mm", dpi = 300)

rm(plot11)

# in the step RunPCA by default only 50pcs 
# are calculated, so the maximum that we can consider in further steps are 50, 
# if more precision makes sense, for instance, if the genes that is of interest 
# for your study is not present when the RunPCA was calculated, then an increase 
# in the number of components calculated at start might be interesting to be 
# considered. Taking too few PCs we have a « blob » everything looks connected. 
# Too many PCs tends to separate everything. Personally it is more interesting for 
# me too have maybe 2 clusters separated of epithelial cells that I then group for 
# further downstream analysis rather than having very distinct cells being clustered 
# together. So I would rather take the « elbow » of the elbow plot a bit further 
# to the right.

# The elbow plot ranks principle components based on the percentage of variance 
# explained by each one. Where we observe an “elbow” or flattening curve, the 
# majority of true signal is captured by this number of PCs, eg around 30 PCs 
# for the seu dataset.
# Including too many PCs usually does not affect much the result, while including 
# too few PCs can affect the results very much.
# UMAP: The goal of these algorithms is to learn the underlying manifold of the 
# data in order to place similar cells together in low-dimensional space.

seu <- Seurat::RunUMAP(seu, dims = 1:30)   # proviamo con nPCs=30
Seurat::DimPlot(seu, reduction = "umap")
ggsave(filename = paste0("./3.UMAP/1.", sample_name, "_UMAP_bfClustering.png"), 
       device = "png", width = 250, height = 190, units = "mm", 
       dpi = 300)

# FACCIO BACKUP
save.image("S1_intron_seurat.RData")
saveRDS(seu, "S1_intron_seurat.rds")


#########################################################################
# DOUBLET FINDER                 per ora non lo faccio
#########################################################################


# remotes::install_github('chris-mcginnis-ucsf/DoubletFinder') questo è quello ufficiale
# remotes::install_github('lzmcboy/DoubletFinder_204_fix')
# remotes::install_github('egeulgen/DoubletFinder')

library(DoubletFinder)

# libraries ---------------------------------------------------------------
library(scater)
library(Seurat)
library(tidyverse)
library(robustbase)
library(patchwork)
library(DoubletFinder)
library(purrr)
library(fields)
library(parallel)  # assicurarsi che parallel venga installato correttamente


########################### queste sotto sono le prove per farlo funzionare ################################

# specify the version of Seurat Assay -------------------------------------
# set seurat compatible with seurat4 workflow
options(Seurat.object.assay.version = "v5")

# read in the data --------------------------------------------------------
# load the LUT of the doublet rate estimate
df_doublet <- read.csv("dublets_rate_2023.csv")

# read in the sample object from Francesca
test <- readRDS("/beegfs/scratch/ric.cosr/ric.cosr/ric.cossu/CossuG_2128_scRNAseq3/data/campioni_singoli/CD56_minus_PAO12790/PAO_CD56_minus.rds")
# EDA ---------------------------------------------------------------------
# check the version of the assay
class(test@assays$RNA)
list_datasc_fixed <- list(PAO_CD56_minus = test)

# pre-process the data for doublet detection ------------------------------
# This step is needed for DoubletFinder. For the doublet removal I need to run the full pre-processing steps.
list_datasc_fixed_norm <- lapply(list_datasc_fixed, function(x){
  datasc_filter <- x %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData() %>%
    RunPCA() %>%
    FindNeighbors(dims = 1:30) %>%
    FindClusters() %>%
    RunUMAP(dims = 1:30)
  return(datasc_filter)})


# DoubletFinder -----------------------------------------------------------
# filter the dataset ======================================================
# determine the number of cell recovered
# df_doublet <- read_csv("data/doublets.csv")
# #notice that I have update the file with doublets rate
# df_doublet <- read_csv("../../data/dublets_rate_2023.csv")

#use this step to remove potentially problematic samples
list_datasc_fixed_norm_fix <- list_datasc_fixed_norm[!names(list_datasc_fixed_norm)%in%c("06_cr_61")]
list_datasc_fixed_norm_fix <- list_datasc_fixed_norm

# define the specific doublet rate per dataset =============================
# this is based on the table shared from 10x
# notice that in this case we should evaluate carefully how many doublets to assign to sample prepared with more than 30k cells. 
# In this cases we are using the same rate applied to 30k

list_nExp <- lapply(list_datasc_fixed,function(x){
  recover_cell <- dim(x)[2]
  recover_cell
  # pick the rate with the lowest distance form the reference
  df_delta <- df_doublet %>% 
    mutate(abs_delta = abs(CellRecovered-recover_cell)) %>% 
    arrange(abs_delta)
  
  df_delta$MultipletRate[1]
})


# run the simulation for doublet finder ===================================
list_datasc_fixed_norm_doublet <- pmap(list(list_datasc_fixed,list_nExp),function(x,y){
  
  # pK Identification (no ground-truth) #####################################
  # older version of the doublet finder
  # sweep.res.list <- paramSweep_v3(x, PCs = 1:30, sct = FALSE) 
  sweep.res.list <- paramSweep(x, PCs = 1:30, sct = FALSE) 
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE) 
  bcmvn <- find.pK(sweep.stats) 
  # plot the results to justify the pK choice 
  # bcmvn %>% 
  #   ggplot(aes(pK,BCmetric,group=1)) + 
  #   geom_point()+ 
  #   geom_line() 
  # save the max BCmetrics 
  pK <- bcmvn %>% 
    filter(BCmetric == max(BCmetric)) %>% 
    pull(pK) %>% 
    as.character() %>% 
    as.numeric() 
  
  # homotipic doublet proportion estimate ################################### 
  annotation <- x$seurat_clusters 
  homotipic.prop <- modelHomotypic(annotation) 
  
  # y is the expected nbumber of doublets based on the number of cells recovered 
  nExp.poi <- round(y*nrow(x@meta.data)) 
  nExp.poi.adj <- round(nExp.poi*(1-homotipic.prop)) 
  
  # run the DoubletFinder ################################################## 
  # older version of the doublet finder
  # pbmc.seurat.filteres <- doubletFinder_v3(x,PCs = 1:30,pN = 0.25,pK = pK,nExp = nExp.poi.adj,reuse.pANN = F,sct = F)
  pbmc.seurat.filteres <- doubletFinder(x,PCs = 1:30,pN = 0.25,pK = pK,nExp = nExp.poi.adj,reuse.pANN = F,sct = F)
  
  return(pbmc.seurat.filteres)
})


## provo a riscrivere la funzione paramSweep

paramSweep_test <-
  function(seu, PCs=1:10, sct = FALSE, num.cores=1) {
    require(Seurat); require(fields); require(parallel)
    ## Set pN-pK param sweep ranges
    pK <- c(0.0005, 0.001, 0.005, seq(0.01,0.3,by=0.01))
    pN <- seq(0.05,0.3,by=0.05)
    
    ## Remove pK values with too few cells
    min.cells <- round(nrow(seu@meta.data)/(1-0.05) - nrow(seu@meta.data))
    pK.test <- round(pK*min.cells)
    pK <- pK[which(pK.test >= 1)]
    
    ## Extract pre-processing parameters from original data analysis workflow
    orig.commands <- seu@commands
    
    ## Down-sample cells to 10000 (when applicable) for computational effiency
    if (nrow(seu@meta.data) > 10000) {
      real.cells <- rownames(seu@meta.data)[sample(1:nrow(seu@meta.data), 10000, replace=FALSE)]
      data <- seu@assays$RNA$counts[ , real.cells]
      n.real.cells <- ncol(data)
    }
    
    if (nrow(seu@meta.data) <= 10000){
      real.cells <- rownames(seu@meta.data)
      data <- seu@assays$RNA$counts
      n.real.cells <- ncol(data)
    }
    
    ## Iterate through pN, computing pANN vectors at varying pK
    #no_cores <- detectCores()-1
    if(num.cores>1){
      require(parallel)
      cl <- makeCluster(num.cores)
      output2 <- mclapply(as.list(1:length(pN)),
                          FUN = parallel_paramSweep,
                          n.real.cells,
                          real.cells,
                          pK,
                          pN,
                          data,
                          orig.commands,
                          PCs,
                          sct,mc.cores=num.cores)
      stopCluster(cl)
    }else{
      output2 <- lapply(as.list(1:length(pN)),
                        FUN = parallel_paramSweep,
                        n.real.cells,
                        real.cells,
                        pK,
                        pN,
                        data,
                        orig.commands,
                        PCs,
                        sct)
    }
    
    ## Write parallelized output into list
    sweep.res.list <- list()
    list.ind <- 0
    for(i in 1:length(output2)){
      for(j in 1:length(output2[[i]])){
        list.ind <- list.ind + 1
        sweep.res.list[[list.ind]] <- output2[[i]][[j]]
      }
    }
    
    ## Assign names to list of results
    name.vec <- NULL
    for (j in 1:length(pN)) {
      name.vec <- c(name.vec, paste("pN", pN[j], "pK", pK, sep = "_" ))
    }
    names(sweep.res.list) <- name.vec
    return(sweep.res.list)
    
  }



# Il problema era il pacchetto parallel, lo devo ricaricare.
# Ora funziona anche con la funzione normale 


###########################################################################


# ricomincio da qui 


# Can run parameter optimization with paramSweep
sweep.res <- paramSweep(seu, PCs = 1:30, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE) 
bcmvn <- find.pK(sweep.stats) 
# dalla tabella bcmvn vedo che il picco (BC metrics) ce l'ho per pK = 0.3
barplot(bcmvn$BCmetric, names.arg = bcmvn$pK, las=2)

# faccio un grafico con i nomi degli assi
pK=as.numeric(as.character(bcmvn$pK))
BCmetric=bcmvn$BCmetric
pK_choose = pK[which(BCmetric %in% max(BCmetric))]

par(mar=c(5,4,4,8)+1,cex.main=1.2,font.main=2)
plot(x = pK, y = BCmetric, pch = 16,type="b",
     col = "blue",lty=1)
abline(v=pK_choose,lwd=2,col='red',lty=2)
title("The BCmvn distributions")
text(pK_choose,max(BCmetric),as.character(pK_choose),pos = 4,col = "red")

# define the expected number of doublet cellscells.
nExp <- round(ncol(seu) * 0.04)  # expect 4% doublets
seu <- doubletFinder(seu, pN = 0.25, pK = 0.3, nExp = nExp, PCs = 1:30)

# name of the DF prediction can change, so extract the correct column name.
DF.name <- colnames(seu@meta.data)[grepl("DF.classification", colnames(seu@meta.data))]

cowplot::plot_grid(ncol = 2, DimPlot(seu) + NoAxes(),
                   DimPlot(seu, group.by = DF.name) + NoAxes())

ggsave(filename = paste0("./3.UMAP/1b.", sample_name, "_UMAP_doublets.png"), 
       device = "png", width = 310, height = 190, units = "mm", 
       dpi = 300)

# We should expect that two cells have more detected genes than a single cell, 
# lets check if our predicted doublets also have more detected genes in general.

VlnPlot(seu, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)

ggsave(filename = paste0("./3.UMAP/1c.", sample_name, "_violin_doublets.png"), 
       device = "png", width = 310, height = 190, units = "mm", 
       dpi = 300)

# # Now, lets remove all predicted doublets from our data.
dim(seu)
# [1] 26667 12303
seu <- seu[, seu@meta.data[, DF.name] == "Singlet"]
dim(seu)
# [1] 26667 11811

# FACCIO BACKUP
save.image("PAO_CD56_minus.RData")
saveRDS(seu, "PAO_CD56_minus.rds")


#########################################################################
# CLUSTERING
#########################################################################

# The method implemented in Seurat first constructs a SNN graph based on the 
# euclidean distance in PCA space, and refine the edge weights between any two 
# cells based on the shared overlap in their local neighborhoods 
# (Jaccard similarity). This step is performed using the FindNeighbors() function, 
# and takes as input the previously defined dimensionality of the dataset.

seu <- Seurat::FindNeighbors(seu, dims = 1:30)

# The default number of neighbours is 30. It can be of interest to change the 
# number of neighbors if one has subset the data (for instance in the situation 
# where you would only consider the t-cells in your data set), then maybe the number 
# of neighbors in a cluster would anyway be most of the time lower than 30 then 30 
# is too much. In the other extreme where your dataset is extremely big an increase 
# in the number of neighbors can be considered.
# To change it:
# seu <- Seurat::RunUMAP(seu, dims = 1:20, n.neighbors = 5)
# Seurat::DimPlot(seu, reduction = "umap")

# To cluster the cells, Seurat next implements modularity optimization techniques 
# such as the Louvain algorithm (default) or SLM [SLM, Blondel et al., Journal of 
# Statistical Mechanics], to iteratively group cells together, with the goal of 
# optimizing the standard modularity function. The FindClusters() function 
# implements this procedure, and contains a resolution parameter that sets the 
# ‘granularity’ of the downstream clustering, with increased values leading to a 
# greater number of clusters.

seu <- Seurat::FindClusters(seu, resolution = seq(0.1, 0.8, by=0.1))

# Cluster id of each cell is added to the metadata object, as a new column for 
# each resolution tested:
head(seu@meta.data)

# To view how clusters sub-divide at increasing resolution:
library(clustree)
clustree::clustree(seu@meta.data[,grep("RNA_snn_res", colnames(seu@meta.data))],
                   prefix = "RNA_snn_res.")

ggsave(filename = paste0("./3.UMAP/2.", sample_name, "_Clustree.png"), 
       device = "png", width = 280, height = 280, units = "mm", 
       dpi = 300)

# You can view the UMAP coloring each cell according to a cluster id like this:
Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.3", label = TRUE) # qui posso cambiare e vedere come viene

seu <- Seurat::FindClusters(seu, resolution = 0.25)
Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.25", label = TRUE)

# Terrei la res 0.3.  


# FACCIO BACKUP
save.image("S1_intron_seurat.RData")
saveRDS(seu, "S1_intron_seurat.rds")


# Idents(seu.no.doublets) <- seu.no.doublets$RNA_snn_res.0.8
# 
# DimPlot(seu.no.doublets, label = TRUE)
# 
# cluster8_markers <- FindMarkers(seu.no.doublets, ident.1 = "8", only.pos = TRUE)

# quelle che mi interessano sono:
# UMAP03 <- Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.3", label = TRUE) 
# UMAP02 <- Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.2", label = TRUE)

# library(patchwork)
# UMAP_res_oi <- UMAP03 + UMAP04
# ggsave(filename = paste("./3.UMAP/3.", sample_name, "_UMAP_resolutions_of_interest.pdf"), 
#        plot = UMAP_res_oi, device = "pdf", width = 580, height = 210, units = "mm", dpi = 300)

# A good way to proceed is to take both the clustering and the UMAP plots into account 
# and try to understand which is the best resolution to perform the clustering

# mi sembra che quella a 0.2 sia la migliore ma i cluster potrebbero essere falsi visto che ci sono 
# cellule che stanno per morire e potrebbero individuare cluster a parte
# Quindi parto dalla resolution 0.2 e poi valuto i marker genes


Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.3")
Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.3", 
                label = TRUE, pt.size = 0.5)

ggsave(filename = paste("./3.UMAP/3.", sample_name, "_UMAP_res0.3_nPC30_.png"), 
       device = "png", width = 280, height = 210, units = "mm", 
       dpi = 300)

# con i miei colori unicorno
mycol <- c("#F06292", "#BA68C8", "#64B5F6", "#4DD0E1", "#81C784", 
           "#FFF176", "#B3E5FC", "#FFAB91", "#EF6C00", "#CE93D8")

Seurat::DimPlot(seu, group.by = "RNA_snn_res.0.3", label = TRUE,
                cols = mycol, pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/3b.", sample_name, "_UMAP_res0.3_nPC30_.png"), 
       device = "png", width = 280, height = 210, units = "mm", 
       dpi = 300)


# I can also check for the percent.mito
Seurat::FeaturePlot(seu, features = c("percent.mito"))
Seurat::FeaturePlot(seu, features = c("percent.ribo"))
Seurat::FeaturePlot(seu, features = c("nFeature_RNA"))
Seurat::FeaturePlot(seu, features = c("nCount_RNA"))

Seurat::FeaturePlot(seu, features = c("percent.mito"), pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/4.", sample_name, "_UMAP_res0.3_percent.mito.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)

Seurat::FeaturePlot(seu, features = c("percent.ribo"), pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/5.", sample_name, "_UMAP_res0.3_percent.ribo.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)

Seurat::FeaturePlot(seu, features = c("nFeature_RNA"), pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/6.", sample_name, "_UMAP_res0.3_nFeature.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)

Seurat::FeaturePlot(seu, features = c("nCount_RNA"), pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/7.", sample_name, "_UMAP_res0.3_nCount.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)


# And also for the expression of specific gene
# Seurat::FeaturePlot(seu, features = c("APOE"))
# # or both
# Seurat::FeaturePlot(seu, features = c("APOE", "percent.mito"))
# Seurat::FeaturePlot(seu, features = c("percent.ribo", "percent.mito"))

# or again for the Cell cycle phase
Seurat::DimPlot(seu, group.by = "Phase", pt.size = 0.5)

ggsave(filename = paste0("./3.UMAP/8.", sample_name, "_UMAP_res0.3_nPCs30_CellCyclePhase.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)


# Let’s therefore set the default identity of 
# each cell based on the clustering with resolution 0.3:
seu <- Seurat::SetIdent(seu, value = seu$RNA_snn_res.0.3)

# From now on, grouping (e.g. for plotting) is done by the active identity 
# (set at @active.ident) by default.

# FACCIO BACKUP

saveRDS(seu, "S1_intron_seurat.rds") 
save.image("S1_intron_seurat.RData")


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

write.table(de_genes, paste("./4.DGE/1.",sample_name,"_DGE_markers_nPCs30_res0.3.txt",
                            sep=""), 
            row.names=F, col.names=T, quote=F, sep="\t")

# Subset the table to only keep the significant genes (PAdj<0.05), and you can save it as 
# a csv file if you wish to explore it further. 
de_genes_padj0.05 <- subset(de_genes, de_genes$p_val_adj<0.05)
write.table(de_genes_padj0.05, paste("./4.DGE/2.",sample_name,"_DGE_markers_nPCs30_res0.3_filteredPAdj0.05.txt",sep=""), 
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
                       group.by = "RNA_snn_res.0.3")


ggsave(filename = paste("./4.DGE/4.", sample_name, "_top5markers.png"), 
       device = "png", width = 280, height = 210, 
       units = "mm", dpi = 300)


dittoSeq::dittoDotPlot(seu, vars = unique(top10specific_markers$gene), 
                       group.by = "RNA_snn_res.0.3")


ggsave(filename = paste("./4.DGE/5.", sample_name, "_top10markers.png"), 
       device = "png", width = 380, height = 210, 
       units = "mm", dpi = 300)



##############################################################################


# Faccio un altro backup
save.image("S1_intron_seurat.RData") 
saveRDS(seu, "S1_intron_seurat.rds") 


################ ANNOTAZIONE CON SINGLER #########################


library(SingleR)
library(celldex)

# To do a fully automated annoation, we need a reference dataset of primary cells. 
# Any reference could be used. The package scRNAseq in Bioconductor includes several 
# scRNAseq datasets that can be used as reference to SingleR.

# CELLDEX DATABASES:

# BlueprintEncodeData 
# normalized expression values of 259 RNA-seq samples of pure stroma and immune cells as 
# generated and supplied by Blueprint and ENCODE

# DatabaseImmuneCellExpressionData
# normalized expression values of 1561 bulk RNA-seq samples of sorted cell populations 
# from the Database of Immune Cell Expression (DICE)

# HumanPrimaryCellAtlasData
# normalized expression values of the data stored in the Human Primary Cell Atlas.

# ImmGenData
# normalized expression values of 830 microarray samples of pure mouse immune cells, 
# generated by the Immunologic Genome Project (ImmGen)

# MonacoImmuneData
# normalized expression values of 114 bulk RNA-seq samples of sorted immune cell 
# populations that can be found in GSE107011

# MouseRNAseqData
# normalized expression values of 358 bulk RNA-seq samples of sorted cell populations 
# that can be found at GEO

# NovershternHematopoieticData
# normalized expression values of 211 bulk human microarray samples of sorted hematopoietic 
# cell populations that can be found in GSE24759

ref <- celldex::HumanPrimaryCellAtlasData()
class(ref)
table(ref$label.main)
table(ref$label.fine)
table(ref$label.ont)

# Now SingleR compares our normalized count data to a reference set, and finds the 
# most probable annation:
seu_annot <- SingleR(test = Seurat::GetAssayData(seu, slot = "data"),
                     ref = ref,
                     labels = ref$label.main)

# See what’s in there by using head:
head(seu_annot)

# There are some annotations that contain only a few cells. They are usually not 
# of interest, and they clogg our plots. Therefore we remove them from the annotation:
labels <- seu_annot$labels
t <- table(labels)
other <- names(t)[t < 10]
labels[labels %in% other] <- NA

# In order to visualize it in our UMAP, we have to add the annotation to 
# seu_int@meta.data:
seu$HPA_annot <- labels

# We can plot the annotations in the UMAP. Here, we use a different package for 
# plotting (dittoSeq) as it has a bit better default coloring, and some other 
# plotting functionality we will use later on.

library("dittoSeq")

dittoSeq::dittoDimPlot(seu, var = "HPA_annot", size = 1 
                       #do.label = T, labels.highlight = F
)
ggsave(filename = "./5.Annotation/1.UMAP_HPA_annot.png", 
       device = "png", width = 280, height = 210, units = "mm", dpi = 300)


# Faccio un altro backup

rm(seu_annot)
rm(ref)
rm(sweep.res)
rm(sweep.stats)
rm(bcmvn)

save.image("S1_intron_seurat.RData") 
saveRDS(seu, "S1_intron_seurat.rds") 


# non faccio annotazione fine per ora 
#################################################################################

# ANNOTAZIONE FINE 

seu_annot_fine <- SingleR::SingleR(test = Seurat::GetAssayData(seu, slot = "data"),
                                   ref = ref,
                                   labels = ref$label.fine)

# # There are some annotations that contain only a few cells. They are usually not
# # of interest, and they clogg our plots. Therefore we remove them from the annotation:
HPAfine_labels <- seu_annot_fine$labels
t <- table(HPAfine_labels)
other <- names(t)[t < 10]
HPAfine_labels[HPAfine_labels %in% other] <- NA

# # In order to visualize it in our UMAP, we have to add the annotation to
# seu_int@meta.data:
seu$HPA_annot_fine <- HPAfine_labels

# mycol <- c("#F06292", "#BA68C8", "#64B5F6", "#4DD0E1", "#81C784", 
#            "#FFF176", "#B3E5FC", "#FFAB91", "#EF6C00", "#CE93D8")


dittoSeq::dittoDimPlot(seu, "HPA_annot_fine", size = 1,
                       #color.panel = mycol
)

ggsave(filename = "./5.Annotation/2.UMAP_HPA_fine_annot.png",
       device = "png", width = 380, height = 210, units = "mm", dpi = 300)

# # # We can check out how many cells per sample we have for each annotated cell type:
# Immgen_fine2 <- dittoSeq::dittoBarPlot(seu_int, var = "immgen_annot2", group.by = "condition")
# ggsave(filename = "./4.Annotation/6.CellType_per_sample_fine.png", plot = Immgen_fine2,
#        device = "png", width = 280, height = 210, units = "mm", dpi = 300)
# 
# # # Check the cell type per cluster
# Immgen_fine3 <- dittoSeq::dittoBarPlot(seu_int,
#                                        var = "immgen_annot2",
#                                        group.by = "integrated_snn_res.0.3")
# ggsave(filename = "./4.Annotation/7.CellType_per_cluster_fine.png", plot = Immgen_fine3,
#        device = "png", width = 280, height = 210, units = "mm", dpi = 300)
# 
# # Ora guardo UMAP per condition 
# Immgen_fine4 <- dittoSeq::dittoDimPlot(seu_int, "immgen_annot2", size = 0.7, split.by = "condition")
# ggsave(filename = "./4.Annotation/8.UMAP_Immgen_annot_by_condition_fine.png", plot = Immgen_fine4,
#        device = "png", width = 480, height = 210, units = "mm", dpi = 300)
# 


# Faccio un altro backup

rm(top10specific_markers)
rm(top5specific_markers)
rm(top25specific_markers)

save.image("S1_intron_seurat.RData")
saveRDS(seu, "S1_intron_seurat.rds")


#################################################################################

