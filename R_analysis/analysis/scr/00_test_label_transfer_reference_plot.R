# AIM ---------------------------------------------------------------------
# plot the single sample analyzed objects

# libraries ---------------------------------------------------------------
library(Seurat)
library(dplyr)
library(cowplot)
library(tidyverse)
library(ggrepel)
library(scales)
library(RColorBrewer)
library(SeuratWrappers)
library(dittoSeq)
library(clustree)
library(GGally)

# specify the version of Seurat Assay -------------------------------------
# set seurat compatible with seurat4 workflow
options(Seurat.object.assay.version = "v5")

# read in the data --------------------------------------------------------
sobj_total_h <- readRDS("../out/object/00_test_ref.rds")
# Idents(data.combined) <- "cell_id"

# wrangling ---------------------------------------------------------------
# check if the proportion of introonic reads is correlated to any of the other metadata in the datasets
df_meta <- sobj_total_h@meta.data %>%
  rownames_to_column("barcode") %>%
  dplyr::select(barcode,orig.ident,nCount_RNA,nFeature_RNA,percent.mt,percent.ribo,percent.globin)

panelfun <- function(data, mapping) { 
  ggplot(data = data, mapping = mapping)+  
    geom_point(alpha=0.05,shape=1) +
    geom_smooth(method = "lm")
} 

# insert the function into wrapping and decide which panel to control
ggpairs(df_meta, columns = 2:6,
        lower = list(continuous = wrap(panelfun))) + theme_bw() + theme(strip.background = element_blank())

# make a density map of the scatter plot
# make the pariwise correlation plot
res_id <- colnames(sobj_total_h@meta.data) %>% str_subset("RNA_snn_")

# pick res o.2 for all the datasets
list_UMAP01 <- lapply(res_id,function(x){
  
  # make the plot
  plot <- DimPlot(sobj_total_h,group.by = x,label = T,raster = T)
  
  return(plot)
})
wrap_plots(list_UMAP01)
ggsave("../out/plot/00_Nicola_UMAP_res.pdf",width = 20,height = 15)

# color by different metadata

list_UMAP02 <- lapply(c("nCount_RNA","nFeature_RNA","percent.mt","percent.ribo","percent.globin"),function(x){
  
  # make the plot
  plot <- FeaturePlot(sobj_total_h,features = x,label = F,raster = T) + scale_color_viridis_c(option = "turbo")
  
  return(plot)
})
wrap_plots(list_UMAP02)
ggsave("../out/plot/00_Nicola_UMAP_res2.pdf",width = 15,height = 10)


# main umap cell cycle
DimPlot(sobj_total_h, reduction = "umap", group.by = "Phase",raster = T)
ggsave("../out/plot/00_Nicola_UMAP_Phase.pdf",width = 5,height = 4)

DimPlot(sobj_total_h, reduction = "umap", group.by = "RNA_snn_res.0.3",split.by="orig.ident",raster = T,ncol = 3)+theme_void()
ggsave("../out/plot/00_Nicola_UMAP_splitSample.pdf",width = 15,height = 20)

# proportion of cell per cluster
df_summary <- sobj_total_h@meta.data %>%
  group_by(orig.ident,RNA_snn_res.0.3) %>%
  summarise(n = n()) %>%
  group_by(orig.ident) %>%
  mutate(tot=sum(n)) %>%
  ungroup() %>%
  mutate(prop=n/tot)
write_tsv(df_summary,"../out/table/00_df_summary_Nicola_res.0.3.tsv")

# define a convenient palette of colors
show_col(hue_pal()(7))
RColorBrewer::display.brewer.all()
col_pal <- RColorBrewer::brewer.pal(name = "Paired",n = 11)
# col_pal <- c("#E6E6E6","#ffff09","#c1ce08","#446d05","#053c03","#4D4D4D","#06a8ce","#033b6d","#ff0ed7","#9a0404")
show_col(col_pal)

df_summary %>%
  # mutate(treat = factor(treat,levels = c("Young","Adult","Old"))) %>%
  ggplot(aes(x=RNA_snn_res.0.3,y=prop,fill=orig.ident))+geom_col()+theme_bw()+
  scale_fill_manual(values = col_pal)

df_summary %>%
  ggplot(aes(x=RNA_snn_res.0.3,y=prop,fill=orig.ident))+geom_col(position = "dodge")+theme_bw()+scale_fill_manual(values = col_pal)

df_summary %>%
  ggplot(aes(x=RNA_snn_res.0.3,y=prop)) +
  theme_bw() +
  geom_boxplot(outlier.shape = NA) +
  geom_point(shape = 1,position = position_jitter(width = 0.2))

# Identify conserved cell type markers ------------------------------------
# data
DefaultAssay(sobj_total_h) <- "RNA"
Idents(sobj_total_h) <- "RNA_snn_res.0.3"

# find markers for every cluster compared to all remaining cells, report only the positive
# ones
sobj_total_h.markers <- RunPrestoAll(sobj_total_h, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# save the table of all markers
sobj_total_h.markers %>%
  write_tsv("../out/table/00_FindAllMarkers_Nicola_res0.3.tsv")

# try plotting the top markers
top_specific_markers <- sobj_total_h.markers %>%
  # filter ribosomal and mt genes
  filter(str_detect(gene,pattern = "^MT-",negate=T)) %>%
  filter(str_detect(gene,pattern = "^RP[SL][[:digit:]]|^RPLP[[:digit:]]|^RPSA",negate=T)) %>%
  filter(str_detect(gene,pattern = "^HB[^(P)]",negate=T)) %>%
  group_by(cluster) %>%
  top_n(10, avg_log2FC)

# And generate e.g. a dotplot:
dittoSeq::dittoDotPlot(sobj_total_h,
                       vars = unique(top_specific_markers$gene), 
                       group.by = "RNA_snn_res.0.3")+scale_color_viridis_c(option = "turbo",name="relative \nexpression")
ggsave("../out/plot/00_dittoseq_top10Markers_Nicola_res0.3.pdf",width = 15,height = 5)
