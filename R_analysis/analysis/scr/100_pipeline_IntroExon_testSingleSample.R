# AIM ---------------------------------------------------------------------
# test the fucntions developed to process the oputput of the snakemake pipeline.
# this script will process a test sample

# libraries ---------------------------------------------------------------
library(Seurat)
library(patchwork)
library(ggExtra)
library(GGally)

# source the functions
source(file = "scr/000_functions_IntroExon.R")

# read in the data --------------------------------------------------------
# sample processing of a single sample

# read in the GTF file
gtf_file_loc <- "/idle/ric.cosr/ric.cosr/pedrini.edoardo/test_pipeline_intron/output/PureIntronExon/genes.gtf.gz"
GTF_obj <- ReadGTFIntronExon(gtf_file_loc)

str(GTF_obj)

# read in the sparse matrices from a single sample
list_pure_ExonIntron <- Read10XIntronExon(gtf_obj = GTF_obj,file = "/idle/ric.cosr/ric.cosr/pedrini.edoardo/test_pipeline_intron/output/PureIntronExon/Sample_W8_CSF_dasatinib/")

glimpse(list_pure_ExonIntron)
list_pure_ExonIntron$sparse_matrix_exon[c("ACTB","GAPDH","TUBB"),1000:1050]

# print the size
dim(list_pure_ExonIntron$sparse_matrix_exon)
format(object.size(list_pure_ExonIntron$sparse_matrix_exon), units = "Gb")

dim(list_pure_ExonIntron$sparse_matrix_intron)
format(object.size(list_pure_ExonIntron$sparse_matrix_intron), units = "Gb")

# test the timing of the Read10XIntronExon function
library(microbenchmark)

benchmark <- microbenchmark(
  list_pure_ExonIntron <- Read10XIntronExon(gtf_obj = GTF_obj,file = "/idle/ric.cosr/ric.cosr/pedrini.edoardo/test_pipeline_intron/output/PureIntronExon/Sample_W8_CSF_dasatinib/"),
  times = 10
)
print(benchmark)

# testing -----------------------------------------------------------------
# read in the regular matrix from the cellranger output
# library(Seurat)
mtx_raw <- Read10X("/idle/ric.cosr/ric.cosr/pedrini.edoardo/test_pipeline_intron/output/regular/Sample_W8_CSF_dasatinib/outs/filtered_feature_bc_matrix/")                             

# define the filtered barcodes to make a common comparison
cell_barcodes <- colnames(mtx_raw)

# filter the pure matrices over the same set of barcodes
list_pure_ExonIntron_filter <- lapply(list_pure_ExonIntron, function(x){
  x[,cell_barcodes]
})

# generate the combined matrix from the pure matrices
mtx_test <- list_pure_ExonIntron_filter$sparse_matrix_intron + list_pure_ExonIntron_filter$sparse_matrix_exon

# now the two matrices should be equal
dim(mtx_test)
dim(mtx_raw)

identical(mtx_test,mtx_raw)

# compare the summaries
df_cellranger <- Matrix::rowSums(mtx_raw) %>%
  data.frame() %>%
  setNames("count_cellranger") %>%
  rownames_to_column("gene")

df_extracted <- Matrix::rowSums(mtx_test) %>%
  data.frame() %>%
  setNames("count_extracted") %>%
  rownames_to_column("gene")

df_summary_tot <- left_join(df_cellranger,df_extracted,by = "gene") %>%
  mutate(delta = count_cellranger - count_extracted)

# plot the difference
df_summary_tot %>%
  ggplot(aes(x=count_cellranger,y=count_extracted)) +
  geom_point(alpha = 0.1) +
  geom_abline(slope = 1,intercept = 0,color = "red",linetype = "dashed") +
  theme_bw() +
  theme() +
  scale_y_continuous(trans = "log1p",breaks = c(0,10,100,1000,10000,100000,10^6,10^7)) +
  scale_x_continuous(trans = "log1p",breaks = c(0,10,100,1000,10000,100000,10^6,10^7))

# confirm all the deltas are different from 0
df_summary_tot %>%
  filter(delta != 0)

# plot the comparison of the reads from all or from exonic only
df_summary_pure <- inner_join(
  Matrix::rowSums(list_pure_ExonIntron_filter$sparse_matrix_exon) %>%
    data.frame() %>%
    setNames("pure_exonic") %>%
    rownames_to_column("gene"),
  Matrix::rowSums(list_pure_ExonIntron_filter$sparse_matrix_intron) %>%
    data.frame() %>%
    setNames("pure_intronic") %>%
    rownames_to_column("gene"),by = "gene")

df_summary_tot2 <- left_join(df_summary_tot,df_summary_pure,by = "gene")

p1 <- df_summary_tot2 %>%
  ggplot(aes(x=count_cellranger,y=pure_exonic)) +
  geom_point(alpha = 0.1) +
  geom_abline(slope = 1,intercept = 0,color = "red",linetype = "dashed") +
  theme_bw() +
  theme() +
  scale_y_continuous(trans = "log1p",breaks = c(0,10,100,1000,10000,100000,10^6,10^7)) +
  scale_x_continuous(trans = "log1p",breaks = c(0,10,100,1000,10000,100000,10^6,10^7)) +
  coord_fixed() +
  ggtitle("pure exonic vs all")

p2 <- df_summary_tot2 %>%
  ggplot(aes(x=count_cellranger,y=pure_intronic)) +
  geom_point(alpha = 0.1) +
  geom_abline(slope = 1,intercept = 0,color = "red",linetype = "dashed") +
  theme_bw() +
  theme() +
  scale_y_continuous(trans = "log1p",breaks = c(0,10,100,1000,10000,100000,10^6,10^7)) +
  scale_x_continuous(trans = "log1p",breaks = c(0,10,100,1000,10000,100000,10^6,10^7)) +
  coord_fixed() +
  ggtitle("pure intronic vs all")

p3 <- df_summary_tot2 %>%
  ggplot(aes(x=pure_exonic,y=pure_intronic)) +
  geom_point(alpha = 0.1) +
  geom_abline(slope = 1,intercept = 0,color = "red",linetype = "dashed") +
  theme_bw() +
  theme() +
  scale_y_continuous(trans = "log1p",breaks = c(0,10,100,1000,10000,100000,10^6,10^7)) +
  scale_x_continuous(trans = "log1p",breaks = c(0,10,100,1000,10000,100000,10^6,10^7)) +
  #geom_vline(xintercept = median(df_summary_tot2$pure_exonic),col="yellow",linetype = "dashed") +
  #geom_hline(yintercept = median(df_summary_tot2$pure_intronic),col="yellow",linetype = "dashed") +
  coord_fixed() +
  ggtitle("pure intronic vs pure exonic")

wrap_plots(list(p1,p2,p3))

# add side ditribtution for the scatter
ggMarginal(p3, type="histogram")
# ggMarginal(p3, type="density")
# ggMarginal(p3, type="boxplot")
# ggMarginal(p3, type="densigram")

# -------------------------------------------------------------------------
# test proportion per gene
df_summary_gene <- PropIntronicPerGene(sparse_matrix_exon = list_pure_ExonIntron_filter$sparse_matrix_exon,
                                       sparse_matrix_intron = list_pure_ExonIntron_filter$sparse_matrix_intron)

df_summary_gene %>%
  ggplot(aes(x = prop_intron)) + geom_histogram() + theme_bw()

# see the proportion of intronic reads per feature
df_test <- rtracklayer::import(gtf_file_loc) %>%
  as.data.frame() %>%
  dplyr::filter(type == "gene")

df_summary_gene %>%
  left_join(df_test,by = c("gene" = "gene_name")) %>%
  ggplot(aes(y=width,x=prop_intron)) + geom_point(alpha = 0.1,shape = 1)+theme_bw()+
  scale_y_continuous(trans = "log10") +
  geom_smooth(method = "lm",se = F) +
  # facet_wrap(~dataset,nrow = 1) +
  theme(strip.background = element_blank())

df_summary_gene %>%
  left_join(df_test,by = c("gene" = "gene_name")) %>%
  ggplot(aes(x=gene_type,y=width)) + geom_boxplot(outlier.shape = NA) + geom_point(position = position_jitter(width = 0.2),alpha = 0.01,shape = 1)+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 45)) +
  scale_y_continuous(trans = "log10") +
  # facet_wrap(~dataset,nrow = 1) +
  theme(strip.background = element_blank())

df_summary_gene %>%
  left_join(df_test,by = c("gene" = "gene_name")) %>%
  ggplot(aes(x=gene_type,y=prop_intron)) + geom_boxplot(outlier.shape = NA) + geom_point(position = position_jitter(width = 0.2),alpha = 0.01,shape = 1)+theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 45)) +
  # scale_y_log10() +
  # facet_wrap(~dataset,nrow = 1) +
  theme(strip.background = element_blank())

# -------------------------------------------------------------------------
# test proportion per cell
df_summary_cell <- PropIntronicPerCell(sparse_matrix_exon = list_pure_ExonIntron_filter$sparse_matrix_exon,
                                       sparse_matrix_intron = list_pure_ExonIntron_filter$sparse_matrix_intron)

head(df_summary_cell)

# calculate more coveriated on the full object
# crete the object
datasc <- CreateSeuratObject(counts = mtx_raw, project = "test_intron", min.cells = 20, min.features = 200)

# add more covariates
datasc$percent.mt <- PercentageFeatureSet(datasc, pattern = "^MT-")
datasc$percent.ribo <- PercentageFeatureSet(datasc, pattern = "^RP[SL][[:digit:]]|^RPLP[[:digit:]]|^RPSA")
datasc$percent.globin <- Seurat::PercentageFeatureSet(datasc,pattern = "^HB[^(P)]")

# add the PropIntronicPerCell
datasc <- AddMetaData(object = datasc,metadata = df_summary_cell %>% column_to_rownames("barcode"))

# buld the plotting funcction
panelfun <- function(data, mapping) { 
  ggplot(data = data, mapping = mapping)+  
    # geom_smooth(method = "lm")+ 
    geom_point(alpha=0.2,size = 0.2,shape = 1) 
} 

# check the correlation bewteen different covariates in the metadata
datasc@meta.data %>%
  ggpairs(columns = 2:9,
          lower = list(continuous = wrap(panelfun))) +
  theme_bw() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(hjust = 1,angle=45),
        axis.text.y = element_text(hjust = 1,angle=45)) +
  scale_y_continuous(trans = "log1p") +
  scale_x_continuous(trans = "log1p")

