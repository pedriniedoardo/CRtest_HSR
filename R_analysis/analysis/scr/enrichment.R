setwd("/beegfs/scratch/ric.cosr/ric.cosr/CRtest_genova_pedrini/")

sigDEGs <- read.xlsx("../../../../8.DGE_intracluster_w_annotation/1.6weeks/SCFA_vs_NT_6weeks_Oligodendrocytes.xlsx")

# ora suddivido tra up e down
sig_down <- filter(sigDEGs, avg_log2FC < 0)
sig_up <- filter(sigDEGs, avg_log2FC > 0)

# upreg
entrez_ids <- mapIds(org.Hs.eg.db, keys = sig_up$Gene, column = "ENTREZID", keytype = "SYMBOL")

ert_up <- enrichPathway(gene = entrez_ids, pvalueCutoff = 0.05, readable=TRUE)

# poi_up <- c("R-HSA-69620",
#             "R-HSA-5663220",
#             "R-HSA-112316",
#             "R-HSA-9031628",
#             "R-HSA-195258",
#             "R-HSA-888590",
#             "R-HSA-112315",
#             "R-HSA-6794361",
#             "R-HSA-68886"
# )
# 
# reac_up_poi <- filter(ert_up@result, ID %in% poi_up)
# 
# ert_up@result <- reac_up_poi

dotplot(ert_up, font.size = 10, label_format = 70) +
  scale_size_continuous(range=c(1, 7)) +
  theme_minimal() +
  ggtitle("Reactome of up-regulated genes")

