# Downloading Data

# Downloads TCGAbiolinks

#if (!require("BiocManager", quietly = TRUE))
#install.packages("BiocManager")
#BiocManager::install("TCGAbiolinks")

library(TCGAbiolinks)

query <- GDCquery(project = "TCGA-BRCA",
                  data.category = "Transcriptome Profiling",
                  experimental.strategy = "RNA-Seq",
                  access = "open")
GDCdownload(query, directory = "GDCdata")

rna_counts <- GDCprepare(query, directory="GDCdata")


