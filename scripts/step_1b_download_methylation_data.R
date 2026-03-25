library(TCGAbiolinks)
library(SummarizedExperiment)

query <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "DNA Methylation",
  data.type = "Methylation Beta Value",
  platform = "Illumina Human Methylation 450",
  access = "open"
)

GDCdownload(query, directory = "GDCdata", files.per.chunk = 20)

methylation <- GDCprepare(query, directory = "GDCdata")

saveRDS(methylation, file = "./extracted_data/methylation.rds")


