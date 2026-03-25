library(TCGAbiolinks)
library(SummarizedExperiment)

query <- GDCquery(project = "TCGA-BRCA",
                  data.category = "Simple Nucleotide Variation",
                  access = "open",
                  data.type = "Masked Somatic Mutation")

GDCdownload(query, 
            directory="GDCdata",
            files.per.chunk = 20)

variants <- GDCprepare(query, directory = "GDCdata")

dim(variants)

saveRDS(variants, file ="extracted_data/variants.rds")
