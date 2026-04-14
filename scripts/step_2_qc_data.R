library(dplyr)

# Load in files
methyl <- readRDS("extracted_data/methylation.rds")
rna <- readRDS("extracted_data/rna_counts.rds")
vars <- readRDS("extracted_data/variants.rds")

#Extracts counts
rna_counts <- assay(rna,"unstranded")

#Checks for how many missing values
sum(is.na(rna_counts))

#Check to see if there are duplicate samples
any(duplicated(names(rna_counts)))

head(colnames(rna_counts))
head(colnames(methyl))

# https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/

# Splits IDs to only sontain patient barcodes
rna_ids <- sapply(strsplit(colnames(rna_counts), "-"), function(barcode) paste(x[1:4], collapse="-"))

head(rna_ids)

methyl_ids <- sapply(strsplit(colnames(methyl), "-"), function(x) paste(x[1:4], collapse = "-"))

head(methyl_ids)

var_ids <- sapply(strsplit(vars$Tumor_Sample_Barcode, "-"), function(x) paste(x[1:4], collapse = "-"))

head(var_ids)
dim(var_ids)

#Finds Shared IDS between
same_ids <- intersect(intersect(rna_ids, methyl_ids), var_ids)
length(same_ids)

# Subsets matrixes with ids that are shared between all of them
rna_sub <- rna[ , rna_ids %in% same_ids]

methyl_sub <- methyl[ , methyl_ids %in% same_ids]

vars_sub <- vars %>% filter(var_ids %in% same_ids)

saveRDS(rna_sub, file="extracted_data/subset/rna_sub.rds")
saveRDS(methyl_sub, file="extracted_data/subset/methyl_sub.rds")
saveRDS(vars_sub, file="extracted_data/subset/var_sub.rds")
