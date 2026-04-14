# QC RNA-Seq

library(ggplot2)

rna <- readRDS("extracted_data/subset/rna_sub.rds")

counts <- assay(rna, "unstranded")

dim(counts)

# Check Library Size

# For each patient see how big library size is
lib_size <- colSums(counts)

# Get summary Stats
summary(lib_size)

# Turn to df to plot
df_lib <- data.frame(lib_size)

# Histogram
ggplot(df_lib, aes(x = lib_size)) +
  geom_histogram()

# Lower Limit 
to_include_low <- (mean(lib_size) - 2 * sd(lib_size))

# Upper Limit
to_include_high <- (mean(lib_size) + 2 * sd(lib_size))

# Filter 

filter_rna <- rna[ , lib_size >= to_include_low & lib_size <= to_include_high]

counts_filtered <- assay(filter_rna, "unstranded")

keep_genes <- rowSums(counts_filtered >10 ) >= 10

kept_genes_rna <- filter_rna[keep_genes, ]

dim(kept_genes_rna)

# See BRCA subtypes

subtype <- colData(kept_genes_rna)$paper_BRCA_Subtype_PAM50

# Confirm how many samples fall into each subtype

table(colData(kept_genes_rna)$paper_BRCA_Subtype_PAM50)


saveRDS(kept_genes_rna, file = "extracted_data/filter/clean_rna_seq.rds")
