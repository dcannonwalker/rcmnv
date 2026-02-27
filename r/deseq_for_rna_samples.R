suppressPackageStartupMessages({
  library(dplyr)
  library(DESeq2) 
})

rpf <- readr::read_tsv("data-raw/All.Riboseq.CDS.count.txt")
rna <- readr::read_tsv("data-raw/All.RNAseq.CDS.count.txt")
counts <- cbind(rpf[, 2:ncol(rpf)], rna[, 2:ncol(rna)])
rownames(counts) <- rpf$Geneid

preparation <- factor(rep(c("rpf", "rna"), each = 18))
treatment <- rep(factor(rep(c(rep("mock", 4), rep("infected", 5)), 2)), 2)
sample <- factor(rep(1:9, 4))
timepoint <- factor(rep(rep(c("dpi5", "dpi8"), each = 9), 2))

samples <- data.frame(preparation = preparation, treatment = treatment, sample = sample, timepoint = timepoint) %>%
  mutate(id = row_number(),
         sample_name = paste(preparation, treatment, timepoint, sample, sep = "_"))

# deseq2 rna dpi5
s2u_dpi5 <- samples %>%
  filter(preparation == "rna" & timepoint == "dpi5") 
run_deseq_spec <- function(s2u) {
  c2u <- counts[, s2u$id]
  coldata <- data.frame(treatment = s2u$treatment)
  colnames(c2u) <- rownames(coldata) <- s2u$sample_name
  dds <- DESeqDataSetFromMatrix(countData = c2u, colData = coldata, design = ~ treatment)
  dsf <- DESeq(dds)
  list(dds = dds, fit = dsf, res = results(dsf), resdf = results(dsf, tidy = TRUE))
}
dpi5 <- run_deseq_spec(s2u_dpi5)

saveRDS(dpi5, "data/dpi5.rds")

# deseq2 rna dpi8
s2u_dpi8 <- samples %>%
  filter(preparation == "rna" & timepoint == "dpi8") 

dpi8 <- run_deseq_spec(s2u_dpi8)

saveRDS(dpi8, "data/dpi8.rds")
