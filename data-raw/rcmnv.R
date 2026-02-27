library(readr)
library(dplyr)
library(ggplot2)
library(tidyr)

rpf <- readr::read_tsv("data-raw/All.Riboseq.CDS.count.txt")
rna <- readr::read_tsv("data-raw/All.RNAseq.CDS.count.txt")
counts <- cbind(rpf[, 2:ncol(rpf)], rna[, 2:ncol(rna)])

metadata <- readr::read_tsv("data-raw/Arabidopsis_GSE99827_rawcount.metatable.txt")
gene_names <- c("SAL2", "CML43", "RPS2")
gene_ids <- metadata %>%
  filter(Gene_Name %in% gene_names) %>%
  select(Gene_Name, Gene_ID)
tbl <- rna %>%
  filter(Geneid %in% gene_ids$Gene_ID) %>%
  left_join(gene_ids, by = join_by(Geneid == Gene_ID)) %>%
  relocate(Gene_Name) 
saveRDS(tbl, "data/tbl.rds")


preparation <- factor(rep(c("rpf", "rna"), each = 18))
treatment <- rep(factor(rep(c(rep("mock", 4), rep("infected", 5)), 2)), 2)
sample <- factor(rep(1:9, 4))
timepoint <- factor(rep(rep(c("dpi5", "dpi8"), each = 9), 2))

samples <- data.frame(preparation = preparation, treatment = treatment, sample = sample, timepoint = timepoint)

colnames(counts) <- rownames(samples) <- paste(preparation, treatment, sample, timepoint, sep = "_")
samples$libsize = colSums(counts) / 1e6
samples$sample_name = paste(timepoint, sample, sep = "_")

samples %>%
  ggplot(aes(libsize, sample, color = preparation)) +
  geom_point() +
  facet_wrap(.~timepoint)

samples %>%
  group_by(preparation) %>%
  summarise(mean(libsize))

pltdf <- samples %>%
  select(preparation, sample, timepoint, libsize) %>%
  pivot_wider(names_from = c(preparation), values_from = libsize) 
plt2 <- pltdf %>%
  ggplot(aes(rpf, rna, shape = timepoint)) + 
  geom_point() +
  theme_minimal() +
  geom_abline(slope = 1, intercept = 0, color = "red") +
  ggtitle("RNA library size against RPF library size for biological samples") +
  xlab("RPF library size") + 
  ylab("RNA library size")
plt <- samples %>%
  ggplot(aes(libsize, preparation)) + 
  geom_boxplot(alpha = 0.5) + theme_minimal() +
  geom_point(aes(color = preparation)) + guides(color = "none") +
  xlab("total library size") +
  ggtitle("Comparison of library size between RPF and RNA samples", "Each point is a single sample")
saveRDS(plt, "data/plt.rds")
saveRDS(plt2, "data/plt2.rds")
