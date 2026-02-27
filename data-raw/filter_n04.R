## This script prepares 3 data sets:
## 1. `filter_n04` excludes all genes that have 4 or more 0-counts across
##  all libraries
## 2. & 3. `dpi5_n04` and `dpi8_n04`, `filter_n04` split by dpi
# setup ----
ribo <- read.table("data-raw/All.Riboseq.CDS.count.txt", header = T)
rna <- read.table("data-raw/All.RNAseq.CDS.count.txt", header = T)

counts <- dplyr::inner_join(ribo, rna)

group <- factor(c(rep(1, 4), rep(2, 5), rep(3, 4), rep(4, 5),
                  rep(5, 4), rep(6, 5), rep(7, 4), rep(8, 5)))

# * filter ----
filter_n04 <- filter_counts(counts, group = group, options = list(
  n0 = 4
))

ind.dpi5 <- c(1, 2:10, 20:28)
ind.dpi8 <- c(1, 11:19, 29:37)

dpi5_n04 <- filter_n04[, ind.dpi5]
dpi8_n04 <- filter_n04[, ind.dpi8]

# * save complete data set
save(filter_n04, file = "data/filter_n04.rds")

# * save dpi specific data sets
save(dpi5_n04, file = "data/dpi5_n04.rds")
save(dpi8_n04, file = "data/dpi8_n04.rds")
