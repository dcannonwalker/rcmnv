library(readxl)
library(dplyr)
s6_dpi5_combined <- read_xlsx("data-raw/Supplemental file S6.xlsx", sheet = "5dpi_combined")
s6_dpi5_combined <- s6_dpi5_combined 
cn <- colnames(s6_dpi5_combined)
cn[1] <- "Geneid"
colnames(s6_dpi5_combined) <- cn

s6_dpi8_combined <- read_xlsx("data-raw/Supplemental file S6.xlsx", sheet = "8dpi_combined")
s6_dpi8_combined <- s6_dpi8_combined 
cn <- colnames(s6_dpi8_combined)
cn[1] <- "Geneid"
colnames(s6_dpi8_combined) <- cn

saveRDS(list(dpi5 = s6_dpi5_combined, dpi8 = s6_dpi8_combined), "data/s6.rds")
