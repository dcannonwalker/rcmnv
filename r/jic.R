library(eulerr)
fit5dpi <- euler(
  c(
    "RNA up" = 50,
    "RPF up" = 185,
    "RNA up&RPF up" = 297,
    "RNA down" = 7,
    "RPF down" = 16,
    "RNA down&RPF down" = 2
  ),
  shape = "circle"
)
height =720 
width = 720
png("5dpi.png", height = height, width = width)
plot(fit5dpi, main = "5dpi", quantities = TRUE, fills = )
dev.off()

fit8dpi <- euler(
  c(
    "RNA up" = 470,
    "RPF up" = 478,
    "RNA up&RPF up" = 1922,
    "RNA down" = 503,
    "RPF down" = 317,
    "RNA down&RPF down" = 542,
    "RNA up&RPF down" = 4
  ),
  shape = "circle"
)
height =720 
width = 720
png("8dpi.png", height = height, width = width)
plot(fit8dpi, main = "8dpi", quantities = TRUE)
dev.off()