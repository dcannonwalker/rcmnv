library(eulerr)

# graphic pars
fills <- list(fill = c("red", "green", "blue", "yellow"), alpha = 0.3)
labs <- list(fontsize = 12)
quantities <- list(fontsize = 12)
edges <- list(alpha = 0.4, col = "grey")
height = 9000 
width = 9000
res = 1460

# plots
fit5dpi <- euler(
  c(
    "RNA up" = 50,
    "RPF up" = 185,
    "RNA up&RPF up" = 297,
    "RNA down" = 7,
    "RPF down" = 16,
    "RNA down&RPF down" = 2
  ),
  shape = "ellipse"
)

png("5dpi.png", height = height, width = width, res = 1080)
dpi5 <- plot(fit5dpi, fills = fills, labels = labs, quantities = quantities, edges = edges, main = list(label = "5 DPI", fontsize = 14))
dpi5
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
  shape = "ellipse"
)

png("8dpi.png", height = height, width = width, res = 1600)
dpi8 <- plot(fit8dpi, fills = fills, labels = labs, quantities = quantities, main =  list(label = "8 DPI", fontsize = 14), edges = edges)
dpi8
dev.off()
