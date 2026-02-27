# setup ----
library(edgeR)
load("data/dpi8_n04.rds")
# data prep for edgeR ----
# 0 -> ribo
preparation <- rep(c(0, 1), each = 9)
# 0 -> mock
treatment <- rep(c(rep(0, 4), rep(1, 5)), 2)
sample <- factor(rep(1:9, 2))

# model matrix ----
# Model matrix with no sample effects
#X <- model.matrix(~treatment + preparation + preparation:treatment)

# Not full rank - can drop one of the sample columns or
# the treatment or preparation columns depending on
# which parameterization is most convenient.
X <- model.matrix(~treatment + preparation + preparation:treatment + sample)
X <- X[, c(1:10, 12)]

y <- DGEList(counts = dpi8_n04[, 2:19],
             group = treatment)
y <- calcNormFactors(y)

y <- estimateDisp(y, design = X)
fit <- glmQLFit(y, design = X)

lnCoef <- fit$coefficients
log2Coef <- log(exp(lnCoef), 2)

# log2 FC for total mRNA (trt / mock) = B_g2 + B_g3
#log2FC <- log2Coef[, 2] + log2Coef[, 4] #(if using simple design matrix)
log2FC <- log2Coef[, 2] + log2Coef[, 11]

# Ratio of log2 FC total mRNA (trt / mock) to log2 FC RPF (trt / mock)
# = B_g3
#log2TE <- log2Coef[, 4] #(if using simple design matrix)
log2TE <-  -log2Coef[, 11] #(flip sign so positive values -> more translation)
plot(log2FC, log2TE)

log2DF <- data.frame(Geneid = dpi8_n04$Geneid, log2FC, log2TE)
log2DF$FCind <- abs(log2DF$log2FC) >= 2
log2DF$TEind <- abs(log2DF$log2TE) >= 2
log2DF$colorind <- factor(case_when(log2DF$FCind &
                                      log2DF$TEind ~ 1,
                                    log2DF$FCind &
                                      !log2DF$TEind ~ 2,
                                    !log2DF$FCind &
                                      log2DF$TEind ~ 3,
                                    !log2DF$FCind &
                                      !log2DF$TEind ~ 4))
plot(log2DF$log2FC, log2DF$log2TE, col = log2DF$colorind)
edger_dpi8_n04 <- list(
  y = y,
  fit = fit,
  log2DF = log2DF
)

# # Alternative approach to edgeR fit -- has small effects on pvals?
# y <- DGEList(counts = dpi8[, 3:20], group = treatment)
# y <- calcNormFactors(y)
# y <- estimateGLMCommonDisp(y, design = X, verbose = TRUE)
# y <- estimateGLMTrendedDisp(y, design = X)
# y <- estimateGLMTagwiseDisp(y, design = X)
# fit <- glmFit(y, design = X)
#
# # interaction effect
# lrt <- glmLRT(fit, coef = 11)
# head(lrt$table)
# lrt$table$PValue

save(edger_dpi8_n04, file = "fits/edger_dpi8_n04.rds")
