# Install once if needed:
install.packages("BiocManager")
BiocManager::install(c(
  "airway", "SummarizedExperiment", "DESeq2",
  "clusterProfiler", "org.Hs.eg.db", "enrichplot",
  "pathview", "AnnotationDbi", "ggplot2", "dplyr"
), force=TRUE, ask=FALSE)
install.packages(c("ggplot2", "dplyr"))
library(airway)
library(SummarizedExperiment)
library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(pathview)
library(AnnotationDbi)
library(ggplot2)
library(dplyr)


###############################################################

data("airway")
se <- airway

# reference level
se$dex <- relevel(se$dex, ref = "untrt")

countdata <- assay(se)
coldata   <- as.data.frame(colData(se))

# low-count filtering
keep <- rowSums(countdata >= 10) >= 4
se   <- se[keep, ]

# DESeq2 object
dds <- DESeqDataSet(se, design = ~ cell + dex)
dds <- DESeq(dds)

# DE results: treatment effect adjusted for cell line
res <- results(dds, contrast = c("dex", "trt", "untrt"))
res <- as.data.frame(res)
res$ENSEMBL <- rownames(res)

# variance stabilized expression for optional ICV-style figure
vsd  <- vst(dds, blind = FALSE)
expr <- assay(vsd)

###############################################################

id_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys     = rownames(se),
  keytype  = "ENSEMBL",
  columns  = c("ENSEMBL", "ENTREZID", "SYMBOL")
)

id_map <- id_map |>
  filter(!is.na(ENTREZID)) |>
  distinct(ENSEMBL, .keep_all = TRUE)

res2 <- res |>
  inner_join(id_map, by = "ENSEMBL")

##############################################
deg_updown <- res2 |>
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)

gene_list_kegg <- unique(deg_updown$ENTREZID)
gene_universe  <- unique(res2$ENTREZID)

ekegg <- enrichKEGG(
  gene          = gene_list_kegg,
  organism      = "hsa",
  universe      = gene_universe,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  minGSSize     = 10,
  maxGSSize     = 500
)

# table 
kegg_tbl <- as.data.frame(ekegg)
head(kegg_tbl)
write.csv(kegg_tbl, "airway_KEGG_enrichment_table.csv", row.names = FALSE)

#####################################################
p1 <- dotplot(ekegg, showCategory = 15, font.size = 11) +
  ggtitle("KEGG enrichment for airway dexamethasone response")

ggsave(
  filename = "Figure1_KEGG_dotplot_airway.png",
  plot = p1, width = 9, height = 7, dpi = 300
)
###############################################
p2 <- barplot(ekegg, showCategory = 15, font.size = 11) +
  ggtitle("Top KEGG pathways")

ggsave(
  filename = "Figure2_KEGG_barplot_airway.png",
  plot = p2, width = 9, height = 7, dpi = 300
)

############################################

# named fold-change vector for genes used in enrichment object
fc_vec <- res2$log2FoldChange
names(fc_vec) <- res2$ENTREZID
fc_vec <- fc_vec[!is.na(names(fc_vec))]
fc_vec <- fc_vec[!duplicated(names(fc_vec))]

p3 <- cnetplot(
  ekegg,
  showCategory = 5,
  foldChange = fc_vec
)

ggsave(
  filename = "Figure3_KEGG_cnetplot_airway.png",
  plot = p3, width = 10, height = 8, dpi = 300
)

#####################################
ekegg2 <- pairwise_termsim(ekegg)

p4 <- emapplot(
  ekegg2,
  showCategory = 15
)

ggsave(
  filename = "Figure4_KEGG_emapplot_airway.png",
  plot = p4, width = 10, height = 8, dpi = 300
)
###############################3

# top pathway ID
top_pathway_id <- kegg_tbl$ID[1]
top_pathway_id


#################################

# named vector of log2FC for pathview
gene_data_fc <- res2$log2FoldChange
names(gene_data_fc) <- res2$ENTREZID
gene_data_fc <- gene_data_fc[!duplicated(names(gene_data_fc))]
gene_data_fc <- gene_data_fc[!is.na(gene_data_fc)]

pv_out <- pathview(
  gene.data  = gene_data_fc,
  pathway.id = sub("^hsa", "", top_pathway_id),  # e.g. "04010"
  species    = "hsa",
  gene.idtype = "entrez",
  kegg.native = TRUE,
  out.suffix = "airway_log2FC"
)

#######################################################################

###############################################################################
# Section 4: log-ICV contrasts for selected genes in the airway data
#
# Replaces the interval part of the original script (from "icv <- function(x)"
# to the end). Run the earlier part first, so that `vsd`, `expr`, `coldata`,
# `id_map`, and `top_pathway_id` exist.
#
#   D_g = log(ICV_trt) - log(ICV_untrt),   ICV = mean / sd on the VST scale
#
# Intervals (95%):
#   Asymptotic:                D -/+ z se
#   Percentile bootstrap:      [q*_{.025}(D*), q*_{.975}(D*)]
#   Bootstrap-t, equal-tailed: [D - q*_{.975} se, D - q*_{.025} se]
#   Bootstrap-t, symmetric:    D -/+ q*_{.95}(|T*|) se
# with T* = (D* - D) / se*. The standard error is the same delta-method
# estimator as in the simulation script sim_log_icv.R.
#
# With n = 4 pairs there are only 4^4 = 256 equally likely ordered resamples,
# so the bootstrap distribution is computed exactly by enumerating all of them
# (no Monte Carlo error). Set EXACT <- FALSE to use B random resamples instead.
###############################################################################

alpha <- 0.05
EXACT <- TRUE
B     <- 500

#------------------------------------------------------------------------------
# 1. Pair the samples by cell line (4 cell lines, each treated and untreated)
#------------------------------------------------------------------------------
cells     <- sort(unique(as.character(coldata$cell)))
col_trt   <- sapply(cells, function(cl) which(coldata$cell == cl & coldata$dex == "trt"))
col_untrt <- sapply(cells, function(cl) which(coldata$cell == cl & coldata$dex == "untrt"))
expr_trt   <- expr[, col_trt,   drop = FALSE]     # columns in the same cell-line order
expr_untrt <- expr[, col_untrt, drop = FALSE]
stopifnot(all(coldata$cell[col_trt] == coldata$cell[col_untrt]))

#------------------------------------------------------------------------------
# 2. Log-ICV contrast and its delta-method standard error
#    (identical to icv_logratio_se() in sim_log_icv.R; rows = samples)
#------------------------------------------------------------------------------
icv_logratio_se <- function(x, y) {
  n  <- ncol(x)
  mx <- rowMeans(x); my <- rowMeans(y)
  cx <- x - mx;      cy <- y - my
  sx <- sqrt(rowSums(cx^2) / (n - 1))
  sy <- sqrt(rowSums(cy^2) / (n - 1))
  
  vX <- 1 - mx * sx^(-4) * rowMeans(cx^3) +
    0.25 * mx^2 * sx^(-6) * (rowMeans(cx^4) - sx^4)
  vY <- 1 - my * sy^(-4) * rowMeans(cy^3) +
    0.25 * my^2 * sy^(-6) * (rowMeans(cy^4) - sy^4)
  cXY <- rowMeans(cx * cy) / (sx * sy) -
    0.5 * mx * sx^(-3) / sy * rowMeans(cx^2 * cy) -
    0.5 * my * sy^(-3) / sx * rowMeans(cx * cy^2) +
    0.25 * mx * my * sx^(-3) * sy^(-3) * (rowMeans(cx^2 * cy^2) - sx^2 * sy^2)
  
  e1 <- mx / sx; e2 <- my / sy
  ok <- sx > 0 & sy > 0 & e1 > 0 & e2 > 0
  d <- rep(NA_real_, length(mx))
  d[ok] <- log(e1[ok]) - log(e2[ok])
  v <- (vX / e1^2 + vY / e2^2 - 2 * cXY / (e1 * e2)) / n
  se <- ifelse(is.finite(v) & v > 0 & is.finite(d), sqrt(v), NA)
  list(d = d, se = se)
}

#------------------------------------------------------------------------------
# 3. Intervals for one gene (x = treated, y = untreated, paired by cell line)
#------------------------------------------------------------------------------
logicv_intervals <- function(x, y, alpha = 0.05, exact = TRUE, B = 500, seed = 2025) {
  n   <- length(x)
  est <- icv_logratio_se(matrix(x, 1), matrix(y, 1))
  d_hat <- est$d; se_hat <- est$se
  out <- c(D = d_hat, SE = se_hat,
           Asym_L = NA, Asym_U = NA, Perc_L = NA, Perc_U = NA, BTeq_L = NA, BTeq_U = NA,
           BTsym_L = NA, BTsym_U = NA, Discard_pct = NA)
  if (!is.finite(d_hat) || !is.finite(se_hat)) return(out)
  
  if (exact && n^n <= 1e5) {
    idx <- as.matrix(expand.grid(rep(list(seq_len(n)), n)))   # all n^n resamples
  } else {
    set.seed(seed)
    idx <- matrix(sample.int(n, n * B, replace = TRUE), nrow = B)
  }
  nb <- nrow(idx)
  bs <- icv_logratio_se(matrix(x[idx], nrow = nb), matrix(y[idx], nrow = nb))
  ok <- is.finite(bs$d) & is.finite(bs$se)       # discard undefined resamples
  
  Tstar <- (bs$d[ok] - d_hat) / bs$se[ok]
  q  <- quantile(Tstar, c(alpha/2, 1 - alpha/2), names = FALSE)
  qa <- quantile(abs(Tstar), 1 - alpha, names = FALSE)
  z  <- qnorm(1 - alpha/2)
  
  out[c("Asym_L", "Asym_U")]   <- c(d_hat - z * se_hat,    d_hat + z * se_hat)
  okp <- is.finite(bs$d)                                # percentile needs no SE
  out[c("Perc_L", "Perc_U")]   <- quantile(bs$d[okp], c(alpha/2, 1 - alpha/2), names = FALSE)
  out[c("BTeq_L", "BTeq_U")]   <- c(d_hat - q[2] * se_hat, d_hat - q[1] * se_hat)
  out[c("BTsym_L", "BTsym_U")] <- c(d_hat - qa * se_hat,   d_hat + qa * se_hat)
  out["Discard_pct"] <- 100 * (1 - mean(ok))
  out
}

#------------------------------------------------------------------------------
# 4. Selected genes: summary statistics and intervals
#------------------------------------------------------------------------------
genes <- c("TGFB2", "IL34", "LEP", "INHBB")

gene_table <- do.call(rbind, lapply(genes, function(g) {
  ens <- id_map$ENSEMBL[id_map$SYMBOL == g]
  ens <- ens[ens %in% rownames(expr)][1]
  x <- expr_trt[ens, ]; y <- expr_untrt[ens, ]
  ci <- logicv_intervals(x, y, alpha = alpha, exact = EXACT, B = B)
  data.frame(
    Gene        = g,
    Mean_untrt  = mean(y), SD_untrt = sd(y), ICV_untrt = mean(y) / sd(y),
    Mean_trt    = mean(x), SD_trt   = sd(x), ICV_trt   = mean(x) / sd(x),
    t(ci), check.names = FALSE
  )
}))

print(format(gene_table, digits = 4), row.names = FALSE)
write.csv(gene_table, "airway_logICV_selected_genes.csv", row.names = FALSE)

#------------------------------------------------------------------------------
# 5. (Optional) All genes in the top KEGG pathway, ranked by |D_g|
#    Gives an explicit selection rule instead of choosing genes from the map.
#------------------------------------------------------------------------------
pw_genes <- strsplit(as.data.frame(ekegg)$geneID[1], "/")[[1]]   # DE genes in the top pathway
pw_ens   <- unique(id_map$ENSEMBL[id_map$ENTREZID %in% pw_genes & id_map$ENSEMBL %in% rownames(expr)])

pw_table <- do.call(rbind, lapply(pw_ens, function(ens) {
  ci <- logicv_intervals(expr_trt[ens, ], expr_untrt[ens, ], alpha = alpha, exact = EXACT, B = B)
  data.frame(ENSEMBL = ens, SYMBOL = id_map$SYMBOL[match(ens, id_map$ENSEMBL)], t(ci))
}))
pw_table <- pw_table[order(-abs(pw_table$D)), ]
print(head(pw_table, 10), row.names = FALSE)
write.csv(pw_table, "airway_logICV_top_pathway.csv", row.names = FALSE)

nrow(dds)
nrow(deg_updown)
kegg_tbl

###############################################################################
# Supplementary simulation for Section 4: coverage of log-ICV intervals with
# n = 4 pairs under conditions matching the airway genes in Table 10.
#
# For each gene, pairs (treated, untreated) are bivariate normal with the
# treated and untreated means and SDs observed in the data, and correlation rho.
# The true contrast is D = log(mu_T / sd_T) - log(mu_U / sd_U).
# Intervals (95%): asymptotic, percentile, equal-tailed and symmetric studentized bootstrap,
# with the bootstrap distribution computed exactly from all 4^4 = 256 resamples.
###############################################################################

alpha <- 0.05
nsim  <- 1000
rhos  <- c(0, 0.7)

# Means and SDs of the VST expression (Table 10): untreated (U) and treated (T)
genes <- data.frame(
  Gene = c("TGFB2", "IL34", "LEP", "INHBB"),
  mU = c(8.8491, 7.9045, 7.2673, 7.6974), sU = c(0.38442, 0.05356, 0.20220, 0.26706),
  mT = c(8.0105, 7.2118, 8.4133, 9.6627), sT = c(0.06362, 0.20274, 0.71273, 0.89880)
)

#------------------------------------------------------------------------------
# Log-ICV contrast and delta-method SE (same as sim_log_icv.R); rows = samples
#------------------------------------------------------------------------------
icv_logratio_se <- function(x, y) {
  n  <- ncol(x)
  mx <- rowMeans(x); my <- rowMeans(y)
  cx <- x - mx;      cy <- y - my
  sx <- sqrt(rowSums(cx^2) / (n - 1))
  sy <- sqrt(rowSums(cy^2) / (n - 1))
  vX <- 1 - mx * sx^(-4) * rowMeans(cx^3) +
    0.25 * mx^2 * sx^(-6) * (rowMeans(cx^4) - sx^4)
  vY <- 1 - my * sy^(-4) * rowMeans(cy^3) +
    0.25 * my^2 * sy^(-6) * (rowMeans(cy^4) - sy^4)
  cXY <- rowMeans(cx * cy) / (sx * sy) -
    0.5 * mx * sx^(-3) / sy * rowMeans(cx^2 * cy) -
    0.5 * my * sy^(-3) / sx * rowMeans(cx * cy^2) +
    0.25 * mx * my * sx^(-3) * sy^(-3) * (rowMeans(cx^2 * cy^2) - sx^2 * sy^2)
  e1 <- mx / sx; e2 <- my / sy
  ok <- sx > 0 & sy > 0 & e1 > 0 & e2 > 0
  d <- rep(NA_real_, length(mx)); d[ok] <- log(e1[ok]) - log(e2[ok])
  v <- (vX / e1^2 + vY / e2^2 - 2 * cXY / (e1 * e2)) / n
  list(d = d, se = ifelse(is.finite(v) & v > 0 & is.finite(d), sqrt(v), NA))
}

IDX <- as.matrix(expand.grid(rep(list(1:4), 4)))    # all 256 resamples of 4 pairs

three_cis <- function(x, y) {
  est <- icv_logratio_se(matrix(x, 1), matrix(y, 1))
  d <- est$d; se <- est$se
  if (!is.finite(d) || !is.finite(se)) return(rep(NA, 8))
  bs <- icv_logratio_se(matrix(x[IDX], nrow = nrow(IDX)), matrix(y[IDX], nrow = nrow(IDX)))
  perc <- quantile(bs$d[is.finite(bs$d)], c(alpha/2, 1 - alpha/2), names = FALSE)
  ok <- is.finite(bs$d) & is.finite(bs$se)
  Tstar <- (bs$d[ok] - d) / bs$se[ok]
  q  <- quantile(Tstar, c(alpha/2, 1 - alpha/2), names = FALSE)
  qa <- quantile(abs(Tstar), 1 - alpha, names = FALSE)
  z  <- qnorm(1 - alpha/2)
  c(d - z * se, d + z * se, perc, d - q[2] * se, d - q[1] * se, d - qa * se, d + qa * se)
}

#------------------------------------------------------------------------------
# Simulation
#------------------------------------------------------------------------------
out <- data.frame()
for (g in seq_len(nrow(genes))) for (rho in rhos) {
  G <- genes[g, ]
  D_true <- log(G$mT / G$sT) - log(G$mU / G$sU)
  set.seed(2025)
  res <- t(replicate(nsim, {
    z1 <- rnorm(4); z2 <- rnorm(4)
    y <- G$mU + G$sU * z1                                   # untreated
    x <- G$mT + G$sT * (rho * z1 + sqrt(1 - rho^2) * z2)    # treated
    three_cis(x, y)
  }))
  for (m in 1:4) {
    L <- res[, 2 * m - 1]; U <- res[, 2 * m]; ok <- is.finite(L) & is.finite(U)
    out <- rbind(out, data.frame(
      Gene = G$Gene, rho = rho, True_D = round(D_true, 3),
      Method = c("Asymptotic", "Percentile", "Boot-t (equal-tail)", "Boot-t (symmetric)")[m],
      R_valid = sum(ok),
      Coverage = round(mean(L[ok] <= D_true & D_true <= U[ok]), 3),
      Median_length = round(median(U[ok] - L[ok]), 2)))
  }
}
print(out, row.names = FALSE)
write.csv(out, "airway_like_simulation.csv", row.names = FALSE)



