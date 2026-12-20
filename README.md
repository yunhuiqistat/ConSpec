
# ConSpec

R package for integrative contrastive spectral clustering of
single-modality and paired bimodal (multi-omics) data.

<!-- badges: start -->

[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

### Authors

Yunhui Qi, Peng Liu, Yumou Qiu

### Contact

<yunhuiqistat@gmail.com> (Yunhui Qi)

## Installation

You can install the development version of ConSpec from
[GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("yunhuiqistat/ConSpec")
```

## Website

Check the vignette at
<https://yunhuiqistat.github.io/ConSpec/articles/ContrastiveSpectralClustering.html>.
The vignette contains the code for the simulations and the two real data
applications in the paper.

## Reference

Qi, Y., Liu, P. and Qiu, Y. Integrative contrastive spectral clustering
for multi-omics data analysis.

## Introduction

The goal of ConSpec is to identify subgroups that are enriched in a
target group relative to an ancillary group. It includes contrastive
principal component analysis (cPCA) and its sparse version (scPCA) for
single-modality data, and contrastive cross-covariance analysis (3CA)
and its sparse version (s3CA) for paired bimodal data. (s)cPCA is
implemented by function `cPCA()`, and (s)3CA by function `cCCA()`. The
contrast parameter $\eta$ is selected by `eta_tuning_general()` for
(s)cPCA (Algorithm 1 in the paper) and by `eta_tuning_bimodal()` for
(s)3CA (Algorithm S1 in the Supplementary Material). Function
`spec_clust()` applies $K$-means clustering to the resulting scores.

``` r
library(ConSpec)
library(ggpubr)
library(ggplot2)
library(ggsci)
```

### cPCA

`eta_tuning_general()`

- Input

  - `Xt` data frame for target group, samples in rows, variables in
    columns. If PCA is applied to correlation matrix, Xt should be
    scaled and centered.\
  - `Xa` data frame for ancillary group, samples in rows, variables in
    columns. If cPCA is applied to correlation matrix, Xa should also be
    scaled and centered.\
  - `eta_range` a vector containing the candidate values of $\eta$.\
  - `plot` a logical quantity indicating whether to plot ARI($\eta$) and
    Sil($\eta$), where ARI($\eta$) is the adjusted Rand index between
    the contrastive clusters and the target-only clusters and
    Sil($\eta$) is the average silhouette score of the contrastive
    clusters.\
  - `sparse_trt` parameter controlling the sparsity of target sparse
    PCA, if NULL, use cPCA, else use scPCA. For use of scPCA, if vector,
    refer sumabss in PMD.cv from package PMA, if single number, refer
    sumabs in PMD in package PMA.\
  - `sparse_ctst` parameter controlling the sparsity of scPCA, if NULL,
    use cPCA, else use scPCA. For use of scPCA, if vector, refer sumabss
    in PMD.cv from package PMA, if single number, refer sumabs in PMD in
    package PMA.\
  - `num_comps` if scPCA, specify the number of contrastive components
    that will be estimated by PMD, default is 20.
  - `km_cluster` number of clusters $K_t$ for kmeans clustering of the
    target-only PCA scores.
  - `ckm_cluster` number of clusters $K_c$ for kmeans clustering of the
    cPCA/scPCA scores.
  - `clust_comps` number of leading component scores used for
    clustering. The default `"auto"` uses `ckm_cluster - 1` (at most 2).
  - `nstart` number of random starts for kmeans, default is 25.

- Output

  - A list containing the selected value of $\eta$ `eta_opt`, which
    maximizes Sil($\eta$) $-$ ARI($\eta$), the candidate grid
    `eta_range`, the vector of ARI($\eta$) `nuisance_ARI`, the vector of
    Sil($\eta$) `silhouette`, and the ggplot object `plot`.

`cPCA()`

- Input

  - `Xt` data frame for target group, samples in rows, variables in
    columns.
  - `Xa` data frame for ancillary group, samples in rows, variables in
    columns.
  - `eta` tuning parameter controlling how much ancillary variation
    should be contrasted off from the target variation. It can be the
    `eta_opt` from function `eta_tuning_general()`.
  - `sparse_ctst` parameter controlling the sparsity of scPCA, if NULL,
    use cPCA, else use scPCA. For use of scPCA, if vector, refer sumabss
    in PMD.cv from package PMA, if single number, refer sumabs in PMD in
    package PMA.\
  - `sparse_trt` parameter controlling the sparsity of target sparse
    PCA, if NULL, use cPCA, else use scPCA. For use of scPCA, if vector,
    refer sumabss in PMD.cv from package PMA, if single number, refer
    sumabs in PMD in package PMA.\
  - `sparse_ctrl` parameter controlling the sparsity of ancillary sparse
    PCA, if NULL, use cPCA, else use scPCA. For use of scPCA, if vector,
    refer sumabss in PMD.cv from package PMA, if single number, refer
    sumabs in PMD in package PMA.

- Output

  - A list containing contrastive scores `cPC` and loadings `cU`, target
    scores `PCt` and loadings `Ut`, and ancillary scores `PCa` and
    loadings `Ua`.

1.  We load the simulated data from `data(intro)`, and use
    `eta_tuning_general()` to select the tuning parameter $\eta$.

``` r
eta_range <- seq(0.1, 5, 0.05)
eta_opt <- eta_tuning_general(Xt = intro$cPCA$Xt, Xa = intro$cPCA$Xa, eta_range = eta_range, plot = TRUE, sparse_trt = NULL, sparse_ctst = NULL, num_comps = 20, km_cluster = 2, ckm_cluster = 2)$eta_opt
```

<img src="man/figures/README-eta-tuning-for-cPCA-1.png" alt="" width="100%" style="display: block; margin: auto;" />

2.  We then input the data and the resulting $\eta$ value to cPCA.

``` r
# specify sparsity parameters to be NULL for cPCA
cpca_res <- cPCA(Xt = intro$cPCA$Xt, Xa = intro$cPCA$Xa, eta = eta_opt, sparse_ctst = NULL, sparse_trt = NULL, sparse_ctrl = NULL)
```

3.  We get the score plot of cPCA. In comparison, we also get the score
    plot of target PCA. In this example, `C` denotes the nuisance
    classes and `B` denotes the subgroups of interest. In the score
    plot, we see the first target score is associated with the nuisance
    subgroups, while the first contrastive score is associated with the
    interesting subgroups. This validates the removal of nuisance effect
    and discovery of hidden subgroups by cPCA.

``` r
plot_data <- data.frame(cPC1 = cpca_res$cPC[,1], cPC2 = cpca_res$cPC[,2],
                        PC1 = cpca_res$PCt[,1], PC2 = cpca_res$PCt[,2],
                        intro$cPCA$covariates_t)
cP <- ggplot(plot_data)+
        geom_point(aes(x = cPC1, y = cPC2, color = B, shape = C))+
        labs(title = "Contrastive", color = "Interesting \n subgroups", shape = "Nuisance \nsubgroups")+
        theme_bw()+
        theme(panel.grid = element_blank(),
              text = element_text(size = 14),  # Adjust text size
              axis.title = element_text(size = 16),  # Adjust axis title size
              axis.text = element_text(size = 12))
Pt <- ggplot(plot_data)+
        geom_point(aes(x=PC1, y=PC2, color= B, shape = C), show.legend = FALSE)+
        labs(title = "Target", color = "Interesting \n subgroups", shape = "Nuisance \nsubgroups")+
        theme_bw()+
        theme(panel.grid = element_blank(),
              text = element_text(size = 14),  # Adjust text size
              axis.title = element_text(size = 16),  # Adjust axis title size
              axis.text = element_text(size = 12))
p_score <- ggarrange(Pt,cP, nrow = 1, common.legend = TRUE, legend = "bottom", align = "v")
print(p_score)
```

<img src="man/figures/README-cPCA-usage-score-plot-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### scPCA

To illustrate the use of function `cPCA()` for sparse cPCA, we use a
small subset of a barley gene expression dataset (`intro$scPCA` in
`data(intro)`). The target group contains the samples from the late time
points and the ancillary group contains the samples from the early time
points. In both groups, the samples differ by barley genotype and by
fungal isolate.

1.  We load the data from `data(intro)`, use $\eta = 1$, and set the
    sparsity parameters to 0.3.

``` r
set.seed(111)
# specify the sparsity parameters for scPCA
scPCA_res <- cPCA(Xt = intro$scPCA$Xt, Xa = intro$scPCA$Xa, eta = 1, sparse_ctst = 0.3, sparse_trt = 0.3, sparse_ctrl = 0.3)
```

2.  We get the score plot of scPCA. In comparison, we also get the score
    plots of target-only and ancillary-only sparse PCA. The first PC
    separates the genotypes in both groups, while the first scPC largely
    separates the two fungal isolates.

``` r
PCt <- scPCA_res$PCt
PCa <- scPCA_res$PCa
cPC <- scPCA_res$cPC
Ut <- scPCA_res$Ut
Ua <- scPCA_res$Ua
cU <- scPCA_res$cU

plot_data_t <- data.frame(cPC1 = cPC[,1], cPC2 = cPC[,2],
                          PC1 = PCt[,1], PC2 = PCt[,2],
                          Genotype = intro$scPCA$covariates_t$Genotype,
                          Isolate = intro$scPCA$covariates_t$Isolate,
                          Time_bi = factor(intro$scPCA$covariates_t$Time_bi, levels = c("Early","Late")))
plot_data_a <- data.frame(PC1 = PCa[,1], PC2 = PCa[,2], 
                          Genotype = intro$scPCA$covariates_a$Genotype,
                          Isolate = intro$scPCA$covariates_a$Isolate,
                          Time = intro$scPCA$covariates_a$Time,
                          Time_bi = factor(intro$scPCA$covariates_a$Time_bi, levels = c("Early","Late")))

cP <- ggplot(plot_data_t)+
  geom_point(aes(x = cPC1, y = cPC2, color = Isolate, shape = Genotype), size = 2)+
  theme_bw()+
  labs(title = "Contrastive", color = "Fungus")+
  theme(panel.grid = element_blank(),
        text = element_text(size = 14),  # Adjust text size
        axis.title = element_text(size = 16),  # Adjust axis title size
        axis.text = element_text(size = 12),
        legend.position = "right")+
  scale_color_d3()
Pt <- ggplot(plot_data_t)+
  geom_point(aes(x=PC1, y=PC2, color= Isolate, shape = Genotype ), size = 2)+
  labs(title = "Target (late)", color = "Fungus")+
  theme_bw()+
  theme(panel.grid = element_blank(),
        text = element_text(size = 14),  # Adjust text size
        axis.title = element_text(size = 16),  # Adjust axis title size
        axis.text = element_text(size = 12),
        legend.position = "right")+
  scale_color_d3()
Pa <- ggplot(plot_data_a)+
  geom_point(aes(x=PC1, y=PC2, color= Isolate, shape = Genotype), size = 2)+
  labs(title = "Ancillary (early)", color = "Fungus")+
  theme_bw()+
  theme(panel.grid = element_blank(),
        text = element_text(size = 14),  # Adjust text size
        axis.title = element_text(size = 16),  # Adjust axis title size
        axis.text = element_text(size = 12),
        legend.position = "right")+
  scale_color_d3()

p_score <- ggarrange(Pa, Pt, cP,  nrow=1, ncol=3,  common.legend = TRUE, legend = "bottom")
print(p_score)
```

<img src="man/figures/README-scPCA-usage-score-plot-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### 3CA

`eta_tuning_bimodal()`

- Input

  - `Xt`, `Yt` data frames for the two data types in the target group,
    and `Xa`, `Ya` data frames for the two data types in the ancillary
    group, samples in rows, variables in columns.
  - `eta_range` a vector containing the candidate values of $\eta$.
  - `plot` a logical quantity indicating whether to plot ARI($\eta$) and
    Sil($\eta$).
  - `sparse_ctst`, `sparse_trt`, `sparse_ctrl` sparsity parameters as in
    `cCCA()` below; NULL gives 3CA.
  - `reference` which non-contrastive analysis defines the reference
    clusters of the target samples, `"target"` (default) or
    `"ancillary"`.
  - `num_comps` number of leading contrastive singular pairs used for
    clustering, default is 1.
  - `km_cluster` number of clusters $K_t$ for the reference clustering;
    `ckm_cluster` number of clusters $K_c$ for the contrastive
    clustering; `nstart` number of random starts for kmeans.

- Output

  - A list containing the selected value of $\eta$ `eta_opt`, which
    maximizes Sil($\eta$) $-$ ARI($\eta$), the candidate grid
    `eta_range`, the vectors `nuisance_ARI` and `silhouette`, the
    reference labels `nuisance_labels`, and the ggplot object `plot`.

`cCCA()`

- Input

  - `Xt` data frame for one data type in target group, samples in rows,
    variables in columns. To conduct analysis based on cross correlation
    matrix, each feature should be centered and standardized.\
  - `Xa` data frame for one data type in ancillary group, samples in
    rows, variables in columns. To conduct analysis based on cross
    correlation matrix, each feature should be centered and
    standardized.\
  - `Yt` data frame for another data type in target group, samples in
    rows, variables in columns. To conduct analysis based on cross
    correlation matrix, each feature should be centered and
    standardized.\
  - `Ya` data frame for another data type in ancillary group, samples in
    rows, variables in columns. To conduct analysis based on cross
    correlation matrix, each feature should be centered and
    standardized.\
  - `eta` tuning parameter controlling how much ancillary variation
    should be contrasted off from the target variation. It can be the
    `eta_opt` from function `eta_tuning_bimodal()`.
  - `sparse_ctst` parameter controlling the sparsity of s3CA, if NULL,
    use 3CA, else use s3CA. For use of s3CA, if vector, refer sumabss in
    PMD.cv from package PMA, if single number, refer sumabs in PMD in
    package PMA.\
  - `sparse_trt` parameter controlling the sparsity of target sparse
    cross covariance/correlation analysis, if NULL, use cross
    covariance/correlation analysis, else use sparse cross
    covariance/correlation analysis. For use of sparse version, if
    vector, refer sumabss in PMD.cv from package PMA, if single number,
    refer sumabs in PMD in package PMA.\
  - `sparse_ctrl` parameter controlling the sparsity of ancillary sparse
    cross covariance/correlation analysis, if NULL, use cross
    covariance/correlation analysis, else use sparse cross
    covariance/correlation analysis. For use of sparse version, if
    vector, refer sumabss in PMD.cv from package PMA, if single number,
    refer sumabs in PMD in package PMA.

- Output

  - A list containing contrastive SVD object `CCA_ctst` including
    singular values `d`, loadings for X `u`, loadings for Y `v`; target
    only SVD object `CCA_trt` and ancillary only SVD object `CCA_ctrl`.

1.  We load the simulated data from `data(intro)`, select $\eta$ by
    `eta_tuning_bimodal()`, get the first pair of scores from 3CA, and
    then cluster the scores by kmeans clustering with two clusters. We
    would like to check if these scores recover the target-specific
    clusters.

``` r
set.seed(111)
eta_3CA <- eta_tuning_bimodal(Xt = intro$cCCA$Xt, Yt = intro$cCCA$Yt, Xa = intro$cCCA$Xa, Ya = intro$cCCA$Ya,
                              eta_range = seq(0.1, 6, 0.1), plot = FALSE)$eta_opt
res_3CA <- cCCA(Xa = intro$cCCA$Xa, Ya = intro$cCCA$Ya, 
                Xt = intro$cCCA$Xt, Yt = intro$cCCA$Yt, eta  = eta_3CA,
                sparse_ctst = NULL, sparse_trt = NULL, sparse_ctrl = NULL)
#> Using provided eta value.
```

``` r
df_score <- data.frame(CCcX=intro$cCCA$Xt %*% res_3CA$CCA_ctst$u[,1], CCcY=intro$cCCA$Yt %*% res_3CA$CCA_ctst$v[,1], labels = intro$cCCA$labels)
clustering <- spec_clust(df_score[,1:2], k = 2, group = intro$cCCA$labels)
df_score$Clusters <- clustering$cluster
ggplot(df_score)+geom_point(aes(x = CCcX, y = CCcY, color= factor(labels), shape = factor(Clusters)), size = 2)+
  labs(title = "Contrastive", color = "True target specific clusters", shape = "Estimated clusters from contrastive")+
  theme_bw()+
  guides(
    shape = guide_legend(
      nrow = 1,
      byrow = TRUE,
      order = 1
    ),
    color = guide_legend(
      nrow = 1,
      byrow = TRUE,
      order = 2
    )
  ) +
  theme(
    panel.grid = element_blank(),
    text = element_text(size = 14),  # Adjust text size
    axis.title = element_text(size = 16),  # Adjust axis title size
    axis.text = element_text(size = 12),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "center"
  )
```

<img src="man/figures/README-3CA-usage-1.png" alt="" width="100%" style="display: block; margin: auto;" />

``` r
cat("ARI for target specific clusters:", clustering$ari, "\n")
#> ARI for target specific clusters: 1
```

### s3CA

We load the simulated data from `data(intro)`, select $\eta$ by
`eta_tuning_bimodal()` with the same sparsity, get the first pair of
scores from s3CA, and then cluster the scores by kmeans clustering with
two clusters. We would like to check if these scores recover the
target-specific clusters.

``` r
set.seed(111)
eta_s3CA <- eta_tuning_bimodal(Xt = intro$s3CA$Xt, Yt = intro$s3CA$Yt, Xa = intro$s3CA$Xa, Ya = intro$s3CA$Ya,
                               eta_range = seq(0.1, 6, 0.1), plot = FALSE,
                               sparse_ctst = sqrt(20/ncol(intro$s3CA$Xt)),
                               sparse_trt = sqrt(20/ncol(intro$s3CA$Xt)))$eta_opt
s3CA_res <- cCCA(Xa = intro$s3CA$Xa, Ya = intro$s3CA$Ya, 
                 Xt = intro$s3CA$Xt, Yt = intro$s3CA$Yt, eta  = eta_s3CA,
                 sparse_ctst = sqrt(20/ncol(intro$s3CA$Xt)), 
                 sparse_trt = sqrt(20/ncol(intro$s3CA$Xt)), 
                 sparse_ctrl = sqrt(20/ncol(intro$s3CA$Xa)))
#> Using provided eta value.
```

``` r
df_score <- data.frame(CCcX=intro$s3CA$Xt %*% s3CA_res$CCA_ctst$u[,1], CCcY=intro$s3CA$Yt %*% s3CA_res$CCA_ctst$v[,1], labels = intro$s3CA$labels)
clustering <- spec_clust(df_score[,1:2], k = 2, group = intro$s3CA$labels)
df_score$Clusters <- clustering$cluster
ggplot(df_score)+geom_point(aes(x = CCcX, y = CCcY, color= factor(labels), shape = factor(Clusters)), size = 2)+
  labs(title = "Contrastive", color = "True target specific clusters", shape = "Estimated clusters from contrastive")+
  theme_bw()+
  guides(
    shape = guide_legend(
      nrow = 1,
      byrow = TRUE,
      order = 1
    ),
    color = guide_legend(
      nrow = 1,
      byrow = TRUE,
      order = 2
    )
  ) +
  theme(
    panel.grid = element_blank(),
    text = element_text(size = 14),  # Adjust text size
    axis.title = element_text(size = 16),  # Adjust axis title size
    axis.text = element_text(size = 12),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "center"
  )
```

<img src="man/figures/README-s3CA-usage-1.png" alt="" width="100%" style="display: block; margin: auto;" />

``` r
cat("ARI for target specific clusters:", clustering$ari, "\n")
#> ARI for target specific clusters: 1
```
