---
title: "SC Normalization notebook 0: Write-up (observed genes only)"
output:
  pdf_document: default
  html_notebook: default
---



In this write-up for our single-cell normalization project, we get estimates for observed genes only, then compute the total variation distance and squared Hellinger distance between the estimated and ground truth counts distribution for each cell. 

Last updated:


```
## September 23, 2026
```

**Datasets:**

1.	CTA-seq data from Fahrenberger et al. (2025). This sample is from human cerebral organoids, and contains 18 cells. The dataset includes counts from an ultra-deep sequencing run (cta-seq), as well as a typical sequencing run. GTestimate was developed by these authors (and thus, should work well on their data). We consider two settings
    1) Treat CTA-seq proportions as ground truth and 10x proportions for the same cells as observed data.
    2) Treat CTA-seq proportions as ground truth. To get "observed data," down-sample from CTA-seq data to mimic cellwise sparsity from 10x data.
2.  Smart-seq3 CD4+ T cells (Chuang et al. 2024). The dataset includes Smart-seq3 data as well as regular 10x data. They are not for the same cells, so cannot use the same setup from the CTA-seq setting. However, the 10x data is useful to estimate reasonable down-sampling proportions . We perform quality control on both the SS3 and 10x data, and take a random sample of 200 cells from the SS3 data. We then rank cell depths for all 200 SS3 cells as well as 200 randomly sampled 10x cells. We down-sample SS3 data such that the new count matches the count for the 10x cell with the same rank. This gives our down-sampled counts depths that actually mimic 10x depths. We consider two settings:
    1) We only use Tcm/Naive T cells from donor 1 in the control setting.
    2) We use all CD4+ T cells from both donors in the control setting. Since there is more heterogeneity in this group of cells than in 2, we try methods that separate cells by cluster.
3.  Smart-seq3 PBMCs (Original Smart-seq3 paper by Hagemann-Jensen et al., 2020). Proportions from the SS3 counts are our ground truth. We try three different down-sampling approaches.
    1) Down-sample to match cell depths (by cell type) from example 10x PBMC dataset (this is a high quality data set with fairly high counts for this technology). (https://www.10xgenomics.com/datasets/10-k-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-single-indexed-3-1-standard-4-0-0).
    2) Down-sample to match cell depths (by cell type) from Torok healthy control PBMC dataset (shallower counts than in setting 1).
    3) Down-sample to get mean cell depth 1300 and standard deviation of 450 (shallowest setting).
4.  FLASH-seq retinal organoid cells (Hahaut et al. 2022). There is an accompanying 10x dataset that we use to guide downsampling proportions.

**Normalization methods:**

Note that we only consider methods that do NOT return exact zeros, as this presents problems for the popular log transformation.

1.	laplace: Laplace normalization with a pseudocount of 1.
2.	gt_modified: Modified Good-Turing. An extension of the original Good-Turing algorithm in which returns the empirical frequency (rather than the Good-Turing estimate) if the count, t, is greater than the frequency of t+1. 
3.	npmle (Yandi Shen): Non-parametric maximum likelihood estimator (NPMLE) by Han et al. (2025), who show that it outperforms Good-Turing. 
4.	sanity: Algorithm by Breda et al. (2021), which borrows information across cells. Always estimates 0 for genes that are unobserved across all cells.
5.	eb: “Empirical Bayes” estimate, calculated separately for each cell. This is essentially a well-chosen pseudocount that is allowed to differ between cells.
6.	eb_global_alpha: Same as #6, but instead of a separate alpha parameter calculated for each cell, we use the average alpha across cells.
7. bayNorm_mean: "Bayesian gene expression recovery, imputation and normalization for single-cell RNA-sequencing data" (Tang et al. 2020). Returns modes of posterior estimates.
8. bayNorm_mean_cond: Same as 11, but run separately for different clusters.
9. SAVER (Nancy Zhang lab): Single-cell Analysis Via Expression Recovery
10. SAVER_cond: Same as 19, but run separately for different clusters.
11. fastglmpca: We try several values of k (rank).
12. NewWave: A model designed for dimensionality reduction and batch effect removal for scRNA-seq data. Assumes a negative binomial distribution for the data.



**Distance measures:**

1.	Total variation distance (penalizes all estimation errors equally).

$$
TVD = \frac{1}{2}\sum |p_i^{\text{observed}} - q_i^{\text{estimated}}|$$

2.	Squared Hellinger distance (greater penalty for errors in estimating small probabilities. For example, estimating 0.01 instead of 0 is penalized more heavily than estimating 0.99 instead of 0.98). 

$$
H^2 = {\frac{1}{2}\sum \Bigg(\sqrt{p_i^{\text{observed}}} - \sqrt{q_i^{\text{estimated}}}\Bigg)^2}\\ 
$$
\newpage

*1. CTA-seq data*

*Setting 1: observed data is 10x*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/cta_seq/observed_genes_only/TV_box_1} \includegraphics[width=0.49\linewidth]{../../plots/cta_seq/observed_genes_only/sq_hellinger_box_1} \end{center}

*Setting 2: observed data is down-sampled CTA-seq data*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/cta_seq/observed_genes_only/TV_box_2} \includegraphics[width=0.49\linewidth]{../../plots/cta_seq/observed_genes_only/sq_hellinger_box_2} \end{center}

\newpage

*2. Chuang data (adaptive downsampling proportions via rank-matching with 10x data)*

*Setting 1: TCM/naive CD4+ T cells from donor 1 in the control setting*

\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/chuang_ss3/TV_box} \includegraphics[width=0.49\linewidth]{../../plots/chuang_ss3/sq_hellinger_box} \end{center}

*Setting 2: All CD4+ T cells from both donors in the control setting*

\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/chuang_ss3_C/TV_box} \includegraphics[width=0.49\linewidth]{../../plots/chuang_ss3_C/sq_hellinger_box} \end{center}

\newpage

*3. Hagemann-Jensen smartseq-3 PBMCs*

*Setting 1: Downsampling to match 10x genomics PBMC example data set depths*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/HJ_ss3/TV_box} \includegraphics[width=0.49\linewidth]{../../plots/HJ_ss3/sq_hellinger_box} \end{center}

*Setting 2: Downsampling to match healthy Torok lab PBMC data depths (shallower than setting 1)*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/HJ_ss3/TV_box_2} \includegraphics[width=0.49\linewidth]{../../plots/HJ_ss3/sq_hellinger_box_2} \end{center}

\newpage

*Setting 3: Downsampling to achieve mean cell depth of 1300, s.d. = 450 (shallowest setting)*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/HJ_ss3/TV_box_3} \includegraphics[width=0.49\linewidth]{../../plots/HJ_ss3/sq_hellinger_box_3} \end{center}

\newpage

*4. Hahaut FLASH-seq retinal organoid cells*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/flash_seq/TV_box} \includegraphics[width=0.49\linewidth]{../../plots/flash_seq/sq_hellinger_box} \end{center}
