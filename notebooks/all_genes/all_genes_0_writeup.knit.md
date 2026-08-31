---
title: "SC Normalization notebook 0: Write-up (examining both observed and unobserved genes)"
output:
  pdf_document: default
  html_notebook: default
---



In this write-up for our single-cell normalization project, we get estimates for all genes regardless of whether they are observed in any of the cells or not. Then, we split up estimates based on whether the gene was observed or not. We calculate the contribution to total variation distance and squared Hellinger distance for observed and unobserved genes, respectively. We show that zero is always the best estimate for unobserved genes. In the next notebook, we only get estimates for observed genes (different than what we have here, because even the estimates for the observed genes were calculated with the unobserved genes present. This subtlety should affect some methods more than other). 

Last updated:


```
## August 31, 2026
```

**Datasets:**

1.	NRCOS 515 6 month-post ASCT sample. We take a random sample of 200 PBMCs (from an available ~6,000 cells). We treat the observed counts per gene and cell as the “ground truth” (though we know this is not the case). To simulate data loss that happens in single-cell sequencing, we down-sample this matrix to create a new “observed” counts matrix. We try several different down-sampling proportions (0.1, 0.25, and 0.5). 
2.	CTA-seq data from Fahrenberger et al. (2025). This sample is from human cerebral organoids, and contains 18 cells. The dataset includes counts from an ultra-deep sequencing run (cta-seq), as well as a typical sequencing run. GTestimate was developed by these authors (and thus, should work well on their data). We consider three settings 
    1) Treat CTA-seq proportions as ground truth and 10x proportions for the same cells as observed data,
    2) Treat CTA-seq proportions as ground truth. To get "observed data," down-sample from CTA-seq data to mimic cellwise sparsity from 10x data, and
    3) Treat 10x proportions as ground truth. To get "observed data," down-sample from 10x data. This setting is similar to our approach for data sets 1 and 3, so it is useful to see if the results are more similar to the other CTA-seq settings, or to the other 10x datasets we examine.
3.	B cell data from Zheng et al. (2017) via DuoClustering2018 Bioconductor package. We treat the observed counts per gene and cell as the “ground truth” (though we know this is not the case). To simulate data loss that happens in single-cell sequencing, we down-sample this matrix to create a new “observed” counts matrix. We try several different down-sampling proportions (0.1, 0.25, and 0.5).
4.  Smart-seq3 CD4+ Tcm/Naive naive T cells (Chuang et al. 2024). We only use cells from donor 1 in the control setting. The dataset includes Smart-seq3 data as well as regular 10x data. They are not for the same cells, so cannot use the same setup from the CTA-seq setting. However, the 10x data is useful to estimate a reasonable sparsity level for downsampling. We perform quality control on both the SS3 and 10x data, take a random sample of 200 cells from the SS3 data, and set downsampling proportions that mimic the sparsity of the 10x data (0.01, 0.02, and 0.04). 

**Normalization methods:**

1.	laplace: Laplace normalization with a pseudocount of 1.
2.	gt_modified: Modified Good-Turing. An extension of the original Good-Turing algorithm in which returns the empirical frequency (rather than the Good-Turing estimate) if the count, t, is greater than the frequency of t+1. 
3.	npmle: Non-parametric maximum likelihood estimator (NPMLE) by Han et al. (2025), who show that it outperforms Good-Turing. 
4.	sanity: Algorithm by Breda et al. (2021), which borrows information across cells. Always estimates 0 for genes that are unobserved across all cells.
5.	GTestimate: Good-Turing-based estimate from Fahrenberger et al. (2025). Estimates exactly 0 for observed 0s.
6.	eb: “Empirical Bayes” estimate, calculated separately for each cell. This is essentially a well-chosen pseudocount that is allowed to differ between cells.
7.	eb_global_alpha: Same as #6, but instead of a separate alpha parameter calculated for each cell, we use the average alpha across cells.
8.	eb_pb_alpha: Similar to #7, but instead of taking the average across alphas, we pseudobulk the data to get a single alpha.
9.  eb_cluster_pb: First cluster cells (standard Seurat pipeline), then pseudobulk by cluster and get alpha0.
10. eb_cluster_avg: First cluster cells (standard Seurat pipeline), get individual alpha0 estimates, and average by cluster.
11. bayNorm_mean: "Bayesian gene expression recovery, imputation and normalization for single-cell RNA-sequencing data" (Tang et al. 2020). Returns modes of posterior estimates.
12. bayNorm_mode: Same as above but returns means of posterior estimates.
13. bayNorm_mean_cond: Same as 11, but run separately for different clusters.
14. npmle_bayNorm: First estimate NPMLE (multiply by 10,000 and round), then pass to bayNorm
15. bayNorm_npmle: First estimate bayNorm (keep as counts), then pass to NPMLE
16. npmle_bayNorm_cond: Same as 14 but with clusters as conditions for bayNorm
17. bayNorm_npmle_cond: Same as 15 but with clusters as conditions for bayNorm

**Distance measures:**

1.	Contribution to total variation distance (penalizes all estimation errors equally). We can decompose the total variation distance as: 
$$
\begin{align*}
TVD & = \frac{1}{2}\sum |p_i^{\text{all genes}} - q_i^{\text{all genes}}|\\ 
& = \frac{1}{2}\sum |p_j^{\text{observed genes}} - q_j^{\text{observed genes}}| + \frac{1}{2}\sum |p_k^{\text{unobserved genes}} - q_k^{\text{unobserved genes}}|
\end{align*}$$
2.	Contribution to squared Hellinger distance (greater penalty for errors in estimating small probabilities. For example, estimating 0.01 instead of 0 is penalized more heavily than estimating 0.99 instead of 0.98). We can decompose squared Hellinger distance as: 
$$
\begin{align*}
H^2 & = {\frac{1}{2}\sum \Bigg(\sqrt{p_i^{\text{all genes}}} - \sqrt{q_i^{\text{all genes}}}\Bigg)^2}\\ & = \frac{1}{2}\sum \Bigg(\sqrt{p_j^{\text{observed genes}}} - \sqrt{q_j^{\text{observed genes}}}\Bigg)^2 + \frac{1}{2}\sum \Bigg(\sqrt{p_k^{\text{unobserved genes}}} - \sqrt{q_k^{\text{unobserved genes}}}\Bigg)^2
\end{align*}
$$

**Cases:**

1.	Unobserved genes: we want to see if the best estimate for unobserved genes is always zero (sanity, GTestimate), or if non-zero estimates can perform better (laplace, gt_modified, npmle, eb)
2.	Observed genes: we want to see which methods perform the best on genes which are observed in at least one cell

\newpage

**Case 1: Unobserved Genes**

Conclusion: Zero is always the best estimate for genes that are unobserved across all cells. This is true regardless of dataset or distance metric. This observation justifies the common practice of filtering out unobserved genes (rather than trying to estimate their expression). 

*jSSc data*


\begin{center}\includegraphics[width=1\linewidth]{../../plots/jSSc_515/all_genes/TV_unobserved_box} \end{center}



\begin{center}\includegraphics[width=1\linewidth]{../../plots/jSSc_515/all_genes/sq_hellinger_unobserved_box} \end{center}
\newpage

*CTA-seq data*

*Setting 1: observed data is 10x*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/cta_seq/all_genes/TV_unobserved_box_1} \includegraphics[width=0.49\linewidth]{../../plots/cta_seq/all_genes/sq_hellinger_unobserved_box_1} \end{center}

\newpage

*Setting 2: observed data is down-sampled CTA-seq data*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/cta_seq/all_genes/TV_unobserved_box_2} \includegraphics[width=0.49\linewidth]{../../plots/cta_seq/all_genes/sq_hellinger_unobserved_box_2} \end{center}

\newpage

*Setting 3: observed data is down-sampled 10x data (10x is ground truth)*


\begin{center}\includegraphics[width=1\linewidth]{../../plots/cta_seq/all_genes/TV_unobserved_box_3} \includegraphics[width=1\linewidth]{../../plots/cta_seq/all_genes/sq_hellinger_unobserved_box_3} \end{center}

\newpage

*Zheng data*


\begin{center}\includegraphics[width=1\linewidth]{../../plots/zheng/all_genes/TV_unobserved_box} \end{center}



\begin{center}\includegraphics[width=1\linewidth]{../../plots/zheng/all_genes/sq_hellinger_unobserved_box} \end{center}

\newpage

*Chuang data*


\begin{center}\includegraphics[width=1\linewidth]{../../plots/chuang_ss3/all_genes/TV_unobserved_box} \end{center}



\begin{center}\includegraphics[width=1\linewidth]{../../plots/chuang_ss3/all_genes/sq_hellinger_unobserved_box} \end{center}

\newpage

**Case 2: Observed Genes**

*jSSc data*


\begin{center}\includegraphics[width=1\linewidth]{../../plots/jSSc_515/all_genes/TV_observed_box} \end{center}



\begin{center}\includegraphics[width=1\linewidth]{../../plots/jSSc_515/all_genes/sq_hellinger_observed_box} \end{center}

\newpage

*CTA-seq data*

*Setting 1: observed data is 10x*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/cta_seq/all_genes/TV_observed_box_1} \includegraphics[width=0.49\linewidth]{../../plots/cta_seq/all_genes/sq_hellinger_observed_box_1} \end{center}

\newpage

*Setting 2: observed data is down-sampled CTA-seq data*


\begin{center}\includegraphics[width=0.49\linewidth]{../../plots/cta_seq/all_genes/TV_observed_box_2} \includegraphics[width=0.49\linewidth]{../../plots/cta_seq/all_genes/sq_hellinger_observed_box_2} \end{center}

\newpage

*Setting 3: observed data is down-sampled 10x data (10x is ground truth)*


\begin{center}\includegraphics[width=1\linewidth]{../../plots/cta_seq/all_genes/TV_observed_box_3} \includegraphics[width=1\linewidth]{../../plots/cta_seq/all_genes/sq_hellinger_observed_box_3} \end{center}

\newpage

*Zheng data*


\begin{center}\includegraphics[width=1\linewidth]{../../plots/zheng/all_genes/TV_observed_box} \end{center}



\begin{center}\includegraphics[width=1\linewidth]{../../plots/zheng/all_genes/sq_hellinger_observed_box} \end{center}
\newpage

*Chuang data*


\begin{center}\includegraphics[width=1\linewidth]{../../plots/chuang_ss3/all_genes/TV_observed_box} \end{center}



\begin{center}\includegraphics[width=1\linewidth]{../../plots/chuang_ss3/all_genes/sq_hellinger_observed_box} \end{center}
