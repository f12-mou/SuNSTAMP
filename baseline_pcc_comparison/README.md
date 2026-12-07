# PCC of Baseline Methods with the Plaque Signal in Alzheimer's Disease Samples

This folder holds the finished runs of the baseline comparison. There are eight methods, and each one was run separately on the four Alzheimer's disease (AD) samples. Every notebook asks one question: how closely does what the method produces follow P, the plaque signal? The answer is a Pearson correlation (PCC) with P. All 32 notebooks were run on Kaggle and saved with their outputs, so nothing needs to be rerun to read the numbers.

The result tables at the end of this file sum up all 32 runs.

## What's in the folder

There's one subfolder per method and one notebook per sample, named `<method>-ad-<13 or 8>-months-replicate-<1 or 2>.ipynb`.

| Folder | Method | Group | How it uses P |
|---|---|---|---|
| `PlainNMF` | Plain NMF | Unsupervised | Not at all |
| `PCARegression` | PCA + regression | Unsupervised (the components) | Only in the regression on top |
| `NMFRegression` | NMF + regression | Supervised readout | NMF is blind to P, then a regression on P combines the factors |
| `PerGeneCorrelation` | Per-gene correlation | Supervised | To choose and weight genes |
| `SupervisedPCA` | Supervised PCA | Supervised | To choose genes |
| `ElasticNet` | Elastic net (non-negative) | Supervised | Regression on P |
| `PLS` | PLS | Supervised | Components fitted to P |
| `NMFProfiler` | NMFProfiler | Supervised | As a near/far label |

## The AD data

Mouse brain from the AD model, measured with STARmap PLUS: two samples at 13 months and two at 8 months.

| Sample | In the file name | Dataset folder | Cells × genes |
|---|---|---|---|
| AD 13 months, replicate 1 | `ad-13-months-replicate-1` | `sunstamp-ad/replicate_13_1` | 10,372 × 2,766 |
| AD 13 months, replicate 2 | `ad-13-months-replicate-2` | `sunstamp-ad/replicate_13_2` | 9,634 × 2,766 |
| AD 8 months, replicate 1 | `ad-8-months-replicate-1` | `sunstamp-ad/replicate_8_1` | 8,186 × 2,766 |
| AD 8 months, replicate 2 | `ad-8-months-replicate-2` | `sunstamp-ad/replicate_8_2` | 8,202 × 2,766 |

- **X** is the expression matrix (cells × genes), used exactly as stored, with no extra transform. Genes that are never detected in a sample would be left out, but in AD every gene is detected somewhere, so all 2,766 stay.
- **P** is one number per cell: the plaque signal from the spatial decay model (the `Total_Attraction` column of `supervision_<sample>.csv`). It's used raw.
- Only cells that appear in both the expression file and the supervision file are used. These are the same cells SuNSTAMP uses.
- Cell positions are used for one thing only: cutting the tissue into patches for testing (Step 1 below).
- Samples are never pooled. Each notebook sees one sample and nothing else.

## How every notebook runs

All 32 notebooks follow the same steps.

1. **Load** one sample (X, P and the cell positions) and print the library versions.
2. **Step 1: choose the setting on hidden tissue.** The cells are grouped into 25 patches of neighboring cells (k-means on the positions, 4 restarts), and the patches are dealt into 5 folds. For each candidate setting, the method is fit on 4 folds and its prediction of P is scored on the fifth with a PCC. This rotates until every fold has been hidden once. The simplest setting whose mean score is within one standard error of the best mean is kept (the one-standard-error rule).
3. **Refit** with the chosen setting on all cells of the sample.
4. **PCC table** (second-to-last cell): the PCC of each output column (factor, component or score) with P, on all cells.
5. **Best PCC** (last cell): one number per notebook (see each method below for which one).

Every random step uses seed 0: NMF starts, the k-means patches, dealing patches into folds, and NMFProfiler. A rerun gives the same numbers. Library versions on Kaggle: Python 3.13.18, NumPy 2.1.3, pandas 2.3.3, SciPy 1.16.3, scikit-learn 1.6.1, and `nmfprofiler` 0.3.2 for NMFProfiler.

There are two kinds of numbers. The Step 1 score is measured on tissue the model didn't see. The PCC table and the best PCC are measured on the same cells the model was fit on, and those are the numbers in the main table below. For every method except Plain NMF and the PCA components, the table rows were fit using P on those same cells, so the in-sample number runs a bit high. The Step 1 score is the fairer one to compare between baselines.

A note on wording: the NMFProfiler, Supervised PCA, Per-gene correlation and Elastic net notebooks print "largest absolute value, sign kept" under their best PCC. For the three single-score methods that's simply the score. For NMFProfiler it can differ from the reported value (see its section).

## The methods

Chosen settings are listed in sample order: 13 months replicate 1, 13 months replicate 2, 8 months replicate 1, 8 months replicate 2.

### Plain NMF

NMF splits X into two smaller non-negative matrices, X ≈ W × H, with k factors, and it does this without ever seeing P. W (cells × k) says how much each cell uses each factor. H (k × genes) says which genes make up each factor.

- **Output:** W and H. The table lists the PCC of each column of W with P (Factor 1 to Factor k).
- **Step 1 score:** the factor with the highest PCC on the training cells, scored on the hidden cells with H held fixed.
- **Reported PCC:** the highest signed PCC, meaning the factor that rises most with P. This is the same rule Step 1 uses. A factor that falls as P rises isn't counted as following P.
- **Tuned:** k, tried at 5, 10, 20 and 30. Chosen: 10, 10, 5, 5.
- **Fixed:** squared-error NMF with Lee-Seung multiplicative updates; random start abs(normal) × sqrt(mean(X) / k); at most 300 iterations; stops once the loss improves by less than 1e-5 of itself. Hidden cells are scored with H held fixed (at most 300 iterations, tolerance 1e-6). On AD the fits stopped after 141, 135, 87, 146 iterations.

### PCA + regression

PCA looks at X on its own, without P, and finds the n directions along which cells differ most. A regression then combines those n directions to get as close to P as it can. The main table lists it as "PCA (best component)", since the value reported there is a single component.

- **Output:** the component scores (cells × n). The table lists each component's PCC with P. The regression's guess of P is what Step 1 scores, but it isn't a table row.
- **Step 1 score:** the regression's prediction of P on the hidden cells.
- **Reported PCC:** the largest PCC in size, shown without its sign. PCA can flip a component's sign for no reason (scikit-learn fixes the sign so that the gene loading largest in size is positive, which has nothing to do with P), so only the size means anything.
- **Tuned:** n, tried at 5, 10, 20 and 50. Chosen: 10, 10, 10, 10.
- **Fixed:** genes standardized; exact PCA (full SVD, nothing random); ridge regression with alpha 1.0 on standardized P.

### NMF + regression

Two steps. First, plain NMF as above, blind to P. Then a regression of P on the k factors, with no negative weights, finds the mix of factors that comes closest to P.

- **Output:** W, H and one weight per factor. The score is W × weights plus a constant, one number per cell, so the table has a single row ("Regression score").
- **Step 1 score:** the regression score on the hidden cells (their W found with H held fixed).
- **Reported PCC:** the regression score's PCC, since it's the only output.
- **Tuned:** k, tried at 5, 10, 20 and 30. Chosen: 20, 10, 5, 5.
- **Fixed:** the NMF part as in Plain NMF; then non-negative least squares (`scipy.optimize.nnls`) of P on all factors, with the factors and P centered first so the regression has a free intercept.

### Per-gene correlation

About as simple as it gets. Every gene is ranked by how well it rises with P, the top n are kept, and their expression is averaged, with better-ranked genes counting a bit more. It works like a marker-gene score.

- **Output:** one score per cell, so the table has one row.
- **Step 1 score:** the score on the hidden cells.
- **Reported PCC:** the score's PCC.
- **Tuned:** n, tried at 5, 10, 20, 50, 100 and 200. Chosen: 5, 5, 50, 10.
- **Fixed:** genes ranked by Spearman correlation with P; weights are the kept genes' correlations, clipped at 0 and scaled to sum to 1.

### Supervised PCA

First it keeps the n genes most tied to P, whether they go up or down with it. Then it finds the one main pattern those genes share, and that pattern is the score.

Paper: Bair, Hastie, Paul and Tibshirani, *Prediction by supervised principal components*, Journal of the American Statistical Association, 2006. https://doi.org/10.1198/016214505000000628

- **Output:** one score per cell, so the table has one row.
- **Step 1 score:** the score on the hidden cells.
- **Reported PCC:** the score's PCC. The score is flipped during fitting, if needed, so that it rises with P on the training cells. That's why the PCC comes out positive.
- **Tuned:** n, tried at 20, 50, 100, 200 and 500. Chosen: 20, 20, 20, 50.
- **Fixed:** genes standardized; ranked by absolute Pearson correlation with P; exact PCA with 1 component.

### Elastic net (non-negative)

A regression that rebuilds P from the genes, but it's pushed to use as few genes as possible and only positive weights. Most genes end up with a weight of zero. How hard it pushes is set by alpha.

- **Output:** a weight per gene (mostly zeros) and the score X × weights, one number per cell, so the table has one row.
- **Step 1 score:** the predicted P on the hidden cells.
- **Reported PCC:** the score's PCC.
- **Tuned:** alpha, tried at 0.3, 0.1, 0.03, 0.01 and 0.003 (strongest penalty first). Chosen: 0.1, 0.1, 0.03, 0.1.
- **Fixed:** genes and P standardized; l1_ratio 0.5 (lasso and ridge in equal parts); positive weights only; at most 5000 coordinate-descent passes; tolerance 1e-3; cyclic order (scikit-learn `ElasticNet`). On AD the fits stopped after 11, 9, 17, 7 passes.

### PLS

PLS (partial least squares) looks for combinations of genes that move with P. The first component is the single combination that follows P best, and each later component picks up what the earlier ones missed.

- **Output:** the component scores (cells × components). The table lists each component's PCC with P. With one component the row is just called "Component".
- **Step 1 score:** PLS's prediction of P on the hidden cells.
- **Reported PCC:** the largest PCC in size, shown without its sign. As with PCA, scikit-learn sets each component's sign by a gene-weight convention, not by P.
- **Tuned:** the number of components, tried at 1, 2, 3, 5 and 10. Chosen: 2, 2, 1, 1.
- **Fixed:** genes and P scaled to unit variance; NIPALS with at most 500 iterations per component and tolerance 1e-6 (scikit-learn `PLSRegression`). With one target, each component finishes in a single iteration.

### NMFProfiler

A published supervised NMF, built for samples that fall into groups. It doesn't take P directly. P is first turned into a label: "near" for cells with high P and "far" for the rest. NMFProfiler then splits X into W × H with two factors, one per group, and while fitting it pushes those two factors to separate near from far.

Paper: Mercadié et al., *NMFProfiler: a multi-omics integration method for samples stratified in groups*, Bioinformatics, 2025. https://doi.org/10.1093/bioinformatics/btaf066

- **Output:** W (cells × 2) and H (2 × genes). Factor 1 is the near factor and Factor 2 the far factor. The table lists both PCCs. The near factor rises with P and the far factor falls.
- **Step 1 score:** the near factor on the hidden cells, scored with H held fixed.
- **Reported PCC:** Factor 1, the near factor, in every sample, since it's the factor tied to high P. The notebook's last cell instead prints whichever factor is larger in size, with its sign. That's the far factor on 13 months replicate 2 (−0.433) and 8 months replicate 2 (−0.515). Both factors are in the NMFProfiler table below.
- **Tuned:** the near/far cut-off, tried at the 0.75, 0.5 and 0.9 quantiles of P (the top 25%, 50% or 10% of cells are "near"), in that order. Chosen: 0.75, 0.75, 0.75, 0.75.
- **Fixed:** `nmfprofiler` 0.3.2 with its default weights (gamma 0.01, lambda 0.001, mu 0.001, eta 1.0, alpha 2, sigma 1e-9, m_back 1); `random2` start; analytical solver; no backtracking; 2 factors; at most 1000 iterations; tolerance 1e-4. NMFProfiler scales each gene to [0, 1] on the training cells, and hidden cells get the same scaling. On AD the fits stopped after 188, 182, 166, 180 iterations.

None of these methods has a learning rate: they use multiplicative updates, coordinate descent, NIPALS or closed-form solutions. Where a method is iterative, its maximum iteration count is the closest thing to epochs.

## Result tables

### Main table: PCC with P on all cells

The baseline rows come from these notebooks. The SuNSTAMP row doesn't: it's SuNSTAMP's supervised factor at each sample's final rank and lambda, and that run isn't part of this folder. The highest value in each sample is in bold and the second highest in italics. Like the baselines, SuNSTAMP's PCC is measured on the cells it was fit to, so it shows alignment with P, not prediction on new tissue.

| Method | Supervision type | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|---|
| *Unsupervised* | | | | | |
| Plain NMF | None | 0.283 | 0.176 | 0.329 | 0.358 |
| PCA (best component) | None | 0.238 | 0.192 | 0.377 | 0.328 |
| *Supervised readout* | | | | | |
| NMF + regression | Regression of P on NMF factors | 0.414 | 0.301 | 0.454 | 0.462 |
| *Supervised* | | | | | |
| Per-gene correlation | Genes ranked by correlation with P | 0.350 | 0.257 | 0.424 | 0.354 |
| Supervised PCA | Genes screened by correlation with P | 0.369 | 0.289 | 0.085 | 0.145 |
| Elastic net | Regression on P | 0.448 | 0.317 | 0.571 | 0.442 |
| PLS | Components fitted to P | 0.388 | 0.410 | *0.612* | *0.620* |
| NMFProfiler | Supervised NMF, binarized P | *0.476* | *0.428* | 0.507 | 0.509 |
| SuNSTAMP | Supervised NMF, continuous P | **0.925** | **0.922** | **0.910** | **0.981** |

### Step 1 score at the chosen setting (hidden tissue)

The mean PCC on the hidden folds for the chosen setting, ± one standard error over the 5 folds. This scores each method's prediction of P, which isn't always a table row: for PCA + regression and PLS it's the regression output, and for NMFProfiler it's the near factor. The full grids are in the per-method tables below.

| Method | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| Plain NMF | 0.288 ± 0.020 | 0.167 ± 0.020 | 0.214 ± 0.055 | 0.305 ± 0.068 |
| PCA + regression | 0.396 ± 0.018 | 0.324 ± 0.033 | 0.403 ± 0.052 | 0.476 ± 0.061 |
| NMF + regression | 0.398 ± 0.029 | 0.233 ± 0.040 | 0.345 ± 0.057 | 0.412 ± 0.058 |
| Per-gene correlation | 0.349 ± 0.028 | 0.196 ± 0.041 | 0.258 ± 0.070 | 0.331 ± 0.084 |
| Supervised PCA | 0.362 ± 0.027 | 0.256 ± 0.032 | 0.102 ± 0.062 | 0.146 ± 0.045 |
| Elastic net (non-negative) | 0.411 ± 0.023 | 0.261 ± 0.028 | 0.412 ± 0.048 | 0.392 ± 0.074 |
| PLS | 0.400 ± 0.030 | 0.324 ± 0.037 | 0.423 ± 0.080 | 0.493 ± 0.045 |
| NMFProfiler | 0.398 ± 0.030 | 0.218 ± 0.033 | 0.332 ± 0.032 | 0.370 ± 0.067 |

What stands out:

- SuNSTAMP's supervised factor is well above every baseline in all four samples (0.910 to 0.981, against at most 0.620).
- On hidden tissue, PLS has the top baseline score on three samples (tied with PCA + regression on 13 months replicate 2), and Elastic net has it on 13 months replicate 1. The gaps between the top few baselines are mostly smaller than one standard error.
- Plain NMF's best blind factor reaches 0.17 to 0.31 on hidden tissue. That's below every method that sees P, except Supervised PCA on the 8-month samples.
- Supervised PCA falls to about 0.10 to 0.15 on both 8-month samples.
- PCA's single components only reach 0.19 to 0.38, but its regression scores 0.32 to 0.48 on hidden tissue. So no single big direction in the data carries P, though a mix of them follows it fairly well.
- Every method except Supervised PCA scores lowest on 13 months replicate 2.
- In-sample numbers can sit well above the hidden-tissue score. For example, PLS on 8 months replicate 1 goes from 0.612 in-sample to 0.423 on hidden tissue.

### Tables for each method

Part A is the full Step 1 grid: the mean ± standard error of the hidden-fold PCC over the 5 folds, with the chosen setting in bold. Part B is the PCC of every factor, component or score with P on all cells at the chosen setting, with the reported value in bold. A dash means that factor or component doesn't exist at the chosen setting.

#### Plain NMF

| Rank k | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| *A. Step 1, hidden folds (mean ± SE)* | | | | |
| 5 | 0.235 ± 0.021 | 0.102 ± 0.024 | **0.214 ± 0.055** | **0.305 ± 0.068** |
| 10 | **0.288 ± 0.020** | **0.167 ± 0.020** | 0.241 ± 0.033 | 0.326 ± 0.062 |
| 20 | 0.272 ± 0.013 | 0.165 ± 0.023 | 0.225 ± 0.045 | 0.345 ± 0.085 |
| 30 | 0.256 ± 0.020 | 0.170 ± 0.019 | 0.215 ± 0.037 | 0.310 ± 0.075 |
| *B. PCC with P on all cells* | | | | |
| Factor 1 | 0.100 | −0.010 | −0.185 | −0.012 |
| Factor 2 | −0.073 | 0.063 | 0.052 | −0.283 |
| Factor 3 | −0.037 | −0.022 | 0.015 | −0.034 |
| Factor 4 | −0.032 | 0.048 | **0.329** | 0.013 |
| Factor 5 | 0.019 | −0.059 | −0.268 | **0.358** |
| Factor 6 | −0.216 | **0.176** | – | – |
| Factor 7 | 0.029 | 0.072 | – | – |
| Factor 8 | **0.283** | −0.012 | – | – |
| Factor 9 | 0.049 | 0.012 | – | – |
| Factor 10 | −0.275 | −0.281 | – | – |

#### PCA + regression

| Components | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| *A. Step 1, hidden folds (mean ± SE)* | | | | |
| 5 | 0.330 ± 0.024 | 0.182 ± 0.061 | 0.266 ± 0.076 | 0.445 ± 0.058 |
| 10 | **0.396 ± 0.018** | **0.324 ± 0.033** | **0.403 ± 0.052** | **0.476 ± 0.061** |
| 20 | 0.411 ± 0.019 | 0.332 ± 0.033 | 0.427 ± 0.052 | 0.507 ± 0.058 |
| 50 | 0.415 ± 0.021 | 0.336 ± 0.030 | 0.440 ± 0.049 | 0.511 ± 0.058 |
| *B. PCC with P on all cells* | | | | |
| Component 1 | **−0.238** | −0.145 | −0.058 | −0.046 |
| Component 2 | −0.060 | −0.020 | −0.021 | −0.020 |
| Component 3 | 0.131 | 0.085 | 0.015 | 0.004 |
| Component 4 | 0.183 | 0.163 | −0.163 | −0.325 |
| Component 5 | −0.062 | −0.034 | **−0.377** | **0.328** |
| Component 6 | −0.081 | −0.151 | 0.234 | 0.091 |
| Component 7 | −0.054 | −0.098 | 0.141 | −0.103 |
| Component 8 | 0.011 | −0.131 | −0.074 | −0.001 |
| Component 9 | 0.032 | −0.089 | 0.061 | −0.094 |
| Component 10 | 0.231 | **−0.192** | 0.002 | 0.132 |

#### NMF + regression

| Rank k | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| *A. Step 1, hidden folds (mean ± SE)* | | | | |
| 5 | 0.315 ± 0.027 | 0.129 ± 0.048 | **0.345 ± 0.057** | **0.412 ± 0.058** |
| 10 | 0.365 ± 0.021 | **0.233 ± 0.040** | 0.367 ± 0.053 | 0.436 ± 0.058 |
| 20 | **0.398 ± 0.029** | 0.226 ± 0.034 | 0.348 ± 0.055 | 0.448 ± 0.067 |
| 30 | 0.404 ± 0.019 | 0.222 ± 0.033 | 0.352 ± 0.052 | 0.432 ± 0.068 |
| *B. PCC with P on all cells* | | | | |
| Regression score | **0.414** | **0.301** | **0.454** | **0.462** |

#### Per-gene correlation

| Genes (n) | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| *A. Step 1, hidden folds (mean ± SE)* | | | | |
| 5 | **0.349 ± 0.028** | **0.196 ± 0.041** | 0.162 ± 0.025 | 0.302 ± 0.083 |
| 10 | 0.348 ± 0.041 | 0.194 ± 0.043 | 0.159 ± 0.068 | **0.331 ± 0.084** |
| 20 | 0.370 ± 0.041 | 0.214 ± 0.043 | 0.220 ± 0.056 | 0.351 ± 0.085 |
| 50 | 0.372 ± 0.040 | 0.227 ± 0.047 | **0.258 ± 0.070** | 0.370 ± 0.083 |
| 100 | 0.367 ± 0.040 | 0.228 ± 0.047 | 0.280 ± 0.078 | 0.383 ± 0.083 |
| 200 | 0.364 ± 0.038 | 0.227 ± 0.047 | 0.299 ± 0.078 | 0.390 ± 0.083 |
| *B. PCC with P on all cells* | | | | |
| Signature score | **0.350** | **0.257** | **0.424** | **0.354** |

#### Supervised PCA

| Genes (n) | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| *A. Step 1, hidden folds (mean ± SE)* | | | | |
| 20 | **0.362 ± 0.027** | **0.256 ± 0.032** | **0.102 ± 0.062** | 0.094 ± 0.071 |
| 50 | 0.357 ± 0.029 | 0.237 ± 0.040 | 0.143 ± 0.063 | **0.146 ± 0.045** |
| 100 | 0.334 ± 0.031 | 0.211 ± 0.038 | 0.119 ± 0.069 | 0.147 ± 0.033 |
| 200 | 0.312 ± 0.037 | 0.187 ± 0.038 | 0.100 ± 0.070 | 0.128 ± 0.035 |
| 500 | 0.287 ± 0.038 | 0.156 ± 0.032 | 0.084 ± 0.069 | 0.102 ± 0.040 |
| *B. PCC with P on all cells* | | | | |
| PC1 score | **0.369** | **0.289** | **0.085** | **0.145** |

#### Elastic net (non-negative)

| Penalty alpha | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| *A. Step 1, hidden folds (mean ± SE)* | | | | |
| 0.3 | 0.357 ± 0.021 | 0.190 ± 0.017 | 0.172 ± 0.033 | 0.280 ± 0.078 |
| 0.1 | **0.411 ± 0.023** | **0.261 ± 0.028** | 0.346 ± 0.036 | **0.392 ± 0.074** |
| 0.03 | 0.428 ± 0.026 | 0.283 ± 0.037 | **0.412 ± 0.048** | 0.443 ± 0.062 |
| 0.01 | 0.404 ± 0.028 | 0.258 ± 0.032 | 0.400 ± 0.046 | 0.416 ± 0.054 |
| 0.003 | 0.383 ± 0.030 | 0.241 ± 0.030 | 0.388 ± 0.044 | 0.391 ± 0.051 |
| *B. PCC with P on all cells* | | | | |
| Fitted score | **0.448** | **0.317** | **0.571** | **0.442** |

#### PLS

| Components | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| *A. Step 1, hidden folds (mean ± SE)* | | | | |
| 1 | 0.339 ± 0.033 | 0.251 ± 0.042 | **0.423 ± 0.080** | **0.493 ± 0.045** |
| 2 | **0.400 ± 0.030** | **0.324 ± 0.037** | 0.457 ± 0.045 | 0.509 ± 0.064 |
| 3 | 0.397 ± 0.030 | 0.327 ± 0.020 | 0.451 ± 0.049 | 0.491 ± 0.046 |
| 5 | 0.336 ± 0.028 | 0.261 ± 0.023 | 0.399 ± 0.042 | 0.427 ± 0.044 |
| 10 | 0.307 ± 0.028 | 0.241 ± 0.018 | 0.354 ± 0.042 | 0.380 ± 0.045 |
| *B. PCC with P on all cells* | | | | |
| Component 1 | 0.380 | −0.374 | **−0.612** | **0.620** |
| Component 2 | **0.388** | **0.410** | – | – |

#### NMFProfiler

| Near-group quantile | 13 m, rep 1 | 13 m, rep 2 | 8 m, rep 1 | 8 m, rep 2 |
|---|---|---|---|---|
| *A. Step 1, hidden folds (mean ± SE)* | | | | |
| 0.75 | **0.398 ± 0.030** | **0.218 ± 0.033** | **0.332 ± 0.032** | **0.370 ± 0.067** |
| 0.5 | 0.365 ± 0.034 | 0.243 ± 0.026 | 0.344 ± 0.066 | 0.406 ± 0.039 |
| 0.9 | 0.377 ± 0.019 | 0.197 ± 0.032 | 0.214 ± 0.023 | 0.303 ± 0.054 |
| *B. PCC with P on all cells* | | | | |
| Factor 1 (near) | **0.476** | **0.428** | **0.507** | **0.509** |
| Factor 2 (far) | −0.388 | −0.433 | −0.476 | −0.515 |
