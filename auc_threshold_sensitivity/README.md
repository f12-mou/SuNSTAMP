# SuNSTAMP: AUC Threshold Sensitivity

## 1. Purpose

In the manuscript, genes learned from one 13-month AD replicate predict which cells lie near amyloid plaques in the other replicate, with a cell counted as "near" if it lies within 30 units of a plaque. This folder checks how much the result depends on that 30-unit threshold.

## 2. Method

**Scores and labels**
- Each target cell is scored with the **top 20 source-derived genes**, using the gene weights saved from the source replicate's SuNSTAMP model. No model is refitted, and the target replicate is never used to rank genes.
- A cell is "near" if the Euclidean distance to the nearest plaque **centroid** is at or below the threshold. Distances are in the dataset's **scaled image-coordinate units**.
- The cross-replicate AUC is computed at 12 thresholds from 10 to 100 units, in both directions.

**Verification before the sweep**
- The script first reproduces the original threshold-30 AUC curves (1–100 genes) and stops unless all 200 values match the saved results within 10⁻⁵.

## 3. Main results (AUC, top 20 genes)

| Threshold (units) | 10 | 15 | 20 | 25 | **30** | 35 | 40 | 45 | 50 | 60 | 75 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Replicate 1 → 2 | n/a* | 0.980 | 0.986 | 0.985 | **0.977** | 0.979 | 0.965 | 0.933 | 0.921 | 0.886 | 0.794 | 0.701 |
| Replicate 2 → 1 | 0.929 | 0.951 | 0.958 | 0.920 | **0.926** | 0.914 | 0.891 | 0.871 | 0.859 | 0.808 | 0.746 | 0.668 |

\*Undefined: no cell lies within 10 units of a plaque centroid.

At the original threshold, the near class is small: 49 cells (replicate 2) and 107 cells (replicate 1). Cell counts for every threshold are in `results/threshold_sensitivity.csv`.

## 4. Interpretation

**Where the AUC holds up**
- Both AUCs exceed 0.90 from 15 to 35 units, 0.85 through 50 units, and 0.80 through 60 units.
- A threshold of 20 gave a higher AUC than 30 in both directions.

**Where it declines**
- AUC falls as the neighbourhood widens beyond about 40 units, reaching 0.67–0.70 at 100 units. The transferred gene signature therefore marks cells in the immediate plaque vicinity rather than a broad zone.

**Status of this analysis**
- These are retrospective sensitivity analyses, not a pre-specified threshold-selection experiment.
- The originally reported AUCs (0.978 and 0.927) are maxima over the number of genes. With 20 genes fixed, the values at 30 units are 0.977 and 0.926.

## 5. How to run

1. Place this folder in the SuNSTAMP repository root.
2. Add the replicate data from Google Drive, as described in the main README. Only these files are needed:
   ```
   SuNSTAMP-AD/replicate_13_1/data/{gene_exp_13_1.csv, supervision_13_1.csv, plaque_13_1.csv}
   SuNSTAMP-AD/replicate_13_2/data/{gene_exp_13_2.csv, supervision_13_2.csv, plaque_13_2.csv}
   ```
3. From the repository root, run:
   ```bash
   pip install -r auc_threshold_sensitivity/requirements.txt
   python auc_threshold_sensitivity/threshold_sensitivity.py
   ```
   If the data are stored elsewhere, add `--data-root PATH`, pointing to a folder that contains `replicate_13_1/data` and `replicate_13_2/data`. The script reads the saved gene weights and AUC curves from `SuNSTAMP-AD/replicate_13_*/result/`. The data files are not part of this folder; do not commit them.

## 6. Files

- `threshold_sensitivity.py`: reproduction check, threshold sweep, figure
- `results/threshold_sensitivity.csv`: AUC, near and far counts, and % near per threshold and direction
- `results/threshold_sensitivity.png`: AUC versus threshold
- `results/reproduction_check.csv`: original threshold-30 AUCs recomputed versus saved (200 rows)
- `requirements.txt`
