#!/usr/bin/env python3
"""SuNSTAMP: AUC threshold sensitivity (13-month AD cross-replicate prediction).

Re-evaluates the saved cross-replicate AUC at several plaque-distance thresholds, with the top 20
source-derived genes fixed. No model is fitted: the saved SuNSTAMP gene weights are reused.

Step 1  reproduce the original AUC curves (threshold 30, k = 1..100) and stop if any value differs
        from the saved one by more than 1e-5;
Step 2  AUC at each threshold with k = 20 fixed  ->  results/threshold_sensitivity.csv / .png

Run from the SuNSTAMP repository root:   python auc_threshold_sensitivity/threshold_sensitivity.py
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import KDTree
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
THRESHOLDS = [10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 75, 100]
K_FIXED = 20
R_ORIGINAL = 30
TOL = 1e-5

# Same configuration as SuNSTAMP-AD/replicate_13_{1,2}/src/Predictive_Scoring.py (final source models)
DIRECTIONS = [
    # label,           source, target, rank, lambda
    ("13_1 -> 13_2", "1", "2", 10, 3e-05),
    ("13_2 -> 13_1", "2", "1", 14, 2.75e-05),
]


def find_dir(parent: Path, name: str) -> Path:
    """Case-insensitive lookup (older copies of the repository spell it H_matrices_13_2)."""
    for p in parent.iterdir():
        if p.name.lower() == name.lower():
            return p
    raise FileNotFoundError(parent / name)


def load_target(data_root: Path, rep: str):
    d = data_root / f"replicate_13_{rep}" / "data"
    expr = pd.read_csv(d / f"gene_exp_13_{rep}.csv")
    pos = pd.read_csv(d / f"supervision_13_{rep}.csv")  # Cell_Id, X-scaled, Y-scaled, ...
    plaques = pd.read_csv(d / f"plaque_13_{rep}.csv")  # m.cx, m.cy = plaque centroid
    cells = list(set(expr["Cell_Id"]) & set(pos["Cell_Id"]))
    expr = expr[expr["Cell_Id"].isin(cells)].set_index("Cell_Id")
    pos = pos[pos["Cell_Id"].isin(cells)].set_index("Cell_Id")
    return expr, pos, plaques


def load_gene_weights(source: str, rank: int, lam: float) -> pd.DataFrame:
    hdir = find_dir(REPO / f"SuNSTAMP-AD/replicate_13_{source}/result", f"H_Matrices_13_{source}")
    return pd.read_csv(hdir / f"output_H_matrix_first_row_rank_{rank}_{lam}_13_{source}.csv")


def score(weights: pd.DataFrame, expr: pd.DataFrame, pos: pd.DataFrame, k: int) -> pd.Series:
    """Weighted expression of the top-k source genes (as in Predictive_Scoring.py)."""
    top = weights.sort_values("Value", ascending=False).head(k).set_index("Gene")
    genes = [g for g in top.index if g in expr.columns]
    w = top.loc[genes, "Value"] / top.loc[genes, "Value"].sum()
    s = (expr[genes] * w).sum(axis=1)
    return s.reindex(pos.index)


def auc(near: np.ndarray, s) -> float:
    return float(roc_auc_score(near, s)) if 0 < near.sum() < len(near) else float("nan")


def main():
    ap = argparse.ArgumentParser(description="SuNSTAMP AUC threshold sensitivity")
    ap.add_argument("--data-root", type=Path, default=REPO / "SuNSTAMP-AD",
                    help="folder containing replicate_13_1/data and replicate_13_2/data (default: SuNSTAMP-AD)")
    args = ap.parse_args()
    out = HERE / "results"
    out.mkdir(exist_ok=True)

    rows, checks, curves = [], [], []
    for label, src, tgt, rank, lam in DIRECTIONS:
        expr, pos, plaques = load_target(args.data_root, tgt)
        weights = load_gene_weights(src, rank, lam)
        # distance of every target cell to the nearest plaque centroid (scaled image-coordinate units)
        dist, _ = KDTree(plaques[["m.cx", "m.cy"]].values).query(pos[["X-scaled", "Y-scaled"]].values)

        # Step 1: reproduce the saved original curve (threshold 30, k = 1..100)
        saved = pd.read_csv(REPO / f"SuNSTAMP-AD/replicate_13_{tgt}/result/AUC_scores_13_{tgt}.csv")
        near30 = dist <= R_ORIGINAL
        for k, a_saved in zip(saved["GeneCount"], saved["AUC"]):
            a = auc(near30, score(weights, expr, pos, int(k)))
            checks.append({"direction": label, "k": int(k), "AUC_saved": a_saved, "AUC_recomputed": round(a, 9),
                           "abs_diff": abs(a - a_saved), "pass": abs(a - a_saved) <= TOL})
        failed = [c for c in checks if c["direction"] == label and not c["pass"]]
        pd.DataFrame(checks).to_csv(out / "reproduction_check.csv", index=False)
        if failed or len(saved) != 100:
            sys.exit(f"STOP: original AUC curve not reproduced for {label} ({len(failed)} mismatches)")
        print(f"{label}: original curve reproduced (100/100 within {TOL})")

        # Step 2: fixed k = 20 at every threshold
        s20 = score(weights, expr, pos, K_FIXED)
        for t in THRESHOLDS:
            near = dist <= t
            a = auc(near, s20)
            rows.append({"direction": label, "source": f"13_{src}", "target": f"13_{tgt}",
                         "threshold_units": t, "n_genes": K_FIXED, "n_near": int(near.sum()),
                         "n_far": int((~near).sum()), "pct_near": round(100 * near.mean(), 2),
                         "AUC": round(a, 9) if a == a else None,
                         "note": "" if a == a else "undefined: no near cells"})
        curves.append(label)

    res = pd.DataFrame(rows)
    res.to_csv(out / "threshold_sensitivity.csv", index=False)
    print(res.to_string(index=False))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    style = {"13_1 -> 13_2": ("#1f4e79", "o"), "13_2 -> 13_1": ("#b03a2e", "s")}
    for label in curves:
        d = res[(res.direction == label) & res.AUC.notna()]
        c, m = style[label]
        ax.plot(d.threshold_units, d.AUC, marker=m, color=c, lw=1.8, ms=5,
                label=f"Replicate {label.replace('13_', '').replace('->', '→')}")
    ax.axvline(R_ORIGINAL, color="grey", ls="--", lw=1, label="Original threshold (30)")
    ax.axhline(0.5, color="black", ls=":", lw=0.8, label="Chance (AUC = 0.5)")
    ax.set_xlabel("Plaque-distance threshold (scaled-coordinate units)")
    ax.set_ylabel(f"Cross-replicate AUC (top {K_FIXED} source genes)")
    ax.set_ylim(0.45, 1.0)
    ax.set_xlim(5, 105)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(out / "threshold_sensitivity.png", dpi=300)


if __name__ == "__main__":
    main()
