# SuNSTAMP convergence unit tests

These tests check, on synthetic data, that the **original SuNSTAMP multiplicative updates** never increase the objective stated in the manuscript. They call the update functions in the repository's own scripts, not a re-implementation, and they need no biological data.

## 1. Purpose

Reviewer 1 (Section 1.7) asked for a unit check that each W- and H-update decreases exactly the stated objective. This package does that:

- It loads the update functions verbatim from the SuNSTAMP scripts.
- It applies them to 1,000 reproducible random problems.
- It evaluates the full objective before and after every individual W-update and H-update.
- It adds targeted edge cases, informational checks with invalid inputs, and a negative control that shows the checker detects an increase when one occurs.

## 2. Objective

$$
J(W,H)=\lVert X-WH\rVert_F^2+\lVert W-\lambda\tilde P\rVert_F^2,
\qquad \tilde P = P\,e_1^\top ,
$$

Here X ∈ ℝ^{n×m} holds cells/spots × genes, W ∈ ℝ^{n×k}, H ∈ ℝ^{k×m}, P ∈ ℝ^{n} is the supervision vector, and λ > 0.

Equivalently:

$$
J=\lVert X-WH\rVert_F^2+\lVert w_1-\lambda P\rVert_2^2+\sum_{j\ge 2}\lVert w_j\rVert_2^2 .
$$

The quadratic penalty acts on **every** column of W. The function `objective()` in `objective.py` implements J independently of the SuNSTAMP code.

J is **not** the stopping diagnostic printed and used by the implementation:

$$
E=\lVert X-WH\rVert_F^2+\lVert\lambda P-w_1\rVert_2^2
$$

E omits the penalty on columns 2…k and is not guaranteed to be monotone. `stopping_diagnostic()` is provided for reference only; the tests never use it.

Updates as implemented (W first, then H):

$$
W\leftarrow W\odot\frac{XH^\top+\lambda\tilde P}{WHH^\top+W},\qquad
H\leftarrow H\odot\frac{W^\top X}{W^\top W H}.
$$

## 3. Theoretical property and assumptions

The manuscript's supplementary proof gives the following monotone-descent result. It applies the Lee–Seung auxiliary-function argument row-wise to W, and uses the standard Lee–Seung argument for H.

**Assumptions**
- X ≥ 0 and P ≥ 0.
- W and H are initialized strictly positive.
- Arithmetic is exact.
- If a column of X is entirely zero, the corresponding column of H becomes zero after one H-update; afterwards that update is 0/0, and the entries are kept at zero.

**Result**
- J does not increase after any W-update with H fixed, nor after any H-update with W fixed.
- Because J ≥ 0, the sequence of objective values converges.

**What the proof does not establish**
- That the factor matrices W, H converge.
- That limit points are stationary (KKT) points.
- That a global minimum is reached.

## 4. Relationship to the original implementation

`sunstamp_loader.py` reads the original script with Python's `ast` module and extracts these definitions **verbatim**:

- `EPSILON`
- `safe_sparse_dot`, `squared_norm`, `norm`, `trace_dot`
- `_beta_loss_to_float`, `_beta_divergence`
- `frobenius_norm_first_column`
- `check_random_state`
- `_initialize_nmf`
- `_multiplicative_update_w`, `_multiplicative_update_h`
- `_fit_multiplicative_update`

It then compiles them under the original file name and line numbers.

**Why the scripts cannot be imported directly.** Importing either script runs the whole analysis: argument parsing, SLURM variables, and reading `../data/*.csv`. One of them also imports `numpy.product`, which was removed in NumPy 2.

**What the loader supplies instead.**
- The module names those functions use: `np`, `sqrt`, `sparse`, `linalg`, `numbers`, `time`.
- The two module-level globals they read at call time:
  - `LAMBDA`, set per test problem;
  - `global_mask_matrix`, all ones, as in the final fits.

**Guarantees.**
- **No SuNSTAMP file is modified.**
- **No update formula is rewritten.**

**Reference script:** `SuNSTAMP-AD/replicate_13_1/src/new_supervised_final_run.py`, the script that produces the final models.

| Definition | Lines (reference script) | Key statements |
|---|---|---|
| `EPSILON` | 20 | `np.finfo(np.float32).eps` |
| `_initialize_nmf` | 202–262 | `init="random"`: `avg = sqrt(X.mean()/k)`; W, H = \|avg · N(0,1)\| (l. 252–261) |
| `_multiplicative_update_w` | 266–342 | numerator X·Hᵀ; denominator W·HHᵀ; `denominator[denominator == 0] = EPSILON` (l. 304); λP placed in column 1 (l. 323–324); `numerator += delta_W_2`, `denominator += W` (l. 331–332); `W *= delta_W` (l. 340) |
| `_multiplicative_update_h` | 345–382 | numerator Wᵀ·X (l. 350); denominator Wᵀ·W·H; `denominator[denominator == 0] = EPSILON` (l. 360); `H *= delta_H` (l. 380) |
| `_fit_multiplicative_update` | 385–559 | `max_iter=200`, `tol=1e-3` (l. 391–392); loop updates W then H (l. 488 onward); stopping rule on E (l. 543) |

In `nmf_final_2.py`, the same definitions sit 4 lines earlier. For example, `_multiplicative_update_w` is at l. 262–338 and `_multiplicative_update_h` at l. 341–378.

**What the tests verify about this relationship**
- **T0:** the compared definitions are textually identical in all 20 copies of `nmf_final_2.py` and `new_supervised_final_run.py`: the AD and MI replicates and the cluster copies under `result/received_from_MAB/`.
- **T1:**
  - The half-step driver used by the tests reproduces the original `_fit_multiplicative_update` **bit for bit**, with `tol=0` so that all iterations run.
  - The functions loaded from `nmf_final_2.py` give bit-identical results to those from `new_supervised_final_run.py`.

The driver passes exactly the arguments the original fit routine passes: Frobenius loss (β = 2), γ = 1, no L1/L2 terms. The original update functions modify their array argument in place (E4), so the driver passes copies in order to keep the "before" state for comparison.

## 5. Installation

Python ≥ 3.9. The recorded run used Python 3.15.0, NumPy 2.5.5 and SciPy 1.18.1. Older versions meeting `requirements.txt` are expected to work but were not tested.

```bash
git clone https://github.com/f12-mou/SuNSTAMP.git
cd SuNSTAMP
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r convergence_unit_tests/requirements.txt
```

The folder `convergence_unit_tests/` must sit in the repository root, next to `SuNSTAMP-AD/` and `SuNSTAMP-MI/`. To run it from elsewhere, set `SUNSTAMP_ROOT` to the repository root.

## 6. Running

```bash
# full run: 1,000 problems x 200 iterations (about 6 s on a laptop); writes results/
python convergence_unit_tests/run_convergence_tests.py

# fast pytest subset (100 problems x 100 iterations plus edge cases)
python -m pytest convergence_unit_tests -q

# options
python convergence_unit_tests/run_convergence_tests.py --help
python convergence_unit_tests/run_convergence_tests.py --quick --outdir /tmp/sunstamp_quick
```

Both commands work from any working directory. The runner's exit status is 0 only if every valid-input test passes.

## 7. Tests

**Valid inputs** (all theorem assumptions hold). A check fails on any objective increase beyond tolerance, any negative entry, or any non-finite value.

| ID | Test | Size |
|---|---|---|
| T0 | Update code identical across all 20 script copies | 20 files |
| T1 | Test driver = original `_fit_multiplicative_update` (bit-identical); CV script = final-fit script | 20 problems × 50 iterations |
| T2 | **Main descent test.** Random n, m ∈ [3, 40], k ∈ [2, 8]. X: Gamma entries with random scale 10^U(−1,2), and 0–50 % of entries zeroed. P: Gamma, 0–30 % zeros. **λ = 10^U(−6,3)**, covering both grids in the paper (AD 10⁻⁶–10⁻², MI 10⁻²–10³). Original random initialization. J evaluated after every W- and every H-update | 1,000 problems × 200 iterations × 2 = **400,000 checks** |
| E1 | All-zero gene columns in X. Also checks that those H columns become exactly 0 and that the next denominator is 0, so the EPSILON safeguard is exercised | 30 × 200 × 2 |
| E2 | Very small positive initialization (original initialization × 10⁻³, 10⁻⁶, 10⁻¹⁰) | 3 × 30 × 200 × 2 |
| E3 | λ ∈ {10⁻⁸, 10⁻⁶, 10⁻², 10³, 10⁴}: the ends of both grids and one decade beyond | 5 × 30 × 200 × 2 |
| E4 | Shapes, dtype, finiteness for (n, m, k) including degenerate sizes such as 1×1, k = 1 and k > n | 7 shapes |
| E5 | Nonnegativity of W and H after every half-step | aggregated over all valid runs |
| E6 | Objective unchanged at exact fixed points. (a) k = 1, X = w hᵀ, λP = w. (b) k = 3 with zero unsupervised columns: J stays constant, and the H rows 2–3 go to zero through the 0/0 safeguard | 2 × 30 × 200 × 2 |
| T5 | **Negative control.** A deliberately wrong W-step (original × 1.5) must be flagged, which shows the checker can detect increases | 20 problems × 10 iterations |

**Invalid inputs** (assumptions deliberately violated). These are informational only. They do **not** count as failures, because the theorem makes no claim here.

| ID | Violation | What is recorded |
|---|---|---|
| I1 | P with a large negative entry | Number of cases with negative W after one update |
| I2 | X with negative entries | Cases with negative factors, and cases with an objective increase or non-finite values |
| I3 | One initial W entry exactly 0 | Whether it remains 0. Multiplicative updates cannot leave zero, which is why positive initialization is required |

## 8. Tolerances

A half-step is a **violation** if

```
J_after − J_before > atol + rtol · max(|J_before|, |J_after|),   rtol = atol = 1e-12
```

All computations are float64. Any strictly positive increase within the tolerance is counted separately (`positive_increases_within_tolerance`). Per category, the output also reports:
- the largest signed change of J (negative means every half-step decreased J);
- the number of half-steps with exactly unchanged J.

## 9. Output

The runner writes two files to `convergence_unit_tests/results/`, overwriting them on each run:

- **`test_output.txt`:** the console log, a summary table (category, cases, checks, violations), and the final verdict.
- **`summary.json`:**
  - environment: Python, NumPy, SciPy, platform;
  - settings: seed, tolerances, sizes;
  - SHA-256 of the reference scripts and their line ranges;
  - per-copy identity results;
  - for each category: case and check counts, violation counts, maximum increase (absolute and relative), largest signed change, and the first failures if any;
  - totals and runtime.
- **`results/violations/*.npz`:** written only if a violation occurs. Each file holds the synthetic example (X, P, λ, initial W and H, and the seeds) needed to reproduce it.

Every problem is generated from `numpy.random.default_rng([seed, test_id, index])`, so any single case can be regenerated independently. The original `_initialize_nmf` is seeded per problem. On the same software stack, re-running with the same seed reproduces every count and every number in `summary.json`; only the timestamp and runtime change. This was verified by two independent runs, one from a fresh clone. With a different NumPy or BLAS build, the generated problems are identical, but floating-point values such as the maximum change may differ in the last digits.

## 10. Interpreting the results

**If all valid-input checks pass,** the original updates did not increase the stated objective at any half-step on these synthetic problems, including the edge cases. This agrees with the descent proof.

**If any check fails,** the run reports which check, gives the first failures, and saves the reproducing example. A failure would indicate one of three things:
- a numerical effect beyond the tolerance;
- a mismatch between the code and the objective;
- a gap in the proof.

The invalid-input checks illustrate why the assumptions are needed:
- Negative P breaks nonnegativity.
- Negative X removes every guarantee.
- A zero initial entry is frozen at zero.

## 11. Limitations

- **The tests are numerical evidence, not a proof.** The guarantee is the mathematical proof in the manuscript's supplementary material.
- **They test monotone descent of J only.** They do not test, and the proof does not claim:
  - that W and H converge;
  - convergence to stationary points;
  - global optimality.

  Objective values converging does not imply the factors converge.
- **Synthetic matrices only.** The problems are small and dense-to-moderately sparse, with at most 40 × 40 entries. They are not the AD/MI data, and nothing here is a biological or manuscript result.
- **The stopping diagnostic E is not tested.** It can increase while J decreases.
- **Assumptions the tests cannot confirm.** The guarantee depends on X ≥ 0 and P ≥ 0 for the real data. These tests cannot confirm that.

## Files

| File | Role |
|---|---|
| `sunstamp_loader.py` | Loads the original functions verbatim from the SuNSTAMP scripts (no execution of the pipeline) |
| `objective.py` | Independent implementation of J (and of E, for reference) |
| `run_convergence_tests.py` | Full test runner; writes `results/` |
| `test_convergence.py` | pytest entry point (fast subset) |
| `requirements.txt` | Dependencies |
| `results/summary.json`, `results/test_output.txt` | Recorded outputs of the full run |
| `IMPLEMENTATION_REPORT.md` | How the package was built and verified |
