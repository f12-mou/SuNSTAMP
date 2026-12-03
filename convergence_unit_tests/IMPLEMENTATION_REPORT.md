# Implementation report: SuNSTAMP convergence unit tests (Reviewer 1, Section 1.7; tracker Task 4)

**Date:** 2026-12-02. **Basis:** `rough_plan_task_4_convergence_audit.md`, the mathematical audit of the convergence proof.

**Scope:** a new, self-contained folder `convergence_unit_tests/`. **No existing manuscript, code, data, figure, result or Excel file was modified.**

- The SuNSTAMP tree MD5 manifest was `0795e6f20f2af4954f82466cc89ed5e9` both before and after the work.
- `git status` in `SuNSTAMP/` is clean.
- Nothing in the manuscript LaTeX or the tracker changed.
- Running the tests in a fresh clone left every tracked file unchanged: `git status` showed only the untracked `convergence_unit_tests/`.

---

## 1. Files created

| File | Purpose |
|---|---|
| `README.md` | Purpose, objective, theorem and assumptions, relation to the original code, installation, usage, tests, tolerances, output, interpretation, limitations |
| `sunstamp_loader.py` | Extracts the original SuNSTAMP functions verbatim (via `ast`) from the scripts without executing the pipeline |
| `objective.py` | Independent implementation of J(W,H) = ‖X−WH‖²_F + ‖W−λP̃‖²_F. The stopping diagnostic E is included for reference and is not tested |
| `run_convergence_tests.py` | Full test runner (T0–T5, E1–E6, I1–I3); writes `results/` |
| `test_convergence.py` | pytest entry point (fast subset, 6 tests) |
| `requirements.txt` | numpy, scipy, pytest (optional) |
| `.gitignore` | Python caches and virtual environments |
| `results/summary.json` | Machine-readable results of the full run (22 kB) |
| `results/test_output.txt` | Console log and summary table of the full run (4 kB) |
| `IMPLEMENTATION_REPORT.md` | This report |

No synthetic matrices are stored. A `results/violations/` folder would be created only if a violation occurred, and none did.

## 2. Original code used

**Why the scripts cannot be imported directly.**
- Both `nmf_final_2.py` and `new_supervised_final_run.py` run the full pipeline at import: `argparse` with a required `--lambda`, SLURM environment variables, and `../data/*.csv`.
- `new_supervised_final_run.py` also imports `numpy.product`, which was removed in NumPy 2.

**How the loader handles this.**
- It parses the file and compiles only the needed top-level definitions, unchanged, under the original filename and line numbers.
- It binds the names those definitions use, exactly as the scripts' imports would: `np`, `sqrt`, `scipy.sparse`, `linalg`, `numbers`, `time`.
- It supplies at call time the two module globals the functions read: `LAMBDA` and `global_mask_matrix`, which is all ones as in the final fits.
- No formula was re-implemented.

**Reference:** `SuNSTAMP-AD/replicate_13_1/src/new_supervised_final_run.py` (SHA-256 `6d3353637f1a05d3…`).

| Function | Lines | Role |
|---|---|---|
| `EPSILON` | 20 | `np.finfo(np.float32).eps` safeguard value |
| `_initialize_nmf` | 202–262 | random initialization \|N(0,1)\|·√(mean X / k) (l. 252–261) |
| `_multiplicative_update_w` | 266–342 | W ← W ⊙ (XHᵀ + λP̃)/(WHHᵀ + W). Zero entries of WHHᵀ are set to EPSILON before W is added (l. 304); λP is placed in column 1 (l. 323–324); numerator and denominator are completed at l. 331–332; `W *= delta_W` at l. 340 |
| `_multiplicative_update_h` | 345–382 | H ← H ⊙ WᵀX/(WᵀWH); zero denominators set to EPSILON (l. 360); `H *= delta_H` at l. 380 |
| `_fit_multiplicative_update` | 385–559 | max_iter 200, tol 10⁻³ (l. 391–392); W-update then H-update per iteration (l. 488 onward); stopping rule on E (l. 543) |
| helpers | 33–198 | `safe_sparse_dot`, `squared_norm`, `norm`, `trace_dot`, `_beta_loss_to_float`, `_beta_divergence`, `frobenius_norm_first_column`, `check_random_state` |

In `nmf_final_2.py` every definition is 4 lines earlier: W-update at 262–338, H-update at 341–378, initialization at 198–258, fit at 381–555.

**Identity across copies (T0).** The 11 compared definitions are textually identical in all 20 copies. Whole-file hashes differ only because of pipeline code.

| Script | Copies |
|---|---|
| `new_supervised_final_run.py` | AD 8_1, 8_2, 13_1, 13_2; MI 3_1, 3_3, 7_2, 7_3 |
| `nmf_final_2.py` | the same 8 replicates, plus the 4 AD cluster copies in `result/received_from_MAB/` |

**Driver equivalence (T1).**
- The test driver calls `_multiplicative_update_w` and `_multiplicative_update_h` with exactly the arguments used inside the original `_fit_multiplicative_update` (β = 2, γ = 1, no L1/L2 terms).
- Over 50 iterations it reproduced `_fit_multiplicative_update(…, tol=0)` **bit for bit** in 20/20 problems.
- The CV script and the final-fit script gave bit-identical fits in 20/20 problems.
- **The tests therefore exercise the actual implemented updates.**

## 3. Methodology

**Objective.** J is computed independently in `objective.py`, in float64, before and after every individual W-update and H-update. It includes the penalty on all columns of W. The stopping diagnostic E is never used as the test quantity.

**Main test (T2): 1,000 problems.**
- Each problem is drawn from `numpy.random.default_rng([20261202, 2, i])`.
- **Sizes:** n, m ∈ [3, 40]; k ∈ [2, 8].
- **X:** Gamma entries with a random scale of 10^U(−1,2), and 0–50 % of entries set to zero. Nineteen problems contain all-zero gene columns.
- **P:** nonnegative Gamma entries, 0–30 % zeros.
- **λ:** 10^U(−6,3); observed range 1.01 × 10⁻⁶ to 9.96 × 10². This spans the AD grid (10⁻⁶–10⁻²) and the MI grid (10⁻²–10³).
- **Initialization:** the original `_initialize_nmf(init="random")`, with a per-problem seed.
- **Run length:** 200 iterations, i.e. 2 checks per iteration.

**Violation rule.** A half-step violates if J_after − J_before > 10⁻¹² + 10⁻¹² · max(|J_before|, |J_after|), or if any entry is negative or non-finite. Increases within tolerance, the largest signed change and exactly-unchanged steps are recorded separately.

**Edge cases on valid inputs.** E1 all-zero gene columns; E2 initialization scaled by 10⁻³, 10⁻⁶, 10⁻¹⁰; E3 λ ∈ {10⁻⁸, 10⁻⁶, 10⁻², 10³, 10⁴}; E4 shapes, dtypes and in-place semantics; E5 nonnegativity over all runs; E6 exact fixed points where J must remain unchanged. Each setting has 30 cases × 200 iterations, except E4.

**Invalid inputs (informational, not failures).** I1 negative P; I2 negative X; I3 a zero initial entry.

**Negative control (T5).** A deliberately wrong W-step (original × 1.5), checked by the same checker, must be flagged.

## 4. Results (actual output of the recorded run)

**Environment:** Python 3.15.0 · NumPy 2.5.5 · SciPy 1.18.1 · pytest 9.2.0 · macOS 26.6 arm64. **Seed:** 20261202. **Runtime:** 6.0 s.

| Category | Cases | Half-step checks | Violations | Largest signed change of J |
|---|---:|---:|---:|---|
| T2 main descent | 1,000 | **400,000** | **0** | −2.0 × 10⁻⁶ (every half-step strictly decreased J) |
| E1 all-zero gene columns | 30 | 12,000 | 0 | −8.1 × 10⁻⁶ |
| E2 init × 10⁻³ / 10⁻⁶ / 10⁻¹⁰ | 3 × 30 | 36,000 | 0 | −1.7 × 10⁻⁷ / −7.8 × 10⁻⁹ / 0 (one unchanged step) |
| E3 λ = 10⁻⁸ / 10⁻⁶ / 10⁻² / 10³ / 10⁴ | 5 × 30 | 60,000 | 0 | all < 0 (−2.6 × 10⁻⁵ … −1.8 × 10⁻¹⁰) |
| E6a exact fixed point (k = 1) | 30 | 12,000 | 0 | +1.4 × 10⁻²⁸ (rounding at J ≈ 0; relative 1.4 × 10⁻¹⁶) |
| E6b zero unsupervised columns (k = 3) | 30 | 12,000 | 0 | +2.5 × 10⁻²⁸ (relative 2.5 × 10⁻¹⁶) |
| **Total (valid inputs)** | | **532,000** | **0** | |

**Other valid-input checks**

| Check | Result |
|---|---|
| T2 maximum increase | 0 (no positive change at all) |
| T2 exactly unchanged steps | 0 |
| T2 negative entries / non-finite values | 0 / 0 |
| E1 | Zero-gene H columns were exactly 0 after one H-update, and the next denominator was 0 (EPSILON path) in 30/30 cases |
| E4 | 7/7 shapes correct, including 1×1, k = 1 and k > n. The original functions modify their input array in place, so the driver passes copies |
| E5 | 0 negative entries in 532,000 half-steps |
| E6 | max \|J_end − J_start\| = 2.3 × 10⁻²⁸ |
| T0 / T1 | 20/20 identical; 20/20 and 20/20 bit-identical |
| T5 | 168/200 wrong W-steps were flagged, so the checker detects increases |

**Invalid inputs (expected to fall outside the theorem)**

| Check | Result |
|---|---|
| I1 negative P | Negative W after one update in 28/30 cases |
| I2 negative X | Negative factors in 30/30 cases; objective increase or non-finite values in 18/30 |
| I3 zero initial entry | The entry stayed exactly 0 in 30/30 cases |

**pytest (fast subset):** 6 passed.

**Reproducibility.**
- Two independent full runs produced `summary.json` files identical apart from timestamp and runtime: one in the workspace, one from a fresh `git clone` of the SuNSTAMP repository with the package placed in its root. Both were run from an unrelated working directory.
- The `test_output.txt` files differed only in the displayed root folder name.

## 5. Execution commands

```bash
# environment used (isolated virtual environment; system Python untouched)
python3 -m venv .venv && .venv/bin/pip install -r convergence_unit_tests/requirements.txt

# full run (produces results/summary.json and results/test_output.txt)
.venv/bin/python convergence_unit_tests/run_convergence_tests.py

# pytest subset
.venv/bin/python -m pytest convergence_unit_tests -q

# fresh-clone verification
git clone <SuNSTAMP repo> clone && cp -r convergence_unit_tests clone/
cd /some/other/dir && python clone/convergence_unit_tests/run_convergence_tests.py
```

## 6. Failures and unresolved issues

- **Test failures:** none on valid inputs. The invalid-input outcomes are expected and are not failures.
- **Two development fixes** were made before the recorded run:
  - The relative-increase ratio now uses max(|J_before|, atol) as its denominator. Before, at exact fixed points where J ≈ 0, it printed meaningless values of about 10²⁷⁹.
  - The largest signed change and the count of unchanged steps were added, together with the T5 negative control.

  No test outcome changed.
- **Dependency versions:** only the versions above were tested. `requirements.txt` gives conservative minimum versions that were not themselves tested.
- **What the tests cannot cover:**
  - They cannot check the real data assumptions X ≥ 0 and P ≥ 0 (audit, major issue 2). The data are not in the repository.
  - They do not test convergence of W and H, stationarity or global optimality. The audit shows these do not hold in general.
- **Original-code observations (unchanged, documented only):**
  - `new_supervised_final_run.py` will not import on NumPy ≥ 2, because of the `numpy.product` import. The loader works around this without editing the file.
  - The update functions modify their input arrays in place.

## 7. GitHub upload

1. Copy the folder into the repository root, next to `SuNSTAMP-AD/` and `SuNSTAMP-MI/`:
   `cp -r convergence_unit_tests SuNSTAMP/`
2. Optionally re-run from the repository to confirm:
   `python convergence_unit_tests/run_convergence_tests.py`
3. Commit only the new folder:
   ```bash
   cd SuNSTAMP
   git checkout -b convergence-unit-tests
   git add convergence_unit_tests
   git commit -m "Add reproducible unit tests: SuNSTAMP updates do not increase the stated objective"
   git push -u origin convergence-unit-tests     # then open a PR, or push to main if preferred
   ```
4. Optionally add one line to the top-level `README.md` pointing to `convergence_unit_tests/README.md`. This edits an existing file, so do it only if you want it.

Nothing has been committed or pushed. The package currently lives in the workspace at `Bioinfo-Advances/convergence_unit_tests/`, outside the SuNSTAMP repository.

## 8. Reviewer rebuttal text (R1, Section 1.7)

> We thank the reviewer for this suggestion. The objective is
> J(W,H) = ‖X − WH‖²_F + ‖W − λP̃‖²_F, with P̃ = P e₁ᵀ,
> i.e. reconstruction error plus a unit-weight quadratic penalty on all columns of W, with the first column guided toward λP. We have revised the manuscript so that this objective, its gradients and the multiplicative updates (3)–(4) agree exactly with the executable implementation. In particular, the denominator of the W-update contains the full W, which corresponds to the penalty on every column.
>
> The supplementary proof applies the Lee–Seung auxiliary-function argument row-wise to W, and the standard Lee–Seung argument to H. It shows that, for nonnegative X and P and a strictly positive initialization, each W-update and each H-update does not increase J. Since J ≥ 0, the objective values converge. As stated in the revised manuscript, this result concerns the objective values only; it does not establish convergence of the factor matrices to a stationary point, or global optimality.
>
> As the reviewer suggested, we also added reproducible unit tests to the public repository (`convergence_unit_tests/`). They load the original SuNSTAMP update functions directly from the analysis scripts. These functions are identical across all AD and MI scripts, and the tests verify that the loaded functions reproduce the original fitting routine bit for bit. The tests evaluate the full stated objective before and after every individual W- and H-update. On 1,000 randomly generated nonnegative problems (λ from 10⁻⁶ to 10³, 200 iterations each), none of the 400,000 updates increased the objective, and nonnegativity was preserved throughout. Additional edge cases (all-zero gene columns, very small initial values, λ from 10⁻⁸ to 10⁴, and exact fixed points) likewise showed no increase, giving 532,000 checks in total. A negative control confirmed that the test detects increases when they occur. These synthetic tests complement the proof and are not presented as results in the manuscript.

*(Shorter alternative for the last paragraph:)*

> As suggested, we added reproducible unit tests to the repository (`convergence_unit_tests/`). They call the original update functions and evaluate the full objective after each update. Across 1,000 random nonnegative problems × 200 iterations (400,000 updates; λ = 10⁻⁶ to 10³), and in additional edge cases, the objective never increased.
