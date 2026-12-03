#!/usr/bin/env python3
"""Reproducible unit tests: the ORIGINAL SuNSTAMP multiplicative updates never increase
the stated objective  J(W,H) = ||X - WH||_F^2 + ||W - lambda * P_tilde||_F^2.

Usage (from any working directory):
    python convergence_unit_tests/run_convergence_tests.py            # full run (1,000 problems x 200 iterations)
    python convergence_unit_tests/run_convergence_tests.py --quick    # small smoke test
Results are written to convergence_unit_tests/results/ (summary.json, test_output.txt).
Exit status is 0 only if every test on VALID inputs passes.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import sunstamp_loader as L  # noqa: E402
from objective import objective  # noqa: E402

COMPARED_DEFS = [
    "EPSILON", "safe_sparse_dot", "squared_norm", "_beta_loss_to_float", "_beta_divergence",
    "frobenius_norm_first_column", "check_random_state", "_initialize_nmf",
    "_multiplicative_update_w", "_multiplicative_update_h", "_fit_multiplicative_update",
]


class Logger:
    def __init__(self):
        self.lines = []

    def __call__(self, msg=""):
        print(msg, flush=True)
        self.lines.append(str(msg))


# ----------------------------------------------------------------------------------------------
# Thin drivers around the ORIGINAL functions. They pass exactly the arguments that the original
# `_fit_multiplicative_update` passes (beta_loss=2, gamma=1, no L1/L2 terms). The original
# functions update their array arguments in place, so copies are passed to keep the "before"
# state available for the objective comparison.
# ----------------------------------------------------------------------------------------------
def step_w(src, X, W, H, P, lam):
    src.set_lambda(lam)
    beta = src._beta_loss_to_float("frobenius")
    W_new, _, _, _ = src._multiplicative_update_w(
        X, W.copy(), H, target_values=P, beta_loss=beta, l1_reg_W=0, l2_reg_W=0, gamma=1.0,
        H_sum=None, HHt=None, XHt=None, update_H=True,
    )
    return W_new


def step_h(src, X, W, H):
    beta = src._beta_loss_to_float("frobenius")
    return src._multiplicative_update_h(X, W, H.copy(), beta_loss=beta, l1_reg_H=0, l2_reg_H=0, gamma=1.0)


def init_factors(src, X, k, seed):
    """ORIGINAL initialization: _initialize_nmf(X, k, init='random') (|N(0,1)| * sqrt(mean(X)/k))."""
    return src._initialize_nmf(X, n_components=k, init="random", random_state=int(seed))


class Tracker:
    """Accumulates half-step checks for one test category."""

    def __init__(self, name, rtol, atol):
        self.name, self.rtol, self.atol = name, rtol, atol
        self.cases = 0
        self.checks = 0
        self.violations = 0
        self.nonneg_violations = 0
        self.nonfinite = 0
        self.max_increase_abs = 0.0  # largest J_after - J_before observed (<= 0 means never increased)
        self.max_increase_rel = 0.0
        self.within_tol_increases = 0  # strictly positive but within tolerance (floating-point noise)
        self.max_signed_change = -np.inf  # largest J_after - J_before (negative = every step decreased J)
        self.exact_zero_changes = 0  # half-steps with J_after == J_before exactly
        self.first_failures = []

    def check(self, j_before, j_after, *arrays, where=None):
        self.checks += 1
        inc = j_after - j_before
        rel = inc / max(abs(j_before), self.atol)  # atol floor avoids meaningless ratios when J ~ 0
        self.max_increase_abs = max(self.max_increase_abs, inc)
        self.max_signed_change = max(self.max_signed_change, inc)
        self.exact_zero_changes += int(inc == 0)
        self.max_increase_rel = max(self.max_increase_rel, rel)
        allowed = self.atol + self.rtol * max(abs(j_before), abs(j_after))
        ok = True
        if not np.isfinite(j_after) or any(not np.all(np.isfinite(a)) for a in arrays):
            self.nonfinite += 1
            ok = False
        if any(np.any(a < 0) for a in arrays):
            self.nonneg_violations += 1
            ok = False
        if inc > allowed:
            self.violations += 1
            ok = False
        elif inc > 0:
            self.within_tol_increases += 1
        if not ok and len(self.first_failures) < 10:
            self.first_failures.append({"where": where, "J_before": j_before, "J_after": j_after, "increase": inc})
        return ok

    @property
    def passed(self):
        return self.violations == 0 and self.nonneg_violations == 0 and self.nonfinite == 0

    def as_dict(self):
        return {
            "cases": self.cases, "half_step_checks": self.checks, "objective_increase_violations": self.violations,
            "nonnegativity_violations": self.nonneg_violations, "nonfinite_values": self.nonfinite,
            "max_objective_increase_abs": self.max_increase_abs, "max_objective_increase_rel": self.max_increase_rel,
            "positive_increases_within_tolerance": self.within_tol_increases,
            "max_signed_change": self.max_signed_change, "half_steps_with_exactly_unchanged_J": self.exact_zero_changes,
            "passed": self.passed,
            "first_failures": self.first_failures,
        }


def run_descent(src, tracker, X, P, lam, W, H, iters, tag, save_dir=None, meta=None):
    """Alternate the original W- and H-updates; check J before/after every half-step."""
    W0, H0 = W.copy(), H.copy()
    J = objective(X, W, H, P, lam)
    ok_all = True
    for t in range(1, iters + 1):
        W = step_w(src, X, W, H, P, lam)
        J_w = objective(X, W, H, P, lam)
        ok_all &= tracker.check(J, J_w, W, where=f"{tag} iter {t} after W-update")
        H = step_h(src, X, W, H)
        J_h = objective(X, W, H, P, lam)
        ok_all &= tracker.check(J_w, J_h, H, where=f"{tag} iter {t} after H-update")
        J = J_h
    if not ok_all and save_dir is not None:
        save_dir.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(save_dir / f"{tag.replace(' ', '_')}.npz", X=X, P=P, lam=lam, W0=W0, H0=H0,
                            **{k: np.asarray(v) for k, v in (meta or {}).items()})
    return W, H, ok_all


# ----------------------------------------------------------------------------------------------
# Synthetic problems
# ----------------------------------------------------------------------------------------------
def make_problem(rng, n_range=(3, 40), m_range=(3, 40), k_range=(2, 8), lam_log10=(-6.0, 3.0)):
    n = int(rng.integers(n_range[0], n_range[1] + 1))
    m = int(rng.integers(m_range[0], m_range[1] + 1))
    k = int(rng.integers(k_range[0], k_range[1] + 1))
    while True:
        x_scale = 10 ** rng.uniform(-1, 2)
        X = rng.gamma(shape=rng.uniform(0.3, 2.0), scale=1.0, size=(n, m)) * x_scale
        X[rng.random((n, m)) < rng.uniform(0.0, 0.5)] = 0.0  # sparsity, as in expression data
        if X.mean() > 0:
            break
    p_scale = 10 ** rng.uniform(-1, 2)
    P = rng.gamma(shape=rng.uniform(0.3, 2.0), scale=1.0, size=n) * p_scale
    P[rng.random(n) < rng.uniform(0.0, 0.3)] = 0.0
    lam = float(10 ** rng.uniform(*lam_log10))
    init_seed = int(rng.integers(0, 2**31 - 1))
    return X, P, lam, k, init_seed


# ----------------------------------------------------------------------------------------------
# Tests
# ----------------------------------------------------------------------------------------------
def test_source_identity(log):
    """T0: the compared definitions are textually identical in every copy of the scripts."""
    root = L.find_sunstamp_root()
    ref = L.load()
    copies = L.all_copies(root)
    rows, differing = [], []
    for rel in copies:
        s = L.load(rel, root)
        same = all(s.segments[d] == ref.segments[d] for d in COMPARED_DEFS)
        rows.append({"file": rel, "sha256": s.sha256, "identical_update_code": same,
                     "lines_multiplicative_update_w": s.line_ranges["_multiplicative_update_w"],
                     "lines_multiplicative_update_h": s.line_ranges["_multiplicative_update_h"],
                     "lines_initialize_nmf": s.line_ranges["_initialize_nmf"],
                     "lines_fit_multiplicative_update": s.line_ranges["_fit_multiplicative_update"]})
        if not same:
            differing.append(rel)
    log(f"[T0] source identity: {len(copies)} script copies found; "
        f"{len(copies) - len(differing)} identical to the reference in all {len(COMPARED_DEFS)} compared definitions")
    for d in differing:
        log(f"     DIFFERS: {d}")
    return {"reference": ref.relpath, "reference_sha256": ref.sha256,
            "reference_line_ranges": {k: list(v) for k, v in ref.line_ranges.items()},
            "compared_definitions": COMPARED_DEFS, "copies": rows, "n_copies": len(copies),
            "n_differing": len(differing), "passed": len(differing) == 0 and len(copies) > 0}


def test_driver_equivalence(src, alt, seed, log, n_cases=20, iters=50):
    """T1: (a) our half-step driver reproduces the original _fit_multiplicative_update bit-for-bit
    (tol=0 disables early stopping); (b) functions loaded from the CV script (nmf_final_2.py) give
    bit-identical results to those from the final-fit script."""
    rng = np.random.default_rng([seed, 1])
    ok_a = ok_b = 0
    for i in range(n_cases):
        X, P, lam, k, s = make_problem(rng)
        W0, H0 = init_factors(src, X, k, s)
        W, H = W0.copy(), H0.copy()
        for _ in range(iters):
            W = step_w(src, X, W, H, P, lam)
            H = step_h(src, X, W, H)
        src.set_lambda(lam)
        src.set_mask(X.shape)
        Wf, Hf, n_iter = src._fit_multiplicative_update(X, W0.copy(), H0.copy(), target_values=P, max_iter=iters, tol=0)
        ok_a += int(np.array_equal(W, Wf) and np.array_equal(H, Hf) and n_iter == iters)
        alt.set_lambda(lam)
        alt.set_mask(X.shape)
        Wa, Ha, _ = alt._fit_multiplicative_update(X, W0.copy(), H0.copy(), target_values=P, max_iter=iters, tol=0)
        ok_b += int(np.array_equal(Wf, Wa) and np.array_equal(Hf, Ha))
    log(f"[T1] driver equivalence: {ok_a}/{n_cases} bit-identical to original _fit_multiplicative_update "
        f"({iters} iterations, tol=0); {ok_b}/{n_cases} bit-identical between {src.relpath} and {alt.relpath}")
    return {"cases": n_cases, "iterations": iters, "driver_matches_original_fit": ok_a,
            "final_run_vs_cv_script_identical": ok_b, "passed": ok_a == n_cases and ok_b == n_cases}


def test_main_descent(src, args, log, save_dir):
    """T2: 1,000 random valid problems x 200 iterations; J checked after every W- and H-update."""
    tr = Tracker("main_descent", args.rtol, args.atol)
    zero_col_problems = 0
    lam_min, lam_max = np.inf, 0.0
    for i in range(args.problems):
        rng = np.random.default_rng([args.seed, 2, i])
        X, P, lam, k, s = make_problem(rng)
        zero_col_problems += int(np.any(X.sum(axis=0) == 0))
        lam_min, lam_max = min(lam_min, lam), max(lam_max, lam)
        W, H = init_factors(src, X, k, s)
        tr.cases += 1
        run_descent(src, tr, X, P, lam, W, H, args.iters, f"main problem {i}", save_dir,
                    meta={"problem_index": i, "seed": args.seed, "init_seed": s})
    log(f"[T2] main descent: {tr.cases} problems x {args.iters} iterations x 2 = {tr.checks} half-step checks; "
        f"objective increases beyond tolerance: {tr.violations}; negative entries: {tr.nonneg_violations}; "
        f"non-finite: {tr.nonfinite}; max J increase observed: {tr.max_increase_abs:.3e} (relative {tr.max_increase_rel:.3e})")
    log(f"     largest signed change of J over all half-steps: {tr.max_signed_change:.3e} "
        f"(negative = every half-step decreased J); half-steps with exactly unchanged J: {tr.exact_zero_changes}")
    d = tr.as_dict()
    d.update({"iterations": args.iters, "lambda_observed_range": [lam_min, lam_max],
              "problems_with_all_zero_gene_column": zero_col_problems})
    return d


def test_edge_cases(src, args, log, save_dir):
    """T3: targeted VALID-input edge cases (all assumptions of the theorem hold)."""
    out = {}
    iters = args.edge_iters

    # E1 all-zero gene columns in X
    tr = Tracker("E1", args.rtol, args.atol)
    zero_ok = 0
    for i in range(args.edge_cases):
        rng = np.random.default_rng([args.seed, 31, i])
        X, P, lam, k, s = make_problem(rng)
        zc = rng.choice(X.shape[1], size=int(rng.integers(1, min(3, X.shape[1] - 1) + 1)), replace=False)
        X[:, zc] = 0.0
        W, H = init_factors(src, X, k, s)
        tr.cases += 1
        W1 = step_w(src, X, W, H, P, lam)
        H1 = step_h(src, X, W1, H)
        den = W1.T @ W1 @ H1  # denominator of the NEXT H-update: 0 for the zero columns (0/0 case)
        zero_ok += int(np.all(H1[:, zc] == 0) and np.all(den[:, zc] == 0))
        run_descent(src, tr, X, P, lam, W, H, iters, f"E1 case {i}", save_dir)
    out["E1_all_zero_gene_columns"] = {**tr.as_dict(), "zero_columns_become_exactly_zero_and_next_denominator_zero": zero_ok}
    log(f"[E1] all-zero gene columns: {tr.cases} cases, {tr.checks} checks, violations {tr.violations}, "
        f"negative {tr.nonneg_violations}, non-finite {tr.nonfinite}; H columns exactly 0 after one H-update "
        f"(next denominator 0 -> EPSILON safeguard) in {zero_ok}/{tr.cases}")

    # E2 very small positive initialization
    res = {}
    for scale in (1e-3, 1e-6, 1e-10):
        tr = Tracker(f"E2_{scale}", args.rtol, args.atol)
        for i in range(args.edge_cases):
            rng = np.random.default_rng([args.seed, 32, i])
            X, P, lam, k, s = make_problem(rng)
            W, H = init_factors(src, X, k, s)
            tr.cases += 1
            run_descent(src, tr, X, P, lam, W * scale, H * scale, iters, f"E2 scale {scale:g} case {i}", save_dir)
        res[f"{scale:g}"] = tr.as_dict()
        log(f"[E2] init scaled by {scale:g}: {tr.cases} cases, {tr.checks} checks, violations {tr.violations}, "
            f"negative {tr.nonneg_violations}, non-finite {tr.nonfinite}")
    out["E2_small_initialization"] = res

    # E3 lambda at and beyond the ends of the grids used in the paper (AD 1e-6..1e-2; MI 1e-2..1e3)
    res = {}
    for lam_fixed in (1e-8, 1e-6, 1e-2, 1e3, 1e4):
        tr = Tracker(f"E3_{lam_fixed}", args.rtol, args.atol)
        for i in range(args.edge_cases):
            rng = np.random.default_rng([args.seed, 33, i])
            X, P, _, k, s = make_problem(rng)
            W, H = init_factors(src, X, k, s)
            tr.cases += 1
            run_descent(src, tr, X, P, lam_fixed, W, H, iters, f"E3 lambda {lam_fixed:g} case {i}", save_dir)
        res[f"{lam_fixed:g}"] = tr.as_dict()
        log(f"[E3] lambda = {lam_fixed:g}: {tr.cases} cases, {tr.checks} checks, violations {tr.violations}, "
            f"negative {tr.nonneg_violations}, non-finite {tr.nonfinite}")
    out["E3_lambda_extremes"] = res

    # E4 shapes, dtypes, in-place semantics
    shapes = [(1, 1, 1), (1, 5, 1), (5, 1, 1), (2, 3, 4), (10, 7, 3), (25, 40, 8), (40, 3, 6)]
    shape_ok = 0
    inplace_w = inplace_h = 0
    for i, (n, m, k) in enumerate(shapes):
        rng = np.random.default_rng([args.seed, 34, i])
        X = rng.gamma(1.0, 1.0, size=(n, m)) + 0.01
        P = rng.gamma(1.0, 1.0, size=n)
        W, H = init_factors(src, X, k, int(rng.integers(0, 2**31 - 1)))
        src.set_lambda(0.5)
        Wc = W.copy()
        Wr, *_ = src._multiplicative_update_w(X, Wc, H, target_values=P, beta_loss=2, l1_reg_W=0, l2_reg_W=0, gamma=1.0)
        inplace_w += int(Wr is Wc)
        Hc = H.copy()
        Hr = src._multiplicative_update_h(X, Wr, Hc, beta_loss=2, l1_reg_H=0, l2_reg_H=0, gamma=1.0)
        inplace_h += int(Hr is Hc)
        shape_ok += int(Wr.shape == (n, k) and Hr.shape == (k, m) and Wr.dtype == np.float64
                        and Hr.dtype == np.float64 and np.all(np.isfinite(Wr)) and np.all(np.isfinite(Hr)))
    out["E4_shapes"] = {"shapes_tested_n_m_k": shapes, "shape_dtype_finite_ok": shape_ok,
                        "w_update_returns_input_array_modified_in_place": inplace_w,
                        "h_update_returns_input_array_modified_in_place": inplace_h,
                        "passed": shape_ok == len(shapes)}
    log(f"[E4] shapes {shapes}: shape/dtype/finite correct in {shape_ok}/{len(shapes)}; original updates modify "
        f"their input in place (W: {inplace_w}/{len(shapes)}, H: {inplace_h}/{len(shapes)}) -- drivers pass copies")

    # E6 cases in which the objective is unchanged (exact fixed points)
    tr_a = Tracker("E6a", args.rtol, args.atol)
    tr_b = Tracker("E6b", args.rtol, args.atol)
    max_abs_change = 0.0
    for i in range(args.edge_cases):
        rng = np.random.default_rng([args.seed, 36, i])
        n, m = int(rng.integers(3, 30)), int(rng.integers(3, 30))
        lam = float(10 ** rng.uniform(-3, 2))
        w = rng.uniform(0.5, 2.0, size=n)
        h = rng.uniform(0.5, 2.0, size=m)
        X = np.outer(w, h)
        P = w / lam  # then lambda * P = w and X = w h^T: an exact fixed point of both updates with J = 0
        # (a) k = 1
        W, H = w[:, None].copy(), h[None, :].copy()
        tr_a.cases += 1
        J0 = objective(X, W, H, P, lam)
        Wf, Hf, _ = run_descent(src, tr_a, X, P, lam, W, H, iters, f"E6a case {i}", save_dir)
        max_abs_change = max(max_abs_change, abs(objective(X, Wf, Hf, P, lam) - J0))
        # (b) k = 3 with zero unsupervised columns and arbitrary positive H rows 2..3:
        #     W is unchanged, H rows 2..3 become 0 via the EPSILON safeguard (0/0), J is unchanged.
        W = np.zeros((n, 3)); W[:, 0] = w
        H = np.vstack([h, rng.uniform(0.1, 3.0, size=(2, m))])
        tr_b.cases += 1
        J0 = objective(X, W, H, P, lam)
        Wf, Hf, _ = run_descent(src, tr_b, X, P, lam, W, H, iters, f"E6b case {i}", save_dir)
        max_abs_change = max(max_abs_change, abs(objective(X, Wf, Hf, P, lam) - J0))
    out["E6_unchanged_objective"] = {"k1_exact_fixed_point": tr_a.as_dict(),
                                     "k3_zero_unsupervised_columns": tr_b.as_dict(),
                                     "max_abs_change_of_J_over_run": max_abs_change,
                                     "passed": tr_a.passed and tr_b.passed and max_abs_change <= args.atol * 10}
    log(f"[E6] unchanged objective at exact fixed points: {tr_a.cases} (k=1) + {tr_b.cases} (k=3, zero unsupervised "
        f"columns) cases; violations {tr_a.violations + tr_b.violations}; max |J_end - J_start| = {max_abs_change:.3e}")

    # E5 nonnegativity: aggregated over every valid-input check above and in T2
    return out


def test_invalid_inputs(src, args, log):
    """T4: deliberately INVALID inputs (theorem assumptions violated). Informational; not failures."""
    out = {}
    n_cases = args.edge_cases
    neg_w = 0
    for i in range(n_cases):  # I1 negative supervision entries
        rng = np.random.default_rng([args.seed, 41, i])
        X, P, lam, k, s = make_problem(rng, lam_log10=(-1, 2))
        P = P.copy()
        P[int(rng.integers(0, len(P)))] = -50.0 * (P.max() + 1.0)
        W, H = init_factors(src, X, k, s)
        W1 = step_w(src, X, W, H, P, lam)
        neg_w += int(np.any(W1 < 0))
    out["I1_negative_P"] = {"cases": n_cases, "cases_with_negative_W_after_one_update": neg_w}
    log(f"[I1] negative P (assumption P>=0 violated): negative W after one update in {neg_w}/{n_cases} cases "
        f"(expected: nonnegativity is not guaranteed)")

    neg_any = inc_any = 0
    for i in range(n_cases):  # I2 negative X entries
        rng = np.random.default_rng([args.seed, 42, i])
        X, P, lam, k, s = make_problem(rng)
        W, H = init_factors(src, X, k, s)
        X = X - 0.75 * X.max() * rng.random(X.shape)
        tr = Tracker("I2", np.inf, np.inf)
        J = objective(X, W, H, P, lam)
        neg = inc = False
        for _ in range(20):
            W = step_w(src, X, W, H, P, lam); Jw = objective(X, W, H, P, lam)
            H = step_h(src, X, W, H); Jh = objective(X, W, H, P, lam)
            neg |= bool(np.any(W < 0) or np.any(H < 0))
            inc |= bool(Jw > J * (1 + 1e-9) or Jh > Jw * (1 + 1e-9) or not np.isfinite(Jh))
            J = Jh
        neg_any += int(neg); inc_any += int(inc)
    out["I2_negative_X"] = {"cases": n_cases, "cases_with_negative_factor_entries": neg_any,
                            "cases_with_objective_increase_or_nonfinite": inc_any}
    log(f"[I2] negative X (assumption X>=0 violated): negative factors in {neg_any}/{n_cases}, "
        f"objective increase or non-finite in {inc_any}/{n_cases} (no guarantee applies)")

    locked = 0
    for i in range(n_cases):  # I3 zero entry in the initialization (positive-initialization assumption violated)
        rng = np.random.default_rng([args.seed, 43, i])
        X, P, lam, k, s = make_problem(rng)
        W, H = init_factors(src, X, k, s)
        W[0, 1] = 0.0
        for _ in range(50):
            W = step_w(src, X, W, H, P, lam); H = step_h(src, X, W, H)
        locked += int(W[0, 1] == 0.0)
    out["I3_zero_initial_entry"] = {"cases": n_cases, "entry_still_exactly_zero_after_50_iterations": locked}
    log(f"[I3] zero initial entry (positive-initialization assumption violated): entry stays 0 in {locked}/{n_cases} "
        f"(multiplicative updates cannot leave zero)")
    return out


def test_negative_control(src, args, log):
    """T5: sensitivity control. The same checker applied to a DELIBERATELY WRONG W-step
    (original update followed by multiplying W by 1.5) must report violations; otherwise the
    checker would be unable to detect an increase. Uses the first 20 problems of T2."""
    tr = Tracker("negative_control", args.rtol, args.atol)
    for i in range(20):
        rng = np.random.default_rng([args.seed, 2, i])
        X, P, lam, k, s = make_problem(rng)
        W, H = init_factors(src, X, k, s)
        tr.cases += 1
        J = objective(X, W, H, P, lam)
        for _ in range(10):
            W = step_w(src, X, W, H, P, lam) * 1.5
            Jw = objective(X, W, H, P, lam)
            tr.check(J, Jw, W)
            H = step_h(src, X, W, H)
            J = objective(X, W, H, P, lam)
    detected = tr.violations > 0
    log(f"[T5] negative control (wrong W-step = original x 1.5): {tr.violations}/{tr.checks} W-steps flagged as "
        f"objective increases -> checker {'DETECTS' if detected else 'DOES NOT DETECT'} increases")
    return {"cases": tr.cases, "checks": tr.checks, "flagged": tr.violations, "passed": detected}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--problems", type=int, default=1000)
    ap.add_argument("--iters", type=int, default=200)
    ap.add_argument("--edge-cases", type=int, default=30)
    ap.add_argument("--edge-iters", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261202)
    ap.add_argument("--rtol", type=float, default=1e-12)
    ap.add_argument("--atol", type=float, default=1e-12)
    ap.add_argument("--outdir", type=Path, default=HERE / "results")
    ap.add_argument("--quick", action="store_true", help="50 problems x 50 iterations; 5 edge cases")
    args = ap.parse_args()
    if args.quick:
        args.problems, args.iters, args.edge_cases, args.edge_iters = 50, 50, 5, 50

    args.outdir.mkdir(parents=True, exist_ok=True)
    save_dir = args.outdir / "violations"
    log = Logger()
    t0 = time.perf_counter()
    started = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")

    log("SuNSTAMP convergence unit tests")
    log(f"started (UTC): {started}")
    log(f"python {platform.python_version()} | numpy {np.__version__} | scipy {scipy.__version__} | {platform.platform()}")
    log(f"seed {args.seed} | problems {args.problems} | iterations {args.iters} | rtol {args.rtol:g} | atol {args.atol:g}")
    root = L.find_sunstamp_root()
    src = L.load(L.REFERENCE_SCRIPT, root)
    alt = L.load("SuNSTAMP-AD/replicate_13_1/src/nmf_final_2.py", root)
    log(f"SuNSTAMP root: {root.name}/ (resolved from {'SUNSTAMP_ROOT' if 'SUNSTAMP_ROOT' in __import__('os').environ else 'repository layout'})")
    log(f"reference implementation: {src.relpath} (sha256 {src.sha256[:16]}...)")
    for name in ("_initialize_nmf", "_multiplicative_update_w", "_multiplicative_update_h", "_fit_multiplicative_update"):
        a, b = src.line_ranges[name]
        log(f"  {name}: lines {a}-{b}")
    log()

    summary = {"started_utc": started,
               "environment": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                               "platform": platform.platform()},
               "settings": {"seed": args.seed, "problems": args.problems, "iterations": args.iters,
                            "edge_cases_per_setting": args.edge_cases, "edge_iterations": args.edge_iters,
                            "rtol": args.rtol, "atol": args.atol,
                            "violation_rule": "J_after - J_before > atol + rtol * max(|J_before|, |J_after|)",
                            "quick": args.quick},
               "objective": "J(W,H) = ||X - WH||_F^2 + ||W - lambda * P e1^T||_F^2",
               "implementation": {"reference_script": src.relpath, "reference_sha256": src.sha256,
                                  "cv_script": alt.relpath, "cv_sha256": alt.sha256,
                                  "line_ranges": {k: list(v) for k, v in src.line_ranges.items()}}}

    summary["T0_source_identity"] = test_source_identity(log)
    summary["T1_driver_equivalence"] = test_driver_equivalence(src, alt, args.seed, log)
    summary["T2_main_descent"] = test_main_descent(src, args, log, save_dir)
    summary["T3_edge_cases_valid"] = test_edge_cases(src, args, log, save_dir)
    summary["T4_invalid_inputs_informational"] = test_invalid_inputs(src, args, log)
    summary["T5_negative_control"] = test_negative_control(src, args, log)

    # E5 nonnegativity: aggregate over all valid descent runs
    trackers = [summary["T2_main_descent"], summary["T3_edge_cases_valid"]["E1_all_zero_gene_columns"],
                *summary["T3_edge_cases_valid"]["E2_small_initialization"].values(),
                *summary["T3_edge_cases_valid"]["E3_lambda_extremes"].values(),
                summary["T3_edge_cases_valid"]["E6_unchanged_objective"]["k1_exact_fixed_point"],
                summary["T3_edge_cases_valid"]["E6_unchanged_objective"]["k3_zero_unsupervised_columns"]]
    total_checks = sum(t["half_step_checks"] for t in trackers)
    total_viol = sum(t["objective_increase_violations"] for t in trackers)
    total_neg = sum(t["nonnegativity_violations"] for t in trackers)
    total_nf = sum(t["nonfinite_values"] for t in trackers)
    summary["T3_edge_cases_valid"]["E5_nonnegativity_all_valid_runs"] = {
        "half_step_checks": total_checks, "negative_entry_events": total_neg, "passed": total_neg == 0}
    log(f"[E5] nonnegativity over all valid-input runs: {total_neg} negative-entry events in {total_checks} half-step checks")

    t3 = summary["T3_edge_cases_valid"]
    valid_pass = all([summary["T0_source_identity"]["passed"], summary["T1_driver_equivalence"]["passed"],
                      summary["T5_negative_control"]["passed"],
                      summary["T2_main_descent"]["passed"], t3["E1_all_zero_gene_columns"]["passed"],
                      all(v["passed"] for v in t3["E2_small_initialization"].values()),
                      all(v["passed"] for v in t3["E3_lambda_extremes"].values()),
                      t3["E4_shapes"]["passed"], t3["E5_nonnegativity_all_valid_runs"]["passed"],
                      t3["E6_unchanged_objective"]["passed"]])
    runtime = time.perf_counter() - t0
    summary["totals_valid_inputs"] = {"half_step_checks": total_checks, "objective_increase_violations": total_viol,
                                      "nonnegativity_violations": total_neg, "nonfinite_values": total_nf}
    summary["runtime_seconds"] = round(runtime, 2)
    summary["all_valid_input_tests_passed"] = valid_pass

    log()
    log("Summary table (valid inputs)")
    log(f"{'category':38s} {'cases':>7s} {'checks':>9s} {'violations':>10s}")
    def row(name, d):
        log(f"{name:38s} {d['cases']:7d} {d['half_step_checks']:9d} "
            f"{d['objective_increase_violations'] + d['nonnegativity_violations'] + d['nonfinite_values']:10d}")
    row("T2 main descent", summary["T2_main_descent"])
    row("E1 all-zero gene columns", t3["E1_all_zero_gene_columns"])
    for s, d in t3["E2_small_initialization"].items():
        row(f"E2 init x {s}", d)
    for s, d in t3["E3_lambda_extremes"].items():
        row(f"E3 lambda = {s}", d)
    row("E6a exact fixed point (k=1)", t3["E6_unchanged_objective"]["k1_exact_fixed_point"])
    row("E6b zero unsupervised columns (k=3)", t3["E6_unchanged_objective"]["k3_zero_unsupervised_columns"])
    log(f"{'TOTAL':38s} {'':7s} {total_checks:9d} {total_viol + total_neg + total_nf:10d}")
    log()
    log(f"runtime: {runtime:.1f} s")
    log(f"RESULT: {'ALL VALID-INPUT TESTS PASSED' if valid_pass else 'FAILURES PRESENT (see summary.json)'}")

    (args.outdir / "summary.json").write_text(json.dumps(summary, indent=2, default=float) + "\n")
    (args.outdir / "test_output.txt").write_text("\n".join(log.lines) + "\n")
    return 0 if valid_pass else 1


if __name__ == "__main__":
    sys.exit(main())
