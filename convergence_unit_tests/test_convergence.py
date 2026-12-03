"""pytest entry point (fast subset). The full 1,000-problem run is run_convergence_tests.py.

    python -m pytest convergence_unit_tests -q
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_convergence_tests as R  # noqa: E402
import sunstamp_loader as L  # noqa: E402
from objective import objective, p_tilde  # noqa: E402


@pytest.fixture(scope="module")
def src():
    return L.load()


@pytest.fixture(scope="module")
def args(tmp_path_factory):
    return argparse.Namespace(problems=100, iters=100, edge_cases=10, edge_iters=100, seed=20261202,
                              rtol=1e-12, atol=1e-12, outdir=tmp_path_factory.mktemp("out"))


def log(_msg=""):
    pass


def test_objective_penalizes_every_column():
    X = np.zeros((2, 2)); H = np.zeros((2, 2)); P = np.array([1.0, 2.0])
    W = np.array([[1.0, 3.0], [2.0, 4.0]])
    # lambda = 1: column 1 matches P (zero penalty); column 2 penalized by ||w_2||^2 = 25
    assert objective(X, W, H, P, 1.0) == pytest.approx(25.0)
    assert p_tilde(P, 3).tolist() == [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]


def test_source_identity_across_copies():
    assert R.test_source_identity(log)["passed"]


def test_driver_matches_original_fit(src):
    alt = L.load("SuNSTAMP-AD/replicate_13_1/src/nmf_final_2.py")
    assert R.test_driver_equivalence(src, alt, 20261202, log, n_cases=5, iters=20)["passed"]


def test_descent_random_problems(src, args):
    d = R.test_main_descent(src, args, log, None)
    assert d["half_step_checks"] == args.problems * args.iters * 2
    assert d["passed"], d["first_failures"]


def test_edge_cases(src, args):
    out = R.test_edge_cases(src, args, log, None)
    assert out["E1_all_zero_gene_columns"]["passed"]
    assert all(v["passed"] for v in out["E2_small_initialization"].values())
    assert all(v["passed"] for v in out["E3_lambda_extremes"].values())
    assert out["E4_shapes"]["passed"]
    assert out["E6_unchanged_objective"]["passed"]


def test_checker_detects_increases(src, args):
    assert R.test_negative_control(src, args, log)["passed"]
