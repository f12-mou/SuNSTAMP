"""The SuNSTAMP objective, written independently of the original code.

    J(W, H) = ||X - W H||_F^2 + ||W - lambda * P_tilde||_F^2,   P_tilde = P e_1^T

Equivalently  ||X - WH||_F^2 + ||w_1 - lambda P||_2^2 + sum_{j>=2} ||w_j||_2^2,
i.e. the quadratic penalty acts on EVERY column of W (manuscript Eq. (1) / (S1)).

This is NOT the implementation's stopping diagnostic
    E(W, H) = ||X - W H||_F^2 + ||lambda P - w_1||_2^2,
which omits the penalty on columns 2..k. E is provided only for reference and is not tested.
"""
import numpy as np


def p_tilde(P, k):
    """n x k matrix with P in its first column and zeros elsewhere."""
    P = np.asarray(P, dtype=float).reshape(-1)
    Pt = np.zeros((P.shape[0], k))
    Pt[:, 0] = P
    return Pt


def objective(X, W, H, P, lam):
    """Exact SuNSTAMP objective J (float64)."""
    R = X - W @ H
    D = W - lam * p_tilde(P, W.shape[1])
    return float(np.sum(R * R) + np.sum(D * D))


def stopping_diagnostic(X, W, H, P, lam):
    """Implementation's stopping diagnostic E (reference only; NOT the objective)."""
    R = X - W @ H
    d = lam * np.asarray(P, dtype=float).reshape(-1) - W[:, 0]
    return float(np.sum(R * R) + np.sum(d * d))
