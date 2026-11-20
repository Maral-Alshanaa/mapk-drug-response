"""FWL identity: ridge on B0-residualised data (B0 unpenalised) equals the joint solve.
Synthetic data only. Tolerance 1e-8."""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "sim"))
import powersim as P  # noqa: E402


def test_fwl_matches_joint_ridge():
    rng = np.random.default_rng(5)
    n, p, d = 200, 50, 6
    D = np.column_stack([np.ones(n), rng.normal(size=(n, d - 1))])
    X = rng.normal(size=(n, p))
    y = rng.normal(size=n) + D[:, 1] + 0.5 * X[:, 0]
    Dte = np.column_stack([np.ones(30), rng.normal(size=(30, d - 1))])
    Xte = rng.normal(size=(30, p))
    lam = np.array([7.0])
    pred = P.ridge_fwl(D, X, y, Dte, Xte, lam)[:, 0]
    Z = np.column_stack([D, X])
    pen = np.diag(np.r_[np.zeros(d), np.full(p, lam[0])])
    b = np.linalg.solve(Z.T @ Z + pen, Z.T @ y)
    joint = np.column_stack([Dte, Xte]) @ b
    assert np.abs(pred - joint).max() < 1e-8


if __name__ == "__main__":
    test_fwl_matches_joint_ridge()
    print("ok")
