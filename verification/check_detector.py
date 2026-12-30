"""Numerical channel-extension checks for one detector cell. Requires NumPy."""
import json

import numpy as np

I = np.eye(2)
Z = np.diag([1.0, -1.0])
NODES, WEIGHTS = np.polynomial.legendre.leggauss(48)
C = -np.expm1(-4.0) / (8 * np.e)


def cell(h, d):
    """d is the blind prefix. The first live hit, if any, ends detection."""
    live = h - d
    x = live * (NODES + 1) / 2
    weights = np.r_[np.exp(-live), WEIGHTS * live * np.exp(-x) / 2]
    blind = np.r_[d, h - x]
    q = -np.expm1(-2 * blind) / 2
    p = 1 - q
    A = weights @ (p * q)
    assert A >= C * h**2

    # One pair of hidden Kraus indices within each visible outcome.
    kick = np.broadcast_to(Z, (len(weights), 2, 2)).copy()
    kick[0] = I
    K = np.stack((np.sqrt(weights * p)[:, None, None] * kick,
                  np.sqrt(weights * q)[:, None, None] * (kick @ Z)), axis=1)
    V = K.reshape(-1, 2)
    assert np.linalg.norm(V.T @ V - I) < 1e-12

    def tangent(f):
        return 1j * (f[:, None, None, None] * K[:, ::-1] - h * K @ Z / 2).reshape(-1, 2)

    D = tangent(h * np.sqrt(p * q) / (4 * A))
    drift = np.linalg.norm(V.T @ D, 2) / h
    alpha = np.linalg.norm(D.conj().T @ D, 2)
    assert drift < 1e-12
    assert abs(alpha - (h**2 / (16 * A) - h**2 / 4)) < 1e-12
    assert alpha <= 1 / (16 * C)

    # Negative control: pretending the detector was blind for the full cell.
    wrong = np.full_like(p, h / (2 * np.sqrt(-np.expm1(-4 * h))))
    bad = np.linalg.norm(V.T @ tangent(wrong), 2) / h
    if d == 0:
        assert bad > 0.1
    return drift, alpha, bad


def main():
    cases = [(h, h * r) for h in (1e-6, 0.01, 0.125, 0.5, 1.0)
             for r in (0, 0.25, 0.75, 1)]
    results = [cell(h, d) for h, d in cases]
    print(json.dumps({
        "cells": len(cases),
        "max_drift_over_h": max(v[0] for v in results),
        "max_squared_tangent_norm": max(v[1] for v in results),
        "min_wrong_drift_over_h_live_start": min(v[2] for v in results[::4]),
    }, indent=2))


if __name__ == "__main__":
    main()
