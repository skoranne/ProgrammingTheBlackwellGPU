"""Correctness metrics for GEMM and low-rank approximation."""
from __future__ import annotations

import numpy as np


def max_abs_rel_err(x: np.ndarray, ref: np.ndarray) -> tuple[float, float]:
    x = np.asarray(x)
    ref = np.asarray(ref)
    diff = np.abs(x - ref)
    max_abs = float(diff.max()) if diff.size else 0.0
    denom = np.maximum(np.abs(ref), 1e-12)
    max_rel = float((diff / denom).max()) if diff.size else 0.0
    return max_abs, max_rel


def frobenius_rel_error(a: np.ndarray, u: np.ndarray, v: np.ndarray) -> float:
    # ||A - U V^T||_F / ||A||_F
    a = np.asarray(a)
    approx = np.asarray(u) @ np.asarray(v).T
    denom = np.linalg.norm(a)
    if denom == 0:
        return float(np.linalg.norm(a - approx))
    return float(np.linalg.norm(a - approx) / denom)


def orthogonality_error(q: np.ndarray) -> float:
    q = np.asarray(q)
    r = q.shape[1]
    g = q.T @ q
    return float(np.linalg.norm(g - np.eye(r, dtype=g.dtype)))


def residual_norm(a: np.ndarray, u: np.ndarray, v: np.ndarray) -> float:
    a = np.asarray(a)
    return float(np.linalg.norm(a - np.asarray(u) @ np.asarray(v).T))
