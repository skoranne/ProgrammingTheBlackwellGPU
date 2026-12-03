"""Reference Kaporin-style block low-rank approximation.

This is a correctness/reference implementation. CuTile kernels should match
these outputs within dtype-appropriate tolerances.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class LowRankResult:
    U: np.ndarray
    V: np.ndarray
    Q: np.ndarray
    B: np.ndarray
    iters: int


def _chol_qr2(y: np.ndarray, jitter: float = 1e-6) -> np.ndarray:
    """Cholesky-QR2 orthonormalization with robust fallback to QR."""
    y = np.asarray(y, dtype=np.float64)  # stable internal orthogonalization
    for _ in range(2):
        g = y.T @ y
        # Adaptive jitter for numerical stability.
        eye = np.eye(g.shape[0], dtype=g.dtype)
        jitter_i = jitter * max(1.0, float(np.trace(g)) / max(1, g.shape[0]))
        ok = False
        for _try in range(8):
            try:
                r = np.linalg.cholesky(g + jitter_i * eye)
                y = np.linalg.solve(r, y.T).T
                ok = True
                break
            except np.linalg.LinAlgError:
                jitter_i *= 10.0
        if not ok:
            q, _ = np.linalg.qr(y, mode="reduced")
            y = q
    norms = np.linalg.norm(y, axis=0, keepdims=True)
    norms = np.where(norms == 0, 1.0, norms)
    return (y / norms).astype(np.float64)



def fused_residual_sketch(A: np.ndarray, U_prev: np.ndarray | None, V_prev: np.ndarray | None, Omega: np.ndarray) -> np.ndarray:
    """Computes Y = (A - U_prev V_prev^T) Omega without materializing residual."""
    Y = A @ Omega
    if U_prev is not None and V_prev is not None and U_prev.size and V_prev.size:
        # Y -= U_prev (V_prev^T Omega)
        C = V_prev.T @ Omega
        Y = Y - U_prev @ C
    return Y


def fused_projection(A: np.ndarray, Q: np.ndarray, U_prev: np.ndarray | None, V_prev: np.ndarray | None) -> np.ndarray:
    """Computes B = Q^T (A - U_prev V_prev^T) without materializing residual."""
    B = Q.T @ A
    if U_prev is not None and V_prev is not None and U_prev.size and V_prev.size:
        # B -= (Q^T U_prev) V_prev^T
        B = B - (Q.T @ U_prev) @ V_prev.T
    return B


def kaporin_block_lowrank(
    A: np.ndarray,
    rank: int,
    block_rank: int = 64,
    oversample: int = 8,
    seed: int = 0,
    power_steps: int = 0,
) -> LowRankResult:
    """Block low-rank approximation using fused residual sketch/projection.

    Returns U,V with A ~= U @ V.T. Q is the orthonormal basis.
    """
    rng = np.random.default_rng(seed)
    A = np.asarray(A)
    m, n = A.shape
    r = min(rank, m, n)
    br = max(1, min(block_rank, r))
    U_blocks: list[np.ndarray] = []
    V_blocks: list[np.ndarray] = []
    Q_blocks: list[np.ndarray] = []
    done = 0
    iters = 0
    while done < r:
        iters += 1
        cur = min(br, r - done)
        p = min(cur + oversample, max(1, n))
        Omega = rng.standard_normal((n, p)).astype(np.float64)
        Q_prev = np.concatenate(Q_blocks, axis=1) if Q_blocks else None
        U_prev = np.concatenate(U_blocks, axis=1) if U_blocks else None
        V_prev = np.concatenate(V_blocks, axis=1) if V_blocks else None

        Y = fused_residual_sketch(A, U_prev, V_prev, Omega)
        if Q_prev is not None:
            Y = Y - Q_prev @ (Q_prev.T @ Y)
        Q = _chol_qr2(Y)
        for _ in range(power_steps):
            # Power/subspace step on residual, keeping basis orthogonal to Q_prev.
            Z = fused_projection(A, Q, U_prev, V_prev)   # Q^T (A - U_prev V_prev^T)
            Y = fused_residual_sketch(A, U_prev, V_prev, Z.T)
            if Q_prev is not None:
                Y = Y - Q_prev @ (Q_prev.T @ Y)
            Q = _chol_qr2(Y)

        Q = Q[:, :min(cur, Q.shape[1])]
        # Re-orthogonalize against previous basis for numerical safety.
        if Q_prev is not None and Q.size:
            Q = Q - Q_prev @ (Q_prev.T @ Q)
            Q = _chol_qr2(Q)[:, : min(cur, Q.shape[1])]
        B = fused_projection(A, Q, U_prev, V_prev)  # cur x n
        U_blocks.append(Q)
        V_blocks.append(B.T)
        Q_blocks.append(Q)
        done += Q.shape[1]
        if Q.shape[1] == 0:
            break

    U = np.concatenate(U_blocks, axis=1)
    V = np.concatenate(V_blocks, axis=1)
    Qall = np.concatenate(Q_blocks, axis=1)
    # Final projection for reporting; U,V already represent A ~= U@V.T
    B = fused_projection(A, Qall, None, None)
    return LowRankResult(U=U, V=V, Q=Qall, B=B, iters=iters)
