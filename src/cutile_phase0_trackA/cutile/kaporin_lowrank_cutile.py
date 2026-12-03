"""Track A CuTile kernels for Kaporin block low-rank approximation.

Primary fusion target:
  Y = A @ Omega - U_prev @ (V_prev^T @ Omega)

The residual E = A - U_prev @ V_prev^T is never materialized in global memory.
This is the same class of win CuTile shows in FlashAttention: fuse multiple
tile operations so intermediates stay on-chip.

API is written for CUDA 13.1+ cuda.tile; adjust decorator/launch names to the
installed package version as needed.
"""
from __future__ import annotations

from dataclasses import dataclass

try:
    import cuda.tile as ct
except Exception:  # noqa: BLE001
    ct = None

try:
    import torch
except Exception:  # noqa: BLE001
    torch = None


@dataclass(frozen=True)
class LowRankHints:
    block_m: int = 64
    block_r: int = 64
    block_k: int = 32
    num_cta_in_cga: int = 1
    occupancy: int = 2


HINTS_BY_TARGET = {
    "sm_100": LowRankHints(128, 64, 64, num_cta_in_cga=2, occupancy=1),
    "sm_120": LowRankHints(64, 64, 32, num_cta_in_cga=1, occupancy=2),
    "sm_121": LowRankHints(64, 64, 32, num_cta_in_cga=1, occupancy=2),
}


def _require():
    if ct is None or torch is None:
        raise RuntimeError("cuda.tile and torch required on target GPU machine")


if ct is not None:

    @ct.kernel
    def fused_residual_sketch_kernel(
        A, Omega, U_prev, C_prev, Y,
        M: ct.int32, N: ct.int32, R: ct.int32, Rprev: ct.int32,
        BLOCK_M: ct.constexpr, BLOCK_R: ct.constexpr, BLOCK_K: ct.constexpr, HAS_PREV: ct.constexpr,
    ):
        """Compute Y[M,R] = A[M,N]@Omega[N,R] - U_prev[M,Rprev]@C_prev[Rprev,R].

        C_prev = V_prev^T @ Omega is precomputed (small, r_prev x r) and passed in
        so the inner loop only streams A and Omega tiles and stays on the TMA/MMA path.
        """
        pid_m = ct.program_id(0)
        pid_r = ct.program_id(1)
        m0 = pid_m * BLOCK_M
        r0 = pid_r * BLOCK_R

        acc = ct.zeros((BLOCK_M, BLOCK_R), dtype=ct.float32)
        # Main fused pass: stream A tiles and Omega tiles; no residual materialized.
        for k0 in ct.range(0, N, BLOCK_K):
            a_tile = ct.load(A, (m0, k0), shape=(BLOCK_M, BLOCK_K))      # [BM,BK]
            o_tile = ct.load(Omega, (k0, r0), shape=(BLOCK_K, BLOCK_R))  # [BK,BR]
            acc = ct.mma(a_tile, o_tile, acc)

        if HAS_PREV:
            # Subtract low-rank correction: U_prev[m0:m0+BM,:] @ C_prev[:,r0:r0+BR]
            # Rprev is typically small (<=rank). For large Rprev this should be tiled.
            for p0 in ct.range(0, Rprev, BLOCK_K):
                u_tile = ct.load(U_prev, (m0, p0), shape=(BLOCK_M, BLOCK_K))
                c_tile = ct.load(C_prev, (p0, r0), shape=(BLOCK_K, BLOCK_R))
                acc = ct.mma(u_tile, ct.neg(c_tile), acc) if hasattr(ct, "neg") else acc - ct.mma(u_tile, c_tile, ct.zeros((BLOCK_M, BLOCK_R), dtype=ct.float32))

        ct.store(Y, (m0, r0), ct.cast(acc, Y.dtype))

    @ct.kernel
    def fused_projection_kernel(
        Q, A, U_prev, V_prev, B,
        R: ct.int32, M: ct.int32, N: ct.int32, Rprev: ct.int32,
        BLOCK_R: ct.constexpr, BLOCK_N: ct.constexpr, BLOCK_K: ct.constexpr, HAS_PREV: ct.constexpr,
    ):
        """Compute B[R,N] = Q^T[R,M]@A[M,N] - (Q^T@U_prev)[R,Rprev]@V_prev^T[Rprev,N]."""
        pid_r = ct.program_id(0)
        pid_n = ct.program_id(1)
        r0 = pid_r * BLOCK_R
        n0 = pid_n * BLOCK_N
        acc = ct.zeros((BLOCK_R, BLOCK_N), dtype=ct.float32)
        for k0 in ct.range(0, M, BLOCK_K):
            q_tile = ct.load(Q, (k0, r0), shape=(BLOCK_K, BLOCK_R))   # [BK,BR]
            a_tile = ct.load(A, (k0, n0), shape=(BLOCK_K, BLOCK_N))   # [BK,BN]
            # acc += q_tile^T @ a_tile
            acc = ct.mma(ct.transpose(q_tile), a_tile, acc)
        if HAS_PREV:
            # Correction term: (Q^T U_prev) is small R x Rprev; precompute on host or in separate kernel.
            # Here we compute on-the-fly for clarity; production should precompute QU = Q^T U_prev.
            # B -= QU @ V_prev^T
            for p0 in ct.range(0, Rprev, BLOCK_K):
                qu_tile = ct.zeros((BLOCK_R, BLOCK_K), dtype=ct.float32)
                for k0 in ct.range(0, M, BLOCK_K):
                    q_tile = ct.load(Q, (k0, r0), shape=(BLOCK_K, BLOCK_R))
                    u_tile = ct.load(U_prev, (k0, p0), shape=(BLOCK_K, BLOCK_K))
                    qu_tile = ct.mma(ct.transpose(q_tile), u_tile, qu_tile)
                v_tile = ct.load(V_prev, (n0, p0), shape=(BLOCK_N, BLOCK_K))  # V_prev^T tile access pattern
                acc = acc - ct.mma(qu_tile, ct.transpose(v_tile), ct.zeros((BLOCK_R, BLOCK_N), dtype=ct.float32))
        ct.store(B, (r0, n0), ct.cast(acc, B.dtype))


def _hints_for(device) -> LowRankHints:
    cc = torch.cuda.get_device_capability(device)
    return HINTS_BY_TARGET.get(f"sm_{cc[0]}{cc[1]}", LowRankHints())


def fused_residual_sketch(A, U_prev, V_prev, Omega, hints: LowRankHints | None = None):
    """Host wrapper: Y = A@Omega - U_prev@(V_prev^T@Omega), no residual materialized."""
    _require()
    m, n = A.shape
    n2, r = Omega.shape
    assert n == n2
    y = torch.empty((m, r), device=A.device, dtype=A.dtype)
    hints = hints or _hints_for(A.device)
    has_prev = U_prev is not None and V_prev is not None and U_prev.numel() > 0
    if has_prev:
        C_prev = V_prev.transpose(0, 1).contiguous() @ Omega  # small [r_prev, r]
        rprev = C_prev.shape[0]
    else:
        C_prev = torch.empty((1, r), device=A.device, dtype=A.dtype)
        rprev = 0
    grid = (ct.cdiv(m, hints.block_m), ct.cdiv(r, hints.block_r))
    fused_residual_sketch_kernel[grid](
        A, Omega, U_prev if has_prev else A, C_prev, y,
        m, n, r, rprev,
        hints.block_m, hints.block_r, hints.block_k, has_prev,
    )
    return y


def fused_projection(Q, A, U_prev, V_prev, hints: LowRankHints | None = None):
    """Host wrapper: B = Q^T@A - (Q^T@U_prev)@V_prev^T."""
    _require()
    m, r = Q.shape
    m2, n = A.shape
    assert m == m2
    b = torch.empty((r, n), device=A.device, dtype=A.dtype)
    hints = hints or _hints_for(A.device)
    has_prev = U_prev is not None and V_prev is not None and U_prev.numel() > 0
    rprev = U_prev.shape[1] if has_prev else 0
    grid = (ct.cdiv(r, hints.block_r), ct.cdiv(n, hints.block_m))
    fused_projection_kernel[grid](
        Q, A, U_prev if has_prev else Q, V_prev if has_prev else Q, b,
        r, m, n, rprev,
        hints.block_r, hints.block_m, hints.block_k, has_prev,
    )
    return b
