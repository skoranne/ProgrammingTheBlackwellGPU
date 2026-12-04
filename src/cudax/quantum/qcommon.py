# qcommon.py: circuits shared by the quantum experiments of the CUDA-X chapter,
# and a small state-vector simulator built directly on cuStateVec (the reference
# for the tensor-network, Pauli-propagation and CUDA-Q runs).
import os, time, json
import numpy as np
import cupy as cp
import cuquantum
from cuquantum.bindings import custatevec as cusv


def mem_available_bytes():
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) * 1024
    return 0


def ry(a):
    c, s = np.cos(a / 2), np.sin(a / 2)
    return np.array([[c, -s], [s, c]], dtype=np.complex128)


def rz(a):
    return np.array([[np.exp(-0.5j * a), 0], [0, np.exp(0.5j * a)]], dtype=np.complex128)


def rx(a):
    c, s = np.cos(a / 2), np.sin(a / 2)
    return np.array([[c, -1j * s], [-1j * s, c]], dtype=np.complex128)


X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)


def random_layers(n, depth, seed=1):
    """Brickwork circuit: every layer applies Ry(a) Rz(b) to every qubit, then CX on
    the pairs (i, i+1) with i = layer parity (mod 2).  Returns (angles, gates);
    gates are ('u', q, 2x2) or ('cx', control, target)."""
    rng = np.random.default_rng(seed)
    angles = rng.uniform(0, 2 * np.pi, size=2 * n * depth)
    gates, k = [], 0
    for l in range(depth):
        for i in range(n):
            # first ry, then rz (matrix product rz @ ry)
            gates.append(("u", i, rz(angles[k + 1]) @ ry(angles[k])))
            k += 2
        for i in range(l % 2, n - 1, 2):
            gates.append(("cx", i, i + 1))
    return angles, gates


class CuSV:
    """Minimal cuStateVec state-vector simulator (one handle, one workspace)."""

    def __init__(self, n, dtype=np.complex64):
        self.n = n
        self.dtype = np.dtype(dtype)
        self.cdt = cuquantum.cudaDataType.CUDA_C_32F if self.dtype == np.complex64 else cuquantum.cudaDataType.CUDA_C_64F
        self.ct = cusv.ComputeType.COMPUTE_32F if self.dtype == np.complex64 else cusv.ComputeType.COMPUTE_64F
        self.h = cusv.create()
        self.sv = cp.zeros(2 ** n, dtype=self.dtype)
        self.sv[0] = 1
        self.ws = cp.empty(1, cp.uint8)
        self.mats = {}

    def _dev(self, m):
        key = m.tobytes()
        if key not in self.mats:
            self.mats[key] = cp.asarray(m.astype(self.dtype))
        return self.mats[key]

    def apply(self, m, targets, controls=()):
        dm = self._dev(np.ascontiguousarray(m))
        ws = cusv.apply_matrix_get_workspace_size(self.h, self.cdt, self.n, dm.data.ptr, self.cdt,
                                                  cusv.MatrixLayout.ROW, 0, len(targets), len(controls), self.ct)
        if ws > self.ws.size:
            self.ws = cp.empty(ws, cp.uint8)
        cusv.apply_matrix(self.h, self.sv.data.ptr, self.cdt, self.n, dm.data.ptr, self.cdt,
                          cusv.MatrixLayout.ROW, 0, list(targets), len(targets), list(controls),
                          [1] * len(controls), len(controls), self.ct, self.ws.data.ptr, ws)

    def run(self, gates):
        for g in gates:
            if g[0] == "u":
                self.apply(g[2], [g[1]])
            elif g[0] == "cx":
                self.apply(X, [g[2]], [g[1]])
            elif g[0] == "cz":
                self.apply(Z, [g[2]], [g[1]])
            elif g[0] == "u2":   # ('u2', q0, q1, 4x4) with q0 the less significant bit
                self.apply(g[3], [g[1], g[2]])
        return self

    def expect_z(self, qubits):
        """<Z_q1 Z_q2 ...> from the probabilities (computed with CuPy)."""
        p = cp.abs(self.sv) ** 2
        idx = cp.arange(2 ** self.n, dtype=cp.int64)
        par = cp.zeros_like(idx)
        for q in qubits:
            par ^= (idx >> q) & 1
        return float(cp.sum(p * (1 - 2 * par)))

    def close(self):
        cusv.destroy(self.h)


def dump(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
