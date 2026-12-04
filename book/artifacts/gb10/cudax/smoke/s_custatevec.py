# cuStateVec: 10-qubit state |0..0>, Hadamard on qubit 0 -> p(|0>) = p(|1>) = 0.5
import cupy as cp, numpy as np, cuquantum
from cuquantum.bindings import custatevec as cusv
n = 10; sv = cp.zeros(2**n, cp.complex64); sv[0] = 1
H = cp.asarray((np.array([[1, 1], [1, -1]]) / np.sqrt(2)).astype(np.complex64))
C32 = cuquantum.cudaDataType.CUDA_C_32F; h = cusv.create()
ws = cusv.apply_matrix_get_workspace_size(h, C32, n, H.data.ptr, C32, cusv.MatrixLayout.ROW, 0, 1, 0, cusv.ComputeType.COMPUTE_32F)
buf = cp.empty(max(ws, 1), cp.uint8)
cusv.apply_matrix(h, sv.data.ptr, C32, n, H.data.ptr, C32, cusv.MatrixLayout.ROW, 0, [0], 1, [], [], 0, cusv.ComputeType.COMPUTE_32F, buf.data.ptr, ws)
cusv.destroy(h); p = (cp.abs(sv[:2])**2).get()
print("cuStateVec", "PASS" if np.allclose(p, 0.5, atol=1e-5) else "FAIL", cusv.get_version(), "H on 10-qubit state, p =", p)
