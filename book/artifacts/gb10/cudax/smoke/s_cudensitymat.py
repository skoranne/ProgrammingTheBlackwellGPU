# cuDensityMat via cuquantum.densitymat: evolve a 2-level density matrix rho' = -i[H, rho] with H = sigma_x, check trace preserved
import cupy as cp, numpy as np
from cuquantum.densitymat import WorkStream, DenseMixedState, tensor_product, DenseOperator, Operator, OperatorAction
ctx = WorkStream(); dims = (2,)
rho = DenseMixedState(ctx, dims, 1, "complex128"); rho.attach_storage(cp.asarray(np.array([[1, 0], [0, 0]], np.complex128).reshape(2, 2, 1), order="F"))
sx = DenseOperator(np.array([[0, 1], [1, 0]], np.complex128))
H = Operator(dims, [tensor_product((sx, (0,), (False,)), coeff=-1j)])
out = DenseMixedState(ctx, dims, 1, "complex128"); out.allocate_storage()
H.prepare_action(ctx, rho); H.compute_action(0.0, None, rho, out)
tr = complex(cp.trace(out.storage.reshape(2, 2, order="F")))
import cuquantum.bindings.cudensitymat as cd
print("cuDensityMat", "PASS" if abs(tr) < 1e-12 else "FAIL", cd.get_version(), "H*rho action, trace of -i[H,rho]-part =", tr)
