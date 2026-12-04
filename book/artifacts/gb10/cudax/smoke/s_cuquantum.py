import cuquantum, cupy as cp, numpy as np
from cuquantum import tensornet as tn
a = cp.random.rand(16, 32); b = cp.random.rand(32, 8); c = cp.random.rand(8, 4)
r = tn.contract('ij,jk,kl->il', a, b, c); ok = float(cp.abs(r - a @ b @ c).max()) < 1e-9
from cuquantum.bindings import custatevec, cutensornet, cudensitymat
print("cuTensorNet", "PASS" if ok else "FAIL", cutensornet.get_version(), "contract ij,jk,kl->il")
print("cuquantum-python", "PASS" if ok else "FAIL", cuquantum.__version__, "custatevec", custatevec.get_version(), "cudensitymat", cudensitymat.get_version())
