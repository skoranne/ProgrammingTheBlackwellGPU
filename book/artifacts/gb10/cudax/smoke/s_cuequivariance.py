# cuEquivariance (JAX frontend + CUDA ops): channelwise tensor product x (32x0e+32x1o) (x) Y_l(r) on 1024 edges;
# naive JAX reference vs the CUDA "uniform_1d" segmented-polynomial kernel from cuequivariance-ops-jax-cu13
import os; os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
import jax, jax.numpy as jnp, cuequivariance as cue, cuequivariance_jax as cuex
irr = cue.Irreps("O3", "32x0e + 32x1o"); sh = cue.Irreps("O3", "0e + 1o")
e = cue.descriptors.channelwise_tensor_product(irr, sh, irr).squeeze_modes().flatten_coefficient_modes()
w = jax.random.normal(jax.random.key(0), (e.inputs[0].dim,))
x = cuex.RepArray(irr, jax.random.normal(jax.random.key(1), (1024, irr.dim)), cue.ir_mul)
y = cuex.RepArray(sh, jax.random.normal(jax.random.key(2), (1024, sh.dim)), cue.ir_mul)
ref = cuex.equivariant_polynomial(e, [w, x, y], method="naive").array
res = {}
for m in ("uniform_1d",):
    try: res[m] = float(jnp.abs(cuex.equivariant_polynomial(e, [w, x, y], method=m).array - ref).max())
    except Exception as ex: res[m] = type(ex).__name__ + ": " + str(ex)[:150]
ok = any(isinstance(v, float) and v < 1e-3 for v in res.values())
print("cuEquivariance", "PASS" if ok else "FAIL", cue.__version__, "channelwise TP 1024 edges, CUDA kernel vs naive max err:", res)
