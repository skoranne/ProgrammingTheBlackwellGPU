import os; os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
import jax, jax.numpy as jnp
x = jax.random.normal(jax.random.key(0), (1024, 1024)); y = (x @ x.T).block_until_ready(); f = jnp.fft.fft(x[0])
print("JAX(XLA:GPU)", "PASS" if jax.devices()[0].platform == "gpu" and y.shape == (1024, 1024) else "FAIL", jax.__version__, "matmul+fft on", jax.devices()[0].device_kind)
