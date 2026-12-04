import warp as wp, numpy as np
wp.init()
@wp.kernel
def saxpy(a: float, x: wp.array(dtype=float), y: wp.array(dtype=float)):
    i = wp.tid(); y[i] = a * x[i] + y[i]
x = wp.array(np.arange(1024, dtype=np.float32), device="cuda:0"); y = wp.ones(1024, dtype=float, device="cuda:0")
wp.launch(saxpy, dim=1024, inputs=[2.0, x, y]); r = y.numpy()
print("Warp", "PASS" if r[1000] == 2001 else "FAIL", wp.config.version, "saxpy y[1000]=", r[1000])
