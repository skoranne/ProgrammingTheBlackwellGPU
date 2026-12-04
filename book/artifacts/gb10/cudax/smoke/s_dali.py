import numpy as np
from nvidia.dali import pipeline_def, fn, types
import nvidia.dali as dali
@pipeline_def(batch_size=4, num_threads=2, device_id=0)
def p():
    x = fn.random.uniform(range=[0, 1], shape=[1024], device="gpu") if hasattr(fn.random, "uniform") else None
    return fn.cast(x * 2.0, dtype=types.FLOAT)
pp = p(); pp.build(); (o,) = pp.run(); a = np.array(o.as_cpu()[0])
print("DALI", "PASS" if a.shape == (1024,) and 0 <= a.min() and a.max() <= 2 else "FAIL", dali.__version__, "gpu random.uniform pipeline mean %.3f" % a.mean())
