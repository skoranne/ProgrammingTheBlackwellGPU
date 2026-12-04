import cupy as cp
from nvidia import nvcomp
d = cp.tile(cp.arange(256, dtype=cp.uint8), 4096)
for alg in ("LZ4", "Zstd", "GDeflate", "Cascaded", "ANS", "Bitcomp", "Snappy"):
    c = nvcomp.Codec(algorithm=alg); e = c.encode(nvcomp.as_array(d)); r = cp.asarray(c.decode(e)).view(cp.uint8)
    assert bool((r == d).all()), alg
print("nvCOMP(py)", "PASS", nvcomp.__version__, "7 codecs roundtrip 1 MiB, LZ4 ratio %.1f" % (d.nbytes / nvcomp.Codec(algorithm="LZ4").encode(nvcomp.as_array(d)).buffer_size))
