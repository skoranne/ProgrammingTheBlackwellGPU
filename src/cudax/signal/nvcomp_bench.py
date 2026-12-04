# nvcomp_bench.py : GPU compression with nvCOMP (Python API, 5.x) against CPU codecs on the
# 20 Arm cores of the GB10, on five synthetic data sets of 128 MiB each.
#   python nvcomp_bench.py gpu [rounds]   -> CSV lines "gpu,<data>,<codec>,ratio,comp_GBs,decomp_GBs"
#   python nvcomp_bench.py cpu [rounds]   -> CSV lines "cpu20,<data>,<codec>,ratio,comp_GBs,decomp_GBs"
# Throughput is uncompressed bytes / time; minimum time over the rounds; data stays in device
# memory for nvCOMP and in host memory for the CPU codecs (no copies are timed).
import sys, time, numpy as np

MiB = 1 << 20
SIZE = 128 * MiB

def datasets():
    import os
    cache = os.path.expanduser("~/cudax_bench/signal/data/nvcomp_data.npz")
    if os.path.exists(cache):
        z = np.load(cache); return {k: z[k] for k in ("text", "int32_sorted", "float32_sensor", "float32_sparse", "random")}
    rng = np.random.default_rng(7)
    d = {}
    # 1. text: synthetic server log lines
    words = np.array("GET POST PUT /api/v1/user /api/v1/order /static/img.png 200 404 500 OK "
                     "timeout retry cache miss hit session login logout payment".split())
    lines, total, t = [], 0, 1700000000
    while total < SIZE:
        t += int(rng.integers(0, 3))
        w = " ".join(words[rng.integers(0, len(words), 6)])
        s = "%d 10.0.%d.%d %s latency=%dms\n" % (t, rng.integers(0, 256), rng.integers(0, 256), w, rng.integers(1, 900))
        lines.append(s); total += len(s)
    d["text"] = np.frombuffer("".join(lines).encode()[:SIZE], dtype=np.uint8)
    # 2. int32 column: sorted keys with small gaps (timestamps, row ids)
    d["int32_sorted"] = np.cumsum(rng.integers(0, 16, SIZE // 4), dtype=np.int64).astype(np.int32).view(np.uint8)
    # 3. float32 sensor signal: smooth sum of sines plus noise at 12-bit resolution
    n = SIZE // 4; x = np.arange(n, dtype=np.float64)
    sig = np.sin(x * 1e-4) + 0.3 * np.sin(x * 3.7e-3) + 0.01 * rng.standard_normal(n)
    d["float32_sensor"] = (np.round(sig * 2048) / 2048).astype(np.float32).view(np.uint8)
    # 4. sparse float32: 1 % non-zeros
    sp = np.zeros(n, dtype=np.float32); idx = rng.integers(0, n, n // 100)
    sp[idx] = rng.standard_normal(len(idx)).astype(np.float32)
    d["float32_sparse"] = sp.view(np.uint8)
    # 5. random bytes (incompressible)
    d["random"] = rng.integers(0, 256, SIZE, dtype=np.uint8)
    os.makedirs(os.path.dirname(cache), exist_ok=True); np.savez(cache, **d)
    return d

DTYPE = {"text": "|u1", "int32_sorted": "<i4", "float32_sensor": "<f4", "float32_sparse": "<f4", "random": "|u1"}

def gpu(rounds):
    import cupy as cp
    from nvidia import nvcomp
    print("# nvCOMP", nvcomp.__version__, "cupy", cp.__version__)
    for name, host in datasets().items():
        dev = cp.asarray(host)
        arr = nvcomp.as_array(dev)
        dt = DTYPE[name]
        codecs = [("LZ4", {}), ("Snappy", {}), ("Deflate", {}), ("GDeflate", {}), ("GDeflate-hi", {"algorithm": "GDeflate", "algorithm_type": 4}),
                  ("Zstd", {}), ("ANS", {}), ("Bitcomp", {"data_type": dt if dt != "<f4" else "<u4"}),
                  ("Cascaded", {"data_type": dt if dt != "<f4" else "<u4"})]
        for label, opts in codecs:
            kw = dict(opts); kw.setdefault("algorithm", label)
            try:
                c = nvcomp.Codec(**kw)
                enc = c.encode(arr); cp.cuda.Device().synchronize()
                out = cp.asarray(c.decode(enc)).view(cp.uint8); cp.cuda.Device().synchronize()
                ok = out.size == dev.size and bool((out == dev).all())
                tc, td = [], []
                for r in range(rounds):
                    cp.cuda.Device().synchronize(); a = time.perf_counter()
                    enc = c.encode(arr); cp.cuda.Device().synchronize(); b = time.perf_counter()
                    dec = c.decode(enc); cp.cuda.Device().synchronize(); e = time.perf_counter()
                    tc.append(b - a); td.append(e - b); del dec
                ratio = host.nbytes / enc.buffer_size
                print("gpu,%s,%s,%.3f,%.2f,%.2f,%s" % (name, label, ratio, host.nbytes / min(tc) / 1e9,
                      host.nbytes / min(td) / 1e9, "ok" if ok else "MISMATCH"), flush=True)
            except Exception as ex:
                print("gpu,%s,%s,error,%s" % (name, label, str(ex).replace(",", ";")[:120]), flush=True)
        del dev, arr

def cpu(rounds, nth=20, chunk=4 * MiB):
    import zlib, zstandard, lz4.block, cramjam
    from concurrent.futures import ThreadPoolExecutor
    print("# CPU codecs: zstandard", zstandard.__version__, "lz4", lz4.version.version, "cramjam", cramjam.__version__,
          "zlib", zlib.ZLIB_VERSION, "threads", nth, "chunk", chunk)
    # zstandard compressor / decompressor objects are not thread-safe (sharing one segfaulted):
    # one per thread
    import threading
    tl = threading.local()
    def zc(lv):
        if not hasattr(tl, "c"): tl.c = {k: zstandard.ZstdCompressor(level=k) for k in (1, 3, 9)}; tl.d = zstandard.ZstdDecompressor()
        return tl.c[lv]
    def zdec(b):
        zc(1); return tl.d.decompress(b)
    codecs = {
        "lz4":      (lambda b: lz4.block.compress(b, store_size=True), lambda b, n: lz4.block.decompress(b)),
        "snappy":   (lambda b: bytes(cramjam.snappy.compress_raw(b)), lambda b, n: bytes(cramjam.snappy.decompress_raw(b))),
        "zstd-1":   (lambda b: zc(1).compress(b), lambda b, n: zdec(b)),
        "zstd-3":   (lambda b: zc(3).compress(b), lambda b, n: zdec(b)),
        "zstd-9":   (lambda b: zc(9).compress(b), lambda b, n: zdec(b)),
        "deflate-1": (lambda b: zlib.compress(b, 1), lambda b, n: zlib.decompress(b)),
        "deflate-6": (lambda b: zlib.compress(b, 6), lambda b, n: zlib.decompress(b)),
    }
    pool = ThreadPoolExecutor(nth)
    for name, host in datasets().items():
        buf = host.tobytes()
        chunks = [buf[i:i + chunk] for i in range(0, len(buf), chunk)]
        for label, (comp, dec) in codecs.items():
            tc, td = [], []
            for r in range(rounds):
                a = time.perf_counter(); cs = list(pool.map(comp, chunks)); b = time.perf_counter()
                ds = list(pool.map(dec, cs, [len(x) for x in chunks])); e = time.perf_counter()
                tc.append(b - a); td.append(e - b)
            ok = b"".join(ds) == buf
            ratio = len(buf) / sum(len(x) for x in cs)
            print("cpu%d,%s,%s,%.3f,%.2f,%.2f,%s" % (nth, name, label, ratio, len(buf) / min(tc) / 1e9,
                  len(buf) / min(td) / 1e9, "ok" if ok else "MISMATCH"), flush=True)

if __name__ == "__main__":
    mode = sys.argv[1]; rounds = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    print("mode,data,codec,ratio,comp_GBs,decomp_GBs,check")
    if mode == "dump":                       # raw files for nvcomp_c.cu
        import os
        d = os.path.expanduser("~/cudax_bench/signal/data/raw"); os.makedirs(d, exist_ok=True)
        for k, v in datasets().items(): v.tofile(os.path.join(d, k + ".bin"))
    elif mode == "gpu": gpu(rounds)
    else: cpu(rounds, nth=int(sys.argv[3]) if len(sys.argv) > 3 else 20)
