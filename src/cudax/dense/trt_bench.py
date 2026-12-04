# trt_bench.py: TensorRT 11 on the GB10. A small network (four 3x3 convolutions, 128 channels, 56x56, batch 32,
# each followed by ReLU) is built from the network-definition API in FP32 and with FP16 weights and activations
# (strongly typed network), and timed with execute_async_v3. Each convolution is the layer of cudnn_conv.cu.
# Run: python trt_bench.py [rounds]
import sys, time, numpy as np, cupy as cp, tensorrt as trt

rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 5
N, C, H, W, L = 32, 128, 56, 56, 4
rng = np.random.default_rng(7)
wts = [(rng.random((C, C, 3, 3), dtype=np.float32) - 0.5) * (2.0 / np.sqrt(C * 9)) for _ in range(L)]
log = trt.Logger(trt.Logger.WARNING)
print("# TensorRT", trt.__version__, f"net: {L} x (conv3x3 {C}->{C} + ReLU), input {N}x{C}x{H}x{W}, rounds {rounds}")

def build(dtype):
    b = trt.Builder(log)
    net = b.create_network(1 << int(trt.NetworkDefinitionCreationFlag.STRONGLY_TYPED))
    tt = trt.float16 if dtype == np.float16 else trt.float32
    x = net.add_input("x", tt, (N, C, H, W)); t = x
    keep = []
    for w in wts:
        wv = w.astype(dtype); keep.append(wv)
        conv = net.add_convolution_nd(t, C, (3, 3), trt.Weights(wv), trt.Weights(tt))
        conv.padding_nd = (1, 1)
        t = net.add_activation(conv.get_output(0), trt.ActivationType.RELU).get_output(0)
    net.mark_output(t)
    cfg = b.create_builder_config(); cfg.set_memory_pool_limit(trt.MemoryPoolType.WORKSPACE, 1 << 30)
    t0 = time.time(); ser = b.build_serialized_network(net, cfg); tb = time.time() - t0
    eng = trt.Runtime(log).deserialize_cuda_engine(ser)
    return eng, tb, ser.nbytes

def reference(x):       # FP32 reference with CuPy (im2col-free: as a sum of shifted 1x1 products)
    t = x
    for w in wts:
        wd = cp.asarray(w); p = cp.pad(t, ((0, 0), (0, 0), (1, 1), (1, 1))); y = cp.zeros_like(t)
        for r in range(3):
            for s in range(3):
                y += cp.einsum("kc,nchw->nkhw", wd[:, :, r, s], p[:, :, r:r + H, s:s + W])
        t = cp.maximum(y, 0)
    return t

x32 = cp.asarray(rng.random((N, C, H, W), dtype=np.float32) - 0.5)
ref = reference(x32)
flops = 2.0 * N * C * H * W * C * 9 * L
res = {}
for name, dt in (("FP32", np.float32), ("FP16", np.float16)):
    eng, tb, sz = build(dt)
    ctx = eng.create_execution_context()
    xi = x32.astype(dt); yo = cp.zeros((N, C, H, W), dtype=dt)
    ctx.set_tensor_address("x", xi.data.ptr); ctx.set_tensor_address(eng.get_tensor_name(1), yo.data.ptr)
    st = cp.cuda.Stream(non_blocking=True)
    def run(): ctx.execute_async_v3(st.ptr)
    run(); st.synchronize()
    err = float(cp.linalg.norm(yo.astype(cp.float32) - ref) / cp.linalg.norm(ref))
    e0, e1 = cp.cuda.Event(), cp.cuda.Event()
    def tm(it):
        e0.record(st); [run() for _ in range(it)]; e1.record(st); e1.synchronize(); return cp.cuda.get_elapsed_time(e0, e1) * 1e-3 / it
    t1 = tm(1); it = max(1, min(200, int(0.1 / t1))); res[name] = (eng, ctx, xi, yo, tm, it, tb, sz, err)
ts = {k: [] for k in res}
for _ in range(rounds):
    for k, (eng, ctx, xi, yo, tm, it, tb, sz, err) in res.items(): ts[k].append(tm(it))
print("precision build_s engine_MB min_ms med_ms TFLOPS_best relerr_vs_fp32_cupy")
for k, (eng, ctx, xi, yo, tm, it, tb, sz, err) in res.items():
    v = sorted(ts[k]); print(f"{k} {tb:.1f} {sz/1e6:.2f} {v[0]*1e3:.4f} {v[len(v)//2]*1e3:.4f} {flops/v[0]*1e-12:.2f} {err:.2e}")
