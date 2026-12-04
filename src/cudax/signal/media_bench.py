# media_bench.py : JPEG decode / encode with nvImageCodec (nvJPEG underneath) and a DALI data
# pipeline, against OpenCV / Pillow on the 20 Arm cores. All images are synthetic (1/f noise plus
# shapes, so that their statistics resemble photographs); nothing is downloaded.
#   python media_bench.py make            write the JPEG test sets to ~/cudax_bench/signal/data/jpeg_*
#   python media_bench.py decode          nvImageCodec backends + OpenCV + Pillow
#   python media_bench.py encode          nvImageCodec GPU encoder vs OpenCV
#   python media_bench.py dali <gpu|cpu>  DALI pipeline: read, decode, resize, crop/normalise
import sys, os, time, glob, numpy as np
from concurrent.futures import ThreadPoolExecutor

DATA = os.path.expanduser("~/cudax_bench/signal/data")
SETS = {"1080p": (1920, 1080, 64), "4k": (3840, 2160, 16)}

def synth(w, h, seed):
    rng = np.random.default_rng(seed)
    img = np.empty((h, w, 3), np.float32)
    fy = np.fft.fftfreq(h)[:, None]; fx = np.fft.rfftfreq(w)[None, :]
    f = np.sqrt(fx * fx + fy * fy); f[0, 0] = 1.0
    for c in range(3):                                   # 1/f amplitude spectrum, random phase
        spec = (rng.standard_normal(f.shape) + 1j * rng.standard_normal(f.shape)) / f
        spec[0, 0] = 0
        ch = np.fft.irfft2(spec, s=(h, w)).astype(np.float32)
        img[..., c] = (ch - ch.mean()) / (ch.std() + 1e-6)
    y, x = np.mgrid[0:h, 0:w]
    for _ in range(12):                                  # a few flat discs (objects with edges)
        cx, cy, r = rng.integers(0, w), rng.integers(0, h), rng.integers(h // 20, h // 5)
        img[(x - cx) ** 2 + (y - cy) ** 2 < r * r] = rng.standard_normal(3) * 1.5
    return np.clip(128 + 40 * img, 0, 255).astype(np.uint8)

def make():
    import cv2
    for name, (w, h, n) in SETS.items():
        d = os.path.join(DATA, "jpeg_" + name, "class0"); os.makedirs(d, exist_ok=True)
        for i in range(n):
            ok, b = cv2.imencode(".jpg", synth(w, h, 1000 + i)[..., ::-1], [cv2.IMWRITE_JPEG_QUALITY, 90])
            open(os.path.join(d, "img%03d.jpg" % i), "wb").write(b.tobytes())
        sz = [os.path.getsize(p) for p in glob.glob(d + "/*.jpg")]
        print("set,%s,%dx%d,%d images,mean %.0f KB" % (name, w, h, n, np.mean(sz) / 1024))

def load(name):
    files = sorted(glob.glob(os.path.join(DATA, "jpeg_" + name, "class0", "*.jpg")))
    return [open(p, "rb").read() for p in files]

def tmin(f, sync, rounds=7):
    f(); sync(); ts = []
    for _ in range(rounds):
        a = time.perf_counter(); f(); sync(); ts.append(time.perf_counter() - a)
    ts.sort(); return ts[0], ts[len(ts) // 2]

def row(tag, name, n, w, h, t):
    print("%s,%s,%d,%.2f,%.2f,%.1f,%.0f" % (tag, name, n, t[0] * 1e3, t[1] * 1e3, n / t[0], n * w * h / t[0] * 1e-6), flush=True)

def decode():
    import cupy as cp, cv2
    from PIL import Image
    import io
    from nvidia import nvimgcodec as nic
    print("# nvImageCodec", nic.__version__, "OpenCV", cv2.__version__)
    print("tag,set,images,min_ms,med_ms,images_s,Mpix_s")
    sync = cp.cuda.Device().synchronize
    pool = ThreadPoolExecutor(20)
    for name, (w, h, n) in SETS.items():
        blobs = load(name)
        for bname, kind in (("gpu", nic.GPU_ONLY), ("hw", nic.HW_GPU_ONLY), ("hybrid", nic.HYBRID_CPU_GPU), ("cpu", nic.CPU_ONLY)):
            try:
                dec = nic.Decoder(backends=[nic.Backend(kind)])
                out = dec.decode(blobs)
                if any(o is None for o in out): raise RuntimeError("backend returned None")
                row("nvimgcodec_" + bname, name, n, w, h, tmin(lambda: dec.decode(blobs), sync))
                if bname == "gpu":                       # accuracy against OpenCV (libjpeg-turbo)
                    ref = cv2.imdecode(np.frombuffer(blobs[0], np.uint8), cv2.IMREAD_COLOR)[..., ::-1]
                    g = cp.asarray(out[0]).get()
                    print("# %s: GPU vs OpenCV decode, mean |diff| %.3f, max %d" % (name, np.abs(g.astype(int) - ref).mean(), np.abs(g.astype(int) - ref).max()))
            except Exception as ex:
                print("nvimgcodec_%s,%s,error,%s" % (bname, name, str(ex).replace(",", ";")[:150]), flush=True)
        for nth in (1, 20):
            cv2.setNumThreads(1)
            p = ThreadPoolExecutor(nth)
            f = lambda: list(p.map(lambda b: cv2.imdecode(np.frombuffer(b, np.uint8), cv2.IMREAD_COLOR), blobs))
            row("opencv_%d" % nth, name, n, w, h, tmin(f, lambda: None, 5))
        f = lambda: [np.asarray(Image.open(io.BytesIO(b)).convert("RGB")) for b in blobs]
        row("pillow_1", name, n, w, h, tmin(f, lambda: None, 3))

def encode():
    import cupy as cp, cv2
    from nvidia import nvimgcodec as nic
    print("# nvImageCodec", nic.__version__, "OpenCV", cv2.__version__)
    print("tag,set,images,min_ms,med_ms,images_s,Mpix_s")
    sync = cp.cuda.Device().synchronize
    for name, (w, h, n) in SETS.items():
        imgs = [synth(w, h, 1000 + i) for i in range(n)]
        dimgs = [cp.asarray(x) for x in imgs]
        params = nic.EncodeParams(quality_type=nic.QualityType.QUALITY, quality_value=90,
                                  chroma_subsampling=nic.ChromaSubsampling.CSS_420)
        for bname, kind in (("gpu", nic.GPU_ONLY), ("cpu", nic.CPU_ONLY)):
            try:
                enc = nic.Encoder(backends=[nic.Backend(kind)])
                src = [nic.as_image(x) for x in (dimgs if bname == "gpu" else imgs)]
                out = enc.encode(src, "jpeg", params=params)
                row("nvimgcodec_enc_" + bname, name, n, w, h, tmin(lambda: enc.encode(src, "jpeg", params=params), sync))
                print("# %s %s: mean JPEG %.0f KB" % (name, bname, np.mean([len(bytes(o)) for o in out]) / 1024))
            except Exception as ex:
                print("nvimgcodec_enc_%s,%s,error,%s" % (bname, name, str(ex).replace(",", ";")[:150]), flush=True)
        for nth in (1, 20):
            cv2.setNumThreads(1); p = ThreadPoolExecutor(nth)
            f = lambda: list(p.map(lambda x: cv2.imencode(".jpg", x, [cv2.IMWRITE_JPEG_QUALITY, 90]), imgs))
            row("opencv_enc_%d" % nth, name, n, w, h, tmin(f, lambda: None, 5))

def dali(dev):
    from nvidia.dali import pipeline_def, fn, types
    import nvidia.dali as nd
    print("# DALI", nd.__version__, "device", dev)
    print("tag,set,batch,threads,iters,images_s,first_iter_s")
    for name in ("1080p", "4k"):
        root = os.path.join(DATA, "jpeg_" + name)
        n = SETS[name][2]; bs = min(32, n)
        @pipeline_def(batch_size=bs, num_threads=20, device_id=0 if dev == "gpu" else None, prefetch_queue_depth=2)
        def pipe():
            jpegs, labels = fn.readers.file(file_root=root, random_shuffle=True, name="r")
            imgs = fn.decoders.image(jpegs, device="mixed" if dev == "gpu" else "cpu", output_type=types.RGB)
            imgs = fn.resize(imgs, resize_shorter=256)
            imgs = fn.crop_mirror_normalize(imgs, crop=(224, 224), mean=[124., 116., 104.], std=[58., 57., 57.],
                                            mirror=fn.random.coin_flip(), dtype=types.FLOAT, output_layout="CHW")
            return imgs, labels
        p = pipe(); p.build()
        a = time.perf_counter(); p.run(); first = time.perf_counter() - a
        best = 0.0
        for r in range(5):
            iters = 20
            a = time.perf_counter()
            for _ in range(iters): out = p.run()
            if dev == "gpu": out[0].as_cpu()          # wait for the last batch
            best = max(best, iters * bs / (time.perf_counter() - a))
        print("dali_%s,%s,%d,20,%d,%.1f,%.2f" % (dev, name, bs, iters, best, first), flush=True)
        del p

if __name__ == "__main__":
    m = sys.argv[1]
    if m == "make": make()
    elif m == "decode": decode()
    elif m == "encode": encode()
    elif m == "dali": dali(sys.argv[2])
