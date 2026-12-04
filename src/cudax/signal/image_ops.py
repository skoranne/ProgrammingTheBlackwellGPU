# image_ops.py : the five image primitives of npp_bench.cu (RGB->gray, 5x5 Gaussian, resize to half
# with bilinear interpolation, horizontal Sobel, 256-bin histogram) on a synthetic 3840x2160 RGB image,
# with CV-CUDA and cuCIM on the GPU and OpenCV on the Arm cores.
#   python image_ops.py cvcuda [batch] | cucim | cv2 <threads>
# CSV: lib,op,batch,min_ms_per_image,med_ms_per_image,Mpix_s
import sys, time, numpy as np

W, H = 3840, 2160

def make_image():
    y, x = np.mgrid[0:H, 0:W]
    rng = np.random.default_rng(12345)
    tex = rng.integers(0, 32, (H, W))
    disc = ((x - 1200) ** 2 + (y - 900) ** 2) < 400 ** 2
    r = np.minimum(255, x * 200 // W + tex + 40 * disc)
    g = np.minimum(255, y * 200 // H + tex)
    b = np.minimum(255, 128 + (60 * np.sin(x * 0.01) * np.cos(y * 0.013)).astype(int) + tex)
    return np.stack([r, g, b], -1).astype(np.uint8)

def timeit(f, sync, rounds=9, reps=20):
    f(); f(); sync()
    ts = []
    for _ in range(rounds):
        a = time.perf_counter()
        for _ in range(reps): f()
        sync(); ts.append((time.perf_counter() - a) / reps)
    ts.sort(); return ts[0], ts[len(ts) // 2]

def report(lib, op, batch, t):
    mn, md = t
    print("%s,%s,%d,%.4f,%.4f,%.0f" % (lib, op, batch, mn * 1e3 / batch, md * 1e3 / batch, W * H * batch / mn * 1e-6), flush=True)

def run_cvcuda(batch):
    import cupy as cp, cvcuda
    print("# CV-CUDA", cvcuda.__version__)
    img = cp.asarray(np.broadcast_to(make_image(), (batch, H, W, 3)).copy())
    t = cvcuda.as_tensor(img, "NHWC")
    gray = cvcuda.cvtcolor(t, cvcuda.ColorConversion.RGB2GRAY)
    sync = cp.cuda.Device().synchronize
    sob = cp.asarray(np.array([[-1, -2, -1], [0, 0, 0], [1, 2, 1]], np.float32))
    report("cvcuda", "rgb2gray", batch, timeit(lambda: cvcuda.cvtcolor(t, cvcuda.ColorConversion.RGB2GRAY), sync))
    report("cvcuda", "gauss5x5_rgb", batch, timeit(lambda: cvcuda.gaussian(t, (5, 5), (1.0, 1.0)), sync))
    report("cvcuda", "resize_half_linear", batch, timeit(lambda: cvcuda.resize(t, (batch, H // 2, W // 2, 3), cvcuda.Interp.LINEAR), sync))
    report("cvcuda", "laplacian3_gray", batch, timeit(lambda: cvcuda.laplacian(gray, 3, 1.0), sync))
    report("cvcuda", "histogram256_gray", batch, timeit(lambda: cvcuda.histogram(gray), sync))

def run_cucim():
    import cupy as cp, cucim
    from cucim.skimage import color, filters, transform
    print("# cuCIM", cucim.__version__)
    img = cp.asarray(make_image())
    sync = cp.cuda.Device().synchronize
    gray = color.rgb2gray(img)                         # float64 in [0, 1], as in scikit-image
    g32 = gray.astype(cp.float32)
    report("cucim", "rgb2gray", 1, timeit(lambda: color.rgb2gray(img), sync))
    report("cucim", "gauss5x5_rgb", 1, timeit(lambda: filters.gaussian(img, sigma=1.0, truncate=2.0, channel_axis=-1, preserve_range=True), sync))
    report("cucim", "resize_half_linear", 1, timeit(lambda: transform.resize(img, (H // 2, W // 2), order=1, anti_aliasing=False, preserve_range=True), sync))
    report("cucim", "sobel_h_gray", 1, timeit(lambda: filters.sobel_h(g32), sync))
    gu8 = (g32 * 255).astype(cp.uint8)
    report("cucim", "histogram256_gray", 1, timeit(lambda: cp.bincount(gu8.ravel(), minlength=256), sync))

def run_cv2(nth):
    import cv2
    cv2.setNumThreads(nth)
    print("# OpenCV", cv2.__version__, "threads", cv2.getNumThreads())
    img = make_image()
    gray = cv2.cvtColor(img, cv2.COLOR_RGB2GRAY)
    nop = lambda: None
    report("cv2_%d" % nth, "rgb2gray", 1, timeit(lambda: cv2.cvtColor(img, cv2.COLOR_RGB2GRAY), nop, 5, 5))
    report("cv2_%d" % nth, "gauss5x5_rgb", 1, timeit(lambda: cv2.GaussianBlur(img, (5, 5), 1.0), nop, 5, 5))
    report("cv2_%d" % nth, "resize_half_linear", 1, timeit(lambda: cv2.resize(img, (W // 2, H // 2), interpolation=cv2.INTER_LINEAR), nop, 5, 5))
    report("cv2_%d" % nth, "sobel_h_gray", 1, timeit(lambda: cv2.Sobel(gray, cv2.CV_8U, 0, 1, ksize=3), nop, 5, 5))
    report("cv2_%d" % nth, "histogram256_gray", 1, timeit(lambda: cv2.calcHist([gray], [0], None, [256], [0, 256]), nop, 5, 5))

if __name__ == "__main__":
    print("lib,op,batch,min_ms_per_image,med_ms_per_image,Mpix_s")
    m = sys.argv[1]
    if m == "cvcuda": run_cvcuda(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    elif m == "cucim": run_cucim()
    else: run_cv2(int(sys.argv[2]) if len(sys.argv) > 2 else 20)
