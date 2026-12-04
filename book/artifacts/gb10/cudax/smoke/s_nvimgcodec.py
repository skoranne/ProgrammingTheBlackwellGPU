import numpy as np, cupy as cp
from nvidia import nvimgcodec
img = (np.indices((256, 256)).sum(0) % 256).astype(np.uint8)[..., None].repeat(3, 2)
enc = nvimgcodec.Encoder(); dec = nvimgcodec.Decoder()
data = enc.encode(img, "jpeg"); out = dec.decode(data); o = cp.asarray(out).get()
ok = o.shape == img.shape and np.abs(o.astype(int) - img).mean() < 8
print("nvImageCodec", "PASS" if ok else "FAIL", nvimgcodec.__version__, "jpeg encode %d B + GPU decode, mean err %.2f" % (len(bytes(data)), np.abs(o.astype(int) - img).mean()))
