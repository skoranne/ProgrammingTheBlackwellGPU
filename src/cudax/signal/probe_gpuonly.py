# probe_gpuonly.py : does the nvImageCodec GPU_ONLY (nvJPEG GPU Huffman) backend decode anything on the GB10?
import numpy as np, cv2, glob
from nvidia import nvimgcodec as nic
print("nvImageCodec", nic.__version__)
b=open(sorted(glob.glob("data/jpeg_1080p/class0/*.jpg"))[0],"rb").read()
for kind in ("GPU_ONLY","HW_GPU_ONLY","HYBRID_CPU_GPU","CPU_ONLY"):
    try:
        d=nic.Decoder(backends=[nic.Backend(getattr(nic,kind))]); o=d.decode(b); print(kind, "1080p q90 4:2:0 ->", "None" if o is None else "image")
    except Exception as e: print(kind, "exception:", e)
img=(np.random.rand(256,256,3)*255).astype(np.uint8)
d=nic.Decoder(backends=[nic.Backend(nic.GPU_ONLY)])
ok,b2=cv2.imencode(".jpg",img,[cv2.IMWRITE_JPEG_QUALITY,90]); print("GPU_ONLY 256x256 4:2:0 ->", d.decode(b2.tobytes()))
ok,b3=cv2.imencode(".jpg",img,[cv2.IMWRITE_JPEG_QUALITY,90, cv2.IMWRITE_JPEG_SAMPLING_FACTOR, cv2.IMWRITE_JPEG_SAMPLING_FACTOR_444]); print("GPU_ONLY 256x256 4:4:4 ->", d.decode(b3.tobytes()))
e=nic.Encoder().encode(img,"jpeg"); print("GPU_ONLY on nvImageCodec-encoded JPEG ->", d.decode(e))
d=nic.Decoder(); print("default Decoder() ->", "image" if d.decode(b) is not None else None)
