# dali_check.py : DALI "mixed" JPEG decoding alone (no resize), checked image by image against OpenCV,
# to see whether the pipeline rate of media_bench.py comes from the decoder itself.
import os, glob, time, numpy as np, cv2
from nvidia.dali import pipeline_def, fn, types
import nvidia.dali as nd
DATA = os.path.expanduser("~/cudax_bench/signal/data")
print("# DALI", nd.__version__)
print("tag,set,batch,images_s,maxdiff_mean,maxdiff_max")
for name, bs in (("1080p", 32), ("4k", 16)):
    root = os.path.join(DATA, "jpeg_" + name)
    files = sorted(glob.glob(root + "/class0/*.jpg"))
    @pipeline_def(batch_size=bs, num_threads=20, device_id=0, prefetch_queue_depth=2)
    def pipe():
        jpegs, labels = fn.readers.file(files=files, random_shuffle=False, name="r")
        return fn.decoders.image(jpegs, device="mixed", output_type=types.RGB)
    p = pipe(); p.build()
    (out,) = p.run()
    o = out.as_cpu()
    diffs = []
    for i in range(bs):
        ref = cv2.imdecode(np.fromfile(files[i], np.uint8), cv2.IMREAD_COLOR)[..., ::-1].astype(int)
        diffs.append((np.abs(np.array(o[i]).astype(int) - ref).mean(), np.abs(np.array(o[i]).astype(int) - ref).max()))
    best = 0
    for r in range(5):
        a = time.perf_counter()
        for _ in range(20): (out,) = p.run()
        out.as_cpu(); best = max(best, 20 * bs / (time.perf_counter() - a))
    print("dali_decode_only,%s,%d,%.1f,%.3f,%d" % (name, bs, best, max(d[0] for d in diffs), max(d[1] for d in diffs)), flush=True)
