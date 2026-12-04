# Holoscan SDK 5.0 (holoscan-cu13 meta package): import + graph construction only. 5.0 replaced the
# Application/compose API with Graph -> compile(graph) -> run(plan) and hosted operators; no GPU work here.
import holoscan
g = holoscan.Graph("smoke"); st = {}
for m in ("vision", "visualization", "sensor_io", "inference"):
    try: getattr(holoscan, m); st[m] = "ok"
    except Exception as e: st[m] = type(e).__name__ + ": " + str(e).split(":")[-2].strip()[:40]
print("Holoscan", "PASS(import)", holoscan.__version__, "Graph() built; components:", st)
