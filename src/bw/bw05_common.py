# bw05_common.py : timing and bookkeeping shared by the cuTile programs of
# Chapter "Tile Programming" (bw05).  Runs on the GB10 in the CUDA_TORCH conda
# environment (torch 2.11 + cu130, cuda.tile 1.2.0, triton 3.6.0).
import subprocess
import sys

import torch


def gpu_apps():
    """Other processes on the (shared) GPU, recorded with every measurement."""
    try:
        r = subprocess.run(["nvidia-smi", "--query-compute-apps=pid,process_name,used_memory",
                            "--format=csv,noheader"], capture_output=True, text=True, timeout=20)
        return r.stdout.strip().replace("\n", " | ")
    except Exception as e:  # noqa: BLE001
        return f"nvidia-smi failed: {e}"


def time_gpu(f, reps=10, inner=1, warmup=2):
    """Best time in seconds of `inner` back-to-back calls of f(), CUDA events,
    over `reps` repetitions (the GB10 is shared: the fastest is reported)."""
    for _ in range(warmup):
        f()
    torch.cuda.synchronize()
    best = 1e300
    for _ in range(reps):
        s = torch.cuda.Event(enable_timing=True)
        e = torch.cuda.Event(enable_timing=True)
        s.record()
        for _ in range(inner):
            f()
        e.record()
        e.synchronize()
        best = min(best, s.elapsed_time(e) * 1e-3 / inner)
    return best


def report(kernel, variant, n, seconds, work, unit, check, **extra):
    """Same RESULT line format as src/bench/bench.h, plus key=value extras."""
    ex = " ".join(f"{k}={v}" for k, v in extra.items())
    print(f"RESULT kernel={kernel} variant={variant} n={n} seconds={seconds:.6e} "
          f"work={work:.6e} unit={unit} rate={work / seconds:.4e} check={check} {ex}".rstrip())
    sys.stdout.flush()


def header(name):
    import cuda.tile as ct
    print(f"# {name}: torch {torch.__version__}, cuda.tile {ct.__version__ if hasattr(ct, '__version__') else '?'}, "
          f"device {torch.cuda.get_device_name()} cc {torch.cuda.get_device_capability()}")
    print(f"# gpu apps: {gpu_apps()}")
    sys.stdout.flush()
