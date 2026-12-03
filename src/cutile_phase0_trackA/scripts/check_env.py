#!/usr/bin/env python3
"""Check Phase 0 / Track A CuTile environment on the target GPU machine."""
from __future__ import annotations

import importlib
import json
import shutil
import subprocess
import sys


def _mod(name: str):
    try:
        m = importlib.import_module(name)
        return {"ok": True, "version": getattr(m, "__version__", "unknown")}
    except Exception as e:  # noqa: BLE001
        return {"ok": False, "error": str(e)}


def _cmd(cmd: list[str]) -> dict:
    exe = shutil.which(cmd[0])
    if not exe:
        return {"ok": False, "error": f"{cmd[0]} not found"}
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, check=False)
        out = (p.stdout or "") + ("\n" + p.stderr if p.stderr else "")
        return {"ok": p.returncode == 0, "returncode": p.returncode, "output": out.strip()[:4000]}
    except Exception as e:  # noqa: BLE001
        return {"ok": False, "error": str(e)}


def main() -> int:
    report = {
        "python": sys.version,
        "modules": {n: _mod(n) for n in ["numpy", "torch", "triton", "cuda.tile", "cuda", "pandas"]},
        "commands": {
            "nvcc": _cmd(["nvcc", "--version"]),
            "tileiras": _cmd(["tileiras", "--version"]),
            "ncu": _cmd(["ncu", "--version"]),
            "nvidia-smi": _cmd(["nvidia-smi", "--query-gpu=name,compute_cap,driver_version,memory.total", "--format=csv,noheader"]),
        },
    }
    if report["modules"]["torch"]["ok"]:
        import torch

        report["torch_cuda"] = {
            "cuda_available": torch.cuda.is_available(),
            "cuda_version": torch.version.cuda,
            "device_count": torch.cuda.device_count(),
        }
        if torch.cuda.is_available():
            report["torch_cuda"]["devices"] = []
            for i in range(torch.cuda.device_count()):
                p = torch.cuda.get_device_properties(i)
                report["torch_cuda"]["devices"].append(
                    {
                        "index": i,
                        "name": p.name,
                        "major": p.major,
                        "minor": p.minor,
                        "total_memory": p.total_memory,
                        "multi_processor_count": p.multi_processor_count,
                    }
                )
    print(json.dumps(report, indent=2))
    # Non-zero only if no Python at all; missing CUDA tools are reported.
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
