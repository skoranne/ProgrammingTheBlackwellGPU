# JuliaXLS snapshots (Chapters ch20_vlsi_cad and ch22_placement)

Copies of the JuliaXLS code whose measurements the two chapters quote, taken
from the JuliaXLS (bsc_julia) repository at commit edd0fb2. They are a
snapshot for reference and do not run on their own: they need the JuliaXLS
package (its `Project.toml` and the rest of `src/`).

| Path here | Origin in JuliaXLS | Used in |
|---|---|---|
| `gatesim/` | `src/gatesim/` (GateSim, CPU and CUDA backends) | ch20_vlsi_cad |
| `examples/gatesim/` | `examples/gatesim/` (incl. `bench_gatesim.jl`) | ch20_vlsi_cad |
| `placement/cuda_backend.jl` | `src/PhysicalImplementation/gpu/cuda_backend.jl` (the GPU PCG solver of the analytic placer) | ch22_placement |
