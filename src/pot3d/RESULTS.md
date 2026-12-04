# POT3D results

Problem: POT3D v4.6.4 validation run (tilted dipole, analytic solution). Point-Jacobi PCG
preconditioner, `epscg=1e-9`. See `README.md` for the cases and how to reproduce.

- **Times** are the best of N interleaved rounds (`bench_all.sh`, logs in `results/bench_*.txt`).
  For Fortran the time is POTFLD from `timing.out`. For Julia it is the PCG solve. For NESL it is
  the program's own timer around `cgsolve`. All of these exclude start-up and I/O.
- **The GB10 GPU was shared.** Other users kept it at 93–96 % utilisation in almost every run;
  the `GPU util` column records nvidia-smi before and after each run. The GPU numbers on the GB10
  are therefore pessimistic. They are not comparable to an idle GPU.
- All vx-cpp rows use `--dag=0` unless marked `-dag`. The reason is the memory issue described
  under "Optimisation opportunities".

## Machines

| tag | CPU | GPU | compilers / runtimes |
|---|---|---|---|
| spark-bc08 (GB10) | 20-core Grace (aarch64) | GB10 Blackwell (shared) | gfortran 13.3 + OpenMPI; nvfortran 26.1 (HPC-X); Julia 1.13.4 + CUDA.jl; vx-cpp, vx-fortran, vx-julia |
| x86-k600 | 2× Xeon E5-2680 v3 (48 threads) | Quadro K600 (CUDA 10.2, display watchdog) | nvfortran 25.1 (no gfortran mpif90); Julia; vx-cpp, vx-fortran, vx-julia; CMU NESL (the compiler host) |
| mac-5500m | Intel Mac | Radeon Pro 5500M (Metal, no fp64) | Julia; vx-cpp CPU + Metal |
| tx2 | Jetson TX2 (4 threads used) | Pascal iGPU | gfortran; vx-cpp CPU + CUDA |

### Flags

| impl | flags |
|---|---|
| f-gnu, f-gnu8 | `mpif90 -O3 -mcpu=native`, raw I/O, 1 rank / 8 ranks (TX2: 4 ranks) |
| f-nvgpu | `mpif90 -O3 -march=native -mp=gpu -acc=gpu -stdpar=gpu -gpu=ccnative,mem:separate` (the upstream GPU flags), 1 rank |
| f-nvcpu, f-nvcpu1 | nvfortran `-O3 -march=native`, 8 ranks / 1 rank |
| jl-cpu, jl-cuda | `julia -t 8 pot3d.jl CASE [--gpu]` |
| vx-cpu, vx-cuda | `vx-cpp --threads=8 --dag=0` and `vx-cpp --backend=cuda --dag=0` |
| vx-metal | `vx-cpp --backend=metal --dag=0` |
| vxf-cpu, vxf-gpu | vx-fortran: gcpu (OpenMP, 8 threads) and stdpar GPU builds |
| vxjl-cpu, vxjl-cuda | vx-julia: CPU and CUDA |

## Timings (best of N)

ms/iter = solve time / PCG iterations (small 832, medium 2002).

### GB10 (spark-bc08)

| impl | small [s] | ms/iter | medium [s] | ms/iter | GPU util % (others) |
|---|---:|---:|---:|---:|---|
| Fortran gfortran, 1 rank | 2.061 | 2.48 | 74.09 | 37.0 | — |
| Fortran gfortran, 8 ranks | **0.491** | 0.59 | 18.74 | 9.36 | — |
| Fortran nvfortran GPU (stdpar + OpenMP target) | 16.26 | 19.5 | 43.45 | 21.7 | 95–96 |
| Julia, 8 threads | 1.202 | 1.44 | **12.79** | 6.39 | — |
| Julia, CUDA.jl | 3.156 | 3.79 | 13.03 | 6.51 | 94–96 |
| NESL vx-cpp, CPU 8 threads | 3.561 | 4.28 | 42.20 | 21.1 | — |
| NESL vx-cpp, CUDA | 0.857 (*) | 1.03 | 29.64 | 14.8 | 93–96 |
| NESL vx-cpp, CPU, default dag | 6.783 | 8.15 | not run (memory) | | |
| NESL vx-cpp, CUDA, default dag | 8.414 | 10.1 | not run (memory) | | 93–95 |
| NESL vx-fortran, gcpu | 5.817 | 6.99 | — | | |
| NESL vx-fortran, stdpar GPU | 95.02 | 114 | — | | 95–96 |
| NESL vx-julia, CPU | 14.99 | 18.0 | — | | |
| NESL vx-julia, CUDA | 91.26 | 110 | — | | 94–96 |
| `@nesl` PCG core (`pot3d_nesljl.jl`), 8 threads | 22.20 | 26.7 | — | | |

(*) In that single run the GPU utilisation dropped to 30 % (the other user paused). The typical
vx-cpp CUDA small time on the shared GPU is 6.8–7.2 s (8.1–8.6 ms/iter; `results/post_gb10.txt`).
Treat 0.86 s as roughly what an idle GB10 gives.

### x86 + Quadro K600 (x86-k600)

| impl | small [s] | ms/iter | medium [s] | ms/iter |
|---|---:|---:|---:|---:|
| Fortran nvfortran CPU, 1 rank | 1.851 | 2.23 | 62.45 | 31.2 |
| Fortran nvfortran CPU, 8 ranks | **0.247** | 0.30 | **10.05** | 5.02 |
| Julia, 8 threads | 0.680 | 0.82 | 17.97 | 8.98 |
| NESL vx-cpp, CPU 8 threads | 1.700 | 2.04 | 24.95 | 12.5 |
| NESL vx-cpp, CUDA (K600) | 4.109 | 4.94 | 71.08 | 35.5 |
| NESL vx-fortran, gcpu | 4.848 | 5.83 | 115.7 | 57.8 |
| NESL vx-julia, CPU | 10.76 | 12.9 | 123.7 | 61.8 |

Three things could not run on this host. nvfortran GPU builds and CUDA.jl do not support the K600
(Kepler, CUDA 10.2). There is no gfortran MPI. Of the x86 Fortran runs, `nv-cpu` 1 rank is the
accuracy reference.

### Mac (mac-5500m)

| impl | small [s] | ms/iter | medium [s] | ms/iter |
|---|---:|---:|---:|---:|
| Julia, 8 threads | **1.393** | 1.67 | **44.72** | 22.3 |
| NESL vx-cpp, CPU | 3.614 | 4.34 | 73.08 | 36.5 |
| NESL vx-cpp, Metal | 47.25 | 56.8 | about 680 (wall) | about 340 |

The 5500M has no fp64. The FLOAT kernels therefore fall back to the host, and the
device-dispatch overhead dominates: there are 41k kernel launches at small. Metal's results are
bit-identical to the Mac CPU run.

### TX2 (small only)

| impl | small [s] | ms/iter |
|---|---:|---:|
| Fortran gfortran, 1 rank | 153.2 | 184 |
| Fortran gfortran, 4 ranks | 40.2 | 48.3 |
| NESL vx-cpp, CPU 4 threads | **13.19** | 15.9 |
| NESL vx-cpp, CUDA | 31.04 | 37.3 |

One round only. The TX2 medium rounds were stopped because gfortran 1-rank medium was still
running after 24 min. The gfortran times on the TX2 are anomalously slow (12× slower than vx-cpp
CPU). The cause was not investigated; probably `-mcpu=native` or the libm on that image.

### Before / after (configuration changes on vx-cpp, GB10 small, same session, 2 rounds)

These rows compare runtime configurations. They are not runtime code changes.

| configuration | ms/iter | D2H bytes total | resid |
|---|---:|---:|---|
| CUDA, default whole-DAG fusion | 10.28 | 3.56 GB | 9.645203134e-10 |
| CUDA `--dag=0` | 8.15 | 3.56 GB | 9.645203134e-10 (identical) |
| CUDA `--dag=0 --fp=fast` | **5.90** | **55 MB** (64× less) | 9.644809890e-10 |
| CPU `--dag=0` | 4.36 | — | 9.645203134e-10 |
| CPU `--dag=0 --fp=fast` | 6.26 (slower) | — | 9.644734241e-10 |

`--fp=fast` removes the device-to-host copy of the product vector in every strict FLOAT
`+_REDUCE`. On the CPU, the reassociated reduce is slower than the strict one. Iterations stay at
832, and W changes in the 15th digit.

## Accuracy and stability

| check | result |
|---|---|
| PCG iterations | identical for every implementation and machine: tiny 330, small 832, medium 2002 |
| Magnetic energy W vs gfortran 1 rank | ≤ 5e-14 relative for every implementation (Fortran ranks, nvfortran GPU, Julia CPU/CUDA, NESL on every runtime, `@nesl`) |
| W (gfortran, 1 rank) | small 3.9254564555159823, medium 3.9218941944749894 |
| Julia φ vs Fortran φ | max relative difference 3e-13 (small, CPU), 1.6e-12 (tiny, CUDA) |
| Error vs analytic solution | tiny 1.55e-3, small 3.82e-4, medium 9.48e-5 (second order, as for Fortran) |
| Residual history vs gfortran (every 10th iteration) | max relative difference 1e-4 to 6e-4 on small/medium (up to 1.7e-3 vs the nvfortran or TX2 reference), median about 5e-5; no drift, and the curves end at the same iteration |
| NESL bit-reproducibility | the same `.vc` gives bit-identical residual and energies on vinterp.serial (x86), vx-cpp CPU/CUDA (GB10, K600, TX2), vx-fortran and vx-julia (e.g. small resid 9.645203134244740e-10). macOS CPU/Metal differ in the last bits (9.645254811e-10) because vx-cpp's `vxl_math1` calls the system libm (Apple libm ≠ glibc for sin/cos/exp in the mesh set-up) |
| Long run | medium: 2002 iterations on every implementation, monotone convergence, final resid ≈ 9.92e-10 |
| Upstream testsuite (HDF5 magnetogram case `potential_field_source_surface`, 55×181×361, gfortran+HDF5 8 ranks) | 2995 iterations; W = 23.005958752168734 vs reference 23.005958752168702 (1.4e-15); 71.7 s POTFLD |

The residual history differs at the 1e-4 level because of summation order and FMA contraction in
the dot products. Fortran MPI ranks, Julia per-thread partials, and NESL strict sequential folds
all sum differently. This does not change the iteration count or the energies.

## Code size

`tools/loc.py`: non-blank, non-comment lines.

| source | lines |
|---|---:|
| upstream `pot3d.F90` (whole file, with MPI, I/O, ILU0, decomposition) | 3626 |
| the 23 Fortran routines that the ports cover | 1077 |
| `pot3d.jl` (Julia port, CPU) + `pot3d_cuda.jl` (CUDA backend) | 378 + 36 |
| `pot3d.nesl` | **149** |
| `pot3d_nesljl.jl` (`@nesl` PCG core; mesh and energies reused from `pot3d.jl`) | 102 |
| `pot3d.vc` (generated VCODE) | 3900 instructions |

## GB10 with an idle GPU (2026-12-01)

The earlier GB10 GPU numbers in this file were taken while other users' jobs kept the GPU 93–96 % busy. This rerun had
the GPU idle (nvidia-smi 0 % before every run, load average below 4). It used 3 interleaved rounds, 8 threads/ranks, and NESL with the default whole-DAG
fusion plus `--dag-age=16`. The raw log is `results/bench_gb10_idle.txt`.

Solve time, best of 3 (s):

| implementation | small (N = 262,144, 832 it.) | medium (N = 2,097,152, 2002 it.) | ms / iteration (medium) |
|---|---:|---:|---:|
| Fortran gfortran, 1 rank | 0.924 | 23.5 | 11.7 |
| Fortran gfortran, 8 MPI ranks | 0.368 | 6.38 | 3.18 |
| Fortran gfortran `-fopenmp`, 1 rank × 8 threads | 1.55 | 23.7 | 11.8 |
| Fortran nvfortran GPU (OpenACC / stdpar) | 0.281 | **4.32** | **2.16** |
| Julia, 8 threads | 0.875 | 11.0 | 5.50 |
| Julia, CUDA.jl | **0.160** | 4.85 | 2.42 |
| NESL, vx-cpp CPU | 2.00 | 16.5 | 8.25 |
| NESL, vx-cpp CUDA | 0.598 | 10.0 | 5.01 |
| Mojo GPU (`workloads/pot3d/mojo`, see below) | 0.194 | 4.25 | 2.12 |
| Mojo CPU, 8 threads (CPU loaded, see below) | 0.586 | 15.7 | 7.85 |

The comparison with the Xeon / K600 host:

- The GB10 GPU is the fastest platform for this solver. On the medium grid, nvfortran on the GPU (4.32 s) is 2.3× faster than the
  best Xeon number, 8-rank nvfortran (10.0 s), and 1.5× faster than 8-rank gfortran on the Grace CPU.
- On the small grid, CUDA.jl (0.160 s) beats every CPU code on both machines.
- NESL on the GB10 GPU is 1.6–3.3× faster than on its CPU. It is 2.3× behind nvfortran on the medium grid. The gap is the strict
  dot products: 68 GB device-to-host for the medium solve (34 MB per iteration), which the device-side deterministic
  reduction on the to-do list would remove.
- Fortran with `-fopenmp` runs the `!$omp target` loops as host parallel regions. It is no faster than one rank, so POT3D's
  CPU parallelism is MPI.

### `--fp=blocked`: dot products on the device (2026-12-01, commit 7d15058)

Strict FLOAT `+_REDUCE` is a left fold, a chain of N dependent adds. The dot products were therefore folded on
the host, after copying the vector back. `--fp=blocked` cuts every segment longer than 256 elements into
fixed 256-element chunks. It left-folds each chunk on the device in parallel, then left-folds the chunk sums
in order. The order is fixed, so the bits are the same on the CPU at any thread count and on the GPU.
Segments of up to 256 elements are summed exactly as in strict mode. Every other operation is strict, and
the 35 corpus programs print the same output.

The rounds ran interleaved, 3 rounds, best of 3. The GPU was idle at the start, but another user's job took
it to 93 % during part of the run; the best rounds were idle.

| implementation | small | medium | device-to-host (medium) | residual (medium) |
|---|---:|---:|---:|---|
| NESL `vx-cpp` CUDA, strict | 0.597 | 10.0 | 67.8 GB | 9.921501319304169e-10 |
| **NESL `vx-cpp` CUDA, `--fp=blocked`** | **0.403** | **5.92** | **0.53 GB** | 9.921310660022009e-10 |
| NESL `vx-cpp` CPU, strict | 1.82 | 19.3 | – | 9.921501319304169e-10 |
| NESL `vx-cpp` CPU, `--fp=blocked` | 2.06 | 14.1 | – | 9.921310660022009e-10 (same bits as CUDA) |
| nvfortran GPU | 0.285 | 4.15 | – | varies per run: …1087…, …1216…, …1162… e-10 |
| CUDA.jl | 0.134 | 4.86 | – | 9.921328220215491e-10 |

- NESL on the GPU is now 1.7× faster on the medium grid. It is within 1.43× of nvfortran and 1.22× of CUDA.jl.
- On the CPU, blocked is 1.4× faster on the medium grid, because the dot products now run on all threads.
- nvfortran's GPU reductions are not reproducible: the residual differs in the fifth digit from run to run.
  NESL `--fp=blocked` gives the same bits on every run, device and thread count.
- The iteration counts (832 / 2002) are unchanged.

Accuracy is unchanged:

- Every run takes 832 / 2002 iterations.
- The NESL residual is bit-identical on CPU and GPU (9.645203134244740e-10 small, 9.921501319304169e-10 medium).
- NESL's energy is within 1.3e-14 (small) and 2.7e-15 (medium) relative of gfortran. Julia's φ is within 3.1e-13.
- The error against the analytic solution is 3.818e-4 (small) and 9.481e-5 (medium) in every implementation.

### Mojo (2026-12-01)

`workloads/pot3d/mojo/pot3d.mojo` is a Mojo port of the validation solve. It follows `pot3d.jl`'s operation
order. It builds with Bazel in the Modular source tree, with `--fp-mode=contract=off`; Mojo's default contracts
a*b+c into FMA.

- **GPU:** 13 kernels per PCG iteration. Dot products are a block tree plus a one-block final fold, in a fixed order.
- **CPU (`--cpu`):** `sync_parallelize` over `pot3d.jl`'s thread chunks. Dot products are summed per chunk, then in
  thread order.
- **Benchmark:** `bench_all.sh` impls `mojo-gpu` and `mojo-cpu`. 3 rounds, interleaved with `vx-cuda-blk`
  (10:34–10:37 in `results/bench_gb10_idle.txt`).
- **Load during those rounds:**
  - The small runs of rounds 1 and 2 shared the GPU with another user's job (41–49 %). Round 3 small and all
    medium runs were at 0–2 %.
  - The CPU was loaded throughout (load average ~12 on 20 cores). The mojo-cpu times are therefore pessimistic:
    standalone, small took 0.56 s.

| implementation (same rounds) | small, idle round | medium, best of 3 |
|---|---:|---:|
| Mojo GPU | 0.194 (0.150 standalone) | **4.25** |
| NESL `vx-cpp` CUDA `--fp=blocked` | 0.420 | 6.10 |
| Mojo CPU, 8 threads | 0.758 (0.586 best, contended) | 15.7 |

- **Iterations:** all Mojo runs take 832 / 2002, and the error against the analytic solution is
  3.818e-4 / 9.481e-5.
- **Energy against gfortran:** within 5.5e-15 (CPU) and 1.2e-14 (GPU) relative on small, and 3.2e-15 / 1.2e-15
  on medium. φ is within 2.6e-13 of Julia.
- **Reproducibility:** run to run, Mojo's results are bit-identical.
- **Speed:** Mojo GPU is in nvfortran's class on the medium grid (4.25 s against 4.15–4.32 s). It is 1.4× faster
  than NESL `--fp=blocked`.
- **Mojo CPU:** faster than Julia's 8 threads on small, slower on medium (15.7 s against 11.0 s); the CPU load
  makes this comparison loose.

## Profiles (GB10, small)

**Per PCG iteration.** From `--emit-stats` at eps 1e-9 minus eps 1e-4, divided by Δiterations
(`results/profile_small/per_iteration.txt`).

| mode | device kernels | of which fused | host kernels | D2H / iter | cuTile kernels (total) |
|---|---:|---:|---:|---:|---:|
| CPU `--dag=0` | 45.1 | 6.1 | 37.7 | — | — |
| CUDA `--dag=0` | 49.1 | 8.1 | 35.7 | 4.26 MB (2 vectors of 262k doubles) | 3 |
| CUDA default dag | 48.0 | 7.0 | 35.7 | 4.26 MB | 1 |

**nsys, vx-cpp CUDA** (`results/profile_small/nsys_vxcpp_stats.txt`). The GPU kernel time splits
as follows:

| kernel | share of GPU kernel time | count / time |
|---|---:|---|
| fused `vxf` programs | 72.9 % | 6867 launches, avg 33 µs |
| `k_seg_reduce_seq<double>` | 25.8 % | 2 calls, 41 ms each (the pole sums run as sequential segmented reduces) |

Memcpy time is 99.9 % D2H: 3387 copies, 203 ms.

**`VX_PROF=1` CUDA.** Ops whose results are copied to the host:

| op | calls | time | D2H copies |
|---|---:|---:|---:|
| `*` | 17581 | 11.6 s | 1672 |
| `+_REDUCE` | 3347 | 3.8 s | 1669 |

There are 50 distinct fused programs. The hottest is the 43-node `delsq` stencil body
(2.18e8 element-ops, 1.9 s).

**VCODE op mix** (`results/vc_profile_tiny.txt`, `VX_OPSTATS`). The work is about 40 element-ops
per unknown per iteration:

| function / op | element-ops |
|---|---:|
| AX | 0.18 G |
| PCG_LOOP | 0.10 G |
| BPERMUTE / `GET_NOCHECK` (about 8.3 gathers per point per iteration) | 0.09 G |
| DIST | 0.05 G |

**Julia per-kernel** (`julia_prof.jl`, small), per iteration:

| kernel | CPU 8 threads | CUDA |
|---|---:|---:|
| ax | 0.78 ms (delsq 0.46) | 0.36 ms |
| cgdot (CUBLAS dot + sync on the shared GPU) | | 0.79 ms |

## Optimisation opportunities

1. **Strict FLOAT `+_REDUCE` goes through the host.** The three dot products per iteration
   (and the one `*` feeding them) copy the 262k-element product vector to the host for a
   sequential, bit-reproducible fold. That is 2 full vectors of D2H per iteration, about 1669
   copies. On the shared GPU it is the largest single cost. `--fp=fast` removes it: D2H falls by
   64× and time per iteration by 28 %, at the price of bit-reproducibility across runtimes. A
   device-side deterministic reduce (fixed-order tree, or a sequential one-block kernel) would
   keep reproducibility without the transfer. Fusing the `*` into the reduce (a dot-product
   kernel) would also remove one materialised vector per dot.
2. **Pole sums as `k_seg_reduce_seq`.** Two segmented sums over the j=2 and j=nt−1 planes run as
   a sequential segmented reduce: 41 ms per call, 26 % of kernel time. A segmented tree reduce,
   or recognising it as a 2-segment row sum, would make this negligible.
3. **Index-vector gathers.** Each `ax` does 6 neighbour BPERMUTEs plus 2 more (pole and
   preconditioner) with stored index vectors (`GET_NOCHECK`, about 8 gathers per point). The
   indices are affine in (i,j,k) except at the seam and pole. Recognising affine or periodic
   index vectors, or rematerialising them inside the fused stencil program, would turn the
   7-point stencil into one fused kernel with no index loads. It would remove the 6 gather
   kernels and their 6 index vectors from the 49 device kernels per iteration.
4. **Host-side scalar work.** About 36 host kernels per iteration (α, β, ρ updates, convergence
   test, tail-recursion bookkeeping) each force a sync. Keeping scalar chains on the device
   (a single-thread kernel) or batching them would cut the launch overhead that dominates
   vx-fortran stdpar and vx-julia CUDA (about 110 ms/iter).
5. **Whole-DAG fusion memory growth (correctness / robustness).** With the default `--dag`, the
   iterate `x` is updated every iteration but never read inside the loop, so its lazy expression
   grows by one vector per iteration. The effects: 3.4 GB RSS at small, OOM on the K600, about
   32 GB projected at medium, and slower runs (CUDA 10.3 vs 8.2 ms/iter). The DAG should be
   forced (materialised) at tail-recursion boundaries, or when a lazy node's depth or size
   passes a threshold.
6. **Fusion targets.** With 1–3, one PCG iteration needs about 4 device kernels. Today it needs
   49 kernels, 8 of them fused. The 4 would be: fused stencil + Jacobi apply; the deterministic
   dot products; the fused x/r/p updates; and the boundary/pole fix-up.
7. **Metal fp64.** On GPUs without fp64 (Radeon 5500M), FLOAT work falls back per op with a device
   round trip: 56.8 ms/iter vs 4.3 on the CPU. Metal should route whole fp64 programs to the
   CPU backend instead of per op.
8. **Portability of results.** Host-libm calls in `vxl_math1` make macOS results differ in the
   last bits from Linux. A bundled correctly rounded libm (e.g. CORE-MATH) would make `.vc`
   output bit-identical everywhere.

## Not done / caveats

- **No runtime changes.** No runtime code (rt-cpp fusion, cuTile) was changed in this work. The
   task excluded `rt-cpp/`, `front/`, `nesljl/src`. The "after" numbers are runtime flags only.
- **`-acc`.** No separate `-acc` build was made: upstream 4.6 uses OpenMP target and stdpar, with
   only one OpenACC directive. The nvfortran GPU build uses the upstream flag set.
- **Not run.** The large case (16.7M unknowns) and the medium case for vx-fortran, vx-julia and
   vx-cpp `-dag` (the GPU runtimes were too slow on the shared GPU; dag needs too much memory).
- **TX2.** One round, small only.
- **Contended GPU.** The GB10 GPU was 93–96 % busy with other users in almost every run, so the
   GPU numbers there are not representative of an idle GB10.
- **Fortran nsys.** For comparison, `nsys` of the nvfortran GPU build on small
   (`results/profile_small/nsys_fortran_nvgpu_stats.txt`):
   - about 5 kernels per iteration: `delsq` 72 ms in total, the `cgsolve` updates, and 2 `cgdot` per iteration;
   - total GPU kernel time is about 0.2 s, against 16 s of POTFLD.

   So that run, too, was dominated by launch/sync latency on the busy shared GPU, not by
   kernel work. 3349 small D2H copies (one per dot product) also appear.
- **Mac Metal medium.** Only one round of Metal medium (680 s) is included; round 3 was still
   running at commit time.
