# POT3D in Mojo (GPU)

`pot3d.mojo` is a Mojo GPU port of the POT3D validation solve. It uses the same algorithm, loop
order and per-point bodies as `../pot3d.jl`, and one kernel per `each3`/`each1` call, as in
`../pot3d_cuda.jl`. It covers the mesh (genmesh, one segment), the validation flux, the
7-point matrix, the Float32-rounded point-Jacobi preconditioner, `set_boundary_points` (radial,
pole sums, pole set), `seam`, `delsq`, PCG with `epscg=1e-9`, and the energies and error against
the analytic solution.

| file | what |
|---|---|
| `pot3d.mojo` | the program: `pot3d_mojo [--cpu [--threads T]] [--fref DIR] [--label CASE] NR NT NP [REPS]`, or `pot3d_mojo --asm` (dump PTX) |
| `BUILD.bazel` | `mojo_binary` target with `copts = ["--fp-mode=contract=off"]` |
| `pot3d_mojo.sh` | `--build` copies into `$MODULAR/max/examples/pot3d_nesl` and builds; `CASE [REPS] [flags]` or `NR NT NP [REPS] [flags]` runs in place |
| `bench_mojo.sh` | interleaved rounds of Mojo / vx-cpp GPU / Julia CUDA.jl; appends to `results/bench_mojo_<host>.txt` |
| `results/bench_mojo_spark-bc08.txt` | raw log of the runs in the table below |

```sh
./pot3d_mojo.sh --build                 # on spark: Bazel build in ~/OSS_DOWNLOADS/modular
./pot3d_mojo.sh small 2                 # best of 2 in-process solves
./bench_mojo.sh 3 "small medium"
```

## Implementation notes

- **Device layout.** The layout is column-major, as in Julia: `x_ax` is `nr*nt*np` with i
  fastest; `a` is `(nr-2)(nt-2)(np-2) x 7`. The host builds the matrix and preconditioner in
  `load_matrix!` order and uploads them once.
- **Kernels per PCG iteration: 13**, plus one 40-byte device-to-host copy and one stream sync.
  - `ax` is 6 kernels: unpack, radial, polesum, poleset, seam, delsq.
  - Each of the 2 dot products is 2 kernels: a fused `x*y` block-tree kernel with 512 blocks
    and a fixed grid stride, then a one-block tree over the 512 partials.
  - The remaining 3 are update, prec and pupdate.

  Julia CUDA.jl also runs 13 per iteration (its CUBLAS `dot` is 2 kernels). NESL vx-cpp
  `--dag=0` runs about 49 device and 36 host kernels per iteration (`../RESULTS.md`).
- **CG scalars stay on the device.** The final dot kernel stores the dot product in a scalar
  slot. Its thread 0 then computes α = rdotr/pdotap or β = rdotr/rdotr_old: the same single
  IEEE division that pot3d.jl does on the host. The host reads the slots once per iteration,
  only for the convergence test.
- **Dot-product order.** The order is fixed, so the run is bit-reproducible run to run. It
  differs from CUBLAS (Julia CUDA), from Julia's per-thread chunks, and from NESL's sequential
  fold. That is why the residual history differs at about 1e-5 relative, as between all the other
  implementations (`../RESULTS.md`, "Accuracy and stability").
- **Libm.** Mesh transcendentals (`exp`, `log`, `sin`, `cos`) call glibc through
  `external_call`, as vx-cpp does. Mojo's own `exp` is a polynomial and not the libm result.
- **Index arithmetic is Int32**, as in pot3d_cuda.jl. Kernel arguments are `Int32`, `Float64`
  and `Pointer[Float64, MutUntrackedOrigin]`.

### FMA contraction

This Mojo build **contracts by default**. Its `mojo build --help` documents
`--fp-mode contract=fast` as the default. With the plain `mojo_binary` rule, as in
`kbench/mojo`:
- The PTX had `fma.rn.f64`: 6 in `delsq`, 2 each in update, poleset and radial, and 1 each in
  dotp and pupdate.
- The aarch64 host code had `fmadd`/`fmsub` in `genmesh1`, `magnetic_energy`, `err_vs_exact`
  and `main`.

`BUILD.bazel` therefore passes `--fp-mode=contract=off`. With it, `pot3d_mojo --asm` PTX has
**0 `fma.rn.f64`**: every f64 multiply and add is emitted as `mul.rn.f64` / `add.rn.f64`, and
ptxas does not fuse ops that have an explicit rounding modifier. `objdump -d` of the host binary
shows **0 `fmadd`/`fmsub`/`fnmadd`/`fnmsub`**.

For tiny, contraction changed resid from 8.1732e-10 to 8.1651e-10, and W by 2.7e-15 relative.
The iteration count stayed the same.

Note: the header of `kbench/mojo/kb_mojo.mojo` says "Mojo does not contract a*b+c". With this
toolchain and default flags, that does not hold.

## CPU version (`--cpu`)

`pot3d_mojo --cpu --threads T` runs the same solve on the host. It follows pot3d.jl's CPU
backend:
- **each3** runs as T tasks over contiguous k ranges (Julia's static `Threads.@threads`).
- **each1** runs as T contiguous chunks `t*n/T .. (t+1)*n/T`.
- **cgdot** sums each chunk sequentially and adds the T partials in task order. With `T=8` these
  are the same chunks and the same order as `julia -t 8 pot3d.jl`.
- With `T=1`, every dot product is a strict sequential fold. The tiny residual is then
  8.169114952198976e-10, the NESL value to all printed digits.
- Tasks run with `max.algorithm.sync_parallelize`, on one `DeviceContext.cpu()` that the solver
  keeps. Creating a CPU context per call (the default when none is passed) cost about 50–100 µs
  per call and made tiny 4× slower.
- The build is the same, `--fp-mode=contract=off`: the host binary has no `fmadd`/`fmsub`.

`--fref DIR` compares with a Fortran run directory, as `pot3d.jl --fref` does. It prints
`compare_fortran CASE max_rel_phi=... history_points=... max_rel_resid_hist=...
fortran_iters=... rel_dWr=... rel_dWt=... rel_dWp=... rel_dW=...` against `phi_solved.h5`
(raw) and `pot3d.out`. `bench_all.sh` has the impls `mojo-cpu` and `mojo-gpu`, which pass
`--fref` with the gfortran 1-rank run in `~/pot3d_runs`.

**Accuracy against gfortran, 1 rank** (from the `compare_fortran` lines):

| impl | case | iters | err vs analytic | max_rel_phi | rel_dW | max of rel_dWr/t/p |
|---|---|---:|---:|---:|---:|---:|
| mojo-cpu | small | 832 | 3.818e-4 | 2.6e-13 | 5.5e-15 | 1.9e-14 |
| mojo-cpu | medium | 2002 | 9.481e-5 | 8.2e-14 | 3.2e-15 | 2.1e-14 |
| mojo-gpu | small | 832 | 3.818e-4 | 2.6e-13 | 1.2e-14 | 1.5e-14 |
| mojo-gpu | medium | 2002 | 9.481e-5 | 8.3e-14 | 1.2e-15 | 1.5e-14 |

**Timings.** `HOSTTAG=gb10_idle ./bench_all.sh 3 "small medium" "mojo-cpu mojo-gpu
vx-cuda-blk"`, run in `~/nesl-opt/workloads/pot3d`; best of 3 rounds, solve seconds.

| impl | small [s] | medium [s] |
|---|---:|---:|
| mojo-cpu (8 tasks) | 0.586 | 15.72 |
| mojo-gpu | 0.189 | 4.250 |
| vx-cuda-blk | 0.420 | 6.096 |

Conditions:
- **GPU at small.** Before the timed rounds the GPU was at 0 %. During the small runs of rounds
  1 and 2, another user's job held it at 41–49 %: `pre_util=45/47`, and vx's `gpu_util=41/45`
  and `49/49`. Only round 3 small was idle. The medium runs were at 0–2 %.
- **CPU load.** The host load average was about 12 on 20 cores (other users' julia and Lean
  jobs). This depresses mojo-cpu: small ranged 0.59–1.28 s, medium 15.7–19.0 s.
  - The same binary gave 0.56 s on small when run standalone just before.
  - For comparison, the earlier `gb10_idle` rows have jl-cpu (8 threads) at 0.87 s small and
    11.0 s medium.

## Correctness (spark-bc08, GB10)

**Iterations** match pot3d.jl and NESL in every case: tiny 330, small 832, medium 2002.

**Energies.** Relative differences of Mojo against two references:
- Julia CPU: `julia -t 8 pot3d.jl CASE`, which prints 17 significant digits.
- NESL: `vx-cpp --backend=gpu`, which prints 15 significant digits.

| case | W (Mojo) | max rel. diff of Wr, Wt, Wp, W vs Julia CPU | vs NESL vx-cpp GPU | err vs analytic |
|---|---|---:|---:|---:|
| tiny | 3.9397448671678847 | 2.3e-14 | 1.1e-14 | 1.550e-3 |
| small | 3.925456455515936 | 1.3e-14 | 3.6e-15 | 3.818e-4 |
| medium | 3.9218941944749943 | 2.1e-14 | 8.8e-15 | 9.481e-5 |

So the energies agree to **≤ 2.3e-14 relative**, far inside the 1e-9 requirement. Against the
gfortran 1-rank W in `../RESULTS.md` the difference is 1.2e-14 (small) and 1.3e-15 (medium).

**Final residual.**

| case | Mojo | NESL | Julia CPU |
|---|---|---|---|
| small | 9.64516e-10 | 9.64520e-10 | 9.64504e-10 |
| medium | 9.92136e-10 | 9.92150e-10 | 9.92139e-10 |

The differences are in the 5th digit, from the dot-product summation order.

**Reproducibility.** The Mojo results are bit-identical across runs and across the two kernel
versions below.

## Timings (spark-bc08, GB10, best of 3 interleaved rounds)

Each implementation's timer:
- **Mojo `solve_s`** times `potfld`: fill, boundary, rhs, PCG, unpack, boundary, and a device
  sync. This is exactly the region `pot3d.jl` times. Mojo's `pcg_s` times only `cgsolve`, which
  matches the timer in `pot3d.nesl`. It is 0.1–2 ms shorter.
- **NESL `solve_s`** is the program's `time(...)` around `cgsolve` plus `sum(x)`: the 8th
  result value, as `../vx_summary.py` reads it.
- **Julia** reports the best of 2 in-process repetitions (`--reps 2`, as `../bench_all.sh`), so
  CUDA.jl JIT is excluded. Mojo also runs 2 in-process repetitions. Its first repetition is at
  most 4 % slower, from first kernel launches; the kernels themselves are compiled ahead of time.

Commands: `pot3d_mojo.sh CASE 2`; `vx-cpp --backend=gpu -m 2000000000 vc/pot3d_CASE.vc`;
`julia -t 8 pot3d.jl CASE --gpu --reps 2`.

| impl | small [s] | ms/iter | medium [s] | ms/iter | GPU util before runs (other users) |
|---|---:|---:|---:|---:|---|
| **Mojo GPU** (`pcg_s`) | **0.150** (0.149) | 0.180 | **4.225** (4.223) | 2.110 | 0 % |
| NESL vx-cpp `--backend=gpu` | 0.594 | 0.714 | 10.22 | 5.104 | 0–2 % (one non-best run at 16 %) |
| Julia CUDA.jl | 0.159 | 0.191 | 4.728 | 2.362 | 0 % |

The GPU was idle (0–2 %) before every run. The `gpu_util` that Julia prints itself (30–69 % at
small) is measured during and after its own run, not from other users.

**Run-to-run spread.**
- Small: Mojo 0.149–0.175 s, Julia 0.159–0.183 s, NESL 0.594–0.610 s.
- Medium: Mojo 4.22–4.25 s, Julia 4.73–5.26 s, NESL 10.2–11.0 s.

**Earlier interleaved bench (3 rounds).** This used the first kernel version, with the same
arithmetic: per-thread α/β division and Int64 index math.

| impl | small [s] | medium [s] |
|---|---:|---:|
| Mojo | 0.163 | 4.180 |
| NESL | 0.588 | 10.05 |
| Julia | 0.138 | 4.706 |

**Summary.**
- On small, Mojo and Julia CUDA.jl are within noise of each other (≈0.15 s).
- On medium, Mojo is 1.12× faster than Julia CUDA.jl.
- On both, Mojo is 2.4–4× faster than vx-cpp GPU.

### Where the time goes (nsys, final version, one solve)

| kernel | small: avg µs | small: share | medium: avg µs | medium: share |
|---|---:|---:|---:|---:|
| delsq | 51.6 | 34.5 % | 681 | 33.2 % |
| update (x, r, ap) | 14.8 | 9.8 % | 470 | 22.9 % |
| dotp (×2) | 9.2 | 12.3 % | 135 | 13.1 % |
| prec | 10.0 | 6.7 % | 222 | 10.8 % |
| pupdate | 5.3 | 3.5 % | 168 | 8.2 % |
| unpack | 9.8 | 6.5 % | 128 | 6.2 % |
| polesum | 27.0 | 18.0 % | 69 | 3.4 % |
| radial, poleset, seam, dotf | 10 together | 8.7 % | 41 together | 2.2 % |

**Medium is memory-bandwidth bound.** Kernel time is 4.11 s of the 4.19 s solve. One iteration
moves about 470 MB:
- delsq: 9 vectors;
- update: 7;
- prec: 3;
- pupdate: 3;
- unpack: 2;
- the 2 dots: 4.

At 2.05 ms of kernel time per iteration that is about 230 GB/s. Per kernel: delsq 222 GB/s,
update 250 GB/s, dotp 250 GB/s. This is close to the GB10's LPDDR5X bandwidth.

**Small: the GPU runs 0.150 ms of kernels per iteration.** Launch and sync overhead is small:
`cuLaunchKernelEx` takes about 2 µs, and the per-iteration sync waits on the GPU.
- Two kernels take most of the time:
  - **polesum**: 34 threads, each a sequential 128-step fold, kept for fidelity to pot3d.jl's
    summation order. It is latency bound and takes 18 % of the time.
  - **delsq**: it reads 9 vectors (19 MB) per call.
- Compared with Julia's kernels (nsys of `pot3d.jl small --gpu`): Julia's delsq is 49 µs and
  its polesum 15 µs; Mojo's are 52 µs and 27 µs. The other elementwise kernels are equal or
  faster in Mojo, now that α/β are computed once per iteration rather than per thread.
  - In the first version, every thread divided two device scalars. pupdate took 15.5 µs and
    update 23.5 µs, against 5.3 and 14.8 µs now.

**Next optimisations** (not done, to keep pot3d.jl's structure):
- Fuse unpack + boundary + seam + delsq into the stencil.
- Fuse prec into update.
- Compute the pole sums as a tree.
- Fuse the r·z dot into update/prec.

Together these would cut medium traffic by about a third.

## Caveats

- The GB10 GPU was idle in these runs. RESULTS.md's GB10 GPU numbers were taken at 93–96 %
  utilisation by other users and are not comparable to this table.
- The NESL command is the one in the current tree: `--backend=gpu -m 2000000000`, with the
  default DAG mode of the optimal whole-DAG partition commit. RESULTS.md used
  `--backend=cuda --dag=0`.
- Versions:
  - Mojo/MAX: Modular source checkout `0308bd254f`, built in its default Bazel configuration
    (`mojo_host_platform-dbg` output directory).
  - Driver: 580.178.04.
  - Julia: 1.13.4.
