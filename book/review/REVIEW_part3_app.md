# Review: Case studies (ch16-ch24) and appendices A-C

Scope: `chapters/ch16_line_of_sight.tex` ... `ch24_conclusion.tex`, `appA_machines.tex`, `appB_reproduce.tex`,
`appC_cutile_phase0_trackA.tex`. All `\lstinputlisting` ranges in these chapters were opened against `src/bench/*.cpp`
and are correct (los 8-42/45-55/109-125, pdf 5-11/14-26/48-59, merit 24-34,37-40, sar 6-17/20-28/60-67,
fplan 8-33/35-65/67-73, power 16-34/36-41). All `\ref` targets in these files exist. Numbers not listed below were
recomputed from `data/results.csv` / `data/summary.txt` and agree.

Note on the book structure: `book.tex` has four parts (I machine, II "How the GPU and Its Compilers Work" = px01-px12,
III programming = ch06-ch15, IV case studies = ch16-ch24). Several chapters below still use the old three-part numbering.

## ch16_line_of_sight.tex

1. **[error]** ch16:300-303 — "A speed-up above the thread count is possible ... when the one-thread run does not
   spend all its time on a fast core; we did not pin it." Stale: the 1-thread GB10 row ran on an A725 (cpu0), and a
   pinned X925 run exists (`data/raw/spark_cpu_x925.txt`: los 1.807954 s). Fix: say the 1-thread row is an A725 core;
   on an X925 the 20-thread speed-up is 1.808/0.199 = 9.1, and the GPU is 250x one X925 core (summary.txt
   `x925/gpu 250.3`), not only 652x one A725 core (ch16:295).
2. **[gap]** ch16:328-330, 362 — the wrong TX2 result (328,169 visible cells, 5.24 s) has no source in `data/` or
   `artifacts/` (grep finds it only in this chapter). Keep the raw RESULT line of the failing run (e.g.
   `data/raw/tx2_cpu_bug.txt`) or mark the numbers as from notes. appA:254 describes the same run as "8 % fewer steps",
   also unsourced; the two chapters quote different quantities of the same event.
3. **[minor]** ch16:401 — "a function of 35 lines": `los_ray` is lines 9-42 = 34 lines (the listing 8-42 is 35 with
   the comment). Harmless; say "34" or "about 35".

## ch17_pdf.tex

1. **[error]** ch17:272-274 — "the small problem is over before the fixed costs of launch, clearing and copy-back have
   been amortized." These costs are tens of microseconds (launch+sync 4.9 us, `summary.txt` gb10 launch_sync
   2.04e5/s; memset and a 4 KB copy), about 1 % of 3.27 ms; they cannot explain a 2.3x rate change. The likely cause
   is fill: N=32768 threads / 128 = 256 blocks on 48 SMs (~5 warps/SM) with a triangular workload (block 0 has the
   longest rows), so the tail dominates. appA:396-398 gives this other explanation ("its launch covers 2^18 instead of
   2^15 rows") — contradiction. Fix: one explanation, preferably checked with ncu (achieved occupancy, SM active
   cycles spread), as done in `artifacts/gb10/ncu_fplan.txt` for fplan.
2. **[error]** ch17:293-299 — "A compiler is free to contract ... this could have happened; for this data it did not."
   Contraction did happen on the GPU: `artifacts/gb10/pdf_sm121.ptx:127-128` has `fma.rn.f32 %f12, %f6, %f6, %f11;
   fma.rn.f32 %f13, %f10, %f10, %f12;`. The correct statement: the GPU build fused the sum of squares (nvcc
   `--fmad=true` default), the CPU builds may or may not have, and the histograms still agreed.
3. **[consistency]** ch17:287-289 — "one thread is 21 times slower than one GB10 CPU thread ... against a factor of 2 to
   13 on the other kernels": these are A725 ratios. Against an X925 core the factor is 56 (summary.txt `tx2/x925 56.2`)
   and 3.7-28 on the others. Say "one A725 thread" or switch to X925 numbers (appA:285-291 already gives both).
4. **[minor]** ch17:237-241 — "a problem a hundred times larger would need 64-bit global counters": the bound is set by
   the peak bin, not the average. The peak of the distance density in a cube is ~3.4x the mean bin (estimate, not
   measured), so at 3.4e10 pairs the peak bin holds ~1.2e8 and overflows 2^32 at roughly 35x more pairs. Verify with
   `max(hist)` from the 2^18 run and restate.
5. **[minor]** ch17:267-269 — "299 times one CPU thread (975 ms)" is an A725; X925 is 365 ms -> 112x (summary.txt).

## ch18_polytopes.tex

1. **[error]** ch18:77-80 — "cutting an edge (two adjacent vertices) gives the cube." Cutting an edge off the
   tetrahedron removes 2 vertices and adds 4 (one per leaving edge): 6 vertices, 5 facets, i.e. a prism again. The
   cube has 6 facets, so it is two cuts from the simplex (by the chapter's own "each cut adds one facet"): cut an edge
   of the prism (a vertical edge) to get the cube. Fix the sentence.
2. **[error]** ch18:226 — "there is no dynamic allocation inside a kernel": CUDA has device-side `malloc`/`free` and
   `new`/`delete` since compute capability 2.0 (heap size via `cudaDeviceSetLimit(cudaLimitMallocHeapSize)`). Say it is
   slow and serializing, not absent. Same claim in ch23:17-18 ("dynamic memory, which a GPU thread does not have").
3. **[error]** ch18:182 — the sketch calls `__builtin_ctzll` inside an `HD` function. nvcc does not provide this GCC
   builtin in device code (the suite itself guards `__popcll`/`__builtin_popcountll` with `__CUDA_ARCH__`,
   `src/bench/merit.cpp:6-12`); use `__ffsll(m) - 1` under `__CUDA_ARCH__`. Unverified by compilation: compile the
   sketch with nvcc to confirm.
4. **[gap]** ch18:79-80 — "n-d-1 cuts lead from the simplex to the polytopes with n facets" implies the cut operation
   generates every simple d-polytope with n facets. Not every simple polytope is obtained by a single hyperplane cut of
   one with n-1 facets (removing a facet's hyperplane can give an unbounded or non-simple polyhedron). State it as the
   original's generation scheme, or cite the completeness result it relies on.
5. **[minor]** ch18:235 — "Such computations need exact arithmetic beyond 64 bits": unsupported for the quoted
   f-vector (74,222,295,220,91,18); say for which step (integer-relation search) and why.

## ch19_sar.tex

1. **[consistency]** ch19:327 — "among the case studies of Part~III": the case studies are Part IV (`book.tex:38`).
   (The claim itself is right: GB10/TX2 = 132.1 is the largest of los 41.2, pdf 122.8, sar 132.1, fplan 17.5, power 14.6.)
2. **[gap]** ch19:348-351 — "rate at 8192 lines within 2 % of the rate at 1024 lines, so the kernel is not limited by
   memory traffic": constant rate with size does not distinguish memory-bound from compute-bound. Use arithmetic
   instead (3.8 TFLOP/s vs 6144 x 2.418 GHz x 2 = 29.7 TFLOP/s peak, appA table; DRAM traffic ~32 MB in 2.1 ms =
   15 GB/s) or an ncu run (none for sar in `artifacts/gb10/`).
3. **[minor]** ch19:236 — "of the order of 2 log2 N butterflies per sample": forward + inverse FFT is N log2 N
   butterflies per line, i.e. log2 N = 12 per sample (each ~10 flops), not 24. The conclusion (FFT far cheaper than
   256 CMACs) stands.
4. **[minor]** ch19:288 — "input is 32 MB, the output 31 MB": input 33.5e6 B = 32 MiB, output 31.5e6 B = 30 MiB.
   Use one unit.
5. **[minor]** ch19:319 — "504 times one CPU thread (1.06 s)" is an A725; X925 0.471 s -> 224x.

## ch20_vlsi_cad.tex

Attribution check against `/Users/skoranne/GITHUB/bsc_julia/AGENTS.md` section 16 ("Measured on spark-bc08 ..."):
Table `tab:ch20gatesim` matches it exactly (1,409/1,044 cycles/s at 64 lanes; 6.9/17.9 cycles/s and 235/604 G
evaluations/s at 65,536 lanes; ai_mac_relu_stage 84,840/4,456 cycles/s at 64 lanes, 2,217/784 G at 1M lanes; 516k
nodes, 59 levels, 13.7k nodes; GPU loses below ~16k lanes). Derived check: 6.9 x 516e3 x 65536 = 2.33e11, 17.9 x ... =
6.05e11, consistent.

1. **[gap]** ch20:198-201 — "quoted from that repository's records": give the record (file and commit, e.g.
   `bsc_julia/AGENTS.md` section 16 and the `examples/gatesim/bench_gatesim.jl` output it summarizes, run in
   `~/gatesim_out` on spark-bc08) so a reader can find it. "a launch through a cached kernel object costs about
   2.4 us" (ch20:208): AGENTS.md says only "about 2.4 us each"; the "cached object (`@cuda launch=false`) vs ~22 us
   fresh" detail is in the author's session notes, not in the repository. Either add it to the repo record or drop
   "through a cached kernel object".
2. **[gap]** ch20:237-240 — "bounded by what the device can move through memory, which Chapter ch:memory measured":
   show the arithmetic, which supports it: 604e9 / 64 lanes = 9.4e9 word-evaluations/s x 24 B = 226 GB/s against the
   measured triad 239-247 GB/s (`summary.txt`).
3. **[error]** ch20:167,178 — sketch uses `blockIdx.y` for the gate index; `gridDim.y` is limited to 65,535
   (`sysinfo/spark/DQ_CUDA13_1.txt`: "Max dimension size of a grid size (x,y,z): (2147483647, 65535, 65535)"). A level
   wider than 65,535 gates (plausible for a 516k-node design) fails to launch. Swap the roles (gate in x) or loop.
4. **[minor]** ch20:242-246 — "Small levels are launch bound" is plausible (224 us/cycle at 4,456 cycles/s = ~93
   launches at 2.4 us) but the level count of ai_mac_relu_stage is not given; add it.
5. **[minor]** ch20:271-272 — conflict matrix "m words of m bits" works only for m <= 64; say so.

## ch21_floorplanning.tex

1. **[error]** ch21:248-249 — "More chains do not improve the ratio; the device was already full at 2,048." Contradicted
   by `artifacts/gb10/ncu_fplan.txt`: grid 32 blocks x 64 threads on 48 SMs, "Waves Per SM 0.03", "Achieved Occupancy
   4.16 %", "Achieved Active Warps Per SM 2.00", and ncu's own note "This kernel grid is too small to fill the available
   resources ... only 32 blocks, which is less than the GPU's 48 multiprocessors". At 2,048 chains 16 SMs are idle.
   That the rate fell at 131,072 chains (160 -> 137 M moves/s) needs another cause; a candidate is local memory
   (`fplan_sm121.ptx:23` `__local_depot0[224]`: 224 B x 131,072 = 29 MB > 24 MB L2, vs 0.46 MB at 2,048). Verify with ncu.
2. **[error]** ch21:222-237 — "Three properties of the annealer account for the difference, and they are properties of
   the algorithm, not defects of the code". The same ncu report shows the launch configuration (32 blocks < 48 SMs,
   2 warps/SM) is a first-order factor, i.e. the code. Restate; the "rarely agree" divergence claim (ch21:233) is
   unmeasured: ncu branch-efficiency / warp-execution-efficiency metrics would settle it.
3. **[error]** ch21:140-142 — "Swapping in both exchanges two blocks in the packing; swapping in one changes their
   relation". The code (`fplan.cpp:49-53`) swaps *positions* i, j in each sequence; `gp[i],gp[j]` and `gm[i],gm[j]` are
   in general four different blocks, so "swap in both" is not a block exchange. Either describe position swaps or
   change the code to swap the same two blocks in both sequences (needs the inverse permutation).
4. **[error]** ch21:259-261 — "not the factor of 50 to 100 seen for regular arithmetic": against 20 CPU threads no
   kernel reaches 50 (GB10 GPU/20 threads: merit 49.1, apsp 30.9, sar 28.1, los 27.5, collatz 20.4, matmul 16.8,
   pdf 16.1; `tab_gb10_speedup`). Say "16 to 49".
5. **[error]** ch21:240-243 — "we did not pin it to one of the fast cores": stale; X925 run exists (fplan 1.102 s,
   `spark_cpu_x925.txt`), giving 20-thread speed-up 13.7 and GPU/one-X925 = 43. The table row is already labelled
   "A725 core (GB10)" (`data/tab_fplan.tex`), so the prose contradicts its own table.

## ch22_placement.tex

Attribution check: none of the four measured figures (TX2 GPU PCG 2.4x over 4 threads at 0.5-1M unknowns; cuSPARSE
SpMV 1.5M nnz 0.24 ms; cuBLAS dot/norm/mapreduce 1-4 ms; one-element reduction 0.04 ms) appear in `bsc_julia/AGENTS.md`
sections 8 or 16 (section 8 only says `BLOCK_GPU=1` uses a CUDA PCG solver) or anywhere in the bsc_julia repository
(grep for the values finds nothing). Their only source is the author's session notes for the two hosts (JN6-TX2,
spark-bc08).

1. **[gap]** ch22:7-9, 165-169 — "The measurements quoted here are from the placer of the author's JuliaXLS repository
   ... we quote them as recorded there": there is no record in the repository. Commit the measurement scripts and
   outputs (e.g. the TX2 `solver_test.jl` run and the GB10 reduction microbenchmark) to bsc_julia or to this book's
   `artifacts/`, and cite them; otherwise mark the numbers as unarchived notes.
2. **[error]** ch22:7-8, 172-174 — "from the placer": the TX2 figure is from a standalone test of the solver
   (`cuda_backend.jl` with `PhysicalImplementation` stubbed by the first 97 lines of `analytic_placer.jl`); the full
   JuliaXLS package and block flow were not run on the TX2 (Julia 1.8.5 is below the package's 1.9 requirement). The
   GB10 figures are primitive timings, not a placer run. Say "the PCG solver of the placer" and "microbenchmarks".
3. **[consistency]** ch22:242 — "across nine years of hardware": TX2 2017 -> GB10 2025 is eight (appA:170 says "eight
   years").
4. **[minor]** ch22:204-208 — "2.4 is close to the factors ... 33.5 against 8.7 GB/s" (= 3.85x); "close" is loose.
5. **[minor]** ch22:122 — PCG step lists four vector operations (x, r, z = D^-1 r, p), "three vector updates" undercounts.

## ch23_power.tex

1. **[error]** ch23:249-252 — "one GB10 core evaluates 1.7e10 gate-patterns per second, ... at least 4 per cycle (the
   fast cores run at up to 3.9 GHz)": 1.69e10 is the A725 run (2.03 s; A725 max 2860 MHz, `sysinfo/spark/LSCPU.txt`),
   i.e. ~5.9 per cycle; the X925 run is 0.958 s = 3.59e10/s (`spark_cpu_x925.txt`), ~9 per cycle at 4.0 GHz. Pick one
   core and its clock.
2. **[error]** ch23:218-221 — "a long NAND network would settle at the fixed point p = 1 - p^2": that fixed point of
   p -> 1 - p^2 is repelling (|d/dp| = 2p = 1.236 > 1); iterates go to the 0/1 two-cycle. The simulated mean 0.6188
   near 0.618 is therefore not explained by convergence of the independence model; rephrase (e.g. with distinct
   inputs at random distances the averaged map behaves differently) or drop the claim.
3. **[gap]** ch23:259-260 — "We have not investigated the drop on the device": a testable candidate exists. Each thread
   has a 512-byte local ring (`artifacts/gb10/px02_power_sm121.ptx:22` `__local_depot0[512]`): 32,768 threads = 16 MB
   (fits the 24 MB L2), 2^20 threads = 512 MB (does not). Same mechanism as fplan above. One ncu run (L2 hit rate, DRAM
   bytes) would settle it.
4. **[error]** ch23:17-18 — "dynamic memory, which a GPU thread does not have": see ch18 item 2.
5. **[minor]** ch23:239 — "one thread 2.03 s, a factor of 109" is an A725; X925 gives 51.7 (summary.txt).
6. **[minor]** ch23:214 — "21,219.97 load units per pattern": the program divides by `words*63` (cycle boundaries),
   `power.cpp:71`; say "per cycle".

## ch24_conclusion.tex

Recomputation of `tab:ch24gen` / `fig:ch24gen` from `data/results.csv` (TX2 GPU / GB10 GPU at standard n; TX2 4 threads
/ GB10 20 threads): every time and ratio in the table and both bar series agrees to the printed rounding
(e.g. triad 24.07/3.371 = 7.14, 92.3/7.12 = 12.97; pdf 401.22/3.266 = 122.85, 5845.7/52.44 = 111.48; fplan
448.67/25.646 = 17.49, 1528.6/80.75 = 18.93). GPU range 7.1-132.1, geometric mean 35.2 (text: 35, correct); CPU range
5.0-111.5 (text: 5 to 112, correct); cuBLAS 13.855/0.433 = 32.0 (correct); pi GPU/4-thread 3.13 (TX2) and 1.19 (GB10),
correct. The table is hand-typed although `aggregate.py:3-4` claims "No number in the book is typed by hand":
generate it from aggregate.py so it cannot go stale.

1. **[error]** ch24:189-192 — Future work: "nsys and ncu ... installed on the GB10 and were not used." False:
   `artifacts/gb10/ncu_{collatz,fplan,matmul,mm_naive,mm_tiled,pi,triad}.txt`, `nsys_{apsp,sort}.txt`, and chapter
   px12_profiling use them. Same stale claim in appA:411-413 ("The profilers of the CUDA toolkit were not used").
2. **[error]** ch24:196-197 — "The single-thread runs on the GB10 were not pinned to a fast core": the X925 run exists
   and is tabulated (appA:282-283, `tab_x925.tex`). Restate as "the per-kernel tables use the A725 runs".
3. **[error]** ch24:65-70 — "Algorithms organized as many small launches (the 253 passes of the sorting network, one
   launch per pivot in Floyd--Warshall ...) are bounded by this": at the measured sizes they are not. Queued launch
   1.93 us x 253 = 0.49 ms of 16.1 ms (3 %) for sort; 2048 x 1.93 us = 3.9 ms of 49.9 ms (8 %) for apsp
   (`summary.txt` launch_queue 5.192e5/s). The sort's loss at 2^26 is its n log^2 n work, as ch24:60-61 itself says.
   Same over-claim in appA:357-359 ("the number of kernel launches" for sort).
4. **[consistency]** ch24:21-27 — "Part I ... Part II built the programming model ... Part III applied it to the case
   studies": the book has four parts; Part II is the compiler part (px01-px12), Part III programming, Part IV case studies.
5. **[consistency]** ch24:86-87 — "g++ 7.5 on the TX2 compiled into a race" asserts a cause that ch16:351-352 explicitly
   declines to assert ("We did not inspect the generated code, so we describe the symptom and not the cause"). Use
   ch16's wording.
6. **[minor]** ch24:45-49 — "Kernels that are bound by memory gain this factor of about two and no more": lower gains
   4.9 (119 vs 24.1 GB/s). Qualify ("the triad").
7. **[minor]** ch24:73-74 — "0.12 to 0.18 s on ten threads bound to the X925 cores": only 0.177991 s is in the raw data
   (`data/raw/spark_big10.txt`); 0.122 s has no RESULT line (also appA:368, from ch11:278). Archive the 0.122 s run.
8. **[minor]** ch24:35-36 — "there are no intrinsics in this book": the kernels use `__popcll`, `atomicAdd`,
   `__syncthreads`, and Part II reads PTX/SASS. Say "no SIMD intrinsics".

## appA_machines.tex

1. **[error]** appA:154 — Quadro K600 "Threads per multiprocessor: (not reported)": `sysinfo/xeon/DQ.txt` reports
   "Maximum number of threads per multiprocessor: 2048".
2. **[error]** appA:230-232 — "The triad and matrix-multiply kernels leave the result on the device": so do `lower`
   (`lower.cpp:36-41`, copy after the timed loop) and `sar` (`sar.cpp:53-57`; ch19:301-303 says so). List all four.
3. **[error]** appA:411-413 — "The profilers ... were not used": see ch24 item 1.
4. **[consistency]** appA:396-398 vs ch17:272-274 — two different explanations of the pdf rate change (see ch17 item 1).
5. **[consistency]** appA:415-416 — "two compilers nine years apart": CUDA 10.2 (2019) and 13.0 (2025) are ~6 years
   apart; the hardware is eight (appA:170). Fix the number.
6. **[gap]** appA:253-255 — "8 % fewer steps": unsourced (see ch16 item 2) and a different quantity from ch16's
   328,169 vs 371,765 visible cells (11.7 % fewer).
7. **[minor]** appA:98-99 — "A second complete run ... is kept in mac_cpu_run2_unused.txt": the file has 30 RESULT
   lines starting at apsp 8 threads, not a complete run. The quoted spread is right (10 of 27 common rows differ by
   25-77 %, max matmul 4 threads 77 %). Also `data/raw/mac_cpu.txt` concatenates run1 and run2 (86 lines); only run1 is
   used (`aggregate.py:15`) - say so or delete the merged file.
8. **[minor]** appA:32, 117-118 — "3.9 / 2.8 GHz": LSCPU says 4004 / 2860 MHz (`sysinfo/spark/LSCPU.txt:14,25`), as
   ch03:170 states. Align.
9. **[minor]** appA:290 — "largest ratios over the A57 ... (triad 6.7, ...)": triad 6.66 is below power 7.5 and
   matmul 10.9 (`summary.txt` tx2/x925); drop triad from the list.
10. **[minor]** overfull hbox 19.9 pt, appA:199-209 (the build-flags table): use `\resizebox` or `\small`/`p{}` columns.

## appB_reproduce.tex

Checked against `src/bench/Makefile`, `run_cpu.sh`, `run_gpu.sh`, `book/build.sh`, `data/aggregate.py`:
`make cpu`/`make gpu`, the `NVCC`, `NVFLAGS`, `CXX`, `CXXFLAGS`, `CUBLAS` overrides, and the `run_cpu.sh <max> <sweep>`
argument pattern all exist and match; the sweeps given (GB10 2 4 10, TX2 2, Xeon 2 4 8 12 48, Mac 2 4 16) match the
thread counts in `results.csv`; `build.sh` exists; the default sizes in `tab:appB-kernels` match the sources
(apsp 8 arcs per vertex `apsp.cpp:23`; triad work 24n).

1. **[error]** appB:169-170 — "`run_scale.sh` on the GB10 holds the arguments used for Table tab:scale": no such file in
   the repository (`find . -name 'run_scale*'` is empty). Commit it or list the arguments (they are recoverable from
   `data/raw/spark_scale_*.txt`: triad 268435456, lower 1073741824, collatz 134217728, merit 35, sort 67108864, apsp
   4096, pi 17179869184, matmul 8192, los 2048 64, pdf 262144, sar 8192, fplan 131072, power 1048576).
2. **[gap]** appB:93-125 — no commands for three runs the book depends on: the X925-pinned single-thread run
   (`taskset -c 5`, `spark_cpu_x925.txt`), the 10-thread X925 apsp runs (`spark_big10.txt`), and the scale runs. Add them.
3. **[gap]** appB:32-42 — layout omits `src/gold/` and `src/cutile_phase0_trackA/` (the source of appendix C, added
   today), plus the root `data/`, `doc/`, `examples/`. `src/Chapter4,6-10` contain only `.gitkeep`; say "empty".
4. **[gap]** appB:183 — `./julia18 --project=. julia_kernels.jl` relies on a launcher that exists only on the TX2
   (`~/jl_cuda_test/julia18`: sets an `LD_PRELOAD` shim against a JIT crash on L4T's kernel 4.9 and the CUDA paths);
   it is not in the repository. Describe or commit it. Likewise on the GB10 `julia` is `~/.juliaup/bin/julia` and
   CUDA.jl lives in the global v1.13 environment, not a project.
5. **[minor]** appB:101 — `make gpu` on the GB10 builds for the nvcc default target sm_75 (PTX JIT at first launch,
   `data/raw/compilers.txt`); state it here since all GB10 GPU numbers come from such binaries. The Makefile header
   advertises `make gpu NVCC=... ARCH=...` but no `ARCH` variable is used (`src/bench/Makefile:3`); fix the comment.
6. **[minor]** appB:136-137 — "names listed at the top of aggregate.py": the X925, big10 and scale file names are at
   lines 91-95 and 395, not at the top.
7. **[minor]** overfull hboxes: appB:4-7 (16 pt), 25-27 (32 pt, the flow figure), 70-74 (5 pt), 74-91 (67, 52, 10 pt:
   long unbreakable `\code{}` names in the src/compilers item). Use `\path`/`\url`-style breakable names or a list.

## appC_cutile_phase0_trackA.tex

Numbers: median 3.2970405 ms, mean 3.2970405, min 3.0834090, max 3.5106720, rel. error 5.883868521231071e-08,
orthogonality 4.090e-12, passed=true all match `data/raw/cutile_phase0_trackA/trackA_ref_smoke.{json,log}`; the
unit-test log is the single word "ok", matching `tests/test_kaporin_reference.py`'s `print("ok")`.

1. **[error]** appC:1-8, 46-66 — The appendix does not say plainly what was run where. Every number in it is a
   CPU/NumPy float32 run of two iterations on a 256 x 192 matrix on the development machine, which `check_env.json`
   identifies as a CUDA-less host (Python 3.9.13 built with Clang 12, torch 2.0.0 with `cuda_available: false`, no
   nvcc/ncu/nvidia-smi/triton/cuda.tile) - i.e. not any of the four machines of Appendix A, or the MacBook (not
   stated). Nothing ran on a GPU; no CuTile, Triton, WMMA or SIMT kernel was compiled or executed. The chapter title
   ("Transcripts and Runtimes") and ch. text ("reported runtimes for the Phase 0 CuTile benchmark harness") read as
   GPU results. Fix: title and first paragraph must say "CPU (NumPy) reference only; no GPU measurement"; name the
   host; say the 3.3 ms is a NumPy timing not comparable with any other number in the book.
2. **[error]** appC:86 — `--sizes 4096,8192` fails: `scripts/run_phase0_gemm.py:24-36` splits shapes on ";" and a
   two-number entry raises `ValueError("bad size")`. Use `--sizes "4096;8192"` (quoted). The same error is in
   `src/cutile_phase0_trackA/README.md`.
3. **[error]** appC:99-100 — "on sm_100, larger 128x128x64-class tiles are selected": the code selects
   `LowRankHints(128, 64, 64, num_cta_in_cga=2, occupancy=1)` (`cutile/kaporin_lowrank_cutile.py:38`), i.e.
   128x64x64. The sm_121 hints (64x64x32, cga 1, occupancy 2) match.
4. **[gap]** appC:48-66 — the correctness result is weak evidence: the input is exactly rank 16 (`--true-rank 16`) and
   the approximation rank is 32, so recovery to float32 round-off (5.9e-8) is expected; the unit test is also exact
   rank (128x96, rank 16, float64). A full-rank or noisy input would test the algorithm; state the limitation.
5. **[gap]** appC:77-82, 101 — the GPU path is unverified scaffolding (the source says "API is written for CUDA 13.1+
   cuda.tile; adjust decorator/launch names to the installed package version as needed",
   `kaporin_lowrank_cutile.py:10-11`; README "may require adjustment"). Also the GB10's driver reports CUDA 13.0
   (`sysinfo/spark/NVIDIA_SMI_2026_11_23.txt`: driver 580.178.04, "CUDA Version: 13.0"; deviceQuery runs a 13.1
   runtime on it). Whether `cuda.tile` runs on that driver is unchecked; check before promising "GB10/CUDA 13.1+".
6. **[gap]** fit — "Phase 0", "Track A", "Kaporin" (block low-rank approximation) and the "5-way GEMM comparison"
   (README cites "Yadav, Zhao, & Kumar (2026)", not cited in the book) are undefined in the book; no chapter refers to
   the appendix; it duplicates the cuBLAS/naive/tiled comparison of the matmul chapters without data. As it stands it
   is a project plan, not a measurement report like appA/appB. Recommendation: remove it from `book.tex` until the GB10
   transcripts exist (keep it in `src/cutile_phase0_trackA/README.md`), or reduce it to a half-page "planned
   experiment" note with the CPU smoke run labelled as such.
7. **[minor]** appC:17-36 — the listed tree omits `bench/__init__.py` etc. (fine), but `README.md` lists
   `bench/compare.py`, which does not exist; and `__pycache__/*.pyc` (Python 3.9) are committed under `bench/` and
   `kernels/`. Remove the pyc files; fix the README.
8. **[minor]** overfull hbox 9.0 pt, appC:63-67 (the long float literals); break or round them (the full values are
   in the listing above).

## Cross-cutting

- **A725 vs X925.** Every case-study chapter quotes "N times one CPU thread of the same chip" using the A725 row
  (ch16:295, ch17:268, ch19:319, ch21:211, ch23:239), and ch16/ch21/ch24 still say the run was not pinned. The tables
  already label the row "A725 core (GB10)". Either add the X925 factor next to each (summary.txt `x925/gpu` column:
  los 250, pdf 112, sar 224, fplan 43, power 52) or say "one A725 core" every time.
- **Part numbering.** Four parts in `book.tex`; ch19:327 and ch24:21-27 use three.
- **Profiling claimed absent but present.** ch24:189-192, appA:411-413 say ncu/nsys were not used; the artifacts exist
  and `ncu_fplan.txt` refutes ch21's "device already full" explanation. Explanations in ch17 (pdf rate), ch21 (fplan),
  ch23 (power drop) should be checked against ncu; fplan and power share a local-memory-exceeds-L2 hypothesis
  (224 B and 512 B per thread).
- **"No dynamic allocation on the GPU"** (ch18:226, ch23:17-18): wrong; device `malloc`/`new` exist.
- **External-repository numbers.** ch20's GateSim table matches bsc_julia AGENTS.md section 16; ch22's placer numbers
  have no repository record at all. Archive them (or the scripts) in the book's `artifacts/` with date and host.
- **Hand-typed numbers.** `aggregate.py` claims no number is typed by hand; tab:ch24gen, fig:ch24gen and all prose
  ratios are. They are currently correct; generate tab/fig ch24gen in aggregate.py.
- **Unarchived runs:** TX2 lost-update run (ch16, appA), apsp 0.122 s (ch24, appA), placer numbers (ch22), run_scale.sh
  (appB).

## Top 10

1. appC: state plainly that every number is a CPU/NumPy smoke run on a CUDA-less dev machine (name it), retitle, and
   either drop the appendix from the book until GB10 transcripts exist or cut it to a labelled plan; fix the
   `--sizes "4096;8192"` command and the sm_100 tile size (128x64x64).
2. ch21:248-249, 222-237: "device already full at 2,048" and "properties of the algorithm, not defects of the code" are
   contradicted by `artifacts/gb10/ncu_fplan.txt` (32 blocks < 48 SMs, 4.16 % achieved occupancy). Rewrite.
3. ch24:189-192 and appA:411-413: remove "ncu/nsys were not used" (artifacts and px12 use them); ch24:196-197 and
   ch16:303/ch21:243: remove "not pinned" (X925 run exists).
4. ch22: the placer/solver measurements have no repository record (not in AGENTS.md sections 8/16, nothing in
   bsc_julia); archive them and correct "from the placer" (TX2 = stubbed solver test; GB10 = primitive timings).
5. ch18:77-80: cutting an edge of the tetrahedron gives a prism, not the cube.
6. ch17:272-274: launch/memset/copy costs (~tens of us) cannot explain 164 -> 384 G pairs/s; reconcile with appA:396-398.
7. ch24:65-70 (and appA:357-359): launches are 3 % (sort) and 8 % (apsp) of GPU time; they do not bound these kernels.
8. ch21:259-261: "factor of 50 to 100" vs 20 CPU threads is never reached (max 49); ch21:140-142 move description is
   wrong for position swaps.
9. ch23:249-252 (A725 rate with X925 clock), ch23:218-221 (repelling fixed point), ch18:226/ch23:17-18 (device malloc
   exists), ch17:293-299 (GPU PTX does use fma.rn.f32).
10. appB: `run_scale.sh` does not exist; add commands for the X925, big10 and scale runs; list `src/cutile_phase0_trackA`
    and `src/gold`; appA:154 K600 threads/SM is 2048 in its deviceQuery; part numbering in ch19/ch24.

## Applied

Chapters built with `./one.sh`: all twelve end without errors; no overfull box above 10 pt (appA has one
of 1.2 pt; appB's seven pre-existing ones are gone). Evidence used beyond the review: `px12_ncufull_pdf.txt`
(pdf: 256 blocks, 0.44 waves, 19.47 % achieved occupancy), `px12_ncufull_sar.txt` (L1/TEX 94 %, L2 9 %),
`px12_ncufull_fplan.txt` (24.13 of 32 threads not predicated off; L2 hit 98.97 %). The px12 profiles of the
large runs (`fplan131072`, `power`) are empty error files, so the large-run hypotheses stay unverified.

ch16
1. applied (1-thread row is A725; X925 1.81 s, 20-thread gain 9.1, GPU 250x; "652x one A725 thread").
2. partially applied: numbers marked "from our notes; output not in data/raw". The raw line does not exist;
   archiving it is left for author.
3. applied ("34 lines").

ch17
1. applied: launch/clear/copy (~1 %) ruled out; explanation now fill + triangular tail, backed by
   px12_ncufull_pdf.txt for the small run (large run not profiled). appA:396-398 aligned.
2. applied (GPU PTX lines 127-128 use fma.rn.f32; histograms still agreed).
3. applied (A725 wording, plus X925 factors 56 and 3.7-28).
4. applied as qualification (peak bin sets the bound, "some tens of times larger"); max(hist) not available.
5. applied (A725; X925 365 ms, 112x).

ch18
1. applied (edge cut of tetrahedron gives a prism; edge of prism gives the cube).
2. applied (device malloc/new exist, slow and serializing).
3. applied (ctz64 helper with __ffsll under __CUDA_ARCH__). Not compiled: no nvcc on this host.
4. applied (stated as the original's generation scheme).
5. applied (f/h-vectors fit 64 bits; integer-relation search does not).

ch19
1. applied (Part IV).
2. applied (arithmetic: 1/8 of FP32 peak, ~30 GB/s DRAM; ncu sar: L1 94 %, L2 9 %).
3. applied (log2 N = 12 butterflies per sample, ~10 flops each).
4. applied (32 MiB / 30 MiB).
5. applied (A725; X925 471 ms, 224x).

ch20
1. applied (record named: AGENTS.md GateSim section, bench_gatesim.jl; "cached kernel object" dropped).
2. applied (226 GB/s vs 239-247 GB/s).
3. applied (gates looped with gridDim.y stride; launch uses min(count, 65535)).
4. applied (224 us/cycle ~ 90 launches; level count stated as not in the record).
5. applied (m <= 64).

ch21
1. applied (device not full at 2,048: 32 blocks, 4.2 % occupancy; drop at 131,072 unexplained, local-memory
   candidate 224 B/thread, 29 MB > 24 MB L2, stated as unmeasured).
2. applied (launch configuration listed first as a code factor; divergence quantified from ncu: 24.1 of 32).
3. applied (moves described as position swaps; code unchanged).
4. applied ("16 to 49" for the arithmetic kernels against 20 cores).
5. applied (A725 row; X925 1.10 s, ratio 13.7, GPU/X925 43).

ch22
1. partially applied: numbers marked as from the author's notes, not archived anywhere. Archiving the
   scripts/outputs is left for author.
2. applied (standalone solver test with the placer stubbed, full package not run on TX2; GB10 "microbenchmarks").
3. applied (eight years).
4. applied ("of the same order as, though below, ... (3.85)").
5. applied (three updates and the diagonal scaling).

ch23
1. applied (A725 1.7e10 at 2.86 GHz ~6/cycle; X925 3.6e10 at 4.0 GHz ~9/cycle).
2. applied (fixed point repelling; agreement reported as an observation).
3. applied (512 B local ring, 16 MB vs 512 MB against 24 MB L2, as an unmeasured candidate).
4. applied (cellnote: device malloc exists but slow).
5. applied (A725; X925 0.958 s, 52x).
6. applied ("per cycle (per pair of consecutive patterns)").

ch24
1. applied (profiling item rewritten; large runs not profiled).
2. applied (tables use A725 runs; X925 in tab:appA-x925).
3. applied (sort 0.5 of 16.1 ms = 3 %, apsp ~4 of 49.9 ms = 8 %; sort loses to n log^2 n).
4. applied (four parts).
5. applied (ch16 wording, cause not inspected).
6. applied (triad gains ~2; lower 4.9).
7. partially applied (0.18 s from spark_big10.txt; 0.12 s marked unarchived; archiving left for author).
8. applied ("no SIMD intrinsics").
Not done: generating tab/fig ch24gen from aggregate.py (data/ is out of scope).

appA
1. applied (K600 2048 threads/SM).
2. applied (triad, matmul, lower, sar).
3. applied (profilers used at standard sizes; large runs not).
4. applied (pdf explanation aligned with ch17).
5. applied (six years, CUDA 10.2 of 2019 vs 13.0 of 2025).
6. applied (328,169 vs 371,765 visible cells, 11.7 %, from notes).
7. applied (run2 partial, 30 lines from apsp 8 threads; mac_cpu.txt is the concatenation; tables use run1).
8. applied (4.0 / 2.86 GHz in table and text).
9. applied (triad dropped).
10. applied (\resizebox on the build table).
Also: appA:357-359 "number of kernel launches" for sort replaced (ch24 item 3); 0.12 s apsp marked unarchived.

appB
1. applied: run_scale.sh stated as GB10-only and not in the repository; its arguments listed from
   spark_scale_*.txt (20 CPU threads and the GPU, with transfer/launch lines).
2. applied (commands for the X925 taskset run and the 10-thread GOMP_CPU_AFFINITY apsp run, from ch02:152).
3. applied (src/gold, src/cutile_phase0_trackA, doc/, empty data/ and examples/, empty Chapter4,6-10).
4. applied (julia18 launcher and the GB10 global environment described; neither is in the repository).
5. applied in the text (sm_75 default + JIT; unused ARCH). The Makefile comment itself is in src/ (out of
   scope): left for author.
6. applied (CPUS/GPUS lists and the later file names).
7. applied (\allowbreak in the repository name, \resizebox on the flow figure, \sloppy on the src list).

appC
1. applied: retitled "CPU Reference Run and Planned GPU Runs"; first paragraph states CPU/NumPy only, no GPU,
   run on 25 Nov 2026 on the MacBook Pro of Appendix A (Core i9-9880H, macOS 26.5.1, Python 3.9.13; the log's
   /Users/... output path, the CPU and the Python build match this host), timing not comparable.
2. applied in the book (`--sizes "4096;8192"`). The same error in src/cutile_phase0_trackA/README.md is
   out of scope: left for author.
3. applied (128x64x64, two CTAs per cluster, occupancy 1).
4. applied (exact-rank inputs stated as a limitation).
5. applied (GPU code unverified; GB10 driver reports CUDA 13.0; cuda.tile on it unchecked).
6. left for author: defining Phase 0 / Track A / Kaporin, citing the 5-way comparison source, and whether to
   keep the appendix in book.tex (the brief forbids removing it).
7. left for author (README lists a missing bench/compare.py; committed __pycache__/*.pyc; both in src/).
8. applied (rounded values in prose; full values in the listing).
