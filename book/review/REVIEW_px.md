# Review: Part "How the GPU and Its Compilers Work" (px01-px12)

Scope: `book/chapters/px01_execution.tex` ... `px12_profiling.tex`, checked against `artifacts/gb10/`, `artifacts/tx2/`,
`data/`, `sysinfo/`, `../src/compilers/`, `book.log`. Book not edited.

Severity counts (approx., all chapters): **[error] 45, [gap] 48, [consistency] 12, [minor] 60.**

## Chapter labels (undefined references)

All 11 undefined references in `book.log` (lines 1490-2687) are in this part. The labels defined are
`ch:device-memory` (px02:1), `ch:fortran-gpu` (px08:1), `ch:cxx-gpu` (px09:1), `ch:openmp-openacc` (px10:1).
Every other `\ref` in px01-px12 resolves (checked against all `\label{}` in `chapters/`; `ch:iso` exists in ch12:2).

| File:line | Wrong label | Should be |
|---|---|---|
| px01_execution.tex:14 | `ch:devmem` | `ch:device-memory` |
| px01_execution.tex:601 | `ch:fortran` | `ch:fortran-gpu` |
| px01_execution.tex:602 | `ch:openmp` | `ch:openmp-openacc` |
| px03_nvcc_pipeline.tex:527 | `ch:devmem` | `ch:device-memory` |
| px04_ptx.tex:245 | `ch:devmem` | `ch:device-memory` |
| px06_llvm_ir.tex:708 | `ch:fortran` | `ch:fortran-gpu` |
| px11_interop.tex:5 | `ch:fortran` | `ch:fortran-gpu` |
| px11_interop.tex:6 | `ch:cxx` | `ch:cxx-gpu` |
| px11_interop.tex:7 | `ch:openmp` | `ch:openmp-openacc` |
| px11_interop.tex:308 | `ch:devmem` | `ch:device-memory` |
| px11_interop.tex:1385 | `ch:openmp` | `ch:openmp-openacc` |

Fix: change the four `\label`s (one edit each) or the 11 `\ref`s. Changing the labels is fewer edits, but check first that no
other part uses the long forms (none found by grep).

## Endings of the long chapters and the 08:42 outage

- px01, px03, px04, px06, px07, px11 all end with `\section{Summary}` + `\section{Exercises}` and a closed `enumerate`.
  None has a TODO/FIXME or a half-finished section. Every `\ref{fig:..}` has a drawn figure, and every `\lstinputlisting` file exists.
  (px03:667 "placeholder" is prose about `__nvvm_reflect`, not a placeholder.) px11 puts "Experiment (e)" (l.1033) before
  "Experiment (d)" (l.1070) **[minor]**.
- 08:42 cutoff: the artifact *file mtimes* are copy times, so they prove nothing. The only run times in artifact contents are these:
  `px08_gpu_session.txt` (08:33-08:42), `px11_session_log.txt` (08:25-08:37, interactive runs), `px03_extracted_sizes.txt`
  (`ls` times 08:36-08:37), `tx2/px03_tx2_firstlaunch.txt` (TX2, 08:38). The px11 scripted run (`px11_sgemm/mix/threads/ccall.txt`)
  is said to come "later" than 08:37, so it must have fit into 08:37-08:42 alongside the px08 session. That is plausible but
  undocumented. No chapter quotes an `omp_tasks` GPU result. GB10 numbers with **no artifact at all** (so whether they predate 08:42
  cannot be established): px03 first-launch rows 3/4/7/8, the CUDA_CACHE_PATH experiment and related numbers (px03 finding 2);
  px11's OpenACC/cuBLAS stream at 2^26/4096, "2 of 3 correct", the gfortran control, the CUDA 13.1 sm_121 build and the "error 999" quote;
  px02 managed-memory prose (the program was never run; `px02_access_gb10.txt` says so); px09 stdpar/Thrust/transform/limits behaviour.

## px01_execution.tex

Endings: Summary (l.1572) and Exercises (l.1624) complete; no TODO, no half-finished section. All `\lstinputlisting` files exist; all figures referenced in the text are drawn. Unresolved refs other than the known ch:devmem/ch:fortran/ch:openmp: none. Every measured GPU number in the chapter was checked against an artifact and matches (launch costs, both sweeps, occupancy experiment, ncu tables, divergence, collatz lane-steps, pi/fplan cycle counts). None of them needs a run after 08:42 on 2026-11-24.

1. **[error]** l.145, l.152, l.163-167, l.833-838: the chapter treats "Total number of registers available per block" (sysinfo/tx2/DQ.txt:21 = 32768) as the size of the TX2's register file. That leads to "16 registers per thread at full occupancy", "the GB10 has ... twice the registers" and "a 38-register kernel in blocks of 256 would be limited to 3 blocks, 37.5 %". But 32768 is the per-block limit of compute capability 6.2. The per-SM register file of cc 6.2 is 64K, the same as the GB10 (CUDA Programming Guide, compute-capability table: per-block 32K for 5.3/6.2, per-SM 64K). Fix: row "Registers per thread at full occupancy" becomes 32 for the TX2; drop "twice the registers"; redo the l.836-838 example (65536/9728 gives 6 blocks, 48 of 64 warps, 75 %); the caption "arithmetic on those lines" must say the per-SM value is not in the device query.
2. **[error]** l.152, l.167, l.813-817, l.841-843: "42.7 registers per thread at full occupancy" ignores register allocation granularity. The artifacts show the rule that l.816 says is unstated: per-thread counts are rounded up to a multiple of 8 (256 per warp). ncu_pi.txt has 30 regs, 128 threads, Block Limit Registers 16 = 65536/(32x128). ncu_mm_naive.txt has 38 regs giving 6 = floor(65536/(40x256)). ncu_fplan.txt and ncu_mm_tiled.txt have 40 regs and still fill the SM, but a 41-register kernel would not. So the real ceiling is 40, and `fplan`/`mm_tiled` sit exactly on it rather than "below". Fix: give 40 (rounded allocation) and state the rule.
3. **[gap]** l.1006-1013 (measured box) and the caption at l.909: the text says the program was run 14 times and that "the first two columns were stable between runs". artifacts/gb10/px01_execution_occupancy.txt keeps only the minimum over the 14 runs, so the stability claim cannot be checked. Fix: keep the per-run file, or drop the claim.
4. **[minor]** l.1553-1557: "the hardware then performs the 32 updates one after another" for same-address atomics within a warp. Current nvcc/ptxas may aggregate warp-uniform atomics, so the serial order is not guaranteed as described, and no artifact supports it. Fix: say "serialized, or combined, per address", or measure it.
5. **[minor]** l.497: "the TX2 moves by 7 % over the whole range". From compilers.txt, 0.0961/0.0890 = 1.080, i.e. 8 %.
6. **[minor]** l.1336-1337: "ten years ... apart": Pascal (TX2, 2017) to GB10 (2025) is 8-9 years.
7. **[minor]** l.1092: "131072 blocks pass through each SM in 455 waves". Waves are counted for the whole device (131072/288). Reword to "the grid passes in 455 waves".
8. **[minor]** Labels sec:px01-launch, sec:px01-sched, sec:px01-sync and fig:px01-gran are never referenced; the granularity figure is not cited in the text (l.674 cites only the table).
9. **[minor]** Overfull boxes (book.log, chapter line numbers): 14.5pt at l.372-377, 35.4pt at l.847-851 (long `\compsrc/px01_execution_occupancy.cpp` path), 9.2pt at l.1390-1404 (table tab:px01-collatz).


## px02_device_memory.tex

All 75 lines are generic: no number from the measurements appears in the chapter. Paths below are relative to `book/` unless they start with `src/`.

1. **[gap]** Whole chapter: the GB10 run of `px02_devmem_access.cu` exists with four batches and a minimum table (`artifacts/gb10/px02_access_gb10.txt`), and none of it is quoted. The chapter has no table, no figure and no `measured` box.
   Fix: build a table from the "minimum over batches A-D" block of that file (values in the table below).
2. **[error]** px02:56-66 describes what `px02_devmem_managed.cu` measures ("It times host fill, optional prefetch, first GPU use ..."), and the text reads as if it reports results. The program was never run.
   Evidence: `px02_access_gb10.txt` header: "The GPU became unavailable ... before quiet runs, the managed-memory program px02_devmem_managed.cu and the Nsight Compute memory sections could be collected."
   Fix: say that it was not run, or use the managed-memory numbers that do exist. Those are in `data/raw/compilers.txt` lines 21-29 (`memkinds.cpp`):
   - GB10 managed: first device use 0.1408 s, kernel 4.98 ms, host touch 0.142 ms.
   - GB10 device memory: kernel 3.34 ms; download 51.6 ms pageable, 4.5 ms pinned.
   - GB10 mapped (zero copy): kernel 3.74 ms.
   - TX2: managed 40.8 ms against device 18.8 ms.
   px11:318-330 already quotes the GB10 values. Either move them here, or reference them with `\ref{sec:...}`.
3. **[error]** px02:62-66 ("Prefetch and cudaMemAdvise can reduce page faults ... first-use timing exposes migration overhead") has no measurement on any machine.
   Fix: mark it as expectation, or drop it.
4. **[error]** px02:15, `linerange={47-60}` of `px02_devmem_access.cu` starts at the closing `}` of `gather_k`, so the stride kernel the prose introduces (lines 44-46) is not shown. The range ends on `struct Particle`.
   Fix: `linerange={44-58}`.
5. **[error]** px02:12 says `y[i] = x[o + i*stride]`. The code (line 46) is `y[i] = x[i * stride]`. The offset experiment passes `x + o` with stride 1 (lines 228-231), and the chapter never mentions it.
   Fix: correct the formula and describe the offset runs. Offsets 1/8/16 elements give 0.000595 / 0.000586 / 0.000549 s, against stride 1 at 0.000561 s: misalignment costs nothing measurable.
6. **[error]** px02:30, `linerange={68-80}` begins at the `}` that closes `soa_one_k`. It omits the `Particle` struct (line 60) and the 2-of-8-field kernels `aos_one_k` / `soa_one_k` (61-67), and ends inside the histogram section (`#define PER`).
   Fix: `linerange={60-78}`.
7. **[error]** px02:40, `linerange={90-107}` shows `hist_shared_k`, `unit_float` and `pair_bin`. It does not show `hist_global_k` (85-89), which is the comparison the prose describes, and it shows no pdf kernel.
   Fix: `85-100`, and list the pdf kernels separately if they are wanted.
8. **[error]** px02:17-20 says larger strides reduce bandwidth, which implies a monotonic loss. The measurements are not monotonic. Minimum times (s) over batches A-D:

   | stride | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
   |---|---|---|---|---|---|---|---|
   | time (s) | 0.000561 | 0.000822 | 0.001369 | 0.002458 | 0.004637 | 0.003624 | 0.004018 |

   Stride 16 is the slowest. Effective rates:
   - Stride 1: 2^24 reads of 4 B plus the same amount written is 128 MB in 0.561 ms, about 239 GB/s. That equals the suite triad's 238.9 GB/s (`data/summary.txt`).
   - Stride 16: one 32 B sector per load gives 512+64 MB in 4.637 ms, about 124 GB/s.

   Fix: show the curve and explain the turnover past stride 8, where each lane already touches its own sector. The explanation is unverified; Nsight Compute sector counts would settle it, and they were not collected.
9. **[gap]** "Random gathers show the cost" (px02:20) gives no number. Measured: 64 MB range 0.004505 s, 4 GB range 0.005609 s, index computation only 0.000345 s. A gather over 4 GB costs 10x stride 1.
10. **[gap]** px02:25-33 gives no AoS/SoA numbers. Measured:
    - 2 of 8 fields: AoS 0.005818 s, SoA 0.000823 s (7.1x).
    - 6 of 8 fields: AoS 0.005864 s, SoA 0.002639 s (2.2x).

    The 2-of-8 ratio is close to the 32/8 bytes moved, and that should be said.
11. **[gap]** px02:42-44 gives no histogram or pdf numbers. Measured:
    - uniform bytes: global 0.014781 s, shared 0.000490 s (30x).
    - one value: global 0.030472 s, shared 0.000489 s (62x).
    - pdf: global 0.154950 s, shared 0.003370 s (46x).

    Shared memory makes contention invisible: one_value and uniform take the same time with shared bins.
12. **[gap]** px02:48-52 (ring) gives no numbers. Measured:
    - local 0.020522 s, shared 0.004127 s (5.0x faster than local).
    - global interleaved 0.022576 s, global per-thread 0.079556 s (19x slower than shared).

    The PTX artifacts show the local array as `.local .align 16 .b8 __local_depot13[512]` (`px02_devmem_access_sm121.ptx:1796`; and `px02_power_sm121.ptx:22` for `power.cpp` itself). `px05_sass_resusage.txt` reports `STACK:512` for `power_k`.
    Fix: tie the "local" case to `power.cpp` with these artifacts.
13. **[gap]** The `table` experiment (constant / global / shared, lines 175-200 of the source) is not mentioned at all. It has the most counter-intuitive result in the file: constant 0.016502 s, global 0.000635 s, shared 0.000632 s. Constant memory is 26x slower, because lanes read divergent addresses from the constant cache and the reads serialise.
    Fix: add a section on it. It also corrects the common "constant memory is fast" belief.
14. **[gap]** Noise. Within the same file, stride 1 ranges from 0.003268 s (batch A) to 0.000561 s (batch B), a factor of 5.8. The batch-C medians are 2-5x the best values. The header says up to five other compute processes shared the GPU.
    Fix: the chapter must state that the numbers are minima under contention and that quiet runs were never taken.
15. **[gap]** The one Nsight Compute profile of `triad_gpu` (same file, last block) is unused: Mem Busy 11.63 %, Max Bandwidth 9.25 %, L2 hit 0.02 %, SM clock 1.06 GHz. It was taken under load and contradicts the 239 GB/s triad, so it is either evidence of contention or not usable. Say which, or drop it.
16. **[consistency]** Promises made elsewhere are not kept:
    - px11:306-308: "a `cudaMalloc` address is not mapped into the host process (Chapter devmem)". px02 does not say this.
    - px04:245: "Chapter devmem describes the memories themselves". px02 has no description of the state spaces (global, shared, local, constant, L1/L2, 128 B lines / 32 B sectors).
    - px03:527: whether a pointer "means anything on the device depends on where it points (Chapter devmem)". px02 is silent on this.

    All of these also reference the undefined label `ch:devmem` (the file defines `ch:device-memory`).
17. **[minor]** px02:70-71: "do not share the same access path or cache behavior" is vague and unsupported. The mapped (zero-copy) kernel at 3.74 ms against 3.34 ms device (`compilers.txt`) is the evidence that could make it concrete.
18. **[minor]** book.log: Overfull \hbox 47.7pt at px02 lines 3-8, caused by the `src/compilers/px02_devmem_access.cu` path.
19. **[minor]** No TX2 run of `px02_devmem_access` exists, although the source has a TX2 build line and a `PX02_SMALL` mode. The chapter should not imply results for other "GPU machines" (px02:68 section title).

### Unused artifacts (px02)

| Artifact | Content / key numbers |
|---|---|
| `artifacts/gb10/px02_access_gb10.txt` | 4 batches of all 30 experiments plus minima (values in items 5-13); ncu triad profile under load |
| `artifacts/gb10/px02_devmem_access_sm121.ptx` (4254 lines) | entries for all 20 kernels; `__local_depot13[512]` in `ring_local_k`; `hist_global_k` vs `hist_shared_k` atomics (`atom.global` vs `atom.shared`) |
| `artifacts/gb10/px02_power_sm121.ptx` (812 lines) | `power.cpp` window as `.local` `__local_depot0[512]`, `st.local.v2.u64` stores |
| `data/raw/compilers.txt:21-29` (`memkinds.cpp`) | managed / pinned / pageable / mapped on GB10 and TX2 (item 2) |
| `artifacts/gb10/px05_sass_resusage.txt` | `power_k` STACK:512, `fplan_k` STACK:224 (sm_121) / 240 (sm_75), LOCAL:0 everywhere |
| `src/compilers/px02_devmem_managed.cu` | never run (no artifact) |

### Outline of a full chapter (px02)

1. The memories of the device: global, L2, L1/shared, local, constant, registers; line and sector size. Point to px04's state-space figure rather than redrawing it.
2. Coalescing: the stride and offset table with GB/s, using batch minima and medians.
3. Gathers: 64 MB against 4 GB range, and the index-only control.
4. Layout: AoS/SoA at 2 and 6 of 8 fields, with the bytes-moved model.
5. Atomics: global vs shared histogram (uniform and one-value), pdf 46x. Reference `pdf.cpp`.
6. Local vs shared vs global scratch: ring, tied to `power.cpp` with its PTX `.local` and `STACK:512`.
7. Constant memory with divergent indices: the table experiment, 26x.
8. Host-visible memory on the GB10: pageable / pinned / managed / mapped from `memkinds` (the numbers now in px11). The `px02_devmem_managed` breakdown goes in an exercise or a "not measured" note.
9. Measurement caveats: contention and the spread of times.

Avoid repeating px01 (occupancy and latency hiding) and px04 (state-space syntax).


## px03_nvcc_pipeline.tex

Endings: Summary (l.1468) and Exercises (l.1529) complete; no TODO. Every listing file exists. The label sec:px03-ptxcmp exists. The 08:42 outage is acknowledged honestly at l.1176-1179. GB10 activity visible in artifacts is at 08:36-08:37 (`ls` times inside px03_extracted_sizes.txt) and 08:38 on the TX2 (px03_tx2_firstlaunch.txt). Checked and correct: the dry run (31 lines, 13 commands), the `--time` table (every minimum and sum: 544.3 / 685.0 / 662.5), the fat-binary sizes, res-usage, cubin sections, instruction counts 352/736, the fatbin header words (0xec0 = 3776 = 474x8-16), the stub and macros, the ptx line counts, the steady-state table, and the TX2 start-up table.

1. **[error]** l.1429-1433: "holds exactly one cubin and no PTX: after a device link there is no PTX to keep, so a program linked this way for the default target would have no kernel image for the GB10 at all. With separate compilation the choice of -arch is not optional." This is contradicted by artifacts/gb10/px03_dc_all_listing.txt, the `-lelf -lptx` listing of px03_dc: three sm_75 cubins **and two PTX files** (px03_dc.1.sm_75.ptx, px03_dc.2.sm_75.ptx). "prints poly(3) = 16" has no artifact. Since the binary is sm_75-only plus PTX, it ran (if it ran) through JIT of relocatable PTX. Fix: rewrite the paragraph from the listing; if the claim of no kernel image is wanted, demonstrate it.
2. **[gap]** Table tab:px03-first, l.928-949, rows 3, 4, 7 and 8 ("PTX only", `code=sm_121` from compute_75, and both EAGER rows), plus the text that rests on them (l.982-984, l.1034-1045, Summary 8, the figures fig:px03-first and fig:px03-timeline): artifacts/gb10/firstlaunch.txt holds only the sm75 cache-off, sm75 cache-on and sm121 runs (rows 1, 2, 5, 6). The caption admits "the others from the runs of this chapter", but no file holds them. The same goes for the CUDA_CACHE_PATH experiment (l.1001-1008: 23.9 / 0.40 / 9.6 ms, `index` 32 B, `f/2/e5b85ecf7bbf60` 48,942 B), the user cache of 315 entries / 1,002 MB (l.1009), "first launch 1 ms, second < 1 us" for the sm_75-only build (l.787-788), the "no kernel image" output (l.782), and "39.7 MB library of driver version 580" (l.912). The TX2 equivalents all exist (px03_tx2_firstlaunch.txt), so the omission is specific to the GB10. Fix: add the GB10 logs, or mark these numbers as not preserved. Whether they predate 08:42 cannot be established.
3. **[error]** l.1153-1156 and l.1233-1234: the argument that the differences "cannot be attributed to the compiler" uses `sort`'s 4.9 % run-to-run spread for every kernel. The per-kernel spread in the same table is far smaller: apsp -0.2 % run-to-run against +4.2 % for sm_121, and matmul naive -0.1 % against +3.8 %. So "3.8 % slower ... which is inside the noise" (l.1233) is not supported by the table. The sm_121 build appears genuinely slower for apsp and naive matmul. Fix: compare each kernel with its own spread; list apsp and naive as possible regressions; soften Summary 9 ("thirteen of fifteen within the spread").
4. **[error]** l.1310: "The TX2 runs CUDA 10.2, eight major versions older". 10.2 to 13.0 is three major versions.
5. **[consistency]** Table tab:px03-flags l.1272: fplan `-O3` gives 2,511 PTX lines, while tab:px03-ptxlines l.1222, l.373, artifacts/gb10/fplan_sm75.ptx (`wc -l` 2508) and compilers.txt:12 all give 2,508. The whole tab:px03-flags (all eight option sets, the "-O0 byte for byte identical" claim at l.1285-1287, and the -G dry-run flags at l.1299-1300) has no artifact. Fix: add the PTX files or counts to artifacts and reconcile 2,511 with 2,508.
6. **[gap]** l.651-656 and Summary 5: libdevice.10.bc "464,132 bytes", "567 functions of which 352 are defined, 349 ... begin with __nv_" has no saved output. Also, src/compilers/px03_libdevice_dump.jl counts `__nv_` names over *all* functions (`count(... , fs)`), not over the defined ones, so "349 of the defined ones" is not what the script prints. Fix: save the script output; fix the wording or the script.
7. **[gap]** l.1461-1463: "the disassembly of the -dlto executable contains a single function ... no CALL" has no artifact (px03_dc_sass.txt is the non-LTO build). Also l.1453 "the object files carry NVVM IR in place of machine code": px03_dc_lto_listing.txt lines 1-9 show the -dlto object also carries a PTX image (`ptxasOptions = --compile-only`). Fix: add the LTO SASS and mention the PTX image.
8. **[minor]** l.117 (figure) and l.1477-1478: "host path: __CUDA_ARCH__ undefined". Dry-run line 26 (the host `gcc -c`) is passed `-D__CUDA_ARCH__=750` (px03_nvcc_dryrun.txt:26). It matters only for headers included by the stub (crt/host_runtime.h, fatbin.c), but the statement is literally false for that command. Fix: qualify it to the preprocessing pass.
9. **[minor]** l.160: "24,102 and 27,190 lines" for the two .ii files has no artifact. l.298: the ldd list and l.619-620 (libnvidia-nvvm70.so.4) are not in px03 artifacts either. Mark them or add the files.
10. **[minor]** l.765-766: "the 3,096-byte PTX of pi" is the `nvcc -ptx` file (artifacts/gb10/pi_sm75.ptx). The PTX actually embedded and extracted is 2,762 bytes (px03_extracted_sizes.txt). Use 2,762 when comparing against the 1,112-byte container.
11. **[minor]** l.1372-1377: "the Cortex-A57 of the TX2 needs six times longer for it than the GB10's CPU" credits the 0.15 s vs 23 ms gap to the CPU alone. The two runs use different JIT compilers (CUDA 10.2 vs driver 580) and different PTX/targets (sm_30 to sm_62 vs sm_75 to sm_121). Fix: say "the TX2's JIT takes six times longer".
12. **[minor]** l.977: "the driver compiling 30 lines of kernel". firstlaunch.cpp's kernel is 3 source lines (l.8-11), and its PTX length is not given anywhere. State what the 30 counts, or drop it.
13. **[minor]** l.580-581: the section names "as ASCII" in the fat-binary rows cannot be seen in px03_stub_fatbin_c.txt, because the middle is elided ("..."). Point to the full file, or drop the claim.
14. **[minor]** l.1346: "(launch fails)" for the TX2 sm_30-only build is inferred. px03_tx2_firstlaunch.txt shows only short launch times (0.26 ms / 7-10 us), not an error, since firstlaunch does not check.
15. **[minor]** Label sec:px03-tx2 is never referenced.
16. **[minor]** Overfull boxes (book.log): 103.1pt l.42-47; 41.3pt l.433-436; 111.8pt l.456-460; 27.5pt l.505; 35.2pt l.543-548; 43.8pt l.798 (fig:px03-select node); 51.3pt l.808-812; 147.6pt l.837-839 (`\artgb/px03\_res\_usage\_sm75.txt` path); 56.8pt + 15.2pt l.851-864; 144.1pt l.883-891; 49.0pt l.910-915; 59.6pt l.1079-1084; 9.1pt l.1337-1349; 75.6pt l.1418-1420; 9.2pt l.1532-1538; 25.4pt l.1551-1559. Most come from long `\code{}` paths: allow breaks (`\path`/`\url`) or shorten them.

## px04_ptx.tex

Verified without findings (for the coordinator's information, not to be listed as defects): every
`\lstinputlisting` range against `triad_sm75/sm121.ptx`, `triad_tx2.ptx`, `collatz_sm75/sm121.ptx`,
`lower_sm75.ptx`, `pi_sm75.ptx`, `px04_pi_nofmad.ptx`, `merit_sm75.ptx`, `pdf_sm75.ptx`, `matmul_sm75.ptx`,
`fplan_sm75.ptx`, `px04_hand.ptx`, `px04_loadptx.cpp`, `px04_hand_run.txt`, `px04_hand_tx2.txt` and the bench
sources; every register name, line number and instruction quoted in the walk-throughs (triad, collatz both
builds, lower, pi, merit, pdf, mm_tiled, fplan depot offsets 0/32/112/192/212, mix64 constant 39x, 0xCCCD
reciprocal, 64-bit division guard 2447-2449); Table tab:px04-regs maxima; ld/st.local 247/138, ld.global 80;
bar.sync 2 vs 14, fma 21 vs 127, pdf atom.global 1->5 and atom.shared 5->7, fplan labels 129/80, bfe 0/40,
%rd 1472/974, depot 240/224; Fig. px04-lines bar values (all match `wc -l`); the opcode census (re-running
`px04_opcount.sh` reproduces `px04_opcount.txt` byte for byte; 6431 total, 2885/3125/421, top ten 5081 = 79 %,
add+ld+mul 44.6 %, 117 distinct opcodes, 64 FP adds, 56 FP muls, 32 of 37 div are div.rn.f64, all table sums);
the sm_75/sm_121 timings and ratios (data/raw/compilers.txt lines 9-11: 3.5 %, 3.8 %, 1.1 %, 12.8 %);
spreads (data/summary.txt 236-249); hand-PTX results (111,778/1,048,576 = 10.7 %; 8.83/8.88/9.46 ms; DFMA/DMUL+DADD).
All px04 GPU artifacts were copied at 08:36 (before the 08:42 failure), so no measurement is post-crash.
No overfull box in this chapter (book.log has only an underfull hbox at 1498-1502).

1. **[gap]** `px04_ptx.tex:1383` "an ELF object of 11,984 bytes". No artifact gives this size (grep of
   artifacts/, data/ for 11984 / 11,984: nothing; `px04_hand_run.txt` has no `ls -l`). Fix: add the `ls -l
   px04_hand.cubin` line to `px04_hand_run.txt` or drop the number.
2. **[minor]** `px04_ptx.tex:1378-1382` The ptxas listing (lines 2-7 of `px04_hand_run.txt`) is the report for
   `triad_default` (ptxas reports the entries in reverse order), not for the entry just listed (`triad_fused`).
   "five floating-point ones are in use" is right for `triad_default` (%fd1-%fd5) but wrong for `triad_fused`
   (`px04_hand.ptx:26`, %fd1-%fd4 used). Fix: say "the report for triad_default" or "four/five".
3. **[minor]** `px04_ptx.tex:1386-1389` Prose: replacing `%r2` in line 36 gives one error. `px04_bad_err.txt`
   has three errors (lines 36, 74, 113), i.e. the operand was replaced in all three entries. Fix: say "in each
   entry" or regenerate with one edit.
4. **[minor]** `px04_ptx.tex:57-62` "A PTX module names ... the oldest architecture it needs, and any later
   toolkit and device accept it." Not true for architecture-specific targets (`sm_90a`, `sm_100a`, `sm_121a`),
   which run only on that architecture; px06 (`px06_llvm_ir.tex:1297`) itself says `sm_121a` "selects code for
   exactly this architecture", and Julia's PTX (`jl_triad_ptx.txt:8`) uses it. Fix: add "except the `a`/`f`
   suffixed targets".
5. **[gap]** `px04_ptx.tex:1140-1145` "nvcc 13.0 contains two code generators, and the target selects
   between them." Evidence is two header strings for two targets (sm_75 -> NVVM 7.0.1, sm_121 -> NVVM 20.0.0,
   `data/raw/compilers.txt:4-5`). Which generator serves sm_80/90/100/120 is not measured; px06:1270-1272
   generalizes further ("older one for architectures before Blackwell"). Fix: generate `-arch=sm_90`,
   `sm_100`, `sm_120` PTX and read the headers, or restrict the statement to the two targets tried.
6. **[minor]** `px04_ptx.tex:1362-1363` "We left out the cvta.to.global conversions; the assembler accepts the
   parameter values as addresses for ld.global directly." Accepted, but per the PTX ISA using a generic
   address with `ld.global` is only correct because generic and global addresses coincide on current
   hardware. Fix: one sentence saying it works because the windows coincide, not because PTX defines it.
7. **[minor]** `px04_ptx.tex:854-859` "The compiler keeps addresses of the shared space in 32 bits." True of
   NVVM; the LLVM NVPTX back end does not (`px06_blocksum_ptx.txt:50-52`: `mov.b64 %rd15, shmem` ...
   `st.shared.b32 [%rd16]`). Fix: "NVVM keeps ...".
8. **[minor]** `px04_ptx.tex:835` The pdf source listing (lines 16-26) omits `pair_bin` (`pdf.cpp:7-11`),
   but lines 874-890 walk through its dx/dy/dz, sqrt and cast. Fix: also list lines 7-11.
9. **[minor]** `px04_ptx.tex:976-977` "88 predicate, 251 16-bit, 692 32-bit and 1472 64-bit registers".
   These are the declaration bounds; with NVVM's numbering from 1 (stated at :179-180) the registers in use
   are one fewer (`%p1..%p87`, `%rd1..%rd1471`). Same in Table tab:px04-regs and :50. Fix: say "declares
   `%rd<1472>`" or subtract one.


## px05_sass.tex

49 lines; no listing of SASS appears in a chapter titled "Reading SASS".

1. **[error]** px05:32-35: "this is why the Collatz kernel gets less speedup than regular kernels". The suite contradicts this (`data/summary.txt`), comparing the GB10 GPU against 20 CPU threads:

   | kernel | CPU 20 threads (s) | GPU (s) | speedup |
   |---|---|---|---|
   | collatz | 0.139362 | 0.006816 | 20.4x |
   | triad | 0.007122 | 0.003371 | 2.1x |

   Collatz gains more than the memory-bound kernels. The correct statement is the one in px01: divergence costs a factor of 1.66 (sorted order 3.58 ms against 6.11 ms).
   Fix: replace the sentence with the measured divergence cost.
2. **[gap]** The whole chapter quotes no SASS line and no count, although 49 px05 artifacts exist on the GB10 and 16 on the TX2 (table below).
3. **[consistency]** px05:22-35 and the listing of `px05_sass_collatz_work.cpp` duplicate px01 §"Collatz: a loop of unequal length" (px01:1344-1415). That section already uses the same counts: 4,474,905,024 warp lane-steps, 2,694,985,024 per thread. Compare `px05_sass_collatz_work.txt` (ratio 1.660, longest sequence 704).
   Fix: remove the section here, or show what px01 cannot: the SASS of the loop. That means the `BSSY.RECONVERGENT`/`BSYNC` pair and the predicated `@!P0 IMAD`/`@P0 SHF.R` select in block `.L_x_3` (`px05_sass_collatz_cfg.dot`).
4. **[error]** px05:48-49: "Look for ... register count, and spill indicators". In this suite the only local memory is explicit arrays, not spills. `px05_sass_resusage.txt` shows LOCAL:0 for every kernel, with STACK:512 for `power_k` and STACK:224 for `fplan_k` on sm_121.
   Fix: explain STACK vs LOCAL vs spill (ptxas `-v` "spill stores"), using these lines.
5. **[gap]** The arch sweep is unused (`px05_sass_archsweep.txt`: one sm_75 PTX assembled by ptxas 13.0.88 for 10 targets). Its key findings:
   - `pi`: 347 instructions on sm_75 and 318-328 on sm_80 to sm_100. On sm_103, sm_110, sm_120 and sm_121 the count jumps to 720-743, of which about 410 are NOPs inside the function. `px05_sass_pi_sm121.sass:24-37` shows four `NOP`s between dependent `DADD`/`DMUL`/`DFMA`; this is the low-rate FP64 pipe of the consumer and GB10 parts being scheduled statically. `px05_sass_pi_sm121_nonop.sass` keeps 312 instructions: 74 DFMA, 20 DMUL, 16 DADD, 9 `MUFU.RCP64H`.
   - `merit`: 398-404 instructions on sm_75 to sm_110, 246 on sm_120/121. In the suite's own sm_121 build it is 210, against 404 on sm_75 (`px05_sass_counts.txt`). The mnemonic histogram shows ISETP 95 / SEL 64 on sm_75 replaced by IMNMX 15 on sm_121.
   - `mm_naive`: 239 instructions on sm_75, 203 on sm_120/121.

   Fix: this is the core of a SASS chapter; add it.
6. **[gap]** sm_121-specific instructions are visible in `px05_sass_triad_sm121.sass` and are not discussed:
   - sm_121 uses `LDC R1, c[0x0][0x37c]`, `S2UR`, `LDCU.64/.128` (uniform constant loads), `IADD.64`, `ISETP.GE.U64`, and loads through `desc[UR4][R4.64]`.
   - sm_75 (`px05_sass_triad_sm75.sass`) uses `ULDC`, 32-bit `ISETP ... .EX` pairs, and `LDG.E.64.SYS` addressing as `[R6.64+UR4]`.
   - Parameters sit at `c[0x0][0x380]` on sm_121 against `0x160` on sm_75, which matches CONSTANT[0] 936 vs 392 bytes in `px05_sass_resusage.txt`.
7. **[gap]** The suite-wide counts are unused (`px05_sass_counts.txt`: 15 kernels x sm_30/62/75/121). Notable values:
   - `mm_tiled`: 434 instructions in the bin121 build against 97 when sm_121 is assembled from the sm_75 PTX (archsweep). The difference comes from the front end (a different PTX), not ptxas; that is unverified, and diffing the two PTX files would settle it.
   - `fplan`: 5965 (sm_30) and 6144 (sm_62) against 2505 (sm_75) and 2357 (sm_121).
   - `power`: 730 (sm_30) against 1848 (sm_75).
8. **[gap]** The register live ranges are unused (`px05_sass_triad_plr.txt`, `px05_sass_collatz_plr.txt`; made with `px05_sass_plr.py`, which the chapter mentions without output). Triad peaks at 9 live GPRs and 10 UGPRs at `0x00e0`; `cuobjdump -res-usage` reports REG:12 for sm_121 triad.
9. **[gap]** `-O0`/`-G` SASS is unused: `px05_sass_collatz_sm121_O0.sass` has 108 lines against 44 at -O3.
10. **[gap]** The TX2 measurement is unused (`tx2/px05_sass_sm62_timing.txt`, dated 2026-11-24, CPU-free TX2 GPU so not affected by the GB10 outage). The sm_62 build and the default sm_30+PTX build (JIT) run at the same speed: pi 0.568934 vs 0.569312 s, collatz 0.366337 vs 0.366106 s, triad 0.018361 vs 0.018300 s.
    Fix: the GB10 counterpart is in px03 §"Steady state"; cross-reference it and add the TX2 line.
11. **[error]** px05:42, the command `nvcc -O3 -arch=sm_121 -cubin kernel.cu`: the suite sources are `.cpp` and need `-x cu` (px01 artifact header: "nvcc ... -x cu").
    Minor issue in the same listing: `count kernel=kernel.sass` matches the script's `label=in.sass` syntax, but `clean` already takes in/out, so it is fine. The commands that produced the artifacts (`cuobjdump -sass` on bin121, `nvdisasm -plr`, `-bbcfg`) should be shown instead of a generic recipe.
12. **[minor]** px05:15, `linerange={1-40}` of `px05_sass_clean.py` shows the docstring and `parse()` but cuts `is_pad` mid-function (lines 40-45). End at 39 or include the whole of `is_pad`.
13. **[minor]** px05:3: "SASS is the machine code actually executed by a GPU SM" is fine. "PTX is the portable ISA" duplicates px04:36-110.
14. **[minor]** book.log: Overfull \hbox 15.2pt at px05 lines 24-29 (`src/bench/collatz.cpp`).

### Unused artifacts (px05)

| Artifact | Key content |
|---|---|
| `gb10/px05_sass_counts.txt` | instructions per kernel, sm_30/62/75/121 (items 5 and 7) |
| `gb10/px05_sass_archsweep.txt` | one PTX, 10 targets; pi NOPs from sm_103 on; merit 404→246 at sm_120 |
| `gb10/px05_sass_resusage.txt` | REG/STACK/SHARED/CONST for sm_121 and sm_75. Examples: mm_naive REG 38 vs 52; power REG 40 vs 66; pdf SHARED 5120 vs 4096; mm_tiled SHARED 3072 vs 2048 |
| `gb10/px05_sass_{triad,collatz,pi,merit}_sm{75,121}.sass` and `px05_sass_{lower,matmul,fplan}_sm121.sass` | cleaned listings |
| `gb10/px05_sass_pi_sm121_nonop.sass` | pi without the 411 NOPs (312 lines) |
| `gb10/px05_sass_triad_sm121_hex.sass` | 16-byte encodings |
| `gb10/px05_sass_{triad,collatz}_plr.txt` | register live ranges |
| `gb10/px05_sass_collatz_{cfg,bbcfg}.dot` | control-flow graph with BSSY/BSYNC; no figure drawn from it |
| `gb10/px05_sass_collatz_sm121_O0.sass` | -O0 code |
| `gb10/px05_sass_collatz_work.txt` | ratio 1.660 (already used in px01) |
| `tx2/px05_sass_{triad,collatz,pi,merit}_sm{30,62}.sass`, `_hex`, `raw_*` | Kepler/Pascal SASS |
| `tx2/px05_sass_sm62_timing.txt` | sm_62 vs JIT timings (item 10) |
| `gb10/px05_sass_raw_*` | uncleaned sources of the above |

### Outline of a full chapter (px05)

1. From cubin to listing: `cuobjdump -sass`, `nvdisasm`, encodings (`_hex`), padding, and the cleaner script.
2. Triad line by line on sm_121 against sm_75: uniform datapath (UR registers, `S2UR`, `LDCU`), `IADD.64`, descriptor-based `LDG`, the parameter bank offset. Live ranges with `-plr`.
3. Control flow: collatz CFG (draw a figure from the `.dot`), `BSSY.RECONVERGENT`/`BSYNC`, predication vs branch. Cross-reference px01 for the 1.66 divergence cost instead of repeating it.
4. FP64 on the GB10: the NOP-padded pi kernel and the arch sweep (sm_100 without NOPs, sm_103+ with).
5. Integer code: merit's ISETP/SEL → IMNMX change, POPC.
6. Resource usage: registers, stack, shared memory; STACK vs spills (power, fplan). Link to px01 occupancy.
7. One PTX, many targets: the archsweep table. The TX2 sm_30 vs sm_62 SASS and the timing equality.
8. -O0/-G code.

Avoid repeating px03 §"Looking inside a binary" (tool list, the pi `nvdisasm` 352-instruction count, `-res-usage` of pi) and px04 (the PTX of the same kernels).


## px06_llvm_ir.tex

Verified without findings: all `\pxl` / `\lstinputlisting` ranges and every quoted line number in the
walk-throughs of `px06_triad_module_short.txt`, `px06_jl_triad_llvm_short.txt` (26 instructions / 3 blocks),
`px06_jl_triad_llvm_unopt_short.txt` (Table tab:px06-counts: every row recounted: 24 jl_global loads, 9 sreg
calls, 3 alloca, 3+4 stack store/load, 9 br, 8 add/sub/mul, 3 sext, 4 GEP, 76 total, 10 blocks),
`px06_checked_llvm_short.txt`, `px06_pi_llvm_short.txt`, `px06_collatz_llvm_short.txt` (and the CFG figure's
line ranges), `px06_blocksum_*`, `px06_fp_*`, `px06_sin_*` except item 2, `px06_checked_module_short.txt`
50-62 / 426-430, `px06_unsupported.txt` line ranges, clang O0/O1, host aarch64/x86 files, `iso_kernels.n001.gpu`
803-812 / 1000-1003, NVVM files; Fig. px06-lines (all 14 values = `wc -l`); PTX body counts 24 vs 25 and the
22 in common; 120 vs 40 parameter bytes; the libNVVM table (sm121 PTX from both inputs identical by `diff`;
error text "(10, 19): parse expected type"); fp table (56,059 / 65,536 = 85.5 %; 9,477; pi 60,316 / 5,220 = 8.0 %);
blocksum 32930.082 / 32930.068; header table. px06 artifacts copied 08:37-08:39 (before 08:42). No overfull box.

1. **[error]** `px06_llvm_ir.tex:1654-1655` "The value of pi is unaffected to the fifteen digits that the
   benchmark prints." The run this paragraph describes contradicts it: `px06_results.txt:1` gpu=3.1415926535897931,
   host=3.141592653589814, a difference of 2.1e-14 that is visible in the 14th significant digit. In addition the
   comparison is confounded: `px06_llvm_kernels.jl` forms `pig = sum(Array(out))*h` (pairwise summation of the
   65,536 chunk sums) and `pih = sum(chunk_sum(c,h) for c in 1:n)*h` (sequential over a generator), so the
   totals differ by summation order on the host as well as by the 8 % of chunk sums that differ by FMA. Fix:
   remove the claim or say the totals differ at 2e-14, and sum both sides the same way (e.g. `sum` of the host
   vector) if the FMA effect alone is to be shown.
2. **[error]** `px06_llvm_ir.tex:1160-1162` "The label `__nv_sin.exit` on line 41 is the join block". Line 41 of
   `px06_sin_llvm_short.txt` is `br i1 %24, label %__nv_sin.exit, label %25`; the label is on line 54 (outside
   the listed range 19-41). Fix: "line 41 branches to `__nv_sin.exit` (line 54), the join block ...".
3. **[error]** `px06_llvm_ir.tex:827-831` "the back end has no vector instructions to offer." The PTX of the
   chapter's own sin kernel uses vector loads, `ld.global.nc.v2.b64` (`px06_sin_ptx_short.txt:93,96,99`), and
   px04 reads `st.local.v4.u8` (`fplan_sm75.ptx:50`, `px04_ptx.tex:1009-1014`). What is true is that no vector
   *type* appears in the GPU IR (grep of the px06 GPU IR files: only `px06_chunk_host_llvm.txt` has one). Fix:
   "no vector arithmetic; only vector loads and stores of 2 or 4 elements".
4. **[consistency]** `px06_llvm_ir.tex:1736-1739` Summary: "On our data this changes 14.5 % of the triad
   results". 9,477/65,536 = 14.5 % is right, but it is `fp_kernel!` on random [0,1) data, not the book's triad,
   whose integer data make fused and unfused identical (`px04_ptx.tex:716-720`). Fix: "of the fp_kernel!
   results on random data".
5. **[error]** `px06_llvm_ir.tex:1663-1667` "Between GPUs, with the same PTX, the arithmetic instructions give
   no reason for a difference: fma.rn, mul.rn, add.rn, ...". The same PTX also contains `mul.f64` / `add.f64`
   without a modifier (e.g. `px06_pi_ptx.txt:49`), which ptxas or the driver may or may not fuse
   (`px04_ptx.tex:679-686`, verified in `px04_hand_sass_ops.txt`). Different driver/ptxas versions compiling one
   PTX file can therefore differ. Fix: restrict the statement to PTX whose FP operations all carry `.rn` or are
   `fma`, or add the caveat.
6. **[gap]** `px06_llvm_ir.tex:1266-1272` "NVIDIA's compiler thus has two cores, an older one for the
   architectures before Blackwell and a newer one for Blackwell". Only sm_75 and sm_121 were tried
   (`data/raw/compilers.txt:4-5`; libNVVM table uses compute_75/121). Fix as px04 item 5: test sm_90, sm_100,
   sm_120, or say "for sm_75 ... for sm_121".
7. **[minor]** `px06_llvm_ir.tex:790-791` "The middle of each is the same sequence uitofp or sitofp, fadd, fmul,
   fmul, fadd, fdiv, fadd." False for the third row of the same table: clang -O1 has `llvm.fmuladd` in place of
   fmul+fadd (`px06_chunk_host_O1.ll:21`), as the table itself says. Fix: "... (clang: fmuladd for x*x+1)".
8. **[minor]** `px06_llvm_ir.tex:1745-1749` Exercise 1 asks which phi nodes of the unoptimized collatz loop
   have `undef` operands. `px06_collatz_llvm_unopt.txt` contains no `undef` or `poison` at all (grep count 0);
   its phi nodes take constants and values. Fix: rephrase or drop the exercise.
9. **[gap]** Unsourced facts quoted as read off files that are not in artifacts/: the GPUCompiler source
   comments ("tensor memory", :250; `fma_contraction = true` "match nvcc", :1583-1584; "even causes
   miscompilations", :1086), the `nvvm.h` quotation ("LLVM 7.0.1 bitcode representation", :1260-1261), the
   bitcode hand-off to `libnvptx.so` (:130-133), and Table tab:px06-tools ("`which` on each host"; no
   artifact; only Apple clang 21.0.0 is in `sysinfo/mac/SYSTEM.txt:72`). Fix: save the quoted source lines and the
   `which` output into artifacts/gb10 (e.g. a `px06_sources.txt`) or mark them as read from the named version.
10. **[minor]** `px06_llvm_ir.tex:286-295` The module flag `!4 = nvvm-reflect-ftz 0` is explained, but the
   named node `!nvvm-reflect-ftz = !{!7, !7}` with `!7 = !{i32 1}` (`px06_triad_module_short.txt:57,67`) is
   shown in the listing and not explained; a reader may read it as "ftz = 1". Fix: one sentence (it is a
   presence marker, the value is in the module flag), or say it was not traced.
11. **[minor]** `px06_llvm_ir.tex:1306` "a 45-line driver"; `src/compilers/px06_nvvm_driver.c` has 44 lines.
12. **[minor]** `px06_llvm_ir.tex:1608-1609` The `.rn` on `mul`/`add` in the `-fma=0` output is described only
   as stating the rounding mode explicitly; the point that matters (px04:679-686) is that `.rn` forbids ptxas
   from fusing them. Fix: add the half sentence and cross-reference Section sec:px04-fp.

## px07_julia_jit.tex

Most numbers check out against `data/raw/compilers.txt`, `languages.txt`, `summary.txt`, `artifacts/gb10/px07_jit_breakdown.txt`, `px07_fresh_kernels.txt` (GB10 and TX2), `px07_tools_ascii.txt`, `jl_pipeline_results.txt` and `tx2/tx2_jl_pipeline_results.txt`. All table ratios, ranges, GB/s figures and the 188/344/165,000/138,000 factors were recomputed and are correct. The defects are listed below.

1. **[error]** `px07_julia_jit.tex:621`: `linerange={28-36}` of `px07_alloc_llvm.txt` stops before the store. The prose (l.623) promises "two loads, a multiplication by 3.0, an addition and a store", but the `store double %9, ...` is on line 37 and `ret void` is on line 38. Fix: `linerange={26-38}` (or 28-37).
2. **[error]** `px07:1475-1477`: "The processors explain a factor of four to eight ... put a GB10 core at 2.8 to 7.9 times a Cortex-A57". There are two problems. (a) The sentence contradicts itself: 2.8-7.9 is not "four to eight". (b) The values are the stale `gb10` column of `summary.txt` "single-thread CPU speed relative to TX2 A57" (merit 2.81 ... lower 7.91), which is an **A725** run (`threads=1` rows). The X925 column (`tx2/x925` in the "GB10 single thread" block) gives 3.68 (sort) to 15.8 (apsp), with 28.4 for pi and 56.2 for pdf. The range also leaves out pi (12.7) and pdf (21) from the same A725 column. Fix: use the X925 ratios and say which core the Julia process ran on (it was not pinned).
3. **[error]** `px07:1135-1138`: this causal sentence assumes the GB10 Julia launch ran on a Cortex-X925. Nothing pins the process (`julia_pipeline.jl` runs without `taskset`), so it may have run on an A725. Either pin and re-measure, or say the core is unknown.
4. **[error]** `px07:290`: "`%72`--`%77` store the result". The typed form has no `%77`. The store block is `%72`, `%73`, `%74` and an unnamed `llvmcall` (statement 75) at line 77 of `px07_triad_typed_cut.txt`. Fix: "`%72`--`%74` and the `llvmcall` that follows".
5. **[error]** `px07:697-698`: "The definition line ... is 500 characters long". Line 3 of `jl_triad_llvm.txt` is 339 characters (`wc -c` = 340). Fix: "about 340 characters".
6. **[error]** `px07:231-232`: "several of them thousands of characters long". The longest line of `jl_triad_typed.txt` is 588 characters. Fix: "several hundred characters".
7. **[error]** `px07:759`: "followed by 918 lines of bytes for the DWARF debug sections". In `px07_triad_full.ptx` the DWARF part runs from line 126 (`.section .debug_abbrev`) to the end, which is 952 lines, of which 805 are `.b8` lines. Neither count is 918. Fix: recount and quote the value with its definition.
8. **[gap]** `px07:1007-1013`: the stage sum (0.23-0.26 s) leaves 0.07-0.10 s of the measured 0.331/0.337 s first call unexplained. The text notes this but does not say what the rest is. Possible causes: `CUDA.@sync` wake-up latency (documented at l.1586-1593), and the first `CUDA.@sync` and `cld` host code. State the gap explicitly.
9. **[gap]** `px07:776-777`, `498`, `1731`: three numbers have no source in `artifacts/`, `sysinfo/` or `data/`: "`ptxas` version 13.5 from `CUDA_Compiler_jll`", "123 override definitions" in `math.jl` (repeated in Summary item 4), and the TX2 `@macroexpand` claim at l.317-318. `languages.txt` says "CUDA 13.4 runtime" for the same install. Add the outputs (`ptxas --version`, `grep -c` on `math.jl`) to artifacts, or mark the claims unverified.
10. **[gap]** `px07:1365-1378`: the TX2 JIT-crash story (Julia 1.6.7/1.8.5/1.9.4, `ReadOnlyMemoryError` in `__aarch64_sync_cache_range`, `LD_PRELOAD` shim) has no artifact. Add the crash log and the shim source, or cite where they are.
11. **[gap]** `px07:1270-1271`: "The back end turns the `fmul`/`fadd` pair into one `fma` as before" (broadcast kernel). No broadcast PTX was dumped; only `jl_broadcast_llvm.txt` exists. Mark the claim as expected, not observed, as Fig. px07-instances does for FFMA.
12. **[consistency]** `px07:877`, `1433`, `1747`: "CUDA.jl 6.5.1". The data files call the package `CUDACore 6.5.1` (`compilers.txt:64`, `languages.txt:2`, and `CUDACore.` in every dump), while `src/Chapter12/julia_kernels.jl:2` says "CUDA.jl 5.x (GB10)". Use one name and fix the source comment.
13. **[consistency]** `px07:9` says the triad kernel comes from Chapter `ch:iso`; `px07:150` says Chapter `ch:memory`. Pick one, or say "the STREAM triad of Ch. memory, in the Julia form of Ch. iso".
14. **[minor]** `px07:236-243`: the prose says the header names `sm_121a`, but the listing is cut at 112 columns (`px07_triad_typed_cut.txt` line 2), so `sm_121a` and the fourth argument type are not visible. Quote the target from `jl_triad_ptx.txt:1`, or fold the line.
15. **[minor]** `px07:966-968`: "Half of the compile time ... is spent in NVIDIA's assembler". In run 3, `ptxas` takes 9.8 ms of 32.9 ms (30 %), and in the table 9.8-16.9 of 30-48 ms. That is "as much as inference+LLVM+NVPTX", which l.966 says correctly, but not "half". Fix: "about a third".
16. **[minor]** `px07:1392-1393`: the line counts compare files of different kinds: "25 lines against 39" uses the TX2 ASCII file (25 lines) against the GB10 raw `jl_triad_lowered.txt` (39), while the GB10 ASCII file listed at l.191 has 40.
17. **[minor]** `px07:589-590`: the warntype listing comes from `px07_tools.jl:77` (see `px07_warntype_ascii.txt:4`), not from `px07_errors.jl`, but the paragraph implies the same program. Say which file.
18. **[minor]** Overfull boxes (`book.log`): Table `tab:px07-pipeline`, `px07:874-888`, is 28.8 pt too wide (shorten the header row with the version strings). `fig:px07-timeline`, `px07:1086-1093`, is 24.2 pt too wide (wrap in `\resizebox` or reduce `width`).
19. **[minor] Timing check:** no px07 artifact carries a timestamp (`px07_jit_breakdown.txt`, `px07_fresh_kernels.txt`, `px07_tools*.txt`, `px07_errors*.txt`, `px07_convert.txt`). `languages.txt` is dated 2026-11-23. Nothing in px07 can be shown to postdate the 08:42 failure, but nothing proves it predates it either. Add the run date/time to the headers.


## px08_fortran.tex

Paths: chapters = `book/chapters/`, artifacts = `book/artifacts/gb10/` unless marked `tx2/`, sources = `src/compilers/`.

1. **[error] px08:139-143 (and consistency with ch12_iso_languages.tex:273-283, ch09_libraries.tex:227)**: the chapter says intrinsic `matmul` was "much slower than an explicit cuBLAS SGEMM call in our build". ch12 goes further: "we have not found the combination of options that sends it to the GPU". This chapter's own artifacts contain that combination. `px08_gpu_session.txt` (1536x1536, best of 5): every build without `-cuda` plus `use cutensorex` takes 0.114-0.117 s, the same as host `-stdpar=multicore` (0.114). `-stdpar=gpu -cuda -cudalib=cutensor,curand -DCT -DSYNC` takes 0.000513-0.000515 s (14.1 TFLOP/s). With `-DDEV` (device arrays) the same flags give 0.000419-0.000427 s (17.3 TFLOP/s), equal to cuBLAS from Fortran (0.402 ms, `data/raw/compilers.txt`) and to CUDA C++ cuBLAS (0.433 ms). `px08_matmul_symbols.txt` shows the mechanism: the slow builds call the host routine `pgf90_mmul_real4`, and the fast builds call `__nvf_defer_mmul_44_2d_` (plus `__nvf_defer_ran_ndarray_` when random_number is offloaded too). Fix: report the table, the symbols and the rule. The cutensorex overload is active only with `-cuda` and with arrays the device can address (unified memory under `-stdpar=gpu`, `managed`, or `device`). Correct ch12:273-283 and ch09:227 to match.
2. **[error] px08:113-117 ("if the code launches a kernel or calls a CUDA library, the work is on the GPU"), px08:226-228 ("most predictable placement")**: device arrays alone do not move an intrinsic to the device. `nvfortran -O3 -cuda -DDEV` (device arrays, no cutensorex) ends in "Segmentation fault (core dumped)" (`px08_gpu_session.txt`), because `matmul` still calls host `pgf90_mmul_real4` (`px08_matmul_symbols.txt`). With `-DMANAGED` the same build runs on the host at 0.114 s. Fix: give this as the counterexample. Device arrays plus an intrinsic need cutensorex.
3. **[error] px08:139 ("It should be timed, not assumed"), with no word on synchronization**: the fast cutensorex rows are correct only with `-DSYNC`. `px08_gpu_session.txt`: "Without -DSYNC the build ... printed seconds= 0.000520 and check= 0.0: the overloaded random_number and matmul return before the device has finished." For the GPU rows the artifact keeps seconds but no `check=` values, so whether those rows give correct results is unverified. Fix: show the asynchronous-return pitfall, and rerun or recover the check values before quoting the fast rows. Note that the GPU has needed a reset since 08:42 (same file, header), so a rerun needs the machine back.
4. **[error] px08:88 listing `px08_acc.f90` lines 1-37**: the listing stops inside the initialization loop (source lines 34-38). It leaves out the triad kernel (42-45), `!$acc update host(a)` (50) and `end data` (53), although the prose at 85-92 describes the triad and update host. Fix: `linerange={5-55}`, or two ranges 16-26 and 28-54.
5. **[error] px08:56 listing `px08_portable.f90` lines 1-40**: the range ends at `best = huge(best)`. The `DO CONCURRENT` over chunks plus `SUM` that lines 58-61 explain (source 43-46) is not shown, and neither is the triad (61-63). Fix: `linerange={11-68}` or 37-67.
6. **[error] px08:111 listing `cuda_fortran.f90` lines 1-52**: the range stops before `call cublasSgemm` (source line 54), so the "second half ... calls cuBLAS" (115-116) is not shown. Fix: 1-62.
7. **[error] px08:93-94 ("On a unified memory system such as the GB10, explicit copies are often unnecessary")**: under the default `-acc=gpu` the data clauses are real copies, and they are not cheap. `px08_gpu_session.txt`: `acc_data_entry` (create of 3 x 268 MB) takes 0.170 s, and `acc_update_host` (268 MB) takes 0.0615 s (4.4 GB/s). The same runs under `-acc=multicore` give 0.000000 (`px08_host_runs.txt`). `px08_acc.minfo` shows `create(a(:),c(:),b(:))` and `update self(a(:))`. A separate point: `data/raw/compilers.txt` gives `f_triad` 16.9 ms with `-gpu=mem:separate` against 4.9 ms with managed or unified. Fix: state which memory mode is the default for `-acc` and for `-stdpar` (the dry run `px08_dryrun.txt` shows `acclnk ... -unifiedmem` for `-stdpar`), and quote these costs.
8. **[gap] px08:119-124 (Rayleigh with cuBLAS as "a good example")**: measured with n=8192 and 50 iterations (`px08_gpu_session.txt`): intrinsics on the host 1.49-1.69 s, DO CONCURRENT on the GPU 1.34-2.27 s, cutensorex 0.99-1.99 s, cuBLAS 1.26-1.29 s. The host build `-stdpar=multicore` takes 0.92 s (`px08_host_runs.txt`, `ray_mc`), so it beats every GPU variant. One `cublasDgemv` takes 15.4-17.0 ms for a 537 MB matrix, about 33 GB/s, a seventh of the triad bandwidth (239 GB/s). The device was shared at load 8-14. Fix: report these numbers with the shared-device caveat, and do not present the example as a GPU success.
9. **[gap] px08:96-103 (pytriple OpenMP target form)**: no numbers are given. N=3000 means 2.7e10 tests (`px08_gpu_session.txt`): `-stdpar=gpu` 0.504 s, `-DNESTED` 0.474, `-DCALL` 0.334, `-mp=gpu -DOMPT` 0.170 s (159 G tests/s). On the CPU (`px08_host_runs.txt`): `-stdpar=multicore` 0.43-1.02 s, OpenMP multicore 0.38-0.63 s. The mappings in `px08_pytriple.minfo` differ: stdpar uses `collapse(3)` CUDA threads(128), and OMPT uses `target teams distribute parallel do simd`. So the directive form is three times faster than DO CONCURRENT, which the chapter never mentions.
10. **[gap] px08:58-67 (portable form)**: `px08_portable.minfo` shows the cost of the hand reduction on the GPU. Only 32768 threads run (CUDA threads(128)), and the inner loop runs sequentially ("44, Loop run sequentially"), each thread over 16384 points. The GPU `p_pi` takes 0.137-0.261 s (`px08_gpu_session.txt`, marked "not usable as a timing"), against 0.033 s for the REDUCE form (`languages.txt`). On the CPU (`px08_host_runs.txt`): nvfortran multicore 0.056-0.075 s, gfortran serial 0.293 s, gfortran `-ftree-parallelize-loops=20` 0.040 s. The last number backs the claim at 64-65 but is not used.
11. **[error] px08:206-208 ("The corresponding Makefiles in the chapter directories")**: only `src/Chapter1/Makefile` exists. Its only target builds `xt.f90`, which does not exist, and it hard-codes HPC SDK 25.9 math_libs, while the GB10 has 26.1 (`px08_dryrun.txt`). Fix: drop the sentence or fix the Makefile.
12. **[error] px08:151-153, 158-159, 170, 177-178 (Chapter examples)**: the descriptions do not match the files.
    - `average.f90` reads three integers from stdin and prints their sum and average. It has no arrays, and lines 1-3 hold an LLM prompt/response header.
    - `calculatepi.f90` is a Monte-Carlo pi with host OpenMP (`!$omp parallel`), not a midpoint variant.
    - `disk.f90` is a Poisson/Dirichlet solver that needs HDF5 (`use hdf5`) and is built with ifx per its header.
    - `eig.f90` uses a 3x3 complex matrix.
    - None of these Chapter1-5 programs has a GPU construct, against the claim that they "exercise GPU-relevant patterns".
    Fix: one accurate line per file, or move the list to the appendix.
13. **[minor] px08:99 listing `px08_pytriple.F90` lines 31-42**: the range includes `#elif defined(NESTED)` (41) and the first nested line (42). Use 31-40.
14. **[minor] px08:137 linerange 1-61** on a 60-line file; use 1-60. The chapter also never shows the build lines that select `-DDEV`, `-DMANAGED` or `-DCT`, so the reader cannot reproduce item 1.
15. **[minor] Overfull boxes** (book.log, px08 block): lines 107-110 (57.7 pt), 172-175 (14.1 pt), 194-197 (15.6 pt).

### Unused artifacts (px08)
| Artifact | Shows |
|---|---|
| `px08_gpu_session.txt` | The whole GPU matmul table above (0.114 s host vs 0.000419-0.000515 s cutensorex). R8: 0.242-0.253 s host, 0.0170 s stdpar+cutensorex (426 GFLOP/s), 0.0342-0.0386 s with DEV. OpenACC pi 0.0394 s, data entry 0.170 s, update host 0.0615 s, triad 0.003375 s (239 GB/s). pytriple and Rayleigh tables. DEV segfault. Header: 08:33-08:42, device dead from 08:42 |
| `px08_host_runs.txt` | CPU baselines: portable mc/gfortran/gfortran-parallel, acc multicore (pi 0.049-0.051, triad 0.009-0.013), matmul mc 0.123-0.144, host SGEMM NVPL 0.046 / NVPL-mp 0.018-0.030 / reference BLAS 0.027-0.043 s, Rayleigh mc 0.92 s, Rayleigh DC multicore 3.76-5.66 s |
| `px08_matmul_symbols.txt` | Which builds call `pgf90_mmul_real4` and which call `__nvf_defer_mmul_*` |
| `px08_acc.minfo`, `px08_portable.minfo`, `px08_pytriple.minfo`, `px08_rayleigh.minfo`, `px08_minfo_multicore.txt` | Loop mappings: gang/vector(128), collapse(2/3), "Loop run sequentially", implicit copies |
| `px08_dryrun.txt` | fort1 / fort2 / LLVM `opt`/`llc` / `acclnk -cuda13010 ... -unifiedmem -computecap=121` pipeline |
| `px08_gfortran.txt` | gfortran 13.3 rejecting `reduce(+:s)` at line 22 (this one is used only implicitly) |
| `px08_cuda_fortran.ptx`, `px08_pytriple.ptx` | PTX of the CUDA Fortran triad and of the OMPT kernel (NVVM 21, CUDA 13.1, `.version 9.1`) |
| `data/raw/compilers.txt` | CUDA Fortran triad 3.334 ms, cublasSgemm from Fortran 0.402 ms; mem:separate/managed/unified triad 16.9/4.89/4.90 ms |

### Outline of a full chapter (px08)
1. The three routes, with the actual GB10 driver pipeline (`px08_dryrun.txt`) and the memory modes. Leave the PTX/LLVM detail to px06, which already uses `iso_kernels.n001`.
2. DO CONCURRENT: the REDUCE form (ch12 numbers by reference) against the portable chunked form. Cover the minfo mapping, the 32768-thread underfill, and the CPU builds including the gfortran parallel build.
3. OpenACC: mappings from minfo, and the measured cost of data entry and update in the default memory mode against unified mode.
4. The case study "where does matmul run": the build/symbol/time table, the async-return pitfall (check=0.0), the DEV segfault, and FP32 vs FP64 rates. This should be the centrepiece, and it corrects ch12.
5. Three loop forms for one search (pytriple), GPU vs CPU.
6. Rayleigh: intrinsics, DO CONCURRENT, cutensorex and cuBLAS against the multicore build. This is an honest negative result on a shared device.
7. CUDA Fortran kernel and cuBLAS: cite px11 for SGEMM interoperability instead of repeating it.
8. Exercises (the chapter has none). Shared-device caveat and the 08:42 cutoff.


## px09_cxx.tex

81 lines.

1. **[error]** px09:15, `linerange={18-38}` of `px09_cxx_transform.cu` starts at the closing `}` of the kernel template. The `transform_k` kernel (lines 14-17), which the prose says "generates a transform kernel", is not shown.
   Fix: `linerange={13-37}`.
2. **[error]** px09:28, `linerange={78-140}` of `px09_cxx_stdpar.cpp`: the file has 126 lines, and the range starts in `main` after `sort_case`. The `std::sort(std::execution::par, ...)` the prose describes (line 64) is not shown.
   Fix: `linerange={56-124}`, or two listings.
3. **[error]** px09:55-65 explains host/device differences by "contraction, instruction selection, and library implementations". The measurement shows contraction alone (`artifacts/gb10/px09_cxx_fma.txt`, 2^20 values):

   | build | a*x+y differing | sqrtf differing |
   |---|---|---|
   | default `nvcc -O3` | 0 | 0 |
   | `-fmad=false` | 1,048,576 (host 1.511631e-17, device 0) | 97,211 |
   | `-Xcompiler -ffp-contract=off` | 1,048,576 | 97,211 |
   | `-fmad=false -ffp-contract=off` | 0 | 0 |

   The sqrtf differences come from contraction of `dx*dx+dy*dy+dz*dz` inside `dist()`, not from `sqrtf`. The prose is also wrong to call it "the same `axpy1` and `sqrtf` calls": the function is `dist`.
   Fix: quote the table. State that host (aarch64 g++, which contracts by default) and device agree bit for bit by default, and that they diverge only when exactly one side contracts. Conclude with that rule instead of "should define an acceptable tolerance".
4. **[gap]** px09:30-34 and 48-51 present stdpar and Thrust behaviour ("std::sort becomes a device sort", "device-to-host copy cost ... the main cost visible") without any run. No RESULT line for `cxx_sort`, `cxx_collatz`, `cxx_merit`, `thrust_sort`, `thrust_pi` or `thrust_triad` exists anywhere in `data/` or `artifacts/` (grep finds none). Presumably they were lost to the 08:42 outage; that is unverified.
   What exists:
   - `px09_cxx_stdpar_minfo.txt`: line 64, "std::sort with std::execution::par policy parallelized on GPU"; line 90, for_each; line 114, transform_reduce.
   - `px09_cxx_stdpar_entries.txt`: the sort became CUB `DeviceRadixSortOnesweepKernel`, `...HistogramKernel`, `...ExclusiveSumKernel` and `...SingleTileKernel`; the reduction became `DeviceReduceKernel` and `DeviceReduceSingleTileKernel`.

   Fix: state the mapping from these files (radix sort, not a comparison sort). Mark the timings as not measured, and drop "main cost".
5. **[gap]** The template instantiations are claimed (px09:17-21) but not shown. `px09_cxx_transform.ptx` has 5 entries:
   - the hand-written `_Z7triad_kPdPKdS1_dm`;
   - `transform_k<double, Triad>`;
   - `transform_k<double, main::lambda>`;
   - `transform_k<float, Saxpy>`;
   - `transform_k<uint32_t, MaxU>`.

   Fix: diff the triad and `Triad`-functor bodies to support "zero-overhead". The claim is unverified until that is done; no timing of `transform` exists either.
6. **[gap]** px09:70-73 (description list) hides the measured results of the probes:
   - `px09_cxx_neg.txt`: NEG=1 exceptions, NEG=2 `typeid`, NEG=3 `std::vector`, NEG=4 host function are rejected (exact messages). NEG=5 mutable `static` (checksum 491520), 6 recursion (6537216), 7 virtual call (3014656), 8 `long double` (warning #20208-D "treated as double", 229376) and 9 device function pointer (753664) compile and run.
   - `px09_cxx_stdmatrix.txt`: language-feature × `-std` matrix on nvcc 13.0.88. The constexpr table (FEAT=1) is rejected in every dialect ("calling a constexpr __host__ function"). FEAT=5 (concepts) needs c++20. FEAT=6 (libcu++) needs c++17 or later.
   - The PTX files show the code generated for these constructs:
     - `px09_cxx_virtual.ptx`: vtable `.global _ZTV5Shape[3]`, indirect `call` with `.callprototype`.
     - `px09_cxx_recursion.ptx`: real `call.uni`.
     - `px09_cxx_fnptr.ptx`: the function pointer becomes `selp.b64` between `_Z3dblj` and `_Z3incj`, then an indirect call.
     - `px09_cxx_static.ptx`, `px09_cxx_table.ptx`, `px09_cxx_ifconstexpr.ptx`.
   - `px09_cxx_popc.txt` with `tx2/px09_cxx_popc_tx2.txt`: `__builtin_popcountll` in a `__host__ __device__` function compiles to `popc.b64` with nvcc 13 but is rejected by nvcc 10.2 ("calling a __host__ function ... not allowed"). `__popcll` is rejected in HD functions by nvcc and unknown to g++. Two toolkits disagree here, and it matters for `merit.cpp`.
7. **[gap]** px09:36-38: `px09_cxx_limits.cpp` tests heap, stack, static storage and run-time function pointers. `px09_cxx_limits_minfo.txt` shows nvc++ accepts all four cases ("std::for_each ... parallelized on GPU" each time), but no run output exists, so "what ... are legal" is not established. Cases 2 and 3 (stack and static storage without `-gpu=mem:unified`) are exactly the ones that compile and then fault at run time on non-HMM systems; that is unverified, and a run would settle it.
   Fix: report compile acceptance only and say the runs are missing.
8. **[gap]** `px09_cxx_nvcxx_dryrun.txt` (nvc++ `-dryrun`: `nvcpfe ... --gpustdpar --accel_managed --accel_unified --cudacap=121 -D_NVHPC_RDC`, CUDA 13.1 inside HPC SDK 26.1) is unused. It documents that nvc++ uses its own front end and CUDA 13.1, not nvcc 13.0. This should be stated next to px03's nvcc pipeline.
9. **[consistency]** px09:36 refers to `limits.cpp`; the file is `px09_cxx_limits.cpp`. Measured stdpar timings for pi/triad exist in `data/raw/languages.txt:10-13` (cxx_pi 0.033157 s, cxx_triad 0.004969 s; multicore 0.042044 / 0.006473 s) and are presumably in ch12_iso_languages (18 stdpar mentions). Cross-reference rather than describe `stdpar_pi.cpp` generically.
10. **[minor]** px09:46, `linerange={35-75}` of `px09_cxx_thrust.cu` starts at `dev_sync();` inside the timing loop, without the loop head or `sort_case` signature. Use `29-84`.
11. **[minor]** px09:78-79: "Templates and lambdas give zero-overhead generic CUDA kernels" is unverified (see item 5).
12. **[minor]** The Summary has no Exercises section, unlike px01/03/04/06/07/11.

### Unused artifacts (px09)

| Artifact | Key content |
|---|---|
| `gb10/px09_cxx_fma.txt` | contraction matrix (item 3) |
| `gb10/px09_cxx_neg.txt` | 4 rejected and 5 accepted constructs, with checksums |
| `gb10/px09_cxx_stdmatrix.txt` | 7 features × c++11/14/17/20 |
| `gb10/px09_cxx_popc.txt`, `tx2/px09_cxx_popc_tx2.txt` | `__builtin_popcountll` accepted by nvcc 13, rejected by nvcc 10.2 |
| `gb10/px09_cxx_{virtual,recursion,fnptr,static,table,ifconstexpr}.ptx` | code generated for each construct |
| `gb10/px09_cxx_transform.ptx` | 5 instantiations |
| `gb10/px09_cxx_stdpar_transform.ptx` | nvc++ `transform_kernel` (.weak entry, 399 lines) |
| `gb10/px09_cxx_stdpar_minfo.txt`, `px09_cxx_stdpar_entries.txt` | stdpar → CUB radix sort / reduce kernels |
| `gb10/px09_cxx_limits_minfo.txt` | all 4 limit cases accepted at compile time |
| `gb10/px09_cxx_nvcxx_dryrun.txt` | nvc++ driver stages |
| missing | no run output of `px09_cxx_stdpar`, `px09_cxx_thrust`, `px09_cxx_transform` or `px09_cxx_limits` |

### Outline of a full chapter (px09)

1. Kernels as templates: the instantiation list from the PTX, and the triad vs functor PTX diff.
2. What device C++ allows: the neg matrix (rejected and accepted), and what each accepted construct costs in PTX (vtable and indirect call, recursion with a call stack, function pointer to `selp` + call, `long double` demotion).
3. Dialects: the stdmatrix (concepts, libcu++ minimum c++17, constexpr tables); the popc portability trap between nvcc 10.2 and 13.
4. `__host__ __device__` and floating point: the contraction table, with a cross-reference to px04 §"Rounding modifiers and contraction" (px04:670-700) for the PTX side and px06 fast-math.
5. stdpar with nvc++: the driver (dryrun), `-Minfo`, the CUB kernels behind sort and reduce, the limits cases. Timings from `languages.txt`, or "not measured".
6. Thrust: what it instantiates (CUB as well). No timing until it is run.

Avoid repeating ch12_iso_languages (stdpar pi/triad numbers) and px03 (nvcc stages).


## px10_openmp.tex

1. **[gap] Whole chapter**: the chapter quotes no measurement, although `data/raw/compilers.txt` (lines 40-49, 2026-11-24) has the core numbers for `omp_target.cpp` and `acc_kernels.cpp` on the GB10:

   | Build | pi 2^29 | triad 2^25 | naive matmul 1536 | map/entry of 768 MB |
   |---|---|---|---|---|
   | `nvc++ -mp=gpu` | 52.2 ms | 3.334 ms | 6.643 ms | 37.9 ms |
   | `nvc++ -acc=gpu` | 33.0 ms | 3.348 ms | 106.2 ms | 37.6 ms |
   | `-mp=multicore` | 31.4 ms | 8.13 ms | 851 ms | – |
   | `g++ -fopenmp` (target regions run on the host: no offload compiler installed) | 37.3 ms | 7.5 ms | 372 ms | – |
   | CUDA C++ | 37.1 ms | 3.371 ms | 3.787 ms naive / 2.862 ms tiled / 0.433 ms cuBLAS | – |

   Fix: build the chapter around this table. OpenMP pi is 1.58x slower than OpenACC pi, which motivates `px10_omp_pi.cpp`. OpenACC matmul is 16x slower than OpenMP matmul, which motivates `px10_acc_matmul.cpp`.
2. **[gap] px10:45-54, 58-67, 71-85, 89-96 (team sweep, map costs, matmul variants, schedule)**: no artifact holds a RESULT line for `px10_omp_pi`, `px10_omp_mem`, `px10_omp_matmul`, `px10_acc_matmul` or `px10_sched`. A grep for `omp_pi_`, `nomap`, `update_to`, `mm_gv`, `sched_collatz` and `forkjoin` over `artifacts/` and `data/` finds nothing. Only the `-Minfo` files exist. The prose does not claim results, but "This program is a performance diagnostic" and "too many may add scheduling overhead" (53) are unsupported. Fix: say that these programs were compiled but not run before the GB10 failed at 08:42, or run them once the GPU is back. Do not invent results.
3. **[error] px10:63-66 ("On the GB10 they measure unified-memory behavior")**: in the default `-mp=gpu` build the map clauses are real device allocations and copies. compilers.txt gives 37.9 ms for a 768 MB map entry (about 20 GB/s). For Fortran, `-gpu=mem:separate` takes 16.9 ms for the triad against 4.9 ms in managed or unified mode. Only `-gpu=mem:unified` gives unified behaviour. Fix: say the default is separate device memory, carved from the same LPDDR5x.
4. **[error] px10:75 listing `px10_omp_matmul.cpp` lines 13-36**: the range starts below the `#pragma omp target ... collapse(2)` of `mm_int` (source line 12) and stops before `#pragma omp simd reduction(+ : acc)` (38). Both directives the text compares are therefore missing. Fix: `linerange={10-42}`.
5. **[error] px10:50 listing `px10_omp_pi.cpp` lines 19-56**: the range starts at the closing brace of `run()` and stops at the `int32` variant. The `teams65535_tl256` variant (65-74) named at 47-48 is missing. Fix: 21-75.
6. **[gap] px10:83-85 ("A directive ... may still serialize an inner loop or choose an inefficient vector length")**: `px10_acc_matmul.minfo` shows this concretely, and the chapter does not cite it.
   - `mm_auto`: `gang collapse(2)` puts one gang on each (i,j). The k loop then runs as `vector(128)` with an implicit reduction, a 128-lane reduction for every output element. This is the 106 ms mapping (compilers.txt: "this is the slow one").
   - `mm_kernels`: "Loop carried dependence of pc-> prevents parallelization" on the i loop (line 78), so i runs `seq` and only j is gang/vector. Pointer aliasing serializes the outer loop.
   - `mm_seq`, `mm_gv` and `mm_gv256` get `gang, vector(128|256) collapse(2)` with k `seq`, the CUDA mapping.
   Fix: quote these lines.
7. **[gap] px10:31-41 (one source, two directive sets)**: `px10_omp_kernels.minfo` and `px10_acc_kernels.minfo` show that the same loop gets different parallel structure.
   - merit, OpenMP: "Loop parallelized across teams and threads(128)" over chunks, with `chunk_best` sequential.
   - merit, OpenACC: `gang` over chunks (line 89) and `vector(128)` on the inner loop over 1024 sequences, with an implicit reduction (line 44).
   - collatz, OpenACC: "Accelerator restriction: induction variable live-out from loop".
   No timing exists for either build.
8. **[minor] px10:37 listing `px10_omp_kernels.cpp` lines 1-83**: the range stops before the merit loop (85-96), although the text says the file "implements the Collatz and merit-factor kernels". Use 1-102 or 51-99. The line numbers in both `.minfo` files are 1-2 lines off the current source (minfo `59, #omp target` against source line 60; `66 update from` against 64). They were generated from an earlier revision, so regenerate before quoting.
9. **[minor] px10:47-48, 52-54**: `px10_omp_pi.minfo` for `num_teams(65535) thread_limit(256)` still reports "threads(128)", so the clause may not be honoured. This is unverified; a launch-configuration check with ncu or nsys would settle it. `teams loop` produces both GPU and multicore code (minfo line 48), which is worth stating.
10. **[minor] px10:98-111 program list** omits `px10_omp_tasks.cpp`. `px10_omp_tasks.minfo` shows that the file as stored does not compile: "NVC++-S-0155-TARGET construct can contain only one TEAMS construct ... (px10_omp_tasks.cpp: 78)", "compilation completed with severe errors". Per the brief, an earlier version caused the 08:42 MMU fault. The chapter makes no claim about a tasks GPU measurement, so nothing needs retracting. Any future text must not report tasks results: none exist, and the repository source is not the one that ran.
11. **[gap] runtime and link**: `px10_runtime_symbols.txt` (unused) shows `g++ -fopenmp omp_target.cpp` linking `GOMP_target_ext` while running on the host, because no nvptx offload compiler is installed (compilers.txt: "No clang on the GB10"). This is the "right answer computed on the host" trap. The `nvc++` builds link `__nvomp_*` and `__pgi_uacc_*` and the libraries `libnvomp`, `libacchost` and `libaccdevice`. Use it in the runtime section and point to px11 for the shared context.
12. **[minor] Overfull boxes** (book.log, px10 block): lines 25-28 (6.5 pt), 71-74 (2.9 pt).

### Unused artifacts (px10)
| Artifact | Shows |
|---|---|
| `data/raw/compilers.txt` 40-49 | Table in item 1, with the minfo summary for omp_target and acc_kernels |
| `px10_acc_matmul.minfo` | Six OpenACC mappings, including the k-loop vector reduction and the `kernels` aliasing serialization |
| `px10_omp_kernels.minfo`, `px10_acc_kernels.minfo` | Same source, different OpenMP and OpenACC mapping (merit), the live-out restriction (collatz) |
| `px10_omp_pi.minfo`, `px10_omp_matmul.minfo` | threads(128) everywhere, `teams loop` with GPU + multicore code, thread_limit(256) reported as 128 |
| `px10_omp_tasks.minfo` | Compile failure of the stored source |
| `px10_omp_target.ptx`, `px10_acc_kernels.ptx` | `.maxntid 128,1,1`, grid-stride loop (`%nctaid.x * %ntid.x`), `__nvhpc_grid_and_block_reduce_add_double` in shared memory: how the compiler implements the reduction |
| `px10_runtime_symbols.txt` | libgomp vs libnvomp/libacc runtimes, host-only offload with g++ |
| `px11_session_log.txt` / px11 table (px11:622-625) | omp and acc cuBLAS SGEMM 0.431 / 0.434 ms. Already in px11: reference it, do not repeat |

### Outline of a full chapter (px10)
1. Two models and the NVIDIA mapping of each: teams/threads(128) and gang/vector(128), with the minfo lines.
2. The three kernels measured (compilers.txt table) against CUDA C++.
3. Why OpenMP pi is slower: the PTX of `px10_omp_target.ptx`, block 128 with grid-stride, the two-level reduction. Then the team sweep, which is still to be measured.
4. Why OpenACC matmul is 16x slower: the minfo of `mm_auto`, the variants and `kernels` aliasing. Timing still to be done.
5. Data clauses in the default and unified memory modes, with the measured map costs (and px08 OpenACC data entry/update).
6. The host trap: g++ target regions running on the CPU (`px10_runtime_symbols.txt`).
7. Host scheduling (px10_sched), measured on the CPU, which is independent of the GPU outage.
8. What was not measured and why (08:42), and the tasks program as a cautionary note without numbers. Exercises.


## px11_interop.tex

**Timing (directive item 2).**
- `px11_session_log.txt` puts the interactive runs at "about 08:25-08:37". It says the scripted run of `px11_run.sh` (which writes `px11_sgemm.txt`, `px11_mix.txt`, `px11_mix_nvcc131.txt`, `px11_ccall.txt`, `px11_f2c.txt`, `px11_threads.txt`, `px11_acc_stream.txt`, `px11_ldd.txt`) "came later", and that no context could be created from 08:42.
- None of those eight files contains a timestamp, so the scripted run must have fit into 08:37-08:42. That window is plausible: about 50 s of GPU time in `px11_threads` plus compiles and Julia start-up. But nothing in the artifacts shows it.
- `px08_gpu_session.txt` records px08 GPU runs at 08:33-08:42 on the same machine. The "other jobs" that px11 blames for its load were at least partly the book's own px08 experiments, and the px08 session ends exactly at the failure.
- Numbers in px11 found in neither the session log nor the scripted files: items 1-4 below, plus 0xe4467dc09400 (l.294).

1. **[gap]** `px11:1268-1270`, status table `px11:1430`: "With 2^26 elements a single run on separate streams was correct, and with 4,096 elements a single run was wrong". There is no artifact. `px11_acc_stream.txt` has only the 5 + 5 runs at n = 2^20, and `px11_run.sh:44` runs nothing else. The status table nevertheless lists "two extra sizes" as obtained. Add the outputs or delete the sentence and the table entry.
2. **[gap]** `px11:988-990`: "correct in 2 of 3 runs here and in 2 of 3 in an earlier execution of the script; the failing runs returned 1,048,575". The earlier execution has no ordering results in `px11_session_log.txt` (section (c) has only the launch-cost line). `px11_ccall.txt` has one failing run, not several. Fix: "1 of 3 failed (`px11_ccall.txt:13`)" and drop the earlier-execution claim unless the output is added.
3. **[gap]** `px11:760-763` and `px11:774-776`: two control experiments are stated as facts but neither appears in `px11_run.sh` or any artifact. One is "linked with `g++` against a host-only `gfortran` version of the routine failed in the same way"; the other is "compiled by 13.1 with `-arch=sm_121` worked". Add both runs or mark them unrecorded.
4. **[gap]** `px11:1407-1409`: the quoted error "call to cuCtxCreate returned error 999" appears in no artifact (grep of `artifacts/gb10`). This line is the only record of the 08:42 failure mode. Add the terminal output, or copy it from the px08 log if it came from there.
5. **[consistency]** `px11:1420` (status table "(a) ... times from three runs at low load") contradicts `px11:655-656` ("The two new numbers were taken while other jobs ran on the machine"). `px11_session_log.txt:3` says those runs came "before the machine became heavily loaded". Use one description.
6. **[consistency]** `px11:747-749`: "The first run of the linked program printed:" but the listing is `px11_mix_nvcc131.txt`. `px11_run.sh:26-28` produced that file deliberately with the SDK `nvcc` after the `PATH` was fixed, so it is a reproduction, not the first run. Say so.
7. **[consistency]** Section order: `px11:1033` "Experiment (e)" comes before `px11:1070` "Experiment (d)". Renumber, or move (d) before (e). The status and matrix tables use a-e.
8. **[consistency]** `px11:651-653` and Table `tab:px11-sgemm`: the five SGEMM numbers mix days and timers. Julia's 0.597 ms is from `languages.txt`, measured 2026-11-23 with `CUDA.@elapsed` (device events, best of 5). CUDA C++ 0.433 is also from `languages.txt`, 2026-11-23, host timer. CUDA Fortran 0.402 is from `compilers.txt:47`. OpenMP and OpenACC are from 2026-11-24 with `now()` around `cudaDeviceSynchronize`, excluding rep 0 (`px11_dp_sgemm.cpp:50-57`). The chapter proposes `CUDA.@elapsed` as a cause of Julia's +0.164 ms, but event timing normally gives *less* than a host timer. Name the timers in the caption and do not present the 0.16 ms as a property of the host language. The settling measurement is Julia `mul!` timed with a host timer around `CUDA.synchronize()`, in the same session as the others.
9. **[minor]** `px11:727-728`: "twelve undefined `__pgi_uacc_` symbols and the kernel registration function". `px11_nm.txt:39-50` and `px11_mix_link.txt` list 11 `__pgi_uacc_*` symbols plus `__pgi_mcudaRegisterFunctionA` (12 in total). Fix: "eleven ... and the kernel registration function".
10. **[minor]** `px11:293-294`: the host address `0xe4467dc09400` occurs in no artifact. The host pointers that do occur are `0xece959a066c0`, `0xe709464049c0`, `0xe0fd34204a40`, `0xeb51a72005c0`, ... Replace it with one of them.
11. **[minor]** `px11:813-815`: "with `-v` the driver shows that `nvfortran -stdpar=gpu` passes `-unifiedmem` and `-init=unified`". No px11 artifact contains this; the flags appear only in `px08_dryrun.txt` and `px09_cxx_nvcxx_dryrun.txt`. Cite `px08_dryrun.txt`.
12. **[minor]** `px11:164-167`: "the shared libraries ... are the same for OpenACC, DO CONCURRENT and OpenMP". `px11_ldd_short.txt:1-16` shows `px11_mix` (DO CONCURRENT) and `px11_omp_sgemm` only; no OpenACC binary was run through `ldd` (`px11_run.sh:45`). Also, `px11_mix` loads `libcudart` from `/usr/local/cuda` (13.0) and `omp_sgemm` loads it from the SDK (13.1), so "the same" holds only for the `libacc*` set.
13. **[minor]** `px11:1163-1164` and the source listing at l.1088: the table (first execution) is "best of three". `src/compilers/px11_threads.cu:33,39` is the later best-of-5 version, which the status table (l.1426) says was "compiled but could not be run again". Readers get a listing that differs from the program that produced Table `tab:px11-threads`. Say so in the caption.
14. **[minor]** `px11:543` heading "one SGEMM, four hosts" vs. the table caption "from five host programs" (`px11:614`). Use the same count.
15. **[minor]** `px11:202-204`, `997-998`: CUDA.jl source citations ("`lib/cudadrv/context.jl`, line 235", "`STREAM_DEFAULT` in `lib/cudadrv/stream.jl`") have no artifact excerpt. They are unverifiable from the book tree. Add a `grep -n` excerpt to artifacts.
16. **[minor]** `px11:554`: `linerange 53-54` of `cuda_fortran.f90` shows `call system_clock(c0, rate)` and the `cublasSgemm` call; line 53 is noise. Use 54-55 (the call and the `cudaDeviceSynchronize`).
17. **[minor]** Overfull boxes (`book.log`): `px11:202-205` (22.9 pt, the long `\code{cuDevicePrimaryCtxRetain(handle\_ref, pctx.dev)}`) and `px11:498-508` (25.5 pt, `\code{\_\_device\_stub\_\_Z7scale\_kPflf}`). Allow breaks (`\path`/`\seqsplit`) or rephrase.

These were checked and are correct (no action):
- Every `\lstinputlisting` range other than item 16 (`px11_dc.f90` 4-14, `px11_mix.cu` 16-21 and 31-37, `px11_lib.cu` 8-32, `px11_ccall.jl` 6-27 and 29-50, `px11_dp_sgemm.cpp` 36-58 and the 59-66 reference, `px11_f2c.f90` 9-24 and 56-60, `px11_threads.cu` 13-15 and 43-56, `px11_acc_stream.cpp` 27-39, `matmul.cpp` 73-77, `px11_nm.txt` 1-23, 24-50 and 66-73, the notify-file ranges 1-11, 34-44 and 45-57).
- All Table `tab:px11-mix` values, the free-memory deltas (4.5 MB, 1,024 MB, 306.6 MB), 67,043,328 wrong elements, 2^21-2, 16.7 TFLOP/s, the threads table and the six plotted curves, 1.36x, 44 µs, context 0.185-0.188 s, and the managed-memory box (0.141 s, 4.98/3.34 = 1.49, 51.6/4.5 ms).
- Nothing in the "Status of the experiments" table is claimed as obtained without an artifact, except the acc_stream "two extra sizes" (item 1) and the earlier-execution ordering result (item 2).
- No figure is referenced but not drawn: every `\ref{fig:px11-*}` (layers, objects, descriptors, rowcol, sgemm, mix, timeline, threads, serial) has a figure.

## px12_profiling.tex

1. **[error] px12:18-20 ("Floyd--Warshall and bitonic sort, where launch overhead can dominate")**: the chapter's own nsys analyses show the opposite.
   - `px12_nsys_timeline_apsp.txt`, per repetition: host loop 31.1 ms, device busy 62.9 ms, kernel time 58.3 ms, API time 30.6 ms. The device is the bottleneck.
   - The queue depth rises to 1022 launches. From then on `cudaLaunchKernel` blocks for 28-34 µs, one kernel duration, instead of about 2 µs.
   - `px12_nsys_timeline_sort.txt`: host loop 1.1-1.2 ms, device busy 14.3-15.2 ms.
   Fix: state that on the GB10 both programs are device-bound and the launches are hidden by queuing. The interesting result is the about-1024-entry launch queue, after which the host is throttled to the kernel rate. Compare with the TX2 numbers in ch08_hello/ch03.
2. **[error] px12:27-35 (px12_ncu_best.py "keeps the fastest run, reducing noise"; "It retries when another profiler or compute application occupies the device")**:
   - The script waits at most 20 s for other compute applications, ignores processes named `ollama` (line 22), and then profiles anyway. It retries only when no report file was written.
   - The reports it kept are contaminated. The SM frequency in `px12_ncufull_*.txt` is 249 MHz for mm_naive, 515 MHz for pi, 701 MHz for los, 755 MHz for fplan, 807 MHz for mm_tiled, 969 MHz for triad, 992 MHz for merit and 1.00 GHz for pdf. Only apsp, lower and sort run at 2.14 GHz.
   - "Achieved Occupancy" is 114.16 % for mm_naive and 107.56 % for sort, which is impossible.
   - Durations are several times those of the single-run reports: mm_naive 69.72 ms against 4.74 ms (`ncu_mm_naive.txt`), los 14.21 against 4.28 ms, merit 7.43 against 3.36 ms, pdf 8.95 against 3.92 ms (`px12_ncu_*.txt`, 2.14 GHz).
   - triad shows 11.23 % memory throughput, at 8.52 ms against 3.48 ms.
   Fix: describe the script as it is, discard the `px12_ncufull_*` set or label it contaminated, and use the 2.14 GHz `px12_ncu_*.txt` and `ncu_*.txt` reports. The 20-thousand-PID span (1004298-1024319) shows a busy host.
3. **[error] px12:30 listing `px12_ncu_best.py`, bug**: when no report is produced, `best` stays `None` and `print("BEST", tag, "%.4f ms"%best)` raises TypeError. The reports for `power` and `fplan131072` are missing: `px12_ncufull_power.txt` and `px12_ncufull_fplan131072.txt` each contain only "Could not open report file". Fix: handle the failure, and mention that those two kernels have no full report (power has a clean `px12_ncu_power.txt`, taken at 1.10 GHz).
4. **[error] px12:49 (`python3 src/compilers/px12_ncu_best.py 4 triad`)**: the script runs `../bin121/%s_gpu` relative to the current directory, hard-codes `/usr/local/cuda/bin/ncu`, and writes `rep_*`/`px12_ncuraw_*` into the current directory. From the repository root the command fails. Fix: give the working directory (a sibling of `bin121/`) or add a binary-directory argument. In the same listing, `./bin/apsp_gpu` should be the sm_121 build `bin121/apsp_gpu` (the path in `px12_ncu_apsp.txt`). Also, `nsys export` after `--stats=true` hits an existing `prof.sqlite`; the script header says `--stats=true` already writes it, so the step is redundant.
5. **[error] px12:55-56 (interpretation rules)**:
   - "low occupancy with high register pressure means the kernel limits resident warps": the lowest occupancies measured are not register-bound. `fplan` reaches 4.16 % achieved with a grid of 32 blocks x 64 threads, fewer blocks than the 48 SMs. `pdf` reaches 25.0 % with 256 blocks x 128 threads, 0.44 waves. `merit` reaches 55 % with 512 blocks, 0.89 waves. All three report theoretical occupancy 100 % and "Block Limit Registers" of 16.
   - "high DRAM throughput means memory-bound": the GB10 reports carry no DRAM-throughput line in Speed of Light; there is "Memory Throughput" and `lts__d_sectors_fill_sysmem`. And the memory-bound triad shows 11 % under contention.
   Fix: teach from the measured cases (grid underfill, waves per SM) and name the GB10 metrics.
6. **[consistency] px01_execution.tex:275-279 and 1025-1027**: px01 says "The two profiler runs of Chapter ch:profiling confirm ... 1012 calls of cudaLaunchKernel ... 4.11 µs ... 56.3 µs", and refers to that chapter for "the tool and the commands". px12 reports neither run. Fix: add the nsys results (`px12_nsys_timeline_sort.txt`: 1012 launches, API mean 4.11 / median 3.12 µs, kernel mean 56.27 µs; apsp: 6144 launches, API mean 15.12 / median 2.37 µs, kernel mean 28.41 µs) and the ncu runs to px12.
7. **[gap] px12:53-54 ("may require appropriate driver permissions")**: there are concrete failures.
   - TX2: `tx2/px12_nvprof_sort.txt` shows "ERR_NVGPUCTRPERM ... No kernels were profiled".
   - GB10 CPU: `px12_perf.txt` shows `perf_event_paranoid` = 4, so `perf stat` gives "No supported events found".
   - GB10: `px12_nsys_sort_clean.txt` shows "CPU IP/backtrace sampling not supported" and "CPU context switch tracing not supported".
   The TX2 fallback is `tx2/px12_tegrastats_apsp.txt`: GR3D_FREQ 99 % in 21 of 30 samples, one A57 core at 100 % at 2035 MHz during the run (spin-wait on synchronization). Fix: one section on what each machine allows.
8. **[gap] Shared-device evidence**: `px12_nvidia_smi.txt` shows the GB10 at 96 % utilization, 21.75 W and 2528 MHz while the suite was not running, with the same reading in three dmon samples. That directly explains items 2 and 5 and should be shown as the reason to check clocks and other processes before trusting counters.
9. **[gap] Unused clean ncu data** (`px12_ncu_*.txt`, all 2.14 GHz except power). These are the eight kernels that px01 does not cover, since px01 uses `ncu_{collatz,fplan,matmul,mm_naive,mm_tiled,pi,triad}.txt`:

   | Kernel | Duration | Memory % | SM % | Regs | Achieved occupancy | Grid x block |
   |---|---|---|---|---|---|---|
   | apsp | 94.1 µs | 13.6 | 16.3 | 16 | 83.4 % | 16384 x 256 |
   | los | 4.28 ms | 25.5 | 68.6 | 21 | 86.3 % | – |
   | lower | 1.22 ms | 46.3 | 14.2 | 18 | 85.5 % | – |
   | merit | 3.36 ms | 0.07 | 85.4 | 28 | 55.2 % | 512 x 128 |
   | pdf | 3.92 ms | 33.4 | 33.4 | 30 | 25.0 % | 256 x 128 |
   | power (1.10 GHz) | 42.75 ms | 23.5 | 11.2 | 40 | 44.1 % | – |
   | sar | 2.50 ms | 99.0 | 99.0 | 38 | 85.1 % | – |
   | sort | 137 µs | 16.4 | 4.7 | 16 | 87.8 % | 8192 x 256 |

   Each file also carries the benchmark's own RESULT line from the profiled run. Fix: present these.
10. **[minor] Timing of the profiler runs**: the px12 artifacts carry no timestamps (mtimes are copy times), so whether they precede the 08:42 failure cannot be shown. The prose quotes no numbers, so there is nothing to retract. Mark the source session when numbers are added (the compilers.txt header gives 2026-11-24).
11. **[minor] Listing ranges**: px12:16 uses `linerange={1-45}` on the 46-line `px12_nsys_timeline.py`, dropping the final queue-depth print. px12:30 uses 1-55 on a 52-line file. Use 1-46 and 1-52.
12. **[minor] Overfull box** px12 lines 25-29 (41.0 pt, book.log).

### Unused artifacts (px12)
| Artifact | Shows |
|---|---|
| `px12_nsys_timeline_{apsp,sort}.txt`, `px12_nsys_{apsp,sort}_clean.txt` | Per-repetition host and device times, API distribution, queue depth saturating at 1022 with launch blocking at 28 µs, osrt summary (poll/ioctl) |
| `px12_ncu_*.txt` (8) | The table in item 9 |
| `px12_ncufull_*.txt` / `px12_ncuraw_*.csv` (15) | Contaminated full-set reports: frequencies 249 MHz-2.14 GHz, occupancy above 100 %. Usable only as a cautionary example, plus the extra lts/l1tex metrics (e.g. triad: 536.87 MB loaded, 268.44 MB stored, 16.96 M sysmem fill sectors, matching 805 MB of traffic) |
| `px12_nvidia_smi.txt` | Device busy at 96 % from other users |
| `px12_perf.txt` | perf blocked (paranoid 4) |
| `tx2/px12_nvprof_sort.txt`, `tx2/px12_tegrastats_apsp.txt` | No counters on the TX2; tegrastats as the fallback |
| `data/raw/compilers.txt` "profilers" block | nsys/ncu summary dated 2026-11-24 (mm_naive at 2.14 GHz, 93.06 % memory, 96.67 % achieved, block limits) |

### Outline of a full chapter (px12)
1. Tools available on each machine and what each one refuses (TX2 nvprof, perf, nsys CPU sampling).
2. Nsight Systems on sort and apsp: the timeline script, host loop vs device busy, the about-1024 queue limit, and what "launch overhead" really costs here. Reconcile with px01's 1.93 µs and ch08's queued-launch numbers.
3. Nsight Compute on the eight kernels that px01 does not cover (clean table). Name the limiter of each: grid underfill (pdf, merit), compute (merit, los), memory (sar, lower).
4. Profiling on a shared device: the contaminated best-of runs (clock, occupancy above 100 %, 15x durations), nvidia-smi at 96 %, and a correct procedure (check `nvidia-smi --query-compute-apps`, lock clocks, compare the SM frequency line).
5. Fixed `px12_ncu_best.py` and its correct invocation. Exercises.


## Appendix: outage notes and fix lists per block
### GPU-measurement artifacts and the 08:42 outage (px02 / px05 / px09 scope)

- `px02_access_gb10.txt` is dated 2026-11-24 and states that the GPU became unavailable before the managed-memory program and the Nsight memory sections could be run. Its RESULT lines are consistent with having been taken before 08:42. Any prose presenting managed-memory results from `px02_devmem_managed.cu` (px02:56-66) describes a measurement that was not taken.
- No artifact contains run output of `px09_cxx_stdpar`, `px09_cxx_thrust`, `px09_cxx_transform` or `px09_cxx_limits`. px09:30-34 and 48-51 describe their run-time behaviour; no such measurement exists.
- `px09_cxx_fma.txt`, `px09_cxx_neg.txt` and `px09_cxx_stdmatrix.txt` contain GPU run output (checksums, device bit patterns) but no timestamp. Their time relative to 08:42 cannot be established from content (unverified).
- The px05 SASS files are compiler output only; no GPU needed. `tx2/px05_sass_sm62_timing.txt` was run on the TX2, not the GB10.
### Cross-cutting (px08 / px10 / px12)
- ch12:273-283 and ch09:227 ("intrinsic matmul never offloaded") contradict `px08_gpu_session.txt` and `px08_matmul_symbols.txt` (0.42-0.52 ms with `-cuda` and cutensorex). Fix all three chapters together.
- px01 forward-references profiler runs in px12 that px12 does not contain.
- All three chapters cite programs whose GPU runs either exist but go unquoted (px08, px10 core kernels, px12) or were never made (px10 sweeps). They should state the 08:42 cutoff once, in one place, and list what was not run.
- Truncated `\lstinputlisting` ranges are systematic. Five listings cut off exactly the code the prose describes: px08 acc, portable and cuda_fortran; px10 omp_matmul and omp_pi.

### Top fixes (this block)
1. Correct the matmul placement story across px08, ch12 and ch09 using `px08_gpu_session.txt` and `px08_matmul_symbols.txt`.
2. Replace px12's "launch overhead dominates apsp/sort" with the measured device-bound timelines and the 1022-deep queue.
3. Retract or label `px12_ncufull_*` (contaminated: 249 MHz-2.14 GHz, occupancy above 100 %), fix the description of `px12_ncu_best.py`, and use `px12_ncu_*.txt`.
4. Put the compilers.txt OpenMP/OpenACC table into px10, and say which px10 programs were never run.
5. Fix the five truncated listing ranges (px08:56, 88, 111; px10:50, 75).
6. px08 / px10: the default memory mode makes data clauses real copies (170 ms entry, 61.5 ms update, 37.9 ms map).
7. px08: the DEV segfault and the async check=0.0 as the two lessons of intrinsic placement.
8. px12: fix the bug in px12_ncu_best.py and the invocation command.
9. px08: correct the descriptions of the Chapter1-5 examples and the Makefile claim.
10. px12: add the permission and tool failures (TX2 nvprof, perf, nsys CPU sampling) and the nvidia-smi 96 % evidence.

## Cross-cutting

- **Two authorship layers.** The six long chapters are artifact-driven, and their numbers match the artifacts almost everywhere
  (px03 `--time` table, px04 opcount re-run reproduces `px04_opcount.txt` exactly, px01 ncu tables).
  The six short chapters (px02, px05, px08, px09, px10, px12) are generic. They ignore most of their own measured artifacts and in
  several places contradict them. Each needs a rewrite from its artifacts; outlines are given in the chapter sections above.
- **Truncated `\lstinputlisting` ranges are systematic in the short chapters.** The range stops just before the code the prose
  describes: px02 (`gather_k`, `aos_one_k`/`soa_one_k`, `hist_global_k`), px08 (l.56, 88, 111), px09 (`transform_k`,
  `std::sort`), px10 (l.50, 75). px07 has one as well (`px07_alloc_llvm`, l.28-36 omits the store on l.37). Recheck every range
  in the part.
- **Intrinsic `matmul` placement.** ch12:273-283 and ch09:227 ("not offloaded") contradict `px08_gpu_session.txt`: 0.000513-0.000515 s
  with `-stdpar=gpu -cuda -cudalib=cutensor,curand -DCT -DSYNC` against about 0.114 s for every other build, and `-DDEV` segfaults.
  Fix px08, ch09 and ch12 together.
- **Stale CPU ratios.** px07 "2.8 to 7.9 times a Cortex-A57" uses the A725 ("1 thread") numbers. The X925 figures give 3.7-15.8.
  Grep the part for other per-core ratios against `data/raw/spark_cpu_x925.txt`.
- **One statement of the outage.** px03 (l.1176-1179), px08, px11 and px02 each mention the 08:42 failure differently. Say it
  once (in px01 or the part intro), list what was not run (px02 managed, px10 sweeps, px09 stdpar/Thrust runs, the Nsight memory
  sections), and mark every GB10 number that has no artifact.
- **Shared-machine contamination.** `px12_ncufull_*` show SM clocks from 249 MHz to 2.14 GHz and achieved occupancy of 107-114 %.
  px11 blames "other jobs" for its load, but the px08 GPU session (08:33-08:42) ran at the same time.
  Any comparison across those runs needs a caveat.
- **Forward references that do not land.** px01 cites profiler runs "in Chapter px12" that px12 does not contain.

## Top 10

1. Fix the 11 undefined chapter references (rename the 4 labels or the 11 refs; table above).
2. Rewrite px03 l.1429-1433. `px03_dc_all_listing.txt` shows 3 sm_75 cubins **and 2 PTX files**, not "one cubin and no PTX".
   Either add an artifact for "poly(3) = 16" or drop it.
3. px01 register arithmetic: the TX2's 32768 is the per-block limit, not the register file (cc 6.2 has 64K per SM). The GB10
   ceiling at full occupancy is 40 registers (allocation in units of 8), not 42.7. Redo table rows and l.836-838, 841-843.
4. Correct the `matmul` offload story in px08 + ch09 + ch12 from `px08_gpu_session.txt` / `px08_matmul_symbols.txt`.
5. px03 first-launch table rows 3/4/7/8 and the CUDA_CACHE_PATH numbers have no GB10 artifact. Add the logs or mark them as not preserved.
6. Fix every truncated listing range in px02, px07, px08, px09, px10.
7. px12: replace "launch overhead dominates apsp/sort" with the device-bound nsys timelines (launch queue full at about 1022);
   retract or label the contaminated `px12_ncufull_*` numbers; fix the `px12_ncu_best.py` crash path.
8. px06: π agreement is 13 digits, not 15 (GPU 3.1415926535897931 vs host 3.141592653589814, and the sums use different orders).
   Also fix `__nv_sin.exit` (label on l.54, not 41) and "no vector instructions" (the sin PTX has `ld.global.nc.v2.b64`).
9. px02/px09: remove the run-time claims for programs that were never run (`px02_devmem_managed.cu`; px09 stdpar/Thrust/transform/limits).
   Fix the contradicted claims: collatz speeds up 20x vs triad 2.1x, the stride cost peaks at 16, and the constant-memory table is 26x slower than global.
10. Rebuild px05, px10 and px12 from their unused artifacts: px05 SASS sweep (sm_30/62/75/121, NOP-padded FP64 pi on newer targets);
    px10 OpenMP/OpenACC timings from `data/raw/compilers.txt` + `-Minfo` mappings; px12 clean `px12_ncu_*.txt` table.
    Also px07's stale CPU ratio and its walk-through details (`%77`, 340-char line, 952/805 DWARF lines).

## Applied

Scope: px01-px11 (px12 not touched). Chapter labels: the four `\label`s had already been changed to the short forms
(`ch:devmem`, `ch:fortran`, `ch:cxx`, `ch:openmp`) before this pass. All eleven chapters build with `./one.sh`. No new
overfull box wider than 10pt; the boxes left are older ones (px03 has 15 of them, from long `\code{\artgb/...}` paths).

### px01
1. applied: TX2 per-SM register file 64K (the device query gives only the per-block limit); table row is now 32 / 40; caption says this; "twice the registers" removed; the l.836 example redone (6 blocks, 48 of 64 warps, 75 %).
2. applied: allocation unit of 8 stated (pi 16, mm_naive 6 checked against the ncu files); GB10 ceiling 40; fplan and mm_tiled sit on it.
3. applied: stability claim replaced by "only the minima were kept".
4. applied: "serialized, or combined ... per address".
5. applied: 8 %.  6. applied: eight years.  7. applied: "through the device in 455 waves of 288".
8. partially applied: Fig. px01-gran now cited; unused labels left (harmless).
9. partially applied: the two path overfulls fixed; the 9.2pt table box left.

### px02 (short chapter; not rewritten)
1. partially applied: one table of the batch minima (tab:px02-min) from `px02_access_gb10.txt`; no full chapter.
2. applied: the managed program is stated as not run; memkinds numbers given by reference to px11 (new label `sec:px11-managed`).
3. applied: prefetch/cudaMemAdvise marked as expectation, not measured.
4. applied: linerange 44-57.  5. applied: formula `x[i*stride]`, offset runs described with numbers.
6. applied: linerange 60-77.  7. applied: linerange 85-100.
8. applied: non-monotonic stride curve, 239 GB/s at stride 1; cause past stride 8 stated as not established.
9-12. applied as one sentence each (gather, AoS/SoA, histogram/pdf, ring with the PTX `.local` depot and STACK:512).
13. applied (one paragraph, constant 26x slower than global).  14. applied (minima under contention, 3.268 vs 0.561 ms).
15. left for author (one ncu profile under load; nothing in the text uses it).
16. applied: px02 now has a short paragraph on the memories (with pointers to px04 sec:px04-shared / fig:px04-spaces) and the cudaMalloc pointer rule; px03:527 now points to `sec:px11-memory`. px11:308 still says a cudaMalloc address "is not mapped into the host process" with a ref to ch:devmem; px02 states the programming-model rule, not that hardware fact (author to check).
17. applied (zero-copy 3.74 vs 3.34 ms).  18. applied (path breaks).  19. applied (section title "on the GB10").

### px03
1. applied: paragraph rewritten from `px03_dc_all_listing.txt` (3 sm_75 cubins + 2 PTX); "poly(3) = 16" dropped.
2. applied: rows 3/4/7/8, CUDA_CACHE_PATH runs, user cache, "no kernel image" output, 1 ms first launch, 39.7 MB all marked "not preserved".
3. applied: per-kernel spreads used; apsp and naive matmul named as possible regressions (also collatz, los faster); Summary 9, l.1239 and the Recommendation updated.
4. applied: three major versions.
5. partially applied: caption says the table's files were not preserved and that 2,511 vs 2,508 is unreconciled (no new artifact can be made).
6. applied: "349 of the 567" and "output not saved" (script in src/ not touched).
7. applied: PTX image in the -dlto object mentioned; LTO disassembly marked not preserved.
8. applied: qualified (host preprocessing; line 26 of the dry run explained); figure label "host preprocessing".
9. applied: .ii line counts, ldd list, libnvidia-nvvm70 listing marked not preserved.
10. applied: 2,762 bytes.  11. applied: "the JIT compiler of the TX2", with the differences listed.
12. applied: "30 lines of" removed.  13. applied: elided in listing, read in the full -keep file.
14. applied: table note "(no image)" and a sentence that firstlaunch does not check the status.
15. left (unused label, harmless).  16. left for author (pre-existing path overfulls; no new ones).

### px04
1. applied: 11,984 bytes removed.  2. applied: report is for triad_default; triad_fused uses four.
3. applied: three errors, one per entry.  4. applied: a/f-suffixed targets.  5. applied: restricted to the two targets tried.
6. applied.  7. applied ("NVVM's choice").  8. applied (pdf.cpp 7-11 listed).
9. applied in the walk-through (l.977), l.50 and the sm_121 comparison; Table tab:px04-regs left as is (its column is "Largest declaration", which is correct).

### px05 (short chapter; not rewritten)
1. applied: replaced by the measured divergence cost (px01 ref) and the 20.4x vs 2.1x GPU/CPU speedups.
3. partially applied: section kept, now cross-references px01 and quotes the 1.660 ratio instead of repeating the argument; the SASS of the loop (BSSY/BSYNC) not added.
4. applied: STACK vs LOCAL vs spills, with the resusage lines.
11. applied: `-x cu`, `.cpp`, and the `nvdisasm -plr/-bbcfg` commands.
12. applied: linerange 1-39.  14. applied (path break; a new 5pt box remains).
2, 5-10, 13: left for author (gaps / full-chapter outline).

### px06
1. applied: totals differ by 2e-14; summation-order confound stated.  2. applied: line 41 branches to the label on line 54.
3. applied: no vector arithmetic, only v2/v4 loads and stores.  4. applied: "fp_kernel! results on random data".
5. applied: caveat for plain mul.f64/add.f64.  6. applied: restricted to sm_75/sm_121.
7. applied.  8. applied (exercise rephrased; no undef in the file).
9. partially applied: one sentence says GPUCompiler/nvvm.h quotations were read on the GB10 and are not in the artifacts; tools table caption says the `which` output was not saved.
10. applied (presence marker; not traced).  11. applied: 44 lines.  12. applied.

### px07
1. applied: linerange 28-37.  2. applied: X925 ratios (3.7-15.8, pi 28.4, pdf 56.2) with ref to Appendix A tab:appA-x925; A725 possibility stated.
3. applied: core unknown (not pinned).  4. applied.  5. applied: 339 characters.  6. applied: several hundred (588).
7. applied: 952 lines from .debug_abbrev, 805 `.b8`.  8. applied: the 0.07-0.10 s gap stated, candidates named as unmeasured.
9. applied: ptxas 13.5 (with the 13.4-runtime discrepancy), 123 overrides, TX2 expansion all marked not saved.
10. applied: marked as not in the artifacts.  11. applied: "we expect ... did not dump".
12. applied in the chapter (CUDACore 6.5.1 named once; table and legend). `src/Chapter12/julia_kernels.jl:2` ("CUDA.jl 5.x") not changed (src/ is out of scope) - author.
13. applied ("STREAM triad of Ch. memory, in the Julia form of Ch. iso").  14. applied.  15. applied: about a third.
16. rejected: with `wc -l` both ASCII files give 25 (TX2) and 39 (GB10); the comparison is like for like.
17. applied.  18. partially applied (table header fixed by \shortstack; the timeline figure box left).  19. left (no data).

### px08 (short chapter; not rewritten)
1. applied: matmul table in prose, symbols, the rule (-cuda + cutensorex + device-addressable arrays). ch12:273-283 and ch09:227 not touched (not assigned) - must be corrected to match.
2. applied: -DDEV segfault as counterexample; "most predictable placement" qualified.
3. applied: SYNC pitfall (check=0.0) and "correctness of the fast rows not verified (no check values; GPU dead since 08:42)".
4. applied: linerange 13-54.  5. applied: linerange 37-67.  6. applied: 1-62.
7. applied: data entry 0.170 s / update 0.0615 s, multicore 0, mem:separate 16.9 vs 4.9 ms, -unifiedmem in the stdpar dry run.
8. applied (one sentence: cuBLAS Rayleigh 1.26-1.29 s vs 0.92 s multicore; no longer "a good example").
11. applied: Makefile sentence removed (src/Chapter1/Makefile itself not changed).
12. applied: average, eig, calculatepi, disk corrected; also gen_pytriple (it has no OpenMP target form); "no GPU construct" stated.
13. applied: 31-40.  14. applied: 1-60 (build lines not added).  15. partially applied (57.7pt path fixed; 15.6pt left).
9, 10: left for author (gaps).

### px09 (short chapter; not rewritten)
1. applied: 13-37.  2. applied: two listings 54-75 and 105-124.
3. applied: contraction table; rule "both contract or neither"; `dist` named.
4. applied: radix sort / reduce kernels from the minfo and entries files; "not run, no timing"; "main cost" dropped.
5. partially applied: the five instantiations listed; "PTX not compared, not timed" stated.
7. applied: compile acceptance only, runs missing.  9. applied: file name, ref to ch:iso.
10. applied: 27-43.  11. applied (Summary wording).
6, 8, 12: left for author.

### px10 (short chapter; not rewritten)
1. applied: the compilers.txt table (omp_target / acc_kernels / multicore / g++ / CUDA) with the 1.58x and 16x ratios.
2. applied: the px10_* programs stated as compiled, not run before 08:42; "too many may add scheduling overhead" softened.
3. applied: default -mp=gpu is separate device memory; 37.9 ms map entry, 16.9 vs 4.9 ms Fortran.
4. applied: 10-42.  5. applied: 21-75.  6. applied (mm_auto, mm_kernels, gang-vector variants from the minfo).
8. applied: linerange {18-69,78-96}; minfo line offsets not quoted, so nothing to regenerate.
11. partially applied (the g++ host trap stated from compilers.txt; px10_runtime_symbols.txt not cited).
7, 9, 10, 12: left for author.

### px11
1. applied: extra sizes deleted; status row now "5 + 5 runs at 2^20 / other sizes to repeat".
2. applied: "1 of 3 failed (px11_ccall.txt line 13)"; earlier-execution claim dropped.
3. applied: both controls marked as not recorded.  4. applied: marked not preserved.
5. applied: "before the machine became heavily loaded" (session log).  6. applied: listing is a later reproduction by px11_run.sh.
7. applied by moving section (d) before (e) (renumbering would have contradicted the letters in `px11_run.sh`); (e) now says "the library of experiment (c)".
8. applied: timers and dates in the caption; the 0.164 ms no longer presented as a host-language property; event timing remark; settling measurement named as not made.
9. applied: eleven.  10. applied: 0xece959a066c0.  11. applied: -dryrun, cites px08_dryrun.txt.
12. applied.  13. applied (caption).  14. applied ("five hosts").
15. partially applied (context.jl citation marked; stream.jl citation left).  16. applied: 54-55.
17. partially applied (the 22.9pt box is gone after the edits; the 25.5pt box left).
