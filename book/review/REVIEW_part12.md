# Review, part 1-2: chapters ch00-ch15

Scope: `book/chapters/ch00_front.tex` ... `ch15_optimization.tex`. Ground truth: `data/summary.txt`, `data/raw/*`,
`artifacts/gb10/*`, `sysinfo/*`, `../src/bench/*`, `../src/Chapter12/*`. Profiler files: `artifacts/gb10/ncu_*.txt`
(all at 2.14 GHz SM clock), `px12_ncu_*.txt` (2.14 GHz except power 1.10 GHz), `px12_ncufull_*.txt` (SM clock varies
249 MHz-2.14 GHz; durations not comparable, some percentages >100 %), `nsys_*.txt`, `px12_nsys_timeline_*.txt`.

## ch00_front.tex

1. **[error]** ch00:11-31, title page overflows. The rendered PDF (page 1) holds name, title, subtitle and the PNG; the TikZ
   schematic and "Draft of \today" spill onto a second page (page ii, with running head). Fix: shrink the image (e.g.
   `width=0.5\textwidth`) or drop the TikZ block from the title page, and check with one rendered page.
2. **[error]** ch00:11, `figures/BLACKWELL_BOOK.png` is an AI-style rendering, not a picture of the hardware: it shows a
   PCIe add-in card with edge connector (the GB10 is an SoC in a desktop box, not a card), an NVIDIA logo, garbled text
   ("Traveling Salasman Problem", fake "Fortran code"). On a title page it reads as a depiction of the GB10 and uses a
   trademark. Also 9.97 MB, 2560x1440, 16-bit RGBA (`file figures/BLACKWELL_BOOK.png`); book.pdf is 11.7 MB, i.e. the
   image is ~85 % of the PDF. Fix: replace with an own diagram or a labelled photo with permission; if kept, convert to
   8-bit JPEG (~300 KB) and remove the logo / garbled text.
3. **[minor]** ch00:13-29, the title-page TikZ (10 X925 row, 10 A725 row, 4x12 SM grid, memory bar) is unlabelled and
   looks like a die arrangement. Either caption it "schematic" or drop it (the ch03 figure covers it).
4. **[error]** ch00:59-60 "twenty Arm cores and a Blackwell-generation GPU ... on one chip". The GB10 is a two-die
   package (CPU die + GPU die joined by NVLink-C2C); `nvidia-smi -q` reports "GPU C2C Mode: Enabled"
   (`../systeminfo/SYSTEM_INFORMATION/NVIDIA_SMI_Q.txt:55`). Fix: "in one package".
5. **[minor]** ch00:57-58 "Sixteen years later": Cell book 2009 to 2026 is 17 years (Cell itself 2005/06).
6. **[minor]** ch00:96-99 "the two single-precision kernels that do not (matmul and sar)" implies the others are not
   single precision; apsp and pdf are `float` too (`apsp.cpp:7`, `pdf.cpp:7`). Fix: "two of the single-precision
   kernels".
7. **[minor]** ch00:80 "span about ten years" vs ch01:49 "more than a decade" vs ch07:22 "about twelve years". Pick one.

## ch01_introduction.tex

1. **[error]** ch01:250-252 "GPU times ... include copying the result back to the host when the result is an array".
   False for four kernels: `triad.cpp:35-39` (copy timed separately), `lower.cpp:42`, `matmul.cpp:62,68,82`,
   `sar.cpp:57` copy after the timed region. Included for collatz, merit, pi, sort, apsp, los, pdf, fplan, power. Fix:
   list which kernels include the copy.
2. **[error]** ch01:250 "best of three or more runs" for GPU times: `merit.cpp:53` and `matmul.cpp:58` (naive) are
   `best_of(2)`. Preface (ch00:105) correctly says "two to five". Fix: "best of two to five".
3. **[consistency]** ch01:132 "3.9 GHz of the Cortex-X925" vs ch03:170 "X925 4004 MHz" (`sysinfo/spark/LSCPU.txt`:
   max 4004 MHz). ch02:76-77 gives both. Use "3.9-4.0 GHz" everywhere.
4. **[minor]** ch01:164-167 the "upper bound" 29.7 TFLOP/s uses the deviceQuery max clock 2418 MHz, but
   `artifacts/gb10/px12_nvidia_smi.txt` shows the GPU at 2528 MHz under load. Say "at the reported clock".
5. **[minor]** ch01:198 "1 CPU thread (triad) 43.0 GB/s" is the A725 core; X925 is 42.5 (`spark_cpu_x925.txt`). Harmless
   here, but label it like ch02 does.

## ch02_cpu.tex

1. **[error]** ch02:285-288 "The single-thread run already moves about 62 GB/s ... so it is limited by memory". 62 GB/s
   exceeds the 43 GB/s that the same core gets from DRAM in the triad (ch02:230); a rate above the DRAM rate means
   the data is (partly) cache-resident, the opposite conclusion. The X925 single thread (0.6746 s,
   `data/raw/spark_cpu_x925.txt`) gives 12 B x 8.59e9 / 0.6746 s = 153 GB/s. Fix: drop "limited by memory".
2. **[gap]** ch02:259-275 Table cpu-apsp: rows 2/5/10 spread (0.86, 0.34, 0.21 s), "20 unbound 0.56 s" and "bound
   0.12 s" have no source in `data/raw/` or `artifacts/` (only 1.661, 1.543 and 0.177991 s exist in
   `spark_cpu.txt`/`spark_big10.txt`). Fix: add the raw RESULT lines to `data/raw/` or drop the rows.
3. **[error]** ch02:66-69 "the host limits the program whenever the kernels are short: the sorting network ... 253
   launches ... Floyd--Warshall ... the time between launches is host time". The nsys timelines contradict this:
   sort, host loop 1.09-1.21 ms vs device busy 14.3-15.2 ms per repetition, queue depth reaches 239
   (`px12_nsys_timeline_sort.txt`); apsp, host loop 31 ms vs device busy 62.4-62.9 ms (`px12_nsys_timeline_apsp.txt`).
   The device, not the host, is the bound on the GB10. Fix: rewrite with these numbers.
4. **[consistency]** ch02:285-287 counts 12 B/update (62 GB/s) for the same 1.66 s run that ch11:241-251 counts as
   8 B/update (39 GB/s). Use one accounting.
5. **[minor]** ch02:336-339 "We did not use [perf]": `artifacts/gb10/px12_perf.txt` shows perf is unusable
   (`perf_event_paranoid` = 4, "No supported events found"). Say so; it is the reason.

## ch03_gpu.tex

1. **[error]** ch03:123-129 vs Table 3.1 (ch03:92,97,110): the listing includes `sysinfo/spark/DQ.txt` (driver/runtime
   13.0/13.0, 122572 MB, "Run time limit on kernels: Yes"), while Table 3.1, Fig 3.1 (122570 MB) and Appendix A
   (`appA_machines.tex:176` includes `DQ_CUDA13_1.txt`) use the CUDA 13.1 query (13.0/13.1, 122570 MB, "No"). The
   listing contradicts the table it claims to summarize ("the GB10 column ... summarizes the same report") on three
   lines. Fix: include `DQ_CUDA13_1.txt` or drop the listing (it duplicates Appendix A).
2. **[error]** ch03:175 "122572 MB reported" (from DQ.txt) vs ch03:65, ch03:97, ch04:27,159 "122570 MB". Same fix.
3. **[error]** ch03:168,177 system table is stale relative to the measurement date: "Ubuntu 24.04.3, Linux
   6.11.0-1016" (INXI) and "driver 580.95.05" (`NVIDIA_SMI_Q.txt`, timestamp 23 Oct 2025), but
   `sysinfo/spark/TOOLCHAIN.txt` has Ubuntu 24.04.5, kernel 7.0.0-1025-nvidia, and `NVIDIA_SMI_2026_11_23.txt` (the day
   of the runs) has driver 580.178.04, as ch07:37,43 say. Fix: use the Nov 2026 files; cite files that are inside
   `book/sysinfo/spark/` (NVIDIA_SMI_Q.txt is not there).
4. **[error]** ch03:201-206 floorplan puts one 12 MB L3 under the ten X925 and the other under the ten A725. The CPU
   numbering is two clusters of 5+5: `PROC_CPUINFO.txt` part numbers 0xd87 (A725) on CPUs 0-4, 10-14 and 0xd85 (X925)
   on 5-9, 15-19; ch02:102-103 and Fig 2.2 draw it that way. Fix: two clusters, each 5 X925 + 5 A725 + L3.
   (`/sys/devices/system/cpu/cpu*/cache/index3/shared_cpu_list` would settle it.)
5. **[error]** ch03:184-188, 221-232 floorplan presentation. It is labelled schematic and not to scale (good), but (a)
   "On-chip fabric" and one SoC boundary hide the two-die structure; the NVLink-C2C link between CPU and GPU dies is
   what "GPU C2C enabled" means, yet C2C is drawn as an I/O box "PCIe / C2C / display" at the bottom; (b) "2x
   ConnectX-7": inxi lists four MT2910 PCI functions (`INXI_FXZ.txt`), which is one dual-port NIC exposed as several
   functions - unverified either way, say "ConnectX-7 NIC". (c) Section title "floorplan" in a book with a
   floorplanning chapter suggests a physical layout; call it "block diagram".
6. **[minor]** ch03:217-218 in the rendered figure the "48 SMs, 128 CUDA cores/SM, CC 12.1" note is overprinted by the
   "L2 cache 24 MiB" box (book.pdf p.19). book.log: overfull 20.3 pt at lines 240-243 (figure 162 mm wide).
7. **[gap]** ch03:131-140 "kernels limited by arithmetic land near [44.6]": cherry-picked. GB10/TX2 GPU ratios
   (`summary.txt`, GPU generations): sar 132, pdf 123, collatz 65, apsp 48 also. sar is the FP32 multiply-add kernel
   of Table 3.4 and lands at 3x the figure. The two quoted examples are not shown to be arithmetic-bound: ncu
   mm_tiled is L1/shared-bound (L1/TEX 79.4 %, MIO stall 23.7 cycles, `ncu_mm_tiled.txt`, `px12_ncufull_mm_tiled.txt`);
   los ALU pipe 42.6 %, L1 hit 91.9 % (`px12_ncufull_los.txt`). Fix: state the spread 41-132 and drop the causal claim,
   or support it with the ncu pipe utilizations.
8. **[error]** ch03:418-428 Table 3.4 / "Single-precision multiply-add is what the device is built for. Integer and bit
   operations run well." The profiles do not support the dominant-operation column: sar reaches 11 % of FP32 peak
   while L1/TEX throughput is 96.5 % (`px12_ncu_sar.txt`, `px12_ncufull_sar.txt`): it is bound by loads, not FMA.
   power runs 32768 threads, 0.44 waves, 44 % achieved occupancy, SM throughput 11 %, at 1.10 GHz
   (`px12_ncu_power.txt`), so its ratio 6.5 says nothing about integer throughput. pi is confirmed (item 11 of ch15).
   Fix: rename the column "kernel", or use merit (ALU, 32.00 active lanes, 621 G lags/s) as the integer example.
9. **[error]** ch03:359-360 "we did not measure occupancy for the kernels here": now measured for all 13
   (`ncu_*`, `px12_ncu_*`, Launch Statistics / Occupancy sections). Several kernels do not fill the GPU at default
   size: fplan 2048 threads, 0.03 waves, 4.16 % achieved occupancy; pi, pdf, power 32768 threads, 0.44 waves, 42 / 25 /
   44 %; merit 0.89 waves, 55 %. This belongs in this section.
10. **[error]** ch03:62 Fig 3.1 "128 cores: integer, FP32, FP64, load/store". The 128 per SM are FP32/INT32 lanes;
    FP64 runs at 1/64 of FP32 ("ratio of peak float (FP32) to double (FP64) performance on this device is 64:1",
    every `px12_ncufull_*.txt`), i.e. separate FP64 units, and load/store are separate units. Fix: "128 FP32/INT32
    lanes (FP64 at 1/64 rate)".
11. **[minor]** ch03:20, 101, 327 "Shared memory up to 48 KB per block ... at most 49152 bytes on all three devices":
    49152 is the static limit that deviceQuery prints; on cc 12.x a kernel may opt in to ~99 KB per block via
    `cudaFuncSetAttribute(...MaxDynamicSharedMemorySize...)` (unverified against artifacts; ncu shows a 102.4 KB
    shared-memory configuration for pdf, `px12_ncufull_pdf.txt`). Say "48 KB without opt-in". Same in ch06:242,
    ch08:320, ch15:102,176,250.
12. **[minor]** ch03:384-403 Table 3.3 confirmed by profiles; add the numbers: merit 32.00 active threads per warp,
    branch efficiency 100 %; collatz 19.33 active threads per warp (60 %), branch efficiency 98.35 %, ALU 74 %
    (`px12_ncufull_merit.txt`, `px12_ncufull_collatz.txt`). The "1 thread" column (0.695, 0.900) is the A725 core;
    X925 gives 1.446 and 1.343 (`spark_cpu_x925.txt`).
13. **[minor]** ch03:476-478 "49.9 ms in 2048 launches, about 24 µs each including the work, so the launch overhead is
    roughly a tenth": nsys confirms the order: device idle gaps 4.5 ms of 62.9 ms per repetition (7.2 %), kernel median
    27.4 µs under the profiler (`px12_nsys_timeline_apsp.txt`, `nsys_apsp.txt`). Cite it.
14. **[minor]** book.log overfull 57.8 pt at ch03 lines 123-126 (the long `\code{systeminfo/SYSTEM\_INFORMATION/DQ.txt}`);
    the path is also outside the book tree (the file included is `sysinfo/spark/DQ.txt`). Fix: cite the included path.

## ch04_memory.tex

1. **[gap]** ch04:132-134 "kernels bound by arithmetic differ by a factor of about 45" repeats ch03 item 7 (sar 132,
   pdf 123). Fix with ch03.
2. **[minor]** ch04:107-111 the 239 GB/s triad is confirmed by ncu: duration 3.48 ms at 2.14 GHz (231 GB/s), and
   `lts__d_sectors_fill_sysmem` = 16.96 M sectors = 543 MB ~ the 537 MB of b and c read once
   (`px12_ncufull_triad.txt`). Note that ncu's "Memory Throughput" (11.7 %) is meaningless on the GB10, so the
   chapter's own bandwidth arithmetic is the right method; worth one sentence.
3. **[minor]** ch04:155-157 "Our measurements run one or the other" - but a resident LLM server (23 GB, ch04:160) and
   96 % GPU utilization at 2528 MHz were recorded during profiling (`px12_nvidia_smi.txt`). Qualify.

## ch05_transfer.tex

1. **[error]** ch05:157-158, 165-166 "The suite uses none of the following, and we report no measurements for them" /
   pinned memory "is the first thing we would try [on the TX2]". Measured in `data/raw/compilers.txt` (memkinds.cpp):
   TX2 upload of b,c pageable 518 ms vs pinned 98.7 ms (5.2x); GB10 pageable 9.09 vs pinned 9.09 ms (no gain);
   GB10 managed first device use 141 ms; mapped (zero copy) kernel 3.74 ms. Fix: report these.
2. **[error]** ch05:219-221 "count the download of the result as part of the kernel time" - not for triad, lower,
   matmul, sar (see ch01 item 1).
3. **[error]** ch05:204 `cudaErrorLaunchFailure` for "stopped by the display watchdog": a watchdog kill is reported as
   `cudaErrorLaunchTimeout`. Fix the status name.
4. **[minor]** ch05:99-102 "the driver's copy is evidently not a single-threaded memcpy; we did not investigate": the
   deviceQuery line "Concurrent copy and kernel execution: Yes with 1 copy engine(s)" (`DQ_CUDA13_1.txt`) suggests
   the copy engine; nsys shows the 16.8 MB D2H at 278 µs = 60 GB/s (`nsys_apsp.txt`), same as the table. One sentence.

## ch06_foundations.tex

1. **[error]** ch06:514-518 "nvcc and the host compilers do not fuse the same multiply-add pairs. Our floating-point
   kernels agree to 1.2e-8 (matmul) and 4.2e-10 (sar)". Neither spread is shown to come from contraction:
   matmul - every CPU, naive, tiled and GB10/K600 cuBLAS run prints 4.097365874255e+05; only TX2 cuBLAS prints
   4.097365826221e+05 (summation order inside cuBLAS). sar - all runs print 1.813649317175e+07 except the two GB10
   CPU runs (1.813649316417e+07) (`data/raw/*`). Also pi: nvcc contracts `1+x*x` (`fma.rn.f64`, `pi_sm121.ptx:44`)
   and `-fmad=false` gives the same value (`px04_pi_fmad.txt`). Fix: attribute each spread to its actual source.
2. **[consistency]** ch06:373-376 explains matmul's 7.5x on 20 threads as "memory-bound kernels stop early", while
   ch13:485-487 attributes it to the A725 cores getting an equal static share. Also the 3.5x on 4 threads is relative
   to an A725 baseline, the distortion ch06:360-368 itself describes. Pick one explanation; the X925 single-thread
   matmul (0.3295 s, `summary.txt`) gives 20-thread speed-up 5.2.
3. **[minor]** ch06:106 "sizes 8 to 256 times larger": los scale run keeps n=2048 (`summary.txt`), only more work
   (12x); apsp n doubles (8x work). State that the factor is in work.
4. **[minor]** ch06:242 "48 KB per block" (see ch03 item 11).

## ch07_environment.tex

1. **[error]** ch07:101-102 "nvcc targets the installed device (compute capability 12.1) by default". nvcc 13.0
   defaults to sm_75 plus PTX, which the driver JIT-compiles at first launch (23 ms with cache disabled)
   (`data/raw/compilers.txt` lines 3-16, `artifacts/gb10/nvcc_dryrun.txt`, `firstlaunch.txt`). Fix the sentence and
   mention `-arch=sm_121` (timings in `gpu_sm121.txt` differ little: fplan 25.7 vs 22.4 ms).
2. **[error]** ch07:213-216 "none of the results in this book depends on them, and we did not run the profilers for it":
   stale; ncu and nsys reports exist for all 13 kernels (`artifacts/gb10/ncu_*`, `px12_*`) and px12 is a chapter.
3. **[consistency]** ch07:37,43 (Ubuntu 24.04.5, kernel 7.0, driver 580.178.04) vs ch03:168,177 (24.04.3, 6.11, 580.95.05).
   ch07 matches the files of the measurement date; fix ch03.
4. **[minor]** `src/bench/Makefile:3` documents `ARCH=...` which the Makefile never uses; relevant to item 1.

## ch08_hello.tex

1. **[error]** ch08:108-112 "Eight bytes per thread gives each thread one 64-bit unit of memory to itself". The SASS
   has eight `LDG.E.U8` and eight `STG.E.U8` per thread (`artifacts/gb10/px05_sass_lower_sm121.sass`); there is no
   64-bit access. Each warp-wide byte load touches a 256-byte span; L1 catches the rest (L1/TEX hit 93.7 %,
   `px12_ncufull_lower.txt`). Fix: describe what happens, or load a `uint64_t` and convert in registers.
2. **[minor]** ch08:34 "There is no data-dependent branch in the generated code": confirmed for the GPU (SEL, no BRA
   in the loop, `px05_sass_lower_sm121.sass`); cite it. The host side is unverified.
3. **[minor]** ch08:224-226 "28 times" vs ch03:468 and ch15:109 "27 times" for the same 134.9/4.90 = 27.5.

## ch09_libraries.tex

1. **[minor]** ch09:193-194 "As everywhere, the first call is a warm-up": naive and tiled matmul (`matmul.cpp:58,64`)
   and merit (`merit.cpp:53`) have no warm-up call; best-of hides it. Rephrase.
2. **[minor]** ch09:235, 253 "factor of seven to twelve" vs the table's 6.6-12.6 (ch15:162 says "6.6 to 9.1", ch15:415
   "7 to 13"). Use one range.
3. **[minor]** ch09:55 "libcublas.so.13.1.1.3" has no source in artifacts; `px11_ldd.txt` resolves libcublas.so.13 to
   the HPC SDK `math_libs/13.1`. Cite or drop.
4. **[minor]** ch09:205 K600 tiled 22.4 vs ch13:493 and ch15:134,148 22.3 (summary 22.35).

## ch10_basic_algorithms.tex

1. **[error]** ch10:18-19 "no recursion in device code" and ch10:96-97 "device code has a small fixed stack and no
   recursion that the compiler cannot bound". CUDA supports recursion (stack size via `cudaLimitStackSize`); the
   book's own artifact compiles a recursive device function (`artifacts/gb10/px09_cxx_recursion.ptx`: `.func _Z1fj`
   with `call.uni` to itself). Fix: "recursion is allowed but uses a per-thread stack the compiler cannot size".
2. **[minor]** ch10:50-54 "a good part of the issued instructions do no work" - quantify: 19.33 of 32 lanes active on
   average (40 % idle), branch efficiency 98.35 % (`px12_ncufull_collatz.txt`).
3. **[minor]** ch10:150-159 merit "none of the idling": confirmed, 32.00 active lanes, 0 divergent branches
   (`px12_ncufull_merit.txt`). But the launch is 512 blocks x 128 = 65536 threads, 0.89 waves, 55 % achieved
   occupancy (`px12_ncu_merit.txt`), worth a sentence next to "1024 sequences per thread"; the block-size sweep in
   `compilers.txt` (flat 2.80-3.01 ms for 32-512 threads per block) belongs here too.
4. **[minor]** ch10:322 "The reason is the amount of work, not the hardware": ncu sort shows 2.76 % issue slots busy,
   286.6 cycles per warp waiting on a scoreboard (memory) (`px12_ncufull_sort.txt`): per pass it is memory latency.
   Both statements hold; say "per pass the network is memory-bound, and it makes 5.75x more passes".
5. **[minor]** ch10:44-45 "longest sequence ... starts at 15 733 191 and takes 704 steps": unverified (no RESULT
   field carries it); cite the program output.

## ch11_graphs.tex

1. **[error]** ch11:248-251 table row "GB10 (Cortex-X925) 1.66 s, 39 GB/s". 1.66 s is the A725 run (cpu0,
   `spark_cpu.txt`); the X925 single thread takes 0.6746 s (`spark_cpu_x925.txt`, `summary.txt`), i.e. 65.5 GB/0.6746
   s = 97 GB/s, more than twice the 42.5 GB/s DRAM triad of the same core. This contradicts ch11:256-258 "On the GB10
   ... one thread already runs at the memory bandwidth": on the X925 the matrix is largely cache-resident. Fix the
   label and the conclusion.
2. **[gap]** ch11:272-281 thread sweep (2: 0.856, 5: 0.342, 10: 0.205 s, OMP_WAIT_POLICY=active 6.2 s, 0.122 s
   bound) has no source in `data/raw/` or `artifacts/` (see ch02 item 2). Also ch11 omits the "20 unbound 0.56 s" row
   that ch02 has, and its sweep is not stated to be `OMP_PROC_BIND=spread` as ch02's is.
3. **[consistency]** ch11:318-320 "293 µs to read 64 MB, about 220 GB/s" vs ch15:202 "229 GB/s" for the same run
   (67.1 MB / 293 µs = 229). Use 229.
4. **[minor]** ch11:313-320 GPU cache claim confirmed by nsys: kernel median 27.4 µs per pivot at n=2048, i.e.
   16.8 MB / 27.4 µs = 612 GB/s read rate, above any DRAM figure (`px12_nsys_timeline_apsp.txt`). ncu cannot show it
   (it flushes caches per replay; apsp L2 hit 17.3 %, `px12_ncufull_apsp.txt`). Cite nsys, not ncu.
5. **[consistency]** ch11:241-243 counts 32 MB/step (8 B/update) where ch02 counts 12 B/update (see ch02 item 4).

## ch12_iso_languages.tex

1. **[error]** ch12:317-318 "We did not measure OpenACC or OpenMP target code for this book." Measured on the GB10
   (`data/raw/compilers.txt`, "OpenMP target, OpenACC"): pi 52.2 ms (`-mp=gpu`) / 33.0 ms (`-acc=gpu`), triad
   3.33 / 3.35 ms, matmul naive 6.6 / 106 ms; `artifacts/gb10/px10_*`. Fix: report them (the OpenACC matmul at 106 ms
   is a second "silent slow path", like the matmul intrinsic).
2. **[gap]** ch12:268-270 "we did not investigate where the remaining third goes": `compilers.txt` already answers it:
   the CUDA C++ triad on `cudaMallocManaged` memory takes 4.98 ms (vs 3.34 ms on `cudaMalloc`), and nvfortran
   `-gpu=mem:managed` / `mem:unified` give 4.89 / 4.90 ms. The loss is the memory kind, not the language.
3. **[gap]** ch12:255-259 / ch13:174-176 "the compiler's reduction is 11 % faster than ours": the hand-written pi kernel
   launches only 32768 threads (0.44 waves, 42 % achieved occupancy, `ncu_pi.txt`); ncu estimates up to 27 % from
   occupancy. That is the likely reason; say so (unverified for the stdpar kernel, which was not profiled).
4. **[minor]** ch12:218 "best of three to five repetitions after a warm-up call": `iso_kernels.f90:19-27` and
   `stdpar_pi.cpp:18-27` time all repetitions with no separate warm-up. Rephrase.
5. **[minor]** ch12:333 "tiled matrix product of Chapter ch:optimization" - it is developed in ch:math.

## ch13_mathematics.tex

1. **[error]** ch13:513-519 "cuBLAS ... differs in the ninth digit". Only on the TX2: GB10 and K600 cuBLAS print the
   same check value as the naive kernel, 4.097365874255e+05 (`data/raw/spark_gpu.txt`, `xeon_gpu.txt`); TX2 cuBLAS
   prints 4.097365826221e+05 (`tx2_gpu.txt`). Fix the sentence.
2. **[error]** ch13:119-122 "g++ ..., Apple clang and nvcc evidently produced equivalent code here". They did not:
   nvcc emits `fma.rn.f64 %fd8, %fd7, %fd7, 1.0` for 1+x*x (`artifacts/gb10/pi_sm121.ptx:44`), and building with
   `-fmad=false` gives the identical value 3.141592653589804 (`px04_pi_fmad.txt`). Correct statement: different code,
   same result for this input.
3. **[error]** ch13:652-655 sar "chirp generated with cos and sin on each host ... agree to 4e-10 and not exactly".
   The data contradict this: the GB10 GPU run uses the chirp computed by the GB10 host libm and agrees exactly with
   Mac, Xeon, TX2 (1.813649317175e+07); only the two GB10 CPU runs differ (1.813649316417e+07). The difference is in
   the GB10 CPU build of `mf_point` (g++ 13.3 `-O3 -march=native` on AArch64), not the math library. Fix the
   explanation (and ch09:135-137 if it is meant as the cause).
4. **[gap]** ch13:146-151 "the GPU was not held back by launch overhead at the small size; the CPU simply amortizes its
   thread start-up better over a longer run". The CPU rate rises 54 % (12.13 to 18.68 G points/s) between 44 ms and
   0.92 s runs; OpenMP thread start-up is microseconds and cannot explain that. Unsupported; evidence needed: a
   repeat of both sizes on 10 X925-bound threads, or perf counters (not available: `px12_perf.txt`).
5. **[gap]** ch13:153-156 "one double precision division per point, with nothing to hide it behind" - now confirmed;
   cite: FP64 is the highest-utilized pipeline at 72.5 %, the kernel reaches 56 % of FP64 peak, FP32:FP64 = 64:1,
   134 M fused + 67 M non-fused FP64 warp instructions = 8 DFMA + 4 other FP64 per point (division expanded through
   MUFU.RCP64H + DFMA Newton steps; `px05_sass_pi_sm121.sass`: 9 MUFU.RCP64H, 74 DFMA), 49.1 of 70.1 stall cycles on
   MIO short scoreboard, memory throughput 0.01 % (`px12_ncufull_pi.txt`, `ncu_pi.txt`). Note the launch fills 0.44 of
   one wave (42 % achieved occupancy); the 2^34 run (2^20 threads) gains only 13 %, which confirms the FP64 bound.
6. **[error]** ch13:387-389 "the column of B is read with stride n" (and ch15:145-146 "one of the two operands read at
   stride n"). Per thread yes, per warp no: consecutive threads have consecutive j, so `B[k*n+j]` is a coalesced
   64-byte segment per half-warp and `A[i*n+k]` a broadcast (`matmul.cpp:12-16`). Coalescing, not per-thread stride, is
   what the hardware sees.
7. **[gap]** ch13:494-499 "a plausible reading, which we did not verify with a profiler, is that the naive kernel's
   strided reads are largely served from that [24 MB L2] cache". Now verifiable, and partly right: naive L1/TEX hit
   87.6 %, L2 hit 92.2 %, L1/TEX throughput 91.6 %, L2 throughput only 29.2 % (`px12_ncufull_mm_naive.txt`,
   `ncu_mm_naive.txt`). The reuse is mostly in the per-SM L1, and the naive kernel is L1-throughput-bound. Tiled: L1/TEX
   79.4 %, warps stall 23.7 cycles on MIO (shared memory) (`ncu_mm_tiled.txt`, `px12_ncufull_mm_tiled.txt`). Replace
   the hedge with these values.
8. **[minor]** ch13:482-486 GB10 single thread 15.2 GFLOP/s vs Xeon 13.0 "close": that is the A725; the X925 gives
   22.0 GFLOP/s (0.3295 s, `summary.txt`). The scaling "7.5 times on 20" is relative to the A725.
9. **[minor]** ch13:508 "our 14 lines": the tiled kernel listing (lines 20-34) is 15 lines.

## ch14_geometry.tex

No errors found; numbers (164, 10.2, 314, 11.4 G/s; spreads 0 over 11/12 runs) and listing ranges (`los.cpp:18-28`,
`pdf.cpp:7-11`) check.

1. **[minor]** ch14:313-317 lists contraction, reduction order and libm as the sources of CPU/GPU difference; the one
   measured non-exact case in the suite (sar) is a CPU-build difference on one machine (ch13 item 3). Cite it as the
   example.

## ch15_optimization.tex

Profiler cross-check of every explanation (requested). C = confirmed, X = contradicted, P = partly.

1. **[error]** ch15:9-11, 156, 326-327, 375-377, 381-383, 394-397 "we did not run a profiler" / "ncu ... would settle
   the two readings ... which we did not run" / "We ran no sweep over block sizes" / "we did not use them for any
   number reported here". All stale: ncu and nsys reports exist for every kernel, and a block-size sweep exists
   (`compilers.txt`: merit on GB10 0.0820 s at 1 thread/block, 0.00280 s at 32-128, 0.00389 s at 1024; TX2 flat
   0.089-0.096 s from 32 up). Rewrite the chapter around the measurements below.
2. **[error] X** ch15:311-327 fplan ("divergence plus local arrays"). The dominant fact at the default size is the
   launch: 32 blocks x 64 = 2048 threads on 48 SMs, 0.03 waves, achieved occupancy 4.16 % (2 warps per active SM),
   16 SMs idle; ncu: "grid is too small to fill the available resources" (`ncu_fplan.txt`). Divergence is modest:
   24.13 of 31.87 active lanes not predicated off (~24 % masked, `px12_ncufull_fplan.txt`). Local memory is confirmed:
   STACK 224 B/thread (`px05_sass_resusage.txt`), 216 LDL + 138 STL in the SASS (`px05_sass_fplan_sm121.sass`),
   162,963,094 L2 write sectors (5.2 GB) vs 8.19 kB of global stores. At 131072 chains (64x the threads, GPU full) the
   rate drops 159.7 to 136.9 M moves/s (`summary.txt`), so at scale local-memory traffic, not occupancy, is the bound;
   the 131072 profile failed (`px12_ncufull_fplan131072.txt` is an error message) and should be rerun.
3. **[error] P** ch15:320-327 power ("local arrays alone"). Confirmed that the ring buffer is in local memory (STACK
   512 B/thread, `px05_sass_resusage.txt`). But at the default size the launch is 32768 threads, 0.44 waves, 44 %
   achieved occupancy, SM throughput 11 %, at 1.10 GHz (`px12_ncu_power.txt`). At 2^20 words the rate falls 1853 to
   1090 G/s (`summary.txt`): 512 MB of local stacks no longer fit the 24 MB L2 - consistent with the local-array
   reading. The full profile failed (`px12_ncufull_power.txt`); rerun.
4. **[error] P** ch15:144-159 matmul tiling: "the cache already does for the naive kernel much of what shared memory
   does" - confirmed, but it is the L1 (hit 87.6 %, throughput 91.6 %), not mainly the 24 MB L2 (throughput 29.2 %)
   (`px12_ncufull_mm_naive.txt`, `ncu_mm_naive.txt`). "Neither is close to what the hardware can do" - C: 1914 and
   2532 GFLOP/s are 6.4 % and 8.5 % of 29.7 TFLOP/s (ncu roofline 3 % / 7 % at reduced clocks). The premise
   "operand read at stride n" is wrong (ch13 item 6).
5. **[minor] C** ch15:169-178 "What the tiled kernel leaves on the table": the hypothesis that both operands come from
   shared memory each product is supported: warps stall 23.7 cycles on MIO plus 16.4 on scoreboard per instruction,
   L1/TEX 79.4 % (`px12_ncufull_mm_tiled.txt`). Add.
6. **[minor] C** ch15:189-223 launch table. nsys: sort device gaps 531 µs of 14.30 ms (3.7 %) vs the 3.0 %
   estimate; apsp gaps 4.5 ms of 62.9 ms (7.2 %) vs 7.9 %; kernel medians 49.1 µs (sort) and 27.4 µs (apsp) give read
   rates of 342 and 612 GB/s, above DRAM, confirming cache residency (`px12_nsys_timeline_*.txt`, `nsys_*.txt`). Also
   note: the apsp `cudaLaunchKernel` mean is 15.1 µs with 2823 calls > 20 µs - the launch queue fills and the host
   blocks, so "1.9 µs per queued launch" holds only until the queue is full (harmless here: device-bound).
7. **[error] X** ch15:257-259 pdf "at 262144 atoms ... each thread has eight times more pairs to amortize its start and
   its final merge over". The default launch is 256 x 128 = 32768 threads, 0.44 waves, achieved occupancy 25.0 %
   (`px12_ncu_pdf.txt`; 19.5 % in the full report), issue slots 25.4 %, and the triangular loop gives thread i n-1-i
   pairs (SM active-cycle imbalance +10 / -9 %, `px12_ncufull_pdf.txt`). At 262144 atoms the grid is 3.6 waves.
   The final merge is 256 x 1024 atomics vs 5.4e8 shared atomics (0.05 %). The 2.3x rate gain is far better
   explained by filling the GPU. Fix.
8. **[minor] C** ch15:302-309 merit and collatz: merit 32.00 active lanes, branch efficiency 100 %; collatz 19.33
   active lanes, branch efficiency 98.35 %, issue slots 74 % - "wastes lanes but does not serialize them" is exactly
   what the counters show (`px12_ncufull_merit.txt`, `px12_ncufull_collatz.txt`). Cite.
9. **[minor] C** ch15:345-354 pi: confirmed, see ch13 item 5 (FP64 pipe 72.5 %, 56 % of FP64 peak). "No
   reorganization of the kernel will change that" is slightly too strong: ncu estimates up to 27 % from occupancy at
   0.44 waves; the 2^34 run shows only 13 %.
10. **[minor] C** ch15:356-360 triad: 239 GB/s confirmed by ncu duration (231 GB/s at 2.14 GHz) and the sysmem fill
    count (ch04 item 2). ncu's own "Memory Throughput 11.7 %" is not usable on GB10; say so where the chapter tells the
    reader to use ncu.
11. **[gap]** ch15:269-273 Fig 15.2 "orders nine kernels"; it omits sort and apsp with reasons, but los (27.5x) and sar
    (28.1x) are also missing without a word (`summary.txt`).
12. **[error]** ch15:87-88, 101-102 "The cache sizes are from the device queries ... for all three devices" but the
    K600 column shows "--" for L2 and shared memory; deviceQuery reports 262144 B and 49152 B (`sysinfo/xeon/DQ.txt`).
13. **[consistency]** ch15:415 "7 to 13 times" vs ch15:162 "6.6 to 9.1 ... 12.6".
14. **[minor]** ch15:369-371 "1024 threads per block on both devices": three devices are in the table.

## Cross-cutting

- **Stale "not measured" statements.** The profiler, block-size, memory-kind and OpenMP/OpenACC experiments of
  2026-11-24 (`data/raw/compilers.txt`, `artifacts/gb10/ncu_*`, `px12_*`) are not reflected in ch03, ch05, ch07,
  ch12, ch13, ch15. Each chapter still says the opposite.
- **Under-filled launches.** fplan (0.03 waves), pi, pdf, power (0.44), merit (0.89) do not fill the GB10 at default
  size. Several GPU/CPU ratios and explanations (pdf scale-up, fplan factor 3, power 6.5, stdpar pi faster) depend on
  this, and no chapter mentions it.
- **A725 vs X925.** ch11:250 labels an A725 time as X925; ch02, ch11, ch13 draw conclusions from A725 single-thread
  numbers (memory-bound apsp, "close to the Xeon" matmul). The `summary.txt` block "single-thread CPU speed relative
  to TX2" still uses the A725 rows.
- **Check-value spreads are mis-attributed** in ch06, ch13 (and implied in ch09, ch14): matmul spread = TX2 cuBLAS
  only; sar spread = GB10 CPU build only.
- **Timing-protocol claims** (copy included, best of N, warm-up) differ from the code in ch01, ch05, ch09, ch12.
- **GB10 system facts** come from three snapshots (Oct 2025, Oct 2026, Nov 2026) with different OS, kernel, driver
  and runtime; ch03 mixes them, ch07 uses the right one. Cite only files in `book/sysinfo/spark/`.
- **ncu caveats** to state once (px12 or ch15): full-set reports ran at SM clocks from 249 MHz to 2.14 GHz, so their
  durations are not comparable; some values are impossible (achieved occupancy 107.6 % sort, 114.2 % mm_naive; L2 hit
  395 % collatz); cache flushing between replays hides the cache residency that nsys shows.
- Overfull boxes in these chapters (book.log): ch03 lines 123-126 (57.8 pt) and 240-243 (20.3 pt). No undefined
  references in ch00-ch15.

## Top 10

1. ch03:123-129, 175: replace the DQ.txt listing with DQ_CUDA13_1.txt (or drop it); fix 122572 MB, 13.0 runtime and
   "Run time limit: Yes" contradictions with Table 3.1 and Appendix A.
2. ch15 (and ch03:359, ch07:216, ch13:497): rewrite on the profiler data; fplan's factor 3 is mainly a 2048-thread
   launch at 4.16 % occupancy, pdf's scale-up is filling the GPU, pi FP64-bound confirmed (72.5 % FP64 pipe).
3. ch07:101-102: nvcc 13 defaults to sm_75 + PTX JIT, not cc 12.1.
4. ch11:248-258: the "X925" 1.66 s is the A725; the X925 (0.6746 s, 97 GB/s) contradicts "one thread runs at memory
   bandwidth". Same logic error in ch02:285-288 (62 GB/s > 43 GB/s DRAM).
5. ch13:513-519, ch13:652-655, ch06:514-518: check-value spreads mis-attributed (TX2 cuBLAS; GB10 CPU build), and
   ch13:119-122 contraction claim contradicted by `pi_sm121.ptx` + `px04_pi_fmad.txt`.
6. ch00 title page: content spills to a second page; replace or shrink the 10 MB AI-style card image with NVIDIA logo
   and garbled text.
7. ch03 floorplan: L3 per core type is wrong (two 5+5 clusters per `PROC_CPUINFO.txt` and ch02); C2C drawn as I/O;
   "on one chip" (ch00:60) ignores the two-die package; system table uses Oct 2025 OS/driver.
8. ch01:250-252, ch05:219-221: GPU times do not include the result copy for triad, lower, matmul, sar; merit and naive
   matmul are best of 2.
9. ch12:317-318, ch05:157-166, ch15:374-377: OpenMP/OpenACC, pinned/managed memory and block-size sweeps were measured
   (`compilers.txt`); report them instead of saying they were not.
10. ch02:66-69: nsys shows the host loop finishing in 1.2 ms (sort) / 31 ms (apsp) while the device is busy 14.3 /
    62.9 ms; the host is not the limit. Also ch10:18-19, 96-97 recursion claim (`px09_cxx_recursion.ptx`) and ch08:108
    "64-bit unit" (8x LDG.E.U8 in SASS).

## Applied

All changed chapters build with `./one.sh` without errors and with 0 overfull boxes (ch00-ch15; ch14 also rebuilt).

### ch00
1. applied: image width 0.78 -> 0.5\textwidth, spacing reduced; title page now one page (checked by rendering page 1).
2. left for author: the image is the author's own addition (brief item 7). Not replaced or recompressed. Author to decide on the PCIe-card/NVIDIA-logo/garbled-text rendering and the 10 MB 16-bit PNG (an 8-bit JPEG would cut book.pdf by ~85 %).
3. applied: TikZ kept, captioned "Schematic of the GB10, not a die arrangement".
4. applied: "in one package".
5. applied: "Seventeen years later".
6. applied: reworded ("the two that do not, both single-precision kernels").
7. applied: ch00 now "about twelve years" (= ch07; ch01 "more than a decade" is compatible).

### ch01
1. applied: lists the 9 kernels whose GPU time includes the copy and the 4 that copy after the timed region (verified in `triad.cpp`, `lower.cpp`, `matmul.cpp`, `sar.cpp`, `pi.cpp`).
2. applied: "best of two to five runs".
3. applied: "3.9--4.0 GHz".
4. applied: "at the clock the device query reports (under load nvidia-smi showed 2528 MHz)".
5. applied: row labelled "(triad, A725)".

### ch02
1. applied: rewritten with 8 B/update: A725 41 GB/s (~ its triad), X925 0.675 s = 102 GB/s > 42.5 GB/s, so cache-resident; "limited by memory" dropped.
2. partially applied: rows kept (could not tell whether they are author data), caption now says which rows have a RESULT line in data/raw (1, 20, 0.178 s) and that the others have no kept output; X925 single-thread 0.675 s added. Author: add the raw outputs or drop the rows.
3. applied: rewritten with the nsys numbers (host loop 1.1-1.2 ms vs device 14.3-15.2 ms, queue up to 239; apsp 31 ms vs 62.4-62.9 ms).
4. applied: one accounting, 8 B/update (ch11 changed to the same, with exact 33.6 MB/step, 68.7 GB).
5. applied: perf_event_paranoid = 4 given as the reason.

### ch03
1. applied without deleting the listing (author content): text says the listing is the CUDA 13.0-runtime query (`sysinfo/spark/DQ.txt`, file has no date) and the table/Appendix A use `DQ_CUDA13_1.txt`; the three differing lines are named.
2. applied: 122570 MB in the system table.
3. applied: OS from TOOLCHAIN (24.04.5, 7.0.0-1025), driver 580.178.04 from NVIDIA_SMI_2026_11_23, C2C from NVIDIA_SMI_Q_OCT2026; text states which snapshot is which (inxi older, smi -q 18 Oct 2026, toolchain/smi 23 Nov 2026); all sources in `sysinfo/spark/`.
4. applied: two clusters of 5 X925 + 5 A725, each with a 12 MB L3; L2 sizes in a note.
5. applied: NVLink-C2C between CPU die and GPU die drawn as the link; I/O box now "PCIe / display"; "ConnectX-7 NIC" (four PCI functions in the table); section and caption say "block diagram".
6. applied: SM note shortened and L2 box narrowed (no overprint); figure wrapped in \resizebox{\linewidth} (overfull gone).
7. applied: spread 41-132 stated, causal claim replaced by the profile statement (tiled: shared/L1, sar: loads).
8. applied: column renamed "Main operation in the source" with caption note; text explains sar (11 % FP32 peak, L1/TEX 96.5 %) and power (0.44 waves, 44 %, SM 11 %) and uses merit as the integer example.
9. applied: occupancy figures for fplan, pi, pdf, power, merit added.
10. applied: "FP32/INT32 lanes; FP64 at 1/64 rate".
11. applied: "48 KB without opt-in" in ch03 (cellnote, l.117, shared-memory section), ch06 table, ch08:320, ch15 (table caption, l.176, l.250). The deviceQuery tables keep 49152 (that is what it prints).
12. applied: counters added to the text; table caption notes A725 and gives X925 1.446 / 1.343.
13. applied: nsys idle 4.5 of 62.9 ms (7.2 %), median 27.4 us cited.
14. applied: path now `sysinfo/spark/DQ.txt`; overfull boxes gone.

### ch04
1. applied: "factors of 15 to 132" against 44.6.
2. applied: ncu 3.48 ms at 2.14 GHz (231 GB/s, from `ncu_triad.txt`; the full report ran at 969 MHz), sysmem fill 543 MB, Memory Throughput not usable.
3. applied: qualified (resident LLM server; 96 % at 2528 MHz during profiling).

### ch05
1. applied: memkinds results reported per item (TX2 pinned 98.7 vs 518 ms; GB10 9.09 both; managed 141 ms first use, 4.98 ms kernel; mapped 3.74 ms). Noted that the GB10 51.6 ms pageable download includes first-touch faults.
2. applied: conclusion names the four kernels that copy after the timed region.
3. applied: `cudaErrorLaunchTimeout`.
4. applied: copy engine line and nsys 16.8 MB in 278 us = 60 GB/s.

### ch06
1. applied, with a correction: the matmul spread is cuBLAS **on the GB10** (`spark_gpu.txt` prints 4.097365826221e+05), not on the TX2 as the review says (TX2 and K600 cuBLAS print 4.097365874255e+05). sar = GB10 CPU build; pi contraction + `-fmad=false` cited.
2. applied: ch13's explanation (static schedule, A725 share) used; 5.2x vs X925 added.
3. applied: "8 to 256 times more work", los terrain stays 2048^2.
4. applied (see ch03 11).

### ch07
1. applied: sm_75 + PTX default, JIT 23 ms, -arch=sm_121, fplan 25.7 vs 22.4 ms.
2. applied: replaced with a reference to Chapter ch:profiling.
3. applied in ch03 (ch07 already right).
4. applied: text says ARCH= is unused; pass the flag through NVFLAGS. (Makefile itself not touched: src/ is off limits.)

### ch08
1. applied: eight LDG.E.U8 / STG.E.U8, L1 hit 93.7 %, suggestion to load uint64_t.
2. applied: SASS cited; host side stated as not inspected.
3. applied: 27 times.

### ch09
1. applied. 2. applied: "6.6 to 12.6" (also ch15 conclusion). 3. applied: specific version dropped; px11_ldd cited for HPC SDK math_libs/13.1. 4. applied: 22.3 (7.247757e9/0.324334 = 22.35 GFLOP/s).
- MATMUL (from REVIEW_px item 1): applied. Read `px08_gpu_session.txt` and `px08_matmul_symbols.txt`; ch09 now says the intrinsic is offloaded with `use cutensorex` + `nvfortran -O3 -stdpar=gpu -cuda -cudalib=cutensor,curand` (0.51 ms, 14 TFLOP/s; 0.42 ms on device arrays) and calls `__nvf_defer_mmul_44_2d_` instead of `pgf90_mmul_real4`.

### ch10
1. applied: recursion allowed, stack not sizable by the compiler, `cudaLimitStackSize`, PTX artifact cited.
2. applied: 19.33 of 32 lanes, branch efficiency 98.35 %.
3. applied: 32.00 lanes, 0.89 waves, 55 %, block sweep 2.80-3.01 ms.
4. applied: per-pass memory-bound (2.76 % issue, 287-cycle L1TEX stall) plus 5.75x passes.
5. applied: cited the program output (`data/raw/xeon_gpu.err`, also `mac_cpu.err`).

### ch11
1. applied: row relabelled A725 (41 GB/s), X925 row added (0.675 s, 102 GB/s); conclusion now says A725/TX2 at memory bandwidth, X925 cache-resident. Rates recomputed with 68.7 GB (Xeon 37, TX2 6.5 GB/s). GPU comparison now "33x one A725 thread (13.5x one X925)".
2. partially applied: text now says the values are those of Table tab:cpu-apsp (placement given there) and that only 3 have a kept RESULT line and the 6.2 s run has none. Author to supply or drop.
3. applied: 67.1 MB, 229 GB/s.
4. applied: nsys 27.4 us -> 612 GB/s, with the ncu cache-flush caveat.
5. applied (see ch02 4).

### ch12
1. applied: nvc++ -mp=gpu / -acc=gpu numbers, OpenACC matmul 106 ms as a second silent slow path, Fortran OpenACC 39.4 / 3.38 ms.
2. applied: managed memory 4.98 ms (C++), mem:managed/unified 4.89/4.90 ms, mem:separate 16.9 ms.
3. partially applied: occupancy (0.44 waves, 42 %) given as the likely reason. The "up to 27 % from occupancy" estimate was not used: in `px12_ncufull_pi.txt` the 27.47 % is the scheduler/stall estimate, and `ncu_pi.txt`'s occupancy estimate is 58 %.
4. applied. 5. applied: ch:math.
- MATMUL: applied. Paragraph rewritten from `px08_gpu_session.txt` / `px08_matmul_symbols.txt`: offload needs `use cutensorex` **and** `-cuda -cudalib=cutensor,curand` with device-addressable arrays (-stdpar=gpu 0.513-0.515 ms; device 0.419-0.427 ms; managed 0.55-2.7 ms; -acc=gpu -gpu=mem:managed 3.0-7.3 ms); every build without -cuda, and -acc=gpu -cuda without mem:managed, 0.114-0.117 s; symbols; DEV-without-cutensorex segfault; async return needs cudaDeviceSynchronize; check values of the GPU rows were not recorded; shared machine. Table footnote and Conclusion updated. ch13:521-524 made consistent too.

### ch13
1. applied, corrected: only GB10 cuBLAS differs (see ch06 1); the review's "only on the TX2" is reversed.
2. applied. 3. applied (also ch14 1). 
4. applied as a qualification: the 54 % CPU rise is stated as unexplained; the thread start-up explanation removed.
5. applied: FP64 72.5 %, 56 % of peak, 8 fused + 4 non-fused FP64 per point, MUFU.RCP64H + DFMA, 49.1 of 70.1 stall cycles, 0.44 waves; the 2^34 gain is 12 % (16.3/14.5), not 13 %.
6. applied: coalesced 64-byte segment per half-warp, A broadcast (also ch15 step 1).
7. applied: hedge replaced with L1 87.6 % / L2 92.2 % / L1 91.6 % vs L2 29.2 %; tiled 79.4 %, 23.7-cycle MIO stall.
8. applied: A725 labelled, X925 22.0 GFLOP/s and 5.2x added.
9. applied: 15 lines.

### ch14
1. applied: sar cited as the one measured non-exact case (GB10 CPU build).

### ch15
1. applied: intro, block-size section, Tools section and ncu item rewritten to cite the measurements and ch:profiling; ncu caveats (Memory Throughput, cache flushing, 249 MHz-2.14 GHz clocks, >100 % values) stated once in Tools. Not a full rewrite of the chapter.
2. applied: fplan launch (0.03 waves, 4.2 %, 16 idle SMs), divergence 24.13/31.87, local memory (224 B, 216 LDL/138 STL, 163 M L2 write sectors vs 8 kB), 131072-chain rate; failed profile noted.
3. applied: power STACK 512 B, 0.44 waves, 44 %, SM 11 %, 2^20 rate drop; failed profile noted.
4. applied: L1 not L2, 6.4 % / 8.5 % of 29.7 TFLOP/s, stride premise corrected.
5. applied. 6. applied: nsys gaps, medians, queue-full caveat (15.1 us mean, 2823 calls > 20 us).
7. applied: pdf gain attributed to filling the device (0.44 waves, 25 %, triangular loop, 3.6 waves at 262144; merge 0.05 %).
8. applied. 9. applied (12 %, see ch13 5). 10. applied. 11. applied: los 27.5 and sar 28.1 mentioned as not drawn.
12. applied: K600 256 kB / 48 kB from `sysinfo/xeon/DQ.txt`. 13. applied: 6.6 to 12.6. 14. applied: "all three devices".

### Cross-cutting
- Stale "not measured" statements: done in ch03, ch05, ch07, ch12, ch13, ch15. Remaining "we did not measure" lines in ch01:139 (power/Green500), ch09:125, ch09:250 (CPU BLAS: `artifacts/gb10/px08_host_runs.txt` has NVPL SGEMM 0.018-0.046 s, not in this review, left for author), ch10, ch11, ch13 refer to experiments that really were not run.
- `data/summary.txt` "single-thread CPU speed relative to TX2" block still uses the A725 rows: data/ is off limits, left for author.
