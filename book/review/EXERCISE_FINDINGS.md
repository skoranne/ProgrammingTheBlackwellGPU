# Possible errors in the chapters, found while writing the exercises

Each item was reported by the agent that wrote that chapter's exercises.
Status: FIXED means the chapter text was corrected; OPEN means it needs the author's decision.

## ch09b_cudax (CUDA-X)
- FIXED: the CG solver makes six cuBLAS level-1 calls per iteration, not five (s02).
- FIXED: `cudax:lst:lt` was defined twice (s01 and s02); the s02 listing is now `cudax:lst:splt`.
- FIXED: `cudax:sec:cupotential` was defined twice; the s04 copy is now `cudax:sec:opt-cupotential`.
- FIXED: s04 said cuPotential "could not run"; it now points to s07b, where the relinked math runs.
- FIXED: AmgX's old build was described as sm_75 only; cuobjdump shows sm_90 SASS and PTX (s00, s02).

## ch06-ch09
- Rounding only, no change: ch08 1.9 us vs 3.9 ms/2000 = 1.95 us; ch09 TX2 523 GFLOP/s vs 13.9 ms.

## ch16-ch20b
- OPEN ch20b: "about 1.7 flops per byte" for POT3D looks like flops per 8-byte word; per byte it is about 0.2.
- OPEN ch20b: the blocked mode's 0.53 GB device-to-host traffic vs about 0.26 GB estimated from the chunk sums.
- OPEN ch20b: NESL blocked time is 6.10 s in the Mojo paragraph and 5.92 s in the table (different rounds).
- OPEN ch17: the conclusion likens its two-level pattern to ch16's "counters", which are in global memory, not shared memory.
- Harmless ch16: the overflow bound 65535*2048 < 2^31 ignores the mast height (+30).

## ch01-ch05
- OPEN ch05: the managed-memory paragraph gives the triad kernel as 3.37 ms and then 3.34 ms. The first is the best of 5 from triad.cpp, the second a single memkinds run, and the text does not say which is which.
- OPEN ch05: on the TX2, memkinds takes 518 ms for two pageable uploads, but triad.cpp's 2.45 GB/s implies 219 ms. The gap is unexplained; exercise P5.5 asks the reader about it.
- OPEN ch05: data/raw/compilers.txt shows the TX2 kernel slower on pinned buffers (44.6 ms) than on pageable ones (18.8 ms); the chapter does not mention it.
- Note ch03: the device query gives registers per block (65536), not per SM; the exercises state the per-SM figure as an assumption.

## bw01-bw04
- FIXED: 15 chapters (bw01-07; px01, 03, 04, 06, 07, 11, 12, 13) already had an inline "Exercises" section. It is renamed "Laboratory Exercises" so it does not clash with the new end-of-chapter Exercises.
- OPEN bw04, "The categorical view": it calls padded (dilated) layouts tractable, but under its own definition (s_i d_i divides d_{i+1}) the padded example (4,8):(1,5) is not, because 4 does not divide 5. The left-inverse example uses that same layout.
- OPEN bw03: summary item 7 gives FP8 GEMM as 180 TFLOP/s (the 8192^3 point) while the text quotes 172 at 4096^3; the summary does not name the size.
- Minor: pre-existing overfull boxes under 3 pt in bw02 (line 623), bw03 (565-570) and bw04 (1400-1405).

## bw05-bw07
- FIXED bw06: wave losses 3.0% / 0.8%; LOP3 0x78 described as R15 XOR (R0 AND 7).
- FIXED bw06 Lab Exercise 3: five 24 KB stages (120 KB) exceed 99 KB per block; now four stages.
- FIXED bw06: "128 KB of shared memory per SM" -> 128 KB unified L1/shared store, at most 100 KB shared,
  99 KB per block (matches bw05 and the programming guide's CC 12.x table). Also Table tab:bw06-budget caption.
- OPEN bw07 measured box: the "few instructions per lane per 16 bytes" budget could not be reproduced.
- OPEN bw07 figure caption: Ollama F16 at 16.9 tok/s is above the 16.3 tok/s floor.

## px01-px04
- OPEN px02 AoS/SoA: measured 7.1x called "close to" 32/8 bytes = 4; sector count gives ~5.3 (P02.2 asks this).
- OPEN px03 summary item 13: "-dc ... carries no PTX" contradicts the separate-compilation section (two PTX
  files kept); perhaps meant -dlto.
- OPEN px01 tab:px01-occncu: 128-byte rounding of shared memory explains every row (used in P01.8); check.
- NOTE px03 has 14 overfull boxes, px01 1, from chapter text.

## px05-px08
- OPEN px07: "twenty-six instructions" in the triad SASS counts the trailing BRA padding; px05's convention gives 25.
- OPEN px07: IMAD.WIDE.U32 described as computing bid*bdim+(tid+1), but a separate IADD R2,R2,0x1 precedes it.
- OPEN px08 matmul timings: "every build which lacks -cuda or cutensorex takes 0.114-0.117 s", yet the
  0.115-0.117 s build has both; the managed cutensorex builds at 0.5-7 ms are not mentioned.

## px09-px13
- OPEN tab:px11-matrix row "CUDA Fortran, Julia -> cuBLAS" cites ch:openmp; ch:fortran looks right.
- OPEN fig:gold-mapping 80 registers vs tab:ncu-gold 78 (64- vs 32-bit counts); say so in the text.
- OPEN px10_omp_pi.minfo: thread_limit(256) variant still reports threads(128); line numbers off by one.

## nd01-nd05 (files live in ~/GITHUB/nesl/doc/ndp via the book/nesl symlink)
- FIXED s05 SHA: 0.228 s was "2.3x faster than C++" (C++ is 0.098 s); now "twice as fast as the default cap,
  still 2.3x behind C++".
- FIXED s04: cufloatComplex/cudoubleComplex/caddf/cmulf -> cuFloatComplex/cuDoubleComplex/cuCaddf/cuCmulf;
  dropped the "hardware-accelerated cexp" claim (thrust::complex provides exp/log/... from real functions).
- OPEN s05 subiso conclusions use 1.72 s / 0.08 s; Table nesl:tab:subiso gives 1.99 / 0.22.
- OPEN s05 SHA: 11,400-op DAG said to become one program with cap 11,000.
- OPEN s03 spmv walk-through: `v2 = x[v2]` should probably be `x[cols[i]]`.
- OPEN s03 LLVM excerpt computes (a*b+a)*c with three loads; the Julia source is d1*d2+d1.
- OPEN s03 fusion table: 11.7/1.79 = 6.5x, table says 6.6x.
- OPEN s03 qsort: (length(s)+1)/2 is a Float index in Julia (use div or >>1).
- OPEN s04 complex table: AMOST, AMAGNITUDE, TRANS are not Fortran intrinsics; NINT/CEILING/FLOOR take no complex.
- OPEN s04: thrust::inner_product does not conjugate its first operand.
- OPEN s04 FIXED kind described as saturating, but the same sentence says overflow wraps.
- OPEN s04 DFT text points to a Poisson stencil in sec intr-matvec, which has none.
- OPEN s05 related work credits SCANDAL/NESL to "Sussman, Krishnaiyer, Wills"; the papers are by Blelloch,
  Chatterjee, Hardwick, Sipelstein, Zagha.

## ch20-ch24
- FIXED ch24 "Progress in small steps": said Part IV held the case studies; now Parts IV, V, VI described.
- FIXED Cell book title: published as "Practical Computing on the Cell Broadband Engine" (Springer 2009);
  corrected in ch00_front, ch01, exercises/ch01, STYLE_VOICE.md.
- NOTE ch20 level_k with 64 lanes keeps 1 of 128 threads busy (Problem 3 asks the reader to find it).
- FIXED (later) s03 fusion table 6.6x -> 6.5x; s03 qsort index -> div(length(s) + 1, 2);
  s05 related work: SCANDAL authors -> Blelloch, Chatterjee, Hardwick, Sipelstein, Zagha; the segmented model
  now credited to Blelloch, Vector Models for Data-Parallel Computing (MIT Press, 1990).

## ch10-ch15
- FIXED ch14: "a window adds at most four vertices per pass" -> one per half-plane, four per window.
- FIXED ch15 exercises: Nsight Compute guide cited by its title, Kernel Profiling Guide.
- OPEN ch11/ch15: nsys median 27.4 us per pivot vs 24 us per pivot in the timed run (49.9 ms / 2048);
  the profiled run was slower (62.9 ms per repetition). Explain in the text.
- OPEN ch12: TX2 Julia triad 2^24 elements in 9.97/9.31 ms = 40-43 GB/s, above the TX2's 33.5 GB/s
  device triad in ch15 tab:ref. Check the byte count or the timing.
- OPEN ch13: "17 times faster with a kernel we wrote ourselves" matches the naive kernel (63.5/3.79);
  the tiled one gives 22.
