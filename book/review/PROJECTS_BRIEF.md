# Brief: suggested projects (one per chapter) and the special projects (Appendix F)

The author is turning *Practical Programming on the Blackwell GPU* (repository
`~/GITHUB/ProgrammingTheBlackwellGPU`, LaTeX in `book/`) into a textbook. Every chapter already
ends with exercises (`chapters/exercises/<stem>.tex`). Now each chapter gets a **Suggested
Project**, and Appendix F collects larger **Special Projects** for students who have mastered the
book. In his words, each project "explains the problem, gives initial suggestions and
pictures/diagrams for the reader/student to get started". You own only the files in your task.

## Read first
1. `book/review/STYLE_VOICE.md`: the author's voice (first person "we", "Consider ...", "Thus",
   explains why; American spelling). All prose is in this voice.
2. The chapter(s) your project belongs to (`book/chapters/<stem>.tex` and the files it inputs;
   Part V wrappers `nd0*` input `book/nesl/s0*.tex`; `ch09b_cudax` inputs `chapters/cudax/*`),
   enough to tie the project to what the chapter teaches, and that chapter's exercise file so you
   do not repeat one of its Projects. Special-project writers: skim the chapters named in
   "Builds on" for your projects, and `book/review/SPECIAL_PROJECTS_SOURCE.md` (the author's list).
3. The macros in `book/preamble.tex`: `\suggestedproject{Title}` (a numbered section "Suggested
   Project: Title"), `\projectpart{Heading}` (unnumbered subsection), the `projectbrief` box,
   `\exArch{}`/`\exProg{}`/`\exAlgo{}`, `\code{}`, `\GB`, listing styles (`style=cuda`, `julia`,
   `fortran`, `nesl`, `base`), TikZ libraries loaded (arrows.meta, positioning, shapes, fit, calc,
   backgrounds, decorations.pathreplacing, patterns, matrix, chains) and pgfplots 1.18.

## Structure of a chapter's suggested project (`chapters/projects/<stem>.tex`, 3-5 pages)
```latex
\suggestedproject{<Title>}\label{proj:<stem>}
<one or two paragraphs: what the project is and why it belongs after this chapter>

\begin{projectbrief}
\begin{description}[leftmargin=0pt, itemsep=1pt]
\item[Goal.] ...
\item[Builds on.] Sections~\ref{...} and \ref{...} (real labels).
\item[Axes.] \exArch{} \exProg{} \exAlgo{} (those that apply)
\item[Deliverables.] code, a short report with measured tables/plots, ...
\item[How to check.] analytic solution, conservation law, reference library, CPU version, ...
\item[Effort and hardware.] e.g. two to three weeks; any recent NVIDIA GPU (a CPU fallback if any).
\end{description}
\end{projectbrief}

\projectpart{Background}     % the science/mathematics, with the key equations
\projectpart{The Problem}    % a precise statement: inputs, outputs, sizes, accuracy wanted
\projectpart{Getting Started}% concrete first steps, data layouts, a short sketch (pseudocode or
                             % a listing of at most ~25 lines), pitfalls to expect
<at least one figure: a TikZ or pgfplots diagram the student can start from: the geometry, the
 grid/stencil/mesh, the data flow between kernels, the recursion/frontier, the memory layout...>
\projectpart{Milestones}     % 4-6 numbered steps from a CPU reference to an optimized GPU code
\projectpart{Checking Your Work}
\projectpart{Extensions}     % 2-4 ways to go further, some pointing to Appendix F
\projectpart{Reading}        % 2-4 references, itemize, verified (see Rules)
```
Labels: `proj:<stem>` for the section; figures `proj:<stem>:fig:<name>`. Captions say what the
diagram shows. Refer to Appendix F projects as `Section~\ref{sp:<key>}` (keys listed below; they
resolve in the full build).

## Structure of a special project (`chapters/projects/special/<NN>_<key>.tex`, 5-8 pages)
```latex
\section{<Title>}\label{sp:<key>}
```
then the same parts as above, deeper: Background with the theory (derivations where they help),
The Problem, a **Formulation as nested data parallelism** part where it fits (how the irregular
structure flattens: segments, frontiers, packs, scans; NESL-style pseudocode in `style=nesl`),
Getting Started, Mapping to Blackwell (which of the book's tools apply: tensor cores, TMA,
clusters, cuTile, CUDA-X libraries, the NESL back ends, with `\ref`s), Milestones, Checking Your
Work, Extensions, Reading. One or two figures each, at least one per project.
Do not reproduce exercise text from Knuth's TAOCP; cite volume and section and describe the theme
in your own words.

## Assignments
### Chapter suggested projects
| stem | project |
|---|---|
| ch01_introduction | Monte Carlo first experiments: estimating pi, random walks and the birthday problem with counter-based RNGs (Philox/cuRAND); error ~1/sqrt(N) |
| ch02_cpu | All-pairs N-body on the Arm cores (NEON/SVE2 + OpenMP) as a careful CPU baseline, then the GPU version; energy conservation |
| ch03_gpu | Cellular automata: Game of Life and Gray-Scott reaction-diffusion; block shape, occupancy, bit-packing |
| ch04_memory | Lattice Boltzmann D2Q9 flow past a cylinder: AoS vs SoA, push vs pull, bandwidth roofline, unified memory |
| ch05_transfer | Out-of-core streaming: overlapped FFT/FIR filtering of a recording larger than the device budget (streams, pinned memory, unified memory) |
| px01_execution | Image histogram and histogram equalization: atomics, privatization, warp aggregation |
| px02_device_memory | Explicit 2D heat equation (FDM): shared-memory tiling, coalescing, halo handling, stability (CFL) |
| px03_nvcc_pipeline | A kernel-variant autotuner: templates, launch bounds, -maxrregcount, fatbin variants, for a reduction and a GEMV |
| px04_ptx | Batched 256-bit modular arithmetic in inline PTX (add.cc/addc, mad.hi, Montgomery multiplication, modular exponentiation) |
| px05_sass | Bit-sliced sorting-network verifier via the zero-one principle; read the LOP3s in SASS |
| px06_llvm_ir | A tiny stencil DSL compiled to LLVM IR and NVPTX |
| px07_julia_jit | Ensembles of ODE trajectories in Julia (RK4 and adaptive RK45; Lorenz, three-body), generic over Float32/Float64 |
| px08_fortran | Finite-volume shallow-water dam break (1D then 2D) in CUDA Fortran and do concurrent |
| px09_cxx | A GPU hash table with libcu++ atomics: linear probing vs cuckoo, load factor sweeps |
| px10_openmp | Red-black SOR for the Poisson equation with OpenMP target and OpenACC; compare |
| px11_interop | A mixed-language heat-transfer pipeline: Julia driver and mesh, Fortran kernel, C++ cuSPARSE solve, zero-copy |
| px13_gold | GPS C/A code acquisition: Gold codes, FFT correlation over Doppler bins, detection threshold |
| px12_profiling | Profile and improve a sparse triangular solve (level scheduling) with Nsight Systems/Compute |
| ch06_foundations | Linear recurrences as scans: first-order IIR filters, Fibonacci-like recurrences, tridiagonal solves by cyclic reduction |
| ch07_environment | A test-driven GPU port of 1D Burgers' equation (FDM: upwind, Lax-Wendroff), with regression tests, sanitizers and CI |
| ch08_hello | Mandelbrot and Julia sets: dynamic work distribution for an irregular per-pixel cost, deep zoom with double-double |
| ch09_libraries | A pseudo-spectral 2D Navier-Stokes (vorticity) solver with cuFFT on a periodic domain |
| ch09b_cudax | Transient heat conduction with backward Euler: cuSPARSE CG vs cuDSS direct vs AmgX |
| ch10_basic_algorithms | Sample sort and top-k selection on a billion keys |
| ch11_graphs | Betweenness centrality (Brandes) on large graphs: nested BFS frontiers |
| ch12_iso_languages | 2D FDTD (TMz Yee scheme) in C++ stdpar, Fortran do concurrent and Julia |
| ch13_mathematics | 2D finite elements: P1 Poisson on triangles, colored or atomic assembly, PCG |
| ch14_geometry | 2D Delaunay triangulation (incremental insertion and parallel edge flips), a mesh generator for ch13's project |
| ch15_optimization | Roofline-driven optimization of an image filter (separable Gaussian, then bilateral) |
| bw01_chip | Reverse-engineering the memory hierarchy with microbenchmarks (pointer chasing, bandwidth vs footprint) |
| bw02_data_movement | A 3D 7-point stencil with TMA and thread-block clusters (DSMEM halo exchange) |
| bw03_tensor_cores | Mixed-precision iterative refinement: low-precision LU on tensor cores, FP64 refinement |
| bw04_cute | High-order (spectral) element tensor contractions as batched small GEMMs with CuTe layouts |
| bw05_tile | A fused attention kernel (FlashAttention style, online softmax) in cuTile |
| bw06_gemm | Grouped GEMM for mixture-of-experts layers |
| bw07_decode | A quantized KV cache and its effect on decode bandwidth and accuracy |
| nd01_ndp | Quickhull as nested data parallelism |
| nd02_runtimes | A new segmented primitive (segmented sort or segmented top-k) in one of the vector runtimes |
| nd03_backends | k-means clustering through the compiling back ends: what fuses and what does not |
| nd04_language | N-queens and Sudoku by breadth-first expansion and pack |
| nd05_results | Adaptive mesh refinement (1D, then a 2D quadtree) as nested data parallelism, measured |
| ch16_line_of_sight | Radio coverage over terrain: viewshed, Fresnel zones and knife-edge diffraction loss for many transmitters |
| ch17_pdf | Total scattering of nanoparticles: the Debye scattering equation and a reverse Monte Carlo fit to a PDF |
| ch18_polytopes | Polytope volume by hit-and-run random walks, and lattice-point counting |
| ch19_sar | SAR: the polar format algorithm vs backprojection, with simulated moving targets |
| ch20b_pot3d | A spherical-shell Laplace (PFSS) solver with multigrid-preconditioned CG |
| ch20_vlsi_cad | Static timing analysis on the GPU over a levelized DAG |
| ch21_floorplanning | Parallel simulated annealing and parallel tempering for sequence-pair floorplans |
| ch22_placement | Electrostatic placement density via an FFT Poisson solve (ePlace style) |
| ch23_power | Bit-parallel logic simulation for Monte Carlo switching activity |
| ch24_conclusion | The capstone: how to plan, model, implement, measure and report a special project from Appendix F (a worked plan for one of them) |

### Special projects (Appendix F), file `chapters/projects/special/<NN>_<key>.tex`, label `sp:<key>`
| NN | key | project |
|---|---|---|
| 01 | cuckoo | Parallel cuckoo hashing and hypergraph peeling (TAOCP Vol. 3, Sec. 6.4); minimal perfect hashing |
| 02 | radix | Radix sort from split and scans (Blelloch's NESL formulation; TAOCP Vol. 3, Sec. 5.2.5) |
| 03 | sortnet | Sorting networks: bit-sliced zero-one verification and searching for small optimal networks (TAOCP Vol. 3, Sec. 5.3.4) |
| 04 | exactcover | Exact cover on the GPU: dancing links as flat arrays/bitmasks; pentominoes, Sudoku, Latin squares and orthogonal mates (TAOCP Vol. 4B, Sec. 7.2.2.1) |
| 05 | sieve | Segmented wheel sieve of Eratosthenes to 1e10 and prime counting (TAOCP Vol. 2, Sec. 4.5.4) |
| 06 | spectral | The spectral test for linear congruential generators with batched LLL lattice reduction (TAOCP Vol. 2, Sec. 3.3.4) |
| 07 | bignum | Million-digit multiplication: Karatsuba and NTT, carries as a scan (TAOCP Vol. 2, Sec. 4.3.3) |
| 08 | spmv | SpMV on power-law graphs: the NESL one-liner vs CSR-vector, merge-based and cuSPARSE |
| 09 | quadrature | Adaptive quadrature of oscillatory integrands: unbalanced refinement trees packed per level |
| 10 | strassen | Strassen multiplication with tensor-core leaves: recursion to 64x64 tiles, accuracy vs speed |
| 11 | fdm | Finite differences: 3D Poisson and heat equations with geometric multigrid |
| 12 | fem | Finite elements: unstructured 2D/3D Poisson and linear elasticity; assembly (coloring, atomics, matrix-free) and preconditioned CG |
| 13 | fvm | Finite volumes: 2D compressible Euler (or shallow water) with Godunov/HLLC fluxes, MUSCL reconstruction, shock tube and Riemann tests |
| 14 | krylov | Implicit solvers for PDEs: GMRES/BiCGStab, Jacobi/ILU/AMG preconditioners, Jacobian-free Newton-Krylov |
| 15 | fdtd | Time-domain electromagnetics: 3D FDTD (Yee) with CPML absorbing layers, dispersive media and a near-to-far-field transform |
| 16 | nucscatter | Nuclear scattering I: partial-wave quantum scattering with the optical model (Woods-Saxon), Numerov integration, phase shifts and cross sections over many energies |
| 17 | neutron | Nuclear scattering II: Monte Carlo neutron transport, history- vs event-based, delta (Woodcock) tracking, k-eigenvalue |
| 18 | sar | Large-scene SAR imaging: backprojection, fast factorized backprojection, phase-gradient autofocus |

## Rules
- **Correctness first.** Equations, algorithms, complexity and stability conditions must be
  right. Where you quote a number from the book, quote it as the chapter gives it. Do not invent
  measurements; projects ask the student to measure.
- **References:** only works that certainly exist with correct authors, title, venue and year
  (classics: Yee 1966; Taflove and Hagness; LeVeque; Brandes 2001; Blelloch; Knuth's TAOCP by
  volume; Lenstra, Lenstra and Lovasz 1982; Strassen 1969; Pagh and Rodler on cuckoo hashing;
  Briggs, Henson and McCormick's multigrid tutorial; Saad's iterative methods; Lux and Koblinger
  or Lewis and Miller for neutron transport; Satchler or Thompson and Nunes for nuclear reactions;
  Jakowatz et al. or Carrara et al. for SAR...). Check uncertain details by web search, or leave
  the item out. Never invent one.
- No item may require a GB10: "any recent NVIDIA GPU", with a CPU fallback where reasonable.
- Every `\ref` must resolve (grep the label). `sp:` labels resolve in the full build only.
- At least one TikZ/pgfplots figure per project, drawn by you, inside a `figure` environment
  (`[tbp]`) with a caption and label. Keep figures simple, legible, and within the text width.
- No overfull boxes: break long `\code{}` with `\allowbreak`, use `\sloppy` locally if needed.
  Escape `_ % # &`. Listings at most ~25 lines, `style=...` from the preamble.
- Do not edit any file except those assigned. Do not commit or run git commands that change state.

## Checks before you finish
- Chapter projects: `cd book && ./one.sh <stem>` builds with no errors and no overfull boxes from
  your file (references to `sp:` labels and other chapters are expected to be undefined there).
- Special projects: build a scratch wrapper outside the repo (`\documentclass[11pt,twoside]{book}`,
  `\input{preamble}` with `TEXINPUTS` pointing at `book/`, `\chapter{Special}` and your files):
  no errors, no overfull boxes.

## Report (under 300 words)
Pages per project, references you dropped as uncertain, anything in the chapters that looked wrong.
