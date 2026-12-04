# Brief for the CUDA-X chapter sections

The author (Sandeep Koranne) asked for a ~100-page chapter "CUDA-X" in his GPU book
*Practical Programming on the Blackwell GPU* (repo `~/GITHUB/ProgrammingTheBlackwellGPU`,
LaTeX in `book/`). It explains how to use the CUDA-X libraries installed on the GB10,
what they can do, and gives measured experimental data. Each section is written by a
separate agent; you own exactly one section file.

## Read first
1. `book/review/STYLE_VOICE.md` — the author's voice. Write new prose in it from the
   start (first person I/we, "In this section we ...", "Consider ...", "Thus", explains
   why, no clipped machine style). Example of his writing: `book/chapters/ch09_libraries.tex`
   (already in that voice) and any other rewritten chapter.
2. `book/artifacts/gb10/cudax/INVENTORY.md` — what is installed, versions, paths, flags,
   pitfalls, smoke tests (`artifacts/gb10/cudax/smoke/`). `cudax_env.sh` = activation.
3. `book/chapters/ch09_libraries.tex` — the preceding chapter (library overview + cuBLAS
   vs own kernels). Do not repeat it; refer to it (`Chapter~\ref{ch:libraries}`).
4. `book/preamble.tex` — macros: `\GB` (GB10), `\code{}`, environments `cellnote`
   (comparison with the Cell book; use at most once, only if natural) and `measured`
   (box stating what/where/how a number was measured), listing styles (`style=base`,
   check names), pgfplots/TikZ available, `booktabs`.

## The machine
`ssh -4 spark-bc08.local` (IPv4 required; key auth). GB10, sm_121, 20 Arm cores
(10 X925 + 10 A725), 121 GB unified memory, CUDA 13.0 driver. Activate with
`source ~/cudax_bench/cudax_env.sh` (conda env `cudax`, Python 3.12; Julia project
`~/cudax_bench/julia`, alias `jlcudax`). Background jobs over ssh: `nohup ... < /dev/null &`.

**The GPU is shared** with other users' jobs (LLM servers, training, EDA). Rules:
- Run every timed GPU experiment through the lock: `~/cudax_bench/gpurun.sh <log> <cmd...>`
  (serializes the CUDA-X agents and records co-tenants and load). Keep each run short
  (seconds to a few minutes) and memory modest (< 20 GB).
- Repeat each measurement (>= 5 rounds, interleave variants), report the minimum (and
  median where useful), and say in the text that the machine was shared.
- Never run `src/compilers/px10_omp_tasks*` (it crashed the GPU once). Do not kill other
  processes, do not modify the conda base env, global Julia envs, or `~/opt` installs.
  If you need a package that is not installed, install it into the `cudax` env only and
  say so in your report.
- CPU baselines: use the Arm CPU of the same machine (NVPL, numpy/scipy, pandas,
  scikit-learn, networkx, HiGHS, ...) with the thread count stated.

## What a section must contain
- For each library in your family: what it is for, its programming model and main API
  objects (handles, plans, descriptors, workspaces), a short, real code example that you
  ran (put full sources in `src/cudax/<family>/`, show the essential lines with
  `\lstinputlisting[...firstline/lastline...]` or a short `lstlisting`), how to build/link
  it (flags from INVENTORY), pitfalls you met.
- At least one experiment per major library with **measured** data: GPU vs the Arm CPU
  baseline, scaling with problem size, accuracy where relevant. Tables (booktabs) and
  pgfplots figures from the data. Every number in the text must come from a file in
  `book/artifacts/gb10/cudax/<family>/` (copy the raw logs there). No estimated or
  invented numbers; when something could not be measured, say so.
- Libraries that could not be run on this host (see INVENTORY: cuPQC, cuSpatial,
  cuPotential runtime, cuFFTMp/NVSHMEM multi-process, NVPL ScaLAPACK, Holoscan inference)
  are described briefly with the reason.
- Labels: prefix everything `cudax:` (e.g. `\label{cudax:sec:dense}`, `cudax:fig:...`,
  `cudax:tab:...`). Start your file with `\section{...}\label{cudax:sec:<family>}`.
- Target length is given in your task (pages of the book's A4 11pt layout, figures
  included). Do not pad; depth comes from experiments and explanation.

## Checks before you finish
- `cd book && ./one.sh ch09b_cudax` must build without errors (the other sections are
  stubs or being written by others at the same time; a failure in someone else's file is
  not yours: rerun later). Note your own pages with a build of only your file if needed:
  temporarily you may build a scratch wrapper outside the repo, not by editing
  `ch09b_cudax.tex`.
- No overfull boxes from your text wider than 10 pt (long `\code{}` paths: break them).
- Do not edit any file outside: your section file, `src/cudax/<family>/`,
  `book/artifacts/gb10/cudax/<family>/`, and `~/cudax_bench/<family>/` on spark.
  Do not commit, do not run git commands that change state.

## Report
Reply (under 800 words) with: pages written, libraries covered, the experiments and
their headline numbers (with artifact file names), what could not be done and why,
anything you installed.
