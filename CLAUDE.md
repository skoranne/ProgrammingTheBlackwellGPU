# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

The LaTeX source of the textbook *Programming the Blackwell GPU* (about 1400 pages) and every program the book
runs, measured on the NVIDIA GB10 (DGX Spark, host `spark-bc08.local`). Two things live here:

- `book/`: the text, the measured data, and the scripts that turn data into figures and tables.
- `src/`: the programs the chapters quote and benchmark.

The NESL compiler and its VCODE runtime are **not** here: they are in the sibling repository `~/GITHUB/nesl`.
`BOOK_STATUS.md` is a dated log of recent book changes; `README.md` lists where each chapter's code lives.

## Commands

```bash
cd book && ./one.sh ch08_hello     # one chapter -> build/ch08_hello/main.pdf (private build dir, safe to run in parallel)
cd book && ./build.sh              # regenerate figures/tables from data/raw, then 3 pdflatex passes -> book.pdf, build.log
grep -c Overfull book/build.log    # the layout check; also grep for "undefined" and "multiply defined"
cd src/bench && make cpu           # bin/<kernel>_cpu  (g++ + OpenMP)
cd src/bench && make gpu NVCC=... ARCH=...   # bin/<kernel>_gpu  (nvcc); then ./run_cpu.sh, ./run_gpu.sh, ./run_scale.sh
python3 book/data/aggregate.py     # RESULT lines in book/data/raw -> results.csv, fig_*.tex, tab_*.tex
```

`one.sh` takes a file stem from `book/chapters/` and prints the overfull-box count; use it while editing and run
`build.sh` before a commit. `book.pdf` is tracked and is committed after a full rebuild. `book.bbl`/`book.blg`
are not committed. A full build was last at 0 undefined references and about 40 overfull boxes; new text should not
add to that.

The GPU toolchain (`nvcc`, `nvfortran` via `module load nvhpc-hpcx-cuda13/25.9`, CUDA-X, cuTile, Triton) exists
only on the GB10. A Mac checkout can build the book and the CPU kernels, nothing GPU.

## Structure of the book

- `book/book.tex` is only the list of `\part` and `\include{chapters/<stem>}` lines; `book/preamble.tex` holds
  every package and macro. Chapter stems carry the part: `ch*` (introduction, programming, case studies), `px*`
  (compilers), `bw*` (Blackwell internals), `nd*` (nested data parallelism), `app*` (appendices). `ch09b_cudax`
  pulls its sections from `chapters/cudax/`.
- **Every chapter ends with two inputs**, in this order: `\input{chapters/projects/<stem>}` (the "Suggested
  Project" section) and `\input{chapters/exercises/<stem>}` (questions, problems, projects, further reading,
  practice test). Practice-test answers are in `chapters/exercises/answers/<stem>.tex`, collected by Appendix E
  (`appE_answers.tex`). Appendix F (`appF_projects.tex`) inputs the 18 larger projects in
  `chapters/projects/special/`.
- Exercise macros (in `preamble.tex`): tags `\exArch` `\exProg` `\exAlgo`, difficulty `\exLevel{1..3}`, lists
  `exquestions` `exproblems` `exprojects` `exreading` `extest` `exanswers`. Project macros:
  `\suggestedproject{Title}`, `\projectpart{Heading}`, the `projectbrief` box. Labels are `proj:<stem>` for a
  chapter project and `sp:<key>` for an Appendix F project.
- **The `nd*` chapters are wrappers.** `book/nesl` and `book/ndp` are symlinks to `~/GITHUB/nesl/doc/ndp`, and
  the chapter text is `\input` from there because it is shared with a paper. Edit that text in the `nesl`
  repository and commit it there; a clone without the sibling checkout cannot build the book.
- **No measured number is typed by hand.** Benchmarks print `RESULT` lines, which are stored in
  `book/data/raw/<machine>_<cpu|gpu>.txt`; `aggregate.py`, `gold_aggregate.py` and `gold_prof.py` write the
  `fig_*.tex` (pgfplots) and `tab_*.tex` fragments the chapters input. To change a figure, change the raw file or
  the script, not the fragment. Compiler output, PTX/SASS dumps, profiles and logs quoted as listings are in
  `book/artifacts/<machine>/`.
- `book/review/` holds the editorial briefs: `STYLE_VOICE.md` (the author's voice; read it before writing prose),
  `EXERCISES_BRIEF.md`, `PROJECTS_BRIEF.md`, `CUDAX_BRIEF.md`, and `EXERCISE_FINDINGS.md` (FIXED / OPEN issues
  found in chapters; append to it when an exercise or project turns up an error in the text).

## Structure of the code

- `src/bench/`: the thirteen kernels (`triad lower collatz merit sort apsp pi matmul los pdf sar fplan power`).
  Each is one `.cpp` that compiles both ways: `g++ -fopenmp` for the CPU, `nvcc -x cu` for the GPU. `bench.h`
  holds the timing and the `RESULT` line format that `aggregate.py` parses; the kernel list is repeated in the
  `Makefile`, the run scripts and `aggregate.py`, so a new kernel is added in all of them.
- `src/compilers/` (`px*` chapters), `src/bw/` (`bw*` chapters; `bw07/` is the NESL Qwen model), `src/gold/`,
  `src/Chapter*/` (Fortran), `src/cudax/` (one directory per CUDA-X family, `gpurun.sh`), `src/pot3d/`,
  `src/cutile_phase0_trackA/`, `src/juliaxls/` (snapshots quoted in ch20 and ch22). File names start with the
  chapter stem they belong to.
- Rule of the repository: every program the book mentions is in `src/` (the NESL compiler excepted).
  Third-party code (CUDA and CUTLASS headers, CUDA.jl, POT3D upstream) is named by version in the text, not copied.

## Rules that are easy to break

- Prose is in the author's first-person voice (`book/review/STYLE_VOICE.md`) and American spelling.
- The GB10 is shared: report the minimum of at least 5 interleaved rounds, and say when the GPU was not idle.
- Never run `src/compilers/px10_omp_tasks*` on the GB10.
- A number in the text must come from a run recorded under `book/data/raw` or `book/artifacts`. References are
  cited only when checked; unverified ones are listed for the author instead.
- Commit files by name. Other sessions work in this checkout and in `~/GITHUB/nesl`; check for `MERGE_HEAD` and
  pull before pushing.
