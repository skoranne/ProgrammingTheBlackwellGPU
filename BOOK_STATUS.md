# BOOK_STATUS

Date: 2026-11-25 (Wed)

## Book build

- Command: `cd book && latexmk -pdf -interaction=nonstopmode -file-line-error book.tex`
- Output: `book/book.pdf`
- Result: 440 pages, 11,728,785 bytes
- Status: `All targets (book.pdf) are up-to-date`
- Warnings: latexmk reported 11 undefined reference(s) in log (e.g. `ch:devmem`, `ch:fortran`, `ch:openmp` label-name mismatches)

## Recent book changes

- Title page: added `book/figures/BLACKWELL_BOOK.png` to `book/chapters/ch00_front.tex`.
- GB10 chapter: added `systeminfo/SYSTEM_INFORMATION/DQ.txt` as listing, GB10 system-info table, and schematic TikZ floorplan in `book/chapters/ch03_gpu.tex`.
- Fortran/GPU: replaced placeholder with detailed chapter in `book/chapters/px08_fortran.tex`.
- Filled placeholder compiler chapters: `book/chapters/px02_device_memory.tex`, `book/chapters/px05_sass.tex`, `book/chapters/px09_cxx.tex`, `book/chapters/px10_openmp.tex`, `book/chapters/px12_profiling.tex`.
- Reproduction appendix: expanded src inventory in `book/chapters/appB_reproduce.tex`.
- CuTile transcript appendix: added `book/chapters/appC_cutile_phase0_trackA.tex` and included it in `book/book.tex`.

## CuTile Phase 0 / Track A artifacts

- Implementation: `src/cutile_phase0_trackA/`
  - Phase 0 harness: `bench/harness.py`, `scripts/run_phase0_gemm.py`
  - Baselines: `baselines/cublas_gemm.py`, `baselines/triton_gemm.py`, `baselines/wmma_gemm.cu`, `baselines/raw_simt_gemm.cu`
  - CuTile: `cutile/gemm_cutile.py`, `cutile/kaporin_lowrank_cutile.py`
  - Reference/metrics: `kernels/kaporin_reference.py`, `kernels/metrics.py`
  - Tests/scripts: `tests/test_kaporin_reference.py`, `scripts/check_env.py`, `scripts/run_trackA_kaporin.py`
- Raw transcripts in book: `book/data/raw/cutile_phase0_trackA/`
  - `check_env.json`
  - `trackA_ref_smoke.log`
  - `trackA_ref_smoke.json`
  - `test_kaporin_reference.log`
  - `transcript_date.txt`

## Recorded reference runtime (CPU/NumPy smoke, no CUDA on dev machine)

Command:

```bash
KMP_DUPLICATE_LIB_OK=TRUE PYTHONPATH=src/cutile_phase0_trackA \
python3 src/cutile_phase0_trackA/scripts/run_trackA_kaporin.py \
  --m 256 --n 192 --rank 32 --block-rank 16 --true-rank 16 \
  --warmup 1 --iters 2 --out results/trackA_ref_smoke.json
```

Recorded result:

- mode: reference
- passed: true
- median_ms: 3.2970405
- mean_ms: 3.2970405
- min_ms: 3.0834090
- max_ms: 3.5106720
- max_rel_err: 5.883868521231071e-08
- orthogonality ||Q^TQ-I||_F: 4.090e-12

Reference unit test: `ok` (`book/data/raw/cutile_phase0_trackA/test_kaporin_reference.log`).

## Environment limitation

Current dev machine lacks CUDA/CuTile toolchain (`cuda.tile`, `triton`, `nvcc`, `tileiras`, `ncu`, `nvidia-smi` not found; `torch.cuda.is_available()=false`). GPU Phase 0/Track A runs must be executed on target GB10/CUDA 13.1+ machine and logs appended to `book/data/raw/cutile_phase0_trackA/`.
