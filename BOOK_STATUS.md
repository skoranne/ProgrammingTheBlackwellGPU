# BOOK_STATUS

Date: 2026-12-04 (Fri)

## Book build

- Command: `cd book && latexmk -pdf -interaction=nonstopmode -file-line-error book.tex`
- Output: `book/book.pdf`
- Status: `All targets (book.pdf) are up-to-date`

## Recent book changes

- **Triton 3.9 & NVIDIA CCCL `cuda-coop-cutlass-v0.1.0` Backends + GB10 Experimental Data (2026-12-04)**:
  - Installed `cuda-coop-cutlass[cu13]` v0.1.0 (`nvidia-cutlass-dsl` 4.9.0) on `spark-bc08.local` (`cudax` conda env and `~/vcode-reimpl/.venv` alongside Triton 3.9.0 and JAX 0.12.1).
  - Updated `book/chapters/cudax/s00_overview.tex`, `book/chapters/cudax/s00b_cccl.tex`, and `book/artifacts/gb10/cudax/INVENTORY.md` with `cuda.coop.cutlass` 0.1.0 (`sm_121a` cubin compilation and head-to-head GB10 block-primitive measurements vs Triton 3.9: 223.2 GB/s FMA triad, 237.3 GB/s dot reduce, 219.9 GB/s exclusive scan, 27.09 vs 16.01 Gkeys/s segmented sort).
  - Updated `book/chapters/nd03_backends.tex` (`~/GITHUB/nesl/doc/ndp/s03_backends.tex`), `book/chapters/exercises/nd03_backends.tex`, and `book/chapters/projects/nd03_backends.tex` with the 3-stage tiled lowering pipeline (Golin et al., `arXiv:2612.04467v1`) and NVIDIA CCCL `cuda-coop-cutlass` 0.1.0 VCODE/NESL backend (`vx-cpp --backend=triton|coop`, `vx-triton --backend=triton|coop|pallas|cpu`, and `Nesl.jl` `triton_tile.jl` / `coop_tile.jl`).
  - Updated `book/chapters/nd05_results.tex` (`~/GITHUB/nesl/doc/ndp/s05_results.tex` + `s05_llm.tex`), `book/chapters/ch20b_pot3d.tex`, and `book/chapters/appB_reproduce.tex` with idle-GB10 experimental tables across 35/35 differential VCODE corpus (`0 FAIL`), 2D/3D Laplace (24.61 ms / 272.7 GB/s on $2048^2\times 100$ with Triton 2.5D Hilbert SFC; 60.69 ms Triton vs 62.44 ms Coop on $256^3\times 50$), POT3D (`4.19 s` Coop and `3.78 s` Triton on medium, overtaking Mojo GPU `4.25 s` and nvfortran GPU `4.32 s`), and Qwen2.5-7B / Qwen3-Coder-30B-A3B MoE vs Ollama (raw JSON logs stored in `book/artifacts/gb10/nesl_triton_coop/`).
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
