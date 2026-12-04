# Provenance

Copied from `workloads/pot3d/` of the `nesl` repository at commit 30e4dd8, for
Chapter "The Solar Corona: POT3D on Blackwell" (`ch20b_pot3d`). It holds the
Julia, CUDA.jl, Mojo and NESL ports, the build and benchmark scripts for the
upstream Fortran, and the raw results quoted in the chapter (`results/`).

The upstream Fortran `pot3d.F90` is not copied; it is Predictive Science Inc.'s
code (https://github.com/predsci/POT3D, Apache-2.0), which
`fortran/build_fortran.sh` builds from a separate checkout. Running the NESL
port needs the NESL compiler and `vx-cpp` from the `nesl` repository.
