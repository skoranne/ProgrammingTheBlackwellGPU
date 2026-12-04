#!/bin/bash
# build_fortran.sh VARIANT [POT3D_SRC] -- build upstream POT3D (predsci/POT3D, v4.6.x) with explicit
# compiler commands (upstream build.sh/Makefile are NOT run; they were read and their compile lines
# reproduced here).  Output: $OUT/pot3d_<VARIANT>  (OUT defaults to ~/pot3d_bin).
#
#   gnu       mpif90(gfortran) -O3 -mcpu/-march=native (upstream gcc conf), raw-binary I/O (no HDF5);
#             CPU parallelism = MPI ranks (mpirun -np N), as upstream intends
#   gnu-omp   same plus -fopenmp (the !$omp target loops then run as host OpenMP regions)
#   gnu-h5    mpif90(gfortran) -O3 -mcpu/-march=native, system HDF5 (for the HDF5 testsuite cases)
#   nv-gpu    nvfortran (HPC SDK mpif90): upstream conf/nvidia_gpu_psi.conf flags
#             -O3 -march=native -mp=gpu -acc=gpu -stdpar=gpu -gpu=ccnative,mem:separate, raw I/O
#   nv-cpu    nvfortran -O3 -march=native (CPU, MPI ranks for parallelism), raw I/O
#
# Raw I/O: psi_io.f90 with its two HDF5 routines (rdh5/wrh5) replaced by
# psi_io_raw_tail.f90.  The solver source pot3d.F90 is compiled unmodified.
set -e
V=$1; SRC=${2:-$HOME/pot3d_src/src}; OUT=${OUT:-$HOME/pot3d_bin}
HERE=$(cd "$(dirname "$0")" && pwd)
B=$(mktemp -d); mkdir -p "$OUT"
arch=$(uname -m)
if [ "$arch" = aarch64 ]; then NATIVE="-mcpu=native"; NVROOT=/opt/nvidia/hpc_sdk/Linux_aarch64/26.1
else NATIVE="-march=native"; NVROOT=/opt/nvidia/hpc_sdk/Linux_x86_64/25.1; fi
raw_io() {  # psi_io.f90 minus rdh5/wrh5, plus the raw versions
  awk '/^subroutine (rdh5|wrh5) /{skip=1} !skip{print} skip&&/^end subroutine/{skip=0}' \
      "$SRC/psi_io.f90" > "$B/psi_io.f90"
  cat "$HERE/psi_io_raw_tail.f90" >> "$B/psi_io.f90"
}
case $V in
  gnu)    FC=mpif90; FFLAGS="-O3 $NATIVE"; raw_io; INC=; LIB= ;;
  gnu-omp) FC=mpif90; FFLAGS="-O3 $NATIVE -fopenmp"; raw_io; INC=; LIB= ;;
  gnu-h5) FC=mpif90; FFLAGS="-O3 $NATIVE"; cp "$SRC/psi_io.f90" "$B/"
          INC=-I/usr/include/hdf5/serial
          LIB="-L/usr/lib/$arch-linux-gnu/hdf5/serial -lhdf5_fortran -lhdf5hl_fortran -lhdf5 -lhdf5_hl" ;;
  nv-gpu) FC=$NVROOT/comm_libs/mpi/bin/mpif90
          FFLAGS="-O3 -march=native -mp=gpu -acc=gpu -stdpar=gpu -gpu=ccnative,mem:separate -Minfo=accel"
          raw_io; INC=; LIB= ;;
  nv-cpu) FC=$NVROOT/comm_libs/mpi/bin/mpif90; FFLAGS="-O3 -march=native"; raw_io; INC=; LIB= ;;
  *) echo "unknown variant $V"; exit 1 ;;
esac
export PATH=$NVROOT/compilers/bin:$PATH
cd "$B"
# Same steps as upstream src/Makefile.template (pot3d.o: cpp first, then compile).
$FC -E -cpp "$SRC/pot3d.F90" > pot3d_cpp.f90
$FC $FFLAGS $INC -c psi_io.f90 -o psi_io.o
$FC $FFLAGS $INC -c pot3d_cpp.f90 -o pot3d.o > minfo.txt 2>&1 || { cat minfo.txt; exit 1; }
$FC $FFLAGS $INC psi_io.o pot3d.o $LIB -o "$OUT/pot3d_$V"
echo "built $OUT/pot3d_$V  ($FC $FFLAGS)"
rm -rf "$B"
