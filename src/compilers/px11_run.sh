#!/bin/bash
# px11_run.sh : builds and runs every experiment of the chapter "Four
# Languages, One Device" on the GB10 and writes px11_*.txt.
# The system nvcc (CUDA 13.0) must come before the one of the HPC SDK (13.1).
export PATH=/usr/local/cuda/bin:/opt/nvidia/hpc_sdk/Linux_aarch64/26.1/compilers/bin:$PATH
CL=/usr/local/cuda/lib64
set -x
# (a) cuBLAS from OpenMP target and OpenACC
nvc++ -O3 -mp=gpu  -cudalib=cublas px11_dp_sgemm.cpp -o px11_omp_sgemm
nvc++ -O3 -acc=gpu -cudalib=cublas px11_dp_sgemm.cpp -o px11_acc_sgemm
{ for i in 1 2 3; do ./px11_omp_sgemm; ./px11_acc_sgemm; done; } > px11_sgemm.txt 2>&1
# (b) C++ main + CUDA kernel + Fortran DO CONCURRENT
nvcc -O3 -c px11_mix.cu -o px11_mix.o
nvfortran -O3 -stdpar=gpu -Minfo=stdpar,accel -c px11_dc.f90 > px11_dc.minfo 2>&1
{ g++ px11_mix.o px11_dc.o -L$CL -lcudart -lcuda -o try1
  nvfortran -stdpar=gpu px11_mix.o px11_dc.o -L$CL -lcudart -lcuda -o try2
  nvfortran -stdpar=gpu -Mnomain px11_mix.o px11_dc.o -L$CL -lcudart -lcuda -o try3
  nvfortran -stdpar=gpu -Mnomain px11_mix.o px11_dc.o -c++libs -L$CL -lcudart -lcuda -o px11_mix
} > px11_mix_link.txt 2>&1
nvfortran -O3 -stdpar=gpu -gpu=mem:separate -c px11_dc.f90 -o px11_dc_sep.o
nvfortran -stdpar=gpu -gpu=mem:separate -Mnomain px11_mix.o px11_dc_sep.o -c++libs -L$CL -lcudart -lcuda -o px11_mix_sep
{ for m in managed device host; do echo "== default memory model (unified), $m"; NVCOMPILER_ACC_NOTIFY=3 ./px11_mix $m; done
  for m in managed device host; do echo "== -gpu=mem:separate, $m"; NVCOMPILER_ACC_NOTIFY=3 ./px11_mix_sep $m; done
} > px11_mix.txt 2>&1
# the same object built by the nvcc of the HPC SDK (CUDA 13.1), default -arch
/opt/nvidia/hpc_sdk/Linux_aarch64/26.1/compilers/bin/nvcc -O3 -c px11_mix.cu -o px11_mix131.o
nvfortran -stdpar=gpu -Mnomain px11_mix131.o px11_dc.o -c++libs -L$CL -lcudart -lcuda -o px11_mix131
{ /opt/nvidia/hpc_sdk/Linux_aarch64/26.1/compilers/bin/nvcc --version | tail -2; ./px11_mix131 managed; } > px11_mix_nvcc131.txt 2>&1
# (c) Julia + shared library, (e) Fortran + the same C++ code
nvcc -O3 -arch=sm_121 -shared -Xcompiler -fPIC px11_lib.cu -o libpx11.so -lcuda
nvcc -O3 -arch=sm_121 -c px11_lib.cu -o px11_lib.o
~/.juliaup/bin/julia px11_ccall.jl > px11_ccall.txt 2>&1
{ nvfortran -O3 -cuda px11_f2c.f90 px11_lib.o -c++libs -o px11_f2c
  nvfortran -O3 -cuda px11_f2c.f90 px11_lib.o -c++libs -lcuda -o px11_f2c
  ./px11_f2c; } > px11_f2c.txt 2>&1
# (d) host threads and streams
nvcc -O3 -arch=sm_121 -Xcompiler -fopenmp px11_threads.cu -o px11_threads -lgomp
{ echo "== default placement"; ./px11_threads
  echo "== OMP_PROC_BIND=close, places: the ten X925 cores first, then the ten A725 cores"
  OMP_PROC_BIND=close OMP_PLACES="{5},{6},{7},{8},{9},{15},{16},{17},{18},{19},{0},{1},{2},{3},{4},{10},{11},{12},{13},{14}" ./px11_threads
} > px11_threads.txt 2>&1
# streams shared between OpenACC and cuBLAS
nvc++ -O3 -acc=gpu -cudalib=cublas px11_acc_stream.cpp -o px11_acc_stream
{ for i in 1 2 3 4 5; do ./px11_acc_stream shared; done; for i in 1 2 3 4 5; do ./px11_acc_stream separate; done; } > px11_acc_stream.txt 2>&1
{ ldd px11_mix; echo; ldd libpx11.so; echo; ldd px11_omp_sgemm; echo; ldd px11_f2c; } > px11_ldd.txt 2>&1
