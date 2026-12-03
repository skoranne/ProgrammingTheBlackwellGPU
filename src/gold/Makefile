# Gold-sequence correlation spectrum in four languages.
#   make cpu                       g++ + OpenMP build of gold.cpp
#   make gpu ARCH=sm_121           nvcc build of the same source
#   make stdpar                    nvc++ -stdpar=gpu and =multicore
#   make fortran                   nvfortran -stdpar=gpu and =multicore
#   make gfortran                  gfortran (DO CONCURRENT; -DNO_REDUCE if needed)
CXX      ?= g++
CXXFLAGS ?= -O3 -march=native -fopenmp -std=c++11
NVCC     ?= nvcc
ARCH     ?= sm_121
HPC      ?= /opt/nvidia/hpc_sdk/Linux_aarch64/26.1/compilers/bin
GFORTRAN ?= gfortran
GFFLAGS  ?= -O3 -march=native -cpp -DNO_REDUCE -ftree-parallelize-loops=4

cpu:      bin/gold_cpu
gpu:      bin/gold_gpu
stdpar:   bin/gold_stdpar_gpu bin/gold_stdpar_mc
fortran:  bin/gold_f_gpu bin/gold_f_mc
gfortran: bin/gold_gf

bin/gold_cpu: gold.cpp gold.h ; @mkdir -p bin; $(CXX) $(CXXFLAGS) gold.cpp -o $@
bin/gold_gpu: gold.cpp gold.h ; @mkdir -p bin; $(NVCC) -O3 -std=c++11 -arch=$(ARCH) -x cu gold.cpp -o $@
bin/gold_stdpar_gpu: gold_stdpar.cpp gold.h ; @mkdir -p bin; $(HPC)/nvc++ -O3 -std=c++20 -stdpar=gpu gold_stdpar.cpp -o $@
bin/gold_stdpar_mc:  gold_stdpar.cpp gold.h ; @mkdir -p bin; $(HPC)/nvc++ -O3 -std=c++20 -stdpar=multicore gold_stdpar.cpp -o $@
bin/gold_f_gpu: gold.F90 ; @mkdir -p bin/nvg; $(HPC)/nvfortran -O3 -stdpar=gpu -module bin/nvg gold.F90 -o $@
bin/gold_f_mc:  gold.F90 ; @mkdir -p bin/nvm; $(HPC)/nvfortran -O3 -stdpar=multicore -module bin/nvm gold.F90 -o $@
bin/gold_gf:    gold.F90 ; @mkdir -p bin/gf; $(GFORTRAN) $(GFFLAGS) gold.F90 -o $@ -J bin/gf

clean: ; rm -rf bin *.mod
