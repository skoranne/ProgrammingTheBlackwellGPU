# Benchmarks of "Programming the Blackwell GPU".
#   make cpu                      -> bin/<kernel>_cpu   (g++ + OpenMP)
#   make gpu NVCC=... ARCH=...    -> bin/<kernel>_gpu   (nvcc)
KERNELS = triad lower collatz merit sort apsp pi matmul los pdf sar fplan power
CXX     ?= g++
CXXFLAGS?= -O3 -march=native -fopenmp -std=c++11
NVCC    ?= nvcc
NVFLAGS ?= -O3 -std=c++11
CUBLAS  ?= -DUSE_CUBLAS -lcublas

cpu: $(KERNELS:%=bin/%_cpu)
gpu: $(KERNELS:%=bin/%_gpu)

bin/%_cpu: %.cpp bench.h
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $< -o $@

bin/matmul_gpu: matmul.cpp bench.h
	@mkdir -p bin
	$(NVCC) $(NVFLAGS) -x cu $< -o $@ $(CUBLAS)

bin/%_gpu: %.cpp bench.h
	@mkdir -p bin
	$(NVCC) $(NVFLAGS) -x cu $< -o $@

clean:
	rm -rf bin
