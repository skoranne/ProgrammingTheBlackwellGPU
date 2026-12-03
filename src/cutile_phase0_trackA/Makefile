NVCC ?= nvcc
ARCH ?= sm_121
CXXFLAGS = -O3 -std=c++17 -arch=$(ARCH)

all: wmma_gemm raw_simt_gemm

wmma_gemm: baselines/wmma_gemm.cu
	$(NVCC) $(CXXFLAGS) $< -o $@

raw_simt_gemm: baselines/raw_simt_gemm.cu
	$(NVCC) $(CXXFLAGS) $< -o $@

clean:
	rm -f wmma_gemm raw_simt_gemm

.PHONY: all clean
