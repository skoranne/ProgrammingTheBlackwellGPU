// Phase 0 baseline: WMMA Tensor Core GEMM (handwritten CUDA).
// Build: nvcc -O3 -std=c++17 -arch=sm_121 wmma_gemm.cu -o wmma_gemm
#include <cuda_fp16.h>
#include <mma.h>
#include <cstdio>
#include <vector>
#include <random>
#include <cmath>

using namespace nvcuda;

constexpr int WMMA_M = 16, WMMA_N = 16, WMMA_K = 16;
constexpr int BLOCK_M = 64, BLOCK_N = 64, BLOCK_K = 32;

__global__ void wmma_gemm_kernel(const half *A, const half *B, float *C, int M, int N, int K) {
    int warpM = (blockIdx.x * blockDim.x + threadIdx.x) / warpSize;
    int warpN = (blockIdx.y * blockDim.y + threadIdx.y);
    int tileM = warpM * WMMA_M;
    int tileN = warpN * WMMA_N;
    if (tileM >= M || tileN >= N) return;

    wmma::fragment<wmma::accumulator, WMMA_M, WMMA_N, WMMA_K, float> acc;
    wmma::fill_fragment(acc, 0.0f);
    for (int k = 0; k < K; k += WMMA_K) {
        wmma::fragment<wmma::matrix_a, WMMA_M, WMMA_N, WMMA_K, half, wmma::row_major> a_frag;
        wmma::fragment<wmma::matrix_b, WMMA_M, WMMA_N, WMMA_K, half, wmma::row_major> b_frag;
        wmma::load_matrix_sync(a_frag, A + tileM * K + k, K);
        wmma::load_matrix_sync(b_frag, B + k * N + tileN, N);
        wmma::mma_sync(acc, a_frag, b_frag, acc);
    }
    wmma::store_matrix_sync(C + tileM * N + tileN, acc, N, wmma::mem_row_major);
}

int main() {
    int M = 4096, N = 4096, K = 4096;
    size_t bytesA = (size_t)M * K * sizeof(half);
    size_t bytesB = (size_t)K * N * sizeof(half);
    size_t bytesC = (size_t)M * N * sizeof(float);
    std::vector<half> hA(M*K), hB(K*N);
    for (int i=0;i<M*K;++i) hA[i]=__float2half((i%13-6)*0.01f);
    for (int i=0;i<K*N;++i) hB[i]=__float2half((i%17-8)*0.01f);
    half *dA,*dB; float *dC;
    cudaMalloc(&dA, bytesA); cudaMalloc(&dB, bytesB); cudaMalloc(&dC, bytesC);
    cudaMemcpy(dA,hA.data(),bytesA,cudaMemcpyHostToDevice);
    cudaMemcpy(dB,hB.data(),bytesB,cudaMemcpyHostToDevice);
    dim3 block(128,4);
    dim3 grid((M+WMMA_M*4-1)/(WMMA_M*4), (N+WMMA_N*4-1)/(WMMA_N*4));
    for(int i=0;i<10;++i) wmma_gemm_kernel<<<grid,block>>>(dA,dB,dC,M,N,K);
    cudaEvent_t s,e; cudaEventCreate(&s); cudaEventCreate(&e);
    cudaEventRecord(s);
    for(int i=0;i<50;++i) wmma_gemm_kernel<<<grid,block>>>(dA,dB,dC,M,N,K);
    cudaEventRecord(e); cudaEventSynchronize(e);
    float ms=0; cudaEventElapsedTime(&ms,s,e); ms/=50.0f;
    double tflops = 2.0*M*N*K/(ms*1e-3)/1e12;
    printf("WMMA GEMM M=%d N=%d K=%d median-ish ms=%.4f TFLOP/s=%.3f\n",M,N,K,ms,tflops);
    cudaFree(dA); cudaFree(dB); cudaFree(dC);
    return 0;
}
