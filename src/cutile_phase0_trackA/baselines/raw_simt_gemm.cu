// Phase 0 baseline: raw SIMT GEMM (no tensor cores).
// Build: nvcc -O3 -std=c++17 -arch=sm_121 raw_simt_gemm.cu -o raw_simt_gemm
#include <cuda_runtime.h>
#include <cstdio>
#include <vector>

__global__ void simt_gemm_kernel(const float *A, const float *B, float *C, int M, int N, int K) {
    int row = blockIdx.y * blockDim.y + threadIdx.y;
    int col = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= M || col >= N) return;
    float acc = 0.0f;
    for (int k = 0; k < K; ++k) acc += A[row * K + k] * B[k * N + col];
    C[row * N + col] = acc;
}

int main() {
    int M=4096,N=4096,K=4096;
    std::vector<float> hA((size_t)M*K,1.0f), hB((size_t)K*N,1.0f);
    float *dA,*dB,*dC;
    cudaMalloc(&dA,sizeof(float)*M*K); cudaMalloc(&dB,sizeof(float)*K*N); cudaMalloc(&dC,sizeof(float)*M*N);
    cudaMemcpy(dA,hA.data(),sizeof(float)*M*K,cudaMemcpyHostToDevice);
    cudaMemcpy(dB,hB.data(),sizeof(float)*K*N,cudaMemcpyHostToDevice);
    dim3 block(16,16), grid((N+15)/16,(M+15)/16);
    for(int i=0;i<3;++i) simt_gemm_kernel<<<grid,block>>>(dA,dB,dC,M,N,K);
    cudaEvent_t s,e; cudaEventCreate(&s); cudaEventCreate(&e);
    cudaEventRecord(s);
    for(int i=0;i<3;++i) simt_gemm_kernel<<<grid,block>>>(dA,dB,dC,M,N,K);
    cudaEventRecord(e); cudaEventSynchronize(e);
    float ms=0; cudaEventElapsedTime(&ms,s,e); ms/=3.0f;
    double tflops = 2.0*M*N*K/(ms*1e-3)/1e12;
    printf("Raw SIMT GEMM M=%d N=%d K=%d ms=%.4f TFLOP/s=%.3f\n",M,N,K,ms,tflops);
    cudaFree(dA); cudaFree(dB); cudaFree(dC);
    return 0;
}
