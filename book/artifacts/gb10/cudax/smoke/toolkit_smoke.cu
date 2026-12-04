// One small call per CUDA Toolkit math/media library (CUDA 13 in /usr/local/cuda).
// Build: nvcc -arch=sm_121 toolkit_smoke.cu -lcublas -lcublasLt -lcufft -lcurand -lcusolver -lcusparse -lnppc -lnpps -lnvjpeg -lnvrtc -lnvJitLink -lcufile -o toolkit_smoke
#include <cstdio>
#include <vector>
#include <cmath>
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cublasLt.h>
#include <cufft.h>
#include <curand.h>
#include <cusolverDn.h>
#include <cusparse.h>
#include <npp.h>
#include <nvjpeg.h>
#include <nvrtc.h>
#include <nvJitLink.h>
#include <cufile.h>
#define R(name, ok, fmt, ...) printf("%-10s %s " fmt "\n", name, (ok) ? "PASS" : "FAIL", __VA_ARGS__)
int main() {
  const int n = 1024;
  int rt, drv; cudaRuntimeGetVersion(&rt); cudaDriverGetVersion(&drv);
  printf("cudart %d driver %d\n", rt, drv);
  // cuBLAS: dot of ones = n
  { cublasHandle_t h; cublasCreate(&h); int v; cublasGetVersion(h, &v);
    float *x; cudaMalloc(&x, n*4); std::vector<float> o(n, 1.f); cudaMemcpy(x, o.data(), n*4, cudaMemcpyHostToDevice);
    float r = 0; cublasSdot(h, n, x, 1, x, 1, &r); R("cuBLAS", r == n, "v%d sdot=%g", v, r); cudaFree(x); cublasDestroy(h); }
  { R("cuBLASLt", cublasLtGetVersion() > 0, "v%zu", cublasLtGetVersion()); }
  // cuFFT: FFT of delta -> all ones
  { cufftComplex *d; cudaMalloc(&d, n*8); std::vector<cufftComplex> h(n, {0,0}); h[0].x = 1; cudaMemcpy(d, h.data(), n*8, cudaMemcpyHostToDevice);
    cufftHandle p; cufftPlan1d(&p, n, CUFFT_C2C, 1); cufftExecC2C(p, d, d, CUFFT_FORWARD); cudaMemcpy(h.data(), d, n*8, cudaMemcpyDeviceToHost);
    int v; cufftGetVersion(&v); R("cuFFT", fabsf(h[n/3].x - 1) < 1e-5f, "v%d X[n/3]=%g", v, h[n/3].x); cufftDestroy(p); cudaFree(d); }
  // cuRAND: mean of uniforms
  { curandGenerator_t g; curandCreateGenerator(&g, CURAND_RNG_PSEUDO_PHILOX4_32_10); curandSetPseudoRandomGeneratorSeed(g, 1);
    float *d; cudaMalloc(&d, n*4); curandGenerateUniform(g, d, n); std::vector<float> h(n); cudaMemcpy(h.data(), d, n*4, cudaMemcpyDeviceToHost);
    double s = 0; for (float v : h) s += v; int v; curandGetVersion(&v); R("cuRAND", fabs(s/n - 0.5) < 0.05, "v%d mean=%.4f", v, s/n); curandDestroyGenerator(g); cudaFree(d); }
  // cuSOLVER: Cholesky of 32x32 diag(4) -> diag(2)
  { const int m = 32; cusolverDnHandle_t h; cusolverDnCreate(&h); std::vector<double> A(m*m, 0); for (int i = 0; i < m; i++) A[i*m+i] = 4;
    double *d; cudaMalloc(&d, m*m*8); cudaMemcpy(d, A.data(), m*m*8, cudaMemcpyHostToDevice); int lw; cusolverDnDpotrf_bufferSize(h, CUBLAS_FILL_MODE_LOWER, m, d, m, &lw);
    double *w; int *info; cudaMalloc(&w, lw*8); cudaMalloc(&info, 4); cusolverDnDpotrf(h, CUBLAS_FILL_MODE_LOWER, m, d, m, w, lw, info);
    cudaMemcpy(A.data(), d, m*m*8, cudaMemcpyDeviceToHost); int v; cusolverGetVersion(&v); R("cuSOLVER", A[5*m+5] == 2.0, "v%d L55=%g", v, A[5*m+5]); cusolverDnDestroy(h); }
  // cuSPARSE: SpMV with identity CSR
  { int *rp, *ci; float *val, *x, *y; cudaMalloc(&rp, (n+1)*4); cudaMalloc(&ci, n*4); cudaMalloc(&val, n*4); cudaMalloc(&x, n*4); cudaMalloc(&y, n*4);
    std::vector<int> r(n+1), c(n); std::vector<float> one(n, 1.f), xs(n); for (int i = 0; i <= n; i++) r[i] = i; for (int i = 0; i < n; i++) { c[i] = i; xs[i] = i; }
    cudaMemcpy(rp, r.data(), (n+1)*4, cudaMemcpyHostToDevice); cudaMemcpy(ci, c.data(), n*4, cudaMemcpyHostToDevice); cudaMemcpy(val, one.data(), n*4, cudaMemcpyHostToDevice); cudaMemcpy(x, xs.data(), n*4, cudaMemcpyHostToDevice);
    cusparseHandle_t h; cusparseCreate(&h); cusparseSpMatDescr_t A; cusparseDnVecDescr_t X, Y;
    cusparseCreateCsr(&A, n, n, n, rp, ci, val, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_32F);
    cusparseCreateDnVec(&X, n, x, CUDA_R_32F); cusparseCreateDnVec(&Y, n, y, CUDA_R_32F); float a = 1, b = 0; size_t bs; void *buf;
    cusparseSpMV_bufferSize(h, CUSPARSE_OPERATION_NON_TRANSPOSE, &a, A, X, &b, Y, CUDA_R_32F, CUSPARSE_SPMV_ALG_DEFAULT, &bs); cudaMalloc(&buf, bs + 1);
    cusparseSpMV(h, CUSPARSE_OPERATION_NON_TRANSPOSE, &a, A, X, &b, Y, CUDA_R_32F, CUSPARSE_SPMV_ALG_DEFAULT, buf);
    cudaMemcpy(xs.data(), y, n*4, cudaMemcpyDeviceToHost); int v; cusparseGetVersion(h, &v); R("cuSPARSE", xs[777] == 777.f, "v%d y[777]=%g", v, xs[777]); cusparseDestroy(h); }
  // NPP signals: sum of ones
  { NppStreamContext c = {}; cudaDeviceProp pr; cudaGetDeviceProperties(&pr, 0); c.hStream = 0; c.nCudaDeviceId = 0;
    c.nMultiProcessorCount = pr.multiProcessorCount; c.nMaxThreadsPerMultiProcessor = pr.maxThreadsPerMultiProcessor;
    c.nMaxThreadsPerBlock = pr.maxThreadsPerBlock; c.nSharedMemPerBlock = pr.sharedMemPerBlock; c.nCudaDevAttrComputeCapabilityMajor = pr.major; c.nCudaDevAttrComputeCapabilityMinor = pr.minor;
    Npp32f *d = nppsMalloc_32f(n); nppsSet_32f_Ctx(1.f, d, n, c); size_t bs; nppsSumGetBufferSize_32f_Ctx(n, &bs, c); Npp8u *buf; cudaMalloc(&buf, bs); Npp32f *s; cudaMalloc(&s, 4);
    nppsSum_32f_Ctx(d, n, s, buf, c); float hs; cudaMemcpy(&hs, s, 4, cudaMemcpyDeviceToHost); const NppLibraryVersion *v = nppGetLibVersion();
    R("NPP", hs == n, "v%d.%d.%d sum=%g", v->major, v->minor, v->build, hs); nppsFree(d); }
  // nvJPEG: create handle (no image decoded here; nvImageCodec test decodes)
  { nvjpegHandle_t h; nvjpegStatus_t s = nvjpegCreateSimple(&h); int ma, mi; nvjpegGetProperty(MAJOR_VERSION, &ma); nvjpegGetProperty(MINOR_VERSION, &mi);
    R("nvJPEG", s == NVJPEG_STATUS_SUCCESS, "v%d.%d handle created", ma, mi); nvjpegDestroy(h); }
  // NVRTC + nvJitLink: compile a kernel at run time to LTO-IR, link to cubin, launch-free check
  { const char *src = "extern \"C\" __global__ void k(float *a){ a[threadIdx.x] *= 2; }"; nvrtcProgram p; nvrtcCreateProgram(&p, src, "k.cu", 0, 0, 0);
    const char *opts[] = {"-arch=sm_121", "-dlto"}; nvrtcResult rc = nvrtcCompileProgram(p, 2, opts); size_t ls = 0; nvrtcGetLTOIRSize(p, &ls);
    std::vector<char> ltoir(ls); nvrtcGetLTOIR(p, ltoir.data()); int ma, mi; nvrtcVersion(&ma, &mi); R("NVRTC", rc == NVRTC_SUCCESS && ls > 0, "v%d.%d LTO-IR %zu B", ma, mi, ls);
    nvJitLinkHandle l; const char *lo[] = {"-arch=sm_121", "-lto"}; nvJitLinkCreate(&l, 2, lo); nvJitLinkAddData(l, NVJITLINK_INPUT_LTOIR, ltoir.data(), ls, "k");
    nvJitLinkResult lr = nvJitLinkComplete(l); size_t cs = 0; nvJitLinkGetLinkedCubinSize(l, &cs); unsigned jm, jn; nvJitLinkVersion(&jm, &jn);
    R("nvJitLink", lr == NVJITLINK_SUCCESS && cs > 0, "v%u.%u cubin %zu B", jm, jn, cs); }
  // cuFile (GPUDirect Storage): driver open; compat mode is fine without GDS kernel module
  { CUfileError_t e = cuFileDriverOpen(); int v = 0; cuFileGetVersion(&v); R("cuFile", e.err == CU_FILE_SUCCESS, "v%d driver open err=%d", v, (int)e.err); cuFileDriverClose(); }
  return 0;
}
