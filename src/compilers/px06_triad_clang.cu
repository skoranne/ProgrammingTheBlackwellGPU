// px06_triad_clang.cu : the triad kernel of src/bench/triad.cpp without the
// CUDA headers, so that a clang that has no CUDA installation (and no NVPTX
// back end) can still emit LLVM IR for the nvptx64 target:
//   clang -x cuda -nocudainc -nocudalib --target=nvptx64-nvidia-cuda \
//         -fcuda-is-device -O1 -S -emit-llvm px06_triad_clang.cu
// (clang -cc1 option -fcuda-is-device selects the device side of the
// compilation.)  The special registers are reached by declaring the NVVM
// intrinsics under their LLVM names.
typedef unsigned long size_t;
#define SREG(f, name) \
  extern "C" __attribute__((device)) int f() __asm__("llvm.nvvm.read.ptx.sreg." name)
SREG(block_idx_x, "ctaid.x");
SREG(block_dim_x, "ntid.x");
SREG(thread_idx_x, "tid.x");

__attribute__((global)) void triad_k(double *a, const double *b,
                                     const double *c, double s, size_t n) {
  size_t i = (size_t)(unsigned)block_idx_x() * (unsigned)block_dim_x()
           + (unsigned)thread_idx_x();
  if (i < n) a[i] = b[i] + s * c[i];
}
