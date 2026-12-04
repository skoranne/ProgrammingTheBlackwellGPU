// cupo_kernels.cu: Ewald-type energy, forces and virial for a periodic box, with
// the splitting functions taken either from the cuPotential LTO-IR math object
// (cupo_p1_* for Coulomb, cupo_p6_* for C6 dispersion) or from the classical
// Gaussian splitting in gauss_split.h (plain CUDA, erfc/exp).
// Compiled with nvcc -dc to LTO-IR and linked with the extracted cupo fatbin by
// nvJitLink (ltolink.cpp); the host (cupo_ewald.cpp) loads the cubin with the
// driver API.  The algorithm follows the exact path of NVIDIA's
// samples/ltoir-usage/usage.cu (Apache-2.0), moved from the host to the GPU.
#include <cupo/math/splitting.h>
#include "gauss_split.h"

#define D __device__ __forceinline__
#define SPLIT(NAME, TT, P, SFX)                                                    \
struct NAME {                                                                      \
    using T = TT;                                                                  \
    static D T sv(T a, T rc) { return cupo_p##P##_short_range_value_##SFX(a, rc); } \
    static D T sg(T a, T rc) { return cupo_p##P##_short_range_grad_##SFX(a, rc); }  \
    static D T lv(T a, T rc) { return cupo_p##P##_long_range_value_##SFX(a, rc); }  \
    static D T lg(T a, T rc) { return cupo_p##P##_long_range_grad_##SFX(a, rc); }   \
    static D T fk(T a, T rc) { return cupo_p##P##_fourier_kernel_value_##SFX(a, rc); } \
    static D T fg(T a, T rc) { return cupo_p##P##_fourier_kernel_grad_##SFX(a, rc); }  \
    static D T self(T rc)    { return cupo_p##P##_self_value_##SFX(rc); }           \
    static D T dc(T rc);                                                           \
};
SPLIT(Cupo1_f64, double, 1, f64)
SPLIT(Cupo1_f32, float,  1, f32)
SPLIT(Cupo6_f64, double, 6, f64)
SPLIT(Cupo6_f32, float,  6, f32)
D double Cupo1_f64::dc(double rc) { return cupo_p1_fourier_kernel_dc_f64(rc); }
D float  Cupo1_f32::dc(float rc)  { return cupo_p1_fourier_kernel_dc_f32(rc); }
D double Cupo6_f64::dc(double)    { return 0.0; }   // dispersion keeps the k=0 term
D float  Cupo6_f32::dc(float)     { return 0.0f; }

template <class TT> struct Gauss1 {
    using T = TT;
    static D T sv(T a, T rc) { return gauss_sr_value(a, rc); }
    static D T sg(T a, T rc) { return gauss_sr_grad(a, rc); }
    static D T lv(T a, T rc) { return gauss_lr_value(a, rc); }
    static D T lg(T a, T rc) { return gauss_lr_grad(a, rc); }
    static D T fk(T a, T rc) { return gauss_fk_value(a, rc); }
    static D T fg(T a, T rc) { return gauss_fk_grad(a, rc); }
    static D T self(T rc)    { return gauss_self(rc); }
    static D T dc(T rc)      { return gauss_dc(rc); }
};
using Gauss1_f64 = Gauss1<double>;
using Gauss1_f32 = Gauss1<float>;

template <class T> D void min_image(T& dx, T& dy, T& dz, T Lx, T Ly, T Lz)
{
    dx -= Lx * rint(dx / Lx);  dy -= Ly * rint(dy / Ly);  dz -= Lz * rint(dz / Lz);
}

// (1) Short-range pair sum over a cell list.  One thread per (cell-sorted) atom
// i visits the 27 neighbouring cells and accumulates its own force, half of each
// pair energy and half of each pair virial (both directions are visited, so no
// atomics).  pos = sorted x,y,z,w; results are written by original atom index.
// [sr-begin]
template <class S, class T = typename S::T>
D void sr_cell(const T* __restrict__ pos, const int* __restrict__ orig,
               const int* __restrict__ cell_of, const int* __restrict__ cell_start,
               int ncx, int ncy, int ncz,
               const int* __restrict__ excl_ptr, const int* __restrict__ excl_idx,
               T coef_scale, T Lx, T Ly, T Lz, T rc, int N,
               T* __restrict__ outF, T* __restrict__ outE, T* __restrict__ outW)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    const T xi = pos[4*i], yi = pos[4*i+1], zi = pos[4*i+2], wi = pos[4*i+3];
    const int oi = orig[i], c = cell_of[i];
    const int cx = c % ncx, cy = (c / ncx) % ncy, cz = c / (ncx * ncy);
    const int e0 = excl_ptr[oi], e1 = excl_ptr[oi + 1];
    const T rc2 = rc * rc;
    T e = 0, fx = 0, fy = 0, fz = 0, wxx = 0, wyy = 0, wzz = 0, wxy = 0, wxz = 0, wyz = 0;
    for (int dz = -1; dz <= 1; ++dz)
    for (int dy = -1; dy <= 1; ++dy)
    for (int dx = -1; dx <= 1; ++dx) {
        const int nc = ((cx + dx + ncx) % ncx)
                     + ncx * (((cy + dy + ncy) % ncy) + ncy * ((cz + dz + ncz) % ncz));
        for (int j = cell_start[nc]; j < cell_start[nc + 1]; ++j) {
            const T coef = coef_scale * wi * pos[4*j+3];
            if (j == i || coef == T(0)) continue;
            T rx = xi - pos[4*j], ry = yi - pos[4*j+1], rz = zi - pos[4*j+2];
            min_image(rx, ry, rz, Lx, Ly, Lz);
            const T r2 = rx*rx + ry*ry + rz*rz;
            if (r2 >= rc2) continue;
            const int oj = orig[j];
            bool excluded = false;
            for (int k = e0; k < e1; ++k) excluded |= (excl_idx[k] == oj);
            if (excluded) continue;
            const T v = S::sv(r2, rc), g = S::sg(r2, rc);   // cupo or Gaussian
            const T fr = -T(2) * coef * g;                   // force / r
            e += coef * v;
            fx += fr * rx;  fy += fr * ry;  fz += fr * rz;
            wxx += fr*rx*rx; wyy += fr*ry*ry; wzz += fr*rz*rz;
            wxy += fr*rx*ry; wxz += fr*rx*rz; wyz += fr*ry*rz;
        }
    }
    outE[oi] = T(0.5) * e;
    outF[3*oi] = fx;  outF[3*oi+1] = fy;  outF[3*oi+2] = fz;
    T* w = outW + 6*oi;
    w[0] = T(0.5)*wxx; w[1] = T(0.5)*wyy; w[2] = T(0.5)*wzz;
    w[3] = T(0.5)*wxy; w[4] = T(0.5)*wxz; w[5] = T(0.5)*wyz;
}
// [sr-end]

// k-vector number kidx of the (2M+1)^3 box of integer triples, in cycles/length.
template <class T> D void kvec(int kidx, int M, T iLx, T iLy, T iLz, T& kx, T& ky, T& kz, bool& dc)
{
    const int W = 2*M + 1;
    const int mx = kidx % W - M, my = (kidx / W) % W - M, mz = kidx / (W * W) - M;
    kx = mx * iLx;  ky = my * iLy;  kz = mz * iLz;  dc = (mx == 0 && my == 0 && mz == 0);
}

// (2a) Structure factor S(k) = sum_j w_j exp(2 pi i k.r_j): one block per k.
// kout[4k..] = C, D, K(k2), K'(k2).  pos is in original order (x,y,z,w).
template <class S, class T = typename S::T>
D void recip_sf(const T* __restrict__ pos, int N, int M, T iLx, T iLy, T iLz, T rc,
                int include_dc, T* __restrict__ kout)
{
    __shared__ T sc[256], sd[256];
    const int k = blockIdx.x;
    T kx, ky, kz; bool dc;
    kvec(k, M, iLx, iLy, iLz, kx, ky, kz, dc);
    T C = 0, Dd = 0;
    if (!dc || include_dc)
        for (int j = threadIdx.x; j < N; j += blockDim.x) {
            T s, c;
            const T arg = T(2*kPi) * (kx*pos[4*j] + ky*pos[4*j+1] + kz*pos[4*j+2]);
            sincos(arg, &s, &c);
            C += pos[4*j+3] * c;  Dd += pos[4*j+3] * s;
        }
    sc[threadIdx.x] = C;  sd[threadIdx.x] = Dd;
    __syncthreads();
    for (int h = blockDim.x / 2; h > 0; h >>= 1) {
        if (threadIdx.x < h) { sc[threadIdx.x] += sc[threadIdx.x + h]; sd[threadIdx.x] += sd[threadIdx.x + h]; }
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        const T k2 = kx*kx + ky*ky + kz*kz;
        const bool skip = dc && !include_dc;
        kout[4*k]   = skip ? T(0) : sc[0];
        kout[4*k+1] = skip ? T(0) : sd[0];
        kout[4*k+2] = skip ? T(0) : S::fk(k2, rc);
        kout[4*k+3] = skip ? T(0) : S::fg(k2, rc);
    }
}

// (2b) Reciprocal forces: one thread per atom, all k from shared-memory tiles.
template <class S, class T = typename S::T>
D void recip_force(const T* __restrict__ pos, int N, int M, int nk, T iLx, T iLy, T iLz,
                   T pref, const T* __restrict__ kout, T* __restrict__ outF)
{
    __shared__ T tile[4 * 256];
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const T x = i < N ? pos[4*i] : T(0), y = i < N ? pos[4*i+1] : T(0);
    const T z = i < N ? pos[4*i+2] : T(0), w = i < N ? pos[4*i+3] : T(0);
    T fx = 0, fy = 0, fz = 0;
    for (int k0 = 0; k0 < nk; k0 += 256) {
        __syncthreads();
        for (int t = threadIdx.x; t < 4 * 256; t += blockDim.x)
            tile[t] = (k0 * 4 + t < 4 * nk) ? kout[k0 * 4 + t] : T(0);
        __syncthreads();
        const int kend = min(256, nk - k0);
        for (int kk = 0; kk < kend; ++kk) {
            T kx, ky, kz; bool dc;
            kvec(k0 + kk, M, iLx, iLy, iLz, kx, ky, kz, dc);
            T s, c;
            sincos(T(2*kPi) * (kx*x + ky*y + kz*z), &s, &c);
            const T term = T(2*kPi) * pref * tile[4*kk+2] * w * (tile[4*kk] * s - tile[4*kk+1] * c);
            fx += term * kx;  fy += term * ky;  fz += term * kz;
        }
    }
    if (i < N) { outF[3*i] = fx; outF[3*i+1] = fy; outF[3*i+2] = fz; }
}

// (3) Long-range part of excluded pairs (added back with the opposite sign).
// out[10p..] = E, fr*dx, fr*dy, fr*dz, then the six virial terms -fr*d*d.
template <class S, class T = typename S::T>
D void excl_lr(const T* __restrict__ pos, const int* __restrict__ excl, int nexcl,
               T coef_scale, T Lx, T Ly, T Lz, T rc, T* __restrict__ out)
{
    const int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= nexcl) return;
    const int i = excl[2*p], j = excl[2*p+1];
    T dx = pos[4*i] - pos[4*j], dy = pos[4*i+1] - pos[4*j+1], dz = pos[4*i+2] - pos[4*j+2];
    min_image(dx, dy, dz, Lx, Ly, Lz);
    const T r2 = dx*dx + dy*dy + dz*dz;
    const T coef = coef_scale * pos[4*i+3] * pos[4*j+3];
    const T fr = -T(2) * coef * S::lg(r2, rc);
    T* o = out + 10*p;
    o[0] = coef * S::lv(r2, rc);
    o[1] = fr*dx; o[2] = fr*dy; o[3] = fr*dz;
    o[4] = -fr*dx*dx; o[5] = -fr*dy*dy; o[6] = -fr*dz*dz;
    o[7] = -fr*dx*dy; o[8] = -fr*dx*dz; o[9] = -fr*dy*dz;
}

template <class S, class T = typename S::T>
D void scalars(T rc, T* out) { out[0] = S::self(rc); out[1] = S::dc(rc); }

#define INST(S)                                                                         \
extern "C" __global__ void sr_##S(const S::T* pos, const int* orig, const int* cell_of,  \
    const int* cell_start, int ncx, int ncy, int ncz, const int* ep, const int* ei,      \
    S::T cs, S::T Lx, S::T Ly, S::T Lz, S::T rc, int N, S::T* F, S::T* E, S::T* W)       \
{ sr_cell<S>(pos, orig, cell_of, cell_start, ncx, ncy, ncz, ep, ei, cs, Lx, Ly, Lz, rc, N, F, E, W); } \
extern "C" __global__ void __launch_bounds__(256) sf_##S(const S::T* pos, int N, int M, \
    S::T a, S::T b, S::T c, S::T rc, int idc, S::T* kout)                                \
{ recip_sf<S>(pos, N, M, a, b, c, rc, idc, kout); }                                      \
extern "C" __global__ void __launch_bounds__(256) rf_##S(const S::T* pos, int N, int M, \
    int nk, S::T a, S::T b, S::T c, S::T pref, const S::T* kout, S::T* F)                \
{ recip_force<S>(pos, N, M, nk, a, b, c, pref, kout, F); }                               \
extern "C" __global__ void ex_##S(const S::T* pos, const int* excl, int n, S::T cs,     \
    S::T Lx, S::T Ly, S::T Lz, S::T rc, S::T* out)                                       \
{ excl_lr<S>(pos, excl, n, cs, Lx, Ly, Lz, rc, out); }                                   \
extern "C" __global__ void sc_##S(S::T rc, S::T* out) { scalars<S>(rc, out); }

INST(Cupo1_f64) INST(Cupo1_f32) INST(Cupo6_f64) INST(Cupo6_f32)
INST(Gauss1_f64) INST(Gauss1_f32)
