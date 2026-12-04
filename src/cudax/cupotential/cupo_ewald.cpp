// cupo_ewald.cpp: host driver for the cuPotential LTO-IR experiment on the GB10.
//   cupo_ewald <std.cubin> <fast.cubin> <ref.bin> [rounds] [--scale]
// Loads the two linked cubins (standard and fast_math math objects) with the CUDA
// driver API, evaluates Coulomb (P1) and C6 dispersion (P6) energy, forces and
// virial of NVIDIA's water_10k reference system with
//   cupo  : cuPotential prolate splitting (LTO-IR), fp64 and fp32, std and fast_math
//   gauss : classical Gaussian (erfc) Ewald splitting in plain CUDA, fp64 and fp32
//   cpu   : the same Gaussian Ewald on the Arm CPU with OpenMP (fp64)
// and compares each with the reference in the blob.  --scale replicates the box
// r x r x r times (r = 1, 2, 3) and times the short-range pass alone.
// Reductions of the per-atom / per-k partial results are done on the host in fp64.
#include <cuda.h>
#include <omp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <string>
#include <vector>
#include "gauss_split.h"

#define CK(x) do { CUresult r_ = (x); if (r_ != CUDA_SUCCESS) { const char* s_ = nullptr; \
    cuGetErrorString(r_, &s_); fprintf(stderr, "%s:%d %s -> %s\n", __FILE__, __LINE__, #x, s_); \
    std::exit(1); } } while (0)

struct Ref {
    uint32_t n, nex;
    double box[3], rc, kc;
    std::vector<double> x, q, sigma, eps, Fc, Fd;
    std::vector<int32_t> excl;
    double Ec, Ed, Wc[6], Wd[6];
};

static Ref load(const char* path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) { fprintf(stderr, "cannot open %s\n", path); std::exit(1); }
    Ref r;
    auto rd = [&](void* p, size_t b) { in.read(reinterpret_cast<char*>(p), b); };
    rd(&r.n, 4); rd(&r.nex, 4); rd(r.box, 24); rd(&r.rc, 8); rd(&r.kc, 8);
    r.x.resize(3*r.n); r.q.resize(r.n); r.sigma.resize(r.n); r.eps.resize(r.n);
    r.excl.resize(2*r.nex); r.Fc.resize(3*r.n); r.Fd.resize(3*r.n);
    rd(r.x.data(), 24*r.n); rd(r.q.data(), 8*r.n); rd(r.sigma.data(), 8*r.n);
    rd(r.eps.data(), 8*r.n); rd(r.excl.data(), 8*r.nex);
    rd(&r.Ec, 8); rd(r.Fc.data(), 24*r.n); rd(&r.Ed, 8); rd(r.Fd.data(), 24*r.n);
    rd(r.Wc, 48); rd(r.Wd, 48);
    if (!in) { fprintf(stderr, "short read\n"); std::exit(1); }
    return r;
}

// A system ready for the kernels: positions wrapped into the box, a cell list
// (cells >= rc, counting sort), exclusions both as pair list and as CSR.
struct Sys {
    int n, M;
    double L[3], rc;
    int nc[3];
    std::vector<double> x, w;          // original order
    std::vector<int> orig, cell_of, cell_start, ex_ptr, ex_idx, excl;
};

static Sys make_sys(const Ref& r, const std::vector<double>& w, int rep)
{
    Sys s;
    s.rc = r.rc;
    const int N0 = r.n;
    s.n = N0 * rep * rep * rep;
    for (int d = 0; d < 3; ++d) s.L[d] = r.box[d] * rep;
    s.M = int(std::ceil(4.0 * std::max({s.L[0], s.L[1], s.L[2]}) / s.rc)) + 2;
    s.x.resize(3*s.n); s.w.resize(s.n);
    int a = 0;
    for (int iz = 0; iz < rep; ++iz) for (int iy = 0; iy < rep; ++iy) for (int ix = 0; ix < rep; ++ix) {
        const int sh[3] = {ix, iy, iz};
        for (int i = 0; i < N0; ++i, ++a) {
            for (int d = 0; d < 3; ++d) {
                double v = r.x[3*i+d] + sh[d] * r.box[d];
                v -= std::floor(v / s.L[d]) * s.L[d];
                s.x[3*a+d] = v;
            }
            s.w[a] = w[i];
        }
        const int base = a - N0;
        for (uint32_t k = 0; k < r.nex; ++k) {
            s.excl.push_back(base + r.excl[2*k]); s.excl.push_back(base + r.excl[2*k+1]);
        }
    }
    std::vector<std::vector<int>> nb(s.n);
    for (size_t k = 0; k < s.excl.size(); k += 2) {
        nb[s.excl[k]].push_back(s.excl[k+1]); nb[s.excl[k+1]].push_back(s.excl[k]);
    }
    s.ex_ptr.assign(s.n + 1, 0);
    for (int i = 0; i < s.n; ++i) s.ex_ptr[i+1] = s.ex_ptr[i] + int(nb[i].size());
    for (int i = 0; i < s.n; ++i) for (int j : nb[i]) s.ex_idx.push_back(j);
    for (int d = 0; d < 3; ++d) s.nc[d] = std::max(3, int(std::floor(s.L[d] / s.rc)));
    const int ncell = s.nc[0] * s.nc[1] * s.nc[2];
    std::vector<int> cell(s.n), count(ncell + 1, 0);
    for (int i = 0; i < s.n; ++i) {
        int c[3];
        for (int d = 0; d < 3; ++d) c[d] = std::min(s.nc[d] - 1, int(s.x[3*i+d] / s.L[d] * s.nc[d]));
        cell[i] = c[0] + s.nc[0] * (c[1] + s.nc[1] * c[2]);
        count[cell[i] + 1]++;
    }
    for (int c = 0; c < ncell; ++c) count[c+1] += count[c];
    s.cell_start = count;
    s.orig.resize(s.n); s.cell_of.resize(s.n);
    std::vector<int> fill(count.begin(), count.end() - 1);
    for (int i = 0; i < s.n; ++i) { const int p = fill[cell[i]]++; s.orig[p] = i; s.cell_of[p] = cell[i]; }
    return s;
}

struct Result {
    double Esr = 0, Erec = 0, Eself = 0, Eex = 0, Epl = 0, Etot = 0, W[6] = {0};
    std::vector<double> F;
    double t_sr = 0, t_sf = 0, t_rf = 0, t_ex = 0;   // ms
    long long npairs = 0;                            // CPU: ordered pairs inside rc
};

// ---------------------------------------------------------------- GPU path
struct Dev {
    CUdeviceptr p = 0; size_t b = 0;
    void alloc(size_t bytes) { if (bytes > b) { if (p) cuMemFree(p); CK(cuMemAlloc(&p, bytes)); b = bytes; } }
};

template <class T> static void up(Dev& d, const std::vector<T>& v)
{ d.alloc(v.size() * sizeof(T) + 16); CK(cuMemcpyHtoD(d.p, v.data(), v.size() * sizeof(T))); }
template <class T> static std::vector<T> down(const Dev& d, size_t n)
{ std::vector<T> v(n); CK(cuMemcpyDtoH(v.data(), d.p, n * sizeof(T))); return v; }

struct Kern { CUfunction sr, sf, rf, ex, sc; };
static Kern kern(CUmodule m, const std::string& s)
{
    Kern k;
    CK(cuModuleGetFunction(&k.sr, m, ("sr_" + s).c_str()));
    CK(cuModuleGetFunction(&k.sf, m, ("sf_" + s).c_str()));
    CK(cuModuleGetFunction(&k.rf, m, ("rf_" + s).c_str()));
    CK(cuModuleGetFunction(&k.ex, m, ("ex_" + s).c_str()));
    CK(cuModuleGetFunction(&k.sc, m, ("sc_" + s).c_str()));
    return k;
}

static Dev dpos, dposs, dorig, dcell, dstart, dep, dei, dexcl, dF, dE, dW, dk, dF2, dex, dsc;
static CUevent ev0, ev1;

static float launch(CUfunction f, int grid, int block, void** args)
{
    CK(cuEventRecord(ev0, 0));
    CK(cuLaunchKernel(f, grid, 1, 1, block, 1, 1, 0, 0, args, nullptr));
    CK(cuEventRecord(ev1, 0));
    CK(cuEventSynchronize(ev1));
    float ms = 0; CK(cuEventElapsedTime(&ms, ev0, ev1));
    return ms;
}

// Run one full evaluation (or only the short-range pass) on the GPU.
template <class T>
static Result run_gpu(const Kern& k, const Sys& s, double coef_scale, double pref,
                      bool include_dc, double self_pref, bool plasma, bool sr_only)
{
    const int N = s.n;
    std::vector<T> pos(4*N), poss(4*N);
    for (int i = 0; i < N; ++i) {
        for (int d = 0; d < 3; ++d) pos[4*i+d] = T(s.x[3*i+d]);
        pos[4*i+3] = T(s.w[i]);
    }
    for (int p = 0; p < N; ++p) for (int d = 0; d < 4; ++d) poss[4*p+d] = pos[4*s.orig[p]+d];
    up(dpos, pos); up(dposs, poss); up(dorig, s.orig); up(dcell, s.cell_of);
    up(dstart, s.cell_start); up(dep, s.ex_ptr); up(dei, s.ex_idx); up(dexcl, s.excl);
    dF.alloc(3*N*sizeof(T)); dE.alloc(N*sizeof(T)); dW.alloc(6*N*sizeof(T));
    T cs = T(coef_scale), Lx = T(s.L[0]), Ly = T(s.L[1]), Lz = T(s.L[2]), rc = T(s.rc);
    int n = N, ncx = s.nc[0], ncy = s.nc[1], ncz = s.nc[2];
    Result R;
    {
        void* a[] = {&dposs.p, &dorig.p, &dcell.p, &dstart.p, &ncx, &ncy, &ncz, &dep.p, &dei.p,
                     &cs, &Lx, &Ly, &Lz, &rc, &n, &dF.p, &dE.p, &dW.p};
        R.t_sr = launch(k.sr, (N + 127) / 128, 128, a);
    }
    auto F = down<T>(dF, 3*N); auto E = down<T>(dE, N); auto W = down<T>(dW, 6*N);
    R.F.assign(3*N, 0.0);
    for (int i = 0; i < N; ++i) {
        R.Esr += E[i];
        for (int d = 0; d < 3; ++d) R.F[3*i+d] += F[3*i+d];
        for (int c = 0; c < 6; ++c) R.W[c] += W[6*i+c];
    }
    if (sr_only) return R;
    // reciprocal space
    const int M = s.M, nk = (2*M+1) * (2*M+1) * (2*M+1);
    dk.alloc(4*size_t(nk)*sizeof(T)); dF2.alloc(3*N*sizeof(T));
    T iLx = T(1/s.L[0]), iLy = T(1/s.L[1]), iLz = T(1/s.L[2]);
    const double V = s.L[0]*s.L[1]*s.L[2];
    T tpref = T(pref / V);
    int idc = include_dc, m = M, nkk = nk;
    { void* a[] = {&dpos.p, &n, &m, &iLx, &iLy, &iLz, &rc, &idc, &dk.p};
      R.t_sf = launch(k.sf, nk, 256, a); }
    { void* a[] = {&dpos.p, &n, &m, &nkk, &iLx, &iLy, &iLz, &tpref, &dk.p, &dF2.p};
      R.t_rf = launch(k.rf, (N + 255) / 256, 256, a); }
    auto kv = down<T>(dk, 4*size_t(nk)); auto F2 = down<T>(dF2, 3*N);
    const int Wd = 2*M+1;
    for (int kk = 0; kk < nk; ++kk) {
        const double kx = (kk % Wd - M) / s.L[0], ky = ((kk / Wd) % Wd - M) / s.L[1],
                     kz = (kk / (Wd*Wd) - M) / s.L[2];
        const double S2 = double(kv[4*kk])*kv[4*kk] + double(kv[4*kk+1])*kv[4*kk+1];
        const double ek = 0.5 * pref / V * kv[4*kk+2] * S2, wc = pref / V * kv[4*kk+3] * S2;
        R.Erec += ek;
        R.W[0] += ek + wc*kx*kx; R.W[1] += ek + wc*ky*ky; R.W[2] += ek + wc*kz*kz;
        R.W[3] += wc*kx*ky; R.W[4] += wc*kx*kz; R.W[5] += wc*ky*kz;
    }
    for (int i = 0; i < 3*N; ++i) R.F[i] += F2[i];
    // excluded long-range part
    const int nex = int(s.excl.size() / 2);
    dex.alloc(10*size_t(nex)*sizeof(T));
    { void* a[] = {&dpos.p, &dexcl.p, (void*)&nex, &cs, &Lx, &Ly, &Lz, &rc, &dex.p};
      R.t_ex = launch(k.ex, (nex + 127) / 128, 128, a); }
    auto ex = down<T>(dex, 10*size_t(nex));
    for (int p = 0; p < nex; ++p) {
        const int i = s.excl[2*p], j = s.excl[2*p+1];
        R.Eex += ex[10*p];
        for (int d = 0; d < 3; ++d) { R.F[3*i+d] -= ex[10*p+1+d]; R.F[3*j+d] += ex[10*p+1+d]; }
        for (int c = 0; c < 6; ++c) R.W[c] += ex[10*p+4+c];
    }
    // self and net-charge terms
    dsc.alloc(2*sizeof(T));
    { void* a[] = {&rc, &dsc.p}; launch(k.sc, 1, 1, a); }
    auto sc = down<T>(dsc, 2);
    double w2 = 0, wsum = 0;
    for (int i = 0; i < N; ++i) { w2 += s.w[i]*s.w[i]; wsum += s.w[i]; }
    R.Eself = self_pref * sc[0] * w2;
    R.Epl = plasma ? coef_scale * 0.5 * sc[1] * wsum * wsum / V : 0.0;
    R.Etot = R.Esr + R.Erec + R.Eself - R.Eex + R.Epl;
    return R;
}

// ---------------------------------------------------------------- CPU path
// The same algorithm with the Gaussian splitting, fp64, OpenMP over atoms / k.
static Result run_cpu(const Sys& s, double kc, bool sr_only)
{
    const int N = s.n;
    const double rc = s.rc, rc2 = rc*rc, L[3] = {s.L[0], s.L[1], s.L[2]};
    Result R;
    R.F.assign(3*N, 0.0);
    std::vector<double> xs(3*N), ws(N);
    for (int p = 0; p < N; ++p) { for (int d = 0; d < 3; ++d) xs[3*p+d] = s.x[3*s.orig[p]+d]; ws[p] = s.w[s.orig[p]]; }
    auto t0 = std::chrono::steady_clock::now();
    double Esr = 0, W0 = 0, W1 = 0, W2 = 0, W3 = 0, W4 = 0, W5 = 0;
    long long np = 0;
    #pragma omp parallel for schedule(dynamic, 64) reduction(+:Esr,W0,W1,W2,W3,W4,W5,np)
    for (int i = 0; i < N; ++i) {
        const int oi = s.orig[i], c = s.cell_of[i];
        const int cx = c % s.nc[0], cy = (c / s.nc[0]) % s.nc[1], cz = c / (s.nc[0]*s.nc[1]);
        double fx = 0, fy = 0, fz = 0;
        for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            const int nc = ((cx+dx+s.nc[0]) % s.nc[0]) + s.nc[0] * (((cy+dy+s.nc[1]) % s.nc[1])
                         + s.nc[1] * ((cz+dz+s.nc[2]) % s.nc[2]));
            for (int j = s.cell_start[nc]; j < s.cell_start[nc+1]; ++j) {
                const double coef = kc * ws[i] * ws[j];
                if (j == i || coef == 0.0) continue;
                double r[3];
                for (int d = 0; d < 3; ++d) { r[d] = xs[3*i+d] - xs[3*j+d]; r[d] -= L[d] * std::rint(r[d] / L[d]); }
                const double r2 = r[0]*r[0] + r[1]*r[1] + r[2]*r[2];
                if (r2 >= rc2) continue;
                bool ex = false;
                for (int k = s.ex_ptr[oi]; k < s.ex_ptr[oi+1]; ++k) ex |= s.ex_idx[k] == s.orig[j];
                if (ex) continue;
                ++np;
                const double fr = -2.0 * coef * gauss_sr_grad(r2, rc);
                Esr += 0.5 * coef * gauss_sr_value(r2, rc);
                fx += fr*r[0]; fy += fr*r[1]; fz += fr*r[2];
                W0 += 0.5*fr*r[0]*r[0]; W1 += 0.5*fr*r[1]*r[1]; W2 += 0.5*fr*r[2]*r[2];
                W3 += 0.5*fr*r[0]*r[1]; W4 += 0.5*fr*r[0]*r[2]; W5 += 0.5*fr*r[1]*r[2];
            }
        }
        R.F[3*oi] = fx; R.F[3*oi+1] = fy; R.F[3*oi+2] = fz;
    }
    R.npairs = np;
    R.Esr = Esr; R.W[0] = W0; R.W[1] = W1; R.W[2] = W2; R.W[3] = W3; R.W[4] = W4; R.W[5] = W5;
    auto t1 = std::chrono::steady_clock::now();
    R.t_sr = std::chrono::duration<double, std::milli>(t1 - t0).count();
    if (sr_only) return R;
    const int M = s.M, Wd = 2*M+1, nk = Wd*Wd*Wd;
    const double V = L[0]*L[1]*L[2], pref = kc / V, tp = 2*kPi;
    std::vector<double> C(nk), Dv(nk), K(nk), Kg(nk);
    double Erec = 0, V0 = 0, V1 = 0, V2 = 0, V3 = 0, V4 = 0, V5 = 0;
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:Erec,V0,V1,V2,V3,V4,V5)
    for (int kk = 0; kk < nk; ++kk) {
        const int mx = kk % Wd - M, my = (kk / Wd) % Wd - M, mz = kk / (Wd*Wd) - M;
        C[kk] = Dv[kk] = K[kk] = 0;
        if (mx == 0 && my == 0 && mz == 0) continue;
        const double kx = mx / L[0], ky = my / L[1], kz = mz / L[2], k2 = kx*kx + ky*ky + kz*kz;
        double c = 0, d = 0;
        for (int j = 0; j < N; ++j) {
            const double a = tp * (kx*s.x[3*j] + ky*s.x[3*j+1] + kz*s.x[3*j+2]);
            c += s.w[j] * std::cos(a); d += s.w[j] * std::sin(a);
        }
        C[kk] = c; Dv[kk] = d; K[kk] = gauss_fk_value(k2, rc);
        const double S2 = c*c + d*d, ek = 0.5 * pref * K[kk] * S2, wc = pref * gauss_fk_grad(k2, rc) * S2;
        Erec += ek;
        V0 += ek + wc*kx*kx; V1 += ek + wc*ky*ky; V2 += ek + wc*kz*kz;
        V3 += wc*kx*ky; V4 += wc*kx*kz; V5 += wc*ky*kz;
    }
    auto t2 = std::chrono::steady_clock::now();
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < N; ++j) {
        double fx = 0, fy = 0, fz = 0;
        for (int kk = 0; kk < nk; ++kk) {
            if (K[kk] == 0.0) continue;
            const double kx = (kk % Wd - M) / L[0], ky = ((kk / Wd) % Wd - M) / L[1], kz = (kk / (Wd*Wd) - M) / L[2];
            const double a = tp * (kx*s.x[3*j] + ky*s.x[3*j+1] + kz*s.x[3*j+2]);
            const double t = tp * pref * K[kk] * s.w[j] * (C[kk] * std::sin(a) - Dv[kk] * std::cos(a));
            fx += t*kx; fy += t*ky; fz += t*kz;
        }
        R.F[3*j] += fx; R.F[3*j+1] += fy; R.F[3*j+2] += fz;
    }
    auto t3 = std::chrono::steady_clock::now();
    R.t_sf = std::chrono::duration<double, std::milli>(t2 - t1).count();
    R.t_rf = std::chrono::duration<double, std::milli>(t3 - t2).count();
    R.Erec = Erec; R.W[0] += V0; R.W[1] += V1; R.W[2] += V2; R.W[3] += V3; R.W[4] += V4; R.W[5] += V5;
    for (size_t p = 0; p < s.excl.size() / 2; ++p) {
        const int i = s.excl[2*p], j = s.excl[2*p+1];
        double r[3];
        for (int d = 0; d < 3; ++d) { r[d] = s.x[3*i+d] - s.x[3*j+d]; r[d] -= L[d] * std::rint(r[d] / L[d]); }
        const double r2 = r[0]*r[0] + r[1]*r[1] + r[2]*r[2], coef = kc * s.w[i] * s.w[j];
        const double fr = -2.0 * coef * gauss_lr_grad(r2, rc);
        R.Eex += coef * gauss_lr_value(r2, rc);
        for (int d = 0; d < 3; ++d) { R.F[3*i+d] -= fr*r[d]; R.F[3*j+d] += fr*r[d]; }
        R.W[0] -= fr*r[0]*r[0]; R.W[1] -= fr*r[1]*r[1]; R.W[2] -= fr*r[2]*r[2];
        R.W[3] -= fr*r[0]*r[1]; R.W[4] -= fr*r[0]*r[2]; R.W[5] -= fr*r[1]*r[2];
    }
    double w2 = 0;
    for (int i = 0; i < N; ++i) w2 += s.w[i]*s.w[i];
    R.Eself = kc * gauss_self(rc) * w2;
    R.Etot = R.Esr + R.Erec + R.Eself - R.Eex;
    return R;
}

// ---------------------------------------------------------------- reporting
static double rel_force(const std::vector<double>& F, const std::vector<double>& Fr)
{
    double a = 0, b = 0;
    for (size_t i = 0; i < Fr.size(); ++i) { a += (F[i]-Fr[i])*(F[i]-Fr[i]); b += Fr[i]*Fr[i]; }
    return std::sqrt(a / b);
}
static double rel_vir(const double* W, const double* Wr)
{
    const double g[6] = {1, 1, 1, 2, 2, 2};
    double a = 0, b = 0;
    for (int c = 0; c < 6; ++c) { a += g[c]*(W[c]-Wr[c])*(W[c]-Wr[c]); b += g[c]*Wr[c]*Wr[c]; }
    return std::sqrt(a / b);
}
static void stats(const std::vector<double>& v, double& mn, double& med)
{
    std::vector<double> s = v; std::sort(s.begin(), s.end());
    mn = s.front(); med = s[s.size() / 2];
}

struct Variant {
    std::string name;     // e.g. cupo1_f64_std
    int kind;             // 0 GPU fp64, 1 GPU fp32, 2 CPU
    Kern k;
    int P;                // 1 Coulomb, 6 dispersion
};

int main(int argc, char** argv)
{
    if (argc < 4) { fprintf(stderr, "usage: cupo_ewald std.cubin fast.cubin ref.bin [rounds] [--scale]\n"); return 2; }
    const int rounds = argc > 4 && argv[4][0] != '-' ? atoi(argv[4]) : 7;
    bool scale = false;
    for (int a = 4; a < argc; ++a) if (!strcmp(argv[a], "--scale")) scale = true;
    Ref ref = load(argv[3]);
    std::vector<double> sqrtB(ref.n);
    for (uint32_t i = 0; i < ref.n; ++i)
        sqrtB[i] = 2.0 * std::sqrt(std::max(ref.eps[i], 0.0)) * std::pow(ref.sigma[i], 3);
    printf("system: N=%u box=%.4f nm rc=%.3f nm exclusions=%u  OpenMP threads=%d\n",
           ref.n, ref.box[0], ref.rc, ref.nex, omp_get_max_threads());

    CK(cuInit(0));
    CUdevice dev; CK(cuDeviceGet(&dev, 0));
    CUcontext ctx; CK(cuDevicePrimaryCtxRetain(&ctx, dev)); CK(cuCtxSetCurrent(ctx));
    char devname[128]; CK(cuDeviceGetName(devname, 128, dev));
    int drv = 0; CK(cuDriverGetVersion(&drv));
    printf("device: %s, driver API %d\n", devname, drv);
    CK(cuEventCreate(&ev0, CU_EVENT_DEFAULT)); CK(cuEventCreate(&ev1, CU_EVENT_DEFAULT));
    CUmodule mod[2];
    for (int v = 0; v < 2; ++v) {
        std::ifstream f(argv[1+v], std::ios::binary);
        std::vector<char> img((std::istreambuf_iterator<char>(f)), {});
        CK(cuModuleLoadData(&mod[v], img.data()));
    }
    const char* vname[2] = {"std", "fast"};

    std::vector<Variant> vars;
    for (int P : {1, 6}) for (int v = 0; v < 2; ++v) for (int prec : {64, 32})
        vars.push_back({"cupo" + std::to_string(P) + "_f" + std::to_string(prec) + "_" + vname[v],
                        prec == 64 ? 0 : 1,
                        kern(mod[v], "Cupo" + std::to_string(P) + "_f" + std::to_string(prec)), P});
    for (int v = 0; v < 2; ++v) for (int prec : {64, 32})
        vars.push_back({std::string("gauss1_f") + std::to_string(prec) + "_" + vname[v], prec == 64 ? 0 : 1,
                        kern(mod[v], "Gauss1_f" + std::to_string(prec)), 1});
    vars.push_back({"cpu_gauss1_f64", 2, {}, 1});

    auto run = [&](const Variant& v, const Sys& s, bool sr_only) {
        if (v.kind == 2) return run_cpu(s, ref.kc, sr_only);
        const bool c = v.P == 1;
        const double cs = c ? ref.kc : -1.0;
        return v.kind == 0 ? run_gpu<double>(v.k, s, cs, cs, !c, c ? ref.kc : 1.0, c, sr_only)
                           : run_gpu<float >(v.k, s, cs, cs, !c, c ? ref.kc : 1.0, c, sr_only);
    };

    if (!scale) {
        Sys sC = make_sys(ref, ref.q, 1), sD = make_sys(ref, sqrtB, 1);
        printf("cells %dx%dx%d, k-vectors (2M+1)^3 with M=%d\n", sC.nc[0], sC.nc[1], sC.nc[2], sC.M);
        std::map<std::string, std::vector<double>> tsr, tsf, trf, tex, ttot;
        std::map<std::string, Result> last;
        for (int r = 0; r < rounds; ++r)
            for (const auto& v : vars) {
                if (v.kind == 2 && r >= std::min(rounds, 5)) continue;
                Result R = run(v, v.P == 1 ? sC : sD, false);
                tsr[v.name].push_back(R.t_sr); tsf[v.name].push_back(R.t_sf);
                trf[v.name].push_back(R.t_rf); tex[v.name].push_back(R.t_ex);
                ttot[v.name].push_back(R.t_sr + R.t_sf + R.t_rf + R.t_ex);
                last[v.name] = R;
            }
        printf("\nCSV,variant,P,E_short,E_recip,E_self,E_excl,E_total,E_ref,relE,relF,relW,"
               "sr_min_ms,sr_med_ms,sf_min_ms,rf_min_ms,ex_min_ms,tot_min_ms,tot_med_ms,rounds\n");
        printf("ordered pairs inside rc, excluded pairs removed (CPU count): %lld\n", last["cpu_gauss1_f64"].npairs);
        for (const auto& v : vars) {
            const Result& R = last[v.name];
            const double Er = v.P == 1 ? ref.Ec : ref.Ed;
            const auto& Fr = v.P == 1 ? ref.Fc : ref.Fd;
            const double* Wr = v.P == 1 ? ref.Wc : ref.Wd;
            double a, b, c, d, e, f, g, h, i2, j2;
            stats(tsr[v.name], a, b); stats(tsf[v.name], c, d); stats(trf[v.name], e, f);
            stats(tex[v.name], g, h); stats(ttot[v.name], i2, j2);
            printf("CSV,%s,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.3e,%.3e,%.3e,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%zu\n",
                   v.name.c_str(), v.P, R.Esr, R.Erec, R.Eself, R.Eex, R.Etot, Er,
                   std::fabs(R.Etot - Er) / std::fabs(Er), rel_force(R.F, Fr), rel_vir(R.W, Wr),
                   a, b, c, e, g, i2, j2, tsr[v.name].size());
        }
    } else {
        printf("\nSCALE,variant,rep,N,cells,E_short,E_short_per_rep3,sr_min_ms,sr_med_ms,rounds,cpu_pairs_in_rc\n");
        for (int rep : {1, 2, 3}) {
            Sys s = make_sys(ref, ref.q, rep);
            std::map<std::string, std::vector<double>> t;
            std::map<std::string, double> E;
            std::map<std::string, long long> np;
            for (int r = 0; r < rounds; ++r)
                for (const auto& v : vars) {
                    if (v.P != 1 || v.name.find("_fast") != std::string::npos) continue;
                    Result R = run(v, s, true);
                    t[v.name].push_back(R.t_sr); E[v.name] = R.Esr; np[v.name] = R.npairs;
                }
            for (auto& kv : t) {
                double mn, md; stats(kv.second, mn, md);
                printf("SCALE,%s,%d,%d,%d,%.6f,%.6f,%.4f,%.4f,%zu,%lld\n", kv.first.c_str(), rep, s.n,
                       s.nc[0]*s.nc[1]*s.nc[2], E[kv.first], E[kv.first] / (rep*rep*rep), mn, md, kv.second.size(), np[kv.first]);
            }
            fflush(stdout);
        }
    }
    return 0;
}
