// gauss_split.h: the classical Ewald (Gaussian) splitting of 1/r, written in the
// same conventions as cupo/math/splitting.h so that one set of kernels can use
// either splitting:  value(r2, rc), grad = d value / d(r2), Fourier kernel K(k2)
// with k in cycles per length, self and k=0 coefficients.  beta = kBetaRc / rc.
// Plain CUDA/C++: compiles for the GPU (nvcc) and for the Arm CPU (g++ -fopenmp).
#pragma once
#include <cmath>
#ifdef __CUDACC__
#define HD __host__ __device__ __forceinline__
#else
#define HD inline
#endif

constexpr double kBetaRc = 3.5;              // erfc(3.5) = 7.4e-7 at the cutoff
constexpr double kTwoOverSqrtPi = 1.1283791670955126;
constexpr double kPi = 3.14159265358979323846;

template <class T> HD T g_beta(T rc) { return T(kBetaRc) / rc; }

template <class T> HD T gauss_sr_value(T r2, T rc)        // erfc(b r)/r
{
    const T r = std::sqrt(r2);
    return std::erfc(g_beta(rc) * r) / r;
}
template <class T> HD T gauss_sr_grad(T r2, T rc)         // d/d(r2) of the above
{
    const T b = g_beta(rc), r = std::sqrt(r2), br = b * r;
    return -(std::erfc(br) / r + T(kTwoOverSqrtPi) * b * std::exp(-br * br)) / (T(2) * r2);
}
template <class T> HD T gauss_lr_value(T r2, T rc)        // erf(b r)/r
{
    const T r = std::sqrt(r2);
    return std::erf(g_beta(rc) * r) / r;
}
template <class T> HD T gauss_lr_grad(T r2, T rc)
{
    const T b = g_beta(rc), r = std::sqrt(r2), br = b * r;
    return (T(kTwoOverSqrtPi) * b * std::exp(-br * br) - std::erf(br) / r) / (T(2) * r2);
}
template <class T> HD T gauss_fk_value(T k2, T rc)        // exp(-pi^2 k2/b^2)/(pi k2)
{
    if (k2 == T(0)) return T(0);
    const T b = g_beta(rc);
    return std::exp(-T(kPi * kPi) * k2 / (b * b)) / (T(kPi) * k2);
}
template <class T> HD T gauss_fk_grad(T k2, T rc)
{
    if (k2 == T(0)) return T(0);
    const T b = g_beta(rc);
    return gauss_fk_value(k2, rc) * (-T(kPi * kPi) / (b * b) - T(1) / k2);
}
template <class T> HD T gauss_self(T rc) { return -g_beta(rc) * T(1.0 / 1.7724538509055159); }
template <class T> HD T gauss_dc(T rc)   { const T b = g_beta(rc); return -T(kPi) / (b * b); }
