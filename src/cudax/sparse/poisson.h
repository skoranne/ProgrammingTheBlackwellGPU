// poisson.h: the 7-point Laplacian of the unit cube on an n x n x n interior grid
// (Dirichlet boundary), stored as a zero-based CSR matrix with 32-bit indices, and the
// helpers shared by the GPU and CPU solvers of Section cudax:sec:sparse.
#pragma once
#include <vector>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <chrono>

struct Csr {
  int n = 0;                     // number of rows (= grid points)
  std::vector<int> rp, ci;       // row pointers, column indices
  std::vector<double> v;         // values
  long nnz() const { return (long)ci.size(); }
};

// A = 7-point stencil: 6 on the diagonal, -1 for each of the (up to) six neighbours.
static Csr poisson3d(int g) {
  Csr A; A.n = g * g * g; A.rp.resize(A.n + 1);
  A.ci.reserve(7L * A.n); A.v.reserve(7L * A.n);
  auto id = [g](int i, int j, int k) { return (k * g + j) * g + i; };
  for (int k = 0; k < g; k++) for (int j = 0; j < g; j++) for (int i = 0; i < g; i++) {
    int r = id(i, j, k); A.rp[r] = (int)A.ci.size();
    auto put = [&](int c, double a) { A.ci.push_back(c); A.v.push_back(a); };
    if (k > 0) put(id(i, j, k - 1), -1);
    if (j > 0) put(id(i, j - 1, k), -1);
    if (i > 0) put(id(i - 1, j, k), -1);
    put(r, 6);
    if (i < g - 1) put(id(i + 1, j, k), -1);
    if (j < g - 1) put(id(i, j + 1, k), -1);
    if (k < g - 1) put(id(i, j, k + 1), -1);
  }
  A.rp[A.n] = (int)A.ci.size();
  return A;
}

// A known solution (smooth plus a little high frequency) and b = A x_true.
static void make_rhs(const Csr &A, std::vector<double> &xt, std::vector<double> &b) {
  xt.resize(A.n); b.assign(A.n, 0.0);
  for (int r = 0; r < A.n; r++) xt[r] = std::sin(0.001 * r) + 0.1 * ((r * 2654435761u) % 1000) / 1000.0;
  for (int r = 0; r < A.n; r++) { double s = 0; for (int p = A.rp[r]; p < A.rp[r + 1]; p++) s += A.v[p] * xt[A.ci[p]]; b[r] = s; }
}

// relative residual ||b - A x|| / ||b|| and relative error ||x - xt|| / ||xt|| (double, on the host)
static void check(const Csr &A, const std::vector<double> &x, const std::vector<double> &b,
                  const std::vector<double> &xt, double &relres, double &relerr) {
  double rr = 0, bb = 0, ee = 0, tt = 0;
  for (int r = 0; r < A.n; r++) {
    double s = 0; for (int p = A.rp[r]; p < A.rp[r + 1]; p++) s += A.v[p] * x[A.ci[p]];
    rr += (b[r] - s) * (b[r] - s); bb += b[r] * b[r];
    ee += (x[r] - xt[r]) * (x[r] - xt[r]); tt += xt[r] * xt[r];
  }
  relres = std::sqrt(rr / bb); relerr = std::sqrt(ee / tt);
}

static double now_s() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
static double vmin(std::vector<double> v) { return *std::min_element(v.begin(), v.end()); }
static double vmed(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; }
