// cccl_cpu.cpp : CPU baselines on the Arm cores of the GB10 for the CCCL experiments.
// C++17 parallel algorithms of GCC 13 (libstdc++ PSTL on top of oneTBB 2021.11):
//   std::reduce, std::inclusive_scan, std::sort, with std::execution::par (or seq),
// a segmented reduction and a row softmax with std::for_each(par) over segments / rows.
//   cccl_cpu big lgmin lgmax rounds   |   cccl_cpu seg rounds   |   cccl_cpu fused rounds
#include <execution>
#include <numeric>
#include <tbb/global_control.h>
#include <tbb/info.h>

#include "cccl_common.h"

static int ROUNDS = 5;

template <class F> static double timed(F &&f) {
  double t0 = now_s();
  f();
  return now_s() - t0;
}
static void result(const char *op, const char *impl, int lg, size_t n, const std::vector<double> &t,
                   double rate_num, const char *unit, int ok, const char *extra = "") {
  double mn, md;
  minmed(t, mn, md);
  printf("RESULT op=%s impl=%s lg=%d n=%zu min_ms=%.4f med_ms=%.4f rate=%.3f unit=%s ok=%d %s\n", op, impl,
         lg, n, mn * 1e3, md * 1e3, rate_num / mn, unit, ok, extra);
  fflush(stdout);
}

template <class Pol> static void big(int lg, Pol pol, const char *impl) {
  size_t n = (size_t)1 << lg;
  {  // reduce
    std::vector<float> h(n);
    double ref = 0;
    for (size_t i = 0; i < n; i++) h[i] = (float)((mix64(i) >> 40) * (1.0 / 16777216.0)), ref += h[i];
    std::vector<double> t;
    float v = 0;
    for (int r = 0; r < ROUNDS; r++) t.push_back(timed([&] { v = std::reduce(pol, h.begin(), h.end(), 0.0f); }));
    char ex[64];
    snprintf(ex, sizeof ex, "relerr=%.2e", std::fabs(v - ref) / ref);
    result("reduce_f32", impl, lg, n, t, n * 4e-9, "GB/s", std::fabs(v - ref) / ref < 1e-5, ex);
  }
  {  // inclusive scan
    std::vector<uint32_t> h(n), o(n), ref(n);
    uint32_t a = 0;
    for (size_t i = 0; i < n; i++) h[i] = (uint32_t)(mix64(i) & 0xff), a += h[i], ref[i] = a;
    std::vector<double> t;
    for (int r = 0; r < ROUNDS; r++) t.push_back(timed([&] { std::inclusive_scan(pol, h.begin(), h.end(), o.begin()); }));
    result("scan_u32", impl, lg, n, t, n * 8e-9, "GB/s", o == ref);
  }
  auto sortk = [&](auto key, const char *op) {
    using K = decltype(key);
    std::vector<K> h(n), w(n);
    for (size_t i = 0; i < n; i++) h[i] = (K)mix64(i ^ 0x5555);
    auto f = fingerprint(h.data(), n);
    std::vector<double> t;
    for (int r = 0; r < ROUNDS; r++) {
      w = h;
      t.push_back(timed([&] { std::sort(pol, w.begin(), w.end()); }));
    }
    result(op, impl, lg, n, t, n * 1e-6, "Mkeys/s", std::is_sorted(w.begin(), w.end()) && fingerprint(w.data(), n) == f);
  };
  sortk(uint32_t{}, "sort_u32");
  sortk(uint64_t{}, "sort_u64");
  {  // key-value pairs: sort (key, index) pairs, stable by construction (index breaks ties)
    std::vector<std::pair<uint32_t, uint32_t>> h(n), w(n);
    for (size_t i = 0; i < n; i++) h[i] = {(uint32_t)mix64(i ^ 0x7777), (uint32_t)i};
    std::vector<double> t;
    for (int r = 0; r < ROUNDS; r++) {
      w = h;
      t.push_back(timed([&] { std::sort(pol, w.begin(), w.end()); }));
    }
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) ok = h[w[i].second].first == w[i].first && (i == 0 || w[i - 1] < w[i]);
    result("sort_pairs_u32", impl, lg, n, t, n * 1e-6, "Mkeys/s", ok);
  }
}

static std::vector<int> make_offsets(const char *dist, size_t n) {  // same generator as cccl_bench.cu
  std::vector<int> off{0};
  size_t pos = 0, i = 0;
  auto u = [&](uint64_t salt) { return (mix64(i * 7919 + salt) >> 11) * (1.0 / 9007199254740992.0); };
  if (!strcmp(dist, "onebig")) pos = n / 2, off.push_back((int)pos);
  while (pos < n) {
    size_t len;
    if (!strcmp(dist, "uniform")) len = 1024;
    else if (!strcmp(dist, "loguniform")) len = (size_t)std::exp(u(1) * std::log(1048576.0));
    else len = 1 + (size_t)(u(2) * 16);
    i++;
    pos = std::min(n, pos + std::max<size_t>(len, 1));
    off.push_back((int)pos);
  }
  return off;
}

static void seg(const char *dist) {
  const int lg = 26;
  size_t n = (size_t)1 << lg;
  auto off = make_offsets(dist, n);
  int ns = (int)off.size() - 1;
  std::vector<float> h(n), out(ns);
  for (size_t i = 0; i < n; i++) h[i] = (float)((mix64(i + 5) >> 40) * (1.0 / 16777216.0));
  std::vector<int> ids(ns);
  std::iota(ids.begin(), ids.end(), 0);
  std::vector<double> t1, t2;
  for (int r = 0; r < ROUNDS; r++) {
    // (a) parallel over segments, each segment summed sequentially
    t1.push_back(timed([&] {
      std::for_each(std::execution::par, ids.begin(), ids.end(), [&](int s) {
        out[s] = std::reduce(std::execution::unseq, h.begin() + off[s], h.begin() + off[s + 1], 0.0f);
      });
    }));
    // (b) the same, but segments longer than 2^18 are themselves reduced in parallel
    t2.push_back(timed([&] {
      std::for_each(std::execution::par, ids.begin(), ids.end(), [&](int s) {
        if (off[s + 1] - off[s] > (1 << 18))
          out[s] = std::reduce(std::execution::par, h.begin() + off[s], h.begin() + off[s + 1], 0.0f);
        else
          out[s] = std::reduce(std::execution::unseq, h.begin() + off[s], h.begin() + off[s + 1], 0.0f);
      });
    }));
  }
  bool ok = true;
  for (int s = 0; s < ns; s++) {
    double a = 0;
    for (int i = off[s]; i < off[s + 1]; i++) a += h[i];
    if (std::fabs(out[s] - a) > 1e-4 * a + 1e-3) ok = false;
  }
  char ex[96];
  snprintf(ex, sizeof ex, "dist=%s segments=%d", dist, ns);
  result("segreduce", "cpu_par_segments", lg, n, t1, n * 4e-9, "GB/s", ok, ex);
  result("segreduce", "cpu_par_nested", lg, n, t2, n * 4e-9, "GB/s", ok, ex);
}

static void softmax(int cols) {
  const int lg = 26;
  size_t n = (size_t)1 << lg;
  int rows = (int)(n / cols);
  std::vector<float> h(n), y(n);
  for (size_t i = 0; i < n; i++) h[i] = (float)(((mix64(i + 3) >> 40) * (1.0 / 16777216.0)) * 8.0 - 4.0);
  std::vector<int> ids(rows);
  std::iota(ids.begin(), ids.end(), 0);
  std::vector<double> t;
  for (int r = 0; r < ROUNDS; r++)
    t.push_back(timed([&] {
      std::for_each(std::execution::par, ids.begin(), ids.end(), [&](int r) {
        const float *x = &h[(size_t)r * cols];
        float *o = &y[(size_t)r * cols];
        float m = *std::max_element(x, x + cols), s = 0;
        for (int c = 0; c < cols; c++) s += (o[c] = std::exp(x[c] - m));
        float inv = 1.f / s;
        for (int c = 0; c < cols; c++) o[c] *= inv;
      });
    }));
  double maxerr = 0;
  for (int r = 0; r < rows; r++) {
    double m = -1e30, s = 0;
    for (int c = 0; c < cols; c++) m = std::max(m, (double)h[(size_t)r * cols + c]);
    for (int c = 0; c < cols; c++) s += std::exp(h[(size_t)r * cols + c] - m);
    for (int c = 0; c < cols; c++) {
      double ref = std::exp(h[(size_t)r * cols + c] - m) / s;
      maxerr = std::max(maxerr, std::fabs(y[(size_t)r * cols + c] - ref) / ref);
    }
  }
  char ex[96];
  snprintf(ex, sizeof ex, "cols=%d rows=%d maxrelerr=%.2e", cols, rows, maxerr);
  result("softmax", "cpu_par_rows", lg, n, t, n * 8e-9, "GB/s", maxerr < 1e-5, ex);
}

int main(int argc, char **argv) {
  std::string mode = argc > 1 ? argv[1] : "big";
  printf("# cpu: oneTBB default concurrency %d\n", tbb::info::default_concurrency());
  if (mode == "big") {
    int lo = atoi(argv[2]), hi = atoi(argv[3]);
    ROUNDS = atoi(argv[4]);
    for (int lg = lo; lg <= hi; lg += 2) {
      big(lg, std::execution::par, "cpu_par");
      if (lg <= 24) big(lg, std::execution::seq, "cpu_seq");
    }
  } else if (mode == "seg") {
    ROUNDS = atoi(argv[2]);
    for (const char *d : {"uniform", "loguniform", "onebig"}) seg(d);
  } else if (mode == "fused") {
    ROUNDS = atoi(argv[2]);
    softmax(1024);
    softmax(4096);
  }
}
