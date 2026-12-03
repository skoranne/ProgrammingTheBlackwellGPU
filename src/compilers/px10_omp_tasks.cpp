// px10_omp_tasks.cpp : host threads and device work together (Chapter "OpenMP
// and OpenACC").  K independent midpoint sums of 2^26 points each.
// nvc++ -O3 -mp=gpu -Minfo=mp px10_omp_tasks.cpp -o px10_omp_tasks
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <omp.h>

static const long n = 1L << 26;
static const double h = 1.0 / (double)n;
static const int K = 16;

static double gpu_sum(int q) {  // one target region; q shifts the points
  double s = 0, off = 0.5 + 1e-3 * q;
#pragma omp target teams distribute parallel for num_teams(4800) reduction(+ : s)
  for (long i = 0; i < n; i++) {
    double x = ((double)i + off) * h;
    s += 4.0 / (1.0 + x * x);
  }
  return s * h;
}

static double cpu_sum(int threads) {  // the same sum on host threads
  double s = 0;
#pragma omp parallel for num_threads(threads) reduction(+ : s)
  for (long i = 0; i < n; i++) {
    double x = ((double)i + 0.5) * h;
    s += 4.0 / (1.0 + x * x);
  }
  return s * h;
}

int main() {
  double r[K], chk = 0;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  gpu_sum(0);  // start the device
  omp_set_max_active_levels(2);

  // (1) K regions one after the other from one host thread
  double best = 1e300;
  for (int rep = 0; rep < 5; rep++) {
    double t = omp_get_wtime();
    for (int q = 0; q < K; q++) r[q] = gpu_sum(q);
    t = omp_get_wtime() - t;
    if (t < best) best = t;
  }
  for (int q = 0; q < K; q++) chk += r[q];
  printf("RESULT kernel=tasks variant=serial seconds=%.6f check=%.12f\n", best, chk);

  // (2) K host threads, one region each
  for (int T : {2, 4, 8, 16}) {
    best = 1e300;
    for (int rep = 0; rep < 5; rep++) {
      double t = omp_get_wtime();
#pragma omp parallel for num_threads(T) schedule(static, 1)
      for (int q = 0; q < K; q++) r[q] = gpu_sum(q);
      t = omp_get_wtime() - t;
      if (t < best) best = t;
    }
    chk = 0;
    for (int q = 0; q < K; q++) chk += r[q];
    printf("RESULT kernel=tasks variant=host_threads_%d seconds=%.6f check=%.12f\n", T, best, chk);
  }

  // (3) K deferred target tasks from one thread, joined by taskwait
  best = 1e300;
  double tsubmit = 0;
  for (int rep = 0; rep < 5; rep++) {
    double t = omp_get_wtime(), ts;
#pragma omp parallel num_threads(4)
#pragma omp single
    {
      for (int q = 0; q < K; q++) {
#pragma omp target nowait map(tofrom : r[q : 1]) firstprivate(q)
        {
          double s = 0, off = 0.5 + 1e-3 * q;
#pragma omp teams distribute parallel for num_teams(4800) reduction(+ : s)
          for (long i = 0; i < n; i++) {
            double x = ((double)i + off) * h;
            s += 4.0 / (1.0 + x * x);
          }
          r[q] = s * h;
        }
      }
      ts = omp_get_wtime() - t;
#pragma omp taskwait
    }
    t = omp_get_wtime() - t;
    if (t < best) { best = t; tsubmit = ts; }
    chk = 0;
    for (int q = 0; q < K; q++) chk += r[q];
  }
  printf("RESULT kernel=tasks variant=nowait seconds=%.6f submit=%.6f check=%.12f\n", best, tsubmit, chk);

  // (4) the device and the host cores at the same time
  for (int T : {0, 10, 19, 20}) {
    double tg = 0, tc = 0, bw = 1e300, bg = 0, bc = 0;
    for (int rep = 0; rep < 5; rep++) {
      double t = omp_get_wtime();
#pragma omp parallel sections num_threads(2)
      {
#pragma omp section
        {
          double t0 = omp_get_wtime();
          for (int q = 0; q < K; q++) r[q] = gpu_sum(q);
          tg = omp_get_wtime() - t0;
        }
#pragma omp section
        {
          double t0 = omp_get_wtime();
          if (T > 0) for (int q = 0; q < 4; q++) cpu_sum(T);
          tc = omp_get_wtime() - t0;
        }
      }
      t = omp_get_wtime() - t;
      if (t < bw) { bw = t; bg = tg; bc = tc; }
    }
    printf("RESULT kernel=tasks variant=gpu_plus_%d_host_threads seconds=%.6f gpu=%.6f cpu=%.6f\n", T, bw, bg, bc);
  }
  // the host loop alone
  for (int T : {10, 19, 20}) {
    best = 1e300;
    for (int rep = 0; rep < 5; rep++) {
      double t = omp_get_wtime();
      for (int q = 0; q < 4; q++) cpu_sum(T);
      t = omp_get_wtime() - t;
      if (t < best) best = t;
    }
    printf("RESULT kernel=tasks variant=host_alone_%d seconds=%.6f\n", T, best);
  }
  return 0;
}
