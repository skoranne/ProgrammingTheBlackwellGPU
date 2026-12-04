// poisson_gpu.cu: one 3D Poisson problem (poisson.h), three GPU solvers
//   cudss : cuDSS 0.8 sparse Cholesky (analysis, factorization, solve)
//   cg    : conjugate gradients on the cuSPARSE generic SpMV + cuBLAS (no preconditioner)
//   amgx  : AmgX PCG with an algebraic multigrid preconditioner (JSON config file)
// usage: poisson_gpu <cudss|cg|amgx> <g> <rounds> [amgx.json]
// Each round repeats the whole solve from the CSR arrays already on the device; the
// last line "SUMMARY" holds the minimum and median times over the rounds.
#include "poisson.h"
#include <cstring>
#include <string>
#include <cuda_runtime.h>
#include <cusparse.h>
#include <cublas_v2.h>
#include <cudss.h>
#include <amgx_c.h>

#define CK(x) do { int e_ = (int)(x); if (e_) { printf("ERROR %s -> %d (line %d)\n", #x, e_, __LINE__); exit(1); } } while (0)

static double tsync() { cudaDeviceSynchronize(); return now_s(); }

int main(int argc, char **argv) {
  if (argc < 4) { printf("usage: %s cudss|cg|amgx g rounds [cfg]\n", argv[0]); return 1; }
  std::string solver = argv[1]; int g = atoi(argv[2]), rounds = atoi(argv[3]);
  Csr A = poisson3d(g); std::vector<double> xt, b, x(A.n);
  make_rhs(A, xt, b);
  int n = A.n; long nnz = A.nnz();
  printf("problem g=%d n=%d nnz=%ld solver=%s\n", g, n, nnz, solver.c_str());
  int *drp, *dci; double *dv, *db, *dx;
  CK(cudaMalloc(&drp, (n + 1) * 4)); CK(cudaMalloc(&dci, nnz * 4)); CK(cudaMalloc(&dv, nnz * 8));
  CK(cudaMalloc(&db, n * 8)); CK(cudaMalloc(&dx, n * 8));
  cudaMemcpy(drp, A.rp.data(), (n + 1) * 4, cudaMemcpyHostToDevice);
  cudaMemcpy(dci, A.ci.data(), nnz * 4, cudaMemcpyHostToDevice);
  cudaMemcpy(dv, A.v.data(), nnz * 8, cudaMemcpyHostToDevice);
  cudaMemcpy(db, b.data(), n * 8, cudaMemcpyHostToDevice);
  std::vector<double> t_setup, t_fact, t_solve, t_total; int iters = 0; double relres = 0, relerr = 0;

  if (solver == "cudss") {
    // -- cuDSS: handle, config, data, matrix wrappers; three phases ------------------
    cudssHandle_t h; CK(cudssCreate(&h));
    for (int r = 0; r < rounds; r++) {
      cudssConfig_t cf; CK(cudssConfigCreate(&cf));
      cudssData_t d; CK(cudssDataCreate(h, &d));
      cudssMatrix_t mA, mX, mB;
      CK(cudssMatrixCreateCsr(&mA, n, n, nnz, drp, nullptr, dci, dv, CUDSS_R_32I, CUDSS_R_32I,
                              CUDSS_R_64F, CUDSS_MTYPE_SPD, CUDSS_MVIEW_FULL, CUDSS_BASE_ZERO));
      CK(cudssMatrixCreateDn(&mB, n, 1, n, db, CUDSS_R_64F, CUDSS_LAYOUT_COL_MAJOR));
      CK(cudssMatrixCreateDn(&mX, n, 1, n, dx, CUDSS_R_64F, CUDSS_LAYOUT_COL_MAJOR));
      double t0 = tsync();
      CK(cudssExecute(h, CUDSS_PHASE_ANALYSIS, cf, d, mA, mX, mB));       double t1 = tsync();
      CK(cudssExecute(h, CUDSS_PHASE_FACTORIZATION, cf, d, mA, mX, mB));  double t2 = tsync();
      CK(cudssExecute(h, CUDSS_PHASE_SOLVE, cf, d, mA, mX, mB));          double t3 = tsync();
      // -- end of the solve -----------------------------------------------------------
      int64_t lunnz = 0, mem[16] = {0}; double flops = 0; size_t sz;
      CK(cudssDataGet(h, d, CUDSS_DATA_LU_NNZ, &lunnz, sizeof(lunnz), &sz));
      CK(cudssDataGet(h, d, CUDSS_DATA_MEMORY_ESTIMATES, mem, sizeof(mem), &sz));
      int fs = cudssDataGet(h, d, CUDSS_DATA_FLOPS, &flops, sizeof(flops), &sz);
      cudaMemcpy(x.data(), dx, n * 8, cudaMemcpyDeviceToHost);
      check(A, x, b, xt, relres, relerr);
      printf("round %d analysis %.4f fact %.4f solve %.4f s  LU_nnz %ld  mem_dev_perm %.1f MB mem_dev_peak %.1f MB"
             " mem_host_perm %.1f MB mem_host_peak %.1f MB flops %s%.3e relres %.2e relerr %.2e\n",
             r, t1 - t0, t2 - t1, t3 - t2, (long)lunnz, mem[0] / 1e6, mem[1] / 1e6, mem[2] / 1e6, mem[3] / 1e6,
             fs ? "(n/a)" : "", flops, relres, relerr);
      t_setup.push_back(t1 - t0); t_fact.push_back(t2 - t1); t_solve.push_back(t3 - t2); t_total.push_back(t3 - t0);
      cudssMatrixDestroy(mA); cudssMatrixDestroy(mB); cudssMatrixDestroy(mX);
      cudssDataDestroy(h, d); cudssConfigDestroy(cf);
    }
    cudssDestroy(h);
  } else if (solver == "cg") {
    // -- CG on cuSPARSE SpMV (CSR) and cuBLAS level-1 -------------------------------
    cusparseHandle_t sp; CK(cusparseCreate(&sp)); cublasHandle_t bl; CK(cublasCreate(&bl));
    double *dr, *dp, *dq; CK(cudaMalloc(&dr, n * 8)); CK(cudaMalloc(&dp, n * 8)); CK(cudaMalloc(&dq, n * 8));
    cusparseSpMatDescr_t mA; cusparseDnVecDescr_t vP, vQ;
    CK(cusparseCreateCsr(&mA, n, n, nnz, drp, dci, dv, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I,
                         CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
    CK(cusparseCreateDnVec(&vP, n, dp, CUDA_R_64F)); CK(cusparseCreateDnVec(&vQ, n, dq, CUDA_R_64F));
    double one = 1, zero = 0; size_t bufsz; void *buf;
    CK(cusparseSpMV_bufferSize(sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, mA, vP, &zero, vQ,
                               CUDA_R_64F, CUSPARSE_SPMV_ALG_DEFAULT, &bufsz));
    CK(cudaMalloc(&buf, bufsz + 8));
    CK(cusparseSpMV_preprocess(sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, mA, vP, &zero, vQ,
                               CUDA_R_64F, CUSPARSE_SPMV_ALG_DEFAULT, buf));
    const double tol = 1e-8; const int maxit = 20000;
    for (int r = 0; r < rounds; r++) {
      double t0 = tsync();
      cudaMemset(dx, 0, n * 8);                        // x = 0, r = p = b
      cudaMemcpy(dr, db, n * 8, cudaMemcpyDeviceToDevice); cudaMemcpy(dp, db, n * 8, cudaMemcpyDeviceToDevice);
      double rho, bnorm2; CK(cublasDdot(bl, n, dr, 1, dr, 1, &rho)); bnorm2 = rho;
      int k = 0;
      while (k < maxit && rho > tol * tol * bnorm2) {
        CK(cusparseSpMV(sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, mA, vP, &zero, vQ,
                        CUDA_R_64F, CUSPARSE_SPMV_ALG_DEFAULT, buf));                     // q = A p
        double pq; CK(cublasDdot(bl, n, dp, 1, dq, 1, &pq));
        double alpha = rho / pq, malpha = -alpha;
        CK(cublasDaxpy(bl, n, &alpha, dp, 1, dx, 1));                                      // x += a p
        CK(cublasDaxpy(bl, n, &malpha, dq, 1, dr, 1));                                     // r -= a q
        double rho1; CK(cublasDdot(bl, n, dr, 1, dr, 1, &rho1));
        double beta = rho1 / rho; rho = rho1;
        CK(cublasDscal(bl, n, &beta, dp, 1)); CK(cublasDaxpy(bl, n, &one, dr, 1, dp, 1));  // p = r + b p
        k++;
      }
      double t1 = tsync(); iters = k;
      cudaMemcpy(x.data(), dx, n * 8, cudaMemcpyDeviceToHost); check(A, x, b, xt, relres, relerr);
      printf("round %d solve %.4f s iters %d relres %.2e relerr %.2e  device_bytes %ld\n", r, t1 - t0, k,
             relres, relerr, (long)(nnz * 12 + (n + 1) * 4 + 5L * n * 8 + bufsz));
      t_setup.push_back(0); t_fact.push_back(0); t_solve.push_back(t1 - t0); t_total.push_back(t1 - t0);
    }
  } else if (solver == "amgx") {
    // -- AmgX: resources, config, matrix/vector objects, solver setup + solve --------
    const char *cfgfile = argc > 4 ? argv[4] : "amgx_pcg_classical.json";
    CK(AMGX_initialize());
    AMGX_config_handle cfg; CK(AMGX_config_create_from_file(&cfg, cfgfile));
    AMGX_resources_handle rsrc; CK(AMGX_resources_create_simple(&rsrc, cfg));
    AMGX_Mode mode = AMGX_mode_dDDI;                     // device, double matrix/vectors, int indices
    for (int r = 0; r < rounds; r++) {
      AMGX_matrix_handle mA; AMGX_vector_handle vb, vx; AMGX_solver_handle s;
      CK(AMGX_matrix_create(&mA, rsrc, mode)); CK(AMGX_vector_create(&vb, rsrc, mode));
      CK(AMGX_vector_create(&vx, rsrc, mode)); CK(AMGX_solver_create(&s, rsrc, mode, cfg));
      double t0 = tsync();
      CK(AMGX_matrix_upload_all(mA, n, nnz, 1, 1, drp, dci, dv, nullptr));   // device pointers
      CK(AMGX_vector_upload(vb, n, 1, db)); CK(AMGX_vector_set_zero(vx, n, 1));
      double t1 = tsync();
      CK(AMGX_solver_setup(s, mA));                                          // AMG hierarchy
      double t2 = tsync();
      CK(AMGX_solver_solve(s, vb, vx));                                      // PCG iterations
      double t3 = tsync();
      AMGX_SOLVE_STATUS st; AMGX_solver_get_status(s, &st); AMGX_solver_get_iterations_number(s, &iters);
      CK(AMGX_vector_download(vx, x.data()));
      check(A, x, b, xt, relres, relerr);
      printf("round %d upload %.4f setup %.4f solve %.4f s iters %d status %d relres %.2e relerr %.2e\n",
             r, t1 - t0, t2 - t1, t3 - t2, iters, (int)st, relres, relerr);
      t_setup.push_back(t1 - t0); t_fact.push_back(t2 - t1); t_solve.push_back(t3 - t2); t_total.push_back(t3 - t0);
      AMGX_solver_destroy(s); AMGX_vector_destroy(vx); AMGX_vector_destroy(vb); AMGX_matrix_destroy(mA);
    }
    AMGX_resources_destroy(rsrc); AMGX_config_destroy(cfg); AMGX_finalize();
  }
  if (solver == "amgx") solver += std::string("_") + (argc > 4 ? argv[4] : "amgx_pcg_classical.json");
  printf("SUMMARY solver=%s g=%d n=%d nnz=%ld rounds=%d setup_min %.4f fact_min %.4f solve_min %.4f total_min %.4f"
         " total_med %.4f iters %d relres %.2e relerr %.2e\n", solver.c_str(), g, n, nnz, rounds, vmin(t_setup),
         vmin(t_fact), vmin(t_solve), vmin(t_total), vmed(t_total), iters, relres, relerr);
  return 0;
}
