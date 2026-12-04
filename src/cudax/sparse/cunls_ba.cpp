// cunls_ba.cpp: cuNLS sparse bundle adjustment at growing size (after the cuNLS example
// examples/sparse_bundle_adjustment, Apache-2.0, NVIDIA): P cameras (SE(3)) and N points,
// every camera sees every point, the first two cameras fixed; Levenberg-Marquardt with
// four ways to solve the normal equations.
// usage: cunls_ba <P> <N> <rounds> <schur|chol|cudss|pcg> [dump.bin]
#include <cuda_runtime.h>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include "cunls/common/cuda_stream.h"
#include "cunls/common/helper.h"
#include "cunls/common/types.h"
#include "cunls/factor/reprojection_factor_batch.h"
#include "cunls/minimizer/levenberg_marquardt_minimizer.h"
#include "cunls/minimizer/problem.h"
#include "cunls/state/se3_state_batch.h"
#include "cunls/state/vector_state_batch.h"
#include "utils/datasets.h"
#include "utils/validation.h"
using cunls::dvector; using cunls::SE3Transform; using cunls::Vector;

int main(int argc, char **argv) {
  const size_t P = atoi(argv[1]), N = atoi(argv[2]); const int rounds = atoi(argv[3]);
  const std::string how = argv[4];
  const examples::BundleAdjustmentScene scene = examples::MakeBundleAdjustmentScene(P, N);
  if (argc > 5) {                       // the scene for the SciPy baseline: P, N, poses, points, observations
    FILE *f = fopen(argv[5], "wb"); uint64_t h[2] = {P, N}; fwrite(h, 8, 2, f);
    fwrite(scene.gt_poses.data(), sizeof(SE3Transform), P, f); fwrite(scene.initial_poses.data(), sizeof(SE3Transform), P, f);
    fwrite(scene.gt_points.data(), sizeof(Vector<3>), N, f); fwrite(scene.initial_points.data(), sizeof(Vector<3>), N, f);
    fwrite(scene.observations.data(), sizeof(Vector<2>), P * N, f); fclose(f);
  }
  dvector<SE3Transform> poses(scene.initial_poses); dvector<Vector<3>> points(scene.initial_points);
  dvector<Vector<2>> observations(scene.observations); dvector<int> constant_pose_ids(std::vector<int>{0, 1});
  // -- states, factors, problem --------------------------------------------------------
  cunls::SE3StateBatch pose_states(reinterpret_cast<const float *>(poses.data()), P, constant_pose_ids.data(), 2);
  cunls::VectorStateBatch<3> point_states(reinterpret_cast<const float *>(points.data()), N);
  pose_states.SetNumActiveStates(P, 2); point_states.SetNumActiveStates(N);
  cunls::ReprojectionFactorBatch reprojection(observations.data(), P * N, /*z_threshold=*/1e-3f);
  reprojection.SetNumActiveFactors(P * N);
  std::vector<float *> state_pointers;                    // factor (c, j) reads [pose c, point j]
  for (size_t c = 0; c < P; ++c)
    for (size_t j = 0; j < N; ++j) { state_pointers.push_back(pose_states.StateDevicePtr(c)); state_pointers.push_back(point_states.StateDevicePtr(j)); }
  cunls::Problem problem;
  problem.AddStateBatch(&pose_states); problem.AddStateBatch(&point_states);
  problem.AddFactorBatch(&reprojection, state_pointers);
  // -- minimizer: LM; Schur complement on the points, or the assembled normal equations --
  cunls::LevenbergMarquardtMinimizerOptions options;
  options.base_options.max_num_iterations = 80;
  options.base_options.state_tolerance = 1e-8f; options.base_options.cost_tolerance = 1e-8f;
  options.initial_lambda = 1e-3f;
  if (how == "schur") {
    problem.SetEliminatedStateBatches({&point_states});
    options.base_options.linear_system = cunls::LinearSystemType::SchurComplement;
  } else {
    options.base_options.linear_system = cunls::LinearSystemType::Assembled;
    options.base_options.sparse_linear_solver_type =
        how == "cudss" ? cunls::SparseLinearSolverType::cuDSS
      : how == "pcg"   ? cunls::SparseLinearSolverType::BlockSparsePCG
                       : cunls::SparseLinearSolverType::BlockSparseCholesky;
  }
  cunls::LevenbergMarquardtMinimizer minimizer(options);
  cunls::CudaStream stream;
  std::vector<double> t; cunls::MinimizerSummary summary;
  for (int r = 0; r < rounds; ++r) {
    poses.CopyFromHost(scene.initial_poses.data(), P); points.CopyFromHost(scene.initial_points.data(), N);
    cudaDeviceSynchronize();
    auto t0 = std::chrono::steady_clock::now();
    summary = minimizer.Minimize(stream.GetStream(), problem);
    cudaStreamSynchronize(stream.GetStream());
    t.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    printf("round %d %.4f s iters %zu cost %.3e -> %.3e\n", r, t.back(), summary.num_iterations, summary.initial_cost, summary.final_cost);
  }
  std::vector<SE3Transform> fp(P); std::vector<Vector<3>> fx(N);
  poses.CopyToHost(fp.data(), P); points.CopyToHost(fx.data(), N);
  std::vector<double> s = t; std::sort(s.begin(), s.end());
  printf("SUMMARY cunls P %zu N %zu obs %zu unknowns %zu solver %s first %.4f min %.4f med %.4f iters %zu cost %.3e -> %.3e "
         "point_mse %.3e -> %.3e pose_mse %.3e -> %.3e\n", P, N, P * N, 6 * (P - 2) + 3 * N, how.c_str(), t[0], s[0],
         s[s.size() / 2], summary.num_iterations, summary.initial_cost, summary.final_cost,
         examples::ComputeVectorMSE(scene.initial_points, scene.gt_points), examples::ComputeVectorMSE(fx, scene.gt_points),
         examples::ComputePoseMSE(scene.initial_poses, scene.gt_poses), examples::ComputePoseMSE(fp, scene.gt_poses));
  return 0;
}
