#!/bin/bash
# Smoke tests of the source-built CUDA-X projects (cuBQL, AmgX, cuNLS).
cd ~/OSS_DOWNLOADS/cuBQL/build
a=$(./cuBQL_sample01_points_closestPoint_cuda 2>&1 | grep "closest point" | md5sum); b=$(./cuBQL_sample01_points_closestPoint_cpu 2>&1 | grep "closest point" | md5sum)
n=$(./cuBQL_sample01_points_closestPoint_cuda 2>&1 | grep -c "closest point")
[ "$a" = "$b" ] && [ "$n" -gt 0 ] && echo "cuBQL PASS git-$(git -C .. log -1 --format=%h) sample01 GPU closest-point == CPU ($n queries)" || echo "cuBQL FAIL"
AMGX=${AMGX_BUILD:-$HOME/opt/build/amgx}; [ -x $AMGX/examples/amgx_capi ] || AMGX=$HOME/OSS_DOWNLOADS/AMGX/build
r=$($AMGX/examples/amgx_capi -m ~/OSS_DOWNLOADS/AMGX/examples/matrix.mtx -c ~/OSS_DOWNLOADS/AMGX/src/configs/FGMRES_AGGREGATION.json 2>&1)
fr=$(echo "$r" | grep "Final Residual" | awk '{print $3}'); v=$(echo "$r" | grep -m1 -oE "AMGX version [0-9.]+")
python3 -c "import sys; sys.exit(0 if float('$fr') < 1e-8 else 1)" && echo "AmgX PASS $v ($AMGX) FGMRES+aggregation AMG final residual $fr" || echo "AmgX FAIL $fr"
cd ~/OSS_DOWNLOADS/cuNLS/build/bin; out=$(./nls_tests --gtest_brief=1 --gtest_filter='GaussNewtonMinimizerTest*:SparseLinearSolverTest*:BlockSparseCholeskySolverTest*' 2>&1 | tail -3)
echo "$out" | grep -q "PASSED" && echo "cuNLS PASS 0.4.5 (~/opt/cunls) gtest GaussNewton+sparse solver subset: $(echo "$out" | grep PASSED | tr -s ' ')" || echo "cuNLS FAIL $out"
