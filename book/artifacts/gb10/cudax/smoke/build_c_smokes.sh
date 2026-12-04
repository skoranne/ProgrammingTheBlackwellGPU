#!/bin/bash
# Build + run every C/C++/CUDA smoke test (toolkit libs, pip-wheel libs, tarball libs). Needs `conda activate cudax` for the pip paths.
cd ~/cudax_bench/smoke; export PATH=/usr/local/cuda-13.0/bin:$PATH
SP=$CONDA_PREFIX/lib/python3.12/site-packages; N=$SP/nvidia; A="-arch=sm_121"
nvcc $A toolkit_smoke.cu -lcublas -lcublasLt -lcufft -lcurand -lcusolver -lcusparse -lnppc -lnpps -lnvjpeg -lnvrtc -lnvJitLink -lcufile -o toolkit_smoke
nvcc $A cudnn_smoke.cu -o cudnn_smoke -lcudnn                                    # system cuDNN 9.28 (libcudnn9-cuda-13 deb)
nvcc $A cudnn_smoke.cu -I$N/cudnn/include -L$N/cudnn/lib -l:libcudnn.so.9 -Xlinker -rpath=$N/cudnn/lib -o cudnn_smoke_pip   # pip cuDNN 9.29
nvcc $A cusparselt_smoke.cu -I$N/cu13/include -L$N/cu13/lib -l:libcusparseLt.so.0 -Xlinker -rpath=$N/cu13/lib -o cusparselt_smoke
nvcc $A -x cu cudss08_smoke.cpp -I$HOME/opt/cudss-0.8/include -L$HOME/opt/cudss-0.8/lib -lcudss -Xlinker -rpath=$HOME/opt/cudss-0.8/lib -o cudss08_smoke
nvcc $A nvcomp_c_smoke.cu -I$HOME/opt/nvcomp-5.2/include -L$HOME/opt/nvcomp-5.2/lib -lnvcomp -Xlinker -rpath=$HOME/opt/nvcomp-5.2/lib -o nvcomp_c_smoke
nvcc $A nccl_smoke.cu -I$N/nccl/include -L$N/nccl/lib -l:libnccl.so.2 -Xlinker -rpath=$N/nccl/lib -o nccl_smoke
nvcc $A -rdc=true nvshmem_smoke.cu -I$N/nvshmem/include -L$N/nvshmem/lib -l:libnvshmem_host.so.3 -lnvshmem_device -Xlinker -rpath=$N/nvshmem/lib -o nvshmem_smoke
bash build_nvpl.sh
for t in toolkit_smoke cudnn_smoke cudnn_smoke_pip cusparselt_smoke cudss08_smoke nvcomp_c_smoke nccl_smoke nvshmem_smoke nvpl_smoke; do
  echo "== $t"; NVSHMEM_BOOTSTRAP_PMI=PMI OMP_NUM_THREADS=4 timeout 120 ./$t 2>&1 | tee $t.out | grep -E "PASS|FAIL|rror" ; done
