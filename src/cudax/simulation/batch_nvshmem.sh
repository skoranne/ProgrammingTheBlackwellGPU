NVSHMEM_DEBUG=INFO timeout 60 ./nvshmem_smoke
echo "nvshmem exit $?"
nvidia-smi --query-gpu=name,utilization.gpu --format=csv
