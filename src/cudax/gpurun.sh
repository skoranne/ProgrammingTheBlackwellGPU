#!/bin/bash
# gpurun.sh <logfile> <command...> : run a timed GPU experiment under the CUDA-X GPU lock
# (one experiment at a time), recording the GPU co-tenants before and after.
log=$1; shift
exec 9>$HOME/cudax_bench/gpu.lock
flock 9
{ echo "### $(date -Is) host=$(hostname) cmd: $*"
  echo "### co-tenants before:"; nvidia-smi --query-compute-apps=pid,process_name,used_memory --format=csv,noheader
  echo "### load: $(cat /proc/loadavg)"; } >> "$log"
"$@" 2>&1 | tee -a "$log"; st=${PIPESTATUS[0]}
{ echo "### co-tenants after:"; nvidia-smi --query-compute-apps=pid,process_name,used_memory --format=csv,noheader; echo "### exit $st"; } >> "$log"
exit $st
