#!/bin/bash
# q.sh <logprefix> "<cmd1>" "<cmd2>" ... : run each command under the GPU lock, in order, each limited to 10 min
source ~/cudax_bench/cudax_env.sh; cd ~/cudax_bench/signal
p=$1; shift
for c in "$@"; do ~/cudax_bench/gpurun.sh $p.log timeout 600 $c > /dev/null; done
echo done >> $p.done
