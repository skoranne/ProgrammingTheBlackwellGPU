#!/bin/bash
# usage: pipone.sh pkg [pkg...]  -- installs each spec separately into env cudax, logs outcome
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cudax; export PYTHONNOUSERSITE=1
for p in "$@"; do
  if pip install --extra-index-url https://pypi.nvidia.com "$p" > ~/cudax_bench/logs/pip_$(echo $p|tr '/[]=<>' '______').log 2>&1; then
    echo "OK   $p"; else echo "FAIL $p :: $(grep -E 'ERROR' ~/cudax_bench/logs/pip_$(echo $p|tr '/[]=<>' '______').log | head -2 | tr '\n' ' ')"; fi
done
