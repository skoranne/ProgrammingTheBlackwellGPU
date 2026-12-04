#!/bin/bash
# cpurun.sh <logfile> <command...> : CPU-only baseline run, with the machine load recorded
log=$1; shift
{ echo "### $(date -Is) host=$(hostname) cmd: $*"; echo "### load before: $(cat /proc/loadavg)"; } >> "$log"
"$@" 2>&1 | tee -a "$log"; st=${PIPESTATUS[0]}
{ echo "### load after: $(cat /proc/loadavg)"; echo "### exit $st"; } >> "$log"
exit $st
