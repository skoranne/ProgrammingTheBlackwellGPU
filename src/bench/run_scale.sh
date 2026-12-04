#!/bin/sh
# larger problem sizes for the GB10 (GPU and 20 CPU threads)
S=$1
./bin/triad_$S 268435456
./bin/lower_$S 1073741824
./bin/collatz_$S 134217728
./bin/merit_$S 35
./bin/sort_$S 26
./bin/apsp_$S 4096
./bin/pi_$S 34
./bin/matmul_$S 8192
./bin/los_$S 2048 64
./bin/pdf_$S 262144
./bin/sar_$S 8192
./bin/fplan_$S 131072 2000
./bin/power_$S 1048576
