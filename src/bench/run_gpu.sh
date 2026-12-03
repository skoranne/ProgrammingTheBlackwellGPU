#!/bin/sh
for k in triad lower collatz merit sort apsp pi matmul los pdf sar fplan power; do ./bin/${k}_gpu "$@"; done
