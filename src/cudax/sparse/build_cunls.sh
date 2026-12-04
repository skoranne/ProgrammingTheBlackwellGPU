#!/bin/bash
# build_cunls.sh: build cunls_ba against the installed cuNLS (~/opt/cunls) and the example utils
cd "$(dirname "$0")"
nvcc -O3 -std=c++17 -arch=sm_121 -x cu cunls_ba.cpp -o cunls_ba -I$CUNLS_ROOT/include \
     -I$HOME/OSS_DOWNLOADS/cuNLS/examples -L$CUNLS_ROOT/lib -lcunls -Xlinker -rpath=$CUNLS_ROOT/lib && echo built
