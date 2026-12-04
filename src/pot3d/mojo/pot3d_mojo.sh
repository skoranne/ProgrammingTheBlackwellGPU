#!/bin/bash
# pot3d_mojo.sh CASE [REPS] [--cpu [--threads T]] [--fref DIR] | NR NT NP [REPS] ... | --asm | --build
# Run the Bazel-built pot3d_mojo from a Modular source checkout ($MODULAR, default
# ~/OSS_DOWNLOADS/modular).  The binary must run in place: it links the Mojo/MAX runtime libraries
# through Bazel's rpaths.  --build copies pot3d.mojo + BUILD.bazel into
# $MODULAR/max/examples/pot3d_nesl and builds //max/examples/pot3d_nesl:pot3d_mojo.
M=${MODULAR:-$HOME/OSS_DOWNLOADS/modular}
D=$(cd "$(dirname "$0")" && pwd)
if [ "$1" = --build ]; then
  mkdir -p "$M/max/examples/pot3d_nesl" &&
  cp "$D/pot3d.mojo" "$D/BUILD.bazel" "$M/max/examples/pot3d_nesl/" &&
  cd "$M" && exec ./bazelw build //max/examples/pot3d_nesl:pot3d_mojo
fi
BIN="$(readlink -f "$M/bazel-bin")/max/examples/pot3d_nesl/pot3d_mojo"
case "$1" in
  tiny|small|medium|large)
    . "$D/../cases.sh"; case_dims "$1"; L=$1; shift; exec "$BIN" --label "$L" "$NR" "$NT" "$NP" "$@" ;;
esac
exec "$BIN" "$@"
