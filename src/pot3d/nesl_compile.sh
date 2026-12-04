#!/bin/sh
# nesl_compile.sh CASE OUT.vc [RUN] -- compile pot3d.nesl for CASE (cases.sh) to VCODE with CMU NESL.
#   NESL   : CMU NESL tree with nesl.image (default /scratch1/skoranne/OSS_EDA_TOOLS/nesl, x86 host)
#   RUN=1  : let NESL execute the program with $VX_RUNTIME (default: the reference vinterp.serial)
#            and print the NESL transcript; otherwise the program is only recorded (the runtime is
#            /bin/true, so NESL's own read-back fails harmlessly after the .vc has been archived).
# The driver is "set arg_check off; load pot3d.nesl; pot3d(nr, nt, np, 1e-9, 10);" -- the
# recorded program that NESL generates for the call is copied to OUT.vc.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); R=$(cd "$HERE/../.." && pwd)
N=${NESL:-/scratch1/skoranne/OSS_EDA_TOOLS/nesl}
. "$HERE/cases.sh"; case_dims "$1"
OUT=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
T=$(mktemp -d); REC=$T/rec
cat > "$T/d.nesl" <<EOF
defconfig vxpot, interp_file := "$R/tests/nesl/backend.sh", memory_size := 400000000, temp_dir := "$T/";
set config vxpot;
set arg_check off;
load "$HERE/pot3d.nesl";
pot3d($NR, $NT, $NP, 1.0e-9, 10);
EOF
if [ "$3" = 1 ]; then RT=${VX_RUNTIME:-}; else RT=/bin/true; fi
cd "$N" && VX_RUNTIME="$RT" VX_RECORD="$REC" VX_NESL_DRIVER=$T/d.nesl sbcl --core nesl.image --noinform \
  --non-interactive --load "$R/tests/nesl/run.lisp" 2>&1 | sed -n '/Configuration Name/,$p' | grep -av '^[a-z_]*:  ' | tail -20
last=$(ls "$REC" | tail -1)
cp "$REC/$last" "$OUT"
echo "recorded $(ls "$REC" | wc -l) program(s); $last -> $OUT ($(wc -l < "$OUT") lines)"
rm -rf "$T"
