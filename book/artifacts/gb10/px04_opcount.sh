#!/bin/sh
# px04_opcount.sh : count PTX instructions by base mnemonic in the eight
# kernels of the benchmark suite that Chapter "Reading PTX" discusses
# (run from book/).  A leading predicate guard (@%p3) is removed first;
# directives (lines starting with '.'), labels and comments are not counted.
G=artifacts/gb10; T=artifacts/tx2
S75=""; S121=""; TX2=""
for k in triad lower collatz pi merit pdf matmul fplan; do
  S75="$S75 $G/${k}_sm75.ptx"; S121="$S121 $G/${k}_sm121.ptx"
done
for k in triad lower collatz pi merit; do TX2="$TX2 $T/${k}_tx2.ptx"; done
count() {
  cat "$@" | perl -ne 's/^\s*\@!?%p\d+\s+//; if (/^\s*([a-z][a-z0-9]*)[.;\s]/) { print "$1\n" }' |
    sort | uniq -c | sort -rn | awk '{printf "%6d %s\n", $1, $2; s += $1} END {printf "%6d total\n", s}'
}
echo "== sm_75 (8 files)";  count $S75
echo "== sm_121 (8 files)"; count $S121
echo "== TX2 (5 files)";    count $TX2
echo "== fplan only (2 files)"; count $G/fplan_sm75.ptx $G/fplan_sm121.ptx | tail -1
echo "== all 21 files";     count $S75 $S121 $TX2
echo "== lines of text in the 21 files"; cat $S75 $S121 $TX2 | wc -l
