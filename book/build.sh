#!/bin/sh
# build.sh : regenerate figures/tables from data/raw and build the whole book
cd "$(dirname "$0")" || exit 1
python3 data/aggregate.py > /dev/null || exit 1
python3 data/gold_aggregate.py > /dev/null || exit 1
python3 data/gold_prof.py > /dev/null || exit 1
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error book.tex > build.log 2>&1 || { grep -n -A6 "^!" build.log | head -40; exit 1; }
done
grep -E "Output written|Overfull|undefined" build.log | sort | uniq -c | sort -rn | head
