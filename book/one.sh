#!/bin/sh
# one.sh <chapter file stem, e.g. ch08_hello> : compile a single chapter on its
# own to build/<stem>/main.pdf.  Every chapter has a private build directory,
# so several chapters can be built at the same time.
cd "$(dirname "$0")" || exit 1
d="build/$1"
mkdir -p "$d"
cat > "$d/main.tex" <<TEX
\\documentclass[11pt, twoside, openright]{book}
\\input{preamble}
\\begin{document}
\\mainmatter
\\input{chapters/$1}
\\end{document}
TEX
st=0
for pass in 1 2; do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$d" "$d/main.tex" > "$d/build.log" 2>&1 || { st=1; break; }
done
if [ $st -ne 0 ]; then grep -n -A6 "^!" "$d/build.log" | head -40; else
  grep -c "Overfull" "$d/build.log" | sed 's/^/overfull boxes: /'
  grep -E "Output written" "$d/build.log"; fi
exit $st
