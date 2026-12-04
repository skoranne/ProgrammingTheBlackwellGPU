#!/usr/bin/env python3
"""check.py <file.tex> [baseline.tex]

Compares a restyled chapter with its untouched copy in baseline/chapters/ and
reports every difference that a prose-only rewrite must not make:
  - protected environments (code, tables, math, TikZ): same sequence, byte for byte
  - inline protected items ($..$, \\code{..}, \\texttt{..}, \\url, \\lstinline ...): same multiset
  - \\label / \\ref / \\cite / \\input / \\includegraphics ...: same multiset
  - numbers in the remaining prose: same multiset
  - length of the prose within +-20 %
Prints OK when everything matches; exit status 1 otherwise.
"""
import os, re, sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ENVS = ["lstlisting", "verbatim", "Verbatim", "minted", "tikzpicture", "tabular",
        "tabularx", "tabular*", "longtable", "equation", "equation*", "align", "align*",
        "gather", "gather*", "multline", "multline*", "eqnarray", "eqnarray*",
        "displaymath", "math", "alignat", "alignat*", "split", "cases", "array", "pmatrix",
        "bmatrix", "lstlisting*", "comment"]
INLINE_CMDS = ["code", "texttt", "url", "path", "nolinkurl", "href", "file", "cmd"]
REF_CMDS = ["label", "ref", "pageref", "eqref", "autoref", "cref", "Cref", "cite",
            "citep", "citet", "input", "include", "lstinputlisting", "includegraphics",
            "benchfig", "benchtab", "nameref", "vref", "hyperref"]


def strip_comments(s):
    out = []
    for line in s.split("\n"):
        m = re.search(r"(?<!\\)%", line)
        out.append(line[:m.start()] if m else line)
    return "\n".join(out)


def match_brace(s, i):
    """s[i] == '{' ; return index after the matching '}'."""
    depth = 0
    j = i
    while j < len(s):
        c = s[j]
        if c == "\\":
            j += 2
            continue
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return j + 1
        j += 1
    return len(s)


def take_envs(s):
    envs = []
    pat = re.compile(r"\\begin\{(" + "|".join(re.escape(e) for e in ENVS) + r")\}")
    out = []
    pos = 0
    while True:
        m = pat.search(s, pos)
        if not m:
            out.append(s[pos:])
            break
        name = m.group(1)
        end = s.find("\\end{" + name + "}", m.end())
        end = len(s) if end < 0 else end + len("\\end{" + name + "}")
        envs.append(s[m.start():end])
        out.append(s[pos:m.start()])
        out.append(" \u2591 ")
        pos = end
    return "".join(out), envs


def take_display_math(s):
    items = []
    def rep(m):
        items.append(m.group(0))
        return " \u2591 "
    s = re.sub(r"\\\[.*?\\\]", rep, s, flags=re.S)
    s = re.sub(r"\$\$.*?\$\$", rep, s, flags=re.S)
    s = re.sub(r"\\\(.*?\\\)", rep, s, flags=re.S)
    s = re.sub(r"(?<!\\)\$(?:[^$\\]|\\.)+?(?<!\\)\$", rep, s, flags=re.S)
    return s, items


def take_cmds(s, names, keep_name=True):
    items = []
    out = []
    pos = 0
    pat = re.compile(r"\\(" + "|".join(names) + r")\*?\s*(\[[^\]]*\])?\s*\{")
    while True:
        m = pat.search(s, pos)
        if not m:
            out.append(s[pos:])
            break
        b = m.end() - 1
        e = match_brace(s, b)
        txt = s[m.start():e]
        # \href{url}{text}: keep only the url as protected
        items.append(re.sub(r"\s+", " ", txt))
        out.append(s[pos:m.start()])
        out.append(" \u2591 ")
        pos = e
    return "".join(out), items


def take_lstinline(s):
    items = []
    def rep(m):
        items.append(m.group(0))
        return " \u2591 "
    s = re.sub(r"\\lstinline(\[[^\]]*\])?(.)(.*?)\2", rep, s)
    s = re.sub(r"\\verb\*?(.)(.*?)\1", rep, s)
    return s, items


def analyse(text):
    s = strip_comments(text)
    s, envs = take_envs(s)
    s, refs = take_cmds(s, REF_CMDS)
    s, inl = take_lstinline(s)
    s, cmds = take_cmds(s, INLINE_CMDS)
    s, maths = take_display_math(s)
    nums = re.findall(r"\d+(?:[.,]\d+)*", s)
    words = len(re.findall(r"[A-Za-z]+", s))
    return dict(envs=envs, refs=Counter(refs), inline=Counter(inl + cmds + maths),
                nums=Counter(nums), words=words)


def diff_counter(name, a, b, out):
    if a == b:
        return
    lost = a - b
    added = b - a
    out.append(f"[{name}] changed")
    for k, v in list(lost.items())[:25]:
        out.append(f"   - removed x{v}: {k[:160]}")
    for k, v in list(added.items())[:25]:
        out.append(f"   + added   x{v}: {k[:160]}")


def main():
    f = sys.argv[1]
    base = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        HERE, "baseline", "chapters", os.path.basename(f))
    if not os.path.exists(base):
        base = os.path.join(HERE, "baseline", "nesl", os.path.basename(f))
    A = analyse(open(base, encoding="utf-8").read())
    B = analyse(open(f, encoding="utf-8").read())
    out = []
    if A["envs"] != B["envs"]:
        out.append(f"[protected environments] {len(A['envs'])} before, {len(B['envs'])} after")
        for i, (x, y) in enumerate(zip(A["envs"], B["envs"])):
            if x != y:
                xl, yl = x.split("\n"), y.split("\n")
                for k, (p, q) in enumerate(zip(xl, yl)):
                    if p != q:
                        out.append(f"   env #{i+1} line {k+1}:\n     was: {p[:150]}\n     now: {q[:150]}")
                        break
                else:
                    out.append(f"   env #{i+1}: length {len(xl)} -> {len(yl)} lines")
    diff_counter("refs/labels/inputs", A["refs"], B["refs"], out)
    diff_counter("inline code/math/texttt", A["inline"], B["inline"], out)
    diff_counter("numbers in prose", A["nums"], B["nums"], out)
    r = B["words"] / max(A["words"], 1)
    if not 0.8 <= r <= 1.2:
        out.append(f"[length] prose words {A['words']} -> {B['words']} ({r:.2f}x)")
    if out:
        print("\n".join(out))
        sys.exit(1)
    print(f"OK  (prose words {A['words']} -> {B['words']}, {r:.2f}x)")


if __name__ == "__main__":
    main()
