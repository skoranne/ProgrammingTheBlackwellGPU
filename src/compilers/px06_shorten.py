#!/usr/bin/env python3
# px06_shorten.py : make a compiler dump fit the page without changing what it
# says.  Purely textual:
#   1. the mangled kernel name (_Z13triad_kernel_13CuDeviceArray...) becomes the
#      Julia function name without the "!" (triad_kernel);
#   2. the literal struct type { ptr addrspace(1), i64, [1 x i64], i64 } of a
#      CuDeviceVector becomes the alias %CuVec;
#   3. "::CuDeviceArray" is dropped from value names;
#   4. the run of blanks before a trailing comment becomes two blanks.
# usage: px06_shorten.py in.txt out.txt
import re, sys
s = open(sys.argv[1]).read()
m = re.search(r'define (?:internal )?ptx_kernel void @(\w+)\(', s) or \
    re.search(r'\.entry (\w+)\(', s)
if m:
    full = m.group(1)
    short = re.match(r'_Z\d+([a-z_]+?)_\d', full).group(1)
    s = s.replace(full, short)
s = s.replace('{ ptr addrspace(1), i64, [1 x i64], i64 }', '%CuVec')
s = s.replace('::CuDeviceArray', '')
s = re.sub(r'[ \t]{6,}(;|//)', r'  \1', s)
open(sys.argv[2], 'w').write(s)
