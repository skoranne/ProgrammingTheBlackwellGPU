#!/usr/bin/env python3
"""px05_sass_plr.py <nvdisasm -plr output> <function substring> : narrow copy of a
register live-range listing.  Symbol directives are dropped and white space between
the instruction and the table is reduced; no other character is changed."""
import sys, re
src, fn = sys.argv[1], sys.argv[2]
rows, on = [], False
for l in open(src):
    l = l.rstrip('\n')
    if l.startswith('//---'):
        on = fn in l
        continue
    if 'Legend' in l:
        on = False
    if not on or re.match(r'\s*\.(global|type|size|other|section|align)', l):
        continue
    i = l.find('// ')
    if i < 0:
        continue
    a, b = l[:i].rstrip(), l[i:]
    a = re.sub(r'^ {8}(/\*[0-9a-f]{4}\*/) {14}', r'\1', a)
    if a.startswith('_Z') or a.startswith('.text'):
        continue
    rows.append((a, b))
w = max(len(a) for a, b in rows)
for a, b in rows:
    print((a.ljust(w) + ' ' + b).rstrip())
