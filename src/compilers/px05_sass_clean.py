#!/usr/bin/env python3
"""px05_sass_clean.py : clean and count `cuobjdump -sass` listings (Chapter "Machine Code: Reading SASS").

  px05_sass_clean.py clean  in.sass out.sass   listing without encoding words and without padding
  px05_sass_clean.py hex    in.sass out.sass   listing with the encoding words, white space reduced
  px05_sass_clean.py nonop  in.sass out.sass   as clean, and the NOP lines inside the functions removed
  px05_sass_clean.py count  label=in.sass ...  instruction counts per function
  px05_sass_clean.py mnem   in.sass [function] mnemonic histogram

Nothing is retyped: every output line is an input line with white space and the
encoding comment removed.  "Padding" is what follows the last instruction of a
function: the branch to itself and the NOPs the disassembler prints as `NOP;`.
"""
import re, sys, collections

ENC = re.compile(r'\s*/\* 0x[0-9a-f]{16} \*/\s*$')
INS = re.compile(r'^\s*/\*([0-9a-f]{4})\*/\s+(\{\s+)?(@!?U?P\d+\s+)?(.*?)\s*(\})?\s*$')


def parse(path):
    """-> list of (function name, [(offset, text, mnemonic, raw line)])"""
    funcs, cur = [], None
    for line in open(path):
        line = line.rstrip('\n')
        m = re.match(r'\s*Function : (\S+)', line)
        if m:
            cur = (m.group(1), [])
            funcs.append(cur)
            continue
        if cur is None:
            continue
        body = ENC.sub('', line)
        m = INS.match(body)
        if not m or not m.group(4):
            continue
        text = m.group(4)
        mn = text.split()[0].rstrip(';')
        cur[1].append((int(m.group(1), 16), text, mn, line))
    return funcs


def is_pad(ins, k):
    """padding = trailing `NOP;` and the self-branch before them"""
    tail = ins[k:]
    for j, (off, text, mn, raw) in enumerate(tail):
        if text.replace(' ', '') == 'NOP;' and 'NOP;' in text:
            continue
        if j == 0 and mn == 'BRA' and re.search(r'BRA 0x%x ?;' % off, text):
            continue
        if j == 0 and mn == 'BRA' and all(t[2] == 'NOP' for t in tail[1:]):
            continue
        return False
    return True


def body(ins):
    k = len(ins)
    while k > 0 and is_pad(ins, k - 1):
        k -= 1
    return ins[:k]


def squeeze(line):
    """one input line -> (instruction text without encoding, encoding comment or '')"""
    m = re.search(r'/\* 0x[0-9a-f]{16} \*/\s*$', line)
    enc = m.group(0).strip() if m else ''
    s = ENC.sub('', line)
    s = re.sub(r'^ {8}', '', s)
    s = re.sub(r'(\*/) {8}', r'\1', s, count=1)
    s = re.sub(r' {4,}\}', ' }', s)
    return s.rstrip(), enc


def clean(src, dst, keep_hex):
    out = []
    funcs = dict((name, body(ins)) for name, ins in parse(src))
    cur, keep, last, pending = None, set(), None, []
    wide = False
    for line in open(src).read().split('\n'):
        m = re.match(r'\s*Function : (\S+)', line)
        if m:
            cur = m.group(1)
            b = funcs[cur]
            keep = set(raw for (_, _, _, raw) in b)
            last = b[-1][3] if b else None
            wide = len(b) > 1 and b[1][0] - b[0][0] == 16   # 128-bit instructions
            width = max(len(squeeze(raw)[0]) for (_, _, _, raw) in b)
            if out:
                out.append('')
            out.append('Function : ' + cur)
            state = 'body'
            continue
        if cur is None:
            continue
        if '.headerflags' in line:
            out.append(re.sub(r'\s+', ' ', line.strip()))
            continue
        if line.startswith('Fatbin') or line.strip().startswith('....'):
            cur = None
            continue
        pure = re.match(r'^\s*/\* 0x[0-9a-f]{16} \*/$', line)
        if state == 'body' and line in keep:
            text, enc = squeeze(line)
            if keep_hex:
                out.append((text.ljust(width) + '  ' + enc).rstrip())
            else:
                out.append(text)
            if line == last:
                state = 'tail' if (keep_hex and wide) else 'done'
        elif state == 'body' and pure and keep_hex:
            out.append(' ' * (width + 2) + line.strip())
        elif state == 'tail' and pure:
            out.append(' ' * (width + 2) + line.strip())
            state = 'done'
    open(dst, 'w').write('\n'.join(out) + '\n')


def main():
    cmd = sys.argv[1]
    if cmd in ('clean', 'hex'):
        clean(sys.argv[2], sys.argv[3], cmd == 'hex')
    elif cmd == 'nonop':
        clean(sys.argv[2], sys.argv[3], False)
        keep = [l for l in open(sys.argv[3]) if not re.match(r'/\*[0-9a-f]{4}\*/\s+NOP ;$', l.rstrip())]
        open(sys.argv[3], 'w').writelines(keep)
    elif cmd == 'count':
        print('%-28s %-28s %6s %6s %6s' % ('listing', 'function', 'instr', 'NOP', 'pad'))
        for a in sys.argv[2:]:
            label, path = a.split('=')
            for name, ins in parse(path):
                b = body(ins)
                nop = sum(1 for t in b if t[2] == 'NOP')
                print('%-28s %-28s %6d %6d %6d' % (label, name, len(b), nop, len(ins) - len(b)))
    elif cmd == 'mnem':
        want = sys.argv[3] if len(sys.argv) > 3 else None
        for name, ins in parse(sys.argv[2]):
            if want and want not in name:
                continue
            h = collections.Counter(t[2] for t in body(ins))
            print(name, len(body(ins)))
            print('  ' + ', '.join('%s %d' % kv for kv in sorted(h.items(), key=lambda kv: (-kv[1], kv[0]))))


main()
