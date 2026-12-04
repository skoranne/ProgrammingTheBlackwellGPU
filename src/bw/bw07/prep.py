#!/usr/bin/env python3
"""prep.py MODEL_DIR OUT_DIR [--prompt TEXT] [--ngen N] [--raw] [--q4]

Host side of the NESL LLM engine (kbench/nesl/qwen.nesl).  Writes, into OUT_DIR:
  manifest.txt  one line per tensor the NESL program loads with tensor_f / tensor_i:
                  <id> <BF16|F32|I32|Q4_0> <file> <byte offset> <elements>
  weights.q4    with --q4: the projection matrices and the LM head quantised to 4 bits (Q4_0 blocks
                of 32: an fp16 scale d = max / -8 of the largest-magnitude value, codes q in 0..15,
                w = (q - 8) d), stored per 256 elements as a 144-byte super-block (128 bytes of codes,
                byte j holding elements 2j low / 2j+1 high nibble, then the 8 fp16 scales)
  cfg.i32       id 0: d nh nkv hd F L V nprompt ngen rope_theta eps_exp tied block_prefill polar
  prompt.i32    id 4: prompt token ids (Qwen chat template unless --raw)
Tensor ids: 1 embed, 2 final norm, 3 lm_head (= embed when tied), and per layer l at 16 + 16 l:
  +0 input_layernorm +1 q_w +2 q_b +3 k_w +4 k_b +5 v_w +6 v_b +7 o_w +8 post_attention_layernorm
  +9 gate_w +10 up_w +11 down_w.
Run the program with VX_TENSORS=OUT_DIR/manifest.txt.  Needs only the `tokenizers` package."""
import argparse, json, os, struct, sys

ap = argparse.ArgumentParser()
ap.add_argument('model'); ap.add_argument('out')
ap.add_argument('--prompt', default='Explain how a CPU cache works, in detail.')
ap.add_argument('--ngen', type=int, default=256)
ap.add_argument('--raw', action='store_true')
ap.add_argument('--q4', action='store_true', help='4-bit projection / LM-head weights (needs numpy)')
ap.add_argument('--block-prefill', action='store_true', help='config word 12: qwen.nesl runs the prompt as one block')
ap.add_argument('--polar', action='store_true', help='config word 13: PolarQuant key cache (attn_pq)')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
cfg = json.load(open(os.path.join(a.model, 'config.json')))

# safetensors: 8-byte little-endian header length, JSON header, then data
loc = {}
for f in sorted(os.listdir(a.model)):
    if not f.endswith('.safetensors'): continue
    p = os.path.realpath(os.path.join(a.model, f))
    with open(p, 'rb') as fh:
        hl = struct.unpack('<Q', fh.read(8))[0]
        hdr = json.loads(fh.read(hl))
    for name, t in hdr.items():
        if name == '__metadata__': continue
        n = 1
        for s in t['shape']: n *= s
        loc[name] = (t['dtype'], p, 8 + hl + t['data_offsets'][0], n, t['shape'])

d, nh, nkv = cfg['hidden_size'], cfg['num_attention_heads'], cfg['num_key_value_heads']
hd, F, L, V = d // nh, cfg['intermediate_size'], cfg['num_hidden_layers'], cfg['vocab_size']
tied = bool(cfg.get('tie_word_embeddings', False))
lines = []
q4f = None
def q4_write(p, off, n):
    """quantise n bf16 values at p[off:] (Q4_0 blocks of 32, 144-byte super-blocks of 256)"""
    import numpy as np
    global q4f
    if q4f is None: q4f = open(os.path.join(a.out, 'weights.q4'), 'wb')
    assert n % 256 == 0, n
    pos = q4f.tell()
    raw = np.fromfile(p, dtype=np.uint16, count=n, offset=off)
    for c0 in range(0, n, 1 << 24):  # 16M-element chunks
        x = (raw[c0:c0 + (1 << 24)].astype(np.uint32) << 16).view(np.float32).reshape(-1, 32)
        mx = x[np.arange(len(x)), np.abs(x).argmax(axis=1)]
        dd = mx / -8.0
        idd = np.where(dd != 0, 1.0 / np.where(dd != 0, dd, 1), 0).astype(np.float32)
        q = np.clip(np.trunc(x * idd[:, None] + 8.5), 0, 15).astype(np.uint8)
        codes = (q[:, 0::2] | (q[:, 1::2] << 4)).reshape(-1, 8 * 16)           # 128 bytes per 256
        sc = dd.astype(np.float16).view(np.uint8).reshape(-1, 16)                # 8 scales per 256
        q4f.write(np.concatenate([codes, sc], axis=1).tobytes())
    return pos
def ten(i, name, expect, mat=False):
    dt, p, off, n, shape = loc[name]
    assert n == expect, (name, shape, expect)
    assert dt == 'BF16', (name, dt)
    if a.q4 and mat:
        lines.append(f'{i} Q4_0 {os.path.abspath(os.path.join(a.out, "weights.q4"))} {q4_write(p, off, n)} {n}')
    else:
        lines.append(f'{i} BF16 {p} {off} {n}')
ten(1, 'model.embed_tokens.weight', V * d)
ten(2, 'model.norm.weight', d)
ten(3, 'model.embed_tokens.weight' if tied else 'lm_head.weight', V * d, True)
kvd = nkv * hd
for l in range(L):
    b, pre = 16 + 16 * l, f'model.layers.{l}.'
    ten(b + 0, pre + 'input_layernorm.weight', d)
    ten(b + 1, pre + 'self_attn.q_proj.weight', d * d, True); ten(b + 2, pre + 'self_attn.q_proj.bias', d)
    ten(b + 3, pre + 'self_attn.k_proj.weight', kvd * d, True); ten(b + 4, pre + 'self_attn.k_proj.bias', kvd)
    ten(b + 5, pre + 'self_attn.v_proj.weight', kvd * d, True); ten(b + 6, pre + 'self_attn.v_proj.bias', kvd)
    ten(b + 7, pre + 'self_attn.o_proj.weight', d * d, True)
    ten(b + 8, pre + 'post_attention_layernorm.weight', d)
    ten(b + 9, pre + 'mlp.gate_proj.weight', F * d, True); ten(b + 10, pre + 'mlp.up_proj.weight', F * d, True)
    ten(b + 11, pre + 'mlp.down_proj.weight', d * F, True)
if q4f: q4f.close()

from tokenizers import Tokenizer
tok = Tokenizer.from_file(os.path.join(a.model, 'tokenizer.json'))
text = a.prompt if a.raw else (
    '<|im_start|>system\nYou are Qwen, created by Alibaba Cloud. You are a helpful assistant.<|im_end|>\n'
    f'<|im_start|>user\n{a.prompt}<|im_end|>\n<|im_start|>assistant\n')
ids = tok.encode(text, add_special_tokens=False).ids
eps_exp = round(-__import__('math').log10(cfg['rms_norm_eps']))
c = [d, nh, nkv, hd, F, L, V, len(ids), a.ngen, int(cfg.get('rope_theta', 10000.0)), eps_exp, int(tied), int(a.block_prefill), int(a.polar)]
for name, vals in (('cfg.i32', c), ('prompt.i32', ids)):
    with open(os.path.join(a.out, name), 'wb') as fh: fh.write(struct.pack(f'<{len(vals)}i', *vals))
lines.insert(0, f'0 I32 {os.path.abspath(os.path.join(a.out, "cfg.i32"))} 0 {len(c)}')
lines.insert(4, f'4 I32 {os.path.abspath(os.path.join(a.out, "prompt.i32"))} 0 {len(ids)}')
open(os.path.join(a.out, 'manifest.txt'), 'w').write('\n'.join(lines) + '\n')
print(f'cfg {c}\nprompt {len(ids)} tokens; {len(lines)} tensors -> {a.out}/manifest.txt')
