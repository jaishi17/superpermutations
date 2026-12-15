# relocut2.py NAME PCS_IN PCS_OUT [SWEEPS=10]   (ring13/atsp) - relocut.py (same moves, same exact length change) with
# windows coded as base-13 integers: ov(E_u, S) for all u = 12 integer comparisons (suffix_k(E) = E mod 13^k,
# prefix_k(S) = S div 13^(13-k)).  Move: take one rowless piece out and put it back at the best gap / end with the best
# of its cut variants (rldp's 11 vertex cuts, length R + 10, plus its current cut).  Exact length change
#   - [w(p, x) + w(x, q) - w(p, q)] + [w(u, x') + w(x', v) - w(u, v)] + len(x') - len(x),   w = 13 - overlap.
# Best-improvement per piece; sweeps until no move improves; every applied move is re-checked on the strings.
import sys, time
import numpy as np
CA = 'research/record-search'
NAME, pin, pout = sys.argv[1:4]
SWEEPS = int(sys.argv[4]) if len(sys.argv) > 4 else 10
VARF = sys.argv[5] if len(sys.argv) > 5 else None   # optional extra cut variants 't a l S E ...' (e.g. build13/src/relocut13t)
t0 = time.time()
src = open(CA + '/ring13/src/rldp.py').read()
_argv = sys.argv; sys.argv = ['rldp', NAME, pin, '/dev/null']
exec(src[:src.index('def ov(E, S):')])          # lit, t2r, X, ori, vcuts
sys.argv = _argv
NAME, pin, pout = sys.argv[1:4]                 # rldp's preamble sets pin / pout (pout = /dev/null): restore
ps = [l.split() for l in open(pin)]
def S_(p): return p[2] if p[0] == 'K' else p[4]
def E_(p): return p[3] if p[0] == 'K' else p[5]
def L_(p): return int(p[4]) if p[0] == 'K' else int(p[3])
def ov(e, s):
    for k in range(12, 0, -1):
        if e[13 - k:] == s[:k]: return k
    return 0
def total(lines): return sum(L_(p) for p in lines) - sum(ov(E_(lines[i]), S_(lines[i + 1])) for i in range(len(lines) - 1))
A = {c: i for i, c in enumerate('0123456789ABC')}
P13 = np.array([13 ** k for k in range(14)], dtype=np.int64)
def code(w):
    x = 0
    for c in w: x = x * 13 + A[c]
    return x
def tables(lines):
    Ec = np.array([code(E_(p)) for p in lines], dtype=np.int64); Sc = np.array([code(S_(p)) for p in lines], dtype=np.int64)
    ES = np.stack([Ec % P13[k] for k in range(13)])            # ES[k] = last k letters of E
    SP = np.stack([Sc // P13[13 - k] for k in range(13)])      # SP[k] = first k letters of S
    return ES, SP
def ov_in(ES, s):          # ov(E_u, s) for all u
    out = np.zeros(ES.shape[1], dtype=np.int32)
    for k in range(12, 0, -1):
        m = (out == 0) & (ES[k] == s // P13[13 - k]); out[m] = k
    return out
def ov_out(SP, e):         # ov(e, S_w) for all w
    out = np.zeros(SP.shape[1], dtype=np.int32)
    for k in range(12, 0, -1):
        m = (out == 0) & (SP[k] == e % P13[k]); out[m] = k
    return out
cur = list(ps)
L0 = total(cur)
print('pieces %d, input length %d  [%.0fs]' % (len(cur), L0, time.time() - t0), flush=True)
VC = {}
for p in cur:
    if p[0] == 'N' and int(p[1]) in t2r: VC[int(p[1])] = vcuts(int(p[1]))
print('rowless pieces %d (variants computed)  [%.0fs]' % (len(VC), time.time() - t0), flush=True)
if VARF:
    nx = 0
    for l in open(VARF):
        f = l.split(); t = int(f[0])
        v = ['N', f[0], f[1], f[2], f[3], f[4]]
        VC.setdefault(t, [])
        if v not in VC[t]: VC[t].append(v); nx += 1
    print('extra variants %d from %s, pieces with variants %d' % (nx, VARF, len(VC)), flush=True)
for sw in range(SWEEPS):
    moves = 0; gain_sw = 0
    tlist = [int(p[1]) for p in cur if p[0] == 'N' and int(p[1]) in VC]
    ES, SP = tables(cur)
    wj = np.array([13 - ov(E_(cur[q]), S_(cur[q + 1])) for q in range(len(cur) - 1)], dtype=np.int32)
    for t in tlist:
        i = next(j for j, p in enumerate(cur) if p[0] == 'N' and int(p[1]) == t)
        x = cur[i]; n = len(cur)
        if 0 < i < n - 1:
            rem = wj[i - 1] + wj[i] - (13 - ov(E_(cur[i - 1]), S_(cur[i + 1])))
            wr = np.concatenate([wj[:i - 1], [13 - ov(E_(cur[i - 1]), S_(cur[i + 1]))], wj[i + 1:]])
        elif i == 0: rem = wj[0]; wr = wj[1:]
        else: rem = wj[-1]; wr = wj[:-1]
        ESr = np.delete(ES, i, axis=1); SPr = np.delete(SP, i, axis=1)
        vs = VC[t]
        if not any(v[4] == x[4] and v[5] == x[5] and v[3] == x[3] for v in vs): vs = vs + [x]
        best = (0, None, None)
        for v in vs:
            dl = int(v[3]) - int(x[3])
            oin = ov_in(ESr, code(v[4])); oout = ov_out(SPr, code(v[5]))
            dmid = (13 - oin[:-1]) + (13 - oout[1:]) - wr
            k = int(np.argmin(dmid)); d = int(dmid[k]) + dl - int(rem)
            if d < best[0]: best = (d, v, ('gap', k))
            d0 = (13 - int(oout[0])) + dl - int(rem)
            if d0 < best[0]: best = (d0, v, ('start', 0))
            d1 = (13 - int(oin[-1])) + dl - int(rem)
            if d1 < best[0]: best = (d1, v, ('end', 0))
        if best[1] is None: continue
        d, v, (where, k) = best
        rest = cur[:i] + cur[i + 1:]
        new = rest[:k + 1] + [v] + rest[k + 1:] if where == 'gap' else ([v] + rest if where == 'start' else rest + [v])
        Lb, La = total(cur), total(new)
        if La - Lb != d: print('  WARN predicted %d actual %d (t %d)' % (d, La - Lb, t), flush=True)
        if La < Lb:
            cur = new; moves += 1; gain_sw += Lb - La
            ES, SP = tables(cur)
            wj = np.array([13 - ov(E_(cur[q]), S_(cur[q + 1])) for q in range(len(cur) - 1)], dtype=np.int32)
    print('sweep %d: moves %d, gain %d, length %d  [%.0fs]' % (sw + 1, moves, gain_sw, total(cur), time.time() - t0), flush=True)
    with open(pout, 'w') as f:
        for p in cur: f.write(' '.join(p) + '\n')
    if moves == 0: break
print('final length %d (input %d, change %d)  [%.0fs]' % (total(cur), L0, total(cur) - L0, time.time() - t0))
