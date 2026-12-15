# rldp.py NAME PCS_IN PCS_OUT   (ring13) - EXACT VERTEX-CUT CHOICE FOR A FIXED ORDER: every maximal run of consecutive
# rowless-loop pieces (vertex cuts "N t off R+10 S E" of selection NAME) gets the cuts (11 vertices per loop) that
# minimize the junction weights of the run including its two boundary junctions (Viterbi).  Piece lengths do not depend
# on the vertex, so the word shrinks by exactly the junction-weight decrease.  Alternate with asgpatch (order for
# fixed cuts).
import sys
import numpy as np
N, pin, pout = sys.argv[1:4]
B = 'research/record-search/'
R2W = {i: str(i) for i in range(7)}; R2W.update({7: '8', 8: '9', 9: 'A', 10: 'B'})
lit = {}; t2r = {}
for l in open(B + 'build13/work/lit_%s.txt' % N):
    f = l.split(); t = int(f[0])
    if int(f[5]) == 0: t2r[t] = int(f[7]); lit[t] = int(f[3])
ori = np.fromfile(B + 'reimage13/work/%s.orient' % N, np.uint8)
X = {}; need = set(t2r.values())
with open(B + 'reimage13/work/%s.sel' % N) as f:
    r = 0
    for l in f:
        if l[0] == '#': continue
        if r in need: X[r] = ''.join(R2W[int(c, 16)] for c in l.split()[0])
        r += 1
def vcuts(t):
    r = t2r[t]; x = X[r]; o = int(ori[r]); ts, te = ('C7', '7C') if o == 0 else ('7C', 'C7'); out = []
    for i, L in enumerate(x):
        key = x[i + 1:] + x[:i]
        out.append(['N', str(t), str(169 * ((i + 1) % 11)), str(lit[t] + 10), key + L + ts, te + L + key])
    return out
def ov(E, S):
    for k in range(12, 0, -1):
        if E[13 - k:] == S[:k]: return k
    return 0
def S_(p): return p[2] if p[0] == 'K' else p[4]
def E_(p): return p[3] if p[0] == 'K' else p[5]
ps = [l.split() for l in open(pin)]
n = len(ps)
def movable(i):
    p = ps[i]
    if p[0] != 'N' or int(p[1]) not in t2r or i in (0, n - 1): return False
    t = int(p[1]); return p[3] == str(lit[t] + 10) and p in vcuts(t)
mv = [movable(i) for i in range(n)]
gain = 0; i = 0; nrun = 0; nchg = 0
while i < n:
    if not mv[i]: i += 1; continue
    j = i
    while j + 1 < n and mv[j + 1]: j += 1
    prevE = E_(ps[i - 1]); nextS = S_(ps[j + 1])
    opts = [vcuts(int(ps[k][1])) for k in range(i, j + 1)]
    old = (13 - ov(prevE, S_(ps[i]))) + sum(13 - ov(E_(ps[k]), S_(ps[k + 1])) for k in range(i, j)) + (13 - ov(E_(ps[j]), nextS))
    cost = [13 - ov(prevE, o[4]) for o in opts[0]]; back = []
    for k in range(1, len(opts)):
        nc = []; bk = []
        for o2 in opts[k]:
            best = min(range(11), key=lambda a: cost[a] + 13 - ov(opts[k - 1][a][5], o2[4]))
            nc.append(cost[best] + 13 - ov(opts[k - 1][best][5], o2[4])); bk.append(best)
        cost = nc; back.append(bk)
    fin = [cost[a] + 13 - ov(opts[-1][a][5], nextS) for a in range(11)]
    a = int(np.argmin(fin)); new = fin[a]
    if new < old:
        sel = [a]
        for bk in reversed(back): a = bk[a]; sel.append(a)
        sel.reverse()
        for k, a in enumerate(sel):
            if ps[i + k] != opts[k][a]: nchg += 1
            ps[i + k] = opts[k][a]
        gain += old - new
    nrun += 1; i = j + 1
open(pout, 'w').write('\n'.join(' '.join(p) for p in ps) + '\n')
print('rowless runs %d, pieces re-cut %d, junction weight saved %d (= letters)' % (nrun, nchg, gain))
