# ringruns.py NAME RINGS.pkl PCS_IN PCS_OUT   (ring13)
# Rebuild the rowless pieces of the hubs as RING TURN RUNS: every hub rowless loop is assigned to one turned ring
# (L, C); it is cut at its vertex for letter L (key = the 10 letters after L; offset 169 * ((index of L) + 1) mod 11,
# length R + 10, S = key + L + tail, E = tail' + L + key, tail 'C7'/'7C' for orientation 0/1); the loops of a ring
# are put in rotational order (each junction inside the run costs w = 3 + rotation distance), starting after the
# largest gap; each run is inserted at the cheapest existing junction of the word (opt13 moves it further).
# Prints the internal run costs and the insertion costs.
import sys, pickle, collections
import numpy as np
N, ringf, pin, pout = sys.argv[1:5]
B = 'research/record-search/'
R2W = {i: str(i) for i in range(7)}; R2W.update({7: '8', 8: '9', 9: 'A', 10: 'B'})
def wstr(t): return ''.join(R2W[c] for c in t)
lit = {}; t_of_loop = {}
for l in open(B + 'build13/work/lit_%s.txt' % N):
    f = l.split(); t = int(f[0]); lit[t] = (int(f[3]), int(f[5]), int(f[7]))
    if int(f[5]) == 0: t_of_loop[int(f[7])] = t
ori = np.fromfile(B + 'reimage13/work/%s.orient' % N, np.uint8)
rank_of = {}
with open(B + 'reimage13/work/%s.sel' % N) as f:
    r = 0
    for l in f:
        if l[0] == '#': continue
        xs, v = l.split()
        if v == '0': rank_of[''.join(R2W[int(c, 16)] for c in xs)] = r
        r += 1
rg = pickle.load(open(ringf, 'rb'))
turns = set((L, wstr(C)) for L, C in [(R2W[k[0]], k[1]) for k in rg['turns']])
loops = {}                                  # word-letter loop string -> list of serving turned rings (L, C)
for (k, li), (lt, rl) in rg['loops'].items():
    loops[wstr(lt)] = [(R2W[a], wstr(C)) for a, C in rl]
ps0 = [l.split() for l in open(pin)]
present = set(int(p[1]) for p in ps0 if p[0] == 'N')
skipped = [x for x in loops if x in rank_of and t_of_loop[rank_of[x]] not in present]
for x in skipped: del loops[x]               # rowless loops inside kept record segments (record-image hubs)
print('rowless loops of the plan already inside kept segments (left alone):', len(skipped))
miss = [x for x in loops if x not in rank_of]
assert not miss, ('rowless loop of the ring plan not rowless in the selection', miss[:3])
# assign loops to rings: largest rings first
cnt = collections.Counter(g for rl in loops.values() for g in rl)
assign = {}; members = collections.defaultdict(list)
for g, _ in sorted(cnt.items(), key=lambda kv: -kv[1]):
    for x, rl in loops.items():
        if x not in assign and g in rl: assign[x] = g; members[g].append(x)
unserved = [x for x in loops if x not in assign]
print('rowless loops %d, turned rings used %d, unserved %d' % (len(loops), len(members), len(unserved)))
def vcut(x, L):
    r = rank_of[x]; t = t_of_loop[r]; R = lit[t][0]
    i = x.index(L); key = x[i + 1:] + x[:i]
    o = int(ori[r]); ts, te = ('C7', '7C') if o == 0 else ('7C', 'C7')
    return ['N', str(t), str(169 * ((i + 1) % 11)), str(R + 10), key + L + ts, te + L + key]
def maxov(E, S):
    for k in range(12, 0, -1):
        if E[13 - k:] == S[:k]: return k
    return 0
def w(E, S): return 13 - maxov(E, S)
runs = []
for g, xs in members.items():
    L, C = g
    pos = {}
    for x in xs:
        i = x.index(L); key = x[i + 1:] + x[:i]
        p = next(q for q in range(10) if C[q:] + C[:q] == key); pos[x] = p
    order = sorted(xs, key=lambda x: pos[x])
    if len(order) > 1:
        gaps = [((pos[order[(j + 1) % len(order)]] - pos[order[j]]) % 10, j) for j in range(len(order))]
        gmax, jmax = max(gaps); order = order[jmax + 1:] + order[:jmax + 1]
    pcs = [vcut(x, L) for x in order]
    inner = sum(w(pcs[j][5], pcs[j + 1][4]) - 3 for j in range(len(pcs) - 1))
    runs.append((g, pcs, inner))
for x in unserved: runs.append((None, [vcut(x, x[0])], 0))
print('runs %d by size %s, internal cost (sum of w - 3) %d' % (len(runs), sorted(collections.Counter(len(r[1]) for r in runs).items()), sum(r[2] for r in runs)))
dts = set(t_of_loop[rank_of[x]] for x in loops)
ps = ps0
keep = [p for p in ps if not (p[0] == 'N' and int(p[1]) in dts)]
print('pieces in %d, removed hub rowless pieces %d, kept %d' % (len(ps), len(ps) - len(keep), len(keep)))
def SE(p): return (p[2], p[3]) if p[0] == 'K' else (p[4], p[5])
# insert each run at the cheapest junction (between consecutive pieces), greedy, junctions used at most once
J = [(SE(keep[i])[1], SE(keep[i + 1])[0]) for i in range(len(keep) - 1)]
base = [w(e, s) for e, s in J]
ins = collections.defaultdict(list); tot = 0
byS = collections.defaultdict(list)
for ri, (g, pcs, inner) in enumerate(runs):
    S, E = pcs[0][4], pcs[-1][5]
    best = None
    for j, (e, s) in enumerate(J):
        c = w(e, S) + w(E, s) - base[j]
        if best is None or c < best[0]: best = (c, j)
    ins[best[1]].append(ri); tot += best[0] + inner - 3 * len(pcs)
out = []
for i, p in enumerate(keep):
    out.append(p)
    for ri in ins.get(i, []): out.extend(runs[ri][1])
with open(pout, 'w') as f:
    for p in out: f.write(' '.join(p) + '\n')
print('runs inserted; estimated rowless cost (insertion + internal - gaps) %d for %d loops; pieces out %d' % (tot, len(loops), len(out)))
