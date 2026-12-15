# atspx.py PCS_IN PCS_OUT [SOLVER=HIGHS] [TL_PER_ROUND=300] [MAXROUNDS=60]   (ring13/atsp)
# EXACT re-order of the pieces of a word (cuts fixed; first and last piece FREE, unlike asgpatch).
# Word length = sum of piece lengths - sum of junction overlaps, ov(i, j) = longest suffix of E_i = prefix of S_j (<= 12).
# Junction cost w = 13 - ov.  Compact exact model ("hubs"): a junction of overlap k <= 3 is written as
#   piece i -> hub Hk[suffix_k(E_i)] (cost 13 - k) -> piece j (cost 0), needing prefix_k(S_j) = the same k letters;
# junctions of overlap >= 4 are direct arcs (cost 13 - ov).  Every piece has out-degree 1 and in-degree 1, every hub
# is balanced (any number of passages); a passage i -> Hk -> j has true overlap >= k, so for every word there is a
# model solution of the same cost and every model solution gives a word of at most that cost.  One passage through
# the generic hub H0 (k = 0) is the word's start/end (cost 13 not paid).  A solution is a word iff the arc set is
# connected (then it is Eulerian and an Euler circuit from H0 spells the order): lazy connectivity cuts
# (every component not containing H0 needs an arc leaving it), re-solved until connected = proven optimum for the
# given cuts.  Prints the model optimum, the bound and the exact length of the written order.
import sys, collections, time
from ortools.linear_solver import pywraplp
pin, pout = sys.argv[1], sys.argv[2]
SOLV = sys.argv[3] if len(sys.argv) > 3 else 'HIGHS'
TL = float(sys.argv[4]) if len(sys.argv) > 4 else 300.0
MAXR = int(sys.argv[5]) if len(sys.argv) > 5 else 60
import os; HINT = os.environ.get('HINT', '0') == '1'
t0 = time.time()
ps = [l.split() for l in open(pin)]
def S_(p): return p[2] if p[0] == 'K' else p[4]
def E_(p): return p[3] if p[0] == 'K' else p[5]
def L_(p): return int(p[4]) if p[0] == 'K' else int(p[3])
n = len(ps); S = [S_(p) for p in ps]; E = [E_(p) for p in ps]; Ltot = sum(L_(p) for p in ps)
def ov(e, s):
    for k in range(12, 0, -1):
        if e[13 - k:] == s[:k]: return k
    return 0
def length_of(order): return Ltot - sum(ov(E[order[q]], S[order[q + 1]]) for q in range(len(order) - 1))
L0 = length_of(list(range(n)))
# direct arcs ov >= 4
pre = [collections.defaultdict(list) for _ in range(13)]
for j in range(n):
    for k in range(1, 13): pre[k][S[j][:k]].append(j)
direct = {}
for i in range(n):
    for k in range(4, 13):
        for j in pre[k].get(E[i][13 - k:], ()):
            if j != i: direct[(i, j)] = k          # increasing k: ends with the max
KH = 4
hubs = {('0', ''): 0}
def hub(k, w):
    key = (k, w)
    if key not in hubs: hubs[key] = len(hubs)
    return hubs[key]
outh, inh = [], []      # (piece, hub, cost)
for i in range(n):
    outh.append((i, 0, 13)); inh.append((i, 0, 0))
    for k in range(1, KH):
        if pre[k].get(E[i][13 - k:]):   # some piece starts with these k letters
            outh.append((i, hub(k, E[i][13 - k:]), 13 - k))
        sfx = S[i][:k]
        inh.append((i, hub(k, sfx), 0))
# drop hubs with no out-side or no in-side
has_in = collections.Counter(h for _, h, _ in outh); has_out = collections.Counter(h for _, h, _ in inh)
outh = [a for a in outh if has_out[a[1]]]; inh = [a for a in inh if has_in[a[1]]]
print('pieces %d, input length %d, direct arcs %d, hubs %d, piece->hub %d, hub->piece %d  [%.0fs]'
      % (n, L0, len(direct), len(hubs), len(outh), len(inh), time.time() - t0), flush=True)
sv = pywraplp.Solver.CreateSolver(SOLV)
assert sv is not None
X = {a: sv.BoolVar('') for a in direct}
OU = [sv.BoolVar('') for _ in outh]; IN = [sv.BoolVar('') for _ in inh]
outs = collections.defaultdict(list); ins = collections.defaultdict(list)
for (i, j), v in X.items(): outs[i].append(v); ins[j].append(v)
hin = collections.defaultdict(list); hout = collections.defaultdict(list)
for (i, h, c), v in zip(outh, OU): outs[i].append(v); hin[h].append(v)
for (i, h, c), v in zip(inh, IN): ins[i].append(v); hout[h].append(v)
for i in range(n):
    sv.Add(sv.Sum(outs[i]) == 1); sv.Add(sv.Sum(ins[i]) == 1)
for h in set(hin) | set(hout):
    sv.Add(sv.Sum(hin[h]) == sv.Sum(hout[h]))
sv.Add(sv.Sum(hin[0]) >= 1)
obj = sv.Sum([(13 - k) * v for (a, k), v in zip(direct.items(), X.values())] + [c * v for (i, h, c), v in zip(outh, OU)])
sv.Minimize(obj)
sv.SetTimeLimit(int(TL * 1000))
# current order as a hint (exact cost representation)
def hint_from_order(order):
    vs, vals = [], []
    xi = {}; oi = {}; ii = {}
    for idx, (i, h, c) in enumerate(outh): oi[(i, h)] = idx
    for idx, (i, h, c) in enumerate(inh): ii[(i, h)] = idx
    used = set()
    for q in range(len(order)):
        a, b = order[q], order[(q + 1) % len(order)]
        k = ov(E[a], S[b]) if q < len(order) - 1 else 0
        if k >= KH and (a, b) in X: vs.append(X[(a, b)]); vals.append(1.0); continue
        h = 0 if k == 0 else hubs[(k, E[a][13 - k:])]
        vs.append(OU[oi[(a, h)]]); vals.append(1.0); vs.append(IN[ii[(b, h)]]); vals.append(1.0)
    return vs, vals
hv, hval = hint_from_order(list(range(n)))
nh = len(hubs)
def solution_graph():
    adj = collections.defaultdict(list)     # node ids: pieces 0..n-1, hubs n + h
    arcs = []
    for (i, j), v in X.items():
        if v.solution_value() > 0.5: arcs.append((i, j))
    for (i, h, c), v in zip(outh, OU):
        if v.solution_value() > 0.5: arcs.append((i, n + h))
    for (i, h, c), v in zip(inh, IN):
        if v.solution_value() > 0.5: arcs.append((n + h, i))
    return arcs
def components(arcs):
    par = list(range(n + nh))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in arcs: par[f(a)] = f(b)
    comp = collections.defaultdict(set)
    for a, b in arcs: comp[f(a)].add(a); comp[f(a)].add(b)
    return list(comp.values())
H0 = n
def circuits(arcs):
    """Euler circuit of every component: the H0 component as a path (pieces between the cut passage), others as
    cycles of pieces."""
    out_arcs = collections.defaultdict(list)
    for a, b in arcs: out_arcs[a].append(b)
    def euler(start):
        stack = [start]; circ = []
        while stack:
            v = stack[-1]
            if out_arcs[v]:
                if v >= n and len(stack) >= 2 and stack[-2] < n:
                    p = stack[-2]; lst = out_arcs[v]
                    bi = max(range(len(lst)), key=lambda t: ov(E[p], S[lst[t]]) if lst[t] < n else -1)
                    w = lst.pop(bi)
                else:
                    w = out_arcs[v].pop()
                stack.append(w)
            else:
                circ.append(stack.pop())
        circ.reverse(); return [v for v in circ if v < n]
    main = euler(H0); cyc = []
    for v in range(n):
        if out_arcs[v]: cyc.append(euler(v)[:-1])   # closed walk from piece v: drop the repeated v
    return main, cyc
def patch(main, cyc):
    """insert every cycle (broken at its best junction) at the best place of the path; exact true-overlap deltas"""
    P = list(main)
    for C in sorted(cyc, key=len, reverse=True):
        m = len(C); best = None
        # break C between C[k] and C[k+1]: path C[k+1..] + C[..k]
        for k in range(m):
            a, b = C[k], C[(k + 1) % m]          # a = last of the inserted path, b = first
            wab = 13 - ov(E[a], S[b])
            # at the ends of P
            d0 = (13 - ov(E[a], S[P[0]])) - wab           # C before P
            if best is None or d0 < best[0]: best = (d0, k, -1)
            d1 = (13 - ov(E[P[-1]], S[b])) - wab          # C after P
            if d1 < best[0]: best = (d1, k, len(P) - 1)
            for q in range(len(P) - 1):
                u, v = P[q], P[q + 1]
                d = (13 - ov(E[u], S[b])) + (13 - ov(E[a], S[v])) - (13 - ov(E[u], S[v])) - wab
                if d < best[0]: best = (d, k, q)
        d, k, q = best
        ins = C[k + 1:] + C[:k + 1]
        P = P[:q + 1] + ins + P[q + 1:]
    return P
best_len = L0; best_order = None
rnd = 0; ncut = 0
while True:
    rnd += 1
    if HINT: sv.SetHint(hv, hval)
    st = sv.Solve()
    if st not in (pywraplp.Solver.OPTIMAL, pywraplp.Solver.FEASIBLE):
        print('round %d: status %d - stop' % (rnd, st), flush=True); break
    val = sv.Objective().Value() - 13; bnd = sv.Objective().BestBound() - 13
    arcs = solution_graph(); comps = components(arcs)
    bad = [c for c in comps if (n + 0) not in c]
    main, cyc = circuits(arcs)
    order = patch(main, cyc) if cyc else main
    assert len(order) == n and len(set(order)) == n, (len(order), len(set(order)))
    Lr = length_of(order)
    if Lr < best_len:
        best_len = Lr; best_order = order
        with open(pout, 'w') as f:
            for i in order: f.write(' '.join(ps[i]) + '\n')
    lb_len = Ltot - (13 * (n - 1) - int(round(bnd)))
    print('round %d: status %s model cost %d (bound %.1f) components %d  cuts so far %d | patched order %d (change %d), '
          'best %d (change %d), lower bound on length %d  [%.0fs]'
          % (rnd, 'OPT' if st == pywraplp.Solver.OPTIMAL else 'FEAS', round(val), bnd, len(comps), ncut, Lr, Lr - L0,
             best_len, best_len - L0, lb_len, time.time() - t0), flush=True)
    if not bad: print('CONNECTED: proven optimum for these cuts'); break
    if best_len <= lb_len: print('patched order meets the bound: optimum'); break
    if rnd >= MAXR: print('max rounds'); break
    for C in bad:
        cut = []
        for (i, j), v in X.items():
            if i in C and j not in C: cut.append(v)
        for (i, h, c), v in zip(outh, OU):
            if i in C and (n + h) not in C: cut.append(v)
        for (i, h, c), v in zip(inh, IN):
            if (n + h) in C and i not in C: cut.append(v)
        sv.Add(sv.Sum(cut) >= 1); ncut += 1
print('final: best length %d (input %d, change %d)%s  [%.0fs]' % (best_len, L0, best_len - L0,
      '' if best_order is not None else ' - input order kept, nothing written', time.time() - t0))
