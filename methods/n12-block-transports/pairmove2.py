"""pairmove2.py PLAN.pkl OUT.pkl : joint transport of two stretches M_A [c_1 .. c_r] M_B separated by a connector run
(r = 0..6), with the run re-optimised exactly (order + 20 weight-3 cuts + current piece).
Separable exact minimisation: F[n1][n2] = best path through all run connectors from first node n1 to last node n2
(one subset DP per n1); b(n2) = min over versions VB of join(end n2, start VB) + int(VB) + join(end VB, next);
h(n1) = min_n2 F[n1][n2] + b(n2); total(VA) = join(prev, start VA) + int(VA) + min_n1 join(end VA, start n1) + h(n1).
Exact plan length decides.  Best move applied, repeated."""
import pickle, sys
import numpy as np
sys.path.insert(0, 'src')
from plan import *
VV = pickle.load(open(WD + 'smallv.pkl', 'rb'))['versions']
V2 = pickle.load(open(WD + 'smallv2.pkl', 'rb'))['versions2']
an = pickle.load(open(ANAL, 'rb')); tr = an['tr']
segof_t = {S[i]['t']: i for i in range(NS)}
P = pickle.load(open(sys.argv[1], 'rb'))['P']
INF = 10 ** 6
RMAX = 6


def words(it):
    if it[0] == 'cv':
        _, t, v = it
        if v < 0: return item_words(('seg', segof_t[t]))
        a, b, c, tag = VV[t][v]; return a, b, c
    if it[0] == 'cv2':
        a, b, c, tag = V2[it[1]][it[2]]; return a, b, c
    return item_words(it)


def bm(it):
    if it[0] == 'str': return it[5], 'M'
    if it[0] in ('cv', 'cv2'): return tr[it[1]]['block'], 'C'
    return blk[it[1]], K[it[1]]


def trail_of(it):
    if it[0] == 'seg': return S[it[1]]['t']
    if it[0] in ('cv', 'cv2'): return it[1]


def plen(P):
    Wd = [words(it) for it in P]
    tot = sum(w[2] for w in Wd) + sum(jc(Wd[i - 1][1], Wd[i][0]) for i in range(1, len(Wd)))
    base = sum(cut[S[i]['t']] for i in range(NS)) + sum(S[i]['w'] - 3 for i in range(1, NS))
    return BASE_LEN + tot - base


SVERS = {B: [(version_words(A, B, rev, tz, k), ('str', A, rev, tz, k, B)) for A in SOURCES for rev in (0, 1)
             for tz in (0, 1) for k in range(7)] for B in E}


def add(D, w, side, val, ref):
    for kk in range(1, 12):
        key = w[:kk] if side == 'start' else w[-kk:]
        if val < D[kk].get(key, (INF,))[0]: D[kk][key] = (val, ref)


def look(D, w, side, fallback):
    best = fallback
    for kk in range(11, 0, -1):
        v = D[kk].get(w[-kk:] if side == 'end' else w[:kk])
        if v and v[0] + 9 - kk < best[0]: best = (v[0] + 9 - kk, v[1])
    return best


def runs_of(P, B):
    pos = [x for x in range(len(P)) if bm(P[x]) == (B, 'M')]
    if not pos or pos[-1] - pos[0] != len(pos) - 1: return None
    return pos[0], pos[-1]


def run_nodes(items):
    nodes = []
    for a, it in enumerate(items):
        t = trail_of(it)
        for v in range(len(VV[t])):
            s, e, c, tag = VV[t][v]; nodes.append((a, ('cv', t, v), s, e, c))
        s, e, c = words(it); nodes.append((a, it, s, e, c))
    return nodes


def all_pairs_dp(nodes, r):
    """F[n1, n2] and parent tables per n1"""
    NN = len(nodes); own = np.array([x[0] for x in nodes]); full = (1 << r) - 1
    J = np.empty((NN, NN), dtype=np.int64)
    for m in range(NN):
        for n_ in range(NN):
            J[m, n_] = jc(nodes[m][3], nodes[n_][2]) + nodes[n_][4] if nodes[m][0] != nodes[n_][0] else INF
    F = np.full((NN, NN), INF, dtype=np.int64); PARS = {}
    for n1 in range(NN):
        dp = np.full((1 << r, NN), INF, dtype=np.int64); par = np.full((1 << r, NN), -1, dtype=np.int64)
        dp[1 << own[n1], n1] = nodes[n1][4]
        for mask in range(1, 1 << r):
            if not (mask >> own[n1] & 1): continue
            row = dp[mask]
            if row.min() >= INF: continue
            cand = row[:, None] + J; bf = cand.argmin(axis=0); bv = cand[bf, np.arange(NN)]
            for b in range(r):
                if mask >> b & 1: continue
                nm = mask | (1 << b); sel = (own == b) & (bv < dp[nm])
                dp[nm][sel] = bv[sel]; par[nm][sel] = bf[sel]
        F[n1] = dp[full]; PARS[n1] = (par, own)
    return F, PARS


def path_back(par, own, mask, n_):
    seq = []
    while n_ >= 0:
        seq.append(n_); p = int(par[mask][n_]); mask ^= (1 << own[n_]); n_ = p
    return seq[::-1]


cur = plen(P); print('start', cur, flush=True)
for rnd in range(20):
    Wd = [words(it) for it in P]
    R = {B: runs_of(P, B) for B in E}
    start_at = {}
    for B in E:
        if R[B]: start_at[R[B][0]] = B
    pairs = []
    for A in E:
        if not R[A]: continue
        iA, jA = R[A]
        x = jA + 1
        while x < len(P) and bm(P[x])[1] == 'C' and x - jA - 1 < RMAX: x += 1
        if x in start_at and start_at[x] != A and iA > 0 and R[start_at[x]][1] + 1 < len(P):
            pairs.append((A, start_at[x], jA + 1, x - 1))
    cands = []
    for (A, B, c0, c1) in pairs:
        iA, jA = R[A]; iB, jB = R[B]
        prev = Wd[iA - 1][1]; nxt = Wd[jB + 1][0]
        old = sum(Wd[z][2] for z in range(iA, jB + 1)) + sum(jc(Wd[z - 1][1], Wd[z][0]) for z in range(iA + 1, jB + 1))
        old += jc(prev, Wd[iA][0]) + jc(Wd[jB][1], nxt)
        DB = [dict() for _ in range(12)]; fbB = (INF, None)
        for (s, e, ic), tag in SVERS[B]:
            v = ic + jc(e, nxt); add(DB, s, 'start', v, tag)
            if v + 9 < fbB[0]: fbB = (v + 9, tag)
        items = P[c0:c1 + 1]; r = len(items)
        if r == 0:
            Dn, fbn = DB, fbB; info = None
        else:
            nodes = run_nodes(items); F, PARS = all_pairs_dp(nodes, r)
            bvals = [look(DB, nodes[n2][3], 'end', fbB) for n2 in range(len(nodes))]
            Dn = [dict() for _ in range(12)]; fbn = (INF, None)
            for n1 in range(len(nodes)):
                tot = F[n1] + np.array([bv[0] for bv in bvals])
                n2 = int(tot.argmin()); h = int(tot[n2])
                if h >= INF: continue
                add(Dn, nodes[n1][2], 'start', h, (n1, n2, bvals[n2][1]))
                if h + 9 < fbn[0]: fbn = (h + 9, (n1, n2, bvals[n2][1]))
            info = (nodes, PARS, r)
        best = None
        for (s, e, ic), tagA in SVERS[A]:
            g, ref = look(Dn, e, 'end', fbn)
            tot = jc(prev, s) + ic + g
            if best is None or tot < best[0]: best = (tot, tagA, ref)
        if best[0] - old < 2: cands.append((best[0] - old, A, B, info, best[1], best[2]))
    cands.sort(key=lambda c: c[0])
    improved = None; tried = []
    for (est, A, B, info, tagA, ref) in cands[:40]:
        iA, jA = R[A]; iB, jB = R[B]
        if info is None:
            mid = [tagA, ref]
        else:
            nodes, PARS, r = info; n1, n2, tagB = ref
            par, own = PARS[n1]
            seq = path_back(par, own, (1 << r) - 1, n2)
            assert seq[0] == n1
            mid = [tagA] + [nodes[q][1] for q in seq] + [tagB]
        newP = P[:iA] + mid + P[jB + 1:]
        L2 = plen(newP); tried.append((L2 - cur, est, A, B, 0 if info is None else info[2]))
        if L2 < cur and (improved is None or L2 < improved[0]): improved = (L2, newP, tried[-1])
    tried.sort()
    print('round', rnd, 'pairs', len(pairs), 'cands', len(cands), 'best exact', tried[:5], flush=True)
    if not improved: break
    cur, P = improved[0], improved[1]
    print('applied', improved[2], '->', cur, flush=True)
    pickle.dump(dict(P=P), open(sys.argv[2], 'wb'))
pickle.dump(dict(P=P), open(sys.argv[2], 'wb'))
print('final', cur)
