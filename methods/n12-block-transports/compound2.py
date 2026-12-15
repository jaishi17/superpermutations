"""compound2.py PLAN.pkl OUT.pkl : compound move with weight-2 connector versions next to the stretch.

As compound.py (transport of a version into a block's stretch position + exact re-optimisation of the connector runs
on both sides), and in addition the connector adjacent to the stretch may be written at any harvested weight-2 version
(src/harvest2.py, cut cost 1).  Item types: ('seg', i), ('str', A, rev, tz, k, B), ('cv', t, v) weight-3 version v of
smallv.pkl (v = -1: original piece), ('cv2', t, j) harvested weight-2 version j of smallv2.pkl."""
import pickle, sys
import numpy as np
sys.path.insert(0, 'src')
from plan import *
VV = pickle.load(open(WD + 'smallv.pkl', 'rb'))['versions']
V2 = pickle.load(open(WD + 'smallv2.pkl', 'rb'))['versions2']
segof_t = {S[i]['t']: i for i in range(NS)}
P = pickle.load(open(sys.argv[1], 'rb'))['P']
INF = 10 ** 6


def words(it):
    if it[0] == 'cv':
        _, t, v = it
        if v < 0: return item_words(('seg', segof_t[t]))
        a, b, c, tag = VV[t][v]; return a, b, c
    if it[0] == 'cv2':
        a, b, c, tag = V2[it[1]][it[2]]; return a, b, c
    return item_words(it)


def trail_of(it):
    if it[0] == 'seg': return S[it[1]]['t']
    if it[0] in ('cv', 'cv2'): return it[1]
    return None


def is_conn(it):
    return it[0] in ('cv', 'cv2') or (it[0] == 'seg' and K[it[1]] == 'C')


def blockof(it):
    if it[0] == 'str': return it[5], 'M'
    if it[0] in ('cv', 'cv2'): return None, 'C'
    return blk[it[1]], K[it[1]]


def run_nodes(items):
    """nodes (trail index, item, start, end, cut): the 20 weight-3 versions of each trail + the item as it is"""
    nodes = []
    for a, it in enumerate(items):
        t = trail_of(it)
        for v in range(len(VV[t])):
            s, e, c, tag = VV[t][v]; nodes.append((a, ('cv', t, v), s, e, c))
        s, e, c = words(it); nodes.append((a, it, s, e, c))
    return nodes


def subset_dp(nodes, r, first_cost, J):
    NN = len(nodes)
    own = np.array([x[0] for x in nodes])
    dp = np.full((1 << r, NN), INF, dtype=np.int64)
    par = np.full((1 << r, NN), -1, dtype=np.int64)
    for n_ in range(NN): dp[1 << own[n_], n_] = first_cost[n_]
    for mask in range(1, 1 << r):
        row = dp[mask]
        if row.min() >= INF: continue
        cand = row[:, None] + J
        bf = cand.argmin(axis=0); bv = cand[bf, np.arange(NN)]
        for b in range(r):
            if mask >> b & 1: continue
            nm = mask | (1 << b); sel = (own == b) & (bv < dp[nm])
            dp[nm][sel] = bv[sel]; par[nm][sel] = bf[sel]
    return dp, par, own


def path_back(par, own, mask, n_):
    seq = []
    while n_ >= 0:
        seq.append(n_); p = int(par[mask][n_]); mask ^= (1 << own[n_]); n_ = p
    return seq[::-1]


def jmat_fwd(nodes):
    NN = len(nodes); J = np.empty((NN, NN), dtype=np.int64)
    for m in range(NN):
        e = nodes[m][3]
        for n_ in range(NN):
            J[m, n_] = jc(e, nodes[n_][2]) + nodes[n_][4] if nodes[m][0] != nodes[n_][0] else INF
    return J


def jmat_bwd(nodes):
    NN = len(nodes); J = np.empty((NN, NN), dtype=np.int64)
    for m in range(NN):
        for n_ in range(NN):
            J[m, n_] = jc(nodes[n_][3], nodes[m][2]) + nodes[n_][4] if nodes[m][0] != nodes[n_][0] else INF
    return J


SVERS = {}
for B in E:
    SVERS[B] = [(version_words(A, B, rev, tz, k), ('str', A, rev, tz, k, B)) for A in SOURCES for rev in (0, 1)
                for tz in (0, 1) for k in range(7)]


def plen(P):
    Wd = [words(it) for it in P]
    tot = sum(w[2] for w in Wd) + sum(jc(Wd[i - 1][1], Wd[i][0]) for i in range(1, len(Wd)))
    base = sum(cut[S[i]['t']] for i in range(NS)) + sum(S[i]['w'] - 3 for i in range(1, NS))
    return BASE_LEN + tot - base


def add_entry(D, key_word, side, cost, ref):
    for kk in range(1, 12):
        key = key_word[-kk:] if side == 'end' else key_word[:kk]
        if cost < D[kk].get(key, (INF,))[0]: D[kk][key] = (cost, ref)


def lookup(D, w, side, fallback):
    best = fallback
    for kk in range(11, 0, -1):
        v = D[kk].get(w[:kk] if side == 'start' else w[-kk:])
        if v and v[0] + 9 - kk < best[0]: best = (v[0] + 9 - kk, v[1])
    return best


cur_len = plen(P)
print('start', cur_len, flush=True)
for it_round in range(20):
    cand_list = []
    for B in E:
        pos = [x for x in range(len(P)) if blockof(P[x]) == (B, 'M')]
        runs = []
        for x in pos:
            if runs and runs[-1][1] == x - 1: runs[-1][1] = x
            else: runs.append([x, x])
        for h, (i, j) in enumerate(runs):
            keep = [x for x in range(len(P)) if not (blockof(P[x]) == (B, 'M') and not (i <= x <= j))]
            seq = [P[x] for x in keep]
            hi = keep.index(i); hj = keep.index(j)
            seq = seq[:hi] + [('HOLE',)] + seq[hj + 1:]
            k0 = hi
            a = k0 - 1
            while a >= 0 and is_conn(seq[a]): a -= 1
            b = k0 + 1
            while b < len(seq) and is_conn(seq[b]): b += 1
            left = seq[a + 1:k0]; right = seq[k0 + 1:b]
            Lw = words(seq[a])[1] if a >= 0 else None
            Rw = words(seq[b])[0] if b < len(seq) else None
            if len(left) > 8 or len(right) > 8: continue
            Ld = [dict() for _ in range(12)]; Lfall = (INF, None)
            Rd = [dict() for _ in range(12)]; Rfall = (INF, None)
            Linfo = Rinfo = None
            if left:
                nodes = run_nodes(left); r = len(left); full = (1 << r) - 1
                fc = np.array([(jc(Lw, nd[2]) if Lw else 0) + nd[4] for nd in nodes], dtype=np.int64)
                dp, par, own = subset_dp(nodes, r, fc, jmat_fwd(nodes))
                for n_, nd in enumerate(nodes):
                    f = int(dp[full][n_])
                    if f < INF:
                        add_entry(Ld, nd[3], 'end', f, ('n', n_))
                        if f + 9 < Lfall[0]: Lfall = (f + 9, ('n', n_))
                # weight-2 versions for the last connector (adjacent to the stretch)
                for bt in range(r):
                    t = trail_of(left[bt]); rest = full ^ (1 << bt)
                    if rest:
                        row = dp[rest]; Dm = [dict() for _ in range(12)]; mrow = (INF, -1)
                        for m in range(len(nodes)):
                            if row[m] < INF:
                                add_entry(Dm, nodes[m][3], 'end', int(row[m]), m)
                                if row[m] + 9 < mrow[0]: mrow = (int(row[m]) + 9, m)
                    for xi, (xs, xe, xc, tag) in enumerate(V2[t]):
                        if rest:
                            cst, m = lookup(Dm, xs, 'start', mrow)
                        else:
                            cst, m = (jc(Lw, xs) if Lw else 0), -1
                        cst += xc
                        add_entry(Ld, xe, 'end', cst, ('w2', bt, xi, m))
                        if cst + 9 < Lfall[0]: Lfall = (cst + 9, ('w2', bt, xi, m))
                Linfo = (nodes, par, own, r)
            if right:
                nodes2 = run_nodes(right); r2 = len(right); full2 = (1 << r2) - 1
                fc2 = np.array([(jc(nd[3], Rw) if Rw else 0) + nd[4] for nd in nodes2], dtype=np.int64)
                dp2, par2, own2 = subset_dp(nodes2, r2, fc2, jmat_bwd(nodes2))
                for n_, nd in enumerate(nodes2):
                    g = int(dp2[full2][n_])
                    if g < INF:
                        add_entry(Rd, nd[2], 'start', g, ('n', n_))
                        if g + 9 < Rfall[0]: Rfall = (g + 9, ('n', n_))
                for bt in range(r2):
                    t = trail_of(right[bt]); rest = full2 ^ (1 << bt)
                    if rest:
                        row = dp2[rest]; Dm = [dict() for _ in range(12)]; mrow = (INF, -1)
                        for m in range(len(nodes2)):
                            if row[m] < INF:
                                add_entry(Dm, nodes2[m][2], 'start', int(row[m]), m)
                                if row[m] + 9 < mrow[0]: mrow = (int(row[m]) + 9, m)
                    for xi, (xs, xe, xc, tag) in enumerate(V2[t]):
                        if rest:
                            cst, m = lookup(Dm, xe, 'end', mrow)
                        else:
                            cst, m = (jc(xe, Rw) if Rw else 0), -1
                        cst += xc
                        add_entry(Rd, xs, 'start', cst, ('w2', bt, xi, m))
                        if cst + 9 < Rfall[0]: Rfall = (cst + 9, ('w2', bt, xi, m))
                Rinfo = (nodes2, par2, own2, r2)
            bestc = None
            for (s_, e_, ic), tag in SVERS[B]:
                if left: ci, ni = lookup(Ld, s_, 'start', Lfall)
                else: ci, ni = (jc(Lw, s_) if Lw else 0), None
                if right: co, no = lookup(Rd, e_, 'end', Rfall)
                else: co, no = (jc(e_, Rw) if Rw else 0), None
                tot = ci + ic + co
                if bestc is None or tot < bestc[0]:
                    bestc = (tot, B, h, tag, ni, no, a, b, Linfo, Rinfo, left, right)
            cand_list.append(bestc)
    improved = None; trials = []
    for c in cand_list:
        tot, B, h, tag, ni, no, a, b, Linfo, Rinfo, left, right = c
        pos = [x for x in range(len(P)) if blockof(P[x]) == (B, 'M')]
        runs = []
        for x in pos:
            if runs and runs[-1][1] == x - 1: runs[-1][1] = x
            else: runs.append([x, x])
        i, j = runs[h]
        keep = [x for x in range(len(P)) if not (blockof(P[x]) == (B, 'M') and not (i <= x <= j))]
        seq = [P[x] for x in keep]
        hi = keep.index(i); hj = keep.index(j)
        seq = seq[:hi] + [('HOLE',)] + seq[hj + 1:]
        left_new = []; right_new = []
        if Linfo:
            nodes, par, own, r = Linfo; full = (1 << r) - 1
            if ni[0] == 'n':
                left_new = [nodes[q][1] for q in path_back(par, own, full, ni[1])]
            else:
                _, bt, xi, m = ni
                pre = [nodes[q][1] for q in path_back(par, own, full ^ (1 << bt), m)] if m >= 0 else []
                left_new = pre + [('cv2', trail_of(left[bt]), xi)]
        if Rinfo:
            nodes2, par2, own2, r2 = Rinfo; full2 = (1 << r2) - 1
            if no[0] == 'n':
                right_new = [nodes2[q][1] for q in path_back(par2, own2, full2, no[1])][::-1]
            else:
                _, bt, xi, m = no
                post = [nodes2[q][1] for q in path_back(par2, own2, full2 ^ (1 << bt), m)][::-1] if m >= 0 else []
                right_new = [('cv2', trail_of(right[bt]), xi)] + post
        newP = seq[:a + 1] + left_new + [tag] + right_new + seq[b:]
        assert len(newP) == len(seq) + (0 if True else 0), 'length'
        L2 = plen(newP)
        trials.append((L2 - cur_len, (B, h), tag))
        if L2 < cur_len and (improved is None or L2 < improved[0]):
            improved = (L2, (B, h), tag, newP)
    trials.sort()
    print('round', it_round, 'best exact deltas', trials[:6], flush=True)
    if not improved:
        break
    L2, key, tag, newP = improved
    print('round', it_round, 'applied', key, tag, cur_len, '->', L2, flush=True)
    P = newP; cur_len = L2
    pickle.dump(dict(P=P), open(sys.argv[2], 'wb'))
pickle.dump(dict(P=P), open(sys.argv[2], 'wb'))
print('final', cur_len)
