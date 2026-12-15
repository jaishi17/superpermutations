"""mkA.py PLAN.pkl OUT_PREFIX - write an absorption selection (reimage13, session 3): OUT_PREFIX.sel, .orient,
.sigma.pkl, .stats.  Rows: gcheck272.build (pure images, block type override plan['rtype'], record cross units
touching re-imaged holes undone, exchanges applied); exact recount.
Orientation (s/z roles per loop):
  * loops outside re-imaged holes keep the record orientation;
  * a re-imaged hole of its own record type: loop sigma_k(l) takes the orientation of l (mksel272), sigma_k = letter
    map record image -> new image;
  * every walk that contains a record carrier loop (a MERGED walk) takes that carrier's orientation;
  * leftover walks and rowless loops inside one re-imaged hole k keep their RELATIVE orientation (mkrelor.py):
    same type: OR0(preimage) XOR flip_k, flip_k = majority flip of the hole's largest merged old walk;
    changed type (no record pattern exists): the orientation of the hole's largest merged walk (else the record
    majority of the hole);
  * any other walk with mixed orientation takes its first loop's orientation (reported).
Stats: Q, D, walks, walk trails, total trails, B = trails of walks containing record carrier loops, S = total - B
(small pieces), c* = (1,757,087 - Q - 2B) / S."""
import numpy as np, sys, pickle, collections
sys.path.insert(0, 'research/record-search/reimage13/src')
import abscore as AC
import gcheck272 as G
K = 11
plan = pickle.load(open(sys.argv[1], 'rb')); pre = sys.argv[2]
c = G.load(); hp = c['hp']; holes = hp['holes']; FREE = hp['FREE']; IMG = hp['IMG']
X0 = c['X']; OR0 = c['OR']; wid0 = c['wid']; walks = c['walks']; ccs = c['ccs']; oc = c['oc']
rt = plan.get('rtype', {})
X, V, OR, broken = G.build(plan)
r = G.recount(X, V)
def rank_of(S):
    S = np.asarray(S, dtype=np.int64)
    if S.ndim == 1: S = S[None, :]
    code = G.canon_code(S); i = np.searchsorted(ccs, code); assert (ccs[i] == code).all(); return oc[i]
def phi(hd, t):
    rr, sp = IMG[t]; m = [0] * K
    for j in range(8): m[j] = hd['h'][(j + rr) % 8]
    for i in range(3): m[8 + i] = FREE[sp[i]]
    return m
wid1 = r['wid']; nw1 = int(wid1.max()) + 1
iscarw = np.array([w['ext'] > 1000 for w in walks])
iscarl0 = (wid0 >= 0) & iscarw[np.clip(wid0, 0, None)]
# merged walks and their carrier orientation
carr_or = np.full(nw1, -1, dtype=np.int64); both = 0
cl = np.flatnonzero(iscarl0 & (wid1 >= 0))
for w1, o in zip(wid1[cl].tolist(), OR0[cl].tolist()):
    if carr_or[w1] < 0: carr_or[w1] = o
    elif carr_or[w1] != o: both += 1
merged = carr_or >= 0
# B and S
T1 = np.array([t for (n, t) in r['wT']]); B = int(T1[merged].sum()); S = int(r['total'] - B)
cstar = (1757087 - r['Q'] - 2 * B) / S
print('B (trails of merged/carrier walks) %d, S (small pieces) %d, c* %.3f; walks joining carriers of both orientations: %d' % (B, S, cstar, both))
# orientation
ORn = OR0.copy(); sigma = {}; owner = np.full(len(V), -1, dtype=np.int64); prel = np.full(len(V), -1, dtype=np.int64)
for k, t1 in plan['reimage'].items():
    hd = holes[k]; t0 = IMG.index((hd['img'][0], tuple(hd['img'][1])))
    p0 = phi(hd, t0); p1 = phi(hd, t1); inv0 = {p0[j]: j for j in range(K)}
    s = [p1[inv0[a]] for a in range(K)]; sigma[k] = s
    L = np.asarray(hd['loops'], dtype=np.int64)
    N = rank_of(np.array(s, dtype=np.int64)[X0[L].astype(np.int64)])
    owner[N] = k; prel[N] = L
    if rt.get(k, hd['type']) == hd['type']: ORn[N] = OR0[L]
rows = np.flatnonzero(wid1 >= 0)
ORn[rows[merged[wid1[rows]]]] = carr_or[wid1[rows[merged[wid1[rows]]]]].astype(np.uint8)
st = collections.Counter(); flip = {}; base = {}
for k in plan['reimage']:
    hd = holes[k]; L = np.asarray(hd['loops'], dtype=np.int64)
    N = rank_of(np.array(sigma[k], dtype=np.int64)[X0[L].astype(np.int64)])
    m = (wid1[N] >= 0) & merged[np.clip(wid1[N], 0, None)]
    same = rt.get(k, hd['type']) == hd['type']
    if same:
        if not m.any(): flip[k] = 0; st['same type, nothing merged'] += 1; continue
        w0 = wid0[L[m]]; big = collections.Counter(w0.tolist()).most_common(1)[0][0]
        sel = m & (wid0[L] == big)
        f = float((ORn[N[sel]] != OR0[L[sel]]).mean()); flip[k] = int(f > 0.5)
        st['same type flip=%d' % flip[k]] += 1
    else:
        if m.any():
            w1s = wid1[N[m]]; big = collections.Counter(w1s.tolist()).most_common(1)[0][0]; base[k] = int(carr_or[big])
            st['changed type, merged'] += 1
        else:
            base[k] = int(round(float(OR0[L].mean()))); st['changed type, nothing merged'] += 1
byw = collections.defaultdict(list)
for li in rows[~merged[wid1[rows]]].tolist(): byw[int(wid1[li])].append(li)
for w1, ls in byw.items():
    ls = np.asarray(ls); ks = set(owner[ls].tolist())
    if -1 in ks or len(ks) != 1: continue
    k = ks.pop()
    if k in base: ORn[ls] = base[k]; st['leftover walks (changed type)'] += 1; continue
    new = OR0[prel[ls]] ^ flip[k]
    if new.min() != new.max(): st['leftover walk with nonuniform preimage (first-loop rule)'] += 1; continue
    ORn[ls] = new; st['leftover walks (same type)'] += 1
dl = np.flatnonzero((wid1 < 0) & (owner >= 0))
for li in dl.tolist():
    k = int(owner[li])
    ORn[li] = base[k] if k in base else (OR0[prel[li]] ^ flip[k]); st['rowless loops in re-imaged holes'] += 1
# uniformity: first-loop rule for anything left mixed
first = {}; mixed = collections.Counter()
for li in rows[np.argsort(wid1[rows], kind='stable')].tolist():
    w1 = int(wid1[li])
    if w1 not in first: first[w1] = int(ORn[li])
    elif ORn[li] != first[w1]: mixed[w1] += 1; ORn[li] = first[w1]
st['walks fixed by the first-loop rule'] = len(mixed)
for kk, v in sorted(st.items()): print('orientation:', kk, v)
G.write_sel(X, V, pre, OR=ORn)
pickle.dump(sigma, open(pre + '.sigma.pkl', 'wb'))
# ---- predicted length change (orchestrator 19:40 / build13 holedel): dLength = dQ - saving(H + CW) + 0.6 N_big + NEWP
# H = re-imaged holes; CW = record carrier walks inside CHANGED merged walks (merged walks holding loops of H);
# N_big = trails of the changed merged walks; NEWP = new small pieces of re-imaged holes: per hole with leftover items
# (leftover walks inside the hole + 1 for its rowless loops) 10 for the first item and 7 for each further one.
import holeprice as HPR
chg = np.zeros(nw1, dtype=bool); ol = np.flatnonzero((owner >= 0) & (wid1 >= 0)); chg[wid1[ol]] = True; chg &= merged
CWs = set(int(x) for x in np.unique(wid0[cl[chg[wid1[cl]]]]).tolist())
N_big = int(T1[chg].sum())
items = collections.Counter(); odd = 0
for w1, ls in byw.items():
    ks = set(owner[np.asarray(ls)].tolist())
    if len(ks) == 1 and -1 not in ks: items[ks.pop()] += 1
    elif any(x >= 0 for x in ks): odd += 1
for k in set(owner[dl].tolist()): items[int(k)] += 1
NEWP = sum(10 + 7 * (n - 1) for n in items.values() if n > 0)
Hs = set(plan['reimage']); sav = HPR.saving(Hs, CWs) if Hs else 0
dQ = int(r['Q']) - 1737274
pred = dQ - sav + 0.6 * N_big + NEWP
nfull = sum(1 for k in Hs if items[k] == 0); nhub = sum(1 for k in Hs if items[k] and rt.get(k, holes[k]['type']) == 'hal')
print('prediction: dQ %d, saving(H + CW) %d (|H| %d, |CW| %d), N_big %d, NEWP %d (holes with leftovers %d, odd walks %d) => dLength %+.1f' % (
    dQ, sav, len(Hs), len(CWs), N_big, NEWP, sum(1 for v in items.values() if v), odd, pred))
ntyp = collections.Counter((holes[k]['type'], rt.get(k, holes[k]['type'])) for k in plan['reimage'])
line = 'Q %d D %d walks %d walk_trails %d total_trails %d S %d B %d cstar %.3f | re-imaged %d %s exchanges %d (record W-0272: Q 1737274 D 2008 walks 2377 total_trails 6958 S 6694 B 264 cstar 2.881)' % (
    r['Q'], r['D'], r['walks'], r['T'], r['total'], S, B, cstar, len(plan['reimage']), dict(ntyp), len(plan['exchanges']))
line += ' | N_full %d hubs %d partial %d | pred_dLength %+.1f = dQ %+d - saving(H+CW) %d + 0.6*N_big %d + new_small_pieces %d' % (
    nfull, nhub, len(Hs) - nfull - nhub, pred, dQ, sav, N_big, NEWP)
open(pre + '.stats', 'w').write(line + '\n'); print(line)
print('wrote', pre + '.sel', pre + '.orient', pre + '.sigma.pkl', pre + '.stats')
