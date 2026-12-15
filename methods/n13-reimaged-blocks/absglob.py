"""absglob.py OUT_PREFIX TL POOL.npy... - GLOBAL ABSORPTION PLAN (reimage13, session 3).
Per non-carrier hole k choose: 'R' (record rows; needs every record cross-unit partner R too) or a block type + image
ti (abscore numbering) and the exchanges that absorb its walks: root records (A in a carrier walk; dQ 0 or 11) or
hosted records (A in a neighbour hole h under image thi, walk wh, which must itself be absorbed; dQ 0).  Constraints
as globalc3.py: one image per hole, one record per walk (only under the chosen image), hosting needs the host walk
absorbed, loop-disjoint records, hosting cycles cut lazily.  Objective (half letters): minimise Q + CS*S, where S =
small pieces = trails of walks that are not absorbed + rowless loops (B, the carrier trails, is recounted exactly
afterwards).  CS env (default 5); MAXRDQ env (default 11; 0 = free records only).  Solved per connected component with CP-SAT (NW workers, default 1), TL seconds each;
PART/NPART env split the components; MERGE=a,b,... merges part solutions and writes the plan.
MODE=full (orchestrator 19:40, build13's template prices): a re-imaged hole pays only when FULLY absorbed.  Options:
  R (record form, price 0); a Djokovic image with ALL its walks absorbed (price -P_DEL + 2 if the record hole is
  Halfar); a Halfar image as HUB with its 666 absorbed (price 17 - P_DEL + dQtype, or 10 - P_DEL + dQtype when its
  52 is absorbed too; dQtype -2 for a record Djokovic hole).  Holes whose record walks touch a carrier hole stay R.
  Paid records cost their dQ.  P_DEL env (default 7.3 = 7,180 / 984).  HUBS env (default 1): Halfar hubs and
  PARTIAL Djokovic images allowed (left walks: 10 for the first, +7 each further); HUBS=0: FULL Djokovic images only.
  PARTIAL env (default = HUBS) switches the partial Djokovic images separately (HUBS=1 PARTIAL=0: hubs + FULL only).
  Minimises the total price.
Writes OUT_PREFIX.plan.pkl (gcheck272 plan: reimage, rtype, exchanges) and prints the model price."""
import numpy as np, sys, os, pickle, time, collections
sys.path.insert(0, 'research/record-search/reimage13/src')
import abscore as AC
from gcore import gstep, canon
from ortools.sat.python import cp_model
t0 = time.time()
pre = sys.argv[1]; TL = float(sys.argv[2]); FILES = sys.argv[3:]
CS = float(os.environ.get('CS', '5')); SC = 2
NW = int(os.environ.get('NW', '1'))
PART, NPART = int(os.environ.get('PART', '0')), int(os.environ.get('NPART', '1')); MERGE = os.environ.get('MERGE')
MODE = os.environ.get('MODE', 'cs'); P_DEL = float(os.environ.get('P_DEL', '7.3')); HUBS = int(os.environ.get('HUBS', '1'))
PARTIAL = int(os.environ.get('PARTIAL', str(HUBS)))      # MODE full: partial Djokovic images allowed (default = HUBS)
LEVELS = int(os.environ.get('LEVELS', '0'))               # MODE full: >0 = acyclic hosting by levels 0..LEVELS (no lazy cuts)
MAXFULL = int(os.environ.get('MAXFULL', '0'))             # MODE full: maximise N_full (FULL -1 letter, hub +0.1, no 52 bonus)
if MODE == 'full': SC = 10
K = 11; TY = AC.TYPES; holes = AC.holes; hol = AC.hol; CH = AC.CH; IMG = AC.IMG
walks = AC.c['walks']; widR = AC.wid
P = np.concatenate([np.load(f) for f in FILES]) if FILES else np.zeros((0, 13), dtype=np.int32)
root = P[:, 4] < 0
MAXRDQ = int(os.environ.get('MAXRDQ', '11'))          # 0: free records only ('without paid absorptions')
P = P[(root & (P[:, 12] <= MAXRDQ)) | (~root & (P[:, 12] <= 0))]
if os.environ.get('ONLYHAL'):                         # Halfar images only (targets and hosts): hubs, no Djokovic images
    P = P[(P[:, 1] < 48) & ((P[:, 4] < 0) | (P[:, 5] < 48))]
print('pool records', len(P), '(root %d, hosted %d) (%.0fs)' % ((P[:, 4] < 0).sum(), (P[:, 4] >= 0).sum(), time.time() - t0), flush=True)
NH = [k for k in range(len(holes)) if k not in CH]
# ---- record option R: Q, pieces (unit trails shared by their holes), unit partners
Xr = AC.X; Vr = AC.V
o_w = np.argsort(widR, kind='stable'); st_w = np.searchsorted(widR[o_w], np.arange(len(walks) + 1))
QR = {}; SR = {}; partners = collections.defaultdict(set); TOFW = {}
for k in NH:
    lp = holes[k]['loops']; vv = Vr[lp].astype(np.int64)
    QR[k] = int((K - vv[vv > 0]).sum()); s_ = float((vv == 0).sum())
    for w in set(int(x) for x in widR[lp] if x >= 0):
        assert walks[w]['ext'] <= 1000, 'carrier walk in a non-carrier hole'
        if w not in TOFW: TOFW[w] = set(int(h) for h in hol[o_w[st_w[w]:st_w[w + 1]]])
        hs = TOFW[w]
        assert all(h >= 0 for h in hs)
        s_ += walks[w]['T'] / len(hs)                 # a carrier hole's share stays with the (fixed) carrier hole
        partners[k] |= hs - {k} - CH
    SR[k] = s_
print('record option: sum Q_R %d sum S_R %.1f (%.0fs)' % (sum(QR.values()), sum(SR.values()), time.time() - t0), flush=True)
def tyof(ti): return TY[ti // 48]
def winfo(ti, w): return AC.WINFO[tyof(ti)][w]
def img_cost(ti):
    ty = tyof(ti); return AC.QOF[ty] + CS * (AC.DOF[ty] + sum(T for (_, _, T) in AC.WINFO[ty].values()))
def rec_img(k): return 48 * TY.index(holes[k]['type']) + IMG.index(holes[k]['img']) if holes[k]['type'] in TY else None
# ---- image pruning (numpy): per hole and type keep the TOPM images with the largest optimistic value
# UB(k, ti) = sum over walks of max over its records of (CS*T_w - dQ)+ (host feasibility ignored)
#           + 0.5 * (what the image can host: per hosted target walk its best value, once per (h, thi, walk))
TOPM = int(os.environ.get('TOPM', '0'))
P64 = P.astype(np.int64)
if TOPM > 0 and len(P):
    keyw = ((P64[:, 1] // 48) * 2048 + P64[:, 2]) * 64 + P64[:, 3]
    uk, inv = np.unique(keyw, return_inverse=True)
    Tu = np.array([AC.WINFO[TY[int(u) // (2048 * 64)]][((int(u) // 64) % 2048, int(u) % 64)][2] for u in uk], dtype=float)
    val = CS * Tu[inv] - P64[:, 12]
    key4 = ((P64[:, 0] * 256 + P64[:, 1]) * 2048 + P64[:, 2]) * 64 + P64[:, 3]
    u4, inv4 = np.unique(key4, return_inverse=True)
    best4 = np.full(len(u4), -1e9); np.maximum.at(best4, inv4, val)
    ub = collections.defaultdict(float)
    for kt, v in zip((u4 // (2048 * 64)).tolist(), np.maximum(best4, 0).tolist()): ub[kt] += v
    hm = P64[:, 4] >= 0
    pairs = np.unique(np.stack([P64[hm, 4] * 256 + P64[hm, 5], inv4[hm]], 1), axis=0)
    for hk, v in zip(pairs[:, 0].tolist(), (0.5 * np.maximum(best4[pairs[:, 1]], 0)).tolist()): ub[hk] += v
    byk = collections.defaultdict(list)
    for kt, v in ub.items(): byk[(kt // 256, (kt % 256) // 48)].append((v, kt))
    keepi = set()
    for key, lst in byk.items():
        for v, kt in sorted(lst, reverse=True)[:TOPM]: keepi.add(kt)
    ka = np.array(sorted(keepi), dtype=np.int64)
    m = np.isin(P64[:, 0] * 256 + P64[:, 1], ka) & (~hm | np.isin(P64[:, 4] * 256 + P64[:, 5], ka))
    P = P[m]; P64 = P64[m]
    print('image pruning TOPM %d: images kept %d, records %d (root %d, hosted %d) (%.0fs)' % (TOPM, len(keepi), len(P), (P[:, 4] < 0).sum(), (P[:, 4] >= 0).sum(), time.time() - t0), flush=True)
# ---- MODE full: holes touching a carrier hole through a record unit stay R; an image survives only if it CAN be
# completed: Djokovic image: every walk has a record; Halfar image: its 666 has a record.  Iterated with the hosts.
FORCE_R = set()
if MODE == 'full':
    for k in NH:
        for w in set(int(x) for x in widR[holes[k]['loops']] if x >= 0):
            if TOFW[w] & CH: FORCE_R.add(k)
    print('MODE full: holes forced R (record unit through a carrier hole):', sorted(FORCE_R), flush=True)
    WALKS = {ty: sorted(AC.WINFO[ty]) for ty in TY}
    for it in range(20):
        n0 = len(P64)
        kt = P64[:, 0] * 256 + P64[:, 1]
        wk = (kt * 2048 + P64[:, 2]) * 64 + P64[:, 3]
        have = set(np.unique(wk).tolist())
        ok_img = set()
        for x in np.unique(kt).tolist():
            k, ti = x // 256, x % 256
            if k in FORCE_R: continue
            ty = TY[ti // 48]
            if ty == 'hal':
                if not HUBS: continue
                if all(((x * 2048 + w[0]) * 64 + w[1]) in have for w in WALKS[ty] if w[0] == 666): ok_img.add(x)
            else:
                nh_ = sum(1 for w in WALKS[ty] if ((x * 2048 + w[0]) * 64 + w[1]) in have)
                if nh_ == len(WALKS[ty]) or (PARTIAL and nh_ >= len(WALKS[ty]) - 1): ok_img.add(x)
        oa = np.array(sorted(ok_img), dtype=np.int64)
        hm_ = P64[:, 4] >= 0
        m = np.isin(kt, oa) & (~hm_ | np.isin(P64[:, 4] * 256 + P64[:, 5], oa))
        P = P[m]; P64 = P64[m]
        if len(P64) == n0: break
    print('MODE full: completable images %d, records %d (root %d, hosted %d) after %d rounds (%.0fs)' % (len(ok_img), len(P64), (P64[:, 4] < 0).sum(), (P64[:, 4] >= 0).sum(), it + 1, time.time() - t0), flush=True)
# ---- components (union-find over holes: hosting pairs, shared loops of root records, record units)
par = {k: k for k in NH}
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
def union(a, b):
    a, b = find(a), find(b)
    if a != b: par[a] = b
hm = P64[:, 4] >= 0
for k, h in np.unique(P64[hm][:, [0, 4]], axis=0).tolist(): union(k, h)
lk = np.unique(np.concatenate([P64[:, [8, 0]], P64[:, [9, 0]], P64[:, [10, 0]], P64[:, [11, 0]]]), axis=0)
same = np.flatnonzero(lk[1:, 0] == lk[:-1, 0])
for i in same.tolist(): union(int(lk[i, 1]), int(lk[i + 1, 1]))
for k in NH:
    for h in partners[k]: union(k, h)
comp = collections.defaultdict(list)
for k in NH: comp[find(k)].append(k)
cid = np.array([find(int(k)) for k in P64[:, 0]], dtype=np.int64) if len(P) else np.zeros(0, dtype=np.int64)
oc_ = np.argsort(cid, kind='stable'); ucid, st_c = np.unique(cid[oc_], return_index=True); st_c = list(st_c) + [len(cid)]
recs_by = collections.defaultdict(list)
for i, cc in enumerate(ucid.tolist()): recs_by[cc] = oc_[st_c[i]:st_c[i + 1]].tolist()
class _RV:
    def __getitem__(self, j): return tuple(int(x) for x in P64[j])
R_ = _RV()
print('components', len(comp), 'sizes', sorted(collections.Counter(len(v) for v in comp.values()).items()), '(%.0fs)' % (time.time() - t0), flush=True)
if os.environ.get('DUMPCOMP'): pickle.dump(dict(comp), open(os.environ['DUMPCOMP'], 'wb'))
def solve(rt, tl):
    ks = comp[rt]; js = recs_by[rt]; tstart = time.time(); cuts = []
    RJ = {j: R_[j] for j in js}
    opts = {k: set([rec_img(k)] if rec_img(k) is not None else []) for k in ks}
    for j in js:
        opts[RJ[j][0]].add(RJ[j][1])
        if RJ[j][4] >= 0: opts[RJ[j][4]].add(RJ[j][5])
    absorb = collections.defaultdict(list); byloop = collections.defaultdict(list); edge = collections.defaultdict(list)
    for j in js:
        k, ti, ws, wr, h, thi, hs, hr = RJ[j][:8]
        absorb[(k, ti, (ws, wr))].append(j)
        for l in RJ[j][8:12]: byloop[l].append(j)
        if h >= 0: edge[((k, (ws, wr)), (h, (hs, hr)))].append(j)
    best = None
    for rnd in range(40):
        left = tl - (time.time() - tstart)
        if left <= 1: break
        m = cp_model.CpModel()
        y = {(k, o): m.NewBoolVar('') for k in ks for o in (['R'] + sorted(opts[k]))}
        for k in ks: m.Add(sum(y[(k, o)] for o in ['R'] + sorted(opts[k])) == 1)
        for k in ks:
            for h in partners[k]:
                if (h, 'R') in y: m.Add(y[(k, 'R')] <= y[(h, 'R')])
        z = {j: m.NewBoolVar('') for j in js}
        for (k, ti, w), lst in absorb.items(): m.Add(sum(z[j] for j in lst) <= y[(k, ti)])
        obj = []
        for j in js:
            k, ti, ws, wr, h, thi, hs, hr = RJ[j][:8]
            if h >= 0:
                sup = absorb.get((h, thi, (hs, hr)), [])
                if not sup: m.Add(z[j] == 0); continue
                m.Add(z[j] <= sum(z[q] for q in sup))
            obj.append(-int(round(SC * (CS * winfo(ti, (ws, wr))[2] - RJ[j][12]))) * z[j])
        for l, lst in byloop.items():
            if len(lst) > 1: m.Add(sum(z[j] for j in lst) <= 1)
        for cyc in cuts: m.Add(sum(z[j] for e_ in cyc for j in edge[e_]) <= len(cyc) - 1)
        for (k, o), v in y.items():
            cst = (QR[k] + CS * SR[k]) if o == 'R' else img_cost(o)
            obj.append((int(round(SC * cst)) + (0 if o == 'R' else 1)) * v)      # +1 half letter: R wins ties
        m.Minimize(sum(obj))
        if best is not None:
            for (k, o), v in y.items(): m.AddHint(v, 1 if best[0].get(k) == o else 0)
            for j in js: m.AddHint(z[j], 1 if j in best[1] else 0)
        else:
            for (k, o), v in y.items(): m.AddHint(v, 1 if o == 'R' else 0)
        sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = max(1.0, left); sv.parameters.num_workers = NW
        sv.parameters.linearization_level = 2
        st = sv.Solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): break
        ys = {k: o for (k, o), v in y.items() if sv.Value(v)}
        zs = [j for j in js if sv.Value(z[j])]
        nxt = {}
        for j in zs:
            k, ti, ws, wr, h, thi, hs, hr = RJ[j][:8]
            if h >= 0: nxt[(k, (ws, wr))] = (h, (hs, hr))
        cyc_found = []; done_ = set()
        for s0 in nxt:
            path = []; pos = {}; u = s0
            while u in nxt and u not in done_ and u not in pos: pos[u] = len(path); path.append(u); u = nxt[u]
            if u in pos:
                cyc = path[pos[u]:]; cyc_found.append([(cyc[i], cyc[(i + 1) % len(cyc)]) for i in range(len(cyc))])
            done_ |= set(path)
        status = 'OPTIMAL' if st == cp_model.OPTIMAL else 'FEASIBLE'
        if not cyc_found:
            return (status, sv.ObjectiveValue() / SC, ys, zs, sv.BestObjectiveBound() / SC, rnd)
        best = None; cuts += cyc_found
    return None
def solve_full(rt, tl):
    ks = comp[rt]; js = recs_by[rt]; tstart = time.time(); cuts = []
    RJ = {j: R_[j] for j in js}
    opts = {k: set() for k in ks}
    for j in js: opts[RJ[j][0]].add(RJ[j][1])
    absorb = collections.defaultdict(list); byloop = collections.defaultdict(list); edge = collections.defaultdict(list)
    for j in js:
        k, ti, ws, wr, h, thi, hs, hr = RJ[j][:8]
        absorb[(k, ti, (ws, wr))].append(j)
        for l in RJ[j][8:12]: byloop[l].append(j)
        if h >= 0: edge[((k, (ws, wr)), (h, (hs, hr)))].append(j)
    best = None
    for rnd in range(60):
        left = tl - (time.time() - tstart)
        if left <= 1: break
        m = cp_model.CpModel()
        y = {(k, o): m.NewBoolVar('') for k in ks for o in (['R'] + sorted(opts[k]))}
        for k in ks: m.Add(sum(y[(k, o)] for o in ['R'] + sorted(opts[k])) == 1)
        for k in ks:
            for h in partners[k]:
                if (h, 'R') in y: m.Add(y[(k, 'R')] == y[(h, 'R')])
        z = {j: m.NewBoolVar('') for j in js}
        obj = []
        for k in ks:
            rec_hal = holes[k]['type'] == 'hal'
            for o in sorted(opts[k]):
                ty = tyof(o); v = y[(k, o)]
                if ty == 'hal':
                    w666 = [w for w in AC.WINFO['hal'] if w[0] == 666][0]; w52 = [w for w in AC.WINFO['hal'] if w[0] == 52][0]
                    m.Add(sum(z[j] for j in absorb.get((k, o, w666), [])) == v)
                    a52 = absorb.get((k, o, w52), [])
                    m.Add(sum(z[j] for j in a52) <= v)
                    dqt = 0 if rec_hal else -2
                    if MAXFULL: obj.append(1 * v); continue
                    obj.append(int(round(SC * (17 - P_DEL + dqt))) * v)
                    for j in a52: obj.append(-int(round(SC * 7)) * z[j])
                else:
                    dqt = (AC.QOF[ty] - 448) if rec_hal else (AC.QOF[ty] - 450)
                    obj.append((-SC if MAXFULL else int(round(SC * (-P_DEL + dqt)))) * v)
                    if not PARTIAL:
                        for w in AC.WINFO[ty]: m.Add(sum(z[j] for j in absorb.get((k, o, w), [])) == v)
                    else:                       # partial: 10 for the first left walk, +7 for each further one
                        full = m.NewBoolVar(''); m.Add(full <= v); aw = []
                        for w in AC.WINFO[ty]:
                            lst = absorb.get((k, o, w), []); a = sum(z[j] for j in lst) if lst else 0
                            m.Add(a <= v) if lst else None
                            if lst: m.Add(full <= a)
                            else: m.Add(full == 0)
                            aw.append(a)
                        nleft = len(AC.WINFO[ty]) * v - sum(aw)
                        obj.append(int(round(SC * 7)) * nleft); obj.append(int(round(SC * 3)) * (v - full))
        for j in js:
            k, ti, ws, wr, h, thi, hs, hr = RJ[j][:8]
            if (k, ti, (ws, wr)) not in absorb: continue
            if h >= 0:
                sup = absorb.get((h, thi, (hs, hr)), [])
                if not sup or (h, thi) not in y: m.Add(z[j] == 0); continue
                m.Add(z[j] <= sum(z[q] for q in sup))
            if RJ[j][12]: obj.append(int(round(SC * RJ[j][12])) * z[j])
        for l, lst in byloop.items():
            if len(lst) > 1: m.Add(sum(z[j] for j in lst) <= 1)
        for cyc in cuts: m.Add(sum(z[j] for e_ in cyc for j in edge[e_]) <= len(cyc) - 1)
        if LEVELS:                      # grounding by levels: a hosted walk sits one level above its host walk
            lev = {}
            for j in js:
                k, ti, ws, wr, h, thi, hs, hr = RJ[j][:8]
                if h < 0 or (k, ti, (ws, wr)) not in absorb: continue
                for key in ((k, ws, wr), (h, hs, hr)):
                    if key not in lev: lev[key] = m.NewIntVar(0, LEVELS, '')
                m.Add(lev[(k, ws, wr)] >= lev[(h, hs, hr)] + 1).OnlyEnforceIf(z[j])
        m.Minimize(sum(obj) if obj else 0)
        if best is not None:
            for (k, o), v in y.items(): m.AddHint(v, 1 if best[0].get(k) == o else 0)
            for j in js: m.AddHint(z[j], 1 if j in best[1] else 0)
        else:
            for (k, o), v in y.items(): m.AddHint(v, 1 if o == HINT_IMG.get(k, 'R') else 0)
            for j in js: m.AddHint(z[j], 1 if (RJ[j][11], RJ[j][8], RJ[j][9], RJ[j][10]) in HINT_KEYS else 0)
        sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = max(1.0, left); sv.parameters.num_workers = NW
        sv.parameters.linearization_level = 2
        st = sv.Solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): break
        ys = {k: o for (k, o), v in y.items() if sv.Value(v)}
        zs = [j for j in js if sv.Value(z[j])]
        nxt = {}
        for j in zs:
            k, ti, ws, wr, h, thi, hs, hr = RJ[j][:8]
            if h >= 0: nxt[(k, (ws, wr))] = (h, (hs, hr))
        cyc_found = []; done_ = set()
        for s0 in nxt:
            path = []; pos = {}; u = s0
            while u in nxt and u not in done_ and u not in pos: pos[u] = len(path); path.append(u); u = nxt[u]
            if u in pos:
                cyc = path[pos[u]:]; cyc_found.append([(cyc[i], cyc[(i + 1) % len(cyc)]) for i in range(len(cyc))])
            done_ |= set(path)
        status = 'OPTIMAL' if st == cp_model.OPTIMAL else 'FEASIBLE'
        if not cyc_found:
            return (status, sv.ObjectiveValue() / SC, ys, zs, sv.BestObjectiveBound() / SC, rnd)
        best = None; cuts += cyc_found
    return None
HINT_IMG = {}; HINT_KEYS = set()
if os.environ.get('HINT'):                            # MODE full: start from a plan (images + exchanges matched by loops)
    _hp = pickle.load(open(os.environ['HINT'], 'rb'))
    for k, t in _hp['reimage'].items(): HINT_IMG[k] = 48 * TY.index(_hp.get('rtype', {}).get(k, holes[k]['type'])) + t
    HINT_KEYS = set((int(e['L']), int(e['A']), int(e['Ap']), int(e['B'])) for e in _hp['exchanges'])
    print('hint plan: holes %d exchanges %d' % (len(HINT_IMG), len(HINT_KEYS)), flush=True)
if MODE == 'full': solve = solve_full
order = sorted(comp, key=lambda r: (-len(recs_by[r]), r))
sol = {}
if MERGE:
    for f in MERGE.split(','): sol.update(pickle.load(open(f, 'rb')))
    print('merged component solutions', len(sol), 'of', len(comp), flush=True)
else:
    stats = collections.Counter(); objs = 0.0
    NMAXC = int(os.environ.get('NMAXC', '1000000'))       # calibration: solve only the NMAXC largest components of this part
    for n_, rt in enumerate(order[PART::NPART][:NMAXC]):
        res = solve(rt, TL)
        if res is None: stats['FAILED'] += 1; print('component of hole %d FAILED' % rt, flush=True); continue
        sol[rt] = res; stats[res[0]] += 1; objs += res[1]
        if len(recs_by[rt]) > 0:
            print('component %d (holes %d, records %d): %s %.1f bound %.1f cut rounds %d (%.0fs)' % (n_, len(comp[rt]), len(recs_by[rt]), res[0], res[1], res[4], res[5], time.time() - t0), flush=True)
    print('pass:', dict(stats), 'objective sum %.1f' % objs, '(%.0fs)' % (time.time() - t0), flush=True)
    if NPART > 1:
        pickle.dump(sol, open(pre + '.part%d' % PART, 'wb')); print('wrote', pre + '.part%d' % PART); sys.exit(0)
# ---- plan
_imc = {}
def img_of(k, ti):
    key = (k, ti // 48)
    if key not in _imc:
        if len(_imc) > 64: _imc.pop(next(iter(_imc)))
        _imc[key] = AC.images(k, tyof(ti))
    return _imc[key][ti % 48][0]
def regen(r):
    k, ti, ws, wr, h, thi, hs, hr, A, Ap, B, L, dQ = r
    imk = img_of(k, ti)
    Lc = canon(tuple(int(q) for q in Xr[L])); Bc = canon(tuple(int(q) for q in Xr[B])); Ac = canon(tuple(int(q) for q in Xr[A]))
    if h < 0:
        xA = tuple(int(q) for q in Xr[A]); vA = int(Vr[A]); xAp = gstep(xA, vA); vAp = int(Vr[Ap])
    else:
        imh = img_of(h, thi)
        xA, vA, _ = imh[Ac]; xAp = gstep(xA, vA); vAp = imh[canon(xAp)][1]
    for i in range(K):
        s = (Lc[i], Lc[(i + 1) % K])
        if s[0] in AC.FREE or s[1] in AC.FREE: continue
        if AC.swap_letters(Lc, s) != Ac: continue
        res = AC.check_any(imk, Lc, s, A, xA, vA, Ap, xAp, vAp, Bc)
        if res is not None and res[2] == (A, Ap, B, L): assert res[1] == dQ; return res[3]
    raise RuntimeError('cannot regenerate record %s' % (r,))
plan = dict(reimage={}, rtype={}, exchanges=[])
cnt = collections.Counter(); price = 0.0; hl = []
for rt in comp:
    if rt not in sol:
        if MODE != 'full':
            for k in comp[rt]: price += QR[k] + CS * SR[k]
        cnt['R (no solution)'] += len(comp[rt]); continue
    stn, ob, ys, zs = sol[rt][:4]; price += ob
    ab = set((R_[j][0], (R_[j][2], R_[j][3])) for j in zs)
    for k, o in ys.items():
        if o == 'R': cnt['R'] += 1; continue
        ty = tyof(o); plan['reimage'][k] = o % 48
        if ty != holes[k]['type']: plan['rtype'][k] = ty
        cnt[(holes[k]['type'], ty)] += 1
        left = [w for w in AC.WINFO[ty] if (k, w) not in ab]
        items = len(left) + (1 if AC.DOF[ty] else 0)            # a rowless pair counts as one leftover item
        role = 'FULL' if items == 0 else ('hub' if ty == 'hal' else 'partial')
        dqt = AC.QOF[ty] - (448 if holes[k]['type'] == 'hal' else 450)
        cnt[role] += 1; hl.append((k, holes[k]['type'], ty, o % 48, role, items, dqt))
    for j in sorted(zs, key=lambda j: (int(P64[j, 0]), int(P64[j, 1]))):
        e = regen(R_[j]); plan['exchanges'].append(e)
        cnt['ex_root' if R_[j][4] < 0 else 'ex_hosted'] += 1; cnt['dQ%d' % R_[j][12]] += 1
pickle.dump(plan, open(pre + '.plan.pkl', 'wb'))
with open(pre + '.holes', 'w') as f:
    f.write('# hole record_type new_type image role leftover_items dQ_type (FULL = every walk absorbed, D 0; hub = Halfar image, 666 absorbed; partial = Djokovic image with walks left; items: leftover walks + 1 for a rowless pair)\n')
    for row in sorted(hl): f.write('%d %s %s %d %s %d %d\n' % row)
print('plan:', dict(cnt), ('model price (sum of hole prices, letters) %.1f' if MODE == 'full' else 'model price (Q + CS*S over non-carrier holes) %.1f') % price)
print('wrote', pre + '.plan.pkl', '(%.0fs)' % (time.time() - t0))
