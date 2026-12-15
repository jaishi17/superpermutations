# fillcover14b.py SEL FILLDIR FILLLIST OUTDIR [options] [fill ...]   (n14design, agent ringcover, 2026-12-04)
# Exact ring-turn cover of the 188 holes of every native fill WITH ENTRY COSTS and a turn order (CP-SAT).
# A ring (mu, C) = the 11 loops that differ only by the position of letter mu (C = cyclic order of the other 11 letters
# from the smallest).  For mu one of the fill's transport letters (3 6 B, or per fill with --transport) all members
# lie in the fill.  One turn passes every unplaced hole of its ring.
# Turn costs (placement code fillturn v2; checked EXACTLY on fill 0124A8957 with src/ringexact14.py, which applies
# fillturn's own formula to the dumpfill letters: 214 rings x all walk-trail slots, 429 (ring, entry hole) pairs):
#   11  entered from a hole of the ring placed by an EARLIER turn (429 of 429 pairs cost exactly 11);
#   11  root at a CLOSING row member y (v > 0, p = pos(mu) in the stored string X[y]):
#         v <= p <= 10  (repair-slice boundary p+1 at port v), or
#         v = 12 and p = 11  (boundary of the two port-0 slices I(0) | I(11); MISSING from the LOG's rule;
#         275 such slots in the test fill; with it the rule is exact member by member: 326 predicted, 326 found);
#   12  root at a non-closing row member with v < 12 (exact: 54 of 54 rings);
#   rows all v = 12, none closing: depends on the hole layout of the ring (exact 12..22; LOG rule: flat 21):
#         h holes in one run (cyclic ring order): 12 if h = 1 else 12 + h (exact on 36 of 36 rings); holes in
#         >= 2 runs: estimate 12 + h + 2, capped at 22 (exact 16..22; all 48 such rings: 40 exact, 8 off by 1);
#   a ring made only of holes has no entry of its own (must be entered from a hole placed earlier).
# --rule stated reproduces the LOG's rule (v = 12 rows never close; 21 for v = 12-only rings).
# --rootcosts FILE ("mu C cost ..." lines, e.g. work/turns_l1b/exactroot_<fill>.txt from ringexact14.py) overrides
# the root cost of the listed rings (exact values for a fill with a dump).
# So a cover = rings S + order; every turn is a root (cost c_R) or is entered at 11 from a hole that an earlier turn
# placed.  Optimal cost of a set S = 11 |S| + sum over the components of S (rings joined by shared holes) of
# (min c_R in the component - 11).
# CP-SAT: t_R (ring turned), root_R, integer order o_R, support s_{R'->R} for rings sharing a hole:
#   sum_R' s_{R'->R} >= t_R - root_R;  s => t_R';  s => o_R' + 1 <= o_R;  every hole covered;
#   minimise sum 11 t_R + (c_R - 11) root_R   (rings with c_R = 11 are always roots, no support variables).
# Input: SEL = the K = 12 selection (line rank + 2 = "<stored string> <v>"); it is streamed ONCE with awk for the fill
# loops only (cache OUTDIR/fillsel.txt: "rank stored v"); FILLDIR/fill_<name>.ranks (990 ranks); FILLLIST (first
# token per line = fill name).
# Output: OUTDIR/turns_<name>.txt in fillcover14.py's format, valid order (roots first):
#   "mu C entry holes..."  entry = 'row' or the rank of a hole placed by an earlier turn; holes = ranks of the holes
#   this turn places first.  Prints per fill: holes, turns, letters, turns by cost, solver status; and totals;
#   OUTDIR/summary.txt holds the same lines, renamed into place when the run ends (--nowrite: no files, print only).
# --transport FILE: lines "<k9 fill name> <3 letters>" (e.g. FILLDIR/transport.txt of src/fills14m.py; "16B" or
#   "1 6 B"): the fill's transport letters (its in-fill rings, and the letters --baseopt leaves out), instead of 36B
#   for every fill; each fill name must hold exactly the other 9 letters.  The cache OUTDIR/fillsel.txt starts with a
#   signature line (selection path, size, mtime, hash of the fill ranks); a stale cache is extracted again.
# Options: --time T (s per fill, default 60), --workers W (4; keep >= 4: with 2 workers CP-SAT hit 60 s without a
#   proof where 4 workers prove optimality in < 1 s), --eval TURNSFILE (cost of an existing cover: best
#   order, its own file order, cheapest-first greedy order as in fillturn v2; no solve),
#   --baseopt (also offer base-letter rings, in-fill holes only, OPTIMISTIC root cost 11: a lower-bound test of
#   whether rings of the other letters can gain anything; no output files).
import sys, os, argparse, subprocess, collections, time, hashlib
from math import factorial
from ortools.sat.python import cp_model

K = 12
FACT = [factorial(i) for i in range(17)]
TRANSPORT = '36B'
INF = 10 ** 6


def canon(s):
    i = s.index('0'); return s[i:] + s[:i]


def lrank(s):
    s = canon(s); used = 0; r = 0
    for j in range(1, K):
        c = int(s[j], 16); smaller = (c - 1) - bin(used & ((1 << c) - 2)).count('1'); r += smaller * FACT[K - 1 - j]; used |= 1 << c
    return r


def ringkey(x, mu):
    rest = x.replace(mu, ''); i = rest.index(min(rest)); return (mu, rest[i:] + rest[:i])


def members(key):
    mu, C = key
    return [canon(C[:g + 1] + mu + C[g + 1:]) for g in range(11)]


def cache_sig(sel, ranks):
    """first line of the cache: which selection file (path, size, mtime) and which fill loops it was made from"""
    st = os.stat(sel); h = hashlib.sha1(','.join(map(str, sorted(ranks))).encode()).hexdigest()[:16]
    return '# fillsel %s %d %d %d %s' % (os.path.abspath(sel), st.st_size, st.st_mtime_ns, len(ranks), h)


def extract(sel, ranks, cache, sig):
    """stream SEL once with awk; keep lines rank + 2 for the given ranks -> cache 'rank stored v' (after line sig)"""
    need = cache + '.need.%d' % os.getpid(); tmp = cache + '.tmp.%d' % os.getpid()   # private names: runs may overlap
    with open(need, 'w') as f:
        for r in sorted(ranks): f.write('%d\n' % (r + 2))
    prog = ('BEGIN { if ((getline t < NEED) <= 0) exit; t += 0 } '
            'FNR == t { print FNR - 2, $1, $2; if ((getline t < NEED) <= 0) exit; t += 0 }')
    t0 = time.time()
    with open(tmp, 'w') as fo:
        fo.write(sig + '\n'); fo.flush()
        subprocess.run(['awk', '-v', 'NEED=' + need, prog, sel], stdout=fo, check=True)
    os.replace(tmp, cache); os.remove(need)
    print('extracted %d loops from %s in %.0f s -> %s' % (len(ranks), sel, time.time() - t0, cache), flush=True)


def rootcost(key, mem, loops, rule='corrected'):
    """cost of a turn of ring key entered at one of its own rows (no hole of it placed earlier); mem is only checked:
    the members are walked in ring order g = 0..10 (members(key)), which the hole-run count needs"""
    mu = key[0]; best = INF; lay = []
    ring = members(key); assert set(mem) == set(ring)
    for y in ring:
        s, v = loops[y]; lay.append(v == 0)
        if v == 0: continue
        p = s.index(mu)
        if v <= p <= K - 2: return 11
        if rule == 'corrected' and v == K and p == K - 1: return 11
        best = min(best, 12 if v < K else 21)
    if best == 21 and rule == 'corrected':
        h = sum(lay); runs = sum(1 for g in range(11) if lay[g] and not lay[g - 1])
        best = 12 if h == 1 else min(22, 12 + h + (2 if runs >= 2 else 0))
    return best


class Fill:
    def __init__(self, name, loops, letters=TRANSPORT, rule='corrected', override=None):
        """loops: canonical string -> (stored string, v) for the 990 fill loops; letters: the fill's 3 transport
        letters (rings of these letters lie in the fill); override: ring -> root cost"""
        self.name = name; self.loops = loops; self.letters = letters
        self.holes = sorted(x for x, (s, v) in loops.items() if v == 0)
        R = {}
        for x in loops:
            for mu in letters:
                R.setdefault(ringkey(x, mu), []).append(x)
        for k, mem in R.items():
            assert len(mem) == 11 and set(mem) == set(members(k)), (name, k)
        self.R = R
        self.rings = sorted(k for k, mem in R.items() if any(loops[y][1] == 0 for y in mem))
        self.hs = {k: [y for y in members(k) if loops[y][1] == 0] for k in self.rings}   # holes in ring order
        self.cost = {k: rootcost(k, R[k], loops, rule) for k in self.rings}
        self.noverride = 0
        if override:
            for k in self.rings:
                if k in override: self.cost[k] = override[k]; self.noverride += 1

    def simulate(self, seq):
        """turns in the given order -> list of (key, entry, new holes, cost); turns without a new hole cost 0"""
        placed = set(); out = []
        for k in seq:
            new = [y for y in self.hs[k] if y not in placed]
            if not new: continue
            old = [y for y in self.hs[k] if y in placed]
            if old: c, ent = 11, str(lrank(old[0]))
            else: c, ent = self.cost[k], 'row'
            out.append((k, ent, new, c)); placed |= set(new)
        return out, placed

    def bestorder(self, keys):
        """optimal order of a ring set: per component (shared holes) the cheapest root first, then BFS"""
        keys = [k for k in keys if k in self.hs]
        ringsof = collections.defaultdict(list)
        for k in keys:
            for y in self.hs[k]: ringsof[y].append(k)
        seen = set(); seq = []
        for k0 in sorted(keys, key=lambda k: self.cost[k]):
            if k0 in seen: continue
            comp = [k0]; seen.add(k0); q = collections.deque([k0])
            while q:
                a = q.popleft()
                for y in self.hs[a]:
                    for b in ringsof[y]:
                        if b not in seen: seen.add(b); comp.append(b); q.append(b)
            seq.extend(comp)
        return seq

    def greedy(self, keys):
        """fillturn v2 order: every round the cheapest turn (ties: more unplaced holes)"""
        left = [k for k in keys if k in self.hs]; placed = set(); seq = []
        while left:
            best = None
            for k in left:
                new = sum(1 for y in self.hs[k] if y not in placed)
                c = 11 if any(y in placed for y in self.hs[k]) else self.cost[k]
                if new == 0: c = -1
                if best is None or (c, -new) < best[0]: best = ((c, -new), k)
            k = best[1]; left.remove(k); seq.append(k); placed |= set(self.hs[k])
        return seq

    def setcover(self, tlimit, workers):
        """fewest transport rings covering all holes (entries ignored): 11 x this is a lower bound of any cover"""
        m = cp_model.CpModel(); t = {k: m.NewBoolVar('') for k in self.rings}
        ringsof = collections.defaultdict(list)
        for k in self.rings:
            for y in self.hs[k]: ringsof[y].append(k)
        for y in self.holes: m.AddBoolOr([t[k] for k in ringsof[y]])
        m.Minimize(sum(t.values()))
        sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = tlimit; sv.parameters.num_workers = workers
        st = sv.Solve(m)
        return int(round(sv.BestObjectiveBound())), int(round(sv.ObjectiveValue())), sv.StatusName(st)

    def solve(self, tlimit, workers, extra=None):
        """exact CP-SAT; extra = optional dict key -> (holes, rootcost) of additional rings"""
        rings = list(self.rings); hs = dict(self.hs); cost = dict(self.cost)
        if extra:
            for k, (h, c) in extra.items():
                if k not in hs: rings.append(k); hs[k] = h; cost[k] = c
        N = len(rings); idx = {k: i for i, k in enumerate(rings)}
        ringsof = collections.defaultdict(list)
        for i, k in enumerate(rings):
            for y in hs[k]: ringsof[y].append(i)
        m = cp_model.CpModel()
        t = [m.NewBoolVar('t%d' % i) for i in range(N)]
        o = [m.NewIntVar(0, N - 1, 'o%d' % i) for i in range(N)]
        for y in self.holes: m.AddBoolOr([t[i] for i in ringsof[y]])
        edges = set()
        for y, lst in ringsof.items():
            for a in lst:
                for b in lst:
                    if a != b: edges.add((a, b))
        inc = collections.defaultdict(list); sv_of = {}
        for (a, b) in sorted(edges):
            if cost[rings[b]] == 11: continue
            s = m.NewBoolVar('s%d_%d' % (a, b)); sv_of[(a, b)] = s
            m.AddImplication(s, t[a]); m.AddImplication(s, t[b])
            m.Add(o[a] + 1 <= o[b]).OnlyEnforceIf(s)
            inc[b].append(s)
        obj = []; root = {}
        for i in range(N):
            c = cost[rings[i]]
            if c == 11: obj.append(11 * t[i]); continue
            if c < INF:
                r = m.NewBoolVar('r%d' % i); root[i] = r; m.AddImplication(r, t[i])
                m.Add(sum(inc[i]) + r >= t[i]); obj.append(11 * t[i] + (c - 11) * r)
            else:
                m.Add(sum(inc[i]) >= t[i]); obj.append(11 * t[i])
        m.Minimize(sum(obj))
        sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = tlimit; sv.parameters.num_workers = workers
        st = sv.Solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return None, sv.StatusName(st), None, None
        chosen = [i for i in range(N) if sv.Value(t[i])]
        isroot = {i: (cost[rings[i]] == 11 or (i in root and sv.Value(root[i]))) for i in chosen}
        # valid order: roots first (by o), then the supported turns by o
        seq = sorted(chosen, key=lambda i: (0 if isroot[i] else 1, sv.Value(o[i])))
        return [rings[i] for i in seq], sv.StatusName(st), sv.ObjectiveValue(), sv.BestObjectiveBound()


def write_turns(path, turns):
    """atomic (temp file + rename): spell14b fillbuild may read TURNDIR while covers are rewritten"""
    tmp = path + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as f:
        for (mu, C), ent, new, c in turns:
            f.write('%s %s %s %s\n' % (mu, C, ent, ' '.join(str(lrank(y)) for y in new)))
    os.replace(tmp, path)


def hist(turns):
    h = collections.Counter(c for k, e, n, c in turns)
    return ' '.join('%d:%d' % kv for kv in sorted(h.items()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('sel'); ap.add_argument('filldir'); ap.add_argument('filllist'); ap.add_argument('outdir')
    ap.add_argument('fills', nargs='*')
    ap.add_argument('--time', type=float, default=60.0); ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--eval', default=None); ap.add_argument('--baseopt', action='store_true')
    ap.add_argument('--rule', default='corrected', choices=['corrected', 'stated'])
    ap.add_argument('--rootcosts', default=None); ap.add_argument('--nowrite', action='store_true')
    ap.add_argument('--transport', default=None, help='lines "<k9 fill name> <3 letters>" (default: 36B for every fill)')
    a = ap.parse_intermixed_args()
    if a.baseopt: a.nowrite = True
    names = [l.split()[0] for l in open(a.filllist) if l.strip()]
    if a.fills: names = [x for x in names if x in set(a.fills)]
    tmap = None
    if a.transport:
        tmap = {}
        for line in open(a.transport):
            p = line.split()
            if not p or p[0].startswith('#'): continue
            tmap[p[0]] = ''.join(p[1:]).upper()
    ALL = set('0123456789AB')
    def letters_of(nm):
        """the fill's transport letters; the fill name (its K = 9 loop) must hold exactly the other 9 letters"""
        if tmap is None: L = TRANSPORT
        elif nm in tmap: L = tmap[nm]
        else: raise SystemExit('fill %s is missing in %s' % (nm, a.transport))
        if len(L) != 3 or len(set(L)) != 3 or not set(L) <= ALL or set(nm) & set(L) or set(nm) | set(L) != ALL:
            raise SystemExit('transport letters %r do not fit fill %s%s' % (L, nm, '' if tmap else ' (pass --transport)'))
        return L
    for nm in names: letters_of(nm)
    os.makedirs(a.outdir, exist_ok=True)
    cache = os.path.join(a.outdir, 'fillsel.txt')
    allnames = [l.split()[0] for l in open(a.filllist) if l.strip()]
    franks = {nm: [int(x) for x in open(os.path.join(a.filldir, 'fill_%s.ranks' % nm))] for nm in allnames}
    allr = [r for nm in allnames for r in franks[nm]]
    sig = cache_sig(a.sel, allr); fresh = False
    if os.path.exists(cache):
        with open(cache) as f: fresh = f.readline().rstrip('\n') == sig
    if not fresh:
        assert len(allr) == len(set(allr)), 'fills overlap'
        extract(a.sel, allr, cache, sig)
    data = {}
    for line in open(cache):
        if line.startswith('#'): continue
        r, s, v = line.split(); data[int(r)] = (s, int(v))
    bad = sum(1 for r, (s, v) in data.items() if lrank(s) != r)
    print('cache %s: %d loops, rank mismatches %d' % (cache, len(data), bad), flush=True)
    assert bad == 0
    override = None
    if a.rootcosts:
        override = {}
        for line in open(a.rootcosts):
            if line.startswith('#') or not line.strip(): continue
            p = line.split(); override[(p[0], p[1])] = int(p[2])
    if a.eval:
        nm = names[0]
        F = Fill(nm, {canon(data[r][0]): data[r] for r in franks[nm]}, letters=letters_of(nm), rule=a.rule, override=override)
        print('rule %s, transport letters %s, root costs overridden for %d rings' % (a.rule, F.letters, F.noverride))
        keys = []
        for line in open(a.eval):
            p = line.split()
            if len(p) >= 3: keys.append((p[0], p[1]))
        miss = [k for k in keys if k not in F.hs]
        cov = set(y for k in keys if k in F.hs for y in F.hs[k])
        print('eval %s on fill %s: %d turns, %d not rings of the fill with holes, holes covered %d of %d'
              % (a.eval, nm, len(keys), len(miss), len(cov), len(F.holes)))
        for lab, seq in (('file order', keys), ('best order', F.bestorder(keys)), ('greedy order (fillturn v2)', F.greedy(keys))):
            turns, placed = F.simulate(seq)
            print('  %-26s turns %d letters %d  (%s)' % (lab, len(turns), sum(c for k, e, n, c in turns), hist(turns)))
        print('  root costs of the turns:', ' '.join('%s%s:%d' % (k[0], k[1], F.cost[k]) for k in keys if F.cost[k] != 11))
        return
    summp = os.path.join(a.outdir, 'summary.txt'); summt = summp + '.tmp.%d' % os.getpid()   # renamed at the end
    summ = None if (a.baseopt or a.nowrite) else open(summt, 'w')
    print('rule %s%s' % (a.rule, (', root costs from ' + a.rootcosts) if a.rootcosts else ''), flush=True)
    def out(s):
        print(s, flush=True)
        if summ: summ.write(s + '\n'); summ.flush()
    tot = collections.Counter(); T0 = time.time()
    for nm in names:
        t0 = time.time()
        loops = {canon(data[r][0]): data[r] for r in franks[nm]}
        F = Fill(nm, loops, letters=letters_of(nm), rule=a.rule, override=override)
        nrc = collections.Counter(F.cost[k] for k in F.rings)
        tl = (' T=%s' % F.letters) if tmap else ''
        extra = None
        if a.baseopt:
            extra = {}
            for x in F.holes:
                for mu in x:
                    if mu in F.letters: continue
                    k = ringkey(x, mu)
                    if k in extra: continue
                    extra[k] = ([y for y in members(k) if y in loops and loops[y][1] == 0], 11)
        seq, status, objv, bound = F.solve(a.time, a.workers, extra)
        if seq is None:
            out('%s FAILED %s%s' % (nm, status, tl)); tot['failed'] += 1; continue
        if a.baseopt:
            nb = sum(1 for k in seq if k[0] not in F.letters)
            out('%s baseopt objective %d bound %d (%s) base rings used %d%s' % (nm, objv, bound, status, nb, tl))
            tot['letters'] += int(round(objv)); tot['fills'] += 1; tot['opt'] += status == 'OPTIMAL'
            continue
        turns, placed = F.simulate(seq)
        assert placed == set(F.holes), nm
        L = sum(c for k, e, n, c in turns)
        assert abs(L - objv) < 0.5, (nm, L, objv)
        if not a.nowrite: write_turns(os.path.join(a.outdir, 'turns_%s.txt' % nm), turns)
        nroot = sum(1 for k, e, n, c in turns if e == 'row')
        scb, scv, scs = F.setcover(a.time, a.workers)
        out('%s holes %d turns %d letters %d (%s) roots %d  setcover %d (%s; LB %d)  [rings with holes %d, root costs %s] %s bound %d %.1f s%s'
            % (nm, len(F.holes), len(turns), L, hist(turns), nroot, scv, scs, 11 * scb, len(F.rings),
               ' '.join('%s:%d' % (('inf' if c >= INF else c), n) for c, n in sorted(nrc.items())), status, bound, time.time() - t0, tl))
        tot['lb'] += 11 * scb; tot['sc'] += scv
        tot['fills'] += 1; tot['turns'] += len(turns); tot['letters'] += L; tot['holes'] += len(F.holes)
        tot['opt'] += status == 'OPTIMAL'
        for k, e, n, c in turns: tot['c%d' % c] += 1
    if a.baseopt:
        out('TOTAL baseopt fills %d optimal %d letters %d (%.0f s)' % (tot['fills'], tot['opt'], tot['letters'], time.time() - T0))
    else:
        other = sum(v for k2, v in tot.items() if k2.startswith('c') and k2 not in ('c11', 'c12'))
        out('TOTAL fills %d (optimal %d, failed %d) holes %d turns %d letters %d  turns at 11/12/other: %d/%d/%d  '
            'setcover rings %d (LB 11 x = %d)  (%.0f s)'
            % (tot['fills'], tot['opt'], tot['failed'], tot['holes'], tot['turns'], tot['letters'], tot['c11'], tot['c12'], other,
               tot['sc'], tot['lb'], time.time() - T0))
    if summ: summ.close(); os.replace(summt, summp)


if __name__ == '__main__':
    main()
