"""regfix.py EXPORT SOLS [--time T] [--workers W]   (n14design, ORIGINAL 2026-12-05, orchestrator)
Solve the K = 12 re-wiring regions written by `sq12x ... export` (see src/sq12x.cpp header).  Per region R (block
"UNIT u FLIP f ..." .. "END"): CP-SAT with one row (x, v) per region loop (x any rotation of the loop, v in {12} + 1..10;
region loops never become holes), every row leading either to a state of a region loop or to the intended row start of
a loop T outside R; balance at every state of a region loop (fixed inflow IN + region rows entering it == 1 if the loop's
row starts there, else 0); every outside loop T entered by exactly `deficit` region rows (0 or 1).  Objective: min Q of
the region + 0.01 per row that differs from the intended row.  Writes SOLS blocks ("SOL u f", the flip's "F9" lines,
"S rank state v old_state old_v" per region loop, "ENDSOL") for every feasible region; prints one line per region."""
import sys, collections, time
from ortools.sat.python import cp_model
K = 12; H = '0123456789ABCDEF'
args = sys.argv[1:]
EXP, SOLS = args[0], args[1]
TL = float(args[args.index('--time') + 1]) if '--time' in args else 10.0
NW = int(args[args.index('--workers') + 1]) if '--workers' in args else 2
def gstep(x, v):
    if v == K: return x[1:K - 1] + x[0] + x[K - 1]
    return x[v + 1:] + x[:v - 1] + x[v] + x[v - 1]
def canon(s):
    i = s.index('0'); return s[i:] + s[:i]
V = [K] + list(range(1, K - 1))
blocks = []; cur = None
for line in open(EXP):
    a = line.split()
    if not a: continue
    if a[0] == 'UNIT': cur = {'head': a, 'F9': [], 'R': [], 'IN': {}, 'T': {}}
    elif a[0] == 'F9': cur['F9'].append(line.rstrip('\n'))
    elif a[0] == 'R': cur['R'].append((int(a[1]), a[2], int(a[3]), a[4], int(a[5])))
    elif a[0] == 'IN': cur['IN'][a[1]] = int(a[2])
    elif a[0] == 'T': cur['T'][canon(a[1])] = (a[1], int(a[2]), int(a[3]))
    elif a[0] == 'END': blocks.append(cur); cur = None
out = open(SOLS, 'w'); nsol = 0; t0 = time.time()
for b in blocks:
    u, f = b['head'][1], b['head'][3]
    Rk = {canon(st): (rank, st, v, ost, ov) for (rank, st, v, ost, ov) in b['R']}
    bad = [k for k, (st, v, d) in b['T'].items() if d not in (0, 1)]
    if bad:
        print('U%s f%s: |R| %d infeasible (outside loop with deficit %s)' % (u, f, len(Rk), b['T'][bad[0]][2]), flush=True); continue
    m = cp_model.CpModel(); rows = {}; byL = collections.defaultdict(list)
    inflow = collections.defaultdict(list); tin = collections.defaultdict(list)
    for key, (rank, st, v0, ost, ov) in Rk.items():
        for j in range(K):
            x = key[j:] + key[:j]
            for v in V:
                y = gstep(x, v); ky = canon(y)
                if ky in Rk: tgt = ('R', y)
                elif ky in b['T'] and b['T'][ky][0] == y and b['T'][ky][2] == 1: tgt = ('T', ky)
                else: continue
                var = m.NewBoolVar(''); rows[(x, v)] = (var, key, tgt); byL[key].append(var)
                if tgt[0] == 'R': inflow[y].append(var)
                else: tin[ky].append(var)
    infeasible = False
    for key in Rk:
        if not byL[key]: infeasible = True; break
        m.AddExactlyOne(byL[key])
    for key in Rk:
        for j in range(K):
            x = key[j:] + key[:j]
            here = [rows[(x, v)][0] for v in V if (x, v) in rows]
            m.Add(b['IN'].get(x, 0) + sum(inflow[x]) == sum(here))
    for ky, (st, v, d) in b['T'].items():
        if d == 1 and not tin[ky]: infeasible = True; break
        if tin[ky]: m.Add(sum(tin[ky]) == d)
    if infeasible:
        print('U%s f%s: |R| %d infeasible (no candidate row)' % (u, f, len(Rk)), flush=True); continue
    Q = sum((K - v) * var for (x, v), (var, key, tgt) in rows.items())
    chg = sum(var for (x, v), (var, key, tgt) in rows.items() if not (x == Rk[key][1] and v == Rk[key][2]))
    Q0 = sum(K - v0 for (rank, st, v0, ost, ov) in Rk.values())
    m.Minimize(100 * Q + chg)
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = TL; sv.parameters.num_workers = NW
    st = sv.Solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        print('U%s f%s: |R| %d %s' % (u, f, len(Rk), sv.StatusName(st)), flush=True); continue
    nchg = int(sv.Value(chg)); q = int(sv.Value(Q))
    print('U%s f%s: |R| %d %s Q %d (intended %d) rows changed vs intended %d' % (u, f, len(Rk), sv.StatusName(st), q, Q0, nchg), flush=True)
    out.write('SOL %s %s\n' % (u, f))
    for l in b['F9']: out.write(l + '\n')
    for (x, v), (var, key, tgt) in rows.items():
        if sv.Value(var):
            rank, st0, v0, ost, ov = Rk[key]
            out.write('S %d %s %d %s %d\n' % (rank, x, v, ost, ov))
    out.write('ENDSOL\n'); nsol += 1
out.close()
print('regions %d, solutions %d, %.0fs' % (len(blocks), nsol, time.time() - t0), flush=True)
