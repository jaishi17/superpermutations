#!/usr/bin/env python3
"""shortcut.py SEL OUTPREFIX [--maxseg L] [--maxnew M] [--top N]
Exhaustive search of local walk rewrites of a K=7 selection: a segment of consecutive rows of a walk, from state
x_i to the state x_{j+1} that follows it, is replaced by any other path of m <= maxnew rows that starts at x_i and
steps into x_{j+1}, using only loops that are free after the segment is removed (its own loops, at any rotation, and
detached loops).  Loops of the segment that are not reused become detached.  Every rewrite with
dQ + dD <= 0 is measured with the exact floor (walk trails by the port rule); the best ones are written."""
import sys, os, argparse, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gcore import read_gsel, write_gsel, walks, exact, canon, gstep

K = 7
VS = [7, 5, 4, 3, 2, 1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sel"); ap.add_argument("out")
    ap.add_argument("--maxseg", type=int, default=8)
    ap.add_argument("--maxnew", type=int, default=4)
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--maxdelta", type=int, default=0)
    a = ap.parse_args()
    sel = read_gsel(a.sel)
    base = exact(sel)
    print("start floor %d (Q %d D %d tr %d walks %d)" % (base[0], base[4], base[5], base[2], base[3]), flush=True)
    ws, chosen = walks(sel)
    detached = set(L for L, (x, v) in sel.items() if v == 0)
    results = {}
    nseg = 0
    for w in ws:
        m = len(w)
        for i in range(m):
            for ln in range(1, min(a.maxseg, m - 1) + 1):
                seg = [w[(i + t) % m] for t in range(ln)]
                target = w[(i + ln) % m]
                segloops = [canon(x) for x in seg]
                free = set(segloops) | detached
                oldQ = sum(K - chosen[x] for x in seg)
                nseg += 1
                # DFS from seg[0]
                start = seg[0]
                path = []
                used = set()

                def dfs(y, depth):
                    L = canon(y)
                    for v in VS:
                        nxt = gstep(y, v)
                        path.append((y, v))
                        if nxt == target:
                            yield list(path)
                        elif depth + 1 < a.maxnew:
                            Ln = canon(nxt)
                            if Ln in free and Ln not in used and Ln != canon(target):
                                used.add(Ln)
                                yield from dfs(nxt, depth + 1)
                                used.discard(Ln)
                        path.pop()

                used.add(canon(start))
                for p in dfs(start, 0):
                    newQ = sum(K - v for (y, v) in p)
                    ploops = set(canon(y) for (y, v) in p)
                    dD = len(set(segloops) - ploops) - len(ploops & detached)
                    dQ = newQ - oldQ
                    if dQ + dD > a.maxdelta:
                        continue
                    if [(y, v) for (y, v) in p] == [(x, chosen[x]) for x in seg]:
                        continue
                    new = dict(sel)
                    for L in segloops:
                        new[L] = (L, 0)
                    for (y, v) in p:
                        new[canon(y)] = (y, v)
                    key = tuple(sorted((L, new[L]) for L in set(segloops) | ploops if new[L] != sel[L]))
                    if key in results:
                        continue
                    try:
                        e = exact(new)
                    except AssertionError:
                        continue
                    results[key] = (e, dQ, dD, new)
    print("segments %d, rewrites with dQ+dD <= %d: %d" % (nseg, a.maxdelta, len(results)), flush=True)
    res = sorted(results.values(), key=lambda z: (z[0][0], z[0][5], z[0][2]))
    hist = collections.Counter(r[0][0] for r in res)
    print("floors:", sorted(hist.items())[:12])
    for k, (e, dQ, dD, new) in enumerate(res[:a.top]):
        nch = sum(1 for L in new if new[L] != sel[L])
        print("%2d floor %d (Q %d D %d tr %d walks %d) dQ %d dD %d changed %d" % (k, e[0], e[4], e[5], e[2], e[3], dQ, dD, nch))
        write_gsel("%s_%02d.sel" % (a.out, k), new, "floor %d Q %d D %d tr %d walks %d (shortcut of %s)" % (e[0], e[4], e[5], e[2], e[3], a.sel))


if __name__ == "__main__":
    main()
