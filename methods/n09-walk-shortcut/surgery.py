#!/usr/bin/env python3
"""surgery.py OLDWORD OLDSEL NEWSEL NEWBASE NEWTSV OUT [--cutmode first|all]
Transfer a word from one K=7 selection to another that differs on a few loops (geng labels: old letters 0..6,
s = 7, z = 8).  The permutation windows of the old word whose class lies over a changed loop are removed; the old
word falls into pieces between them.  The new trails contribute their maximal runs of windows over changed loops
as pieces (a trail lying entirely over changed loops - a new small trail - is cut at one of its gap-2/3 steps).
The order of all pieces is solved exactly (reorder.solve_order) and the word written."""
import sys, os, argparse, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gcore import read_gsel, canon
import reorder as RO

N = 9


def loop_of(win):
    old = [c for c in win if c in "0123456"]
    i = old.index("0")
    return tuple(int(c) for c in old[i:] + old[:i])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("oldword"); ap.add_argument("oldsel"); ap.add_argument("newsel")
    ap.add_argument("newbase"); ap.add_argument("newtsv"); ap.add_argument("out")
    ap.add_argument("--small-cut", type=int, default=0, help="index of the gap-2/3 step at which new small trails are cut")
    ap.add_argument("--loops", help="comma-separated loops to treat as changed (e.g. a detached loop whose small trail changed version)")
    a = ap.parse_args()
    so = read_gsel(a.oldsel); sn = read_gsel(a.newsel)
    CL = set(L for L in so if so[L] != sn[L])
    if a.loops:
        for t in a.loops.split(","):
            CL.add(tuple(int(c) for c in t))
    print("changed loops:", len(CL))
    W = open(a.oldword).read().strip()
    P = RO.perm_positions(W)
    keep = [loop_of(W[p:p + N]) not in CL for p in P]
    removed = set(W[p:p + N] for p, k in zip(P, keep) if not k)
    pieces = []
    run = []
    for p, k in zip(P, keep):
        if k:
            run.append(p)
        else:
            if run:
                pieces.append(W[run[0]:run[-1] + N]); run = []
    if run:
        pieces.append(W[run[0]:run[-1] + N])
    print("old word: %d windows, %d removed, %d pieces left" % (len(P), len(P) - sum(keep), len(pieces)))
    # new trails
    B = open(a.newbase).read().strip()
    added = set()
    nnew = 0
    for line in open(a.newtsv):
        kind, nsl, R, off = line.split(); R = int(R); off = int(off)
        c = B[off:off + R]
        cc = c + c[:N - 1]
        Q = [q for q in range(R) if len(set(cc[q:q + N])) == N]
        inc = [loop_of(cc[q:q + N]) in CL for q in Q]
        if not any(inc):
            continue
        if all(inc):
            # whole trail over changed loops: cut at a gap-2/3 step
            steps = [(Q[(i + 1) % len(Q)] - Q[i]) % R for i in range(len(Q))]
            cand = [i for i in range(len(Q)) if steps[i] in (2, 3)]
            i = cand[a.small_cut % len(cand)]
            q2 = Q[(i + 1) % len(Q)]
            g = steps[i]
            c3 = c * 3
            piece = c3[q2:q2 + R + 9 - g]
            pieces.append(piece); nnew += 1
            for q in Q: added.add(cc[q:q + N])
            continue
        # maximal cyclic runs of windows over changed loops
        m = len(Q)
        start = next(i for i in range(m) if not inc[i])
        i = start
        c3 = c * 3
        for step in range(m):
            j = (start + 1 + step) % m
        # walk around once from 'start'
        idx = [(start + 1 + t) % m for t in range(m)]
        cur = []
        for j in idx:
            if inc[j]:
                cur.append(j)
            else:
                if cur:
                    q0 = Q[cur[0]]; q1 = Q[cur[-1]]
                    ln = ((q1 - q0) % R) + N
                    pieces.append(c3[q0:q0 + ln]); nnew += 1
                    for jj in cur: added.add(cc[Q[jj]:Q[jj] + N])
                    cur = []
        if cur:
            q0 = Q[cur[0]]; q1 = Q[cur[-1]]
            ln = ((q1 - q0) % R) + N
            pieces.append(c3[q0:q0 + ln]); nnew += 1
            for jj in cur: added.add(cc[Q[jj]:Q[jj] + N])
    print("new pieces %d; removed windows %d distinct, added %d distinct, equal sets: %s" % (
        nnew, len(removed), len(added), removed == added))
    seq, obj, dt = RO.solve_order(pieces, tlim=120)
    w = RO.build(pieces, seq)
    Pn = RO.perm_positions(w)
    ndist = len(set(w[p:p + N] for p in Pn))
    print("pieces %d, solved %.1fs, word length %d, distinct permutations %d" % (len(pieces), dt, len(w), ndist))
    open(a.out, "w").write(w)


if __name__ == "__main__":
    main()
