#!/usr/bin/env python3
"""recover_sel.py WORD --out SEL [--tz TZFILE]
Recover the K=7 selection of a Pantone-construction n=9 word (old letters 0..6 assumed to be the 7 letters
other than s,z; s,z found as the two most frequent moving letters of weight-2 steps, and which is s decided
by the slice structure).  Method: class visits = maximal runs of weight-1 steps; for every weight-2 step the
moving letter is the first letter of the last window before the step.  For each loop L (restriction of a class
to the 7 old letters) count z-moving transitions by s-gap and s-moving transitions by z-gap; a row (x,v) has
z-moving slices exactly on s-gaps x[v..K-1] (7 transitions each) and s-moving slices with z-gap x[j]."""
import sys, argparse, collections, itertools

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("word"); ap.add_argument("--out"); ap.add_argument("--tz")
    ap.add_argument("--swap", action="store_true", help="exchange the roles of s and z")
    a = ap.parse_args()
    w = open(a.word).read().strip()
    W = [int(c, 16) for c in w]
    n = 9; K = 7
    perm = [p for p in range(len(W) - n + 1) if len(set(W[p:p+n])) == n]
    # class visits
    visits = []  # (first window pos, last window pos)
    st = perm[0]; prev = perm[0]
    for p in perm[1:]:
        if p - prev == 1:
            prev = p; continue
        visits.append((st, prev)); st = p; prev = p
    visits.append((st, prev))
    print("class visits:", len(visits))
    trans = []  # (i, weight, moving letter)
    mv = collections.Counter()
    for i in range(len(visits) - 1):
        wgt = visits[i+1][0] - visits[i][1]
        d = W[visits[i][1]] if wgt == 2 else None
        trans.append((i, wgt, d))
        if wgt == 2: mv[d] += 1
    print("moving letters of weight-2 steps:", mv.most_common())
    (l1, c1), (l2, c2) = mv.most_common(2)
    # decide s and z: s = moving letter of inserted slices.  Try both; the right one gives balanced rows.
    best = None
    for s, z in ((l1, l2), (l2, l1)):
        if a.swap: pass
        old = [q for q in range(n) if q not in (s, z)]
        relab = {q: i for i, q in enumerate(old)}  # map old letters to 0..6 in increasing order
        res = analyse(W, visits, trans, s, z, relab, K, n)
        print("s=%d z=%d: balanced rows %d bad %d, Q %d D %d" % (s, z, res["ok"], res["bad"], res["Q"], res["D"]))
        if best is None or res["bad"] < best[0]["bad"]:
            best = (res, s, z, relab)
    res, s, z, relab = best
    print("chosen s=%d z=%d old->0..6 map %s" % (s, z, relab))
    ALPH = "0123456789ABCDEF"
    if a.out:
        with open(a.out, "w") as f:
            f.write("# selection recovered from %s: s=%d z=%d (old letters relabelled %s)\n" % (a.word, s, z, relab))
            for L in sorted(res["sel"]):
                x, v = res["sel"][L]
                f.write("".join(ALPH[q] for q in x) + " %d\n" % v)
    if a.tz:
        with open(a.tz, "w") as f:
            for L in res["tz"]:
                f.write("".join(ALPH[q] for q in L) + "\n")

def canon(x):
    i = x.index(0); return tuple(x[i:] + x[:i])

def step(x, v, K=7):
    if v == K:
        return x[1:K-1] + x[0:1] + x[K-1:K]
    return x[v+1:] + x[:v-1] + x[v:v+1] + x[v-1:v]

def analyse(W, visits, trans, s, z, relab, K, n):
    # per visit: loop (restriction relabelled), s-gap letter, z-gap letter
    info = []
    for (p0, p1) in visits:
        win = W[p0:p0+n]
        cyc = win  # cyclic order
        old = [relab[q] for q in cyc if q in relab]
        L = canon(old)
        i = cyc.index(s)
        # first old letter after s
        k = (i + 1) % n
        while cyc[k] not in relab: k = (k + 1) % n
        sg = relab[cyc[k]]
        i = cyc.index(z)
        k = (i + 1) % n
        while cyc[k] not in relab: k = (k + 1) % n
        zg = relab[cyc[k]]
        info.append((L, sg, zg))
    zm = collections.defaultdict(collections.Counter)
    sm = collections.defaultdict(collections.Counter)
    w3out = collections.Counter(); w3in = collections.defaultdict(collections.Counter)
    for (i, wgt, d) in trans:
        L1, sg1, zg1 = info[i]; L2, sg2, zg2 = info[i+1]
        if wgt == 2 and L1 == L2:
            if d == z and sg1 == sg2: zm[L1][sg1] += 1
            elif d == s and zg1 == zg2: sm[L1][zg1] += 1
        if wgt == 3:
            if L1 != L2: w3out[L1] += 1
            # entry class of a slice: record the old letter right after s (skipping z) in the entered class
            w3in[L2][sg2] += 1
    loops = [tuple([0] + list(p)) for p in itertools.permutations(range(1, 7))]
    sel = {}; tz = []; bad = 0
    for L in loops:
        R = [g for g in range(K) if zm[L][g] >= 4]
        S = [g for g in range(K) if sm[L][g] >= 1]
        if len(R) == K:
            sel[L] = (L, 0); continue
        if len(R) == 0:
            # full row or T_Z detached
            if w3out[L] <= 2:
                sel[L] = (L, 0); tz.append(L); continue
            # x[0] = most common s-gap letter of entry classes
            x0 = w3in[L].most_common(1)[0][0]
            i = L.index(x0)
            sel[L] = (L[i:] + L[:i], K); continue
        v = K - len(R)
        # x[0] = first letter (in L order) not in R that follows a letter in R
        cand = [L[i] for i in range(K) if L[i] not in R and L[i-1] in R]
        if len(cand) != 1:
            bad += 1; sel[L] = None; continue
        i = L.index(cand[0])
        x = L[i:] + L[:i]
        if set(x[v:]) != set(R):
            bad += 1; sel[L] = None; continue
        sel[L] = (x, v)
    # balance check
    ok = 0
    for L, xv in sel.items():
        if xv is None: continue
        x, v = xv
        if v == 0: continue
        y = step(x, v)
        t = sel.get(canon(y))
        if t is not None and t[0] == y and t[1] > 0: ok += 1
        else: bad += 1
    Q = sum(K - xv[1] for xv in sel.values() if xv and xv[1] > 0)
    D = sum(1 for xv in sel.values() if xv and xv[1] == 0)
    return dict(sel=sel, tz=tz, ok=ok, bad=bad, Q=Q, D=D)

main()
