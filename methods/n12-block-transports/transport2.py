"""transport2.py [OUT.pkl] : Test 2a with all 28 symmetries (7 rotations x T_Z x reversal), iterated on a plan.
Move: all main pieces of block B (its stretches) are replaced by one version placed at one of B's stretch positions.
Best improving move applied until none; prints the moves and the final plan length."""
import pickle, sys
sys.path.insert(0, 'src')
from plan import *

P = initial_plan()


def block_positions(P, B):
    """runs of consecutive items that are main pieces of block B: list of (i, j) item index ranges"""
    out = []; i = 0
    while i < len(P):
        b, k = item_block(P[i])
        if b == B and k == 'M':
            j = i
            while j + 1 < len(P) and item_block(P[j + 1]) == (B, 'M'): j += 1
            out.append((i, j)); i = j + 1
        else:
            i += 1
    return out


def eval_move(P, W, B, runs):
    """best (delta, A, rev, tz, k, run index) for block B"""
    old = 0
    for (i, j) in runs:
        old += sum(W[x][2] for x in range(i, j + 1)) + sum(jc(W[x - 1][1], W[x][0]) for x in range(i + 1, j + 1))
        old += jc(W[i - 1][1], W[i][0]) if i > 0 else 0
        old += jc(W[j][1], W[j + 1][0]) if j + 1 < len(W) else 0
    best = None
    for h, (i, j) in enumerate(runs):
        rem = 0
        for h2, (i2, j2) in enumerate(runs):
            if h2 == h: continue
            rem += jc(W[i2 - 1][1], W[j2 + 1][0])
        pe = W[i - 1][1] if i > 0 else None
        nx = W[j + 1][0] if j + 1 < len(W) else None
        for A in SOURCES:
            for rev in (0, 1):
                for tz in (0, 1):
                    for k in range(7):
                        s, e, ic = version_words(A, B, rev, tz, k)
                        new = ic + (jc(pe, s) if pe else 0) + (jc(e, nx) if nx else 0) + rem
                        c = (new - old, A, rev, tz, k, h)
                        if best is None or c < best: best = c
    return best


moves = []
while True:
    W = [item_words(it) for it in P]
    cands = []
    for B in E:
        runs = block_positions(P, B)
        # skip if two runs are adjacent-but-one (removal formula needs disjoint neighbours)
        bad = any(runs[x + 1][0] - runs[x][1] <= 1 for x in range(len(runs) - 1))
        if bad: continue
        b = eval_move(P, W, B, runs)
        cands.append((b[0], B) + b[1:])
    cands.sort()
    print('best moves:', cands[:6])
    if not cands or cands[0][0] >= 0: break
    dlt, B, A, rev, tz, k, h = cands[0]
    runs = block_positions(P, B)
    i, j = runs[h]
    newP = []
    for x, it in enumerate(P):
        if any(i2 <= x <= j2 for (i2, j2) in runs):
            if x == i: newP.append(('str', A, rev, tz, k, B))
            continue
        newP.append(it)
    P = newP
    moves.append((dlt, B, A, rev, tz, k, h))
    print('applied', moves[-1], 'plan length', plan_length(P))
print('moves', moves)
print('final plan length', plan_length(P))
pickle.dump(dict(P=P, moves=moves), open(sys.argv[1] if len(sys.argv) > 1 else 'work/plan_t2.pkl', 'wb'))
