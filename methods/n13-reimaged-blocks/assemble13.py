# build13: assemble13.py ALIGN SEGS KEPT PIECES OUTPLAN
#   PIECES (word order, chains2pieces.py / opt13): "K i S E l" (kept record segment i) or "N t a l S E" (new piece)
# Turns a placement into a build plan for spell13b build with the new selection B.
#   ALIGN  : spell13b align of the record word (per segment i: "# i", then runs "tA a l" and literals "L letters";
#            region i = word[a_i, a_{i+1}), a_i = first window of segment i)
#   SEGS   : segs13b segments of the record (tA a b nw wt fw lw)
#   KEPT   : mkslots.py .kept ("i tA tB a b fw lw"): the record segments whose trail B has unchanged
#   CHAINS : place13 chains ("k i tB cut g R S E"): new pieces in slot k (before kept piece k; k = #kept: the end)
# A kept piece = word[a_i, b_i + 13) of the record: region i cut at b_i + 13, or extended by the last letters of lw_i
# when the next segment's first window starts before b_i + 13.  A new piece = trail tB from offset cut, R + 13 - g
# letters.  Consecutive pieces overlap by the longest suffix/prefix match of their last/first windows (<= 12).
# OUTPLAN lines: "tB a l" or "L letters".  Prints the length of the word the plan spells.
import sys
alignf, segsf, keptf, chainsf, outf = sys.argv[1:6]
piecesf = sys.argv[6] if len(sys.argv) > 6 else None
seg = [l.split() for l in open(segsf)]
A = [int(s[1]) for s in seg]; Bend = [int(s[2]) for s in seg]; ST = [int(s[0]) for s in seg]
WORDLEN = Bend[-1] + 13
kept = [l.split() for l in open(keptf)]
keptidx = {int(k[0]): int(k[2]) for k in kept}  # segment i -> tB
amap = {}
for k in kept: amap[int(k[1])] = int(k[2])
# events of the kept regions
ev = {}
cur = None
for line in open(alignf):
    if line[0] == '#':
        i = int(line[1:]); cur = [] if i in keptidx else None
        if cur is not None: ev[i] = cur
        continue
    if cur is None: continue
    if line[0] == 'L':
        cur.append(('L', line[1:].strip()))
    else:
        t, a, l = line.split(); cur.append((int(t), int(a), int(l)))
assert len(ev) == len(kept), (len(ev), len(kept))
def evlen(e): return len(e[1]) if e[0] == 'L' else e[2]
def maxov(E, S):
    for L in range(12, 0, -1):
        if E[13 - L:] == S[:L]: return L
    return 0
pieces = []  # (kind, label, events, S, E, length)
def kept_piece(i):
    e = ev[i]
    reg = (A[i + 1] if i + 1 < len(A) else WORDLEN) - A[i]
    assert sum(evlen(x) for x in e) == reg, ('region length', i)
    tgt = Bend[i] + 13 - A[i]
    out = []; got = 0
    for x in e:
        if got >= tgt: break
        l = evlen(x); take = min(l, tgt - got)
        if x[0] == 'L': out.append(('L', x[1][:take]))
        else:
            assert x[0] == ST[i], ('run of another trail', i, x)
            out.append((amap[x[0]], x[1], take))
        got += take
    if got < tgt:
        lw = seg[i][6]; need = tgt - got; assert need <= 12
        out.append(('L', lw[13 - need:])); got += need
    return out, tgt
for line in open(chainsf):
    f = line.split()
    if f[0] == 'N':
        tB, a, L, S, E = int(f[1]), int(f[2]), int(f[3]), f[4], f[5]
        pieces.append(('N', tB, [(tB, a, L)], S, E, L))
    else:
        i = int(f[1]); e, L = kept_piece(i)
        assert f[2] == seg[i][5] and f[3] == seg[i][6] and int(f[4]) == L
        pieces.append(('K', i, e, seg[i][5], seg[i][6], L))
assert sum(1 for p in pieces if p[0] == 'K') == len(kept), 'every kept segment exactly once'
assert len(set(p[1] for p in pieces if p[0] == 'K')) == len(kept)
total = 0; nov = 0
with open(outf, 'w') as fo:
    prevE = None
    for (kind, lab, e, S, E, L) in pieces:
        ov = maxov(prevE, S) if prevE is not None else 0
        skip = ov
        for x in e:
            l = evlen(x)
            if skip >= l: skip -= l; continue
            if x[0] == 'L': fo.write('L %s\n' % x[1][skip:])
            else: fo.write('%d %d %d\n' % (x[0], x[1] + skip, l - skip))
            skip = 0
        total += L - ov; nov += ov; prevE = E
if piecesf:
    with open(piecesf, 'w') as f:
        prevE = None
        for (kind, lab, e, S, E, L) in pieces:
            f.write('%s %d %d %s %s %d\n' % (kind, lab, L, S, E, maxov(prevE, S) if prevE else 0)); prevE = E
print('pieces', len(pieces), 'new', sum(1 for p in pieces if p[0] == 'N'), 'kept', sum(1 for p in pieces if p[0] == 'K'),
      'length', total, 'record', 6747696300, 'difference', total - 6747696300)
