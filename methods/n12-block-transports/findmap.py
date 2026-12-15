"""findmap.py WORD SEGS W0194WORD : letter map from WORD's letters to W-0194's frame, by aligning giant pieces.
Pieces = maximal runs of segments joined by steps of weight <= 3 (label-free: segs.cpp records step weights whatever
the letter map).  Pieces whose window count is unique and > 100,000 in both words are aligned letter by letter.
Prints the tr target string MAP such that `tr 0123456789AB MAP` relabels WORD into W-0194's frame."""
import sys
from collections import Counter, defaultdict


def pieces(fn):
    out = []; cur = None
    for line in open(fn):
        t, a, b, win, w = map(int, line.split())
        if cur is None or w >= 4:
            if cur: out.append(tuple(cur))
            cur = [a, b, win]
        else:
            cur[1] = b; cur[2] += win
    out.append(tuple(cur)); return out


pw = pieces(sys.argv[2]); p0 = pieces('../n12_blocks/work/W0194.segs')
cw = Counter(x[2] for x in pw); c0 = Counter(x[2] for x in p0)
uw = {x[2]: x for x in pw if cw[x[2]] == 1 and x[2] > 100000}
u0 = {x[2]: x for x in p0 if c0[x[2]] == 1 and x[2] > 100000}
common = sorted(set(uw) & set(u0), reverse=True)
fw = open(sys.argv[1], 'rb'); f0 = open(sys.argv[3], 'rb')
votes = Counter()
for win in common:
    a = uw[win][0]; b = u0[win][0]
    fw.seek(a); x = fw.read(3000).decode(); f0.seek(b); y = f0.read(3000).decode()
    m = {}
    ok = all(m.setdefault(c, d) == d for c, d in zip(x, y))
    if ok and len(m) == 12 and len(set(m.values())) == 12:
        L = win + 11
        fw.seek(a + L - 3000); xt = fw.read(3000).decode(); f0.seek(b + L - 3000); yt = f0.read(3000).decode()
        if all(m[c] == d for c, d in zip(xt, yt)):
            votes[''.join(m[c] for c in '0123456789AB')] += 1
print('common unique giant pieces', len(common), 'votes', votes.most_common(3), file=sys.stderr)
if votes:
    print(votes.most_common(1)[0][0])
