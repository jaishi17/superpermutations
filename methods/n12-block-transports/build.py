"""build.py WORD PLAN.pkl OUT : write the word of a plan (plan.py items) with maximal overlaps between items.
Runs of consecutive original segments are copied verbatim from WORD (their own joins unchanged)."""
import sys, pickle, mmap
sys.path.insert(0, 'src')
from plan import *

f = open(sys.argv[1], 'rb')
W = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
WXS = []   # words of the extra source bases, in EXTSRC order (argv[4:])
for pth in sys.argv[4:]:
    fx = open(pth, 'rb'); WXS.append(mmap.mmap(fx.fileno(), 0, access=mmap.ACCESS_READ))
P = pickle.load(open(sys.argv[2], 'rb'))['P']
ident = ''.join(chr(i) for i in range(256))


def tbl(T):
    return bytes.maketrans(ident.encode('latin1'), ident.translate(T).encode('latin1'))


SV = pickle.load(open(WD + 'smallv.pkl', 'rb'))
try:
    SV2 = pickle.load(open(WD + 'smallv2.pkl', 'rb'))
except Exception:
    SV2 = None
segof_t = {S[i]['t']: i for i in range(NS)}
chunks = []  # list of bytes-like chunks (each starts/ends with a full window)
i = 0
while i < len(P):
    it = P[i]
    if it[0] == 'seg':
        j = i
        while j + 1 < len(P) and P[j + 1][0] == 'seg' and P[j + 1][1] == P[j][1] + 1:
            j += 1
        chunks.append(('W', S[it[1]]['a'], S[P[j][1]]['b'] + 12))
        i = j + 1
    elif it[0] == 'cv2':
        _, t, j = it
        src, mp, rv, tzf = SV2['gen'][(t, j)]
        q = src[::-1] if rv else src
        q = q.translate(str.maketrans('0123456789AB', mp))
        if tzf: q = q.translate(str.maketrans('AB', 'BA'))
        a_, b_, c_, tag = SV2['versions2'][t][j]
        assert q[:11] == a_ and q[-11:] == b_
        chunks.append(('B', q.encode()))
        i += 1
    elif it[0] == 'cv':
        _, t, v = it
        if v < 0:
            sg = S[segof_t[t]]
            chunks.append(('B', W[sg['a']: sg['b'] + 12]))
        else:
            a_, b_, c_, tag = SV['versions'][t][v]
            _, p, tzf = tag
            cy = SV['cyc'][t]
            x = (cy + cy)[p: p + 1449]
            if tzf: x = x.translate(str.maketrans('AB', 'BA'))
            assert x[:11] == a_ and x[-11:] == b_
            chunks.append(('B', x.encode()))
        i += 1
    else:
        _, A, rev, tz, k, B = it
        s0, e0, ic, fa, la = SRC[A]
        if A < 100:
            x = W[S[fa]['a']: S[la]['b'] + 12]
        else:
            q = A // 100 - 1; xs = XB[q]['S']
            x = WXS[q][xs[fa]['a']: xs[la]['b'] + 12]
        assert x[:11].decode() == s0 if not rev else True
        if rev:
            x = x[::-1]
        chunks.append(('B', x.translate(tbl(letter_map(A, B, rev, tz, k)))))
        i += 1


def head(c):
    return (W[c[1]: c[1] + 11] if c[0] == 'W' else c[1][:11]).decode()


def tail(c):
    return (W[c[2] - 11: c[2]] if c[0] == 'W' else c[1][-11:]).decode()


out = open(sys.argv[3], 'wb')
total = 0
for h, c in enumerate(chunks):
    o = ov(tail(chunks[h - 1]), head(c)) if h > 0 else 0
    if c[0] == 'W':
        out.write(W[c[1] + o: c[2]]); total += c[2] - c[1] - o
    else:
        out.write(c[1][o:]); total += len(c[1]) - o
out.close()
def _w(it):
    if it[0] == 'cv2':
        a_, b_, c_, tag = SV2['versions2'][it[1]][it[2]]; return a_, b_, c_
    if it[0] == 'cv':
        _, t, v = it
        if v < 0: return item_words(('seg', segof_t[t]))
        a_, b_, c_, tag = SV['versions'][t][v]; return a_, b_, c_
    return item_words(it)
_W = [_w(it) for it in P]
_tot = sum(w[2] for w in _W) + sum(jc(_W[i - 1][1], _W[i][0]) for i in range(1, len(_W)))
_base = sum(cut[S[i]['t']] for i in range(NS)) + sum(S[i]['w'] - 3 for i in range(1, NS))
print('chunks', len(chunks), 'written', total, 'predicted', BASE_LEN + _tot - _base)
