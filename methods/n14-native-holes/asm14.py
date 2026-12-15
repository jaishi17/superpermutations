# asm14.py (n14design, AGENT assembly 2026-12-04): global assembly of an n = 14 word for the NEW selection
# (work/W0273_sq_l1.sel) from the record's segments (W-0273, w273/W0273b.segs), following replan14.py.
# Modes:
#   fillpieces WALKOF NAMES INFO OUT
#        WALKOF = spell14b walkof output for the fill loops (same order as NAMES "r fillname"), INFO = spell14b info.
#        OUT lines "t fillname kind walk": the trail of every hole of a fill (kind 0, walk -1) and every trail of a walk
#        whose loops all lie in the fill (kind 1).  Walk sizes from INFO: sum over its trails of (R - nslices) =
#        2340 * loops (each loop: rotation counts of its 11 ports sum to 156; R = 15 * sum c + nslices).
#   base SEGS LOC FPOS CUTAT TOUCHED FILLPIECES INFO CHGRANKS OUTPIECES OUTSPLIT [TLOC]
#        replan14 'pieces' logic + every segment whose new trail is a fill piece is DROPPED (the fill builder places
#        it).  OUTSPLIT lines "t kind ref R nslices" = every trail that is neither written nor a fill piece.
#        TLOC = slot14 locwin output for the touched segments' first windows ("T<i> t o ..."): a touched segment is
#        cut at the true position of its old first window in B (findpos of the old slice is wrong when that loop
#        changed: 2 slices of W0273_sq_l1 do not even exist); segments located by neither are dropped.
#   tcq SEGS FPOS TOUCHED TLOC OUTCQ    cutat queries for the touched segments (same positions as mode base)
#   splice BASE INSERTS CUTAT INFO OUT
#        BASE = plan pieces "t a l" (one piece per written trail, each trail written whole: l = R + n - g);
#        a carrier may also lie in an inserted piece that writes a whole trail (nested inserts, e.g. a fill whose
#        carrier is inside a split-off); E_c = last window of its host piece -> the insert goes right after the piece;
#        INSERTS lines "INS id t_c o_c w" (carrier slot: E = window at offset o_c of trail t_c, S = window w letters
#        later) followed by its pieces "t a l" (in word order) up to the next INS line.  CUTAT = spell14b cutat output
#        for the queries "t_c o_c" and "t_c o_c+w" of every INS (written by mode 'slotq').  Each base piece holding
#        a carrier is cut at its carriers in offset order: (t, a, o'+14), inserted pieces, (t, o_c+w, rest) ...
#        Checks: E and S are permutation windows, S is the next permutation window after E (g at o_c+w == w), S is
#        inside the piece after E.  Two inserts at the same slot are chained (warning).
#   slotq INSERTS OUTQ          cutat queries for mode splice
#   buildins CARRIERFPOS BUILDDIR FILLLIST INFO OUT
#        per-fill build files BUILDDIR/build_<name>.txt -> INSERTS:  "CARRIER r j k delta w" (findpos semantics),
#        "N t f z" -> piece "t f ((z - f) mod R_t) + 14".  CARRIERFPOS = spell14b findpos output for all CARRIER lines
#        (mode 'carrq' writes the queries, one per fill in FILLLIST order).
#   carrq BUILDDIR FILLLIST OUTQ
#   splicecost SPLICED SPLICED_ASM BASE BASE_ASM   letters added per insert group (assembled), vs expected
#   covq INSERTS OUTQ / cover INSERTS CUTAT INFO NEEDED   coverage check of inserted pieces (all needed trails whole)
#   touched WALKOF_OLD OUT / fillq FILLDIR OUTPREFIX / twin SEGS TOUCHED OUT     inputs (see each mode)
#   splitins SLOTS SPLIT INFO OUT       split-off inserts at their cheapest free carrier slots (slot14 slots)
import sys, os
n = 14

def load_segs(p):
    S = []
    for line in open(p):
        f = line.split()
        S.append((int(f[0]), int(f[1]), int(f[2]), f[5], f[6]))
    return S

def load_loc(p, N):
    L = [None] * N
    for line in open(p):
        i, t, st, nh, ng, r, j, k, d, R = line.split()
        L[int(i)] = (int(t), int(st), int(r), int(j), int(k), int(d), int(R), int(ng))
    return L

def load_info(p):
    T = {}
    for line in open(p):
        f = line.split()
        T[int(f[0])] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6]))   # kind ref r0 j0 R nsl
    return T

def load_pieces(p):
    P = []
    for line in open(p):
        if line.startswith('#') or not line.strip(): continue
        f = line.split()
        P.append((int(f[0]), int(f[1]), int(f[2])))
    return P

mode = sys.argv[1]

if mode == 'fillpieces':
    walkof, names, info, out = sys.argv[2:6]
    T = load_info(info)
    wsize = {}
    for t, (kind, ref, r0, j0, R, nsl) in T.items():
        if kind == 1: wsize[ref] = wsize.get(ref, 0) + (R - nsl)
    bad = [w for w, s in wsize.items() if s % 2340]
    if bad: raise SystemExit('walk sizes not divisible by 2340: %d walks' % len(bad))
    wsize = {w: s // 2340 for w, s in wsize.items()}
    nm = [l.split() for l in open(names)]
    cnt = {}; wf = {}; winfo = {}; holes = []
    for q, line in enumerate(open(walkof)):
        f = line.split(); r, v, w, ft, nt = int(f[0]), int(f[1]), int(f[2]), int(f[3]), int(f[4])
        if int(nm[q][0]) != r: raise SystemExit('walkof / names order mismatch at %d' % q)
        name = nm[q][1]
        if w == -1: holes.append((ft, name)); continue
        cnt[w] = cnt.get(w, 0) + 1; wf.setdefault(w, set()).add(name); winfo[w] = (ft, nt)
    inside = [w for w in cnt if cnt[w] == wsize[w]]
    multi = [w for w in inside if len(wf[w]) > 1]
    partial = [w for w in cnt if cnt[w] < wsize[w]]
    ntr = 0; perfill = {}
    with open(out, 'w') as fo:
        for t, name in holes:
            fo.write('%d %s 0 -1\n' % (t, name)); perfill.setdefault(name, [0, 0, 0])[0] += 1
        for w in sorted(inside):
            ft, nt = winfo[w]; name = sorted(wf[w])[0]
            pf = perfill.setdefault(name, [0, 0, 0]); pf[1] += 1; pf[2] += nt
            for t in range(ft, ft + nt): fo.write('%d %s 1 %d\n' % (t, name, w)); ntr += 1
    print('fill holes', len(holes), 'walks inside a fill', len(inside), 'their trails', ntr,
          'walks inside but over two fills', len(multi), 'walks partly in fills', len(partial),
          'loops of partial walks in fills', sum(cnt[w] for w in partial))
    hs = sorted(set(v[0] for v in perfill.values())); ws = sorted(set(v[2] for v in perfill.values()))
    print('per fill: holes', hs, 'walk trails', ws, 'fills', len(perfill))
    if multi: print('WARNING walks over two fills:', multi[:20])

elif mode == 'touched':
    # touched WALKOF_OLD OUT : record trails touched by the change = every trail of the record walk (or the hole trail)
    # of every changed loop (spell14b walkof on the record selection, one line per changed loop)
    T = set()
    for l in open(sys.argv[2]):
        f = l.split(); ft, nt = int(f[3]), int(f[4])
        T.update(range(ft, ft + nt))
    with open(sys.argv[3], 'w') as fo:
        for t in sorted(T): fo.write('%d\n' % t)
    print('touched record trails', len(T))

elif mode == 'fillq':
    # fillq FILLDIR OUTPREFIX : OUTPREFIX.txt (fill names, sorted), .ranks (all fill loops), .names ("r name")
    fdir, op = sys.argv[2:4]
    names = sorted(f[5:-6] for f in os.listdir(fdir) if f.startswith('fill_') and f.endswith('.ranks'))
    seen = set(); nl = 0
    with open(op + '.txt', 'w') as ft, open(op + '.ranks', 'w') as fr, open(op + '.names', 'w') as fn:
        for nm in names:
            ft.write(nm + '\n')
            for l in open(os.path.join(fdir, 'fill_%s.ranks' % nm)):
                r = int(l)
                if r in seen: raise SystemExit('loop %d in two fills' % r)
                seen.add(r); fr.write('%d\n' % r); fn.write('%d %s\n' % (r, nm)); nl += 1
    print('fills', len(names), 'fill loops', nl)

elif mode == 'twin':
    # twin SEGS TOUCHED OUT : "T<i> firstwindow" for every segment of a touched record trail (input of slot14 locwin)
    TO = set(int(l) for l in open(sys.argv[3])); k = 0
    with open(sys.argv[4], 'w') as fo:
        for i, line in enumerate(open(sys.argv[2])):
            f = line.split()
            if int(f[0]) in TO: fo.write('T%d %s\n' % (i, f[5])); k += 1
    print('touched segments', k)

elif mode == 'splitins':
    # splitins SLOTS SPLIT INFO OUT : one insert per split-off trail x at its cheapest carrier slot not used by
    # another split-off (slot14 slots output "x p g delta t o_E w_s w1 w2", best first); x written whole from cut p
    # (R + n - g letters); expected added letters = R + delta.  No slot: appended at the end of the word.
    slots, split, info, out = sys.argv[2:6]
    T = load_info(info)
    C = {}
    for l in open(slots):
        f = l.split(); C.setdefault(int(f[0]), []).append(tuple(int(v) for v in f[1:]))
    X = [int(l.split()[0]) for l in open(split)]
    used = set(); tot = 0; totd = 0; nend = 0; hist = {}
    with open(out, 'w') as fo:
        for x in sorted(X, key=lambda x: len(C.get(x, []))):
            R = T[x][4]; pick = None
            for c in C.get(x, []):
                p, g, d, t, oE, ws, w1, w2 = c
                if t < 0: continue
                if (t, oE) in used: continue
                pick = c; break
            if pick is None:
                c0 = C.get(x, [None])[0]
                if c0 is None or c0[0] < 0: raise SystemExit('split-off %d: no cut known' % x)
                p, g = c0[0], c0[1]
                fo.write('INS split%d END -1 0\n%d %d %d\n' % (x, x, p, R + n - g)); nend += 1; continue
            p, g, d, t, oE, ws, w1, w2 = pick; used.add((t, oE))
            fo.write('INS split%d %d %d %d %d\n%d %d %d\n' % (x, t, oE, ws, R + d, x, p, R + n - g))
            tot += R + d; totd += d; hist[d] = hist.get(d, 0) + 1
    print('split-offs', len(X), 'placed at a slot', len(X) - nend, 'appended at the end', nend,
          'letters (R + delta)', tot, 'sum delta', totd, 'delta histogram', sorted(hist.items()))

elif mode in ('base', 'tcq'):
    # tcq  SEGS FPOS TOUCHED TLOC OUTCQ : cutat queries "t o" for the touched segments (position of the old first
    #      window in B: from TLOC = slot14 locwin output "T<i> t o r j k delta" when found, else from FPOS)
    # base SEGS LOC FPOS CUTAT TOUCHED FILLPIECES INFO CHGRANKS OUTPIECES OUTSPLIT [TLOC]
    def touched_positions(S, FP, TO, tlocp):
        TL = {}
        if tlocp:
            for l in open(tlocp):
                f = l.split()
                if f[0].startswith('T') and int(f[1]) >= 0: TL[int(f[0][1:])] = (int(f[1]), int(f[2]))
        P = {}; nloc = nfp = nnone = ndiff = 0
        for i in range(len(S)):
            if S[i][0] not in TO: continue
            tB, oB = int(FP[i][4]), int(FP[i][5])
            if i in TL:
                if (tB, oB) != TL[i]: ndiff += 1
                P[i] = TL[i]; nloc += 1
            elif tB >= 0: P[i] = (tB, oB); nfp += 1
            else: nnone += 1
        return P, (nloc, nfp, nnone, ndiff)
    if mode == 'tcq':
        segs, fpos, touched, tloc, outq = sys.argv[2:7]
        S = load_segs(segs); FP = [l.split() for l in open(fpos)]; TO = set(int(l) for l in open(touched))
        P, st = touched_positions(S, FP, TO, tloc)
        with open(outq, 'w') as fo:
            for i in sorted(P): fo.write('%d %d\n' % P[i])
        print('touched segments: located by window %d, by slice (findpos) %d, not located %d, window != slice position %d' % st)
        raise SystemExit(0)
    segs, loc, fpos, cutat, touched, fillp, info, chg, outp, outs = sys.argv[2:12]
    tloc = sys.argv[12] if len(sys.argv) > 12 else None
    S = load_segs(segs); L = load_loc(loc, len(S)); FP = [l.split() for l in open(fpos)]
    CU = {}
    for l in open(cutat):
        f = l.split(); CU[(int(f[0]), int(f[1]))] = (int(f[2]), int(f[3]), int(f[4]), f[5], f[6])
    TO = set(int(l) for l in open(touched))
    FPC = {}
    for l in open(fillp):
        f = l.split(); FPC[int(f[0])] = f[1]
    CH = set(int(l) for l in open(chg))
    T = load_info(info)
    TP, tst = touched_positions(S, FP, TO, tloc)
    used = set(); kept = repl = merged = notperm = 0; filldrop_t = filldrop_k = 0; keymis = 0; rch = 0; unloc = 0
    written = set(); letters = 0
    with open(outp, 'w') as fo:
        for i in range(len(S)):
            t, a, b, fw, lw = S[i]
            if t not in TO:
                tB, oB = int(FP[i][4]), int(FP[i][5])
                if tB < 0: raise SystemExit('segment %d (untouched): slice not found in B' % i)
                if oB != L[i][1]: raise SystemExit('segment %d: untouched trail moved (%d -> %d)' % (i, L[i][1], oB))
                if tB in FPC: filldrop_k += 1; continue
                if tB in written: raise SystemExit('segment %d: kept trail %d written twice' % (i, tB))
                fo.write('%d %d %d\n' % (tB, oB, b - a + n)); kept += 1; written.add(tB); letters += b - a + n
            else:
                if L[i][2] in CH: rch += 1
                if i not in TP: unloc += 1; continue
                tB, oB = TP[i]
                if tB in FPC: filldrop_t += 1; continue
                if tB in used: merged += 1; continue
                used.add(tB); R, g, isp, sk, ek = CU[(tB, oB)]
                if R != T[tB][4]: raise SystemExit('segment %d: R mismatch' % i)
                if not isp: notperm += 1
                if sk != fw[:12]: keymis += 1
                if tB in written: raise SystemExit('segment %d: replaced trail %d written twice' % (i, tB))
                fo.write('%d %d %d\n' % (tB, oB, R + n - g)); repl += 1; written.add(tB); letters += R + n - g
    split = [t for t in sorted(T) if t not in written and t not in FPC]
    with open(outs, 'w') as fo:
        for t in split:
            kind, ref, r0, j0, R, nsl = T[t]; fo.write('%d %d %d %d %d\n' % (t, kind, ref, R, nsl))
    print('touched segments: located by window %d, by slice (findpos) %d, not located %d, window != slice position %d' % tst)
    print('segments', len(S), 'kept', kept, 'replaced', repl, 'dropped (merged)', merged,
          'fill-dropped: touched', filldrop_t, 'untouched', filldrop_k, 'touched not located (dropped)', unloc)
    print('replacement cuts not at a permutation window', notperm, 'replacement first window != old first window', keymis,
          'touched segments whose first-window loop changed', rch)
    print('trails in B', len(T), 'written', len(written), 'fill pieces', len(FPC), 'split-offs', len(split),
          'split-off letters (sum R)', sum(T[t][4] for t in split), 'pieces letters before overlaps', letters)
    if len(written) + len(FPC) + len(split) != len(T): print('WARNING: written and fill pieces overlap')

elif mode in ('slotq', 'splice'):
    # INSERTS: "INS id t_c o_c w [expected_added]" then its pieces "t a l"; "INS id END -1 0 [exp]" = append at the end
    ins = []   # (id, t_c, o_c, w, [pieces], expected or None)
    for line in open(sys.argv[3] if mode == 'splice' else sys.argv[2]):
        f = line.split()
        if not f or f[0].startswith('#'): continue
        if f[0] == 'INS':
            exp = int(f[5]) if len(f) > 5 else None
            if f[2] == 'END': ins.append((f[1], -1, -1, 0, [], exp))
            else: ins.append((f[1], int(f[2]), int(f[3]), int(f[4]), [], exp))
        else: ins[-1][4].append((int(f[0]), int(f[1]), int(f[2])))
    if mode == 'slotq':
        with open(sys.argv[3], 'w') as fo:
            for (iid, t, o, w, ps, exp) in ins:
                if t >= 0: fo.write('%d %d\n%d %d\n' % (t, o, t, o + w))
        print('inserts', len(ins), 'cutat queries written'); raise SystemExit(0)
    # splice BASE INSERTS CUTAT INFO OUT   (+ OUT.map / OUT.exp for mode splicecost)
    # A carrier slot may lie in a base piece or in an inserted piece that writes a whole trail (e.g. a fill whose
    # carrier is inside a split-off trail): inserts are nested.
    base, _, cutat, info, out = sys.argv[2:7]
    P = load_pieces(base); T = load_info(info)
    CU = {}
    for l in open(cutat):
        f = l.split(); CU[(int(f[0]), int(f[1]))] = (int(f[2]), int(f[3]), int(f[4]))   # R g isperm
    pcs = [(t, a, l, ('B', e)) for e, (t, a, l) in enumerate(P)]
    ipcs = []
    for q, (iid, t, o, w, ps, exp) in enumerate(ins):
        idx = []
        for (pt, pa, pl) in ps: pcs.append((pt, pa, pl, ('I', q))); idx.append(len(pcs) - 1)
        ipcs.append(idx)
    host = {}; ndup = 0
    for h, (t, a, l, own) in enumerate(pcs):
        if l - n + 3 >= T[t][4]:                       # the piece holds the whole trail
            if t in host: ndup += 1
            else: host[t] = h
    if ndup: print('WARNING: %d whole-trail pieces of trails already written whole (first one hosts carriers)' % ndup)
    slots = {}; after = {}; tail = []; parent = {}
    errs = 0; njunc = 0; nnest = 0
    for q, (iid, t, o, w, ps, exp) in enumerate(ins):
        if t == -1: tail.append(q); continue
        if t not in host: print('ERROR insert %s: carrier trail %d is not written whole by the plan' % (iid, t)); errs += 1; continue
        h = host[t]; th, a, l, own = pcs[h]
        R, gE, ispE = CU[(t, o)]; R2, gS, ispS = CU[(t, o + w)]
        op = (o - a) % R
        bad = []
        if own[0] == 'I' and own[1] == q: bad.append('carrier inside its own pieces')
        if not ispE: bad.append('E not a permutation window')
        if not ispS: bad.append('S not a permutation window')
        if gS != w: bad.append('S is not the next permutation window after E (g %d != w %d)' % (gS, w))
        if op > l - n: bad.append('E outside the host piece (o\' %d l %d)' % (op, l))
        if bad: print('ERROR insert %s:' % iid, '; '.join(bad)); errs += 1; continue
        parent[q] = own
        if own[0] == 'I': nnest += 1
        if op + w > l - n:
            # E_c is the last window of the host piece: the piece's cut lies between E_c and S_c, so E_c and S_c are
            # not adjacent in the word.  The insert goes right after E_c = right after the host piece; its join to the
            # element that follows replaces the designed join to S_c (cost difference reported by splicecost).
            print('WARNING insert %s: E_c is the last window of its host piece (trail %d): placed after the piece' % (iid, t))
            after.setdefault(h, []).append(q); njunc += 1; continue
        slots.setdefault(h, []).append((op, w, q))
    for q in parent:   # no cycles: every insert must hang below a base piece
        seen = set(); cur = q
        while parent.get(cur, ('B', 0))[0] == 'I':
            if cur in seen: print('ERROR insert %s: nested in a cycle' % ins[q][0]); errs += 1; break
            seen.add(cur); cur = parent[cur][1]
    if errs: raise SystemExit('%d bad inserts' % errs)
    fo = open(out, 'w'); fm = open(out + '.map', 'w')
    # OUT.map: one line per OUT piece: "B e" (part of base piece e) or "I id" (part of a piece of insert id), followed
    # by " AFTER ids:ovorig[;ids:ovorig]" on the first element after an insert group (ovorig = overlap the neighbours
    # had before: n - w for a slot inside a piece, -1 = the base junction in front of this base piece, -3 = unknown);
    # "#END ids" for groups that end the word.
    st = {'pend': [], 'nchain': 0, 'npieces': 0}
    def outp(t, a, l, tag):
        fo.write('%d %d %d\n' % (t, a, l))
        if st['pend']:
            fm.write('%s AFTER %s\n' % (tag, ';'.join('%s:%d' % (','.join(ids), ovo) for ids, ovo in st['pend']))); st['pend'] = []
        else: fm.write(tag + '\n')
    def emit_piece(h):
        t, a, l, own = pcs[h]
        tag = ('B %d' % own[1]) if own[0] == 'B' else ('I %s' % ins[own[1]][0])
        if own[0] == 'I': st['npieces'] += 1
        if h not in slots: outp(t, a, l, tag)
        else:
            L = sorted(slots[h]); cur = 0; k = 0
            while k < len(L):
                op, w, q = L[k]; grp = [q]
                while k + 1 < len(L) and L[k + 1][0] == op:
                    if L[k + 1][1] != w: raise SystemExit('two inserts at offset %d with different w' % op)
                    grp.append(L[k + 1][2]); k += 1
                if len(grp) > 1: print('WARNING: %d inserts at the same slot (trail %d offset %d): chained' % (len(grp), t, a + op)); st['nchain'] += 1
                outp(t, a + cur, op - cur + n, tag)
                for qq in grp:
                    for pi in ipcs[qq]: emit_piece(pi)
                st['pend'].append(([ins[qq][0] for qq in grp], n - w))
                cur = op + w; k += 1
            outp(t, a + cur, l - cur, tag)
        if h in after:
            if len(after[h]) > 1: print('WARNING: %d inserts after one host piece: chained' % len(after[h])); st['nchain'] += 1
            for qq in after[h]:
                for pi in ipcs[qq]: emit_piece(pi)
            st['pend'].append(([ins[qq][0] for qq in after[h]], -1 if own[0] == 'B' else -3))
    for e in range(len(P)): emit_piece(e)
    if st['pend'] and tail: fm.write('#END %s\n' % ';'.join(','.join(ids) for ids, ovo in st['pend'])); st['pend'] = []
    for qq in tail:
        for pi in ipcs[qq]: emit_piece(pi)
    if tail: fm.write('#END %s\n' % ','.join(ins[qq][0] for qq in tail))
    elif st['pend']: fm.write('#END %s\n' % ';'.join(','.join(ids) for ids, ovo in st['pend']))
    fo.close(); fm.close()
    nins_pieces = sum(len(x) for x in ipcs)
    if st['npieces'] != nins_pieces: raise SystemExit('only %d of %d inserted pieces were placed' % (st['npieces'], nins_pieces))
    with open(out + '.exp', 'w') as fe:
        for (iid, t, o, w, ps, exp) in ins: fe.write('%s %s\n' % (iid, exp if exp is not None else 'NA'))
    print('base pieces', len(P), 'inserts', len(ins), 'host pieces cut', len(slots), 'nested inserts (host = inserted piece)', nnest,
          'placed after a piece (E_c last window)', njunc, 'appended at the end', len(tail), 'inserted pieces', nins_pieces, 'chained slots', st['nchain'])

elif mode == 'splicecost':
    # splicecost SPLICED SPLICED_ASM BASE BASE_ASM : letters each insert group adds to the assembled word.
    #   element after a group: group += (assembled - raw length) + ovorig; its owner (if an insert) += raw - ovorig;
    #   any other element: its owner (if an insert) += assembled length.  Expected values from SPLICED.exp.
    spl, sasm, base, basm = sys.argv[2:6]
    raw = load_pieces(spl); SA = load_pieces(sasm); BP = load_pieces(base); BA = load_pieces(basm)
    if len(raw) != len(SA): raise SystemExit('spliced / assembled plan length mismatch')
    EXP = {}
    for l in open(spl + '.exp'):
        a, b = l.split(); EXP[a] = None if b == 'NA' else int(b)
    own = {}; grp = {}; groups = []; na = set(); i = 0
    for line in open(spl + '.map'):
        m = line.split()
        if m[0] == '#END':
            for key in m[1].split(';'):
                if key not in grp: grp[key] = 0; groups.append(key)
            continue
        lout, lraw = SA[i][2], raw[i][2]; i += 1
        owner = m[1] if m[0] == 'I' else None
        if len(m) > 2 and m[2] == 'AFTER':
            anns = [a.rsplit(':', 1) for a in m[3].split(';')]
            for key, ovo in anns[:-1]:
                if key not in grp: grp[key] = 0; groups.append(key)
                na.add(key)
            key, ovo = anns[-1]; ovo = int(ovo)
            if key not in grp: grp[key] = 0; groups.append(key)
            if ovo == -1: ovo = (BP[int(m[1])][2] - BA[int(m[1])][2]) if m[0] == 'B' else None
            elif ovo == -3: ovo = None
            if ovo is None: na.add(key); ovo = 0
            grp[key] += (lout - lraw) + ovo
            if owner is not None: own[owner] = own.get(owner, 0) + lraw - ovo
        elif owner is not None: own[owner] = own.get(owner, 0) + lout
    tot = totexp = nmis = 0
    for key in groups:
        ids = key.split(',')
        c = grp[key] + sum(own.get(x, 0) for x in ids)
        ex = [EXP.get(x) for x in ids]
        exs = None if any(v is None for v in ex) else sum(ex)
        tot += c
        if exs is not None:
            totexp += exs
            if exs != c: nmis += 1
        print('INSCOST %s actual %d expected %s diff %s%s' % (key, c, exs, (c - exs) if exs is not None else 'NA', ' (cost attribution approximate)' if key in na else ''))
    print('insert groups', len(groups), 'total added', tot, 'total expected (where given)', totexp, 'groups off expectation', nmis)

elif mode in ('covq', 'cover'):
    # covq INSERTS OUTQ : cutat queries "t a" and "t a+l-n" for every inserted piece
    # cover INSERTS CUTAT INFO NEEDED : every trail listed in NEEDED (first column) must be covered by the inserted
    #   pieces: each piece starts and ends at a permutation window and the union of a trail's pieces holds every
    #   permutation window of its cyclic word (gap before each merged arc compared with g at the arc's start).
    pcs = []
    for line in open(sys.argv[2]):
        f = line.split()
        if not f or f[0].startswith('#') or f[0] == 'INS': continue
        pcs.append((int(f[0]), int(f[1]), int(f[2])))
    if mode == 'covq':
        with open(sys.argv[3], 'w') as fo:
            for (t, a, l) in pcs: fo.write('%d %d\n%d %d\n' % (t, a, t, a + l - n))
        print('pieces', len(pcs)); raise SystemExit(0)
    cutat, info, needed = sys.argv[3:6]
    T = load_info(info)
    CU = {}
    for l in open(cutat):
        f = l.split(); t = int(f[0]); CU[(t, int(f[1]) % T[t][4])] = (int(f[2]), int(f[3]), int(f[4]))
    need = set(int(l.split()[0]) for l in open(needed))
    arcs = {}; bad = 0
    for (t, a, l) in pcs:
        R = T[t][4]
        R1, g, isp = CU[(t, a % R)]; R2, g2, isp2 = CU[(t, (a + l - n) % R)]
        if not isp or not isp2: bad += 1; print('piece %d %d %d does not start/end at a permutation window' % (t, a, l))
        if l < n: bad += 1; print('piece %d %d %d shorter than a window' % (t, a, l))
        arcs.setdefault(t, []).append((a % R, a % R + l - n))   # window starts covered, inclusive
    missing = [t for t in need if t not in arcs]
    extra = [t for t in arcs if t not in need]
    uncovered = 0
    for t, A in arcs.items():
        R = T[t][4]
        A.sort()
        mer = []
        for s, e in A:
            if mer and s <= mer[-1][1] + 1: mer[-1][1] = max(mer[-1][1], e)
            else: mer.append([s, e])
        # wrap: the last merged arc may reach past R into the first ones
        if len(mer) > 1:
            while len(mer) > 1 and mer[-1][1] + 1 >= mer[0][0] + R:
                mer[-1][1] = max(mer[-1][1], mer[0][1] + R); mer.pop(0)
        if len(mer) == 1 and mer[0][1] - mer[0][0] + 1 >= R: continue
        for k in range(len(mer)):
            s = mer[k][0]; pe = mer[k - 1][1] - (R if k == 0 else 0)
            if k == 0 and len(mer) == 1: pe = mer[0][1] - R
            d = s - pe
            g = CU[(t, s % R)][1]
            if g < d: uncovered += 1; print('trail %d: permutation windows uncovered before window %d (gap %d, g %d)' % (t, s % R, d, g))
    print('pieces', len(pcs), 'bad pieces', bad, 'trails needed', len(need), 'missing', len(missing), 'covered extra trails', len(extra),
          'uncovered gaps', uncovered)
    if missing: print('MISSING trails (first 20):', sorted(missing)[:20])
    if extra: print('EXTRA trails (first 20):', sorted(extra)[:20])

elif mode == 'carrq':
    bdir, flist, outq = sys.argv[2:5]
    with open(outq, 'w') as fo:
        for line in open(flist):
            name = line.split()[0]
            p = os.path.join(bdir, 'build_%s.txt' % name)
            if not os.path.exists(p): continue
            for l in open(p):
                f = l.split()
                if f and f[0] == 'CARRIER': fo.write('%s %s %s %s\n' % (f[1], f[2], f[3], f[4]))

elif mode == 'buildins':
    # buildins CARRIERFPOS BUILDDIR FILLLIST INFO OUT : one INS group per build file (FILLLIST order); expected added
    # letters = "added A" of the COST line (if any); missing build files are reported and skipped.
    cfpos, bdir, flist, info, out = sys.argv[2:7]
    T = load_info(info)
    CF = [l.split() for l in open(cfpos)]
    qi = 0; nins = 0; npc = 0; letters = 0; nmiss = 0; totexp = 0
    with open(out, 'w') as fo:
        for line in open(flist):
            name = line.split()[0]
            p = os.path.join(bdir, 'build_%s.txt' % name)
            if not os.path.exists(p): nmiss += 1; print('MISSING build file', p); continue
            car = None; exp = None; pcs = []
            for l in open(p):
                f = l.split()
                if not f or f[0].startswith('#'): continue
                if f[0] == 'CARRIER':
                    if car is not None: raise SystemExit('two CARRIER lines in %s' % p)
                    r, j, k, d, w = f[1:6]; c = CF[qi]; qi += 1
                    if c[:4] != [r, j, k, d]: raise SystemExit('carrier findpos order mismatch (%s)' % name)
                    if int(c[4]) < 0: raise SystemExit('carrier slice not found (%s)' % name)
                    car = (c[4], c[5], w)
                elif f[0] == 'COST':
                    if 'added' in f: exp = int(f[f.index('added') + 1])
                elif f[0] == 'N':
                    t, fz, z = int(f[1]), int(f[2]), int(f[3]); R = T[t][4]
                    pl = (z - fz) % R + n
                    pcs.append((t, fz, pl)); npc += 1; letters += pl
            if car is None: raise SystemExit('no CARRIER line in %s' % p)
            fo.write('INS %s %s %s %s%s\n' % (name, car[0], car[1], car[2], (' %d' % exp) if exp is not None else ''))
            for (t, fz, pl) in pcs: fo.write('%d %d %d\n' % (t, fz, pl))
            nins += 1
            if exp is not None: totexp += exp
    print('fills', nins, 'missing build files', nmiss, 'pieces', npc, 'letters before overlaps', letters, 'expected added (COST)', totexp)
else:
    raise SystemExit('unknown mode')
