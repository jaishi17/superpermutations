// Gain-one superpermutation search + word builder.
//
// Model (Williams/Egan/Houston kernel framework):
//   * 1-cycle  = rotation class of a permutation (vertex), (n-1)! of them.
//   * 2-cycle  = "row" a|Q: symbol a plus a cyclic order Q of the other n-1
//                symbols. Its n-1 incidences are the classes obtained by
//                inserting a into each gap of Q. Selecting a row switches the
//                door of each incidence (the rotation that starts with a) from
//                a weight-1 edge to the weight-2 edge  a b u -> u b a.
//   * kernel   = n-2 rows with marker a=n-1 and base = (0..n-3) cyclic with
//                n-2 inserted at successive positions; consecutive kernel
//                blocks are joined by weight-3 seams  a b c u -> u c b a.
//   * A set of R_n=(n-1)((n-3)!-1) extra rows such that each row, when added,
//     meets the already-covered classes in exactly one class (a spanning
//     hypertree rooted at the kernel) yields a superpermutation of length
//     n!+(n-1)!+(n-2)!+(n-3)!+n-4.
//
// Usage:
//   sp search N SEED MAXREPAIRS CERT_OUT     grow + repair a hypertree
//   sp build  N CERT WORD_OUT                compile certificate to word
//
// Certificate format: text, first line "N R", then R lines "rowid anchorclass".

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int n;
static int64_t fact[16];
static int NR, NC;          // number of rows, classes
static int *inc;            // inc[r*(n-1)+g] = class of incidence g of row r
static int *rowsOf;         // rowsOf[c*n+k]  = k-th row through class c
static unsigned char *isKernelRow;

static int64_t lehmer(const int *s, int k) {
    int64_t r = 0;
    for (int i = 0; i < k; i++) {
        int c = 0;
        for (int j = i + 1; j < k; j++) if (s[j] < s[i]) c++;
        r = r * (k - i) + c;
    }
    return r;
}

// class rank of cyclic word w[0..n-1]
static int classRank(const int *w) {
    int pos = 0, s[16];
    while (w[pos] != 0) pos++;
    for (int i = 1; i < n; i++) s[i - 1] = w[(pos + i) % n];
    return (int)lehmer(s, n - 1);
}

// row id of a | cyclic base b[0..n-2]
static int rowId(int a, const int *b) {
    int m = 0, s[16];
    for (int i = 1; i < n - 1; i++) if (b[i] < b[m]) m = i;
    for (int i = 1; i < n - 1; i++) s[i - 1] = b[(m + i) % (n - 1)];
    return (int)(a * fact[n - 2] + lehmer(s, n - 2));
}

static int nextPerm(int *p, int k) {
    int i = k - 2;
    while (i >= 0 && p[i] > p[i + 1]) i--;
    if (i < 0) return 0;
    int j = k - 1;
    while (p[j] < p[i]) j--;
    int t = p[i]; p[i] = p[j]; p[j] = t;
    for (int l = i + 1, h = k - 1; l < h; l++, h--) { t = p[l]; p[l] = p[h]; p[h] = t; }
    return 1;
}

static void rowBase(int r, int *a_out, int *b) {
    // unrank row r -> a, base b[0..n-2]
    int a = (int)(r / fact[n - 2]);
    int64_t idx = r % fact[n - 2];
    int syms[16], k = 0;
    for (int x = 0; x < n; x++) if (x != a) syms[k++] = x;  // k = n-1, sorted
    b[0] = syms[0];
    int rest[16], m = n - 2;
    for (int i = 0; i < m; i++) rest[i] = syms[i + 1];
    for (int i = 0; i < m; i++) {
        int64_t f = fact[m - 1 - i];
        int d = (int)(idx / f); idx %= f;
        b[1 + i] = rest[d];
        for (int j = d; j < m - 1 - i; j++) rest[j] = rest[j + 1];
    }
    *a_out = a;
}

static int kernelRows[16];
static int kA, kB, kR[16];

static void setup(int N) {
    n = N;
    fact[0] = 1;
    for (int i = 1; i < 16; i++) fact[i] = fact[i - 1] * i;
    NR = (int)(n * fact[n - 2]);
    NC = (int)fact[n - 1];
    inc = malloc(sizeof(int) * (size_t)NR * (n - 1));
    rowsOf = malloc(sizeof(int) * (size_t)NC * n);
    int *fill = calloc(NC, sizeof(int));
    isKernelRow = calloc(NR, 1);
    for (int r = 0; r < NR; r++) {
        int a, b[16], w[16];
        rowBase(r, &a, b);
        if (rowId(a, b) != r) { fprintf(stderr, "rowId mismatch\n"); exit(1); }
        for (int g = 0; g < n - 1; g++) {
            int k = 0;
            for (int i = 0; i <= g; i++) w[k++] = b[i];
            w[k++] = a;
            for (int i = g + 1; i < n - 1; i++) w[k++] = b[i];
            int c = classRank(w);
            inc[(size_t)r * (n - 1) + g] = c;
            rowsOf[(size_t)c * n + fill[c]++] = r;
        }
    }
    for (int c = 0; c < NC; c++) if (fill[c] != n) { fprintf(stderr, "class degree\n"); exit(1); }
    free(fill);
    // kernel rows: marker kA, base = kB inserted into cyclic order kR at successive gaps.
    // default: kA=n-1, kB=n-2, kR=(0..n-3); overridable via env KERNEL="a b r0 r1 ..."
    kA = n - 1; kB = n - 2; for (int i = 0; i < n - 2; i++) kR[i] = i;
    char *ke = getenv("KERNEL");
    if (ke) { char *p = ke; kA = (int)strtol(p, &p, 10); kB = (int)strtol(p, &p, 10); for (int i = 0; i < n - 2; i++) kR[i] = (int)strtol(p, &p, 10); }
    for (int j = 0; j <= n - 3; j++) {
        int b[16], k = 0;
        b[k++] = kB;
        for (int i = 1; i <= n - 2; i++) b[k++] = kR[(j + i) % (n - 2)];
        kernelRows[j] = rowId(kA, b);
        isKernelRow[kernelRows[j]] = 1;
    }
}

/* ------------------------------------------------------------------ */
/* search state                                                         */
static unsigned char *inS, *covered;
static int *cnt, *anchorOf, *owner;
static int numS, target;
static uint64_t rng;
static inline uint64_t rnd(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }

// bucket queue keyed by potential (0..n)
static int *bq[17], bqn[17], bqcap[17];
static void push(int c, int p) {
    if (bqn[p] == bqcap[p]) { bqcap[p] = bqcap[p] ? bqcap[p] * 2 : 1024; bq[p] = realloc(bq[p], sizeof(int) * bqcap[p]); }
    bq[p][bqn[p]++] = c;
}
static int potOf(int c) {
    int p = 0;
    for (int k = 0; k < n; k++) { int r = rowsOf[(size_t)c * n + k]; if (!isKernelRow[r] && cnt[r] <= 1) p++; }
    return p;
}
static int availOf(int c) {
    int p = 0;
    for (int k = 0; k < n; k++) { int r = rowsOf[(size_t)c * n + k]; if (!isKernelRow[r] && !inS[r] && cnt[r] == 1) p++; }
    return p;
}
static void pushRowNeighbours(int r) {
    for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (!covered[c]) push(c, potOf(c)); }
}
static void coverClass(int c, int ownerRow) {
    covered[c] = 1; owner[c] = ownerRow;
    for (int k = 0; k < n; k++) {
        int r = rowsOf[(size_t)c * n + k];
        cnt[r]++;
        if (cnt[r] == 1 || cnt[r] == 2) pushRowNeighbours(r);
    }
}
static void uncoverClass(int c) {
    covered[c] = 0; owner[c] = -1;
    for (int k = 0; k < n; k++) {
        int r = rowsOf[(size_t)c * n + k];
        cnt[r]--;
        if (cnt[r] == 1 || cnt[r] == 0) pushRowNeighbours(r);
    }
    push(c, potOf(c));
}
static void addRow(int r) {
    int anc = -1;
    for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (covered[c]) anc = c; }
    inS[r] = 1; anchorOf[r] = anc; numS++;
    for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (c != anc) coverClass(c, r); }
}

// collect subtree rows of r (r first) into buf; returns count (stops at cap)
static int subtree(int r, int *buf, int cap) {
    int k = 0; buf[k++] = r;
    for (int i = 0; i < k; i++) {
        int x = buf[i];
        for (int g = 0; g < n - 1; g++) {
            int c = inc[(size_t)x * (n - 1) + g];
            if (c == anchorOf[x]) continue;
            for (int j = 0; j < n; j++) {
                int y = rowsOf[(size_t)c * n + j];
                if (inS[y] && anchorOf[y] == c) { if (k >= cap) return cap + 1; buf[k++] = y; }
            }
        }
    }
    return k;
}
static void removeRows(int *buf, int k) {
    for (int i = k - 1; i >= 0; i--) {
        int x = buf[i];
        if (!inS[x]) continue;
        inS[x] = 0; numS--;
        for (int g = 0; g < n - 1; g++) {
            int c = inc[(size_t)x * (n - 1) + g];
            if (c != anchorOf[x]) uncoverClass(c);
        }
        anchorOf[x] = -1;
        pushRowNeighbours(x);
    }
}

// score an available row r: returns number of classes that would die, and sum pot drop
static int *mark, markStamp, *potDrop, *tmpList;
static void scoreRow(int r, int *dead, int *drop) {
    markStamp++;
    int ch[16], nch = 0;
    for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (!covered[c]) { ch[nch++] = c; mark[c] = markStamp; } }
    int nt = 0; int d = 0, s = 0;
    // rows affected: through children
    static int seenRow[64], seenAdd[64]; int ns = 0;
    for (int i = 0; i < nch; i++) {
        for (int k = 0; k < n; k++) {
            int r2 = rowsOf[(size_t)ch[i] * n + k];
            if (r2 == r || isKernelRow[r2]) continue;
            int j; for (j = 0; j < ns; j++) if (seenRow[j] == r2) break;
            if (j == ns) { seenRow[ns] = r2; seenAdd[ns] = 0; ns++; }
            seenAdd[j]++;
        }
    }
    for (int j = 0; j < ns; j++) {
        int r2 = seenRow[j];
        if (cnt[r2] <= 1 && cnt[r2] + seenAdd[j] >= 2) {
            for (int g = 0; g < n - 1; g++) {
                int c = inc[(size_t)r2 * (n - 1) + g];
                if (covered[c] || mark[c] == markStamp) continue;
                if (potDrop[c] == 0) tmpList[nt++] = c;
                potDrop[c]++;
            }
        }
    }
    for (int i = 0; i < nt; i++) {
        int c = tmpList[i];
        s += potDrop[c];
        if (potOf(c) - potDrop[c] <= 0) d++;
        potDrop[c] = 0;
    }
    *dead = d; *drop = s;
}

static int *sbuf;
#define SUBCAP 4000

// try to make dead/stuck class c coverable by clearing around it
static void repair(int c, int noise) {
    int bestR = -1, bestKeep = -1, bestCost = 1 << 30;
    for (int k = 0; k < n; k++) {
        int r = rowsOf[(size_t)c * n + k];
        if (isKernelRow[r] || inS[r]) continue;
        // covered incidences
        int cov[16], nc = 0, kern = 0;
        for (int g = 0; g < n - 1; g++) { int x = inc[(size_t)r * (n - 1) + g]; if (covered[x]) { cov[nc++] = x; if (owner[x] == -2) kern++; } }
        if (kern >= 2 || nc == 0) continue;
        // choose keep: the kernel one if any, else the one with largest subtree
        for (int ki = 0; ki < nc; ki++) {
            if (kern && owner[cov[ki]] != -2) continue;
            int cost = 0;
            for (int j = 0; j < nc && cost < bestCost; j++) {
                if (j == ki) continue;
                int o = owner[cov[j]];
                if (o < 0) { cost = 1 << 29; break; }
                cost += subtree(o, sbuf, SUBCAP);
            }
            cost = cost * 4 + (int)(rnd() % 4);
            if (cost < bestCost) { bestCost = cost; bestR = r; bestKeep = cov[ki]; }
        }
    }
    if (bestR < 0) return;
    int r = bestR;
    for (int g = 0; g < n - 1; g++) {
        int x = inc[(size_t)r * (n - 1) + g];
        if (x == bestKeep || !covered[x]) continue;
        int o = owner[x];
        if (o < 0 || !inS[o]) continue;
        int k = subtree(o, sbuf, 1 << 30);
        removeRows(sbuf, k);
    }
    // noise: remove a few random small subtrees near c
    for (int t = 0; t < noise; t++) {
        int r2 = rowsOf[(size_t)c * n + rnd() % n];
        int x = inc[(size_t)r2 * (n - 1) + rnd() % (n - 1)];
        if (!covered[x] || owner[x] < 0) continue;
        int k = subtree(owner[x], sbuf, 200);
        if (k <= 200) removeRows(sbuf, k);
    }
    if (!inS[r] && cnt[r] == 1) addRow(r);
}

/* ------------------------------------------------------------------ */
/* local exact solver: cover an uncovered pocket U exactly with new rows */
static int *uIdx;              // class -> index in U, or -1
static int *U, nU;
static int *fillBy;            // per U index: placed-row index or -1
static int (*optR), (*optA), nOpt, capOpt;
static int *itemOptStart, *itemOpts, *itemOptCnt;
static int *plR, *plA, nPl;
static long nodes, nodeLimit;

static void addOpt(int r, int a) {
    if (nOpt == capOpt) { capOpt = capOpt ? capOpt * 2 : 4096; optR = realloc(optR, sizeof(int) * capOpt); optA = realloc(optA, sizeof(int) * capOpt); }
    optR[nOpt] = r; optA[nOpt] = a; nOpt++;
}
static int optAlive(int o) {
    int r = optR[o];
    for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (c != optA[o] && fillBy[uIdx[c]] >= 0) return 0; }
    return 1;
}
static int cycleFrom(int p) {   // does following anchors from placed row p return to p?
    int x = p;
    for (int steps = 0; steps <= nPl; steps++) {
        int a = plA[x];
        if (uIdx[a] < 0) return 0;
        int y = fillBy[uIdx[a]];
        if (y < 0) return 0;
        if (y == p) return 1;
        x = y;
    }
    return 1;
}
static int dfs(void) {
    if (++nodes > nodeLimit) return 0;
    int best = -1, bestCnt = 1 << 30;
    for (int i = 0; i < nU; i++) {
        if (fillBy[i] >= 0) continue;
        int k = 0;
        for (int j = 0; j < itemOptCnt[i] && k < bestCnt; j++) if (optAlive(itemOpts[itemOptStart[i] + j])) k++;
        if (k < bestCnt) { bestCnt = k; best = i; if (k == 0) return 0; }
    }
    if (best < 0) return 1;  // all filled
    int cand[256], nc = 0;
    for (int j = 0; j < itemOptCnt[best]; j++) { int o = itemOpts[itemOptStart[best] + j]; if (optAlive(o) && nc < 256) cand[nc++] = o; }
    for (int i = nc - 1; i > 0; i--) { int j = (int)(rnd() % (i + 1)); int t = cand[i]; cand[i] = cand[j]; cand[j] = t; }
    for (int t = 0; t < nc; t++) {
        int o = cand[t], r = optR[o], p = nPl;
        plR[p] = r; plA[p] = optA[o]; nPl++;
        for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (c != optA[o]) fillBy[uIdx[c]] = p; }
        if (!cycleFrom(p) && dfs()) return 1;
        for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (c != optA[o]) fillBy[uIdx[c]] = -1; }
        nPl--;
        if (nodes > nodeLimit) return 0;
    }
    return 0;
}
// try to solve pocket given by class list comp[0..k-1]; on success rows are added
static int solvePocket(int *comp, int k, long limit) {
    U = comp; nU = k;
    for (int i = 0; i < k; i++) { uIdx[comp[i]] = i; fillBy[i] = -1; }
    nOpt = 0;
    // options: rows (not selected, not kernel) through U classes whose incidences are all in U or covered
    for (int i = 0; i < k; i++) {
        int c = comp[i];
        for (int j = 0; j < n; j++) {
            int r = rowsOf[(size_t)c * n + j];
            if (inS[r] || isKernelRow[r]) continue;
            // only generate from the smallest-index U incidence to avoid duplicates
            int first = 1, inU = 0, other = -1, bad = 0;
            for (int g = 0; g < n - 1; g++) {
                int x = inc[(size_t)r * (n - 1) + g];
                if (uIdx[x] >= 0) { inU++; if (uIdx[x] < i) first = 0; }
                else if (covered[x]) other = x; else bad = 1;
            }
            if (!first || bad) continue;
            if (inU == n - 2 && other >= 0) addOpt(r, other);
            else if (inU == n - 1) for (int g = 0; g < n - 1; g++) addOpt(r, inc[(size_t)r * (n - 1) + g]);
        }
    }
    // item -> options (CSR)
    for (int i = 0; i < k; i++) itemOptCnt[i] = 0;
    for (int o = 0; o < nOpt; o++) { int r = optR[o]; for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (c != optA[o]) itemOptCnt[uIdx[c]]++; } }
    int tot = 0; for (int i = 0; i < k; i++) { itemOptStart[i] = tot; tot += itemOptCnt[i]; itemOptCnt[i] = 0; }
    itemOpts = realloc(itemOpts, sizeof(int) * (tot + 1));
    for (int o = 0; o < nOpt; o++) { int r = optR[o]; for (int g = 0; g < n - 1; g++) { int c = inc[(size_t)r * (n - 1) + g]; if (c != optA[o]) { int i = uIdx[c]; itemOpts[itemOptStart[i] + itemOptCnt[i]++] = o; } } }
    nPl = 0; nodes = 0; nodeLimit = limit;
    int ok = (k % (n - 2) == 0) && dfs();
    if (ok) {
        // add in dependency order
        int left = nPl, *done = calloc(nPl, sizeof(int));
        while (left > 0) {
            int prog = 0;
            for (int p = 0; p < nPl; p++) if (!done[p] && covered[plA[p]]) { addRow(plR[p]); done[p] = 1; left--; prog = 1; }
            if (!prog) { fprintf(stderr, "dependency error\n"); exit(1); }
        }
        free(done);
    }
    for (int i = 0; i < k; i++) uIdx[comp[i]] = -1;
    return ok;
}

static int regionClosure(int *comp, int k, int *seen, int stamp) {
    for (int i = 0; i < k; i++) seen[comp[i]] = stamp;
    for (int i = 0; i < k; i++) {
        int c = comp[i];
        for (int j = 0; j < n; j++) {
            int r = rowsOf[(size_t)c * n + j];
            if (inS[r] || isKernelRow[r]) continue;
            for (int g = 0; g < n - 1; g++) { int x = inc[(size_t)r * (n - 1) + g]; if (!covered[x] && seen[x] != stamp) { seen[x] = stamp; comp[k++] = x; } }
        }
    }
    return k;
}

// free one leaf row adjacent to class c (owner of a covered incidence of a row through c); returns #classes added
static int freeNear(int c, int *comp, int k) {
    int cand[512], nc = 0;
    for (int j = 0; j < n; j++) {
        int r = rowsOf[(size_t)c * n + j];
        if (isKernelRow[r]) continue;
        for (int g = 0; g < n - 1; g++) {
            int x = inc[(size_t)r * (n - 1) + g];
            if (!covered[x] || owner[x] < 0) continue;
            if (subtree(owner[x], sbuf, 1) == 1 && nc < 512) cand[nc++] = owner[x];
        }
    }
    if (nc == 0) return 0;
    int o = cand[rnd() % nc];
    int added = 0;
    for (int g = 0; g < n - 1; g++) { int x = inc[(size_t)o * (n - 1) + g]; if (x != anchorOf[o]) comp[k + added++] = x; }
    int bb[1] = {o}; removeRows(bb, 1);
    return added;
}

static int localPhase(long maxRounds) {
    uIdx = malloc(sizeof(int) * NC); for (int i = 0; i < NC; i++) uIdx[i] = -1;
    fillBy = malloc(sizeof(int) * NC); itemOptStart = malloc(sizeof(int) * NC); itemOptCnt = malloc(sizeof(int) * NC);
    plR = malloc(sizeof(int) * NC); plA = malloc(sizeof(int) * NC);
    int *comp = malloc(sizeof(int) * NC), *seen = calloc(NC, sizeof(int)), stamp = 0;
    long limit = getenv("NODES") ? atol(getenv("NODES")) : 20000;
    int maxRegion = getenv("MAXREGION") ? atoi(getenv("MAXREGION")) : 600;
    long round = 0;
    while (numS < target && round < maxRounds) {
        // start a region at a random uncovered class
        int s0 = -1;
        for (int t = 0; t < 100000 && s0 < 0; t++) { int x = (int)(rnd() % NC); if (!covered[x]) s0 = x; }
        if (s0 < 0) for (int x = 0; x < NC; x++) if (!covered[x]) { s0 = x; break; }
        int k = 1; comp[0] = s0;
        stamp++; k = regionClosure(comp, k, seen, stamp);
        for (;;) {
            round++;
            if (solvePocket(comp, k, limit)) break;
            if (round >= maxRounds) break;
            // pick an item with the fewest options and free a leaf next to it
            int worst = -1, wc = 1 << 30, ties = 0;
            for (int i = 0; i < k; i++) {
                if (covered[comp[i]]) continue;
                int c2 = itemOptCnt[i];
                if (c2 < wc) { wc = c2; worst = i; ties = 1; } else if (c2 == wc && rnd() % ++ties == 0) worst = i;
            }
            int add = 0;
            if (worst >= 0) add = freeNear(comp[worst], comp, k);
            if (!add) { int i = (int)(rnd() % k); add = freeNear(comp[i], comp, k); }
            if (!add) break;
            k += add;
            stamp++; k = regionClosure(comp, k, seen, stamp);
            if (k > maxRegion) break;   // give up on this region; keep freed state, restart elsewhere
        }
        int unc = 0; for (int c = 0; c < NC; c++) if (!covered[c]) unc++;
        if (getenv("DBG")) fprintf(stderr, "  round %ld: rows=%d/%d uncovered=%d region=%d\n", round, numS, target, unc, k);
    }
    return numS == target;
}

static int search(uint64_t seed, long maxRepairs) {
    rng = seed * 0x9E3779B97F4A7C15ULL + 12345; if (!rng) rng = 1;
    inS = calloc(NR, 1); covered = calloc(NC, 1);
    cnt = calloc(NR, sizeof(int)); anchorOf = malloc(sizeof(int) * NR); owner = malloc(sizeof(int) * NC);
    mark = calloc(NC, sizeof(int)); potDrop = calloc(NC, sizeof(int)); tmpList = malloc(sizeof(int) * NC);
    sbuf = malloc(sizeof(int) * (NR + 1));
    for (int i = 0; i < NR; i++) anchorOf[i] = -1;
    for (int i = 0; i < NC; i++) owner[i] = -1;
    target = (int)((n - 1) * (fact[n - 3] - 1));
    numS = 0;
    for (int j = 0; j <= n - 3; j++) {
        int r = kernelRows[j];
        for (int g = 0; g < n - 1; g++) coverClass(inc[(size_t)r * (n - 1) + g], -2);
    }
    if (getenv("EGAN")) {
        // Egan/Williams cover: rows a|Q with a != n-1 and (n-1) followed by (a+n-2)%(n-1) in Q
        unsigned char *eg = calloc(NR, 1); int ne = 0, nk = 0;
        for (int r = 0; r < NR; r++) {
            int a, b[16]; rowBase(r, &a, b);
            if (a == n - 1) continue;
            int pos = 0; while (b[pos] != n - 1) pos++;
            if (b[(pos + 1) % (n - 1)] == (a + n - 2) % (n - 1)) { eg[r] = 1; ne++; if (isKernelRow[r]) nk++; }
        }
        int changed = 1, passes = 0;
        while (changed) {
            changed = 0; passes++;
            for (int r = 0; r < NR; r++) if (eg[r] && !inS[r] && !isKernelRow[r] && cnt[r] == 1) { addRow(r); changed = 1; }
        }
        int unc = 0; for (int c = 0; c < NC; c++) if (!covered[c]) unc++;
        fprintf(stderr, "egan seed: |E|=%d kernel-in-E=%d attached=%d/%d uncovered=%d passes=%d\n", ne, nk, numS, target, unc, passes);
        free(eg);
        localPhase(maxRepairs);
        fprintf(stderr, "search done: rows=%d/%d\n", numS, target);
        return numS == target;
    }
    long repairs = 0; int best = 0;
    while (numS < target) {
        // pop min-potential frontier class
        int c = -1;
        for (int p = 0; p <= n && c < 0; p++) {
            while (bqn[p] > 0) {
                int x = bq[p][--bqn[p]];
                if (covered[x]) continue;
                int pp = potOf(x);
                if (pp != p) { push(x, pp); continue; }
                if (pp == 0) { c = x; break; }       // dead class
                if (availOf(x) == 0) continue;
                c = x; break;
            }
        }
        if (c < 0) {
            // no frontier: pick any uncovered class next to the covered region
            int found = -1;
            for (int t = 0; t < 1000000 && found < 0; t++) {
                int x = (int)(rnd() % NC);
                if (!covered[x]) found = x;
            }
            if (found < 0) for (int x = 0; x < NC; x++) if (!covered[x]) { found = x; break; }
            if (found < 0) break;
            repairs++; repair(found, 2); continue;
        }
        int pc = potOf(c);
        if (pc == 0 || availOf(c) == 0) {
            repairs++;
            if (repairs > maxRepairs) break;
            repair(c, (int)(rnd() % 3));
            if (repairs % 2000 == 0) fprintf(stderr, "  repairs=%ld rows=%d/%d best=%d\n", repairs, numS, target, best);
            continue;
        }
        // choose best available row through c
        int bestR = -1, bd = 1 << 30, bs = 1 << 30, ties = 0;
        for (int k = 0; k < n; k++) {
            int r = rowsOf[(size_t)c * n + k];
            if (isKernelRow[r] || inS[r] || cnt[r] != 1) continue;
            int d, s; scoreRow(r, &d, &s);
            if (d < bd || (d == bd && s < bs)) { bd = d; bs = s; bestR = r; ties = 1; }
            else if (d == bd && s == bs) { ties++; if (rnd() % ties == 0) bestR = r; }
        }
        addRow(bestR);
        if (numS > best) best = numS;
    }
    fprintf(stderr, "search done: rows=%d/%d repairs=%ld\n", numS, target, repairs);
    return numS == target;
}

static void writeCert(const char *fn) {
    FILE *f = fopen(fn, "w");
    fprintf(f, "%d %d\n", n, numS);
    for (int r = 0; r < NR; r++) if (inS[r]) fprintf(f, "%d %d\n", r, anchorOf[r]);
    fclose(f);
}

/* ------------------------------------------------------------------ */
/* word builder                                                         */
static unsigned char *sel;   // selected rows (kernel + certificate)

static int build(const char *certFn, const char *outFn) {
    FILE *f = fopen(certFn, "r");
    if (!f) { perror(certFn); return 1; }
    int nn, R; if (fscanf(f, "%d %d", &nn, &R) != 2 || nn != n) { fprintf(stderr, "bad cert\n"); return 1; }
    sel = calloc(NR, 1);
    for (int i = 0; i < R; i++) { int r, a; if (fscanf(f, "%d %d", &r, &a) != 2) return 1; sel[r] = 1; }
    fclose(f);
    for (int j = 0; j <= n - 3; j++) sel[kernelRows[j]] = 1;
    // special doors x_j = (n-1)(n-2) R_j, R_j = (j+1..n-3, 0..j)
    int64_t xr[16];
    int x[16][16];
    for (int j = 0; j <= n - 3; j++) {
        int k = 0; x[j][k++] = kA; x[j][k++] = kB;
        for (int i = 1; i <= n - 2; i++) x[j][k++] = kR[(j + i) % (n - 2)];
        xr[j] = lehmer(x[j], n);
    }
    int64_t total = fact[n];
    size_t cap = (size_t)total * 2 + 64, len = 0;
    unsigned char *word = malloc(cap);
    int cur[16], t[16];
    // start at rho2(x_0)
    for (int i = 0; i < n - 2; i++) cur[i] = x[0][i + 2];
    cur[n - 2] = x[0][1]; cur[n - 1] = x[0][0];
    for (int i = 0; i < n; i++) word[len++] = (unsigned char)cur[i];
    int64_t visited = 1; int blk = 0;
    for (;;) {
        int64_t rk = lehmer(cur, n);
        if (rk == xr[blk]) {
            if (blk == n - 3) break;
            // weight-3 seam: a b c u -> u c b a
            for (int i = 0; i < n - 3; i++) t[i] = cur[i + 3];
            t[n - 3] = cur[2]; t[n - 2] = cur[1]; t[n - 1] = cur[0];
            word[len++] = (unsigned char)cur[2]; word[len++] = (unsigned char)cur[1]; word[len++] = (unsigned char)cur[0];
            memcpy(cur, t, sizeof(int) * n); blk++; visited++;
            continue;
        }
        int r = rowId(cur[0], cur + 1);
        if (sel[r]) {
            for (int i = 0; i < n - 2; i++) t[i] = cur[i + 2];
            t[n - 2] = cur[1]; t[n - 1] = cur[0];
            word[len++] = (unsigned char)cur[1]; word[len++] = (unsigned char)cur[0];
        } else {
            for (int i = 0; i < n - 1; i++) t[i] = cur[i + 1];
            t[n - 1] = cur[0];
            word[len++] = (unsigned char)cur[0];
        }
        memcpy(cur, t, sizeof(int) * n); visited++;
        if (visited > total + 5) { fprintf(stderr, "walk too long (not a single path)\n"); break; }
    }
    fprintf(stderr, "build: visited=%lld (n!=%lld) length=%zu\n", (long long)visited, (long long)total, len);
    FILE *o = fopen(outFn, "w");
    for (size_t i = 0; i < len; i++) fputc('0' + word[i] + 1 > '9' ? 'A' + word[i] - 9 : '0' + word[i] + 1, o);
    fputc('\n', o);
    fclose(o);
    return visited == total ? 0 : 2;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: sp search N SEED MAXREPAIRS OUT | sp build N CERT OUT\n"); return 1; }
    setup(atoi(argv[2]));
    if (!strcmp(argv[1], "search")) {
        int ok = search((uint64_t)atoll(argv[3]), atol(argv[4]));
        if (ok) { writeCert(argv[5]); return 0; }
        return 3;
    }
    if (!strcmp(argv[1], "build")) return build(argv[3], argv[4]);
    return 1;
}
