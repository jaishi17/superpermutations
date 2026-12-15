// jsa.cpp - simulated annealing over cut sets and piece orders of the closed trails of a base word
// (Pantone construction, n = 9, h = 6).  A trail may be written in several pieces (segments).
//
//   length = sum(piece lengths) - sum(overlaps of consecutive pieces),
//   piece from cut i to cut j of trail t: (q_j - q_i mod R) + 9 - g_i letters (whole trail: R + 9 - g_i),
//   cut (q, g): q = last permutation window before the cut, q + g = first after it (g = 2 or 3);
//   S(cut) = first 6 letters of a piece starting there, E(cut) = last 6 letters of a piece ending there.
//
// build: clang++ -O3 -std=c++17 -o jsa jsa.cpp
// usage: jsa BASE TSV OUTPLAN [--plan-in PLAN] [--time SEC] [--seed S] [--T0 T] [--T1 T] [--maxpieces M]
//            [--restart SEC] [--w a,b,c,d,e,f]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <string>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <sstream>
#include <random>
#include <chrono>
#include <algorithm>
#include <numeric>
#include <climits>
using namespace std;

static const int n = 9, h = 6;
struct Cut { int q, g, start; uint8_t S[6], E[6]; };
struct Trail { string c; int R; int cl = -1; vector<Cut> cuts; vector<unordered_map<uint32_t, vector<int>>> sp, ep; };
struct Piece { int t, ci, cj; };

static vector<Trail> T;
static long long baseLen = 0;
static mt19937_64 rng;
static inline double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }
static inline int irand(int m) { return (int)(rng() % (uint64_t)m); }

static inline int ov(const uint8_t* E, const uint8_t* S) {
    for (int k = 6; k >= 1; k--) {
        bool ok = true;
        for (int i = 0; i < k; i++) if (E[6 - k + i] != S[i]) { ok = false; break; }
        if (ok) return k;
    }
    return 0;
}
static inline uint32_t code(const uint8_t* w, int k) { uint32_t x = k; for (int i = 0; i < k; i++) x = x * 9 + w[i]; return x; }

static void addTrail(const string& cyc, int cl);
static void loadTrails(const char* base, const char* tsv) {
    if (string(tsv) == "-") {   // trails file: cluster version kind cyclicword
        ifstream ft(base); int cl, ver; string kind, cyc;
        while (ft >> cl >> ver >> kind >> cyc) addTrail(cyc, cl);
        return;
    }
    ifstream fb(base); string B; getline(fb, B); baseLen = B.size();
    ifstream ft(tsv); string kind; long long nsl, R, off; int cl = 0;
    while (ft >> kind >> nsl >> R >> off) addTrail(B.substr(off, R), cl++);
}
static void addTrail(const string& cyc, int cl) {
    {
        long long R = cyc.size();
        Trail tr; tr.c = cyc; tr.R = (int)R; tr.cl = cl;
        string cc = tr.c + tr.c.substr(0, 20);
        vector<int> P;
        for (int p = 0; p < R; p++) {
            int seen = 0; bool ok = true;
            for (int k = 0; k < n; k++) { int b = 1 << (cc[p + k] - '0'); if (seen & b) { ok = false; break; } seen |= b; }
            if (ok) P.push_back(p);
        }
        for (size_t i = 0; i < P.size(); i++) {
            int q = P[i], q2 = P[(i + 1) % P.size()];
            int g = ((q2 - q) % R + R) % R;
            if (g != 2 && g != 3) continue;
            Cut cu; cu.q = q; cu.g = g; cu.start = (q + g) % R;
            for (int k = 0; k < 6; k++) { cu.S[k] = cc[(q + g) % R + k] - '0'; cu.E[k] = cc[(q + 3) % R + k] - '0'; }
            // (q+3)%R + 5 < R + 20 always
            tr.cuts.push_back(cu);
        }
        tr.sp.resize(7); tr.ep.resize(7);
        for (int i = 0; i < (int)tr.cuts.size(); i++)
            for (int k = 3; k <= 6; k++) {
                tr.sp[k][code(tr.cuts[i].S, k)].push_back(i);
                tr.ep[k][code(tr.cuts[i].E + 6 - k, k)].push_back(i);
            }
        T.push_back(tr);
    }
}

// ---------------------------------------------------------------- state
struct State {
    vector<Piece> pc;           // pieces in sequence order
    long long len() const {
        long long L = 0;
        for (size_t i = 0; i < pc.size(); i++) {
            L += plen(pc[i]);
            if (i) L -= ov(T[pc[i - 1].t].cuts[pc[i - 1].cj].E, T[pc[i].t].cuts[pc[i].ci].S);
        }
        return L;
    }
    static long long plen(const Piece& p) {
        const Trail& tr = T[p.t];
        const Cut& a = tr.cuts[p.ci]; const Cut& b = tr.cuts[p.cj];
        if (p.ci == p.cj) return tr.R + 9 - a.g;
        int d = ((b.q - a.q) % tr.R + tr.R) % tr.R;
        return d + 9 - a.g;
    }
};
static inline const uint8_t* Ew(const Piece& p) { return T[p.t].cuts[p.cj].E; }
static inline const uint8_t* Sw(const Piece& p) { return T[p.t].cuts[p.ci].S; }
static inline int J(const Piece& a, const Piece& b) { return ov(Ew(a), Sw(b)); }  // overlap (larger = better)

// candidate cut of trail t whose S matches the end of E (overlap >= 3), or random
static int candS(int t, const uint8_t* E) {
    const Trail& tr = T[t];
    int k = 6 - irand(4);  // 6,5,4,3
    for (; k >= 3; k--) {
        auto it = tr.sp[k].find(code(E + 6 - k, k));
        if (it != tr.sp[k].end() && !it->second.empty()) return it->second[irand(it->second.size())];
    }
    return irand(tr.cuts.size());
}
static int candE(int t, const uint8_t* S) {
    const Trail& tr = T[t];
    int k = 6 - irand(4);
    for (; k >= 3; k--) {
        auto it = tr.ep[k].find(code(S, k));
        if (it != tr.ep[k].end() && !it->second.empty()) return it->second[irand(it->second.size())];
    }
    return irand(tr.cuts.size());
}
// is cut c strictly inside the cyclic open interval (a, b) of trail t (by q order)? a == b: anything but a
static inline bool inside(int t, int a, int b, int c) {
    const Trail& tr = T[t]; int R = tr.R;
    if (c == a || c == b) return false;
    if (a == b) return true;
    int da = ((tr.cuts[c].q - tr.cuts[a].q) % R + R) % R, db = ((tr.cuts[b].q - tr.cuts[a].q) % R + R) % R;
    return da > 0 && da < db;
}

static void writePlan(const State& s, const char* path) {
    FILE* f = fopen(path, "w");
    fprintf(f, "TRAILSEARCH-PLAN 9 %lld %d\n", baseLen, (int)s.pc.size());
    for (auto& p : s.pc) {
        const Cut& a = T[p.t].cuts[p.ci];
        if (p.ci == p.cj) fprintf(f, "O %d %d %d 0\n", p.t, a.start, a.g);
        else fprintf(f, "S %d %d %lld\n", p.t, a.start, State::plen(p));
    }
    fclose(f);
}

static bool readPlan(const char* path, State& s) {
    ifstream f(path); string line; getline(f, line);
    while (getline(f, line)) {
        istringstream is(line); string typ; is >> typ;
        if (typ == "O") {
            int t, st, g, g1; is >> t >> st >> g >> g1;
            int ci = -1;
            for (int i = 0; i < (int)T[t].cuts.size(); i++) if (T[t].cuts[i].start == st && T[t].cuts[i].g == g) ci = i;
            if (ci < 0) { fprintf(stderr, "plan: O %d %d %d: no such cut\n", t, st, g); return false; }
            s.pc.push_back({t, ci, ci});
        } else if (typ == "S") {
            int t, st; long long ln; is >> t >> st >> ln;
            int R = T[t].R, ci = -1, cj = -1;
            for (int i = 0; i < (int)T[t].cuts.size(); i++) if (T[t].cuts[i].start == st) ci = i;
            int endq = (int)(((st + ln - 9) % R + R) % R);   // last window starts at st+ln-9
            for (int i = 0; i < (int)T[t].cuts.size(); i++) if (T[t].cuts[i].q == endq) cj = i;
            if (ci < 0 || cj < 0) { fprintf(stderr, "plan: S %d %d %lld: cuts not found (%d %d)\n", t, st, ln, ci, cj); return false; }
            s.pc.push_back({t, ci, cj});
        } else if (typ == "P") {
            // piece k of the base word as it is: trail k written from offset 0 (a vertex), i.e. a gap-3 cut there
            int t; is >> t;
            int ci = -1;
            for (int i = 0; i < (int)T[t].cuts.size(); i++) if (T[t].cuts[i].start == 0 && T[t].cuts[i].g == 3) ci = i;
            if (ci < 0) { fprintf(stderr, "plan: P %d: no gap-3 cut at offset 0\n", t); return false; }
            s.pc.push_back({t, ci, ci});
        } else if (!typ.empty()) { fprintf(stderr, "plan: unsupported event %s\n", typ.c_str()); return false; }
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 4) { fprintf(stderr, "usage: jsa BASE TSV OUTPLAN [--plan-in P] [--time S] [--seed S] [--T0 t] [--T1 t] [--maxpieces M]\n"); return 1; }
    const char* planin = nullptr; const char* finalout = nullptr; long long maxit = -1; double tlim = 60, T0 = 0.6, T1 = 0.05, restart = 0; long long seed = 1; int maxpieces = 60;
    double w[10] = {3, 3, 2, 1.5, 1.5, 1, 1, 2, 0.2, 0.5};
    for (int a = 4; a < argc; a++) {
        string o = argv[a];
        if (o == "--plan-in") planin = argv[++a];
        else if (o == "--final") finalout = argv[++a];
        else if (o == "--iters") maxit = atoll(argv[++a]);
        else if (o == "--time") tlim = atof(argv[++a]);
        else if (o == "--seed") seed = atoll(argv[++a]);
        else if (o == "--T0") T0 = atof(argv[++a]);
        else if (o == "--T1") T1 = atof(argv[++a]);
        else if (o == "--restart") restart = atof(argv[++a]);
        else if (o == "--maxpieces") maxpieces = atoi(argv[++a]);
        else if (o == "--w") { sscanf(argv[++a], "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &w[0], &w[1], &w[2], &w[3], &w[4], &w[5], &w[6], &w[7], &w[8], &w[9]); }
    }
    rng.seed(seed);
    loadTrails(argv[1], argv[2]);
    int ncl = 0; for (auto& tr : T) ncl = max(ncl, tr.cl + 1);
    vector<vector<int>> versions(ncl);
    for (int t = 0; t < (int)T.size(); t++) versions[T[t].cl].push_back(t);
    long long sumR = 0; size_t ncut = 0;
    for (auto& tr : T) { sumR += tr.R; ncut += tr.cuts.size(); }
    fprintf(stderr, "trails %zu, sum R %lld, cuts %zu\n", T.size(), sumR, ncut);
    State cur;
    if (planin) { if (!readPlan(planin, cur)) return 2; }
    else {
        vector<int> ord; for (int c = 0; c < ncl; c++) ord.push_back(versions[c][irand(versions[c].size())]); shuffle(ord.begin(), ord.end(), rng);
        for (int t : ord) { int c = irand(T[t].cuts.size()); cur.pc.push_back({t, c, c}); }
    }
    long long L = cur.len();
    fprintf(stderr, "start length %lld (%zu pieces)\n", L, cur.pc.size());
    State best = cur; long long bestL = L;
    double wsum = 0; for (double x : w) wsum += x;
    auto t0 = chrono::steady_clock::now();
    long long it = 0, acc = 0;
    double lastRestart = 0;
    auto accept = [&](long long d, double temp) { return d <= 0 || urand() < exp(-d / temp); };
    double temp = T0;
    while (true) {
        if ((it & 1023) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el > tlim) break;
            if (restart > 0 && el - lastRestart > restart) { cur = best; L = bestL; lastRestart = el; }
            double frac = restart > 0 ? fmod(el, restart) / restart : el / tlim;
            temp = T0 * pow(T1 / T0, frac);
        }
        it++;
        if (maxit > 0 && it > maxit) break;
        int N = cur.pc.size();
        double r = urand() * wsum; int mv = 0;
        while (mv < 9 && r >= w[mv]) { r -= w[mv]; mv++; }
        auto& P = cur.pc;
        auto jn = [&](int i, int j) -> int { return (i < 0 || j >= N || i >= N || j < 0) ? 0 : J(P[i], P[j]); };
        if (mv == 0) {
            // block relocate: P[a..b] moved before position x (x not in [a, b+1])
            int a = irand(N), m = 1 + irand(min(4, N));
            int b = a + m - 1; if (b >= N) continue;
            int x = irand(N + 1); if (x >= a && x <= b + 1) continue;
            // removed overlaps: (a-1,a), (b,b+1), (x-1,x); added: (a-1,b+1), (x-1,a), (b,x)
            long long d = 0;
            int o1 = (a > 0) ? J(P[a - 1], P[a]) : 0, o2 = (b + 1 < N) ? J(P[b], P[b + 1]) : 0;
            int o3 = (x > 0 && x < N) ? J(P[x - 1], P[x]) : 0;
            int n1 = (a > 0 && b + 1 < N) ? J(P[a - 1], P[b + 1]) : 0;
            int n2 = (x > 0) ? J(P[x - 1], P[a]) : 0, n3 = (x < N) ? J(P[b], P[x]) : 0;
            d = (o1 + o2 + o3) - (n1 + n2 + n3);
            if (accept(d, temp)) {
                vector<Piece> blk(P.begin() + a, P.begin() + b + 1);
                vector<Piece> rest; rest.reserve(N);
                for (int i = 0; i < N; i++) if (i < a || i > b) rest.push_back(P[i]);
                int x2 = x > b ? x - m : x;
                rest.insert(rest.begin() + x2, blk.begin(), blk.end());
                P.swap(rest); L += d; acc++;
            }
        } else if (mv == 1) {
            // re-cut a whole-trail piece
            int i = irand(N); Piece& p = P[i]; if (p.ci != p.cj) continue;
            int c;
            double u = urand();
            if (u < 0.45 && i > 0) c = candS(p.t, Ew(P[i - 1]));
            else if (u < 0.9 && i + 1 < N) c = candE(p.t, Sw(P[i + 1]));
            else c = irand(T[p.t].cuts.size());
            if (c == p.ci) continue;
            Piece np = {p.t, c, c};
            long long d = State::plen(np) - State::plen(p);
            if (i > 0) d += J(P[i - 1], p) - J(P[i - 1], np);
            if (i + 1 < N) d += J(p, P[i + 1]) - J(np, P[i + 1]);
            if (accept(d, temp)) { p = np; L += d; acc++; }
        } else if (mv == 2) {
            // move a shared cut of a split trail: pieces A=(x, c) and B=(c, y) of the same trail
            int i = irand(N); Piece& A = P[i]; if (A.ci == A.cj) continue;
            int jB = -1;
            for (int k = 0; k < N; k++) if (k != i && P[k].t == A.t && P[k].ci == A.cj) { jB = k; break; }
            if (jB < 0) continue;
            Piece& B = P[jB];
            int c; double u = urand();
            if (u < 0.45 && jB > 0 && jB - 1 != i) c = candS(A.t, Ew(P[jB - 1]));
            else if (u < 0.9 && i + 1 < N && i + 1 != jB) c = candE(A.t, Sw(P[i + 1]));
            else c = irand(T[A.t].cuts.size());
            // c must lie strictly between A.ci and B.cj (A.ci may equal B.cj when the trail has 2 cuts)
            if (!inside(A.t, A.ci, B.cj, c)) continue;
            Piece nA = {A.t, A.ci, c}, nB = {A.t, c, B.cj};
            // compute delta by full local recomputation of affected joins
            auto local = [&](int idx) { long long s = 0; if (idx > 0) s += J(P[idx - 1], P[idx]); if (idx + 1 < N) s += J(P[idx], P[idx + 1]); return s; };
            long long before = State::plen(A) + State::plen(B) - local(i) - local(jB) + ((abs(i - jB) == 1) ? J(P[min(i, jB)], P[max(i, jB)]) : 0);
            Piece sA = A, sB = B; A = nA; B = nB;
            long long after = State::plen(A) + State::plen(B) - local(i) - local(jB) + ((abs(i - jB) == 1) ? J(P[min(i, jB)], P[max(i, jB)]) : 0);
            long long d = after - before;
            if (accept(d, temp)) { L += d; acc++; } else { A = sA; B = sB; }
        } else if (mv == 3) {
            // split: piece p=(ci,cj) -> p1=(ci,c) stays, p2=(c,cj) inserted before position x
            if (N >= maxpieces) continue;
            int i = irand(N); Piece p = P[i];
            int x = irand(N + 1); if (x == i || x == i + 1) continue;
            int c; double u = urand();
            if (u < 0.6 && x > 0) c = candS(p.t, Ew(P[x - 1]));
            else if (u < 0.9 && i + 1 < N) c = candE(p.t, Sw(P[i + 1]));
            else c = irand(T[p.t].cuts.size());
            if (!inside(p.t, p.ci, p.cj, c)) continue;
            Piece p1 = {p.t, p.ci, c}, p2 = {p.t, c, p.cj};
            // new sequence evaluated locally: replace P[i] by p1, insert p2 before x
            long long d = State::plen(p1) + State::plen(p2) - State::plen(p);
            if (i + 1 < N) d += J(p, P[i + 1]) - (x == i + 1 ? 0 : J(p1, P[i + 1]));
            // junction (x-1, x) broken, (x-1,p2) and (p2,x) added; careful when x-1 == i (p1 precedes p2)
            const Piece* prevx = (x > 0) ? (x - 1 == i ? &p1 : &P[x - 1]) : nullptr;
            const Piece* nextx = (x < N) ? &P[x] : nullptr;
            if (prevx && nextx) d += J(x - 1 == i ? p : *prevx, *nextx);
            if (prevx) d -= J(*prevx, p2);
            if (nextx) d -= J(p2, *nextx);
            if (accept(d, temp)) {
                P[i] = p1; P.insert(P.begin() + x, p2); L += d; acc++;
                long long chk = cur.len(); if (chk != L) { fprintf(stderr, "split delta mismatch %lld vs %lld\n", L, chk); L = chk; }
            }
        } else if (mv == 4) {
            // merge: A=(x,c) and B=(c,y) -> M=(x,y) at A's place (B removed) or at B's place
            int i = irand(N); Piece A = P[i]; if (A.ci == A.cj) continue;
            int jB = -1;
            for (int k = 0; k < N; k++) if (k != i && P[k].t == A.t && P[k].ci == A.cj) { jB = k; break; }
            if (jB < 0) continue;
            Piece B = P[jB]; Piece M = {A.t, A.ci, B.cj};
            bool atA = urand() < 0.5;
            vector<Piece> np; np.reserve(N);
            for (int k = 0; k < N; k++) {
                if (k == i) { if (atA) np.push_back(M); }
                else if (k == jB) { if (!atA) np.push_back(M); }
                else np.push_back(P[k]);
            }
            State tmp; tmp.pc.swap(np);
            long long L2 = tmp.len(); long long d = L2 - L;
            if (accept(d, temp)) { cur.pc.swap(tmp.pc); L = L2; acc++; }
        } else if (mv == 5) {
            // swap two pieces
            int a = irand(N), b = irand(N); if (a == b) continue;
            swap(P[a], P[b]); long long L2 = cur.len(); long long d = L2 - L;
            if (accept(d, temp)) { L = L2; acc++; } else swap(P[a], P[b]);
        } else if (mv == 7) {
            // hang a block P[a..b] into piece i at a new cut c: ... p1 [block] p2 ...
            if (N + 1 > maxpieces) continue;
            int a = irand(N), m = 1 + irand(min(6, N - 1)); int b = a + m - 1; if (b >= N) continue;
            int i = irand(N); if (i >= a && i <= b) continue;
            Piece p = P[i];
            int c; double u = urand();
            if (u < 0.45) c = candS(p.t, Ew(P[b]));
            else if (u < 0.9) c = candE(p.t, Sw(P[a]));
            else c = irand(T[p.t].cuts.size());
            if (!inside(p.t, p.ci, p.cj, c)) continue;
            Piece p1 = {p.t, p.ci, c}, p2 = {p.t, c, p.cj};
            vector<Piece> np; np.reserve(N + 1);
            for (int k = 0; k < N; k++) {
                if (k >= a && k <= b) continue;
                if (k == i) { np.push_back(p1); for (int q = a; q <= b; q++) np.push_back(P[q]); np.push_back(p2); }
                else np.push_back(P[k]);
            }
            State tmp; tmp.pc.swap(np);
            long long L2 = tmp.len(); long long d = L2 - L;
            if (accept(d, temp)) { cur.pc.swap(tmp.pc); L = L2; acc++; }
        } else if (mv == 9) {
            // switch the version of a whole-trail piece (small trail images), best cut of the new version
            int i = irand(N); Piece& p = P[i]; if (p.ci != p.cj) continue;
            auto& vs = versions[T[p.t].cl]; if (vs.size() < 2) continue;
            int nt = vs[irand(vs.size())]; if (nt == p.t) continue;
            long long base0 = State::plen(p) - (i > 0 ? J(P[i - 1], p) : 0) - (i + 1 < N ? J(p, P[i + 1]) : 0);
            long long bestd = LLONG_MAX; int bc = -1; int ties = 0;
            for (int c = 0; c < (int)T[nt].cuts.size(); c++) {
                Piece np = {nt, c, c};
                long long v = State::plen(np) - (i > 0 ? J(P[i - 1], np) : 0) - (i + 1 < N ? J(np, P[i + 1]) : 0);
                long long d = v - base0;
                if (d < bestd) { bestd = d; bc = c; ties = 1; }
                else if (d == bestd && irand(++ties) == 0) bc = c;
            }
            if (bc >= 0 && accept(bestd, temp)) { p = {nt, bc, bc}; L += bestd; acc++; }
        } else if (mv == 8) {
            // exhaustive best re-cut of a whole-trail piece
            int i = irand(N); Piece& p = P[i]; if (p.ci != p.cj) continue;
            long long bestd = 0; int bc = -1;
            long long base0 = State::plen(p) - (i > 0 ? J(P[i - 1], p) : 0) - (i + 1 < N ? J(p, P[i + 1]) : 0);
            for (int c = 0; c < (int)T[p.t].cuts.size(); c++) {
                if (c == p.ci) continue;
                Piece np = {p.t, c, c};
                long long v = State::plen(np) - (i > 0 ? J(P[i - 1], np) : 0) - (i + 1 < N ? J(np, P[i + 1]) : 0);
                long long d = v - base0;
                if (d < bestd || (d == bestd && bc >= 0 && urand() < 0.3) || (d == 0 && bc < 0 && urand() < 0.05)) { bestd = d; bc = c; }
            }
            if (bc >= 0) { p = {p.t, bc, bc}; L += bestd; acc++; }
        } else {
            // re-cut both ends of a piece of a split trail via its neighbours: move cut ci of piece p
            // (shared with the piece ending at ci) - handled by mv 2 from the other side
            int i = irand(N); Piece& B = P[i]; if (B.ci == B.cj) continue;
            int iA = -1;
            for (int k = 0; k < N; k++) if (k != i && P[k].t == B.t && P[k].cj == B.ci) { iA = k; break; }
            if (iA < 0) continue;
            Piece& A = P[iA];
            int c; double u = urand();
            if (u < 0.5 && i > 0 && i - 1 != iA) c = candS(B.t, Ew(P[i - 1]));
            else if (u < 0.9 && iA + 1 < N && iA + 1 != i) c = candE(B.t, Sw(P[iA + 1]));
            else c = irand(T[B.t].cuts.size());
            if (!inside(B.t, A.ci, B.cj, c)) continue;
            Piece sA = A, sB = B;
            A = {A.t, A.ci, c}; B = {B.t, c, B.cj};
            long long L2 = cur.len(); long long d = L2 - L;
            if (accept(d, temp)) { L = L2; acc++; } else { A = sA; B = sB; }
        }
        if (L < bestL) {
            long long chk = cur.len();
            if (chk != L) { fprintf(stderr, "delta mismatch at it %lld mv %d: %lld vs %lld\n", it, mv, L, chk); L = chk; }
            if (L < bestL) {
                bestL = L; best = cur;
                double el2 = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                fprintf(stderr, "t=%.1fs it=%lld best %lld (%zu pieces) T=%.3f\n", el2, it, bestL, best.pc.size(), temp);
                writePlan(best, argv[3]);
            }
        }
    }
    fprintf(stderr, "done: %lld iterations, %lld accepted, best %lld (%zu pieces)\n", it, acc, bestL, best.pc.size());
    writePlan(best, argv[3]);
    if (finalout) { writePlan(cur, finalout); fprintf(stderr, "final state %lld written\n", cur.len()); }
    printf("%lld\n", bestL);
    return 0;
}
