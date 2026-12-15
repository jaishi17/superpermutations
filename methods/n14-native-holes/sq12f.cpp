// sq12f SEL LIFT9 NAT9 MAP BLOCK MODE [J DP OUTSEL|-]   (n14design, ORIGINAL; conventions of mod12 / sq12)
// FAST square + flip search for level-9 natives on a recovered K = 12 selection (n = 14).
//   SEL, LIFT9, NAT9, MAP, BLOCK as in mod12.  MODE = scan | greedy.  J = price per walk (4.27), DP = price per new
//   rowless loop of a block (302/188 = 1.606, dchains chain price of bt_g2_ch).
// Exact walk / trail bookkeeping by ARC CONTRACTION: every walk keeps its loop order (position) and prefix products of
// the port permutations (port rule of gcore / mod12); a change rewrites a set C of K = 12 loops; the old walks through C
// fall apart into arcs between consecutive C positions, every new row of C leads either into C or to the first loop of
// an arc, and the new walks are the cycles of this contracted graph (product of ports = arc products + rows of C).
// Errors counted: successor without a row or with another state, arc entered not exactly once, C row entered not once.
// Units = connected changes of NAT9 vs LIFT9 (as sq12).  For every unit with natives (in order): the unit alone and the
// unit + every zero-cost K = 9 square flip of the current K = 9 selection (the 4-row flip of natlns2._scan, any walks)
// are priced  dQ + dtrails + J dwalks + DP dD ; scan prints the best 3, greedy applies the best if its price < 0 and it
// has no error (K = 12 walks rebuilt for the touched loops, K = 9 state updated).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <set>
#include <unordered_map>
#include <algorithm>
#include <functional>
using namespace std;
static uint64_t FACT[17];
static const int K = 12;
static int hexv(int ch) { if (ch >= '0' && ch <= '9') return ch - '0'; if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10; return -1; }
static inline uint32_t lrank(const int* y) {
  int i = 0; while (y[i] != 0) i++;
  uint32_t used = 0; uint64_t r = 0;
  for (int j = 1; j < K; j++) { int c = y[(i + j) % K]; int smaller = (c - 1) - __builtin_popcount(used & ((1u << c) - 2)); r += (uint64_t)smaller * FACT[K - 1 - j]; used |= 1u << c; }
  return (uint32_t)r;
}
static inline uint64_t enc(const int* y) { uint64_t c = 0; for (int i = 0; i < K; i++) c |= (uint64_t)y[i] << (4 * i); return c; }
static inline void dec(uint64_t c, int* y) { for (int i = 0; i < K; i++) y[i] = (c >> (4 * i)) & 15; }
static void gstep(const int* x, int v, int* y) {
  int k = 0;
  if (v == K) { for (int i = 1; i <= K - 2; i++) y[k++] = x[i]; y[k++] = x[0]; y[k++] = x[K - 1]; }
  else { for (int i = v + 1; i < K; i++) y[k++] = x[i]; for (int i = 0; i <= v - 2; i++) y[k++] = x[i]; y[k++] = x[v]; y[k++] = x[v - 1]; }
}
// permutations of 0..10 packed 4 bits each; compose(a, b) = a o b (b first)
typedef uint64_t P11;
static P11 PID, PPORT[13];
static inline int pg(P11 p, int j) { return (p >> (4 * j)) & 15; }
static inline P11 pcomp(P11 a, P11 b) { P11 c = 0; for (int j = 0; j < 11; j++) c |= (P11)pg(a, pg(b, j)) << (4 * j); return c; }
static inline P11 pinv(P11 a) { P11 c = 0; for (int j = 0; j < 11; j++) c |= (P11)j << (4 * pg(a, j)); return c; }
static inline int pcyc(P11 p) { bool vis[11] = {false}; int c = 0; for (int i = 0; i < 11; i++) if (!vis[i]) { c++; int j = i; while (!vis[j]) { vis[j] = true; j = pg(p, j); } } return c; }
static void mkport() {
  PID = 0; for (int j = 0; j < 11; j++) PID |= (P11)j << (4 * j);
  for (int v = 1; v <= K; v++) { P11 p = 0; for (int j = 0; j < K - 1; j++) { int t = v == K ? (j - 1 + (K - 1)) % (K - 1) : (j < v ? j + K - v - 1 : (j == v ? K - v - 2 : j - v - 1)); p |= (P11)t << (4 * j); } PPORT[v] = p; }
}
static vector<uint64_t> RS; static vector<int8_t> RV;
static vector<uint32_t> WID, POS; static vector<P11> PRE;
static const uint32_t NONE = 0xffffffffu;
struct WInfo { uint32_t start, len; P11 total; int trails; bool alive; };
static vector<WInfo> WS;
static long long NWALK = 0, NTRAIL = 0;
// trace the walk through r0 with the current rows, assigning id / positions / prefixes; returns false on error
static bool buildwalk(uint32_t r0, uint32_t id, uint32_t* lenout, P11* totout) {
  P11 p = PID; uint32_t r = r0, pos = 0; int x[12], y[12];
  while (true) {
    WID[r] = id; POS[r] = pos++; int v = RV[r]; p = pcomp(PPORT[v], p); PRE[r] = p;
    dec(RS[r], x); gstep(x, v, y); uint32_t r2 = lrank(y);
    if (RV[r2] <= 0 || RS[r2] != enc(y)) return false;
    if (r2 == r0) break;
    if (WID[r2] == id) return false;
    r = r2;
  }
  *lenout = pos; *totout = p; return true;
}
// ---------------- K = 9 state ----------------
static int MP[12], ORD[3];
struct Row9 { int x[9]; int v; };
static uint32_t FACT9[10];
static inline uint32_t rank9(const int* x) {   // canonical cyclic order of 9 letters 0..8 -> 0..40319
  int i = 0; while (x[i] != 0) i++; uint32_t used = 0, r = 0;
  for (int j = 1; j < 9; j++) { int c = x[(i + j) % 9]; int smaller = (c - 1) - __builtin_popcount(used & ((1u << c) - 2)); r += smaller * FACT9[8 - j]; used |= 1u << c; }
  return r;
}
static void gstep9(const int* x, int v, int* y) {
  const int k9 = 9; int k = 0;
  if (v == k9) { for (int i = 1; i <= k9 - 2; i++) y[k++] = x[i]; y[k++] = x[0]; y[k++] = x[k9 - 1]; }
  else { for (int i = v + 1; i < k9; i++) y[k++] = x[i]; for (int i = 0; i <= v - 2; i++) y[k++] = x[i]; y[k++] = x[v]; y[k++] = x[v - 1]; }
}
static vector<Row9> read9(const char* path) {
  vector<Row9> out(40320); vector<char> have(40320, 0); FILE* f = fopen(path, "r"); if (!f) { perror(path); exit(2); }
  char buf[256];
  while (fgets(buf, sizeof buf, f)) {
    if (buf[0] == '#' || buf[0] == '\n') continue;
    char a[64], t[16]; if (sscanf(buf, "%63s %15s", a, t) != 2) continue;
    Row9 r; for (int i = 0; i < 9; i++) r.x[i] = hexv(a[i]);
    r.v = t[0] == 'F' ? 9 : t[0] == 'S' ? 7 : t[0] == 'D' ? 0 : atoi(t);
    uint32_t k = rank9(r.x); out[k] = r; have[k] = 1;
  }
  fclose(f);
  for (int k = 0; k < 40320; k++) if (!have[k]) { fprintf(stderr, "%s: K = 9 loop %d missing\n", path, k); exit(3); }
  return out;
}
static inline bool sameRow(const Row9& a, const Row9& b) { return a.v == b.v && (a.v == 0 || memcmp(a.x, b.x, sizeof a.x) == 0); }
typedef vector<pair<uint32_t, Row9>> Change9;   // K = 9 loop rank -> new row
// all zero-cost 4-row square flips of the K = 9 selection CUR (natlns2._scan without the walk condition)
static vector<Change9> flips9(const vector<Row9>& cur) {
  const int F_ = 9, S_ = 7;
  vector<int> prvk(40320, -1);   // predecessor loop of each loop's row start state
  vector<uint32_t> nxtk(40320, 0);
  for (int k = 0; k < 40320; k++) { const Row9& r = cur[k]; if (r.v <= 0) continue; int y[9]; gstep9(r.x, r.v, y); uint32_t k2 = rank9(y); nxtk[k] = k2; prvk[k2] = k; }
  auto rowAt = [&](uint32_t k) -> const Row9& { return cur[k]; };
  vector<Change9> out; set<vector<uint32_t>> seen;
  for (int ka = 0; ka < 40320; ka++) {
    const Row9& A = cur[ka]; if (A.v != F_ && A.v != S_) continue;
    int va2 = A.v == F_ ? S_ : F_;
    int y[9]; gstep9(A.x, va2, y); uint32_t kM2 = rank9(y);
    const Row9& X2 = rowAt(kM2); if (X2.v != F_ && X2.v != S_) continue;
    Row9 n2; if (X2.v == S_) { for (int i = 0; i < 9; i++) n2.x[i] = X2.x[(i + 7) % 9]; n2.v = F_; } else { for (int i = 0; i < 9; i++) n2.x[i] = X2.x[(i + 2) % 9]; n2.v = S_; }
    if (memcmp(n2.x, y, sizeof y) != 0) continue;
    int kb = prvk[kM2]; if (kb < 0) continue;
    const Row9& B = cur[kb]; if (B.v != F_ && B.v != S_) continue;
    int vb2 = B.v == F_ ? S_ : F_;
    int y2[9]; gstep9(B.x, vb2, y2);
    uint32_t km1 = nxtk[ka]; const Row9& M1 = cur[km1]; if (M1.v != F_ && M1.v != S_) continue;
    Row9 n1; if (M1.v == S_) { for (int i = 0; i < 9; i++) n1.x[i] = M1.x[(i + 7) % 9]; n1.v = F_; } else { for (int i = 0; i < 9; i++) n1.x[i] = M1.x[(i + 2) % 9]; n1.v = S_; }
    if (memcmp(n1.x, y2, sizeof y2) != 0) continue;
    set<uint32_t> four = {(uint32_t)ka, kM2, (uint32_t)kb, km1}; if (four.size() < 4) continue;
    Row9 na = A; na.v = va2; Row9 nb = B; nb.v = vb2;
    int dQ = (A.v - na.v) + (X2.v - n2.v) + (B.v - nb.v) + (M1.v - n1.v);
    if (dQ != 0) continue;
    vector<uint32_t> key(four.begin(), four.end()); if (seen.count(key)) continue; seen.insert(key);
    out.push_back({{(uint32_t)ka, na}, {kM2, n2}, {(uint32_t)kb, nb}, {km1, n1}});
  }
  return out;
}
// ---------------- K = 12 rows of a K = 9 change ----------------
static void transport(vector<int> x, int v, const int* ord, int step, vector<pair<vector<int>, int>>& out) {
  int k = x.size();
  if (step == 3) { out.push_back({x, v}); return; }
  int w = ord[step];
  for (int j = 0; j < k; j++) {
    vector<int> y;
    if (v == k - 2 && j == k - 1) { y.push_back(x[k - 1]); for (int i = 0; i < k - 1; i++) y.push_back(x[i]); y.push_back(w); }
    else { for (int i = 0; i < j; i++) y.push_back(x[i]); y.push_back(w); for (int i = j; i < k; i++) y.push_back(x[i]); }
    transport(y, v ? v + 1 : 0, ord, step + 1, out);
  }
}
static vector<pair<vector<int>, int>> BLK; static bool HAVEBLK = false;
struct Chg { uint32_t r; uint64_t s; int8_t v; };
static void newrows(const Row9& nr, vector<Chg>& out) {
  if (nr.v > 0) {
    vector<int> x(9); for (int i = 0; i < 9; i++) x[i] = MP[nr.x[i]];
    vector<pair<vector<int>, int>> nw; transport(x, nr.v, ORD, 0, nw);
    for (auto& p : nw) { int y[12]; for (int i = 0; i < 12; i++) y[i] = p.first[i]; out.push_back({lrank(y), enc(y), (int8_t)p.second}); }
  } else {
    int lab[12]; for (int i = 0; i < 9; i++) lab[i] = MP[nr.x[i]]; lab[9] = ORD[0]; lab[10] = ORD[1]; lab[11] = ORD[2];
    auto canonhole = [&](int* y) { int c[12]; int i0 = 0; while (y[i0] != 0) i0++; for (int i = 0; i < 12; i++) c[i] = y[(i0 + i) % 12]; return enc(c); };
    if (HAVEBLK) {
      for (auto& p : BLK) { int y[12]; for (int i = 0; i < 12; i++) y[i] = lab[p.first[i]]; uint32_t r = lrank(y);
        if (p.second) out.push_back({r, enc(y), (int8_t)p.second}); else out.push_back({r, canonhole(y), 0}); }
    } else {
      vector<int> x(9); for (int i = 0; i < 9; i++) x[i] = lab[i];
      vector<pair<vector<int>, int>> nw; transport(x, 0, ORD, 0, nw);
      for (auto& p : nw) { int y[12]; for (int i = 0; i < 12; i++) y[i] = p.first[i]; out.push_back({lrank(y), canonhole(y), 0}); }
    }
  }
}
// ---------------- evaluation by arc contraction ----------------
struct Eval { long long dQ = 0, dD = 0, dW = 0, dT = 0, err = 0, nC = 0; double price = 0; };
static double JW = 4.27, DP = 302.0 / 188.0;
static vector<uint32_t> STAMPC; static uint32_t STP = 0;
static unordered_map<uint32_t, int> CIDX;   // loop -> index into chg
static Eval evaluate(const vector<Chg>& chg, vector<vector<uint32_t>>* cycles) {
  Eval e; e.nC = chg.size(); STP++;
  CIDX.clear(); CIDX.reserve(chg.size() * 2);
  for (size_t i = 0; i < chg.size(); i++) { if (CIDX.count(chg[i].r)) { e.err++; continue; } CIDX[chg[i].r] = i; STAMPC[chg[i].r] = STP; }
  // old walks through C: sorted C positions
  map<uint32_t, vector<pair<uint32_t, uint32_t>>> cpos;   // walk -> (pos, loop)
  for (auto& c : chg) {
    int8_t ov = RV[c.r]; if (ov > 0) { e.dQ -= K - ov; cpos[WID[c.r]].push_back({POS[c.r], c.r}); } else if (ov == 0) e.dD--;
    if (c.v > 0) e.dQ += K - c.v; else e.dD++;
  }
  long long oldW = 0, oldT = 0;
  for (auto& kv : cpos) { sort(kv.second.begin(), kv.second.end()); oldW++; oldT += WS[kv.first].trails; }
  // arcs: key (walk, start pos) -> entries
  map<pair<uint32_t, uint32_t>, int> arcEnt;
  for (auto& kv : cpos) {
    auto& v = kv.second; uint32_t len = WS[kv.first].len;
    for (size_t t = 0; t < v.size(); t++) { uint32_t p = v[t].first, q = v[(t + 1) % v.size()].first;
      uint32_t gap = (q + len - p) % len; if (v.size() == 1) gap = len;
      if (gap > 1) arcEnt[{kv.first, (p + 1) % len}] = 0; }
  }
  // successor edges of the contracted graph
  size_t n = chg.size(); vector<int> nxt(n, -1); vector<P11> eprod(n, PID); vector<int> indeg(n, 0);
  int x[12], y[12];
  for (size_t i = 0; i < n; i++) {
    if (chg[i].v <= 0) continue;
    dec(chg[i].s, x); gstep(x, chg[i].v, y); uint32_t r2 = lrank(y); uint64_t ey = enc(y);
    P11 pr = PPORT[chg[i].v];
    if (STAMPC[r2] == STP) {
      const Chg& d = chg[CIDX[r2]]; if (d.v <= 0 || d.s != ey) { e.err++; continue; }
      nxt[i] = CIDX[r2]; eprod[i] = pr; indeg[nxt[i]]++; continue;
    }
    if (RV[r2] <= 0 || RS[r2] != ey) { e.err++; continue; }
    uint32_t w = WID[r2], p = POS[r2];
    auto it = cpos.find(w); if (it == cpos.end()) { e.err++; continue; }   // enters an untouched walk
    auto& v = it->second; uint32_t len = WS[w].len;
    uint32_t pm = (p + len - 1) % len;
    auto f = lower_bound(v.begin(), v.end(), make_pair(pm, 0u)); if (f == v.end() || f->first != pm) { e.err++; continue; }  // entered mid-arc
    auto akey = make_pair(w, p); auto ai = arcEnt.find(akey); if (ai == arcEnt.end()) { e.err++; continue; }
    ai->second++;
    auto g = upper_bound(v.begin(), v.end(), make_pair(p, 0xffffffffu)); if (g == v.end()) g = v.begin();
    uint32_t q = g->first;   // next C position; arc = p .. q-1 (cyclic)
    uint32_t qe = (q + len - 1) % len;
    // arc product = PRE[qe] o PRE[p-1]^-1  (with wrap)
    uint32_t loopAtQe;  // need PRE by position: PRE stored per loop; get loops at p-1 and qe
    // loop at position pm is f->second (a C loop, its old prefix is still stored); loop at qe: predecessor of C loop at q
    (void)loopAtQe;
    P11 Ppm = PRE[f->second];   // prefix up to position pm (old rows)
    // prefix at qe: PRE of C loop at q is PORT[old v_q] o PRE[qe]  ->  PRE[qe] = PORT[old v_q]^-1 o PRE[loop q]
    uint32_t lq = g->second; P11 Pqe = pcomp(pinv(PPORT[(int)RV[lq]]), PRE[lq]);
    if (q == 0) Pqe = WS[w].total;   // position len-1: total product
    P11 Ppm2 = (p == 0) ? PID : Ppm;
    P11 A;
    if (p <= qe) A = pcomp(Pqe, pinv(Ppm2));
    else A = pcomp(Pqe, pcomp(WS[w].total, pinv(Ppm2)));   // wraps through position len-1
    // the arc's last loop keeps its old row, so it arrives at lq in lq's OLD start state: the new row must start there
    { const Chg& d = chg[CIDX[lq]]; if (d.v <= 0 || d.s != RS[lq]) { e.err++; continue; } }
    nxt[i] = CIDX[lq]; eprod[i] = pcomp(A, pr); indeg[nxt[i]]++;
  }
  for (auto& kv : arcEnt) if (kv.second != 1) e.err++;
  for (size_t i = 0; i < n; i++) if (chg[i].v > 0 && indeg[i] != 1) e.err++;
  // cycles
  long long nW = 0, nT = 0; vector<char> vis(n, 0);
  for (size_t i = 0; i < n; i++) {
    if (chg[i].v <= 0 || vis[i] || nxt[i] < 0) continue;
    P11 p = PID; size_t j = i; bool ok = true; vector<uint32_t> cyc;
    while (!vis[j]) { vis[j] = 1; cyc.push_back(chg[j].r); p = pcomp(eprod[j], p); if (nxt[j] < 0) { ok = false; break; } j = nxt[j]; }
    if (!ok || j != i) { e.err++; continue; }
    nW++; nT += pcyc(p); if (cycles) cycles->push_back(cyc);
  }
  e.dW = nW - oldW; e.dT = nT - oldT;
  e.price = e.dQ + e.dT + JW * e.dW + DP * e.dD;
  return e;
}
static void applyChanges(const vector<Chg>& chg) {
  // old walks touched die; apply rows; rebuild walks from every C row and from every loop of arcs (traced from C)
  set<uint32_t> dead; for (auto& c : chg) if (RV[c.r] > 0) dead.insert(WID[c.r]);
  for (uint32_t w : dead) { WS[w].alive = false; NWALK--; NTRAIL -= WS[w].trails; }
  for (auto& c : chg) { RS[c.r] = c.s; RV[c.r] = c.v; WID[c.r] = NONE; }
  // mark loops of dead walks as unassigned lazily: a rebuilt walk overwrites WID; loops still pointing at a dead id
  // after the rebuild would be an error (checked below)
  for (auto& c : chg) {
    if (c.v <= 0) continue;
    if (WID[c.r] != NONE && WS[WID[c.r]].alive) continue;
    uint32_t id = WS.size(); WS.push_back({c.r, 0, PID, 0, true});
    uint32_t len; P11 tot;
    if (!buildwalk(c.r, id, &len, &tot)) { fprintf(stderr, "applyChanges: walk rebuild error\n"); exit(5); }
    WS[id].len = len; WS[id].total = tot; WS[id].trails = pcyc(tot); NWALK++; NTRAIL += WS[id].trails;
  }
}
int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage: sq12f SEL LIFT9 NAT9 MAP BLOCK scan|greedy [J DP OUTSEL|-]\n"); return 1; }
  FACT[0] = 1; for (int i = 1; i <= 16; i++) FACT[i] = FACT[i - 1] * i;
  FACT9[0] = 1; for (int i = 1; i <= 9; i++) FACT9[i] = FACT9[i - 1] * i;
  mkport();
  string mode = argv[6];
  if (argc >= 8) JW = atof(argv[7]);
  if (argc >= 9) DP = atof(argv[8]);
  const long long N = FACT[11];
  RS.assign(N, 0); RV.assign(N, -1);
  { FILE* f = fopen(argv[1], "r"); if (!f) { perror(argv[1]); return 2; } char buf[128]; uint32_t li = 0;
    while (fgets(buf, sizeof buf, f)) {
      if (buf[0] == '#') continue;
      int y[12]; for (int i = 0; i < K; i++) y[i] = hexv(buf[i]);
      uint32_t r = lrank(y); if (r != li) { fprintf(stderr, "line %u has rank %u\n", li, r); return 3; }
      RS[r] = enc(y); RV[r] = (int8_t)atoi(buf + 13); li++;
    }
    fclose(f); fprintf(stderr, "read %u loops\n", li); }
  for (int i = 0; i < 12; i++) MP[i] = hexv(argv[4][i]);
  ORD[0] = MP[9]; ORD[1] = MP[10]; ORD[2] = MP[11];
  HAVEBLK = strcmp(argv[5], "-") != 0;
  if (HAVEBLK) { FILE* f = fopen(argv[5], "r"); if (!f) { perror(argv[5]); return 2; } char buf[128];
    while (fgets(buf, sizeof buf, f)) { if (buf[0] == '#' || buf[0] == '\n') continue; vector<int> y(12); for (int i = 0; i < 12; i++) y[i] = hexv(buf[i]); BLK.push_back({y, atoi(buf + 13)}); }
    fclose(f); }
  WID.assign(N, NONE); POS.assign(N, 0); PRE.assign(N, PID); STAMPC.assign(N, 0);
  for (long long r0 = 0; r0 < N; r0++) {
    if (RV[r0] <= 0 || WID[r0] != NONE) continue;
    uint32_t id = WS.size(); WS.push_back({(uint32_t)r0, 0, PID, 0, true}); uint32_t len; P11 tot;
    if (!buildwalk((uint32_t)r0, id, &len, &tot)) { fprintf(stderr, "record walk error at %lld\n", r0); return 4; }
    WS[id].len = len; WS[id].total = tot; WS[id].trails = pcyc(tot); NWALK++; NTRAIL += WS[id].trails;
  }
  printf("record: walks %lld trails %lld\n", NWALK, NTRAIL); fflush(stdout);
  // K = 9 state and units
  vector<Row9> L9 = read9(argv[2]), N9 = read9(argv[3]), CUR = L9;
  vector<int> ck; for (int k = 0; k < 40320; k++) if (!sameRow(L9[k], N9[k])) ck.push_back(k);
  int M = ck.size(); vector<int> par(M); for (int i = 0; i < M; i++) par[i] = i;
  function<int(int)> fnd = [&](int a) { while (par[a] != a) a = par[a] = par[par[a]]; return a; };
  unordered_map<int, int> cidx; for (int i = 0; i < M; i++) cidx[ck[i]] = i;
  map<uint32_t, int> byproj;
  for (int i = 0; i < M; i++) {
    for (int pass = 0; pass < 2; pass++) { const Row9& rw = pass == 0 ? L9[ck[i]] : N9[ck[i]]; if (rw.v <= 0) continue;
      int y[9]; gstep9(rw.x, rw.v, y); auto it = cidx.find(rank9(y)); if (it != cidx.end()) { int a = fnd(i), b = fnd(it->second); if (a != b) par[a] = b; } }
    int z[8], m = 0; for (int t = 0; t < 9; t++) if (L9[ck[i]].x[t] != 8) z[m++] = L9[ck[i]].x[t];
    int i0 = 0; while (z[i0] != 0) i0++; uint32_t pk = 0; for (int t = 1; t < 8; t++) pk = pk * 8 + z[(i0 + t) % 8];
    auto it = byproj.find(pk); if (it != byproj.end()) { int a = fnd(i), b = fnd(it->second); if (a != b) par[a] = b; } else byproj[pk] = i;
  }
  map<int, vector<int>> um; for (int i = 0; i < M; i++) um[fnd(i)].push_back(ck[i]);
  vector<vector<int>> U; for (auto& kv : um) U.push_back(kv.second);
  printf("changed K = 9 loops %d, units %zu; J %.3f DP %.4f\n", M, U.size(), JW, DP); fflush(stdout);
  // self-test of the evaluator: unit 0 alone, compared with sq12's full re-trace (printed by sq12 for U0)
  long long accQ = 0, accD = 0, accW = 0, accT = 0; double accP = 0; int nacc = 0;
  for (size_t u = 0; u < U.size(); u++) {
    int nat = 0; for (int k : U[u]) if (N9[k].v == 0) nat++;
    if (nat == 0) continue;
    // the unit must still apply to the current K = 9 state
    bool ok = true; for (int k : U[u]) if (!sameRow(CUR[k], L9[k])) ok = false;
    if (!ok) { printf("U%zu skipped (K = 9 rows changed meanwhile)\n", u); continue; }
    Change9 cu; for (int k : U[u]) cu.push_back({(uint32_t)k, N9[k]});
    vector<Chg> chg0; for (auto& c : cu) newrows(c.second, chg0);
    Eval e0 = evaluate(chg0, nullptr);
    // flips on the state CUR + unit
    vector<Row9> tmp = CUR; for (auto& c : cu) tmp[c.first] = c.second;
    vector<Change9> fl = flips9(tmp);
    set<uint32_t> inU; for (int k : U[u]) inU.insert(k);
    struct Cand { double price; Eval e; int f; };
    vector<Cand> cands; cands.push_back({e0.price, e0, -1});
    for (size_t fi = 0; fi < fl.size(); fi++) {
      bool clash = false; for (auto& c : fl[fi]) if (inU.count(c.first)) clash = true;
      if (clash) continue;
      vector<Chg> chg = chg0; for (auto& c : fl[fi]) newrows(c.second, chg);
      Eval e = evaluate(chg, nullptr);
      cands.push_back({e.price, e, (int)fi});
    }
    sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { if ((a.e.err == 0) != (b.e.err == 0)) return a.e.err == 0; return a.price < b.price; });
    printf("U%zu size %zu natives %d flips %zu | alone: dQ %+lld dD %+lld dW %+lld dT %+lld err %lld price %+.0f | best:", u, U[u].size(), nat, fl.size(), e0.dQ, e0.dD, e0.dW, e0.dT, e0.err, e0.price);
    for (size_t t = 0; t < min<size_t>(3, cands.size()); t++) { auto& c = cands[t]; printf(" [f%d dW %+lld dT %+lld err %lld price %+.0f]", c.f, c.e.dW, c.e.dT, c.e.err, c.price); }
    printf("\n"); fflush(stdout);
    if (mode == "greedy" && cands[0].e.err == 0 && cands[0].price < 0) {
      vector<Chg> chg = chg0; Change9 all = cu;
      if (cands[0].f >= 0) { for (auto& c : fl[cands[0].f]) { newrows(c.second, chg); all.push_back(c); } }
      Eval ec = evaluate(chg, nullptr);
      if (ec.err != 0) { printf("  re-evaluation error, not applied\n"); continue; }
      applyChanges(chg);
      for (auto& c : all) CUR[c.first] = c.second;
      accQ += ec.dQ; accD += ec.dD; accW += ec.dW; accT += ec.dT; accP += ec.price; nacc++;
      printf("  ACCEPT U%zu (+f%d): total accepted %d: dQ %+lld dD %+lld dW %+lld dT %+lld price %+.0f; now walks %lld trails %lld\n", u, cands[0].f, nacc, accQ, accD, accW, accT, accP, NWALK, NTRAIL);
      fflush(stdout);
    }
  }
  printf("END accepted %d: dQ %+lld dD %+lld dW %+lld dT %+lld price %+.0f; walks %lld trails %lld\n", nacc, accQ, accD, accW, accT, accP, NWALK, NTRAIL);
  if (mode == "greedy" && argc >= 10 && strcmp(argv[9], "-") != 0) {
    FILE* g = fopen(argv[9], "w"); fprintf(g, "# sq12f greedy: %s + accepted units/flips of %s (map %s, block %s)\n", argv[1], argv[3], argv[4], argv[5]);
    const char* AL = "0123456789ABCDEF"; int y[12];
    for (long long r = 0; r < N; r++) { dec(RS[r], y); for (int i = 0; i < 12; i++) fputc(AL[y[i]], g); fprintf(g, " %d\n", RV[r]); }
    fclose(g);
    string k9 = string(argv[9]) + ".k9"; FILE* h = fopen(k9.c_str(), "w"); fprintf(h, "# K = 9 state after sq12f greedy (labels of LIFT9)\n");
    for (int k = 0; k < 40320; k++) { for (int i = 0; i < 9; i++) fputc(AL[CUR[k].x[i]], h); fprintf(h, " %d\n", CUR[k].v); }
    fclose(h);
  }
  return 0;
}
