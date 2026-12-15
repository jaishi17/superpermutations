// mod12 SEL [LIFT9 NAT9 MAP BLOCK|- OUT|-]   (n14design) - exact walks / trails of a K = 12 selection (n = 14), and of the
// same selection after a change at level 9 transported to K = 12.
//   SEL   = recover14 .sel (line i after the header = loop of canonical rank i; "state v").
//   LIFT9 = the plain K = 9 lift in K = 9 labels (base 0..7 + K = 9 letter 8), NAT9 = the changed K = 9 selection (same
//           labels).  Every K = 9 loop where NAT9 differs from LIFT9 is re-transported to K = 12:
//             a row (F or S) -> its 990 transported rows (gcore.transport_row, letters in MAP order),
//             a new hole (native) -> the 990 loops get the rows of BLOCK (a (9,3) block in standard labels: base cycle
//             0..8 = the K = 9 loop's cyclic order starting at its first letter, added 9 A B = the three transport letters)
//             or stay rowless if BLOCK is '-'.
//   MAP   = 12 hex digits: record letters of K = 9 labels 0..8, then the three transport letters (e.g. 02457 89A 1 36B
//           written as 0245789A136B).
// Prints: Q, D, walks, trails (port rule, gcore.port), walks by trail count, complete top-letter rings (fibres of the
// last MAP letter that are all rowless), and state-consistency errors; writes the changed selection to OUT if given.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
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
static int PORT[13][11];
static void mkport() {
  for (int v = 1; v <= K; v++) for (int j = 0; j < K - 1; j++) {
    if (v == K) PORT[v][j] = (j - 1 + (K - 1)) % (K - 1);
    else PORT[v][j] = j < v ? j + K - v - 1 : (j == v ? K - v - 2 : j - v - 1);
  }
}
static vector<uint64_t> RS; static vector<int8_t> RV;
struct Stats { long long Q = 0, D = 0, walks = 0, trails = 0, err = 0, rings = 0; map<int, long long> byT; };
static Stats analyse(int top) {
  Stats s; long long N = FACT[11];
  for (long long r = 0; r < N; r++) { if (RV[r] > 0) s.Q += K - RV[r]; else if (RV[r] == 0) s.D++; }
  vector<uint8_t> seen(N, 0);
  int x[12], y[12];
  for (long long r0 = 0; r0 < N; r0++) {
    if (RV[r0] <= 0 || seen[r0]) continue;
    int p[11]; for (int j = 0; j < K - 1; j++) p[j] = j;
    long long r = r0; long long len = 0; bool bad = false;
    while (!seen[r]) {
      seen[r] = 1; len++;
      int v = RV[r]; dec(RS[r], x);
      int q[11]; for (int j = 0; j < K - 1; j++) q[j] = PORT[v][p[j]]; memcpy(p, q, sizeof p);
      gstep(x, v, y); uint32_t r2 = lrank(y);
      if (RV[r2] <= 0 || RS[r2] != enc(y)) { s.err++; bad = true; break; }
      r = r2;
    }
    if (bad) continue;
    if (r != r0) { s.err++; continue; }
    int c = 0; bool vis[11] = {false};
    for (int i = 0; i < K - 1; i++) if (!vis[i]) { c++; int j = i; while (!vis[j]) { vis[j] = true; j = p[j]; } }
    s.walks++; s.trails += c; s.byT[c]++;
  }
  // complete rings of the top letter: K = 11 fibres all rowless
  if (top >= 0) {
    vector<uint8_t> done(N, 0);
    for (long long r = 0; r < N; r++) {
      if (RV[r] != 0 || done[r]) continue;
      // the 11 loops: move 'top' through every gap of the cyclic order of the other 11 letters
      int L[12]; dec(RS[r], L);
      int o[11], m = 0; for (int i = 0; i < K; i++) if (L[i] != top) o[m++] = L[i];
      bool all = true;
      for (int g = 0; g < 11; g++) {
        int z[12], k = 0; for (int i = 0; i < 11; i++) { z[k++] = o[i]; if (i == g) z[k++] = top; }
        uint32_t rr = lrank(z); done[rr] = 1; if (RV[rr] != 0) all = false;
      }
      if (all) s.rings++;
    }
  }
  return s;
}
static void report(const char* name, const Stats& s) {
  printf("%s: Q %lld D %lld walks %lld trails %lld complete top rings %lld (D outside them %lld) state errors %lld; walks by trails:", name, s.Q, s.D, s.walks, s.trails, s.rings, s.D - 11 * s.rings, s.err);
  for (auto& kv : s.byT) printf(" %d:%lld", kv.first, kv.second);
  printf("\n"); fflush(stdout);
}
struct Row9 { int x[9]; int v; };
static map<uint32_t, Row9> read9(const char* path) {   // key: canonical code of the K = 9 loop
  map<uint32_t, Row9> out; FILE* f = fopen(path, "r"); if (!f) { perror(path); exit(2); }
  char buf[256];
  while (fgets(buf, sizeof buf, f)) {
    if (buf[0] == '#' || buf[0] == '\n') continue;
    char a[64], t[16]; if (sscanf(buf, "%63s %15s", a, t) != 2) continue;
    Row9 r; for (int i = 0; i < 9; i++) r.x[i] = hexv(a[i]);
    r.v = t[0] == 'F' ? 9 : t[0] == 'S' ? 7 : t[0] == 'D' ? 0 : atoi(t);
    int i0 = 0; while (r.x[i0] != 0) i0++;
    uint32_t key = 0; for (int k = 1; k < 9; k++) key = key * 9 + r.x[(i0 + k) % 9];
    out[key] = r;
  }
  fclose(f); return out;
}
static void transport(vector<int> x, int v, const int* ord, int step, vector<pair<vector<int>, int>>& out) {
  int k = x.size();
  if (step == 3) { out.push_back({x, v}); return; }
  int w = ord[step];
  for (int j = 0; j < k; j++) {
    vector<int> y;
    if (v == k - 2 && j == k - 1) { y.push_back(x[k - 1]); for (int i = 0; i < k - 1; i++) y.push_back(x[i]); y.push_back(w); }
    else if (v == 0) { for (int i = 0; i < j; i++) y.push_back(x[i]); y.push_back(w); for (int i = j; i < k; i++) y.push_back(x[i]); }
    else { for (int i = 0; i < j; i++) y.push_back(x[i]); y.push_back(w); for (int i = j; i < k; i++) y.push_back(x[i]); }
    transport(y, v ? v + 1 : 0, ord, step + 1, out);
  }
}
int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: mod12 SEL [LIFT9 NAT9 MAP BLOCK|- OUT|-]\n"); return 1; }
  FACT[0] = 1; for (int i = 1; i <= 16; i++) FACT[i] = FACT[i - 1] * i;
  mkport();
  RS.assign(FACT[11], 0); RV.assign(FACT[11], -1);
  bool revert = strncmp(argv[1], "revert:", 7) == 0;
  if (strcmp(argv[1], "pure") == 0) {
    // the pure transport of LIFT9 (all K = 9 loops) in MAP order instead of a recovered selection
    auto A9 = read9(argv[2]); int MP0[12]; for (int i = 0; i < 12; i++) MP0[i] = hexv(argv[4][i]); int ord0[3] = {MP0[9], MP0[10], MP0[11]};
    for (auto& kv : A9) { const Row9& lr = kv.second; vector<int> x(9); for (int i = 0; i < 9; i++) x[i] = MP0[lr.x[i]];
      vector<pair<vector<int>, int>> nw; transport(x, lr.v, ord0, 0, nw);
      for (auto& p : nw) { int y[12]; for (int i = 0; i < 12; i++) y[i] = p.first[i]; uint32_t r = lrank(y);
        if (p.second) { RS[r] = enc(y); RV[r] = p.second; } else { int c[12]; int i0 = 0; while (y[i0] != 0) i0++; for (int i = 0; i < 12; i++) c[i] = y[(i0 + i) % 12]; RS[r] = enc(c); RV[r] = 0; } } }
    long long miss = 0; for (long long r = 0; r < (long long)FACT[11]; r++) if (RV[r] < 0) miss++;
    fprintf(stderr, "pure transport built, %lld loops unset\n", miss);
  } else { FILE* f = fopen(revert ? argv[1] + 7 : argv[1], "r"); if (!f) { perror(argv[1]); return 2; } char buf[128]; uint32_t li = 0;
    while (fgets(buf, sizeof buf, f)) {
      if (buf[0] == '#') continue;
      int y[12]; for (int i = 0; i < K; i++) y[i] = hexv(buf[i]);
      uint32_t r = lrank(y); if (r != li) { fprintf(stderr, "line %u has rank %u\n", li, r); return 3; }
      RS[r] = enc(y); RV[r] = (int8_t)atoi(buf + 13); li++;
    }
    fclose(f); fprintf(stderr, "read %u loops\n", li); }
  int top = -1;
  if (argc >= 6) top = hexv(argv[4][11]);
  if (revert) {
    // overwrite every exterior fibre (K = 9 row of LIFT9) by its pure transport: undoes the record's exterior surgery
    auto A9 = read9(argv[2]); int MP0[12]; for (int i = 0; i < 12; i++) MP0[i] = hexv(argv[4][i]); int ord0[3] = {MP0[9], MP0[10], MP0[11]};
    long long nrev = 0;
    for (auto& kv : A9) { const Row9& lr = kv.second; if (!lr.v) continue; vector<int> x(9); for (int i = 0; i < 9; i++) x[i] = MP0[lr.x[i]];
      vector<pair<vector<int>, int>> nw; transport(x, lr.v, ord0, 0, nw);
      for (auto& p : nw) { int y[12]; for (int i = 0; i < 12; i++) y[i] = p.first[i]; uint32_t r = lrank(y); if (RS[r] != enc(y) || RV[r] != p.second) nrev++; RS[r] = enc(y); RV[r] = p.second; } }
    fprintf(stderr, "reverted %lld exterior rows to the pure transport\n", nrev);
  }
  Stats s0 = analyse(top); report("input", s0);
  if (argc < 7) return 0;
  auto L9 = read9(argv[2]), N9 = read9(argv[3]);
  int MP[12]; for (int i = 0; i < 12; i++) MP[i] = hexv(argv[4][i]);
  int ord[3] = {MP[9], MP[10], MP[11]};
  // block rows (standard labels), keyed by state
  vector<pair<vector<int>, int>> blk; bool haveblk = strcmp(argv[5], "-") != 0;
  if (haveblk) { FILE* f = fopen(argv[5], "r"); if (!f) { perror(argv[5]); return 2; } char buf[128];
    while (fgets(buf, sizeof buf, f)) { if (buf[0] == '#' || buf[0] == '\n') continue; vector<int> y(12); for (int i = 0; i < 12; i++) y[i] = hexv(buf[i]); blk.push_back({y, atoi(buf + 13)}); }
    fclose(f); fprintf(stderr, "block rows/holes %zu\n", blk.size()); }
  long long nrow9 = 0, nnat9 = 0, surg = 0, changed = 0;
  for (auto& kv : N9) {
    const Row9& nr = kv.second; auto it = L9.find(kv.first);
    if (it == L9.end()) { fprintf(stderr, "loop missing in LIFT9\n"); return 4; }
    const Row9& lr = it->second;
    bool same = nr.v == lr.v && (nr.v == 0 || memcmp(nr.x, lr.x, sizeof nr.x) == 0);
    if (same) continue;
    // the old fibre (transport of the LIFT row) vs the record: surgery inside this fibre?
    { vector<int> x(9); for (int i = 0; i < 9; i++) x[i] = MP[lr.x[i]]; vector<pair<vector<int>, int>> old; transport(x, lr.v, ord, 0, old);
      for (auto& p : old) { int y[12]; for (int i = 0; i < 12; i++) y[i] = p.first[i]; uint32_t r = lrank(y);
        if (lr.v ? (RS[r] != enc(y) || RV[r] != p.second) : (RV[r] != 0)) surg++; } }
    if (nr.v > 0) {
      nrow9++;
      vector<int> x(9); for (int i = 0; i < 9; i++) x[i] = MP[nr.x[i]];
      vector<pair<vector<int>, int>> nw; transport(x, nr.v, ord, 0, nw);
      for (auto& p : nw) { int y[12]; for (int i = 0; i < 12; i++) y[i] = p.first[i]; uint32_t r = lrank(y); RS[r] = enc(y); RV[r] = p.second; changed++; }
    } else {
      nnat9++;
      // K = 9 loop as record letters, starting at its first letter: block base letter i -> loop[i], added 9 A B -> ord
      int base[9]; for (int i = 0; i < 9; i++) base[i] = MP[nr.x[i]];
      int lab[16]; for (int i = 0; i < 9; i++) lab[i] = base[i]; lab[9] = ord[0]; lab[10] = ord[1]; lab[11] = ord[2];
      if (haveblk) {
        for (auto& p : blk) { int y[12]; for (int i = 0; i < 12; i++) y[i] = lab[p.first[i]]; uint32_t r = lrank(y);
          if (p.second) { RS[r] = enc(y); RV[r] = p.second; } else { int c[12]; int i0 = 0; while (y[i0] != 0) i0++; for (int i = 0; i < 12; i++) c[i] = y[(i0 + i) % 12]; RS[r] = enc(c); RV[r] = 0; }
          changed++; }
      } else {
        vector<int> x(9); for (int i = 0; i < 9; i++) x[i] = base[i];
        vector<pair<vector<int>, int>> nw; transport(x, 0, ord, 0, nw);
        for (auto& p : nw) { int y[12]; for (int i = 0; i < 12; i++) y[i] = p.first[i]; uint32_t r = lrank(y); int c[12]; int i0 = 0; while (y[i0] != 0) i0++; for (int i = 0; i < 12; i++) c[i] = y[(i0 + i) % 12]; RS[r] = enc(c); RV[r] = 0; changed++; }
      }
    }
  }
  printf("changed K = 9 loops: rows %lld, new natives %lld; K = 12 loops rewritten %lld; record rows in the old fibres that differ from the plain transport (surgery) %lld\n", nrow9, nnat9, changed, surg);
  Stats s1 = analyse(top); report("changed", s1);
  printf("delta: Q %+lld D %+lld walks %+lld trails %+lld rings %+lld\n", s1.Q - s0.Q, s1.D - s0.D, s1.walks - s0.walks, s1.trails - s0.trails, s1.rings - s0.rings);
  if (argc >= 7 && strcmp(argv[6], "-") != 0) {
    FILE* g = fopen(argv[6], "w"); fprintf(g, "# mod12: %s changed by %s (map %s, block %s)\n", argv[1], argv[3], argv[4], argv[5]);
    const char* AL = "0123456789ABCDEF"; int y[12];
    for (long long r = 0; r < (long long)FACT[11]; r++) { dec(RS[r], y); for (int i = 0; i < 12; i++) fputc(AL[y[i]], g); fprintf(g, " %d\n", RV[r]); }
    fclose(g);
  }
  return 0;
}
