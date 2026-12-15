// segs N WORD SEL MAPLINE OUTPREFIX
// Splits a Pantone-construction word into segments = maximal runs of class visits that belong to the same closed
// trail of the completion of SEL (rows of any length, gcore.py conventions: inserted slices I_j, repair slices R_i,
// ports 0..K-2, pi_v).  Word letters are mapped to geng labels by MAPLINE ("from to" as written by recover).
// Outputs OUTPREFIX.trails (trail id, kind, loop/walk index, #classes) and OUTPREFIX.segs (one line per segment:
// trail, first window pos, last window pos, #windows, weight of the step into the segment).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <array>
using namespace std;
static int n, K;
static inline uint64_t code_of(const int* c) { uint64_t r = 0; for (int i = 1; i < K; i++) r |= (uint64_t)c[i] << (4 * (i - 1)); return r; }
static void canon(const int* x, int* y) { int i = 0; while (x[i] != 0) i++; for (int t = 0; t < K; t++) y[t] = x[(i + t) % K]; }
static void gstep(const int* x, int v, int* y) {
  int k = 0;
  if (v == K) { for (int i = 1; i <= K - 2; i++) y[k++] = x[i]; y[k++] = x[0]; y[k++] = x[K - 1]; }
  else { for (int i = v + 1; i < K; i++) y[k++] = x[i]; for (int i = 0; i <= v - 2; i++) y[k++] = x[i]; y[k++] = x[v]; y[k++] = x[v - 1]; }
}
static int portmap(int v, int j) {
  if (v == K) return (j - 1 + (K - 1)) % (K - 1);
  if (j < v) return j + K - v - 1;
  if (j == v) return K - v - 2;
  return j - v - 1;
}
int main(int argc, char** argv) {
  if (argc < 6) { fprintf(stderr, "usage: segs N WORD SEL MAP OUTPREFIX\n"); return 1; }
  n = atoi(argv[1]); K = n - 2;
  // map
  int wmap[16]; for (int i = 0; i < 16; i++) wmap[i] = -1;
  { FILE* f = fopen(argv[4], "r"); char a[64], b[64]; if (fscanf(f, "%63s %63s", a, b) != 2) return 2; fclose(f);
    auto val = [](char c) { return c >= '0' && c <= '9' ? c - '0' : c - 'A' + 10; };
    for (int i = 0; a[i]; i++) wmap[val(a[i])] = val(b[i]); }
  const int S = K, Z = K + 1;
  // selection
  vector<array<int, 16>> X; vector<int> V; unordered_map<uint64_t, int> idx; idx.reserve(1 << 20);
  { FILE* f = fopen(argv[3], "r"); char line[256];
    while (fgets(line, sizeof line, f)) { if (line[0] == '#') continue; char xs[64]; int v; if (sscanf(line, "%63s %d", xs, &v) != 2) continue;
      array<int, 16> x{}; for (int i = 0; i < K; i++) x[i] = xs[i] >= 'A' ? xs[i] - 'A' + 10 : xs[i] - '0';
      int y[16]; canon(x.data(), y); idx[code_of(y)] = X.size(); X.push_back(x); V.push_back(v); }
    fclose(f); }
  size_t NL = X.size(); fprintf(stderr, "loops %zu\n", NL);
  // walks and trails
  vector<int> succ(NL, -1), walkid(NL, -1);
  for (size_t r = 0; r < NL; r++) { if (V[r] == 0) continue; int y[16], c[16]; gstep(X[r].data(), V[r], y); canon(y, c);
    auto it = idx.find(code_of(c)); if (it == idx.end()) { fprintf(stderr, "step leaves selection\n"); return 3; }
    int s = it->second; if (V[s] == 0 || memcmp(X[s].data(), y, sizeof(int) * K) != 0) { fprintf(stderr, "unbalanced at %zu\n", r); return 3; }
    succ[r] = s; }
  vector<int> trail((size_t)NL * (K - 1), -1); int ntr = 0; vector<int> trkind, trref; vector<long> trcls, trsl; int nw = 0;
  vector<int> smalltrail(NL, -1);
  for (size_t r = 0; r < NL; r++) if (V[r] == 0) { smalltrail[r] = ntr; trkind.push_back(0); trref.push_back(r); trcls.push_back((long)K * (K + 1)); trsl.push_back(K); ntr++; }
  for (size_t r0 = 0; r0 < NL; r0++) {
    if (V[r0] == 0 || walkid[r0] >= 0) continue;
    int w = nw++; int r = r0; do { walkid[r] = w; r = succ[r]; } while (r != (int)r0);
    for (int j0 = 0; j0 < K - 1; j0++) {
      if (trail[(size_t)r0 * (K - 1) + j0] >= 0) continue;
      int t = ntr++; trkind.push_back(1); trref.push_back(w); long cls = 0; long sl = 0;
      int rr = r0, j = j0;
      while (trail[(size_t)rr * (K - 1) + j] < 0) {
        trail[(size_t)rr * (K - 1) + j] = t;
        int v = V[rr];
        // classes passed at this (row, port)
        if (v == K) cls += (j == 0) ? 2 * (K + 1) : (K + 1);   // I_0 + I_{K-1} or I_j, K+1 classes each
        else if (j == v) cls += v + (long)(K - v) * (K + 1) + v; // I_v + R_v..R_{K-1} + I_{K-1}
        else cls += v + (j < v ? 1 : 0);
        sl += (v == K) ? (j == 0 ? 2 : 1) : (j == v ? 2 + (K - v) : 1);
        j = portmap(v, j); rr = succ[rr];
      }
      trcls.push_back(cls); trsl.push_back(sl);
    }
  }
  fprintf(stderr, "walks %d trails %d\n", nw, ntr);
  // word
  vector<uint8_t> W; W.reserve(600000000);
  { FILE* f = fopen(argv[2], "rb"); static char buf[1 << 20]; size_t m;
    while ((m = fread(buf, 1, sizeof buf, f)) > 0) for (size_t i = 0; i < m; i++) { char ch = buf[i];
      if (ch >= '0' && ch <= '9') W.push_back(wmap[ch - '0']); else if (ch >= 'A' && ch <= 'F') W.push_back(wmap[ch - 'A' + 10]); }
    fclose(f); }
  size_t N = W.size(); fprintf(stderr, "length %zu\n", N);
  string pre = argv[5];
  FILE* fs = fopen((pre + ".segs").c_str(), "w");
  vector<long> trwin(ntr, 0); vector<int> trsegs(ntr, 0);
  int cnt[16] = {0}, distinct = 0; long prevwin = -1, vstart = -1; int curtrail = -2; long segfirst = -1, seglast = -1, segwin = 0; long segweight = 0;
  long nvis = 0, bad = 0;
  auto visit_trail = [&](long a) -> int {
    int cyc[16]; for (int t = 0; t < n; t++) cyc[t] = W[a + t];
    int old[16], k = 0; int is = -1, iz = -1;
    for (int t = 0; t < n; t++) { if (cyc[t] == S) is = t; else if (cyc[t] == Z) iz = t; else old[k++] = cyc[t]; }
    int L[16]; canon(old, L); auto it = idx.find(code_of(L)); if (it == idx.end()) return -1;
    int r = it->second; int v = V[r];
    if (v == 0) return smalltrail[r];
    int t = (is + 1) % n; while (cyc[t] == Z) t = (t + 1) % n; int vs = cyc[t];
    t = (iz + 1) % n; while (cyc[t] == S) t = (t + 1) % n; int vz = cyc[t];
    const int* x = X[r].data(); int p = 0; while (x[p] != vs) p++;
    int port;
    if (p >= v) port = v; // repair slice R_p (v <= K-2 here)
    else { int j = 0; while (x[j] != vz) j++;
      if (v == K) port = (j == 0 || j == K - 1) ? 0 : j;
      else port = (j == K - 1 || j == v) ? v : j; }
    return trail[(size_t)r * (K - 1) + port];
  };
  for (size_t p = 0; p + n <= N; p++) {
    if (p == 0) { for (int t = 0; t < n; t++) if (cnt[W[t]]++ == 0) distinct++; }
    else { if (--cnt[W[p - 1]] == 0) distinct--; if (cnt[W[p + n - 1]]++ == 0) distinct++; }
    if (distinct != n) continue;
    long wgt = prevwin < 0 ? 0 : (long)p - prevwin;
    if (prevwin < 0 || wgt > 1) { // new visit
      nvis++;
      int tr = visit_trail(p); if (tr < 0) bad++;
      if (tr != curtrail) {
        if (curtrail != -2) { fprintf(fs, "%d %ld %ld %ld %ld\n", curtrail, segfirst, seglast, segwin, segweight); if (curtrail >= 0) trsegs[curtrail]++; }
        curtrail = tr; segfirst = p; segwin = 0; segweight = wgt;
      }
    }
    seglast = p; segwin++; if (curtrail >= 0) trwin[curtrail]++;
    prevwin = p;
  }
  fprintf(fs, "%d %ld %ld %ld %ld\n", curtrail, segfirst, seglast, segwin, segweight); if (curtrail >= 0) trsegs[curtrail]++;
  fclose(fs);
  FILE* ft = fopen((pre + ".trails").c_str(), "w");
  long mism = 0;
  for (int t = 0; t < ntr; t++) { fprintf(ft, "%d %d %d %ld %ld %d %ld\n", t, trkind[t], trref[t], trcls[t], trwin[t], trsegs[t], trsl[t]); if (trwin[t] != trcls[t] * n) mism++; }
  fclose(ft);
  // walk ids per loop
  FILE* fw = fopen((pre + ".walkid").c_str(), "w");
  for (size_t r = 0; r < NL; r++) { int y[16]; canon(X[r].data(), y); for (int i = 0; i < K; i++) fputc("0123456789AB"[y[i]], fw); fprintf(fw, " %d %d\n", V[r], V[r] ? walkid[r] : -1); }
  fclose(fw);
  fprintf(stderr, "visits %ld bad %ld trails with window count != classes*n: %ld\n", nvis, bad, mism);
}
