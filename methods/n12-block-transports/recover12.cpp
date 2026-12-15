// recover N WORD OUTSEL OUTTZ OUTMAP : recover the K=n-2 selection of a Pantone-construction word (any n <= 16).
// Generalises n9_selection/src/recover_sel.py.  Class visits = maximal runs of weight-1 steps; moving letter of a
// weight-2 step = first letter of the last window before it.  Per loop L (restriction to the K old letters):
// z-moving weight-2 transitions by s-gap (repair slices), weight-3 exits/entries.  Full-row states are fixed by
// propagating the step from the exactly determined non-full rows (fallback: entry heuristic of the n=9 tool).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <array>
#include <map>
#include <unordered_map>
#include <string>
#include <algorithm>
using namespace std;
static int n, K;
static vector<uint8_t> W;
struct Visit { uint32_t a, b; };
static vector<Visit> vis;
static inline uint64_t code_of(const vector<int>& c) { // c: cyclic order starting with 0, K letters
  uint64_t r = 0; for (int i = 1; i < K; i++) r |= (uint64_t)c[i] << (4 * (i - 1)); return r; }
static vector<int> step(const vector<int>& x, int v) {
  vector<int> y;
  if (v == K) { for (int i = 1; i <= K - 2; i++) y.push_back(x[i]); y.push_back(x[0]); y.push_back(x[K - 1]); }
  else { for (int i = v + 1; i < K; i++) y.push_back(x[i]); for (int i = 0; i <= v - 2; i++) y.push_back(x[i]);
         y.push_back(x[v]); y.push_back(x[v - 1]); }
  return y; }
static vector<int> canon(const vector<int>& x) { int i = find(x.begin(), x.end(), 0) - x.begin();
  vector<int> y; for (int t = 0; t < K; t++) y.push_back(x[(i + t) % K]); return y; }
struct Res { long ok = 0, bad = 0, Q = 0, D = 0, fixed = 0; unordered_map<uint64_t, pair<vector<int>, int>> sel;
  vector<uint64_t> tz; map<int, long> byv; vector<uint64_t> badl; };
static Res analyse(int s, int z, const int* relab) {
  // per visit info
  unordered_map<uint64_t, int> idx; vector<vector<int>> loops;
  vector<int> vl(vis.size()), vs(vis.size()), vz(vis.size());
  vector<int> cyc(n), old; old.reserve(K);
  for (size_t i = 0; i < vis.size(); i++) {
    uint32_t p = vis[i].a; old.clear();
    for (int t = 0; t < n; t++) cyc[t] = W[p + t];
    for (int t = 0; t < n; t++) if (relab[cyc[t]] >= 0) old.push_back(relab[cyc[t]]);
    vector<int> L = canon(old); uint64_t c = code_of(L);
    auto it = idx.find(c); int li;
    if (it == idx.end()) { li = loops.size(); idx[c] = li; loops.push_back(L); } else li = it->second;
    vl[i] = li;
    int is = find(cyc.begin(), cyc.end(), s) - cyc.begin(); int k = (is + 1) % n;
    while (relab[cyc[k]] < 0) k = (k + 1) % n; vs[i] = relab[cyc[k]];
    int iz = find(cyc.begin(), cyc.end(), z) - cyc.begin(); k = (iz + 1) % n;
    while (relab[cyc[k]] < 0) k = (k + 1) % n; vz[i] = relab[cyc[k]];
  }
  size_t NL = loops.size();
  vector<array<int, 16>> zm(NL), w3in(NL); for (auto& a : zm) a.fill(0); for (auto& a : w3in) a.fill(0);
  vector<int> w3out(NL, 0);
  for (size_t i = 0; i + 1 < vis.size(); i++) {
    int wg = vis[i + 1].a - vis[i].b; int L1 = vl[i], L2 = vl[i + 1];
    if (wg == 2 && L1 == L2) { int d = W[vis[i].b]; if (d == z && vs[i] == vs[i + 1]) zm[L1][vs[i]]++; }
    if (wg == 3) { if (L1 != L2) w3out[L1]++; w3in[L2][vs[i + 1]]++; }
  }
  Res r; vector<int> isfull(NL, 0);
  for (size_t li = 0; li < NL; li++) {
    const vector<int>& L = loops[li]; uint64_t c = code_of(L);
    vector<int> inR(K, 0); int nr = 0; for (int g = 0; g < K; g++) if (zm[li][g] >= 4) { inR[g] = 1; nr++; }
    if (nr == K) { r.sel[c] = {L, 0}; continue; }
    if (nr == 0) {
      if (w3out[li] <= 2) { r.sel[c] = {L, 0}; r.tz.push_back(c); continue; }
      int x0 = max_element(w3in[li].begin(), w3in[li].begin() + K) - w3in[li].begin();
      int i = find(L.begin(), L.end(), x0) - L.begin(); vector<int> x; for (int t = 0; t < K; t++) x.push_back(L[(i + t) % K]);
      r.sel[c] = {x, K}; isfull[li] = 1; continue; }
    int v = K - nr; vector<int> cand;
    for (int i = 0; i < K; i++) if (!inR[L[i]] && inR[L[(i + K - 1) % K]]) cand.push_back(i);
    if (cand.size() != 1) { r.bad++; r.badl.push_back(c); continue; }
    vector<int> x; for (int t = 0; t < K; t++) x.push_back(L[(cand[0] + t) % K]);
    bool okR = true; for (int t = v; t < K; t++) if (!inR[x[t]]) okR = false;
    if (!okR) { r.bad++; r.badl.push_back(c); continue; }
    r.sel[c] = {x, v};
  }
  // propagate full-row states from non-full rows
  for (auto& kv : r.sel) {
    auto& xv = kv.second; if (xv.second == 0 || xv.second == K) continue;
    vector<int> y = step(xv.first, xv.second);
    for (int guard = 0; guard < 100000; guard++) {
      uint64_t c = code_of(canon(y)); auto it = r.sel.find(c); if (it == r.sel.end()) break;
      if (it->second.second != K) break;
      if (it->second.first != y) { it->second.first = y; r.fixed++; }
      y = step(y, K);
    }
  }
  for (auto& kv : r.sel) {
    auto& xv = kv.second; r.byv[xv.second]++;
    if (xv.second == 0) { r.D++; continue; }
    r.Q += K - xv.second;
    vector<int> y = step(xv.first, xv.second); auto it = r.sel.find(code_of(canon(y)));
    if (it != r.sel.end() && it->second.first == y && it->second.second > 0) r.ok++; else { r.bad++; r.badl.push_back(kv.first); }
  }
  fprintf(stderr, "s=%d z=%d loops seen %zu: ok %ld bad %ld Q %ld D %ld tz %zu fullfixed %ld\n", s, z, NL, r.ok, r.bad, r.Q, r.D, r.tz.size(), r.fixed);
  return r;
}
int main(int argc, char** argv) {
  if (argc < 6) { fprintf(stderr, "usage: recover N WORD OUTSEL OUTTZ OUTMAP\n"); return 1; }
  n = atoi(argv[1]); K = n - 2;
  { FILE* f = fopen(argv[2], "rb"); int ch; W.reserve(1 << 26);
    while ((ch = fgetc(f)) != EOF) { if (ch >= '0' && ch <= '9') W.push_back(ch - '0'); else if (ch >= 'A' && ch <= 'F') W.push_back(ch - 'A' + 10); else if (ch >= 'a' && ch <= 'f') W.push_back(ch - 'a' + 10); }
    fclose(f); }
  size_t N = W.size(); fprintf(stderr, "length %zu\n", N);
  int cnt[16] = {0}, distinct = 0; long st = -1, prev = -1;
  for (size_t p = 0; p + n <= N; p++) {
    if (p == 0) { for (int t = 0; t < n; t++) if (cnt[W[t]]++ == 0) distinct++; }
    else { if (--cnt[W[p - 1]] == 0) distinct--; if (cnt[W[p + n - 1]]++ == 0) distinct++; }
    if (distinct == n) { if (prev >= 0 && (long)p - prev == 1) prev = p; else { if (prev >= 0) vis.push_back({(uint32_t)st, (uint32_t)prev}); st = p; prev = p; } }
  }
  vis.push_back({(uint32_t)st, (uint32_t)prev});
  map<int, long> wh; long mv[16] = {0};
  for (size_t i = 0; i + 1 < vis.size(); i++) { int wg = vis[i + 1].a - vis[i].b; wh[wg]++; if (wg == 2) mv[W[vis[i].b]]++; }
  fprintf(stderr, "visits %zu; weights:", vis.size()); for (auto& kv : wh) fprintf(stderr, " %d:%ld", kv.first, kv.second); fprintf(stderr, "\nmoving letters:");
  for (int d = 0; d < n; d++) fprintf(stderr, " %d:%ld", d, mv[d]); fprintf(stderr, "\n");
  int l1 = -1, l2 = -1; for (int d = 0; d < n; d++) { if (l1 < 0 || mv[d] > mv[l1]) { l2 = l1; l1 = d; } else if (l2 < 0 || mv[d] > mv[l2]) l2 = d; }
  Res best; int bs = -1, bz = -1; int brel[16];
  for (int pass = 0; pass < 2; pass++) {
    int s = pass ? l2 : l1, z = pass ? l1 : l2; int relab[16]; int k = 0;
    for (int q = 0; q < 16; q++) relab[q] = -1;
    for (int q = 0; q < n; q++) if (q != s && q != z) relab[q] = k++;
    Res r = analyse(s, z, relab);
    if (bs < 0 || r.bad < best.bad) { best = std::move(r); bs = s; bz = z; memcpy(brel, relab, sizeof relab); }
  }
  const char* AL = "0123456789ABCDEF";
  fprintf(stderr, "chosen s=%d z=%d Q %ld D %ld bad %ld; rows by v:", bs, bz, best.Q, best.D, best.bad);
  for (auto& kv : best.byv) fprintf(stderr, " %d:%ld", kv.first, kv.second); fprintf(stderr, "\n");
  vector<pair<string, string>> lines;
  for (auto& kv : best.sel) { string a, L; for (int c : kv.second.first) a += AL[c]; for (int c : canon(kv.second.first)) L += AL[c];
    lines.push_back({L, a + " " + to_string(kv.second.second)}); }
  sort(lines.begin(), lines.end());
  FILE* f = fopen(argv[3], "w"); fprintf(f, "# selection recovered from %s: s=%d z=%d\n", argv[2], bs, bz);
  for (auto& l : lines) fprintf(f, "%s\n", l.second.c_str()); fclose(f);
  f = fopen(argv[4], "w"); vector<string> tzs;
  for (uint64_t c : best.tz) { string L = "0"; for (int i = 1; i < K; i++) L += AL[(c >> (4 * (i - 1))) & 15]; tzs.push_back(L); }
  sort(tzs.begin(), tzs.end()); for (auto& L : tzs) fprintf(f, "%s\n", L.c_str()); fclose(f);
  // map: word letters -> geng labels (old 0..K-1, s = K, z = K+1)
  f = fopen(argv[5], "w"); string from, to; for (int q = 0; q < n; q++) { from += AL[q]; to += AL[q == bs ? K : q == bz ? K + 1 : brel[q]]; }
  fprintf(f, "%s %s\n", from.c_str(), to.c_str()); fclose(f);
  fprintf(stderr, "bad loops listed: %zu (first 10):", best.badl.size());
  for (size_t i = 0; i < best.badl.size() && i < 10; i++) { string L = "0"; for (int j = 1; j < K; j++) L += AL[(best.badl[i] >> (4 * (j - 1))) & 15]; fprintf(stderr, " %s", L.c_str()); }
  fprintf(stderr, "\n");
}
