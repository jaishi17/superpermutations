// sel13.h (build13): selection loading, closed trails and their letters, after reimage13/src/spell13.cpp
// (Pantone completion with the slice rules of Halfar's geng.py, per-loop s/z roles, recover13b letter map; trail
// numbering = segs13b/spell13 numbering), plus 13-letter window helpers.
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <climits>
#include <vector>
#include <string>
#include <algorithm>
using namespace std;
namespace sel13 {
static int n, K, H;
static uint64_t FACT[17];
static uint32_t NL;
static vector<uint64_t> X; static vector<int8_t> V; static vector<uint8_t> ORI; static vector<int32_t> succ;
static int rel2word[16];
static const char* AL = "0123456789ABCDEF";
static inline void canon(const int* x, int* y) { int i = 0; while (x[i] != 0) i++; for (int t = 0; t < K; t++) y[t] = x[(i + t) % K]; }
static inline uint32_t lrank(const int* L) {
  uint32_t used = 0; uint64_t r = 0;
  for (int j = 1; j < K; j++) { int c = L[j]; int smaller = (c - 1) - __builtin_popcount(used & ((1u << c) - 2)); r += (uint64_t)smaller * FACT[K - 1 - j]; used |= 1u << c; }
  return (uint32_t)r; }
static inline uint64_t xcode(const int* x) { uint64_t r = 0; for (int i = 0; i < K; i++) r |= (uint64_t)x[i] << (4 * i); return r; }
static inline void xdecode(uint64_t c, int* x) { for (int i = 0; i < K; i++) x[i] = (c >> (4 * i)) & 15; }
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
static inline int val(int ch) { if (ch >= '0' && ch <= '9') return ch - '0'; if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10; return -1; }
struct Trail { int kind; int ref; uint32_t r0; int j0; int64_t R; int64_t nsl; int flip; };
static vector<Trail> TR;
struct Slice { int b[16]; int d; int c; uint32_t r; int j; int k; };
template <class F> static void for_slices(int t, F f) {
  const int S = K, Z = K + 1;
  Slice s;
  const Trail& T = TR[t];
  if (T.kind == 0) {
    int x0[16], x[16]; xdecode(X[T.r0], x0); canon(x0, x);
    for (int i = 0; i < K; i++) {
      for (int q = 0; q < K; q++) s.b[q] = x[(i + q) % K];
      s.b[K] = S; s.d = Z; s.c = K + 1; s.r = T.r0; s.j = 0; s.k = i;
      if (!f(s)) return;
    }
    return;
  }
  uint32_t r = T.r0; int j = T.j0;
  do {
    int x[16]; xdecode(X[r], x); int v = V[r];
    auto I = [&](int q, int k) { int m = 0; for (int p = 0; p < K; p++) { if (p == q) s.b[m++] = Z; s.b[m++] = x[p]; } if (q == K) s.b[m++] = Z;
      s.d = S; s.c = v + (q < v ? 1 : 0); s.r = r; s.j = j; s.k = k; return f(s); };
    auto Rp = [&](int i, int k) { for (int q = 0; q < K; q++) s.b[q] = x[(i + q) % K]; s.b[K] = S; s.d = Z; s.c = K + 1; s.r = r; s.j = j; s.k = k; return f(s); };
    if (v == K) { if (j == 0) { if (!I(0, 0)) return; if (!I(K - 1, 1)) return; } else { if (!I(j, 0)) return; } }
    else if (j != v) { if (!I(j, 0)) return; }
    else { int k = 0; if (!I(v, k++)) return; for (int i = v; i < K; i++) if (!Rp(i, k++)) return; if (!I(K - 1, k++)) return; }
    j = portmap(v, j); r = succ[r];
  } while (!(r == T.r0 && j == T.j0));
}
static inline int slice_letters(const Slice& s, int flip, int* out) {
  int b[16]; int d = s.d;
  for (int q = 0; q < n - 1; q++) b[q] = s.b[q];
  int m = 0;
  for (int q = 0; q < n - 1; q++) out[m++] = b[q];
  out[m++] = d;
  for (int q = 0; q < n - 1; q++) out[m++] = b[q];
  for (int t = 0; t < s.c - 1; t++) { out[m++] = b[t]; out[m++] = d; for (int q = 0; q < n - 1; q++) out[m++] = b[(t + 1 + q) % (n - 1)]; }
  int len = (n + 1) * s.c + 1;
  const int S = K, Z = K + 1;
  for (int q = 0; q < len; q++) { int c = out[q]; if (flip) { if (c == S) c = Z; else if (c == Z) c = S; } out[q] = rel2word[c]; }
  return len;
}
// cyclic letters of trail t into L (R letters)
static void spell(int t, vector<uint8_t>& L) {
  L.clear(); L.reserve(TR[t].R); int buf[256];
  for_slices(t, [&](const Slice& s) { int m = slice_letters(s, TR[t].flip, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); return true; });
}
// load selection + build trails; returns 0 on success
static int load(int nn, const char* sel, const char* map, const char* orient, bool quiet = false) {
  n = nn; K = n - 2; H = n - 3; FACT[0] = 1; for (int i = 1; i <= 16; i++) FACT[i] = FACT[i - 1] * i;
  NL = (uint32_t)FACT[K - 1];
  { FILE* f = fopen(map, "r"); char a[64], b[64]; if (!f || fscanf(f, "%63s %63s", a, b) != 2) { fprintf(stderr, "map\n"); return 2; } fclose(f);
    for (int i = 0; a[i]; i++) rel2word[val(b[i])] = val(a[i]); }
  ORI.assign(NL, 0);
  { FILE* f = fopen(orient, "rb"); if (!f || fread(ORI.data(), 1, NL, f) != NL) { fprintf(stderr, "orient file\n"); return 2; } fclose(f); }
  X.assign(NL, 0); V.assign(NL, -1);
  { FILE* f = fopen(sel, "r"); char line[256]; size_t cnt = 0;
    if (!f) { fprintf(stderr, "sel\n"); return 2; }
    while (fgets(line, sizeof line, f)) { if (line[0] == '#') continue; char xs[64]; int v; if (sscanf(line, "%63s %d", xs, &v) != 2) continue;
      int x[16], y[16]; for (int i = 0; i < K; i++) x[i] = val(xs[i]); canon(x, y); uint32_t r = lrank(y); if (V[r] >= 0) { fprintf(stderr, "loop twice\n"); return 3; } X[r] = xcode(x); V[r] = v; cnt++; }
    fclose(f); if (cnt != NL) { fprintf(stderr, "selection incomplete %zu\n", cnt); return 3; } }
  succ.assign(NL, -1);
  for (uint32_t r = 0; r < NL; r++) { if (V[r] == 0) continue; int x[16], y[16], c[16]; xdecode(X[r], x); gstep(x, V[r], y); canon(y, c);
    uint32_t s = lrank(c); if (V[s] <= 0 || X[s] != xcode(y)) { fprintf(stderr, "unbalanced at %u\n", r); return 3; } succ[r] = s; }
  TR.clear();
  vector<int32_t> walkid(NL, -1); vector<uint64_t> used(((size_t)NL * (K - 1) + 63) / 64, 0);
  auto isused = [&](uint32_t r, int j) { size_t q = (size_t)r * (K - 1) + j; return (used[q >> 6] >> (q & 63)) & 1; };
  auto setused = [&](uint32_t r, int j) { size_t q = (size_t)r * (K - 1) + j; used[q >> 6] |= 1ULL << (q & 63); };
  for (uint32_t r = 0; r < NL; r++) if (V[r] == 0) { Trail T; T.kind = 0; T.ref = r; T.r0 = r; T.j0 = 0; T.nsl = K; T.R = (int64_t)K * ((n + 1) * (K + 1) + 1); T.flip = ORI[r]; TR.push_back(T); }
  int nw = 0;
  for (uint32_t r0 = 0; r0 < NL; r0++) {
    if (V[r0] == 0 || walkid[r0] >= 0) continue;
    int w = nw++; uint32_t r = r0; do { walkid[r] = w; if (ORI[r] != ORI[r0]) { fprintf(stderr, "walk %d with two orientations\n", w); return 3; } r = succ[r]; } while (r != r0);
    for (int j0 = 0; j0 < K - 1; j0++) {
      if (isused(r0, j0)) continue;
      Trail T; T.kind = 1; T.ref = w; T.r0 = r0; T.j0 = j0; T.flip = ORI[r0];
      int64_t cls = 0, sl = 0; uint32_t rr = r0; int j = j0;
      while (!isused(rr, j)) {
        setused(rr, j); int v = V[rr];
        if (v == K) cls += (j == 0) ? 2 * (K + 1) : (K + 1);
        else if (j == v) cls += v + (int64_t)(K - v) * (K + 1) + v;
        else cls += v + (j < v ? 1 : 0);
        sl += (v == K) ? (j == 0 ? 2 : 1) : (j == v ? 2 + (K - v) : 1);
        j = portmap(v, j); rr = succ[rr];
      }
      T.nsl = sl; T.R = (n + 1) * cls + sl; TR.push_back(T);
    }
  }
  if (!quiet) fprintf(stderr, "walks %d trails %zu\n", nw, TR.size());
  return 0;
}
// ---- 13-letter windows: letter 0 in the top nibble
typedef uint64_t W13;
static const W13 M52 = (1ULL << 52) - 1;
static inline int maxov(W13 E, W13 S) { for (int L = 12; L >= 1; L--) { W13 m = (1ULL << (4 * L)) - 1; if ((E & m) == (S >> (4 * (13 - L)))) return L; } return 0; }
static inline int jw(W13 E, W13 S) { return 13 - maxov(E, S); }
static inline bool isperm(W13 c) { int seen = 0; for (int i = 0; i < 13; i++) { int x = (c >> (4 * i)) & 15; if (x > 12 || (seen >> x & 1)) return false; seen |= 1 << x; } return true; }
static inline uint64_t prank(W13 c) { uint32_t used = 0; uint64_t r = 0;
  for (int i = 0; i < 13; i++) { int x = (c >> (4 * (12 - i))) & 15; int smaller = x - __builtin_popcount(used & ((1u << x) - 1)); r = r * (13 - i) + smaller; used |= 1u << x; } return r; }
static W13 parsew(const char* s) { W13 c = 0; for (int i = 0; i < 13; i++) c = (c << 4) | (W13)val(s[i]); return c; }
static string wstr(W13 c) { string s(13, '?'); for (int i = 0; i < 13; i++) s[i] = AL[(c >> (4 * (12 - i))) & 15]; return s; }
template <class F> static void arrangements(int* a, int w, F f) { sort(a, a + w); do { W13 c = 0; for (int q = 0; q < w; q++) c = (c << 4) | (W13)a[q]; f(c); } while (next_permutation(a, a + w)); }
// successors S of E with junction weight exactly w (S = E[w:] + arrangement of E[:w]), w >= 2
template <class F> static void succ_w(W13 E, int w, F f) { int a[16]; W13 rest = E & ((1ULL << (4 * (13 - w))) - 1); for (int q = 0; q < w; q++) a[q] = (E >> (4 * (12 - q))) & 15;
  arrangements(a, w, [&](W13 arr) { f((rest << (4 * w)) | arr); }); }
// predecessors E of S with junction weight exactly w (E = arrangement of S[13-w:] + S[:13-w])
template <class F> static void pred_w(W13 S, int w, F f) { int a[16]; W13 pre = S >> (4 * w); for (int q = 0; q < w; q++) a[q] = (S >> (4 * (w - 1 - q))) & 15;
  arrangements(a, w, [&](W13 arr) { f((arr << (4 * (13 - w))) | pre); }); }
// cyclic window of a letter array
static inline W13 cwin(const uint8_t* L, int64_t R, int64_t p) { p %= R; if (p < 0) p += R; W13 c = 0; for (int q = 0; q < 13; q++) { c = (c << 4) | L[p]; if (++p == R) p = 0; } return c; }
}  // namespace sel13
