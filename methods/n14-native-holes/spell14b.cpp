// spell14b = spell14 + mode walkof (n14design).  spell14 = spell13b for n = 14 scale (n14design): (1) locate uses hash maps window -> segments instead of a scan over
// all segments of the trail per window; (2) Cursor::init uses per-trail checkpoints (every 2^20 letters, built on first
// use) instead of walking the trail from its start.  Otherwise identical to spell13b.
// spell13b N SEL MAP ORIENT MODE ARGS...   (build13 copy of reimage13/src/spell13.cpp; align fixes: the literal tail of a
// region now loads the word as it reads (it read stale ring-buffer letters past the loaded part), and the last region
// ends at the optional WORDLEN argument instead of loading the whole rest of the word into the 4 M ring)
// spell13 N SEL MAP ORIENT MODE ARGS...   (reimage13)
// Spells the closed trails of a selection (Pantone's completion with the rules of Halfar's geng.py: inserted slices
// (ins(x,z,j), s, v+[j<v]), repair slices (rot(x,i)+s, z, K+1), port_path, port rule), with per-loop letter roles
// (ORIENT: one byte per loop rank, 1 = s and z exchanged in the word) and the letter map of recover13b (MAP: line
// "wordletters relabelled"). Trails are numbered exactly as segs13b numbers them: first the loops without a row in
// loop-rank order, then the walks in the order of their smallest loop rank r0, each walk's trails by the first port
// j0 = 0 .. K-2 at r0 not yet used. Offset 0 of a walk trail = first slice of port_path(r0, j0); of a small trail =
// repair slice i = 0 of the loop's rotation that starts with letter 0.
// Modes:
//   info OUT              trail table: t kind ref r0 j0 R slices flip
//   locate SEGS OUT       for each segment of a segs13b .segs file: every offset of its first window in its trail's
//                         cyclic word (word letters), the check of its last window at offset + (last - first), and the
//                         slice of the first window (loop rank r, port j, k-th slice of the port path, delta)
//   build PLAN            PLAN lines "t a l": l letters of trail t from offset a (cyclic) -> stdout, concatenated
//                         without overlap and without a newline; length and SHA-256 to stderr
//   options TRAILS OUT    every cut of the listed trails (one id per line): start g startkey endkey (g = weight of
//                         the step into the window at start, 1..3; keys = h = n-3 letters, word letters)
//   findpos QUERIES OUT   lines "r j k delta" -> "r j k delta t offset" (offset of that slice + delta in its trail)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <climits>
#include <vector>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <map>
#include <unordered_set>
#include <set>
#include <queue>
#include <array>
using namespace std;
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
struct CkPt { int64_t off; uint32_t r; int j, k; };
static std::unordered_map<int, std::vector<CkPt>> CKP;

struct Slice { int b[16]; int d; int c; uint32_t r; int j; int k; };
// slices of trail t in order; f(const Slice&) returns false to stop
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
// letters of a slice (word letter values), (n+1)c+1 of them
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
static inline int64_t slice_len(const Slice& s) { return (int64_t)(n + 1) * s.c + 1; }

// ---- SHA-256 (as in tools/detour_encode.cpp)
struct Sha256 {
  uint32_t h[8]; uint64_t len = 0; unsigned char buf[64]; size_t bl = 0;
  static uint32_t rotr(uint32_t x, int r) { return (x >> r) | (x << (32 - r)); }
  Sha256() { const uint32_t iv[8] = {0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19}; memcpy(h, iv, sizeof h); }
  void block(const unsigned char* p) {
    static const uint32_t k[64] = {
      0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
      0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
      0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
      0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
    uint32_t w[64];
    for (int i = 0; i < 16; i++) w[i] = (uint32_t)p[4*i] << 24 | (uint32_t)p[4*i+1] << 16 | (uint32_t)p[4*i+2] << 8 | p[4*i+3];
    for (int i = 16; i < 64; i++) { uint32_t s0 = rotr(w[i-15],7) ^ rotr(w[i-15],18) ^ (w[i-15] >> 3); uint32_t s1 = rotr(w[i-2],17) ^ rotr(w[i-2],19) ^ (w[i-2] >> 10); w[i] = w[i-16] + s0 + w[i-7] + s1; }
    uint32_t a=h[0],b=h[1],c=h[2],d=h[3],e=h[4],f=h[5],g=h[6],hh=h[7];
    for (int i = 0; i < 64; i++) { uint32_t S1 = rotr(e,6)^rotr(e,11)^rotr(e,25); uint32_t ch = (e&f)^(~e&g); uint32_t t1 = hh+S1+ch+k[i]+w[i]; uint32_t S0 = rotr(a,2)^rotr(a,13)^rotr(a,22); uint32_t mj = (a&b)^(a&c)^(b&c); uint32_t t2 = S0+mj; hh=g; g=f; f=e; e=d+t1; d=c; c=b; b=a; a=t1+t2; }
    h[0]+=a; h[1]+=b; h[2]+=c; h[3]+=d; h[4]+=e; h[5]+=f; h[6]+=g; h[7]+=hh;
  }
  void update(const unsigned char* p, size_t nn) { len += nn; while (nn) { size_t t = 64 - bl; if (t > nn) t = nn; memcpy(buf + bl, p, t); bl += t; p += t; nn -= t; if (bl == 64) { block(buf); bl = 0; } } }
  void final(unsigned char out32[32]) {
    uint64_t bits = len * 8; unsigned char pad = 0x80; update(&pad, 1); unsigned char z = 0;
    while (bl != 56) update(&z, 1);
    unsigned char lb[8]; for (int i = 0; i < 8; i++) lb[i] = (unsigned char)(bits >> (56 - 8 * i));
    update(lb, 8);
    for (int i = 0; i < 8; i++) { out32[4*i] = h[i] >> 24; out32[4*i+1] = h[i] >> 16; out32[4*i+2] = h[i] >> 8; out32[4*i+3] = h[i]; }
  }
};

// ---- pull-style cursor over the cyclic word of a trail
static inline int npath(uint32_t r, int j) { int v = V[r]; if (v == K) return j == 0 ? 2 : 1; if (j != v) return 1; return 2 + (K - v); }
static void make_slice(int kind, uint32_t r, int j, int k, Slice& s) {
  const int S = K, Z = K + 1;
  int x0[16], x[16]; xdecode(X[r], x0);
  if (kind == 0) { canon(x0, x); for (int q = 0; q < K; q++) s.b[q] = x[(k + q) % K]; s.b[K] = S; s.d = Z; s.c = K + 1; s.r = r; s.j = 0; s.k = k; return; }
  for (int q = 0; q < K; q++) x[q] = x0[q];
  int v = V[r];
  auto I = [&](int q) { int m = 0; for (int p = 0; p < K; p++) { if (p == q) s.b[m++] = Z; s.b[m++] = x[p]; } s.d = S; s.c = v + (q < v ? 1 : 0); };
  auto Rp = [&](int i) { for (int q = 0; q < K; q++) s.b[q] = x[(i + q) % K]; s.b[K] = S; s.d = Z; s.c = K + 1; };
  if (v == K) { if (j == 0) I(k == 0 ? 0 : K - 1); else I(j); }
  else if (j != v) I(j);
  else { if (k == 0) I(v); else if (k <= K - v) Rp(v + k - 1); else I(K - 1); }
  s.r = r; s.j = j; s.k = k;
}
struct Cursor {
  int t, kind, flip; uint32_t r; int j, k; int buf[256]; int len, pos; int64_t off;  // off = trail offset of buf[pos]
  void load() { Slice s; make_slice(kind, r, j, k, s); len = slice_letters(s, flip, buf); pos = 0; }
  void adv_slice() {
    if (kind == 0) { k = (k + 1) % K; return; }
    if (++k == npath(r, j)) { int v = V[r]; j = portmap(v, j); r = succ[r]; k = 0; }
  }
  void init(int tt, int64_t a) {
    t = tt; const Trail& T = TR[t]; kind = T.kind; flip = T.flip; r = T.r0; j = T.j0; k = 0;
    a %= T.R; if (a < 0) a += T.R;
    int64_t o = 0;
    if (T.R > (1LL << 22)) {
      auto it = CKP.find(t);
      if (it == CKP.end()) {   // build checkpoints once: slice starts every >= 2^20 letters
        std::vector<CkPt> v; int64_t oo = 0, nextck = 0; uint32_t rr = r; int jj = j, kk = k;
        Cursor tmp; tmp.t = t; tmp.kind = kind; tmp.flip = flip; tmp.r = rr; tmp.j = jj; tmp.k = kk;
        while (oo < T.R) { if (oo >= nextck) { v.push_back({oo, tmp.r, tmp.j, tmp.k}); nextck = oo + (1LL << 20); }
          Slice s; make_slice(kind, tmp.r, tmp.j, tmp.k, s); oo += slice_len(s); tmp.adv_slice(); }
        it = CKP.emplace(t, std::move(v)).first;
        fprintf(stderr, "checkpoints for trail %d: %zu\n", t, it->second.size());
      }
      auto& v = it->second; size_t lo = 0, hi = v.size();
      while (hi - lo > 1) { size_t mid = (lo + hi) / 2; if (v[mid].off <= a) lo = mid; else hi = mid; }
      o = v[lo].off; r = v[lo].r; j = v[lo].j; k = v[lo].k;
    }
    while (true) { Slice s; make_slice(kind, r, j, k, s); int64_t sl = slice_len(s); if (o + sl > a) break; o += sl; adv_slice(); }
    load(); pos = (int)(a - o); off = a;
  }
  int peek() const { return buf[pos]; }
  void next() { if (++pos == len) { adv_slice(); load(); } if (++off == TR[t].R) off = 0; }
};

// cyclic letters of trail t: a callback per letter run.  emit(t, a, l, sink): l letters from offset a, wrapping.
template <class Sink> static void emit(int t, int64_t a, int64_t l, Sink& sink) {
  const Trail& T = TR[t];
  a %= T.R; if (a < 0) a += T.R;
  int buf[256];
  while (l > 0) {
    int64_t off = 0;
    bool done = false;
    for_slices(t, [&](const Slice& s) {
      int64_t sl = slice_len(s);
      if (off + sl <= a) { off += sl; return true; }
      int m = slice_letters(s, T.flip, buf);
      int64_t from = a - off; if (from < 0) from = 0;
      int64_t take = m - from; if (take > l) take = l;
      sink(buf + from, (int)take);
      l -= take; off += sl; a = off;
      if (l == 0) { done = true; return false; }
      return true;
    });
    if (done) break;
    a = 0;  // wrap to the start of the cyclic word
  }
}

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage: spell13 N SEL MAP ORIENT MODE ARGS...\n"); return 1; }
  n = atoi(argv[1]); K = n - 2; H = n - 3; FACT[0] = 1; for (int i = 1; i <= 16; i++) FACT[i] = FACT[i - 1] * i;
  NL = (uint32_t)FACT[K - 1];
  { FILE* f = fopen(argv[3], "r"); char a[64], b[64]; if (!f || fscanf(f, "%63s %63s", a, b) != 2) { fprintf(stderr, "map\n"); return 2; } fclose(f);
    for (int i = 0; a[i]; i++) rel2word[val(b[i])] = val(a[i]); }
  ORI.assign(NL, 0);
  { FILE* f = fopen(argv[4], "rb"); if (!f || fread(ORI.data(), 1, NL, f) != NL) { fprintf(stderr, "orient file\n"); return 2; } fclose(f); }
  X.assign(NL, 0); V.assign(NL, -1);
  { FILE* f = fopen(argv[2], "r"); char line[256]; size_t cnt = 0;
    if (!f) { fprintf(stderr, "sel\n"); return 2; }
    while (fgets(line, sizeof line, f)) { if (line[0] == '#') continue; char xs[64]; int v; if (sscanf(line, "%63s %d", xs, &v) != 2) continue;
      int x[16], y[16]; for (int i = 0; i < K; i++) x[i] = val(xs[i]); canon(x, y); uint32_t r = lrank(y); if (V[r] >= 0) { fprintf(stderr, "loop twice\n"); return 3; } X[r] = xcode(x); V[r] = v; cnt++; }
    fclose(f); if (cnt != NL) { fprintf(stderr, "selection incomplete %zu\n", cnt); return 3; } }
  succ.assign(NL, -1);
  for (uint32_t r = 0; r < NL; r++) { if (V[r] == 0) continue; int x[16], y[16], c[16]; xdecode(X[r], x); gstep(x, V[r], y); canon(y, c);
    uint32_t s = lrank(c); if (V[s] <= 0 || X[s] != xcode(y)) { fprintf(stderr, "unbalanced at %u\n", r); return 3; } succ[r] = s; }
  // trails (segs13b numbering)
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
  fprintf(stderr, "walks %d trails %zu\n", nw, TR.size());
  string mode = argv[5];
  if (mode == "fillopt") {
    // fillopt FILL OUT [WMAX] [MOVES]: one native fill (FILL = its loop ranks).  Pieces = the small trails of its loops
    // without a row + the trails of the walks that lie inside the fill.  Carrier zones = for every loop y outside the
    // fill with a row that differs from a fill loop by moving one letter by <= MOVES places, and every port j: the
    // last slice of the predecessor (loop, port), the slices of (y, j), the first slice of the successor (loop, port).
    // Greedy cheapest insertion (nesting allowed): a slot = two consecutive permutation windows E, S of the current
    // material (weight w_s = distance, or junction weight); inserting piece x cut before its permutation window p
    // (S_x = W[p], E_x = W[p - g], g = distance back to the previous permutation window) costs
    // delta = w(E, S_x) + w(E_x, S) - g - w_s letters beyond the piece's R letters.
    int WMAX = argc > 8 ? atoi(argv[8]) : 6, MOVES = argc > 9 ? atoi(argv[9]) : 2;
    vector<uint32_t> F; { FILE* f = fopen(argv[6], "r"); unsigned r; while (fscanf(f, "%u", &r) == 1) F.push_back(r); fclose(f); }
    unordered_set<uint32_t> FS(F.begin(), F.end());
    vector<int> wfirst(nw, -1), wcount(nw, 0);
    for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 1) { int w = TR[t].ref; if (wfirst[w] < 0) wfirst[w] = (int)t; wcount[w]++; }
    unordered_map<uint32_t, int> hole; for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 0) hole[TR[t].r0] = (int)t;
    vector<int> ptr; set<int> walks; int nholes = 0;
    for (uint32_t r : F) { if (V[r] == 0) { ptr.push_back(hole[r]); nholes++; } else walks.insert(walkid[r]); }
    int nwalkin = 0, nwalkout = 0;
    for (int w : walks) { uint32_t r0 = TR[wfirst[w]].r0, r = r0; bool in = true; long len = 0; do { if (!FS.count(r)) in = false; r = succ[r]; len++; } while (r != r0);
      if (!in) { nwalkout++; fprintf(stderr, "walk %d (%ld loops) leaves the fill\n", w, len); continue; }
      nwalkin++; for (int q = 0; q < wcount[w]; q++) ptr.push_back(wfirst[w] + q); }
    fprintf(stderr, "fill loops %zu: holes %d, walks inside %d (outside %d), pieces %zu\n", F.size(), nholes, nwalkin, nwalkout, ptr.size());
    // piece letters
    vector<vector<uint8_t>> PL(ptr.size());
    for (size_t i = 0; i < ptr.size(); i++) { auto& L = PL[i]; L.reserve(TR[ptr[i]].R); auto sink = [&](const int* b, int m) { for (int q = 0; q < m; q++) L.push_back((uint8_t)b[q]); }; emit(ptr[i], 0, TR[ptr[i]].R, sink); }
    // carrier zones
    vector<int32_t> pred(NL, -1); for (uint32_t r = 0; r < NL; r++) if (V[r] > 0) pred[succ[r]] = (int32_t)r;
    set<uint32_t> Y;
    for (uint32_t r : F) { int x0[16], x[16]; xdecode(X[r], x0); canon(x0, x);
      for (int p = 0; p < K; p++) for (int d = -MOVES; d <= MOVES; d++) { if (!d) continue; int y[16], c[16]; for (int q = 0; q < K; q++) y[q] = x[q];
        int sg = d > 0 ? 1 : -1; for (int st = 0; st < abs(d); st++) { int a = ((p + st * sg) % K + K) % K, b = ((p + (st + 1) * sg) % K + K) % K; swap(y[a], y[b]); }
        canon(y, c); uint32_t q = lrank(c); if (!FS.count(q) && V[q] > 0) Y.insert(q); } }
    vector<vector<uint8_t>> ZL; vector<pair<uint32_t,int>> Zid;
    int buf[256];
    for (uint32_t y : Y) for (int j = 0; j < K - 1; j++) {
      vector<uint8_t> L; int fl = ORI[y]; Slice s;
      int32_t pr = pred[y]; if (pr >= 0) { int jp = -1; for (int q = 0; q < K - 1; q++) if (portmap(V[pr], q) == j) jp = q;
        if (jp >= 0) { make_slice(1, pr, jp, npath(pr, jp) - 1, s); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); } }
      for (int k = 0; k < npath(y, j); k++) { make_slice(1, y, j, k, s); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); }
      { uint32_t sy = succ[y]; int js = portmap(V[y], j); make_slice(1, sy, js, 0, s); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); }
      ZL.push_back(L); Zid.push_back({y, j}); }
    fprintf(stderr, "carrier loops %zu, zones %zu\n", Y.size(), ZL.size());
    // windows: letter 0 in the top nibble
    auto win = [&](const vector<uint8_t>& L, int64_t p, bool cyc) -> uint64_t { int64_t R = L.size(); uint64_t c = 0;
      for (int q = 0; q < n; q++) { int64_t z = p + q; if (cyc) { z %= R; if (z < 0) z += R; } c = (c << 4) | L[z]; } return c; };
    auto isp = [&](uint64_t c) { int seen = 0; for (int i = 0; i < n; i++) { int x = (c >> (4 * i)) & 15; if (seen >> x & 1) return false; seen |= 1 << x; } return true; };
    auto maxovf = [&](uint64_t E, uint64_t S2) { for (int l = n - 1; l >= 1; l--) { uint64_t m = (1ULL << (4 * l)) - 1; if ((E & m) == (S2 >> (4 * (n - l)))) return l; } return 0; };
    auto jw = [&](uint64_t E, uint64_t S2) { return n - maxovf(E, S2); };
    struct Slot { uint64_t E, S; int w; bool alive; int owner; };   // owner: -1 carrier zone, -3 junction, else piece index
    vector<Slot> SL;
    const int DMAX = 14;
    auto keyE = [&](int w, uint64_t E) { return ((uint64_t)w << 56) | (E & ((1ULL << (4 * (n - w))) - 1)); };   // last n-w letters of E
    auto keyS = [&](int w, uint64_t S2) { return ((uint64_t)w << 56) | (S2 >> (4 * w)); };                       // first n-w letters of S
    // cuts of the pieces
    struct Cut { uint64_t S, E; int g; int64_t p; };
    vector<vector<Cut>> PC(ptr.size());
    for (size_t i = 0; i < ptr.size(); i++) { auto& L = PL[i]; int64_t R = L.size(); vector<int64_t> pw;
      for (int64_t p = 0; p < R; p++) if (isp(win(L, p, true))) pw.push_back(p);
      for (size_t k = 0; k < pw.size(); k++) { int64_t p = pw[k], q = k ? pw[k - 1] : pw.back() - R; PC[i].push_back({win(L, p, true), win(L, q, true), (int)(p - q), p}); } }
    unordered_map<uint64_t, vector<pair<int,int>>> CS, CE;   // entry side: keyS(w, S_x) ~ keyE(w, E_slot); exit side: keyE(w, E_x) ~ keyS(w, S_slot)
    for (size_t i = 0; i < ptr.size(); i++) for (size_t k = 0; k < PC[i].size(); k++) for (int q = 1; q <= WMAX; q++) {
      CS[keyS(q, PC[i][k].S)].push_back({(int)i, (int)k}); CE[keyE(q, PC[i][k].E)].push_back({(int)i, (int)k}); }
    struct Cand { int d; int slot; int cut; bool operator>(const Cand& o) const { return d > o.d; } };
    vector<priority_queue<Cand, vector<Cand>, greater<Cand>>> PQ(ptr.size());
    vector<char> placed(ptr.size(), 0);
    long noffers = 0;
    vector<pair<int, Cand>> tmpc;
    // a slot is stored only if some unplaced piece cut can go there with delta <= DMAX
    auto addslot = [&](uint64_t E, uint64_t S2, int w, int owner) {
      tmpc.clear();
      for (int q = 1; q <= WMAX; q++) {
        auto it = CS.find(keyE(q, E));
        if (it != CS.end()) for (auto& ik : it->second) { if (placed[ik.first]) continue; const Cut& c = PC[ik.first][ik.second];
          int d = jw(E, c.S) + jw(c.E, S2) - c.g - w; if (d <= DMAX) tmpc.push_back({ik.first, Cand{d, -1, ik.second}}); }
        auto jt = CE.find(keyS(q, S2));
        if (jt != CE.end()) for (auto& ik : jt->second) { if (placed[ik.first]) continue; const Cut& c = PC[ik.first][ik.second];
          int d = jw(E, c.S) + jw(c.E, S2) - c.g - w; if (d <= DMAX) tmpc.push_back({ik.first, Cand{d, -1, ik.second}}); }
      }
      if (tmpc.empty()) return -1;
      int id = (int)SL.size(); SL.push_back({E, S2, w, true, owner});
      for (auto& pc : tmpc) { pc.second.slot = id; PQ[pc.first].push(pc.second); noffers++; }
      return id; };
    { size_t zi = 0; for (auto& L : ZL) { int64_t last = -1; for (int64_t p = 0; p + n <= (int64_t)L.size(); p++) { uint64_t c = win(L, p, false); if (!isp(c)) continue;
        if (last >= 0) addslot(win(L, last, false), c, (int)(p - last), -1); last = p; }
        if (++zi % 20000 == 0) fprintf(stderr, "  zones %zu: slots %zu offers %ld\n", zi, SL.size(), noffers); } }
    fprintf(stderr, "initial carrier slots %zu, offers %ld\n", SL.size(), noffers);
    long total = 0, tot_h = 0, tot_b = 0; map<int, int> hist; int left = (int)ptr.size(); FILE* fo = fopen(argv[7], "w");
    int into_carrier = 0;
    while (left > 0) {
      int bi = -1; Cand bc{INT_MAX, -1, -1};
      for (size_t i = 0; i < ptr.size(); i++) { if (placed[i]) continue; auto& Q = PQ[i];
        while (!Q.empty() && !SL[Q.top().slot].alive) Q.pop();
        if (!Q.empty() && Q.top().d < bc.d) { bc = Q.top(); bi = (int)i; } }
      if (bi < 0) { fprintf(stderr, "no candidate for the %d remaining pieces within WMAX\n", left); break; }
      const Cut c = PC[bi][bc.cut]; Slot o = SL[bc.slot]; SL[bc.slot].alive = false;
      int owner = o.owner; if (owner == -1) into_carrier++;
      placed[bi] = 1; left--;
      { priority_queue<Cand, vector<Cand>, greater<Cand>> e; swap(PQ[bi], e); }
      addslot(o.E, c.S, jw(o.E, c.S), -3); addslot(c.E, o.S, jw(c.E, o.S), -3);
      { size_t k0 = bc.cut, m = PC[bi].size();
        for (size_t z = 1; z < m; z++) { const Cut& x1 = PC[bi][(k0 + z - 1) % m]; const Cut& x2 = PC[bi][(k0 + z) % m]; addslot(x1.S, x2.S, x2.g, bi); } }
      total += bc.d; hist[bc.d]++; if (TR[ptr[bi]].kind == 0) tot_h += bc.d; else tot_b += bc.d;
      fprintf(fo, "%d trail %d kind %d R %lld cut %lld g %d delta %d slot_w %d into %s\n", bi, ptr[bi], TR[ptr[bi]].kind, (long long)TR[ptr[bi]].R, (long long)c.p, c.g, bc.d, o.w,
              owner == -1 ? "carrier" : owner == -3 ? "junction" : "piece");
      fflush(fo);
    }
    fclose(fo);
    fprintf(stderr, "fillopt: placed %zu of %zu, total delta %ld (holes %ld, walk trails %ld), into carrier zones %d; offers %ld; histogram:",
            ptr.size() - left, ptr.size(), total, tot_h, tot_b, into_carrier, noffers);
    for (auto& kv : hist) fprintf(stderr, " %d:%d", kv.first, kv.second); fprintf(stderr, "\n");
    return 0;
  }
  if (mode == "fillplace" || mode == "fillopt2" || mode == "fillturn") {
    // fillopt FILL OUT [WMAX] [MOVES]: one native fill (FILL = its loop ranks).  Pieces = the small trails of its loops
    // without a row + the trails of the walks that lie inside the fill.  Carrier zones = for every loop y outside the
    // fill with a row that differs from a fill loop by moving one letter by <= MOVES places, and every port j: the
    // last slice of the predecessor (loop, port), the slices of (y, j), the first slice of the successor (loop, port).
    // Greedy cheapest insertion (nesting allowed): a slot = two consecutive permutation windows E, S of the current
    // material (weight w_s = distance, or junction weight); inserting piece x cut before its permutation window p
    // (S_x = W[p], E_x = W[p - g], g = distance back to the previous permutation window) costs
    // delta = w(E, S_x) + w(E_x, S) - g - w_s letters beyond the piece's R letters.
    // fillplace FILL TURNS OUT [WMAX] [MOVES]: as fillopt, but (1) the walk trails first, (2) the holes turn by turn
    // (fillcover14.py: "mu C entry holes..."): a turn may use slots whose first window lies on a loop of its ring
    // (entry) and the slots made during the turn; (3) leftovers by the plain greedy.
    const char* TURNF = argv[7]; argv[7] = argv[8]; argc--; for (int q = 8; q < argc; q++) argv[q] = argv[q + 1];
    int WMAX = argc > 8 ? atoi(argv[8]) : 4, MOVES = argc > 9 ? atoi(argv[9]) : 2;
    vector<uint32_t> F; { FILE* f = fopen(argv[6], "r"); unsigned r; while (fscanf(f, "%u", &r) == 1) F.push_back(r); fclose(f); }
    unordered_set<uint32_t> FS(F.begin(), F.end());
    vector<int> wfirst(nw, -1), wcount(nw, 0);
    for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 1) { int w = TR[t].ref; if (wfirst[w] < 0) wfirst[w] = (int)t; wcount[w]++; }
    unordered_map<uint32_t, int> hole; for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 0) hole[TR[t].r0] = (int)t;
    vector<int> ptr; set<int> walks; int nholes = 0;
    for (uint32_t r : F) { if (V[r] == 0) { ptr.push_back(hole[r]); nholes++; } else walks.insert(walkid[r]); }
    int nwalkin = 0, nwalkout = 0;
    for (int w : walks) { uint32_t r0 = TR[wfirst[w]].r0, r = r0; bool in = true; long len = 0; do { if (!FS.count(r)) in = false; r = succ[r]; len++; } while (r != r0);
      if (!in) { nwalkout++; fprintf(stderr, "walk %d (%ld loops) leaves the fill\n", w, len); continue; }
      nwalkin++; for (int q = 0; q < wcount[w]; q++) ptr.push_back(wfirst[w] + q); }
    fprintf(stderr, "fill loops %zu: holes %d, walks inside %d (outside %d), pieces %zu\n", F.size(), nholes, nwalkin, nwalkout, ptr.size());
    // piece letters
    vector<vector<uint8_t>> PL(ptr.size());
    for (size_t i = 0; i < ptr.size(); i++) { auto& L = PL[i]; L.reserve(TR[ptr[i]].R); auto sink = [&](const int* b, int m) { for (int q = 0; q < m; q++) L.push_back((uint8_t)b[q]); }; emit(ptr[i], 0, TR[ptr[i]].R, sink); }
    // carrier zones
    vector<int32_t> pred(NL, -1); for (uint32_t r = 0; r < NL; r++) if (V[r] > 0) pred[succ[r]] = (int32_t)r;
    set<uint32_t> Y;
    for (uint32_t r : F) { int x0[16], x[16]; xdecode(X[r], x0); canon(x0, x);
      for (int p = 0; p < K; p++) for (int d = -MOVES; d <= MOVES; d++) { if (!d) continue; int y[16], c[16]; for (int q = 0; q < K; q++) y[q] = x[q];
        int sg = d > 0 ? 1 : -1; for (int st = 0; st < abs(d); st++) { int a = ((p + st * sg) % K + K) % K, b = ((p + (st + 1) * sg) % K + K) % K; swap(y[a], y[b]); }
        canon(y, c); uint32_t q = lrank(c); if (!FS.count(q) && V[q] > 0) Y.insert(q); } }
    vector<vector<uint8_t>> ZL; vector<pair<uint32_t,int>> Zid;
    int buf[256];
    for (uint32_t y : Y) for (int j = 0; j < K - 1; j++) {
      vector<uint8_t> L; int fl = ORI[y]; Slice s;
      int32_t pr = pred[y]; if (pr >= 0) { int jp = -1; for (int q = 0; q < K - 1; q++) if (portmap(V[pr], q) == j) jp = q;
        if (jp >= 0) { make_slice(1, pr, jp, npath(pr, jp) - 1, s); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); } }
      for (int k = 0; k < npath(y, j); k++) { make_slice(1, y, j, k, s); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); }
      { uint32_t sy = succ[y]; int js = portmap(V[y], j); make_slice(1, sy, js, 0, s); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); }
      ZL.push_back(L); Zid.push_back({y, j}); }
    fprintf(stderr, "carrier loops %zu, zones %zu\n", Y.size(), ZL.size());
    // windows: letter 0 in the top nibble
    auto win = [&](const vector<uint8_t>& L, int64_t p, bool cyc) -> uint64_t { int64_t R = L.size(); uint64_t c = 0;
      for (int q = 0; q < n; q++) { int64_t z = p + q; if (cyc) { z %= R; if (z < 0) z += R; } c = (c << 4) | L[z]; } return c; };
    auto isp = [&](uint64_t c) { int seen = 0; for (int i = 0; i < n; i++) { int x = (c >> (4 * i)) & 15; if (seen >> x & 1) return false; seen |= 1 << x; } return true; };
    auto maxovf = [&](uint64_t E, uint64_t S2) { for (int l = n - 1; l >= 1; l--) { uint64_t m = (1ULL << (4 * l)) - 1; if ((E & m) == (S2 >> (4 * (n - l)))) return l; } return 0; };
    auto jw = [&](uint64_t E, uint64_t S2) { return n - maxovf(E, S2); };
    struct Slot { uint64_t E, S; int w; bool alive; int owner; int turn; };   // owner: -1 carrier zone, -3 junction, else piece index
    vector<Slot> SL;
    const int DMAX = 14;
    auto keyE = [&](int w, uint64_t E) { return ((uint64_t)w << 56) | (E & ((1ULL << (4 * (n - w))) - 1)); };   // last n-w letters of E
    auto keyS = [&](int w, uint64_t S2) { return ((uint64_t)w << 56) | (S2 >> (4 * w)); };                       // first n-w letters of S
    // cuts of the pieces
    struct Cut { uint64_t S, E; int g; int64_t p; };
    vector<vector<Cut>> PC(ptr.size());
    for (size_t i = 0; i < ptr.size(); i++) { auto& L = PL[i]; int64_t R = L.size(); vector<int64_t> pw;
      for (int64_t p = 0; p < R; p++) if (isp(win(L, p, true))) pw.push_back(p);
      for (size_t k = 0; k < pw.size(); k++) { int64_t p = pw[k], q = k ? pw[k - 1] : pw.back() - R; PC[i].push_back({win(L, p, true), win(L, q, true), (int)(p - q), p}); } }
    unordered_map<uint64_t, vector<pair<int,int>>> CS, CE;   // entry side: keyS(w, S_x) ~ keyE(w, E_slot); exit side: keyE(w, E_x) ~ keyS(w, S_slot)
    for (size_t i = 0; i < ptr.size(); i++) for (size_t k = 0; k < PC[i].size(); k++) for (int q = 1; q <= WMAX; q++) {
      CS[keyS(q, PC[i][k].S)].push_back({(int)i, (int)k}); CE[keyE(q, PC[i][k].E)].push_back({(int)i, (int)k}); }
    struct Cand { int d; int slot; int cut; bool operator>(const Cand& o) const { return d > o.d; } };
    vector<vector<Cand>> OF(ptr.size()); int curturn = -1;
    vector<char> placed(ptr.size(), 0);
    long noffers = 0;
    vector<pair<int, Cand>> tmpc;
    // a slot is stored only if some unplaced piece cut can go there with delta <= DMAX
    vector<int>* tslots = nullptr;
    const bool keepint = (mode == "fillturn");   // fillturn: every internal slot (w >= 2) of a placed piece is kept
    auto addslot = [&](uint64_t E, uint64_t S2, int w, int owner, bool force = false, bool push = true) {
      tmpc.clear();
      for (int q = 1; q <= WMAX; q++) {
        auto it = CS.find(keyE(q, E));
        if (it != CS.end()) for (auto& ik : it->second) { if (placed[ik.first]) continue; const Cut& c = PC[ik.first][ik.second];
          int d = jw(E, c.S) + jw(c.E, S2) - c.g - w; if (d <= DMAX) tmpc.push_back({ik.first, Cand{d, -1, ik.second}}); }
        auto jt = CE.find(keyS(q, S2));
        if (jt != CE.end()) for (auto& ik : jt->second) { if (placed[ik.first]) continue; const Cut& c = PC[ik.first][ik.second];
          int d = jw(E, c.S) + jw(c.E, S2) - c.g - w; if (d <= DMAX) tmpc.push_back({ik.first, Cand{d, -1, ik.second}}); }
      }
      if (tmpc.empty() && !force) return -1;
      int id = (int)SL.size(); SL.push_back({E, S2, w, true, owner, curturn});
      if (force && push && tslots) tslots->push_back(id);
      for (auto& pc : tmpc) { pc.second.slot = id; OF[pc.first].push_back(pc.second); noffers++; }
      return id; };
    { size_t zi = 0; for (auto& L : ZL) { int64_t last = -1; for (int64_t p = 0; p + n <= (int64_t)L.size(); p++) { uint64_t c = win(L, p, false); if (!isp(c)) continue;
        if (last >= 0) addslot(win(L, last, false), c, (int)(p - last), -1); last = p; }
        if (++zi % 20000 == 0) fprintf(stderr, "  zones %zu: slots %zu offers %ld\n", zi, SL.size(), noffers); } }
    fprintf(stderr, "initial carrier slots %zu, offers %ld\n", SL.size(), noffers);
    const size_t ncarrier = SL.size();
    long total = 0, tot_h = 0, tot_b = 0; map<int, int> hist; int left = (int)ptr.size(); FILE* fo = fopen(argv[7], "w");
    int into_carrier = 0;
    // word letter -> selection letter
    int w2r[16]; for (int q = 0; q < 16; q++) w2r[q] = q; for (int q = 0; q < n; q++) w2r[rel2word[q]] = q;
    auto ringcode = [&](uint64_t E, int mu) -> uint64_t {   // cyclic order of the letters of E other than s, z, mu, from its smallest
      int a2[16], m2 = 0; for (int i = n - 1; i >= 0; i--) { int c = w2r[(E >> (4 * i)) & 15]; if (c == K || c == K + 1 || c == mu) continue; a2[m2++] = c; }
      if (m2 != K - 1) return ~0ULL; int i0 = 0; for (int q = 1; q < m2; q++) if (a2[q] < a2[i0]) i0 = q;
      uint64_t c = 0; for (int q = 0; q < m2; q++) c = (c << 4) | (uint64_t)a2[(i0 + q) % m2]; return c; };
    auto insert_piece = [&](int bi, const Cand& bc) {
      const Cut c = PC[bi][bc.cut]; Slot o = SL[bc.slot]; SL[bc.slot].alive = false;
      int owner = o.owner; if (owner == -1) into_carrier++;
      placed[bi] = 1; left--; vector<Cand>().swap(OF[bi]);
      addslot(o.E, c.S, jw(o.E, c.S), -3, tslots != nullptr); addslot(c.E, o.S, jw(c.E, o.S), -3, tslots != nullptr);
      { size_t k0 = bc.cut, m = PC[bi].size();
        for (size_t z = 1; z < m; z++) { const Cut& x1 = PC[bi][(k0 + z - 1) % m]; const Cut& x2 = PC[bi][(k0 + z) % m]; addslot(x1.S, x2.S, x2.g, bi, keepint && x2.g >= 2, false); } }
      total += bc.d; hist[bc.d]++; if (TR[ptr[bi]].kind == 0) tot_h += bc.d; else tot_b += bc.d;
      fprintf(fo, "%d trail %d kind %d R %lld cut %lld g %d delta %d slot_w %d into %s turn %d\n", bi, ptr[bi], TR[ptr[bi]].kind, (long long)TR[ptr[bi]].R, (long long)c.p, c.g, bc.d, o.w,
              owner == -1 ? "carrier" : owner == -3 ? "junction" : "piece", curturn);
    };
    // best offer of piece i among slots accepted by ok(slot)
    auto bestof = [&](int i, auto ok) { Cand b{INT_MAX, -1, -1}; for (const Cand& c : OF[i]) if (c.d < b.d && SL[c.slot].alive && ok(c.slot)) b = c; return b; };
    // phase 1: walk trails, plain greedy
    curturn = -2;
    while (true) {
      int bi = -1; Cand bc{INT_MAX, -1, -1};
      for (size_t i = 0; i < ptr.size(); i++) if (!placed[i] && TR[ptr[i]].kind == 1) { Cand c = bestof((int)i, [&](int) { return true; }); if (c.d < bc.d) { bc = c; bi = (int)i; } }
      if (bi < 0) break;
      insert_piece(bi, bc);
    }
    long phase1 = total; fprintf(stderr, "phase 1 (walk trails): delta %ld, into carrier %d\n", phase1, into_carrier);
    // phase 2: turns
    unordered_map<uint32_t, int> pidx; for (size_t i = 0; i < ptr.size(); i++) if (TR[ptr[i]].kind == 0) pidx[TR[ptr[i]].r0] = (int)i;
    FILE* ft = fopen(TURNF, "r"); char tl[8192]; int nturn = 0, nfall = 0; long phase2 = 0; map<long, int> thist;
    if (mode == "fillturn") {
      // phase 2' (fillturn): whole turns, exact.  A turn (mu, C, holes): members = mu inserted after C[g], g = 0..10;
      // member index of a window = index in C of the letter before mu (cyclically, s and z skipped).  A turn put into
      // slot (E0, S0, w_s) whose E0 lies on member g0 = its holes in forward order g0+1, g0+2, ... (cuts with g >= 2);
      // delta = [w(E0,S1)-g1] + sum [w(E_i,S_{i+1}) - g_{i+1}] + w(E_k,S0) - w_s, minimised over the cuts (DP).
      // Every round the turn with the cheapest slot is inserted, hole after hole into the exit junction.
      auto memidx = [&](uint64_t E, int mu, const int* Cl) -> int {
        int a2[16], m2 = 0; for (int i = n - 1; i >= 0; i--) { int c = w2r[(E >> (4 * i)) & 15]; if (c == K || c == K + 1) continue; a2[m2++] = c; }
        if (m2 != K) return -1; int m = -1; for (int q = 0; q < K; q++) if (a2[q] == mu) m = q; if (m < 0) return -1;
        int pr = a2[(m + K - 1) % K]; for (int g = 0; g < K - 1; g++) if (Cl[g] == pr) return g; return -1; };
      struct Turn { int mu; uint64_t Cc; int Cl[16]; vector<pair<int,int>> allh; int nact = -1; vector<int> hs, gi; vector<vector<int>> cu, L, M; vector<int> Mmin;
                    bool done = false; long bd = LONG_MAX; int bslot = -1, bstart = -1; size_t scanned = 0; };
      vector<Turn> TT;
      while (fgets(tl, sizeof tl, ft)) {
        char mus[8], Cs[64], ent[32]; int off = 0; if (sscanf(tl, "%7s %63s %31s %n", mus, Cs, ent, &off) < 3) continue;
        Turn T; T.mu = val(mus[0]); T.Cc = 0; for (int q = 0; Cs[q]; q++) { T.Cl[q] = val(Cs[q]); T.Cc = (T.Cc << 4) | (uint64_t)T.Cl[q]; }
        for (int g = 0; g < K - 1; g++) { int y[16], c2[16], m = 0; for (int q = 0; q < K - 1; q++) { y[m++] = T.Cl[q]; if (q == g) y[m++] = T.mu; }
          canon(y, c2); uint32_t r = lrank(c2); auto it = pidx.find(r); if (it != pidx.end()) T.allh.push_back({g, it->second}); }
        if (T.allh.empty()) continue;
        TT.push_back(std::move(T));
      }
      auto linkm = [&](int ia, const vector<int>& ca, int ib, const vector<int>& cb) {
        vector<int> Lm(ca.size() * cb.size());
        for (size_t x = 0; x < ca.size(); x++) { uint64_t E = PC[ia][ca[x]].E;
          for (size_t y = 0; y < cb.size(); y++) { const Cut& c = PC[ib][cb[y]]; Lm[x * cb.size() + y] = jw(E, c.S) - c.g; } }
        return Lm; };
      auto minplus = [&](const vector<int>& A, size_t ra, size_t ca, const vector<int>& B, size_t cb) {
        vector<int> C2(ra * cb, INT_MAX / 4);
        for (size_t i = 0; i < ra; i++) for (size_t k = 0; k < ca; k++) { int a = A[i * ca + k]; if (a >= INT_MAX / 4) continue; const int* Bk = &B[k * cb]; int* Ci = &C2[i * cb];
          for (size_t j = 0; j < cb; j++) { int v = a + Bk[j]; if (v < Ci[j]) Ci[j] = v; } }
        return C2; };
      auto prep = [&](Turn& T) {
        T.hs.clear(); T.gi.clear(); T.cu.clear(); T.L.clear(); T.M.clear(); T.Mmin.clear();
        for (auto& x : T.allh) if (!placed[x.second]) { T.hs.push_back(x.second); T.gi.push_back(x.first); vector<int> c;
          for (size_t k = 0; k < PC[x.second].size(); k++) if (PC[x.second][k].g >= 2) c.push_back((int)k); T.cu.push_back(c); }
        T.nact = (int)T.hs.size(); int k = T.nact; if (!k) return;
        for (int i = 0; i < k; i++) T.L.push_back(linkm(T.hs[i], T.cu[i], T.hs[(i + 1) % k], T.cu[(i + 1) % k]));
        T.M.resize(k); T.Mmin.assign(k, 0);
        if (k >= 2) for (int s0 = 0; s0 < k; s0++) {
          vector<int> A = T.L[s0]; size_t ra = T.cu[s0].size(), ca = T.cu[(s0 + 1) % k].size();
          for (int q = 1; q < k - 1; q++) { int i1 = (s0 + q) % k, i2 = (s0 + q + 1) % k; A = minplus(A, ra, ca, T.L[i1], T.cu[i2].size()); ca = T.cu[i2].size(); }
          T.M[s0] = A; T.Mmin[s0] = *min_element(A.begin(), A.end()); }
      };
      auto nunplaced = [&](const Turn& T) { int c = 0; for (auto& x : T.allh) if (!placed[x.second]) c++; return c; };
      for (auto& T : TT) prep(T);
      fprintf(stderr, "fillturn: %zu turns prepared\n", TT.size());
      auto evalslot = [&](Turn& T, int sid, int& sbest) -> long {
        const Slot& o = SL[sid]; if (!o.alive) return LONG_MAX;
        if (ringcode(o.E, T.mu) != T.Cc) return LONG_MAX;
        int g0 = memidx(o.E, T.mu, T.Cl); if (g0 < 0) return LONG_MAX;
        int k = (int)T.hs.size(); int s0 = 0; for (int i = 0; i < k; i++) if (T.gi[i] > g0) { s0 = i; break; }
        int e0 = (s0 + k - 1) % k; const vector<int>& cs = T.cu[s0]; const vector<int>& ce = T.cu[e0]; int ia = T.hs[s0], ie = T.hs[e0];
        vector<int> a(cs.size()); int amin = INT_MAX;
        for (size_t x = 0; x < cs.size(); x++) { const Cut& c = PC[ia][cs[x]]; a[x] = jw(o.E, c.S) - c.g; if (a[x] < amin) amin = a[x]; }
        sbest = s0;
        if (k == 1) { long best = LONG_MAX; for (size_t x = 0; x < cs.size(); x++) { long v = (long)a[x] + jw(PC[ia][cs[x]].E, o.S) - o.w; if (v < best) best = v; } return best; }
        if ((long)amin + T.Mmin[s0] + 1 - o.w >= T.bd) return LONG_MAX;
        size_t cb = ce.size(); vector<int> b(cb); for (size_t y = 0; y < cb; y++) b[y] = jw(PC[ie][ce[y]].E, o.S);
        const vector<int>& M = T.M[s0]; long best = LONG_MAX;
        for (size_t x = 0; x < cs.size(); x++) { const int* Mx = &M[x * cb]; for (size_t y = 0; y < cb; y++) { long v = (long)a[x] + Mx[y] + b[y]; if (v < best) best = v; } }
        return best - o.w; };
      int nT = (int)TT.size(), ndone = 0; vector<int> ts;
      for (auto& T : TT) T.scanned = ncarrier;
      while (ndone < nT) {
        int bt = -1; long bdv = LONG_MAX;
        for (int ti = 0; ti < nT; ti++) { Turn& T = TT[ti]; if (T.done) continue;
          if (nunplaced(T) != T.nact) { prep(T); T.bd = LONG_MAX; T.bslot = -1; T.scanned = ncarrier; }
          if (T.nact == 0) { T.done = true; ndone++; fprintf(stderr, "turn %d (mu %X): all holes placed by other turns\n", ti, T.mu); continue; }
          if (T.bslot >= 0 && !SL[T.bslot].alive) { T.bd = LONG_MAX; T.bslot = -1; T.scanned = ncarrier; }
          for (size_t sid = T.scanned; sid < SL.size(); sid++) { int s0 = 0; long d = evalslot(T, (int)sid, s0); if (d < T.bd) { T.bd = d; T.bslot = (int)sid; T.bstart = s0; } }
          T.scanned = SL.size();
          if (T.bd < bdv || (T.bd == bdv && bt >= 0 && T.nact > TT[bt].nact)) { bdv = T.bd; bt = ti; } }
        if (bt < 0 || bdv == LONG_MAX) break;
        Turn& T = TT[bt]; int k = (int)T.hs.size(), s0 = T.bstart, sid = T.bslot; const Slot o = SL[sid];
        vector<vector<long>> D(k); vector<vector<int>> BP(k);
        { const vector<int>& cs = T.cu[s0]; D[0].resize(cs.size()); for (size_t x = 0; x < cs.size(); x++) { const Cut& c = PC[T.hs[s0]][cs[x]]; D[0][x] = jw(o.E, c.S) - c.g; } }
        for (int q = 1; q < k; q++) { int ip = (s0 + q - 1) % k, ic = (s0 + q) % k; const vector<int>& L = T.L[ip]; size_t np = T.cu[ip].size(), nc = T.cu[ic].size();
          D[q].assign(nc, LONG_MAX / 4); BP[q].assign(nc, -1);
          for (size_t x = 0; x < np; x++) for (size_t y = 0; y < nc; y++) { long v = D[q - 1][x] + L[x * nc + y]; if (v < D[q][y]) { D[q][y] = v; BP[q][y] = (int)x; } } }
        int ie = (s0 + k - 1) % k; long fin = LONG_MAX; int yb = -1;
        for (size_t y = 0; y < T.cu[ie].size(); y++) { long v = D[k - 1][y] + jw(PC[T.hs[ie]][T.cu[ie][y]].E, o.S); if (v < fin) { fin = v; yb = (int)y; } }
        vector<int> cutsel(k); cutsel[k - 1] = yb; for (int q = k - 1; q >= 1; q--) cutsel[q - 1] = BP[q][cutsel[q]];
        curturn = bt; long before = total; ts.clear(); tslots = &ts; int cur = sid;
        for (int q = 0; q < k; q++) { int ic = (s0 + q) % k; int bi = T.hs[ic]; int kk = T.cu[ic][cutsel[q]]; const Cut c = PC[bi][kk]; const Slot so = SL[cur];
          int d = jw(so.E, c.S) + jw(c.E, so.S) - c.g - so.w; insert_piece(bi, Cand{d, cur, kk}); cur = ts.back(); }
        tslots = nullptr;
        long got = total - before; if (got != fin - o.w) fprintf(stderr, "turn %d: chain delta %ld != DP %ld\n", bt, got, fin - o.w);
        thist[got]++; phase2 += got; T.done = true; ndone++; nturn++;
        fprintf(stderr, "turn %d (mu %X, %d holes): delta %ld at slot %d (owner %d, w %d)\n", bt, T.mu, k, got, sid, o.owner, o.w);
      }
      for (auto& T : TT) if (!T.done) nfall += (int)T.hs.size();
    } else
    while (fgets(tl, sizeof tl, ft)) {
      char mus[8], Cs[64], ent[32]; int off = 0; if (sscanf(tl, "%7s %63s %31s %n", mus, Cs, ent, &off) < 3) continue;
      int mu = val(mus[0]); uint64_t Cc = 0; for (int q = 0; Cs[q]; q++) Cc = (Cc << 4) | (uint64_t)val(Cs[q]);
      vector<int> hs; { char* p2 = tl + off; unsigned rr; int used = 0; while (sscanf(p2, "%u%n", &rr, &used) == 1) { auto it = pidx.find(rr); if (it != pidx.end() && !placed[it->second]) hs.push_back(it->second); p2 += used; } }
      curturn = nturn++; long before = total; int nin = 0;
      vector<int> ts; tslots = &ts;
      auto ok = [&](int sid) { return SL[sid].turn == curturn || ringcode(SL[sid].E, mu) == Cc; };
      while (true) {
        int bi = -1; Cand bc{INT_MAX, -1, -1};
        for (int i : hs) if (!placed[i]) {
          Cand c = bestof(i, ok); if (c.d < bc.d) { bc = c; bi = i; }
          for (int sid : ts) { if (!SL[sid].alive) continue; const Slot& o = SL[sid];
            for (size_t k = 0; k < PC[i].size(); k++) { const Cut& cu = PC[i][k]; int d = jw(o.E, cu.S) + jw(cu.E, o.S) - cu.g - o.w;
              if (d < bc.d) { bc = Cand{d, sid, (int)k}; bi = i; } } }
        }
        if (bi < 0) break;
        insert_piece(bi, bc); nin++;
      }
      tslots = nullptr;
      for (int i : hs) if (!placed[i]) nfall++;
      thist[total - before]++; phase2 += total - before;
    }
    fclose(ft);
    fprintf(stderr, "phase 2 (turns): %d turns, delta %ld, holes left for phase 3: %d; per-turn delta histogram:", nturn, phase2, nfall);
    for (auto& kv : thist) fprintf(stderr, " %ld:%d", kv.first, kv.second); fprintf(stderr, "\n");
    // phase 3: leftovers, plain greedy
    curturn = -3;
    while (left > 0) {
      int bi = -1; Cand bc{INT_MAX, -1, -1};
      for (size_t i = 0; i < ptr.size(); i++) if (!placed[i]) { Cand c = bestof((int)i, [&](int) { return true; }); if (c.d < bc.d) { bc = c; bi = (int)i; } }
      if (bi < 0) { fprintf(stderr, "no candidate for the %d remaining pieces\n", left); break; }
      insert_piece(bi, bc);
    }
    fclose(fo);
    fprintf(stderr, "fillplace: placed %zu of %zu, total delta %ld (holes %ld, walk trails %ld), into carrier zones %d; offers %ld; histogram:",
            ptr.size() - left, ptr.size(), total, tot_h, tot_b, into_carrier, noffers);
    for (auto& kv : hist) fprintf(stderr, " %d:%d", kv.first, kv.second); fprintf(stderr, "\n");
    return 0;
  }
  if (mode == "fillbuild") {
    // fillbuild NAMES FILLDIR TURNDIR OUTDIR [BEAM] [ONLY]: place the pieces of every fill (NAMES: first column = fill
    // names, all of them; FILLDIR/fill_<name>.ranks; TURNDIR/turns_<name>.txt as fillcover14 writes them; ONLY = one name).
    //  (1) chain of the fill's walk trails (beam search; link cost w(E_A, S_B) - g_B, exact);
    //  (2) the chain inserted into the best slot of a carrier zone: loops outside ALL fills with a row, one letter move
    //      from the loop of the chain's first or last window (zone = last slice of the predecessor port, the slices of
    //      (y, j), first slice of the successor port);
    //  (3) turns as fillturn (exact DP over cuts at every slot of the fill's material; cheapest turn first; a turn
    //      places every unplaced hole of its ring);  (4) leftover holes singly at their best slot.
    // OUTDIR/build_<name>.txt:  "CARRIER r j k delta w" (window E_c = offset delta in slice k of port j of loop r; S_c
    //   is w letters later), "COST ..." and the node list in word order "N t f z" = windows f..z of trail t (cyclic).
    int BEAM = argc > 10 ? atoi(argv[10]) : 300; string ONLY = argc > 11 ? argv[11] : "";
    const char* FILLDIR = argv[7]; const char* TURNDIR = argv[8]; const char* OUTDIR = argv[9];
    vector<string> names; { FILE* f = fopen(argv[6], "r"); char nm[256]; char line[1024]; while (fgets(line, sizeof line, f)) if (sscanf(line, "%255s", nm) == 1) names.push_back(nm); fclose(f); }
    unordered_set<uint32_t> ALLF; unordered_map<string, vector<uint32_t>> FR;
    for (auto& nm : names) { string p = string(FILLDIR) + "/fill_" + nm + ".ranks"; FILE* f = fopen(p.c_str(), "r"); if (!f) { fprintf(stderr, "no %s\n", p.c_str()); return 2; }
      unsigned r; vector<uint32_t> v; while (fscanf(f, "%u", &r) == 1) { v.push_back(r); ALLF.insert(r); } fclose(f); FR[nm] = v; }
    fprintf(stderr, "fills %zu, fill loops %zu\n", names.size(), ALLF.size());
    vector<int> wfirst(nw, -1), wcount(nw, 0);
    for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 1) { int w = TR[t].ref; if (wfirst[w] < 0) wfirst[w] = (int)t; wcount[w]++; }
    unordered_map<uint32_t, int> holetr; for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 0 && ALLF.count(TR[t].r0)) holetr[TR[t].r0] = (int)t;
    vector<int32_t> pred(NL, -1); for (uint32_t r = 0; r < NL; r++) if (V[r] > 0) pred[succ[r]] = (int32_t)r;
    int w2r[16]; for (int q = 0; q < 16; q++) w2r[q] = q; for (int q = 0; q < n; q++) w2r[rel2word[q]] = q;
    auto win = [&](const vector<uint8_t>& L, int64_t p, bool cyc) -> uint64_t { int64_t R = L.size(); uint64_t c = 0;
      for (int q = 0; q < n; q++) { int64_t z = p + q; if (cyc) { z %= R; if (z < 0) z += R; } c = (c << 4) | L[z]; } return c; };
    auto isp = [&](uint64_t c) { int seen = 0; for (int i = 0; i < n; i++) { int x = (c >> (4 * i)) & 15; if (seen >> x & 1) return false; seen |= 1 << x; } return true; };
    auto maxovf = [&](uint64_t E, uint64_t S2) { for (int l = n - 1; l >= 1; l--) { uint64_t m = (1ULL << (4 * l)) - 1; if ((E & m) == (S2 >> (4 * (n - l)))) return l; } return 0; };
    auto jw = [&](uint64_t E, uint64_t S2) { return n - maxovf(E, S2); };
    auto ringcode = [&](uint64_t E, int mu) -> uint64_t {
      int a2[16], m2 = 0; for (int i = n - 1; i >= 0; i--) { int c = w2r[(E >> (4 * i)) & 15]; if (c == K || c == K + 1 || c == mu) continue; a2[m2++] = c; }
      if (m2 != K - 1) return ~0ULL; int i0 = 0; for (int q = 1; q < m2; q++) if (a2[q] < a2[i0]) i0 = q;
      uint64_t c = 0; for (int q = 0; q < m2; q++) c = (c << 4) | (uint64_t)a2[(i0 + q) % m2]; return c; };
    auto memidx = [&](uint64_t E, int mu, const int* Cl) -> int {
      int a2[16], m2 = 0; for (int i = n - 1; i >= 0; i--) { int c = w2r[(E >> (4 * i)) & 15]; if (c == K || c == K + 1) continue; a2[m2++] = c; }
      if (m2 != K) return -1; int m = -1; for (int q = 0; q < K; q++) if (a2[q] == mu) m = q; if (m < 0) return -1;
      int pr = a2[(m + K - 1) % K]; for (int g = 0; g < K - 1; g++) if (Cl[g] == pr) return g; return -1; };
    auto loopof = [&](uint64_t Wd) -> int64_t {   // loop rank of the 12 loop letters of a window (cyclic order), -1 if not 12
      int a2[16], m2 = 0; for (int i = n - 1; i >= 0; i--) { int c = w2r[(Wd >> (4 * i)) & 15]; if (c == K || c == K + 1) continue; a2[m2++] = c; }
      if (m2 != K) return -1; int y[16]; canon(a2, y); return (int64_t)lrank(y); };
    auto minplus = [&](const vector<int>& A, size_t ra, size_t ca, const vector<int>& B, size_t cb) {
      vector<int> C2(ra * cb, INT_MAX / 4);
      for (size_t i = 0; i < ra; i++) for (size_t k = 0; k < ca; k++) { int a = A[i * ca + k]; if (a >= INT_MAX / 4) continue; const int* Bk = &B[k * cb]; int* Ci = &C2[i * cb];
        for (size_t j = 0; j < cb; j++) { int v = a + Bk[j]; if (v < Ci[j]) Ci[j] = v; } }
      return C2; };
    struct Cut { uint64_t S, E; int g; int64_t p; };
    long grand = 0; int nfills = 0;
    set<string> ONLYSET; if (!ONLY.empty() && ONLY[0] == '@') { FILE* f = fopen(ONLY.c_str() + 1, "r"); char nm[256]; while (f && fscanf(f, "%255s", nm) == 1) ONLYSET.insert(nm); if (f) fclose(f); }
    for (auto& name : names) {
      if (!ONLY.empty() && (ONLY[0] == '@' ? !ONLYSET.count(name) : name != ONLY)) continue;
      const vector<uint32_t>& F = FR[name]; unordered_set<uint32_t> FS(F.begin(), F.end());
      // ---- pieces
      vector<int> ptr; set<int> walks; int nholes = 0;
      for (uint32_t r : F) { if (V[r] == 0) { ptr.push_back(holetr[r]); nholes++; } else walks.insert(walkid[r]); }
      int nwout = 0;
      for (int w : walks) { uint32_t r0 = TR[wfirst[w]].r0, r = r0; bool in = true; do { if (!FS.count(r)) in = false; r = succ[r]; } while (r != r0);
        if (!in) { nwout++; continue; } for (int q = 0; q < wcount[w]; q++) ptr.push_back(wfirst[w] + q); }
      if (nwout) fprintf(stderr, "%s: %d walks leave the fill (their loops are not placed here!)\n", name.c_str(), nwout);
      int np = (int)ptr.size();
      vector<vector<uint8_t>> PL(np); vector<vector<Cut>> PC(np);
      for (int i = 0; i < np; i++) { auto& L = PL[i]; L.reserve(TR[ptr[i]].R); auto sink = [&](const int* b, int m) { for (int q = 0; q < m; q++) L.push_back((uint8_t)b[q]); }; emit(ptr[i], 0, TR[ptr[i]].R, sink);
        int64_t R = L.size(); vector<int64_t> pw; for (int64_t p = 0; p < R; p++) if (isp(win(L, p, true))) pw.push_back(p);
        for (size_t k = 0; k < pw.size(); k++) { int64_t p = pw[k], q = k ? pw[k - 1] : pw.back() - R; PC[i].push_back({win(L, p, true), win(L, q, true), (int)(p - q), p}); } }
      vector<int> WI; for (int i = 0; i < np; i++) if (TR[ptr[i]].kind == 1) WI.push_back(i);
      int NT = (int)WI.size();
      if (NT == 0 || NT > 30) { fprintf(stderr, "%s: %d walk trails - skipped\n", name.c_str(), NT); continue; }
      // ---- (1) chain of the walk trails: beam search
      struct KE { uint64_t key; int q; int cut; };
      vector<KE> K10, K7;
      for (int q = 0; q < NT; q++) for (size_t k = 0; k < PC[WI[q]].size(); k++) { K10.push_back({PC[WI[q]][k].S >> 16, q, (int)k}); K7.push_back({PC[WI[q]][k].S >> 28, q, (int)k}); }
      auto kel = [](const KE& a, const KE& b) { return a.key < b.key; };
      sort(K10.begin(), K10.end(), kel); sort(K7.begin(), K7.end(), kel);
      struct CA { int c, q, cut; };
      auto insfrom = [&](uint64_t E, uint32_t used, vector<CA>& out) {
        out.clear();
        auto scan = [&](vector<KE>& KX, uint64_t key) { KE probe{key, 0, 0}; auto lo = lower_bound(KX.begin(), KX.end(), probe, kel);
          for (auto it = lo; it != KX.end() && it->key == key; ++it) { if (used >> it->q & 1) continue; const Cut& c = PC[WI[it->q]][it->cut]; out.push_back({(n - maxovf(E, c.S)) - c.g, it->q, it->cut}); } };
        scan(K10, E & ((1ULL << 40) - 1));
        int mn = INT_MAX; for (auto& x : out) mn = min(mn, x.c);
        if (mn > 1) scan(K7, E & ((1ULL << 28) - 1));
        sort(out.begin(), out.end(), [](const CA& a, const CA& b) { return a.c < b.c || (a.c == b.c && (a.q < b.q || (a.q == b.q && a.cut < b.cut))); });
        out.erase(unique(out.begin(), out.end(), [](const CA& a, const CA& b) { return a.q == b.q && a.cut == b.cut; }), out.end());
        int cnt[32] = {0}; vector<CA> kept; for (auto& x : out) if (cnt[x.q]++ < 6) kept.push_back(x); out.swap(kept); };
      vector<CA> tmp;
      auto outpot = [&](uint64_t E, uint32_t used) { insfrom(E, used, tmp); int mn = 14; for (auto& x : tmp) mn = min(mn, x.c); return mn; };
      struct BS { int cost; uint32_t used; int q; int cut; int back; };
      vector<BS> hist; vector<int> beam;
      uint32_t full = (NT == 32) ? 0xffffffffu : ((1u << NT) - 1);
      { vector<pair<int,int>> st;   // (outpot, hist index)
        for (int q = 0; q < NT; q++) { size_t m = PC[WI[q]].size(), step = max<size_t>(1, m / 300);
          for (size_t k = 0; k < m; k += step) { int op = NT > 1 ? outpot(PC[WI[q]][k].E, 1u << q) : 0; if (op <= 1 || NT == 1) { hist.push_back({0, 1u << q, q, (int)k, -1}); st.push_back({op, (int)hist.size() - 1}); } } }
        sort(st.begin(), st.end()); for (size_t i = 0; i < st.size() && (int)i < BEAM; i++) beam.push_back(st[i].second); }
      vector<CA> cand;
      for (int depth = 1; depth < NT; depth++) {
        unordered_map<uint64_t, int> best;   // (used, q, cut) -> hist index
        for (int bi : beam) { BS s = hist[bi]; uint64_t E = PC[WI[s.q]][s.cut].E; insfrom(E, s.used, cand);
          if (cand.empty()) for (int q = 0; q < NT; q++) if (!(s.used >> q & 1)) { const Cut& c = PC[WI[q]][0]; cand.push_back({(n - maxovf(E, c.S)) - c.g, q, 0}); }
          for (auto& x : cand) { uint32_t u2 = s.used | (1u << x.q); uint64_t key = ((uint64_t)u2 << 36) ^ ((uint64_t)x.q << 31) ^ (uint64_t)x.cut;
            int nc = s.cost + x.c; auto it = best.find(key);
            if (it == best.end()) { hist.push_back({nc, u2, x.q, x.cut, bi}); best[key] = (int)hist.size() - 1; }
            else if (nc < hist[it->second].cost) { hist[it->second].cost = nc; hist[it->second].back = bi; } } }
        vector<pair<int,int>> rk; for (auto& kv : best) { const BS& s = hist[kv.second];
          int key = s.cost * 16 + (depth < NT - 1 ? outpot(PC[WI[s.q]][s.cut].E, s.used) : 0); rk.push_back({key, kv.second}); }
        sort(rk.begin(), rk.end()); beam.clear(); for (size_t i = 0; i < rk.size() && (int)i < BEAM; i++) beam.push_back(rk[i].second);
      }
      // candidate chains = final beam states (cheapest first)
      vector<int> fin; for (int bi : beam) if (hist[bi].used == full) fin.push_back(bi);
      sort(fin.begin(), fin.end(), [&](int a, int b) { return hist[a].cost < hist[b].cost; });
      if (fin.size() > 20) fin.resize(20);
      if (fin.empty()) { fprintf(stderr, "%s: no complete chain\n", name.c_str()); continue; }
      // ---- (2) carrier slot for each candidate chain
      unordered_map<uint64_t, pair<vector<uint8_t>, vector<array<long long,4>>>> ZC;   // (y,j) -> letters, slice table (start, r, j, k)
      int buf[256];
      auto zone = [&](uint32_t y, int j) -> pair<vector<uint8_t>, vector<array<long long,4>>>& {
        uint64_t key = ((uint64_t)y << 8) | (uint64_t)j; auto it = ZC.find(key); if (it != ZC.end()) return it->second;
        vector<uint8_t> L; vector<array<long long,4>> ST; int fl = ORI[y]; Slice s;
        int32_t pr = pred[y]; if (pr >= 0) { int jp = -1; for (int q = 0; q < K - 1; q++) if (portmap(V[pr], q) == j) jp = q;
          if (jp >= 0) { int kk = npath(pr, jp) - 1; make_slice(1, pr, jp, kk, s); ST.push_back({(long long)L.size(), pr, jp, kk}); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); } }
        for (int k = 0; k < npath(y, j); k++) { make_slice(1, y, j, k, s); ST.push_back({(long long)L.size(), (long long)y, j, k}); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); }
        { uint32_t sy = succ[y]; int js = portmap(V[y], j); make_slice(1, sy, js, 0, s); ST.push_back({(long long)L.size(), (long long)sy, js, 0}); int m = slice_letters(s, fl, buf); for (int q = 0; q < m; q++) L.push_back((uint8_t)buf[q]); }
        return ZC[key] = {L, ST}; };
      auto neigh = [&](int64_t r, set<uint32_t>& out) {
        if (r < 0) return; int x0[16], x[16]; xdecode(X[r], x0); canon(x0, x);
        for (int p = 0; p < K; p++) for (int d = -1; d <= 1; d += 2) { int y[16], c[16]; for (int q = 0; q < K; q++) y[q] = x[q];
          int a = p, b = ((p + d) % K + K) % K; swap(y[a], y[b]); canon(y, c); uint32_t q = lrank(c); if (!ALLF.count(q) && V[q] > 0) out.insert(q); } };
      long bestTot = LONG_MAX; int bestChain = -1; uint32_t bY = 0; int bJ = -1; int64_t bQ1 = -1; int bW = 0; uint64_t bEc = 0, bSc = 0; int bD = 0;
      int bestRot = 0; long bestChainCost = 0;
      for (int ci : fin) {
        vector<pair<int,int>> ord0; for (int s = ci; s >= 0; s = hist[s].back) ord0.push_back({hist[s].q, hist[s].cut}); reverse(ord0.begin(), ord0.end());
        int m = (int)ord0.size();
        // links of the chain closed into a cycle: lk[i] = link (ord0[i-1] -> ord0[i]), lk[0] = closing link (last -> first)
        vector<int> lk(m, 0);
        for (int i = 0; i < m; i++) { const Cut& a = PC[WI[ord0[(i + m - 1) % m].first]][ord0[(i + m - 1) % m].second]; const Cut& b = PC[WI[ord0[i].first]][ord0[i].second]; lk[i] = jw(a.E, b.S) - b.g; }
        long cyc = 0; for (int i = 0; i < m; i++) cyc += lk[i];
        for (int rot = 0; rot < m; rot++) {      // chain starting at ord0[rot], ending at ord0[rot-1]
          if (m == 1 && rot > 0) break;
          long ccost = (m == 1) ? 0 : cyc - lk[rot];
          const Cut& c0 = PC[WI[ord0[rot].first]][ord0[rot].second]; const Cut& c1 = PC[WI[ord0[(rot + m - 1) % m].first]][ord0[(rot + m - 1) % m].second];
          set<uint32_t> Y; neigh(loopof(c0.S), Y); neigh(loopof(c1.E), Y);
          for (uint32_t y : Y) for (int j = 0; j < K - 1; j++) { auto& Z = zone(y, j); const vector<uint8_t>& L = Z.first; int64_t last = -1;
            for (int64_t p = 0; p + n <= (int64_t)L.size(); p++) { uint64_t c = win(L, p, false); if (!isp(c)) continue;
              if (last >= 0) { uint64_t Ec = win(L, last, false); int w = (int)(p - last); int d = jw(Ec, c0.S) - c0.g + jw(c1.E, c) - w;
                long tot = ccost + d; if (tot < bestTot) { bestTot = tot; bestChain = ci; bestRot = rot; bestChainCost = ccost; bY = y; bJ = j; bQ1 = last; bW = w; bEc = Ec; bSc = c; bD = d; } }
              last = p; } }
        }
      }
      if (bestChain < 0) { fprintf(stderr, "%s: no carrier slot\n", name.c_str()); continue; }
      vector<pair<int,int>> ord; { vector<pair<int,int>> ord0; for (int s = bestChain; s >= 0; s = hist[s].back) ord0.push_back({hist[s].q, hist[s].cut}); reverse(ord0.begin(), ord0.end());
        int m = (int)ord0.size(); for (int i = 0; i < m; i++) ord.push_back(ord0[(bestRot + i) % m]); }
      long chaincost = bestChainCost; long runins = bD;
      long long cr = -1, cj = -1, ck = -1, cdel = -1;
      { auto& ST = zone(bY, bJ).second; for (size_t i = 0; i < ST.size(); i++) { long long st = ST[i][0], en = (i + 1 < ST.size()) ? ST[i + 1][0] : LLONG_MAX;
          if (bQ1 >= st && bQ1 < en) { cr = ST[i][1]; cj = ST[i][2]; ck = ST[i][3]; cdel = bQ1 - st; } } }
      // ---- node list and slots
      struct Node { int t; int64_t f, z; int prev, next; int piece; };
      vector<Node> ND; ND.push_back({-1, 0, 0, -1, 1, -1}); ND.push_back({-2, 0, 0, 0, -1, -2});
      vector<int64_t> p0(np, -1); vector<map<int64_t, int>> PN(np);
      auto Rof = [&](int pi) { return (int64_t)PL[pi].size(); };
      auto relof = [&](int pi, int64_t e) { int64_t R = Rof(pi); return ((e - p0[pi]) % R + R) % R; };
      auto findnode = [&](int pi, int64_t e) { auto it = PN[pi].upper_bound(relof(pi, e)); --it; return it->second; };
      auto linkafter = [&](int a, int x) { int b = ND[a].next; ND[x].prev = a; ND[x].next = b; ND[a].next = x; ND[b].prev = x; };
      struct S2 { uint64_t E, S; int w; bool alive; int pE; int64_t eE; int pS; int64_t eS; int kind; };
      vector<S2> SL;
      auto addint = [&](int pi, int k0) { size_t m = PC[pi].size();
        for (size_t z = 1; z < m; z++) { const Cut& x1 = PC[pi][(k0 + z - 1) % m]; const Cut& x2 = PC[pi][(k0 + z) % m]; if (x2.g >= 2) SL.push_back({x1.S, x2.S, x2.g, true, pi, x1.p, pi, x2.p, 0}); } };
      vector<char> placed(np, 0); long total = 0;
      { int prevnode = 0; uint64_t prevE = bEc; int prevp = -1; int64_t preve = 0;
        for (auto& o : ord) { int pi = WI[o.first]; const Cut& c = PC[pi][o.second]; int64_t R = Rof(pi);
          ND.push_back({ptr[pi], c.p, ((c.p - c.g) % R + R) % R, -1, -1, pi}); int x = (int)ND.size() - 1; linkafter(prevnode, x);
          p0[pi] = c.p; PN[pi][0] = x; placed[pi] = 1;
          SL.push_back({prevE, c.S, jw(prevE, c.S), true, prevp, preve, pi, c.p, 1});
          addint(pi, o.second); prevnode = x; prevE = c.E; prevp = pi; preve = ((c.p - c.g) % R + R) % R; }
        SL.push_back({prevE, bSc, jw(prevE, bSc), true, prevp, preve, -2, 0, 1}); }
      total = chaincost + runins;
      // insert hole bi cut kk into slot sid; returns the exit junction id
      auto insert = [&](int bi, int kk, int sid) -> int {
        S2 o = SL[sid]; SL[sid].alive = false; const Cut c = PC[bi][kk]; int64_t R = Rof(bi); int64_t eX = ((c.p - c.g) % R + R) % R;
        ND.push_back({ptr[bi], c.p, eX, -1, -1, bi}); int x = (int)ND.size() - 1; p0[bi] = c.p; PN[bi][0] = x; placed[bi] = 1;
        if (o.kind == 0) { int N = findnode(o.pE, o.eE);
          if (ND[N].z == o.eE) fprintf(stderr, "warning: internal slot at a node end\n");
          ND.push_back({ND[N].t, o.eS, ND[N].z, -1, -1, o.pE}); int N2 = (int)ND.size() - 1; ND[N].z = o.eE; linkafter(N, N2); PN[o.pE][relof(o.pE, o.eS)] = N2;
          linkafter(N, x); }
        else { int N1 = o.pE == -1 ? 0 : findnode(o.pE, o.eE); int N2 = o.pS == -2 ? 1 : findnode(o.pS, o.eS);
          if ((o.pE != -1 && ND[N1].z != o.eE) || (o.pS != -2 && ND[N2].f != o.eS) || ND[N1].next != N2) fprintf(stderr, "ERROR: junction slot does not match the node list\n");
          linkafter(N1, x); }
        total += jw(o.E, c.S) + jw(c.E, o.S) - c.g - o.w;
        SL.push_back({o.E, c.S, jw(o.E, c.S), true, o.pE, o.eE, bi, c.p, 1});
        SL.push_back({c.E, o.S, jw(c.E, o.S), true, bi, eX, o.pS, o.eS, 1}); int exitid = (int)SL.size() - 1;
        addint(bi, kk); return exitid; };
      // ---- (3) turns
      unordered_map<uint32_t, int> pidx; for (int i = 0; i < np; i++) if (TR[ptr[i]].kind == 0) pidx[TR[ptr[i]].r0] = i;
      struct Turn { int mu; uint64_t Cc; int Cl[16]; vector<pair<int,int>> allh; int nact = -1; vector<int> hs, gi; vector<vector<int>> cu, L, M; vector<int> Mmin;
                    bool done = false; long bd = LONG_MAX; int bslot = -1, bstart = -1; size_t scanned = 0; };
      vector<Turn> TT;
      { string p = string(TURNDIR) + "/turns_" + name + ".txt"; FILE* ft = fopen(p.c_str(), "r"); char tl[8192];
        if (!ft) fprintf(stderr, "%s: no turns file\n", name.c_str());
        else { while (fgets(tl, sizeof tl, ft)) { char mus[8], Cs[64]; if (sscanf(tl, "%7s %63s", mus, Cs) < 2) continue;
            Turn T; T.mu = val(mus[0]); T.Cc = 0; for (int q = 0; Cs[q]; q++) { T.Cl[q] = val(Cs[q]); T.Cc = (T.Cc << 4) | (uint64_t)T.Cl[q]; }
            for (int g = 0; g < K - 1; g++) { int y[16], c2[16], m = 0; for (int q = 0; q < K - 1; q++) { y[m++] = T.Cl[q]; if (q == g) y[m++] = T.mu; }
              canon(y, c2); uint32_t r = lrank(c2); auto it = pidx.find(r); if (it != pidx.end()) T.allh.push_back({g, it->second}); }
            if (!T.allh.empty()) TT.push_back(std::move(T)); }
          fclose(ft); } }
      auto linkm = [&](int ia, const vector<int>& ca, int ib, const vector<int>& cb) {
        vector<int> Lm(ca.size() * cb.size());
        for (size_t x = 0; x < ca.size(); x++) { uint64_t E = PC[ia][ca[x]].E; for (size_t y = 0; y < cb.size(); y++) { const Cut& c = PC[ib][cb[y]]; Lm[x * cb.size() + y] = jw(E, c.S) - c.g; } }
        return Lm; };
      auto prep = [&](Turn& T) {
        T.hs.clear(); T.gi.clear(); T.cu.clear(); T.L.clear(); T.M.clear(); T.Mmin.clear();
        for (auto& x : T.allh) if (!placed[x.second]) { T.hs.push_back(x.second); T.gi.push_back(x.first); vector<int> c;
          for (size_t k = 0; k < PC[x.second].size(); k++) if (PC[x.second][k].g >= 2) c.push_back((int)k); T.cu.push_back(c); }
        T.nact = (int)T.hs.size(); int k = T.nact; if (!k) return;
        for (int i = 0; i < k; i++) T.L.push_back(linkm(T.hs[i], T.cu[i], T.hs[(i + 1) % k], T.cu[(i + 1) % k]));
        T.M.resize(k); T.Mmin.assign(k, 0);
        if (k >= 2) for (int s0 = 0; s0 < k; s0++) {
          vector<int> A = T.L[s0]; size_t ra = T.cu[s0].size(), ca = T.cu[(s0 + 1) % k].size();
          for (int q = 1; q < k - 1; q++) { int i1 = (s0 + q) % k, i2 = (s0 + q + 1) % k; A = minplus(A, ra, ca, T.L[i1], T.cu[i2].size()); ca = T.cu[i2].size(); }
          T.M[s0] = A; T.Mmin[s0] = *min_element(A.begin(), A.end()); } };
      auto nunplaced = [&](const Turn& T) { int c = 0; for (auto& x : T.allh) if (!placed[x.second]) c++; return c; };
      auto evalslot = [&](Turn& T, int sid, int& sbest) -> long {
        const S2& o = SL[sid]; if (!o.alive) return LONG_MAX; if (ringcode(o.E, T.mu) != T.Cc) return LONG_MAX;
        int g0 = memidx(o.E, T.mu, T.Cl); if (g0 < 0) return LONG_MAX;
        int k = T.nact; int s0 = 0; for (int i = 0; i < k; i++) if (T.gi[i] > g0) { s0 = i; break; }
        int e0 = (s0 + k - 1) % k; const vector<int>& cs = T.cu[s0]; const vector<int>& ce = T.cu[e0]; int ia = T.hs[s0], ie = T.hs[e0];
        vector<int> a(cs.size()); int amin = INT_MAX; for (size_t x = 0; x < cs.size(); x++) { const Cut& c = PC[ia][cs[x]]; a[x] = jw(o.E, c.S) - c.g; if (a[x] < amin) amin = a[x]; }
        sbest = s0;
        if (k == 1) { long best = LONG_MAX; for (size_t x = 0; x < cs.size(); x++) { long v = (long)a[x] + jw(PC[ia][cs[x]].E, o.S) - o.w; if (v < best) best = v; } return best; }
        if ((long)amin + T.Mmin[s0] + 1 - o.w >= T.bd) return LONG_MAX;
        size_t cb = ce.size(); vector<int> b(cb); for (size_t y = 0; y < cb; y++) b[y] = jw(PC[ie][ce[y]].E, o.S);
        const vector<int>& M = T.M[s0]; long best = LONG_MAX;
        for (size_t x = 0; x < cs.size(); x++) { const int* Mx = &M[x * cb]; for (size_t y = 0; y < cb; y++) { long v = (long)a[x] + Mx[y] + b[y]; if (v < best) best = v; } }
        return best - o.w; };
      for (auto& T : TT) prep(T);
      int nT = (int)TT.size(), ndone = 0; long turncost = 0; map<long, int> thist; size_t ninit = 0;
      while (ndone < nT) {
        int bt = -1; long bdv = LONG_MAX;
        for (int ti = 0; ti < nT; ti++) { Turn& T = TT[ti]; if (T.done) continue;
          if (nunplaced(T) != T.nact) { prep(T); T.bd = LONG_MAX; T.bslot = -1; T.scanned = ninit; }
          if (T.nact == 0) { T.done = true; ndone++; continue; }
          if (T.bslot >= 0 && !SL[T.bslot].alive) { T.bd = LONG_MAX; T.bslot = -1; T.scanned = ninit; }
          for (size_t sid = T.scanned; sid < SL.size(); sid++) { int s0 = 0; long d = evalslot(T, (int)sid, s0); if (d < T.bd) { T.bd = d; T.bslot = (int)sid; T.bstart = s0; } }
          T.scanned = SL.size();
          if (T.bd < bdv || (T.bd == bdv && bt >= 0 && T.nact > TT[bt].nact)) { bdv = T.bd; bt = ti; } }
        if (bt < 0 || bdv == LONG_MAX) break;
        Turn& T = TT[bt]; int k = T.nact, s0 = T.bstart, sid = T.bslot; const S2 o = SL[sid];
        vector<vector<long>> D(k); vector<vector<int>> BP(k);
        { const vector<int>& cs = T.cu[s0]; D[0].resize(cs.size()); for (size_t x = 0; x < cs.size(); x++) { const Cut& c = PC[T.hs[s0]][cs[x]]; D[0][x] = jw(o.E, c.S) - c.g; } }
        for (int q = 1; q < k; q++) { int ip = (s0 + q - 1) % k, ic = (s0 + q) % k; const vector<int>& L = T.L[ip]; size_t npp = T.cu[ip].size(), nc = T.cu[ic].size();
          D[q].assign(nc, LONG_MAX / 4); BP[q].assign(nc, -1);
          for (size_t x = 0; x < npp; x++) for (size_t y = 0; y < nc; y++) { long v = D[q - 1][x] + L[x * nc + y]; if (v < D[q][y]) { D[q][y] = v; BP[q][y] = (int)x; } } }
        int ie = (s0 + k - 1) % k; long fv = LONG_MAX; int yb = -1;
        for (size_t y = 0; y < T.cu[ie].size(); y++) { long v = D[k - 1][y] + jw(PC[T.hs[ie]][T.cu[ie][y]].E, o.S); if (v < fv) { fv = v; yb = (int)y; } }
        vector<int> cutsel(k); cutsel[k - 1] = yb; for (int q = k - 1; q >= 1; q--) cutsel[q - 1] = BP[q][cutsel[q]];
        long before = total; int cur = sid;
        for (int q = 0; q < k; q++) { int ic = (s0 + q) % k; cur = insert(T.hs[ic], T.cu[ic][cutsel[q]], cur); }
        long got = total - before; if (got != fv - o.w) fprintf(stderr, "%s turn %d: chain delta %ld != DP %ld\n", name.c_str(), bt, got, fv - o.w);
        thist[got]++; turncost += got; T.done = true; ndone++;
      }
      // ---- (4) leftover holes singly
      long leftcost = 0; int nleft = 0;
      for (int i = 0; i < np; i++) if (!placed[i]) { nleft++;
        long bd = LONG_MAX; int bs = -1, bk = -1; vector<int> cs; for (size_t k = 0; k < PC[i].size(); k++) if (PC[i][k].g >= 2) cs.push_back((int)k);
        for (size_t sid = 0; sid < SL.size(); sid++) { const S2& o = SL[sid]; if (!o.alive) continue;
          for (int k : cs) { const Cut& c = PC[i][k]; long d = jw(o.E, c.S) + jw(c.E, o.S) - c.g - o.w; if (d < bd) { bd = d; bs = (int)sid; bk = k; } } }
        long before = total; insert(i, bk, bs); leftcost += total - before; }
      // ---- consistency: letters added between E_c and S_c = sum of node spans + junction weights - w
      long long spans = 0, junc = 0; int nn = 0; uint64_t prevE = bEc;
      for (int x = ND[0].next; x != 1; x = ND[x].next) { nn++; int pi = ND[x].piece; int64_t R = Rof(pi);
        spans += ((ND[x].z - ND[x].f) % R + R) % R; junc += jw(prevE, win(PL[pi], ND[x].f, true)); prevE = win(PL[pi], ND[x].z, true); }
      junc += jw(prevE, bSc);
      long long sumR = 0; for (int i = 0; i < np; i++) sumR += Rof(i);
      long long added = spans + junc - bW, expect = sumR + total;
      // ---- output
      string op = string(OUTDIR) + "/build_" + name + ".txt"; FILE* fo = fopen(op.c_str(), "w");
      fprintf(fo, "CARRIER %lld %lld %lld %lld %d\n", cr, cj, ck, cdel, bW);
      fprintf(fo, "COST chain %ld runins %ld turns %ld left %ld total %ld | walktrails %d holes %d turnsets %d nodes %d added %lld expect %lld\n",
              chaincost, runins, turncost, leftcost, total, NT, nholes, nT, nn, added, expect);
      for (int x = ND[0].next; x != 1; x = ND[x].next) fprintf(fo, "N %d %lld %lld\n", ND[x].t, (long long)ND[x].f, (long long)ND[x].z);
      fclose(fo);
      grand += total; nfills++;
      fprintf(stderr, "%s: chain %ld + run insertion %ld + turns %ld + left %ld (%d) = %ld | check %s | turn deltas:", name.c_str(), chaincost, runins, turncost, leftcost, nleft, total, added == expect ? "ok" : "MISMATCH");
      for (auto& kv : thist) fprintf(stderr, " %ld:%d", kv.first, kv.second); fprintf(stderr, "\n");
    }
    fprintf(stderr, "fillbuild: %d fills, total %ld\n", nfills, grand);
    return 0;
  }
  if (mode == "dumpfill") {
    // dumpfill FILL OUT: the pieces of one native fill (as fillplace: holes + trails of the walks inside the fill), for
    // offline study.  OUT: line "W2R w0 .. w15" (word letter -> selection letter), then per piece:
    //   "P idx t kind walk R nslices"   then nslices lines "S off r j k v c" (slice start offset, loop rank, port,
    //   index in the port path, row of the loop, rotation count c), then one line of R hex letters (word letters).
    vector<uint32_t> F; { FILE* f = fopen(argv[6], "r"); unsigned r; while (fscanf(f, "%u", &r) == 1) F.push_back(r); fclose(f); }
    unordered_set<uint32_t> FS(F.begin(), F.end());
    vector<int> wfirst(nw, -1), wcount(nw, 0);
    for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 1) { int w = TR[t].ref; if (wfirst[w] < 0) wfirst[w] = (int)t; wcount[w]++; }
    unordered_map<uint32_t, int> hole; for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 0) hole[TR[t].r0] = (int)t;
    vector<int> ptr; set<int> walks;
    for (uint32_t r : F) { if (V[r] == 0) ptr.push_back(hole[r]); else walks.insert(walkid[r]); }
    for (int w : walks) { uint32_t r0 = TR[wfirst[w]].r0, r = r0; bool in = true; do { if (!FS.count(r)) in = false; r = succ[r]; } while (r != r0);
      if (!in) { fprintf(stderr, "walk %d leaves the fill (not dumped)\n", w); continue; }
      for (int q = 0; q < wcount[w]; q++) ptr.push_back(wfirst[w] + q); }
    int w2r[16]; for (int q = 0; q < 16; q++) w2r[q] = q; for (int q = 0; q < n; q++) w2r[rel2word[q]] = q;
    FILE* fo = fopen(argv[7], "w"); fprintf(fo, "W2R"); for (int q = 0; q < 16; q++) fprintf(fo, " %d", w2r[q]); fprintf(fo, "\n");
    for (size_t i = 0; i < ptr.size(); i++) {
      int t = ptr[i]; const Trail& T = TR[t];
      vector<array<long long, 6>> sl; long long off = 0;
      for_slices(t, [&](const Slice& s) { sl.push_back({off, (long long)s.r, s.j, s.k, (long long)V[s.r], s.c}); off += slice_len(s); return true; });
      fprintf(fo, "P %zu %d %d %d %lld %zu\n", i, t, T.kind, T.kind == 1 ? T.ref : -1, (long long)T.R, sl.size());
      for (auto& a : sl) fprintf(fo, "S %lld %lld %lld %lld %lld %lld\n", a[0], a[1], a[2], a[3], a[4], a[5]);
      string L; L.reserve(T.R); auto sink = [&](const int* b, int m) { for (int q = 0; q < m; q++) L.push_back(AL[b[q]]); }; emit(t, 0, T.R, sink);
      fprintf(fo, "%s\n", L.c_str());
    }
    fclose(fo); fprintf(stderr, "dumpfill: %zu pieces\n", ptr.size());
    return 0;
  }
  if (mode == "walkof") {
    // walkof LOOPS OUT: LOOPS lines "r" (loop rank) -> "r v walk firsttrail ntrails" (walk -1 for a loop without a row,
    // its trail = the small trail of the loop); the trails of a walk are consecutive in the numbering
    vector<int> wfirst(nw, -1), wcount(nw, 0); vector<int32_t> holetr; holetr.reserve(1);
    for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 1) { int w = TR[t].ref; if (wfirst[w] < 0) wfirst[w] = (int)t; wcount[w]++; }
    unordered_map<uint32_t, int> hole; for (size_t t = 0; t < TR.size(); t++) if (TR[t].kind == 0) hole[TR[t].r0] = (int)t;
    FILE* fq = fopen(argv[6], "r"); FILE* fo = fopen(argv[7], "w"); unsigned r; long nq = 0;
    while (fscanf(fq, "%u", &r) == 1) { nq++;
      if (r >= NL) { fprintf(fo, "%u bad\n", r); continue; }
      if (V[r] == 0) fprintf(fo, "%u 0 -1 %d 1\n", r, hole[r]);
      else { int w = walkid[r]; fprintf(fo, "%u %d %d %d %d\n", r, (int)V[r], w, wfirst[w], wcount[w]); } }
    fclose(fq); fclose(fo); fprintf(stderr, "walkof: %ld queries\n", nq); return 0;
  }
  if (mode == "info") {
    FILE* fo = fopen(argv[6], "w");
    int64_t sumR = 0;
    for (size_t t = 0; t < TR.size(); t++) { const Trail& T = TR[t]; sumR += T.R; fprintf(fo, "%zu %d %d %u %d %lld %lld %d\n", t, T.kind, T.ref, T.r0, T.j0, (long long)T.R, (long long)T.nsl, T.flip); }
    fclose(fo); fprintf(stderr, "sum R %lld\n", (long long)sumR);
    return 0;
  }
  if (mode == "locate") {
    // segments per trail
    FILE* fs = fopen(argv[6], "r"); char line[512]; struct Sg { int t; int64_t first, last; uint64_t fw, lw; };
    vector<Sg> sg;
    auto code = [&](const char* w) { uint64_t c = 0; for (int q = 0; q < n; q++) c = (c << 4) | (uint64_t)val(w[q]); return c; };
    while (fgets(line, sizeof line, fs)) { int t; long long a, b, nw2, wt; char fw[64], lw[64];
      if (sscanf(line, "%d %lld %lld %lld %lld %63s %63s", &t, &a, &b, &nw2, &wt, fw, lw) != 7) continue;
      Sg s; s.t = t; s.first = a; s.last = b; s.fw = code(fw); s.lw = code(lw); sg.push_back(s); }
    fclose(fs);
    vector<vector<int>> bytr(TR.size());
    for (size_t i = 0; i < sg.size(); i++) if (sg[i].t >= 0) bytr[sg[i].t].push_back((int)i);
    FILE* fo = fopen(argv[7], "w");
    const uint64_t MASK = (n * 4 == 64) ? ~0ULL : ((1ULL << (4 * n)) - 1);
    int buf[256];
    long nok = 0, namb = 0, nnone = 0;
    for (size_t t = 0; t < TR.size(); t++) {
      if (bytr[t].empty()) continue;
      const Trail& T = TR[t];
      // stream the cyclic word once (+ n-1 letters of wrap); windows matching a first or a last window are recorded
      // with the slice in which they start (the window start lies in the current or the previous slice)
      struct Hit { int64_t st; uint32_t r; int j, k; int64_t delta; };
      vector<vector<Hit>> hf(bytr[t].size()); vector<vector<int64_t>> hl(bytr[t].size());
      unordered_map<uint64_t, vector<int>> fmap, lmap;
      for (size_t q = 0; q < bytr[t].size(); q++) { fmap[sg[bytr[t][q]].fw].push_back((int)q); lmap[sg[bytr[t][q]].lw].push_back((int)q); }
      uint64_t c = 0; int64_t p = 0; int first[32]; int nfirst = 0;
      Slice cur, prv; int64_t curoff = 0, prvoff = -1; bool havecur = false;
      auto push = [&](int letter) {
        if (nfirst < n) first[nfirst++] = letter;
        c = ((c << 4) | (uint64_t)letter) & MASK;
        if (p >= n - 1) {
          int64_t st = p - (n - 1);
          if (st < T.R) {
            auto f1 = fmap.find(c);
            if (f1 != fmap.end()) for (int q : f1->second) { Hit hh; hh.st = st; const Slice* sp = (st >= curoff) ? &cur : &prv; int64_t so = (st >= curoff) ? curoff : prvoff;
                hh.r = sp->r; hh.j = sp->j; hh.k = sp->k; hh.delta = st - so; hf[q].push_back(hh); }
            auto f2 = lmap.find(c);
            if (f2 != lmap.end()) for (int q : f2->second) hl[q].push_back(st);
          }
        }
        p++;
      };
      int64_t off = 0;
      for_slices((int)t, [&](const Slice& s) {
        if (havecur) { prv = cur; prvoff = curoff; } cur = s; curoff = off; havecur = true;
        int m = slice_letters(s, T.flip, buf); for (int q = 0; q < m; q++) push(buf[q]); off += m; return true; });
      if (off != T.R) { fprintf(stderr, "trail %zu length %lld != R %lld\n", t, (long long)off, (long long)T.R); return 5; }
      // wrap: windows starting in the last n-1 letters start in the last slice (slices are longer than n)
      for (int q = 0; q < n - 1; q++) push(first[q]);
      for (size_t q = 0; q < bytr[t].size(); q++) {
        const Sg& s = sg[bytr[t][q]];
        int64_t span = s.last - s.first;
        vector<Hit> good;
        sort(hl[q].begin(), hl[q].end());
        for (auto& h0 : hf[q]) { int64_t e = (h0.st + span) % T.R; if (binary_search(hl[q].begin(), hl[q].end(), e)) good.push_back(h0); }
        Hit z; z.st = -1; z.r = 0; z.j = -1; z.k = -1; z.delta = 0;
        Hit hb = good.empty() ? (hf[q].empty() ? z : hf[q][0]) : good[0];
        if (good.size() == 1) nok++; else if (good.empty()) nnone++; else namb++;
        fprintf(fo, "%d %d %lld %zu %zu %u %d %d %lld %lld\n", bytr[t][q], (int)t, (long long)hb.st, hf[q].size(), good.size(),
                hb.r, hb.j, hb.k, (long long)hb.delta, (long long)T.R);
      }
    }
    fclose(fo);
    fprintf(stderr, "segments located: unique %ld, ambiguous %ld, not found %ld\n", nok, namb, nnone);
    return 0;
  }
  if (mode == "align") {
    // align SEGS LOC OUT < word: every segment's region (its first window .. the next segment's first window) as
    // runs of its trail ("t a len") and literal chunks ("L letters"), found by streaming the word against the trail
    FILE* fs = fopen(argv[6], "r"); char line[512]; vector<int> st; vector<int64_t> sf;
    while (fgets(line, sizeof line, fs)) { int t; long long a; if (sscanf(line, "%d %lld", &t, &a) == 2) { st.push_back(t); sf.push_back(a); } }
    fclose(fs);
    vector<int64_t> soff(st.size(), -1);
    { FILE* fl = fopen(argv[7], "r"); while (fgets(line, sizeof line, fl)) { int i, t; long long off; if (sscanf(line, "%d %d %lld", &i, &t, &off) == 3) soff[i] = off; } fclose(fl); }
    FILE* fo = fopen(argv[8], "w");
    // word ring buffer with absolute positions
    const int64_t RB = 1 << 22; vector<uint8_t> ring(RB); int64_t loaded = 0; bool eof = false;
    static unsigned char ib[1 << 20];
    auto ensure = [&](int64_t p) { while (!eof && loaded <= p) { size_t g = fread(ib, 1, sizeof ib, stdin); if (g == 0) { eof = true; break; }
        for (size_t q = 0; q < g; q++) { int v = val(ib[q]); if (v < 0) continue; ring[loaded & (RB - 1)] = (uint8_t)v; loaded++; } } return p < loaded; };
    auto W = [&](int64_t p) { return (int)ring[p & (RB - 1)]; };
    long nedit = 0, nlit = 0, nfail = 0;
    for (size_t i = 0; i < st.size(); i++) {
      int64_t a0 = sf[i], a1;
      if (i + 1 < st.size()) a1 = sf[i + 1]; else if (argc > 9) a1 = atoll(argv[9]); else { ensure(INT64_MAX - 1); a1 = loaded; if (a1 - a0 > RB - 1024) { fprintf(stderr, "last region too long for the ring: pass WORDLEN\n"); return 6; } }
      Cursor c; c.init(st[i], soff[i] < 0 ? 0 : soff[i]);
      int64_t p = a0; int64_t runstart = c.off, runlen = 0; string out;
      auto close_run = [&]() { if (runlen > 0) { char b[96]; snprintf(b, sizeof b, "%d %lld %lld\n", st[i], (long long)runstart, (long long)runlen); out += b; } runlen = 0; };
      while (p < a1) {
        ensure(p + 200); if (!ensure(p)) { fprintf(stderr, "word ended inside a region\n"); return 6; }
        if (W(p) == c.peek()) { if (runlen == 0) runstart = c.off; runlen++; p++; c.next(); continue; }
        // mismatch: smallest (m1 word letters inserted, m2 trail letters dropped) after which 40 letters agree
        int best1 = -1, best2 = -1; const int LIM = 64, CMP = 40;
        for (int tot = 1; tot <= 2 * LIM && best1 < 0; tot++)
          for (int m1 = 0; m1 <= tot && m1 <= LIM; m1++) {
            int m2 = tot - m1; if (m2 > LIM) continue;
            int64_t L = min<int64_t>(CMP, a1 - (p + m1)); if (L < 13 && p + m1 < a1) continue;
            Cursor d = c; for (int q = 0; q < m2; q++) d.next();
            bool ok = true; for (int64_t q = 0; q < L && ok; q++) { if (W(p + m1 + q) != d.peek()) ok = false; d.next(); }
            if (ok) { best1 = m1; best2 = m2; break; }
          }
        if (best1 < 0) {  // the rest of the region is literal
          close_run(); out += "L "; for (int64_t q = p; q < a1; q++) { if (!ensure(q)) { fprintf(stderr, "word ended inside a region\n"); return 6; } out += AL[W(q)]; } out += "\n"; nfail++; p = a1; break; }
        close_run(); nedit++;
        if (best1 > 0) { out += "L "; for (int q = 0; q < best1; q++) out += AL[W(p + q)]; out += "\n"; nlit += best1; p += best1; }
        for (int q = 0; q < best2; q++) c.next();
      }
      close_run();
      fprintf(fo, "# %zu\n%s", i, out.c_str());
    }
    fclose(fo);
    fprintf(stderr, "align: segments %zu, edits %ld, literal letters %ld, regions ending in literal %ld, word letters %lld\n", st.size(), nedit, nlit, nfail, (long long)loaded);
    return 0;
  }
  if (mode == "assemble") {
    // assemble PIECES OUT: PIECES lines "t a l" (l letters of trail t from offset a, a whole piece that starts and ends
    // with a permutation window) or "L letters"; consecutive pieces are joined with the largest overlap k <= n-1
    // (suffix of the previous piece = prefix of the next); OUT = plan with the overlaps removed; prints the length.
    FILE* fp = fopen(argv[6], "r"); vector<int> et; vector<int64_t> ea, el; vector<string> lit;
    { char* line = NULL; size_t cap = 0; ssize_t got;
      while ((got = getline(&line, &cap, fp)) > 0) { if (line[0] == '#') continue;
        if (line[0] == 'L') { string s2; for (ssize_t q = 1; q < got; q++) if (val(line[q]) >= 0) s2 += line[q];
          et.push_back(-1); ea.push_back((int64_t)lit.size()); el.push_back((int64_t)s2.size()); lit.push_back(s2); continue; }
        int t; long long a, l; if (sscanf(line, "%d %lld %lld", &t, &a, &l) == 3) { et.push_back(t); ea.push_back(a); el.push_back(l); } }
      free(line); fclose(fp); }
    auto letters = [&](size_t e, int64_t from, int64_t cnt, vector<int>& out) {   // letters from..from+cnt-1 of piece e
      out.clear();
      if (et[e] == -1) { for (int64_t q = 0; q < cnt; q++) out.push_back(val(lit[ea[e]][from + q])); return; }
      Cursor c; c.init(et[e], ea[e] + from); for (int64_t q = 0; q < cnt; q++) { out.push_back(c.peek()); c.next(); } };
    FILE* fo = fopen(argv[7], "w"); long long total = 0; map<int, long> hov; vector<int> A, B;
    for (size_t e = 0; e < et.size(); e++) {
      int ov = 0;
      if (e > 0) {
        int m = (int)min<int64_t>(n - 1, min(el[e - 1], el[e]));
        letters(e - 1, el[e - 1] - m, m, A); letters(e, 0, m, B);
        for (int k = m; k >= 1; k--) { bool ok = true; for (int q = 0; q < k && ok; q++) if (A[m - k + q] != B[q]) ok = false; if (ok) { ov = k; break; } }
        hov[ov]++;
      }
      if (et[e] == -1) { fprintf(fo, "L %s\n", lit[ea[e]].substr(ov).c_str()); }
      else fprintf(fo, "%d %lld %lld\n", et[e], (long long)(ea[e] + ov), (long long)(el[e] - ov));
      total += el[e] - ov;
    }
    fclose(fo);
    fprintf(stderr, "assemble: pieces %zu length %lld; overlaps:", et.size(), total); for (auto& kv : hov) fprintf(stderr, " %d:%ld", kv.first, kv.second); fprintf(stderr, "\n");
    return 0;
  }
  if (mode == "build") {
    // PLAN lines: "t a l" (l letters of trail t from offset a) or "L letters" (literal); lines starting with # skipped
    FILE* fp = fopen(argv[6], "r"); vector<int> et; vector<int64_t> ea, el; vector<string> lit;
    { char* line = NULL; size_t cap = 0; ssize_t got;
      while ((got = getline(&line, &cap, fp)) > 0) { if (line[0] == '#') continue;
        if (line[0] == 'L') { string s; for (ssize_t q = 1; q < got; q++) if (val(line[q]) >= 0) s += line[q];
          et.push_back(-1); ea.push_back((int64_t)lit.size()); el.push_back((int64_t)s.size()); lit.push_back(s); continue; }
        int t; long long a, l; if (sscanf(line, "%d %lld %lld", &t, &a, &l) == 3) { et.push_back(t); ea.push_back(a); el.push_back(l); } }
      free(line); fclose(fp); }
    static unsigned char ob[1 << 20]; size_t ol = 0; Sha256 sh; uint64_t total = 0;
    auto flush = [&]() { fwrite(ob, 1, ol, stdout); sh.update(ob, ol); total += ol; ol = 0; };
    auto sink = [&](const int* p, int m) { for (int q = 0; q < m; q++) { ob[ol++] = (unsigned char)AL[p[q]]; if (ol == sizeof ob) flush(); } };
    // one cursor per trail, advanced forward when the next run of that trail starts at or after it (runs of one
    // piece come in increasing order), re-initialised otherwise
    unordered_map<int, Cursor> cur;
    for (size_t e = 0; e < et.size(); e++) {
      if (et[e] == -1) { const string& s = lit[ea[e]]; for (char ch : s) { ob[ol++] = (unsigned char)ch; if (ol == sizeof ob) flush(); } continue; }
      if (et[e] < 0 || et[e] >= (int)TR.size()) { fprintf(stderr, "bad trail %d\n", et[e]); return 4; }
      int t = et[e]; int64_t R = TR[t].R, a = ((ea[e] % R) + R) % R;
      auto it = cur.find(t);
      bool reuse = false;
      if (it != cur.end()) { int64_t d = (a - it->second.off + R) % R; if (d < 4096) { for (int64_t q = 0; q < d; q++) it->second.next(); reuse = true; } }
      if (!reuse) { Cursor c; c.init(t, a); cur[t] = c; it = cur.find(t); }
      Cursor& c = it->second;
      for (int64_t q = 0; q < el[e]; q++) { ob[ol++] = (unsigned char)AL[c.peek()]; if (ol == sizeof ob) flush(); c.next(); }
    }
    flush(); fflush(stdout);
    unsigned char d[32]; sh.final(d);
    fprintf(stderr, "build: events %zu length %llu sha256 ", et.size(), (unsigned long long)total);
    for (int i = 0; i < 32; i++) fprintf(stderr, "%02x", d[i]);
    fprintf(stderr, "\n");
    return 0;
  }
  if (mode == "options") {
    FILE* fl = fopen(argv[6], "r"); vector<int> ts; { int t; while (fscanf(fl, "%d", &t) == 1) ts.push_back(t); fclose(fl); }
    FILE* fo = fopen(argv[7], "w"); vector<uint8_t> lett; int buf[256];
    for (int t : ts) {
      const Trail& T = TR[t]; lett.clear();
      for_slices(t, [&](const Slice& s) { int m = slice_letters(s, T.flip, buf); lett.insert(lett.end(), buf, buf + m); return true; });
      int64_t R = T.R;
      for (int q = 0; q < n + H + 4; q++) lett.push_back(lett[q % R]);
      // permutation windows
      vector<char> perm(R, 0); int cnt[16] = {0}, dist = 0;
      for (int64_t p = 0; p < R + n - 1; p++) {
        if (cnt[lett[p]]++ == 0) dist++;
        if (p >= n) { if (--cnt[lett[p - n]] == 0) dist--; }
        if (p >= n - 1 && dist == n) perm[(p - (n - 1)) % R] = 1;
      }
      int64_t lastp = -1, firstp = -1; for (int64_t p = 0; p < R; p++) if (perm[p]) { if (firstp < 0) firstp = p; lastp = p; }
      fprintf(fo, "T %d %lld\n", t, (long long)R);
      int64_t prev = lastp - R;
      for (int64_t p = 0; p < R; p++) {
        if (!perm[p]) continue;
        int64_t g = p - prev; prev = p;
        if (g < 1 || g > 3) continue;
        char sk[32], ek[32];
        for (int q = 0; q < 12; q++) { sk[q] = AL[lett[(p + q) % R]]; ek[q] = AL[lett[((p + 1 - g + q) % R + R) % R]]; }
        sk[12] = ek[12] = 0;
        fprintf(fo, "%lld %lld %s %s\n", (long long)p, (long long)g, sk, ek);
      }
    }
    fclose(fo); return 0;
  }
  if (mode == "cutat") {
    // cutat QUERIES OUT: lines "t b" -> "t b R g startkey12 endkey12": the trail cut open at offset b and written as
    // one piece of R + n - g letters (g = distance from the previous permutation window, cyclically)
    FILE* fq = fopen(argv[6], "r"); vector<pair<int, int64_t>> qs; { int t; long long a; while (fscanf(fq, "%d %lld", &t, &a) == 2) qs.push_back({t, (int64_t)a}); fclose(fq); }
    FILE* fo = fopen(argv[7], "w");
    for (auto& q : qs) {
      int t = q.first; int64_t b = q.second, R = TR[t].R; const int BK = 24, FW = 30;
      vector<int> L; auto sink = [&](const int* p, int m) { for (int z = 0; z < m; z++) L.push_back(p[z]); };
      emit(t, b - BK, BK + FW, sink);  // letters b-BK .. b+FW-1
      auto isperm = [&](int i) { int seen = 0; for (int z = 0; z < n; z++) { int c = L[i + z]; if (seen >> c & 1) return false; seen |= 1 << c; } return true; };
      int g = -1; for (int d = 1; d <= BK - 1; d++) if (isperm(BK - d)) { g = d; break; }
      char sk[16], ek[16];
      for (int z = 0; z < 12; z++) { sk[z] = AL[L[BK + z]]; ek[z] = AL[L[BK + 1 - g + z]]; }
      sk[12] = ek[12] = 0;
      fprintf(fo, "%d %lld %lld %d %d %s %s\n", t, (long long)b, (long long)R, g, isperm(BK) ? 1 : 0, sk, ek);
    }
    fclose(fo); return 0;
  }
  if (mode == "where") {
    // where QUERIES OUT: lines "t a" -> "t a r j k v c delta slicelen" (slice of trail t containing offset a)
    FILE* fq = fopen(argv[6], "r"); vector<pair<int, int64_t>> qs; { int t; long long a; while (fscanf(fq, "%d %lld", &t, &a) == 2) qs.push_back({t, (int64_t)a}); fclose(fq); }
    vector<int> ord(qs.size()); for (size_t i = 0; i < qs.size(); i++) ord[i] = (int)i;
    sort(ord.begin(), ord.end(), [&](int a, int b) { return qs[a] < qs[b]; });
    vector<string> res(qs.size());
    size_t qi = 0;
    while (qi < ord.size()) {
      int t = qs[ord[qi]].first; int64_t off = 0;
      for_slices(t, [&](const Slice& s) {
        int64_t sl = slice_len(s);
        while (qi < ord.size() && qs[ord[qi]].first == t && qs[ord[qi]].second < off + sl) {
          char b[200]; snprintf(b, sizeof b, "%d %lld %u %d %d %d %d %lld %lld", t, (long long)qs[ord[qi]].second, s.r, s.j, s.k, (int)V[s.r], s.c, (long long)(qs[ord[qi]].second - off), (long long)sl);
          res[ord[qi]] = b; qi++; }
        off += sl; return qi < ord.size() && qs[ord[qi]].first == t; });
      while (qi < ord.size() && qs[ord[qi]].first == t) { res[ord[qi]] = "beyond"; qi++; }
    }
    FILE* fo = fopen(argv[7], "w"); for (auto& s : res) fprintf(fo, "%s\n", s.c_str()); fclose(fo);
    return 0;
  }
  if (mode == "findpos") {
    FILE* fq = fopen(argv[6], "r"); struct Qy { uint32_t r; int j, k; int64_t delta; int t; int64_t off; };
    vector<Qy> qs; { unsigned r; int j, k; long long d; while (fscanf(fq, "%u %d %d %lld", &r, &j, &k, &d) == 4) qs.push_back({r, j, k, (int64_t)d, -1, -1}); fclose(fq); }
    unordered_map<uint64_t, vector<int>> idx;
    for (size_t i = 0; i < qs.size(); i++) idx[((uint64_t)qs[i].r << 8) | (uint64_t)qs[i].j].push_back((int)i);
    for (size_t t = 0; t < TR.size(); t++) {
      int64_t off = 0;
      for_slices((int)t, [&](const Slice& s) {
        auto it = idx.find(((uint64_t)s.r << 8) | (uint64_t)s.j);
        if (it != idx.end()) for (int i : it->second) if (qs[i].k == s.k) { qs[i].t = (int)t; qs[i].off = off + qs[i].delta; }
        off += slice_len(s); return true; });
    }
    FILE* fo = fopen(argv[7], "w"); long nf = 0;
    for (auto& q : qs) { fprintf(fo, "%u %d %d %lld %d %lld\n", q.r, q.j, q.k, (long long)q.delta, q.t, (long long)q.off); if (q.t < 0) nf++; }
    fclose(fo); fprintf(stderr, "findpos: %zu queries, not found %ld\n", qs.size(), nf);
    return 0;
  }
  fprintf(stderr, "unknown mode\n"); return 1;
}
