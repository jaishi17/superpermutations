// detour_stream N < word > tokens   (build13)
// Streaming version of CA/tools/detour_encode.cpp (canonical Detour v1 token stream, same output byte for byte):
// that encoder keeps the whole word and a vector of all window positions in memory (~60 GB at n = 13); this one
// keeps a 4 MB ring of letters and a short queue of upcoming permutation windows.  Pipe into
//   xz --format=xz --lzma2=preset=9e,lc=0,lp=0,pb=0
// JSON (n, length, windows, sha256) on stderr as the original.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <deque>
#include <string>

static std::vector<unsigned char> out;
static void putv(uint64_t v) { do { unsigned char b = v & 0x7f; v >>= 7; if (v) b |= 0x80; out.push_back(b); } while (v); }
static void flush_out() { fwrite(out.data(), 1, out.size(), stdout); out.clear(); }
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
  void update(const unsigned char* p, size_t n) { len += n; while (n) { size_t t = 64 - bl; if (t > n) t = n; memcpy(buf + bl, p, t); bl += t; p += t; n -= t; if (bl == 64) { block(buf); bl = 0; } } }
  void final(unsigned char out32[32]) {
    uint64_t bits = len * 8; unsigned char pad = 0x80; update(&pad, 1); unsigned char z = 0;
    while (bl != 56) update(&z, 1);
    unsigned char lb[8]; for (int i = 0; i < 8; i++) lb[i] = (unsigned char)(bits >> (56 - 8 * i));
    update(lb, 8);
    for (int i = 0; i < 8; i++) { out32[4*i] = h[i] >> 24; out32[4*i+1] = h[i] >> 16; out32[4*i+2] = h[i] >> 8; out32[4*i+3] = h[i]; }
  }
};

static const uint64_t RB = 1ULL << 22;  // ring of letters
static unsigned char ring[RB];
static uint64_t loaded = 0; static bool eof_ = false; static Sha256 sh;
static int n; static int val[256];
// scanner state: windows found up to position scan (exclusive end of the last checked window start + n)
static uint64_t scanned = 0;  // next window start to check
static int cnt[256]; static int distinct = 0, bad = 0;
static std::deque<uint64_t> wq;  // upcoming permutation window starts (>= current)
static unsigned char ib[1 << 20];
static bool load_more() {
  if (eof_) return false;
  size_t room = sizeof ib; size_t g = fread(ib, 1, room, stdin);
  if (g == 0) { eof_ = true; return false; }
  sh.update(ib, g);
  for (size_t q = 0; q < g; q++) ring[(loaded + q) & (RB - 1)] = ib[q];
  loaded += g; return true;
}
static inline unsigned char W(uint64_t p) { return ring[p & (RB - 1)]; }
// advance the window scan so that every window starting below `upto` has been checked (or the input ended)
static void scan_to(uint64_t upto) {
  while (scanned < upto) {
    uint64_t endpos = scanned + n;  // window [scanned, scanned+n)
    while (loaded < endpos) if (!load_more()) return;
    // incremental counts: we maintain counts for window [scanned, scanned+n) using letters added/removed
    if (scanned == 0) {
      for (int i = 0; i < n; i++) { unsigned char c = W(i); if (val[c] < 0) bad++; else if (cnt[c]++ == 0) distinct++; }
    } else {
      unsigned char a = W(scanned + n - 1); if (val[a] < 0) bad++; else if (cnt[a]++ == 0) distinct++;
      unsigned char d = W(scanned - 1); if (val[d] < 0) bad--; else if (--cnt[d] == 0) distinct--;
    }
    if (bad == 0 && distinct == n) wq.push_back(scanned);
    scanned++;
  }
}
// k-th upcoming window (0 = front); returns false if it does not exist (input ended)
static bool getw(size_t k, uint64_t& p) {
  while (wq.size() <= k) { uint64_t before = scanned; scan_to(scanned + 4096); if (scanned == before) return false; }
  p = wq[k]; return true;
}
static uint64_t fact[21];
static uint64_t rank_of(uint64_t p, int k) {
  unsigned char ref[17]; int used[17] = {0};
  for (int i = 0; i < k; i++) ref[i] = W(p + k - 1 - i);
  uint64_t r = 0;
  for (int j = 0; j < k; j++) {
    unsigned char a = W(p + n + j); int pos = 0, found = -1;
    for (int i = 0; i < k; i++) { if (used[i]) continue; if (ref[i] == a) { found = i; break; } pos++; }
    if (found < 0) { fprintf(stderr, "internal: added letter not among dropped\n"); exit(4); }
    used[found] = 1; r += (uint64_t)pos * fact[k - 1 - j];
  }
  return r;
}
static uint64_t G = 0;
static std::vector<unsigned char> litbuf;
static void lit_flush_full() {  // emit full 1 MiB chunks
  const size_t CH = 1u << 20;
  size_t off = 0;
  while (litbuf.size() - off >= CH) { putv(G); G = 0; putv(2); putv(CH); out.insert(out.end(), litbuf.begin() + off, litbuf.begin() + off + CH); off += CH; if (out.size() > (1 << 24)) flush_out(); }
  litbuf.erase(litbuf.begin(), litbuf.begin() + off);
}
static void lit_flush_all() { lit_flush_full(); if (!litbuf.empty()) { putv(G); G = 0; putv(2); putv(litbuf.size()); out.insert(out.end(), litbuf.begin(), litbuf.end()); litbuf.clear(); } }
// append literal bytes [a, b) of the word (they must still be in the ring)
static void lit_add(uint64_t a, uint64_t b) { if (b > a && loaded - a > RB - 4096) { fprintf(stderr, "literal stretch longer than the ring\n"); exit(5); } for (uint64_t q = a; q < b; q++) { litbuf.push_back(W(q)); if (litbuf.size() >= (2u << 20)) lit_flush_full(); } }

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: detour_stream N < word > tokens\n"); return 1; }
  n = atoi(argv[1]); if (n < 2 || n > 16) { fprintf(stderr, "bad n\n"); return 1; }
  const char* ALPHA = "0123456789ABCDEF";
  for (int i = 0; i < 256; i++) val[i] = -1; for (int i = 0; i < n; i++) val[(unsigned char)ALPHA[i]] = i;
  fact[0] = 1; for (int i = 1; i <= 20; i++) fact[i] = fact[i - 1] * i;
  uint64_t codebase[18]; codebase[1] = 0; for (int k = 2; k <= 17; k++) codebase[k] = codebase[k - 1] + fact[k - 1];
  out.insert(out.end(), {'D','e','t','o','u','r'}); out.push_back(1); out.push_back((unsigned char)n);
  for (int i = 0; i < n; i++) out.push_back((unsigned char)ALPHA[i]);
  uint64_t prevEnd = 0, nwin = 0;
  int c[18];
  // wq holds windows not yet consumed; consumed windows are popped from the front
  for (;;) {
    uint64_t p;
    // literal bytes before the next window; long literal stretches are flushed in pieces (ring safety)
    for (;;) {
      if (!wq.empty()) break;
      uint64_t before = scanned; scan_to(scanned + 4096);
      if (wq.empty()) { // no window yet in what was scanned: the letters below scanned - n + 1 are literal for sure
        uint64_t safe = scanned >= (uint64_t)n ? scanned - n + 1 : 0; if (safe > prevEnd) { lit_add(prevEnd, safe); prevEnd = safe; }
        if (scanned == before) break; }
    }
    if (wq.empty()) break;
    p = wq.front();
    lit_add(prevEnd, p); lit_flush_all();
    putv(G); G = 0; putv(1);
    for (int i = 0; i < n; i++) out.push_back(W(p + i));
    memset(c, 0, sizeof c);
    // run: windows wq[0], wq[1], ... connected by gaps <= n; j indexes into wq (relative)
    size_t j = 0;
    uint64_t wj = p, wn;
    while (getw(j + 1, wn) && wn - wj <= (uint64_t)n) {
      int k = (int)(wn - wj);
      int d = 0; for (int t = 1; t <= n - 1; t++) if (c[t] < n - t) { d = t; break; }
      if (d && k == d && rank_of(wj, k) == 0) { G++; c[d]++; for (int t = 1; t < d; t++) c[t] = 0; j++; wj = wn; continue; }
      size_t e = j; int wt = 0; uint64_t we = wj;
      for (;;) {
        uint64_t we1; getw(e + 1, we1);
        int kk = (int)(we1 - we);
        if (wt + kk > n) break;
        wt += kk; e++; we = we1;
        uint64_t we2;
        if (!(getw(e + 1, we2) && we2 - we <= (uint64_t)n)) break;
        if (we2 - we == 1) break;
      }
        if (loaded - wj > RB - 4096) { fprintf(stderr, "lookahead overran the ring\n"); exit(5); }
      uint64_t r = rank_of(wj, wt);
      putv(G); G = 0; putv(3 + codebase[wt] + r);
      memset(c, 0, sizeof c);
      j = e; wj = we;
      if (out.size() > (1 << 24)) flush_out();
      // drop consumed windows from the queue front to keep it short (keep index j valid)
      if (j > 4096) { wq.erase(wq.begin(), wq.begin() + j); nwin += j; j = 0; }
    }
    prevEnd = wj + n;
    wq.erase(wq.begin(), wq.begin() + j + 1); nwin += j + 1;
    if (out.size() > (1 << 24)) flush_out();
  }
  // trailing literal
  while (load_more()) {}
  lit_add(prevEnd, loaded); lit_flush_all();
  putv(G); G = 0; putv(0);
  unsigned char dg[32]; sh.final(dg);
  out.insert(out.end(), dg, dg + 32);
  flush_out();
  fprintf(stderr, "{\"n\":%d,\"length\":%llu,\"windows\":%llu,\"sha256\":\"", n, (unsigned long long)loaded, (unsigned long long)nwin);
  for (int t = 0; t < 32; t++) fprintf(stderr, "%02x", dg[t]);
  fprintf(stderr, "\"}\n");
  return 0;
}
