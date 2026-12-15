// Canonical Detour (version 1) token-stream encoder, written from the Almanac spec
// (almanac/llms-full.txt, "The Detour format"). Pipe the output into xz to get a .detour file:
//   detour_encode N < word.txt | xz --format=xz --lzma2=preset=9e,lc=0,lp=0,pb=0 > word.detour
// The alphabet is the first N characters of 0123456789ABCDEF. A single trailing newline (if present)
// is treated like any other byte (a literal) exactly as the reference encoder would, so strip it first
// if the word should have none.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>

static std::vector<unsigned char> out;
static void putv(uint64_t v) {
    do { unsigned char b = v & 0x7f; v >>= 7; if (v) b |= 0x80; out.push_back(b); } while (v);
}
static void flush_out() { fwrite(out.data(), 1, out.size(), stdout); out.clear(); }

// ---- minimal SHA-256 ----
struct Sha256 {
    uint32_t h[8]; uint64_t len = 0; unsigned char buf[64]; size_t bl = 0;
    static uint32_t rotr(uint32_t x, int r) { return (x >> r) | (x << (32 - r)); }
    Sha256() { const uint32_t iv[8] = {0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19}; memcpy(h, iv, sizeof h); }
    void block(const unsigned char *p) {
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
    void update(const unsigned char *p, size_t n) { len += n; while (n) { size_t t = 64 - bl; if (t > n) t = n; memcpy(buf + bl, p, t); bl += t; p += t; n -= t; if (bl == 64) { block(buf); bl = 0; } } }
    void final(unsigned char out32[32]) {
        uint64_t bits = len * 8; unsigned char pad = 0x80; update(&pad, 1); unsigned char z = 0;
        while (bl != 56) update(&z, 1);
        unsigned char lb[8]; for (int i = 0; i < 8; i++) lb[i] = (unsigned char)(bits >> (56 - 8 * i));
        update(lb, 8);
        for (int i = 0; i < 8; i++) { out32[4*i] = h[i] >> 24; out32[4*i+1] = h[i] >> 16; out32[4*i+2] = h[i] >> 8; out32[4*i+3] = h[i]; }
    }
};

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: detour_encode N < word > tokens\n"); return 1; }
    int n = atoi(argv[1]);
    if (n < 2 || n > 16) { fprintf(stderr, "bad n\n"); return 1; }
    const char *ALPHA = "0123456789ABCDEF";
    // read the whole input
    std::vector<unsigned char> w;
    { static unsigned char b[1 << 20]; size_t g; while ((g = fread(b, 1, sizeof b, stdin)) > 0) w.insert(w.end(), b, b + g); }
    size_t L = w.size();
    int val[256]; for (int i = 0; i < 256; i++) val[i] = -1;
    for (int i = 0; i < n; i++) val[(unsigned char)ALPHA[i]] = i;
    // window starts
    std::vector<uint64_t> win;  // positions p where w[p..p+n-1] is a permutation of the alphabet
    {
        int cnt[256] = {0}; int distinct = 0, bad = 0;
        for (size_t i = 0; i < L; i++) {
            unsigned char c = w[i];
            if (val[c] < 0) bad++; else { if (cnt[c]++ == 0) distinct++; }
            if (i >= (size_t)n) { unsigned char d = w[i - n]; if (val[d] < 0) bad--; else { if (--cnt[d] == 0) distinct--; } }
            if (i + 1 >= (size_t)n && bad == 0 && distinct == n) win.push_back(i + 1 - n);
        }
    }
    uint64_t fact[21]; fact[0] = 1; for (int i = 1; i <= 20; i++) fact[i] = fact[i-1] * i;
    uint64_t codebase[18]; codebase[1] = 0; for (int k = 2; k <= 17; k++) codebase[k] = codebase[k-1] + fact[k-1];
    // header
    out.insert(out.end(), {'D','e','t','o','u','r'}); out.push_back(1); out.push_back((unsigned char)n);
    for (int i = 0; i < n; i++) out.push_back((unsigned char)ALPHA[i]);
    uint64_t G = 0;
    auto lit = [&](size_t a, size_t b) {  // literal bytes w[a..b)
        while (a < b) { size_t m = b - a; if (m > (1u << 20)) m = 1u << 20; putv(G); G = 0; putv(2); putv(m); out.insert(out.end(), w.begin() + a, w.begin() + a + m); a += m; if (out.size() > (1 << 24)) flush_out(); }
    };
    auto rank_of = [&](size_t p, int k) -> uint64_t {  // window at p, step of weight k: dropped w[p..p+k), added w[p+n..p+n+k)
        unsigned char ref[17]; int used[17] = {0};
        for (int i = 0; i < k; i++) ref[i] = w[p + k - 1 - i];
        uint64_t r = 0;
        for (int j = 0; j < k; j++) {
            unsigned char a = w[p + n + j]; int pos = 0, found = -1;
            for (int i = 0; i < k; i++) { if (used[i]) continue; if (ref[i] == a) { found = i; break; } pos++; }
            if (found < 0) { fprintf(stderr, "internal: added letter not among dropped\n"); exit(4); }
            used[found] = 1; r += (uint64_t)pos * fact[k - 1 - j];
        }
        return r;
    };
    size_t prevEnd = 0;  // end (exclusive) of material already emitted
    size_t i = 0, W = win.size();
    int c[18];
    while (i < W) {
        size_t p = win[i];
        lit(prevEnd, p);            // bytes before this window
        putv(G); G = 0; putv(1);    // START
        out.insert(out.end(), w.begin() + p, w.begin() + p + n);
        memset(c, 0, sizeof c);
        // walk the run of windows connected by steps (gap <= n)
        size_t j = i;
        while (j + 1 < W && win[j + 1] - win[j] <= (uint64_t)n) {
            size_t q = win[j]; int k = (int)(win[j + 1] - q);
            // default step?
            int d = 0; for (int t = 1; t <= n - 1; t++) if (c[t] < n - t) { d = t; break; }
            if (d && k == d && rank_of(q, k) == 0) {
                G++; c[d]++; for (int t = 1; t < d; t++) c[t] = 0; j++; continue;
            }
            // detour from window j
            size_t e = j; int wt = 0;
            for (;;) {
                int kk = (int)(win[e + 1] - win[e]);
                if (wt + kk > n) break;
                wt += kk; e++;
                if (!(e + 1 < W && win[e + 1] - win[e] <= (uint64_t)n)) break;  // no step from e
                if (win[e + 1] - win[e] == 1) break;                            // next step has weight 1
            }
            uint64_t r = rank_of(q, wt);
            putv(G); G = 0; putv(3 + codebase[wt] + r);
            memset(c, 0, sizeof c);
            j = e;
            if (out.size() > (1 << 24)) flush_out();
        }
        prevEnd = win[j] + n;
        i = j + 1;
    }
    lit(prevEnd, L);
    putv(G); G = 0; putv(0);
    Sha256 sh; sh.update(w.data(), L); unsigned char dg[32]; sh.final(dg);
    out.insert(out.end(), dg, dg + 32);
    flush_out();
    fprintf(stderr, "{\"n\":%d,\"length\":%zu,\"windows\":%zu,\"sha256\":\"", n, L, (size_t)W);
    for (int t = 0; t < 32; t++) fprintf(stderr, "%02x", dg[t]);
    fprintf(stderr, "\"}\n");
    return 0;
}
