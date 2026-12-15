// detourcheck - FAST, LOW-MEMORY checks straight from a Detour file (own tool; same decoding rules as
// tools/detour_decode.cpp, written from the Almanac's Detour spec).  No word file, no pipe of letters.
//   detourcheck check N FILE K P          every permutation occurs?            memory P * ceil(N!/K) bits
//   detourcheck del   N FILE K P [OUT]    letters that can be deleted          same + the repeated permutations
// FILE: a Detour file, plain or xz-compressed (read with "xz -dc").  The permutations are split into K classes of
// consecutive Lehmer ranks; a pass decodes the whole word once and checks P classes.  Pass 1 also computes the
// sha256 of the decoded word and compares it with the Detour trailer (the decode check).  Every pass must see the
// same length and FNV-1a hash.  "del": as bin/spcheckp del (letter p deletable iff no window containing p is a
// permutation that occurs exactly once).
// Speed: default steps of weight 1 come in runs (an odometer: c[1] < n - 1); a run of r weight-1 steps writes the
// first r letters of the window and rotates it, so it is emitted as one block.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <vector>
#include <algorithm>
#include <string>
#define COMMON_DIGEST_FOR_OPENSSL
#include <CommonCrypto/CommonDigest.h>
static std::vector<unsigned char> load(const char* path) {      // plain Detour, or xz-compressed (magic FD 37 7A 58 5A 00)
    FILE* f = fopen(path, "rb"); if (!f) { perror(path); exit(2); }
    std::vector<unsigned char> d; unsigned char b[1 << 16]; size_t g;
    while ((g = fread(b, 1, sizeof b, f)) > 0) d.insert(d.end(), b, b + g);
    fclose(f);
    static const unsigned char XZ[6] = {0xFD, '7', 'z', 'X', 'Z', 0x00};
    if (d.size() >= 6 && !memcmp(d.data(), XZ, 6)) {
        FILE* p = popen((std::string("xz -dc '") + path + "'").c_str(), "r"); if (!p) { perror("xz"); exit(2); }
        d.clear(); while ((g = fread(b, 1, sizeof b, p)) > 0) d.insert(d.end(), b, b + g);
        if (pclose(p)) { fprintf(stderr, "xz failed\n"); exit(2); }
    }
    return d;
}
struct Dec {
    const std::vector<unsigned char>& D; size_t pos = 0;
    Dec(const std::vector<unsigned char>& d) : D(d) {}
    int getb() { return pos < D.size() ? D[pos++] : -1; }
    uint64_t varint() { uint64_t v = 0; int sh = 0; for (int i = 0; i < 10; i++) { int b = getb(); if (b < 0) { fprintf(stderr, "EOF in varint\n"); exit(3); } v |= (uint64_t)(b & 0x7f) << sh; if (!(b & 0x80)) return v; sh += 7; } fprintf(stderr, "varint too long\n"); exit(3); }
};
// decode the word, calling sink(buf, len) with chunks of letters (bytes as in the file's alphabet)
template <class Sink> static void decode(const std::vector<unsigned char>& D, int nexp, unsigned char trailer[32], Sink sink) {
    Dec R(D); unsigned char hdr[6];
    for (int i = 0; i < 6; i++) { int b = R.getb(); if (b < 0) { fprintf(stderr, "short header\n"); exit(3); } hdr[i] = (unsigned char)b; }
    if (memcmp(hdr, "Detour", 6)) { fprintf(stderr, "bad magic\n"); exit(3); }
    if (R.getb() != 1) { fprintf(stderr, "bad version\n"); exit(3); }
    int n = R.getb(); if (n != nexp) { fprintf(stderr, "file has n = %d\n", n); exit(3); }
    for (int i = 0; i < n; i++) R.getb();                           // alphabet (letters are written as given)
    uint64_t fact[21]; fact[0] = 1; for (int i = 1; i <= 20; i++) fact[i] = fact[i - 1] * i;
    static unsigned char out[1 << 20]; size_t op = 0;
    auto flush = [&]() { if (op) { sink(out, op); op = 0; } };
    auto put = [&](const unsigned char* s, int k) { if (op + k > sizeof out) flush(); memcpy(out + op, s, k); op += k; };
    unsigned char w[16], tmp[32]; int have = 0; int c[17]; memset(c, 0, sizeof c);
    for (;;) {
        uint64_t G = R.varint(), code = R.varint();
        uint64_t g = 0;
        while (g < G) {
            if (!have) { fprintf(stderr, "default step with no window\n"); exit(3); }
            if (c[1] < n - 1) {                                       // run of weight-1 steps
                uint64_t r = std::min<uint64_t>(G - g, (uint64_t)(n - 1 - c[1]));
                put(w, (int)r);
                memcpy(tmp, w + r, n - r); memcpy(tmp + n - r, w, r); memcpy(w, tmp, n);
                c[1] += (int)r; g += r; continue;
            }
            int d = 0; for (int k = 2; k <= n - 1; k++) if (c[k] < n - k) { d = k; break; }
            if (!d) { fprintf(stderr, "default step past end\n"); exit(3); }
            for (int i = 0; i < d; i++) tmp[i] = w[d - 1 - i];
            memmove(w, w + d, n - d); memcpy(w + n - d, tmp, d);
            put(tmp, d); c[d]++; for (int k = 1; k < d; k++) c[k] = 0; g++;
        }
        if (code == 0) break;
        if (code == 1) {
            for (int i = 0; i < n; i++) { int b = R.getb(); if (b < 0) { fprintf(stderr, "EOF in START\n"); exit(3); } w[i] = (unsigned char)b; }
            put(w, n); have = 1; memset(c, 0, sizeof c); continue;
        }
        if (code == 2) {
            uint64_t cnt = R.varint(); if (!cnt) { fprintf(stderr, "empty literal\n"); exit(3); }
            for (uint64_t i = 0; i < cnt; i++) { int b = R.getb(); if (b < 0) { fprintf(stderr, "EOF in literal\n"); exit(3); } unsigned char x = (unsigned char)b; put(&x, 1); }
            have = 0; continue;
        }
        if (!have) { fprintf(stderr, "step with no window\n"); exit(3); }
        uint64_t s = code - 3; int k = 1; uint64_t base = 0;
        while (k <= n && s >= base + fact[k]) { base += fact[k]; k++; }
        if (k > n) { fprintf(stderr, "step weight > n\n"); exit(3); }
        uint64_t r = s - base; unsigned char ref[16], add[16]; int used[16] = {0};
        for (int i = 0; i < k; i++) ref[i] = w[k - 1 - i];
        for (int j = 0; j < k; j++) {
            uint64_t f = fact[k - 1 - j]; int p = (int)(r / f); r %= f; int cu = -1, idx = -1;
            for (int i = 0; i < k; i++) if (!used[i]) { cu++; if (cu == p) { idx = i; break; } }
            if (idx < 0) { fprintf(stderr, "bad rank\n"); exit(3); }
            used[idx] = 1; add[j] = ref[idx];
        }
        memmove(w, w + k, n - k); memcpy(w + n - k, add, k); put(add, k);
        memset(c, 0, sizeof c);
    }
    flush();
    for (int i = 0; i < 32; i++) { int b = R.getb(); if (b < 0) { fprintf(stderr, "short trailer\n"); exit(3); } trailer[i] = (unsigned char)b; }
    if (R.getb() >= 0) { fprintf(stderr, "bytes after trailer\n"); exit(3); }
}
static int8_t LUT[256];
static void init_lut() { for (int c = 0; c < 256; c++) LUT[c] = -1; for (int c = 0; c < 10; c++) LUT['0' + c] = (int8_t)c; for (int c = 0; c < 6; c++) LUT['A' + c] = (int8_t)(10 + c); }
// RANK = cyclic class * n + t: t = position of letter 0 in the window, cyclic class = Lehmer rank of the n - 1
// letters after letter 0 (read cyclically) among the permutations of 1..n-1.  A bijection onto [0, n!).  A step
// that appends the letter it drops (every weight-1 step) maps a permutation window to a rotation of it: same
// class, t - 1 (mod n): O(1) instead of a fresh rank, and the bits of one loop are adjacent.
struct Scan {
    int n; uint64_t wgt1[16]; int ring[48]; int cnt[16] = {0}; int ndup = 0; int p = 0;   // ring tripled
    uint64_t len = 0, perms = 0, fnv = 1469598103934665603ULL; int bad = 0;
    bool havec = false; uint64_t cls = 0; int t = 0;
    void init(int n_) { n = n_; wgt1[n - 2] = 1; for (int j = n - 3; j >= 0; j--) wgt1[j] = wgt1[j + 1] * (n - 2 - j); }
    // feedA: for the check passes.  Calls e(cls, mask) once per run of rotation windows of one class (mask = the
    // offsets t of the windows; a repeated offset starts a new run so that repeats are counted).
    uint32_t amask = 0; uint64_t acls = 0;
    template <class E> inline void feedA(const unsigned char* b, size_t m, E e) {
        const int nn = n;
        for (size_t i = 0; i < m; i++) {
            int v = LUT[b[i]]; if (v < 0 || v >= nn) { bad = 1; return; }
            int o = -1;
            if (len >= (uint64_t)nn) { o = ring[p]; if (--cnt[o] == 1) ndup--; }
            ring[p] = v; ring[p + nn] = v; ring[p + 2 * nn] = v; if (++cnt[v] == 2) ndup++;
            len++; p = (p + 1 == nn) ? 0 : p + 1;
            if (len < (uint64_t)nn) continue;
            if (ndup == 0) {
                perms++;
                if (havec && v == o) {
                    t = (t == 0) ? nn - 1 : t - 1;
                    if (amask >> t & 1) { e(acls, amask); amask = 0; }
                    amask |= 1u << t;
                } else {
                    if (amask) { e(acls, amask); amask = 0; }
                    const int* win = ring + p; int tt = 0; while (win[tt] != 0) tt++;
                    const int* q = win + tt + 1; unsigned used = 0; uint64_t r = 0;
                    for (int j = 0; j < nn - 1; j++) { int w = q[j]; unsigned bb = 1u << w; r += (uint64_t)((w - 1) - __builtin_popcount(used & (bb - 2))) * wgt1[j]; used |= bb; }
                    cls = r; t = tt; havec = true; acls = cls; amask = 1u << t;
                }
            } else { havec = false; if (amask) { e(acls, amask); amask = 0; } }
        }
    }
    template <class E> inline void finishA(E e) { if (amask) { e(acls, amask); amask = 0; } }
    template <class F, class Gf> inline void feed(const unsigned char* b, size_t m, F f, Gf gcb) {
        const int nn = n;
        for (size_t i = 0; i < m; i++) {
            int v = LUT[b[i]]; if (v < 0 || v >= nn) { bad = 1; return; }
            int o = -1;
            if (len >= (uint64_t)nn) { o = ring[p]; if (--cnt[o] == 1) ndup--; }
            ring[p] = v; ring[p + nn] = v; ring[p + 2 * nn] = v; if (++cnt[v] == 2) ndup++;
            len++; p = (p + 1 == nn) ? 0 : p + 1;
            if (len < (uint64_t)nn) continue;
            int64_t s = (int64_t)len - nn;
            if (ndup == 0) {
                perms++;
                if (havec && v == o) { t = (t == 0) ? nn - 1 : t - 1; }       // rotation of the previous window
                else {
                    const int* win = ring + p; int tt = 0; while (win[tt] != 0) tt++;
                    const int* q = win + tt + 1; unsigned used = 0; uint64_t r = 0;
                    for (int j = 0; j < nn - 1; j++) { int w = q[j]; unsigned bb = 1u << w; r += (uint64_t)((w - 1) - __builtin_popcount(used & (bb - 2))) * wgt1[j]; used |= bb; }
                    cls = r; t = tt; havec = true;
                }
                f(s, cls * (uint64_t)nn + (uint64_t)t);
            } else havec = false;
            gcb(s);
        }
    }
};
int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage: detourcheck check|del N FILE K P [OUT]\n"); return 1; }
    std::string mode = argv[1]; int n = atoi(argv[2]); const char* file = argv[3];
    uint64_t K = strtoull(argv[4], 0, 10), PP = strtoull(argv[5], 0, 10);
    if (n < 3 || n > 15 || K < 1 || PP < 1) { fprintf(stderr, "bad arguments\n"); return 1; }
    init_lut(); std::vector<unsigned char> D = load(file);
    uint64_t f = 1; for (int i = 2; i <= n; i++) f *= i;
    uint64_t fm1 = f / n, csz = (f + K - 1) / K;
    std::vector<uint64_t> bits, dups; uint64_t tf = 0, trp = 0, len0 = 0, perms0 = 0, fnv0 = 0; int pass = 0;
    unsigned char trailer[32];
    for (uint64_t c0 = 0; c0 < K; c0 += PP) {
        pass++;
        uint64_t lo = c0 * csz, hi = std::min(f, (c0 + PP) * csz); if (lo >= hi) break;
        bits.assign((hi - lo + 63) / 64, 0);
        uint64_t found = 0, rep = 0; Scan S; S.init(n);
        // runs (cls, mask) are buffered per bucket of 2^25 bits (4 MB) of the pass range and applied in batches
        const int BSH = 25; const size_t BCAP = 4096;
        size_t nb = (size_t)(((hi - lo) >> BSH) + 2);
        std::vector<uint64_t> bbuf(nb * BCAP); std::vector<uint32_t> bfill(nb, 0);
        const uint64_t span = hi - lo;
        auto flushb = [&](size_t bk) {
            const uint64_t* q = &bbuf[bk * BCAP];
            for (uint32_t u = 0; u < bfill[bk]; u++) {
                int64_t base = (int64_t)(q[u] >> 16) - (int64_t)n;       // block start relative to lo (shifted by n)
                uint32_t mk = (uint32_t)(q[u] & 0xFFFF);
                while (mk) {
                    int bt = __builtin_ctz(mk); mk &= mk - 1;
                    int64_t x = base + bt; if (x < 0 || (uint64_t)x >= span) continue;
                    uint64_t bit = 1ULL << (x & 63);
                    if (bits[x >> 6] & bit) { rep++; if (mode == "del") dups.push_back(lo + (uint64_t)x); } else { bits[x >> 6] |= bit; found++; }
                }
            }
            bfill[bk] = 0;
        };
        auto emit = [&](uint64_t c, uint32_t mk) {
            uint64_t b0 = c * (uint64_t)n;                                 // ranks b0 .. b0 + n - 1
            if (b0 + n <= lo || b0 >= hi) return;
            int64_t rel = (int64_t)b0 - (int64_t)lo;                       // may be negative at the range start
            size_t bk = (size_t)((rel + n) >> BSH);
            bbuf[bk * BCAP + bfill[bk]++] = ((uint64_t)(rel + n) << 16) | mk;
            if (bfill[bk] == BCAP) flushb(bk);
        };
        CC_SHA256_CTX ctx; bool sha = (pass == 1); if (sha) CC_SHA256_Init(&ctx);
        decode(D, n, trailer, [&](const unsigned char* b, size_t m) {
            if (sha) CC_SHA256_Update(&ctx, b, (CC_LONG)m);
            S.feedA(b, m, emit);
        });
        S.finishA(emit);
        for (size_t bk = 0; bk < nb; bk++) flushb(bk);
        if (S.bad) { printf("{\"n\":%d,\"error\":\"bad letter\"}\n", n); return 2; }
        if (pass == 1) {
            unsigned char dg[32]; CC_SHA256_Final(dg, &ctx);
            char hex[65], th[65]; for (int i = 0; i < 32; i++) { sprintf(hex + 2 * i, "%02x", dg[i]); sprintf(th + 2 * i, "%02x", trailer[i]); }
            len0 = S.len; perms0 = S.perms; fnv0 = S.fnv;
            printf("{\"n\":%d,\"length\":%llu,\"sha256\":\"%s\",\"trailer_sha256\":\"%s\",\"decode_match\":%s,\"perm_windows\":%llu}\n", n,
                   (unsigned long long)len0, hex, th, memcmp(dg, trailer, 32) ? "false" : "true", (unsigned long long)perms0);
            fflush(stdout);
            if (memcmp(dg, trailer, 32)) { printf("{\"error\":\"decoded sha256 differs from the Detour trailer\"}\n"); return 2; }
        } else if (S.len != len0 || S.perms != perms0) { printf("{\"error\":\"pass %d saw a different word\"}\n", pass); return 2; }
        fprintf(stderr, "pass %d: ranks [%llu, %llu): found %llu of %llu, repeats %llu\n", pass, (unsigned long long)lo, (unsigned long long)hi,
                (unsigned long long)found, (unsigned long long)(hi - lo), (unsigned long long)rep);
        fflush(stderr);
        tf += found; trp += rep;
        if (found != hi - lo && mode == "check") {
            printf("{\"n\":%d,\"length\":%llu,\"missing_in_pass\":%d,\"missing\":%llu,\"valid\":false}\n", n, (unsigned long long)len0, pass, (unsigned long long)(hi - lo - found));
            return 2;
        }
    }
    std::vector<uint64_t>().swap(bits);
    bool valid = (tf == f);
    if (mode == "check") {
        printf("{\"n\":%d,\"length\":%llu,\"perm_windows\":%llu,\"distinct\":%llu,\"total\":%llu,\"missing\":%llu,\"repeats\":%llu,\"passes\":%d,\"valid\":%s}\n",
               n, (unsigned long long)len0, (unsigned long long)perms0, (unsigned long long)tf, (unsigned long long)f,
               (unsigned long long)(f - tf), (unsigned long long)trp, pass, valid ? "true" : "false");
        return valid ? 0 : 2;
    }
    if (!valid) { printf("{\"error\":\"not a superpermutation\"}\n"); return 3; }
    std::sort(dups.begin(), dups.end()); dups.erase(std::unique(dups.begin(), dups.end()), dups.end());
    fprintf(stderr, "phase A done: %llu permutations occur >= 2 times\n", (unsigned long long)dups.size());
    std::vector<uint64_t> bloom(1 << 20, 0);                         // 64 Mbit prefilter
    auto hsh = [](uint64_t r) { r ^= r >> 31; r *= 0x7fb5d329728ea185ULL; r ^= r >> 27; return r & ((1ULL << 26) - 1); };
    for (uint64_t r : dups) { uint64_t h = hsh(r); bloom[h >> 6] |= 1ULL << (h & 63); }
    FILE* fo = argc > 6 ? fopen(argv[6], "w") : nullptr;
    int64_t lastU = INT64_MIN / 2; uint64_t ndel = 0, uniq = 0; Scan S; S.init(n);
    decode(D, n, trailer, [&](const unsigned char* b, size_t m) {
        S.feed(b, m, [&](int64_t s, uint64_t r) {
            uint64_t h = hsh(r);
            bool isdup = ((bloom[h >> 6] >> (h & 63)) & 1) ? std::binary_search(dups.begin(), dups.end(), r) : false;
            if (!isdup) { lastU = s; uniq++; }
        }, [&](int64_t s) {
            if (lastU < s - (n - 1)) { ndel++; if (fo) fprintf(fo, "%lld\n", (long long)s); if (ndel <= 20) fprintf(stderr, "deletable letter at %lld\n", (long long)s); }
        });
    });
    if (S.len != len0 || S.perms != perms0) { printf("{\"error\":\"phase B saw a different word\"}\n"); return 2; }
    for (int64_t p = (int64_t)S.len - n + 1; p < (int64_t)S.len; p++) if (lastU < p - (n - 1)) { ndel++; if (fo) fprintf(fo, "%lld\n", (long long)p); }
    if (fo) fclose(fo);
    printf("{\"n\":%d,\"length\":%llu,\"perm_windows\":%llu,\"unique_windows\":%llu,\"repeated_perms\":%llu,\"deletable\":%llu,\"passes\":%d}\n",
           n, (unsigned long long)len0, (unsigned long long)perms0, (unsigned long long)uniq, (unsigned long long)dups.size(), (unsigned long long)ndel, pass + 1);
    return 0;
}
