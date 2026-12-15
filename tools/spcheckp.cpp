// spcheckp - LOW-MEMORY streaming checks of a superpermutation word (own tool; independent of Halfar's tools).
//   spcheckp check N "CMD" K P          every permutation occurs?   memory = P * ceil(N!/K) bits
//   spcheckp del   N "CMD" K P [OUT]    which letters can be deleted? memory = P * ceil(N!/K) bits + the repeated perms
// CMD is a shell command that prints the word ('0'-'9', 'A'-'F'; whitespace ignored), e.g.
//   "xz -dc W.detour.xz | bin/detour_decode".  It is run once per pass (ceil(K/P) passes; "del" one more), so the
// word is never stored.  The permutations are split into K classes of consecutive Lehmer ranks; a pass checks P
// classes with one bitset each.  Every pass hashes the stream (FNV-1a 64) and the passes must agree (a CMD that
// does not print the same word every time is detected); pass 1 also prints the sha256 and the length.
// check: prints found / repeats per pass and {"valid": true} iff all N! permutations occur.
// del:   phase A (the passes) collects every permutation that occurs >= 2 times; phase B (one more pass) reports the
//        letters p such that no window containing p is a permutation occurring exactly once (windows of the same
//        permutation start >= N apart, so deleting such a letter keeps every permutation; recreation across the gap
//        is not counted).  Same answer as bin/delstream with a fraction of the memory.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <vector>
#include <algorithm>
#include <string>
#define COMMON_DIGEST_FOR_OPENSSL
#include <CommonCrypto/CommonDigest.h>
static int val(int ch) { if (ch >= '0' && ch <= '9') return ch - '0'; if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10; return -1; }
struct Pass {
    int n; uint64_t len = 0, perms = 0, fnv = 1469598103934665603ULL;
    int bad = 0; long long badpos = -1; int badch = 0;
};
// stream the word once; call f(start, rank) for every permutation window whose first letter is in [flo, fhi]
// (rank computed only then), and g(start) after every window position (for "del")
template <class F, class G>
static int stream(const char* cmd, int n, int flo, int fhi, bool sha, unsigned char* digest, Pass& P, F f, G g) {
    FILE* fp = popen(cmd, "r"); if (!fp) { perror("popen"); return 2; }
    static unsigned char buf[1 << 22];
    uint64_t wgt[16]; wgt[n - 1] = 1; for (int j = n - 2; j >= 0; j--) wgt[j] = wgt[j + 1] * (n - 1 - j);
    int ring[16]; int cnt[16] = {0}; int ndup = 0;
    CC_SHA256_CTX ctx; if (sha) CC_SHA256_Init(&ctx);
    size_t got;
    while ((got = fread(buf, 1, sizeof buf, fp)) > 0) {
        if (sha) CC_SHA256_Update(&ctx, buf, (CC_LONG)got);
        for (size_t i = 0; i < got; i++) {
            int ch = buf[i];
            if (ch == ' ' || ch == '\n' || ch == '\r' || ch == '\t') continue;
            int v = val(ch);
            if (v < 0 || v >= n) { P.bad = 1; P.badpos = (long long)P.len; P.badch = ch; pclose(fp); return 3; }
            P.fnv = (P.fnv ^ (uint64_t)v) * 1099511628211ULL;
            if (P.len >= (uint64_t)n) { int o = ring[P.len % n]; if (--cnt[o] == 1) ndup--; }
            ring[P.len % n] = v; if (++cnt[v] == 2) ndup++;
            P.len++;
            if (P.len < (uint64_t)n) continue;
            int64_t s = (int64_t)P.len - n;
            if (ndup == 0) {
                P.perms++;
                int w0 = ring[s % n];
                if (w0 >= flo && w0 <= fhi) {
                    unsigned used = 0; uint64_t r = 0;
                    for (int j = 0; j < n; j++) {
                        int w = ring[(s + j) % n]; unsigned b = 1u << w;
                        r += (uint64_t)(w - __builtin_popcount(used & (b - 1))) * wgt[j]; used |= b;
                    }
                    f(s, r);
                }
            }
            g(s, ndup == 0);
        }
    }
    int rc = pclose(fp);
    if (sha) CC_SHA256_Final(digest, &ctx);
    return rc == 0 ? 0 : 4;
}
int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage: spcheckp check|del N \"CMD\" K P [OUT]\n"); return 1; }
    std::string mode = argv[1]; int n = atoi(argv[2]); const char* cmd = argv[3];
    uint64_t K = strtoull(argv[4], 0, 10), PP = strtoull(argv[5], 0, 10);
    if (n < 3 || n > 15 || K < 1 || PP < 1) { fprintf(stderr, "bad arguments\n"); return 1; }
    uint64_t f = 1; for (int i = 2; i <= n; i++) f *= i;
    uint64_t fm1 = f / n;                                   // (n-1)!: ranks with first letter c are [c fm1, (c+1) fm1)
    uint64_t csz = (f + K - 1) / K;
    std::vector<uint64_t> bits;                             // P bitsets back to back
    uint64_t total_found = 0, total_rep = 0; std::vector<uint64_t> dups;
    uint64_t len0 = 0, perms0 = 0, fnv0 = 0; unsigned char dg[32];
    int pass = 0;
    for (uint64_t c0 = 0; c0 < K; c0 += PP) {
        pass++;
        uint64_t lo = c0 * csz, hi = std::min(f, (c0 + PP) * csz); if (lo >= hi) break;
        bits.assign((hi - lo + 63) / 64, 0);
        int flo = (int)(lo / fm1), fhi = (int)((hi - 1) / fm1);
        uint64_t found = 0, rep = 0; Pass P; P.n = n;
        int rc = stream(cmd, n, flo, fhi, pass == 1, dg, P,
            [&](int64_t, uint64_t r) {
                if (r < lo || r >= hi) return;
                uint64_t x = r - lo; uint64_t m = 1ULL << (x & 63);
                if (bits[x >> 6] & m) { rep++; if (mode == "del") dups.push_back(r); } else { bits[x >> 6] |= m; found++; }
            },
            [&](int64_t, bool) {});
        if (P.bad) { printf("{\"n\":%d,\"error\":\"bad symbol 0x%02x at position %lld\"}\n", n, P.badch, P.badpos); return 2; }
        if (rc) { printf("{\"n\":%d,\"error\":\"command failed (pass %d)\"}\n", n, pass); return 2; }
        if (pass == 1) {
            len0 = P.len; perms0 = P.perms; fnv0 = P.fnv;
            char hex[65]; for (int i = 0; i < 32; i++) sprintf(hex + 2 * i, "%02x", dg[i]);
            printf("{\"n\":%d,\"length\":%llu,\"sha256\":\"%s\",\"perm_windows\":%llu}\n", n, (unsigned long long)len0, hex, (unsigned long long)perms0);
        } else if (P.len != len0 || P.perms != perms0 || P.fnv != fnv0) {
            printf("{\"n\":%d,\"error\":\"pass %d saw a different word (length %llu vs %llu)\"}\n", n, pass, (unsigned long long)P.len, (unsigned long long)len0); return 2;
        }
        fprintf(stderr, "pass %d: ranks [%llu, %llu): found %llu of %llu, repeats %llu\n", pass, (unsigned long long)lo,
                (unsigned long long)hi, (unsigned long long)found, (unsigned long long)(hi - lo), (unsigned long long)rep);
        fflush(stderr);
        total_found += found; total_rep += rep;
        if (found != hi - lo && mode == "check") {
            printf("{\"n\":%d,\"length\":%llu,\"missing_in_pass\":%d,\"missing\":%llu,\"valid\":false}\n", n, (unsigned long long)len0, pass, (unsigned long long)(hi - lo - found));
            return 2;
        }
    }
    std::vector<uint64_t>().swap(bits);
    bool valid = (total_found == f);
    if (mode == "check") {
        printf("{\"n\":%d,\"length\":%llu,\"perm_windows\":%llu,\"distinct\":%llu,\"total\":%llu,\"missing\":%llu,\"repeats\":%llu,\"passes\":%d,\"valid\":%s}\n",
               n, (unsigned long long)len0, (unsigned long long)perms0, (unsigned long long)total_found, (unsigned long long)f,
               (unsigned long long)(f - total_found), (unsigned long long)total_rep, pass, valid ? "true" : "false");
        return valid ? 0 : 2;
    }
    if (!valid) { printf("{\"error\":\"not a superpermutation: %llu missing\"}\n", (unsigned long long)(f - total_found)); return 3; }
    // phase B: unique windows = permutations not in dups
    std::sort(dups.begin(), dups.end()); dups.erase(std::unique(dups.begin(), dups.end()), dups.end());
    fprintf(stderr, "phase A done: %llu permutations occur >= 2 times\n", (unsigned long long)dups.size());
    std::vector<uint64_t> bloom(1 << 18, 0);                // 16 Mbit prefilter
    auto hsh = [](uint64_t r) { r ^= r >> 31; r *= 0x7fb5d329728ea185ULL; r ^= r >> 27; return r & ((1ULL << 24) - 1); };
    for (uint64_t r : dups) { uint64_t h = hsh(r); bloom[h >> 6] |= 1ULL << (h & 63); }
    FILE* fo = argc > 6 ? fopen(argv[6], "w") : nullptr;
    int64_t lastU = INT64_MIN / 2; uint64_t ndel = 0, uniq = 0; Pass P; P.n = n; unsigned char dg2[32];
    int rc = stream(cmd, n, 0, n - 1, false, dg2, P,
        [&](int64_t s, uint64_t r) {
            uint64_t h = hsh(r);
            bool isdup = (bloom[h >> 6] >> (h & 63)) & 1 ? std::binary_search(dups.begin(), dups.end(), r) : false;
            if (!isdup) { lastU = s; uniq++; }
        },
        [&](int64_t s, bool) {
            if (lastU < s - (n - 1)) { ndel++; if (fo) fprintf(fo, "%lld\n", (long long)s); if (ndel <= 20) fprintf(stderr, "deletable letter at %lld\n", (long long)s); }
        });
    if (rc || P.len != len0 || P.fnv != fnv0) { printf("{\"error\":\"phase B saw a different word\"}\n"); return 2; }
    for (int64_t p = (int64_t)P.len - n + 1; p < (int64_t)P.len; p++)
        if (lastU < p - (n - 1)) { ndel++; if (fo) fprintf(fo, "%lld\n", (long long)p); }
    if (fo) fclose(fo);
    printf("{\"n\":%d,\"length\":%llu,\"perm_windows\":%llu,\"unique_windows\":%llu,\"repeated_perms\":%llu,\"deletable\":%llu,\"passes\":%d}\n",
           n, (unsigned long long)len0, (unsigned long long)perms0, (unsigned long long)uniq, (unsigned long long)dups.size(),
           (unsigned long long)ndel, pass + 1);
    return 0;
}
