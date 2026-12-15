// detourstat N FILE - step statistics of a Detour file (plain or xz), no letters decoded (own tool).
// Detour: tokens (G default steps, code).  Default steps follow the odometer (counters c[k]): weight 1 while
// c[1] < n-1, else weight d = min k >= 2 with c[k] < n-k (then c[d]++, c[1..d-1] = 0); a coded step (code >= 3)
// has weight k (rank block of k!) and resets the counters; code 1 = START (n letters), 2 = literal, 0 = end.
// Prints: tokens, histograms of default / coded step weights, of G, of the highest default weight per token, and
// the number of steps of weight >= H (H = 2..n) = pieces - 1 if the word is cut at those steps.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <vector>
#include <string>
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
int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: detourstat N FILE\n"); return 1; }
    int nexp = atoi(argv[1]); std::vector<unsigned char> D = load(argv[2]);
    Dec R(D); unsigned char hdr[6]; for (int i = 0; i < 6; i++) hdr[i] = (unsigned char)R.getb();
    if (memcmp(hdr, "Detour", 6) || R.getb() != 1) { fprintf(stderr, "bad header\n"); return 3; }
    int n = R.getb(); if (n != nexp) { fprintf(stderr, "n = %d\n", n); return 3; }
    for (int i = 0; i < n; i++) R.getb();
    uint64_t fact[21]; fact[0] = 1; for (int i = 1; i <= 20; i++) fact[i] = fact[i - 1] * i;
    uint64_t hdef[17] = {0}, hcod[17] = {0}, hG[65] = {0}, htop[17] = {0}, ntok = 0, nstart = 0, nlit = 0, litlen = 0, len = 0;
    int c[17]; memset(c, 0, sizeof c); int have = 0;
    for (;;) {
        uint64_t G = R.varint(), code = R.varint(); ntok++;
        int b = 0; while (b < 64 && (1ULL << b) <= G) b++; hG[b]++;
        uint64_t g = 0; int top = 0;
        while (g < G) {
            if (c[1] < n - 1) { uint64_t r = std::min<uint64_t>(G - g, (uint64_t)(n - 1 - c[1])); hdef[1] += r; len += r; c[1] += (int)r; g += r; if (!top) top = 1; continue; }
            int d = 0; for (int k = 2; k <= n - 1; k++) if (c[k] < n - k) { d = k; break; }
            if (!d) { fprintf(stderr, "default step past end\n"); return 3; }
            hdef[d]++; len += d; c[d]++; for (int k = 1; k < d; k++) c[k] = 0; g++; if (d > top) top = d;
        }
        htop[top]++;
        if (code == 0) break;
        if (code == 1) { for (int i = 0; i < n; i++) R.getb(); len += n; nstart++; have = 1; memset(c, 0, sizeof c); continue; }
        if (code == 2) { uint64_t cnt = R.varint(); for (uint64_t i = 0; i < cnt; i++) R.getb(); nlit++; litlen += cnt; len += cnt; have = 0; continue; }
        uint64_t s = code - 3; int k = 1; uint64_t base = 0;
        while (k <= n && s >= base + fact[k]) { base += fact[k]; k++; }
        hcod[k]++; len += k; memset(c, 0, sizeof c);
    }
    printf("n %d tokens %llu START %llu literals %llu (letters %llu) length %llu\n", n, (unsigned long long)ntok, (unsigned long long)nstart, (unsigned long long)nlit, (unsigned long long)litlen, (unsigned long long)len);
    printf("weight   default steps    coded steps\n");
    for (int k = 1; k <= n; k++) if (hdef[k] || hcod[k]) printf("%6d %15llu %14llu\n", k, (unsigned long long)hdef[k], (unsigned long long)hcod[k]);
    printf("steps of weight >= H (all kinds):\n");
    for (int H = 2; H <= n; H++) { uint64_t s = 0; for (int k = H; k <= n; k++) s += hdef[k] + hcod[k]; if (s) printf("  H %2d: %llu\n", H, (unsigned long long)s); }
    printf("G (default steps per token) by bit length:\n");
    for (int b = 0; b < 65; b++) if (hG[b]) printf("  [%llu, %llu): %llu\n", b ? (unsigned long long)(1ULL << (b - 1)) : 0ULL, (unsigned long long)(1ULL << b), (unsigned long long)hG[b]);
    printf("highest default weight inside a token:\n");
    for (int k = 0; k <= n; k++) if (htop[k]) printf("  %2d: %llu\n", k, (unsigned long long)htop[k]);
    return 0;
}
