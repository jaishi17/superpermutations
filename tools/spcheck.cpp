// Streaming superpermutation checker (independent of Halfar's and the Almanac's tools).
// Usage: spcheck N [FILE|-] [BOUND]
// Letters: '0'-'9' -> 0..9, 'A'-'F' -> 10..15 (Almanac alphabet). Also accepts '1'-'9' words
// for n <= 9 if no '0' appears and the max letter equals n (it then maps 1..n to 0..n-1).
// Whitespace is ignored. Prints JSON: length, distinct permutations found, missing, repeats.
// Exit code 0 iff every permutation occurs (and length <= BOUND if a bound is given).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: spcheck N [FILE|-] [BOUND]\n"); return 1; }
    int n = atoi(argv[1]);
    if (n < 2 || n > 13) { fprintf(stderr, "n must be 2..13\n"); return 1; }
    FILE *fp = stdin;
    if (argc >= 3 && strcmp(argv[2], "-")) { fp = fopen(argv[2], "rb"); if (!fp) { perror(argv[2]); return 1; } }
    long long bound = argc >= 4 ? atoll(argv[3]) : 0;
    uint64_t f = 1; for (int i = 2; i <= n; i++) f *= i;
    uint8_t *seen = (uint8_t *)calloc((f + 7) / 8, 1);
    if (!seen) { fprintf(stderr, "out of memory\n"); return 1; }
    // radix weights for Lehmer code
    uint64_t wgt[16]; wgt[n - 1] = 1; for (int j = n - 2; j >= 0; j--) wgt[j] = wgt[j + 1] * (n - 1 - j);
    int win[16]; int filled = 0;
    uint64_t len = 0, found = 0, repeats = 0, windows = 0;
    int bad = 0; long long badpos = -1; int badch = 0;
    int shift = -1; // -1 undecided: 0 => '0'-based, 1 => '1'-based
    static unsigned char buf[1 << 20];
    // To support 1-based words we need to know before mapping; we decide on first letter seen:
    // if argv has env ONEBASED=1 use 1-based.
    const char *ob = getenv("ONEBASED");
    shift = (ob && ob[0] == '1') ? 1 : 0;
    size_t got;
    while ((got = fread(buf, 1, sizeof buf, fp)) > 0) {
        for (size_t i = 0; i < got; i++) {
            int ch = buf[i], v;
            if (isspace(ch)) continue;
            if (ch >= '0' && ch <= '9') v = ch - '0';
            else if (ch >= 'A' && ch <= 'F') v = ch - 'A' + 10;
            else { bad = 1; badpos = (long long)len; badch = ch; goto done; }
            v -= shift;
            if (v < 0 || v >= n) { bad = 1; badpos = (long long)len; badch = ch; goto done; }
            len++;
            if (filled < n) { win[filled++] = v; }
            else { memmove(win, win + 1, (n - 1) * sizeof(int)); win[n - 1] = v; }
            if (filled == n) {
                unsigned used = 0; int ok = 1;
                for (int j = 0; j < n; j++) { unsigned b = 1u << win[j]; if (used & b) { ok = 0; break; } used |= b; }
                if (!ok) continue;
                windows++;
                uint64_t r = 0;
                for (int j = 0; j < n; j++) { int c = 0; for (int k = j + 1; k < n; k++) if (win[k] < win[j]) c++; r += c * wgt[j]; }
                if (seen[r >> 3] & (1u << (r & 7))) repeats++;
                else { seen[r >> 3] |= (1u << (r & 7)); found++; }
            }
        }
    }
done:
    if (bad) { printf("{\"n\":%d,\"error\":\"bad symbol 0x%02x at position %lld\"}\n", n, badch, badpos); return 2; }
    int ok = (found == f) && (bound <= 0 || (long long)len <= bound);
    printf("{\"n\":%d,\"length\":%llu,\"windows\":%llu,\"distinct\":%llu,\"total\":%llu,\"missing\":%llu,\"repeats\":%llu,\"bound\":%lld,\"valid\":%s}\n",
           n, (unsigned long long)len, (unsigned long long)windows, (unsigned long long)found, (unsigned long long)f,
           (unsigned long long)(f - found), (unsigned long long)repeats, bound, ok ? "true" : "false");
    return ok ? 0 : 2;
}
