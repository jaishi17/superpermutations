// delstream N "SHELL COMMAND THAT PRINTS THE WORD" [OUT_POSITIONS]
// Streaming deletable-letter check (own tool; same question as Halfar's delcheck, but no word file: the command is
// run twice with popen, e.g. "xz -dc W.detour.xz | bin/detour_decode").
// Pass 1: occurrence counts 0 / 1 / 2+ of every permutation (two bitsets of n! bits; n = 13: 1.56 GB).
// Pass 2: letter p is DELETABLE if no permutation window that occurs exactly once contains p.  Deleting p destroys
// exactly the windows that start in [p-12, p]; two windows of the same permutation start >= n apart (a shorter
// period would repeat a letter inside one window), so every destroyed permutation with 2+ occurrences keeps one.
// (Sufficient condition; a unique window recreated across the gap is not counted.)  Prints the count, the first
// positions, and writes all positions (0-based) with their letters to OUT_POSITIONS if given.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <vector>
static int val(int ch) { if (ch >= '0' && ch <= '9') return ch - '0'; if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10; return -1; }
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: delstream N \"cmd\" [OUT]\n"); return 1; }
    int n = atoi(argv[1]); const char *cmd = argv[2];
    uint64_t f = 1; for (int i = 2; i <= n; i++) f *= i;
    uint64_t wgt[16]; wgt[n - 1] = 1; for (int j = n - 2; j >= 0; j--) wgt[j] = wgt[j + 1] * (n - 1 - j);
    std::vector<uint8_t> seen((f + 7) / 8, 0), dup((f + 7) / 8, 0);
    static unsigned char buf[1 << 22];
    // ring of the last n letters
    for (int pass = 1; pass <= 2; pass++) {
        FILE *fp = popen(cmd, "r"); if (!fp) { perror("popen"); return 2; }
        int win[32]; uint64_t len = 0, perms = 0, uniq = 0; int64_t lastU = INT64_MIN / 2;
        uint64_t ndel = 0; FILE *fo = (pass == 2 && argc > 3) ? fopen(argv[3], "w") : nullptr;
        std::vector<int> hist; // letters of the last n positions for the output
        int letters[32];
        size_t got;
        while ((got = fread(buf, 1, sizeof buf, fp)) > 0) {
            for (size_t i = 0; i < got; i++) {
                int v = val(buf[i]); if (v < 0) continue;
                // shift window
                if (len >= (uint64_t)n) memmove(win, win + 1, (n - 1) * sizeof(int));
                win[len < (uint64_t)n ? len : n - 1] = v;
                letters[len % 32] = v;
                len++;
                if (len < (uint64_t)n) continue;
                int64_t s = (int64_t)len - n;              // start of the window just completed
                unsigned used = 0; int ok = 1; uint64_t r = 0;
                for (int j = 0; j < n; j++) {
                    unsigned b = 1u << win[j]; if (used & b) { ok = 0; break; }
                    int c = win[j] - __builtin_popcount(used & (b - 1));
                    r += (uint64_t)c * wgt[j]; used |= b;
                }
                if (ok) {
                    perms++;
                    uint8_t m = 1u << (r & 7);
                    if (pass == 1) { if (seen[r >> 3] & m) dup[r >> 3] |= m; else seen[r >> 3] |= m; }
                    else if (!(dup[r >> 3] & m)) { lastU = s; uniq++; }
                }
                if (pass == 2) {                            // decide letter p = s (all windows starting <= s are known)
                    int64_t p = s;
                    if (lastU < p - (n - 1)) {
                        ndel++;
                        if (ndel <= 20) fprintf(stderr, "deletable letter at %lld (%c)\n", (long long)p, "0123456789ABCDEF"[letters[p % 32]]);
                        if (fo) fprintf(fo, "%lld %c\n", (long long)p, "0123456789ABCDEF"[letters[p % 32]]);
                    }
                }
            }
        }
        pclose(fp);
        if (pass == 2) {                                    // the last n-1 letters: no window starts at them
            for (int64_t p = (int64_t)len - n + 1; p < (int64_t)len; p++)
                if (lastU < p - (n - 1)) {
                    ndel++;
                    if (fo) fprintf(fo, "%lld %c\n", (long long)p, "0123456789ABCDEF"[letters[p % 32]]);
                }
            if (fo) fclose(fo);
            printf("{\"n\":%d,\"length\":%llu,\"perm_windows\":%llu,\"unique_windows\":%llu,\"deletable\":%llu}\n", n,
                   (unsigned long long)len, (unsigned long long)perms, (unsigned long long)uniq, (unsigned long long)ndel);
        } else {
            uint64_t d = 0, sct = 0;
            for (size_t k = 0; k < seen.size(); k++) { sct += __builtin_popcount(seen[k]); d += __builtin_popcount(dup[k]); }
            fprintf(stderr, "pass 1: length %llu, perm windows %llu, distinct %llu of %llu, with 2+ occurrences %llu\n",
                    (unsigned long long)len, (unsigned long long)perms, (unsigned long long)sct, (unsigned long long)f, (unsigned long long)d);
            if (sct != f) { printf("{\"error\":\"missing permutations: not a superpermutation\"}\n"); return 3; }
        }
    }
    return 0;
}
