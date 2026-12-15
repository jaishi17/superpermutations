// Independent superpermutation checker.
//   verify word N FILE        FILE holds one word, symbols 1-9 then A,B,... (whitespace ignored)
//   verify submission FILE    FILE holds "seq8: [..]" "seq9: [..]" "seq10: [..]" lists
// Checks symbol range and that every one of the n! permutations occurs as a window.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>

static int checkSeq(const int *s, size_t len, int n, long bound) {
    int64_t f = 1; for (int i = 2; i <= n; i++) f *= i;
    for (size_t i = 0; i < len; i++) if (s[i] < 1 || s[i] > n) { printf("  symbol out of range at %zu: %d\n", i, s[i]); return 0; }
    unsigned char *seen = calloc((size_t)f, 1);
    int64_t found = 0;
    for (size_t i = 0; i + n <= len; i++) {
        unsigned used = 0; int ok = 1;
        for (int j = 0; j < n; j++) { unsigned b = 1u << s[i + j]; if (used & b) { ok = 0; break; } used |= b; }
        if (!ok) continue;
        int64_t r = 0;   // Lehmer rank
        for (int j = 0; j < n; j++) { int c = 0; for (int k = j + 1; k < n; k++) if (s[i + k] < s[i + j]) c++; r = r * (n - j) + c; }
        if (!seen[r]) { seen[r] = 1; found++; }
    }
    free(seen);
    int ok = found == f && (bound <= 0 || (long)len <= bound);
    printf("  n=%d length=%zu bound=%ld perms=%lld/%lld -> %s\n", n, len, bound, (long long)found, (long long)f, ok ? "VALID" : "INVALID");
    return ok;
}

int main(int argc, char **argv) {
    if (argc >= 4 && !strcmp(argv[1], "word")) {
        int n = atoi(argv[2]);
        FILE *fp = fopen(argv[3], "r"); if (!fp) { perror(argv[3]); return 1; }
        size_t cap = 1 << 20, len = 0; int *s = malloc(cap * sizeof(int)); int ch;
        while ((ch = fgetc(fp)) != EOF) {
            int v;
            if (ch >= '1' && ch <= '9') v = ch - '0';
            else if (ch >= 'A' && ch <= 'Z') v = ch - 'A' + 10;
            else if (isspace(ch)) continue;
            else { printf("bad char %c\n", ch); return 1; }
            if (len == cap) { cap *= 2; s = realloc(s, cap * sizeof(int)); }
            s[len++] = v;
        }
        long bound = argc >= 5 ? atol(argv[4]) : 0;
        return checkSeq(s, len, n, bound) ? 0 : 2;
    }
    if (argc >= 3 && !strcmp(argv[1], "submission")) {
        FILE *fp = fopen(argv[2], "r"); if (!fp) { perror(argv[2]); return 1; }
        fseek(fp, 0, SEEK_END); long sz = ftell(fp); fseek(fp, 0, SEEK_SET);
        char *buf = malloc(sz + 1); fread(buf, 1, sz, fp); buf[sz] = 0;
        const char *labels[3] = {"seq8:", "seq9:", "seq10:"};
        int ns[3] = {8, 9, 10}; long bounds[3] = {46204, 408965, 4037046};
        int allok = 1;
        for (int t = 0; t < 3; t++) {
            char *p = strstr(buf, labels[t]);
            if (!p) { printf("%s missing\n", labels[t]); allok = 0; continue; }
            p = strchr(p, '['); char *e = p ? strchr(p, ']') : NULL;
            if (!p || !e) { printf("%s: malformed list\n", labels[t]); allok = 0; continue; }
            size_t cap = 1 << 20, len = 0; int *s = malloc(cap * sizeof(int));
            for (char *q = p + 1; q < e;) {
                while (q < e && (isspace((unsigned char)*q) || *q == ',')) q++;
                if (q >= e) break;
                char *end; long v = strtol(q, &end, 10);
                if (end == q) { printf("%s: bad token\n", labels[t]); allok = 0; break; }
                if (len == cap) { cap *= 2; s = realloc(s, cap * sizeof(int)); }
                s[len++] = (int)v; q = end;
            }
            printf("%s\n", labels[t]);
            if (!checkSeq(s, len, ns[t], bounds[t])) allok = 0;
            free(s);
        }
        printf(allok ? "ALL VALID\n" : "NOT ALL VALID\n");
        return allok ? 0 : 2;
    }
    fprintf(stderr, "usage: verify word N FILE [BOUND] | verify submission FILE\n");
    return 1;
}
