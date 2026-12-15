// Independent decoder for the Superpermutation Almanac's Detour format (version 1),
// written from the published spec (almanac/llms-full.txt, "The Detour format").
// Usage: xz -dc FILE.detour | detour_decode > word.txt
// Writes the decoded bytes to stdout; prints length and the trailer SHA-256 (hex) to stderr.
// Compare the trailer with `shasum -a 256` of the output to confirm the decode.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static unsigned char inbuf[1 << 16];
static size_t inpos = 0, inlen = 0;
static int getb(void) {
    if (inpos == inlen) {
        inlen = fread(inbuf, 1, sizeof inbuf, stdin);
        inpos = 0;
        if (inlen == 0) return -1;
    }
    return inbuf[inpos++];
}
static uint64_t varint(void) {
    uint64_t v = 0; int shift = 0;
    for (int i = 0; i < 10; i++) {
        int b = getb();
        if (b < 0) { fprintf(stderr, "unexpected EOF in varint\n"); exit(3); }
        v |= (uint64_t)(b & 0x7f) << shift;
        if (!(b & 0x80)) return v;
        shift += 7;
    }
    fprintf(stderr, "varint too long\n"); exit(3);
}

static unsigned char outbuf[1 << 20];
static size_t outpos = 0;
static uint64_t total = 0;
static void put(unsigned char c) {
    outbuf[outpos++] = c; total++;
    if (outpos == sizeof outbuf) { fwrite(outbuf, 1, outpos, stdout); outpos = 0; }
}

int main(void) {
    unsigned char hdr[6];
    for (int i = 0; i < 6; i++) { int b = getb(); if (b < 0) { fprintf(stderr, "short header\n"); return 3; } hdr[i] = (unsigned char)b; }
    if (memcmp(hdr, "Detour", 6)) { fprintf(stderr, "bad magic\n"); return 3; }
    int ver = getb(); if (ver != 1) { fprintf(stderr, "bad version %d\n", ver); return 3; }
    int n = getb(); if (n < 2 || n > 16) { fprintf(stderr, "bad n %d\n", n); return 3; }
    unsigned char alpha[16];
    for (int i = 0; i < n; i++) alpha[i] = (unsigned char)getb();
    uint64_t fact[21]; fact[0] = 1; for (int i = 1; i <= 20; i++) fact[i] = fact[i - 1] * i;

    unsigned char w[16], tmp[16];
    int have = 0;            // current window exists
    int c[17];               // counters c[1..n-1]
    memset(c, 0, sizeof c);
    uint64_t steps_by_w[17]; memset(steps_by_w, 0, sizeof steps_by_w);
    uint64_t tokens = 0;

    for (;;) {
        uint64_t G = varint();
        uint64_t code = varint();
        tokens++;
        // G default steps
        for (uint64_t g = 0; g < G; g++) {
            if (!have) { fprintf(stderr, "default step with no window\n"); return 3; }
            int d = 0;
            for (int k = 1; k <= n - 1; k++) if (c[k] < n - k) { d = k; break; }
            if (!d) { fprintf(stderr, "default step past end of recursive construction\n"); return 3; }
            // drop first d letters, add them reversed
            for (int i = 0; i < d; i++) tmp[i] = w[d - 1 - i];
            memmove(w, w + d, n - d);
            memcpy(w + n - d, tmp, d);
            for (int i = 0; i < d; i++) put(tmp[i]);
            c[d]++;
            for (int k = 1; k < d; k++) c[k] = 0;
            steps_by_w[d]++;
        }
        if (code == 0) break;
        if (code == 1) {
            for (int i = 0; i < n; i++) { int b = getb(); if (b < 0) { fprintf(stderr, "EOF in START\n"); return 3; } w[i] = (unsigned char)b; put(w[i]); }
            have = 1; memset(c, 0, sizeof c);
            continue;
        }
        if (code == 2) {
            uint64_t cnt = varint();
            if (cnt == 0) { fprintf(stderr, "empty literal\n"); return 3; }
            for (uint64_t i = 0; i < cnt; i++) { int b = getb(); if (b < 0) { fprintf(stderr, "EOF in literal\n"); return 3; } put((unsigned char)b); }
            have = 0;
            continue;
        }
        if (!have) { fprintf(stderr, "step with no window\n"); return 3; }
        uint64_t s = code - 3;
        int k = 1; uint64_t base = 0;
        while (k <= n && s >= base + fact[k]) { base += fact[k]; k++; }
        if (k > n) { fprintf(stderr, "step weight > n\n"); return 3; }
        uint64_t r = s - base;
        // reference list: dropped letters reversed
        unsigned char ref[16]; int used[16] = {0};
        for (int i = 0; i < k; i++) ref[i] = w[k - 1 - i];
        unsigned char add[16];
        for (int j = 0; j < k; j++) {
            uint64_t f = fact[k - 1 - j];
            int p = (int)(r / f); r %= f;
            int cntu = -1, idx = -1;
            for (int i = 0; i < k; i++) if (!used[i]) { cntu++; if (cntu == p) { idx = i; break; } }
            if (idx < 0) { fprintf(stderr, "bad rank\n"); return 3; }
            used[idx] = 1; add[j] = ref[idx];
        }
        memmove(w, w + k, n - k);
        memcpy(w + n - k, add, k);
        for (int j = 0; j < k; j++) put(add[j]);
        memset(c, 0, sizeof c);
        steps_by_w[k]++;
    }
    fwrite(outbuf, 1, outpos, stdout);
    fflush(stdout);
    unsigned char tr[32];
    for (int i = 0; i < 32; i++) { int b = getb(); if (b < 0) { fprintf(stderr, "short trailer\n"); return 3; } tr[i] = (unsigned char)b; }
    if (getb() >= 0) { fprintf(stderr, "bytes after trailer\n"); return 3; }
    fprintf(stderr, "{\"n\":%d,\"length\":%llu,\"tokens\":%llu,\"trailer_sha256\":\"", n, (unsigned long long)total, (unsigned long long)tokens);
    for (int i = 0; i < 32; i++) fprintf(stderr, "%02x", tr[i]);
    fprintf(stderr, "\",\"steps_by_weight\":[");
    for (int k = 1; k <= n; k++) fprintf(stderr, "%s%llu", k > 1 ? "," : "", (unsigned long long)steps_by_w[k]);
    fprintf(stderr, "]}\n");
    return 0;
}
