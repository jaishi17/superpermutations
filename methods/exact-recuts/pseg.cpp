// pseg N WORD OUTPREFIX [GMAX=3]  (n11recut313 copy of n12recut306/src/pseg.cpp: repeat distance N, env MMAX) - trail-table-free piece model of a superpermutation word.
// Pass 1 (mmap): permutation windows, step weights between consecutive permutation windows, repeated windows
// (12!-bit bitmap of Lehmer ranks), steps of weight >= 3.  Raw pieces = maximal runs of permutation windows joined by
// steps of weight <= 3.  Each raw piece is split into the FEWEST "closed" segments [s, e] (the step e -> s closes
// the segment into a cyclic word: overlap(window e, window s) >= N - GMAX), splitting only at internal steps of
// weight 3; a raw piece with no such segmentation stays one FIXED piece (kind X).
// Pass 2: first occurrences of every repeated window.
// Outputs: OUT.pcs   lines "idx 0 kind R len g 0 S E pos" (kind W = closed: cyclic word = WORD[pos, pos+R),
//                    g = closing weight; kind X = fixed piece, R = 0, g = 0)
//          OUT.junc  lines "i w ov" (junction between piece i and i+1: step weight, overlap)
//          OUT.dups  lines "rank pos_first pos_dup"
//          OUT.stat  summary
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
using namespace std;
static int N;
static const char* W;
static long L;
static inline int lv(char c) { return c >= 'A' ? c - 'A' + 10 : c - '0'; }
static uint32_t FACT[16];
static vector<uint32_t> DFIRST, DSECOND;   // positions of first / second occurrences of repeated windows (sorted)
static bool isin(const vector<uint32_t>& v, long x) { return binary_search(v.begin(), v.end(), (uint32_t)x); }
static inline uint32_t rankw(const char* s) {
  uint32_t unused = (1u << N) - 1, r = 0;
  for (int i = 0; i < N - 1; i++) { int c = lv(s[i]); r += __builtin_popcount(unused & ((1u << c) - 1)) * FACT[N - 1 - i]; unused &= ~(1u << c); }
  return r;
}
// overlap of window at e (as the end) into window at s (as the start): max k < N with W[e+N-k, e+N) == W[s, s+k)
static inline int ovl(long e, long s) {
  for (int k = N - 1; k > 0; k--) if (memcmp(W + e + N - k, W + s, k) == 0) return k;
  return 0;
}
int main(int argc, char** argv) {
  if (argc < 4) { fprintf(stderr, "usage: pseg N WORD OUTPREFIX [GMAX]\n"); return 1; }
  N = atoi(argv[1]); string pre = argv[3]; int GMAX = argc > 4 ? atoi(argv[4]) : 3; long MMAX = getenv("MMAX") ? atol(getenv("MMAX")) : 200000;
  FACT[0] = 1; for (int i = 1; i < 16; i++) FACT[i] = FACT[i - 1] * i;
  int fd = open(argv[2], O_RDONLY); struct stat sb; fstat(fd, &sb); L = sb.st_size;
  W = (const char*)mmap(nullptr, L, PROT_READ, MAP_PRIVATE, fd, 0);
  while (L > 0 && (W[L - 1] == '\n' || W[L - 1] == '\r')) L--;
  uint64_t NP = 1; for (int i = 2; i <= N; i++) NP *= i;
  vector<uint64_t> seen((NP + 63) / 64, 0);
  struct St { uint32_t a, b; };          // step between permutation windows a -> b with b - a >= 3
  vector<St> st3; st3.reserve(5000000);
  vector<pair<uint32_t, uint32_t>> dups;  // (rank, pos)
  long hist[64] = {0}; long nwin = 0; long first = -1, prev = -1;
  { int cnt[16] = {0}; int dist = 0;
    for (long q = 0; q < L; q++) {
      int c = lv(W[q]); if (q >= N) { int o = lv(W[q - N]); if (--cnt[o] == 0) dist--; }
      if (cnt[c]++ == 0) dist++;
      if (q + 1 < N) continue;
      long p = q + 1 - N; if (dist != N) continue;
      nwin++;
      uint32_t r = rankw(W + p);
      if (seen[r >> 6] >> (r & 63) & 1) dups.push_back({r, (uint32_t)p}); else seen[r >> 6] |= 1ull << (r & 63);
      if (prev >= 0) { long w = p - prev; hist[w < 63 ? w : 63]++; if (w >= 3) st3.push_back({(uint32_t)prev, (uint32_t)p}); }
      else first = p;
      prev = p;
    } }
  long last = prev;
  long missing = 0; for (uint64_t r = 0; r < NP; r++) if (!(seen[r >> 6] >> (r & 63) & 1)) missing++;
  FILE* fs = fopen((pre + ".stat").c_str(), "w");
  fprintf(fs, "length %ld windows %ld distinct %ld repeated %zu missing %ld first window %ld last window %ld\n", L, nwin, nwin - (long)dups.size(), dups.size(), missing, first, last);
  fprintf(fs, "steps by weight:"); for (int w = 1; w < 64; w++) if (hist[w]) fprintf(fs, " %d:%ld", w, hist[w]); fprintf(fs, "\n");
  fprintf(stderr, "pass 1 done: windows %ld repeated %zu missing %ld steps>=3 %zu\n", nwin, dups.size(), missing, st3.size());
  // pass 2: first occurrences of repeated ranks
  { vector<uint64_t>().swap(seen);
    unordered_map<uint32_t, uint32_t> fo; fo.reserve(dups.size() * 2);
    for (auto& d : dups) fo.emplace(d.first, UINT32_MAX);
    vector<uint64_t> mark((NP + 63) / 64, 0); for (auto& d : dups) mark[d.first >> 6] |= 1ull << (d.first & 63);
    int cnt[16] = {0}; int dist = 0;
    for (long q = 0; q < L; q++) {
      int c = lv(W[q]); if (q >= N) { int o = lv(W[q - N]); if (--cnt[o] == 0) dist--; }
      if (cnt[c]++ == 0) dist++;
      if (q + 1 < N) continue;
      long p = q + 1 - N; if (dist != N) continue;
      uint32_t r = rankw(W + p);
      if (mark[r >> 6] >> (r & 63) & 1) { auto it = fo.find(r); if (it->second == UINT32_MAX) it->second = (uint32_t)p; }
    }
    FILE* fd2 = fopen((pre + ".dups").c_str(), "w");
    for (auto& d : dups) { fprintf(fd2, "%u %u %u\n", d.first, fo[d.first], d.second); DFIRST.push_back(fo[d.first]); DSECOND.push_back(d.second); }
    fclose(fd2); sort(DFIRST.begin(), DFIRST.end()); sort(DSECOND.begin(), DSECOND.end()); }
  // raw pieces: split at steps >= 4
  struct Raw { long a, b; vector<int> in3; };   // in3: indices into st3 of internal weight-3 steps
  vector<long> ra, rb; vector<int> r3lo, r3hi;  // internal weight-3 steps are st3[r3lo .. r3hi)
  { long a = first; int lo = 0;
    for (size_t i = 0; i < st3.size(); i++) {
      if (st3[i].b - st3[i].a >= 4) { ra.push_back(a); rb.push_back(st3[i].a); r3lo.push_back(lo); r3hi.push_back(i); a = st3[i].b; lo = i + 1; }
    }
    ra.push_back(a); rb.push_back(last); r3lo.push_back(lo); r3hi.push_back(st3.size()); }
  size_t NR = ra.size();
  fprintf(stderr, "raw pieces %zu\n", NR);
  // segmentation of each raw piece into the fewest closed segments
  struct Pc { long a, b; char kind; int g; };
  vector<Pc> pcs;
  long nwhole = 0, nsplit = 0, nfixed = 0, nsplitpieces = 0, nambig = 0, ntrim = 0;
  vector<long> fixedlist;
  for (size_t r = 0; r < NR; r++) {
    long a = ra[r], b = rb[r];
    int k = ovl(b, a);
    if (N - k <= GMAX && b > a) { pcs.push_back({a, b, 'W', N - k}); nwhole++; continue; }
    { // trim repeated windows at the ends (a last window that repeats the window 12 before it, a first window repeated 12 later)
      bool te = isin(DSECOND, b) && b - N >= a, ts = isin(DFIRST, a) && a + N <= b; bool done = false;
      long cand[3][2] = {{a, te ? b - 1 : -1}, {ts ? a + 1 : -1, b}, {ts ? a + 1 : -1, te ? b - 1 : -1}};
      for (int c = 0; c < 3 && !done; c++) { long aa = cand[c][0], bb = cand[c][1]; if (aa < 0 || bb < 0) continue;
        int k2 = ovl(bb, aa); if (N - k2 <= GMAX && bb > aa) { pcs.push_back({aa, bb, 'W', N - k2}); ntrim++; done = true; } }
      if (done) continue; }
    // candidate boundaries: internal weight-3 steps (x_i -> y_i)
    int lo = r3lo[r], hi = r3hi[r]; int m = hi - lo;
    // starts: a, y_0..y_{m-1} (index 0..m); ends: x_0..x_{m-1}, b (index 0..m); segment start j (0..m) end i (j..m)
    auto Sp = [&](int j) -> long { return j == 0 ? a : (long)st3[lo + j - 1].b; };
    auto Ep = [&](int i) -> long { return i == m ? b : (long)st3[lo + i].a; };
    // (1) single split scan, O(m)
    { int found = -1, nf = 0;
      for (int i = 0; i < m; i++) if (N - ovl(Ep(i), a) <= GMAX && N - ovl(b, Sp(i + 1)) <= GMAX) { if (found < 0) found = i; nf++; }
      if (found >= 0) {
        pcs.push_back({a, Ep(found), 'W', N - ovl(Ep(found), a)}); pcs.push_back({Sp(found + 1), b, 'W', N - ovl(b, Sp(found + 1))});
        nsplit++; nsplitpieces += 2; if (nf > 1) nambig++; continue; } }
    if (m > MMAX) { pcs.push_back({a, b, 'X', 0}); nfixed++; fixedlist.push_back(pcs.size() - 1); continue; }
    // (2) DP: hash ends by (k, suffix_k) for k = N - GMAX .. N - 1
    auto key = [&](long pos, int kk) -> uint64_t { uint64_t v = kk; for (int t = 0; t < kk; t++) v = v * 16 + lv(W[pos + t]); return v; };
    unordered_map<uint64_t, vector<int>> endk; endk.reserve((m + 1) * GMAX * 2);
    for (int i = 0; i <= m; i++) for (int kk = N - GMAX; kk < N; kk++) endk[key(Ep(i) + N - kk, kk)].push_back(i);
    vector<int> best(m + 2, INT32_MAX), from(m + 2, -1), gg(m + 2, 0);
    best[0] = 0;
    for (int j = 0; j <= m; j++) {
      if (best[j] == INT32_MAX) continue;
      long s = Sp(j);
      for (int kk = N - 1; kk >= N - GMAX; kk--) {
        auto it = endk.find(key(s, kk)); if (it == endk.end()) continue;
        for (int i : it->second) { if (i < j) continue; if (Ep(i) <= s) continue;
          int nb = best[j] + 1;
          if (nb < best[i + 1]) { best[i + 1] = nb; from[i + 1] = j; gg[i + 1] = ovl(Ep(i), s); } }
      }
    }
    if (best[m + 1] == INT32_MAX) { pcs.push_back({a, b, 'X', 0}); nfixed++; fixedlist.push_back(pcs.size() - 1); continue; }
    vector<Pc> seq; int i = m + 1;
    while (i > 0) { int j = from[i]; seq.push_back({Sp(j), Ep(i - 1), 'W', N - gg[i]}); i = j; }
    reverse(seq.begin(), seq.end());
    for (auto& p : seq) pcs.push_back(p);
    nsplit++; nsplitpieces += seq.size();
  }
  fprintf(fs, "raw pieces %zu: closed whole %ld, split into closed segments %ld (-> %ld pieces), fixed %ld; pieces %zu; ambiguous single splits %ld; closed after trimming repeated end windows %ld\n", NR, nwhole, nsplit, nsplitpieces, nfixed, pcs.size(), nambig, ntrim);
  // outputs
  FILE* fp = fopen((pre + ".pcs").c_str(), "w"); FILE* fj = fopen((pre + ".junc").c_str(), "w");
  long sumlen = 0, sumov = 0; long jh[16] = {0};
  for (size_t i = 0; i < pcs.size(); i++) {
    const Pc& p = pcs[i]; long len = p.b + N - p.a; long R = p.kind == 'W' ? len - N + p.g : 0;
    fprintf(fp, "%zu 0 %c %ld %ld %d 0 %.*s %.*s %ld\n", i, p.kind, R, len, p.g, N, W + p.a, N, W + p.b, p.a);
    sumlen += len;
    if (i + 1 < pcs.size()) { long ov = p.b + N - pcs[i + 1].a; long w = pcs[i + 1].a - p.b; fprintf(fj, "%zu %ld %ld\n", i, w, ov); sumov += ov; jh[w < 15 ? w : 15]++; }
  }
  fclose(fp); fclose(fj);
  fprintf(fs, "identity: sum len %ld - sum ov %ld = %ld (word length %ld)\n", sumlen, sumov, sumlen - sumov, L);
  fprintf(fs, "junction weights:"); for (int w = 0; w < 16; w++) if (jh[w]) fprintf(fs, " %d:%ld", w, jh[w]); fprintf(fs, "\n");
  fprintf(fs, "fixed pieces (first 50):"); for (size_t q = 0; q < fixedlist.size() && q < 50; q++) fprintf(fs, " %ld", fixedlist[q]); fprintf(fs, "\n");
  fclose(fs);
  fprintf(stderr, "done\n");
  return 0;
}
