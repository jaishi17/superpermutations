// recover13b: recover13 (n13_level/src/recover13.cpp) with the two letter roles decided PER LOOP (reimage13).
//   recover13b N S Z OUTPREFIX < word
// A word may write some closed trails with the two top letters exchanged (W-0272: "dual-orientation switching").
// Both reads (s,z) = (S,Z) [orientation 0] and (Z,S) [orientation 1] are collected in one pass, as in recover13.
// Per loop, a row read in one orientation shows ALL K classes as z-loops in the other orientation ("D-like"), and a
// loop without a row is "tz" (no z-moves, <= 2 weight-3 exits) in the other orientation. Merge rule:
//   A0 row  & A1 D-like -> row of orientation 0      A0 D-like & A1 row -> row of orientation 1
//   A0 D-like & A1 tz   -> loop without a row, orientation 0 (its small trail has z = Z circulating)
//   A0 tz & A1 D-like   -> loop without a row, orientation 1
//   anything else       -> MIXED (reported)
// Full rows: start rotation from the weight-3 entries (in the loop's own orientation), then fixed by propagation
// from the predecessor non-full row (across the merged selection). Every row's successor is checked.
// Outputs OUTPREFIX.sel (x v, v = 0 for a loop without a row, in relabelled letters, like recover13),
// OUTPREFIX.orient (uint8 per loop rank: 0/1, 255 = unseen/mixed), OUTPREFIX.map (map of orientation 0),
// OUTPREFIX.bad (loops with a problem, canonical, with a reason code).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
using namespace std;
static int n, K;
static uint64_t FACT[17];
static inline uint64_t xcode(const int* x) { uint64_t r = 0; for (int i = 0; i < K; i++) r |= (uint64_t)x[i] << (4 * i); return r; }
static inline void xdecode(uint64_t c, int* x) { for (int i = 0; i < K; i++) x[i] = (c >> (4 * i)) & 15; }
static inline void canon(const int* x, int* y) { int i = 0; while (x[i] != 0) i++; for (int t = 0; t < K; t++) y[t] = x[(i + t) % K]; }
static inline uint32_t lrank(const int* L) {
  uint32_t used = 0; uint64_t r = 0;
  for (int j = 1; j < K; j++) { int c = L[j]; int smaller = (c - 1) - __builtin_popcount(used & ((1u << c) - 2)); r += (uint64_t)smaller * FACT[K - 1 - j]; used |= 1u << c; }
  return (uint32_t)r; }
static void lunrank(uint32_t r, int* L) {
  L[0] = 0; uint32_t used = 0; uint64_t rr = r;
  for (int j = 1; j < K; j++) { uint64_t f = FACT[K - 1 - j]; int k = rr / f; rr %= f;
    for (int c = 1; c < K; c++) if (!(used & (1u << c))) { if (k == 0) { L[j] = c; used |= 1u << c; break; } k--; } } }
static void gstep(const int* x, int v, int* y) {
  int k = 0;
  if (v == K) { for (int i = 1; i <= K - 2; i++) y[k++] = x[i]; y[k++] = x[0]; y[k++] = x[K - 1]; }
  else { for (int i = v + 1; i < K; i++) y[k++] = x[i]; for (int i = 0; i <= v - 2; i++) y[k++] = x[i]; y[k++] = x[v]; y[k++] = x[v - 1]; }
}
static inline int val(int ch) { if (ch >= '0' && ch <= '9') return ch - '0'; if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10; if (ch >= 'a' && ch <= 'f') return ch - 'a' + 10; return -1; }
struct Asg { int s, z; int relab[16]; vector<uint8_t> zm, w3in; };
enum { ST_UNSEEN = 0, ST_DLIKE = 1, ST_TZ = 2, ST_FULL = 3, ST_ROW = 4, ST_BAD = 5 };
int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage: recover13b N S Z OUTPREFIX < word\n"); return 1; }
  n = atoi(argv[1]); K = n - 2; FACT[0] = 1; for (int i = 1; i <= 16; i++) FACT[i] = FACT[i - 1] * i;
  uint32_t NL = FACT[K - 1];
  Asg A[2];
  int S = atoi(argv[2]), Z = atoi(argv[3]);
  for (int a = 0; a < 2; a++) { A[a].s = a ? Z : S; A[a].z = a ? S : Z; int k = 0; for (int q = 0; q < 16; q++) A[a].relab[q] = -1;
    for (int q = 0; q < n; q++) if (q != A[a].s && q != A[a].z) A[a].relab[q] = k++;
    A[a].zm.assign((size_t)NL * K, 0); A[a].w3in.assign((size_t)NL * K, 0); }
  vector<uint8_t> w3out(NL, 0), seen(NL, 0);
  static unsigned char buf[1 << 20]; size_t got;
  int ring[32]; uint64_t len = 0; int cnt[16] = {0}, distinct = 0;
  int64_t prevwin = -1; int lastFirst = -1;
  uint32_t pL = 0; int pvs[2] = {-1, -1}; bool havePrev = false;
  map<int, uint64_t> wh; uint64_t nvis = 0, nwin = 0;
  while ((got = fread(buf, 1, sizeof buf, stdin)) > 0) {
    for (size_t i = 0; i < got; i++) {
      int v = val(buf[i]); if (v < 0) continue;
      ring[len & 31] = v; len++;
      if (len > (uint64_t)n) { if (--cnt[ring[(len - 1 - n) & 31]] == 0) distinct--; }
      if (cnt[v]++ == 0) distinct++;
      if (len < (uint64_t)n || distinct != n) continue;
      int64_t p = len - n; nwin++;
      int first = ring[p & 31];
      if (prevwin >= 0 && p - prevwin == 1) { prevwin = p; lastFirst = first; continue; }
      nvis++;
      int wg = prevwin < 0 ? 0 : (int)min<int64_t>(p - prevwin, 1000);
      if (prevwin >= 0) wh[wg]++;
      int cyc[16]; for (int t = 0; t < n; t++) cyc[t] = ring[(p + t) & 31];
      const int* rl = A[0].relab; int old[16], k = 0;
      for (int t = 0; t < n; t++) if (rl[cyc[t]] >= 0) old[k++] = rl[cyc[t]];
      int L[16]; canon(old, L); uint32_t li = lrank(L); seen[li] = 1;
      int vs[2];
      for (int a = 0; a < 2; a++) {
        int is = 0; while (cyc[is] != A[a].s) is++; int kk = (is + 1) % n; while (rl[cyc[kk]] < 0) kk = (kk + 1) % n; vs[a] = rl[cyc[kk]]; }
      if (havePrev) {
        if (wg == 2 && pL == li) {
          for (int a = 0; a < 2; a++) if (lastFirst == A[a].z && pvs[a] == vs[a]) { uint8_t& c = A[a].zm[(size_t)li * K + vs[a]]; if (c < 255) c++; }
        }
        if (wg == 3) {
          if (pL != li) { if (w3out[pL] < 255) w3out[pL]++; }
          for (int a = 0; a < 2; a++) { uint8_t& c = A[a].w3in[(size_t)li * K + vs[a]]; if (c < 255) c++; }
        }
      }
      pL = li; pvs[0] = vs[0]; pvs[1] = vs[1]; havePrev = true;
      prevwin = p; lastFirst = first;
    }
  }
  fprintf(stderr, "length %llu windows %llu visits %llu; weights:", (unsigned long long)len, (unsigned long long)nwin, (unsigned long long)nvis);
  for (auto& kv : wh) fprintf(stderr, " %d:%llu", kv.first, (unsigned long long)kv.second);
  fprintf(stderr, "\n");
  uint64_t nseen = 0; for (uint32_t li = 0; li < NL; li++) nseen += seen[li];
  fprintf(stderr, "loops seen %llu of %u\n", (unsigned long long)nseen, NL);
  // per-assignment classification
  vector<uint8_t> st[2]; vector<uint64_t> sx[2]; vector<int8_t> sv[2];
  for (int a = 0; a < 2; a++) {
    st[a].assign(NL, ST_UNSEEN); sx[a].assign(NL, 0); sv[a].assign(NL, -1);
    for (uint32_t li = 0; li < NL; li++) {
      if (!seen[li]) continue;
      int L[16]; lunrank(li, L);
      const uint8_t* zm = &A[a].zm[(size_t)li * K]; const uint8_t* wi = &A[a].w3in[(size_t)li * K];
      int inR[16] = {0}, nr = 0; for (int g = 0; g < K; g++) if (zm[g] >= 4) { inR[g] = 1; nr++; }
      if (nr == K) { st[a][li] = ST_DLIKE; sx[a][li] = xcode(L); sv[a][li] = 0; continue; }
      if (nr == 0) {
        if (w3out[li] <= 2) { st[a][li] = ST_TZ; sx[a][li] = xcode(L); sv[a][li] = 0; continue; }
        int x0 = max_element(wi, wi + K) - wi;
        int i = 0; while (L[i] != x0) i++; int x[16]; for (int t = 0; t < K; t++) x[t] = L[(i + t) % K];
        st[a][li] = ST_FULL; sx[a][li] = xcode(x); sv[a][li] = K; continue; }
      int v = K - nr; int cand = -1, ncand = 0;
      for (int i = 0; i < K; i++) if (!inR[L[i]] && inR[L[(i + K - 1) % K]]) { cand = i; ncand++; }
      if (ncand != 1) { st[a][li] = ST_BAD; continue; }
      int x[16]; for (int t = 0; t < K; t++) x[t] = L[(cand + t) % K];
      bool okR = true; for (int t = v; t < K; t++) if (!inR[x[t]]) okR = false;
      if (!okR) { st[a][li] = ST_BAD; continue; }
      st[a][li] = ST_ROW; sx[a][li] = xcode(x); sv[a][li] = v;
    }
  }
  // merge
  vector<uint64_t> MX(NL, 0); vector<int8_t> MV(NL, -1); vector<uint8_t> OR(NL, 255), why(NL, 0);
  map<pair<int,int>, long> combo; map<pair<int,int>, long> mixres;
  const int STRONG = 8;   // a repair slice (z through all K+1 gaps) gives ~K z-moves; an inserted slice of a row with
                          // v classes, read in the wrong roles, gives <= v moves. Rows of small v are told apart by this.
  for (uint32_t li = 0; li < NL; li++) {
    int s0 = st[0][li], s1 = st[1][li]; combo[{s0, s1}]++;
    bool r0 = (s0 == ST_FULL || s0 == ST_ROW), r1 = (s1 == ST_FULL || s1 == ST_ROW);
    if (r0 && s1 == ST_DLIKE) { MX[li] = sx[0][li]; MV[li] = sv[0][li]; OR[li] = 0; }
    else if (r1 && s0 == ST_DLIKE) { MX[li] = sx[1][li]; MV[li] = sv[1][li]; OR[li] = 1; }
    else if (s0 == ST_DLIKE && s1 == ST_TZ) { MX[li] = sx[0][li]; MV[li] = 0; OR[li] = 0; }
    else if (s0 == ST_TZ && s1 == ST_DLIKE) { MX[li] = sx[1][li]; MV[li] = 0; OR[li] = 1; }
    else {
      int strong[2] = {0, 0};
      for (int a = 0; a < 2; a++) for (int g = 0; g < K; g++) if (A[a].zm[(size_t)li * K + g] >= STRONG) strong[a]++;
      int o = -1;
      if (strong[0] > 0 && strong[1] == 0 && r0) o = 0;
      else if (strong[1] > 0 && strong[0] == 0 && r1) o = 1;
      if (o >= 0 && st[o][li] == ST_ROW && strong[o] != K - sv[o][li]) o = -1;   // every repair class must be strong
      mixres[{s0 * 10 + s1, o}]++;
      if (o >= 0) { MX[li] = sx[o][li]; MV[li] = sv[o][li]; OR[li] = o; }
      else why[li] = 1;
    }
  }
  fprintf(stderr, "mixed loops resolved by strong z-loops (>= %d moves): (A0 st*10 + A1 st, orientation or -1):", STRONG);
  for (auto& kv : mixres) fprintf(stderr, " (%d,%d):%ld", kv.first.first, kv.first.second, kv.second);
  fprintf(stderr, "\n");
  fprintf(stderr, "status combos (A0 status, A1 status): 0 unseen 1 Dlike 2 tz 3 full 4 row 5 bad\n");
  for (auto& kv : combo) fprintf(stderr, "  (%d,%d): %ld\n", kv.first.first, kv.first.second, kv.second);
  // propagate full-row rotations from non-full rows
  long fixed = 0;
  for (uint32_t li = 0; li < NL; li++) {
    int v = MV[li]; if (v <= 0 || v == K) continue;
    int x[16], y[16], c[16]; xdecode(MX[li], x); gstep(x, v, y);
    for (int guard = 0; guard < 100000; guard++) {
      canon(y, c); uint32_t t = lrank(c); if (MV[t] != K) break;
      uint64_t yc = xcode(y); if (MX[t] != yc) { MX[t] = yc; fixed++; }
      int y2[16]; gstep(y, K, y2); memcpy(y, y2, sizeof y);
    }
  }
  // successor check, Q, D, balance
  long ok = 0, bad = 0, Q = 0, D = 0, mixed = 0, orientchg = 0; map<int, long> byv; long nor[2] = {0, 0};
  vector<uint8_t> indeg(NL, 0);
  for (uint32_t li = 0; li < NL; li++) {
    if (why[li]) { mixed++; continue; }
    int v = MV[li]; byv[v]++; nor[OR[li]]++;
    if (v == 0) { D++; continue; }
    Q += K - v;
    int x[16], y[16], c[16]; xdecode(MX[li], x); gstep(x, v, y); canon(y, c); uint32_t t = lrank(c);
    if (MV[t] > 0 && MX[t] == xcode(y) && !why[t]) { ok++; if (indeg[t] < 255) indeg[t]++; if (OR[t] != OR[li]) orientchg++; }
    else { bad++; why[li] = 2; }
  }
  long in0 = 0, in2 = 0; for (uint32_t li = 0; li < NL; li++) if (MV[li] > 0 && !why[li]) { if (indeg[li] == 0) in0++; if (indeg[li] > 1) in2++; }
  fprintf(stderr, "merged: rows ok %ld bad-successor %ld mixed %ld Q %ld D %ld fullfixed %ld; orientation 0: %ld 1: %ld; "
          "edges changing orientation %ld; rows with in-degree 0: %ld, >1: %ld\nrows by v:", ok, bad, mixed, Q, D, fixed, nor[0], nor[1], orientchg, in0, in2);
  for (auto& kv : byv) fprintf(stderr, " %d:%ld", kv.first, kv.second); fprintf(stderr, "\n");
  string pre = argv[4];
  const char* AL = "0123456789ABCDEF";
  FILE* f = fopen((pre + ".sel").c_str(), "w"); fprintf(f, "# selection recovered (recover13b, per-loop roles): orientation 0 = s=%d z=%d, 1 = s=%d z=%d\n", S, Z, Z, S);
  for (uint32_t li = 0; li < NL; li++) { if (MV[li] < 0) continue; int x[16]; xdecode(MX[li], x); char s[20]; for (int i = 0; i < K; i++) s[i] = AL[x[i]]; s[K] = 0; fprintf(f, "%s %d\n", s, MV[li]); }
  fclose(f);
  f = fopen((pre + ".orient").c_str(), "wb"); fwrite(OR.data(), 1, NL, f); fclose(f);
  f = fopen((pre + ".map").c_str(), "w"); string from, to;
  for (int q = 0; q < n; q++) { from += AL[q]; to += AL[q == A[0].s ? K : q == A[0].z ? K + 1 : A[0].relab[q]]; }
  fprintf(f, "%s %s\n", from.c_str(), to.c_str()); fclose(f);
  f = fopen((pre + ".bad").c_str(), "w");
  for (uint32_t li = 0; li < NL; li++) if (why[li]) { int L[16]; lunrank(li, L); for (int i = 0; i < K; i++) fputc(AL[L[i]], f);
    fprintf(f, " why %d st0 %d st1 %d v0 %d v1 %d\n", why[li], st[0][li], st[1][li], sv[0][li], sv[1][li]); }
  fclose(f);
  fprintf(stderr, "wrote %s.sel/.orient/.map/.bad\n", pre.c_str());
}
