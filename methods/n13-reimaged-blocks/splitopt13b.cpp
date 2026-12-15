// splitopt13 N SEL MAP ORIENT QUERIES OUT   (build13, for ring13)
// SPLIT-POINT CHOICE for trails visited in several pieces.  A query "q t cur lo hi EP SQ" asks: on trail t, move the
// split between two trail-consecutive pieces (the earlier one ends at the permutation position before the split, the
// later one starts at the split) to a permutation position s in [lo, hi] (unwrapped, taken mod R), given the word
// predecessor P of the later piece (last window EP) and the word successor Q of the earlier piece (first window SQ).
// Length change of a split at s (vs. any reference) = -w_t(s) - ov(E(prev(s)), SQ) - ov(EP, S(s)), w_t(s) = s - prev(s).
// Writes "q s e w_t f fcur S E ok Ecur wcur" for the best s (ties keep cur), f = value at s, fcur = value at cur; ok = 1 if cur is
// a permutation position of t with prev(cur) consistent (always checked).
#include "sel13.h"
#include <unordered_map>
using namespace sel13;
static int ovs(const string& E, const string& S) { for (int k = 12; k > 0; k--) if (E.compare(13 - k, k, S, 0, k) == 0) return k; return 0; }
int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage: splitopt13 N SEL MAP ORIENT QUERIES OUT\n"); return 1; }
  if (load(atoi(argv[1]), argv[2], argv[3], argv[4])) return 2;
  FILE* fq = fopen(argv[5], "r"); FILE* fo = fopen(argv[6], "w");
  if (!fq || !fo) { fprintf(stderr, "files\n"); return 2; }
  struct Q { long long q, cur, lo, hi; string EP, SQ; };
  unordered_map<int, vector<Q>> byT; long long q, cur, lo, hi; int t; char EP[64], SQ[64]; long long nq = 0;
  while (fscanf(fq, "%lld %d %lld %lld %lld %63s %63s", &q, &t, &cur, &lo, &hi, EP, SQ) == 7) { byT[t].push_back({q, cur, lo, hi, EP, SQ}); nq++; }
  vector<uint8_t> L; long long nimp = 0, gain = 0, bad = 0;
  for (auto& kv : byT) {
    int tt = kv.first; spell(tt, L); int64_t R = (int64_t)L.size();
    auto win = [&](int64_t p) { W13 c = 0; for (int k = 0; k < 13; k++) { c = (c << 4) | (W13)L[((p + k) % R + R) % R]; } return c; };
    // permutation flags once per trail
    vector<uint8_t> isp(R);
    { const W13 M52 = (((W13)1) << 52) - 1; W13 c = win(0); for (int64_t p = 0; p < R; p++) { if (p) c = ((c << 4) | (W13)L[(p + 12) % R]) & M52; isp[p] = isperm(c) ? 1 : 0; } }
    auto prevp = [&](int64_t s) { int64_t p = s - 1; for (int k = 0; k < 64; k++, p--) if (isp[((p % R) + R) % R]) return p; return (int64_t)-1; };
    for (auto& Qr : kv.second) {
      // value at s (O(1) overlaps of permutation windows on 4-bit codes, first letter most significant)
      auto code = [](const string& w) { W13 c = 0; for (int k = 0; k < 13; k++) { char ch = w[k]; int v = ch <= '9' ? ch - '0' : ch - 'A' + 10; c = (c << 4) | (W13)v; } return c; };
      const W13 EPc = code(Qr.EP), SQc = code(Qr.SQ); int posQ[16]; for (int k = 0; k < 13; k++) posQ[(SQc >> (4 * (12 - k))) & 15] = k;
      const int epl = (int)(EPc & 15);
      auto ovc = [](W13 E, W13 S, int k) -> int { if (k <= 0) return 0; W13 m = (k >= 16) ? ~(W13)0 : (((W13)1 << (4 * k)) - 1); return ((E & m) == (S >> (4 * (13 - k)))) ? k : 0; };
      auto f = [&](int64_t s, int64_t e) -> long long {
        W13 Sw = win(s), Ew = win(e);
        int k1 = ovc(Ew, SQc, posQ[Ew & 15] + 1);
        int p = -1; for (int k = 0; k < 13; k++) if ((int)((Sw >> (4 * (12 - k))) & 15) == epl) { p = k; break; }
        int k2 = ovc(EPc, Sw, p + 1);
        return -(s - e) - k1 - k2;
      };
      int ok = isp[((Qr.cur % R) + R) % R] ? 1 : 0;
      int64_t ec = prevp(Qr.cur); if (ec < 0) ok = 0;
      long long fcur = ok ? f(Qr.cur, ec) : (1LL << 40);
      long long best = fcur; int64_t bs = Qr.cur, be = ec;
      int64_t e = prevp(Qr.lo);
      for (int64_t s = Qr.lo; s <= Qr.hi; s++) {
        if (!isp[((s % R) + R) % R]) continue;
        if (e >= 0 && s - e <= 12) {
          long long v = f(s, e);
          if (v < best) { best = v; bs = s; be = e; }
        }
        e = s;
      }
      if (!ok) bad++;
      if (best < fcur && ok) { nimp++; gain += fcur - best; }
      fprintf(fo, "%lld %lld %lld %lld %lld %lld %s %s %d %s %lld\n", Qr.q, (long long)bs, (long long)be, (long long)(bs - be), best, fcur,
              wstr(win(bs)).c_str(), wstr(win(be)).c_str(), ok, ec >= 0 ? wstr(win(ec)).c_str() : "-", (long long)(ec >= 0 ? Qr.cur - ec : -1));
    }
  }
  fclose(fo);
  fprintf(stderr, "queries %lld improvable %lld (sum of independent gains %lld) bad %lld\n", nq, nimp, gain, bad);
  return 0;
}
