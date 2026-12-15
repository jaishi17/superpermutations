// relocut13t SEL MAP ORIENT PCS MINW TOPK OUT   (build13, n = 13, for ring13/atsp/relocut2.py)
// Candidate JOINT moves for WHOLE single-piece closed trails: re-open trail t at a permutation position s (previous
// permutation position e, step weight w = s - e >= MINW; piece "N t s l S' E'", l = R + 13 - w, S' = window at s,
// E' = window at e) AND move it to another gap of the word.  PCS = the current word (ring13 lines "N t a l S E" /
// "K i S E l").  Exact length change of moving piece x (at position i, between p and q) into gap g = (u, v) of the word
// without x:  d = (13 - ov(E_u, S')) + (13 - ov(E', S_v)) - w(u, v) + (l' - l_x) - rem(x),
//   rem(x) = w(p, x) + w(x, q) - w(p, q) (ends: the one junction), w = 13 - overlap.
// d < 0 needs max(a, b) >= k0 = ceil((14 + dl - rem) / 2): gaps found by hash lookups (k0-letter prefix of S' among
// the E_u suffixes, k0-letter suffix of E' among the S_v prefixes); also both word ends and the gap left by x (= in
// place).  Writes the TOPK best openings per trail with d < 0:  "t s l S' E' d gap"  (gap -1 start, -2 end, -3 in place).
#include "sel13.h"
#include <unordered_map>
#include <algorithm>
using namespace sel13;
static inline int ovc(W13 E, W13 S) { for (int k = 12; k > 0; k--) { W13 m = (((W13)1) << (4 * k)) - 1; if ((E & m) == (S >> (4 * (13 - k)))) return k; } return 0; }
static inline uint64_t kpre(W13 S, int k) { return ((uint64_t)(S >> (4 * (13 - k))) << 4) | (uint64_t)k; }
static inline uint64_t ksuf(W13 E, int k) { return ((uint64_t)(E & ((((W13)1) << (4 * k)) - 1)) << 4) | (uint64_t)k; }
static W13 codeof(const string& w) { W13 c = 0; for (int k = 0; k < 13; k++) { char ch = w[k]; int v = ch <= '9' ? ch - '0' : ch - 'A' + 10; c = (c << 4) | (W13)v; } return c; }
struct Cand { long long d; int64_t s; int w; W13 S, E; int gap; };
int main(int argc, char** argv) {
  if (argc < 8) { fprintf(stderr, "usage: relocut13t SEL MAP ORIENT PCS MINW TOPK OUT\n"); return 1; }
  if (load(13, argv[1], argv[2], argv[3])) return 2;
  int MINW = atoi(argv[5]), TOPK = atoi(argv[6]);
  struct P { char kind; int t; long long a, l; W13 S, E; };
  vector<P> ps;
  { FILE* f = fopen(argv[4], "r"); if (!f) { perror(argv[4]); return 2; } char line[512];
    while (fgets(line, sizeof line, f)) {
      char k; P p; char s[64], e[64];
      if (line[0] == 'N') { long long t; if (sscanf(line, "%c %lld %lld %lld %63s %63s", &k, &t, &p.a, &p.l, s, e) != 6) continue; p.kind = 'N'; p.t = (int)t; }
      else if (line[0] == 'K') { long long i; if (sscanf(line, "%c %lld %63s %63s %lld", &k, &i, s, e, &p.l) != 5) continue; p.kind = 'K'; p.t = -1; p.a = i; }
      else continue;
      p.S = codeof(s); p.E = codeof(e); ps.push_back(p);
    }
    fclose(f); }
  int m = (int)ps.size();
  vector<int> wg(m - 1); for (int g = 0; g + 1 < m; g++) wg[g] = 13 - ovc(ps[g].E, ps[g + 1].S);
  vector<int> rem(m), wmerge(m, -1);
  for (int i = 0; i < m; i++) {
    if (i == 0) rem[i] = wg[0]; else if (i == m - 1) rem[i] = wg[m - 2];
    else { wmerge[i] = 13 - ovc(ps[i - 1].E, ps[i + 1].S); rem[i] = wg[i - 1] + wg[i] - wmerge[i]; }
  }
  unordered_map<int, int> cnt; for (auto& p : ps) if (p.kind == 'N') cnt[p.t]++;
  unordered_map<uint64_t, vector<int>> HE, HS; HE.reserve(m * 13); HS.reserve(m * 13);
  for (int g = 0; g + 1 < m; g++) for (int k = 1; k <= 12; k++) { HE[ksuf(ps[g].E, k)].push_back(g); HS[kpre(ps[g + 1].S, k)].push_back(g); }
  FILE* fo = fopen(argv[7], "w"); if (!fo) { perror(argv[7]); return 2; }
  long long ntr = 0, nopen = 0, nhit = 0, nneg = 0, ntrneg = 0, sumbest = 0; long long bestd = 0;
  vector<uint8_t> L;
  for (int i = 0; i < m; i++) {
    const P& x = ps[i];
    if (x.kind != 'N' || cnt[x.t] != 1) continue;
    int64_t R = TR[x.t].R; long long wc = R + 13 - x.l;
    if (wc < 1 || wc > 12) continue;                                  // not a whole closed trail
    spell(x.t, L); if ((int64_t)L.size() != R) { fprintf(stderr, "trail %d: spelled %zu != R %lld\n", x.t, L.size(), (long long)R); return 3; }
    ntr++;
    vector<Cand> B;
    auto consider = [&](long long d, int64_t s, int w, W13 Sp, W13 Ep, int gap) {
      if (d >= 0) return; nneg++;
      if ((int)B.size() >= TOPK && d >= B.back().d) return;
      for (auto& c : B) if (c.s == s) { if (d < c.d) { c.d = d; c.gap = gap; sort(B.begin(), B.end(), [](const Cand& a, const Cand& b) { return a.d < b.d; }); } return; }
      B.push_back({d, s, w, Sp, Ep, gap}); sort(B.begin(), B.end(), [](const Cand& a, const Cand& b) { return a.d < b.d; });
      if ((int)B.size() > TOPK) B.pop_back();
    };
    auto eval = [&](int64_t s, int w, W13 Sp, W13 Ep) {
      nopen++;
      long long dl = (R + 13 - w) - x.l; int r = rem[i];
      { int f = (i == 0) ? 1 : 0, l = (i == m - 1) ? m - 2 : m - 1;
        consider((13 - ovc(Ep, ps[f].S)) + dl - r, s, w, Sp, Ep, -1); consider((13 - ovc(ps[l].E, Sp)) + dl - r, s, w, Sp, Ep, -2); }
      if (i > 0 && i < m - 1) consider((13 - ovc(ps[i - 1].E, Sp)) + (13 - ovc(Ep, ps[i + 1].S)) - wmerge[i] + dl - r, s, w, Sp, Ep, -3);
      long long k0 = (14 + dl - r + 1) / 2; if (k0 < 1) k0 = 1; if (k0 > 12) return;
      auto tryg = [&](int g) {
        if (g == i - 1 || g == i) return;
        nhit++;
        int a = ovc(ps[g].E, Sp), b = ovc(Ep, ps[g + 1].S);
        consider((13 - a) + (13 - b) - wg[g] + dl - r, s, w, Sp, Ep, g);
      };
      auto it = HE.find(kpre(Sp, (int)k0)); if (it != HE.end()) for (int g : it->second) tryg(g);
      auto jt = HS.find(ksuf(Ep, (int)k0)); if (jt != HS.end()) for (int g : jt->second) tryg(g);
    };
    // rolling windows over the cyclic trail; permutation positions; openings at steps of weight >= MINW
    const W13 M52 = (((W13)1) << 52) - 1;
    W13 c = 0; for (int k = 0; k < 13; k++) c = (c << 4) | (W13)L[k % R];
    int64_t firstp = -1; W13 firstW = 0; int64_t e = -1; W13 eW = 0;
    for (int64_t p = 0; p < R; p++) {
      if (p) c = ((c << 4) | (W13)L[(p + 12) % R]) & M52;
      if (!isperm(c)) continue;
      if (e >= 0) { int w = (int)(p - e); if (w >= MINW && w <= 12) eval(p, w, c, eW); }
      else { firstp = p; firstW = c; }
      e = p; eW = c;
    }
    if (firstp >= 0 && e >= 0) { int w = (int)(firstp + R - e); if (w >= MINW && w <= 12) eval(firstp, w, firstW, eW); }   // wrap-around step
    if (!B.empty()) { ntrneg++; sumbest += B[0].d; if (B[0].d < bestd) bestd = B[0].d; }
    for (auto& cd : B) fprintf(fo, "%d %lld %lld %s %s %lld %d\n", x.t, (long long)(cd.s % R), (long long)(R + 13 - cd.w), wstr(cd.S).c_str(), wstr(cd.E).c_str(), cd.d, cd.gap);
  }
  fclose(fo);
  fprintf(stderr, "whole trails %lld, openings %lld, hash hits %lld, improving (opening, gap) %lld; trails with an improving move %lld (best %lld, sum of per-trail best %lld)\n",
          ntr, nopen, nhit, nneg, ntrneg, bestd, sumbest);
  return 0;
}
