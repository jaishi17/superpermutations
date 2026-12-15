// wvit13 SEL MAP ORIENT PCS MINW RMAX OUTPCS [REPORT]   (n13recut) - WHOLE-WORD EXACT IN-ORDER RE-CUT at n = 13.
// The word = pieces in order ("N t a l S E" = l letters of closed trail t from offset a, S/E its first/last window;
// "K i S E l" = fixed text).  Every piece that is a WHOLE single-piece closed trail (the trail occurs in no other piece
// and l = R + 13 - w with 1 <= w <= 12) with R <= RMAX gets all its openings as options:
//   (a) every permutation position p of the cyclic trail whose own step weight w_t = p - prev(p) >= MINW:
//       piece "N t p R+13-w_t S(p) E(prev p)";
//   (b) a rowless trail (kind 0) also its 11 vertex cuts: offset 169 * i, length R + 10 (ring13 rldp convention);
//   (c) its current cut.
// All other pieces keep their single current option.  Viterbi over the fixed order (both word ends free):
//   cost(b) = l_b + min( min_a cost(a), min_k [ best_k(prefix_k(S_b)) - k ] ),
//   best_k(u) = min cost(a) over the previous piece's options a whose E ends with u (|u| = k)  (exact: the overlap of
// E_a and S_b is the largest k with suffix_k(E_a) = prefix_k(S_b)).  Word length = min over the last piece's options.
// Writes the optimal arrangement (OUTPCS, same order, ties keep the current cut where possible) and a report of the
// changed maximal runs with their exact length change (REPORT).
#include "../n13-reimaged-blocks/sel13.h"
#include <unordered_map>
using namespace sel13;
static inline int ovc(W13 E, W13 S) { for (int k = 12; k > 0; k--) { W13 m = (((W13)1) << (4 * k)) - 1; if ((E & m) == (S >> (4 * (13 - k)))) return k; } return 0; }
static W13 codeof(const char* w) { W13 c = 0; for (int k = 0; k < 13; k++) { int v = val(w[k]); c = (c << 4) | (W13)v; } return c; }
struct Opt { long long a, l; W13 S, E; };
struct Piece { char kind; int t; long long a, l; W13 S, E; long long ki; };
int main(int argc, char** argv) {
  if (argc < 8) { fprintf(stderr, "usage: wvit13 SEL MAP ORIENT PCS MINW RMAX OUTPCS [REPORT]\n"); return 1; }
  if (load(13, argv[1], argv[2], argv[3])) return 2;
  int MINW = atoi(argv[5]); long long RMAX = atoll(argv[6]); long long RMAX3 = getenv("RMAX3") ? atoll(getenv("RMAX3")) : RMAX;   // RMAX < R <= RMAX3: weight-3 openings only
  vector<Piece> ps;
  { FILE* f = fopen(argv[4], "r"); if (!f) { perror(argv[4]); return 2; } char line[512];
    while (fgets(line, sizeof line, f)) {
      Piece p; char s[64], e[64]; char k;
      if (line[0] == 'N') { long long t; if (sscanf(line, "%c %lld %lld %lld %63s %63s", &k, &t, &p.a, &p.l, s, e) != 6) continue; p.kind = 'N'; p.t = (int)t; p.ki = -1; }
      else if (line[0] == 'K') { long long i; if (sscanf(line, "%c %lld %63s %63s %lld", &k, &i, s, e, &p.l) != 5) continue; p.kind = 'K'; p.t = -1; p.a = 0; p.ki = i; }
      else continue;
      p.S = codeof(s); p.E = codeof(e); ps.push_back(p);
    }
    fclose(f); }
  int m = (int)ps.size();
  unordered_map<int, int> cnt; for (auto& p : ps) if (p.kind == 'N') cnt[p.t]++;
  unordered_map<int, int> ktr;   // env KTRAILS: lines "piece_index trail" = literal pieces that write one whole closed trail
  if (getenv("KTRAILS")) { FILE* f = fopen(getenv("KTRAILS"), "r"); int a, b; while (f && fscanf(f, "%d %d", &a, &b) == 2) ktr[a] = b; if (f) fclose(f); fprintf(stderr, "whole-trail literal pieces %zu\n", ktr.size()); }
  long long cur = 0; for (int i = 0; i < m; i++) { cur += ps[i].l; if (i) cur -= ovc(ps[i - 1].E, ps[i].S); }
  fprintf(stderr, "pieces %d, current length %lld\n", m, cur);
  // options
  vector<vector<Opt>> O(m);
  long long nopt = 0, nwhole = 0, nskipbig = 0, nbadcur = 0; vector<uint8_t> L;
  for (int i = 0; i < m; i++) {
    const Piece& x = ps[i];
    O[i].push_back({x.a, x.l, x.S, x.E});
    int tt = x.t;
    if (x.kind == 'K') { auto it = ktr.find(i); if (it == ktr.end()) continue; tt = it->second; }   // whole-trail literal piece
    else { if (cnt[x.t] != 1) continue; int64_t R0 = TR[x.t].R; long long wc = R0 + 13 - x.l; if (wc < 1 || wc > 12) continue; }
    int64_t R = TR[tt].R;
    int mw = MINW;
    if (R > RMAX) { if (R > RMAX3) { nskipbig++; continue; } mw = 3; }   // big trails: weight-3 openings only
    nwhole++;
    spell(tt, L); if ((int64_t)L.size() != R) { fprintf(stderr, "trail %d spelled %zu != R %lld\n", tt, L.size(), (long long)R); return 3; }
    if (x.kind == 'N' && (cwin(L.data(), R, x.a) != x.S || cwin(L.data(), R, x.a + x.l - 13) != x.E)) { nbadcur++; if (nbadcur <= 5) fprintf(stderr, "piece %d (trail %d a %lld l %lld): S/E differ from the spelled trail\n", i, tt, x.a, x.l); }
    const W13 MM = (((W13)1) << 52) - 1;
    W13 c = 0; for (int k = 0; k < 13; k++) c = (c << 4) | (W13)L[k % R];
    int64_t firstp = -1; W13 firstW = 0; int64_t e = -1; W13 eW = 0;
    for (int64_t p = 0; p < R; p++) {
      if (p) c = ((c << 4) | (W13)L[(p + 12) % R]) & MM;
      if (!isperm(c)) continue;
      if (e >= 0) { int w = (int)(p - e); if (w >= mw && w <= 12) O[i].push_back({p, R + 13 - w, c, eW}); }
      else { firstp = p; firstW = c; }
      e = p; eW = c;
    }
    if (firstp >= 0 && e >= 0) { int w = (int)(firstp + R - e); if (w >= mw && w <= 12) O[i].push_back({firstp, R + 13 - w, firstW, eW}); }
    if (TR[tt].kind == 0) for (int v = 0; v < 11; v++) { long long a = 169LL * v; O[i].push_back({a, R + 10, cwin(L.data(), R, a), cwin(L.data(), R, a + R - 3)}); }
    // dedup (keep the first = current)
    { vector<Opt> u; u.reserve(O[i].size());
      unordered_map<long long, int> seen; for (auto& o : O[i]) { long long key = o.a * 64 + (o.l - R); if (seen.count(key)) continue; seen[key] = 1; u.push_back(o); }
      O[i].swap(u); }
    nopt += (long long)O[i].size();
  }
  fprintf(stderr, "whole trails with options %lld (skipped big %lld), options %lld, current pieces inconsistent with the spelling %lld\n", nwhole, nskipbig, nopt, nbadcur);
  // Viterbi
  vector<vector<long long>> cost(m); vector<vector<int>> back(m);
  cost[0].resize(O[0].size()); back[0].assign(O[0].size(), -1);
  for (size_t b = 0; b < O[0].size(); b++) cost[0][b] = O[0][b].l;
  for (int i = 1; i < m; i++) {
    const vector<Opt>& A = O[i - 1]; const vector<long long>& CA = cost[i - 1];
    int a0 = 0; for (size_t a = 1; a < A.size(); a++) if (CA[a] < CA[a0]) a0 = (int)a;
    // best_k tables: key = (suffix << 4) | k ; ties -> smaller index (the current cut is index 0)
    unordered_map<uint64_t, int> T; T.reserve(A.size() * 13);
    for (size_t a = 0; a < A.size(); a++) for (int k = 1; k <= 12; k++) {
      uint64_t key = ((uint64_t)(A[a].E & ((((W13)1) << (4 * k)) - 1)) << 4) | (uint64_t)k;
      auto it = T.find(key); if (it == T.end() || CA[a] < CA[it->second]) T[key] = (int)a; }
    const vector<Opt>& B = O[i]; cost[i].resize(B.size()); back[i].resize(B.size());
    for (size_t b = 0; b < B.size(); b++) {
      long long bv = CA[a0]; int ba = a0;
      // exact value of the current predecessor pairing first (keeps ties on the current arrangement)
      for (int k = 12; k >= 1; k--) {
        uint64_t key = ((uint64_t)(B[b].S >> (4 * (13 - k))) << 4) | (uint64_t)k;
        auto it = T.find(key); if (it == T.end()) continue;
        long long v = CA[it->second] - k; if (v < bv) { bv = v; ba = it->second; }
      }
      cost[i][b] = bv + B[b].l; back[i][b] = ba;
    }
  }
  int bl = 0; for (size_t b = 1; b < O[m - 1].size(); b++) if (cost[m - 1][b] < cost[m - 1][bl]) bl = (int)b;
  long long best = cost[m - 1][bl];
  vector<int> ch(m); ch[m - 1] = bl; for (int i = m - 1; i > 0; i--) ch[i - 1] = back[i][ch[i]];
  // exact re-evaluation of the chosen arrangement
  long long tot = 0; for (int i = 0; i < m; i++) { tot += O[i][ch[i]].l; if (i) tot -= ovc(O[i - 1][ch[i - 1]].E, O[i][ch[i]].S); }
  fprintf(stderr, "Viterbi optimum %lld, re-evaluated %lld, current %lld, change %lld\n", best, tot, cur, tot - cur);
  FILE* fo = fopen(argv[7], "w");
  for (int i = 0; i < m; i++) {
    const Piece& x = ps[i]; const Opt& o = O[i][ch[i]];
    if (x.kind == 'K' && ch[i] == 0) fprintf(fo, "K %lld %s %s %lld\n", x.ki, wstr(x.S).c_str(), wstr(x.E).c_str(), x.l);
    else fprintf(fo, "N %d %lld %lld %s %s\n", x.kind == 'K' ? ktr[i] : x.t, o.a, o.l, wstr(o.S).c_str(), wstr(o.E).c_str());
  }
  fclose(fo);
  if (argc > 8) {
    FILE* fr = fopen(argv[8], "w"); int i = 0; long long nrun = 0, nz = 0;
    while (i < m) {
      if (ch[i] == 0) { i++; continue; }
      int j = i; while (j + 1 < m && ch[j + 1] != 0) j++;
      int lo = max(0, i - 1), hi = min(m - 1, j + 1);
      long long d = 0;
      for (int q = i; q <= j; q++) d += O[q][ch[q]].l - ps[q].l;
      for (int q = lo + 1; q <= hi; q++) d -= ovc(O[q - 1][ch[q - 1]].E, O[q][ch[q]].S) - ovc(ps[q - 1].E, ps[q].S);
      fprintf(fr, "run %d..%d delta %lld:", i, j, d);
      for (int q = i; q <= j; q++) fprintf(fr, " %s%d@%lld/%lld", ps[q].kind == 'K' ? "K" : "", ps[q].kind == 'K' ? ktr[q] : ps[q].t, O[q][ch[q]].a, O[q][ch[q]].l);
      fprintf(fr, "\n"); nrun++; if (d == 0) nz++;
      i = j + 1;
    }
    fprintf(fr, "changed runs %lld, ties %lld\n", nrun, nz); fclose(fr);
  }
  return 0;
}
