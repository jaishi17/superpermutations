// n11recut313 copy (skip-cut 1-cycle length N instead of 12; W1K codes base 16)
// wv306 N PCS WORD [WG=2] [RMAX=1000000] [RSMALL=20000] [OUT.arr]   (n12recut306; from n12merge's wvit)
// EXACT Viterbi re-cut over the given piece ORDER.  Pieces from src/pseg ("idx 0 kind R len g 0 S E pos"): kind W =
// closed piece whose cyclic word is C = WORD[pos, pos + R); the piece text is C^inf[st, st + len) (st = field 7);
// kind X = fixed (record cut only).  Options of a closed piece with R <= RMAX:
//   * plain cuts: leave out the step b -> a between consecutive permutation windows of C (piece = C^inf[a, b + R + N)),
//     g = a - b; all cuts if R <= RSMALL, else cuts with g >= WG;
//   * skip-cuts: C writes a 1-cycle completely (13 consecutive windows u .. u + 12 joined by weight-1 steps, window
//     u + 12 = window u); leaving out the composite step (u + 11 -> next window after u + 12) or (window before u ->
//     u + 1) skips one copy, the other copy stays inside the piece; g = the composite step's letters.
// The record piece is option 0 (it is found among the options, or added as it is).  Junctions: maximal overlap (< N).
// Prints the record-order length (option-0 chain), the optimum, and the improving runs (exact deltas).  OUT.arr
// (build_arr format "piece q a g len S E", a = start offset in C or -1 for the record piece) + OUT.arr.cyc.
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
static inline int lv(char c) { return c >= 'A' ? c - 'A' + 10 : c - '0'; }
static uint64_t PW[20];
struct Opt { uint64_t S, E; int len; int a; int g; };
static uint64_t code(const char* s) { uint64_t v = 0; for (int i = 0; i < N; i++) v = v * N + lv(s[i]); return v; }
static int ovc(uint64_t e, uint64_t s) { for (int k = N - 1; k > 0; k--) if (e % PW[k] == s / PW[N - k]) return k; return 0; }
int main(int argc, char** argv) {
  if (argc < 4) { fprintf(stderr, "usage: wv306 N PCS WORD [WG] [RMAX] [RSMALL] [OUT.arr]\n"); return 1; }
  N = atoi(argv[1]); int WG = argc > 4 ? atoi(argv[4]) : 2; long RMAX = argc > 5 ? atol(argv[5]) : 1000000;
  long RSMALL = argc > 6 ? atol(argv[6]) : 20000; const char* outp = argc > 7 ? argv[7] : nullptr;
  PW[0] = 1; for (int i = 1; i <= N; i++) PW[i] = PW[i - 1] * N;
  struct Pc { int idx; char kind; long R, len; int g; long st; long pos; string S, E; };
  vector<Pc> ps;
  { FILE* f = fopen(argv[2], "r"); char kind[8], S[64], E[64]; int idx, tr, g; long R, len, st, pos;
    while (fscanf(f, "%d %d %7s %ld %ld %d %ld %63s %63s %ld", &idx, &tr, kind, &R, &len, &g, &st, S, E, &pos) == 10) ps.push_back({idx, kind[0], R, len, g, st, pos, S, E});
    fclose(f); }
  int fd = open(argv[3], O_RDONLY); struct stat sb; fstat(fd, &sb);
  const char* W = (const char*)mmap(nullptr, sb.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
  int P = ps.size();
  long nrecadd = 0, nskip = 0, nflip = 0; int FLIPD = getenv("FLIPD") ? atoi(getenv("FLIPD")) : 0;
  auto options = [&](int i, vector<Opt>& o, string* cw) {
    o.clear(); const Pc& p = ps[i];
    Opt rec{code(p.S.c_str()), code(p.E.c_str()), (int)p.len, -1, (int)(p.R + N - p.len)};
    if (p.kind != 'W' || p.R > RMAX) { o.push_back(rec); if (cw) cw->clear(); return; }
    long R = p.R; string CC(W + p.pos, R); CC += CC.substr(0, N);
    // permutation windows of C
    vector<long> pp; { int cnt[16] = {0}; int dist = 0;
      for (int t = 0; t < N; t++) if (cnt[lv(CC[t])]++ == 0) dist++;
      for (long a = 0; a < R; a++) {
        if (dist == N) pp.push_back(a);
        if (--cnt[lv(CC[a])] == 0) dist--;
        if (a + N < (long)CC.size()) { if (cnt[lv(CC[a + N])]++ == 0) dist++; }
      } }
    long m = pp.size();
    auto stepg = [&](long from, long to) -> int { long g = ((to - from) % R + R) % R; if (g == 0) g = R; return (int)g; };
    for (long q = 0; q < m; q++) {
      long a = pp[q], b = pp[(q + m - 1) % m]; int g = stepg(b, a);
      if (q != 0 && R > RSMALL && g < WG) continue;
      o.push_back({code(CC.c_str() + a), code(CC.c_str() + b), (int)(R + N - g), (int)a, g});
    }
    // skip-cuts at completely written 1-cycles: windows pp[q], .., pp[q + 12] consecutive (weight-1 steps)
    if (m > N + 1) {
      for (long q = 0; q < m; q++) {
        bool run = true; for (int t = 1; t <= N && run; t++) run = pp[(q + t) % m] == (pp[q] + t) % R;
        if (!run) continue;
        long u = q, v = (q + N) % m;   // window pp[v] = window pp[u]
        { long b = pp[(v + m - 1) % m], a = pp[(v + 1) % m]; int g = stepg(b, a); if (g < R) { o.push_back({code(CC.c_str() + a), code(CC.c_str() + b), (int)(R + N - g), (int)a, g}); nskip++; } }
        { long b = pp[(u + m - 1) % m], a = pp[(u + 1) % m]; int g = stepg(b, a); if (g < R) { o.push_back({code(CC.c_str() + a), code(CC.c_str() + b), (int)(R + N - g), (int)a, g}); nskip++; } }
      }
    }
    // FLIPD: the A<->B-flipped cyclic word of a small piece (R <= RSMALL) whose permutation set is closed under the swap
    // (checked): same permutation set, other start / end windows; marked by start offset a + R
    if (FLIPD && R <= RSMALL) {
      string F = CC; for (auto& ch : F) ch = ch == 'A' ? 'B' : (ch == 'B' ? 'A' : ch);
      vector<uint64_t> s1, s2; for (long q = 0; q < m; q++) { s1.push_back(code(CC.c_str() + pp[q])); s2.push_back(code(F.c_str() + pp[q])); }
      sort(s1.begin(), s1.end()); sort(s2.begin(), s2.end());
      if (s1 == s2) {
        for (long q = 0; q < m; q++) {
          long a = pp[q], b = pp[(q + m - 1) % m]; int g = stepg(b, a);
          o.push_back({code(F.c_str() + a), code(F.c_str() + b), (int)(R + N - g), (int)(a + R), g}); nflip++;
        }
      }
    }
    // record piece = option 0
    int r0 = -1; for (size_t t = 0; t < o.size(); t++) if (o[t].a == (int)p.st && o[t].S == rec.S && o[t].E == rec.E && o[t].len == rec.len) { r0 = t; break; }
    if (r0 >= 0) swap(o[0], o[r0]); else { o.insert(o.begin(), rec); nrecadd++; }
    if (cw) *cw = CC.substr(0, R);
  };
  // forward DP with backpointers
  vector<vector<int64_t>> F(P); vector<vector<int>> BP(P); vector<Opt> prevo, curo;
  long totopt = 0; int64_t recL = 0;
  vector<int> nopt(P);
  for (int i = 0; i < P; i++) {
    options(i, curo, nullptr); totopt += curo.size(); nopt[i] = curo.size();
    F[i].assign(curo.size(), 0); BP[i].assign(curo.size(), -1);
    if (i == 0) { for (size_t b = 0; b < curo.size(); b++) F[i][b] = curo[b].len; recL = curo[0].len; prevo.swap(curo); continue; }
    vector<unordered_map<uint64_t, pair<int64_t, int>>> M(N);
    int64_t m0 = INT64_MAX; int a0 = -1;
    for (size_t a = 0; a < prevo.size(); a++) {
      int64_t f = F[i - 1][a]; if (f < m0) { m0 = f; a0 = a; }
      for (int k = 1; k < N; k++) {
        uint64_t key = prevo[a].E % PW[k]; auto& mp = M[k];
        auto it = mp.find(key); if (it == mp.end()) mp.emplace(key, make_pair(f, (int)a)); else if (f < it->second.first) it->second = make_pair(f, (int)a);
      }
    }
    for (size_t b = 0; b < curo.size(); b++) {
      int64_t best = m0; int arg = a0;
      for (int k = 1; k < N; k++) {
        auto it = M[k].find(curo[b].S / PW[N - k]);
        if (it != M[k].end() && it->second.first - k < best) { best = it->second.first - k; arg = it->second.second; }
      }
      F[i][b] = best + curo[b].len; BP[i][b] = arg;
    }
    recL += curo[0].len - ovc(prevo[0].E, curo[0].S);
    if (i % 500 == 0) fprintf(stderr, "piece %d/%d options so far %ld\n", i, P, totopt);
    prevo.swap(curo);
  }
  int64_t best = INT64_MAX; int bb = -1;
  for (size_t b = 0; b < F[P - 1].size(); b++) if (F[P - 1][b] < best) { best = F[P - 1][b]; bb = b; }
  printf("pieces %d, options %ld (flip options %ld, skip options %ld, record pieces added as extra option %ld), record-order length (option-0 chain, max overlaps) %ld, Viterbi optimum %ld, change %ld\n",
         P, totopt, nflip, nskip, nrecadd, (long)recL, (long)best, (long)(best - recL));
  vector<int> ch(P); ch[P - 1] = bb; for (int i = P - 1; i > 0; i--) ch[i - 1] = BP[i][ch[i]];
  // runs of changed pieces, exact deltas (boundary pieces at option 0)
  vector<Opt> o; string cw;
  vector<Opt> chosen(P), recopt(P);
  for (int i = 0; i < P; i++) { options(i, o, nullptr); chosen[i] = o[ch[i]]; recopt[i] = o[0]; }
  int nchg = 0; long sumd = 0; int nimp = 0, ntie = 0;
  for (int i = 0; i < P;) {
    if (ch[i] == 0) { i++; continue; }
    int l = i; while (i < P && ch[i] != 0) i++; int r = i - 1; nchg += r - l + 1;
    long cnew = 0, crec = 0;
    for (int t = l; t <= r; t++) { cnew += chosen[t].len; crec += recopt[t].len; }
    for (int t = l - 1; t <= r; t++) { if (t < 0 || t + 1 >= P) continue;
      const Opt& e1 = (t >= l) ? chosen[t] : recopt[t]; const Opt& s1 = (t + 1 <= r) ? chosen[t + 1] : recopt[t + 1];
      cnew -= ovc(e1.E, s1.S); crec -= ovc(recopt[t].E, recopt[t + 1].S); }
    long d = cnew - crec; sumd += d;
    if (d < 0) { nimp++; printf("RUN %d..%d delta %ld\n", l, r, d); } else if (d == 0) ntie++;
  }
  printf("changed pieces %d; improving runs %d, tie runs %d, sum of run deltas %ld\n", nchg, nimp, ntie, sumd);
  if (outp) {
    FILE* fo = fopen(outp, "w"); bool wcyc = getenv("WRITE_CYC") && atoi(getenv("WRITE_CYC")); FILE* fcy = wcyc ? fopen((string(outp) + ".cyc").c_str(), "w") : nullptr;
    for (int i = 0; i < P; i++) {
      const Opt& x = chosen[i];
      char S[16], E[16]; uint64_t s = x.S, e = x.E;
      for (int t = N - 1; t >= 0; t--) { int d = s % N; S[t] = d < 10 ? '0' + d : 'A' + d - 10; s /= N; d = e % N; E[t] = d < 10 ? '0' + d : 'A' + d - 10; e /= N; }
      S[N] = E[N] = 0;
      bool rec = ch[i] == 0 || x.a < 0;
      fprintf(fo, "%d %d %d %d %d %s %s\n", i, ch[i], rec ? -1 : x.a, x.g, x.len, rec ? ps[i].S.c_str() : S, rec ? ps[i].E.c_str() : E);
      if (!rec && fcy) { options(i, o, &cw); fprintf(fcy, "%d %zu %s\n", i, cw.size(), cw.c_str()); }
    }
    fclose(fo); if (fcy) fclose(fcy);
  }
  return 0;
}
