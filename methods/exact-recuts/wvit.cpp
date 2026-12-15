// wvit N PCS DCYC WORD [WGMIN=2] [RMAX=1000000] [OUT.arr]   (ring12) - EXACT Viterbi over the record ORDER with cut
// options for SMALL AND WALK trails (ring13's trdp lever at n = 12).  place1012's freecut vit re-cut only the small
// trails between fixed walk pieces; here every walk piece that is an exact period of its trail word C = WORD[pos, pos+R)
// with R <= RMAX gets every cut whose left-out step has weight >= WGMIN, small trails (DCYC) every cut.  Other pieces
// (giant trails, the 8 pieces with an extra window) keep their record cut.  Minimises the word length
// sum len - sum ov (true overlaps <= N-1, consecutive pieces) over all option choices for the fixed order.
// Writes OUT.arr (build_arr format: piece q a g len S E; q = -1 unused, a = start in the cyclic word, -1 = record piece).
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
int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
  N = atoi(argv[1]); int WG = argc > 5 ? atoi(argv[5]) : 2; long RMAX = argc > 6 ? atol(argv[6]) : 1000000; const char* outp = argc > 7 ? argv[7] : nullptr;
  PW[0] = 1; for (int i = 1; i <= N; i++) PW[i] = PW[i - 1] * N;
  struct Pc { int idx, tr; char kind; long R, len; int g; long pos; string S, E; };
  vector<Pc> ps;
  { FILE* f = fopen(argv[2], "r"); char kind[8], S[64], E[64]; int idx, tr, g; long R, len, st, pos;
    while (fscanf(f, "%d %d %7s %ld %ld %d %ld %63s %63s %ld", &idx, &tr, kind, &R, &len, &g, &st, S, E, &pos) == 10) ps.push_back({idx, tr, kind[0], R, len, g, pos, S, E});
    fclose(f); }
  unordered_map<int, int> flipw;   // w271moves: trails allowed to be flipped alone (single-trail walks)
  if (getenv("FLIPW_FILE")) { FILE* f = fopen(getenv("FLIPW_FILE"), "r"); int t; while (fscanf(f, "%d", &t) == 1) flipw[t] = 1; fclose(f); fprintf(stderr, "FLIPW trails %zu\n", flipw.size()); }
  unordered_map<int, string> dc;
  { FILE* f = fopen(argv[3], "r"); int idx; long R; static char buf[1 << 16];
    while (fscanf(f, "%d %ld %65535s", &idx, &R, buf) == 3) dc[idx] = string(buf); fclose(f); }
  int fd = open(argv[4], O_RDONLY); struct stat sb; fstat(fd, &sb);
  const char* W = (const char*)mmap(nullptr, sb.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
  int P = ps.size();
  auto options = [&](int i, vector<Opt>& o, string* cw) {
    o.clear(); const Pc& p = ps[i]; string C; bool isD = false;
    auto it = dc.find(i);
    if (it != dc.end()) { C = it->second; isD = true; }
    else if (p.kind == 'W' && p.R <= RMAX && p.len >= p.R && p.len - p.R <= N) {
      bool per = true; for (long j = 0; j + p.R < p.len && per; j++) per = W[p.pos + j + p.R] == W[p.pos + j];
      if (per) C.assign(W + p.pos, p.R);
    }
    if (C.empty()) { o.push_back({code(p.S.c_str()), code(p.E.c_str()), (int)p.len, -1, p.g}); if (cw) cw->clear(); return; }
    long R = C.size(); string CC = C + C.substr(0, N);
    vector<int> pp; int cnt[16] = {0}; int dist = 0;
    for (int t = 0; t < N; t++) { if (cnt[lv(CC[t])]++ == 0) dist++; }
    for (long a = 0; a < R; a++) {
      if (dist == N) pp.push_back(a);
      if (--cnt[lv(CC[a])] == 0) dist--; if (cnt[lv(CC[a + N])]++ == 0) dist++;
    }
    if (pp.empty() || pp[0] != 0 || CC.compare(0, N, p.S) != 0) { fprintf(stderr, "piece %d: record cut not at 0\n", i); exit(2); }
    int m = pp.size();
    for (int q = 0; q < m; q++) {
      long a = pp[q], b = pp[(q + m - 1) % m]; int g = (int)(((a - b) % R + R) % R); if (g == 0) g = R;
      if (q != 0 && !isD && g < WG) continue;
      o.push_back({code(CC.c_str() + a), code(CC.c_str() + b), (int)(R + N - g), (int)a, g});
    }
    if ((isD && getenv("FLIPD") && atoi(getenv("FLIPD"))) || (!isD && flipw.count(p.tr))) {   // A<->B flipped trail word: same permutation set, other cuts
      string Fw = C; for (auto& ch : Fw) ch = ch == 'A' ? 'B' : (ch == 'B' ? 'A' : ch);
      string FF = Fw + Fw.substr(0, N); vector<long> fp;
      for (long a = 0; a < R; a++) { bool ok = true; int seen = 0; for (int t = 0; t < N; t++) { int b = 1 << lv(FF[a + t]); if (seen & b) { ok = false; break; } seen |= b; } if (ok) fp.push_back(a); }
      int fm = fp.size();
      for (int q = 0; q < fm; q++) {
        long a = fp[q], b = fp[(q + fm - 1) % fm]; int g = (int)(((a - b) % R + R) % R); if (g == 0) g = R;
        if (!isD && g < WG) continue;
        o.push_back({code(FF.c_str() + a), code(FF.c_str() + b), (int)(R + N - g), (int)(a + R), g});   // a + R marks "flipped word"
      }
    }
    if (o[0].E != code(p.E.c_str()) || o[0].len != p.len) {   // record piece is not a plain cut (duplicate skip): keep it as option 0
      static int nmis = 0; if (nmis++ < 20) fprintf(stderr, "piece %d: record piece is not a plain cut; record kept as option 0\n", i);
      o.insert(o.begin(), Opt{code(p.S.c_str()), code(p.E.c_str()), (int)p.len, -1, p.g});
    }
    if (cw) *cw = C;
  };
  // forward DP with backpointers
  vector<vector<Opt>> OP(P); vector<vector<int64_t>> F(P); vector<vector<int>> BP(P);
  long totopt = 0, recL = 0;
  for (int i = 0; i < P; i++) {
    options(i, OP[i], nullptr); totopt += OP[i].size();
    F[i].assign(OP[i].size(), 0); BP[i].assign(OP[i].size(), -1);
    if (i == 0) { for (size_t b = 0; b < OP[i].size(); b++) F[i][b] = OP[i][b].len; recL = OP[0][0].len; continue; }
    // maps from the previous piece: suffix_k(E) -> (min F, argmin)
    vector<unordered_map<uint64_t, pair<int64_t, int>>> M(N);
    int64_t m0 = INT64_MAX; int a0 = -1;
    const vector<Opt>& pv = OP[i - 1];
    for (size_t a = 0; a < pv.size(); a++) {
      int64_t f = F[i - 1][a]; if (f < m0) { m0 = f; a0 = a; }
      for (int k = 1; k < N; k++) {
        uint64_t key = pv[a].E % PW[k]; auto& mp = M[k];
        auto it = mp.find(key); if (it == mp.end()) mp.emplace(key, make_pair(f, (int)a)); else if (f < it->second.first) it->second = make_pair(f, (int)a);
      }
    }
    for (size_t b = 0; b < OP[i].size(); b++) {
      int64_t best = m0; int arg = a0;   // overlap 0
      for (int k = 1; k < N; k++) {
        auto it = M[k].find(OP[i][b].S / PW[N - k]);
        if (it != M[k].end() && it->second.first - k < best) { best = it->second.first - k; arg = it->second.second; }
      }
      F[i][b] = best + OP[i][b].len; BP[i][b] = arg;
    }
    // record length bookkeeping (option 0 chain)
    { uint64_t e = OP[i - 1][0].E, s = OP[i][0].S; int ov = 0; for (int k = N - 1; k > 0; k--) if (e % PW[k] == s / PW[N - k]) { ov = k; break; } recL += OP[i][0].len - ov; }
    if (i % 200 == 0) fprintf(stderr, "piece %d/%d options so far %ld\n", i, P, totopt);
    if (i >= 2) { vector<Opt>().swap(OP[i - 2]); }   // options of i-2 no longer needed except for output (recomputed)
  }
  int64_t best = INT64_MAX; int bb = -1;
  for (size_t b = 0; b < F[P - 1].size(); b++) if (F[P - 1][b] < best) { best = F[P - 1][b]; bb = b; }
  printf("pieces %d, options %ld, record order length (option 0 chain) %ld, Viterbi optimum %ld, change %ld\n", P, totopt, recL, (long)best, (long)(best - recL));
  vector<int> ch(P); ch[P - 1] = bb; for (int i = P - 1; i > 0; i--) ch[i - 1] = BP[i][ch[i]];
  int nchg = 0, nchgW = 0; for (int i = 0; i < P; i++) if (ch[i] != 0) { nchg++; if (ps[i].kind == 'W') nchgW++; }
  printf("pieces with a non-record option in the optimum: %d (walk %d)\n", nchg, nchgW);
  if (outp && best < recL) {
    FILE* fo = fopen(outp, "w"); FILE* fcy = fopen((string(outp) + ".cyc").c_str(), "w");
    vector<Opt> o; string cw;
    for (int i = 0; i < P; i++) {
      options(i, o, &cw); const Opt& x = o[ch[i]];
      char S[16], E[16]; uint64_t s = x.S, e = x.E;
      for (int t = N - 1; t >= 0; t--) { int d = s % N; S[t] = d < 10 ? '0' + d : 'A' + d - 10; s /= N; d = e % N; E[t] = d < 10 ? '0' + d : 'A' + d - 10; e /= N; }
      S[N] = E[N] = 0;
      bool rec = ch[i] == 0 || x.a < 0;
      long R = cw.size(); bool fl = !rec && x.a >= R; long aa = fl ? x.a - R : x.a;
      if (fl) for (auto& c2 : cw) c2 = c2 == 'A' ? 'B' : (c2 == 'B' ? 'A' : c2);
      fprintf(fo, "%d %d %ld %d %d %s %s\n", i, ch[i], rec ? -1L : aa, x.g, x.len, rec ? ps[i].S.c_str() : S, rec ? ps[i].E.c_str() : E);
      if (!rec) fprintf(fcy, "%d %zu %s%s\n", i, cw.size(), cw.c_str(), fl ? " F" : "");
    }
    fclose(fo); fclose(fcy);
  }
  return 0;
}
