// giantw N PCS WORD G0,G1 [WMAX]   (n11w2)
// Exact single-giant RELOCATION + RE-CUT move over every cut of a giant closed trail (weights 1, 2, 3): remove giant t
// from the segment order (its neighbours A, B get joined directly), insert it into any gap (X, Y) of the remaining
// order (or at either word end) opened at any cut o:
//   delta L = [w(E_X,S_o) + w(E_o,S_Y) - w(E_X,S_Y)] - [w(E_A,S_t) + w(E_t,S_B) - w(E_A,S_B)] + (g_rec - g_o)
// (w = N - maximal overlap; at a word end the missing junction is 0 and its w(E_X,S_Y) term is 0).
// Candidates: all o with w(E_X,S_o) <= WMAX (S_o = E_X[w:] + any order of the w missing letters) or
// w(E_o,S_Y) <= WMAX (E_o = any order of the w missing letters + S_Y[:N-w]); options with both > WMAX satisfy
// w_in + w_out - g_o >= 2(WMAX+1) - 3, which is checked to be no gain against every gap (exactness condition printed).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
using namespace std;
static int N;
static inline int lv(char c) { return c >= 'A' ? c - 'A' + 10 : c - '0'; }
static long FACT[16];
static long prank(const uint8_t* p) { long r = 0; int used = 0; for (int i = 0; i < N; i++) { int c = p[i]; int less = __builtin_popcount(((1 << c) - 1) & ~used); r += less * FACT[N - 1 - i]; used |= 1 << c; } return r; }
static int ovs(const string& E, const string& S) { for (int k = N - 1; k > 0; k--) if (E.compare(N - k, k, S, 0, k) == 0) return k; return 0; }
static int ovb(const uint8_t* E, const uint8_t* S) { for (int k = N - 1; k > 0; k--) if (memcmp(E + N - k, S, k) == 0) return k; return 0; }
int main(int argc, char** argv) {
  N = atoi(argv[1]); int WMAX = argc > 5 ? atoi(argv[5]) : 7;
  FACT[0] = 1; for (int i = 1; i < 16; i++) FACT[i] = FACT[i - 1] * i;
  vector<string> pS, pE; vector<int> pg; vector<long> ppos, pR, plen;
  { FILE* f = fopen(argv[2], "r"); char kind[8], S[64], E[64]; int idx, tr, g; long R, len, st, pos;
    while (fscanf(f, "%d %d %7s %ld %ld %d %ld %63s %63s %ld", &idx, &tr, kind, &R, &len, &g, &st, S, E, &pos) == 10) {
      pS.push_back(S); pE.push_back(E); pg.push_back(g); ppos.push_back(pos); pR.push_back(R); plen.push_back(len); } fclose(f); }
  int P = pS.size();
  string word; { FILE* f = fopen(argv[3], "rb"); fseek(f, 0, SEEK_END); long L = ftell(f); fseek(f, 0, SEEK_SET); word.resize(L); fread(&word[0], 1, L, f); fclose(f); }
  vector<int> giants; { char* s = argv[4]; char* tok = strtok(s, ","); while (tok) { giants.push_back(atoi(tok)); tok = strtok(NULL, ","); } }
  long NP = FACT[N];
  for (int t : giants) {
    long pos = ppos[t], R = pR[t]; int grec = pg[t];
    vector<uint8_t> c(R + N); for (long q = 0; q < R + N; q++) c[q] = lv(word[pos + (q % R)]);
    vector<uint32_t> pp; { int cnt[16] = {0}; int dup = 0;
      for (long a = 0; a < R + N - 1; a++) { int ch = c[a]; if (cnt[ch]++ == 1) dup++; if (a >= N) { int d = c[a - N]; if (--cnt[d] == 1) dup--; }
        if (a >= N - 1) { long st = a - N + 1; if (st < R && dup == 0 && st <= R - grec) pp.push_back((uint32_t)st); } } }
    // perm rank -> index q in pp (+1), 0 = not a cut position of this giant
    vector<uint32_t> where(NP, 0);
    for (size_t q = 0; q < pp.size(); q++) where[prank(&c[pp[q]])] = (uint32_t)(q + 1);
    // remaining order without t
    vector<int> ord; for (int x = 0; x < P; x++) if (x != t) ord.push_back(x);
    // removal effect
    double rem;
    { int A = t > 0 ? t - 1 : -1, B = t + 1 < P ? t + 1 : -1;
      int wAt = A >= 0 ? N - ovs(pE[A], pS[t]) : 0, wtB = B >= 0 ? N - ovs(pE[t], pS[B]) : 0, wAB = (A >= 0 && B >= 0) ? N - ovs(pE[A], pS[B]) : 0;
      rem = wAt + wtB - wAB; }
    // gaps: (X, Y) consecutive in ord, plus (start, ord[0]) and (ord.back(), end)
    double best = 1e18; long bq = -1; int bX = -2, bY = -2; long nconsidered = 0; int minwxy = 99;
    for (size_t gi = 0; gi <= ord.size(); gi++) {
      int X = gi == 0 ? -1 : ord[gi - 1], Y = gi == ord.size() ? -1 : ord[gi];
      uint8_t EX[16], SY[16]; if (X >= 0) for (int u = 0; u < N; u++) EX[u] = lv(pE[X][u]); if (Y >= 0) for (int u = 0; u < N; u++) SY[u] = lv(pS[Y][u]);
      int wXY = (X >= 0 && Y >= 0) ? N - ovb(EX, SY) : 0; minwxy = min(minwxy, wXY);
      auto consider = [&](size_t q) {
        long a = pp[q], b = pp[(q + pp.size() - 1) % pp.size()]; long g = ((a - b) % R + R) % R; if (g == 0) g = R;
        int win = X >= 0 ? N - ovb(EX, &c[a]) : 0, wout = Y >= 0 ? N - ovb(&c[b], SY) : 0;
        double d = (win + wout - wXY) - rem + (grec - g); nconsidered++;
        if (d < best) { best = d; bq = q; bX = X; bY = Y; } };
      for (int w = 1; w <= WMAX; w++) {
        // S_o = EX[w:] + perm of the w missing letters (in-side); E_o = perm of missing + SY[:N-w] (out-side)
        for (int side = 0; side < 2; side++) {
          if (side == 0 && X < 0) continue; if (side == 1 && Y < 0) continue;
          uint8_t base[16]; int miss[16], nm = 0; int used = 0;
          if (side == 0) { for (int u = 0; u < N - w; u++) { base[u] = EX[w + u]; used |= 1 << base[u]; } }
          else { for (int u = 0; u < N - w; u++) { base[w + u] = SY[u]; used |= 1 << SY[u]; } }
          for (int l = 0; l < N; l++) if (!(used & (1 << l))) miss[nm++] = l;
          sort(miss, miss + nm);
          do {
            uint8_t cand[16];
            if (side == 0) { memcpy(cand, base, N - w); for (int u = 0; u < w; u++) cand[N - w + u] = miss[u]; }
            else { for (int u = 0; u < w; u++) cand[u] = miss[u]; memcpy(cand + w, base + w, N - w); }
            uint32_t qq = where[prank(cand)]; if (!qq) continue;
            size_t q = qq - 1;
            if (side == 1) q = (q + 1) % pp.size();   // cand is E_o = window at pp[q-1]... E is the window before S
            consider(q);
          } while (next_permutation(miss, miss + nm));
        }
      }
    }
    // exactness: an option with w_in, w_out > WMAX has delta >= 2(WMAX+1) - 3 - max wXY - rem
    long a = pp[bq], b = pp[(bq + pp.size() - 1) % pp.size()];
    string Ss, Es; for (int u = 0; u < N; u++) { Ss += (char)(c[a + u] < 10 ? '0' + c[a + u] : 'A' + c[a + u] - 10); Es += (char)(c[b + u] < 10 ? '0' + c[b + u] : 'A' + c[b + u] - 10); }
    printf("GIANT %d: cuts %zu, removal effect %.0f, candidates %ld, BEST delta L %+.0f at gap (%d, %d) cut %ld (g %ld) S %s E %s; options outside the window have delta >= %d - 8 - rem = %+.0f\n",
           t, pp.size(), rem, nconsidered, best, bX, bY, a, ((a - b) % R + R) % R, Ss.c_str(), Es.c_str(), 2 * (WMAX + 1) - 3, 2.0 * (WMAX + 1) - 3 - 8 - rem);
    fflush(stdout);
  }
  return 0;
}
