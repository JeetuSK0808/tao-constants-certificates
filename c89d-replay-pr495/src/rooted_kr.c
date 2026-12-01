/* ROOTED variant (k7search): x_0 = 0 and x_1 = Z fixed (Z from argv[2]); the pair (x_0, x_1) is NOT weighted.
   Gives d t(K_r) / d q(Z) up to the factor C(r,2) 2^{-n(r-2)}. Based on cayley_kr.c.
   Exact weighted K_r homomorphism count of a Cayley step graphon on F_2^n.
   Input (stdin): n r D, then 2^n integers w[z] in [0,D] (weight of offset z, z=0 is the diagonal).
   Output: for every vector (k_1..k_F) of fractional-edge counts, the number of ordered tuples
   (x_1..x_{r-1}) with x_0 = 0 whose C(r,2) pairs all have w>0 and exactly k_t pairs of fractional class t.
   Pairs of weight D count as full.  Exactness: plain uint64 counting, no floating point. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#define MAXN 10
#define M (1<<MAXN)
#define WDS (M/64)
#define MAXF 3
#define MAXR 7
typedef uint64_t bs[WDS];
static int n, r, m, wds, D, F;
static int w[M], cl[M];            /* cl: -1 absent, 0 full, 1..F fractional class */
static int fval[MAXF+1];
static bs SUP, CLS[MAXF+1];         /* offsets by class */
static int sup_list[M], nsup;
static volatile int next_i = 0;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
#define KMAX 22
static uint64_t total[KMAX][KMAX][KMAX];

static inline void translate(uint64_t *out, const uint64_t *S, int v) {
  /* out[u] = S[u ^ v] */
  memset(out, 0, sizeof(uint64_t)*wds);
  for (int u = 0; u < m; u++) if ((S[(u^v)>>6] >> ((u^v)&63)) & 1) out[u>>6] |= 1ULL << (u&63);
}
static bs *SUPV, *CLSV[MAXF+1];     /* per-vertex translated bitsets */

typedef struct { uint64_t cnt[KMAX][KMAX][KMAX]; int x[MAXR]; } ctx_t;

static void last_level(ctx_t *c, const uint64_t *C, int d, int k1, int k2, int k3) {
  /* choose x_d (the last vertex) among C; edges to x_0..x_{d-1} */
  uint64_t b[MAXF+1][3][WDS];
  memset(b, 0, sizeof b);
  for (int t = 1; t <= F; t++)
    for (int i = 0; i < d; i++) {
      const uint64_t *X = CLSV[t][c->x[i]];
      for (int q = 0; q < wds; q++) {
        uint64_t carry = X[q] & C[q];
        for (int j = 0; j < 3; j++) { uint64_t tt = b[t][j][q] & carry; b[t][j][q] ^= carry; carry = tt; }
      }
    }
  int A1 = F >= 1 ? d : 0, A2 = F >= 2 ? d : 0, A3 = F >= 3 ? d : 0;
  for (int a1 = 0; a1 <= A1; a1++) for (int a2 = 0; a2 <= A2 && a1 + a2 <= d; a2++)
  for (int a3 = 0; a3 <= A3 && a1 + a2 + a3 <= d; a3++) {
    uint64_t s = 0;
    for (int q = 0; q < wds; q++) {
      uint64_t mk = C[q];
      int av[4] = {0, a1, a2, a3};
      for (int t = 1; t <= F; t++) for (int j = 0; j < 3; j++) mk &= ((av[t] >> j) & 1) ? b[t][j][q] : ~b[t][j][q];
      s += __builtin_popcountll(mk);
    }
    if (s) c->cnt[k1 + a1][k2 + a2][k3 + a3] += s;
  }
}

static void rec(ctx_t *c, const uint64_t *C, int d, int k1, int k2, int k3) {
  if (d == r - 1) { last_level(c, C, d, k1, k2, k3); return; }
  uint64_t NC[WDS];
  for (int q = 0; q < wds; q++) { uint64_t word = C[q];
    while (word) { int u = q*64 + __builtin_ctzll(word); word &= word - 1;
      int kk[4] = {0, k1, k2, k3};
      for (int i = 0; i < d; i++) { int t = cl[u ^ c->x[i]]; if (t > 0) kk[t]++; }
      for (int z = 0; z < wds; z++) NC[z] = C[z] & SUPV[u][z];
      c->x[d] = u;
      rec(c, NC, d + 1, kk[1], kk[2], kk[3]);
    } }
}

static int ZR; static uint64_t CZ[WDS]; static int clist[M], nc;
static void *worker(void *arg) {
  ctx_t *c = calloc(1, sizeof(ctx_t));
  c->x[0] = 0; c->x[1] = ZR;
  for (;;) {
    pthread_mutex_lock(&mu); int i = next_i++; pthread_mutex_unlock(&mu);
    if (i >= nc) break;
    int u = clist[i];
    int kk[4] = {0,0,0,0}; if (cl[u] > 0) kk[cl[u]]++; if (cl[u ^ ZR] > 0) kk[cl[u ^ ZR]]++;
    uint64_t NC[WDS]; for (int z = 0; z < wds; z++) NC[z] = CZ[z] & SUPV[u][z];
    c->x[2] = u;
    if (r == 3) { c->cnt[kk[1]][kk[2]][kk[3]]++; continue; }
    rec(c, NC, 3, kk[1], kk[2], kk[3]);
  }
  pthread_mutex_lock(&mu);
  for (int a = 0; a < KMAX; a++) for (int b2 = 0; b2 < KMAX; b2++) for (int e = 0; e < KMAX; e++) total[a][b2][e] += c->cnt[a][b2][e];
  pthread_mutex_unlock(&mu);
  free(c); return NULL;
}

int main(int argc, char **argv) {
  int nth = argc > 1 ? atoi(argv[1]) : 4; ZR = argc > 2 ? atoi(argv[2]) : 1;
  if (scanf("%d %d %d", &n, &r, &D) != 3 || n > MAXN || r > MAXR || r < 2) { fprintf(stderr, "bad header\n"); return 1; }
  m = 1 << n; wds = (m + 63) / 64;
  for (int z = 0; z < m; z++) { if (scanf("%d", &w[z]) != 1 || w[z] < 0 || w[z] > D) { fprintf(stderr, "bad w\n"); return 1; } }
  F = 0;
  for (int z = 0; z < m; z++) {
    if (w[z] == 0) { cl[z] = -1; continue; }
    if (w[z] == D) { cl[z] = 0; continue; }
    int t = 0; for (int s = 1; s <= F; s++) if (fval[s] == w[z]) t = s;
    if (!t) { if (F == MAXF) { fprintf(stderr, "too many classes\n"); return 1; } fval[++F] = w[z]; t = F; }
    cl[z] = t;
  }
  memset(SUP, 0, sizeof SUP); memset(CLS, 0, sizeof CLS);
  nsup = 0;
  for (int z = 0; z < m; z++) if (cl[z] >= 0) { SUP[z>>6] |= 1ULL << (z&63); if (cl[z] > 0) CLS[cl[z]][z>>6] |= 1ULL << (z&63); sup_list[nsup++] = z; }
  SUPV = calloc(m, sizeof(bs)); for (int t = 1; t <= F; t++) CLSV[t] = calloc(m, sizeof(bs));
  for (int v = 0; v < m; v++) { translate(SUPV[v], SUP, v); for (int t = 1; t <= F; t++) translate(CLSV[t][v], CLS[t], v); }
  nc = 0; for (int z = 0; z < wds; z++) CZ[z] = SUP[z] & SUPV[ZR][z];
  for (int u = 0; u < m; u++) if ((CZ[u>>6] >> (u&63)) & 1) clist[nc++] = u;
  pthread_t th[64]; if (nth > 64) nth = 64;
  for (int i = 0; i < nth; i++) pthread_create(&th[i], NULL, worker, NULL);
  for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
  printf("# ROOTED Z=%d n=%d r=%d D=%d support=%d fractional_classes=%d", ZR, n, r, D, nsup, F);
  for (int t = 1; t <= F; t++) printf(" w%d=%d", t, fval[t]);
  printf("\n");
  for (int a = 0; a < KMAX; a++) for (int b2 = 0; b2 < KMAX; b2++) for (int e = 0; e < KMAX; e++)
    if (total[a][b2][e]) printf("%d %d %d %llu\n", a, b2, e, (unsigned long long)total[a][b2][e]);
  return 0;
}
