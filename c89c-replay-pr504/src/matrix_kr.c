/* Exact weighted K_r count rooted at vertex 0 of a step graphon given by a class matrix.
   Input (stdin): n r F, then n*n integers c[x][y] in {-1, 0, 1..F}: -1 = weight 0 (pair absent),
   0 = weight 1 (full), t = fractional class t. The matrix must be symmetric. The diagonal is allowed
   to be -1, 0 or a class (it is the density inside a block; ordered tuples may repeat a vertex).
   Output: for every vector (k_1..k_F) of fractional-pair counts, the number of ordered tuples
   (x_1..x_{r-1}), x_0 = 0, whose C(r,2) pairs are all present with exactly k_t pairs of class t.
   Exactness: plain uint64 counting, no floating point. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#define MAXV 2048
#define WDS (MAXV/64)
#define MAXF 3
#define MAXR 7
#define KMAX 22
typedef uint64_t bs[WDS];
static int n, r, wds, F;
static signed char *cl;                 /* n*n classes */
static bs *SUPV, *CLSV[MAXF+1];         /* rows as bitsets */
static int sup_list[MAXV], nsup;
static volatile int next_i = 0;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static uint64_t total[KMAX][KMAX][KMAX];
typedef struct { uint64_t cnt[KMAX][KMAX][KMAX]; int x[MAXR]; } ctx_t;

static void last_level(ctx_t *c, const uint64_t *C, int d, int k1, int k2, int k3) {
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
    uint64_t s = 0; int av[4] = {0, a1, a2, a3};
    for (int q = 0; q < wds; q++) {
      uint64_t mk = C[q];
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
      for (int i = 0; i < d; i++) { int t = cl[(size_t)u*n + c->x[i]]; if (t > 0) kk[t]++; }
      for (int z = 0; z < wds; z++) NC[z] = C[z] & SUPV[u][z];
      c->x[d] = u;
      rec(c, NC, d + 1, kk[1], kk[2], kk[3]);
    } }
}

static void *worker(void *arg) {
  ctx_t *c = calloc(1, sizeof(ctx_t));
  c->x[0] = 0;
  for (;;) {
    pthread_mutex_lock(&mu); int i = next_i++; pthread_mutex_unlock(&mu);
    if (i >= nsup) break;
    int u = sup_list[i];
    int kk[4] = {0,0,0,0}; int t0 = cl[u]; if (t0 > 0) kk[t0]++;   /* pair (0,u) */
    uint64_t NC[WDS]; for (int z = 0; z < wds; z++) NC[z] = SUPV[0][z] & SUPV[u][z];
    c->x[1] = u;
    if (r == 2) { c->cnt[kk[1]][kk[2]][kk[3]]++; continue; }
    rec(c, NC, 2, kk[1], kk[2], kk[3]);
  }
  pthread_mutex_lock(&mu);
  for (int a = 0; a < KMAX; a++) for (int b2 = 0; b2 < KMAX; b2++) for (int e = 0; e < KMAX; e++) total[a][b2][e] += c->cnt[a][b2][e];
  pthread_mutex_unlock(&mu);
  free(c); return NULL;
}

int main(int argc, char **argv) {
  int nth = argc > 1 ? atoi(argv[1]) : 4;
  if (scanf("%d %d %d", &n, &r, &F) != 3 || n < 1 || n > MAXV || r > MAXR || r < 2 || F < 0 || F > MAXF) { fprintf(stderr, "bad header\n"); return 1; }
  wds = (n + 63) / 64;
  cl = malloc((size_t)n*n);
  for (size_t i = 0; i < (size_t)n*n; i++) { int v; if (scanf("%d", &v) != 1 || v < -1 || v > F) { fprintf(stderr, "bad entry\n"); return 1; } cl[i] = (signed char)v; }
  for (int x = 0; x < n; x++) for (int y = 0; y < n; y++) if (cl[(size_t)x*n+y] != cl[(size_t)y*n+x]) { fprintf(stderr, "not symmetric\n"); return 1; }
  SUPV = calloc(n, sizeof(bs)); for (int t = 1; t <= F; t++) CLSV[t] = calloc(n, sizeof(bs));
  for (int x = 0; x < n; x++) for (int y = 0; y < n; y++) { int t = cl[(size_t)x*n+y];
    if (t >= 0) SUPV[x][y>>6] |= 1ULL << (y&63);
    if (t > 0) CLSV[t][x][y>>6] |= 1ULL << (y&63); }
  nsup = 0; for (int y = 0; y < n; y++) if (cl[y] >= 0) sup_list[nsup++] = y;   /* row 0 */
  pthread_t th[64]; if (nth > 64) nth = 64; if (nth < 1) nth = 1;
  for (int i = 0; i < nth; i++) pthread_create(&th[i], NULL, worker, NULL);
  for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
  printf("# n=%d r=%d F=%d root_support=%d\n", n, r, F, nsup);
  for (int a = 0; a < KMAX; a++) for (int b2 = 0; b2 < KMAX; b2++) for (int e = 0; e < KMAX; e++)
    if (total[a][b2][e]) printf("%d %d %d %llu\n", a, b2, e, (unsigned long long)total[a][b2][e]);
  return 0;
}
