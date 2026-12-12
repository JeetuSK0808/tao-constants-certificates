/* check2.c: exact check of the finite flag-algebra inequality
 *
 *   sum_j N_j(H) * w_j - sum_b S_b(H) * w_b >= T      for every host graph H on n vertices,
 *
 * with the data written by prep2.py (see there). Exact 128-bit integers; prep2.py asserts the headroom.
 * N_j(H) counts the s_j-sets of H that are independent (kind 0), cliques (kind 1) or either (kind 2).
 *
 * S_b(H): the block reads H (colour 0) or its complement (colour 1).
 *   mode 1: sum over t-sets R and all t! orders of R whose labelled root graph equals the block's type code,
 *           over ordered pairs of disjoint m-sets A, B outside R, of Q[idx(R,A)][idx(R,B)];
 *   mode 0: R in increasing order, root graph isomorphic to the type (typetab), no root orders.
 *   idx(R,A) is the block's index of the flag on (R in that order, then A increasing), or -1 (term 0).
 * Mode-1 blocks with the same (t, m, colour) are looked up by type code, so every ordered root tuple is
 * processed once and sent to the one block whose type it equals (prep2.py asserts types are distinct).
 *
 * Usage: check2 prep aug reps_{n-1}.txt [part nparts]   every (n-1)-vertex rep plus vertex n-1, all 2^(n-1) nbhds
 *        check2 prep all codes.txt                        explicit n-vertex codes, summary only
 *        check2 prep list codes.txt                       explicit n-vertex codes, one value each
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef __int128 i128;
static i128 parse128(const char *s) {
    int neg = 0; i128 v = 0;
    if (*s == '-') { neg = 1; s++; }
    for (; *s >= '0' && *s <= '9'; s++) v = v * 10 + (*s - '0');
    return neg ? -v : v;
}
static void print128(i128 v) {
    char buf[64]; int p = 63; buf[p] = 0; int neg = v < 0;
    unsigned __int128 u = neg ? -(unsigned __int128)v : (unsigned __int128)v;
    if (u == 0) buf[--p] = '0';
    while (u) { buf[--p] = '0' + (int)(u % 10); u /= 10; }
    if (neg) buf[--p] = '-';
    fputs(buf + p, stdout);
}
static int pp(int i, int j) { if (i > j) { int t = i; i = j; j = t; } return j * (j - 1) / 2 + i; }

typedef struct { int t, m, d, s, mode, colour, type; i128 w; unsigned char *typetab; int *table; i128 *Q; } Block;
static int n, B, NT, okind[8], osize[8];
static i128 ow[8], T, DEN;
static Block *blk;
static char tok[256]; static FILE *pf;
static const char *next_tok(void) { if (fscanf(pf, "%255s", tok) != 1) { fprintf(stderr, "short prep file\n"); exit(1); } return tok; }

static int nsub[10], subs[10][512];
static int nperm[10], perm[10][5040][9];          /* all orders of t elements, t <= 7 */
static int *typemap[10][10][2];                   /* mode-1 block index by (t, m, colour, type code) */

static void make_perms(int t) {
    int a[9]; for (int i = 0; i < t; i++) a[i] = i;
    int c = 0;
    for (;;) {
        memcpy(perm[t][c++], a, sizeof a);
        int x = t - 2; while (x >= 0 && a[x] > a[x + 1]) x--;
        if (x < 0) break;
        int y = t - 1; while (a[y] < a[x]) y--;
        int tmp = a[x]; a[x] = a[y]; a[y] = tmp;
        for (int p = x + 1, q = t - 1; p < q; p++, q--) { tmp = a[p]; a[p] = a[q]; a[q] = tmp; }
    }
    nperm[t] = c;
}

static i128 pairsum(const Block *b, const int *ord, int R, int adj[9][9], i128 S) {
    int t = b->t, m = b->m, Et = t * (t - 1) / 2;
    int amask[128], aidx[128], na = 0;
    for (int ai = 0; ai < nsub[m]; ai++) {
        int A = subs[m][ai];
        if (A & R) continue;
        int v[9]; for (int i = 0; i < t; i++) v[i] = ord[i];
        int q = t; for (int i = 0; i < n; i++) if (A >> i & 1) v[q++] = i;
        int x;
        if (b->mode == 1) {
            x = 0;
            for (int j = t; j < t + m; j++) for (int i = 0; i < j; i++) if (adj[v[i]][v[j]]) x |= 1 << (pp(i, j) - Et);
        } else {
            x = 0;
            for (int j = 1; j < t + m; j++) for (int i = 0; i < j; i++) if (adj[v[i]][v[j]]) x |= 1 << pp(i, j);
        }
        amask[na] = A; aidx[na] = b->table[x]; na++;
    }
    for (int p = 0; p < na; p++) {
        if (aidx[p] < 0) continue;
        const i128 *row = b->Q + (size_t)aidx[p] * b->d;
        for (int q = 0; q < na; q++) if (aidx[q] >= 0 && !(amask[p] & amask[q])) S += row[aidx[q]];
    }
    return S;
}

static i128 Sb[4096];
static i128 evaluate(int adj0[9][9]) {
    int adjc[2][9][9];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { adjc[0][i][j] = adj0[i][j]; adjc[1][i][j] = (i != j) && !adj0[i][j]; }
    i128 val = 0;
    for (int o = 0; o < NT; o++) {
        long N = 0; int s = osize[o];
        for (int c = 0; c < nsub[s]; c++) {
            int S = subs[s][c], v[9], q = 0;
            for (int i = 0; i < n; i++) if (S >> i & 1) v[q++] = i;
            int e = 0, tot = 0;
            for (int b = 1; b < q; b++) for (int a = 0; a < b; a++) { tot++; e += adj0[v[a]][v[b]]; }
            if ((okind[o] != 1 && e == 0) || (okind[o] != 0 && e == tot)) N++;
        }
        val += (i128)N * ow[o];
    }
    for (int bi = 0; bi < B; bi++) Sb[bi] = 0;
    /* mode-1 blocks, grouped by (t, m, colour) */
    for (int t = 0; t <= 8; t++) for (int m = 1; m <= 8; m++) for (int col = 0; col < 2; col++) {
        int *tm = typemap[t][m][col]; if (!tm) continue;
        int (*adj)[9] = adjc[col];
        for (int ri = 0; ri < nsub[t]; ri++) {
            int R = subs[t][ri], r[9], q = 0;
            for (int i = 0; i < n; i++) if (R >> i & 1) r[q++] = i;
            for (int pi = 0; pi < nperm[t]; pi++) {
                int ord[9]; for (int i = 0; i < t; i++) ord[i] = r[perm[t][pi][i]];
                int rc = 0;
                for (int j = 1; j < t; j++) for (int i = 0; i < j; i++) if (adj[ord[i]][ord[j]]) rc |= 1 << pp(i, j);
                int bi = tm[rc]; if (bi < 0) continue;
                Sb[bi] = pairsum(&blk[bi], ord, R, adj, Sb[bi]);
            }
        }
    }
    /* mode-0 blocks */
    for (int bi = 0; bi < B; bi++) {
        Block *b = &blk[bi]; if (b->mode != 0) continue;
        int (*adj)[9] = adjc[b->colour]; int t = b->t;
        for (int ri = 0; ri < nsub[t]; ri++) {
            int R = subs[t][ri], r[9], q = 0;
            for (int i = 0; i < n; i++) if (R >> i & 1) r[q++] = i;
            int rc = 0;
            for (int j = 1; j < t; j++) for (int i = 0; i < j; i++) if (adj[r[i]][r[j]]) rc |= 1 << pp(i, j);
            if (!b->typetab[rc]) continue;
            Sb[bi] = pairsum(b, r, R, adj, Sb[bi]);
        }
    }
    for (int bi = 0; bi < B; bi++) val -= Sb[bi] * blk[bi].w;
    return val - T;
}

static void decode(uint64_t code, int adj[9][9]) {
    memset(adj, 0, sizeof(int) * 81);
    for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) if (code >> pp(i, j) & 1) adj[i][j] = adj[j][i] = 1;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    pf = fopen(argv[1], "r"); if (!pf) return 1;
    n = atoi(next_tok()); B = atoi(next_tok()); NT = atoi(next_tok());
    if (B > 4096 || n > 9 || NT < 1 || NT > 8) return 1;
    for (int o = 0; o < NT; o++) {
        okind[o] = atoi(next_tok()); osize[o] = atoi(next_tok()); ow[o] = parse128(next_tok());
        if (okind[o] < 0 || okind[o] > 2 || osize[o] < 2 || osize[o] > n) return 1;
    }
    T = parse128(next_tok()); DEN = parse128(next_tok());
    blk = calloc(B, sizeof(Block));
    for (int bi = 0; bi < B; bi++) {
        Block *b = &blk[bi];
        b->t = atoi(next_tok()); b->m = atoi(next_tok()); b->d = atoi(next_tok()); b->w = parse128(next_tok());
        b->mode = atoi(next_tok()); b->colour = atoi(next_tok()); b->type = atoi(next_tok());
        b->s = b->t + b->m;
        int Et = b->t * (b->t - 1) / 2, Es = b->s * (b->s - 1) / 2;
        if (b->mode == 0) {
            int nt = 1 << Et; b->typetab = malloc(nt);
            for (int i = 0; i < nt; i++) b->typetab[i] = (unsigned char)atoi(next_tok());
        }
        int nt2 = b->mode == 1 ? 1 << (Es - Et) : 1 << Es;
        b->table = malloc(sizeof(int) * nt2);
        for (int i = 0; i < nt2; i++) b->table[i] = atoi(next_tok());
        b->Q = malloc(sizeof(i128) * b->d * b->d);
        for (int i = 0; i < b->d * b->d; i++) b->Q[i] = parse128(next_tok());
        if (b->mode == 1) {
            int **tm = &typemap[b->t][b->m][b->colour];
            if (!*tm) { *tm = malloc(sizeof(int) << Et); for (int i = 0; i < (1 << Et); i++) (*tm)[i] = -1; }
            if ((*tm)[b->type] != -1) { fprintf(stderr, "duplicate type\n"); return 1; }
            (*tm)[b->type] = bi;
        }
    }
    fclose(pf);
    for (int S = 0; S < (1 << n); S++) { int c = __builtin_popcount(S); subs[c][nsub[c]++] = S; }
    for (int t = 0; t <= 7 && t <= n; t++) make_perms(t);

    i128 best = 0; uint64_t bestcode = 0; int have = 0; long neg = 0, cnt = 0, atmin = 0;
    int adj[9][9];
    int part = 0, np = 1;
    if (!strcmp(argv[2], "aug") && argc > 5) { part = atoi(argv[4]); np = atoi(argv[5]); }
    FILE *rf = fopen(argv[3], "r"); if (!rf) return 1;
    unsigned long long rep; long ri = 0; i128 sum = 0;
    while (fscanf(rf, "%llu", &rep) == 1) {
        if (!strcmp(argv[2], "aug")) {
            if (ri++ % np != part) continue;
            int n1 = n - 1;
            for (int nb = 0; nb < (1 << n1); nb++) {
                uint64_t code = rep;
                for (int i = 0; i < n1; i++) if (nb >> i & 1) code |= 1ULL << pp(i, n1);
                decode(code, adj);
                i128 v = evaluate(adj);
                cnt++; if (v < 0) neg++;
                if (!have || v < best) { best = v; bestcode = code; have = 1; atmin = 1; } else if (v == best) atmin++;
            }
        } else {
            decode(rep, adj);
            i128 v = evaluate(adj);
            if (!strcmp(argv[2], "list")) { printf("value %llu ", rep); print128(v); printf("\n"); }
            cnt++; if (v < 0) neg++; sum += v;
            if (!have || v < best) { best = v; bestcode = rep; have = 1; atmin = 1; } else if (v == best) atmin++;
        }
    }
    fclose(rf);
    printf("graphs %ld negative %ld min_slack_num ", cnt, neg); print128(best);
    printf(" den "); print128(DEN); printf(" at %llu (attained %ld times)\n", (unsigned long long)bestcode, atmin);
    if (!strcmp(argv[2], "sum")) { printf("sum_slack_num "); print128(sum); printf(" den "); print128(DEN); printf("\n"); }
    return neg ? 2 : 0;
}
