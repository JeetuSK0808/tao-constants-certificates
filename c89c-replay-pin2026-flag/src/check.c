/* check.c: exact check of the finite flag-algebra inequality
 *
 *   M_k(H) * wK - sum_b S_b(H) * w_b >= T            for every graph H on n vertices,
 *
 * with the data written by prep.py (see there for the derivation). All
 * arithmetic is in exact 128-bit integers; prep.py asserts the headroom.
 *
 * Graphs H on n vertices are taken as every (n-1)-vertex class representative
 * (from classes.c, a complete list) with vertex n-1 added under each of the
 * 2^(n-1) neighbourhoods. Every graph on n vertices is isomorphic to one of
 * these: delete vertex n-1, relabel the rest to its representative. Repeats
 * are harmless. Mode "list" instead evaluates explicit n-vertex codes (tests).
 *
 * S_b(H) = sum over t-sets R, ordered pairs of disjoint m-sets A, B outside R,
 *          of Q_num[idx(R,A)][idx(R,B)], where idx is the block's flag index of
 *          the graph on R then A (each in increasing order), or -1 (term 0).
 *
 * Usage: check prep.txt aug reps_{n-1}.txt [part nparts]
 *        check prep.txt list codes.txt
 * Prints the minimum of the left side minus T, its graph, and the number of
 * graphs with a negative value.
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

typedef struct {
    int t, m, d, s;
    i128 w;
    unsigned char *typetab;
    int *table;
    i128 *Q;
} Block;

static int n, k, B;
static i128 wK, T, DEN;
static Block *blk;
static char tok[256];
static FILE *pf;
static const char *next_tok(void) { if (fscanf(pf, "%255s", tok) != 1) { fprintf(stderr, "short prep file\n"); exit(1); } return tok; }

/* subsets */
static int ksub_count; static int ksub_mask[200];
static int popc(int x) { return __builtin_popcount(x); }
static int nsub[10]; static int subs[10][130]; /* masks of [n] by popcount */

static i128 evaluate(uint64_t code, int adj[9][9]) {
    /* monochromatic k-sets */
    long Mk = 0;
    for (int c = 0; c < ksub_count; c++) {
        int S = ksub_mask[c], v[9], q = 0;
        for (int i = 0; i < n; i++) if (S >> i & 1) v[q++] = i;
        int red = 0, tot = 0;
        for (int b = 1; b < q; b++) for (int a = 0; a < b; a++) { tot++; red += adj[v[a]][v[b]]; }
        if (red == 0 || red == tot) Mk++;
    }
    i128 val = (i128)Mk * wK;
    (void)code;
    for (int bi = 0; bi < B; bi++) {
        Block *b = &blk[bi];
        int t = b->t, m = b->m;
        i128 S = 0;
        for (int ri = 0; ri < nsub[t]; ri++) {
            int R = subs[t][ri];
            int r[9], q = 0;
            for (int i = 0; i < n; i++) if (R >> i & 1) r[q++] = i;
            int rc = 0;
            for (int j = 1; j < t; j++) for (int i = 0; i < j; i++) if (adj[r[i]][r[j]]) rc |= 1 << pp(i, j);
            if (!b->typetab[rc]) continue;
            int amask[128], aidx[128], na = 0;
            for (int ai = 0; ai < nsub[m]; ai++) {
                int A = subs[m][ai];
                if (A & R) continue;
                int v[9]; for (int i = 0; i < t; i++) v[i] = r[i];
                int qq = t; for (int i = 0; i < n; i++) if (A >> i & 1) v[qq++] = i;
                int fc = rc;
                for (int j = t; j < t + m; j++) for (int i = 0; i < j; i++) if (adj[v[i]][v[j]]) fc |= 1 << pp(i, j);
                amask[na] = A; aidx[na] = b->table[fc]; na++;
            }
            for (int x = 0; x < na; x++) {
                if (aidx[x] < 0) continue;
                const i128 *Qrow = b->Q + (size_t)aidx[x] * b->d;
                for (int y = 0; y < na; y++) {
                    if (aidx[y] < 0 || (amask[x] & amask[y])) continue;
                    S += Qrow[aidx[y]];
                }
            }
        }
        val -= S * b->w;
    }
    return val - T;
}

static void decode(uint64_t code, int adj[9][9]) {
    memset(adj, 0, sizeof(int) * 81);
    for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) if (code >> pp(i, j) & 1) adj[i][j] = adj[j][i] = 1;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    pf = fopen(argv[1], "r");
    n = atoi(next_tok()); k = atoi(next_tok()); B = atoi(next_tok());
    wK = parse128(next_tok()); T = parse128(next_tok()); DEN = parse128(next_tok());
    blk = calloc(B, sizeof(Block));
    for (int bi = 0; bi < B; bi++) {
        Block *b = &blk[bi];
        b->t = atoi(next_tok()); b->m = atoi(next_tok()); b->d = atoi(next_tok()); b->w = parse128(next_tok());
        b->s = b->t + b->m;
        int Et = b->t * (b->t - 1) / 2, Es = b->s * (b->s - 1) / 2;
        int nt = b->t >= 2 ? 1 << Et : 1;
        b->typetab = malloc(nt);
        for (int i = 0; i < nt; i++) b->typetab[i] = (unsigned char)atoi(next_tok());
        b->table = malloc(sizeof(int) << Es);
        for (int i = 0; i < (1 << Es); i++) b->table[i] = atoi(next_tok());
        b->Q = malloc(sizeof(i128) * b->d * b->d);
        for (int i = 0; i < b->d * b->d; i++) b->Q[i] = parse128(next_tok());
    }
    fclose(pf);
    for (int S = 0; S < (1 << n); S++) { int c = popc(S); subs[c][nsub[c]++] = S; }
    ksub_count = 0;
    for (int S = 0; S < (1 << n); S++) if (popc(S) == k) ksub_mask[ksub_count++] = S;

    i128 best = 0; uint64_t bestcode = 0; int have = 0; long neg = 0, cnt = 0;
    int adj[9][9];
    if (!strcmp(argv[2], "aug")) {
        int part = argc > 5 ? atoi(argv[4]) : 0, np = argc > 5 ? atoi(argv[5]) : 1;
        FILE *rf = fopen(argv[3], "r");
        unsigned long long rep; long ri = 0;
        int n1 = n - 1;
        while (fscanf(rf, "%llu", &rep) == 1) {
            if (ri++ % np != part) continue;
            for (int nb = 0; nb < (1 << n1); nb++) {
                uint64_t code = rep;
                for (int i = 0; i < n1; i++) if (nb >> i & 1) code |= 1ULL << pp(i, n1);
                decode(code, adj);
                i128 v = evaluate(code, adj);
                cnt++;
                if (v < 0) neg++;
                if (!have || v < best) { best = v; bestcode = code; have = 1; }
            }
        }
        fclose(rf);
    } else {
        FILE *rf = fopen(argv[3], "r");
        unsigned long long code;
        while (fscanf(rf, "%llu", &code) == 1) {
            decode(code, adj);
            i128 v = evaluate(code, adj);
            printf("value %llu ", code); print128(v); printf("\n");
            cnt++; if (v < 0) neg++;
            if (!have || v < best) { best = v; bestcode = code; have = 1; }
        }
        fclose(rf);
    }
    printf("graphs %ld negative %ld min_slack_num ", cnt, neg); print128(best);
    printf(" den "); print128(DEN); printf(" at %llu\n", (unsigned long long)bestcode);
    return neg ? 2 : 0;
}
