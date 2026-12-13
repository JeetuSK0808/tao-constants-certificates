/* classes.c: one representative of every isomorphism class of graphs on n <= 8
 * vertices, by orbit marking over all 2^C(n,2) labelled graphs.
 *
 * Scan the labelled codes in increasing order. An unmarked code becomes a new
 * representative, and its whole orbit under S_n is marked. At the end every
 * code is marked (complete list) and no representative lies in an earlier
 * representative's orbit (no two are isomorphic). Orbit sizes are summed and
 * must total 2^C(n,2). No canonical form and no outside graph list is used.
 *
 * Edge (i,j), i<j, is bit j(j-1)/2 + i, the order used in the certificate.
 * Usage: classes n out.txt
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int pp(int i, int j) { if (i > j) { int t = i; i = j; j = t; } return j * (j - 1) / 2 + i; }

int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage: classes n out\n"); return 1; }
    int n = atoi(argv[1]);
    if (n < 1 || n > 8) return 1;
    int E = n * (n - 1) / 2;
    uint64_t NC = 1ULL << E;
    /* all permutations of n */
    int nperm = 1; for (int i = 2; i <= n; i++) nperm *= i;
    unsigned char *pos = malloc((size_t)nperm * (E ? E : 1));
    int p[8]; for (int i = 0; i < n; i++) p[i] = i;
    for (int r = 0; r < nperm; r++) {
        for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) pos[(size_t)r * E + pp(i, j)] = (unsigned char)pp(p[i], p[j]);
        /* next permutation (lexicographic) */
        int k = n - 2; while (k >= 0 && p[k] > p[k + 1]) k--;
        if (k < 0) { if (r != nperm - 1) { fprintf(stderr, "perm count\n"); return 1; } break; }
        int l = n - 1; while (p[l] < p[k]) l--;
        int t = p[k]; p[k] = p[l]; p[l] = t;
        for (int a = k + 1, b = n - 1; a < b; a++, b--) { t = p[a]; p[a] = p[b]; p[b] = t; }
    }
    uint64_t *mark = calloc((NC + 63) / 64, 8);
    FILE *out = fopen(argv[2], "w");
    uint64_t reps = 0, total = 0;
    uint32_t *orb = malloc(sizeof(uint32_t) * nperm);
    for (uint64_t c = 0; c < NC; c++) {
        if (mark[c >> 6] >> (c & 63) & 1) continue;
        reps++;
        fprintf(out, "%llu\n", (unsigned long long)c);
        uint64_t osz = 0;
        for (int r = 0; r < nperm; r++) {
            uint64_t d = 0; const unsigned char *q = pos + (size_t)r * E;
            for (int e = 0; e < E; e++) if (c >> e & 1) d |= 1ULL << q[e];
            if (!(mark[d >> 6] >> (d & 63) & 1)) { mark[d >> 6] |= 1ULL << (d & 63); osz++; }
        }
        total += osz;
    }
    fclose(out);
    for (uint64_t c = 0; c < NC; c++) if (!(mark[c >> 6] >> (c & 63) & 1)) { fprintf(stderr, "unmarked %llu\n", (unsigned long long)c); return 2; }
    printf("n=%d classes=%llu orbit_total=%llu labelled=%llu %s\n", n, (unsigned long long)reps,
           (unsigned long long)total, (unsigned long long)NC, total == NC ? "OK" : "MISMATCH");
    return total == NC ? 0 : 3;
}
