"""slow.py: a second, deliberately plain evaluation of p_k(H) - a(H) - b for given
graphs, straight from the definitions in PROOF.md sections 2-3, in exact
fractions. It shares no code with prep.py or check.c:

  * flags are matched to the certificate's list by orbit membership (all
    S_t x S_m relabelings of the observed flag, looked up among the listed
    codes) instead of a canonical-form table;
  * Q_ij = sum_r L_ri L_rj / D^2 is formed on demand as a Fraction;
  * roots, extensions and k-sets come from itertools.combinations.

Usage: slow.py cert n codes.txt   (prints one exact value per graph code)
"""
import gzip
import itertools
import sys
from fractions import Fraction
from math import comb


def edge_bit(i, j):
    a, b = min(i, j), max(i, j)
    return b * (b - 1) // 2 + a


def load(path):
    op = gzip.open if path.endswith(".gz") else open
    toks = []
    with op(path, "rt") as fh:
        for line in fh:
            toks.extend(int(x) for x in line.split())
    pos = 0

    def take(c):
        nonlocal pos
        out = toks[pos:pos + c]
        pos += c
        return out

    n, k, D, B, bn, bd, mode = take(7)
    blocks = []
    for _ in range(B):
        t, m, typ, d, h = take(5)
        flags = take(d)
        L = [take(d) for _ in range(h)]
        blocks.append((t, m, flags, L))
    assert pos == len(toks)
    return n, k, D, Fraction(bn, bd), blocks


def flag_code(adj, verts):
    c = 0
    for j in range(len(verts)):
        for i in range(j):
            if adj[verts[i]][verts[j]]:
                c |= 1 << edge_bit(i, j)
    return c


def main():
    n0, k, D, b, blocks = load(sys.argv[1])
    n = int(sys.argv[2])
    assert n == n0
    prepared = []
    for t, m, flags, L in blocks:
        where = {c: i for i, c in enumerate(flags)}
        perms = [list(pr) + list(pn) for pr in itertools.permutations(range(t))
                 for pn in itertools.permutations(range(t, t + m))]
        memo, qmemo = {}, {}

        def index_of(code, t=t, m=m, perms=perms, where=where, memo=memo):
            if code not in memo:
                s = t + m
                hit = set()
                for f in perms:
                    img = 0
                    for j in range(s):
                        for i in range(j):
                            if code >> edge_bit(i, j) & 1:
                                img |= 1 << edge_bit(f[i], f[j])
                    if img in where:
                        hit.add(where[img])
                assert len(hit) <= 1
                memo[code] = hit.pop() if hit else None
            return memo[code]

        def q(i, j, L=L, qmemo=qmemo):
            key = (i, j) if i <= j else (j, i)
            if key not in qmemo:
                qmemo[key] = Fraction(sum(r[i] * r[j] for r in L), D * D)
            return qmemo[key]

        dQ = comb(n, t) * comb(n - t, m) * comb(n - t - m, m)
        prepared.append((t, m, index_of, q, dQ))

    for line in open(sys.argv[3]):
        code = int(line)
        adj = [[0] * n for _ in range(n)]
        for j in range(n):
            for i in range(j):
                if code >> edge_bit(i, j) & 1:
                    adj[i][j] = adj[j][i] = 1
        mono = 0
        for S in itertools.combinations(range(n), k):
            cols = {adj[x][y] for x, y in itertools.combinations(S, 2)}
            mono += len(cols) == 1
        pk = Fraction(mono, comb(n, k))
        a = Fraction(0)
        for t, m, index_of, q, dQ in prepared:
            tot = Fraction(0)
            for R in itertools.combinations(range(n), t):
                rest = [v for v in range(n) if v not in R]
                for A in itertools.combinations(rest, m):
                    ia = index_of(flag_code(adj, list(R) + list(A)))
                    if ia is None:
                        continue
                    rest2 = [v for v in rest if v not in A]
                    for Bs in itertools.combinations(rest2, m):
                        ib = index_of(flag_code(adj, list(R) + list(Bs)))
                        if ib is not None:
                            tot += q(ia, ib)
            a += tot / dQ
        print(code, pk - a - b)


if __name__ == "__main__":
    main()
