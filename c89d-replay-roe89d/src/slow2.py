"""slow2.py: a second, deliberately plain evaluation of p_k(H) - a(H) - b for given host graphs, straight from the
definitions in PROOF.md (c89c round 3), in exact fractions. It shares no code with prep2.py or check2.c:
  * flags are matched to a block's list by orbit membership (every relabeling of the observed flag allowed by the
    block's root mode, looked up among the listed codes) instead of a canonical-form table;
  * Q_ij = sum_r L_ri L_rj / D^2 is formed on demand as a Fraction;
  * root sets, root orders, extensions and k-sets come from itertools; each block is evaluated on its own.
The objective: monochromatic k-sets (header k >= 2), or an explicit list such as "ind5:1,clq7:982563/10000"
(header k = 0): c times the fraction of s-sets that are independent (ind), cliques (clq) or either (mono).
Usage: slow2.py cert codes.txt [objective]   (prints one exact value per host code)
"""
import itertools, sys, os
from fractions import Fraction
from math import comb, factorial
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from certparse import parse


def bit(i, j):
    a, b = min(i, j), max(i, j)
    return b * (b - 1) // 2 + a


def code_of(adj, verts):
    c = 0
    for j in range(len(verts)):
        for i in range(j):
            if adj[verts[i]][verts[j]]:
                c |= 1 << bit(i, j)
    return c


def main():
    C = parse(sys.argv[1])
    n, k, D, b = C['n'], C['k'], C['D'], Fraction(C['bn'], C['bd'])
    if len(sys.argv) > 3:
        assert k == 0
        terms = []
        for part in sys.argv[3].split(','):
            name, c = part.split(':')
            kind = name.rstrip('0123456789')
            terms.append(({'ind': {0}, 'clq': {1}, 'mono': None}[kind], int(name[len(kind):]), Fraction(c)))
    else:
        terms = [(None, k, Fraction(1))]
    prepared = []
    for blk in C['blocks']:
        t, m, mode = blk['t'], blk['m'], blk['mode']
        where = {c: i for i, c in enumerate(blk['flags'])}
        roots = list(itertools.permutations(range(t))) if mode == 0 else [tuple(range(t))]
        perms = [list(pr) + list(pn) for pr in roots for pn in itertools.permutations(range(t, t + m))]
        memo, qmemo = {}, {}
        L = blk['L']

        def index_of(code, s=t + m, perms=perms, where=where, memo=memo):
            if code not in memo:
                hit = set()
                for f in perms:
                    img = 0
                    for j in range(s):
                        for i in range(j):
                            if code >> bit(i, j) & 1:
                                img |= 1 << bit(f[i], f[j])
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

        # root graph test: mode 1 labelled equality; mode 0 isomorphism (some root order gives the type code)
        type_perms = list(itertools.permutations(range(t)))
        type_code = blk['type']
        dQ = comb(n, t) * comb(n - t, m) * comb(n - t - m, m) * (factorial(t) if mode == 1 else 1)
        prepared.append((t, m, mode, blk['colour'], type_code, type_perms, index_of, q, dQ))

    for line in open(sys.argv[2]):
        code = int(line)
        adj = [[0] * n for _ in range(n)]
        for j in range(n):
            for i in range(j):
                if code >> bit(i, j) & 1:
                    adj[i][j] = adj[j][i] = 1
        comp = [[int(i != j and not adj[i][j]) for j in range(n)] for i in range(n)]
        obj = Fraction(0)
        for want, s, c in terms:
            hits = 0
            for S in itertools.combinations(range(n), s):
                cols = {adj[x][y] for x, y in itertools.combinations(S, 2)}
                hits += (len(cols) == 1) if want is None else (cols == want)
            obj += c * Fraction(hits, comb(n, s))
        a = Fraction(0)
        for t, m, mode, colour, type_code, type_perms, index_of, q, dQ in prepared:
            g = comp if colour else adj
            tot = Fraction(0)
            for R in itertools.combinations(range(n), t):
                orders = itertools.permutations(R) if mode == 1 else [R]
                for Ro in orders:
                    rc = code_of(g, list(Ro))
                    if mode == 1 and rc != type_code:
                        continue
                    if mode == 0 and not any(code_of(g, [Ro[p] for p in pr]) == type_code for pr in type_perms):
                        continue
                    rest = [v for v in range(n) if v not in R]
                    for A in itertools.combinations(rest, m):
                        ia = index_of(code_of(g, list(Ro) + list(A)))
                        if ia is None:
                            continue
                        for Bs in itertools.combinations([v for v in rest if v not in A], m):
                            ib = index_of(code_of(g, list(Ro) + list(Bs)))
                            if ib is not None:
                                tot += q(ia, ib)
            a += tot / dQ
        print(code, obj - a - b, flush=True)


if __name__ == '__main__':
    main()
