"""ppss57.py g_57.json out.cert: build the integer five/seven-clique certificate of [Roe89d] from the PPSS data.

Input: certificates/g_57.json of Parczyk-Pokutta-Spiegel-Szabo (Zenodo 6602512, CC BY 4.0), a flagmatic
certificate: "minimize 5: density; forbid 7:..." on 8-vertex admissible graphs, 170 types, and for each type the
flags (flagmatic notation "n:edges(t)", vertices 1..n, the first t vertices are the roots in the type's order)
and matrices qdash, r with Q = r qdash r^T (paper, Prop. 4.2, eq. (11)).

Recipe of [Roe89d] (README, "Extending the flag certificate"): edges are blue; each flag vector (here the row of r
for that flag; qdash is checked to be the identity, so Q = r r^T) is multiplied by 10^7 and rounded to the nearest
integer, ties to even; flags absent from the archive get the zero vector. The new certificate has, for type tau,
Q_tau[F][G] = v_F . v_G / 10^14, and claims for every graph H on 8 vertices

    p_ind5(H) + gamma p_K7(H) - sum_tau E[Q_tau[F1][F2]] >= L,   gamma = 982563/10^4, L = 19779979/10^11,

with ordered roots (a root tuple counts only if its labelled graph equals the type exactly).

Output: the certificate in the format of certparse.py (Pinho, PROOF.md), header mode -2, every block root mode 1,
colour 0, L-matrix rows = columns of the rounded r (all-zero rows dropped), D = 10^7, header k = 0 (the objective
is passed to prep2.py and slow2.py as "ind5:1,clq7:982563/10000").
"""
import json, sys
from fractions import Fraction

DESC = '2-graph; minimize 5: density; forbid 7:121314151617232425262734353637454647565767'


def pp(i, j):
    return j * (j - 1) // 2 + i


def graph(g):
    head, rest = g.split(':')
    nv, t = int(head), 0
    if rest.endswith(')'):
        rest, ts = rest[:-1].split('(')
        t = int(ts)
    assert len(rest) % 2 == 0
    code = 0
    for p in range(0, len(rest), 2):
        i, j = int(rest[p]) - 1, int(rest[p + 1]) - 1
        assert 0 <= i < j < nv, g
        assert not code >> pp(i, j) & 1, g
        code |= 1 << pp(i, j)
    return nv, code, t


def main():
    d = json.load(open(sys.argv[1]))
    assert d['description'] == DESC
    assert d['order_of_admissible_graphs'] == 8
    nt = d['number_of_types']
    assert nt == len(d['types']) == len(d['flags']) == len(d['qdash_matrices']) == len(d['r_matrices']) == 170
    blocks, ties, nz_rows, counts = [], 0, 0, {}
    for i in range(nt):
        t, tcode, t0 = graph(d['types'][i])
        assert t0 == 0 and (8 - t) % 2 == 0
        m = (8 - t) // 2
        flags = d['flags'][i]
        nf = d['numbers_of_flags'][i]
        assert len(flags) == nf
        codes = []
        for f in flags:
            nv, fc, ft = graph(f)
            assert nv == t + m and ft == t, (d['types'][i], f)
            assert fc & ((1 << (t * (t - 1) // 2)) - 1) == tcode, 'root graph of %s is not %s' % (f, d['types'][i])
            codes.append(fc)
        assert len(set(codes)) == nf
        q = d['qdash_matrices'][i]
        assert len(q) == nf and all(len(q[a]) == nf - a and q[a][0] == 1 and not any(q[a][1:]) for a in range(nf)), \
            'qdash of type %d is not the identity' % i
        r = d['r_matrices'][i]
        assert len(r) == nf and all(len(row) == nf for row in r)
        V = []
        for row in r:
            vrow = []
            for x in row:
                y = Fraction(x) * 10 ** 7
                ties += y.denominator == 2
                vrow.append(round(y))          # Fraction.__round__: nearest integer, ties to even
            V.append(vrow)
        L = [[V[F][c] for F in range(nf)] for c in range(nf)]
        L = [row for row in L if any(row)]
        nz_rows += len(L)
        counts[t] = counts.get(t, 0) + 1
        blocks.append((t, m, tcode, nf, L, codes))
    with open(sys.argv[2], 'w') as fh:
        fh.write('8 0 10000000 %d 19779979 100000000000 -2\n' % len(blocks))
        for t, m, tcode, nf, L, codes in blocks:
            fh.write('%d %d %d %d %d 1 0\n' % (t, m, tcode, nf, len(L)))
            fh.write(' '.join(map(str, codes)) + '\n')
            for row in L:
                fh.write(' '.join(map(str, row)) + '\n')
    print('types by root count: %s' % dict(sorted(counts.items())))
    print('flags: %d; qdash = identity for all %d types; r square for all' % (sum(b[3] for b in blocks), nt))
    print('entries exactly halfway when scaled by 10^7 (rounded to even): %d' % ties)
    print('nonzero factor rows written: %d' % nz_rows)


if __name__ == '__main__':
    main()
