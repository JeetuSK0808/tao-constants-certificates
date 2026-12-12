"""prep2.py: read a flag-algebra certificate (certparse.py formats) and write the exact data check2.c needs.

Root mode 0: a (t,m)-flag is taken up to S_t x S_m (roots unordered); roots are read in increasing vertex order and
a block counts a root set whose root graph is isomorphic to the block's type.
Root mode 1 (PROOF.md of c89c round 3): root labels are fixed, flags are taken up to S_m on the extension vertices;
every one of the t! orders of a root set is a separate sample, and a block counts an ordered root tuple whose
labelled root graph equals the block's type code exactly. The denominator gets the extra factor t!.
Colour 1: the block reads the complement of the host graph.

For each block: Q_num = L^T L exactly; checks every listed flag has the block's root graph (exactly in mode 1, up to
isomorphism in mode 0) and that no two listed flags are one class; builds the lookup table; reports coverage.
The inequality check2.c checks for every host H on n vertices is
    M_k(H) * wK - sum_b S_b(H) * w_b >= T,
LCM = lcm(C(n,k), dQ_b), wK = LCM/C(n,k) * D^2, w_b = LCM/dQ_b, T = ceil(b * LCM * D^2),
dQ_b = C(n,t) C(n-t,m) C(n-t-m,m) (times t! in mode 1). Dividing by LCM*D^2 gives p_k(H) - a(H) >= b.
Usage: prep2.py cert out
"""
import itertools, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from certparse import parse


def pp(i, j):
    if i > j:
        i, j = j, i
    return j * (j - 1) // 2 + i


def relabel(code, s, f):
    out = 0
    for j in range(1, s):
        for i in range(j):
            if code >> pp(i, j) & 1:
                out |= 1 << pp(f[i], f[j])
    return out


def main():
    cert, out = sys.argv[1], sys.argv[2]
    C = parse(cert)
    n, k, D = C['n'], C['k'], C['D']
    assert 2 <= k <= n <= 9
    perm_cache = {}

    def perms(t, m, mode):
        key = (t, m, mode)
        if key not in perm_cache:
            roots = list(itertools.permutations(range(t))) if mode == 0 else [tuple(range(t))]
            perm_cache[key] = [list(pr) + list(pn) for pr in roots for pn in itertools.permutations(range(t, t + m))]
        return perm_cache[key]

    def canon(code, s, P):
        return min(relabel(code, s, f) for f in P)

    tcanon = {}

    def type_canon(t):
        if t not in tcanon:
            P = [list(p) for p in itertools.permutations(range(t))]
            tcanon[t] = [canon(c, t, P) for c in range(1 << (t * (t - 1) // 2))]
        return tcanon[t]

    report, dvals, seen = [], [], {}
    for bi, b in enumerate(C['blocks']):
        t, m, d, mode = b['t'], b['m'], b['d'], b['mode']
        assert mode in (0, 1) and b['colour'] in (0, 1)
        s = t + m
        assert t + 2 * m <= n
        Et, Es = t * (t - 1) // 2, s * (s - 1) // 2
        P = perms(t, m, mode)
        tc = type_canon(t)
        key = (t, m, mode, b['colour'], b['type'] if mode == 1 else tc[b['type']])
        assert key not in seen, 'blocks %d and %d share a type' % (seen[key], bi)
        seen[key] = bi
        index = {}
        for i, fc in enumerate(b['flags']):
            assert 0 <= fc < (1 << Es)
            root = fc & ((1 << Et) - 1)
            if mode == 1:
                assert root == b['type'], 'flag %d of block %d: root graph is not the type' % (i, bi)
            else:
                assert tc[root] == tc[b['type']], 'flag %d of block %d has the wrong type' % (i, bi)
            c = canon(fc, s, P)
            assert c not in index, 'block %d lists one flag class twice' % bi
            index[c] = i
        if mode == 1:
            # table over the extension bits only (the root bits are fixed to the type)
            table = [index.get(canon(b['type'] | (x << Et), s, P), -1) for x in range(1 << (Es - Et))]
            classes = {canon(b['type'] | (x << Et), s, P) for x in range(1 << (Es - Et))}
            typetab = None
        else:
            table = [index.get(canon(c, s, P), -1) for c in range(1 << Es)]
            classes = {canon(c, s, P) for c in range(1 << Es) if tc[c & ((1 << Et) - 1)] == tc[b['type']]}
            typetab = [1 if tc[c] == tc[b['type']] else 0 for c in range(1 << Et)]
        report.append('block %3d: (t,m)=(%d,%d) mode %d colour %d type %d d=%d h=%d covers %d of %d classes'
                      % (bi, t, m, mode, b['colour'], b['type'], d, b['h'], len(index), len(classes)))
        Q = [[0] * d for _ in range(d)]
        for row in b['L']:
            assert len(row) == d
            nz = [(i, v) for i, v in enumerate(row) if v]
            for i, vi in nz:
                for j, vj in nz:
                    Q[i][j] += vi * vj
        dQ = math.comb(n, t) * math.comb(n - t, m) * math.comb(n - t - m, m) * (math.factorial(t) if mode == 1 else 1)
        dvals.append(dQ)
        b.update(Q=Q, table=table, typetab=typetab, dQ=dQ)
    LCM = math.comb(n, k)
    for dq in dvals:
        LCM = LCM * dq // math.gcd(LCM, dq)
    D2 = D * D
    wK = LCM // math.comb(n, k) * D2
    T = -(-(C['bn'] * LCM * D2) // C['bd'])
    worst = math.comb(n, k) * wK + sum(LCM * max(abs(x) for r in b['Q'] for x in r) for b in C['blocks']) + T
    assert worst < 2 ** 126, 'int128 headroom'
    with open(out, 'w') as fh:
        fh.write('%d %d %d\n%d\n%d\n%d\n' % (n, k, C['B'], wK, T, LCM * D2))
        for b in C['blocks']:
            fh.write('%d %d %d %d %d %d %d\n' % (b['t'], b['m'], b['d'], LCM // b['dQ'], b['mode'], b['colour'], b['type']))
            if b['mode'] == 0:
                fh.write(' '.join(map(str, b['typetab'])) + '\n')
            fh.write(' '.join(map(str, b['table'])) + '\n')
            for r in b['Q']:
                fh.write(' '.join(map(str, r)) + '\n')
    with open(out + '.meta', 'w') as fh:
        fh.write('%d %d %d %d\n' % (C['bn'], C['bd'], LCM * D2, T))
    print('certificate %s: n=%d k=%d D=%d B=%d b=%d/%d header mode %d' % (cert, n, k, D, C['B'], C['bn'], C['bd'], C['mode']))
    print('factor rows: %d' % sum(b['h'] for b in C['blocks']))
    print('d_Q values: %s  C(n,k)=%d  LCM=%d' % (sorted(set(dvals)), math.comb(n, k), LCM))
    print('int128 worst-case magnitude: 2^%.1f' % math.log2(worst))
    full = sum(1 for r in report if r.split('covers ')[1].split(' of ')[0] == r.split(' of ')[1].split(' ')[0])
    print('blocks listing every class of their type: %d of %d' % (full, len(report)))
    print('\n'.join(report))


if __name__ == '__main__':
    main()
