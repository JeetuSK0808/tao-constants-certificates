"""check7.py: exact check of N=7 flag-algebra certificates (cert_*.json of [Eri89d2026], PR #753).

Written for this replay from the paper's description only (Section "N=7 Flag-Algebra Framework"):
39 ordered-root blocks (t=1: 1 type, 20 flags; t=3: 4 types, 72 flags; t=5: 34 types, 32 flags),
Q_b = R_b^T R_b / D^2, and the pointwise inequality

    f(g) - sum_b Tr(A_{b,g} Q_b) >= L   for every 7-vertex graph g,

where Tr(A_{b,g} Q_b) = (1/denom_b) * sum over ordered (theta, V1, V2) of Q_b[id(theta+V1), id(theta+V2)],
theta an ordered t-tuple of g whose labelled graph is exactly the labelled type representative, and
(V1, V2) an ordered split of the other 7-t vertices into two r-sets (r = (7-t)/2).

The certificate files give only integer matrices R_b; the type order, the labelling of each type
representative and the flag order are not in them. They are fixed here by a naming convention (see
CONV below). Any convention gives a valid sum-of-squares argument, so a convention under which every
graph passes proves the bound on its own; a wrong convention would almost surely fail somewhere.

Graphs: the 1044 class representatives from classes.c (edge (i,j), i<j, is bit j(j-1)/2+i).
Of the claimant's files only the certificates are read here (the optional alignment comes from align.py). No claimant code is run. All arithmetic is exact (Python integers, Fraction).

Usage: check7.py reps7.txt CONV|align=alignment.json cert.json [cert.json ...]
CONV = order,sig,ext,colour   order in {row,colex}; sig in {lsb,msb}; ext in {min,max}; colour in {edge,nonedge}
"""
import sys, json, itertools
from fractions import Fraction as Fr

N = 7
D_TYPES = {1: 1, 3: 4, 5: 34}
NF = {1: 20, 3: 72, 5: 32}


def pairs(k, order):
    if order == 'row':
        return [(i, j) for i in range(k) for j in range(i + 1, k)]
    return [(i, j) for j in range(k) for i in range(j)]


class Conv:
    def __init__(self, spec):
        self.order, self.sig, self.ext, self.colour = spec.split(',')
        self.pl = {k: pairs(k, self.order) for k in range(1, 8)}
        self.best = min if self.ext == 'min' else max

    def mask(self, k, adj):
        """adj: function (i,j) -> 0/1 on vertices 0..k-1."""
        P = self.pl[k]
        L = len(P)
        m = 0
        for p, (i, j) in enumerate(P):
            if adj(i, j):
                m |= 1 << (p if self.sig == 'lsb' else L - 1 - p)
        return m

    def decode(self, k, m):
        P = self.pl[k]
        L = len(P)
        A = [[0] * k for _ in range(k)]
        for p, (i, j) in enumerate(P):
            if m >> (p if self.sig == 'lsb' else L - 1 - p) & 1:
                A[i][j] = A[j][i] = 1
        return A


def build_types(cv, t):
    """Sorted canonical masks of t-vertex graphs and the labelled representative of each."""
    canon = set()
    for code in range(1 << (t * (t - 1) // 2)):
        A = cv.decode(t, code)
        canon.add(cv.best(cv.mask(t, lambda i, j: A[p[i]][p[j]]) for p in itertools.permutations(range(t))))
    canon = sorted(canon)
    assert len(canon) == D_TYPES[t], (t, len(canon))
    return canon


def ext_bits_to_graph(t, r, rep, ext):
    """Labelled k-graph on roots 0..t-1 (= rep) and free t..t+r-1, from internal ext bits:
    bit a + t*s  : free vertex t+s adjacent to root a;  then the free-free pairs (s<s') in order."""
    k = t + r
    A = [[0] * k for _ in range(k)]
    for i in range(t):
        for j in range(t):
            A[i][j] = rep[i][j]
    b = 0
    for s in range(r):
        for a in range(t):
            if ext >> b & 1:
                A[a][t + s] = A[t + s][a] = 1
            b += 1
    for s in range(r):
        for s2 in range(s + 1, r):
            if ext >> b & 1:
                A[t + s][t + s2] = A[t + s2][t + s] = 1
            b += 1
    return A, b


def build_flags(cv, t, rep):
    r = (N - t) // 2
    k = t + r
    nbits = t * r + r * (r - 1) // 2
    canon_of = {}
    for ext in range(1 << nbits):
        A, b = ext_bits_to_graph(t, r, rep, ext)
        assert b == nbits
        best = None
        for p in itertools.permutations(range(t, k)):
            q = list(range(t)) + list(p)
            m = cv.mask(k, lambda i, j: A[q[i]][q[j]])
            best = m if best is None else cv.best(best, m)
        canon_of[ext] = best
    ids = sorted(set(canon_of.values()))
    assert len(ids) == NF[t], (t, len(ids))
    pos = {m: n for n, m in enumerate(ids)}
    return [pos[canon_of[e]] for e in range(1 << nbits)]


def setup(cv):
    blocks = []          # (t, tau) in certificate order: t=1, t=3 types, t=5 types
    typecode = {}        # t -> {internal labelled code -> block index}
    flagid = []          # block index -> list ext -> flag id
    for t in (1, 3, 5):
        canon = build_types(cv, t)
        typecode[t] = {}
        for tau, cm in enumerate(canon):
            rep = cv.decode(t, cm)
            bidx = len(blocks)
            blocks.append((t, tau))
            flagid.append(build_flags(cv, t, rep))
            # internal code of the representative: row-major LSB over 0..t-1 (theta order)
            ic = 0
            for p, (i, j) in enumerate(pairs(t, 'row')):
                if rep[i][j]:
                    ic |= 1 << p
            typecode[t][ic] = bidx
    return blocks, typecode, flagid


def ebit(i, j):
    a, b = min(i, j), max(i, j)
    return b * (b - 1) // 2 + a


def graph_counts(code, typecode, flagid):
    """For one 7-vertex graph: dict block -> dict (i,j) -> number of ordered (theta, V1, V2)."""
    A = [[0] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if code >> ebit(i, j) & 1:
                A[i][j] = A[j][i] = 1
    out = {}
    for t in (1, 3, 5):
        r = (N - t) // 2
        rp = pairs(t, 'row')
        tc = typecode[t]
        for th in itertools.permutations(range(N), t):
            ic = 0
            for p, (i, j) in enumerate(rp):
                if A[th[i]][th[j]]:
                    ic |= 1 << p
            bidx = tc.get(ic)
            if bidx is None:
                continue
            rest = [v for v in range(N) if v not in th]
            fid = flagid[bidx]
            cnt = out.setdefault(bidx, {})
            for V1 in itertools.combinations(rest, r):
                V2 = tuple(v for v in rest if v not in V1)
                ids = []
                for V in (V1, V2):
                    e = 0
                    b = 0
                    for s in range(r):
                        for a in range(t):
                            if A[th[a]][V[s]]:
                                e |= 1 << b
                            b += 1
                    for s in range(r):
                        for s2 in range(s + 1, r):
                            if A[V[s]][V[s2]]:
                                e |= 1 << b
                            b += 1
                    ids.append(fid[e])
                key = (ids[0], ids[1])
                cnt[key] = cnt.get(key, 0) + 1
    return out, A


def cliques(A, k, val):
    n = 0
    for S in itertools.combinations(range(N), k):
        if all(A[i][j] == val for i, j in itertools.combinations(S, 2)):
            n += 1
    return n


def objective(name, A, colour):
    red, blue = (1, 0) if colour == 'edge' else (0, 1)
    R = lambda k: Fr(cliques(A, k, red), len(list(itertools.combinations(range(N), k))))
    B = lambda k: Fr(cliques(A, k, blue), len(list(itertools.combinations(range(N), k))))
    g57 = {'F57_g05': Fr(1, 2), 'F57_g0534': Fr(267, 500), 'F57_g1': Fr(1), 'F57_g2': Fr(2)}
    b66 = {'F66_b035': Fr(7, 20), 'F66_b045': Fr(9, 20), 'F66_b050': Fr(1, 2), 'F66_b060': Fr(3, 5)}
    if name in g57:
        return R(5) + g57[name] * B(7)
    if name in b66:
        return R(6) + b66[name] * B(6)
    if name == 'c6_n7':
        return R(6) + B(6)
    if name == 'B6_R6free':
        return B(6) + 100 * R(6)
    if name == 'F37':
        return R(3) + B(7)
    if name == 'F47':
        return R(4) + B(7)
    raise SystemExit('objective of %s not known to this checker' % name)


def main():
    reps = [int(x) for x in open(sys.argv[1]).read().split()]
    assert len(reps) == 1044
    align = None
    if sys.argv[2].startswith('align='):
        # naming recovered by align.py: their block k -> our block, their flag id -> our flag id
        align = json.load(open(sys.argv[2][6:]))
        cv = Conv(align['conv'])
    else:
        cv = Conv(sys.argv[2])
    blocks, typecode, flagid = setup(cv)
    certs = []
    for fn in sys.argv[3:]:
        c = json.load(open(fn))
        assert c['N'] == 7 and c['ng'] == 1044 and len(c['blocks']) == 39 and not c['mu_nums']
        D = c['D_FAC']
        Ms = [None] * len(blocks)
        for k, b in enumerate(c['blocks']):
            bidx, perm = k, list(range(b['nf']))
            if align:
                ab = align['blocks'][k]
                assert (ab['t'], ab['tau']) == (b['t'], b['tau'])
                bidx, perm = ab['our_block'], ab['our_flag_of_theirs']
                assert sorted(perm) == list(range(b['nf']))
            assert blocks[bidx][0] == b['t'] and b['nf'] == NF[b['t']] and Ms[bidx] is None
            t = b['t']
            assert b['denom'] == {1: 140, 3: 1260, 5: 5040}[t]
            R = b['R']
            assert all(len(row) == b['nf'] and all(isinstance(x, int) for x in row) for row in R)
            nf = b['nf']
            Mt = [[sum(R[s][i] * R[s][j] for s in range(len(R))) for j in range(nf)] for i in range(nf)]
            M = [[0] * nf for _ in range(nf)]
            for i in range(nf):
                for j in range(nf):
                    M[perm[i]][perm[j]] = Mt[i][j]
            Ms[bidx] = (M, 5040 // b['denom'])
        L = Fr(int(c['cert_num']), int(c['cert_den']))
        certs.append(dict(name=c['name'], D=D, Ms=Ms, L=L, min=None, at=None, neg=0, slacks=[]))
    for gi, code in enumerate(reps):
        cnt, A = graph_counts(code, typecode, flagid)
        for ce in certs:
            S = 0
            for bidx, d in cnt.items():
                M, w = ce['Ms'][bidx]
                S += w * sum(n * M[i][j] for (i, j), n in d.items())
            sl = objective(ce['name'], A, cv.colour) - Fr(S, 5040 * ce['D'] ** 2) - ce['L']
            ce['slacks'].append(sl)
            if sl < 0:
                ce['neg'] += 1
            if ce['min'] is None or sl < ce['min']:
                ce['min'], ce['at'] = sl, code
    for ce in certs:
        print('%s conv=%s graphs 1044 negative %d min slack %s = %.6e at %d  L=%s' % (
            ce['name'], sys.argv[2], ce['neg'], ce['min'], float(ce['min']), ce['at'], ce['L']))


if __name__ == '__main__':
    main()
