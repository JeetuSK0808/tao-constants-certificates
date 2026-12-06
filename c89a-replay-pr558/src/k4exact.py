# Exact monochromatic-K4 density of rational step graphons (equal block weights), written for independent
# replays of teorth/optimizationproblems #397, #402 and #270 (constant 89a). Only the certificate files were
# downloaded. None of the claimants' code was read or run.
#
# Density of an m-block step graphon with red numerators R (denominator D), blue B = D - R:
#   c4 = sum_{i,j,k,l} (prod of the 6 red entries + prod of the 6 blue entries) / (m^4 D^6),
#   sum_{j,k,l} R_ij R_ik R_il R_jk R_jl R_kl = tr((diag(R_i) R)^3), and only j, k, l in supp(R_i) contribute.
# Every block i is summed (no symmetry is assumed anywhere). The integer numerator is computed modulo
# primes p < 1e6 with float64 matrix products of residues (exact while n p^2 < 2^53 for n <= 7680),
# combined by CRT, and confirmed by one extra prime.
#
# Mode "split" (for 2m-block graphons whose blocks come in pairs (2i, 2i+1)):
#   R'' is the exact sign split  R''((i,s),(j,t)) = (A_ij + s t d_ij)/D2 with 2A = P + X, 2d = P - X,
#   P_ij = R'[2i,2j], X = upper-triangular symmetrisation of R'[2i,2j+1], D2 = 2D (so A, d are integers over D2).
#   Averaging over the signs leaves the empty set, the 4 triangles and the 3 four-cycles of K4:
#     num(R'') = num_base(A, D2) + N3 + N4  over  m^4 D2^6,
#     N3 = 4 sum d_ab d_bc d_ca (T^A_abc - T^B_abc),  N4 = 3 sum d_ab d_bc d_ce d_ea (A_ac A_be + B_ac B_be).
#   The few entries where R' is not of this form (Delta = R' - R'') are added exactly by telescoping over the
#   six edges:  prod a_t - prod b_t = sum_t (prod_{s<t} b_s)(a_t - b_t)(prod_{s>t} a_s),  a = R', b = R''.
import gzip, json, sys, time, itertools
from fractions import Fraction
import numpy as np


def is_prime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True


ALLP = [q for q in range(999999, 900000, -2) if is_prime(q)][:20]


def fmod(Y, p):
    """Exact Y mod p for float64 arrays of integers 0 <= |Y| < 2^53 (faster than np.fmod)."""
    r = Y - np.floor(Y * (1.0 / p)) * p
    r[r < 0] += p
    r[r >= p] -= p
    return r


def load(path):
    g = json.load(gzip.open(path) if path.endswith('.gz') else open(path))
    assert g['schema'] == 'rational-step-graphon-v1'
    D = int(g['edge_probability_denominator'])
    R = np.array(g['red_probability_numerators'], dtype=np.int64)
    m = R.shape[0]
    assert R.shape == (m, m) and np.array_equal(R, R.T), 'square and symmetric'
    assert R.min() >= 0 and R.max() <= D, 'entries in [0, D]'
    assert len(g['block_weights']) == m and len(set(Fraction(str(x)) for x in g['block_weights'])) == 1, 'equal weights'
    return R, D


def base_num_mod(R, D, p, rows=None, mult=None):
    """sum_i mult_i tr((diag(R_i) R)^3) + same for B = D - R, modulo p (rows/mult: orbit representatives and sizes)."""
    m = R.shape[0]
    assert m * (p - 1) ** 2 < 2 ** 53
    tot = 0
    rows = range(m) if rows is None else rows
    mult = [1] * len(rows) if mult is None else mult
    for M in (R, D - R):
        Mp = (M % p).astype(np.float64)
        for i, w in zip(rows, mult):
            S = np.nonzero(M[i])[0]
            if len(S) == 0: continue
            X = fmod(Mp[np.ix_(S, S)] * Mp[i, S][:, None], p)   # X_jk = M_ij M_jk
            Y = fmod(X @ X, p)
            tot = (tot + w * int(fmod((Y * X.T).sum(axis=1), p).sum())) % p   # row sums < |S| p^2 < 2^53
    return tot


def n3_n4_mod(A, B, Dm, nbrs, p):
    fR = (A % p).astype(np.float64); fB = (B % p).astype(np.float64); fd = (Dm % p).astype(np.float64)
    n3 = 0; n4 = 0
    for a in range(A.shape[0]):
        N = nbrs[a]
        if len(N) == 0: continue
        da = fd[a, N]
        wt = fmod(fmod(np.outer(da, da), p) * fd[np.ix_(N, N)], p)
        TR = fmod(fmod(fR[N, :] * fR[a, :], p) @ fR[N, :].T, p)
        TB = fmod(fmod(fB[N, :] * fB[a, :], p) @ fB[N, :].T, p)
        n3 = (n3 + int(fmod(wt * fmod(TR - TB, p), p).sum())) % p
        X = fmod(fd[:, N] * da, p)
        QR = fmod(fmod(X @ fR[np.ix_(N, N)], p) * X, p).sum(axis=1) % p
        QB = fmod(fmod(X @ fB[np.ix_(N, N)], p) * X, p).sum(axis=1) % p
        n4 = (n4 + int((fmod(fR[a, :] * QR, p) + fmod(fB[a, :] * QB, p)).sum())) % p
    return (4 * n3) % p, (3 * n4) % p


EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def delta_num_mod(Rn, Ro, D, p):
    """sum over all 4-tuples of (prod R'_e - prod R''_e) + same for blue, modulo p, where Rn = R', Ro = R''."""
    n = Rn.shape[0]
    assert n * (p - 1) ** 2 < 2 ** 53
    tot = 0
    for a_mat, b_mat in ((Rn, Ro), (D - Rn, D - Ro)):
        Dl = a_mat - b_mat
        pairs = np.argwhere(Dl != 0)
        if len(pairs) == 0: continue
        fa = (a_mat % p).astype(np.float64); fb = (b_mat % p).astype(np.float64)
        for t, (u, v) in enumerate(EDGES):
            w, z = [q for q in range(4) if q not in (u, v)]
            def M(e):
                s = EDGES.index(tuple(sorted(e)))
                assert s != t
                return fb if s < t else fa
            Muw, Muz, Mvw, Mvz, Mwz = M((u, w)), M((u, z)), M((v, w)), M((v, z)), M((w, z))
            for x, y in pairs.tolist():
                uvec = fmod(Muw[x] * Mvw[y], p)            # over phi(w)
                vvec = fmod(Muz[x] * Mvz[y], p)            # over phi(z)
                s = int(fmod(fmod(Mwz @ vvec, p) * uvec, p).sum()) % p
                tot = (tot + int(Dl[x, y]) % p * s) % p
    return tot


def split_parts(Rf, D):
    n = Rf.shape[0]; assert n % 2 == 0
    P = Rf[0::2, 0::2]; X = Rf[0::2, 1::2]
    Xs = np.triu(X) + np.triu(X, 1).T
    Ro = np.empty_like(Rf)
    Ro[0::2, 0::2] = P; Ro[1::2, 1::2] = P; Ro[0::2, 1::2] = Xs; Ro[1::2, 0::2] = Xs
    A2 = P + Xs; d2 = P - Xs; D2 = 2 * D
    return Ro, A2, d2, D2


def crt(res, mods):
    M = 1
    for q in mods: M *= q
    x = 0
    for r, q in zip(res, mods):
        Mi = M // q; x += r * Mi * pow(Mi, -1, q)
    return x % M, M


def orbits_from_generators(R, gens):
    """Check every generator entrywise (R[g[a], g[b]] == R[a, b] for all a, b), then return block orbits."""
    m = R.shape[0]
    for g in gens:
        g = np.asarray(g, dtype=np.int64)
        assert sorted(g.tolist()) == list(range(m)), 'not a permutation'
        assert np.array_equal(R[np.ix_(g, g)], R), 'generator is not an automorphism'
    parent = list(range(m))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for g in gens:
        for a in range(m):
            x, y = find(a), find(int(g[a]))
            if x != y: parent[x] = y
    orb = {}
    for a in range(m): orb.setdefault(find(a), []).append(a)
    reps = sorted(min(o) for o in orb.values()); size = {min(o): len(o) for o in orb.values()}
    return reps, [size[r] for r in reps]


_G = {}


def total_mod(p):
    """Numerator of c4 over the denominator den (see density()), modulo p."""
    Rf, D, mode, cache = _G['Rf'], _G['D'], _G['mode'], _G['cache']
    if mode == 'direct':
        return base_num_mod(Rf, D, p)
    if mode == 'orbits':
        reps, sizes = cache
        return base_num_mod(Rf, D, p, rows=reps, mult=sizes)
    Ro, A2, d2, D2 = cache
    nbrs = [np.nonzero(d2[a])[0] for a in range(A2.shape[0])]
    nb = base_num_mod(A2, D2, p)
    n3, n4 = n3_n4_mod(A2, D2 - A2, d2, nbrs, p)
    dl = delta_num_mod(Rf, Ro, D, p)
    return (nb + n3 + n4 + 4 * dl) % p          # 4 * Delta: Delta is over n^4 D^6 = (2m)^4 D^6, den = m^4 (2D)^6


def _timed(p):
    t0 = time.time(); r = total_mod(p); return p, r, time.time() - t0


def density(Rf, D, mode, gens=None, workers=1, log=print):
    n = Rf.shape[0]
    if mode in ('direct', 'orbits'):
        den = n ** 4 * D ** 6; bound = 2 * n ** 4 * D ** 6
        cache = orbits_from_generators(Rf, gens) if mode == 'orbits' else None
        if mode == 'orbits': log(f"  generators verified entrywise: {len(gens)}; block orbits: {len(cache[0])}, sizes {sorted(set(cache[1]))}")
    else:
        m = n // 2; cache = split_parts(Rf, D)
        den = m ** 4 * (2 * D) ** 6; bound = 2 * n ** 4 * D ** 6 * 4
    need, prod_ = [], 1
    for q in ALLP:
        if prod_ > 4 * bound: break
        need.append(q); prod_ *= q
    check = [q for q in ALLP if q not in need][0]
    _G.update(Rf=Rf, D=D, mode=mode, cache=cache)
    res = {}
    if workers > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(workers) as pool:
            for p, r, dt in pool.imap_unordered(_timed, need + [check]):
                res[p] = r; log(f"  p={p}: residue {r}  ({dt:.0f}s)")
    else:
        for p in need + [check]:
            p, r, dt = _timed(p); res[p] = r; log(f"  p={p}: residue {r}  ({dt:.0f}s)")
    N, M = crt([res[p] for p in need], need)
    assert 0 <= N <= bound and M > 2 * bound
    ok = N % check == res[check]
    return Fraction(N, den), ok, need, check


def brute(Rf, D):
    n = Rf.shape[0]; tot = 0
    for q in itertools.product(range(n), repeat=4):
        r = 1; b = 1
        for i, j in EDGES:
            w = int(Rf[q[i], q[j]]); r *= w; b *= (D - w)
        tot += r + b
    return Fraction(tot, n ** 4 * D ** 6)


def selftest(trials=12, seed=11):
    rng = np.random.default_rng(seed); bad = 0
    for t in range(trials):
        D = 64
        for mode in ('direct', 'split'):
            n = int(rng.integers(2, 4)) * 2
            Rf = rng.integers(0, D + 1, size=(n, n))
            if t % 2 == 0:   # mostly split-form with a few exceptions, like the real certificates
                m = n // 2; P = rng.integers(0, D + 1, size=(m, m)); P = np.triu(P) + np.triu(P, 1).T
                X = rng.integers(0, D + 1, size=(m, m)); X = np.triu(X) + np.triu(X, 1).T
                Rf = np.empty((n, n), dtype=np.int64)
                Rf[0::2, 0::2] = P; Rf[1::2, 1::2] = P; Rf[0::2, 1::2] = X; Rf[1::2, 0::2] = X
                i, j = rng.integers(0, n, size=2); Rf[i, j] = rng.integers(0, D + 1)
            Rf = np.triu(Rf) + np.triu(Rf, 1).T
            Rf = Rf.astype(np.int64)
            got, ok, _, _ = density(Rf, D, mode, log=lambda s: None)
            bad += (got != brute(Rf, D)) or not ok
            # orbit mode: the swap of each block pair (2i, 2i+1) is an automorphism of a pure split graphon
            if mode == 'split' and t % 2 == 0:
                Rs = Rf.copy(); m = n // 2
                Rs[1::2, 1::2] = Rs[0::2, 0::2]; Rs[1::2, 0::2] = Rs[0::2, 1::2].T
                Rs = np.triu(Rs) + np.triu(Rs, 1).T
                g = [q ^ 1 for q in range(n)]
                if np.array_equal(Rs[np.ix_(g, g)], Rs):
                    got, ok, _, _ = density(Rs, D, 'orbits', gens=[g], log=lambda s: None)
                    bad += (got != brute(Rs, D)) or not ok
    return bad


if __name__ == '__main__':
    print('self-test vs brute force over all n^4 tuples (24 cases, direct + split):', 'mismatches =', selftest(), flush=True)
    if len(sys.argv) < 3: sys.exit(0)
    path, mode = sys.argv[1], sys.argv[2]
    workers = int(dict(a.split('=') for a in sys.argv[3:] if a.startswith('workers=')).get('workers', 1))
    gens = None
    for a in sys.argv[3:]:
        if a.startswith('auts='): gens = json.load(open(a[5:]))
    if isinstance(gens, dict): gens = gens.get('generators', gens.get('automorphisms'))
    claim_args = [a for a in sys.argv[3:] if '=' not in a]
    Rf, D = load(path)
    print(f'n={Rf.shape[0]} D={D} mode={mode}', flush=True)
    if mode == 'split':
        Ro, A2, d2, D2 = split_parts(Rf, D)
        exc = np.argwhere(np.triu(Rf != Ro))
        print(f'entries off the exact sign-split form (unordered pairs): {len(exc)}; d-graph max degree '
              f'{int((d2 != 0).sum(1).max())}; d_ii nonzero: {int((np.diag(d2) != 0).sum())}', flush=True)
    c4, ok, need, check = density(Rf, D, mode, gens=gens, workers=workers, log=lambda s: print(s, flush=True))
    print(f'primes={len(need)} + check {check}; check prime agrees: {ok}')
    print(f'c4 = {c4.numerator}/{c4.denominator}')
    print(f'c4 = {float(c4):.18f}')
    if claim_args:
        claim = Fraction(claim_args[0]); printed = Fraction(claim_args[1])
        ulp = Fraction(1, 10 ** (len(claim_args[1].split('.')[1])))
        print('equals the claimed fraction:', c4 == claim)
        print(f'c4 <= printed bound {claim_args[1]}:', c4 <= printed, '; printed bound one unit lower holds:', c4 <= printed - ulp)
