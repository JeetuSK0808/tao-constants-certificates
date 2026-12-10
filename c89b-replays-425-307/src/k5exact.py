#!/usr/bin/env python3
"""Exact monochromatic K_5 density of an equal-weight step graphon, written for an independent
replay of the [Nutz2026] row of teorth/optimizationproblems constants/89b.md.

The 512-block red matrix is generated here from its published definition (no certificate file and
none of the submitter's code is used):

  * the base masks H and F of [Pin2026r4] (hex, PROOF.md of rpinho/math-certificates @ 1d38853),
  * the lift `R512` of [Nutz2026] (Erdos_C89b_Breakthrough.lean @ a790712): block u = (half, x) with
    x = u mod 256; z = x XOR y; red = D if bit z of H, else (if bit z of F) D or 141 according to
    (same half) != sigNeg(x, y), else 0; D = 457.

It then computes, over all 512^5 ordered 5-tuples of blocks (blocks may repeat, so diagonal entries
are used),

    hom(K5, R) = sum_{a,b,c,d,e} prod_{10 pairs} R[.,.]   and the same for B = D - R,

modulo several primes, combines by CRT and confirms with an extra prime. The density is
(hom(R) + hom(B)) / (512^5 D^10).

Method for one prime: for the first vertex a put w = R[a, :]. For each b, Q[c, d] = R[c, d] R[b, d] w[d]
and T = Q R; then sum_{d,e} (edges among a..e with b, c fixed) = sum_e T[c, e] Q[c, e]. The total is
sum_a sum_b sum_c w[b] w[c] R[b, c] (T * Q)[c, :].sum(). T is formed in float64, exact because every
entry is an integer below n D^4 < 2^53; everything after that is int64 modulo p < 2^31.

The sum over a is either over every block ("direct") or over orbit representatives of a group of block
permutations that this script finds and checks entrywise on the matrix ("orbits").
"""
import itertools
import random
import sys
import time
from fractions import Fraction

import numpy as np

D = 457
H_HEX = "173e5ee876e8e880167c7ae06ec8a801173e5ee876e8e880e88181178117177e"
F_HEX = "0040200008000001010204081020408000402000080000010000000000000000"
FRAC_LIST = [64, 91, 109, 118, 135, 142, 149, 156, 163, 170, 177, 184, 192, 219, 237, 246]
# decimal values of PIN_H and PIN_F as written in the Lean source, to cross-check the transcription
PIN_H_DEC = 10513395066818275147826100799711769550310436362030798385808594331071048783742
PIN_F_DEC = 113299068871412234784801180163379913387740185564219921975932157778020270080

CLAIM = Fraction(62996970773869175491, 38208246329257435856896)
CLAIM_RAW_TOTAL = 23050182450718221229053342864719740928
PRINTED = "0.001648779435"

PRIMES = [2147483647, 2147483629, 2147483587, 2147483579, 2147483563]
CHECK_PRIME = 2147483549


def is_prime(m):
    if m < 2:
        return False
    i = 2
    while i * i <= m:
        if m % i == 0:
            return False
        i += 1
    return True


def par(v):
    return bin(v).count("1") & 1


def build_matrix():
    H, F = int(H_HEX, 16), int(F_HEX, 16)
    assert H == PIN_H_DEC and F == PIN_F_DEC, "hex masks differ from the Lean decimals"
    assert H & F == 0
    assert bin(H).count("1") == 120 and bin(F).count("1") == 16
    assert [z for z in range(256) if F >> z & 1] == FRAC_LIST
    assert all(par(z & 73) == 1 for z in FRAC_LIST)
    n = 512
    R = np.zeros((n, n), dtype=np.int64)
    for u in range(n):
        x, hu = u & 255, u >> 8
        for v in range(n):
            y, hv = v & 255, v >> 8
            z = x ^ y
            if H >> z & 1:
                R[u, v] = D
            elif F >> z & 1:
                l, r = (y, x) if par(x & 73) else (x, y)
                neg = (par(l & 142) & par(r & 135)) ^ (par(l & 9) & par(r & 9))
                same = int(hu == hv)
                R[u, v] = D if same != neg else 141
    return R


def check_matrix(R, Dm):
    n = R.shape[0]
    assert R.ndim == 2 and R.shape == (n, n)
    assert (R == R.T).all(), "not symmetric"
    assert R.min() >= 0 and R.max() <= Dm, "entry outside [0, D]"
    assert n * Dm ** 4 < 2 ** 53, "float64 stage would not be exact"
    assert Dm ** 3 * max(PRIMES + [CHECK_PRIME]) < 2 ** 63, "int64 stage would overflow"


def hom_k5_mod(R, p, reps, chunk=16):
    """sum over a in reps (with weights) of the rooted K5 homomorphism count, modulo p."""
    assert p < 2 ** 31
    n = R.shape[0]
    Rf = R.astype(np.float64)
    total = 0
    for a, wt in reps:
        w = R[a]
        bs = [b for b in range(n) if w[b] != 0]
        acc = 0
        for s in range(0, len(bs), chunk):
            blk = bs[s:s + chunk]
            g = w[None, :] * R[blk]                       # g[b, d] = w[d] R[b, d]
            Q = R[None, :, :] * g[:, None, :]             # Q[b, c, d] = R[c, d] R[b, d] w[d]
            T = (Q.reshape(-1, n).astype(np.float64) @ Rf).reshape(len(blk), n, n)
            T = np.fmod(T, p).astype(np.int64)
            inner = ((T * Q) % p).sum(axis=2) % p          # inner[b, c]
            coef = (w[blk][:, None] * w[None, :]) * R[blk]  # w[b] w[c] R[b, c]
            acc = (acc + int(((coef * inner) % p).sum())) % p
        total = (total + wt * acc) % p
    return total


def crt(residues, primes):
    x, m = 0, 1
    for r, p in zip(residues, primes):
        t = ((r - x) * pow(m, -1, p)) % p
        x, m = x + m * t, m * p
    return x, m


def exact_hom(R, reps, Dm, label="", log=True):
    n = R.shape[0]
    bound = n ** 5 * Dm ** 10
    m = 1
    for p in PRIMES:
        m *= p
    assert m > bound, "primes do not cover the largest possible count"
    res = []
    for p in PRIMES + [CHECK_PRIME]:
        t0 = time.time()
        r = hom_k5_mod(R, p, reps)
        res.append(r)
        if log:
            print(f"  {label} p={p}: residue {r}  ({time.time() - t0:.0f}s)", flush=True)
    x, m = crt(res[:-1], PRIMES)
    assert 0 <= x <= bound
    ok = x % CHECK_PRIME == res[-1]
    return x, ok


def brute(R):
    n = R.shape[0]
    s = 0
    for t in itertools.product(range(n), repeat=5):
        pr = 1
        for i in range(5):
            for j in range(i + 1, 5):
                pr *= int(R[t[i], t[j]])
                if pr == 0:
                    break
            if pr == 0:
                break
        s += pr
    return s


def lift(W0, A):
    """2m x 2m matrix W0[x, y] + s_u s_v A[x, y] (same construction type as the target)."""
    m = W0.shape[0]
    R = np.zeros((2 * m, 2 * m), dtype=np.int64)
    for u in range(2 * m):
        for v in range(2 * m):
            s = 1 if (u >= m) == (v >= m) else -1
            R[u, v] = W0[u % m, v % m] + s * A[u % m, v % m]
    return R


def self_test():
    rng = random.Random(20261207)
    bad = 0
    cases = 0
    for n, Dm in [(4, 1), (5, 7), (6, 36), (6, 457), (7, 1000), (5, 1500)]:
        for _ in range(3):
            R = np.zeros((n, n), dtype=np.int64)
            for i in range(n):
                for j in range(i, n):
                    R[i, j] = R[j, i] = rng.randint(0, Dm)
            check_matrix(R, Dm)
            want = brute(R)
            got, ok = exact_hom(R, [(a, 1) for a in range(n)], Dm, log=False)
            cases += 1
            bad += (got != want) or not ok
    # orbit mode on lifted matrices, whose half swap u -> u +- m is an automorphism
    for m in (3, 4):
        for _ in range(3):
            W0 = np.zeros((m, m), dtype=np.int64)
            A = np.zeros((m, m), dtype=np.int64)
            for i in range(m):
                for j in range(i, m):
                    a = rng.randint(0, 20)
                    W0[i, j] = W0[j, i] = rng.randint(a, 40 - a)
                    A[i, j] = A[j, i] = rng.choice([-a, a])
            R = lift(W0, A)
            check_matrix(R, 40)
            want = brute(R)
            gens = find_generators(R, m_half=m)
            reps = orbit_reps(R.shape[0], gens)
            got, ok = exact_hom(R, reps, 40, log=False)
            cases += 1
            bad += (got != want) or not ok
    return cases, bad


def find_generators(R, m_half=256):
    """Search block permutations of the form (h, x) -> (h ^ c ^ <g, x>, x ^ t) and keep those that fix
    R entrywise. For small test matrices (m_half not a power of two) only the half swap is tried."""
    n = R.shape[0]
    gens = []
    pow2 = m_half & (m_half - 1) == 0
    ts = range(m_half) if pow2 else [0]
    gs = range(m_half) if pow2 else [0]
    X = np.arange(n) % m_half
    Hh = np.arange(n) // m_half
    partab = np.array([par(i) for i in range(m_half)], dtype=np.int64)
    for t in ts:
        for g in gs:
            for c in (0, 1):
                if t == 0 and g == 0 and c == 0:
                    continue
                if pow2:
                    perm = (Hh ^ c ^ partab[g & X]) * m_half + (X ^ t)
                else:
                    perm = (Hh ^ c) * m_half + X
                if not np.array_equal(R[perm[0]][perm], R[0]):
                    continue
                if np.array_equal(R[np.ix_(perm, perm)], R):
                    gens.append(perm)
    return gens


def orbit_reps(n, gens):
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for g in gens:
        for u in range(n):
            a, b = find(u), find(int(g[u]))
            if a != b:
                parent[a] = b
    orbits = {}
    for u in range(n):
        orbits.setdefault(find(u), []).append(u)
    return [(min(o), len(o)) for o in orbits.values()]


def build_pin2026r3():
    """[Pin2026r3] (PROOF.md of rpinho/math-certificates @ 603b40c, c89b/round3): 256 parts (a, x),
    a in {0..3}, x in F_2^6, block index 64 a + x; w = popcount(x ^ y), h = min(w, 7 - w); red over 36:
    a = b: h = 0, 1, 2, 3 -> 0, 2/3, 1, 0;  a != b: h = 0, 1, 2, 3 -> 1, 0, 0, 35/36."""
    same = {0: 0, 1: 24, 2: 36, 3: 0}
    diff = {0: 36, 1: 0, 2: 0, 3: 35}
    n = 256
    R = np.zeros((n, n), dtype=np.int64)
    for u in range(n):
        for v in range(n):
            w = bin((u & 63) ^ (v & 63)).count("1")
            h = min(w, 7 - w)
            R[u, v] = same[h] if (u >> 6) == (v >> 6) else diff[h]
    return R


def main_pin2026r3():
    Dr = 36
    claim = Fraction(10014541091180996983, 6058287395472553279488)
    rooted_red, rooted_blue = 13559225531043975390720, 12398464977297168789216
    printed = "0.001653032"
    assert all(is_prime(p) for p in PRIMES + [CHECK_PRIME])
    cases, bad = self_test()
    print(f"self-test vs brute force over all n^5 tuples ({cases} cases, direct + orbit mode): mismatches = {bad}")
    assert bad == 0
    R = build_pin2026r3()
    B = Dr - R
    check_matrix(R, Dr)
    check_matrix(B, Dr)
    vals, cnts = np.unique(R, return_counts=True)
    print(f"n=256 D={Dr}; red entries {dict(zip(vals.tolist(), cnts.tolist()))}; diagonal all zero: {bool((np.diag(R) == 0).all())}")
    print("  direct: every block as first vertex, no symmetry used")
    reps = [(a, 1) for a in range(256)]
    hr, okr = exact_hom(R, reps, Dr, "red ")
    hb, okb = exact_hom(B, reps, Dr, "blue")
    print(f"check prime agrees: red {okr}, blue {okb}")
    print(f"hom(K5, R) = {hr}   equals 256 x the stated rooted red sum: {hr == 256 * rooted_red}")
    print(f"hom(K5, B) = {hb}   equals 256 x the stated rooted blue sum: {hb == 256 * rooted_blue}")
    c5 = Fraction(hr + hb, 256 ** 5 * Dr ** 10)
    print(f"c5 = {c5.numerator}/{c5.denominator}")
    print(f"c5 = 0.{str(c5.numerator * 10 ** 22 // c5.denominator).zfill(22)}")
    print(f"equals the claimed fraction: {c5 == claim}")
    pr = Fraction(printed)
    one_lower = pr - Fraction(1, 10 ** (len(printed) - 2))
    print(f"c5 < printed bound {printed}: {c5 < pr} ; printed bound one unit lower ({float(one_lower):.9f}) holds: {c5 <= one_lower}")


def load_pin2026(path):
    """[Pin2026] certificate candidate.json.gz (rpinho/math-certificates @ c88a026, c89b-symmetry-break):
    schema rational-step-graphon-v1, 192 equal blocks, red numerators over 7."""
    import gzip
    import json
    with gzip.open(path, "rt") as fh:
        d = json.load(fh)
    assert d["schema"] == "rational-step-graphon-v1"
    Dp = d["edge_probability_denominator"]
    assert isinstance(Dp, int) and Dp == 7
    wts = d["block_weights"]
    assert len(wts) == 192 and all(isinstance(x, int) and x == 1 for x in wts), "block weights not equal"
    rows = d["red_probability_numerators"]
    assert len(rows) == 192 and all(len(r) == 192 for r in rows)
    assert all(isinstance(x, int) for r in rows for x in r)
    return np.array(rows, dtype=np.int64), Dp


def main_pin2026(path):
    claim = Fraction(2405659597, 1427496763392)
    printed = "0.00168523"
    assert all(is_prime(p) for p in PRIMES + [CHECK_PRIME])
    cases, bad = self_test()
    print(f"self-test vs brute force over all n^5 tuples ({cases} cases, direct + orbit mode): mismatches = {bad}")
    assert bad == 0
    R, Dp = load_pin2026(path)
    B = Dp - R
    check_matrix(R, Dp)
    check_matrix(B, Dp)
    n = R.shape[0]
    vals, cnts = np.unique(R, return_counts=True)
    print(f"n={n} D={Dp}; red entries {dict(zip(vals.tolist(), cnts.tolist()))}; diagonal all zero: {bool((np.diag(R) == 0).all())}")
    print("  direct: every block as first vertex, no symmetry used")
    reps = [(a, 1) for a in range(n)]
    hr, okr = exact_hom(R, reps, Dp, "red ")
    hb, okb = exact_hom(B, reps, Dp, "blue")
    print(f"check prime agrees: red {okr}, blue {okb}")
    print(f"hom(K5, R) = {hr}")
    print(f"hom(K5, B) = {hb}")
    c5 = Fraction(hr + hb, n ** 5 * Dp ** 10)
    print(f"c5 = {c5.numerator}/{c5.denominator}")
    print(f"c5 = 0.{str(c5.numerator * 10 ** 22 // c5.denominator).zfill(22)}")
    print(f"equals the claimed fraction: {c5 == claim}")
    pr = Fraction(printed)
    one_lower = pr - Fraction(1, 10 ** (len(printed) - 2))
    print(f"c5 < printed bound {printed}: {c5 < pr} ; printed bound one unit lower ({float(one_lower):.8f}) holds: {c5 <= one_lower}")


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "orbits"
    if mode == "pin2026":
        main_pin2026(sys.argv[2])
        return
    if mode == "pin2026r3":
        main_pin2026r3()
        return
    if mode == "direct1":
        # cross-check with no symmetry at all: every block as first vertex, one prime, both colours
        R = build_matrix()
        B = D - R
        check_matrix(R, D)
        check_matrix(B, D)
        p = PRIMES[0]
        allv = [(a, 1) for a in range(512)]
        t0 = time.time()
        rr = hom_k5_mod(R, p, allv)
        rb = hom_k5_mod(B, p, allv)
        print(f"direct, no symmetry, p={p}: red residue {rr}, blue residue {rb} ({time.time() - t0:.0f}s)")
        print(f"red + blue matches the Lean total mod p: {(rr + rb) % p == CLAIM_RAW_TOTAL % p}")
        return
    assert all(is_prime(p) for p in PRIMES + [CHECK_PRIME])
    cases, bad = self_test()
    print(f"self-test vs brute force over all n^5 tuples ({cases} cases, direct + orbit mode): mismatches = {bad}")
    assert bad == 0
    R = build_matrix()
    B = D - R
    check_matrix(R, D)
    check_matrix(B, D)
    vals, cnts = np.unique(R, return_counts=True)
    print(f"n=512 D={D}; red entries {dict(zip(vals.tolist(), cnts.tolist()))}; diagonal all zero: {bool((np.diag(R) == 0).all())}")
    if mode == "orbits":
        t0 = time.time()
        gens = find_generators(R)
        reps = orbit_reps(512, gens)
        print(f"  automorphisms found and verified entrywise: {len(gens)} (of 131071 tried, {time.time() - t0:.0f}s); "
              f"block orbits: {len(reps)}, sizes {sorted(set(s for _, s in reps))}")
    else:
        reps = [(a, 1) for a in range(512)]
        print("  direct: every block as first vertex, no symmetry used")
    hr, okr = exact_hom(R, reps, D, "red ")
    hb, okb = exact_hom(B, reps, D, "blue")
    print(f"check prime agrees: red {okr}, blue {okb}")
    print(f"hom(K5, R) = {hr}")
    print(f"hom(K5, B) = {hb}")
    tot = hr + hb
    print(f"raw total  = {tot}   equals the Lean total: {tot == CLAIM_RAW_TOTAL}")
    c5 = Fraction(tot, 512 ** 5 * D ** 10)
    print(f"c5 = {c5.numerator}/{c5.denominator}")
    print(f"c5 = {c5.numerator * 10 ** 20 // c5.denominator / 1e20:.16f}  (decimal {str(c5.numerator * 10 ** 22 // c5.denominator)})")
    print(f"equals the claimed fraction: {c5 == CLAIM}")
    pr = Fraction(PRINTED)
    one_lower = pr - Fraction(1, 10 ** (len(PRINTED) - 2))
    print(f"c5 < printed bound {PRINTED}: {c5 < pr} ; printed bound one unit lower ({float(one_lower):.12f}) holds: {c5 <= one_lower}")


if __name__ == "__main__":
    main()
