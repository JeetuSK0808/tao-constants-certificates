"""Zero-download exact replay of PR #504 (C_89c, Ramsey multiplicity of K_6), built only from the PR text.
Vertices (u, v, w, a) in F_2^3 x F_2^4 x F_2^3 x F_2, index x = u | v << 3 | w << 7 | a << 10 (2048 blocks).
Writes results/counts_red.txt, results/counts_blue.txt (rooted counts from matrix_kr) and prints the checks."""
import os, sys, subprocess, itertools
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
EXE = os.path.join(HERE, 'matrix_kr'); N = 2048; R = 6
bit = lambda x, i: (x >> i) & 1
def Q4(v): return (bit(v, 0) | bit(v, 1)) ^ (bit(v, 3) & (1 - bit(v, 2)))
F4 = [1, 3, 6, 14]
def psi4(v, dv):
    return {1: bit(v, 1), 3: 0, 6: bit(v, 1) ^ bit(v, 2) ^ bit(v, 3), 14: bit(v, 1) ^ bit(v, 2)}[dv]
dot3 = lambda a, b: bin(a & b).count('1') & 1
split = lambda x: (x & 7, (x >> 3) & 15, (x >> 7) & 7, (x >> 10) & 1)
ZERO, ONE, LO, HI = 0, 1, 2, 3          # W = 0, 1, a (= 49/113), b (= 1 in #504)
def cls(x, y):
    u, v, w, a = split(x); u2, v2, w2, a2 = split(y)
    du, dv, dw, da = u ^ u2, v ^ v2, w ^ w2, a ^ a2
    if dw: return ONE if Q4(dv) ^ dot3(du, dw) else ZERO
    if Q4(dv) == 0: return ZERO
    if dv not in F4: return ONE
    return LO if da ^ psi4(v, dv) else HI
def main():
    os.makedirs(RES, exist_ok=True)
    zeros = [v for v in range(16) if Q4(v) == 0]
    print(f'Q4: {len(zeros)} zeros, {16 - len(zeros)} ones (stated 6 and 10); F4 inside Q4 = 1: {all(Q4(f) for f in F4)}; '
          f'psi4(dv, dv) = 0 for dv in F4: {all(psi4(f, f) == 0 for f in F4)}')
    C = [bytes(cls(x, y) for y in range(N)) for x in range(N)]
    print('W symmetric:', all(C[x][y] == C[y][x] for x in range(N) for y in range(x)), '| diagonal all W = 0:', all(C[x][x] == ZERO for x in range(N)),
          '| class sizes in row 0 (W=0, 1, 49/113, other half of the split):', [C[0].count(t) for t in range(4)])
    # vertex-transitivity: translations of u, w, a, and v-translations corrected by a ^= lambda(v)
    basis = F4                      # F4 is a basis of F_2^4; lambda_t is the linear form with lambda_t(f) = psi4(t, f)
    span = {0}
    for f in basis: span |= {x ^ f for x in span}
    assert len(span) == 16, 'F4 is not a basis'
    def lam_form(t):
        for coeffs in itertools.product([0, 1], repeat=4):
            if all((sum(c * bit(f, i) for i, c in enumerate(coeffs)) & 1) == psi4(t, f) for f in F4): return coeffs
        raise SystemExit('no linear correction')
    gens = []
    for i in range(3): gens.append([x ^ (1 << i) for x in range(N)])
    for i in range(3): gens.append([x ^ (1 << (7 + i)) for x in range(N)])
    gens.append([x ^ (1 << 10) for x in range(N)])
    for j in range(4):
        t = 1 << j; co = lam_form(t)
        def g(x, t=t, co=co):
            u, v, w, a = split(x); a ^= sum(c * bit(v, i) for i, c in enumerate(co)) & 1
            return u | ((v ^ t) << 3) | (w << 7) | (a << 10)
        gens.append([g(x) for x in range(N)])
    ok = all(sorted(p) == list(range(N)) and all(C[p[x]][p[y]] == C[x][y] for x in range(N) for y in range(N)) for p in gens)
    seen = {0}; stack = [0]
    while stack:
        x = stack.pop()
        for p in gens:
            y = int(p[x])
            if y not in seen: seen.add(y); stack.append(y)
    print(f'{len(gens)} maps checked to be automorphisms entrywise: {ok}; orbit of vertex 0 has {len(seen)} of {N} vertices')
    assert ok and len(seen) == N
    red = {ZERO: -1, ONE: 0, LO: 1, HI: 2}; blue = {ZERO: 0, ONE: -1, LO: 1, HI: 2}
    counts = {}
    for name, mp in (('red', red), ('blue', blue)):
        path = os.path.join(RES, f'counts_{name}.txt')
        if not os.path.exists(path):
            inp = f'{N} {R} 2\n' + '\n'.join(' '.join(str(mp[t]) for t in row) for row in C) + '\n'
            out = subprocess.run([EXE, os.environ.get('THREADS', '4')], input=inp, capture_output=True, text=True, check=True).stdout
            open(path, 'w').write(out)
        counts[name] = {(int(a), int(b)): int(v) for a, b, e, v in (l.split() for l in open(path) if not l.startswith('#'))}
        print(f'{name}: {len(counts[name])} tallies, {sum(counts[name].values())} rooted tuples')
    def c6(a, b):
        s = sum(v * a ** i * b ** j for (i, j), v in counts['red'].items())
        s += sum(v * (1 - a) ** i * (1 - b) ** j for (i, j), v in counts['blue'].items())
        return Fr(s) / N ** (R - 1)
    D = 113 ** 9 * 2 ** 31
    val = c6(Fr(49, 113), Fr(1)); claim = Fr(291642684592835492281149, D)
    print(f'#504 point (a = 49/113, b = 1): c6 = {val}\n  c6 * 2^14 = {float(val * 2**14):.16f}; equals the stated fraction 291642684592835492281149 / (113^9 2^31): {val == claim}; '
          f'below 0.7406877630 * 2^-14: {val * 2**14 < Fr(7406877630, 10**10)}')
    base = c6(Fr(81, 113), Fr(81, 113))
    print(f'base, no split (a = b = 81/113): equals the stated 291646848250972314368829 / D: {base == Fr(291646848250972314368829, D)}; '
          f'delta equals the stated -4163658136822087680 / D: {val - base == Fr(-4163658136822087680, D)}')
    jac = [931698, -439335, 332640, -48990, 31500, -8667, 3180, -960, 210, -20]
    # polynomial identity at a = b = p: both sides have degree <= 15 in p, so agreement at 17 points proves it
    same = all(c6(Fr(k, 17), Fr(k, 17)) == Fr(sum(c * Fr(k, 17) ** i for i, c in enumerate(jac)), 2 ** 34) for k in range(17))
    print(f'unsplit family equals the [Jac2026] polynomial f(p) = (931698 - 439335 p + ... - 20 p^9) / 2^34 at p = k/17, k = 0..16 (degree <= 15, so identical): {same}')
    best_jac = Fr(4757458776713226325231370030032091, 105233402846062332139835966609296457728)
    print(f'relative improvement over [Jac2026]: {float(1 - val / best_jac):.6e}')
if __name__ == '__main__': main()
