"""Exact K_7 Ramsey multiplicity density of the C_89d witness [SK2026]: the [Dem2026] step graphon on F_2^10 with one
more orbit of offsets (C, 32 elements) made fractional and the three fractional densities re-optimised.

  python3 -I src/verify.py            orbit route: 4 linear automorphisms (src/autos.json), verified here, make the
                                      rooted count constant on each of the 8 orbits; 8 rooted runs per colour (about an hour)
  python3 -I src/verify.py full       full route: cayley_kr over all 1024 offsets, red and blue (hours); also compares
                                      the two polynomials term by term
Needs: cc -O3 -o src/cayley_kr src/cayley_kr.c -lpthread; cc -O3 -o src/rooted_kr src/rooted_kr.c -lpthread"""
import sys, os, json, subprocess, itertools, random
from fractions import Fraction
from collections import defaultdict, Counter
HERE = os.path.dirname(os.path.abspath(__file__)); TH = os.environ.get("THREADS", "6")
D = 10**6; PW, PF, PC = 923333, 246857, 956767           # red densities on W, F, C (over D)
BOUND = Fraction(6824890253, 10**10)                      # printed bound, in units of 2^-20

def info(z):
    b = lambda i: (z >> i) & 1
    n1 = sum(1 for i in range(4) if b(2 * i) + b(2 * i + 1) == 1)
    n2 = sum(1 for i in range(4) if b(2 * i) == b(2 * i + 1) == 1)
    return b(8), b(9), n1, n2
def qnum(z):
    z8, z9, n1, n2 = info(z)
    Q = (n2 + (z8 | z9)) % 2
    inF = (z8 == 1 and n1 == 0 and n2 % 2 == 0) or (z8 == 0 and z9 == 1 and n1 == 4)
    inW = z != 0 and z8 == 0 and z9 == 0 and n1 == 0 and n2 % 2 == 0
    inC = (z8 == 0 and z9 == 0 and n1 == 4) or (z8 == 1 and n1 == 0 and n2 % 2 == 1)
    if inF: assert Q == 1; return PF
    if inW: assert Q == 0; return PW
    if inC: assert Q == 0; return PC
    return D if Q == 0 else 0

def run(binary, w, extra=()):
    inp = f"10 7 {D}\n" + "\n".join(map(str, w)) + "\n"
    out = subprocess.run([os.path.join(HERE, binary), TH, *extra], input=inp, capture_output=True, text=True, check=True).stdout
    lines = out.strip().split("\n")
    vals = [int(t.split("=")[1]) for t in lines[0].split() if t[:1] == "w" and "=" in t]
    return lines[0], vals, [tuple(map(int, l.split())) for l in lines[1:]]

def to_poly(vals, rows, vmap):   # {(e_W, e_F, e_C): count}
    P = defaultdict(int)
    for row in rows:
        e = [0, 0, 0]
        for j, k in enumerate(row[:len(vals)]): e[vmap[vals[j]]] += k
        P[tuple(e)] += row[3]
    return dict(P)

def evaluate(P, x):   # sum count * prod x_i^e_i
    return sum(Fraction(c) * x[0] ** a * x[1] ** b * x[2] ** e for (a, b, e), c in P.items())

def run_small(binary, n, r, Dd, w, extra=()):
    inp = f"{n} {r} {Dd}\n" + "\n".join(map(str, w)) + "\n"
    out = subprocess.run([os.path.join(HERE, binary), "2", *extra], input=inp, capture_output=True, text=True, check=True).stdout
    lines = out.strip().split("\n"); vals = [int(t.split("=")[1]) for t in lines[0].split() if t[:1] == "w" and "=" in t]
    s = Fraction(0)
    for l in lines[1:]:
        row = list(map(int, l.split())); t = Fraction(row[3])
        for j, k in enumerate(row[:len(vals)]): t *= Fraction(vals[j], Dd) ** k
        s += t
    return s

def brute(n, r, Dd, w, Z=None):   # sum over tuples with x_0 = 0 (and x_1 = Z if rooted; pair (0,1) then unweighted)
    s = Fraction(0)
    for xs in itertools.product(range(2 ** n), repeat=r - (2 if Z is not None else 1)):
        v = (0, Z) + xs if Z is not None else (0,) + xs; p = Fraction(1)
        for i in range(r):
            for j in range(i + 1, r):
                if Z is not None and (i, j) == (0, 1): continue
                p *= Fraction(w[v[i] ^ v[j]], Dd)
                if p == 0: break
            if p == 0: break
        s += p
    return s

def selftest():
    rng = random.Random(89); bad = 0
    for t in range(24):   # the last 8: weight 0 at offset 0 and root Z = 0 (the blue derivative at z = 0)
        n = 3; r = rng.choice([4, 5, 6, 7]); Dd = rng.choice([7, D])
        fr = [rng.randrange(1, Dd) for _ in range(rng.randint(1, 3))]
        w = [rng.choice([Dd] + fr) if z == 0 else rng.choice([0, Dd] + fr) for z in range(2 ** n)]
        Z = rng.randrange(2 ** n)
        if t >= 16: w[0] = 0; Z = 0
        bad += run_small("cayley_kr", n, r, Dd, w) != brute(n, r, Dd, w)
        bad += run_small("rooted_kr", n, r, Dd, w, (str(Z),)) != brute(n, r, Dd, w, Z)
    return bad

def main():
    b = selftest(); print("self-test of both counters vs brute force in exact fractions (24 random cases each, 8 with weight 0 at offset 0 and root 0):", b, "mismatches", flush=True)
    assert b == 0
    w = [qnum(z) for z in range(1024)]; wb = [D - v for v in w]
    cnt = Counter(w); print("value counts of q:", dict(sorted(cnt.items())))
    assert cnt[PF] == 32 and cnt[PW] == 7 and cnt[PC] == 32 and sum(1 for z in range(1024) if (info(z)[3] + (info(z)[0] | info(z)[1])) % 2 == 0) == 496
    json.dump({"D": D, "q_numerators": w}, open(os.path.join(HERE, "..", "construction.json"), "w"))
    VR = {PW: 0, PF: 1, PC: 2}; VB = {D - PW: 0, D - PF: 1, D - PC: 2}
    xr = [Fraction(PW, D), Fraction(PF, D), Fraction(PC, D)]; xb = [1 - t for t in xr]
    # orbit route
    gens = json.load(open(os.path.join(HERE, "autos.json")))
    basis = [1 << i for i in range(10)]
    for g in gens:
        assert sorted(g) == list(range(1024)) and g[0] == 0
        assert all(g[a ^ b] == g[a] ^ g[b] for a in basis for b in range(1024))
        assert all(w[g[z]] == w[z] for z in range(1024))
    par = list(range(1024))
    def find(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    for g in gens:
        for z in range(1024): par[find(z)] = find(g[z])
    orb = defaultdict(list)
    for z in range(1024): orb[find(z)].append(z)
    print(f"{len(gens)} linear automorphisms verified entrywise; orbits on F_2^10:", sorted(len(v) for v in orb.values()), flush=True)
    R = defaultdict(int); B = defaultdict(int); rooted = {}
    for zs in sorted(orb.values(), key=min):
        Z, n = min(zs), len(zs); rooted[Z] = {}
        for col, ww, vm, xx, acc in (("red", w, VR, xr, R), ("blue", wb, VB, xb, B)):
            _, vals, rows = run("rooted_kr", ww, (str(Z),))
            P = to_poly(vals, rows, vm); rooted[Z][col] = P
            if ww[Z] == 0: continue          # pair (0, 1) has weight 0 in this colour (the blue run at Z = 0 is only for the derivative)
            for (a, b, e), c in P.items():
                ex = [a, b, e]
                if 0 < ww[Z] < D: ex[vm[ww[Z]]] += 1
                acc[tuple(ex)] += n * c
        print(f"  orbit of {Z:4d} (size {n:3d}) done", flush=True)
    # first-order conditions: d t / d q(z) = 21 * 2^-60 * (R_red(z) - R_blue(z)) for every offset z (the 21 pairs of K_7
    # are equivalent under relabelling and translation), constant on orbits
    print("derivative per orbit, G = R_red - R_blue at the chosen point (offsets at q = 1 need G < 0, at q = 0 need G > 0):")
    ok = True
    for Z in sorted(rooted):
        Rr, Rb = evaluate(rooted[Z]["red"], xr), evaluate(rooted[Z]["blue"], xb); G = Rr - Rb
        st = "q = 1" if w[Z] == D else "q = 0" if w[Z] == 0 else "fractional"
        good = (G < 0) if w[Z] == D else (G > 0) if w[Z] == 0 else True
        ok &= good
        print(f"  orbit of {Z:4d} (size {len(orb[find(Z)]):3d}) {st:10s} G/R_red = {float(G / Rr):+.3e}  {'outward' if st != 'fractional' and good else '' if st == 'fractional' else 'NOT OUTWARD'}")
    print("every offset at 0 or 1 (the in-block density at z = 0 included) has its derivative pointing outward:", ok, flush=True)
    json.dump({str(Z): {c: [[list(k), v] for k, v in sorted(rooted[Z][c].items())] for c in rooted[Z]} for Z in rooted},
              open(os.path.join(HERE, "..", "results", "rooted_orbits.json"), "w"))
    R, B = dict(R), dict(B)
    red, blue = evaluate(R, xr), evaluate(B, xb)
    c7 = (red + blue) / Fraction(2) ** 60
    print("orbit route: exact c7 =", c7)
    print(f"  c7 * 2^20 = {float(c7 * 2**20):.15f}   bound 0.6824890253 holds: {c7 * 2**20 <= BOUND}")
    json.dump({"red": [[list(k), v] for k, v in sorted(R.items())], "blue": [[list(k), v] for k, v in sorted(B.items())]},
              open(os.path.join(HERE, "..", "results", "poly_orbit.json"), "w"))
    if len(sys.argv) > 1 and sys.argv[1] == "full":
        _, vr_, rr = run("cayley_kr", w); _, vb_, rb = run("cayley_kr", wb)
        Rf, Bf = to_poly(vr_, rr, VR), to_poly(vb_, rb, VB)
        print("full route: polynomials identical to the orbit route, term by term:", Rf == R and Bf == B)
        print("full route: exact c7 equal:", (evaluate(Rf, xr) + evaluate(Bf, xb)) / Fraction(2) ** 60 == c7)

if __name__ == "__main__":
    main()
