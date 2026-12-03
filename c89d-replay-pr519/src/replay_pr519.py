"""Exact replay of teorth/optimizationproblems PR #519 ([Pinho2026], C_89d <= 0.661372438711 * 2^-20*).
The construction is rebuilt from the three-line rule in the PR's PROOF.md (rpinho/math-certificates @ 23d9cab,
c89d/round2): on F_2^10, Q(z) = sum_i z_{2i} z_{2i+1} + (z_8 or z_9); S(z) = 1 iff all four pair XORs equal 1 - z_8;
h = Q xor S; q = 1 if h = 0, q = p = 17163/957296 if h = 1 and bits 0..7 have odd parity, q = 0 otherwise.
Nothing from that repository is executed or read by this script; p and the claimed fraction are copied from the PR.
  t(K_7) = 2^-60 * sum over (x_1..x_6) of prod_{i<j} q(x_i xor x_j) + the same with 1 - q   (x_0 = 0, blocks may repeat)
Route: linear automorphisms (bit permutations, verified class-preserving entrywise) split the offsets into orbits; the
rooted counter rooted_kr (x_1 = Z fixed, pair (0,1) unweighted; the counter that replayed #495) gives exact integer
counts by the number of fractional pairs, so one rooted run per orbit and colour gives the polynomial exactly.
Cross-check: at p = 0 this is the 0/1 switching of #495, i.e. the point (x, y, s) = (1, 1, 0) of the three-density
[Dem2026] polynomial in ../c89d-replay-pr495/results/poly_orbit.json, computed earlier with different classes.
Needs: cc -O3 -o src/rooted_kr src/rooted_kr.c -lpthread; cc -O3 -o src/cayley_kr src/cayley_kr.c -lpthread"""
import sys, os, json, subprocess, itertools, random
from fractions import Fraction
from collections import defaultdict, Counter
HERE = os.path.dirname(os.path.abspath(__file__)); TH = os.environ.get("THREADS", "4")
P519 = Fraction(17163, 957296)
CLAIM = Fraction(410772098688477720185298624471708176278037964674947754939602037671447954915921,
                 651260528778402413872494412259190680594242433907567184349108634448523080104952201216)
VH_DIFF_PREFIX = "0.000126175118990687"     # PR text: lower than #495 by this, in units of 2^-20
DEM_DIFF_PREFIX = "0.021172214128547488"    # PR text: lower than [Dem2026] by this, in units of 2^-20
D = 2                                         # weights: 2 = full, 1 = fractional, 0 = absent

def bit(z, i): return (z >> i) & 1
def h(z):
    Q = (sum(bit(z, 2 * i) & bit(z, 2 * i + 1) for i in range(4)) + (bit(z, 8) | bit(z, 9))) % 2
    S = int(all((bit(z, 2 * i) ^ bit(z, 2 * i + 1)) == 1 - bit(z, 8) for i in range(4)))
    return Q ^ S
def odd8(z): return bin(z & 255).count("1") % 2 == 1
def wred(z): return 2 if h(z) == 0 else (1 if odd8(z) else 0)

# the #495 classes (as in ../c89d-replay-pr495/src/verify.py)
def info(z):
    n1 = sum(1 for i in range(4) if bit(z, 2 * i) + bit(z, 2 * i + 1) == 1)
    n2 = sum(1 for i in range(4) if bit(z, 2 * i) == bit(z, 2 * i + 1) == 1)
    return bit(z, 8), bit(z, 9), n1, n2
def cls495(z):
    z8, z9, n1, n2 = info(z)
    if (z8 == 1 and n1 == 0 and n2 % 2 == 0) or (z8 == 0 and z9 == 1 and n1 == 4): return "F"
    if z != 0 and z8 == 0 and z9 == 0 and n1 == 0 and n2 % 2 == 0: return "W"
    if (z8 == 0 and z9 == 0 and n1 == 4) or (z8 == 1 and n1 == 0 and n2 % 2 == 1): return "C"
    return "Q0" if (n2 + (z8 | z9)) % 2 == 0 else "Q1"

def run(binary, w, extra=(), n=10, r=7, Dd=D, th=None):
    inp = f"{n} {r} {Dd}\n" + "\n".join(map(str, w)) + "\n"
    out = subprocess.run([os.path.join(HERE, binary), th or TH, *extra], input=inp, capture_output=True, text=True, check=True).stdout
    lines = out.strip().split("\n")
    vals = [int(t.split("=")[1]) for t in lines[0].split() if t[:1] == "w" and "=" in t]
    return vals, [tuple(map(int, l.split())) for l in lines[1:]]

def small_value(binary, n, r, Dd, w, extra=()):
    vals, rows = run(binary, w, extra, n, r, Dd, th="2"); s = Fraction(0)
    for row in rows:
        t = Fraction(row[3])
        for j, k in enumerate(row[:len(vals)]): t *= Fraction(vals[j], Dd) ** k
        s += t
    return s

def brute(n, r, Dd, w, Z=None):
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
    rng = random.Random(519); bad = 0
    for t in range(24):
        n = 3; r = rng.choice([4, 5, 6, 7]); Dd = rng.choice([2, 7, 957296])
        fr = [rng.randrange(1, Dd) for _ in range(rng.randint(1, min(3, Dd - 1)))]
        w = [rng.choice([Dd] + fr) if z == 0 else rng.choice([0, Dd] + fr) for z in range(2 ** n)]
        Z = rng.randrange(2 ** n)
        if t >= 16: w[0] = 0; Z = 0
        bad += small_value("cayley_kr", n, r, Dd, w) != brute(n, r, Dd, w)
        bad += small_value("rooted_kr", n, r, Dd, w, (str(Z),)) != brute(n, r, Dd, w, Z)
    return bad

def bitperm(perm):   # linear map sending bit i to bit perm[i]
    return [sum(bit(z, i) << perm[i] for i in range(10)) for z in range(1024)]

def main():
    b = selftest(); print("self-test of both counters vs brute force in exact fractions (24 random cases each):", b, "mismatches", flush=True)
    assert b == 0
    w = [wred(z) for z in range(1024)]; wb = [D - v for v in w]
    cnt = Counter(w); print("entries: hard red (incl. z = 0)", cnt[2], " fractional", cnt[1], " hard blue", cnt[0])
    assert (cnt[2], cnt[1], cnt[0]) == (496, 256, 272) and w[0] == 2
    # relation to #495: red set = 0/1 switching of #495 (W, F red; C = G blue; else red iff Q = 0); fractional set on its blue side
    sw = lambda z: cls495(z) in ("W", "F", "Q0")
    print("h = 0 set equals the #495 switching (W, F red, G blue):", all((h(z) == 0) == sw(z) for z in range(1024)))
    print("fractional offsets all on the blue side of that switching, none in G:", all(not sw(z) and cls495(z) != "C" for z in range(1024) if w[z] == 1))
    print("class sizes of #495 used here: W", sum(cls495(z) == "W" for z in range(1024)), " F", sum(cls495(z) == "F" for z in range(1024)), " G", sum(cls495(z) == "C" for z in range(1024)))
    # automorphisms (src/autos.json): the pair swaps and the swap inside pair 0, the shear z_9 += z_8, and every
    # class-preserving transvection z -> z + <a, z> v; all re-verified here as linear, bijective and class-preserving
    gens = json.load(open(os.path.join(HERE, "autos.json")))
    basis = [1 << i for i in range(10)]
    for g in gens:
        assert sorted(g) == list(range(1024)) and g[0] == 0
        assert all(g[a ^ c] == g[a] ^ g[c] for a in basis for c in range(1024))
        assert all(w[g[z]] == w[z] for z in range(1024))
    par = list(range(1024))
    def find(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    for g in gens:
        for z in range(1024): par[find(z)] = find(g[z])
    orb = defaultdict(list)
    for z in range(1024): orb[find(z)].append(z)
    print(f"{len(gens)} linear automorphisms verified entrywise; {len(orb)} orbits on F_2^10, sizes", sorted(len(v) for v in orb.values()), flush=True)
    R = defaultdict(int); B = defaultdict(int)
    cpath = os.path.join(HERE, "..", "results", "rooted_cache.json")
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    for zs in sorted(orb.values(), key=min):
        Z, size = min(zs), len(zs)
        for col, ww, acc in (("red", w, R), ("blue", wb, B)):
            if ww[Z] == 0: continue
            key = f"{col}:{Z}"
            if key not in cache:
                vals, rows = run("rooted_kr", ww, (str(Z),))
                cache[key] = [vals, rows]
                json.dump(cache, open(cpath + ".tmp", "w")); os.replace(cpath + ".tmp", cpath)
            vals, rows = cache[key]
            assert vals in ([], [1]), vals
            for row in rows:
                e = (row[0] if vals else 0) + (1 if ww[Z] == 1 else 0)
                acc[e] += size * row[3]
        print(f"  orbit of {Z:4d} (size {size:3d}, w = {w[Z]}) done", flush=True)
    print("fractional pairs | red tuples | blue tuples")
    for e in range(22):
        if R.get(e) or B.get(e): print(f"  {e:2d} | {R.get(e, 0)} | {B.get(e, 0)}")
    print("nonzero coefficients: red", sum(1 for v in R.values() if v), " blue", sum(1 for v in B.values() if v))
    json.dump({"red": {str(k): v for k, v in sorted(R.items())}, "blue": {str(k): v for k, v in sorted(B.items())}},
              open(os.path.join(HERE, "..", "results", "poly_pr519.json"), "w"), indent=1)
    t = lambda p: (sum(Fraction(c) * p ** e for e, c in R.items()) + sum(Fraction(c) * (1 - p) ** e for e, c in B.items())) / Fraction(2) ** 60
    v = t(P519)
    print("exact c7 at p = 17163/957296:", v)
    print(f"  c7 * 2^20 = {float(v * 2**20):.15f}")
    print("  equals the fraction stated in #519:", v == CLAIM)
    print("  rounded up, 0.661372438711 * 2^-20 is an upper bound:", v * 2**20 <= Fraction(661372438711, 10**12))
    # cross-check at p = 0 against the earlier three-density polynomial
    P3 = json.load(open(os.path.join(HERE, "..", "..", "c89d-replay-pr495", "results", "poly_orbit.json")))
    ev = lambda col, x: sum(Fraction(c) * x[0] ** a * x[1] ** b2 * x[2] ** e for (a, b2, e), c in P3[col])
    f3 = lambda x: (ev("red", x) + ev("blue", [1 - u for u in x])) / Fraction(2) ** 60
    print("p = 0 equals the [Dem2026] three-density polynomial of the #495 replay at (x, y, s) = (1, 1, 0):", t(Fraction(0)) == f3([Fraction(1), Fraction(1), Fraction(0)]))
    vh = f3([Fraction(496309, 500000), Fraction(1), Fraction(18003, 125000)])     # #495 point, replayed exactly before
    dem = f3([Fraction(467743, 500000), Fraction(93877, 500000), Fraction(1)])      # [Dem2026] point (G at 1)
    def dec(x, k=18):   # exact truncated decimal of a positive fraction
        ip = x.numerator // x.denominator; fr = x - ip
        return f"{ip}." + str(fr.numerator * 10 ** k // fr.denominator).zfill(k)
    for name, ref, txt in (("#495 [VH2026b]", vh, VH_DIFF_PREFIX), ("[Dem2026]", dem, DEM_DIFF_PREFIX)):
        d = (ref - v) * 2 ** 20
        print(f"lower than {name} by {dec(d)}... * 2^-20; PR text {txt}...: {dec(d).startswith(txt)}")
    print("relative improvement over #495:", f"{float((vh - v) / vh):.6e}")

if __name__ == "__main__":
    main()
