"""Exact replay of the C_89d (K_7 Ramsey multiplicity) upper bound 0.6825446529 * 2^-20* of [Dem2026]
(teorth/optimizationproblems, constants/89d.md, merged in #462), rebuilt only from the construction text on the
constant page. No file from the claimant's repository was downloaded or read.
The counter returns the number of ordered tuples by fractional-class counts, so the result is the exact
polynomial in the two fractional densities; the page's density pair is then substituted."""
import itertools, random, subprocess, sys, os
from fractions import Fraction
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("CAYLEY_KR", os.path.join(HERE, "cayley_kr"))
THREADS = os.environ.get("THREADS", "4")

def run_counter(n, r, D, w):
    inp = f"{n} {r} {D}\n" + "\n".join(map(str, w)) + "\n"
    out = subprocess.run([BIN, THREADS], input=inp, capture_output=True, text=True, check=True).stdout
    lines = out.strip().split("\n")
    vals = [int(tok.split("=")[1]) for tok in lines[0].split() if tok.startswith("w") and "=" in tok]
    return lines[0], vals, [tuple(map(int, ln.split())) for ln in lines[1:]]

def poly(n, r, D, w):
    """{(values, exponents): count}: t(K_r) = sum count * prod (v/D)^k / 2^(n(r-1))."""
    head, vals, counts = run_counter(n, r, D, w)
    return head, vals, [(row[:len(vals)], row[3]) for row in counts]

def evaluate(n, r, vals, terms, x):
    """x: list of Fractions substituted for the class densities vals[t]/D."""
    s = Fraction(0)
    for ks, c in terms:
        t = Fraction(c)
        for j, k in enumerate(ks): t *= x[j] ** k
        s += t
    return s / (2 ** n) ** (r - 1)

def density(n, r, D, w):
    head, vals, terms = poly(n, r, D, w)
    return evaluate(n, r, vals, terms, [Fraction(v, D) for v in vals]), head

def brute(n, r, D, w):
    m = 2 ** n; s = Fraction(0)
    for xs in itertools.product(range(m), repeat=r - 1):
        v = (0,) + xs; p = Fraction(1)
        for i in range(r):
            for j in range(i + 1, r):
                p *= Fraction(w[v[i] ^ v[j]], D)
                if p == 0: break
            if p == 0: break
        s += p
    return s / m ** (r - 1)

def self_test(trials=10):
    rng = random.Random(20261130); bad = 0
    for t in range(trials):
        n = 3; r = 7 if t < 3 else rng.choice([4, 5, 6])
        D = rng.choice([7, 16, 500000])
        fr = [rng.randrange(1, D) for _ in range(rng.randint(1, 2))]
        w = [rng.choice([D, D] + fr) if z == 0 else rng.choice([0, D] + fr) for z in range(2 ** n)]
        bad += density(n, r, D, w)[0] != brute(n, r, D, w)
    return bad

def popc(x): return bin(x).count("1")

def classes(z):
    bit = lambda b: (z >> b) & 1
    n1 = sum(1 for i in range(4) if bit(2 * i) + bit(2 * i + 1) == 1)
    n2 = sum(1 for i in range(4) if bit(2 * i) == bit(2 * i + 1) == 1)
    Q = (n2 + (bit(8) | bit(9))) % 2
    inF = (bit(8) == 1 and n1 == 0 and n2 % 2 == 0) or (bit(8) == 0 and bit(9) == 1 and n1 == 4)
    inW = z != 0 and bit(8) == 0 and bit(9) == 0 and n1 == 0 and n2 % 2 == 0
    return Q, inF, inW

def q89d(z, D, pF, pW):
    Q, inF, inW = classes(z)
    if inF: assert Q == 1; return pF
    if inW: assert Q == 0; return pW
    return D if Q == 0 else 0

def main():
    bad = self_test()
    print(f"self-test vs brute force on 10 random small Cayley graphons (3 of them K_7): {bad} mismatches", flush=True)
    if bad: sys.exit(1)
    D, pF, pW = 500000, 93877, 467743
    cl = [classes(z) for z in range(1024)]
    print("zeros of Q incl. 0:", sum(1 for c in cl if c[0] == 0), "| |F| =", sum(c[1] for c in cl), "| |W \\ 0| =", sum(c[2] for c in cl))
    w = [q89d(z, D, pF, pW) for z in range(1024)]
    print("value counts of q:", dict(sorted(Counter(w).items())), flush=True)
    hr, vr, tr = poly(10, 7, D, w); print(" red :", hr, flush=True)
    hb, vb, tb = poly(10, 7, D, [D - x for x in w]); print(" blue:", hb, flush=True)
    red = evaluate(10, 7, vr, tr, [Fraction(v, D) for v in vr]); blue = evaluate(10, 7, vb, tb, [Fraction(v, D) for v in vb])
    tot = red + blue
    n = 17892498547396301571433305579749092102520027990047780351849883673706825992735643221635982037755183738424912302444299812642873
    claim = Fraction(n, 2 ** 157 * 5 ** 119)
    print(f" total = {tot}\n total * 2^20 = {float(tot * 2**20):.15f}\n equals the page's exact value: {tot == claim}")
    print(f" red terms {len(tr)}, blue terms {len(tb)}")
    with open(os.path.join(HERE, "..", "results", "poly_terms.txt"), "w") as f:
        f.write(f"red vals {vr}\n"); [f.write(f"R {ks} {c}\n") for ks, c in tr]
        f.write(f"blue vals {vb}\n"); [f.write(f"B {ks} {c}\n") for ks, c in tb]

if __name__ == "__main__":
    main()
