"""Exact replay of the C_89c (K_6 Ramsey multiplicity) upper bounds of
teorth/optimizationproblems#410 and #412, rebuilt only from the construction text in each pull request.
No file from either claimant was downloaded or read."""
import itertools, random, subprocess, sys, os
from fractions import Fraction
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("CAYLEY_KR", os.path.join(HERE, "cayley_kr"))
THREADS = os.environ.get("THREADS", "6")

def run_counter(n, r, D, w):
    inp = f"{n} {r} {D}\n" + "\n".join(map(str, w)) + "\n"
    out = subprocess.run([BIN, THREADS], input=inp, capture_output=True, text=True, check=True).stdout
    lines = out.strip().split("\n")
    head = lines[0]
    vals = [int(tok.split("=")[1]) for tok in head.split() if tok.startswith("w") and "=" in tok]
    counts = [tuple(map(int, ln.split())) for ln in lines[1:]]
    return head, vals, counts

def density(n, r, D, w):
    """t(K_r) of the Cayley step graphon with weights w/D, as an exact Fraction."""
    head, vals, counts = run_counter(n, r, D, w)
    s = Fraction(0)
    for row in counts:
        ks, c = row[:3], row[3]
        term = Fraction(c)
        for t, k in enumerate(ks[:len(vals)]):
            term *= Fraction(vals[t], D) ** k
        s += term
    return s / (2 ** n) ** (r - 1), head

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

def self_test(trials=12):
    rng = random.Random(20261129); bad = 0
    for _ in range(trials):
        n = rng.choice([3, 4]); r = rng.choice([3, 4]) if n == 4 else rng.choice([3, 4, 5])
        D = rng.choice([7, 16, 1541])
        fr = [rng.randrange(1, D) for _ in range(rng.randint(1, 3))]
        w = [rng.choice([0, D] + fr) for _ in range(2 ** n)]
        a, _ = density(n, r, D, w); b = brute(n, r, D, w)
        bad += (a != b)
    return bad

def popc(x): return bin(x).count("1")

def q410(z):
    wa = popc(z & 0b1111); wb = popc((z >> 4) & 0b1111); wc = popc((z >> 8) & 0b11)
    if (wa + wb + wc) % 4 in (0, 3): return 32768
    if (wa, wb, wc) in {(0, 0, 1), (0, 4, 1), (4, 0, 1), (4, 4, 1)}: return 14458
    if (wa, wb, wc) == (2, 2, 2): return 4853
    return 0

def q412(z):
    bit = lambda b: (z >> b) & 1
    n1 = sum(1 for i in range(4) if bit(2 * i) + bit(2 * i + 1) == 1)
    n2 = sum(1 for i in range(4) if bit(2 * i) == bit(2 * i + 1) == 1)
    Q = (n2 + (bit(8) | bit(9))) % 2
    inF = (bit(8) == 1 and n1 == 0 and n2 % 2 == 0) or (bit(8) == 0 and bit(9) == 1 and n1 == 4)
    if Q == 0: return 0
    return 1105 if inF else 1541

def main():
    bad = self_test()
    print(f"self-test vs brute force on 12 random small Cayley graphons: {bad} mismatches")
    if bad: sys.exit(1)
    results = {}
    for name, q, D, claim in [
        ("#410", q410, 32768, Fraction(1083231255329250500234212073078539693680720094445, 2 ** 174)),
        ("#412", q412, 1541, Fraction(4757458776713226325231370030032091, 105233402846062332139835966609296457728)),
    ]:
        w = [q(z) for z in range(1024)]
        from collections import Counter
        print(f"\n{name}: value counts of q:", dict(sorted(Counter(w).items())))
        red, hr = density(10, 6, D, w)
        blue, hb = density(10, 6, D, [D - x for x in w])
        tot = red + blue
        print(" red :", hr); print(" blue:", hb)
        print(f" red  = {red}\n blue = {blue}\n total = {tot}")
        print(f" total * 2^14 = {float(tot * 2**14):.15f}")
        print(f" equals claimed fraction: {tot == claim}")
        results[name] = tot
        if name == "#412":
            # control: the closed-form polynomial stated in the PR at p = 1105/1541
            p = Fraction(1105, 1541)
            co = [931698, -439335, 332640, -48990, 31500, -8667, 3180, -960, 210, -20]
            f = sum(Fraction(c) * p ** i for i, c in enumerate(co)) / 2 ** 34
            print(f" PR's degree-9 polynomial at p=1105/1541 equals total: {f == tot}")
    # controls: one-unit changes move the value
    w = [q410(z) for z in range(1024)]; z0 = next(z for z in range(1024) if w[z] == 4853)
    w2 = [x for x in w]; 
    for z in range(1024):
        if w[z] == 4853: w2[z] = 4854
    alt = density(10, 6, 32768, w2)[0] + density(10, 6, 32768, [32768 - x for x in w2])[0]
    print(f"\ncontrol: #410 with 4853 -> 4854 changes the total: {alt != results['#410']}")
    print(f"#412 < #410: {results['#412'] < results['#410']}")

if __name__ == "__main__":
    main()
