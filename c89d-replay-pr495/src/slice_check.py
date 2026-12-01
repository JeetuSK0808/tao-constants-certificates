"""Cross-check of the orbit route against a different counter. Setting the new class C back to q = 1 (s = 1) in the
3-variable orbit polynomial (results/poly_orbit.json, from rooted_kr) must give exactly the [Dem2026] polynomial
in (x, y) that cayley_kr counted with no symmetry reduction in the c89d replay (../c89d-replay-dem2026)."""
import json, os, re
from math import comb
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
def combine(red, blue, nv):   # red: prod x_i^e_i, blue: prod (1 - x_i)^e_i -> one polynomial in the red densities
    P = defaultdict(int)
    for e, c in red: P[tuple(e)] += c
    for e, c in blue:
        terms = [((), c)]
        for a in e:
            terms = [(k + (i,), v * comb(a, i) * (-1) ** i) for k, v in terms for i in range(a + 1)]
        for k, v in terms: P[k] += v
    return {k: v for k, v in P.items() if v}
J = json.load(open(os.path.join(HERE, "..", "results", "poly_orbit.json")))
P3 = combine(J["red"], J["blue"], 3)
S = defaultdict(int)
for (i, j, k), c in P3.items(): S[(i, j)] += c
S = {k: v for k, v in S.items() if v}
R = []; B = []
for ln in open(os.path.join(HERE, "..", "..", "c89d-replay-dem2026", "results", "poly_terms.txt")):
    m = re.match(r"([RB]) \((\d+), (\d+)\) (\d+)", ln)
    if m: (R if m[1] == "R" else B).append(([int(m[2]), int(m[3])], int(m[4])))
P2 = combine(R, B, 2)
print(f"orbit polynomial in (x, y, s): {len(P3)} nonzero monomials")
print(f"at s = 1: {len(S)} monomials; cayley_kr [Dem2026] polynomial: {len(P2)} monomials")
print("identical term by term:", S == P2)
