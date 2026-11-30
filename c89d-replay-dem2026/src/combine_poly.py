"""Expand the red and blue count polynomials from results/poly_terms.txt into one polynomial in
x = q on W and y = q on F (red densities), and count its nonzero monomials. The page states 182."""
import sys, os, re
from math import comb
from collections import defaultdict
path = sys.argv[1]
red_vals = blue_vals = None; R = []; B = []
for ln in open(path):
    if ln.startswith("red vals"): red_vals = eval(ln.split("vals")[1])
    elif ln.startswith("blue vals"): blue_vals = eval(ln.split("vals")[1])
    else:
        m = re.match(r"([RB]) \((\d+), (\d+)\) (\d+)", ln)
        if m: (R if m[1] == "R" else B).append(((int(m[2]), int(m[3])), int(m[4])))
D = 500000
assert red_vals == [467743, 93877] and blue_vals == [D - 467743, D - 93877], (red_vals, blue_vals)
P = defaultdict(int)
for (a, b), c in R: P[(a, b)] += c                      # red: x^a y^b
for (a, b), c in B:                                     # blue: (1-x)^a (1-y)^b
    for i in range(a + 1):
        for j in range(b + 1):
            P[(i, j)] += c * comb(a, i) * comb(b, j) * (-1) ** (i + j)
nz = {k: v for k, v in P.items() if v}
print(f"red monomials {len(R)}, blue monomials {len(B)}, combined nonzero monomials in (x, y): {len(nz)}")
print(f"max degree: x {max(k[0] for k in nz)}, y {max(k[1] for k in nz)}, total {max(sum(k) for k in nz)}")
