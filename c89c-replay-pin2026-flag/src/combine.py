"""combine.py: merge the parts of check.c's order-9 run and print the exact
minimum slack p_k(H) - a(H) - b, the total graph count, the number of failures,
and the certified value b + min slack.  Usage: combine.py prep.meta parts.out"""
import sys
from fractions import Fraction
bn, bd, den, T = map(int, open(sys.argv[1]).read().split())
g = neg = 0
best = None
for line in open(sys.argv[2]):
    if not line.startswith("graphs "):
        continue
    w = line.split()
    g += int(w[1]); neg += int(w[3])
    v = int(w[5])
    if best is None or v < best[0]:
        best = (v, w[-1])
s = Fraction(best[0] + T, den) - Fraction(bn, bd)
print("graphs checked: %d (12346 eight-vertex classes x 256 neighbourhoods)" % g)
print("graphs with p_k - a < b: %d" % neg)
print("b = %d/%d" % (bn, bd))
print("min slack p_k(H) - a(H) - b = %s = %.10e, at graph code %s" % (s, float(s), best[1]))
print("so p_k(H) - a(H) >= %s = %.18f for every H" % (Fraction(bn, bd) + s, float(Fraction(bn, bd) + s)))
