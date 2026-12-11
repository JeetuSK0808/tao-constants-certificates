"""compare.py: check that check.c (list mode) and slow.py give the same exact
value p_k(H) - a(H) - b on every test graph, and that the last five graphs
(one graph and four relabelings of it) all give the same value.
Usage: compare.py prep.meta check_list.out slow.out"""
import sys
from fractions import Fraction
bn, bd, den, T = map(int, open(sys.argv[1]).read().split())
c = {}
for l in open(sys.argv[2]):
    if l.startswith("value"):
        _, code, v = l.split()
        c[int(code)] = Fraction(int(v) + T, den) - Fraction(bn, bd)
vals = []
for l in open(sys.argv[3]):
    code, v = l.split()
    v = Fraction(v)
    assert c[int(code)] == v, (code, c[int(code)], v)
    vals.append(v)
assert len(set(vals[-5:])) == 1
print("check.c and slow.py agree exactly on %d graphs; a graph and 4 relabelings give one value" % len(vals))
