"""slack.py: turn check.c's minimum (left side minus T) into the exact minimum
slack p_k(H) - a(H) - b as a reduced fraction.  Usage: slack.py prep.meta check.out"""
import sys
from fractions import Fraction
bn, bd, den, T = map(int, open(sys.argv[1]).read().split())
line = [l for l in open(sys.argv[2]) if l.startswith("graphs ")][-1].split()
g, neg, m = int(line[1]), int(line[3]), int(line[5])
left = m + T
slack = Fraction(left, den) - Fraction(bn, bd)
print("graphs %d, negative %d, min slack %s = %.6e" % (g, neg, slack, float(slack)))
