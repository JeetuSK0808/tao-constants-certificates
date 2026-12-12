"""compare2.py meta check2_list.out slow2.out: the C values (integers over LCM*D^2) and the Python fractions must agree exactly."""
import sys
from fractions import Fraction
bn, bd, den, T = map(int, open(sys.argv[1]).read().split())
c = {}
for line in open(sys.argv[2]):
    if line.startswith('value'):
        _, code, v = line.split(); c[int(code)] = Fraction(int(v), den)
ok = 0
for line in open(sys.argv[3]):
    code, v = line.split(); code = int(code); v = Fraction(v)
    # check2 reports M*wK - sum - T with T = ceil(b*LCM*D^2); add back the rounding of T
    cv = c[code] + Fraction(T, den) - Fraction(bn, bd)
    print(code, 'agree' if cv == v else 'DISAGREE', v)
    ok += cv == v
print('agree on %d of %d graphs' % (ok, sum(1 for _ in open(sys.argv[3]))))
