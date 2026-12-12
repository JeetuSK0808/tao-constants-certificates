"""controls2.py cert outdir slack: write control certificates derived from a certificate whose minimum slack is
the given fraction (e.g. 112016854832021/56000000000000000000000000 for the round-3 C6 certificate).
  b_plus_slack     b raised by exactly the stated minimum slack: must hold with minimum 0
  b_plus_slack_eps b raised by the slack plus 10^-30: must fail
  scaled100        every L entry x100 and D x100 (the same certificate): must give the same minimum
  block_101        as scaled100, but one six-root block x101 instead of x100: must fail somewhere"""
import sys, os
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from certparse import parse
C = parse(sys.argv[1]); out = sys.argv[2]
slack = Fraction(sys.argv[3])


def write(path, b, D, scale):
    with open(path, 'w') as fh:
        fh.write('%d %d %d %d %d %d -2\n' % (C['n'], C['k'], D, C['B'], b.numerator, b.denominator))
        for i, bl in enumerate(C['blocks']):
            s = scale(i)
            fh.write('%d %d %d %d %d %d %d\n' % (bl['t'], bl['m'], bl['type'], bl['d'], bl['h'], bl['mode'], bl['colour']))
            fh.write(' '.join(map(str, bl['flags'])) + '\n')
            for r in bl['L']:
                fh.write(' '.join(str(x * s) for x in r) + '\n')


b = Fraction(C['bn'], C['bd'])
write(os.path.join(out, 'b_plus_slack.cert'), b + slack, C['D'], lambda i: 1)
write(os.path.join(out, 'b_plus_slack_eps.cert'), b + slack + Fraction(1, 10**30), C['D'], lambda i: 1)
write(os.path.join(out, 'scaled100.cert'), b, C['D'] * 100, lambda i: 100)
target = next(i for i, bl in enumerate(C['blocks']) if bl['t'] == 6 and bl['h'] > 0 and any(any(r) for r in bl['L']))
write(os.path.join(out, 'block_101.cert'), b, C['D'] * 100, lambda i: 101 if i == target else 100)
print('block_101 perturbs block %d (t=6, type %d, colour %d)' % (target, C['blocks'][target]['type'], C['blocks'][target]['colour']))
