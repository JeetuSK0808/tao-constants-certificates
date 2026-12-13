"""cascade.py: exact check of the 89d deduction of [Eri89d2026] (PR #753) from four certificate values.

Uses only the scalar bounds L = cert_num/cert_den of four certificates (taken as given here; their
pointwise check is separate) and the lemmas, checked by hand:
  F_{6,7}(1) >= inf_t [ t^6 F_{5,7}(t) + (1-t)^6 F_{6,6}(1-t) ],   C_89d >= F_{6,7}(1) / 2^6,
  F concave, nondecreasing, F(0)=0  =>  F(u) >= (u/b) F(b) for u <= b,  F(u) >= F(b) for u >= b.
On each piece the bound is g(t) = a t^7 + c (1-t)^m, convex on [0,1], so g >= its tangent at any t0,
and the minimum over [lo,hi] is at least min(tangent(lo), tangent(hi)). All arithmetic is exact.
Usage: cascade.py cert_F57_g1.json cert_F66_b050.json cert_F66_b045.json cert_F66_b035.json
"""
import sys, json
from fractions import Fraction as Fr

def L(fn, name):
    c = json.load(open(fn))
    assert c['name'] == name, (fn, c['name'])
    return Fr(int(c['cert_num']), int(c['cert_den']))

F57, F66h, F66n, F66s = (L(f, n) for f, n in zip(sys.argv[1:5], ['F57_g1', 'F66_b050', 'F66_b045', 'F66_b035']))
stated = dict(L57=Fr(14554831, 10**12), L66h=Fr(13070026, 10**12), L66n=Fr(12180654, 10**12), L66s=Fr(10146520, 10**12))
for k, exact in zip(stated, (F57, F66h, F66n, F66s)):
    print('%s  certificate %s = %.10e  stated %s  certificate >= stated: %s' % (k, exact, float(exact), stated[k], exact >= stated[k]))
    assert exact >= stated[k]

def pieces(a, h, n, s):
    # (lo, hi, coefficient of t^7, coefficient c, exponent m, why, t0 used in the paper)
    return [
        (Fr(0), Fr(1, 2), a, h, 6, '1-t >= 1/2: F66 >= F66(1/2)', Fr(1, 2)),
        (Fr(1, 2), Fr(267, 500), a, 2 * h, 7, '1-t <= 1/2: chord, F66 >= 2(1-t) F66(1/2)', Fr(524378394, 10**9)),
        (Fr(267, 500), Fr(11, 20), a, n, 6, '1-t >= 9/20: F66 >= F66(9/20)', Fr(267, 500)),
        (Fr(11, 20), Fr(13, 20), a, s, 6, '1-t >= 7/20: F66 >= F66(7/20)', Fr(11, 20)),
        (Fr(13, 20), Fr(1), a, Fr(20, 7) * s, 7, '1-t <= 7/20: chord, F66 >= (20/7)(1-t) F66(7/20)', Fr(13, 20)),
    ]

def g(a, c, m, t):  return a * t**7 + c * (1 - t)**m
def dg(a, c, m, t): return 7 * a * t**6 - m * c * (1 - t)**(m - 1)

def tangent_min(a, c, m, lo, hi, t0):
    v, d = g(a, c, m, t0), dg(a, c, m, t0)
    return min(v + d * (lo - t0), v + d * (hi - t0))

for label, vals in (('stated inputs', tuple(stated.values())), ('certificate values', (F57, F66h, F66n, F66s))):
    print('\n== %s' % label)
    worst = None
    for lo, hi, a, c, m, why, t0 in pieces(*vals):
        tm = tangent_min(a, c, m, lo, hi, t0)
        print('[%s, %s]  %-48s tangent at %s: min >= %.10e' % (lo, hi, why, t0, float(tm)))
        worst = tm if worst is None or tm < worst else worst
    F67 = worst
    print('F67 >= %.10e   target 30260485/10^14 = %.10e   holds: %s' % (float(F67), 30260485e-14, F67 >= Fr(30260485, 10**14)))
    C = F67 / 64
    print('C89d >= F67/64 = %.10e   stated 47282007/10^16   holds: %s' % (float(C), C >= Fr(47282007, 10**16)))
    if label == 'stated inputs':
        assert F67 >= Fr(30260485, 10**14) and C >= Fr(47282007, 10**16)
