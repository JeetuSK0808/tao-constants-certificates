"""deduce.py: the rational steps of [Roe89d] after the two finite certificates, checked with exact integers.
Inputs: F_{5,7} >= a = L/gamma (gamma = 982563/10^4, L = 19779979/10^11) and F_{6,6} >= b (round-3 C6 certificate).
Neighbourhood lemma (README of [Roe89d]): F_{k,l} >= min_t a t^m + b (1-t)^m with m = max(k,l) = 7 here.
For every t in [0,1], Hoelder with exponents 7 and 7/6 on (a^(1/7) t, b^(1/7) (1-t)) and (a^(-1/7), b^(-1/7)) gives
    a t^7 + b (1-t)^7 >= (a^(-1/6) + b^(-1/6))^(-6),
so it suffices that a^(-1/6) + b^(-1/6) <= c^(-1/6) for the claimed c. Sixth roots are bracketed by integer bisection
(x = X/10^40 with X^6 * a >= 10^240 for an upper bound, X^6 * c <= 10^240 for a lower bound)."""
from fractions import Fraction as F

gamma, L = F(982563, 10**4), F(19779979, 10**11)
a = L / gamma
b = F(8280981029, 250000000000000)
c67 = F(108516174651, 10**18)
final = F(42389, 25 * 10**12)
assert a == F(19779979, 9825630000000), a
S = 10**40


def root6_inv(q, upper):
    """bracket q^(-1/6) at scale S: least X with (X/S)^6 * q >= 1 (upper) or greatest X with (X/S)^6 * q <= 1."""
    lo, hi = 0, 10**60
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if F(mid**6) * q >= S**6:
            hi = mid
        else:
            lo = mid
    return hi if upper else lo


xa, xb = root6_inv(a, True), root6_inv(b, True)
wc = root6_inv(c67, False)
print('a = F_{5,7} input  = %s = %.15e' % (a, float(a)))
print('b = F_{6,6} input  = %s = %.15e' % (b, float(b)))
print('a^(-1/6) + b^(-1/6) <= %.20f' % ((xa + xb) / S))
print('c67^(-1/6)          >= %.20f' % (wc / S))
assert xa + xb <= wc, 'F_{6,7} >= c67 does not follow'
print('F_{6,7} >= %s = %.12e  follows' % (c67, float(c67)))
# best value of the closed form, for the margin
lo = root6_inv(a, False) + root6_inv(b, False)
print('closed form (a^(-1/6)+b^(-1/6))^(-6) <= %.15e' % float(F(S, lo) ** 6))
# diagonal step: F_{7,7} >= min_t c (t^7 + (1-t)^7) = c / 64 (Hoelder again, equality at t = 1/2)
d = c67 / 64
print('F_{7,7} >= c67/64 = %s = %.15e' % (d, float(d)))
assert d >= final
print('>= stated %s = %.6e: OK (margin %.3e)' % (final, float(final), float(d - final)))
