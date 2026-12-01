"""Zero-download replay of teorth/optimizationproblems#495 ([VH2026b], C_89d <= 0.6614986139 * 2^-20*).
Its construction is a point of the exact three-density polynomial in results/poly_orbit.json (from src/verify.py):
red densities x on W, y on F, s on C, where C is the 32-element set called G in #495. The values below are copied
from the text of #495; nothing from its repository is used."""
import json, os
from fractions import Fraction as Fr
from math import comb
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "..", "results", "poly_orbit.json")))
def c7(x, y, s):   # red: prod x^e, blue: prod (1 - x)^e; x_0 = 0 normalisation 2^-60
    v = [x, y, s]; t = Fr(0)
    for e, c in J["red"]: t += c * v[0] ** e[0] * v[1] ** e[1] * v[2] ** e[2]
    for e, c in J["blue"]: t += c * (1 - v[0]) ** e[0] * (1 - v[1]) ** e[1] * (1 - v[2]) ** e[2]
    return t / Fr(2) ** 60
print(f"polynomial: {len(J['red'])} red and {len(J['blue'])} blue monomials (#495 states 421 red and 400 blue coefficients)")
claim = Fr(17340789262384175766202131160955524551429761381999546842924002029216323978028668915928247117391967396260902910231148178438673,
           2 ** 157 * 5 ** 119)
v = c7(Fr(496309, 500000), Fr(1), Fr(18003, 125000))
print("#495 point (W 496309/500000, F 1, G 18003/125000): c7 * 2^20 =", f"{float(v * 2 ** 20):.15f}")
print("  equals the exact fraction stated in #495:", v == claim, "| printed bound 0.6614986139 holds:", v * 2 ** 20 <= Fr(6614986139, 10 ** 10))
corner = c7(Fr(1), Fr(1), Fr(0))
print("0/1 Cayley graph Q' (W 1, F 1, G 0): c7 * 2^60 =", corner * 2 ** 60, "| stated 738323070976:", corner * 2 ** 60 == 738323070976)
dem = c7(Fr(467743, 500000), Fr(93877, 500000), Fr(1))
print("[Dem2026] point (G at 1):", f"{float(dem * 2 ** 20):.15f}")
