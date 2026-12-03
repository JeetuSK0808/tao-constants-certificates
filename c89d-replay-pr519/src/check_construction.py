"""Compare the rule in #519's PROOF.md (rebuilt in replay_pr519.py) with the literal table the PR links,
cert/construction_c89d_r2.json of rpinho/math-certificates @ 23d9cab (downloaded separately; path given as argument,
read as data only). Usage: python3 -I src/check_construction.py <construction_c89d_r2.json>"""
import sys, json, os, hashlib
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from replay_pr519 import wred, P519
path = sys.argv[1]
print("sha256 of the downloaded file:", hashlib.sha256(open(path, "rb").read()).hexdigest())
d = json.load(open(path))
rd = [Fraction(x) for x in d["red_density"]]
ours = [{2: Fraction(1), 1: P519, 0: Fraction(0)}[wred(z)] for z in range(1024)]
print("entries in the linked table:", len(rd))
print("literal red densities equal the PROOF.md rule entrywise:", len(rd) == 1024 and rd == ours)
