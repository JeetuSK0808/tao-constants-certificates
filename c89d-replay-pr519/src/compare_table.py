"""Compare our counts (results/poly_pr519.json) with the table in #519's PROOF.md (downloaded; path as argument, read as text)."""
import sys, json, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
ours = json.load(open(os.path.join(HERE, "..", "results", "poly_pr519.json")))
rows = re.findall(r"^\|\s*(\d+)\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|\s*$", open(sys.argv[1]).read(), re.M)
theirs_r = {int(e): int(r) for e, r, b in rows}; theirs_b = {int(e): int(b) for e, r, b in rows if int(b)}
print("rows read from PROOF.md:", len(rows))
print("red counts equal ours for e = 0..12:", theirs_r == {int(k): v for k, v in ours["red"].items()})
print("blue counts equal ours (nonzero at e = 0, 6, 10, 12):", theirs_b == {int(k): v for k, v in ours["blue"].items() if v})
