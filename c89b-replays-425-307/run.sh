#!/bin/sh
# Exact replays of [Nutz2026] and [Pin2026r3] on constants/89b.md. Needs Python 3 with numpy.
set -e
cd "$(dirname "$0")"
PY=${PY:-python3}
mkdir -p results
$PY -I -u src/k5exact.py orbits > results/nutz2026_orbits.txt
$PY -I -u src/k5exact.py direct1 > results/nutz2026_direct_one_prime.txt
$PY -I -u src/k5exact.py pin2026r3 > results/pin2026r3_direct.txt
$PY -I -u src/k5exact.py pin2026 data/candidate.json.gz > results/pin2026_direct.txt
tail -n 4 results/*.txt
