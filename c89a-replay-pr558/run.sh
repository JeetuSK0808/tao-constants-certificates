#!/bin/sh
# Needs numpy (set PY to a Python that has it). Run ./fetch.sh first. src/k4exact.py is byte-identical to ../c89a-replays-397-402-270/src/k4exact.py.
set -e
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PY:-python3}
$PY -I -u src/k4exact.py data/c89_stepgraphon_3840_D20.json.gz orbits auts=data/automorphisms.json workers=2 \
  3402599865074642607619208992710681433031188189/112897522567561279654024573755282330124025856000 0.0301388356 > results/pr558_orbits.txt
