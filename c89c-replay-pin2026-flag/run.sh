#!/bin/sh
# Full replay. Needs a C compiler with __int128 and Python 3. About 6 CPU-minutes.
set -e
P=${PYTHON:-python3}
mkdir -p work results
cc -O3 -o work/classes src/classes.c
cc -O3 -o work/check src/check.c
for n in 2 7 8; do ./work/classes $n work/reps$n.txt; done | tee results/classes.txt
# controls: Goodman's K3 bound 1/4 (must hold with slack 0) and 0.26 (must fail)
for c in goodman_k3 goodman_k3_over; do
  $P -I src/prep.py tests/$c.cert work/$c.prep > /dev/null
  ./work/check work/$c.prep aug work/reps2.txt > work/$c.out || true
  $P -I src/slack.py work/$c.prep.meta work/$c.out
done | tee results/controls.txt
# second evaluator agrees exactly on random graphs and relabelings
$P -I src/prep.py data/c6_9.cert work/c6_9.prep > results/prep_c6_9.txt
./work/check work/c6_9.prep list tests/random9.txt > work/c6_9.list.out
$P -I src/slow.py data/c6_9.cert 9 tests/random9.txt > work/c6_9.slow.out
$P -I src/compare.py work/c6_9.prep.meta work/c6_9.list.out work/c6_9.slow.out | tee results/slow_vs_c_random9.txt
# the two certificates
$P -I src/prep.py data/c6_8.cert.gz work/c6_8.prep > results/prep_c6_8.txt
./work/check work/c6_8.prep aug work/reps7.txt > work/c6_8.out
$P -I src/slack.py work/c6_8.prep.meta work/c6_8.out | tee results/c6_8_order8.txt
for p in 0 1 2 3; do ./work/check work/c6_9.prep aug work/reps8.txt $p 4 > work/c6_9.part$p.out & done; wait
cat work/c6_9.part*.out > work/c6_9.out
$P -I src/combine.py work/c6_9.prep.meta work/c6_9.out | tee results/c6_9_order9.txt
