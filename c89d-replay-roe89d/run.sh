#!/bin/sh
# Full replay of the K6 input and the rational deduction. Needs a C compiler with __int128 and Python 3.
# About 4 CPU-minutes for the main check (prep 2 min, check 20 s) plus ~10 min for the controls and slow2.
set -e
P=${PYTHON:-python3}
mkdir -p work work/controls results
cc -O3 -o work/classes src/classes.c
cc -O3 -o work/check2 src/check2.c
for n in 2 7 8; do ./work/classes $n work/reps$n.txt; done | tee results/classes.txt
# regression: the round-2 order-8 certificate through the new code path (needs ../c89c-replay-pin2026-flag/data)
if [ -f ../c89c-replay-pin2026-flag/data/c6_8.cert.gz ]; then
  $P -I src/prep2.py ../c89c-replay-pin2026-flag/data/c6_8.cert.gz work/r2_c6_8.prep > /dev/null
  ./work/check2 work/r2_c6_8.prep aug work/reps7.txt > work/r2_c6_8.out
  $P -I src/slack.py work/r2_c6_8.prep.meta work/r2_c6_8.out | sed 's/^/round-2 c6_8 via check2: /' | tee results/regression_round2.txt
fi
# the round-3 certificate on every graph with 8 vertices (12346 classes, complete by classes.c)
$P -I src/prep2.py data/c6_ordered_type8.cert.xz work/c6r3.prep > results/prep_c6r3.txt
./work/check2 work/c6r3.prep all work/reps8.txt > work/c6r3.out
./work/check2 work/c6r3.prep aug work/reps7.txt > work/c6r3.aug.out
{ $P -I src/slack.py work/c6r3.prep.meta work/c6r3.out; cat work/c6r3.out; echo "cross-check over 1044 x 128 augmented hosts:"; $P -I src/slack.py work/c6r3.prep.meta work/c6r3.aug.out; cat work/c6r3.aug.out; } | tee results/c6r3_order8.txt
# second evaluator on 9 hosts (minimizer, complement, empty, complete, 4 random, a relabeling of the minimizer)
./work/check2 work/c6r3.prep list tests/sample8.txt > work/c6r3.list.out
$P -I src/slow2.py data/c6_ordered_type8.cert.xz tests/sample8.txt > work/c6r3.slow.out
$P -I src/compare2.py work/c6r3.prep.meta work/c6r3.list.out work/c6r3.slow.out | tee results/slow2_vs_check2.txt
# controls
$P -I src/controls2.py data/c6_ordered_type8.cert.xz work/controls
for c in b_plus_slack b_plus_slack_eps scaled100 block_101; do
  $P -I src/prep2.py work/controls/$c.cert work/controls/$c.prep > /dev/null
  ./work/check2 work/controls/$c.prep all work/reps8.txt > work/controls/$c.out || true
  $P -I src/slack.py work/controls/$c.prep.meta work/controls/$c.out | sed "s/^/$c: /"
done | tee results/controls.txt
# the rational deduction F_{5,7}, F_{6,6} -> F_{6,7} -> F_{7,7}
$P -I src/deduce.py | tee results/deduce.txt
