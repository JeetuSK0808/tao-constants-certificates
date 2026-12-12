#!/bin/sh
# Full replay: the K6 input, the five/seven-clique certificate, and the rational deduction.
# Needs a C compiler with __int128 and Python 3. Roughly half an hour in all, most of it prep2.py and slow2.py.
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
$P -I src/controls2.py data/c6_ordered_type8.cert.xz work/controls 112016854832021/56000000000000000000000000
for c in b_plus_slack b_plus_slack_eps scaled100 block_101; do
  $P -I src/prep2.py work/controls/$c.cert work/controls/$c.prep > /dev/null
  ./work/check2 work/controls/$c.prep all work/reps8.txt > work/controls/$c.out || true
  $P -I src/slack.py work/controls/$c.prep.meta work/controls/$c.out | sed "s/^/$c: /"
done | tee results/controls.txt
# the five/seven-clique certificate of [Roe89d], rebuilt from the PPSS g_{5,7} flag vectors (fetch.sh)
OBJ="ind5:1,clq7:982563/10000"
mkdir -p work/controls57
$P -I src/ppss57.py data/ppss/g_57.json work/f57.cert | tee results/f57_build.txt
$P -I src/prep2.py work/f57.cert work/f57.prep "$OBJ" > results/prep_f57.txt
./work/check2 work/f57.prep all work/reps8.txt > work/f57.out
./work/check2 work/f57.prep aug work/reps7.txt > work/f57.aug.out
{ $P -I src/slack.py work/f57.prep.meta work/f57.out; cat work/f57.out; echo "cross-check over 1044 x 128 augmented hosts:"; $P -I src/slack.py work/f57.prep.meta work/f57.aug.out; cat work/f57.aug.out; } | tee results/f57_order8.txt
./work/check2 work/f57.prep sum work/reps8.txt > work/f57.sum.out
$P -I -c 'import sys; from fractions import Fraction as F; t = open(sys.argv[1]).read().split(); i = t.index("sum_slack_num"); print("sum of the excess over the 12346 class representatives, times 8! 10^14:", F(int(t[i+1]), int(t[i+3])) * 40320 * 10**14)' work/f57.sum.out | tee results/f57_sum.txt
./work/check2 work/f57.prep list tests/sample8_f57.txt > work/f57.list.out
$P -I src/slow2.py work/f57.cert tests/sample8_f57.txt "$OBJ" > work/f57.slow.out
$P -I src/compare2.py work/f57.prep.meta work/f57.list.out work/f57.slow.out | tee results/f57_slow2_vs_check2.txt
$P -I src/controls2.py work/f57.cert work/controls57 33269/1400000000000000
for c in b_plus_slack b_plus_slack_eps scaled100 block_101; do
  $P -I src/prep2.py work/controls57/$c.cert work/controls57/$c.prep "$OBJ" > /dev/null
  ./work/check2 work/controls57/$c.prep all work/reps8.txt > work/controls57/$c.out || true
  $P -I src/slack.py work/controls57/$c.prep.meta work/controls57/$c.out | sed "s/^/$c: /"
done | tee results/f57_controls.txt
# the rational deduction F_{5,7}, F_{6,6} -> F_{6,7} -> F_{7,7}
$P -I src/deduce.py | tee results/deduce.txt
