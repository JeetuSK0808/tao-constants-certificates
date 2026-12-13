#!/bin/sh
# Replay of the N=7 certificates and the 89d deduction of [Eri89d2026] (teorth/optimizationproblems PR #753).
# Needs a C compiler and Python 3 (no packages). About half a minute. Run fetch.sh first.
set -e
P=${PYTHON:-python3}
D=data/certificates
mkdir -p work work/controls results
(cd data && shasum -a 256 -c ../results/downloaded_sha256.txt) > /dev/null
$P -I src/manifest_check.py data | tee results/manifest_check.txt
cc -O3 -o work/classes src/classes.c
./work/classes 7 work/reps7.txt | tee results/classes.txt
# naming only: their graph/type/flag numbering, recovered by matching our own flag counts to their table
$P -I src/align.py work/reps7.txt data/n7_flag_tables.txt results/alignment.json | tee results/alignment.txt
# the twelve certificates without a multiplier, on all 1044 graphs, with our own counts
$P -I src/check7.py work/reps7.txt align=results/alignment.json $D/cert_F57_g1.json $D/cert_F66_b050.json \
  $D/cert_F66_b045.json $D/cert_F66_b035.json $D/cert_F57_g05.json $D/cert_F57_g0534.json $D/cert_F57_g2.json \
  $D/cert_F66_b060.json $D/cert_c6_n7.json $D/cert_B6_R6free.json $D/cert_F37.json $D/cert_F47.json \
  | sed 's/ conv=align=results\/alignment.json//' | tee results/certificates.txt
# controls (each must fail)
W=work/controls
$P -I src/make_controls.py results/alignment.json $D/cert_F57_g1.json $W > /dev/null
{ $P -I src/check7.py work/reps7.txt align=$W/align_colour.json $D/cert_F57_g1.json | sed 's/conv=[^ ]*/[colours swapped]/'
  $P -I src/check7.py work/reps7.txt align=$W/align_swap.json $D/cert_F57_g1.json | sed 's/conv=[^ ]*/[two flags of block (5,0) swapped]/'
  $P -I src/check7.py work/reps7.txt align=results/alignment.json $W/cert_scale.json | sed 's/conv=[^ ]*/[block (5,0) R scaled by 101\/100]/'
  $P -I src/check7.py work/reps7.txt align=results/alignment.json $W/cert_raise.json | sed 's/conv=[^ ]*/[L raised by 1e-30]/'
} | tee results/controls.txt
# the deduction from the four certificate values
$P -I src/cascade.py $D/cert_F57_g1.json $D/cert_F66_b050.json $D/cert_F66_b045.json $D/cert_F66_b035.json | tee results/cascade.txt
