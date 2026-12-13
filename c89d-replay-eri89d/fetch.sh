#!/bin/sh
# Download the inputs (not committed) at the pinned commit and check them against results/downloaded_sha256.txt.
set -e
B=https://raw.githubusercontent.com/lluiseriksson/ramsey-k7-flag-cascade/dc9778a20f79ed56660affa17f30a622a7f49683
mkdir -p data/certificates
for f in cert_B6_R6free cert_F37 cert_F47 cert_F57_g05 cert_F57_g0534 cert_F57_g1 cert_F57_g2 cert_F66_b035 cert_F66_b045 \
         cert_F66_b050 cert_F66_b060 cert_F67_nbhd cert_c6_n7 exact_q_summary verification_manifest; do
  curl -sSfL -o data/certificates/$f.json $B/certificates/$f.json
done
curl -sSfL -o data/n7_flag_tables.txt $B/data/n7_flag_tables.txt
cd data && shasum -a 256 -c ../results/downloaded_sha256.txt
