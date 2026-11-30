#!/bin/sh
# Downloads the three certificates (data only) at the commits cited in the pull requests and checks SHA-256.
set -e
mkdir -p data && cd data
curl -sSfL -o c89_w3_D24.json.gz https://raw.githubusercontent.com/emirhaninan/ramsey-multiplicity-k4/397ce2b10940fc498e69b9a0c3b8df339354cf0c/witness/c89_w3_D24.json.gz
R=https://raw.githubusercontent.com/oaslam2/c89-k4-ramsey-multiplicity/310fb8928d7012a2f2e2f658fdd5e544eaadaca8
curl -sSfL -o c89_stepgraphon_3840_D20.json.gz $R/c89_stepgraphon_3840_D20.json.gz
curl -sSfL -o automorphisms.json $R/automorphisms.json
curl -sSfL -o c89_stepgraphon_D30_round2.json.gz https://raw.githubusercontent.com/vidigoat/optimization-records/9f82508a30d74b6b3c59c6f495269bd3bf4f61e5/tao/certificates/c89/c89_stepgraphon_D30_round2.json.gz
shasum -a 256 -c ../SHA256SUMS.txt
