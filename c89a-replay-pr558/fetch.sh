#!/bin/sh
# Downloads the #558 certificate (data only) at the commit cited in the pull request and checks SHA-256.
# automorphisms.json is byte-identical to the [Asl2026] file used in ../c89a-replays-397-402-270 (same SHA-256).
set -e
mkdir -p data && cd data
R=https://raw.githubusercontent.com/abdulrahimiqbal/rsi-library/7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98/examples/erdos_c89a
curl -sSfL -o c89_stepgraphon_3840_D20.json.gz $R/c89_stepgraphon_3840_D20.json.gz
curl -sSfL -o automorphisms.json $R/automorphisms.json
shasum -a 256 -c ../SHA256SUMS.txt
