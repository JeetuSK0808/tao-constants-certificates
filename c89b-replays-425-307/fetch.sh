#!/bin/sh
# Downloads the one data file used by the [Pin2026] replay and checks its SHA-256. Nothing else is fetched.
set -e
cd "$(dirname "$0")"
mkdir -p data
curl -fsSL -o data/candidate.json.gz https://raw.githubusercontent.com/rpinho/math-certificates/c88a0267d4a4c24f8f25abf5926f4429a86572b8/c89b-symmetry-break/candidate.json.gz
shasum -a 256 -c SHA256SUMS.txt
