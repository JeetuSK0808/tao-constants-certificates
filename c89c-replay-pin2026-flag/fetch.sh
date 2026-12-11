#!/bin/sh
# Downloads only the two K6 certificate files (data) at the pinned commit and
# checks them against the SHA-256 values stated in the certificate's PROOF.md.
# No code from that repository is fetched.
set -e
B=https://raw.githubusercontent.com/rpinho/math-certificates/0d821621bab3d3d9408015f2679b89d5d5e9b379/c89c/round2/certificates
mkdir -p data
curl -sfL -o data/c6_9.cert "$B/c6_9.cert"
curl -sfL -o data/c6_8.cert.gz "$B/c6_8.cert.gz"
shasum -a 256 -c SHA256SUMS.txt
gunzip -c data/c6_8.cert.gz | shasum -a 256 | grep -q '^bbcc572b177c0f1a5bf5a36f3be7056441f0fe160ad8e7f59b840aaf0ff199ad ' && echo "c6_8 uncompressed: OK"
