#!/bin/sh
# Downloads only R. Pinho's round-3 K6 certificate (data) at the pinned commit and checks its SHA-256
# (compressed and uncompressed; the same values A. Canli's #308 replay reports). No code is fetched.
set -e
mkdir -p data
curl -sfL -o data/c6_ordered_type8.cert.xz \
  https://raw.githubusercontent.com/rpinho/math-certificates/603b40c6fee0f0c8a5b6cfa2b07f6f96545fb857/c89c/round3/certificates/c6_ordered_type8.cert.xz
shasum -a 256 -c SHA256SUMS.txt
python3 -I -c "import lzma,hashlib,sys; h=hashlib.sha256(lzma.open('data/c6_ordered_type8.cert.xz').read()).hexdigest(); print('uncompressed', h); sys.exit(h!='888552bb82994a387f152d8a7816c011c2bad19f5ed98059152b6dd417ee3c94')"
