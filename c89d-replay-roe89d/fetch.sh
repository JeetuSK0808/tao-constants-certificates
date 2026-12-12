#!/bin/sh
# Downloads only data, no code:
#  1. R. Pinho's round-3 K6 certificate at the pinned commit (SHA-256 compressed and uncompressed; the same values
#     A. Canli's #308 replay reports);
#  2. certificates/g_57.json of Parczyk-Pokutta-Spiegel-Szabo (Zenodo record 6602512, CC BY 4.0), as one byte range
#     of certificates.zip (7.9 MB of 247 MB; offsets from the zip's central directory), with the SHA-256 that
#     [Roe89d] states for it.
set -e
mkdir -p data data/ppss
curl -sfL -o data/c6_ordered_type8.cert.xz \
  https://raw.githubusercontent.com/rpinho/math-certificates/603b40c6fee0f0c8a5b6cfa2b07f6f96545fb857/c89c/round3/certificates/c6_ordered_type8.cert.xz
shasum -a 256 -c SHA256SUMS.txt
python3 -I -c "import lzma,hashlib,sys; h=hashlib.sha256(lzma.open('data/c6_ordered_type8.cert.xz').read()).hexdigest(); print('uncompressed', h); sys.exit(h!='888552bb82994a387f152d8a7816c011c2bad19f5ed98059152b6dd417ee3c94')"
curl -sfL -r 89843121-97764468 -o data/ppss/g_57.entry \
  https://zenodo.org/api/records/6602512/files/certificates.zip/content
python3 -I src/zipentry.py data/ppss/g_57.entry data/ppss/g_57.json 7921248 71118686 a24bc62d
rm data/ppss/g_57.entry
echo "5d7b64c668e4be26bfeb54d7ce4899466435c3e748a5c8384a400a049b62b7ba  data/ppss/g_57.json" | shasum -a 256 -c
