"""zipentry.py entry.bin out csize usize crc32hex: inflate one zip member fetched by HTTP byte range (local header
plus deflate data) and check its size and CRC-32 against the zip's central directory."""
import struct, sys, zlib
d = open(sys.argv[1], 'rb').read()
sig, ver, flg, meth, mt, md, crc, csz, usz, fnl, exl = struct.unpack('<IHHHHHIIIHH', d[:30])
assert sig == 0x04034b50 and meth == 8
start = 30 + fnl + exl
csz, usz, crc = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5], 16)
raw = zlib.decompress(d[start:start + csz], -15)
assert len(raw) == usz and zlib.crc32(raw) == crc, 'size/crc mismatch'
open(sys.argv[2], 'wb').write(raw)
print(d[30:30 + fnl].decode(), len(raw), 'bytes, size and CRC-32 match the central directory')
