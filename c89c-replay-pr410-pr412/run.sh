#!/bin/sh
set -e
cd "$(dirname "$0")"
clang -O3 -o src/cayley_kr src/cayley_kr.c -lpthread
python3 src/replay.py | tee results/output.txt
