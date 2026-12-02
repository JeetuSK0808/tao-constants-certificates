"""Brute-force self-test of matrix_kr: random symmetric class matrices (diagonal -1, 0 or a class),
rooted ordered tuples counted directly, compared tally by tally."""
import random, subprocess, os, itertools, sys
from collections import Counter
EXE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'matrix_kr')
def brute(n, r, F, c):
    cnt = Counter()
    for xs in itertools.product(range(n), repeat=r - 1):
        x = (0,) + xs; k = [0] * 4; ok = True
        for i in range(r):
            for j in range(i + 1, r):
                t = c[x[i]][x[j]]
                if t < 0: ok = False; break
                if t > 0: k[t] += 1
            if not ok: break
        if ok: cnt[(k[1], k[2], k[3])] += 1
    return cnt
def run(n, r, F, c, threads=2):
    inp = f'{n} {r} {F}\n' + '\n'.join(' '.join(map(str, row)) for row in c) + '\n'
    out = subprocess.run([EXE, str(threads)], input=inp, capture_output=True, text=True, check=True).stdout
    cnt = Counter()
    for line in out.splitlines():
        if line.startswith('#'): continue
        a, b, e, v = map(int, line.split()); cnt[(a, b, e)] = v
    return cnt
if __name__ == '__main__':
    rng = random.Random(504); bad = 0; cases = 0
    for case in range(30):
        n = rng.randint(5, 9); r = rng.choice([3, 4, 5, 6]) if n <= 8 else rng.choice([3, 4, 5]); F = rng.randint(0, 3)
        c = [[None] * n for _ in range(n)]
        for x in range(n):
            for y in range(x, n):
                if x == y: v = rng.choice([-1, 0] + list(range(1, F + 1)))
                else: v = rng.choice([-1, -1, 0, 0] + list(range(1, F + 1)))
                c[x][y] = c[y][x] = v
        cases += 1
        if run(n, r, F, c) != brute(n, r, F, c): bad += 1; print('MISMATCH', n, r, F)
    print(f'matrix_kr vs brute force, {cases} random cases (n 5..9, r 3..6, 0..3 fractional classes, diagonal -1, 0 or a class): {bad} mismatches')
    sys.exit(1 if bad else 0)
