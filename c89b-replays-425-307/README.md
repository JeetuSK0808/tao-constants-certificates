# Independent exact replays of two C_89b (K_5) upper bounds: [Nutz2026] and [Pin2026r3]

Targets on teorth/optimizationproblems `constants/89b.md`:

| Row | Claim | Came in | Definition used (no certificate file) | SHA-256 of the definition source |
| --- | --- | --- | --- | --- |
| [Nutz2026] | 62996970773869175491/38208246329257435856896 < 0.001648779435* | #425, carried onto the page by #461 | masks H, F of [Pin2026r4] (`c89b/round4/PROOF.md`, rpinho/math-certificates @ `1d38853`) and the lift `R512` in `Erdos_C89b_Breakthrough.lean` (cybergenesis621/math @ `a790712`) | PROOF.md `33494360…150e`; Lean file `46033cb6…d41f` as served, `21ecda32…4385` with CRLF line endings (the hash its README states) |
| [Pin2026r3] | 10014541091180996983/6058287395472553279488 < 0.001653032* | #307 | the 4-layer folded-Hamming table in `c89b/round3/PROOF.md` (rpinho/math-certificates @ `603b40c`) | `87234ebf…6590` |

## Independence

No certificate file was downloaded and none of the submitters' checkers, counters or search code was read or run. Each matrix is
generated in `src/k5exact.py` from the written definition. The Lean file was read only for the definition of `R512`, the decimal
values of `PIN_H` and `PIN_F` (the script checks they equal the hex masks in the [Pin2026r4] proof) and the stated raw total in
`homK5_R512_total`. It was not compiled or run.

* [Nutz2026]: block u = (half, x), x = u mod 256, z = x XOR y. Red is D if bit z of H is set; if bit z of F is set it is D or 141
  according to whether (same half) differs from `sigNeg(x, y)`; otherwise 0. D = 457. The script checks H and F are disjoint, have
  120 and 16 bits, that the 16 fractional offsets are the published list and that each has odd parity against 73.
* [Pin2026r3]: block 64a + x with a in {0..3}, x in F_2^6, w = popcount(x XOR y), h = min(w, 7 - w). Red over 36: same layer
  h = 0, 1, 2, 3 gives 0, 24, 36, 0; different layers give 36, 0, 0, 35.

## Method

`k5exact.py` computes hom(K_5, R) = sum over all n^5 ordered 5-tuples of blocks of the product of the 10 entries (blocks may
repeat, so diagonal entries are used), and the same for B = D - R. For a first block a with w = R[a, :] and each b, it forms
Q[c, d] = R[c, d] R[b, d] w[d] and T = QR, and adds sum_c w[b] w[c] R[b, c] sum_e T[c, e] Q[c, e]. T is formed in float64, exact
because every entry is an integer below n D^4 < 2^53; the rest is int64 modulo p < 2^31. The sums are taken modulo 5 primes near
2^31 and combined by CRT (their product exceeds n^5 D^10, the largest possible count) and confirmed by a sixth prime.

Before each run it checks itself against brute-force enumeration of all n^5 tuples on 24 small random symmetric matrices with
arbitrary diagonals (0 mismatches), 6 of them in orbit mode.

* [Nutz2026], `results/nutz2026_orbits.txt`: the sum over the first block uses block permutations of the form
  (h, x) -> (h XOR c XOR <g, x>, x XOR t) that the script searches for and checks entrywise on R (255 found, 8 orbits of 64).
  `results/nutz2026_direct_one_prime.txt` repeats one prime with every block as first vertex and no symmetry used.
* [Pin2026r3], `results/pin2026r3_direct.txt`: every block as first vertex, no symmetry used, all six primes.

## Results

| Row | hom(K5, R) | hom(K5, D - R) | Exact density | Matches the claim | Printed bound one unit lower |
| --- | --- | --- | --- | --- | --- |
| [Nutz2026] | 11884168164635416357091615674057359360 | 11166014286082804871961727190662381568 | 62996970773869175491/38208246329257435856896 = 0.0016487794344444988… | identical fraction; raw total equals the Lean total 23050182450718221229053342864719740928 | 0.001648779434 fails |
| [Pin2026r3] | 3471161735947257700024320 | 3174007034188075210039296 | 10014541091180996983/6058287395472553279488 = 0.0016530316964931392… | identical fraction; red and blue each equal 256 times the rooted sums stated in its PROOF.md | 0.001653031 fails |

Scope: these compute the step-graphon density t(K_5, W) + t(K_5, 1 - W) only. The step from that density to C_89b is the
blow-up argument written in each submission and is not part of the replay.

Run time on an Apple M5 Pro shared with other jobs: about 3 minutes for `orbits`, about 30 minutes for `direct1`, about 8 minutes
for `pin2026r3`.

```
PY=/path/to/python-with-numpy ./run.sh
```

Conflict of interest: the replayer is the author of [SK2026] on this page and opened #461, which carried the [Nutz2026] row onto
the page; [Pin2026r3] cites [SK2026] as prior work. Written with Claude Code (Anthropic).
