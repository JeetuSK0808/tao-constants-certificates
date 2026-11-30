# Independent exact replay of the C_89d (K_7) upper bound 0.6825446529 · 2^-20 of [Dem2026]

Target: the second asterisked [Dem2026] row on teorth/optimizationproblems `constants/89d.md` (merged in #462).

## Independence

Zero downloads. The construction was rebuilt from the text of the constant page only. No file from
factory-ahmet-demirbas/ramsey-multiplicity-k7-certificate (`construction.json`, the counters or `verify.py`) was downloaded, read or run.
The counter `src/cayley_kr.c` is the one written for the C_89c replays of #410 and #412 (`../c89c-replay-pr410-pr412`,
byte-identical), where it reproduced both exact K_6 values on 1024 blocks.

## Method

The witness is a Cayley step graphon on $\mathbb{F}_2^{10}$: 1024 equal blocks, red density $q(x \oplus y)$ between blocks
$x, y$, red inside the blocks. `src/replay.py` builds $q$ from the page's definitions of $n_1, n_2, Q, F$ and $W$ and checks the
stated sizes (496 zeros of $Q$ including 0, $|F| = 32$, $|W \setminus 0| = 7$). By translation invariance

$$t(K_7) = 1024^{-6} \sum_{x_1, \dots, x_6} \prod_{0 \le i < j \le 6} q(x_i \oplus x_j), \qquad x_0 = 0,$$

and the same with $1 - q$ for blue. `cayley_kr` enumerates the tuples in the support with bitsets and returns, in exact
uint64 arithmetic, how many tuples use each number of pairs of each fractional class. That is the exact polynomial in the
two fractional densities; the page's values $467743/500000$ (on $W$) and $93877/500000$ (on $F$) are then substituted
in exact fractions. Before the real run, the counter is compared with brute-force enumeration on 10 random small Cayley
graphons (3 of them for K_7): 0 mismatches.

`src/combine_poly.py` expands red and blue into one polynomial in the two red densities and counts its monomials.

## Results (`results/`)

| Quantity | This replay | Page |
| --- | --- | --- |
| Exact $c_7$ | $n \cdot 2^{-157} \cdot 5^{-119}$, $n$ as on the page | identical |
| $c_7 \cdot 2^{20}$ | 0.682544652839520... | 0.682544652839519... (bound printed 0.6825446529) |
| Monomials of the combined polynomial | 182 (117 red, 79 blue before expanding) | 182 |

The per-class counts are in `results/poly_terms.txt`. Run time on an Apple M5 Pro shared with other jobs: about 5 hours on 4 threads.

```
cc -O3 -o src/cayley_kr src/cayley_kr.c -lpthread
python3 -I src/replay.py
python3 -I src/combine_poly.py results/poly_terms.txt
```

Not replayed here: the first asterisked [Dem2026] row (0.686660 · 2^-20, a Cayley colouring of $\mathbb{Z}_3 \times \mathbb{Z}_2^{10}$),
which this counter does not cover and which the row above supersedes.

Written with Claude Code (Anthropic).
