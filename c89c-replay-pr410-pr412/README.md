# Exact replay of the C_89c upper bounds of teorth/optimizationproblems#410 and #412

Targets: $C_{89c} \le 0.7411769017 \cdot 2^{-14}$* (A. R. Pullagurla, #410) and $C_{89c} \le 0.7406983191 \cdot 2^{-14}$* (Jacob, #412),
the Ramsey multiplicity constant of $K_6$.

## Independence

Nothing was downloaded. Both graphons were rebuilt from the construction text in the pull request descriptions:
the block Hamming weights rule of #410 (`q410` in `src/replay.py`) and the $n_1, n_2, Q, F$ rule of #412 (`q412`).
No certificate, checker or Lean file from either claimant was read or run.

## Method

Both witnesses are Cayley step graphons on $\mathbb{F}_2^{10}$ ($1024$ equal blocks, $W_{xy} = q(x \oplus y)/D$, the diagonal included).
By translation invariance, $t(K_6) = 1024^{-5} \sum_{x_1,\dots,x_5} \prod_{0 \le i < j \le 5} q(x_i \oplus x_j)/D$ with $x_0 = 0$.
`src/cayley_kr.c` counts the ordered tuples whose $15$ pairs all have nonzero weight, by bitset branch and bound.
It splits them by how many pairs fall in each fractional weight class. The last vertex is handled by bit-sliced
counters and popcounts. Everything is plain `uint64` counting, with no floating point.
`src/replay.py` turns the counts into exact fractions, for red with $q$ and for blue with $D - q$.

Self-test first: the counter agrees with brute-force enumeration in exact fractions on 12 random small Cayley graphons ($n = 3, 4$; $r = 3$–$5$),
with 0 mismatches.

## Result (`results/output.txt`)

- #410: the class sizes are $496 / 8 / 36 / 484$ as stated. The total is $1083231255329250500234212073078539693680720094445/2^{174}$,
  which is $0.741176901660900\ldots \cdot 2^{-14}$, **exactly the claimed fraction**.
- #412: the class sizes are $496 / 32 / 496$ as stated. The total is $4757458776713226325231370030032091/105233402846062332139835966609296457728$,
  which is $0.740698319065961\ldots \cdot 2^{-14}$, **exactly the claimed fraction**. The stated degree-9 polynomial at $p = 1105/1541$ gives the same value.
- Control: changing #410's $4853$ to $4854$ changes the total.

About 11 minutes on 6 threads (Apple M5 Pro).

```
clang -O3 -o src/cayley_kr src/cayley_kr.c -lpthread
python3 src/replay.py      # THREADS=6 by default
```

Written with Claude Code (Anthropic) for J. SK, who has no row of his own among these two.
