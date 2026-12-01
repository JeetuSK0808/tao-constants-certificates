# C_89d (K₇): exact three-density polynomial of the [Dem2026] family, and a zero-download replay of #495

Target: `constants/89d.md` of teorth/optimizationproblems.

## The family

The [Dem2026] Cayley step graphon on $\mathbb{F}_2^{10}$ (1024 equal blocks, red density $q(x \oplus y)$ between blocks
$x, y$, red inside the blocks, $n_1, n_2, Q, F, W$ as on the constant page) with three free red densities:
$x$ on $W$ (7 offsets), $y$ on $F$ (32) and $s$ on

$$C = \{z : z_8 = z_9 = 0,\ n_1(z) = 4\} \cup \{z : z_8 = 1,\ n_1(z) = 0,\ n_2(z) \text{ odd}\}$$

(32 offsets with $Q = 0$; it is the set called $G$ in #495). Elsewhere $q = 1$ if $Q(z) = 0$ and $q = 0$ if $Q(z) = 1$.

`src/verify.py` computes the exact $K_7$ density of this family as a polynomial in $(x, y, s)$:
421 red and 400 blue monomials before expanding, 910 after (`results/poly_orbit.json`).

1. **Counters.** `src/rooted_kr.c` (rooted) and `src/cayley_kr.c` (unrooted; the counter that replayed #410, #412 and
   #462 exactly) enumerate tuples in the support with bitsets and return exact integer counts by the number of pairs in
   each class. Both are compared with brute force in exact fractions on 24 random small cases each: 0 mismatches.
2. **Orbit route.** By translation invariance $t(K_7) = 2^{-60} \sum_{x_1, \dots, x_6} \prod_{i<j} q(x_i \oplus x_j)$ with
   $x_0 = 0$, plus the same with $1 - q$ for blue. Four linear maps in `src/autos.json` are checked to be bijective,
   linear and class-preserving entrywise; they split the offsets into 8 orbits, on which the rooted count ($x_1$ fixed,
   pair $(0,1)$ unweighted) is constant. So 8 rooted runs per colour give the polynomial exactly.
3. **Cross-check with the other counter** (`src/slice_check.py`). At $s = 1$ the polynomial equals, term by term, the
   182-term [Dem2026] polynomial that `cayley_kr` counted over all 1024 offsets with no symmetry reduction
   (`../c89d-replay-dem2026/results/poly_terms.txt`).

## Replay of #495 (`src/replay_pr495.py`)

#495 ([VH2026b], C_89d ≤ 0.6614986139 · 2⁻²⁰*) is the point $x = 496309/500000$, $y = 1$, $s = 18003/125000$ of this
family. Nothing from its repository was downloaded; the values are copied from the PR text.

| Check | Result |
| --- | --- |
| Exact value at the #495 point | equals the stated fraction $17340789\ldots38673 / (2^{157} \cdot 5^{119})$ exactly; 0.661498613829963 · 2⁻²⁰ |
| 0/1 Cayley graph $Q'$ ($x = y = 1$, $s = 0$) | $738323070976 \cdot 2^{-60}$, as stated |
| Monomials | 421 red, 400 blue, as stated |
| [Dem2026] point ($s = 1$) | 0.682544652839520 · 2⁻²⁰, the page's exact value |

## Other output

`src/verify.py` also evaluates the family at $x = 923333/10^6$, $y = 246857/10^6$, $s = 956767/10^6$, the local minimum
next to [Dem2026] (0.6824890253 · 2⁻²⁰). That point is superseded by #495 and was not submitted. Per orbit it prints the
derivative $\partial t / \partial q(z) = 21 \cdot 2^{-60} (R_{\text{red}}(z) - R_{\text{blue}}(z))$, and it saves the
rooted polynomials for every orbit (`results/rooted_orbits.json`). These give the first-order test at any point of the family.

## Run

```
cc -O3 -o src/cayley_kr src/cayley_kr.c -lpthread
cc -O3 -o src/rooted_kr src/rooted_kr.c -lpthread
python3 -I src/verify.py          # polynomial (about an hour on 4 threads on a shared Apple M5 Pro)
python3 -I src/slice_check.py     # needs ../c89d-replay-dem2026
python3 -I src/replay_pr495.py
```

Written with Claude Code (Anthropic).
