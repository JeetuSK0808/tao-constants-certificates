# C_89c (K₆): zero-download exact replay of PR #504

Target: `constants/89c.md` of teorth/optimizationproblems. PR #504 ([Par2026], C_89c ≤ 0.7406877630 · 2⁻¹⁴*) gives its
construction inline. This folder rebuilds it from that text alone; nothing from the submitter's repository was downloaded.

## The construction (as stated in #504)

Blocks $(u, v, w, a) \in \mathbb{F}_2^3 \times \mathbb{F}_2^4 \times \mathbb{F}_2^3 \times \mathbb{F}_2$ (2048 equal blocks), index
$x = u + 2^3 v + 2^7 w + 2^{10} a$. With $v = v_0 + 2v_1 + 4v_2 + 8v_3$, $Q_4(v) = (v_0 \lor v_1) \oplus (v_3 \land \lnot v_2)$,
$F_4 = \{1, 3, 6, 14\}$, $\psi_4(v,1) = v_1$, $\psi_4(v,3) = 0$, $\psi_4(v,6) = v_1 \oplus v_2 \oplus v_3$, $\psi_4(v,14) = v_1 \oplus v_2$,
and differences $(du, dv, dw, da)$, the red density between blocks is
$W = Q_4(dv) \oplus \langle du, dw \rangle$ if $dw \ne 0$; $0$ if $dw = 0$ and $Q_4(dv) = 0$; $1$ if $dw = 0$, $Q_4(dv) = 1$,
$dv \notin F_4$; and, for $dw = 0$, $dv \in F_4$: $49/113$ if $da \oplus \psi_4(v, dv) = 1$, else $1$.

## Method (`src/replay_pr504.py`, `src/matrix_kr.c`)

1. **Structure.** The 2048 × 2048 class matrix is built from the formula above and checked to be symmetric with
   $W = 0$ on the diagonal (blue inside the blocks). Eleven maps are checked entrywise to be automorphisms: the seven
   translations of $u$, $w$, $a$, and the four translations of $v$ composed with $a \mapsto a \oplus \lambda(v)$, where
   $\lambda$ is the linear form with $\lambda(f) = \psi_4(t, f)$ on the basis $F_4$. They generate a group that is transitive
   on the 2048 blocks, so $t(K_6) = 2048^{-5} \sum_{x_1, \dots, x_5} \prod_{i<j} W(x_i, x_j)$ with $x_0 = 0$, plus the
   same with $1 - W$.
2. **Counter.** `matrix_kr` is a general rooted counter for any symmetric class matrix (up to 2048 blocks, loops
   allowed, so ordered tuples may repeat a block, which only the blue side can do here). It returns exact integer counts
   by the number of pairs in each fractional class. The two halves of the sign split are kept as separate classes
   (densities $a$ and $b$), so one run gives the whole two-variable polynomial; #504 is $a = 49/113$, $b = 1$.
3. **Self-test** (`src/selftest.py`): `matrix_kr` against brute force on 30 random small matrices (r up to 6, up to 3
   fractional classes, diagonal absent, full or fractional): 0 mismatches.
4. **Cross-check with [Jac2026].** At $a = b = p$ the split disappears and the graphon is a 2048-block lift of
   [Jac2026]. The script checks that the polynomial then equals the [Jac2026] polynomial
   $f(p) = (931698 - 439335p + \dots - 20p^9)/2^{34}$ from the constant page, identically in $p$.

## Results

Output in `results/replay_pr504.txt`; rooted counts in `results/counts_red.txt` and `results/counts_blue.txt`.

| Check | Result |
| --- | --- |
| Symmetric, $W = 0$ on the diagonal | yes |
| Eleven maps are automorphisms (entrywise); orbit of block 0 | yes; all 2048 blocks |
| Rooted tuples counted | red $1111794647040$ (15 tallies), blue $1495453925376$ (37 tallies) |
| Value at the #504 point ($a = 49/113$, $b = 1$) | $291642684592835492281149 / (113^9 \cdot 2^{31}) = 0.7406877629693398\ldots \cdot 2^{-14}$, equal to the stated fraction; below $0.7406877630 \cdot 2^{-14}$ |
| No split ($a = b = 81/113$) | $291646848250972314368829 / (113^9 \cdot 2^{31})$, the stated base; the difference is the stated $-4163658136822087680 / (113^9 \cdot 2^{31})$ |
| $a = b = p$ against the [Jac2026] polynomial | identical (degree $\le 15$, equal at 17 points) |
| Relative improvement over [Jac2026] | $1.425155 \times 10^{-5}$ |

## Run

```
cc -O3 -o src/matrix_kr src/matrix_kr.c -lpthread
python3 -I src/selftest.py
python3 -I src/replay_pr504.py      # the two counts take about 9.5 hours in all on 4 threads of a shared Apple M5 Pro
```

Written with Claude Code (Anthropic).
