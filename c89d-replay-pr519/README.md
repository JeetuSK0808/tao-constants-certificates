# C_89d (K₇): exact replay of PR #519 ([Pinho2026], 0.661372438711 · 2⁻²⁰*)

Target: `constants/89d.md` of teorth/optimizationproblems, [PR #519](https://github.com/teorth/optimizationproblems/pull/519).

## The construction

#519 does not spell out its 256 fractional offsets in the PR body, so its `PROOF.md` was downloaded
(rpinho/math-certificates at commit `23d9cab3fe328eff6a92e9bd77524ae338db5732`, `c89d/round2/PROOF.md`). The rule there,
rebuilt in `src/replay_pr519.py`: on $\mathbb{F}_2^{10}$ (bit 0 least significant),

- $Q(z) = \sum_{i=0}^{3} z_{2i} z_{2i+1} + (z_8 \lor z_9)$, $S(z) = 1$ iff all four pair XORs equal $1 - z_8$, $h = Q \oplus S$;
- $q(z) = 1$ if $h(z) = 0$; $q(z) = p = 17163/957296$ if $h(z) = 1$ and bits 0..7 have odd parity; $q(z) = 0$ otherwise.

No code from that repository was run or read. Besides `PROOF.md`, `CLAIMS.json`, `cert/construction_c89d_r2.json` and
the referee's three `cand_*.json` outputs were downloaded, to compare against after the run (SHA-256 in
`results/downloads.txt`).

## Method

1. **Classes.** 496 offsets at $q = 1$ (with $z = 0$), 256 at $p$, 272 at $0$, as stated. The $q = 1$ set is exactly the
   0/1 switching of #495 in the classes of `../c89d-replay-pr495` ($W$ and $F$ red, $G$ blue, elsewhere red iff $Q = 0$),
   and every fractional offset lies on its blue side, outside $G$, as the PR describes.
2. **Linked table** (`src/check_construction.py`). The literal densities in `cert/construction_c89d_r2.json` equal the
   rule entrywise on all 1024 offsets.
3. **Symmetry.** 53 linear maps of $\mathbb{F}_2^{10}$ in `src/autos.json` (the pair swaps, the swap inside pair 0, the
   shear $z_9 \mathrel{+}= z_8$, and every class-preserving transvection $z \mapsto z + \langle a, z\rangle v$) are checked
   in the script to be linear, bijective and class-preserving entrywise. They split the offsets into 14 orbits.
4. **Count.** By translation invariance
   $t(K_7) = 2^{-60} \sum_{x_1, \dots, x_6} \bigl(\prod_{i<j} q(x_i \oplus x_j) + \prod_{i<j} (1 - q(x_i \oplus x_j))\bigr)$
   with $x_0 = 0$ and blocks allowed to repeat. The rooted bitset counter `src/rooted_kr.c` (unchanged from
   `../c89d-replay-pr495`, the counter that replayed #495 exactly) fixes $x_1$ on one offset per orbit and returns exact
   integer counts by the number of fractional pairs, so 14 rooted runs per colour give the two polynomials exactly.
   Both counters are re-tested against brute force in exact fractions on 24 random small cases each (0 mismatches).
5. **Cross-check.** At $p = 0$ the construction is the 0/1 switching of #495, so the new count must equal the
   three-density [Dem2026] polynomial of `../c89d-replay-pr495/results/poly_orbit.json` at $(x, y, s) = (1, 1, 0)$.
   That polynomial was computed earlier with a different class split and different orbits.

## Results

| Check | Result |
| --- | --- |
| Exact density at $p = 17163/957296$ | equals the stated fraction $410772\ldots915921 / 651260\ldots201216$ exactly; $0.661372438710972\ldots \cdot 2^{-20}$, so $0.661372438711 \cdot 2^{-20}$ is an upper bound |
| Counts by number of fractional pairs | 13 red and 4 blue nonzero coefficients; every entry equals the `PROOF.md` table (`src/compare_table.py`, run after the count) |
| $p = 0$ cross-check | equals the [Dem2026] three-density polynomial of the #495 replay at $(1, 1, 0)$ exactly |
| Gap to #495 [VH2026b] | $0.000126175118990687\ldots \cdot 2^{-20}$, as stated |
| Gap to [Dem2026] | $0.021172214128547488\ldots \cdot 2^{-20}$, as stated |
| Linked table | `cert/construction_c89d_r2.json` equals the rule on all 1024 offsets |

Output: `results/replay_pr519.txt`, `results/compare_table.txt`, `results/check_construction.txt`; polynomial
`results/poly_pr519.json`; rooted counts per orbit `results/rooted_cache.json`. Run time about 2 hours on 6 threads on a
shared Apple M5 Pro.

## Run

```
cc -O3 -o src/rooted_kr src/rooted_kr.c -lpthread
cc -O3 -o src/cayley_kr src/cayley_kr.c -lpthread
python3 -I src/replay_pr519.py                       # needs ../c89d-replay-pr495/results/poly_orbit.json
python3 -I src/check_construction.py <path to construction_c89d_r2.json>
python3 -I src/compare_table.py <path to PROOF.md>
```

Per-orbit rooted counts are cached in `results/rooted_cache.json`, so an interrupted run resumes.

Written with Claude Code (Anthropic).
